// SPDX-License-Identifier: GPL-3.0-or-later
#include "dyn/physics_coupling.hpp"
#include "core/tiles.hpp"

#include <map>
#include <mutex>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/backend.hpp"
#include "core/constants.hpp"
#include "core/halo.hpp"
#include "core/limits.hpp"
#include "core/vm_dump.hpp"
#include "phys/mp_kessler/kessler.hpp"
#include "phys/mp_morrison/morrison.hpp"
#include "phys/mp_p3/p3.hpp"
#include "phys/mp_thompson/thompson.hpp"
#include "phys/mp_wdm6/wdm6.hpp"
#include "phys/mp_wsm3/wsm3.hpp"
#include "phys/mp_wsm5/wsm5.hpp"
#include "phys/mp_wsm6/wsm6.hpp"
#include "phys/phys_constants.hpp"

// WRF dyn_em/module_big_step_utilities_em.F: moist_physics_prep_em, moist_physics_finish_em
// (use_theta_m = 1 branch, no DFI, no WRFPLUS). C++ k = Fortran k - 1.

namespace cppwrf::dyn {
namespace {

using V3 = View3<real>;
using C3 = View3<const real>;
using V2 = View2<real>;
using B3 = BView3<const real>;
// WRF's R_v/R_d, folded in REAL (real*4: 1 ulp below the rounded double quotient; FP64 the same value)
constexpr real RVRD = real(cst::r_v) / real(cst::r_d);
constexpr real T0 = real(cst::t0);

// moist_physics_prep_em: z_at_w, dz8w, th_phy (dry theta), h_diabatic = th_phy, qv_diabatic,
// rho, pii, z (mass-level height)
struct KPrep {
  C3 t, qv, ph, al, p; B3 phb, alb, pb;
  V3 th_phy, hd, qvd, rho, pii, z, dz8w, p_phy;
  int i0, ni;  // WRF's i loop (its..ite = i0..i0+ni-1): gfortran pairs it into libmvec's 2-lane pow (cppwrf::vm)
  CPPWRF_HD void operator()(int i, int j, int k) const {
    const real zw0 = (ph(i, j, k) + phb(i, j, k)) / real(cst::g);
    const real zw1 = (ph(i, j, k + 1) + phb(i, j, k + 1)) / real(cst::g);
    dz8w(i, j, k) = zw1 - zw0;
    z(i, j, k) = real(0.5) * (zw0 + zw1);
    const real q = qv(i, j, k);
    const real th = (t(i, j, k) + T0) / (real(1) + RVRD * q);
    th_phy(i, j, k) = th;
    hd(i, j, k) = th;
    qvd(i, j, k) = q;
    rho(i, j, k) = real(1) / (al(i, j, k) + alb(i, j, k));
    p_phy(i, j, k) = p(i, j, k) + pb(i, j, k);
    pii(i, j, k) = vm::pow((p(i, j, k) + pb(i, j, k)) / real(cst::p1000mb), real(cst::rcp), i - i0, ni);
  }
};

// moist_physics_prep_em's p8w (nwp_diagnostics): interior levels from fzm / fzp, the surface by linear and the top
// by log-linear extrapolation in height; the top's i loop runs libmvec's 2-lane log / exp (lane i - i0 of ni)
struct KPrepP8w {
  C3 ph, z, pf; B3 phb; View1<const real> fnm, fnp;
  V3 p8w;
  int nz, i0, ni;
  CPPWRF_HD void operator()(int i, int j) const {
    for (int k = 1; k < nz; ++k) p8w(i, j, k) = fnm(k) * pf(i, j, k) + fnp(k) * pf(i, j, k - 1);
    real z0 = (ph(i, j, 0) + phb(i, j, 0)) / real(cst::g);
    real z1 = z(i, j, 0);
    real z2 = z(i, j, 1);
    real w1 = (z0 - z2) / (z1 - z2);
    real w2 = real(1.) - w1;
    p8w(i, j, 0) = w1 * pf(i, j, 0) + w2 * pf(i, j, 1);
    z0 = (ph(i, j, nz) + phb(i, j, nz)) / real(cst::g);
    z1 = z(i, j, nz - 1);
    z2 = z(i, j, nz - 2);
    w1 = (z0 - z2) / (z1 - z2);
    w2 = real(1.) - w1;
    const int t = i - i0;
    p8w(i, j, nz) = vm::exp(w1 * vm::log(pf(i, j, nz - 1), t, ni) + w2 * vm::log(pf(i, j, nz - 2), t, ni), t, ni);
  }
};

// moist_physics_finish_em, use_theta_m = 1: new theta_m - t0 and the heating rate h_diabatic
struct KFinish {
  V3 t, hd; C3 th_phy, qv; V3 qvd; C3 qc; V3 qcd; real dt, lim; bool has_qc;
  CPPWRF_HD void operator()(int i, int j, int k) const {
    const real th = th_phy(i, j, k), th_old = hd(i, j, k), q = qv(i, j, k), q_old = qvd(i, j, k);
    real mpten = th - th_old;
    mpten = CPPWRF_SEL_LT(mpten, lim * dt);   // min(mp_tend_lim*dt, mpten)
    mpten = CPPWRF_SEL_GT(mpten, -lim * dt);  // max(-mp_tend_lim*dt, mpten)
    const real qvten = q - q_old;
    t(i, j, k) = th_old * (real(1) + RVRD * q_old) + mpten * (real(1) + RVRD * q) + RVRD * qvten * th - T0;
    hd(i, j, k) = (mpten * (real(1) + RVRD * q) + RVRD * qvten * th) / dt;
    qvd(i, j, k) = qvten / dt;  // qv_diabatic, qc_diabatic: the microphysics tendencies of qv and qc
    if (has_qc) qcd(i, j, k) = (qc(i, j, k) - qcd(i, j, k)) / dt;
  }
};

struct KSetConst {  // f = v (WDM's NN = ccn0 at the first step)
  V3 f; real v;
  CPPWRF_HD void operator()(int i, int j, int k) const { f(i, j, k) = v; }
};

struct KSaveQc {  // moist_physics_prep_em: qc_diabatic = qc
  C3 qc; V3 qcd;
  CPPWRF_HD void operator()(int i, int j, int k) const { qcd(i, j, k) = qc(i, j, k); }
};

// module_mp_thompson.F thompson_init computes (or reads) the tables only while tcg_racg is not allocated: the
// first domain's call makes them and every nest uses that one set (~380 MB in FP64)
std::shared_ptr<const phys::mp_thompson::ThompsonDeviceTables<real>> thompson_tables(const std::string& dir,
                                                                                     bool force_read, bool aero) {
  using Tables = phys::mp_thompson::ThompsonDeviceTables<real>;
  static std::mutex m;
  static std::map<std::tuple<std::string, bool, bool, int>, std::weak_ptr<const Tables>> made;
  std::lock_guard<std::mutex> lock(m);
  std::weak_ptr<const Tables>& w = made[{dir, force_read, aero, current_device()}];  // one set per device (tiles)
  if (auto t = w.lock()) return t;
  phys::mp_thompson::ThompsonHostTables<real> h;
  phys::mp_thompson::init_thompson_tables(h, dir, force_read, aero);
  auto t = std::make_shared<Tables>();
  t->upload(h);
  w = t;
  return t;
}

// module_mp_p3.F p3_init: the module's tables are read and computed once per process (is_init); one copy per device
std::shared_ptr<const std::pair<Buffer, phys::mp_p3::P3Tables<real>>> p3_tables(const std::string& dir,
                                                                               phys::mp_p3::P3Params<real>& c) {
  using T = std::pair<Buffer, phys::mp_p3::P3Tables<real>>;
  static std::mutex m;
  static std::map<std::pair<std::string, int>, std::weak_ptr<const T>> made;
  static std::map<std::string, phys::mp_p3::P3Host<real>> host;
  std::lock_guard<std::mutex> lock(m);
  auto hit = host.find(dir);
  if (hit == host.end()) hit = host.emplace(dir, phys::mp_p3::p3_init<real>(dir)).first;
  const phys::mp_p3::P3Host<real>& h = hit->second;
  c = h.c;
  std::weak_ptr<const T>& w = made[{dir, current_device()}];
  if (auto t = w.lock()) return t;
  auto t = std::make_shared<T>();
  const std::size_t n = h.itab.size() + h.itabcoll.size() + h.vn.size() + h.vm.size() + h.revap.size();
  t->first = Buffer(n);
  real* d = t->first.get();
  std::size_t off = 0;
  auto up = [&](const std::vector<real>& v) {
    copy_to_dev(d + off, v.data(), v.size() * sizeof(real));
    const real* p = d + off;
    off += v.size();
    return p;
  };
  t->second.itab = up(h.itab);
  t->second.itabcoll = up(h.itabcoll);
  t->second.vn = up(h.vn);
  t->second.vm = up(h.vm);
  t->second.revap = up(h.revap);
  w = t;
  return t;
}

}  // namespace

namespace {
// The one (i, j) box of moist_physics_prep_em, microphysics_driver and moist_physics_finish_em: WRF's sz rule
// (solve_em.F:3779-3800, 4247-4259; module_microphysics_driver.F:835-839, 903-912): sz = spec_zone (1) with
// specified (or nested) boundaries, else 0; x keeps its edge columns when periodic_x (channel); y always drops sz.
// WRF's specified applies to all four sides (only periodic_x may join it): check_grid_size rejects anything else.
Range2D mp_box(const Grid& g) {
  const int sz = g.bc_x == BC::Specified || g.bc_y == BC::Specified ? 1 : 0;
  const int si = g.bc_x == BC::Periodic ? 0 : sz;
  return Range2D{si, g.nx - si, sz, g.ny - sz};
}
}  // namespace


PhysicsCoupling::PhysicsCoupling(const Grid& g, const PhysicsParams& p)
    : rainnc(g, Stagger::M, "rainnc"), rainncv(g, Stagger::M, "rainncv"), g_(g), p_(p),
      th_phy(g, Stagger::M, "th_phy"), rho(g, Stagger::M, "rho"), pii(g, Stagger::M, "pii"), z(g, Stagger::M, "z"),
      dz8w(g, Stagger::M, "dz8w"), qv_diabatic(g, Stagger::M, "qv_diabatic"), qc_diabatic(g, Stagger::M, "qc_diabatic"),
      p_phy(g, Stagger::M, "p_phy") {
  if (p_.mp_physics != 0 && p_.mp_physics != 1 && p_.mp_physics != 2 && p_.mp_physics != 3 && p_.mp_physics != 4 &&
      p_.mp_physics != 6 && p_.mp_physics != 8 && p_.mp_physics != 10 && p_.mp_physics != 28 && !p3() && !wdm() &&
      !nssl() && !fer() && !god())
    throw std::runtime_error("phys.mp_physics must be 0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 14, 16, 18, 28, 50 or 51");
  if (p_.mp_physics == 1) check_limit("Kessler", "nz", g.nz, phys::kessler::kMaxLevels);
  if (p_.do_radar_ref != 0 && p_.do_radar_ref != 1) throw std::runtime_error("phys.do_radar_ref must be 0 or 1");
  if (p_.microp_re || p3()) {  // phy_init: background values RE_QC_BG, RE_QI_BG, RE_QS_BG (has_reqc etc.)
    re_cloud = Field3(g, Stagger::M, "re_cloud");
    re_ice = Field3(g, Stagger::M, "re_ice");
    if (p_.microp_re) {
      re_cloud.fill_host([](int, int, int) { return real(2.49E-6); });
      re_ice.fill_host([](int, int, int) { return real(4.99E-6); });
    }
    if (!p3()) {  // P3: has_reqs = 0
      re_snow = Field3(g, Stagger::M, "re_snow");
      re_snow.fill_host([](int, int, int) { return real(9.99E-6); });
    }
  }
  if (p_.mp_physics == 6) {
    check_limit("WSM6", "nz", g.nz, phys::wsm6::kMaxLevels);
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    namespace pc = phys::cst;
    wp_.g = real(cst::g); wp_.cpd = real(pc::cp); wp_.cpv = real(4.0 * pc::r_v); wp_.rd = real(pc::r_d);
    wp_.rv = real(pc::r_v); wp_.t0c = real(pc::svpt0); wp_.ep1 = real(pc::ep_1); wp_.ep2 = real(pc::ep_2);
    wp_.qmin = real(1e-15); wp_.xls = real(pc::xls); wp_.xlv0 = real(pc::xlv); wp_.xlf0 = real(pc::xlf);
    wp_.cliq = real(pc::cliq); wp_.cice = real(pc::cice); wp_.psat = real(610.78);
    // wsm6init (WRF microphysics_driver arguments); once, not every step
    wp_.init(real(pc::rhoair0), real(pc::rhowater), real(pc::rhosnow), real(pc::cliq), real(4.0 * pc::r_v),
             p_.hail_opt);
#if defined(CPPWRF_SPLIT_PATHS)
    {  // the work arrays of wsm6_stages for step()'s mp_cols
      const Range2D mb = mp_box(g);
      const int sx = mb.i0, sy = mb.j0;
      const tile::PatchBox ob = tile::own_box(g);  // the worker's columns of mp_cols (wsm6_stages clips them)
      wsm6_work_ = Buffer(phys::wsm6::Wsm6Work<real>::size(
          Range2D{CPPWRF_STD_MAX(sx, ob.i0), CPPWRF_STD_MIN(g.nx - sx, ob.i1), CPPWRF_STD_MAX(sy, ob.j0), CPPWRF_STD_MIN(g.ny - sy, ob.j1)}, g.nz));
    }
#endif
    if (p_.do_radar_ref == 1)  // mp_wsm6_init: m(D) = pi*den/6 D**3 of rain, snow and graupel (hail), mu = 0
      radar_ = std::make_shared<const phys::radar::RadarDeviceTables<real>>(phys::radar::radar_init<real>(
          wp_.pi * wp_.denr / real(6.), real(3.), real(0.), wp_.pi * wp_.dens / real(6.), real(3.), real(0.),
          wp_.pi * wp_.deng / real(6.), real(3.), real(0.)));
  }
  if (p_.mp_physics == 2) {  // Purdue Lin (module_mp_lin.F; no init routine: clphy1d's set-up, once)
    check_limit("Lin", "nz", g.nz, phys::lin::kMaxLevels);
    if (p_.do_radar_ref != 0)
      throw std::runtime_error("phys.do_radar_ref = 1 with mp_physics = 2 is not ported (Lin's refl10cm_lin computes "
                               "in DOUBLE PRECISION, REAL*16 in WRF's -r8 build)");
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    lin_ = phys::lin::lin_params<real>();
  }
  if (p_.mp_physics == 3 || p_.mp_physics == 4) {  // WSM3 / WSM5: phy_init's wsm3init / wsm5init, once
    check_limit(p_.mp_physics == 3 ? "WSM3" : "WSM5", "nz", g.nz, phys::wsm5::kMaxLevels);
    if (p_.do_radar_ref != 0)
      throw std::runtime_error("phys.do_radar_ref = 1 with mp_physics = 3 / 4 is not ported (WSM5's refl10cm_wsm5 "
                               "computes in DOUBLE PRECISION, REAL*16 in WRF's -r8 build; WSM3 has none)");
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    w5_ = phys::wsm5::wsm5_params<real>();
  }
  if (wdm()) {  // WDM6 / WDM5: phy_init's wdm6init(..., ccn_conc, hail_opt) / wdm5init(..., ccn_conc), once
    const bool w5 = p_.mp_physics == 14;
    check_limit(w5 ? "WDM5" : "WDM6", "nz", g.nz, phys::wdm6::kMaxLevels);
    if (p_.do_radar_ref != 0)
      throw std::runtime_error("phys.do_radar_ref = 1 with mp_physics = 14 / 16 is not ported (refl10cm_wdm5 / "
                               "refl10cm_wdm6 compute in DOUBLE PRECISION, REAL*16 in WRF's -r8 build)");
    if (!w5 && p_.hail_opt != 0 && p_.hail_opt != 1) throw std::runtime_error("phys.hail_opt must be 0 or 1");
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    wd6_ = w5 ? phys::wdm5::wdm5_params<real>(p_.ccn_conc) : phys::wdm6::wdm6_params<real>(p_.hail_opt, p_.ccn_conc);
  }
  if (p_.mp_physics == 10) {
    check_limit("Morrison", "nz", g.nz, phys::mp_morrison::kMaxLevels);
    if (p_.do_radar_ref != 0)
      throw std::runtime_error("phys.do_radar_ref = 1 with mp_physics = 10 (Morrison's refl10cm_hm) is not ported");
    if (p_.morr_rimed_ice != 0 && p_.morr_rimed_ice != 1) throw std::runtime_error("phys.morr_rimed_ice must be 0 or 1");
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    // phy_init: morr_two_moment_init(morr_rimed_ice), once
    morr_ = phys::mp_morrison::morrison_init<real>(p_.morr_rimed_ice);
    {  // the column arrays' work buffer on the GPU, for step()'s mp_cols
      phys::mp_morrison::morrison_reserve<real>(mp_box(g), g.nz);
    }
  }
  if (p3()) {
    check_limit("P3", "nz", g.nz, phys::mp_p3::kMaxLevels);
    if (p_.do_radar_ref != 0)
      throw std::runtime_error("phys.do_radar_ref = 1 with mp_physics = 50 / 51 (REFD_MAX of P3's REFL_10CM) is not "
                               "ported");
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    refl_10cm = Field3(g, Stagger::M, "refl_10cm");
    th_old = Field3(g, Stagger::M, "th_old");  // WRF state arrays start at 0
    qv_old = Field3(g, Stagger::M, "qv_old");
    vmi3d = Field3(g, Stagger::M, "vmi3d");
    di3d = Field3(g, Stagger::M, "di3d");
    rhopo3d = Field3(g, Stagger::M, "rhopo3d");
    p3t_ = p3_tables(p_.table_dir, p3c_);  // phy_init: p3_init('.', 1, .false., 'WRF')
    phys::mp_p3::p3_reserve<real>(mp_box(g), g.nz);
  }
  if (nssl()) {  // NSSL 2-moment (mp_physics 18 with its defaults; module_mp_nssl_2mom.F)
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    hailnc = Field2(g, Stagger::M, "hailnc");
    hailncv = Field2(g, Stagger::M, "hailncv");
    sr = Field2(g, Stagger::M, "sr");
    refl_10cm = Field3(g, Stagger::M, "refl_10cm");  // compute_radar_ref: always with mp_physics 18
    nssl_zero_ = Field3(g, Stagger::M, "nssl_zero");
    const Range2D mb = mp_box(g);
    const int sx = mb.i0, sy = mb.j0;
    // phy_init: nssl_2mom_init (mp_init's call for mp_physics 18), once per domain; the work space for the worker's
    // rows (step: nssl_->run over mp_own's rows, one thread per row)
    const tile::PatchBox ob = tile::own_box(g);
    const int rows = CPPWRF_STD_MAX(1, CPPWRF_STD_MIN(g.ny - sy, ob.j1) - CPPWRF_STD_MAX(sy, ob.j0));
    nssl_ = std::make_shared<const phys::mp_nssl::NsslScheme<real>>(phys::mp_nssl::NsslConfig{}, g.nx - 2 * sx, g.nz,
                                                                    rows);
  }
  if (god()) {  // Goddard 4-ice (module_mp_gsfcgce_4ice_nuwrf.F): no init routine; phy_init zeroes RE_*_GSFC
    if constexpr (std::is_same_v<real, float>)
      throw std::runtime_error("phys.mp_physics = 7 (Goddard 4-ice) is supported in FP64 only (no real*4 reference)");
    check_limit("Goddard", "nz", g.nz, phys::gsfcgce::kMaxLevels);
    if (p_.grid_id != 1)
      throw std::runtime_error("phys.mp_physics = 7 (Goddard 4-ice) on a nest is not supported (not proven against "
                               "WRF)");
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    hailnc = Field2(g, Stagger::M, "hailnc");
    hailncv = Field2(g, Stagger::M, "hailncv");
    sr = Field2(g, Stagger::M, "sr");
    if (p_.do_radar_ref == 1) refl_10cm = Field3(g, Stagger::M, "refl_10cm");  // saticel_s's dBZ (diagflag)
    re_cloud_gsfc = Field3(g, Stagger::M, "re_cloud_gsfc");
    re_rain_gsfc = Field3(g, Stagger::M, "re_rain_gsfc");
    re_ice_gsfc = Field3(g, Stagger::M, "re_ice_gsfc");
    re_snow_gsfc = Field3(g, Stagger::M, "re_snow_gsfc");
    re_graupel_gsfc = Field3(g, Stagger::M, "re_graupel_gsfc");
    re_hail_gsfc = Field3(g, Stagger::M, "re_hail_gsfc");
    acphysc = Field3(g, Stagger::M, "acphysc");
    acphyse = Field3(g, Stagger::M, "acphyse");
    acphysd = Field3(g, Stagger::M, "acphysd");
    acphyss = Field3(g, Stagger::M, "acphyss");
    acphysm = Field3(g, Stagger::M, "acphysm");
    acphysf = Field3(g, Stagger::M, "acphysf");
    acphys_tot = Field3(g, Stagger::M, "acphys_tot");
    phys_tot = Field3(g, Stagger::M, "phys_tot");
    if (!p_.microp_re) {  // the package's RE_CLOUD / RE_ICE / RE_SNOW (Registry r) without has_reqc: 0 until the copy
      re_cloud = Field3(g, Stagger::M, "re_cloud");
      re_ice = Field3(g, Stagger::M, "re_ice");
      re_snow = Field3(g, Stagger::M, "re_snow");
    }
    god_ = phys::gsfcgce::god_params();
    god_thresh_ = real(phys::gsfcgce::god_thresh_evap(g.dx));
    phys::gsfcgce::gsfcgce_reserve<real>(mp_box(g), g.nz);
  }
  if (fer()) {  // Ferrier-Aligo: phy_init's fer_hires_init (also at a restart, which keeps the F_* of the restart file)
    if constexpr (std::is_same_v<real, float>)
      throw std::runtime_error("phys.mp_physics = 5 (Ferrier-Aligo) is supported in FP64 only (no real*4 reference)");
    check_limit("Ferrier-Aligo", "nz", g.nz, phys::fer::kMaxLevels);
    if (p_.do_radar_ref != 0)
      throw std::runtime_error("phys.do_radar_ref = 1 with mp_physics = 5 is not ported (WRF's microphysics_driver "
                               "computes no REFL_10CM for FER_MP_HIRES)");
    if (p_.grid_id != 1)
      throw std::runtime_error("phys.mp_physics = 5 (Ferrier-Aligo) on a nest is not supported (not proven against "
                               "WRF)");
    f_ice_phy = Field3(g, Stagger::M, "f_ice_phy");
    f_rain_phy = Field3(g, Stagger::M, "f_rain_phy");
    f_rimef_phy = Field3(g, Stagger::M, "f_rimef_phy");
    f_rimef_phy.fill_host([](int, int, int) { return real(1.); });  // F_ICE_PHY, F_RAIN_PHY: 0
    // ETAMPNEW_DATA.expanded_rain of the run directory (REAL*4 or the _DBL file's REAL*8 records: the same values);
    // DTPH = grid%dt (start_em's MPDT = 0)
    const std::string dir = p_.table_dir.empty() ? std::string(".") : p_.table_dir;
    fer_ = phys::fer::fer_init(dir + "/ETAMPNEW_DATA.expanded_rain", g.dt);
    fer_tab_ = Buffer(fer_.tab.size());
    copy_to_dev(fer_tab_.get(), fer_.tab.data(), fer_.tab.size() * sizeof(real));
  }
  if (p_.do_radar_ref == 1 && (p_.mp_physics == 6 || thompson())) refl_10cm = Field3(g, Stagger::M, "refl_10cm");
  if (thompson()) {
    check_limit("Thompson", "nz", g.nz, phys::mp_thompson::kMaxLevels);
    snownc = Field2(g, Stagger::M, "snownc");
    snowncv = Field2(g, Stagger::M, "snowncv");
    graupelnc = Field2(g, Stagger::M, "graupelnc");
    graupelncv = Field2(g, Stagger::M, "graupelncv");
    sr = Field2(g, Stagger::M, "sr");
    if (p_.mp_physics == 28) {  // the input's QNWFA2D / QNIFA2D (real.exe with aer_init_opt 0: zero)
      qnwfa2d = Field2(g, Stagger::M, "qnwfa2d");
      qnifa2d = Field2(g, Stagger::M, "qnifa2d");
    }
    tp_ = thompson_tables(p_.table_dir, p_.force_read_thompson, p_.mp_physics == 28);
    {  // the column arrays' work buffer on the GPU, for step()'s mp_cols
      phys::mp_thompson::thompson_reserve<real>(mp_box(g), g.nz);
    }
    if (p_.do_radar_ref == 1) {  // thompson_init (calc_refl10cm reads only the bins, K_w, PI5, lamda4, m_w_0, m_i_0)
      namespace mt = phys::mp_thompson;
      radar_ = std::make_shared<const phys::radar::RadarDeviceTables<real>>(phys::radar::radar_init<real>(
          real(mt::am_r), real(mt::bm_r), real(mt::mu_r), real(mt::am_s), real(mt::bm_s), real(mt::mu_s),
          real(mt::am_g5), real(mt::bm_g), real(mt::mu_g)));
    }
  }
}

void PhysicsCoupling::step(State& s, const BaseState& b, real dt) {
  if (p_.mp_physics == 0) return;
  if (s.P_QV < 0 || s.P_QC < 0 || s.P_QR < 0) throw std::runtime_error("microphysics needs qv, qc, qr");
  if (p_.mp_physics == 2 && (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0))
    throw std::runtime_error("mp_physics = 2 (Lin) needs qv, qc, qr, qi, qs, qg");
  if (p_.mp_physics == 4 && (s.P_QI < 0 || s.P_QS < 0))
    throw std::runtime_error("mp_physics = 4 (WSM5) needs qv, qc, qr, qi, qs");
  if (p_.mp_physics == 6 && (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0))
    throw std::runtime_error("mp_physics = 6 (WSM6) needs qv, qc, qr, qi, qs, qg");
  if (thompson() && (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0 || s.P_QNI < 0 || s.P_QNR < 0))
    throw std::runtime_error("mp_physics = 8 / 28 (Thompson) needs qv, qc, qr, qi, qs, qg, qni, qnr");
  if (p_.mp_physics == 10 &&
      (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0 || s.P_QNI < 0 || s.P_QNS < 0 || s.P_QNR < 0 || s.P_QNG < 0))
    throw std::runtime_error("mp_physics = 10 (Morrison) needs qv, qc, qr, qi, qs, qg, qni, qns, qnr, qng");
  if (p3() && (s.P_QI < 0 || s.P_QNI < 0 || s.P_QNR < 0 || s.P_QIR < 0 || s.P_QIB < 0 ||
                (p_.mp_physics == 51 && s.P_QNC < 0)))
    throw std::runtime_error("mp_physics = 50 / 51 (P3) needs qv, qc, qr, qi, qni, qnr, qir, qib (51: and qnc)");
  if (nssl() && (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0 || s.P_QH < 0 || s.P_QNDROP < 0 || s.P_QNR < 0 ||
                 s.P_QNI < 0 || s.P_QNS < 0 || s.P_QNG < 0 || s.P_QNH < 0 || s.P_QNN < 0 || s.P_QVOLG < 0 ||
                 s.P_QVOLH < 0))
    throw std::runtime_error("mp_physics = 18 (NSSL) needs qv, qc, qr, qi, qs, qg, qh, qndrop, qnr, qni, qns, qng, "
                             "qnh, qnn, qvolg, qvolh");
  if (p_.mp_physics == 28 && (s.P_QNC < 0 || s.P_QNWFA < 0 || s.P_QNIFA < 0 || s.P_QNBCA < 0))
    throw std::runtime_error("mp_physics = 28 (Thompson aerosol aware) also needs qnc, qnwfa, qnifa, qnbca");
  if (p_.mp_physics == 14 && (s.P_QI < 0 || s.P_QS < 0 || s.P_QNN < 0 || s.P_QNC < 0 || s.P_QNR < 0))
    throw std::runtime_error("mp_physics = 14 (WDM5) needs qv, qc, qr, qi, qs, qnn, qnc, qnr");
  if (p_.mp_physics == 16 && (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0 || s.P_QNN < 0 || s.P_QNC < 0 || s.P_QNR < 0))
    throw std::runtime_error("mp_physics = 16 (WDM6) needs qv, qc, qr, qi, qs, qg, qnn, qnc, qnr");
  if (god() && (s.P_QI < 0 || s.P_QS < 0 || s.P_QG < 0 || s.P_QH < 0))
    throw std::runtime_error("mp_physics = 7 (Goddard 4-ice) needs qv, qc, qr, qi, qs, qg, qh");
  if (god() && xland_ == nullptr)
    throw std::runtime_error("mp_physics = 7 (Goddard 4-ice) needs the land mask XLAND of the column physics");
  if (fer() && (s.P_QI < 0 || s.P_QT < 0))
    throw std::runtime_error("mp_physics = 5 (Ferrier-Aligo) needs qv, qc, qr, qi and the scalar qt");
  if (p_.mp_physics == 16 && xland_ == nullptr)
    throw std::runtime_error("mp_physics = 16 (WDM6) needs the land mask XLAND of the column physics");
  const Grid& g = g_;
  Field3& qv = s.q_2[s.P_QV];
  // solve_em calls moist_physics_prep_em and moist_physics_finish_em on the tile without the spec zone (sz) in x
  // (unless periodic_x) and y (solve_em.F:3780-3800, 4345-4355); their i loop is also libmvec's lane order. The spec
  // zone's th_phy, h_diabatic, qv_diabatic, qc_diabatic keep their values: h_diabatic there enters
  // small_step_finish's last stage and the stage's calc_p_rho_phi on the whole tile (a moved nest's strip and edge
  // hold shifted or interpolated values there; a nest that does not move keeps its initial 0)
  const Range2D mp_cols = mp_box(g);  // the same box for the prep, the microphysics and the finish
  const int pi0 = mp_cols.i0;
  const Range3D mp_tile{mp_cols.i0, mp_cols.i1, mp_cols.j0, mp_cols.j1, 0, g.nz};
  parallel_for(mp_tile, KPrep{s.t_2.cview(), qv.cview(), s.ph_2.cview(), s.al.cview(), s.p.cview(),
                                     b.phb.view(), b.alb.view(), b.pb.view(), th_phy.view(), s.h_diabatic.view(),
                                     qv_diabatic.view(), rho.view(), pii.view(), z.view(), dz8w.view(), p_phy.view(), pi0, mp_cols.i1 - pi0});
  if (s.P_QC >= 0) parallel_for(mp_tile, KSaveQc{s.q_2[s.P_QC].cview(), qc_diabatic.view()});
  if (want_p8w) {
    if (!p8w_mp.base()) p8w_mp = Field3(g, Stagger::W, "p8w_mp");
    column_for(Range2D{mp_cols.i0, mp_cols.i1, mp_cols.j0, mp_cols.j1},
               KPrepP8w{s.ph_2.cview(), z.cview(), p_phy.cview(), b.phb.view(), b.fnm.view(), b.fnp.view(),
                        p8w_mp.view(), g.nz, pi0, mp_cols.i1 - pi0});
  }
  namespace pc = phys::cst;
  // microphysics_driver: with specified boundaries the spec zone is skipped (sz = spec_zone): mp_cols above
  const int sx = mp_cols.i0, sy = mp_cols.j0;
  // the worker's columns of mp_cols (wsm6_stages' work arrays are indexed from the range's first column)
  const tile::PatchBox mp_ob = tile::own_box(g);
  const Range2D mp_own{CPPWRF_STD_MAX(sx, mp_ob.i0), CPPWRF_STD_MIN(g.nx - sx, mp_ob.i1), CPPWRF_STD_MAX(sy, mp_ob.j0),
                       CPPWRF_STD_MIN(g.ny - sy, mp_ob.j1)};
  // solve_em.F:3852: grid%sr = 0. over the whole array (ims:ime, jms:jme) before microphysics_driver, for every
  // mp_physics /= 0 (the schemes with SR then set it on the tile without the spec zone; the spec zone of a moved
  // nest would otherwise keep the shifted values; Kessler leaves it 0, a resumed run's SR from wrfrst included)
  if (Field2* gsr = grid_sr(); gsr && gsr->layout().total > 0) {
    const View2<real> v = gsr->view();
    const Layout& L = gsr->layout();
    const tile::Whole whole;  // every point of the allocation, the halo too
    parallel_for(Range3D{L.wi0, L.wi1, L.wj0, L.wj1, 0, 1}, [=] CPPWRF_HD(int i, int j, int) { v(i, j) = real(0); });
  }
  if (p_.mp_physics == 2) {
    // debug (CPPWRF_VM_DUMP): Lin inputs and outputs, for a replay through WRF's lin_et_al
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &s.q_2[s.P_QG], &rho, &pii, &p_phy, &z, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
    auto lin = [&](auto nl) {
      column_for(mp_cols, phys::lin::LinKernel<real, decltype(nl)::value>{
                              lin_, dt, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                              s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(), rho.cview(),
                              pii.cview(), p_phy.cview(), z.cview(), dz8w.cview(), b.ht.view(), rainnc.view(),
                              rainncv.view(), snownc.view(), snowncv.view(), graupelnc.view(), graupelncv.view(),
                              sr.view()});
    };
    if (g.nz <= 48) lin(std::integral_constant<int, 48>{});
    else if (g.nz <= 64) lin(std::integral_constant<int, 64>{});
    else lin(std::integral_constant<int, phys::lin::kMaxLevels>{});
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &s.q_2[s.P_QG]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
  } else if (p_.mp_physics == 4) {
    // debug (CPPWRF_VM_DUMP): WSM5 inputs and outputs, for a replay through WRF's wsm5
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS], &rho,
                                 &pii, &p_phy, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &sr});
    // the lanes of WRF's vectorised i loops: its..ite = mp_cols.i0 .. mp_cols.i1 - 1 (as Kessler)
    auto wsm5 = [&](auto nl) {
      column_for(mp_cols, phys::wsm5::Wsm5Kernel<real, decltype(nl)::value>{
                              w5_, dt, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                              s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), rho.cview(), pii.cview(), p_phy.cview(),
                              dz8w.cview(), rainnc.view(), rainncv.view(), snownc.view(), snowncv.view(), sr.view(),
                              mp_cols.i0, mp_cols.i1 - mp_cols.i0});
    };
    if (g.nz <= 48) wsm5(std::integral_constant<int, 48>{});
    else if (g.nz <= 64) wsm5(std::integral_constant<int, 64>{});
    else wsm5(std::integral_constant<int, phys::wsm5::kMaxLevels>{});
    if (p_.microp_re)  // effectRad_wsm5: the statements and constants of WSM6's (module_mp_wsm5.F:1903)
      parallel_for(Range3D{mp_cols.i0, mp_cols.i1, mp_cols.j0, mp_cols.j1, 0, g.nz},
                   phys::wsm6::Wsm6EffRadKernel<real>{
                       w5_.pidnc, w5_.pidn0s, real(w5_.alpha), real(w5_.n0s), real(w5_.n0smax), w5_.t0c, w5_.qmin,
                       real(2.49E-6), real(4.99E-6), real(9.99E-6), real(50.E-6), real(125.E-6), real(999.E-6),
                       th_phy.cview(), pii.cview(), s.q_2[s.P_QC].cview(), s.q_2[s.P_QI].cview(),
                       s.q_2[s.P_QS].cview(), rho.cview(), re_cloud.view(), re_ice.view(), re_snow.view()});
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &sr});
  } else if (p_.mp_physics == 3) {
    // debug (CPPWRF_VM_DUMP): WSM3 inputs and outputs (qc = WRF's qci, qr = qrs), for a replay through WRF's wsm3
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.w_2, &rho, &pii, &p_phy, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &sr});
    auto wsm3 = [&](auto nl) {
      column_for(mp_cols, phys::wsm3::Wsm3Kernel<real, decltype(nl)::value>{
                              w5_, dt, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                              s.w_2.cview(), rho.cview(), pii.cview(), p_phy.cview(), dz8w.cview(), rainnc.view(),
                              rainncv.view(), snownc.view(), snowncv.view(), sr.view(),
                              p_.microp_re ? re_cloud.view() : View3<real>{},
                              p_.microp_re ? re_ice.view() : View3<real>{},
                              p_.microp_re ? re_snow.view() : View3<real>{}, mp_cols.i0, mp_cols.i1 - mp_cols.i0});
    };
    if (g.nz <= 48) wsm3(std::integral_constant<int, 48>{});
    else if (g.nz <= 64) wsm3(std::integral_constant<int, 64>{});
    else wsm3(std::integral_constant<int, phys::wsm3::kMaxLevels>{});
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &sr});
  } else if (p_.mp_physics == 6) {
    // debug (CPPWRF_VM_DUMP): WSM6 inputs and outputs, for a replay through WRF's mp_wsm6
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &s.q_2[s.P_QG], &rho, &pii, &p_phy, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
    // the column arrays sized to the next tier above nz (CUDA reserves a kernel's stack frame for every resident
    // thread of the GPU: FP64 49 KB per thread with 128 levels, 19 KB with 48)
    auto wsm6 = [&](auto nl) {
#if defined(CPPWRF_SPLIT_PATHS)  // the level loops in parallel, the sedimentation per column (wsm6.hpp)
      phys::wsm6::wsm6_stages<real, decltype(nl)::value>(
          wp_, dt, g.nz, mp_own, wsm6_work_.get(), th_phy.view(), qv.view(), s.q_2[s.P_QC].view(),
          s.q_2[s.P_QR].view(), s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(), rho.cview(),
          pii.cview(), p_phy.cview(), dz8w.cview(), rainnc.view(), rainncv.view(), snownc.view(), snowncv.view(),
          graupelnc.view(), graupelncv.view(), sr.view());
#else
      column_for(mp_cols, phys::wsm6::Wsm6Kernel<real, decltype(nl)::value>{
                              wp_, dt, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                              s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(), rho.cview(),
                              pii.cview(), p_phy.cview(), dz8w.cview(), rainnc.view(), rainncv.view(), snownc.view(),
                              snowncv.view(), graupelnc.view(), graupelncv.view(), sr.view()});
#endif
    };
    if (g.nz <= 48) wsm6(std::integral_constant<int, 48>{});
    else if (g.nz <= 64) wsm6(std::integral_constant<int, 64>{});
    else wsm6(std::integral_constant<int, phys::wsm6::kMaxLevels>{});
    if (p_.microp_re)
      parallel_for(Range3D{mp_cols.i0, mp_cols.i1, mp_cols.j0, mp_cols.j1, 0, g.nz},
                   phys::wsm6::Wsm6EffRadKernel<real>{
                       wp_.pidnc, wp_.pidn0s, wp_.alpha, wp_.n0s, wp_.n0smax, wp_.t0c, wp_.qmin, real(2.49E-6),
                       real(4.99E-6), real(9.99E-6), real(50.E-6), real(125.E-6), real(999.E-6), th_phy.cview(),
                       pii.cview(), s.q_2[s.P_QC].cview(), s.q_2[s.P_QI].cview(), s.q_2[s.P_QS].cview(), rho.cview(),
                       re_cloud.view(), re_ice.view(), re_snow.view()});
    if (radar_ && diagflag) {  // module_mp_wsm6.F: refl10cm_wsm6 after the scheme (diagflag, do_radar_ref = 1)
      auto refl = [&](auto nl) {
        column_for(mp_cols, phys::wsm6::Wsm6ReflKernel<real, decltype(nl)::value>{
                                radar_->get(), wp_.n0r, wp_.n0s, wp_.n0smax, wp_.alpha, wp_.n0g, wp_.pi, g.nz,
                                th_phy.cview(), pii.cview(), p_phy.cview(), qv.cview(), s.q_2[s.P_QR].cview(),
                                s.q_2[s.P_QS].cview(), s.q_2[s.P_QG].cview(), refl_10cm.view()});
      };
      if (g.nz <= 48) refl(std::integral_constant<int, 48>{});
      else refl(std::integral_constant<int, phys::wsm6::kMaxLevels>{});
    }
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &s.q_2[s.P_QG]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
  } else if (thompson()) {
    // debug (CPPWRF_VM_DUMP): Thompson inputs and outputs, for a replay through WRF's mp_gt_driver
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &s.q_2[s.P_QG], &s.q_2[s.P_QNI], &s.q_2[s.P_QNR], &pii, &p_phy, &s.w_2, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
    phys::mp_thompson::ThompsonAeroFields<real> aero{};
    if (p_.mp_physics == 28)
      aero = {s.q_2[s.P_QNC].view(), s.q_2[s.P_QNWFA].view(), s.q_2[s.P_QNIFA].view(), s.q_2[s.P_QNBCA].view(),
              qnwfa2d.cview(), qnifa2d.cview()};
    phys::mp_thompson::run_thompson<real>(
        th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
        s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(),
        s.q_2[s.P_QNI].view(), s.q_2[s.P_QNR].view(), pii.cview(), p_phy.cview(),
        s.w_2.cview(), dz8w.cview(), rainnc.view(), rainncv.view(), snownc.view(),
        snowncv.view(), graupelnc.view(), graupelncv.view(), sr.view(),
        dt, mp_cols, g.nz, tp_->view(), p_.microp_re ? re_cloud.view() : View3<real>{},
        p_.microp_re ? re_ice.view() : View3<real>{}, p_.microp_re ? re_snow.view() : View3<real>{},
        p_.mp_physics == 28 ? &aero : nullptr, radar_ && diagflag ? refl_10cm.view() : View3<real>{},
        radar_ ? radar_->get() : nullptr);
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &s.q_2[s.P_QG], &s.q_2[s.P_QNI], &s.q_2[s.P_QNR]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
  } else if (wdm()) {
    ++itimestep;  // solve_em: grid%itimestep (1 at the first step of a cold start)
    Field3 &qnn = s.q_2[s.P_QNN], &qnc = s.q_2[s.P_QNC], &qnr = s.q_2[s.P_QNR];
    // wdm6 / wdm5: nn = ccn0 on the whole memory range first (the mass points here; the halo exchange below fills the rest)
    if (itimestep == 1) parallel_for(g.mass_cells(), KSetConst{qnn.view(), wd6_.ccn0});
    // debug (CPPWRF_VM_DUMP): WDM6 / WDM5 inputs and outputs, for a replay through WRF's wdm6 / wdm5 (WDM5: qs in
    // the qg slot)
    Field3& qg_or_qs = p_.mp_physics == 14 ? s.q_2[s.P_QS] : s.q_2[s.P_QG];
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &qg_or_qs, &qnn, &qnc, &qnr, &rho, &pii, &p_phy, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
    // the lanes of WRF's vectorised i loop: its..ite = mp_cols.i0 .. mp_cols.i1 - 1 (as Kessler)
    auto wdm6 = [&](auto nl) {
      column_for(mp_cols, phys::wdm6::Wdm6Kernel<real, decltype(nl)::value>{
                              wd6_, dt, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                              s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(), qnn.view(),
                              qnc.view(), qnr.view(), rho.cview(), pii.cview(), p_phy.cview(), dz8w.cview(),
                              xland_->cview(), rainnc.view(), rainncv.view(), snownc.view(), snowncv.view(),
                              graupelnc.view(), graupelncv.view(), sr.view(), mp_cols.i0, mp_cols.i1 - mp_cols.i0});
    };
    auto wdm5 = [&](auto nl) {
      column_for(mp_cols, phys::wdm5::Wdm5Kernel<real, decltype(nl)::value>{
                              wd6_, dt, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                              s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), qnn.view(), qnc.view(), qnr.view(),
                              rho.cview(), pii.cview(), p_phy.cview(), dz8w.cview(), rainnc.view(), rainncv.view(),
                              snownc.view(), snowncv.view(), sr.view(), mp_cols.i0, mp_cols.i1 - mp_cols.i0});
    };
    if (p_.mp_physics == 14) {
      if (g.nz <= 48) wdm5(std::integral_constant<int, 48>{});
      else if (g.nz <= 64) wdm5(std::integral_constant<int, 64>{});
      else wdm5(std::integral_constant<int, phys::wdm6::kMaxLevels>{});
    } else {
      if (g.nz <= 48) wdm6(std::integral_constant<int, 48>{});
      else if (g.nz <= 64) wdm6(std::integral_constant<int, 64>{});
      else wdm6(std::integral_constant<int, phys::wdm6::kMaxLevels>{});
    }
    if (p_.microp_re)  // effectRad_wdm6 / _wdm5 (the same) with their caps (RE_QC_BG, RE_QI_BG, RE_QS_BG and 50 / 125 / 999 microns)
      parallel_for(Range3D{mp_cols.i0, mp_cols.i1, mp_cols.j0, mp_cols.j1, 0, g.nz},
                   phys::wdm6::WdmEffRadKernel<real>{
                       wd6_.pidnc, wd6_.pidn0s, real(wd6_.alpha), real(wd6_.n0s), real(wd6_.n0smax), wd6_.t0c,
                       wd6_.qmin, phys::wsm6::rgmma_calc(real(5. / 3.)), real(2.49E-6), real(4.99E-6),
                       real(9.99E-6), th_phy.cview(), pii.cview(), s.q_2[s.P_QC].cview(), qnc.cview(),
                       s.q_2[s.P_QI].cview(), s.q_2[s.P_QS].cview(), rho.cview(), re_cloud.view(), re_ice.view(),
                       re_snow.view()});
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &qg_or_qs, &qnn, &qnc, &qnr},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
  } else if (p_.mp_physics == 10) {
    // debug (CPPWRF_VM_DUMP): Morrison inputs and outputs, for a replay through WRF's mp_morr_two_moment
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &s.q_2[s.P_QG], &s.q_2[s.P_QNI], &s.q_2[s.P_QNS], &s.q_2[s.P_QNR], &s.q_2[s.P_QNG],
                                 &pii, &p_phy, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
    const bool cu = cu_qr_ && cu_qs_ && cu_qi_;
    phys::mp_morrison::run_morrison<real>(
        morr_, dt, mp_cols, g.nz, th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
        s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(), s.q_2[s.P_QNI].view(),
        s.q_2[s.P_QNS].view(), s.q_2[s.P_QNR].view(), s.q_2[s.P_QNG].view(), pii.cview(), p_phy.cview(),
        dz8w.cview(), cu ? cu_qr_->cview() : View3<const real>{}, cu ? cu_qs_->cview() : View3<const real>{},
        cu ? cu_qi_->cview() : View3<const real>{}, rainnc.view(), rainncv.view(), snownc.view(), snowncv.view(),
        graupelnc.view(), graupelncv.view(), sr.view());
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &s.q_2[s.P_QG], &s.q_2[s.P_QNI], &s.q_2[s.P_QNS], &s.q_2[s.P_QNR],
                                  &s.q_2[s.P_QNG]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr});
  } else if (p3()) {
    ++itimestep;  // solve_em: grid%itimestep (P3_MAIN's it; 1 at the first step of a cold start)
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QNI],
                                 &s.q_2[s.P_QNR], &s.q_2[s.P_QIR], &s.q_2[s.P_QIB], &th_old, &qv_old, &p_phy, &dz8w},
                 {&rainnc, &rainncv, &snownc, &snowncv, &sr});
    const bool nc = p_.mp_physics == 51;
    phys::mp_p3::run_p3<real>(p3c_, p3t_->second, dt, int(itimestep), nc, mp_cols, g.nz, th_phy.view(), qv.view(),
                              s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(), s.q_2[s.P_QNR].view(),
                              s.q_2[s.P_QI].view(), s.q_2[s.P_QNI].view(), s.q_2[s.P_QIR].view(),
                              s.q_2[s.P_QIB].view(), nc ? s.q_2[s.P_QNC].view() : View3<real>{}, th_old.view(),
                              qv_old.view(), p_phy.cview(), dz8w.cview(), refl_10cm.view(), re_cloud.view(),
                              re_ice.view(), vmi3d.view(), di3d.view(), rhopo3d.view(), rainnc.view(),
                              rainncv.view(), sr.view(), snownc.view(), snowncv.view());
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QNI],
                                  &s.q_2[s.P_QNR], &s.q_2[s.P_QIR], &s.q_2[s.P_QIB]},
                 {&rainnc, &rainncv, &snownc, &snowncv, &sr});
  } else if (nssl()) {
    ++itimestep;  // solve_em: grid%itimestep (nssl_2mom_driver's itimestep; 1 at the first step of a cold start)
    // one row of WRF's tile per call of the row kernel: the i-range is the tile's (the whole domain without the
    // spec zone); a decomposition in x would change the gather batches (not ported)
    if (mp_own.i0 != mp_cols.i0 || mp_own.i1 != mp_cols.i1)
      throw std::runtime_error("mp_physics = 18 (NSSL) with a domain decomposition in x is not ported");
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &s.q_2[s.P_QG], &s.q_2[s.P_QH], &s.q_2[s.P_QNDROP], &s.q_2[s.P_QNR],
                                 &s.q_2[s.P_QNI], &s.q_2[s.P_QNS], &s.q_2[s.P_QNG], &s.q_2[s.P_QNH],
                                 &s.q_2[s.P_QNN], &s.q_2[s.P_QVOLG], &s.q_2[s.P_QVOLH], &pii, &p_phy, &s.w_2,
                                 &dz8w, &rho},
                 {&rainnc, &rainncv, &snownc, &snowncv, &hailnc, &hailncv, &graupelnc, &graupelncv, &sr});
    phys::mp_nssl::NsslRowArgs<real> A{};
    A.its = mp_cols.i0;
    A.ite = mp_cols.i1 - 1;
    A.nz = g.nz;
    A.itimestep = int(itimestep);
    A.diagflag = diagflag;
    A.ke_diag = diag_full ? g.nz : 1;  // solve_em: kms, or min(k_end, kde-1) at a history step
    A.dtp = dt;
    A.flag_ccn = true;  // F_QNN (nssl_ccn_on = 1)
    A.cu_used = p_.cu_used;
    A.has_reqc = A.has_reqi = A.has_reqs = p_.microp_re ? 1 : 0;
    A.nssl_ssat_output = 0;
    A.do_dbz = true;
    A.th = th_phy.view(); A.qv = qv.view(); A.qc = s.q_2[s.P_QC].view(); A.qr = s.q_2[s.P_QR].view();
    A.qi = s.q_2[s.P_QI].view(); A.qs = s.q_2[s.P_QS].view(); A.qh = s.q_2[s.P_QG].view();
    A.qhl = s.q_2[s.P_QH].view();
    A.ccw = s.q_2[s.P_QNDROP].view(); A.crw = s.q_2[s.P_QNR].view(); A.cci = s.q_2[s.P_QNI].view();
    A.csw = s.q_2[s.P_QNS].view(); A.chw = s.q_2[s.P_QNG].view(); A.chl = s.q_2[s.P_QNH].view();
    A.vhw = s.q_2[s.P_QVOLG].view(); A.vhl = s.q_2[s.P_QVOLH].view(); A.cn = s.q_2[s.P_QNN].view();
    A.pii = pii.cview(); A.p = p_phy.cview(); A.w = s.w_2.cview(); A.dz = dz8w.cview(); A.dn = rho.cview();
    A.qrcuten = cu_qr_ ? cu_qr_->cview() : nssl_zero_.cview();
    A.qscuten = cu_qs_ ? cu_qs_->cview() : nssl_zero_.cview();
    A.qicuten = cu_qi_ ? cu_qi_->cview() : nssl_zero_.cview();
    A.qccuten = cu_qc_ ? cu_qc_->cview() : nssl_zero_.cview();
    A.rainnc = rainnc.view(); A.rainncv = rainncv.view(); A.snownc = snownc.view(); A.snowncv = snowncv.view();
    A.hailnc = hailnc.view(); A.hailncv = hailncv.view(); A.grplnc = graupelnc.view();
    A.grplncv = graupelncv.view(); A.sr = sr.view();
    A.dbz = refl_10cm.view();
    if (p_.microp_re) {
      A.re_cloud = re_cloud.view(); A.re_ice = re_ice.view(); A.re_snow = re_snow.view();
    }
    nssl_->run(A, mp_own.j0, mp_own.j1);  // the worker's rows (a decomposition in y: its patch's)
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &s.q_2[s.P_QG], &s.q_2[s.P_QH], &s.q_2[s.P_QNDROP], &s.q_2[s.P_QNR],
                                  &s.q_2[s.P_QNI], &s.q_2[s.P_QNS], &s.q_2[s.P_QNG], &s.q_2[s.P_QNH],
                                  &s.q_2[s.P_QNN], &s.q_2[s.P_QVOLG], &s.q_2[s.P_QVOLH], &refl_10cm},
                 {&rainnc, &rainncv, &snownc, &snowncv, &hailnc, &hailncv, &graupelnc, &graupelncv, &sr});
  } else if (god()) {
    ++itimestep;  // solve_em: grid%itimestep (saticel_s zeroes ACPHYS* at itimestep 1)
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                 &s.q_2[s.P_QG], &s.q_2[s.P_QH], &rho, &pii, &p_phy, &z, &dz8w, &s.w_2},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &hailnc, &hailncv, &sr});
    namespace gd = phys::gsfcgce;
    gd::run_gsfcgce<real>(god_, dt, god_thresh_, itimestep, p_.do_radar_ref == 1 && diagflag, mp_cols, g.nz,
                          th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                          s.q_2[s.P_QI].view(), s.q_2[s.P_QS].view(), s.q_2[s.P_QG].view(), s.q_2[s.P_QH].view(),
                          rho.cview(), pii.cview(), p_phy.cview(), z.cview(), dz8w.cview(), s.w_2.cview(),
                          b.ht.view(), xland_->cview(), rainnc.view(), rainncv.view(), snownc.view(),
                          snowncv.view(), graupelnc.view(), graupelncv.view(), hailnc.view(), hailncv.view(),
                          sr.view(), re_cloud_gsfc.view(), re_rain_gsfc.view(), re_ice_gsfc.view(),
                          re_snow_gsfc.view(), re_graupel_gsfc.view(), re_hail_gsfc.view(), acphysc.view(),
                          acphyse.view(), acphysd.view(), acphyss.view(), acphysm.view(), acphysf.view(),
                          acphys_tot.view(), phys_tot.view(),
                          refl_10cm.layout().total > 0 ? refl_10cm.view() : View3<real>{});
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QS],
                                  &s.q_2[s.P_QG], &s.q_2[s.P_QH], &re_cloud_gsfc, &acphys_tot, &phys_tot},
                 {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &hailnc, &hailncv, &sr});
  } else if (fer()) {
    // FER_HIRES (module_microphysics_driver.F:2875-2906): SR into the grid's sr (the suite's), QT recomputed from
    // QC + QR + QI and written back; RAINNC / RAINNCV
    Field2* gsr = grid_sr();
    if (!gsr || gsr->layout().total == 0)
      throw std::runtime_error("mp_physics = 5 (Ferrier-Aligo) needs the column physics suite's SR");
    vmdump::dump("vm_mp_in", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &f_ice_phy,
                                 &f_rain_phy, &f_rimef_phy, &rho, &pii, &p_phy, &dz8w},
                 {&rainnc, &rainncv});
    namespace fr = phys::fer;
    const fr::FerParams fc = fr::fer_step_params(fer_, double(dt));
    auto ferk = [&](auto nl) {
      column_for(mp_cols, fr::FerKernel<decltype(nl)::value>{
                              fc, fr::FerTab{fer_tab_.get()}, dt, g.nz, p_.grid_id, th_phy.view(), qv.view(),
                              s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(), s.q_2[s.P_QI].view(), s.q_2[s.P_QT].view(),
                              f_ice_phy.view(), f_rain_phy.view(), f_rimef_phy.view(), rho.cview(), pii.cview(),
                              p_phy.cview(), dz8w.cview(), rainnc.view(), rainncv.view(), gsr->view()});
    };
    if (g.nz <= 48) ferk(std::integral_constant<int, 48>{});
    else if (g.nz <= 64) ferk(std::integral_constant<int, 64>{});
    else ferk(std::integral_constant<int, fr::kMaxLevels>{});
    vmdump::dump("vm_mp_out", 1, {&th_phy, &qv, &s.q_2[s.P_QC], &s.q_2[s.P_QR], &s.q_2[s.P_QI], &s.q_2[s.P_QT],
                                  &f_ice_phy, &f_rain_phy, &f_rimef_phy},
                 {&rainnc, &rainncv, gsr});
  } else {
    column_for(mp_cols,
               phys::kessler::KesslerKernel{th_phy.view(), qv.view(), s.q_2[s.P_QC].view(), s.q_2[s.P_QR].view(),
                                            rho.cview(), pii.cview(), dz8w.cview(), z.cview(), rainnc.view(),
                                            rainncv.view(), dt, real(pc::xlv), real(pc::cp), real(pc::ep_2),
                                            real(pc::svp1), real(pc::svp2), real(pc::svp3), real(pc::svpt0),
                                            real(pc::rhowater), g.nz, mp_cols.i0, mp_cols.i1 - mp_cols.i0});
  }
  parallel_for(mp_tile, KFinish{s.t_2.view(), s.h_diabatic.view(), th_phy.cview(), qv.cview(),
                                       qv_diabatic.view(), s.P_QC >= 0 ? s.q_2[s.P_QC].cview() : qv.cview(),
                                       qc_diabatic.view(), dt, p_.mp_tend_lim, s.P_QC >= 0});
  std::vector<Field3*> fs{&s.t_2, &s.h_diabatic};
  for (int n = 0; n < s.n_moist; ++n) fs.push_back(&s.q_2[n]);
  for (int n : {s.P_QNI, s.P_QNS, s.P_QNR, s.P_QNG, s.P_QNC, s.P_QNWFA, s.P_QNIFA, s.P_QNBCA, s.P_QIR, s.P_QIB,
                s.P_QNDROP, s.P_QNH, s.P_QNN, s.P_QVOLG, s.P_QVOLH, s.P_QT})
    if (n >= 0) fs.push_back(&s.q_2[n]);
  fill_halos(fs, g);
}

// module_mp_thompson.F thompson_init (is_aerosol_aware, wif_input_opt /= 2), on the host as a setup step. hgt is
// start_em's z_at_q = (ph_2 + phb)/g at the w levels k = 1..kde of the whole patch; the profile loops k = 2..kte
// (kte = kde) are vectorised by gfortran (libmvec exp in pairs from k = 2); C++ k = Fortran k - 1, the level kde
// (WRF's unused top memory level) is only a lane of that loop.
void PhysicsCoupling::init_aerosols(State& s, const BaseState& b) {
  if (p_.mp_physics != 28) return;
  const Grid& g = g_;
  const int nz = g.nz;
  std::vector<real> ph, phb, nw, w2d;
  s.ph_2.download(ph);
  b.phb.download(phb);
  const Layout &LW = s.ph_2.layout(), &LB = b.phb.layout(), &LM = s.q_2[s.P_QNWFA].layout();
  const Layout& L2 = qnwfa2d.layout();
  auto hgt = [&](int i, int k, int j) {
    return (double(ph[LW.index(i, j, k)]) + double(phb[LB.index(i, j, k)])) / cst::g;
  };
  // log(naCCN1/naCCN0), log(naIN1/naIN0): constants that gfortran folds correctly rounded
  const double lccn = double(logl((long double)(phys::mp_thompson::naCCN1 / phys::mp_thompson::naCCN0)));
  const double lin = double(logl((long double)(phys::mp_thompson::naIN1 / phys::mp_thompson::naIN0)));
  auto profile = [&](int n, double na0, double na1, double lna, bool emission) {
    Field3& f = s.q_2[n];
    f.download(nw);
    // a decomposed run: the points the worker holds (the host loops below), the maximum over the workers
    double max_test = -std::numeric_limits<double>::infinity();
    for (int k = 0; k < nz; ++k)  // MAXVAL(nwfa(its:ite-1,:,jts:jte-1)): every mass point (WRF's kde level is 0)
      for (int j = LM.j0(); j < LM.j1(); ++j)
        for (int i = LM.i0(); i < LM.i1(); ++i) max_test = CPPWRF_STD_MAX(max_test, double(nw[LM.index(i, j, k)]));
    max_test = tile::max(max_test);
    if (!(max_test < phys::mp_thompson::eps_val)) return;
    if (emission) qnwfa2d.download(w2d);
    for (int j = LM.j0(); j < LM.j1(); ++j)
      for (int i = LM.i0(); i < LM.i1(); ++i) {
        const double h1 = hgt(i, 0, j);
        double h_01;
        if (h1 <= 1000.0) h_01 = 0.8;
        else if (h1 >= 2500.0) h_01 = 0.01;
        else h_01 = 0.8 * libm::cos(h1 * 0.001 - 1.0);
        const double ni3 = -1.0 * lna / h_01;
        nw[LM.index(i, j, 0)] = real(na1 + na0 * libm::exp(-((hgt(i, 1, j) - h1) / 1000.) * ni3));
        if (emission) {
          const double z1 = hgt(i, 1, j) - h1;
          w2d[L2.index(i, j, 0)] = real(double(nw[LM.index(i, j, 0)]) * 0.000196 * (50. / z1));
        }
        for (int k = 1; k <= nz; ++k) {  // Fortran k = 2..kde
          const double v = na1 + na0 * vm::exp(-((hgt(i, k, j) - h1) / 1000.) * ni3, k - 1, nz);
          if (k < nz) nw[LM.index(i, j, k)] = real(v);
        }
      }
    f.fill_host([&](int i, int j, int k) { return nw[LM.index(i, j, k)]; });
    fill_halo(f, g);
    s.q_1[n].copy_from(f);
    if (emission) qnwfa2d.fill_host([&](int i, int j, int) { return w2d[L2.index(i, j, 0)]; });
  };
  // the real*4 build: hgt, h_01, the decay and the profile in REAL (g = 9.81 REAL), -1.0*ALOG(na1/na0) folded to
  // REAL constants, scalar cosf / expf at level 1 and libmvec expf (4 lanes from k = 2) in the k loop
  auto profile_f = [&](int n, float na0, float na1, float lna, bool emission) {
    Field3& f = s.q_2[n];
    f.download(nw);
    float max_test = -std::numeric_limits<float>::infinity();
    for (int k = 0; k < nz; ++k)
      for (int j = LM.j0(); j < LM.j1(); ++j)
        for (int i = LM.i0(); i < LM.i1(); ++i) max_test = CPPWRF_STD_MAX(max_test, float(nw[LM.index(i, j, k)]));
    max_test = float(tile::max(double(max_test)));
    if (!(max_test < float(phys::mp_thompson::eps_val))) return;
    if (emission) qnwfa2d.download(w2d);
    const float gf = float(cst::g);
    auto hgtf = [&](int i, int k, int j) {
      return (float(ph[LW.index(i, j, k)]) + float(phb[LB.index(i, j, k)])) / gf;
    };
    for (int j = LM.j0(); j < LM.j1(); ++j)
      for (int i = LM.i0(); i < LM.i1(); ++i) {
        const float h1 = hgtf(i, 0, j);
        float h_01;
        if (h1 <= 1000.0f) h_01 = 0.8f;
        else if (h1 >= 2500.0f) h_01 = 0.01f;
        else h_01 = 0.8f * libm::cos(h1 * 0.001f - 1.0f);
        const float ni3 = lna / h_01;
        const float v1 = na1 + na0 * libm::exp(-((hgtf(i, 1, j) - h1) / 1000.f) * ni3);
        nw[LM.index(i, j, 0)] = real(v1);
        if (emission) {
          const float z1 = hgtf(i, 1, j) - h1;
          w2d[L2.index(i, j, 0)] = real(v1 * 0.000196f * (50.f / z1));
        }
        for (int k = 1; k <= nz; ++k) {  // Fortran k = 2..kde
          const float v = na1 + na0 * vm::exp(real(-((hgtf(i, k, j) - h1) / 1000.f) * ni3), k - 1, nz);
          if (k < nz) nw[LM.index(i, j, k)] = real(v);
        }
      }
    f.fill_host([&](int i, int j, int k) { return nw[LM.index(i, j, k)]; });
    fill_halo(f, g);
    s.q_1[n].copy_from(f);
    if (emission) qnwfa2d.fill_host([&](int i, int j, int) { return w2d[L2.index(i, j, 0)]; });
  };
  if constexpr (sizeof(real) == 4) {
    // -1.0*ALOG(naCCN1/naCCN0), -1.0*ALOG(naIN1/naIN0) as gfortran folds them in REAL
    profile_f(s.P_QNWFA, float(phys::mp_thompson::naCCN0), float(phys::mp_thompson::naCCN1), 0x1.cab0c0p+0f, true);
    profile_f(s.P_QNIFA, float(phys::mp_thompson::naIN0), float(phys::mp_thompson::naIN1), 0x1.193ea8p+0f, false);
    (void)profile; (void)lccn; (void)lin;
    return;
  }
  profile(s.P_QNWFA, phys::mp_thompson::naCCN0, phys::mp_thompson::naCCN1, lccn, true);
  profile(s.P_QNIFA, phys::mp_thompson::naIN0, phys::mp_thompson::naIN1, lin, false);
}

void PhysicsCoupling::god_radii() {
  if (!god()) return;
  // radiation_driver (module_radiation_driver.F:1140-1156): every point of the tile, k = kts..kte
  const View3<const real> rc = re_cloud_gsfc.cview(), ri = re_ice_gsfc.cview(), rs = re_snow_gsfc.cview();
  const View3<real> dc = re_cloud.view(), di = re_ice.view(), ds = re_snow.view();
  parallel_for(Range3D{0, g_.nx, 0, g_.ny, 0, g_.nz}, [=] CPPWRF_HD(int i, int j, int k) {
    dc(i, j, k) = rc(i, j, k) * real(1.E-6);
    di(i, j, k) = ri(i, j, k) * real(1.E-6);
    ds(i, j, k) = rs(i, j, k) * real(1.E-6);
  });
}

std::vector<const Field3*> PhysicsCoupling::fields() const {
  std::vector<const Field3*> f{&rho, &qv_diabatic, &qc_diabatic};
  if (refl_10cm.layout().total > 0) f.push_back(&refl_10cm);
  return f;
}

}  // namespace cppwrf::dyn
