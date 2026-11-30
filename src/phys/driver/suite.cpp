// SPDX-License-Identifier: GPL-3.0-or-later
#include "phys/driver/suite.hpp"
#include "phys/driver/diag_nwp.hpp"
#include "core/constants.hpp"
#include "dyn/diffusion_driver.hpp"
#include "dyn/physics_coupling.hpp"
#include "phys/driver/topo.hpp"
#include "phys/ra_rrtmg_common/parkind.hpp"

#include "core/tiles.hpp"
#include "core/vm_dump.hpp"

#include <algorithm>
#include <mutex>
#include <set>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "phys/bl_acm/acm.hpp"
#include "phys/bl_boulac/boulac.hpp"
#include "phys/bl_gwdo/gwdo.hpp"
#include "phys/bl_myj/myjpbl.hpp"
#include "phys/bl_qnse/mfshconv.hpp"
#include "phys/bl_qnse/qnsepbl.hpp"
#include "phys/bl_mynn/mynnedmf.hpp"
#include "phys/bl_ysu/ysu.hpp"
#include "phys/cu_bmj/bmj_tables.hpp"
#include "phys/cu_g3/g3.hpp"
#include "phys/cu_gfl/gfl.hpp"
#include "phys/cu_ntiedtke/ntiedtke.hpp"
#include "phys/cu_tiedtke/tiedtke.hpp"
#include "phys/driver/noah_ice.hpp"
#include "phys/driver/suite_internal.hpp"
#include "phys/driver/wrf_constants.hpp"
#include "phys/lsm_noah/noah.hpp"
#include "phys/lsm_px/px.hpp"
#include "phys/lsm_ruc/ruc.hpp"
#include "phys/lsm_ruc/ruc_tables.hpp"
#include "phys/lsm_slab/slab.hpp"
#include "phys/sf_lake/lake_init.hpp"
#include "phys/sf_urban/urban_tables.hpp"

namespace cppwrf::phys::driver {

// ------------------------------------------------------------------ IntField2
namespace {
// the allocations of the IntField2s (is_int_field2); the tiles of a decomposed run build their fields in threads
std::mutex g_int_mutex;
std::set<const void*>& int_buffers() {
  static std::set<const void*> s;
  return s;
}
}  // namespace
bool is_int_field2(const void* base) {
  const std::lock_guard<std::mutex> lock(g_int_mutex);
  return int_buffers().count(base) != 0;
}
IntField2::IntField2(const Grid& g, std::string name)
    : name_(std::move(name)), L_(Layout::make(g, Stagger::M, 2)),
      buf_(static_cast<int*>(tile::alloc_view_unique(L_.total * sizeof(int), L_.offset * std::ptrdiff_t(sizeof(int))))) {
  {
    const std::lock_guard<std::mutex> lock(g_int_mutex);
    int_buffers().insert(buf_);
  }
  if (tile::track) tile::track->add(buf_, L_, int(sizeof(int)), name_);
}
IntField2::~IntField2() {
  if (buf_ && tile::track) tile::track->remove(buf_);
  if (buf_) {
    const std::lock_guard<std::mutex> lock(g_int_mutex);
    int_buffers().erase(buf_);
  }
  dev_free(buf_);
}
IntField2::IntField2(IntField2&& o) noexcept : name_(std::move(o.name_)), L_(o.L_), buf_(o.buf_) { o.buf_ = nullptr; }
IntField2& IntField2::operator=(IntField2&& o) noexcept {
  std::swap(name_, o.name_);
  std::swap(L_, o.L_);
  std::swap(buf_, o.buf_);
  return *this;
}
void IntField2::upload(const std::vector<int>& h) { copy_to_dev(buf_, h.data(), L_.total * sizeof(int)); }
void IntField2::download(std::vector<int>& h) const {
  h.resize(L_.total);
  copy_to_host(h.data(), buf_, L_.total * sizeof(int));
}

using namespace suite_detail;

namespace {

struct KAccum2 {  // ac = ac + x*dt
  V2 ac;
  C2 x;
  real dt;
  CPPWRF_HD void operator()(int i, int j) const { ac(i, j) = ac(i, j) + x(i, j) * dt; }
  CPPWRF_HD void operator()(int i, int j, int) const { (*this)(i, j); }  // as a batched 3-D launch (one level)
};

// phys/module_diag_misc.F diagnostic_output_calc: the buckets (lines 295-428) and the precipitation over
// prec_acc_dt (432-462); rainnc / rainncv / snowncv without p: no microphysics field (WRF: 0)
struct KDiagOutputCalc {
  V2 rainc, rainnc;
  I2 i_rainc, i_rainnc;
  V2 ac[16];
  I2 i_ac[16];
  C2 raincv, rainncv, snowncv, t2;
  V2 prec_acc_c, prec_acc_nc, snow_acc_nc;
  real bucket_mm, bucket_j;
  bool bucket, bucket_j_on, xtime0, prec_acc, prec_reset;
  CPPWRF_HD void operator()(int i, int j) const {
    if (bucket) {  // bucket_mm > 0 .AND. MOD(NINT(curr_secs2),3600) == 0
      if (xtime0) {
        i_rainnc(i, j) = 0;
        i_rainc(i, j) = 0;
      }
      if (rainnc.p && rainnc(i, j) > bucket_mm) {
        rainnc(i, j) = rainnc(i, j) - bucket_mm;
        i_rainnc(i, j) = i_rainnc(i, j) + 1;
      }
      if (rainc(i, j) > bucket_mm) {
        rainc(i, j) = rainc(i, j) - bucket_mm;
        i_rainc(i, j) = i_rainc(i, j) + 1;
      }
      if (bucket_j_on) {  // bucket_J > 0 (inside the bucket_mm IF)
        if (xtime0)
          for (int n = 0; n < 16; ++n) i_ac[n](i, j) = 0;
        for (int n = 0; n < 16; ++n)
          if (ac[n](i, j) > bucket_j) {
            ac[n](i, j) = ac[n](i, j) - bucket_j;
            i_ac[n](i, j) = i_ac[n](i, j) + 1;
          }
      }
    }
    if (prec_acc) {  // prec_acc_dt > 0
      if (prec_reset) {  // mod(curr_secs2, 60.*prec_acc_dt) == 0.
        prec_acc_c(i, j) = real(0.);
        prec_acc_nc(i, j) = real(0.);
        snow_acc_nc(i, j) = real(0.);
      }
      const real rncv = rainncv.p ? rainncv(i, j) : real(0.), sncv = snowncv.p ? snowncv(i, j) : real(0.);
      prec_acc_c(i, j) = prec_acc_c(i, j) + raincv(i, j);
      prec_acc_nc(i, j) = prec_acc_nc(i, j) + rncv;
      prec_acc_c(i, j) = c_max(prec_acc_c(i, j), real(0.0));
      prec_acc_nc(i, j) = c_max(prec_acc_nc(i, j), real(0.0));
      snow_acc_nc(i, j) = snow_acc_nc(i, j) + sncv;
      if (t2(i, j) < real(273.15)) {  // convective precipitation into the snow bucket
        snow_acc_nc(i, j) = snow_acc_nc(i, j) + raincv(i, j);
        snow_acc_nc(i, j) = c_max(snow_acc_nc(i, j), real(0.0));
      }
    }
  }
};

// phys/module_diag_cl.F clwrf_output_calc: reinit (the step starts an interval) sets the statistics from this step's
// values; otherwise varstatistics / varstatisticsWIND / varstatisticsMAX add them, and the step that ends the interval
// (finish) turns the sums into means and standard deviations. tt = xtime + dt/60. (the end of the step), nsteps =
// REAL(grid%nsteps) after its update; rainncv without p: no microphysics field (WRF: 0)
struct KClwrfOutputCalc {
  C2 t2, q2, u10, v10, skintemp, raincv, rainncv;
  V2 t2min, t2max, tt2min, tt2max, t2mean, t2std, q2min, q2max, tq2min, tq2max, q2mean, q2std, skintempmin,
      skintempmax, tskintempmin, tskintempmax, skintempmean, skintempstd, u10max, v10max, spduv10max, tspduv10max,
      u10mean, v10mean, spduv10mean, u10std, v10std, spduv10std, raincvmax, rainncvmax, traincvmax, trainncvmax,
      raincvmean, rainncvmean, raincvstd, rainncvstd;
  real dt, tt, nsteps;
  bool reinit, finish;
  // varstatistics: strict < / > for the extremes and their times, then mean = mean + var, std = std + var*var
  CPPWRF_HD static void stats(real var, real tt, real& vmin, real& vmax, real& tmin, real& tmax, real& mean,
                              real& std) {
    if (var < vmin) {
      vmin = var;
      tmin = tt;
    }
    if (var > vmax) {
      vmax = var;
      tmax = tt;
    }
    mean = mean + var;
    std = std + var * var;
  }
  CPPWRF_HD static void stats_max(real var, real tt, real& vmax, real& tmax, real& mean, real& std) {
    if (var > vmax) {
      vmax = var;
      tmax = tt;
    }
    mean = mean + var;
    std = std + var * var;
  }
  CPPWRF_HD void operator()(int i, int j) const {
    const real t273 = real(273.);
    const real rcv = raincv(i, j), rncv = rainncv.p ? rainncv(i, j) : real(0.);
    if (reinit) {  // MOD(NINT(curr_secs2/dt),NINT(clwrfH*60./dt)) == 0; U10MAX / V10MAX keep their values
      t2min(i, j) = t2(i, j) - t273;
      t2max(i, j) = t2(i, j) - t273;
      t2mean(i, j) = t2(i, j) - t273;
      t2std(i, j) = (t2(i, j) - t273) * (t2(i, j) - t273);
      q2min(i, j) = q2(i, j);
      q2max(i, j) = q2(i, j);
      q2mean(i, j) = q2(i, j);
      q2std(i, j) = q2(i, j) * q2(i, j);
      spduv10max(i, j) = std::sqrt(u10(i, j) * u10(i, j) + v10(i, j) * v10(i, j));
      u10mean(i, j) = u10(i, j);
      v10mean(i, j) = v10(i, j);
      spduv10mean(i, j) = std::sqrt(u10(i, j) * u10(i, j) + v10(i, j) * v10(i, j));
      u10std(i, j) = u10(i, j) * u10(i, j);
      v10std(i, j) = v10(i, j) * v10(i, j);
      spduv10std(i, j) = u10(i, j) * u10(i, j) + v10(i, j) * v10(i, j);
      raincvmax(i, j) = rcv / dt;
      rainncvmax(i, j) = rncv / dt;
      raincvmean(i, j) = rcv / dt;
      rainncvmean(i, j) = rncv / dt;
      raincvstd(i, j) = (rcv / dt) * (rcv / dt);
      rainncvstd(i, j) = (rncv / dt) * (rncv / dt);
      skintempmin(i, j) = skintemp(i, j) - t273;
      skintempmax(i, j) = skintemp(i, j) - t273;
      skintempmean(i, j) = skintemp(i, j) - t273;
      skintempstd(i, j) = (skintemp(i, j) - t273) * (skintemp(i, j) - t273);
      tt2min(i, j) = tt;
      tt2max(i, j) = tt;
      tq2min(i, j) = tt;
      tq2max(i, j) = tt;
      tspduv10max(i, j) = tt;
      traincvmax(i, j) = tt;
      trainncvmax(i, j) = tt;
      tskintempmin(i, j) = tt;
      tskintempmax(i, j) = tt;
      return;
    }
    stats(t2(i, j) - t273, tt, t2min(i, j), t2max(i, j), tt2min(i, j), tt2max(i, j), t2mean(i, j), t2std(i, j));
    stats(q2(i, j), tt, q2min(i, j), q2max(i, j), tq2min(i, j), tq2max(i, j), q2mean(i, j), q2std(i, j));
    {  // varstatisticsWIND
      const real varuv = std::sqrt(u10(i, j) * u10(i, j) + v10(i, j) * v10(i, j));
      if (varuv > spduv10max(i, j)) {
        u10max(i, j) = u10(i, j);
        v10max(i, j) = v10(i, j);
        spduv10max(i, j) = varuv;
        tspduv10max(i, j) = tt;
      }
      spduv10mean(i, j) = spduv10mean(i, j) + varuv;
      spduv10std(i, j) = spduv10std(i, j) + varuv * varuv;
      u10mean(i, j) = u10mean(i, j) + u10(i, j);
      v10mean(i, j) = v10mean(i, j) + v10(i, j);
      u10std(i, j) = u10std(i, j) + u10(i, j) * u10(i, j);
      v10std(i, j) = v10std(i, j) + v10(i, j) * v10(i, j);
    }
    stats_max(rcv / dt, tt, raincvmax(i, j), traincvmax(i, j), raincvmean(i, j), raincvstd(i, j));
    stats_max(rncv / dt, tt, rainncvmax(i, j), trainncvmax(i, j), rainncvmean(i, j), rainncvstd(i, j));
    stats(skintemp(i, j) - t273, tt, skintempmin(i, j), skintempmax(i, j), tskintempmin(i, j), tskintempmax(i, j),
          skintempmean(i, j), skintempstd(i, j));
    if (!finish) return;  // MOD(NINT((curr_secs2+dt)/dt),NINT(clwrfH*60./dt)) == 0; x**2. = x*x
    const real z = real(0.);
    t2mean(i, j) = t2mean(i, j) / nsteps;
    t2std(i, j) = std::sqrt(c_max(t2std(i, j) / nsteps - t2mean(i, j) * t2mean(i, j), z));
    t2mean(i, j) = t2mean(i, j) + t273;
    t2min(i, j) = t2min(i, j) + t273;
    t2max(i, j) = t2max(i, j) + t273;
    q2mean(i, j) = q2mean(i, j) / nsteps;
    q2std(i, j) = q2std(i, j) / nsteps - q2mean(i, j) * q2mean(i, j);
    q2std(i, j) = c_max(q2std(i, j), z);
    q2std(i, j) = std::sqrt(q2std(i, j));
    u10mean(i, j) = u10mean(i, j) / nsteps;
    v10mean(i, j) = v10mean(i, j) / nsteps;
    spduv10mean(i, j) = spduv10mean(i, j) / nsteps;
    u10std(i, j) = std::sqrt(c_max(u10std(i, j) / nsteps - u10mean(i, j) * u10mean(i, j), z));
    v10std(i, j) = std::sqrt(c_max(v10std(i, j) / nsteps - v10mean(i, j) * v10mean(i, j), z));
    spduv10std(i, j) = std::sqrt(c_max(spduv10std(i, j) / nsteps - spduv10mean(i, j) * spduv10mean(i, j), z));
    raincvmean(i, j) = raincvmean(i, j) / nsteps;
    rainncvmean(i, j) = rainncvmean(i, j) / nsteps;
    raincvstd(i, j) = std::sqrt(c_max(raincvstd(i, j) / nsteps - raincvmean(i, j) * raincvmean(i, j), z));
    rainncvstd(i, j) = std::sqrt(c_max(rainncvstd(i, j) / nsteps - rainncvmean(i, j) * rainncvmean(i, j), z));
    skintempmean(i, j) = skintempmean(i, j) / nsteps;
    skintempstd(i, j) = skintempstd(i, j) / nsteps - skintempmean(i, j) * skintempmean(i, j);
    skintempstd(i, j) = c_max(skintempstd(i, j), z);
    skintempstd(i, j) = std::sqrt(skintempstd(i, j));
    skintempmean(i, j) = skintempmean(i, j) + t273;
    skintempmin(i, j) = skintempmin(i, j) + t273;
    skintempmax(i, j) = skintempmax(i, j) + t273;
  }
};

}  // namespace

// ------------------------------------------------------------------ PhysicsSuite
PhysicsSuite::PhysicsSuite(const Grid& g, const SuiteOptions& o)
    : tsk(g, Stagger::M, "tsk"), xland(g, Stagger::M, "xland"), xice(g, Stagger::M, "xice"),
      lakemask(g, Stagger::M, "lakemask"), water_depth(g, Stagger::M, "water_depth"), mavail(g, Stagger::M, "mavail"),
      tmn(g, Stagger::M, "tmn"), vegfra(g, Stagger::M, "vegfra"), shdmin(g, Stagger::M, "shdmin"),
      shdmax(g, Stagger::M, "shdmax"), snoalb(g, Stagger::M, "snoalb"), albbck(g, Stagger::M, "albbck"),
      albedo(g, Stagger::M, "albedo"), emiss(g, Stagger::M, "emiss"), embck(g, Stagger::M, "embck"),
      znt(g, Stagger::M, "znt"), z0(g, Stagger::M, "z0"), ust(g, Stagger::M, "ust"), ustm(g, Stagger::M, "ustm"),
      mol(g, Stagger::M, "mol"), rmol(g, Stagger::M, "rmol"), pblh(g, Stagger::M, "pblh"), hfx(g, Stagger::M, "hfx"),
      qfx(g, Stagger::M, "qfx"), lh(g, Stagger::M, "lh"), grdflx(g, Stagger::M, "grdflx"), qsfc(g, Stagger::M, "qsfc"),
      flhc(g, Stagger::M, "flhc"), flqc(g, Stagger::M, "flqc"), wspd(g, Stagger::M, "wspd"), br(g, Stagger::M, "br"),
      fm(g, Stagger::M, "fm"), fh(g, Stagger::M, "fh"), zol(g, Stagger::M, "zol"), regime(g, Stagger::M, "regime"),
      u10(g, Stagger::M, "u10"), v10(g, Stagger::M, "v10"), t2(g, Stagger::M, "t2"), th2(g, Stagger::M, "th2"),
      q2(g, Stagger::M, "q2"), psfc(g, Stagger::M, "psfc"), ch(g, Stagger::M, "ch"), snow(g, Stagger::M, "snow"),
      snowh(g, Stagger::M, "snowh"), snowc(g, Stagger::M, "snowc"), canwat(g, Stagger::M, "canwat"),
      lai(g, Stagger::M, "lai"), snotime(g, Stagger::M, "snotime"), qz0(g, Stagger::M, "qz0"),
      rainbl(g, Stagger::M, "rainbl"), raincv(g, Stagger::M, "raincv"), raincv_a(g, Stagger::M, "raincv_a"),
      raincv_b(g, Stagger::M, "raincv_b"), rainncv(g, Stagger::M, "rainncv"),
      rainshv(g, Stagger::M, "rainshv"), rainc(g, Stagger::M, "rainc"), rainsh(g, Stagger::M, "rainsh"),
      pratec(g, Stagger::M, "pratec"), pratesh(g, Stagger::M, "pratesh"), nca(g, Stagger::M, "nca"),
      htop(g, Stagger::M, "htop"), hbot(g, Stagger::M, "hbot"), cutop(g, Stagger::M, "cutop"),
      cubot(g, Stagger::M, "cubot"), cuppt(g, Stagger::M, "cuppt"), sr(g, Stagger::M, "sr"), glw(g, Stagger::M, "glw"),
      swdown(g, Stagger::M, "swdown"), gsw(g, Stagger::M, "gsw"), smstav(g, Stagger::M, "smstav"),
      smstot(g, Stagger::M, "smstot"), sfcrunoff(g, Stagger::M, "sfcrunoff"), udrunoff(g, Stagger::M, "udrunoff"),
      acsnom(g, Stagger::M, "acsnom"), acsnow(g, Stagger::M, "acsnow"), snopcx(g, Stagger::M, "snopcx"),
      potevp(g, Stagger::M, "potevp"), noahres(g, Stagger::M, "noahres"), sfcevp(g, Stagger::M, "sfcevp"),
      sfcexc(g, Stagger::M, "sfcexc"), achfx(g, Stagger::M, "achfx"), aclhf(g, Stagger::M, "aclhf"),
      acgrdflx(g, Stagger::M, "acgrdflx"), dx2d(g, Stagger::M, "dx2d"), var2d(g, Stagger::M, "var2d"), uoce(g, Stagger::M, "uoce"),
      voce(g, Stagger::M, "voce"), ctopo(g, Stagger::M, "ctopo"), ctopo2(g, Stagger::M, "ctopo2"),
      ck(g, Stagger::M, "ck"), cka(g, Stagger::M, "cka"), cd(g, Stagger::M, "cd"), cda(g, Stagger::M, "cda"),
      wstar(g, Stagger::M, "wstar"), delta(g, Stagger::M, "delta"), hol(g, Stagger::M, "hol"),
      thz0(g, Stagger::M, "thz0"), uz0(g, Stagger::M, "uz0"), vz0(g, Stagger::M, "vz0"),
      akhs(g, Stagger::M, "akhs"), akms(g, Stagger::M, "akms"), ct(g, Stagger::M, "ct"),
      tshltr(g, Stagger::M, "tshltr"), th10(g, Stagger::M, "th10"), qshltr(g, Stagger::M, "qshltr"),
      q10(g, Stagger::M, "q10"), pshltr(g, Stagger::M, "pshltr"), u10e(g, Stagger::M, "u10e"),
      v10e(g, Stagger::M, "v10e"), mixht(g, Stagger::M, "mixht"),
      ivgtyp(g, "ivgtyp"), isltyp(g, "isltyp"), kpbl(g, "kpbl"), lowlyr(g, "lowlyr"), td_icum(g, "td_icum"), td_row_icum(g, "td_row_icum"), oc12d(g, Stagger::M, "oc12d"), oa1(g, Stagger::M, "oa1"), oa2(g, Stagger::M, "oa2"), oa3(g, Stagger::M, "oa3"), oa4(g, Stagger::M, "oa4"), ol1(g, Stagger::M, "ol1"), ol2(g, Stagger::M, "ol2"), ol3(g, Stagger::M, "ol3"), ol4(g, Stagger::M, "ol4"), elvmax(g, Stagger::M, "elvmax"), dusfcg(g, Stagger::M, "dusfcg"), dvsfcg(g, Stagger::M, "dvsfcg"), dtaux3d(g, Stagger::M, "dtaux3d"), dtauy3d(g, Stagger::M, "dtauy3d"), pt(g), prep(g),
      psim(g, Stagger::M, "psim"), psih(g, Stagger::M, "psih"), gz1oz0(g, Stagger::M, "gz1oz0"),
      chklowq(g, Stagger::M, "chklowq"), qgh(g, Stagger::M, "qgh"), chs(g, Stagger::M, "chs"),
      chs2(g, Stagger::M, "chs2"), cqs2(g, Stagger::M, "cqs2"), cpm(g, Stagger::M, "cpm"),
      u_phytmp(g, Stagger::M, "u_phytmp"), v_phytmp(g, Stagger::M, "v_phytmp"), t1_lag_(g, Stagger::M, "t1_lag"), coszen(g, Stagger::M, "coszen"), rthratenlw(g, Stagger::M, "rthratenlw"), rthratensw(g, Stagger::M, "rthratensw"), rthratenlwc(g, Stagger::M, "rthratenlwc"), rthratenswc(g, Stagger::M, "rthratenswc"), o3rad(g, Stagger::M, "o3rad"), lwcf(g, Stagger::M, "lwcf"), swcf(g, Stagger::M, "swcf"), hrang(g, Stagger::M, "hrang"), uratx(g, Stagger::M, "uratx"), vratx(g, Stagger::M, "vratx"), tratx(g, Stagger::M, "tratx"), ra(g, Stagger::M, "ra"), rs(g, Stagger::M, "rs"), shall(g, Stagger::M, "shall"), akpbl(g, Stagger::M, "akpbl"), lwupt(g, Stagger::M, "lwupt"), lwuptc(g, Stagger::M, "lwuptc"), lwdnt(g, Stagger::M, "lwdnt"), lwdntc(g, Stagger::M, "lwdntc"), lwupb(g, Stagger::M, "lwupb"), lwupbc(g, Stagger::M, "lwupbc"), lwdnb(g, Stagger::M, "lwdnb"), lwdnbc(g, Stagger::M, "lwdnbc"), olr(g, Stagger::M, "olr"), swupt(g, Stagger::M, "swupt"), swuptc(g, Stagger::M, "swuptc"), swdnt(g, Stagger::M, "swdnt"), swdntc(g, Stagger::M, "swdntc"), swupb(g, Stagger::M, "swupb"), swupbc(g, Stagger::M, "swupbc"), swdnb(g, Stagger::M, "swdnb"), swdnbc(g, Stagger::M, "swdnbc"), swvisdir(g, Stagger::M, "swvisdir"), swvisdif(g, Stagger::M, "swvisdif"), swnirdir(g, Stagger::M, "swnirdir"), swnirdif(g, Stagger::M, "swnirdif"), swddir(g, Stagger::M, "swddir"), swddni(g, Stagger::M, "swddni"), swddif(g, Stagger::M, "swddif"), swddirc(g, Stagger::M, "swddirc"), swddnic(g, Stagger::M, "swddnic"), diffuse_frac(g, Stagger::M, "diffuse_frac"), aclwupt(g, Stagger::M, "aclwupt"), aclwuptc(g, Stagger::M, "aclwuptc"), aclwdnt(g, Stagger::M, "aclwdnt"), aclwdntc(g, Stagger::M, "aclwdntc"), aclwupb(g, Stagger::M, "aclwupb"), aclwupbc(g, Stagger::M, "aclwupbc"), aclwdnb(g, Stagger::M, "aclwdnb"), aclwdnbc(g, Stagger::M, "aclwdnbc"), acswupt(g, Stagger::M, "acswupt"), acswuptc(g, Stagger::M, "acswuptc"), acswdnt(g, Stagger::M, "acswdnt"), acswdntc(g, Stagger::M, "acswdntc"), acswupb(g, Stagger::M, "acswupb"), acswupbc(g, Stagger::M, "acswupbc"), acswdnb(g, Stagger::M, "acswdnb"), acswdnbc(g, Stagger::M, "acswdnbc"), g_(g), gs_(g), o_(o) {
  dt_clock_ = wrf_time::from_seconds(g.dt);
  if ((o.sf_sfclay_physics != 1 && o.sf_sfclay_physics != 2 && o.sf_sfclay_physics != 4 && o.sf_sfclay_physics != 5 &&
       o.sf_sfclay_physics != 7) ||
      (o.sf_surface_physics < 1 || (o.sf_surface_physics > 4 && o.sf_surface_physics != 7)) ||
      (o.bl_pbl_physics != 0 && o.bl_pbl_physics != 1 && o.bl_pbl_physics != 2 && o.bl_pbl_physics != 4 &&
       o.bl_pbl_physics != 5 && o.bl_pbl_physics != 7 && o.bl_pbl_physics != 8))
    throw std::runtime_error("PhysicsSuite: only sf_sfclay_physics=1|2|4|5|7, sf_surface_physics=1|2|3|4|7, "
                             "bl_pbl_physics=0|1|2|4|5|7|8");
  // module_physics_init: MYNNPBLSCHEME needs mynnsfc, sfclay or myjsfc (isfc 5, 1 or 2: all of the above).
  // The sea-ice wrappers of sfclayrev / MYJSFC are verified with YSU / MYJ only (no MYNN reference with sea ice)
  if (o.bl_pbl_physics == 5 && o.fractional_seaice == 1)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=5 (MYNN) with fractional_seaice=1 is not supported");
  if (o.bl_pbl_physics == 5) {  // bl_mynn_* values with a port (WRF's SELECT CASE / IF branches)
    const mynnedmf::Options& m = o.mynn;
    const bool ok = (m.cloudpdf >= -2 && m.cloudpdf <= 2) && (m.mixlength >= 0 && m.mixlength <= 2) &&
                    (m.edmf == 0 || m.edmf == 1) && (m.edmf_mom == 0 || m.edmf_mom == 1) &&
                    (m.edmf_tke == 0 || m.edmf_tke == 1) && (m.cloudmix == 0 || m.cloudmix == 1) &&
                    (m.mixqt == 0 || m.mixqt == 1) && (m.ess == 0 || m.ess == 1) &&
                    (m.closure == real(2.5) || m.closure == real(2.6) || m.closure == real(3.0)) &&
                    (o.bl_mynn_mixscalars == 0 || o.bl_mynn_mixscalars == 1) &&
                    (o.bl_mynn_output == 0 || o.bl_mynn_output == 1) && (o.tke_budget == 0 || o.tke_budget == 1);
    if (!ok)
      throw std::runtime_error("PhysicsSuite: MYNN options with a port: bl_mynn_cloudpdf -2..2, bl_mynn_mixlength 0..2, "
                               "bl_mynn_edmf 0|1, bl_mynn_edmf_mom|edmf_tke|cloudmix|mixqt|ess|mixscalars|output 0|1, "
                               "tke_budget 0|1, bl_mynn_closure 2.5|2.6|3.0");
  }
  // ra_init (module_physics_init.F:2577-2582): bucket_J needs the AC* arrays of CAM or RRTMG LW and SW
  if (o.bucket_j > 0 && !(o.rad.ra_lw_physics == 4 && o.rad.ra_sw_physics == 4))
    throw std::runtime_error("PhysicsSuite: bucket_j > 0 needs RRTMG radiation (WRF: 'Need CAM or RRTMG radiation "
                             "for bucket_J option')");
  // grav_settling 0, 1, 2 (Registry); sf_fogdes stops for land-use data other than USGS and
  // MODIFIED_IGBP_MODIS_NOAH; the deposition runs in the surface and PBL drivers
  if (o.grav_settling < 0 || o.grav_settling > 2)
    throw std::runtime_error("PhysicsSuite: grav_settling must be 0, 1 or 2");
  if (o.grav_settling > 0) {
    std::string lu = o.mminlu;
    while (!lu.empty() && (lu.back() == ' ' || lu.back() == '\0')) lu.pop_back();
    if (lu != "USGS" && lu != "MODIFIED_IGBP_MODIS_NOAH")
      throw std::runtime_error("PhysicsSuite: grav_settling needs USGS or MODIFIED_IGBP_MODIS_NOAH land use (as "
                               "WRF's sf_fogdes), not " + lu);
    if (o.bl_pbl_physics == 0 || o.sf_sfclay_physics == 0)
      throw std::runtime_error("PhysicsSuite: grav_settling needs a PBL scheme and a surface layer");
  }
  // module_physics_init.F pbl_select: YSU stops unless isfc = 1 (sfclay), MYJ unless isfc = 2 (myjsfc)
  if (o.bl_pbl_physics == 1 && o.sf_sfclay_physics != 1)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=1 (YSU) needs sf_sfclay_physics=1, as WRF");
  if (o.bl_pbl_physics == 2 && o.sf_sfclay_physics != 2)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=2 (MYJ) needs sf_sfclay_physics=2, as WRF");
  // QNSEPBLSCHEME: 'use qnsesfc scheme for this pbl option' (isfc 4); QNSESFC is ported with the QNSE PBL only (the
  // other PBL schemes stop on isfc 4 in WRF, and no PBL scheme is unproven), with or without the EDKF mass flux
  // (mfshconv = 1 or 0: module_bl_mfshconvpbl.F before QNSEPBL) and without QNSESFC_SEAICE_WRAPPER
  if (o.bl_pbl_physics == 4 && o.sf_sfclay_physics != 4)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=4 (QNSE) needs sf_sfclay_physics=4, as WRF");
  if (o.sf_sfclay_physics == 4 && o.bl_pbl_physics != 4)
    throw std::runtime_error("PhysicsSuite: sf_sfclay_physics=4 (QNSE surface layer) is supported with "
                             "bl_pbl_physics=4 only");
  if (o.bl_pbl_physics == 4 && o.mfshconv != 0 && o.mfshconv != 1)
    throw std::runtime_error("PhysicsSuite: mfshconv must be 0 or 1 (the EDKF mass flux of the QNSE PBL)");
  if (o.sf_sfclay_physics == 4 && o.fractional_seaice == 1)
    throw std::runtime_error("PhysicsSuite: sf_sfclay_physics=4 with fractional_seaice=1 (QNSESFC_SEAICE_WRAPPER) is "
                             "not ported");
  // ACMPBLSCHEME: 'use sfclay or pxsfc scheme for this pbl option' (isfc 1 or 7)
  if (o.bl_pbl_physics == 7 && o.sf_sfclay_physics != 1 && o.sf_sfclay_physics != 7)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=7 (ACM2) needs sf_sfclay_physics=1 or 7, as WRF");
  // BOULACSCHEME: 'use sfclay or myjsfc scheme for this pbl option' (isfc 1 or 2)
  if (o.bl_pbl_physics == 8 && o.sf_sfclay_physics != 1 && o.sf_sfclay_physics != 2)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=8 (BouLac) needs sf_sfclay_physics=1 or 2, as WRF");
  // the Pleim-Xiu surface layer is ported with the ACM2 PBL over the Noah or the Pleim-Xiu LSM (the proven
  // combinations; WRF also runs it under MYNN's or no PBL scheme, and its sea-ice wrapper PXSFCLAY_SEAICE_WRAPPER is
  // not ported)
  if (o.sf_sfclay_physics == 7 && (o.bl_pbl_physics != 7 || (o.sf_surface_physics != 2 && o.sf_surface_physics != 7) ||
                                   o.fractional_seaice != 0 || o.isfflx == 0))
    throw std::runtime_error("PhysicsSuite: sf_sfclay_physics=7 (Pleim-Xiu) is supported with bl_pbl_physics=7, "
                             "sf_surface_physics=2 or 7, fractional_seaice=0 and isfflx=1 only");
  // isfflx 0 skips the LSMs, the only writers of CHKLOWQ (uninitialised in WRF), which MYJPBL reads
  if ((o.bl_pbl_physics == 2 || o.bl_pbl_physics == 4) && o.isfflx == 0)
    throw std::runtime_error("PhysicsSuite: bl_pbl_physics=2 (MYJ) or 4 (QNSE) with isfflx=0 is not supported (WRF "
                             "reads an uninitialised CHKLOWQ)");
  // isftcflx / iz0tlnd: sfclayrev's forms (MYJSFC ignores them as WRF's); iz0tlnd > 2 leaves czil undefined in WRF
  if (o.isftcflx < 0 || o.isftcflx > 2 || o.iz0tlnd < 0 || o.iz0tlnd > 2)
    throw std::runtime_error("PhysicsSuite: isftcflx and iz0tlnd must be 0, 1 or 2");
  // the MYNN surface layer reads sf_mynn_sfcflux_land / _water (isftcflx / iz0tlnd do not reach it in WRF 4.8);
  // their GFS forms (4 / 5) are not ported
  if (o.sf_sfclay_physics == 5 && (o.sf_mynn_sfcflux_land < 0 || o.sf_mynn_sfcflux_land > 3 ||
                                   o.sf_mynn_sfcflux_water < 0 || o.sf_mynn_sfcflux_water > 4))
    throw std::runtime_error("PhysicsSuite: sf_mynn_sfcflux_land 0..3 and sf_mynn_sfcflux_water 0..4 are ported");
  if (o.sf_sfclay_physics == 5 && o.fractional_seaice == 1)
    throw std::runtime_error("PhysicsSuite: sf_sfclay_physics=5 with fractional_seaice=1 (MYNN_SEAICE_WRAPPER) is not ported");
  if (o.cu_physics != 0 && o.cu_physics != 1 && o.cu_physics != 2 && o.cu_physics != 3 && o.cu_physics != 5 &&
      o.cu_physics != 6 && o.cu_physics != 11 && o.cu_physics != 16)
    throw std::runtime_error("PhysicsSuite: only cu_physics=0, 1 (Kain-Fritsch), 2 (Betts-Miller-Janjic), "
                             "3 (Grell-Freitas-Li), 5 (Grell-3D), 6 (Tiedtke), 11 (multi-scale Kain-Fritsch) or 16 "
                             "(New Tiedtke); 93 (Grell-Devenyi), 10 (KF-CuP) and 99 (old Kain-Fritsch) are not ported");
  if (o.cu_physics == 5 && g.nz > cu_g3::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the Grell-3D column limit");
  // G3DRV: cugd_avedx > 1 is the high-resolution branch with sub_spread = 1/(cugd_avedx**2 - 1); WRF documents 1
  // and 3, the ones ported
  if (o.cu_physics == 5 && o.cugd_avedx != 1 && o.cugd_avedx != 3)
    throw std::runtime_error("PhysicsSuite: cugd_avedx must be 1 or 3 (Grell-3D)");
  if (o.cu_physics == 5 && o.gf_ichoice > 16)
    throw std::runtime_error("PhysicsSuite: clos_choice must be at most 16");
  if (o.cu_physics == 2 && g.nz > cu_bmj::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the Betts-Miller-Janjic column limit");
  if (o.cu_physics == 3 && g.nz > cu_gfl::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the Grell-Freitas-Li column limit");
  // ishallow: WRF's GF runs the shallow plume for ishallow == 1 only, any other value is off.
  // clos_choice above 16 reads past xf_ens (undefined in WRF too); a negative one is the full ensemble.
  if (o.cu_physics == 3 && o.gf_ichoice > 16)
    throw std::runtime_error("PhysicsSuite: clos_choice must be at most 16");
  if (o.cu_physics == 6 && g.nz > cu_tiedtke::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the Tiedtke column limit");
  if (o.cu_physics == 16 && g.nz > cu_ntiedtke::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the New Tiedtke column limit");
  if (o.opt_thcnd != 1 && o.opt_thcnd != 2)
    throw std::runtime_error("PhysicsSuite: opt_thcnd must be 1 or 2");
  // urban canopy: the single-layer UCM with Noah (module_sf_noahdrv.F); BEP (2) and BEP+BEM (3), the UCM under
  // Noah-MP (noahmp_urban) and the other land-surface models are not ported
  if (o.sf_urban_physics != 0 && o.sf_urban_physics != 1)
    throw std::runtime_error("PhysicsSuite: sf_urban_physics = " + std::to_string(o.sf_urban_physics) +
                             " is not supported (0 or 1: the single-layer urban canopy model)");
  if (o.sf_urban_physics == 1 && o.sf_surface_physics != 2)
    throw std::runtime_error("PhysicsSuite: sf_urban_physics = 1 is supported with the Noah LSM "
                             "(sf_surface_physics = 2) only");
  if (o.sf_urban_physics == 1 && o.num_soil_layers != 4)
    throw std::runtime_error("PhysicsSuite: sf_urban_physics = 1 needs num_soil_layers = 4 (the 4 roof, wall and "
                             "road layers of URBPARM.TBL)");
  // the lake model with the land surface models whose drivers leave the water points alone (Noah, Noah-MP; RUC
  // skips lake points in its own driver and the slab is not proven), no SST update / skin SST / fractional sea ice
  // (their lake branches in surface_driver are not ported)
  if (o.sf_lake_physics != 0 && o.sf_lake_physics != 1)
    throw std::runtime_error("PhysicsSuite: sf_lake_physics = " + std::to_string(o.sf_lake_physics) +
                             " is not supported (0 or 1: the CLM lake model)");
  if (o.sf_lake_physics == 1) {
    if (o.sf_surface_physics != 2 && o.sf_surface_physics != 4)
      throw std::runtime_error("PhysicsSuite: sf_lake_physics = 1 is supported with Noah (sf_surface_physics = 2) and "
                               "Noah-MP (4) only");
    if (o.sst_update != 0 || o.sst_skin != 0 || o.fractional_seaice != 0)
      throw std::runtime_error("PhysicsSuite: sf_lake_physics = 1 with sst_update, sst_skin or fractional_seaice "
                               "is not supported (the lake branches of surface_driver's SST update are not ported)");
    if (o.use_lakedepth != 0 && o.use_lakedepth != 1)
      throw std::runtime_error("PhysicsSuite: use_lakedepth must be 0 or 1");
  }
  if (o.use_wudapt_lcz != 0 && o.use_wudapt_lcz != 1)
    throw std::runtime_error("PhysicsSuite: use_wudapt_lcz must be 0 or 1");
  if (o.cu_physics == 1 && o.kfeta_trigger != 1 && o.kfeta_trigger != 3)
    throw std::runtime_error("PhysicsSuite: kfeta_trigger=2 is not supported");
  if (o.fractional_seaice != 0 && o.fractional_seaice != 1)
    throw std::runtime_error("PhysicsSuite: fractional_seaice must be 0 or 1");
  if (o.sst_update != 0 && o.sst_update != 1) throw std::runtime_error("PhysicsSuite: sst_update must be 0 or 1");
  if (o.fractional_seaice == 1 || o.sst_update == 1) {
    sst = Field2(g, Stagger::M, "sst");
    tsk_save = Field2(g, Stagger::M, "tsk_save");
  }
  if (o.fractional_seaice == 1) sea_ = std::make_unique<SeaIceFields>(g);
  // terrain options (start_em, pre_radiation_driver, surface_driver: phys/driver/topo.hpp)
  if (o.topo_wind < 0 || o.topo_wind > 2) throw std::runtime_error("PhysicsSuite: topo_wind must be 0, 1 or 2");
  if (o.slope_rad != 0 && o.slope_rad != 1) throw std::runtime_error("PhysicsSuite: slope_rad must be 0 or 1");
  if (o.topo_shading != 0 && o.topo_shading != 1) throw std::runtime_error("PhysicsSuite: topo_shading must be 0 or 1");
  // toposhad searches shadlen metres around a point: WRF's result depends on its patches (niter, the shadow height
  // passed between them); ported for one patch, the serial WRF run
  if (o.topo_shading == 1 && g.patched())
    throw std::runtime_error("PhysicsSuite: topo_shading = 1 with a decomposed domain (tiles or MPI ranks) is not "
                             "supported");
  if (o.topo_shading == 1 && !(o.shadlen > 0.0))
    throw std::runtime_error("PhysicsSuite: topo_shading = 1 needs shadlen > 0");
  if (o.slope_rad == 1 || o.topo_shading == 1) topo_ = std::make_unique<TopoFields>(g);
  // XICEM: landuse_init's copy of XICE, which only the SST update changes afterwards; with the lake model it keeps
  // the sea ice of frozen lake points that lakeini sets to 0 in XICE (module_sf_lake.F:5039-5047)
  if (o.sst_update == 1 || o.sf_lake_physics == 1) xicem = Field2(g, Stagger::M, "xicem");
  // sst_skin / tmn_update: surface_driver every step (module_surface_driver.F:1855-1895). Ported with the Noah LSM
  // (the reference runs); check_a_mundo stops tmn_update = 1 with lagday = 1
  if (o.sst_skin != 0 && o.sst_skin != 1) throw std::runtime_error("PhysicsSuite: sst_skin must be 0 or 1");
  if (o.tmn_update != 0 && o.tmn_update != 1) throw std::runtime_error("PhysicsSuite: tmn_update must be 0 or 1");
  if ((o.sst_skin == 1 || o.tmn_update == 1) && o.sf_surface_physics != 2)
    throw std::runtime_error("PhysicsSuite: sst_skin = 1 and tmn_update = 1 are supported with the Noah LSM "
                             "(sf_surface_physics = 2) only");
  if (o.tmn_update == 1 && o.lagday == 1) throw std::runtime_error("--- ERROR: Using tmn_update=1 requires lagday=150 ");
  if (o.tmn_update == 1 && o.lagday < 1) throw std::runtime_error("PhysicsSuite: lagday must be at least 1");
  if (o.sst_skin == 1) {
    if (!sst.layout().total) sst = Field2(g, Stagger::M, "sst");
    sstsk = Field2(g, Stagger::M, "sstsk");
    dtw = Field2(g, Stagger::M, "dtw");
  }
  if (o.tmn_update == 1) {
    tyr = Field2(g, Stagger::M, "tyr");
    tyra = Field2(g, Stagger::M, "tyra");
    tdly = Field2(g, Stagger::M, "tdly");
    Grid gl = g;
    gl.nz = o.lagday;
    tlag = Field3(gl, Stagger::M, "tlag");
  }
  // grid nudging: package psufddagd (grid_fdda == 1); fddagdinit's checks (module_fdda_psufddagd.F)
  if (o.fdda.grid_fdda != 0 && o.fdda.grid_fdda != 1 && o.fdda.grid_fdda != 2)
    throw std::runtime_error("PhysicsSuite: grid_fdda = " + std::to_string(o.fdda.grid_fdda) +
                             " is not supported (0, 1, or 2 in an FP32 build)");
  // spectral nudging (package spnudging): WRF's real*4 build only. In WRF 4.8.0's -r8 build the filter
  // (module_fdda_spnudging.F spectralnudgingfilterfft2dncar, REAL = real(8)) passes its real(8) sheets to FFTPACK5,
  // whose arrays are declared real(kind = 4), which -fdefault-real-8 does not promote: the transforms read the bytes
  // of the doubles as floats, the tendencies are NaN or ~1e281 and wrf.exe stops in the physics of its first steps.
  // CPPWRF's FP64 builds therefore have no WRF reference for it.
  if (o.fdda.grid_fdda == 2 && sizeof(real) != sizeof(float))
    throw std::runtime_error(
        "grid_fdda = 2 (spectral nudging) needs the FP32 build (cpu-fp32 / gpu-fp32, WRF real*4's arithmetic): "
        "WRF 4.8.0's -r8 build passes real(8) arrays to FFTPACK5's real(kind=4) routines (external/fftpack/fftpack5, "
        "not promoted by -fdefault-real-8), so its spectral nudging gives NaN tendencies and wrf.exe stops; an FP64 run "
        "has no WRF result to be identical to");
  if (o.fdda.grid_fdda == 1 || o.fdda.grid_fdda == 2) {
    // fddagdinit / fddaspnudginginit
    if (o.fdda.guv < 0) throw std::runtime_error("In grid FDDA, Guv must be positive.");
    if (o.fdda.gt < 0) throw std::runtime_error("In grid FDDA, Gt must be positive.");
    if (o.fdda.grid_fdda == 2 && o.fdda.gph < 0) throw std::runtime_error("In grid FDDA, Gph must be positive.");
    if (o.fdda.gq < 0) throw std::runtime_error("In grid FDDA, Gq must be positive.");
    if (o.fdda.interval_m <= 0) throw std::runtime_error("In grid FDDA, gfdda_interval_m must be > 0");
    for (auto [f, name] : std::initializer_list<std::pair<Field3*, const char*>>{
             {&u_ndg_old, "u_ndg_old"}, {&v_ndg_old, "v_ndg_old"}, {&t_ndg_old, "t_ndg_old"}, {&q_ndg_old, "q_ndg_old"},
             {&ph_ndg_old, "ph_ndg_old"}, {&u_ndg_new, "u_ndg_new"}, {&v_ndg_new, "v_ndg_new"},
             {&t_ndg_new, "t_ndg_new"}, {&q_ndg_new, "q_ndg_new"}, {&ph_ndg_new, "ph_ndg_new"}, {&hfx_fdda, "hfx_fdda"}})
      *f = Field3(g, Stagger::M, name);
    mu_ndg_old = Field2(g, Stagger::M, "mu_ndg_old");
    mu_ndg_new = Field2(g, Stagger::M, "mu_ndg_new");
    pt.rundgdten = Field3(g, Stagger::U, "rundgdten");
    pt.rvndgdten = Field3(g, Stagger::V, "rvndgdten");
    pt.rthndgdten = Field3(g, Stagger::M, "rthndgdten");
    pt.rqvndgdten = Field3(g, Stagger::M, "rqvndgdten");
    if (o.fdda.grid_fdda == 2) spnudging_alloc(g);
  }
  if (o.obs.obs_nudge_opt != 0 && o.obs.obs_nudge_opt != 1)
    throw std::runtime_error("PhysicsSuite: obs_nudge_opt = " + std::to_string(o.obs.obs_nudge_opt) + " (0 or 1)");
  if (o.obs.obs_nudge_opt == 1) obs_ = std::make_unique<ObsNudging>(g, o.obs);
  if (o.seaice_thickness_opt != 0 || o.seaice_snowdepth_opt != 0)
    throw std::runtime_error("PhysicsSuite: seaice_thickness_opt/seaice_snowdepth_opt 1 need ICEDEPTH/SNOWSI input");
  if (o.seaice_albedo_opt != 0)
    throw std::runtime_error("PhysicsSuite: seaice_albedo_opt 1 and 2 are not supported (2 needs ALBSI input)");
  if (o.num_soil_layers > (o.sf_surface_physics == 3 ? ruc::kMaxSoil : noah::kMaxSoilLevels))
    throw std::runtime_error("PhysicsSuite: too many soil layers");
  // check_a_mundo sets num_soil_layers = 4 for Noah (SFLX scales ET(1:4) only)
  if (o.sf_surface_physics == 2 && o.num_soil_layers != 4)
    throw std::runtime_error("PhysicsSuite: Noah requires num_soil_layers=4");
  if (o.sf_surface_physics == 1) {  // check_a_mundo: 5 layers; no fractional sea ice with the slab (fatal in WRF)
    if (o.num_soil_layers != slab::kSoilLayers)
      throw std::runtime_error("PhysicsSuite: the slab LSM requires num_soil_layers=5");
    if (o.fractional_seaice == 1)
      throw std::runtime_error("PhysicsSuite: fractional_seaice=1 does not work with the slab LSM, as in WRF");
    if (o.sst_update == 1)  // the water points' TSLB(1) = SST of the sst_update branch: no reference run
      throw std::runtime_error("PhysicsSuite: sst_update=1 with the slab LSM (sf_surface_physics=1) is not supported");
    thc = Field2(g, Stagger::M, "thc");
    capg = Field2(g, Stagger::M, "capg");
  }
  if (o.sf_surface_physics == 3) {  // RUC LSM: check_a_mundo's 6 or 9 levels; the ported configuration only
    if (o.num_soil_layers != 6 && o.num_soil_layers != 9)
      throw std::runtime_error("PhysicsSuite: the RUC LSM (sf_surface_physics=3) requires num_soil_layers=6 or 9");
    if (o.fractional_seaice == 1)
      throw std::runtime_error("PhysicsSuite: fractional_seaice=1 with the RUC LSM is not ported");
    if (o.sst_update == 1)
      throw std::runtime_error("PhysicsSuite: sst_update=1 with the RUC LSM (sf_surface_physics=3) is not supported");
    if (o.sf_sfclay_physics != 1 && o.sf_sfclay_physics != 2)  // MYNNSFC has lsm_ruc branches (not ported)
      throw std::runtime_error("PhysicsSuite: the RUC LSM is ported with sf_sfclay_physics=1 or 2 only");
  }
  if (o.sf_surface_physics == 7) {  // Pleim-Xiu LSM (module_sf_pxlsm.F): the ported configuration
    if (std::is_same_v<real, float>)
      throw std::runtime_error("PhysicsSuite: the Pleim-Xiu LSM (sf_surface_physics=7) is supported in FP64 only (no "
                               "real*4 reference)");
    if (o.num_soil_layers != 2)  // check_a_mundo: num_soil_layers = 2 for PXLSMSCHEME
      throw std::runtime_error("PhysicsSuite: the Pleim-Xiu LSM (sf_surface_physics=7) requires num_soil_layers=2");
    if (o.pxlsm_soil_nudge != 0)
      throw std::runtime_error("PhysicsSuite: pxlsm_soil_nudge=1 (the Pleim-Xiu soil nudging, wrfsfdda input) is not "
                               "ported");
    if (o.pxlsm_modis_veg != 0 && o.pxlsm_modis_veg != 1)
      throw std::runtime_error("PhysicsSuite: pxlsm_modis_veg must be 0 or 1");
    if (o.fractional_seaice == 1)
      throw std::runtime_error("PhysicsSuite: fractional_seaice=1 with the Pleim-Xiu LSM (PXSFCLAY_SEAICE_WRAPPER) is "
                               "not ported");
    if (o.sst_update == 1 || o.sst_skin == 1 || o.tmn_update == 1)
      throw std::runtime_error("PhysicsSuite: sst_update, sst_skin and tmn_update with the Pleim-Xiu LSM are not "
                               "supported (no reference run)");
    if (o.sf_sfclay_physics != 7 || o.bl_pbl_physics != 7)
      throw std::runtime_error("PhysicsSuite: the Pleim-Xiu LSM (sf_surface_physics=7) is supported with the "
                               "Pleim-Xiu surface layer (sf_sfclay_physics=7) and the ACM2 PBL (bl_pbl_physics=7) only");
    if (o.sf_urban_physics != 0 || o.sf_lake_physics != 0)
      throw std::runtime_error("PhysicsSuite: the urban canopy and lake models with the Pleim-Xiu LSM are not ported");
    // physics_init: 'PX LSM option requires USGS, MODIS, or NLCD' (num_land_cat 20, 21, 24, 28, 40, 50, 61)
    const int nl = o.num_land_cat;
    if (nl != 20 && nl != 21 && nl != 24 && nl != 28 && nl != 40 && nl != 50 && nl != 61)
      throw std::runtime_error("module_physics_init: PX LSM option requires USGS, MODIS, or NLCD (num_land_cat = " +
                               std::to_string(nl) + ")");
    if (o.num_soil_cat != pxlsm::kSoilCat)  // SOILPROP reads 16 soil categories
      throw std::runtime_error("PhysicsSuite: the Pleim-Xiu LSM needs num_soil_cat = 16");
    // the sea-ice points read the soil parameter of the last land point of WRF's loop over the tile (px.hpp): one
    // patch (the serial WRF run) only
    if (g.patched())
      throw std::runtime_error("PhysicsSuite: the Pleim-Xiu LSM with a decomposed domain (tiles or MPI ranks) is not "
                               "supported");
  }
  if (o.sf_surface_physics == 4) {
    if (o.num_soil_layers != 4) throw std::runtime_error("PhysicsSuite: Noah-MP requires num_soil_layers=4");
    if (o.mminlu == "NLCD40") throw std::runtime_error("PhysicsSuite: Noah-MP does not support NLCD40 landuse");
    noahmp::validate_noahmp_options(o.noahmp);
  }
  if (o.bl_pbl_physics == 1 && g.nz > ysu::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the YSU column limit");
  if (o.bl_pbl_physics == 5 && g.nz > mynnedmf::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the MYNN-EDMF column limit");
  if (o.bl_pbl_physics == 7 && g.nz > acm::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the ACM2 column limit");
  if (o.bl_pbl_physics == 8 && g.nz > boulac::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the BouLac column limit");
  if (o.bl_pbl_physics == 2 && g.nz > myjpbl::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the MYJ column limit");
  if (o.sf_sfclay_physics == 2 && g.nz > sf_myjsfc::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the MYJSFC column limit");
  if ((o.bl_pbl_physics == 4 && g.nz > qnsepbl::kMaxLevels) ||
      (o.sf_sfclay_physics == 4 && g.nz > sf_qnsesfc::kMaxLevels))
    throw std::runtime_error("PhysicsSuite: nz exceeds the QNSE column limit");
  if (o.gwd_opt != 0 && o.gwd_opt != 1)
    throw std::runtime_error("PhysicsSuite: only gwd_opt=0 or 1 (GWDO)");
  if (o.gwd_opt == 1 && g.nz > bl_gwdo::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the GWDO column limit");
  if ((o.cu_physics == 1 || o.cu_physics == 11) && g.nz > cu_kf::kMaxLevels)
    throw std::runtime_error("PhysicsSuite: nz exceeds the KF column limit");
  // MSKF (module_cu_mskf.F): aercu_opt = 0 and kf_edrates = 0 only (no configuration keys; tools/wrf2cppwrf.py rejects other values); the
  // trigger function does not enter MSKF_eta_PARA, 1 and 3 are accepted as for Kain-Fritsch
  if (o.cu_physics == 11 && o.kfeta_trigger != 1 && o.kfeta_trigger != 3)
    throw std::runtime_error("PhysicsSuite: kfeta_trigger=2 is not supported");
  gs_.nz = o.num_soil_layers;
  auto mk3 = [&](Field3& f, const Grid& gg, const char* n) { f = Field3(gg, Stagger::M, n); };
  mk3(tslb, gs_, "tslb"); mk3(smois, gs_, "smois"); mk3(sh2o, gs_, "sh2o"); mk3(smcrel, gs_, "smcrel");
  mk3(exch_h, g, "exch_h"); mk3(exch_m, g, "exch_m");
  mk3(tke_pbl, g, "tke_pbl"); mk3(el_pbl, g, "el_pbl");
  mk3(w0avg, g, "w0avg"); mk3(cldfra_dp, g, "cldfra_dp"); mk3(cldfra_sh, g, "cldfra_sh");
  mk3(qc_cu, g, "qc_cu"); mk3(qi_cu, g, "qi_cu"); mk3(cldfra, g, "cldfra");
  mk3(gd_cloud, g, "gd_cloud"); mk3(gd_cloud2, g, "gd_cloud2");
  mk3(gd_cloud_a, g, "gd_cloud_a"); mk3(gd_cloud2_a, g, "gd_cloud2_a");
  mk3(gd_cldfr, g, "gd_cldfr");
  if (o.cu_physics == 5) {  // g3init: zeros (no restart) and the restart fields
    mk3(cugd_tten, g, "cugd_tten"); mk3(cugd_qvten, g, "cugd_qvten"); mk3(cugd_ttens, g, "cugd_ttens");
    mk3(cugd_qvtens, g, "cugd_qvtens"); mk3(cugd_qcten, g, "cugd_qcten");
    const std::pair<Field2*, const char*> g3_2d[] = {
        {&apr_gr, "apr_gr"}, {&apr_w, "apr_w"}, {&apr_mc, "apr_mc"}, {&apr_st, "apr_st"}, {&apr_as, "apr_as"},
        {&apr_capma, "apr_capma"}, {&apr_capme, "apr_capme"}, {&apr_capmi, "apr_capmi"}, {&mass_flux, "mass_flux"},
        {&xmb_shallow, "xmb_shallow"}};
    for (const auto& [f, n] : g3_2d) *f = Field2(g, Stagger::M, n);
    Grid ge = g;  // XF_ENS / PR_ENS: (ims:ime, jms:jme, 1:ensdim)
    ge.nz = cu_g3::ENSDIM;
    mk3(xf_ens, ge, "xf_ens"); mk3(pr_ens, ge, "pr_ens");
    k22_shallow = IntField2(g, "k22_shallow"); kbcon_shallow = IntField2(g, "kbcon_shallow");
    ktop_shallow = IntField2(g, "ktop_shallow");
  }
  mk3(zero3_, g, "zero3");
  dzs.assign(o.num_soil_layers, 0.0);
  zs.assign(o.num_soil_layers, 0.0);
  if (o.sf_surface_physics == 2) {
    mk3(n_stc, gs_, "n_stc"); mk3(n_smc, gs_, "n_smc"); mk3(n_swc, gs_, "n_swc"); mk3(n_et, gs_, "n_et");
    mk3(n_smav, gs_, "n_smav");
    for (Field2* f : {&n_lwdn, &n_soldn, &n_solnet, &n_sfcprs, &n_prcp, &n_sfctmp, &n_th2, &n_q2, &n_q2sat, &n_dqsdt2,
                      &n_ffrozp, &n_shdfac, &n_shmin, &n_shmax, &n_albbrd, &n_snoalb1, &n_tbot, &n_z0brd, &n_emissi,
                      &n_embrd, &n_cmc, &n_t1, &n_snowhk, &n_sneqv, &n_chk, &n_cm, &n_albedok, &n_z0k, &n_xlai,
                      &n_snotime1, &n_ribb, &n_eta, &n_sheat, &n_eta_kin, &n_fdown, &n_ec, &n_edir, &n_ett, &n_esnow,
                      &n_drip, &n_dew, &n_beta, &n_etp, &n_ssoil, &n_flx1, &n_flx2, &n_flx3, &n_snomlt, &n_sncovr,
                      &n_runoff1, &n_runoff2, &n_runoff3, &n_rc, &n_pc, &n_rsmin, &n_soilw, &n_soilm, &n_q1})
      *f = Field2(g, Stagger::M, "noah_scratch");
    n_vegtyp = IntField2(g, "n_vegtyp"); n_soiltyp = IntField2(g, "n_soiltyp"); n_slopetyp = IntField2(g, "n_slopetyp");
    n_ice = IntField2(g, "n_ice"); n_active = IntField2(g, "n_active");
    n_rclast = IntField2(g, "n_rclast");
    if (!noah::read_noah_tables(o.table_dir, o.mminlu, o.mminsl, noah_tables_))
      throw std::runtime_error("PhysicsSuite: cannot read the Noah tables from " + o.table_dir);
    d_noah_tables_ = static_cast<noah::NoahTables*>(dev_alloc(sizeof(noah_tables_)));
    copy_to_dev(d_noah_tables_, &noah_tables_, sizeof(noah_tables_));
    if (o.sf_urban_physics == 1) {  // phy_init: urban_param_init (slucm_distributed_drag = .false.)
      const std::string path = o.table_dir + (o.use_wudapt_lcz == 1 ? "/URBPARM_LCZ.TBL" : "/URBPARM.TBL");
      urban::UrbanTableOptions uo;
      urban::read_urban_table(path, o.num_soil_layers, 1, urban_tables_, uo);
      urban::check_urban_table_options(uo, path);
      urb_ = std::make_unique<UrbanFields>(g, gs_);
    }
  } else if (o.sf_surface_physics == 3) {
    soilt1 = Field2(g, Stagger::M, "soilt1"); tsnav = Field2(g, Stagger::M, "tsnav");
    qvg = Field2(g, Stagger::M, "qvg"); qsg = Field2(g, Stagger::M, "qsg"); qcg = Field2(g, Stagger::M, "qcg");
    dew = Field2(g, Stagger::M, "dew"); rhosnf = Field2(g, Stagger::M, "rhosnf");
    snowfallac = Field2(g, Stagger::M, "snowfallac"); precipfr = Field2(g, Stagger::M, "precipfr");
    acrunoff = Field2(g, Stagger::M, "acrunoff");
    if (o.sf_sfclay_physics != 5) cqs = Field2(g, Stagger::M, "cqs");
    mk3(smfr3d, gs_, "smfr3d"); mk3(keepfr3dflag, gs_, "keepfr3dflag");
    auto h = std::make_unique<ruc::RucTables>();
    const std::string err = ruc::read_ruc_tables(o.table_dir, o.mminlu, *h);
    if (!err.empty()) throw std::runtime_error("PhysicsSuite: RUC LSM tables: " + err);
    d_ruc_tables_ = static_cast<ruc::RucTables*>(dev_alloc(sizeof(*h)));
    copy_to_dev(d_ruc_tables_, h.get(), sizeof(*h));
  } else if (o.sf_surface_physics == 7) {
    // package pxlsmscheme and the inputs LANDUSEF / SOILCBOT (i012rdu), IMPERV / CANFRA; CAPG (Registry r)
    const std::pair<Field2*, const char*> px2[] = {
        {&imperv, "imperv"}, {&canfra, "canfra"}, {&vegf_px, "vegf_px"}, {&lai_px, "lai_px"},
        {&wwlt_px, "wwlt_px"}, {&wfc_px, "wfc_px"}, {&wsat_px, "wsat_px"}, {&clay_px, "clay_px"},
        {&csand_px, "csand_px"}, {&fmsand_px, "fmsand_px"}, {&t2obs, "t2obs"}, {&q2obs, "q2obs"}, {&capg, "capg"},
        {&sst, "sst"}};
    for (const auto& [f, n] : px2) *f = Field2(g, Stagger::M, n);
    Grid glu = g; glu.nz = o.num_land_cat;
    Grid gsc = g; gsc.nz = o.num_soil_cat;
    mk3(landusef, glu, "landusef"); mk3(soilcbot, gsc, "soilcbot");
    pxlsm::PxTables h;
    if (!pxlsm::make_px_tables(o.num_land_cat, h))
      throw std::runtime_error("Error: Unknown Land Use Category");
    d_px_tables_ = static_cast<pxlsm::PxTables*>(dev_alloc(sizeof(h)));
    copy_to_dev(d_px_tables_, &h, sizeof(h));
  } else if (o.sf_surface_physics == 4) {
    auto mk2 = [&](Field2& f, const char* n) { f = Field2(g, Stagger::M, n); };
    mk2(xlat_sfc, "xlat_sfc"); mk2(xlong_sfc, "xlong_sfc");
    mk2(tvxy, "tvxy"); mk2(tgxy, "tgxy"); mk2(canicexy, "canicexy"); mk2(canliqxy, "canliqxy");
    mk2(eahxy, "eahxy"); mk2(tahxy, "tahxy"); mk2(cmxy, "cmxy"); mk2(chxy, "chxy");
    mk2(fwetxy, "fwetxy"); mk2(sneqvoxy, "sneqvoxy"); mk2(alboldxy, "alboldxy");
    mk2(qsnowxy, "qsnowxy"); mk2(qrainxy, "qrainxy"); mk2(wslakexy, "wslakexy");
    mk2(zwtxy, "zwtxy"); mk2(waxy, "waxy"); mk2(wtxy, "wtxy");
    mk2(lfmassxy, "lfmassxy"); mk2(rtmassxy, "rtmassxy"); mk2(stmassxy, "stmassxy");
    mk2(woodxy, "woodxy"); mk2(stblcpxy, "stblcpxy"); mk2(fastcpxy, "fastcpxy");
    mk2(xsaixy, "xsaixy"); mk2(taussxy, "taussxy"); mk2(smcwtdxy, "smcwtdxy");
    mk2(deeprechxy, "deeprechxy"); mk2(rechxy, "rechxy"); mk2(grainxy, "grainxy");
    mk2(gddxy, "gddxy"); mk2(qtdrain, "qtdrain");
    mk2(t2mvxy, "t2mvxy"); mk2(t2mbxy, "t2mbxy"); mk2(q2mvxy, "q2mvxy"); mk2(q2mbxy, "q2mbxy");
    mk2(tradxy, "tradxy"); mk2(neexy, "neexy"); mk2(gppxy, "gppxy"); mk2(nppxy, "nppxy");
    mk2(fvegxy, "fvegxy"); mk2(runsfxy, "runsfxy"); mk2(runsbxy, "runsbxy");
    mk2(ecanxy, "ecanxy"); mk2(edirxy, "edirxy"); mk2(etranxy, "etranxy");
    mk2(fsaxy, "fsaxy"); mk2(firaxy, "firaxy"); mk2(aparxy, "aparxy"); mk2(psnxy, "psnxy");
    mk2(savxy, "savxy"); mk2(sagxy, "sagxy"); mk2(rssunxy, "rssunxy"); mk2(rsshaxy, "rsshaxy");
    mk2(bgapxy, "bgapxy"); mk2(wgapxy, "wgapxy"); mk2(tgvxy, "tgvxy"); mk2(tgbxy, "tgbxy");
    mk2(chvxy, "chvxy"); mk2(chbxy, "chbxy"); mk2(shgxy, "shgxy"); mk2(shcxy, "shcxy");
    mk2(shbxy, "shbxy"); mk2(evgxy, "evgxy"); mk2(evbxy, "evbxy"); mk2(ghvxy, "ghvxy");
    mk2(ghbxy, "ghbxy"); mk2(irgxy, "irgxy"); mk2(ircxy, "ircxy"); mk2(irbxy, "irbxy");
    mk2(trxy, "trxy"); mk2(evcxy, "evcxy"); mk2(chleafxy, "chleafxy"); mk2(chucxy, "chucxy");
    mk2(chv2xy, "chv2xy"); mk2(chb2xy, "chb2xy"); mk2(chstarxy, "chstarxy");
    mk2(acc_ssoilxy, "acc_ssoil"); mk2(acc_qinsurxy, "acc_qinsur"); mk2(acc_qsevaxy, "acc_qseva");
    mk2(eflxbxy, "eflxbxy");
    mk2(acc_dwaterxy, "acc_dwaterxy"); mk2(acc_prcpxy, "acc_prcpxy"); mk2(acc_ecanxy, "acc_ecanxy");
    mk2(acc_etranxy, "acc_etranxy"); mk2(acc_edirxy, "acc_edirxy"); mk2(acc_glaflwxy, "acc_glaflwxy");
    mk2(fsatxy, "fsatxy"); mk2(wsurfxy, "wsurfxy");
    isnowxy = IntField2(g, "isnowxy"); cropcat = IntField2(g, "cropcat"); pgsxy = IntField2(g, "pgsxy");
    isnowxy.upload(std::vector<int>(isnowxy.layout().total, 0));
    cropcat.upload(std::vector<int>(cropcat.layout().total, 0));
    pgsxy.upload(std::vector<int>(pgsxy.layout().total, 0));
    noahmp_ranland = IntField2(g, "noahmp_ranland");
    noahmp_ranland.upload(std::vector<int>(noahmp_ranland.layout().total, 0));
    Grid gsno = g; gsno.nz = noahmp::kMaxSnowLayers;
    Grid gsnso = g; gsnso.nz = noahmp::kMaxSnowLayers + o.num_soil_layers;
    Grid gband = g; gband.nz = noahmp::kNumRadBands;
    mk3(tsnoxy, gsno, "tsnoxy"); mk3(snicexy, gsno, "snicexy"); mk3(snliqxy, gsno, "snliqxy");
    mk3(zsnsoxy, gsnso, "zsnsoxy");
    mk3(albsoildirxy, gband, "albsoildirxy"); mk3(albsoildifxy, gband, "albsoildifxy");
    mk3(smoiseq, gs_, "smoiseq"); mk3(acc_etranixy, gs_, "acc_etrani");
    if (!noahmp::read_noahmp_tables(o.table_dir, o.mminlu, noahmp_tables_))
      throw std::runtime_error("PhysicsSuite: cannot read NoahmpTable.TBL from " + o.table_dir);
    d_noahmp_tables_ = static_cast<noahmp::NoahmpTables*>(dev_alloc(sizeof(noahmp_tables_)));
    copy_to_dev(d_noahmp_tables_, &noahmp_tables_, sizeof(noahmp_tables_));
  }
  if (o.sf_sfclay_physics == 1) {
    sfclayrev::SFClayRevTables<real> h{};
    sfclayrev::init_sfclayrev_tables(h);
    d_sfclay_tables_ = static_cast<sfclayrev::SFClayRevTables<real>*>(dev_alloc(sizeof(h)));
    copy_to_dev(d_sfclay_tables_, &h, sizeof(h));
  }
  if (o.sf_sfclay_physics == 2) {
    lowlyr.upload(std::vector<int>(lowlyr.layout().total, 1));  // myjsfcinit: LOWLYR = 1
    ust.fill_host([](int, int, int) { return 0.1; });           // myjsfcinit: USTAR = 0.1
  }
  if (o.sf_sfclay_physics == 4) {  // qnsesfcinit (not restart): LOWLYR = 1, USTAR = 0.1, the tables
    lowlyr.upload(std::vector<int>(lowlyr.layout().total, 1));
    ust.fill_host([](int, int, int) { return 0.1; });
    qnsesfc_tables_ = std::make_unique<sf_qnsesfc::QNSESFCTableManager>();
  }
  if (o.sf_sfclay_physics == 5) {  // mynnsfc_init -> psi_init
    mynnsfc::PsiTables* h = new mynnsfc::PsiTables;
    mynnsfc::psi_init(*h);
    d_mynn_psi_ = static_cast<mynnsfc::PsiTables*>(dev_alloc(sizeof(*h)));
    copy_to_dev(d_mynn_psi_, h, sizeof(*h));
    delete h;
    cqs = Field2(g, Stagger::M, "cqs");
  }
  if (o.bl_pbl_physics == 5) {
    mk3(qke, g, "qke"); mk3(tsq, g, "tsq"); mk3(qsq, g, "qsq"); mk3(cov, g, "cov"); mk3(sh3d, g, "sh3d");
    mk3(sm3d, g, "sm3d"); mk3(qc_bl, g, "qc_bl"); mk3(qi_bl, g, "qi_bl"); mk3(cldfra_bl, g, "cldfra_bl");
    maxwidth = Field2(g, Stagger::M, "maxwidth"); maxmf = Field2(g, Stagger::M, "maxmf");
    ztop_plume = Field2(g, Stagger::M, "ztop_plume"); excess_h = Field2(g, Stagger::M, "excess_h");
    excess_q = Field2(g, Stagger::M, "excess_q");
    if (o.bl_mynn_output > 0) {
      mk3(edmf_a, g, "edmf_a"); mk3(edmf_w, g, "edmf_w"); mk3(edmf_thl, g, "edmf_thl"); mk3(edmf_qt, g, "edmf_qt");
      mk3(edmf_ent, g, "edmf_ent"); mk3(edmf_qc, g, "edmf_qc");
    }
    // mynnedmf's column arrays and DMP_mf's plume arrays in the GPU's work buffer (pbl_driver: run_mynn_gpu, 48 or
    // kMaxLevels levels)
    column_work_reserve(g.columns(),
                        g.nz <= 48 ? mynnedmf::kWorkBytes<48> : mynnedmf::kWorkBytes<mynnedmf::kMaxLevels>);
    if (o.tke_budget == 1) {
      mk3(qshear, g, "qshear"); mk3(qbuoy, g, "qbuoy"); mk3(qdiss, g, "qdiss"); mk3(qwt, g, "qwt");
      mk3(dqke, g, "dqke");
    }
  }
  if (o.grav_settling > 0) {
    vdfg = Field2(g, Stagger::M, "vdfg");
    dfgdp = Field2(g, Stagger::M, "dfgdp");
  }
  if (o.bl_pbl_physics == 2) {
    myjpbl::myjpbl_reserve(g.columns());  // CUDA FP64 / FP32 identity: its column arrays in the work buffer
    lowlyr.upload(std::vector<int>(lowlyr.layout().total, 1));
    tke_pbl.fill_host([](int, int, int) { return 0.2; });       // myjpblinit: TKE_MYJ = EPSQ2 = 0.2
  }
  if (o.bl_pbl_physics == 4) {  // qnsepblinit (not restart): TKE_PBL = EPSQ2L = 0.01 (a restart reads it from wrfrst)
    qnsepbl::qnsepbl_reserve(g.columns());  // CUDA FP64 / FP32 identity: its column arrays in the work buffer
    tke_pbl.fill_host([](int, int, int) { return 0.01; });
    // mfshconvpblinit zeroes the EDKF diagnostics only (not kept here); RC_MF starts at the Registry's 0
    if (o.mfshconv == 1) {
      mfshconv::mfshconv_reserve(g.columns());
      mk3(rc_mf, g, "rc_mf");
    }
  }
  if (o.bl_pbl_physics == 8) {  // boulacinit (not restart): TKE_PBL = 0.0001 (a restart reads it from wrfrst)
    tke_pbl.fill_host([](int, int, int) { return 0.0001; });
    mk3(wu_tur, g, "wu_tur"); mk3(wv_tur, g, "wv_tur"); mk3(wt_tur, g, "wt_tur"); mk3(wq_tur, g, "wq_tur");
  }
  // the cumulus scheme's column arrays in the GPU's work buffer
  column_work_reserve(g.columns(), suite_detail::cumulus_work_bytes(o.cu_physics, g.nz));
  if (o.gwd_opt == 1) column_work_reserve(g.columns(), suite_detail::gwdo_work_bytes());
  if (o.cu_physics == 2) {  // bmjinit (module_cu_bmj.F:1813-2077): the tables, CLDEFI = AVGEFI, LOWLYR = 1
    using namespace wrfc;
    auto h_bmj = std::make_unique<cu_bmj::BmjTables<real>>();
    cu_bmj::init_bmj_tables<real>(*h_bmj, cp, r_d);
    d_bmj_tables_ = static_cast<cu_bmj::BmjTables<real>*>(dev_alloc(sizeof(*h_bmj)));
    copy_to_dev(d_bmj_tables_, h_bmj.get(), sizeof(*h_bmj));
    cldefi = Field2(g, Stagger::M, "cldefi");
    convcld = Field2(g, Stagger::M, "convcld");
    mk3(ccldfra, g, "ccldfra"); mk3(qcconv, g, "qcconv"); mk3(qiconv, g, "qiconv");
    cldefi.fill_host([](int, int, int) { return double(cu_bmj::BmjC<real>::AVGEFI); });
    lowlyr.upload(std::vector<int>(lowlyr.layout().total, 1));
  }
  if (o.cu_physics == 1 || o.cu_physics == 11) {  // kf_eta_init / mskf_init (MSKF_LUTAB: the same tables)
    if (o.cu_physics == 1) cu_kf::kf_reserve<real>(g.columns(), g.nz);  // CUDA FP64 / FP32 identity: its column arrays in the work buffer
    using namespace wrfc;
    cu_kf::KFTables<real> h_kf{};
    cu_kf::init_kf_tables(h_kf, svp1, svp2, svp3, svpt0);
    d_kf_tables_ = static_cast<cu_kf::KFTables<real>*>(dev_alloc(sizeof(h_kf)));
    copy_to_dev(d_kf_tables_, &h_kf, sizeof(h_kf));
    nca.fill_host([](int, int, int) { return -100.0; });  // kf_eta_init default for non-restart
  }
  // bldt = 0: every step; otherwise WRF stepbl = nint(bldt*60/dt), at least 1 (REAL: float in a real*4 build)
  stepbl = o.bldt == 0 ? 1 : int(std::lround(real(o.bldt) * real(60.) / real(g.dt)));
  if (stepbl < 1) stepbl = 1;
  // cu_init (module_physics_init.F:4025-4026): STEPCU = max(nint(CUDT*60./DT), 1)
  stepcu = int(std::lround(real(o.cudt) * real(60.) / real(g.dt)));
  if (stepcu < 1) stepcu = 1;
  // fg_init (module_physics_init.F:4953-4954): STEPFG = max(nint(FGDT*60./DT), 1)
  stepfg = int(std::lround(real(o.fdda.fgdt) * real(60.) / real(g.dt)));
  if (stepfg < 1) stepfg = 1;
  // Registry packages prec_acc (prec_acc_opt == 1), bucketropt (bucketr_opt == 1), bucketfopt (bucketf_opt == 1)
  if (o.prec_acc_opt) {
    prec_acc_c = Field2(g, Stagger::M, "prec_acc_c");
    prec_acc_nc = Field2(g, Stagger::M, "prec_acc_nc");
    snow_acc_nc = Field2(g, Stagger::M, "snow_acc_nc");
  }
  if (o.bucket_mm > 0) {
    i_rainc = IntField2(g, "i_rainc");
    i_rainnc = IntField2(g, "i_rainnc");
  }
  if (o.bucket_j > 0) {
    const std::array<Field2*, 16> ac = acrad();
    for (std::size_t k = 0; k < ac.size(); ++k) i_acrad[k] = IntField2(g, "i_" + ac[k]->name());
  }
  if (o.output_diagnostics == 1) {  // Registry package maxmin_output (output_diagnostics == 1)
    static const char* const names[] = {
        "t2min", "t2max", "tt2min", "tt2max", "t2mean", "t2std", "q2min", "q2max", "tq2min", "tq2max", "q2mean",
        "q2std", "skintempmin", "skintempmax", "tskintempmin", "tskintempmax", "skintempmean", "skintempstd",
        "u10max", "v10max", "spduv10max", "tspduv10max", "u10mean", "v10mean", "spduv10mean", "u10std", "v10std",
        "spduv10std", "raincvmax", "rainncvmax", "traincvmax", "trainncvmax", "raincvmean", "rainncvmean",
        "raincvstd", "rainncvstd"};
    clwrf_ = {&t2min, &t2max, &tt2min, &tt2max, &t2mean, &t2std, &q2min, &q2max, &tq2min, &tq2max, &q2mean, &q2std,
              &skintempmin, &skintempmax, &tskintempmin, &tskintempmax, &skintempmean, &skintempstd, &u10max,
              &v10max, &spduv10max, &tspduv10max, &u10mean, &v10mean, &spduv10mean, &u10std, &v10std, &spduv10std,
              &raincvmax, &rainncvmax, &traincvmax, &trainncvmax, &raincvmean, &rainncvmean, &raincvstd,
              &rainncvstd};
    for (std::size_t k = 0; k < clwrf_.size(); ++k) *clwrf_[k] = Field2(g, Stagger::M, names[k]);
  }
  if (o.sf_lake_physics == 1) lake_ = std::make_unique<LakeFields>(g);
  if (o.nwp_diagnostics == 1) {  // Registry package nwp_output, REFD_MAX (radar_refl), UH and the per-step sums
    static const char* const names[] = {"wspd10max", "w_up_max", "w_dn_max", "up_heli_max", "w_mean", "grpl_max",
                                        "hail_maxk1", "hail_max2d", "refd_max", "uh"};
    nwp_ = {&wspd10max, &w_up_max, &w_dn_max, &up_heli_max, &w_mean, &grpl_max, &hail_maxk1, &hail_max2d, &refd_max,
            &uh};
    for (std::size_t k = 0; k < nwp_.size(); ++k) *nwp_[k] = Field2(g, Stagger::M, names[k]);
    w_colmean = Field2(g, Stagger::M, "w_colmean");
    numcolpts = Field2(g, Stagger::M, "numcolpts");
    grpl_colint = Field2(g, Stagger::M, "grpl_colint");
    uh_ok_ = Field2(g, Stagger::M, "uh_ok");
    Grid gp = g;
    gp.nz = g.nz + 1;
    nwp_zx0_ = Field3(gp, Stagger::U, "nwp_zx0");
    nwp_zy0_ = Field3(gp, Stagger::V, "nwp_zy0");
    nwp_rdzw0_ = Field3(g, Stagger::M, "nwp_rdzw0");  // also the zero REFL_10CM of a run without one
  }
}

PhysicsSuite::LakeFields::LakeFields(const Grid& g) {
  for (auto [f, n] : std::initializer_list<std::pair<Field2*, const char*>>{
           {&lakedepth2d, "lakedepth2d"}, {&savedtke12d, "savedtke12d"}, {&snowdp2d, "snowdp2d"},
           {&h2osno2d, "h2osno2d"}, {&snl2d, "snl2d"}, {&t_grnd2d, "t_grnd2d"}, {&xlat, "xlat_lake"}})
    *f = Field2(g, Stagger::M, n);
  Grid g10 = g, g15 = g, g16 = g;
  g10.nz = 10; g15.nz = 15; g16.nz = 16;
  for (auto [f, n] : std::initializer_list<std::pair<Field3*, const char*>>{
           {&t_lake3d, "t_lake3d"}, {&lake_icefrac3d, "lake_icefrac3d"}, {&z_lake3d, "z_lake3d"},
           {&dz_lake3d, "dz_lake3d"}, {&watsat3d, "watsat3d"}, {&csol3d, "csol3d"}, {&tkmg3d, "tkmg3d"},
           {&tkdry3d, "tkdry3d"}, {&tksatu3d, "tksatu3d"}})
    *f = Field3(g10, Stagger::M, n);
  for (auto [f, n] : std::initializer_list<std::pair<Field3*, const char*>>{
           {&t_soisno3d, "t_soisno3d"}, {&h2osoi_ice3d, "h2osoi_ice3d"}, {&h2osoi_liq3d, "h2osoi_liq3d"},
           {&h2osoi_vol3d, "h2osoi_vol3d"}, {&z3d, "z3d"}, {&dz3d, "dz3d"}})
    *f = Field3(g15, Stagger::M, n);
  zi3d = Field3(g16, Stagger::M, "zi3d");
}

std::array<Field2*, 16> PhysicsSuite::acrad() {
  return {&acswupt, &acswuptc, &acswdnt, &acswdntc, &acswupb, &acswupbc, &acswdnb, &acswdnbc,
          &aclwupt, &aclwuptc, &aclwdnt, &aclwdntc, &aclwupb, &aclwupbc, &aclwdnb, &aclwdnbc};
}

IntField2* PhysicsSuite::bucket_int(const std::string& name) {
  if (o_.bucket_mm > 0 && name == "i_rainc") return &i_rainc;
  if (o_.bucket_mm > 0 && name == "i_rainnc") return &i_rainnc;
  if (o_.bucket_j > 0)
    for (IntField2& f : i_acrad)
      if (f.name() == name) return &f;
  return nullptr;
}

void PhysicsSuite::init_radiation(const std::vector<double>& xlat, const std::vector<double>& xlong) {
  if (!radiation_on()) return;
  rad_ = std::make_unique<RadiationDriver>(g_, o_.rad, std::vector<::cppwrf::phys::rb>(xlat.begin(), xlat.end()),
                                             std::vector<::cppwrf::phys::rb>(xlong.begin(), xlong.end()));
}

void PhysicsSuite::move_latlon(const std::vector<double>& xlat, const std::vector<double>& xlong) {
  if (!rad_) return;
  rad_->set_latlon(std::vector<::cppwrf::phys::rb>(xlat.begin(), xlat.end()),
                   std::vector<::cppwrf::phys::rb>(xlong.begin(), xlong.end()));
}

void PhysicsSuite::init_topo(const std::vector<double>& ht, const std::vector<double>& msftx,
                             const std::vector<double>& msfty, const std::vector<double>& sina,
                             const std::vector<double>& cosa, const std::vector<double>& xlat,
                             const std::vector<double>& xlong, const std::vector<double>& xland,
                             const std::vector<double>& var_sso, const std::vector<double>& var2d) {
  const int nx = g_.nx, ny = g_.ny;
  auto put = [&](Field2& f, const std::vector<double>& a) {
    f.fill_host([&](int i, int j, int) { return a[i + std::size_t(nx) * j]; });
  };
  // start_em (not a restart): a real-data domain has specified boundaries (no periodic neighbours)
  const topo::Slopes sl = topo::start_em_slopes(nx, ny, g_.dx, g_.dy, false, false, ht, &msftx, &msfty, &sina, &cosa);
  std::vector<double> ct, ct2;
  topo::start_em_ctopo(o_.topo_wind, xland, var_sso, var2d, sl.lap_hgt, ct, ct2);
  put(ctopo, ct);
  put(ctopo2, ct2);
  if (!topo_) return;
  TopoFields& t = *topo_;
  put(t.slope, sl.slope);
  put(t.slp_azi, sl.slp_azi);
  {  // ht_loc with WRF's halo (topo::ht_bc) over the whole allocation
    const Layout& L = t.ht_loc.layout();
    std::vector<real> h(L.total, real(0));
    for (int j = L.wj0; j < L.wj1; ++j)
      for (int i = L.wi0; i < L.wi1; ++i) h[L.index(i, j, 0)] = real(topo::ht_bc(ht, nx, ny, i, j));
    copy_to_dev(t.ht_loc.data() - L.offset, h.data(), L.total * sizeof(real));
  }
  put(t.xlat, xlat);
  put(t.xlong, xlong);
  put(t.sina, sina);
  put(t.cosa, cosa);
}

void PhysicsSuite::topo_shading_step() {
  // pre_radiation_driver: the first step and the steps of the radiation calls by the step count (STEPRA)
  const int stepra =
      rad_ ? rad_->stepra()
           : (o_.rad.radt == 0 ? 1 : CPPWRF_STD_MAX(1, int(std::lround(real(o_.rad.radt) * real(60.) / real(g_.dt)))));
  if (!(itimestep == 1 || itimestep % stepra == 1 + o_.rad.ra_call_offset)) return;
  TopoFields& t = *topo_;
  const rb julian = wrf_julian(o_.rad.julyr, o_.rad.julday, o_.rad.gmt, clock_since_start());
  rb declin = 0, solcon = 0;
  radconst(julian, declin, solcon);
  const real xtime = real(clock_xtime()), radfrq = real(o_.rad.radt);
  const real xt24 = std::fmod(xtime + radfrq * real(0.5), real(1440.));
  const real dx = real(g_.dx), dy = real(g_.dy);
  const int gpshad = int(real(o_.shadlen) / dx + real(1.));
  if (topo_nested) {
    // spec_bdyfield (spec_zone 2): the boundary's HT_SHAD from HT_SHAD_B*; toposhad_init (iter 1, nested): HT_SHAD
    // of the interior, and at the boundary's 2 rows a higher HT_SHAD raises the call's ht_loc (shadowmask 1)
    t.ht_loc_call.copy_from(t.ht_loc);
    column_for(g_.columns(), topo::KTopoShadInitNested{t.ht_shad_b.cview(), t.ht_loc_call.view(), t.ht_shad.view(),
                                                       t.shadowmask.view(), g_.nx, g_.ny});
  }
  Field2& hl = topo_nested ? t.ht_loc_call : t.ht_loc;
  column_for(g_.columns(), topo::KTopoShad{t.xlat.cview(), t.xlong.cview(), t.sina.cview(), t.cosa.cview(),
                                           hl.cview(), t.ht_shad.view(), t.shadowmask.view(), xt24,
                                           real(o_.rad.gmt), real(declin), dx, dy, gpshad, g_.nx, g_.ny,
                                           topo_nested});
}

void PhysicsSuite::topo_shading_force() {
  if (topo_ && o_.topo_shading == 1) topo_->ht_shad_b.copy_from(topo_->ht_shad);
}

namespace {
// phy_init (module_physics_init.F:1287-1301): the tmn_update state from TMN
struct KTmnUpdateInit {
  C2 tmn;
  V2 tyr, tyra, tdly;
  V3 tlag;
  int lagday;
  CPPWRF_HD void operator()(int i, int j) const {
    tyr(i, j) = tmn(i, j);
    tyra(i, j) = real(0.0);
    tdly(i, j) = real(0.0);
    for (int n = 0; n < lagday; ++n) tlag(i, j, n) = tmn(i, j);
  }
};
}  // namespace

void PhysicsSuite::init_tmn_update() {
  if (o_.tmn_update != 1) return;
  nyear = 1;
  nday = real(0.);
  column_for(g_.columns(), KTmnUpdateInit{tmn.cview(), tyr.view(), tyra.view(), tdly.view(), tlag.view(), o_.lagday});
}

namespace {
// urban_var_init (module_sf_urban.F:3525-4044) for sf_urban_physics = 1, not a restart, without NUDAPT morphology
struct KUrbanInit {
  CI2 ivgtyp;
  C2 tsk, hgt;
  C3 tslb;
  V2 frc, tr, tb, tg, tc, qc, uc, xxxr, xxxb, xxxg, xxxc, sh, lh, g, rn, ts, fhr, fhb, fhg, tgr, tvg, tt;
  V3 trl, tbl, tgl, tgrl, tvgl, smr, smg;
  I2 utype;
  int isurban, use_wudapt_lcz, icate, nsoil;
  int lcz[11];
  real frc_tbl[urban::kMaxUrbCat];
  CPPWRF_HD void operator()(int i, int j) const {
    sh(i, j) = real(0.);
    lh(i, j) = real(0.);
    g(i, j) = real(0.);
    rn(i, j) = real(0.);
    int ut = 0;
    if (ivgtyp(i, j) == isurban) {
      ut = use_wudapt_lcz == 0 ? 2 : 5;  // high-intensity / open mid-rise
    } else {
      for (int n = 0; n < 11; ++n)
        if (ivgtyp(i, j) == lcz[n]) { ut = n + 1; break; }
    }
    utype(i, j) = ut;
    if (ut > 0) {
      // HGT_URB2D > 0: NUDAPT morphology (not ported); LP, LB, HGT, MH, STDH, LF are 0 otherwise (WrfHistory)
      if (hgt(i, j) > real(0.)) {
        raise_fatal(kFatalUrbanInput);
        return;
      }
      // a class beyond the table: WRF reads FRC_URB_TBL past its categories when FRC_URB2D is not in (0, 1], and
      // phy_init then stops on the classes beyond the table (init_urban below); the fraction is not used
      const bool frc_ok = frc(i, j) > real(0) && frc(i, j) <= real(1.);
      if (!frc_ok) frc(i, j) = ut <= icate ? frc_tbl[ut - 1] : real(0.);
    } else {
      frc(i, j) = real(0.);
    }
    qc(i, j) = real(0.01);
    xxxr(i, j) = real(0.);
    xxxb(i, j) = real(0.);
    xxxg(i, j) = real(0.);
    xxxc(i, j) = real(0.);
    fhr(i, j) = real(0.);
    fhb(i, j) = real(0.);
    fhg(i, j) = real(0.);
    const real t0 = tsk(i, j) + real(0.);
    tgr(i, j) = t0;
    tvg(i, j) = t0;
    tt(i, j) = t0;
    tc(i, j) = t0;
    tr(i, j) = t0;
    tb(i, j) = t0;
    tg(i, j) = t0;
    ts(i, j) = t0;
    const real l1 = tslb(i, j, 0), l2 = tslb(i, j, 1), l3 = tslb(i, j, 2);
    const real lay[4] = {l1 + real(0.), real(0.5) * (l1 + l2), l2 + real(0.), l2 + (l3 - l2) * real(0.29)};
    for (int k = 0; k < 4; ++k) {
      trl(i, j, k) = lay[k];
      tgrl(i, j, k) = lay[k];
      tvgl(i, j, k) = lay[k];
      tbl(i, j, k) = lay[k];
      smr(i, j, k) = k < 3 ? real(0.2) : real(0.);
      smg(i, j, k) = k < 3 ? real(0.2) : real(0.0);
    }
    for (int k = 0; k < nsoil; ++k) tgl(i, j, k) = tslb(i, j, k) + real(0.);
  }
};
}  // namespace

void PhysicsSuite::init_lake(const std::vector<double>& ht, const std::vector<double>& lake_depth, int lakeflag,
                             int lake_depth_flag, std::vector<double>* xland_host) {
  if (!lake_) return;
  LakeFields& lk = *lake_;
  const int nx = g_.nx;
  lake::LakeIniOptions lo;
  lo.lake_min_elev = real(o_.lake_min_elev);
  lo.lakedepth_default = real(o_.lakedepth_default);
  lo.xice_threshold = real(0.5);  // bl_init: fractional_seaice = 0
  lo.lakeflag = lakeflag;
  lo.use_lakedepth = o_.use_lakedepth;
  lo.iswater = o_.iswater;
  lo.lake_depth_flag = lake_depth_flag;
  std::vector<real> htsk, hsnow, hxice, hxland, hmask;
  std::vector<int> hivg, hisl;
  tsk.download(htsk); snow.download(hsnow); xice.download(hxice); xland.download(hxland); lakemask.download(hmask);
  ivgtyp.download(hivg); isltyp.download(hisl);
  const Layout& L = tsk.layout();
  const Layout& Li = ivgtyp.layout();
  std::vector<lake::LakeIniIn> pts;
  std::vector<int> iv;
  std::vector<real> xl, xi, lm;
  for (int j = L.j0(); j < L.j1(); ++j)  // the patch, WRF's tile
    for (int i = L.i0(); i < L.i1(); ++i) {
      const std::size_t q = L.index(i, j, 0), qi = Li.index(i, j, 0), p = std::size_t(i) + std::size_t(nx) * j;
      pts.push_back({real(ht[p]), hsnow[q], htsk[q], lake_depth.empty() ? real(0) : real(lake_depth[p]), hisl[qi]});
      iv.push_back(hivg[qi]); xl.push_back(hxland[q]); xi.push_back(hxice[q]); lm.push_back(hmask[q]);
    }
  // lakeini leaves SAVEDTKE12D, T_GRND2D, WATSAT3D, CSOL3D, TKMG3D, TKDRY3D, TKSATU3D, ZI3D and H2OSOI_VOL3D as
  // they are off the lakes (zero at the start; on a nest the parent's, on the parent after the nest's feedback the
  // fed-back values): their values before lakeini
  Field2* keep2[] = {&lk.savedtke12d, &lk.t_grnd2d};
  Field3* keep3[] = {&lk.watsat3d, &lk.csol3d, &lk.tkmg3d, &lk.tkdry3d, &lk.tksatu3d, &lk.zi3d, &lk.h2osoi_vol3d};
  std::vector<std::vector<real>> prior2(2), prior3(7);
  for (int f = 0; f < 2; ++f) keep2[f]->download(prior2[f]);
  for (int f = 0; f < 7; ++f) keep3[f]->download(prior3[f]);
  std::vector<lake::LakeInitPoint> st;
  lake::lakeini_points(lo, pts, iv, xl, xi, lm, st);
  std::size_t n = 0;
  for (int j = L.j0(); j < L.j1(); ++j)
    for (int i = L.i0(); i < L.i1(); ++i, ++n) {
      const std::size_t q = L.index(i, j, 0), qi = Li.index(i, j, 0);
      hivg[qi] = iv[n]; hxland[q] = xl[n]; hxice[q] = xi[n]; hmask[q] = lm[n];
      if (xland_host) (*xland_host)[std::size_t(i) + std::size_t(nx) * j] = double(xl[n]);
    }
  copy_to_dev(xland.data() - L.offset, hxland.data(), xland.bytes());
  copy_to_dev(xice.data() - L.offset, hxice.data(), xice.bytes());
  copy_to_dev(lakemask.data() - L.offset, hmask.data(), lakemask.bytes());
  ivgtyp.upload(hivg);
  // the patch point's index in st
  auto at = [&](int i, int j) -> const lake::LakeInitPoint& {
    return st[std::size_t(j - L.j0()) * std::size_t(L.i1() - L.i0()) + std::size_t(i - L.i0())];
  };
  lk.lakedepth2d.fill_host([&](int i, int j, int) { return at(i, j).lakedepth2d; });
  lk.savedtke12d.fill_host([&](int i, int j, int) { return at(i, j).savedtke12d; });
  lk.snowdp2d.fill_host([&](int i, int j, int) { return at(i, j).snowdp2d; });
  lk.h2osno2d.fill_host([&](int i, int j, int) { return at(i, j).h2osno2d; });
  lk.snl2d.fill_host([&](int i, int j, int) { return at(i, j).snl2d; });
  lk.t_grnd2d.fill_host([&](int i, int j, int) { return at(i, j).t_grnd2d; });
  // levels: lake_sll k = level - 1, lake_ssl k = level + 4, lake_intl k = level + 5
  lk.t_lake3d.fill_host([&](int i, int j, int k) { return at(i, j).t_lake[k + 1]; });
  lk.lake_icefrac3d.fill_host([&](int i, int j, int k) { return at(i, j).lake_icefrac[k + 1]; });
  lk.z_lake3d.fill_host([&](int i, int j, int k) { return at(i, j).z_lake[k + 1]; });
  lk.dz_lake3d.fill_host([&](int i, int j, int k) { return at(i, j).dz_lake[k + 1]; });
  lk.watsat3d.fill_host([&](int i, int j, int k) { return at(i, j).watsat[k + 1]; });
  lk.csol3d.fill_host([&](int i, int j, int k) { return at(i, j).csol[k + 1]; });
  lk.tkmg3d.fill_host([&](int i, int j, int k) { return at(i, j).tkmg[k + 1]; });
  lk.tkdry3d.fill_host([&](int i, int j, int k) { return at(i, j).tkdry[k + 1]; });
  lk.tksatu3d.fill_host([&](int i, int j, int k) { return at(i, j).tksatu[k + 1]; });
  lk.t_soisno3d.fill_host([&](int i, int j, int k) { return at(i, j).t_soisno[k]; });
  lk.h2osoi_ice3d.fill_host([&](int i, int j, int k) { return at(i, j).h2osoi_ice[k]; });
  lk.h2osoi_liq3d.fill_host([&](int i, int j, int k) { return at(i, j).h2osoi_liq[k]; });
  lk.h2osoi_vol3d.fill_host([&](int i, int j, int k) { return at(i, j).h2osoi_vol[k]; });
  lk.z3d.fill_host([&](int i, int j, int k) { return at(i, j).z[k]; });
  lk.dz3d.fill_host([&](int i, int j, int k) { return at(i, j).dz[k]; });
  lk.zi3d.fill_host([&](int i, int j, int k) { return at(i, j).zi[k]; });
  // off the lakes (LAKEMASK /= 1 after lakeini, both LAKEFLAG branches): the values before lakeini again
  auto restore = [&](auto& f, const std::vector<real>& prior) {
    std::vector<real> h;
    f.download(h);
    const Layout& LF = f.layout();
    const int nk = std::max(1, LF.nz);
    for (int j = L.j0(); j < L.j1(); ++j)
      for (int i = L.i0(); i < L.i1(); ++i) {
        if (hmask[L.index(i, j, 0)] == real(1)) continue;
        for (int k = 0; k < nk; ++k) h[LF.index(i, j, k)] = prior[LF.index(i, j, k)];
      }
    copy_to_dev(f.data() - LF.offset, h.data(), f.bytes());
  };
  for (int f = 0; f < 2; ++f) restore(*keep2[f], prior2[f]);
  for (int f = 0; f < 7; ++f) restore(*keep3[f], prior3[f]);
}

void PhysicsSuite::init_urban(const std::vector<double>& frc_in, const std::vector<double>& hgt_urb) {
  if (!urb_) return;
  UrbanFields& u = *urb_;
  const int nx = g_.nx;
  auto from = [nx](const std::vector<double>& v) {
    return [&v, nx](int i, int j, int) { return v.empty() ? 0.0 : v[std::size_t(i) + std::size_t(nx) * std::size_t(j)]; };
  };
  u.frc_urb2d.fill_host(from(frc_in));
  u.u10_urb.fill_host(from(hgt_urb));  // scratch: HGT_URB2D for the check
  KUrbanInit k{};
  k.ivgtyp = ivgtyp.cview(); k.tsk = tsk.cview(); k.hgt = u.u10_urb.cview(); k.tslb = tslb.cview();
  k.frc = u.frc_urb2d.view(); k.tr = u.tr_urb2d.view(); k.tb = u.tb_urb2d.view(); k.tg = u.tg_urb2d.view();
  k.tc = u.tc_urb2d.view(); k.qc = u.qc_urb2d.view(); k.uc = u.uc_urb2d.view(); k.xxxr = u.xxxr_urb2d.view();
  k.xxxb = u.xxxb_urb2d.view(); k.xxxg = u.xxxg_urb2d.view(); k.xxxc = u.xxxc_urb2d.view(); k.sh = u.sh_urb2d.view();
  k.lh = u.lh_urb2d.view(); k.g = u.g_urb2d.view(); k.rn = u.rn_urb2d.view(); k.ts = u.ts_urb2d.view();
  k.fhr = u.flxhumr_urb2d.view(); k.fhb = u.flxhumb_urb2d.view(); k.fhg = u.flxhumg_urb2d.view();
  k.tgr = u.tgr_urb2d.view(); k.tvg = u.tvg_urb2d.view(); k.tt = u.tt_urb2d.view();
  k.trl = u.trl_urb3d.view(); k.tbl = u.tbl_urb3d.view(); k.tgl = u.tgl_urb3d.view(); k.tgrl = u.tgrl_urb3d.view();
  k.tvgl = u.tvgl_urb3d.view(); k.smr = u.smr_urb3d.view(); k.smg = u.smg_urb3d.view();
  k.utype = u.utype_urb2d.view();
  k.isurban = o_.isurban; k.use_wudapt_lcz = o_.use_wudapt_lcz; k.icate = urban_tables_.icate;
  k.nsoil = o_.num_soil_layers;
  for (int n = 0; n < 11; ++n) k.lcz[n] = noah_tables_.lcz[n];
  for (int c = 0; c < urban::kMaxUrbCat; ++c) k.frc_tbl[c] = urban_tables_.frc_urb[c];
  column_for(g_.columns(), k);
  fatal_check();
  u.u10_urb.fill_host([](int, int, int) { return 0.0; });
  // phy_init after urban_var_init (module_physics_init.F:3519-3532): MAXVAL(UTYPE_URB2D) over the domain; the LCZ
  // table with only the 3 old urban classes (or no urban point) and the old table with LCZ classes are fatal
  std::vector<int> ut;
  u.utype_urb2d.download(ut);
  const Layout& L = u.utype_urb2d.layout();
  int mx = 0;
  for (int j = L.j0(); j < L.j1(); ++j)
    for (int i = L.i0(); i < L.i1(); ++i) mx = CPPWRF_STD_MAX(mx, ut[L.index(i, j, 0)]);
  const double max_utype = tile::max(double(mx));
  if (o_.use_wudapt_lcz == 0 && max_utype > 3.0)
    throw std::runtime_error("urban: USING 10 WUDAPT LCZ WITHOUT URBPARM_LCZ.TBL. SET USE_WUDAPT_LCZ=1 (WRF stops: "
                             "the land use has LCZ urban classes)");
  if (o_.use_wudapt_lcz == 1 && max_utype <= 3.0)
    throw std::runtime_error("urban: USING URBPARM_LCZ.TBL WITH OLD 3 URBAN CLASSES. SET USE_WUDAPT_LCZ=0 (WRF stops: "
                             "use_wudapt_lcz = 1 and no urban point of the domain has an LCZ class above 3)");
  if (max_utype > double(urban_tables_.icate))
    throw std::runtime_error("sf_urban_physics = 1: an urban class beyond the categories of the URBPARM table is not "
                             "supported (the UCM reads its parameters past the table)");
}

void PhysicsSuite::init_noahmp(bool fndsnowh) {
  if (o_.sf_surface_physics != 4) return;
  noahmp::NoahmpInitKernel k{};
  k.ivgtyp = ivgtyp.cview();
  k.isltyp = isltyp.cview();
  k.tsk = tsk.cview();
  k.xice = xice.cview();
  k.tmn = tmn.view();
  k.snow = snow.view();
  k.snowh = snowh.view();
  k.canwat = canwat.view();
  k.tslb = tslb.view();
  k.smois = smois.view();
  k.sh2o = sh2o.view();
  k.isnowxy = isnowxy.view();
  k.tvxy = tvxy.view();
  k.tgxy = tgxy.view();
  k.canicexy = canicexy.view();
  k.canliqxy = canliqxy.view();
  k.eahxy = eahxy.view();
  k.tahxy = tahxy.view();
  k.cmxy = cmxy.view();
  k.chxy = chxy.view();
  k.fwetxy = fwetxy.view();
  k.sneqvoxy = sneqvoxy.view();
  k.alboldxy = alboldxy.view();
  k.qsnowxy = qsnowxy.view();
  k.qrainxy = qrainxy.view();
  k.wslakexy = wslakexy.view();
  k.zwtxy = zwtxy.view();
  k.waxy = waxy.view();
  k.wtxy = wtxy.view();
  k.lfmassxy = lfmassxy.view();
  k.rtmassxy = rtmassxy.view();
  k.stmassxy = stmassxy.view();
  k.woodxy = woodxy.view();
  k.stblcpxy = stblcpxy.view();
  k.fastcpxy = fastcpxy.view();
  k.xsaixy = xsaixy.view();
  k.lai = lai.view();
  k.grainxy = grainxy.view();
  k.gddxy = gddxy.view();
  k.cropcat = cropcat.view();
  k.t2mvxy = t2mvxy.view();
  k.t2mbxy = t2mbxy.view();
  k.chstarxy = chstarxy.view();
  k.qtdrain = qtdrain.view();
  k.tsnoxy = tsnoxy.view();
  k.snicexy = snicexy.view();
  k.snliqxy = snliqxy.view();
  k.zsnsoxy = zsnsoxy.view();
  k.albsoildirxy = albsoildirxy.view();
  k.albsoildifxy = albsoildifxy.view();
  k.tables = d_noahmp_tables_;
  k.nsoil = o_.num_soil_layers;
  k.nsnow = noahmp::kMaxSnowLayers;
  for (int ns = 0; ns < o_.num_soil_layers; ++ns) k.dzs[ns] = real(dzs[ns]);
  k.fndsnowh = fndsnowh;
  k.restart = false;
  k.iopt_runsub = o_.noahmp.opt_runsub;
  k.iopt_crop = o_.noahmp.opt_crop;
  k.iopt_wetland = o_.noahmp.opt_wetland;
  k.fsatxy = fsatxy.view();
  k.wsurfxy = wsurfxy.view();
  k.sf_urban_physics = o_.noahmp.sf_urban_physics;
  noahmp::run_noahmp_init(k, g_.columns());
}

PhysicsSuite::~PhysicsSuite() {
  if (d_noah_tables_) dev_free(d_noah_tables_);
  if (d_noahmp_tables_) dev_free(d_noahmp_tables_);
  if (d_ruc_tables_) dev_free(d_ruc_tables_);
  if (d_px_tables_) dev_free(d_px_tables_);
  if (d_sfclay_tables_) dev_free(d_sfclay_tables_);
  if (d_kf_tables_) dev_free(d_kf_tables_);
  if (d_bmj_tables_) dev_free(d_bmj_tables_);
  if (d_mynn_psi_) dev_free(d_mynn_psi_);
}

PhysicsSuite::TopoFields::TopoFields(const Grid& g)
    : slope(g, Stagger::M, "topo_slope"), slp_azi(g, Stagger::M, "topo_slp_azi"), ht_loc(g, Stagger::M, "topo_ht_loc"),
      xlat(g, Stagger::M, "topo_xlat"), xlong(g, Stagger::M, "topo_xlong"), sina(g, Stagger::M, "topo_sina"),
      cosa(g, Stagger::M, "topo_cosa"), ht_shad(g, Stagger::M, "ht_shad"), swnorm(g, Stagger::M, "swnorm"),
      gswsave(g, Stagger::M, "topo_gswsave"), shadowmask(g, "shadowmask"), ht_shad_b(g, Stagger::M, "ht_shad_b"),
      ht_loc_call(g, Stagger::M, "topo_ht_loc_call") {}

PhysicsSuite::SeaIceFields::SeaIceFields(const Grid& g) {
  for (Field2* f : {&tsk_local, &tsk_sea, &xland_sea, &mavail_sea, &znt_sea, &z0base_sea, &br_sea, &chs_sea, &chs2_sea,
                    &cqs2_sea, &cpm_sea, &flhc_sea, &flqc_sea, &gz1oz0_sea, &hfx_sea, &qfx_sea, &lh_sea, &mol_sea,
                    &psim_sea, &psih_sea, &fm_sea, &fh_sea, &qgh_sea, &qsfc_sea, &regime_sea, &rmol_sea, &ust_sea,
                    &ustm_sea, &wspd_sea, &zol_sea, &u10_sea, &v10_sea, &th2_sea, &t2_sea, &q2_sea, &ck_sea, &cka_sea,
                    &cd_sea, &cda_sea, &qz0_sea, &thz0_sea, &uz0_sea, &vz0_sea, &pblh_sea, &akhs_sea, &akms_sea,
                    &ct_sea, &tshltr_sea, &th10_sea, &qshltr_sea, &q10_sea, &pshltr_sea, &u10e_sea, &v10e_sea,
                    &regime_hold})
    *f = Field2(g, Stagger::M, "seaice_scratch");
}

PhysicsSuite::UrbanFields::UrbanFields(const Grid& g, const Grid& gs) {
  for (auto [f, n] : std::initializer_list<std::pair<Field2*, const char*>>{
           {&tr_urb2d, "tr_urb2d"}, {&tb_urb2d, "tb_urb2d"}, {&tg_urb2d, "tg_urb2d"}, {&tc_urb2d, "tc_urb2d"},
           {&qc_urb2d, "qc_urb2d"}, {&uc_urb2d, "uc_urb2d"}, {&xxxr_urb2d, "xxxr_urb2d"}, {&xxxb_urb2d, "xxxb_urb2d"},
           {&xxxg_urb2d, "xxxg_urb2d"}, {&xxxc_urb2d, "xxxc_urb2d"}, {&sh_urb2d, "sh_urb2d"}, {&lh_urb2d, "lh_urb2d"},
           {&g_urb2d, "g_urb2d"}, {&rn_urb2d, "rn_urb2d"}, {&ts_urb2d, "ts_urb2d"}, {&frc_urb2d, "frc_urb2d"},
           {&flxhumr_urb2d, "flxhumr_urb2d"}, {&flxhumb_urb2d, "flxhumb_urb2d"}, {&flxhumg_urb2d, "flxhumg_urb2d"},
           {&cmr_sfcdif, "cmr_sfcdif"}, {&chr_sfcdif, "chr_sfcdif"}, {&cmc_sfcdif, "cmc_sfcdif"},
           {&chc_sfcdif, "chc_sfcdif"}, {&tgr_urb2d, "tgr_urb2d"}, {&tvg_urb2d, "tvg_urb2d"}, {&tt_urb2d, "tt_urb2d"},
           {&u10_urb, "u10_urb"}, {&v10_urb, "v10_urb"}, {&psim_urb, "psim_urb"}, {&psih_urb, "psih_urb"},
           {&gz1oz0_urb, "gz1oz0_urb"}, {&akms_urb, "akms_urb"}, {&xlat_urb, "xlat_urb"}})
    *f = Field2(g, Stagger::M, n);
  for (auto [f, n] : std::initializer_list<std::pair<Field3*, const char*>>{
           {&trl_urb3d, "trl_urb3d"}, {&tbl_urb3d, "tbl_urb3d"}, {&tgl_urb3d, "tgl_urb3d"}, {&tgrl_urb3d, "tgrl_urb3d"},
           {&tvgl_urb3d, "tvgl_urb3d"}, {&smr_urb3d, "smr_urb3d"}, {&smg_urb3d, "smg_urb3d"}})
    *f = Field3(gs, Stagger::M, n);
  utype_urb2d = IntField2(g, "utype_urb2d");
  is_urb = IntField2(g, "is_urb");
}

std::vector<std::pair<std::string, Field2*>> PhysicsSuite::carried2() {
  std::vector<std::pair<std::string, Field2*>> v;
  for (Field2* f : {&tsk, &xland, &xice, &lakemask, &water_depth, &mavail, &tmn, &vegfra, &shdmin, &shdmax, &snoalb,
                    &albbck, &albedo, &emiss, &embck, &znt, &z0, &ust, &ustm, &mol, &rmol, &pblh, &hfx, &qfx, &lh,
                    &grdflx, &qsfc, &flhc, &flqc, &wspd, &br, &fm, &fh, &zol, &regime, &u10, &v10, &t2, &th2, &q2,
                    &psfc, &ch, &snow, &snowh, &snowc, &canwat, &lai, &snotime, &qz0, &rainbl, &raincv, &raincv_a,
                    &raincv_b, &rainncv,
                    &rainshv, &sr, &glw, &swdown, &gsw, &smstav, &smstot, &sfcrunoff, &udrunoff, &acsnom, &acsnow,
                    &snopcx, &potevp, &noahres, &sfcevp, &sfcexc, &achfx, &aclhf, &acgrdflx, &dx2d, &var2d, &uoce, &voce,
                    &ctopo, &ctopo2, &ck, &cka, &cd, &cda, &wstar, &delta, &hol, &rainc, &rainsh, &pratec, &pratesh, &nca, &htop, &hbot,
                    &cutop, &cubot, &cuppt, &coszen})
    v.emplace_back("sfc_" + f->name(), f);
  if (myj_family(o_)) {
    for (Field2* f : {&thz0, &uz0, &vz0, &akhs, &akms, &ct, &tshltr, &th10, &qshltr, &q10, &pshltr, &u10e, &v10e, &mixht})
      v.emplace_back("sfc_" + f->name(), f);
  }
  if (o_.sf_sfclay_physics == 5) v.emplace_back("sfc_cqs", &cqs);
  if (o_.bl_pbl_physics == 5)
    for (Field2* f : {&maxwidth, &maxmf, &ztop_plume, &excess_h, &excess_q}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.fractional_seaice == 1 || o_.sst_update == 1) {
    v.emplace_back("sfc_sst", &sst);
    v.emplace_back("sfc_tsk_save", &tsk_save);
  }
  if (o_.sst_update == 1 || o_.sf_lake_physics == 1) v.emplace_back("sfc_xicem", &xicem);
  if (o_.sst_skin == 1) {
    if (o_.fractional_seaice != 1 && o_.sst_update != 1) v.emplace_back("sfc_sst", &sst);
    v.emplace_back("sfc_sstsk", &sstsk);
    v.emplace_back("sfc_dtw", &dtw);
  }
  if (o_.tmn_update == 1)
    for (Field2* f : {&tyr, &tyra, &tdly}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.sf_surface_physics == 3) {  // LSMRUC's state (wrfrst: SOILT1, TSNAV, QVG, QSG, QCG, RHOSNF, ...)
    for (Field2* f : {&soilt1, &tsnav, &qvg, &qsg, &qcg, &dew, &rhosnf, &snowfallac, &precipfr, &acrunoff})
      v.emplace_back("sfc_" + f->name(), f);
    if (o_.sf_sfclay_physics != 5) v.emplace_back("sfc_cqs", &cqs);
  }
  if (o_.sf_surface_physics == 1) {  // THC and CAPG are restart fields (phy_init does not run landuse_init then)
    v.emplace_back("sfc_thc", &thc);
    v.emplace_back("sfc_capg", &capg);
  }
  if (o_.sf_surface_physics == 7)  // Pleim-Xiu: CAPG (r), package pxlsmscheme (rh / r), IMPERV, CANFRA, SST (inputs)
    for (Field2* f : {&capg, &vegf_px, &lai_px, &wwlt_px, &wfc_px, &wsat_px, &clay_px, &csand_px, &fmsand_px, &t2obs,
                      &q2obs, &imperv, &canfra, &sst})
      v.emplace_back("sfc_" + f->name(), f);
  if (rad_)  // radiation diagnostics and their accumulations
    for (Field2* f : {&lwcf, &swcf, &lwupt, &lwuptc, &lwdnt, &lwdntc, &lwupb, &lwupbc, &lwdnb, &lwdnbc, &olr, &swupt, &swuptc, &swdnt, &swdntc, &swupb, &swupbc, &swdnb, &swdnbc, &swvisdir, &swvisdif, &swnirdir, &swnirdif, &swddir, &swddni, &swddif, &swddirc, &swddnic, &diffuse_frac, &aclwupt, &aclwuptc, &aclwdnt, &aclwdntc, &aclwupb, &aclwupbc, &aclwdnb, &aclwdnbc, &acswupt, &acswuptc, &acswdnt, &acswdntc, &acswupb, &acswupbc, &acswdnb, &acswdnbc})
      v.emplace_back("sfc_" + f->name(), f);
  if (o_.prec_acc_opt)
    for (Field2* f : {&prec_acc_c, &prec_acc_nc, &snow_acc_nc}) v.emplace_back("sfc_" + f->name(), f);
  // slope_rad: TOPO_RAD_ADJ reads HRANG (Registry r) until the next radiation call (DIFFUSE_FRAC: with the
  // radiation diagnostics above); SWNORM (r); topo_shading: HT_SHAD (r; HGT_SHAD)
  if (rad_) v.emplace_back("sfc_hrang", &hrang);  // HRANG (Registry r) of the last radiation call
  if (o_.slope_rad == 1) v.emplace_back("sfc_swnorm", &topo_->swnorm);
  // the surface driver's URATX, VRATX, TRATX, RA and RS (Registry r, no package; RS is Noah-MP's below) and the
  // outputs of the calls between bldt / cudt calls: GWDO's DUSFCG, DVSFCG (rh), KF's SHALL (r), AKPBL (r)
  for (Field2* f : {&uratx, &vratx, &tratx, &ra}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.sf_surface_physics != 4) v.emplace_back("sfc_rs", &rs);
  if (o_.gwd_opt == 1)
    for (Field2* f : {&dusfcg, &dvsfcg}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.cu_physics == 1) v.emplace_back("sfc_shall", &shall);
  if (o_.cu_physics != 0) v.emplace_back("sfc_akpbl", &akpbl);
  if (o_.topo_shading == 1) v.emplace_back("sfc_ht_shad", &topo_->ht_shad);
  // SLOPE / SLP_AZI (Registry rdu): a restart reads them (start_em computes them only when not a restart); on a
  // two-way parent the feedback left the nest's values under the nest, not those of the parent's terrain
  if (topo_) {
    v.emplace_back("sfc_topo_slope", &topo_->slope);
    v.emplace_back("sfc_topo_slp_azi", &topo_->slp_azi);
  }
  for (Field2* f : clwrf_) v.emplace_back("sfc_" + f->name(), f);  // output_diagnostics (Registry rh3)
  for (Field2* f : nwp_) v.emplace_back("sfc_" + f->name(), f);  // nwp_diagnostics (Registry r)
  if (o_.fdda.grid_fdda >= 1)  // fdda2d members (Registry i{10}r)
    for (Field2* f : {&mu_ndg_old, &mu_ndg_new}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.cu_physics == 2)  // package bmjscheme and CLDEFI (Registry r)
    for (Field2* f : {&cldefi, &convcld}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.cu_physics == 5)  // Grell-3D: APR_* (Registry r), MASS_FLUX, XMB_SHALLOW
    for (Field2* f : {&apr_gr, &apr_w, &apr_mc, &apr_st, &apr_as, &apr_capma, &apr_capme, &apr_capmi, &mass_flux,
                      &xmb_shallow})
      v.emplace_back("sfc_" + f->name(), f);
  if (o_.sf_surface_physics == 4) {
    for (Field2* f : {&xlat_sfc, &xlong_sfc, &tvxy, &tgxy, &canicexy, &canliqxy, &eahxy, &tahxy, &cmxy, &chxy,
                      &fwetxy, &sneqvoxy, &alboldxy, &qsnowxy, &qrainxy, &wslakexy, &zwtxy, &waxy, &wtxy, &lfmassxy,
                      &rtmassxy, &stmassxy, &woodxy, &stblcpxy, &fastcpxy, &xsaixy, &taussxy, &smcwtdxy, &deeprechxy,
                      &rechxy, &grainxy, &gddxy, &qtdrain, &t2mvxy, &t2mbxy, &q2mvxy, &q2mbxy, &tradxy, &neexy,
                      &gppxy, &nppxy, &fvegxy, &runsfxy, &runsbxy, &ecanxy, &edirxy, &etranxy, &fsaxy, &firaxy,
                      &aparxy, &psnxy, &savxy, &sagxy, &rssunxy, &rsshaxy, &bgapxy, &wgapxy, &tgvxy, &tgbxy, &chvxy,
                      &chbxy, &shgxy, &shcxy, &shbxy, &evgxy, &evbxy, &ghvxy, &ghbxy, &irgxy, &ircxy, &irbxy, &trxy,
                      &evcxy, &chleafxy, &chucxy, &chv2xy, &chb2xy, &chstarxy, &rs, &acc_ssoilxy, &acc_qinsurxy,
                      &acc_qsevaxy, &eflxbxy, &acc_dwaterxy, &acc_prcpxy, &acc_ecanxy, &acc_etranxy, &acc_edirxy, &acc_glaflwxy, &fsatxy, &wsurfxy})
      v.emplace_back("sfc_" + f->name(), f);
  }
  if (lake_)  // package simple_lake (Registry i012rhd)
    for (Field2* f : {&lake_->lakedepth2d, &lake_->savedtke12d, &lake_->snowdp2d, &lake_->h2osno2d, &lake_->snl2d,
                      &lake_->t_grnd2d})
      v.emplace_back("sfc_" + f->name(), f);
  return v;
}

std::vector<std::pair<std::string, Field3*>> PhysicsSuite::carried3() {
  std::vector<std::pair<std::string, Field3*>> v;
  for (Field3* f : {&tslb, &smois, &sh2o, &smcrel, &exch_h, &exch_m, &pt.rthraten, &pt.rublten, &pt.rvblten,
                    &pt.rthblten, &pt.rqvblten, &pt.rqcblten, &pt.rqiblten, &t1_lag_, &w0avg, &cldfra_dp, &cldfra_sh,
                    &qc_cu, &qi_cu, &gd_cloud, &gd_cloud2, &gd_cloud_a, &gd_cloud2_a, &gd_cldfr,
                    &pt.rucuten, &pt.rvcuten, &pt.rthcuten, &pt.rqvcuten, &pt.rqccuten, &pt.rqrcuten,
                    &pt.rqicuten, &pt.rqscuten})
    v.emplace_back("sfc_" + f->name(), f);
  if (o_.tmn_update == 1) v.emplace_back("sfc_tlag", &tlag);
  if (myj_family(o_)) {
    v.emplace_back("sfc_tke_pbl", &tke_pbl);
    v.emplace_back("sfc_el_pbl", &el_pbl);
  }
  if (o_.bl_pbl_physics == 8) {  // BouLac: TKE_PBL (its state), EL_PBL and the fluxes (outputs of every call)
    if (o_.sf_sfclay_physics != 2) {
      v.emplace_back("sfc_tke_pbl", &tke_pbl);
      v.emplace_back("sfc_el_pbl", &el_pbl);
    }
    for (Field3* f : {&wu_tur, &wv_tur, &wt_tur, &wq_tur}) v.emplace_back("sfc_" + f->name(), f);
  }
  if (o_.bl_pbl_physics == 4 && o_.mfshconv == 1) v.emplace_back("sfc_rc_mf", &rc_mf);  // RC_MF (Registry r)
  if (o_.bl_pbl_physics == 5) {
    for (Field3* f : {&qke, &tsq, &qsq, &cov, &sh3d, &sm3d, &qc_bl, &qi_bl, &cldfra_bl})
      v.emplace_back("sfc_" + f->name(), f);
    if (o_.sf_sfclay_physics != 2) v.emplace_back("sfc_el_pbl", &el_pbl);  // with MYJSFC: carried above
    if (o_.bl_mynn_output > 0)
      for (Field3* f : {&edmf_a, &edmf_w, &edmf_thl, &edmf_qt, &edmf_ent, &edmf_qc})
        v.emplace_back("sfc_" + f->name(), f);
    if (o_.tke_budget == 1)
      for (Field3* f : {&qshear, &qbuoy, &qdiss, &qwt, &dqke}) v.emplace_back("sfc_" + f->name(), f);
  }
  if (o_.sf_surface_physics == 3) {
    v.emplace_back("sfc_smfr3d", &smfr3d);
    v.emplace_back("sfc_keepfr3dflag", &keepfr3dflag);
  }
  if (o_.sf_surface_physics == 4) {
    for (Field3* f : {&tsnoxy, &snicexy, &snliqxy, &zsnsoxy, &albsoildirxy, &albsoildifxy, &smoiseq, &acc_etranixy})
      v.emplace_back("sfc_" + f->name(), f);
  }
  if (o_.gwd_opt == 1)  // GWDO's DTAUX3D, DTAUY3D (rh): bl_gwdo's outputs of the last PBL call
    for (Field3* f : {&dtaux3d, &dtauy3d}) v.emplace_back("sfc_" + f->name(), f);
  // O3RAD (Registry r, packages rrtmg_lw / rrtmg_sw): domain 1's ozone of the last radiation call, which a nest's
  // radiation reads (med_nest_force interpolates it to the nest)
  if (rad_ && (o_.rad.ra_lw_physics == 4 || o_.rad.ra_sw_physics == 4)) v.emplace_back("sfc_o3rad", &o3rad);
  if (rad_) {
    v.emplace_back("sfc_cldfra", &cldfra);
    v.emplace_back("sfc_rthratenlw", &rthratenlw);
    v.emplace_back("sfc_rthratensw", &rthratensw);
    v.emplace_back("sfc_rthratenlwc", &rthratenlwc);
    v.emplace_back("sfc_rthratenswc", &rthratenswc);
  }
  if (o_.cu_physics == 5)  // package g3scheme (Registry r); XF_ENS / PR_ENS (state, Registry r)
    for (Field3* f : {&cugd_tten, &cugd_qvten, &cugd_ttens, &cugd_qvtens, &cugd_qcten, &xf_ens, &pr_ens})
      v.emplace_back("sfc_" + f->name(), f);
  if (o_.cu_physics == 16 || o_.cu_physics == 3 || o_.cu_physics == 5) {
    v.emplace_back("sfc_rthften", &pt.rthften);
    v.emplace_back("sfc_rqvften", &pt.rqvften);
  }
  if (o_.cu_physics == 6) v.emplace_back("sfc_rqvften", &pt.rqvften);  // read by the next step's cu_tiedtke
  if (o_.cu_physics == 2)  // package bmjscheme (Registry r)
    for (Field3* f : {&ccldfra, &qcconv, &qiconv}) v.emplace_back("sfc_" + f->name(), f);
  if (o_.fdda.grid_fdda == 1)  // package psufddagd: the analyses (i{10}r), the tendencies (r) and HFX_FDDA (rh)
    for (Field3* f : {&u_ndg_old, &v_ndg_old, &t_ndg_old, &q_ndg_old, &ph_ndg_old, &u_ndg_new, &v_ndg_new, &t_ndg_new,
                      &q_ndg_new, &ph_ndg_new, &hfx_fdda, &pt.rundgdten, &pt.rvndgdten, &pt.rthndgdten, &pt.rqvndgdten})
      v.emplace_back("sfc_" + f->name(), f);
  if (o_.fdda.grid_fdda == 2)  // package spnudging: the analyses (i{10}r) and the tendencies (r); no HFX_FDDA
    for (Field3* f : {&u_ndg_old, &v_ndg_old, &t_ndg_old, &q_ndg_old, &ph_ndg_old, &u_ndg_new, &v_ndg_new, &t_ndg_new,
                      &q_ndg_new, &ph_ndg_new, &pt.rundgdten, &pt.rvndgdten, &pt.rthndgdten, &pt.rqvndgdten,
                      &pt.rphndgdten})
      v.emplace_back("sfc_" + f->name(), f);
  for (Field3* f : {re_cloud_, re_ice_, re_snow_})
    if (f) v.emplace_back("sfc_" + f->name(), f);
  if (lake_) {
    LakeFields& l = *lake_;
    for (Field3* f : {&l.t_lake3d, &l.lake_icefrac3d, &l.z_lake3d, &l.dz_lake3d, &l.t_soisno3d, &l.h2osoi_ice3d,
                      &l.h2osoi_liq3d, &l.h2osoi_vol3d, &l.z3d, &l.dz3d, &l.zi3d, &l.watsat3d, &l.csol3d, &l.tkmg3d,
                      &l.tkdry3d, &l.tksatu3d})
      v.emplace_back("sfc_" + f->name(), f);
  }
  return v;
}

std::vector<std::pair<std::string, IntField2*>> PhysicsSuite::carried_int(bool native) {
  std::vector<std::pair<std::string, IntField2*>> v = {{"sfc_ivgtyp", &ivgtyp}, {"sfc_isltyp", &isltyp}, {"sfc_kpbl", &kpbl}};
  if (native && o_.topo_shading == 1) v.emplace_back("shadowmask", &topo_->shadowmask);
  // Noah-MP's NoahmpIO%RANLAND (a point that ran as land keeps its outputs as water or sea ice): not in WRF's restart
  // stream (NoahmpIO is initialised again), carried by CPPWRF's own file
  if (native && o_.sf_surface_physics == 4) v.emplace_back("noahmp_ranland", &noahmp_ranland);
  if (myj_family(o_)) v.emplace_back("sfc_lowlyr", &lowlyr);
  if (o_.sf_surface_physics == 4) {
    v.emplace_back("sfc_isnowxy", &isnowxy);
    v.emplace_back("sfc_cropcat", &cropcat);
    v.emplace_back("sfc_pgsxy", &pgsxy);
  }
  if (o_.bucket_mm > 0) {
    v.emplace_back("sfc_i_rainc", &i_rainc);
    v.emplace_back("sfc_i_rainnc", &i_rainnc);
  }
  if (o_.bucket_j > 0)
    for (IntField2& f : i_acrad) v.emplace_back("sfc_" + f.name(), &f);
  if (o_.cu_physics == 5)  // package g3scheme (Registry r)
    for (IntField2* f : {&k22_shallow, &kbcon_shallow, &ktop_shallow}) v.emplace_back("sfc_" + f->name(), f);
  return v;
}

void PhysicsSuite::set_dt(double dt) {
  g_.dt = dt;
  gs_.dt = dt;
}

void PhysicsSuite::part1(dyn::State& s, const dyn::BaseState& b, dyn::Tendencies&) {
  ++itimestep;  // solve_em: grid%itimestep = grid%itimestep + 1
  if (rainncv_mp_) rainncv.copy_from(*rainncv_mp_);  // the microphysics' grid%rainncv and grid%sr
  if (sr_mp_) sr.copy_from(*sr_mp_);
  run_phy_prep(s, b, prep, PhyPrepParams{o_.use_theta_m});
  if (o_.topo_shading == 1) topo_shading_step();  // pre_radiation_driver
  if (rad_) {  // radiation_driver: xtime (minutes) and julian of the step start
    // WRF's clock (grid%xtime = minutesSinceSimulationStart, grid%julian = currentDayOfYearReal)
    const double xtime = clock_xtime();
    const double julian = wrf_julian(o_.rad.julyr, o_.rad.julday, o_.rad.gmt, clock_since_start());
    // YR: first_rk_step_part1's WRFU_TimeGet(currentTime, YY=yr), a new year after 31 December
    const int yr = wrf_year(o_.rad.julyr, o_.rad.julday, o_.rad.gmt, clock_since_start());
    auto q = [&](int n) -> const Field3* { return n >= 0 ? &s.q_2[n] : nullptr; };
    RadiationInputs ri{&prep.t_phy, &prep.p_hyd, &prep.p_hyd_w, &prep.pi_phy, &prep.rho, &prep.dz8w,
                       &prep.t8w, &s.q_2[s.P_QV], q(s.P_QC), q(s.P_QI), q(s.P_QS), re_cloud_, re_ice_,
                       re_snow_, &tsk, &albedo, &emiss, &xland, &xice, &snow};
    ri.qr = q(s.P_QR);  // Dudhia SW
    ri.qg = q(s.P_QG);
    ri.ht = &b.ht;
    // check_a_mundo: icloud_bl = 1 needs the MYNN PBL (reset to 0 otherwise)
    if (o_.icloud_bl == 1 && o_.bl_pbl_physics == 5) {
      ri.cldfra_bl = &cldfra_bl;
      ri.qc_bl = &qc_bl;
      ri.qi_bl = &qi_bl;
    }
    if (o_.rad.icloud_cu != 0) {  // cu_rad_feedback
      ri.qc_cu = &qc_cu;
      ri.qi_cu = &qi_cu;
      ri.cldfra_dp = &cldfra_dp;
      ri.cldfra_sh = &cldfra_sh;
    }
    if (o_.rad.bmj_feedback) {  // bmj_rad_feedback with BMJ
      ri.qcconv = &qcconv;
      ri.qiconv = &qiconv;
      ri.ccldfra = &ccldfra;
    }
    RadiationOutputs ro{&pt.rthraten, &glw, &gsw, &swdown, &coszen, &cldfra, &rthratenlw, &rthratensw,
                        &rthratenlwc, &rthratenswc, &o3rad, &lwcf, &swcf, &hrang,
                        {&lwupt, &lwuptc, &lwdnt, &lwdntc, &lwupb, &lwupbc, &lwdnb, &lwdnbc, &olr}, {&swupt, &swuptc, &swdnt, &swdntc, &swupb, &swupbc, &swdnb, &swdnbc},
                        {&swvisdir, &swvisdif, &swnirdir, &swnirdif, &swddir, &swddni, &swddif, &swddirc, &swddnic, &diffuse_frac}};
    rad_->run(itimestep, xtime, julian, yr, ri, ro, adapt_step_flag, wrf_time::real_time<real>(elapsed), &radtacttime);
    vmdump::dump("vm_rad", 1, {&rthratenlw, &rthratensw, &cldfra}, {&glw, &gsw, &swdown, &coszen, &lwupb, &swupb, &olr});
  }
  if (rad_) {  // radiation_driver: accumulated fluxes, every step (DTaccum = DT)
    const real dt = real(g_.dt);
    const Range3D cols{0, g_.nx, 0, g_.ny, 0, 1};
    LaunchBatch<KAccum2, 16> acc;  // 16 independent sums, one launch
    for (auto [ac, x] : std::initializer_list<std::pair<Field2*, const Field2*>>{{&aclwupt, &lwupt}, {&aclwuptc, &lwuptc}, {&aclwdnt, &lwdnt}, {&aclwdntc, &lwdntc}, {&aclwupb, &lwupb}, {&aclwupbc, &lwupbc}, {&aclwdnb, &lwdnb}, {&aclwdnbc, &lwdnbc}, {&acswupt, &swupt}, {&acswuptc, &swuptc}, {&acswdnt, &swdnt}, {&acswdntc, &swdntc}, {&acswupb, &swupb}, {&acswupbc, &swupbc}, {&acswdnb, &swdnb}, {&acswdnbc, &swdnbc}}) {
      if constexpr (kFuseMulAdd) acc.add(cols, KAccum2{ac->view(), x->cview(), dt});
      else column_for(Range2D{0, g_.nx, 0, g_.ny}, KAccum2{ac->view(), x->cview(), dt});  // fast CUDA / HIP FP32: as before
    }
    acc.run();
  }
  vmdump::dump("vm_phy_prep", 1,
               {&prep.th_phy, &prep.pi_phy, &prep.t_phy, &prep.p_hyd, &prep.p_hyd_w, &prep.p8w, &prep.t8w, &prep.rho,
                &prep.dz8w, &prep.z, &prep.u_phy, &prep.v_phy, &prep.p_phy});
  surface_driver(s, b);
  vmdump::dump("vm_surface", 1, {},
               {&hfx, &qfx, &ust, &znt, &mol, &qsfc, &tsk, &flhc, &flqc, &br, &psim, &psih, &wspd, &u10, &v10, &t2,
                &th2, &q2, &lh, &grdflx, &pblh, &regime, &zol, &fm, &fh, &rmol, &canwat});
  pbl_driver(s, b);
  vmdump::dump("vm_pbl", 1, {&pt.rublten, &pt.rvblten, &pt.rthblten, &pt.rqvblten, &exch_h}, {&pblh});
  cumulus_driver(s, b);
  vmdump::dump("vm_cu", 1, {&pt.rthcuten, &pt.rqvcuten, &pt.rqccuten, &pt.rqrcuten, &pt.rqicuten, &pt.rqscuten},
               {&raincv, &nca});
  if (o_.cu_physics == 3 || o_.cu_physics == 5) convtrans_prep(s);  // cu_diag = 1 (check_a_mundo)
  fddagd_driver(s, b);
}

void PhysicsSuite::part2(const dyn::State& s, const dyn::BaseState& b, dyn::Tendencies& t) {
  const CouplingFlags f{radiation_on(), o_.bl_pbl_physics > 0, o_.cu_physics, o_.use_theta_m == 1, o_.fdda.grid_fdda,
                        o_.bl_pbl_physics != 8 && o_.bl_pbl_physics != 4};
  calculate_phy_tend(pt, s, b, g_, f);
  update_phy_ten(t, pt, s, g_, f);
  // obs_nudge_opt = 1: fddaobs_driver after damptop / tke_rhs (which change neither tendency here), before
  // conv_t_tendf_to_moist (module_first_rk_step_part2.F:941-1003)
  if (obs_) fddaobs_driver(s, b, t);
  if (o_.use_theta_m == 1) {
    vmdump::dump("vm_conv_in", 0, {&t.t_tendf, &t.q_tendf[s.P_QV], wrf_t1_lag && t1_lag_set_ ? &t1_lag_ : &s.t_1,
                                   &s.q_1[s.P_QV]});
    if (!wrf_t1_lag) {
      conv_t_tendf_to_moist(t, s.t_1, s, g_);
    } else {  // grid%t_1 lags one step behind the dycore's t_1 here (see conv_t_tendf_to_moist)
      if (!t1_lag_set_) t1_lag_.copy_from(s.t_1);
      conv_t_tendf_to_moist(t, t1_lag_, s, g_);
      t1_lag_.copy_from(s.t_1);
      t1_lag_set_ = true;
    }
    vmdump::dump("vm_conv_out", 0, {&t.t_tendf});
  }
}

void PhysicsSuite::after_rk(const dyn::State& s, const dyn::BaseState& b) {
  advance_ppt(s);
  phy_prep_part2(pt, s, b, g_,
                 CouplingFlags{radiation_on(), o_.bl_pbl_physics > 0, o_.cu_physics, o_.use_theta_m == 1, o_.fdda.grid_fdda,
                               o_.bl_pbl_physics != 8 && o_.bl_pbl_physics != 4});
}

// module_after_all_rk_steps.F -> diagnostics_driver -> diagnostic_output_calc, then clwrf_output_calc, at the end of
// the step with solve_em's curr_secs2 (seconds of the step start since this run's start) and xtime of the step start
void PhysicsSuite::after_all_rk_steps() {
  const bool prec = o_.prec_acc_dt > 0;
  if (!(o_.bucket_mm > 0) && !prec && o_.output_diagnostics != 1) return;
  const real curr_secs2 = wrf_time::real_time<real>(clock_since_run_start());  // solve_em: real_time(tmpTimeInterval2)
  const bool xtime0 = adapt_step_flag ? elapsed == wrf_time::Interval{} : itimestep == 1;
  KDiagOutputCalc k{};
  k.bucket = o_.bucket_mm > 0 && std::lround(curr_secs2) % 3600 == 0;
  k.bucket_j_on = o_.bucket_j > 0;
  k.xtime0 = xtime0;
  k.bucket_mm = real(o_.bucket_mm);
  k.bucket_j = real(o_.bucket_j);
  k.rainc = rainc.view();
  if (rainnc_mp_) k.rainnc = rainnc_mp_->view();
  if (o_.bucket_mm > 0) {
    k.i_rainc = i_rainc.view();
    k.i_rainnc = i_rainnc.view();
  }
  if (o_.bucket_j > 0) {
    const std::array<Field2*, 16> ac = acrad();
    for (int n = 0; n < 16; ++n) {
      k.ac[n] = ac[std::size_t(n)]->view();
      k.i_ac[n] = i_acrad[std::size_t(n)].view();
    }
  }
  k.prec_acc = prec;
  if (prec) {
    k.prec_reset = std::fmod(curr_secs2, real(60.) * real(o_.prec_acc_dt)) == real(0.);
    k.raincv = raincv.cview();
    if (rainncv_mp_) k.rainncv = rainncv_mp_->cview();
    if (snowncv_mp_) k.snowncv = snowncv_mp_->cview();
    k.t2 = t2.cview();
    k.prec_acc_c = prec_acc_c.view();
    k.prec_acc_nc = prec_acc_nc.view();
    k.snow_acc_nc = snow_acc_nc.view();
  }
  if (k.bucket || prec) column_for(g_.columns(), k);
  if (o_.output_diagnostics != 1) return;
  // clwrf_output_calc (module_diagnostics_driver.F:769-834); xtime = minutesSinceSimulationStart of the step start
  const real dt = real(g_.dt);
  const real xtime = wrf_time::minutes<real>(clock_since_start());
  const long per = std::lround(real(o_.auxhist3_interval) * real(60.) / dt);  // NINT(clwrfH*60./dt)
  KClwrfOutputCalc c{};
  c.reinit = std::lround(curr_secs2 / dt) % per == 0;
  if (c.reinit) {
    nsteps = 1;
  } else {
    nsteps = nsteps + 1;
    c.finish = std::lround((curr_secs2 + dt) / dt) % per == 0;
  }
  c.dt = dt;
  c.tt = xtime + dt / real(60.);
  c.nsteps = real(nsteps);
  c.t2 = t2.cview(); c.q2 = q2.cview(); c.u10 = u10.cview(); c.v10 = v10.cview(); c.skintemp = tsk.cview();
  c.raincv = raincv.cview();
  if (rainncv_mp_) c.rainncv = rainncv_mp_->cview();
  c.t2min = t2min.view(); c.t2max = t2max.view(); c.tt2min = tt2min.view(); c.tt2max = tt2max.view();
  c.t2mean = t2mean.view(); c.t2std = t2std.view(); c.q2min = q2min.view(); c.q2max = q2max.view();
  c.tq2min = tq2min.view(); c.tq2max = tq2max.view(); c.q2mean = q2mean.view(); c.q2std = q2std.view();
  c.skintempmin = skintempmin.view(); c.skintempmax = skintempmax.view(); c.tskintempmin = tskintempmin.view();
  c.tskintempmax = tskintempmax.view(); c.skintempmean = skintempmean.view(); c.skintempstd = skintempstd.view();
  c.u10max = u10max.view(); c.v10max = v10max.view(); c.spduv10max = spduv10max.view();
  c.tspduv10max = tspduv10max.view(); c.u10mean = u10mean.view(); c.v10mean = v10mean.view();
  c.spduv10mean = spduv10mean.view(); c.u10std = u10std.view(); c.v10std = v10std.view();
  c.spduv10std = spduv10std.view(); c.raincvmax = raincvmax.view(); c.rainncvmax = rainncvmax.view();
  c.traincvmax = traincvmax.view(); c.trainncvmax = trainncvmax.view(); c.raincvmean = raincvmean.view();
  c.rainncvmean = rainncvmean.view(); c.raincvstd = raincvstd.view(); c.rainncvstd = rainncvstd.view();
  column_for(g_.columns(), c);
}

// cal_helicity (module_diffusion_em.F), called by first_rk_step_part2 after compute_diff_metrics with the step-start
// u_2, v_2, w_2, ph_2: specified / nested boundaries, one patch (model.cpp refuses the rest)
void PhysicsSuite::nwp_helicity(const dyn::State& s, const dyn::BaseState& b, const dyn::DiffusionDriver* dd) {
  if (o_.nwp_diagnostics != 1) return;
  const Grid& g = g_;
  const int nx = g.nx, ny = g.ny, nz = g.nz;
  const bool metrics = dd && dd->has_metrics();
  nwp::KHelicity k{};
  k.u = s.u_2.cview(); k.v = s.v_2.cview(); k.w = s.w_2.cview(); k.ph = s.ph_2.cview();
  k.zx = metrics ? dd->zx().cview() : nwp_zx0_.cview();
  k.zy = metrics ? dd->zy().cview() : nwp_zy0_.cview();
  k.rdzw = metrics ? dd->rdzw().cview() : nwp_rdzw0_.cview();
  k.phb = b.phb.view(); k.ht = b.ht.view(); k.msfux = b.msfux.view(); k.msfvy = b.msfvy.view();
  k.fnm = b.fnm.view(); k.fnp = b.fnp.view();
  k.rdx = real(b.rdx); k.rdy = real(b.rdy);
  k.cf1 = real(b.cf1); k.cf2 = real(b.cf2); k.cf3 = real(b.cf3);
  nwp::helicity_coefs(k, b.dnw[nz - 1], b.dn[nz - 1], nz);
  k.g = real(cst::g);
  k.uh = uh.view(); k.ok = uh_ok_.view();
  nwp::helicity_launch(k, up_heli_max.view(), nx, ny);
}

// diagnostic_output_nwp (module_diag_nwp.F), diagnostics_driver at the end of the step (after diagnostic_output_calc;
// the two touch different fields): the step-start p8w and rho of phy_prep, the new w_2 / ph_2 / qg, u10 / v10 of this
// step's surface layer, REFL_10CM of this step's microphysics
void PhysicsSuite::nwp_diagnostics(const dyn::State& s, const dyn::BaseState& b, const dyn::PhysicsCoupling* mp) {
  if (o_.nwp_diagnostics != 1) return;
  const Grid& g = g_;
  const real dt = real(g.dt);
  const int idump = nwp::idump(o_.nwp_history_interval, dt);
  const bool reset = nwp::reset_arrays(adapt_step_flag, itimestep, idump, wrf_time::minutes<real>(clock_since_start()),
                                       o_.nwp_history_interval, real(o_.nwp_max_time_step));
  nwp::KDiagNwp k{};
  k.w = s.w_2.cview(); k.p8w = prep.p8w.cview(); k.ph = s.ph_2.cview(); k.rho = prep.rho.cview();
  const Field3* refl = mp ? &mp->refl_10cm : nullptr;
  k.refl = refl && refl->base() ? refl->cview() : nwp_rdzw0_.cview();
  k.rho_mp = prep.rho.cview(); k.p8w_mp = prep.p8w.cview();  // (no box without microphysics)
  if (mp && mp->p8w_mp.base()) {
    const Range2D box = mp->mp_columns();
    k.rho_mp = mp->mp_rho().cview(); k.p8w_mp = mp->p8w_mp.cview();
    k.mi0 = box.i0; k.mi1 = box.i1; k.mj0 = box.j0; k.mj1 = box.j1;
  }
  k.has_qg = s.P_QG >= 0;
  if (k.has_qg) k.qg = s.q_2[std::size_t(s.P_QG)].cview();
  k.has_ng = false;
  k.phb = b.phb.view();
  k.znw = b.znw.view();
  k.u10 = u10.cview(); k.v10 = v10.cview();
  k.wspd10max = wspd10max.view(); k.up_heli_max = up_heli_max.view(); k.w_up_max = w_up_max.view();
  k.w_dn_max = w_dn_max.view(); k.w_mean = w_mean.view(); k.grpl_max = grpl_max.view(); k.refd_max = refd_max.view();
  k.hail_maxk1 = hail_maxk1.view(); k.hail_max2d = hail_max2d.view(); k.w_colmean = w_colmean.view();
  k.numcolpts = numcolpts.view(); k.grpl_colint = grpl_colint.view();
  k.hp = nwp::hail_params(o_.nwp_mp_physics);  // mp_select
  k.set_bins();
  k.g = real(cst::g);
  k.nz = g.nz;
  k.idump = idump;
  k.reset = reset;
  k.mean_div = itimestep % idump == 0;
  column_for(g.columns(), k);
}

std::vector<const Field2*> PhysicsSuite::fields2() const {
  std::vector<const Field2*> v = {&lwcf, &swcf, &hrang, &uratx, &vratx, &tratx, &ra, &rs, &shall, &lwupt, &lwuptc, &lwdnt, &lwdntc, &lwupb, &lwupbc, &lwdnb, &lwdnbc, &swupt, &swuptc, &swdnt, &swdntc, &swupb, &swupbc, &swdnb, &swdnbc, &swvisdir, &swvisdif, &swnirdir, &swnirdif, &swddir, &swddni, &swddif, &swddirc, &swddnic, &diffuse_frac, &aclwupt, &aclwuptc, &aclwdnt, &aclwdntc, &aclwupb, &aclwupbc, &aclwdnb, &aclwdnbc, &acswupt, &acswuptc, &acswdnt, &acswdntc, &acswupb, &acswupbc, &acswdnb, &acswdnbc, &olr, &tsk, &xland, &xice, &lakemask, &water_depth, &mavail, &tmn, &vegfra, &shdmin, &shdmax, &snoalb, &albbck, &albedo, &emiss, &embck, &znt, &z0, &ust, &ustm, &mol, &rmol, &pblh, &hfx, &qfx, &lh, &grdflx, &qsfc, &flhc, &flqc, &wspd, &br, &fm, &fh, &zol, &regime, &u10, &v10, &t2, &th2, &q2, &psfc, &ch, &snow, &snowh, &snowc, &canwat, &lai, &snotime, &qz0, &rainbl, &raincv, &raincv_a, &raincv_b, &rainncv, &rainshv, &rainc, &rainsh, &pratec, &pratesh, &nca, &htop, &hbot, &cutop, &cubot, &cuppt, &sr, &glw, &swdown, &gsw, &smstav, &smstot, &sfcrunoff, &udrunoff, &acsnom, &acsnow, &snopcx, &potevp, &noahres, &sfcevp, &sfcexc, &achfx, &aclhf, &acgrdflx, &dx2d, &var2d, &uoce, &voce, &ctopo, &ctopo2, &ck, &cka, &cd, &cda, &wstar, &delta, &hol, &thz0, &uz0, &vz0, &akhs, &akms, &ct, &tshltr, &th10, &qshltr, &q10, &pshltr, &u10e, &v10e, &mixht};
  if (o_.sf_surface_physics == 4) {
    v.insert(v.end(), {&xlat_sfc, &xlong_sfc, &tvxy, &tgxy, &canicexy, &canliqxy, &eahxy, &tahxy, &cmxy, &chxy,
                       &fwetxy, &sneqvoxy, &alboldxy, &qsnowxy, &qrainxy, &wslakexy, &zwtxy, &waxy, &wtxy, &lfmassxy,
                       &rtmassxy, &stmassxy, &woodxy, &stblcpxy, &fastcpxy, &xsaixy, &taussxy, &smcwtdxy, &deeprechxy,
                       &rechxy, &grainxy, &gddxy, &qtdrain, &t2mvxy, &t2mbxy, &q2mvxy, &q2mbxy, &tradxy, &neexy,
                       &gppxy, &nppxy, &fvegxy, &runsfxy, &runsbxy, &ecanxy, &edirxy, &etranxy, &fsaxy, &firaxy,
                       &aparxy, &psnxy, &savxy, &sagxy, &rssunxy, &rsshaxy, &bgapxy, &wgapxy, &tgvxy, &tgbxy, &chvxy,
                       &chbxy, &shgxy, &shcxy, &shbxy, &evgxy, &evbxy, &ghvxy, &ghbxy, &irgxy, &ircxy, &irbxy, &trxy,
                       &evcxy, &chleafxy, &chucxy, &chv2xy, &chb2xy, &chstarxy, &acc_ssoilxy, &acc_qinsurxy,
                       &acc_qsevaxy, &eflxbxy, &acc_dwaterxy, &acc_prcpxy, &acc_ecanxy, &acc_etranxy, &acc_edirxy, &acc_glaflwxy, &fsatxy, &wsurfxy});
  }
  if (o_.gwd_opt == 1) v.insert(v.end(), {&dusfcg, &dvsfcg});
  if (o_.sf_sfclay_physics == 5) v.push_back(&cqs);
  if (o_.bl_pbl_physics == 5 && o_.mynn.edmf > 0)  // package mynn_dmp_edmf1
    v.insert(v.end(), {&maxwidth, &maxmf, &ztop_plume, &excess_h, &excess_q});
  if (o_.fractional_seaice == 1 || o_.sst_update == 1) v.insert(v.end(), {&sst, &tsk_save});
  if (o_.sst_update == 1 || o_.sf_lake_physics == 1) v.push_back(&xicem);
  if (o_.sst_skin == 1) {
    if (o_.fractional_seaice != 1 && o_.sst_update != 1) v.push_back(&sst);
    v.insert(v.end(), {&sstsk, &dtw});
  }
  if (o_.tmn_update == 1) v.insert(v.end(), {&tyr, &tyra, &tdly});
  if (o_.prec_acc_opt) v.insert(v.end(), {&prec_acc_c, &prec_acc_nc, &snow_acc_nc});
  v.insert(v.end(), clwrf_.begin(), clwrf_.end());
  v.insert(v.end(), nwp_.begin(), nwp_.end());
  if (o_.sf_surface_physics == 1) v.push_back(&capg);  // THC: phy_init's landuse_init value (WrfHistory)
  if (o_.sf_surface_physics == 7)  // CAPG, package pxlsmscheme (IMPERV / CANFRA: the input's)
    v.insert(v.end(), {&capg, &vegf_px, &lai_px, &wwlt_px, &wfc_px, &wsat_px, &clay_px, &csand_px, &fmsand_px,
                       &t2obs, &q2obs});
  if (o_.sf_surface_physics == 3) {
    v.insert(v.end(), {&soilt1, &tsnav, &qvg, &qsg, &qcg, &dew, &rhosnf, &snowfallac, &precipfr, &acrunoff});
    if (o_.sf_sfclay_physics != 5) v.push_back(&cqs);
  }
  if (o_.fdda.grid_fdda >= 1) v.insert(v.end(), {&mu_ndg_old, &mu_ndg_new});
  if (o_.cu_physics == 2) v.insert(v.end(), {&cldefi, &convcld});
  if (o_.cu_physics == 5)
    v.insert(v.end(), {&apr_gr, &apr_w, &apr_mc, &apr_st, &apr_as, &apr_capma, &apr_capme, &apr_capmi, &mass_flux,
                       &xmb_shallow});
  if (urb_) {
    const UrbanFields& u = *urb_;
    v.insert(v.end(), {&u.tr_urb2d, &u.tb_urb2d, &u.tg_urb2d, &u.tc_urb2d, &u.qc_urb2d, &u.uc_urb2d, &u.xxxr_urb2d,
                       &u.xxxb_urb2d, &u.xxxg_urb2d, &u.xxxc_urb2d, &u.sh_urb2d, &u.lh_urb2d, &u.g_urb2d, &u.rn_urb2d,
                       &u.ts_urb2d, &u.frc_urb2d, &u.flxhumr_urb2d, &u.flxhumb_urb2d, &u.flxhumg_urb2d, &u.cmr_sfcdif,
                       &u.chr_sfcdif, &u.cmc_sfcdif, &u.chc_sfcdif, &u.tgr_urb2d, &u.tvg_urb2d, &u.tt_urb2d});
  }
  if (topo_) v.insert(v.end(), {&topo_->ht_shad, &topo_->swnorm});  // HGT_SHAD, SWNORM (0 without the option)
  if (lake_) {
    const LakeFields& l = *lake_;
    v.insert(v.end(), {&l.lakedepth2d, &l.savedtke12d, &l.snowdp2d, &l.h2osno2d, &l.snl2d, &l.t_grnd2d});
  }
  return v;
}

std::vector<const Field3*> PhysicsSuite::fields3() const {
  std::vector<const Field3*> v = {&rthratenlw, &rthratensw, &rthratenlwc, &rthratenswc, &o3rad, &tslb, &smois, &sh2o, &smcrel, &exch_h, &exch_m, &tke_pbl, &el_pbl, &w0avg, &cldfra_dp, &cldfra_sh, &qc_cu, &qi_cu, &gd_cloud, &gd_cloud2, &gd_cloud_a, &gd_cloud2_a, &gd_cldfr, &pt.rthraten, &pt.rublten, &pt.rvblten, &pt.rthblten, &pt.rqvblten, &pt.rqcblten, &pt.rqiblten, &pt.rucuten, &pt.rvcuten, &pt.rthcuten, &pt.rqvcuten, &pt.rqccuten, &pt.rqrcuten, &pt.rqicuten, &pt.rqscuten, &pt.rthften, &pt.rqvften, &prep.th_phy, &prep.th_phy_m_t0, &prep.p_phy, &prep.pi_phy, &prep.t_phy, &prep.rho, &prep.u_phy, &prep.v_phy, &prep.z, &prep.p_hyd, &prep.z_at_w, &prep.dz8w, &prep.p8w, &prep.t8w, &prep.p_hyd_w};
  if (o_.sf_surface_physics == 4) {
    v.insert(v.end(), {&tsnoxy, &snicexy, &snliqxy, &zsnsoxy, &albsoildirxy, &albsoildifxy, &smoiseq, &acc_etranixy});
  }
  if (o_.sf_surface_physics == 3) v.insert(v.end(), {&smfr3d, &keepfr3dflag});
  if (o_.gwd_opt == 1) v.insert(v.end(), {&dtaux3d, &dtauy3d});
  if (o_.tmn_update == 1) v.push_back(&tlag);
  if (o_.bl_pbl_physics == 8) v.insert(v.end(), {&wu_tur, &wv_tur, &wt_tur, &wq_tur});
  if (o_.bl_pbl_physics == 4 && o_.mfshconv == 1) v.push_back(&rc_mf);
  if (o_.bl_pbl_physics == 5) {
    v.insert(v.end(), {&qke, &tsq, &qsq, &cov, &sh3d, &sm3d, &qc_bl, &qi_bl, &cldfra_bl});
    if (o_.bl_mynn_output > 0) v.insert(v.end(), {&edmf_a, &edmf_w, &edmf_thl, &edmf_qt, &edmf_ent, &edmf_qc});
    if (o_.tke_budget == 1) v.insert(v.end(), {&qshear, &qbuoy, &qdiss, &qwt, &dqke});
  }
  if (o_.fdda.grid_fdda == 1)
    v.insert(v.end(), {&u_ndg_old, &v_ndg_old, &t_ndg_old, &q_ndg_old, &ph_ndg_old, &u_ndg_new, &v_ndg_new, &t_ndg_new,
                       &q_ndg_new, &ph_ndg_new, &hfx_fdda, &pt.rundgdten, &pt.rvndgdten, &pt.rthndgdten, &pt.rqvndgdten});
  if (o_.fdda.grid_fdda == 2)
    v.insert(v.end(), {&u_ndg_old, &v_ndg_old, &t_ndg_old, &q_ndg_old, &ph_ndg_old, &u_ndg_new, &v_ndg_new, &t_ndg_new,
                       &q_ndg_new, &ph_ndg_new, &pt.rundgdten, &pt.rvndgdten, &pt.rthndgdten, &pt.rqvndgdten,
                       &pt.rphndgdten});
  if (o_.cu_physics == 2) v.insert(v.end(), {&ccldfra, &qcconv, &qiconv});
  if (o_.cu_physics == 5)
    v.insert(v.end(), {&cugd_tten, &cugd_qvten, &cugd_ttens, &cugd_qvtens, &cugd_qcten, &xf_ens, &pr_ens});
  if (urb_) {
    const UrbanFields& u = *urb_;
    v.insert(v.end(), {&u.trl_urb3d, &u.tbl_urb3d, &u.tgl_urb3d, &u.tgrl_urb3d, &u.tvgl_urb3d, &u.smr_urb3d,
                       &u.smg_urb3d});
  }
  if (lake_) {
    const LakeFields& l = *lake_;
    v.insert(v.end(), {&l.t_lake3d, &l.lake_icefrac3d, &l.z_lake3d, &l.dz_lake3d, &l.t_soisno3d, &l.h2osoi_ice3d,
                       &l.h2osoi_liq3d, &l.h2osoi_vol3d, &l.z3d, &l.dz3d, &l.zi3d, &l.watsat3d, &l.csol3d, &l.tkmg3d,
                       &l.tkdry3d, &l.tksatu3d});
  }
  return v;
}

}  // namespace cppwrf::phys::driver
