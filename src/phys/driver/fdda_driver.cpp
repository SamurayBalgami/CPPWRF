// SPDX-License-Identifier: GPL-3.0-or-later
// Grid (analysis) nudging, grid_fdda = 1 and 2 (statement ports, WRF v4.8.0, C++ k = WRF k - 1):
//   fddagd_driver   phys/module_fddagd_driver.F (first_rk_step_part1, after the cumulus driver)
//   fddagd          phys/module_fdda_psufddagd.F (PSUFDDAGD: tendencies toward the analyses of wrffdda_d0N,
//                   interpolated in time; the weights of the PBL, of the lowest layers and of the ramp)
//   spectral_nudging phys/module_fdda_spnudging.F (SPNUDGING, WRF's real*4 build: the same analyses, the
//                   differences low-pass filtered in x and then in y by FFTPACK5's rfftmf / rfftmb, keeping the
//                   wave numbers <= xwavenum / ywavenum; serial path: one patch)
// The tendencies are coupled, added and decoupled in tendency_coupling.cpp (calculate_phy_tend, phy_fg_ten,
// phy_prep_part2); the analyses are read when the auxinput10 alarm rings (DomainRunner, read_wrffdda).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "core/tiles.hpp"
#include "core/wrf_time.hpp"
#include "phys/driver/suite.hpp"
#include "phys/fdda/fftpack5.hpp"

namespace cppwrf::phys::driver {

namespace {

using V3 = View3<real>;
using C3 = View3<const real>;
using V2 = View2<real>;
using C2 = View2<const real>;
using B2 = BView2<const real>;

// itimestep = 1: the old analyses are the model state (module_fddagd_driver.F:283-296), k = kts..kte
struct KFddaOldFromState {
  V3 u_old, v_old, t_old, ph_old, q_old;
  V2 mu_old;
  C3 u3d, v3d, th_phy, ph, qv;
  CPPWRF_HD void operator()(int i, int j, int k) const {
    u_old(i, j, k) = u3d(i, j, k);
    v_old(i, j, k) = v3d(i, j, k);
    t_old(i, j, k) = th_phy(i, j, k) - real(300.0);
    ph_old(i, j, k) = ph(i, j, k);
    q_old(i, j, k) = qv(i, j, k);
    if (k == 0) mu_old(i, j) = real(0.0);
  }
};

// RTHNDGDTEN = RUNDGDTEN = RVNDGDTEN = RQVNDGDTEN = 0 (the driver's zeroing, fddagd's after the end of the nudging);
// RPHNDGDTEN and RMUNDGDTEN stay 0 with grid_fdda = 1 (not held). The driver also zeroes level kde, which nothing reads.
struct KFddaZero {
  V3 ru, rv, rth, rqv;
  CPPWRF_HD void operator()(int i, int j, int k) const {
    rth(i, j, k) = real(0.);
    ru(i, j, k) = real(0.);
    rv(i, j, k) = real(0.);
    rqv(i, j, k) = real(0.);
  }
};

// fddagd_driver: the regime of the surface layers that do not set it (module_fddagd_driver.F:503-514)
struct KFddaRegime {
  V2 regime;
  C2 pblh;
  C3 z_at_w;
  B2 ht;
  CPPWRF_HD void operator()(int i, int j) const {
    if (pblh(i, j) > z_at_w(i, j, 1) - ht(i, j)) regime(i, j) = real(4.0);
    else regime(i, j) = real(1.0);
  }
};

// The scalars of fddagd for this call (computed on the host as WRF computes them once per tile)
struct FddaScalars {
  real coef, tfac, guv, gt, gq;
  int nz;                                       // ktf = kde - 1 levels
  int no_pbl_uv, no_pbl_t, no_pbl_q;            // if_no_pbl_nudging_* (grid_sfdda = 0)
  int if_zfac_uv, k_zfac_uv, if_zfac_t, k_zfac_t, if_zfac_q, k_zfac_q;
};

// wzfac(k): 0 up to k_zfac, 0.1 at k_zfac + 1, 1 above (k = WRF level, 1-based); 1 without if_zfac
CPPWRF_HD inline real wzfac(int kw, int if_zfac, int k_zfac) {
  real w = real(1.0);
  if (if_zfac == 1) {
    if (kw <= k_zfac) w = real(0.0);
    if (kw == k_zfac + 1) w = real(0.1);
    if (kw > k_zfac + 1) w = real(1.0);
  }
  return w;
}

// wpbl(k) from the PBL level kpbl (WRF level): 0 up to kpbl, 0.1 at kpbl + 1, 1 above
CPPWRF_HD inline real wpbl_of(int kw, int kpbl) {
  real w = real(1.0);
  if (kw <= kpbl) w = real(0.0);
  if (kw == kpbl + 1) w = real(0.1);
  if (kw > kpbl + 1) w = real(1.0);
  return w;
}

// fddagd: RUNDGDTEN at the u points i = itsu..itf (C++ 1..nx-1), all rows (module_fdda_psufddagd.F:351-380, 621-629)
struct KFddagdU {
  FddaScalars c;
  V3 ru;
  C3 u_old, u_new, u3d, z_at_w;
  C2 pblh;
  B2 ht;
  CPPWRF_HD void operator()(int i, int j) const {
    int kpbl = 1;
    if (c.no_pbl_uv == 1) {
      const real zpbl = real(0.5) * (pblh(i - 1, j) + pblh(i, j));
      for (int kw = 1; kw <= c.nz; ++kw) {
        const int k = kw - 1;
        const real zagl_bot = real(0.5) * (z_at_w(i - 1, j, k) - ht(i - 1, j) + z_at_w(i, j, k) - ht(i, j));
        const real zagl_top = real(0.5) * (z_at_w(i - 1, j, k + 1) - ht(i - 1, j) + z_at_w(i, j, k + 1) - ht(i, j));
        if (zpbl >= zagl_bot && zpbl < zagl_top) {
          kpbl = kw;
          break;
        }
      }
    }
    for (int kw = 1; kw <= c.nz; ++kw) {
      const int k = kw - 1;
      const real wpbl = c.no_pbl_uv == 1 ? wpbl_of(kw, kpbl) : real(1.0);
      const real val_analysis = u_old(i, j, k) * (real(1.0) - c.coef) + u_new(i, j, k) * c.coef;
      ru(i, j, k) = ru(i, j, k) + c.guv * wpbl * wzfac(kw, c.if_zfac_uv, c.k_zfac_uv) * c.tfac * (val_analysis - u3d(i, j, k));
    }
  }
};

// fddagd: RVNDGDTEN at the v points j = jtsv..jtf (C++ 1..ny-1), all columns (module_fdda_psufddagd.F:378-401, 631-639)
struct KFddagdV {
  FddaScalars c;
  V3 rv;
  C3 v_old, v_new, v3d, z_at_w;
  C2 pblh;
  B2 ht;
  CPPWRF_HD void operator()(int i, int j) const {
    int kpbl = 1;
    if (c.no_pbl_uv == 1) {
      const real zpbl = real(0.5) * (pblh(i, j - 1) + pblh(i, j));
      for (int kw = 1; kw <= c.nz; ++kw) {
        const int k = kw - 1;
        const real zagl_bot = real(0.5) * (z_at_w(i, j - 1, k) - ht(i, j - 1) + z_at_w(i, j, k) - ht(i, j));
        const real zagl_top = real(0.5) * (z_at_w(i, j - 1, k + 1) - ht(i, j - 1) + z_at_w(i, j, k + 1) - ht(i, j));
        if (zpbl >= zagl_bot && zpbl < zagl_top) {
          kpbl = kw;
          break;
        }
      }
    }
    for (int kw = 1; kw <= c.nz; ++kw) {
      const int k = kw - 1;
      const real wpbl = c.no_pbl_uv == 1 ? wpbl_of(kw, kpbl) : real(1.0);
      const real val_analysis = v_old(i, j, k) * (real(1.0) - c.coef) + v_new(i, j, k) * c.coef;
      rv(i, j, k) = rv(i, j, k) + c.guv * wpbl * wzfac(kw, c.if_zfac_uv, c.k_zfac_uv) * c.tfac * (val_analysis - v3d(i, j, k));
    }
  }
};

// the PBL level of a mass column (the loops loop_kt / loop_kq)
CPPWRF_HD inline int kpbl_mass(real zpbl, const C3& z_at_w, real ht, int i, int j, int nz) {
  int kpbl = 1;
  for (int kw = 1; kw <= nz; ++kw) {
    const int k = kw - 1;
    const real zagl_bot = z_at_w(i, j, k) - ht;
    const real zagl_top = z_at_w(i, j, k + 1) - ht;
    if (zpbl >= zagl_bot && zpbl < zagl_top) {
      kpbl = kw;
      break;
    }
  }
  return kpbl;
}

// fddagd: RTHNDGDTEN, HFX_FDDA and RQVNDGDTEN at the mass points (module_fdda_psufddagd.F:405-461, 641-670)
struct KFddagdTQ {
  FddaScalars c;
  V3 rth, rqv, hfx_fdda;
  C3 t_old, t_new, q_old, q_new, th3d, qv3d, p3d, dz8w, z_at_w;
  C2 pblh;
  B2 ht;
  CPPWRF_HD void operator()(int i, int j) const {
    const int kpbl_t = c.no_pbl_t == 1 ? kpbl_mass(pblh(i, j), z_at_w, ht(i, j), i, j, c.nz) : 1;
    const int kpbl_q = c.no_pbl_q == 1 ? kpbl_mass(pblh(i, j), z_at_w, ht(i, j), i, j, c.nz) : 1;
    for (int kw = 1; kw <= c.nz; ++kw) {
      const int k = kw - 1;
      const real wpbl_t = c.no_pbl_t == 1 ? wpbl_of(kw, kpbl_t) : real(1.0);
      const real wpbl_q = c.no_pbl_q == 1 ? wpbl_of(kw, kpbl_q) : real(1.0);
      real val_analysis = t_old(i, j, k) * (real(1.0) - c.coef) + t_new(i, j, k) * c.coef;
      rth(i, j, k) = rth(i, j, k) + c.gt * wpbl_t * wzfac(kw, c.if_zfac_t, c.k_zfac_t) * c.tfac *
                                        (val_analysis - th3d(i, j, k) + real(300.0));
      // TWG 2015 pseudo radiative flux
      const real rho_air = p3d(i, j, k) / (real(287.0) * th3d(i, j, k));
      hfx_fdda(i, j, k) = rho_air * real(1004.0) * rth(i, j, k) * dz8w(i, j, k);
      val_analysis = q_old(i, j, k) * (real(1.0) - c.coef) + q_new(i, j, k) * c.coef;
      rqv(i, j, k) = rqv(i, j, k) + c.gq * wpbl_q * wzfac(kw, c.if_zfac_q, c.k_zfac_q) * c.tfac *
                                        (val_analysis - qv3d(i, j, k));
    }
  }
};


// ---- spectral nudging (module_fdda_spnudging.F, the serial path; WRF's real*4 build) -----------------------------
// dif(i, j, k) of WRF's dif_analysis on the transform's grid: nxf = e_we points per row (i = 0..nx-1 used, i = nx the
// zero WRF's filter puts at ide), nyf = e_sn rows (j = ny likewise)
struct SnGrid {
  real* dif;
  int nxf, nyf;
  CPPWRF_HD real& at(int i, int j, int k) const { return dif[i + std::size_t(nxf) * (j + std::size_t(nyf) * k)]; }
};

// val_analysis = old * (1 - coef) + new * coef; dif = val_analysis - model (+ 300 for theta), i < nx, j < ny
struct KSnDif {
  SnGrid d;
  C3 old_a, new_a, model;
  real coef;
  bool theta;
  CPPWRF_HD void operator()(int i, int j, int k) const {
    const real val_analysis = old_a(i, j, k) * (real(1.0) - coef) + new_a(i, j, k) * coef;
    d.at(i, j, k) = theta ? val_analysis - model(i, j, k) + real(300.) : val_analysis - model(i, j, k);
  }
};

// spectral_nudging_filter_3dx / _3dy + spectralnudgingfilterfft2dncar for one row (x: row j of level k; y: column
// i of level k): the sheet (n values, the last 0), rfftmf, the wave numbers above nwave times 0 (fp = 0.), rfftmb.
// Each sequence of FFTPACK5's multiple transform is computed on its own (lot 1 here, the levels in WRF).
struct KSnFilter {
  SnGrid d;
  float* scratch;           // 2 n per row: the sheet and FFTPACK's work array
  float* wsave;             // rfftmi of n (n + 15)
  int n, nwave, ny_rows;    // ny_rows: the rows (x: ny, y: nx) of one level
  bool along_x;
  CPPWRF_HD void operator()(int row, int k) const {
    float* r = scratch + std::size_t(2) * n * (row + std::size_t(ny_rows) * k);
    float* w = r + n;
    for (int m = 0; m < n - 1; ++m) r[m] = along_x ? d.at(m, row, k) : d.at(row, m, k);
    r[n - 1] = 0.f;
    namespace fp = ::cppwrf::phys::fftpack5;
    fp::rfftmf<float>(1, n, n, 1, r, n, wsave, n + 15, w, n, 0);
    int nh = 1 + 2 * nwave;
    nh = nh > 0 ? nh : 0;
    nh = nh < n ? nh : n;
    for (int m = nh; m < n; ++m) r[m] = 0.f * r[m];  // fin = fp * fin with fp = 0. (fp = 1. leaves fin as it is)
    fp::rfftmb<float>(1, n, n, 1, r, n, wsave, n + 15, w, n, 0);
    for (int m = 0; m < n - 1; ++m) (along_x ? d.at(m, row, k) : d.at(row, m, k)) = r[m];
  }
};

// The weights of spectral_nudging, WRF array wpbl(:,:,:,v) (1 where not set): v = 0 u, 1 v, 2 t, 3 ph, 4 q
struct SnWeights {
  int no_pbl_uv, no_pbl_t, no_pbl_ph, no_pbl_q;
  int if_zfac_uv, k_zfac_uv, dk_zfac_uv, if_zfac_t, k_zfac_t, dk_zfac_t, if_zfac_ph, k_zfac_ph, dk_zfac_ph;
  int if_zfac_q, k_zfac_q, dk_zfac_q, ktrop, nz;
};
CPPWRF_HD inline real sn_ramp(int kw, int k0, int dk) {  // max(min(float(k-k0) / float(dk), 1.), 0.)
  real x = real(kw - k0) / real(dk);
  x = x < real(1.) ? x : real(1.);
  return x > real(0.) ? x : real(0.);
}

// RUNDGDTEN / RVNDGDTEN / RTHNDGDTEN / RPHNDGDTEN / RQVNDGDTEN = g * wpbl * wzfac * tfac * dif (wzfac = 1.0), per
// column with WRF's PBL level of that variable
struct KSnTend {
  SnWeights w;
  SnGrid d;
  V3 ten;
  C3 z_at_w;
  C2 pblh;
  B2 ht;
  real g, tfac;
  int var;
  CPPWRF_HD void operator()(int i, int j) const {
    const int nz = w.nz;
    // the PBL level / the lowest-layer weight base of this column (kpbl < 0: wpbl = 1)
    int kpbl = -1, dk = 1;
    if (var == 0 || var == 1) {
      if (w.no_pbl_uv == 1) {
        if ((var == 0 && i >= 1) || (var == 1 && j >= 1)) {  // itsu / jtsv: the first column / row keeps 1
          const int i2 = var == 0 ? i - 1 : i, j2 = var == 0 ? j : j - 1;
          kpbl = 1;
          const real zpbl = real(0.5) * (pblh(i2, j2) + pblh(i, j));
          for (int kw = 1; kw <= nz; ++kw) {
            const int k = kw - 1;
            const real zagl_bot = real(0.5) * (z_at_w(i2, j2, k) - ht(i2, j2) + z_at_w(i, j, k) - ht(i, j));
            const real zagl_top = real(0.5) * (z_at_w(i2, j2, k + 1) - ht(i2, j2) + z_at_w(i, j, k + 1) - ht(i, j));
            if (zpbl >= zagl_bot && zpbl < zagl_top) {
              kpbl = kw;
              break;
            }
          }
        }
        dk = w.dk_zfac_uv;
      } else if (w.if_zfac_uv == 1) {
        kpbl = w.k_zfac_uv;
        dk = w.dk_zfac_uv;
      }
    } else if (var == 2 || var == 4) {
      const int no_pbl = var == 2 ? w.no_pbl_t : w.no_pbl_q;
      if (no_pbl == 1) {
        kpbl = 1;
        const real zpbl = pblh(i, j);
        for (int kw = 1; kw <= nz; ++kw) {
          const int k = kw - 1;
          const real zagl_bot = z_at_w(i, j, k) - ht(i, j);
          const real zagl_top = z_at_w(i, j, k + 1) - ht(i, j);
          if (zpbl >= zagl_bot && zpbl < zagl_top) {
            kpbl = kw;
            break;
          }
        }
        dk = var == 2 ? w.dk_zfac_t : w.dk_zfac_q;
      } else if ((var == 2 ? w.if_zfac_t : w.if_zfac_q) == 1) {
        kpbl = var == 2 ? w.k_zfac_t : w.k_zfac_q;
        dk = var == 2 ? w.dk_zfac_t : w.dk_zfac_q;
      }
    } else {  // ph: loop_kph takes the first level with zpbl >= zagl (k = 1 unless zpbl < 0)
      if (w.no_pbl_ph == 1) {
        kpbl = 1;
        const real zpbl = pblh(i, j);
        for (int kw = 1; kw <= nz; ++kw) {
          const real zagl = z_at_w(i, j, kw - 1) - ht(i, j);
          if (zpbl >= zagl) {
            kpbl = kw;
            break;
          }
        }
        dk = w.dk_zfac_ph;
      } else if (w.if_zfac_ph == 1) {
        kpbl = w.k_zfac_ph;
        dk = w.dk_zfac_ph;
      }
    }
    for (int kw = 1; kw <= nz; ++kw) {
      const int k = kw - 1;
      real wpbl = kpbl >= 0 ? sn_ramp(kw, kpbl, dk) : real(1.0);
      if ((var == 2 || var == 4) && w.ktrop > 0) {  // above the tropopause level: no t / q nudging
        if (kw == w.ktrop) wpbl = wpbl * real(0.5);
        if (kw > w.ktrop) wpbl = real(0.0);
      }
      ten(i, j, k) = g * wpbl * real(1.0) * tfac * d.at(i, j, k);
    }
  }
};

// the nudging tendencies RPHNDGDTEN = 0 (with the other four: KFddaZero)
struct KSnZeroPh {
  V3 rph;
  CPPWRF_HD void operator()(int i, int j, int k) const { rph(i, j, k) = real(0.); }
};
}  // namespace

void PhysicsSuite::fddagd_driver(const dyn::State& s, const dyn::BaseState& b) {
  const FddaOptions& f = o_.fdda;
  if (f.grid_fdda == 0) return;  // (grid_sfdda: not ported, always 0)
  const int nx = g_.nx, ny = g_.ny, nz = g_.nz;
  const Range3D mr{0, nx, 0, ny, 0, nz};
  const KFddaZero zero{pt.rundgdten.view(), pt.rvndgdten.view(), pt.rthndgdten.view(), pt.rqvndgdten.view()};
  const bool sp = f.grid_fdda == 2;
  const KSnZeroPh zero_ph{sp ? pt.rphndgdten.view() : V3{}};
  if (itimestep == 1 && f.grid_fdda == 1)  // grid_fdda = 1 only
    parallel_for(mr, KFddaOldFromState{u_ndg_old.view(), v_ndg_old.view(), t_ndg_old.view(), ph_ndg_old.view(),
                                       q_ndg_old.view(), mu_ndg_old.view(), s.u_2.cview(), s.v_2.cview(),
                                       prep.th_phy.cview(), s.ph_2.cview(), s.q_2[s.P_QV].cview()});
  // fgdtzero = 1: the tendencies are 0 between the calls
  if ((itimestep - 1) % stepfg == 0 && f.fgdtzero == 1) {
    parallel_for(mr, zero);
    if (sp) parallel_for(mr, zero_ph);
  }
  if (!(itimestep == 1 || itimestep % stepfg == 0)) return;
  parallel_for(mr, zero);
  if (sp) parallel_for(mr, zero_ph);
  if (sp) {  // CASE (SPNUDGING)
    const real xtime = wrf_time::minutes<real>(clock_since_start());
    const real curr_mins2 = real(wrf_time::real_time<double>(clock_since_run_start()) / 60.0);
    spectral_nudging(s, b, xtime, curr_mins2);
    return;
  }

  // PSUFDDAGD (the begin / end / interval unit checks of the driver: tools/wrf2cppwrf.py and the model's options)
  if (o_.sf_sfclay_physics != 1 && o_.sf_sfclay_physics != 5 && o_.sf_sfclay_physics != 7 && o_.sf_sfclay_physics != 91)
    column_for(g_.columns(), KFddaRegime{regime.view(), pblh.cview(), prep.z_at_w.cview(), b.ht.view()});

  // fddagd: the step's times (XTIME since the simulation start; curr_mins2 since this run's start)
  const real xtime = wrf_time::minutes<real>(clock_since_start());
  // solve_em: curr_mins2 = REAL(real_time_r8(current - start) / 60.0d0)
  const real curr_mins2 = real(wrf_time::real_time<double>(clock_since_run_start()) / 60.0);
  const int end_h = f.end_h, end_h_sfc = 0;  // auxinput9_end_h: check_a_mundo sets it to 0 without grid_sfdda
  const real dtramp = real(f.dtramp_min);
  real actual_end_fdda_min = real(end_h) * real(60.0);
  real actual_end_fdda_min_sfc = real(end_h) * real(60.0);
  if (f.if_ramping == 1 && dtramp > real(0.0)) actual_end_fdda_min = real(end_h) * real(60.0) + std::fabs(dtramp);
  // (WRF: this statement follows the one-line IF above and runs always)
  actual_end_fdda_min_sfc = real(end_h_sfc) * real(60.0) + std::fabs(dtramp);
  if (xtime > actual_end_fdda_min && xtime > actual_end_fdda_min_sfc) {
    // after the end time: the tendencies 0 (RMUNDGDTEN too), no nudging
    parallel_for(mr, zero);
    return;
  }
  const int analysis_interval = f.interval_m;
  const real xtime_old = real(int(std::floor(curr_mins2 / real(analysis_interval))) * analysis_interval) * real(1.0);
  const real xtime_new = xtime_old + real(analysis_interval);
  real coef = (curr_mins2 - xtime_old) / (xtime_new - xtime_old);  // int4 = 1: temporal interpolation

  // the ramp of the nudging coefficients near the end of the nudging period
  real tfac = real(1.0);
  if (f.if_ramping == 1 && std::fabs(dtramp) > real(0.0)) {
    if (dtramp <= real(0.0)) actual_end_fdda_min = real(end_h) * real(60.0);
    else actual_end_fdda_min = real(end_h) * real(60.0) + dtramp;
    if (xtime < actual_end_fdda_min - std::fabs(dtramp)) {
      tfac = real(1.0);
    } else if (xtime >= actual_end_fdda_min - std::fabs(dtramp) && xtime <= actual_end_fdda_min) {
      tfac = (actual_end_fdda_min - xtime) / std::fabs(dtramp);
      if (dtramp > real(0.0)) coef = real(0.0);  // the rampdown nudges toward the past analysis only
    } else {
      tfac = real(0.0);
    }
  }

  FddaScalars c{};
  c.coef = coef; c.tfac = tfac;
  c.guv = real(f.guv); c.gt = real(f.gt); c.gq = real(f.gq);
  c.nz = nz;
  c.no_pbl_uv = f.if_no_pbl_nudging_uv; c.no_pbl_t = f.if_no_pbl_nudging_t; c.no_pbl_q = f.if_no_pbl_nudging_q;
  c.if_zfac_uv = f.if_zfac_uv; c.k_zfac_uv = f.k_zfac_uv; c.if_zfac_t = f.if_zfac_t; c.k_zfac_t = f.k_zfac_t;
  c.if_zfac_q = f.if_zfac_q; c.k_zfac_q = f.k_zfac_q;
  // the u / v weights read the west / south neighbours' PBL heights and levels (WRF: HALO_EM_FDDA_SFC)
  if (c.no_pbl_uv == 1) tile::exchange(pblh, prep.z_at_w);
  column_for(Range2D{1, nx, 0, ny}, KFddagdU{c, pt.rundgdten.view(), u_ndg_old.cview(), u_ndg_new.cview(),
                                             s.u_2.cview(), prep.z_at_w.cview(), pblh.cview(), b.ht.view()});
  column_for(Range2D{0, nx, 1, ny}, KFddagdV{c, pt.rvndgdten.view(), v_ndg_old.cview(), v_ndg_new.cview(),
                                             s.v_2.cview(), prep.z_at_w.cview(), pblh.cview(), b.ht.view()});
  column_for(g_.columns(),
             KFddagdTQ{c, pt.rthndgdten.view(), pt.rqvndgdten.view(), hfx_fdda.view(), t_ndg_old.cview(),
                       t_ndg_new.cview(), q_ndg_old.cview(), q_ndg_new.cview(), prep.th_phy.cview(),
                       s.q_2[s.P_QV].cview(), prep.p_phy.cview(), prep.dz8w.cview(), prep.z_at_w.cview(), pblh.cview(),
                       b.ht.view()});
}

}  // namespace cppwrf::phys::driver

namespace cppwrf::phys::driver {

void PhysicsSuite::spnudging_alloc(const Grid& g) {
  if (tile::count() > 1)
    throw std::runtime_error("grid_fdda = 2 (spectral nudging): decomposed runs (tiles, MPI) are not supported: WRF's "
                             "filter transforms whole rows and columns of the domain");
  spn_ = std::make_unique<SpNudging>();
  SpNudging& p = *spn_;
  p.nxf = g.nx + 1;
  p.nyf = g.ny + 1;
  p.nk = g.nz;
  p.dif = Buffer(std::size_t(p.nxf) * p.nyf * p.nk);
  p.wsave_x = Buffer(std::size_t(p.nxf) + 15);
  p.wsave_y = Buffer(std::size_t(p.nyf) + 15);
  p.scratch = Buffer(std::size_t(2) * p.nk * std::max(std::size_t(p.nxf) * g.ny, std::size_t(p.nyf) * g.nx));
  pt.rphndgdten = Field3(g, Stagger::W, "rphndgdten");
  // rfftmi of each length (WRF calls it before every transform; the coefficients do not change)
  namespace fp = ::cppwrf::phys::fftpack5;
  for (auto [n, buf] : {std::pair<int, Buffer*>{p.nxf, &p.wsave_x}, std::pair<int, Buffer*>{p.nyf, &p.wsave_y}}) {
    std::vector<float> ws(std::size_t(n) + 15, 0.f);
    fp::rfftmi<float>(n, ws.data(), n + 15, 0);
    copy_to_dev(buf->get(), ws.data(), ws.size() * sizeof(float));
  }
}

// module_fdda_spnudging.F spectral_nudging (called each fddagd call after the driver's zeroing)
void PhysicsSuite::spectral_nudging(const dyn::State& s, const dyn::BaseState& b, real xtime, real curr_mins2) {
  const FddaOptions& f = o_.fdda;
  SpNudging& p = *spn_;
  const int nx = g_.nx, ny = g_.ny, nz = g_.nz;
  const int end_h = f.end_h;
  const real dtramp = real(f.dtramp_min);
  real actual_end_fdda_min = real(end_h) * real(60.0);
  if (f.if_ramping == 1 && dtramp > real(0.0)) actual_end_fdda_min = real(end_h) * real(60.0) + std::fabs(dtramp);
  if (xtime > actual_end_fdda_min) return;  // the tendencies stay 0
  const int analysis_interval = f.interval_m;
  const real xtime_old = real(int(std::floor(curr_mins2 / real(analysis_interval))) * analysis_interval) * real(1.0);
  const real xtime_new = xtime_old + real(analysis_interval);
  real coef = (curr_mins2 - xtime_old) / (xtime_new - xtime_old);
  real tfac = real(1.0);
  if (f.if_ramping == 1 && std::fabs(dtramp) > real(0.0)) {
    if (dtramp <= real(0.0)) actual_end_fdda_min = real(end_h) * real(60.0);
    else actual_end_fdda_min = real(end_h) * real(60.0) + dtramp;
    if (xtime < actual_end_fdda_min - std::fabs(dtramp)) {
      tfac = real(1.0);
    } else if (xtime >= actual_end_fdda_min - std::fabs(dtramp) && xtime <= actual_end_fdda_min) {
      tfac = (actual_end_fdda_min - xtime) / std::fabs(dtramp);
      if (dtramp > real(0.0)) coef = (curr_mins2 - xtime_old + real(analysis_interval)) / real(analysis_interval);
    } else {
      tfac = real(0.0);
    }
  }
  SnWeights w{f.if_no_pbl_nudging_uv, f.if_no_pbl_nudging_t, f.if_no_pbl_nudging_ph, f.if_no_pbl_nudging_q,
              f.if_zfac_uv, f.k_zfac_uv, f.dk_zfac_uv, f.if_zfac_t, f.k_zfac_t, f.dk_zfac_t, f.if_zfac_ph,
              f.k_zfac_ph, f.dk_zfac_ph, f.if_zfac_q, f.k_zfac_q, f.dk_zfac_q, f.ktrop, nz};
  const SnGrid d{p.dif.get(), p.nxf, p.nyf};
  float* scr = p.scratch.get();
  const Range3D mr{0, nx, 0, ny, 0, nz};
  auto filter = [&]() {  // spectral_nudging_filter_3dx, then _3dy (the levels of the variable: nz each)
    column_for(Range2D{0, ny, 0, nz}, KSnFilter{d, scr, p.wsave_x.get(), p.nxf, f.xwavenum, ny, true});
    column_for(Range2D{0, nx, 0, nz}, KSnFilter{d, scr, p.wsave_y.get(), p.nyf, f.ywavenum, nx, false});
  };
  auto one = [&](int var, const Field3& old_a, const Field3& new_a, const Field3& model, Field3& ten, real g) {
    parallel_for(mr, KSnDif{d, old_a.cview(), new_a.cview(), model.cview(), coef, var == 2});
    filter();
    column_for(Range2D{0, nx, 0, ny},
               KSnTend{w, d, ten.view(), prep.z_at_w.cview(), pblh.cview(), b.ht.view(), g, tfac, var});
  };
  if (real(f.guv) > real(0.)) {
    one(0, u_ndg_old, u_ndg_new, s.u_2, pt.rundgdten, real(f.guv));
    one(1, v_ndg_old, v_ndg_new, s.v_2, pt.rvndgdten, real(f.guv));
  }
  if (real(f.gt) > real(0.)) one(2, t_ndg_old, t_ndg_new, prep.th_phy, pt.rthndgdten, real(f.gt));
  if (real(f.gph) > real(0.)) one(3, ph_ndg_old, ph_ndg_new, s.ph_2, pt.rphndgdten, real(f.gph));
  if (real(f.gq) > real(0.)) one(4, q_ndg_old, q_ndg_new, s.q_2[s.P_QV], pt.rqvndgdten, real(f.gq));
}

}  // namespace cppwrf::phys::driver
