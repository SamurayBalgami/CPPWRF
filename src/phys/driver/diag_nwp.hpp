// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// nwp_diagnostics = 1: WRF 4.8.0 phys/module_diag_nwp.F diagnostic_output_nwp (end of the step, diagnostics_driver)
// and dyn_em/module_diffusion_em.F cal_helicity (first_rk_step_part2). C++ k = Fortran k - 1, i, j 0-based.
// The operations are WRF's, in its order and precision: REAL as `real`, DOUBLE PRECISION as double (the FP64
// references come from WRF's -r8 -fdefault-double-8 build, where DOUBLE PRECISION stays 8 bytes; the stock -r8 build
// makes it REAL*16). gfortran 14.2 with WRF's flags vectorizes the Thompson graupel-number loop (DO k = kme-1, kms,
// -1) with libmvec (2 lanes in the -r8 build; vm:: lanes, t = nz-1-k of nz), folds x**cge(2) (= 1) to x and
// x**(-cge(2)) to 1/x, and keeps every other pow / exp scalar. The hail-size bins (xxDg, xdtg) are WRF's compiled
// values: its DEXP loop is vectorized and partly constant-folded, so the table below is the output of that loop built
// with WRF's flags (identical in the real*4 and -r8 -fdefault-double-8 builds).
#include <cmath>

#include "core/backend.hpp"
#include "core/field.hpp"

namespace cppwrf::phys::driver::nwp {

inline constexpr double kNwpDg[50] = {
    0x1.139d1cd2c78c1p-11, 0x1.30aa41c8edea4p-11, 0x1.50c752361e5bbp-11, 0x1.7446ef591f0e7p-11,
    0x1.9b84701ea1c39p-11, 0x1.c6e4cc26cd31dp-11, 0x1.f6d79f9095b4cp-11, 0x1.15ec2513ae246p-10,
    0x1.3337966ae0564p-10, 0x1.539984473b4eep-10, 0x1.776541190377dp-10, 0x1.9ef6e7abc8a87p-10,
    0x1.cab44823ebdbfp-10, 0x1.fb0dedf713b6bp-10, 0x1.184020c0d02c7p-9, 0x1.35ca64111df30p-9,
    0x1.5671c30997a4bp-9, 0x1.7a8a42c7fa1b0p-9, 0x1.a270c39abac06p-9, 0x1.ce8beffac25c9p-9,
    0x1.ff4d44b5a81e6p-9, 0x1.1a991a78116f3p-8, 0x1.3862b67805ec7p-8, 0x1.59501b764053ap-8,
    0x1.7db602bd1ef6dp-8, 0x1.a5f213c58909dp-8, 0x1.d26bd53120520p-8, 0x1.01cadb957bb35p-7,
    0x1.1cf71cee1a060p-7, 0x1.3b0099752212dp-7, 0x1.5c349aa2140e0p-7, 0x1.80e88f6e4e735p-7,
    0x1.a97ae82842b8cp-7, 0x1.d654097268d47p-7, 0x1.03f3ac6f97bb2p-6, 0x1.1f5a32ee87292p-6,
    0x1.3da418f75cd2ep-6, 0x1.5f1f4dbdfeeb2p-6, 0x1.8421f77067532p-6, 0x1.ad0b50e13e1bfp-6,
    0x1.da449e8fe3081p-6, 0x1.06211ec2305a0p-5, 0x1.21c2675c1c6dbp-5, 0x1.404d410737a0bp-5,
    0x1.62104217368dbp-5, 0x1.876249778d31cp-5, 0x1.b0a35e31621dbp-5, 0x1.de3da6810b60dp-5,
    0x1.08533c7b6beafp-4, 0x1.242fc530f566ep-4,
};
inline constexpr double kNwpDt[50] = {
    0x1.ba1ada00497c0p-15, 0x1.e8b495738fb20p-15, 0x1.0e1be40bc5ff8p-14, 0x1.2a947ea6669c0p-14,
    0x1.4a0d5c8314b98p-14, 0x1.6cd778635e128p-14, 0x1.934c562e4ff18p-14, 0x1.bdcee944541f0p-14,
    0x1.eccc931a33870p-14, 0x1.105f1e552d998p-13, 0x1.2d14c6c847420p-13, 0x1.4cd121f843350p-13,
    0x1.6fe5d84e2e9b8p-13, 0x1.96ad2da676b50p-13, 0x1.c18ae992b14a0p-13, 0x1.f0ed58169a920p-13,
    0x1.12a732ba71108p-12, 0x1.2f9a6bf3018c0p-12, 0x1.4f9ad5302d8c0p-12, 0x1.72fac5f6e5238p-12,
    0x1.9a1543b499568p-12, 0x1.c54eebf313840p-12, 0x1.f516f73c01230p-12, 0x1.14f42ba32b870p-11,
    0x1.322579a6f32a8p-11, 0x1.526a82e18c1b8p-11, 0x1.76164f6b4b230p-11, 0x1.9d84a7e1bbdd8p-11,
    0x1.c91b0191b24e0p-11, 0x1.f949838601ed0p-11, 0x1.1746138d480f0p-10, 0x1.34b5fb7d23cc8p-10,
    0x1.554037de5ab00p-10, 0x1.793882d74d548p-10, 0x1.a0fb69d8328e8p-10, 0x1.ccef3bbf988c0p-10,
    0x1.fd851018ece10p-10, 0x1.199cf50d31620p-9, 0x1.374bfd277a068p-9, 0x1.581c011413068p-9,
    0x1.7c616e853c2c8p-9, 0x1.a4799963e9bc0p-9, 0x1.d0cbabf2f3630p-9, 0x1.00e4d8210f098p-8,
    0x1.1bf8dace024b8p-8, 0x1.39e78a70f0890p-8, 0x1.5afdeb8be7da0p-8, 0x1.7f9120de0d1f0p-8,
    0x1.a7ff4672ad6e0p-8, 0x1.d4b063c761f80p-8,
};

// GAMMLN / WGAMMA of module_diag_nwp.F (host): Lanczos in double, the result rounded to REAL, WGAMMA = EXP(REAL)
inline real wgamma(real xx) {
  const double cof[6] = {76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155,
                         .1208650973866179e-2, -.5395239384953e-5};
  const double stp = 2.5066282746310005;
  const double x = double(xx);
  double y = x;
  double tmp = x + 5.5;
  tmp = (x + 0.5) * rlog(tmp) - tmp;
  double ser = 1.000000000190015;
  for (int j = 0; j < 6; ++j) {
    y = y + 1.0;
    ser = ser + cof[j] / y;
  }
  const real gammln = real(tmp + rlog(stp * ser / x));
  return rexp(gammln);
}

// how the scheme's graupel / hail number concentration (temp_ng) is obtained for the hail diameter
enum class HailMode { None, Exponential, Thompson, NumberConc };

// the scheme constants of the hail diameter (diagnostic_output_nwp's mp_select), set on the host
struct HailParams {
  HailMode mode = HailMode::None;
  real xam_g = 0, xbm_g = 3, xmu_g = 0;
  real cge1 = 0, cge2 = 0, cge3 = 0, cgg1 = 0, cgg2 = 0, cgg3 = 0;
  double n0exp = 0;     // Exponential: N0exp
  real lamg_fac = 0;    // Thompson: (cgg(3)/cgg(2)/cgg(1))**(1./xbm_g) (a REAL pow)
};

// diagnostic_output_nwp for one column (i, j)
struct KDiagNwp {
  // p8w, rho: solve_em's p8w and grid%rho at the end of the step: moist_physics_prep_em's (p8w_mp, rho_mp) over the
  // microphysics box (mi0 <= i < mi1, mj0 <= j < mj1; empty without microphysics), phy_prep's elsewhere
  View3<const real> w, p8w, ph, rho, refl, qg, ng, p8w_mp, rho_mp;  // qg / ng: null view when the scheme has none
  int mi0 = 0, mi1 = 0, mj0 = 0, mj1 = 0;
  BView3<const real> phb;
  View1<const real> znw;
  View2<const real> u10, v10;
  View2<real> wspd10max, up_heli_max, w_up_max, w_dn_max, w_mean, grpl_max, refd_max, hail_maxk1, hail_max2d,
      w_colmean, numcolpts, grpl_colint;
  HailParams hp;
  // the hail-size bins (kNwpDg, kNwpDt), copied into the kernel's arguments (the device has no host constexpr arrays)
  double dg[50], dtg[50];
  void set_bins() {
    for (int n = 0; n < 50; ++n) {
      dg[n] = kNwpDg[n];
      dtg[n] = kNwpDt[n];
    }
  }
  real g;
  int nz, idump;
  bool reset, mean_div, has_qg, has_ng;
  CPPWRF_HD bool in_mp(int i, int j) const { return i >= mi0 && i < mi1 && j >= mj0 && j < mj1; }
  CPPWRF_HD real rho_at(int i, int j, int k) const { return in_mp(i, j) ? rho_mp(i, j, k) : rho(i, j, k); }
  CPPWRF_HD real p8w_at(int i, int j, int k) const { return in_mp(i, j) ? p8w_mp(i, j, k) : p8w(i, j, k); }
  CPPWRF_HD real temp_qg(int i, int j, int k) const {  // MAX(1.E-12, qg*rho)
    const real q = has_qg ? qg(i, j, k) * rho_at(i, j, k) : real(0) * rho_at(i, j, k);
    return q > real(1.e-12) ? q : real(1.e-12);
  }
  // temp_ng of mass level k (only read where temp_qg >= 1e-6)
  CPPWRF_HD real temp_ng(int i, int j, int k, real tqg) const {
    switch (hp.mode) {
      case HailMode::Exponential: {
        if (tqg < real(1.e-6)) return real(1.e-8);
        const double lam_exp = rpow(hp.n0exp * double(hp.xam_g) * double(hp.cgg1) / double(tqg),
                                    double(real(1.) / hp.cge1));
        return real(hp.n0exp * double(hp.cgg2) * (1.0 / lam_exp));
      }
      case HailMode::Thompson: {  // vectorized over k (DO k = kme-1, kms, -1): lane nz-1-k of nz
        const int t = nz - 1 - k;
        const real l10 = vm::log10(tqg > real(1.E-9) ? tqg : real(1.E-9), t, nz);
        real zans1 = real(3.0) + real(2.) / real(7.) * (l10 + real(8.));
        zans1 = zans1 < real(6.) ? zans1 : real(6.);
        zans1 = real(2.) > zans1 ? real(2.) : zans1;
        const double n0exp = double(vm::pow(real(10.), zans1, t, nz));
        const double lam_exp = vm::pow(n0exp * double(hp.xam_g) * double(hp.cgg1) / double(tqg),
                                       double(real(1.) / hp.cge1), t, nz);
        const double lamg = lam_exp * double(hp.lamg_fac);
        const double n0_g = n0exp / (double(hp.cgg2) * lam_exp) * lamg;
        const double v = n0_g * double(hp.cgg2) * (1.0 / lamg);
        return real(1.E-8) > v ? real(1.E-8) : real(v);
      }
      case HailMode::NumberConc: {  // MAX(1.E-8, ng*rho)
        const real v = ng(i, j, k) * rho_at(i, j, k);
        return v > real(1.E-8) ? v : real(1.E-8);
      }
      default:
        return real(1.e-8);
    }
  }
  CPPWRF_HD void operator()(int i, int j) const {
    if (reset) {
      wspd10max(i, j) = 0; up_heli_max(i, j) = 0; w_up_max(i, j) = 0; w_dn_max(i, j) = 0; w_mean(i, j) = 0;
      grpl_max(i, j) = 0; refd_max(i, j) = 0; hail_maxk1(i, j) = 0; hail_max2d(i, j) = 0;
    }
    real wcol = 0, ncol = 0, gcol = 0;
    real wup = w_up_max(i, j), wdn = w_dn_max(i, j);
    for (int k = 0; k <= nz; ++k) {  // kms .. kme
      const real wk = w(i, j, k);
      const real pw = p8w_at(i, j, k);
      if (pw > real(40000.) && wk > wup) wup = wk;
      if (pw > real(40000.) && wk < wdn) wdn = wk;
      if (znw(k) >= real(0.5) && znw(k) <= real(0.8)) {
        wcol = wcol + wk;
        ncol = ncol + real(1);
      }
    }
    w_up_max(i, j) = wup;
    w_dn_max(i, j) = wdn;
    for (int k = 0; k < nz; ++k) {
      const real depth = ((ph(i, j, k + 1) + phb(i, j, k + 1)) / g) - ((ph(i, j, k) + phb(i, j, k)) / g);
      const real q = has_qg ? qg(i, j, k) : real(0);
      gcol = gcol + q * depth * rho_at(i, j, k);
    }
    w_colmean(i, j) = wcol;
    numcolpts(i, j) = ncol;
    grpl_colint(i, j) = gcol;
    const real wind = std::sqrt(u10(i, j) * u10(i, j) + v10(i, j) * v10(i, j));
    if (wind > wspd10max(i, j)) wspd10max(i, j) = wind;
    real wm = w_mean(i, j) + wcol / ncol;
    if (mean_div) wm = wm / real(idump);
    w_mean(i, j) = wm;
    if (gcol > grpl_max(i, j)) grpl_max(i, j) = gcol;
    if (refl(i, j, 0) > refd_max(i, j)) refd_max(i, j) = refl(i, j, 0);
    if (hp.mode == HailMode::None) return;
    // the hail diameter: the size where the number concentration from the largest bin down exceeds thresh_conc
    const double thresh_conc = 0.0005;
    real hk1 = hail_maxk1(i, j), h2d = hail_max2d(i, j);
    for (int k = 0; k < nz; ++k) {
      const real tqg = temp_qg(i, j, k);
      if (tqg < real(1.E-6)) continue;
      const real tng = temp_ng(i, j, k, tqg);
      const double lamg = double(rpow(hp.xam_g * hp.cgg3 / hp.cgg2 * tng / tqg, real(1.) / hp.xbm_g));
      const double n0_g = double(tng / hp.cgg2) * rpow(lamg, double(hp.cge2));
      double sum_ng = 0, sum_t = 0;
      int ng = 50;  // Fortran DO ng = ngbins, 1, -1 with EXIT: 0 when the loop ends
      for (; ng >= 1; --ng) {
        const double d = dg[ng - 1];
        const double f_d = n0_g * rpow(d, double(hp.xmu_g)) * rexp(-lamg * d) * dtg[ng - 1];
        sum_ng = sum_ng + f_d;
        if (sum_ng > thresh_conc) break;
        sum_t = sum_ng;
      }
      double hail_max;
      if (ng >= 50) {
        hail_max = dg[49];
      } else if (dg[ng] > 1.E-3) {  // xxDg(ng+1): ng >= 1 here (xxDg(1) < 1e-3)
        hail_max = dg[ng - 1] - (sum_ng - thresh_conc) / (sum_ng - sum_t) * (dg[ng - 1] - dg[ng]);
      } else {
        hail_max = 1.E-4;
      }
      const real hm = real(hail_max);
      if (k == 0) hk1 = hk1 > hm ? hk1 : hm;
      h2d = h2d > hm ? h2d : hm;
    }
    hail_maxk1(i, j) = hk1;
    hail_max2d(i, j) = h2d;
  }
};

// cal_helicity (specified / nested lateral boundaries) for column (i, j), 1 <= i < nx, 1 <= j < ny: the vertical
// vorticity at w-averaged u / v points times the column's w (averaged to the same corner) integrated from 2 to 5 km
// above ground. uh(i, j) and whether every level of that layer had w > 0 (ok). The neighbour reads are of the
// step-start state and the diffusion metrics.
struct KHelicity {
  View3<const real> u, v, w, ph, zx, zy, rdzw;
  BView3<const real> phb;
  BView2<const real> ht, msfux, msfvy;
  View1<const real> fnm, fnp;
  real rdx, rdy, cf1, cf2, cf3, cft1, cft2, g;
  int nz;
  View2<real> uh, ok;
  CPPWRF_HD real hv(int i, int j, int k) const { return v(i, j, k) / msfvy(i, j); }
  CPPWRF_HD real hu(int i, int j, int k) const { return u(i, j, k) / msfux(i, j); }
  // hatavg of the v pass (i - 1, i) and of the u pass (j - 1, j) at w level k = 0 .. nz
  CPPWRF_HD real avg_v(int i, int j, int k) const {
    if (k == 0)
      return real(0.5) * (cf1 * hv(i - 1, j, 0) + cf2 * hv(i - 1, j, 1) + cf3 * hv(i - 1, j, 2) + cf1 * hv(i, j, 0) +
                          cf2 * hv(i, j, 1) + cf3 * hv(i, j, 2));
    if (k == nz)
      return real(0.5) * (cft1 * (hv(i, j, nz - 1) + hv(i - 1, j, nz - 1)) + cft2 * (hv(i, j, nz - 2) + hv(i - 1, j, nz - 2)));
    return real(0.5) * (fnm(k) * (hv(i - 1, j, k) + hv(i, j, k)) + fnp(k) * (hv(i - 1, j, k - 1) + hv(i, j, k - 1)));
  }
  CPPWRF_HD real avg_u(int i, int j, int k) const {
    if (k == 0)
      return real(0.5) * (cf1 * hu(i, j - 1, 0) + cf2 * hu(i, j - 1, 1) + cf3 * hu(i, j - 1, 2) + cf1 * hu(i, j, 0) +
                          cf2 * hu(i, j, 1) + cf3 * hu(i, j, 2));
    if (k == nz)
      return real(0.5) * (cft1 * (hu(i, j - 1, nz - 1) + hu(i, j, nz - 1)) + cft2 * (hu(i, j - 1, nz - 2) + hu(i, j, nz - 2)));
    return real(0.5) * (fnm(k) * (hu(i, j - 1, k) + hu(i, j, k)) + fnp(k) * (hu(i, j - 1, k - 1) + hu(i, j, k - 1)));
  }
  CPPWRF_HD real rvort(int i, int j, int k, real mm) const {  // mass level k
    const real tmpzx = real(0.25) * (zx(i, j - 1, k) + zx(i, j, k) + zx(i, j - 1, k + 1) + zx(i, j, k + 1));
    const real t1 = (avg_v(i, j, k + 1) - avg_v(i, j, k)) * real(0.25) * tmpzx *
                    (rdzw(i, j, k) + rdzw(i, j - 1, k) + rdzw(i - 1, j - 1, k) + rdzw(i - 1, j, k));
    real r = mm * (rdx * (hv(i, j, k) - hv(i - 1, j, k)) - t1);
    const real tmpzy = real(0.25) * (zy(i - 1, j, k) + zy(i, j, k) + zy(i - 1, j, k + 1) + zy(i, j, k + 1));
    const real t2 = (avg_u(i, j, k + 1) - avg_u(i, j, k)) * real(0.25) * tmpzy *
                    (rdzw(i, j, k) + rdzw(i - 1, j, k) + rdzw(i - 1, j - 1, k) + rdzw(i, j - 1, k));
    r = r - mm * (rdy * (hu(i, j, k) - hu(i, j - 1, k)) - t2);
    return r;
  }
  CPPWRF_HD real wavg(int i, int j, int k) const {
    return real(0.125) * (w(i, j, k) + w(i - 1, j, k) + w(i, j - 1, k) + w(i - 1, j - 1, k) + w(i, j, k + 1) +
                          w(i - 1, j, k + 1) + w(i, j - 1, k + 1) + w(i - 1, j - 1, k + 1));
  }
  CPPWRF_HD real zag(int i, int j, int k) const {  // height above ground of the corner's w level k
    return real(0.25) * (((ph(i, j, k) + phb(i, j, k)) / g - ht(i, j)) + ((ph(i - 1, j, k) + phb(i - 1, j, k)) / g - ht(i - 1, j)) +
                         ((ph(i, j - 1, k) + phb(i, j - 1, k)) / g - ht(i, j - 1)) +
                         ((ph(i - 1, j - 1, k) + phb(i - 1, j - 1, k)) / g - ht(i - 1, j - 1)));
  }
  CPPWRF_HD void operator()(int i, int j) const {
    const real mm = real(0.25) * (msfux(i, j - 1) + msfux(i, j)) * (msfvy(i - 1, j) + msfvy(i, j));
    real h = 0;
    bool use = true;
    for (int k = 0; k < nz; ++k) {
      const real zl = zag(i, j, k), zu = zag(i, j, k + 1);
      if (zl >= real(2000.) && zu <= real(5000.)) {
        // (WRF reads wavg / rvort of level k + 1 = kte at the top level, which it never computed; a layer from 2 to
        // 5 km does not reach the model top)
        const real wa = wavg(i, j, k), wb = k + 1 < nz ? wavg(i, j, k + 1) : real(0);
        if (wa > real(0.) && wb > real(0.)) {
          const real rb = k + 1 < nz ? rvort(i, j, k + 1, mm) : real(0);
          h = h + ((wa * rvort(i, j, k, mm) + wb * rb) * real(0.5)) * (zu - zl);
        } else {
          use = false;
          h = 0;
        }
      }
    }
    uh(i, j) = h;
    ok(i, j) = use ? real(1) : real(0);
  }
};

// the 1-2-1 smoothing of uh into up_heli_max over 1 <= i < nx - 1, 1 <= j < ny - 1 (Fortran ids+1 .. ide-2)
struct KHeliSmooth {
  View2<const real> uh, ok;
  View2<real> up;
  CPPWRF_HD void operator()(int i, int j) const {
    const real s = real(0.25) * uh(i, j) + real(0.125) * (uh(i + 1, j) + uh(i - 1, j) + uh(i, j + 1) + uh(i, j - 1)) +
                   real(0.0625) * (uh(i + 1, j + 1) + uh(i + 1, j - 1) + uh(i - 1, j + 1) + uh(i - 1, j - 1));
    if (ok(i, j) != real(0) && s > up(i, j)) up(i, j) = s;
  }
};

// up_heli_max of the west column / south row from their neighbour (cal_helicity's boundary copies)
struct KHeliEdge {
  View2<real> up;
  bool west;
  CPPWRF_HD void operator()(int a, int, int) const {
    if (west) up(0, a) = up(1, a);
    else up(a, 0) = up(a, 1);
  }
};

// ---- the host side of both, shared by PhysicsSuite and the differential test ----

// idump = (history_interval * 60.) / dt (REAL to INTEGER)
inline int idump(int history_interval, real dt) { return int((real(history_interval) * real(60.)) / dt); }
// the reset of the interval's maxima: MOD(itimestep - 1, idump) == 0, or with the adaptive step the first step whose
// start is past an output time (xtime: minutes of the step start since the simulation start)
inline bool reset_arrays(bool adaptive, long itimestep, int id, real xtime, int history_interval, real max_time_step) {
  if (adaptive) {
    const real tfo = std::fmod(xtime, real(history_interval));
    return tfo > real(0) && tfo <= (max_time_step * real(1.05)) / real(60.);
  }
  return (itimestep - 1) % id == 0;
}
// mp_select's hail-size parameters (the schemes CPPWRF runs with do_radar_ref = 1)
inline HailParams hail_params(int mp_physics) {
  HailParams h;
  h.xbm_g = real(3.); h.xmu_g = real(0.);
  h.cge1 = h.xbm_g + real(1.); h.cge2 = h.xmu_g + real(1.); h.cge3 = h.xbm_g + h.xmu_g + real(1.);
  h.cgg1 = wgamma(h.cge1); h.cgg2 = wgamma(h.cge2); h.cgg3 = wgamma(h.cge3);
  const real pi6 = real(3.1415926536) / real(6.0);
  switch (mp_physics) {
    case 6:  // WSM6SCHEME: N0 = 4e6, rho_g = 500
      h.mode = HailMode::Exponential;
      h.xam_g = pi6 * real(500.);
      h.n0exp = double(real(4.e6));
      break;
    case 8: case 28:  // THOMPSON, THOMPSONAERO: N0 from qg (Thompson's graupel intercept)
      h.mode = HailMode::Thompson;
      h.xam_g = pi6 * real(500.);
      h.lamg_fac = rpow(h.cgg3 / h.cgg2 / h.cgg1, real(1.) / h.xbm_g);
      break;
    default:
      h.mode = HailMode::None;
      break;
  }
  return h;
}
// cal_helicity's launches: uh and use_column of the columns 1 <= i < nx, 1 <= j < ny, their smoothing into up, the
// west column's and south row's copies. k: KHelicity with its inputs (cft1 / cft2 / nz set by helicity_coefs)
inline void helicity_coefs(KHelicity& k, double dnw_top, double dn_top, int nz) {
  k.cft2 = -(real(0.5) * real(dnw_top) / real(dn_top));  // - 0.5 * dnw(ktes1) / dn(ktes1), ktes1 = kde - 1
  k.cft1 = real(1.0) - k.cft2;
  k.nz = nz;
}
inline void helicity_launch(const KHelicity& k, View2<real> up, int nx, int ny) {
  column_for(Range2D{1, nx, 1, ny}, k);
  column_for(Range2D{1, nx - 1, 1, ny - 1}, KHeliSmooth{View2<const real>{k.uh.p, k.uh.sj}, View2<const real>{k.ok.p, k.ok.sj}, up});
  const tile::Whole whole;
  parallel_for(Range3D{0, ny, 0, 1, 0, 1}, KHeliEdge{up, true});
  parallel_for(Range3D{0, nx, 0, 1, 0, 1}, KHeliEdge{up, false});
}

}  // namespace cppwrf::phys::driver::nwp
