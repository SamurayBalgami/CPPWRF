// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Goddard 4-ice microphysics (WRF mp_physics = 7, NUWRF4ICESCHEME): phys/module_mp_gsfcgce_4ice_nuwrf.F of WRF v4.8.0
// (gsfcgce_4ice_nuwrf, fall_flux, consat_s, gammagce, sgmap, vqrqi, saticel_s, gamma_toshi, eff_rad). One thread
// runs one column: fall_flux (the sedimentation of rain, snow, graupel, hail and cloud ice, each in sub-steps) and
// then saticel_s level by level, with the statements in WRF's order. C++ level k = Fortran k - 1.
//
// saticel_s works on chunks of CHUNK = 16 columns of a row (i = its + 16 m ...): every statement of a level runs for
// the columns of the chunk one after another, but no value passes from one column to another (each loop over the
// chunk's columns reads and writes only its own column's elements; the scalars between the loops are set before
// they are read), so a column by itself gives WRF's values, with one exception: gfortran (-O2 -ftree-vectorize)
// vectorises the first loop of each level (DO i = 1, irestrict) and computes its four powers tair**1.5,
// tair**1.81, (rr0*y1)**.1666667 and dwv**.3333333 with libmvec's _ZGVbN2vv_pow in pairs of columns from the chunk's
// first column, the last of an odd chunk with the scalar pow: lane (i - its) mod 16 of a chunk of
// min(16, ite - chunk start + 1) columns (vm::pow). consat_s's k loop (31 entries) is vectorised the same way (the
// host constants, gsfcgce_host.cpp). Every other pow / exp / log / log10 is the scalar libm (nm and objdump of WRF's
// r8 object: 4 + 5 _ZGVbN2vv_pow call sites, 74 + 23 + 10 + 11 pow, exp, log, log10).
//
// gamma_toshi (implicit double precision) computes in REAL*16 in WRF's -r8 build (libgcc's __addtf3, __multf3,
// __divtf3, __subtf3, __floatsitf, __extenddftf2, __trunctfdf2 and libquadmath's sinf128). saticel_s calls it only
// with mu + 4, mu + 3 and mu + 1 for mu = min(15, 1000 / ccn_ref + 2) and the two CCN numbers ccn_ref = 1500 (XLAND
// = 1) and 150 (XLAND = 2): six constants, computed once on the host in binary128 with the operations of WRF's
// object (gsfcgce_host.cpp: GCC's __float128 calls the same libgcc routines; the arguments are above 1 and not
// integers, so the sine branch never runs). The kernel takes the ratios gamfac1, gamfac3 of each surface type.
//
// Not ported: the WRF-Chem coupling (gsfcgce_gocart_coupling: auto_conversion, mass2ccn, mass2icn), negcor and
// refl10cm_gsfc (not called for mp_physics = 7), the diagnostic arrays PRECR3D ... PRECH3D (no I/O; nothing reads
// them). PHYSC ... PHYSF are only summed into PHYS_TOT (the kernel writes the sum, as microphysics_driver does).

#include <cmath>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/field.hpp"
#include "core/libm.hpp"

namespace cppwrf::phys::gsfcgce {

constexpr int kMaxLevels = 128;
constexpr int kChunk = 16;  // WRF's CHUNK

// Raw selections of a variable against a constant or another variable (`if (x > c) x = c`) are written with
// sel_lt / sel_gt / sel_if, the same predicate on the host and an integer-domain selection on the CUDA device (ptxas
// folds such branches into FMNMX, which differs for a signed zero or a NaN).
// Fortran MAX(a, b) / MIN(a, b) as gfortran expands them for REAL (b replaces a only when it is larger / smaller:
// MAX(0., -0.) = 0., MAX(-0., 0.) = -0.); on the CUDA device sel_gt / sel_lt (nvcc and ptxas would fold the
// conditional into PTX max / min)
template <typename T>
CPPWRF_HD inline T fmax_(T a, T b) {
#if defined(__CUDA_ARCH__)
  return ::cppwrf::sel_gt(b, a);
#else
  return (b > a) ? b : a;
#endif
}
template <typename T>
CPPWRF_HD inline T fmin_(T a, T b) {
#if defined(__CUDA_ARCH__)
  return ::cppwrf::sel_lt(b, a);
#else
  return (b < a) ? b : a;
#endif
}

// gfortran's x**n for an integer constant n: GCC's power tree (tree-ssa-math-opts.cc powi_table, powi_as_mults)
CPPWRF_HD constexpr int powi_tab(int n) {
  constexpr int t[] = {0, 1, 1, 2, 2, 3, 3, 4, 4, 6};
  return t[n];
}
template <int N, class T>
CPPWRF_HD inline T ipow(T x) {
  static_assert(N >= 1 && N <= 9, "ipow: 1..9");
  if constexpr (N == 1) {
    return x;
  } else {
    constexpr int tn = powi_tab(N);
    return ipow<N - tn>(x) * ipow<tn>(x);
  }
}

// The module's constants after consat_s (and fall_flux's xnor ... rhograul, saticel_s's module-level assignments),
// in double; the kernel converts them to Real. Arrays: rn12a, rn12b, rn13 (consat_s's libmvec loop), aa1, aa2.
struct GodParams {
  // consat_s
  double cmin, al, cp, cpi, t0, t00, alv, alf, als, avc, afc, asc, rw, cw, ci;
  double c358, c172, c409, c76, c218, c580, c610, c149, c879, c141;
  double tnh, roqh, ah, bh, roqg, ag, bg, ag2, bg2, tng, roqg2, qrog2, tns, roqs, as, bs, aw, bw, roqr, tnw;
  double bgh, bgh2, bsh, bwh, bhh, bgq, bgq2, bsq, bwq, bhq, bh3, bhh5;
  double tslopes, tslopeg, draimax, dsnomin4, dgrpmin4;
  double xs, sno11, sno00, dsno11, dsno00, sexp11, sexp00, stt, stexp, slim, sbase;
  double xg, grp11, grp00, dgrp11, dgrp00, gexp11, gexp00, gtt, gtexp, glim, gbase;
  double hai00, hai11, htt0, htt1, haixp;
  double zrc, zsc, zgc, zgc2, zhc, vrc0, vrc1, vrc2, vrc3, vsc, vgc, vgc2, vhc;
  double rn3, rn4, rn5, rn50, rn51, rn52, rn53, rn6, rn60, rn61, rn62, rn63, rn7, rn8, rn9, rn10, rn101, rn102,
      rn10b, rn10c, rn11, rn12, rn14, rn142, rn15, rn15a, rn15a2, rn16, rn17b, rn17c, rn18, rn18a, rn19, rn191, rn192,
      rn192_2, rn19a, rn20, rn20a, rn20b, rn21, bnd21, rn22, rn23, rn231, rn232, rn25, rn30, rn30a, rn32, rn33, rn331,
      rn332, rn34;
  double hn9, hn10, hn10a, hn14, hn15a, hn16, hn17, hn17a, hn19, hn19a, hn20, hn20b;
  double ami50, ami40;
  double rn12a[31], rn12b[31], rn13[31], aa1[31], aa2[31];
  // saticel_s's radar reflectivity factors (module variables to the ** 0.75 / 0.25: scalar pow at run time) and
  // 4.464**0.95 (a constant gfortran folds)
  double ucor, ucos, ucog, ucog2, ucoh, uwet;
  // 5.0e-6*exp(0.304*40.0) (Cooper's curve below -40 C; folded by gfortran)
  double cnci40;
  // saticel_s's effective radius of cloud water: gamma_toshi(mu+4) / gamma_toshi(mu+3) (gamfac3) and
  // gamma_toshi(mu+4) / gamma_toshi(mu+1) (gamfac1) over land (XLAND = 1, ccn 1500 / cm3) and water (XLAND = 2, 150)
  double gamfac1_land, gamfac3_land, gamfac1_water, gamfac3_water;
};

// consat_s (with fall_flux's and saticel_s's module-level constants) and the gamma_toshi constants (host,
// gsfcgce_host.cpp)
GodParams god_params();
// gamma_toshi(x) as WRF's -r8 object computes it (REAL*16), exposed for the unit test
double gamma_toshi_r8(double x);
// saticel_s's thresh_evap = -39.974 * exp(-1.194 * dx / 1000.) (scalar exp at run time)
double god_thresh_evap(double dx);

// sgmap: the snow (isg 1) / graupel (2) intercept scaling factor, the snow density factor (3), the hail factor (4)
template <typename Real>
CPPWRF_HD inline Real sgmap(const GodParams& P, int isg, Real qcs, Real qcg, Real qcg2, Real qch, Real qch2, Real r00,
                            Real tairc) {
  using libm::exp;
  using libm::pow;
  Real ftnsg = Real(1.);
  Real qsg = Real(0.);
  if (isg == 1 || isg == 3) qsg = qcs;
  if (isg == 2) qsg = qcg;
  if (isg == 4) qsg = qch;
  if (qsg > Real(P.cmin)) {
    const Real qsg1 = qsg * r00 * Real(1.e6);
    if (isg == 1 || isg == 3) {
      const Real stt = Real(P.stt), stexp = Real(P.stexp);
      const Real taird = fmin_(Real(0.), fmax_(stt, tairc) + Real(0.0));
      Real ftnsT = exp(-Real(P.tslopes) * taird);
      Real sno1 = Real(P.sno11), dsno1 = Real(P.dsno11), sexp1 = Real(P.sexp11);
      if (taird > stt) {
        sno1 = Real(P.sno00) - (Real(P.sno00) - Real(P.sno11)) * pow(taird / stt, stexp);
        dsno1 = Real(P.dsno00) - (Real(P.dsno00) - Real(P.dsno11)) * pow(taird / stt, stexp);
        sexp1 = Real(P.sexp00) - (Real(P.sexp00) - Real(P.sexp11)) * pow(taird / stt, stexp);
      }
      Real hx = Real(0.), gx = Real(0.), hgx = Real(1.);
      if (qch2 * Real(1.e6) * r00 > Real(0.008)) hx = fmax_(Real(1.), qch2 * Real(1.e6) * r00 * Real(125.));
      if (qcg2 * Real(1.e6) * r00 > Real(0.040)) gx = fmax_(Real(1.), qcg2 * Real(1.e6) * r00 * Real(25.));
      hgx = hx + gx;
      hgx = fmax_(Real(1.), hgx);
      const Real xs = Real(P.xs);
      const Real xx =
          xs - xs * fmin_(Real(P.slim), pow(fmax_(Real(0.), (qsg1 - sno1) / dsno1), sexp1));
      ftnsT = pow(ftnsT, xx);
      const Real fexp = xx;
      const Real ftnsQ = pow(qsg1 / Real(P.sbase), fexp);
      ftnsg = ftnsT * ftnsQ * hgx;
      const Real tns = Real(P.tns);
      const Real tnsmax = r00 * qsg / Real(P.dsnomin4);
      if (ftnsg * tns > tnsmax) ftnsg = tnsmax / tns;
      if (isg == 3) {
        const Real densno = Real(0.001996) * pow(ftnsg * tns / qsg / r00, Real(0.2995));
        ftnsg = fmin_(densno, Real(0.9)) / Real(P.roqs);
      }
    } else if (isg == 2) {
      const Real gtt = Real(P.gtt), gtexp = Real(P.gtexp);
      const Real taird = fmin_(Real(0.), fmax_(gtt, tairc) + Real(0.0));
      Real ftngT = exp(-Real(P.tslopeg) * taird);
      Real grp1 = Real(P.grp11), dgrp1 = Real(P.dgrp11), gexp1 = Real(P.gexp11);
      if (taird > gtt) {
        grp1 = Real(P.grp00) - (Real(P.grp00) - Real(P.grp11)) * pow(taird / gtt, gtexp);
        dgrp1 = Real(P.dgrp00) - (Real(P.dgrp00) - Real(P.dgrp11)) * pow(taird / gtt, gtexp);
        gexp1 = Real(P.gexp00) - (Real(P.gexp00) - Real(P.gexp11)) * pow(taird / gtt, gtexp);
      }
      const Real xg = Real(P.xg);
      const Real xx = xg - xg * fmin_(Real(P.glim), pow(fmax_(Real(0.0), (qsg1 - grp1) / dgrp1), gexp1));
      ftngT = pow(ftngT, xx);
      const Real fexp = xx;
      const Real ftngQ = pow(qsg1 / Real(P.gbase), fexp);
      ftnsg = ftngT * ftngQ;
      const Real tng = Real(P.tng);
      const Real tngmax = r00 * qsg / Real(P.dgrpmin4);
      if (ftnsg * tng > tngmax) ftnsg = tngmax / tng;
    } else if (isg == 4) {
      const Real hai00 = Real(P.hai00), hai11 = Real(P.hai11), htt0 = Real(P.htt0), htt1 = Real(P.htt1);
      Real hai2 = hai00;
      if (tairc <= htt0 && tairc >= htt1)
        hai2 = hai11 + (hai00 - hai11) * pow((tairc - htt1) / (htt0 - htt1), Real(P.haixp));
      if (tairc <= htt1) hai2 = hai11;
      const Real dhai1 = hai2;
      if (qsg1 >= hai2) ftnsg = Real(1.0) - Real(0.80) * fmin_(fmax_(Real(0.), (qsg1 - hai2) / dhai1), Real(1.));
    }
  }
  return ftnsg;
}

// vqrqi: the fall speed (cm/s) of rain (isg 1) and cloud ice (isg 2)
template <typename Real>
CPPWRF_HD inline Real vqrqi(const GodParams& P, int isg, Real r00, Real fv, Real qri, Real ql, Real tair) {
  using libm::pow;
  using std::sqrt;
  const Real const_vt = Real(1.49e4), const_d = Real(11.9), const_m = Real(1. / 5.38e7);
  Real y1 = r00 * qri;
  Real ww1 = Real(0.);
  const Real cmin = Real(P.cmin);
  if (y1 > cmin) {
    if (isg == 1) {
      Real ftnw = Real(1.);
      if (ql < cmin && tair > Real(P.t0)) {
        Real bin_factor = Real(0.11) * pow(Real(1000.) * qri, Real(-1.27)) + Real(0.98);
        bin_factor = fmin_(bin_factor, Real(1.30));
        ftnw = Real(1.) / pow(bin_factor, Real(3.35));
        const Real ftnwmin = r00 * qri / Real(P.draimax);
        if (qri <= Real(0.001)) ftnw = fmax_(ftnw, ftnwmin / Real(P.tnw));
      }
      const Real vs = sqrt(y1);
      const Real vg = sqrt(vs);
      const Real vr = Real(P.vrc0) + Real(P.vrc1) * vg / pow(ftnw, Real(0.25)) +
                      Real(P.vrc2) * vs / pow(ftnw, Real(0.50)) + Real(P.vrc3) * vg * vs / pow(ftnw, Real(0.75));
      ww1 = fmax_(Real(0.e0), fv * vr);
    } else if (isg == 2) {
      y1 = Real(1.e6) * r00 * qri;
      if (y1 > Real(1.e-6)) {
        y1 = y1 * Real(1.e-3);
        const Real bb1 = const_m * pow(y1, Real(0.25));
        const Real bb2 = const_d * pow(bb1, Real(0.5));
        ww1 = fmax_(Real(0.0), const_vt * pow(bb2, Real(1.31)));
        ww1 = ww1 * Real(100.);
        ww1 = ::cppwrf::sel_lt(Real(50.), ww1);  // if (ww1 > 50.) ww1 = 50. (no device min fold)
      }
    }
  }
  return ww1;
}

// eff_rad: the effective radius (micron) of an exponential distribution of slope lambda (1/cm)
template <typename Real>
CPPWRF_HD inline Real eff_rad(Real lambda) {
  if (lambda <= Real(0.e0) || lambda != lambda) return Real(0.e0);
  return Real(1.5e0) / (lambda * Real(100.)) * Real(1.0e+6);
}

// The per-column work arrays (column_work on the GPU): the sedimenting species and the column's constants of
// fall_flux; saticel_s then works level by level on them
#define CPPWRF_GOD_COLUMN(X)                                                                                         \
  X(Real, qcz, NL) X(Real, qrz, NL) X(Real, qiz, NL) X(Real, qsz, NL) X(Real, qgz, NL) X(Real, qhz, NL)              \
  X(Real, rhoz, NL) X(Real, r00z, NL) X(Real, fvz, NL) X(Real, zz, NL) X(Real, dzw, NL) X(Real, vt, NL)

// gsfcgce_4ice_nuwrf for one column (i, j) of the microphysics tile i0 .. i0 + ni - 1 (WRF's its .. ite: the chunks
// and lanes of saticel_s's vectorised loop), then microphysics_driver's PHYS_TOT / ACPHYS_TOT
template <typename Real, int NL = kMaxLevels>
struct GodKernel {
  GodParams P;
  Real dt, thresh_evap;
  int nz;
  long itimestep;  // grid%itimestep (1: saticel_s zeroes the latent heating arrays)
  int i0, ni;
  bool radar;  // diagflag and do_radar_ref = 1: REFL_10CM
  View3<Real> th, qv, qc, qr, qi, qs, qg, qh;
  View3<const Real> rho, pii, p, z, dz8w, w;
  BView2<const Real> ht;
  View2<const Real> xland;
  View2<Real> rainnc, rainncv, snownc, snowncv, graupelnc, graupelncv, hailnc, hailncv, sr;
  View3<Real> re_cloud, re_rain, re_ice, re_snow, re_graupel, re_hail;
  View3<Real> acphysc, acphyse, acphysd, acphyss, acphysm, acphysf, acphys_tot, phys_tot, refl_10cm;
  ColumnWork work{};
  static constexpr std::size_t kWorkBytes = 0 CPPWRF_GOD_COLUMN(CPPWRF_COLUMN_BYTES);

  CPPWRF_HD void operator()(int i, int j) const {
    if (nz > NL) return;
    CPPWRF_COLUMN_SLOTS(work, i, j)
    CPPWRF_GOD_COLUMN(CPPWRF_COLUMN_ARRAY)
    fall_flux(i, j, qcz, qrz, qiz, qsz, qgz, qhz, rhoz, r00z, fvz, zz, dzw, vt);
    saticel(i, j, qcz, qrz, qiz, qsz, qgz, qhz);
  }

  // fall_flux for column (i, j): the sub-stepped sedimentation of rain, snow, graupel, hail and cloud ice; the
  // precipitation RAINNC, RAINNCV, SNOWNC(V), GRAUPELNC(V), HAILNC(V), SR
  CPPWRF_HD void fall_flux(int i, int j, ColPtr<Real> qcz, ColPtr<Real> qrz, ColPtr<Real> qiz, ColPtr<Real> qsz,
                           ColPtr<Real> qgz, ColPtr<Real> qhz, ColPtr<Real> rhoz, ColPtr<Real> r00, ColPtr<Real> fv,
                           ColPtr<Real> zz, ColPtr<Real> dzw, ColPtr<Real> vt) const {
    using libm::pow;
    using std::sqrt;
    const int kte = nz;  // Fortran kte; C++ levels 0 .. kte - 1
    const Real dtb = dt;
    const Real rhoe_s = Real(1.29);
    const Real cmin = Real(P.cmin), t0 = Real(P.t0);
    const Real topo = ht(i, j);
    for (int k = 0; k < kte; ++k) {
      qcz[k] = qc(i, j, k);
      qsz[k] = qs(i, j, k);
      qhz[k] = qh(i, j, k);
      rhoz[k] = rho(i, j, k);
      r00[k] = rhoz[k] * Real(0.001);
      fv[k] = sqrt(rhoe_s / rhoz[k]);
      zz[k] = z(i, j, k);
      dzw[k] = dz8w(i, j, k);
    }
    for (int k = 0; k < kte; ++k) {
      qgz[k] = qg(i, j, k);
      qrz[k] = qr(i, j, k);
      qiz[k] = qi(i, j, k);
    }
    Real pptrain = Real(0.), pptsnow = Real(0.), pptgraul = Real(0.), ppthail = Real(0.), pptice = Real(0.);
    // the limit 0.9 dz / vt of level k on the sub-step (level 1: above the terrain)
    auto limit = [&](Real del_tv, int k, Real v) {
      return fmin_(del_tv, k == 0 ? Real(0.9) * (zz[k] - topo) / v : Real(0.9) * (zz[k] - zz[k - 1]) / v);
    };
    // one species: velocities vel(k) (0 below cmin), sub-steps until the time step is done; ppt accumulates the
    // flux out of the lowest level
    auto sediment = [&](ColPtr<Real> q, Real& ppt, auto vel) {
      Real t_del_tv = Real(0.), del_tv = dtb;
      bool notlast = true;
      while (notlast) {
        int min_q = kte - 1, max_q = -1;  // Fortran kte, kts - 1
        for (int k = 0; k < kte - 1; ++k) {
          vt[k] = Real(0.);
          if (q[k] > cmin) {
            min_q = min_q < k ? min_q : k;
            max_q = max_q > k ? max_q : k;
            vel(k, del_tv);
          }
        }
        if (max_q >= min_q) {
          t_del_tv = t_del_tv + del_tv;
          if (t_del_tv >= dtb) {
            notlast = false;
            del_tv = dtb + del_tv - t_del_tv;
          }
          Real fluxin = Real(0.);
          for (int k = max_q; k >= min_q; --k) {
            Real qz = q[k];
            const Real fluxout = rhoz[k] * vt[k] * qz;
            const Real flux = (fluxin - fluxout) / rhoz[k] / dzw[k];
            qz = qz + del_tv * flux;
            q[k] = fmax_(Real(0.), qz);
            fluxin = fluxout;
          }
          if (min_q == 0) {
            ppt = ppt + fluxin * del_tv;
          } else {
            const Real qz = q[min_q - 1] + del_tv * fluxin / rhoz[min_q - 1] / dzw[min_q - 1];
            q[min_q - 1] = fmax_(Real(0.), qz);
          }
        } else {
          notlast = false;
        }
      }
    };
    // rain (vqrqi; a level whose speed is not positive does not limit the sub-step)
    sediment(qrz, pptrain, [&](int k, Real& del_tv) {
      const Real tair = th(i, j, k) * pii(i, j, k);
      vt[k] = vqrqi(P, 1, r00[k], fv[k], qrz[k], qcz[k], tair);
      vt[k] = vt[k] * Real(0.01);
      if (!(vt[k] > Real(0.0))) return;
      del_tv = limit(del_tv, k, vt[k]);
    });
    // the qg / qh of the level above (k < kte - 2, tair >= -5 C) for sgmap
    auto above = [&](int k, Real tairc, Real& qgz2, Real& qhz2) {
      qhz2 = qhz[k];
      qgz2 = qgz[k];
      if (k + 1 < kte - 2 && tairc >= Real(-5)) {
        qhz2 = qhz[k + 1];
        qgz2 = qgz[k + 1];
      }
    };
    // snow
    sediment(qsz, pptsnow, [&](int k, Real& del_tv) {
      const Real y1 = qsz[k];
      const Real vscf = Real(P.vsc) * fv[k];
      const Real tair = th(i, j, k) * pii(i, j, k);
      const Real tairc = tair - t0;
      Real qgz2, qhz2;
      above(k, tairc, qgz2, qhz2);
      const Real ftns0 = sgmap(P, 1, qsz[k], qgz[k], qgz2, qhz[k], qhz2, r00[k], tairc);
      const Real bsq = Real(P.bsq);
      const Real ftns = pow(ftns0, bsq);
      const Real fros0 = sgmap(P, 3, qsz[k], qgz[k], qgz2, qhz[k], qhz2, r00[k], tairc);
      const Real fros = pow(fros0, bsq);
      vt[k] = fmax_(Real(0.e0), vscf * pow(r00[k] * y1, bsq) / ftns / fros);
      vt[k] = vt[k] * Real(0.01);
      del_tv = limit(del_tv, k, vt[k]);
    });
    // graupel (the high-density graupel above qrog2)
    sediment(qgz, pptgraul, [&](int k, Real& del_tv) {
      const Real y1 = qgz[k];
      const Real vgcr = Real(P.vgc) * fv[k];
      const Real vgcr2 = Real(P.vgc2) * fv[k];
      const Real tair = th(i, j, k) * pii(i, j, k);
      const Real tairc = tair - t0;
      Real qgz2, qhz2;
      above(k, tairc, qgz2, qhz2);
      const Real ftng0 = sgmap(P, 2, qsz[k], qgz[k], qgz2, qhz[k], qhz2, r00[k], tairc);
      Real ftng = pow(ftng0, Real(P.bgq));
      vt[k] = fmax_(Real(0.0), vgcr * pow(r00[k] * y1, Real(P.bgq)) / ftng);
      vt[k] = vt[k] * Real(0.01);
      if (y1 > Real(P.qrog2)) {
        ftng = pow(ftng0, Real(P.bgq2));
        vt[k] = fmax_(Real(0.0), vgcr2 * pow(r00[k] * y1, Real(P.bgq2)) / ftng);
        vt[k] = vt[k] * Real(0.01);
      }
      del_tv = limit(del_tv, k, vt[k]);
    });
    // hail
    sediment(qhz, ppthail, [&](int k, Real& del_tv) {
      const Real y1 = qhz[k];
      const Real vhcr = Real(P.vhc) / sqrt(r00[k]);
      vt[k] = fmax_(Real(0.e0), vhcr * pow(y1 * r00[k], Real(P.bhq)));
      vt[k] = vt[k] * Real(0.01);
      del_tv = limit(del_tv, k, vt[k]);
    });
    // cloud ice (vqrqi above 1e-6 g/m3; a speed of 1e-20 or less does not limit the sub-step)
    sediment(qiz, pptice, [&](int k, Real& del_tv) {
      vt[k] = Real(0.);
      Real y1 = rhoz[k] * Real(1000.) * qiz[k];
      if (y1 >= Real(1.e-6)) {
        const Real tair = th(i, j, k) * pii(i, j, k);
        vt[k] = vqrqi(P, 2, r00[k], fv[k], qiz[k], qcz[k], tair);
      }
      vt[k] = vt[k] * Real(0.01);
      if (vt[k] > Real(1.e-20)) del_tv = limit(del_tv, k, vt[k]);
    });
    snowncv(i, j) = pptsnow;
    snownc(i, j) = snownc(i, j) + pptsnow;
    graupelncv(i, j) = pptgraul;
    graupelnc(i, j) = graupelnc(i, j) + pptgraul;
    hailncv(i, j) = ppthail;
    hailnc(i, j) = hailnc(i, j) + ppthail;
    rainncv(i, j) = pptrain + pptsnow + pptgraul + pptice + ppthail;
    rainnc(i, j) = rainnc(i, j) + pptrain + pptsnow + pptgraul + pptice + ppthail;
    sr(i, j) = Real(0.);
    if (rainncv(i, j) > Real(0.)) sr(i, j) = (pptsnow + pptgraul + pptice + ppthail) / rainncv(i, j);
  }

  // saticel_s for column (i, j): qcz ... qhz hold fall_flux's results (WRF's ql ... qh after fall_flux); qgz / qhz
  // of the levels above k stay those (sgmap's qgz2 / qhz2) until the level is done
  CPPWRF_HD void saticel(int i, int j, ColPtr<Real> qcl, ColPtr<Real> qrn, ColPtr<Real> qci, ColPtr<Real> qcs,
                         ColPtr<Real> qcg, ColPtr<Real> qch) const {
    using libm::exp;
    using libm::log10;
    using libm::pow;
    using std::abs;
    using std::sqrt;
    const int kte = nz;
    const Real d2t = dt;
    const Real cmin = Real(1.e-20), cmin1 = Real(1.e-20);
    const Real t0 = Real(P.t0), t00 = Real(P.t00);
    const Real xssi = Real(0.16), rssi = Real(0.05), xsubi = Real(0.70);
    const Real xnsplnt = Real(370.), xmsplnt = Real(4.4e-8);
    const Real hmtemp1 = Real(-2.), hmtemp2 = Real(-4.), hmtemp3 = Real(-6.), hmtemp4 = Real(-8.);
    const Real r2ig = Real(1.), r2is = Real(1.), r2ih = Real(1.);
    const Real tb0 = Real(0.), qb0 = Real(0.);
    const Real dwv0 = Real(0.226);
    const Real Rc = Real(1.e-3), Ra = Real(1.e-5), Cna = Real(500.);
    const Real bs3 = Real(P.bs) + Real(3.), bg3 = Real(P.bg) + Real(3.), bs6 = Real(P.bs) + Real(6.);
    const Real bsh5 = Real(2.5) + Real(P.bsh), bgh5 = Real(2.5) + Real(P.bgh);
    const Real bg3_2 = Real(P.bg2) + Real(3), bgh5_2 = Real(2.5) + Real(P.bgh2);
    const Real bh3 = Real(P.bh3), bhh5 = Real(P.bhh5), bsq = Real(P.bsq), bgq = Real(P.bgq), bgq2 = Real(P.bgq2),
               bhq = Real(P.bhq), bs = Real(P.bs);
    const Real r10t = Real(P.rn10) * d2t, r25a = Real(P.rn25);
    const Real r11t = Real(P.rn11) * d2t, r19t = Real(P.rn19) * d2t, r19at = Real(P.rn19a) * d2t,
               r20t = Real(P.rn20) * d2t, r23t = Real(P.rn23) * d2t, r30t = Real(P.rn30) * d2t,
               r33t = Real(P.rn33) * d2t;
    const Real alf = Real(P.alf), alv = Real(P.alv), qrog2 = Real(P.qrog2), cpi = Real(P.cpi);
    const Real roqs = Real(P.roqs), roqg = Real(P.roqg), roqg2 = Real(P.roqg2), roqr = Real(P.roqr);
    const Real tns = Real(P.tns), tng = Real(P.tng), tnw = Real(P.tnw);
    const Real c358 = Real(P.c358), c172 = Real(P.c172), c409 = Real(P.c409), c76 = Real(P.c76),
               c218 = Real(P.c218), c580 = Real(P.c580), c610 = Real(P.c610);
    const Real rn20a = Real(P.rn20a), rn20b = Real(P.rn20b), rn10c = Real(P.rn10c), rn10b = Real(P.rn10b),
               rn30a = Real(P.rn30a), rn17b = Real(P.rn17b), rn17c = Real(P.rn17c), rn20 = Real(P.rn20);
    const Real rn50 = Real(P.rn50), rn51 = Real(P.rn51), rn52 = Real(P.rn52), rn53 = Real(P.rn53),
               rn60 = Real(P.rn60), rn61 = Real(P.rn61), rn62 = Real(P.rn62), rn63 = Real(P.rn63);
    const Real ami50 = Real(P.ami50), ami40 = Real(P.ami40);
    const Real zrc = Real(P.zrc), zsc = Real(P.zsc), zgc = Real(P.zgc), zgc2 = Real(P.zgc2), zhc = Real(P.zhc);
    // the lanes of saticel_s's vectorised first loop: column i - i0 of the tile in chunks of 16
    const int ic = (i - i0) % kChunk;
    const int irestrict = (ni - (i - i0) / kChunk * kChunk) < kChunk ? ni - (i - i0) / kChunk * kChunk : kChunk;
    // the latent heating arrays start at 0 at the first step
    if (itimestep == 1) {
      for (int k = 0; k < kte; ++k) {
        acphysc(i, j, k) = Real(0.);
        acphyse(i, j, k) = Real(0.);
        acphysd(i, j, k) = Real(0.);
        acphyss(i, j, k) = Real(0.);
        acphysf(i, j, k) = Real(0.);
        acphysm(i, j, k) = Real(0.);
      }
    }
    const Real rho1 = rho(i, j, 0) * Real(0.001);
    const Real xl = xland(i, j);
    for (int k = 0; k < kte; ++k) {
      // ---- convert from MKS to cgs (the level's inputs; qcl ... qch: fall_flux's results)
      const Real rhok = rho(i, j, k) * Real(0.001);
      const Real p0k = p(i, j, k) * Real(10.0);
      const Real pik = pii(i, j, k);
      const Real ww1 = w(i, j, k) * Real(100.);
      const Real fvk = sqrt(rho1 / rhok);
      const Real qci_in = qci[k];

      // ---- loop 1: the level's constants and state; dynamic viscosity, diffusivity, conductivity
      const Real rp0 = Real(3.799052e3) / p0k;
      const Real pi0 = pik;
      const Real pir = Real(1.) / pik;
      const Real pr0 = Real(1.) / p0k;
      const Real r00 = rhok;
      const Real rr0 = Real(1.) / rhok;
      const Real rrs = sqrt(rr0);
      const Real rrq = sqrt(rrs);
      const Real fv0 = fvk;
      const Real fvs = sqrt(fvk);
      const Real zrr = Real(1.e5) * zrc * rrq;
      const Real zsr = Real(1.e5) * zsc * rrq;
      const Real zgr = Real(1.e5) * zgc * rrq;
      const Real zhr = Real(1.e5) * zhc * rrq;
      const Real cp409 = c409 * pi0;
      const Real cv409 = c409 * Real(P.avc);
      const Real cp580 = c580 * pi0;
      const Real cs580 = c580 * Real(P.asc);
      const Real alvr = r00 * alv;
      const Real afcp = Real(P.afc) * pir;
      const Real avcp = Real(P.avc) * pir;
      const Real ascp = Real(P.asc) * pir;
      const Real vscf = Real(P.vsc) * fv0;
      const Real vgcf = Real(P.vgc) * fv0;
      const Real vgcf2 = Real(P.vgc2) * fv0;
      const Real vhcr = Real(P.vhc) * rrs;
      const Real dwvp = Real(P.c879) * pr0;
      const Real r3f = Real(P.rn3) * fv0;
      const Real r4f = Real(P.rn4) * fv0;
      const Real r5f = Real(P.rn5) * fv0;
      const Real r6f = Real(P.rn6) * fv0;
      const Real r12r = Real(P.rn12) * r00;
      const Real r14f = Real(P.rn14) * fv0;
      const Real r14f2 = Real(P.rn142) * fv0;
      const Real r15f = Real(P.rn15) * fv0;
      const Real r15af = Real(P.rn15a) * fv0;
      const Real r15af2 = Real(P.rn15a2) * fv0;
      const Real r18r = Real(P.rn18) * rr0;
      const Real r22f = Real(P.rn22) * fv0;
      const Real r25rt = Real(P.rn25) * rr0 * d2t;
      const Real r32rt = Real(P.rn32) * d2t * rrs;
      const Real r7rf = Real(P.rn7) * rr0 * fv0;
      const Real r8rf = Real(P.rn8) * rr0 * fv0;
      const Real r9rf = Real(P.rn9) * rr0 * fv0;
      const Real r16rf = Real(P.rn16) * rr0 * fv0;
      const Real r101r = Real(P.rn101) * rr0;
      const Real r102rf = Real(P.rn102) * rrs * fvs;
      const Real r191r = Real(P.rn191) * rr0;
      const Real r192rf = Real(P.rn192) * rrs * fvs;
      const Real r192rf2 = Real(P.rn192_2) * rrs * fvs;
      const Real r331r = Real(P.rn331) * rr0;
      const Real r332rf = Real(P.rn332) * rrs * fvs;
      const Real r34f = Real(P.rn34) * fv0;
      const Real r231r = Real(P.rn231) * rr0;
      const Real r232rf = Real(P.rn232) * rrs * fvs;
      const Real h9r = Real(P.hn9) * rr0;
      const Real h10r = Real(P.hn10) * rr0;
      const Real h14r = Real(P.hn14) * rrs;
      const Real h15ar = Real(P.hn15a) * rrs;
      const Real h16r = Real(P.hn16) * rr0;
      const Real h17r = Real(P.hn17) * rr0;
      const Real h17aq = Real(P.hn17a) * rrq;
      const Real h19aq = Real(P.hn19a) * rrq;
      const Real h19rt = Real(P.hn19) * rr0 * d2t;
      const Real h10ar = Real(P.hn10a) * r00;
      const Real h20t = Real(P.hn20) * d2t;
      const Real h20bq = Real(P.hn20b) * rrq;

      Real pt = th(i, j, k);
      Real qv_ = qv(i, j, k);
      Real qc_ = qcl[k];
      Real qr_ = qrn[k];
      Real qi_ = qci[k];
      Real qs_ = qcs[k];
      Real qg_ = qcg[k];
      Real qh_ = qch[k];
      if (qc_ <= cmin) qc_ = Real(0.0);
      if (qr_ <= cmin) qr_ = Real(0.0);
      if (qi_ <= cmin) qi_ = Real(0.0);
      if (qs_ <= cmin) qs_ = Real(0.0);
      if (qg_ <= cmin) qg_ = Real(0.0);
      if (qh_ <= cmin) qh_ = Real(0.0);
      Real tair = (pt + tb0) * pi0;
      Real tairc = tair - t0;
      Real zr = zrr, zs = zsr, zg = zgr, zh = zhr;
      Real vr = Real(0.0), vs = Real(0.0), vg = Real(0.0), vi = Real(0.0), vh = Real(0.0);
      Real ftns = Real(1.), ftng = Real(1.), ftns0 = Real(1.), ftng0 = Real(1.), fros = Real(1.), ftnh = Real(1.),
           ftnh0 = Real(1.), fros0 = Real(1.);
      Real cnd = Real(0.0), dep = Real(0.), ern = Real(0.0), pint = Real(0.0), pidep = Real(0.0);
      Real psdep = Real(0.), pgdep = Real(0.), dd1 = Real(0.), dd = Real(0.), pgsub = Real(0.), psmlt = Real(0.),
           pgmlt = Real(0.), pimlt = Real(0.), psacw = Real(0.), piacr = Real(0.), pssub = Real(0.0),
           psfw = Real(0.0), psfi = Real(0.0), pgfr = Real(0.), psacr = Real(0.), wgacr = Real(0.),
           pihom = Real(0.), pidw = Real(0.0), psaut = Real(0.0), psaci = Real(0.0), praci = Real(0.0),
           pwacs = Real(0.0), qsacw = Real(0.0), pracs = Real(0.0), qracs = Real(0.0), qsacr = Real(0.0),
           pgaut = Real(0.0), praut = Real(0.0), pracw = Real(0.0), pgacs = Real(0.0), qgacw = Real(0.0),
           dgaci = Real(0.0), dgacs = Real(0.0), wgacs = Real(0.0), wgaci = Real(0.0), dgacw = Real(0.0),
           dgacr = Real(0.), pgwet = Real(0.0), qgacr = Real(0.0), pimm = Real(0.0), pcfr = Real(0.0),
           pihms = Real(0.0), pihmg = Real(0.0), pmlts = Real(0.0), pmltg = Real(0.0), phfr = Real(0.0),
           phmlt = Real(0.0), dhacw = Real(0.0), qhacw = Real(0.0), dhacr = Real(0.0), qhacr = Real(0.0),
           whacr = Real(0.0), dhaci = Real(0.0), whaci = Real(0.0), dhacs = Real(0.0), phacs = Real(0.0),
           whacs = Real(0.0), dhacg = Real(0.0), whacg = Real(0.0), phwet = Real(0.0), phdep = Real(0.0),
           phsub = Real(0.0), pvapg = Real(0.0), pvaph = Real(0.0), primh = Real(0.0), dlt4 = Real(0.0),
           dlt3 = Real(0.0), dlt2 = Real(0.0), dlt1 = Real(0.0);
      Real pihmh = Real(0.), pracg = Real(0.), qracg = Real(0.), pg2h = Real(0.), dda0 = Real(0.);
      Real y1 = Real(0.), y2 = Real(0.), y3 = Real(0.), y4 = Real(0.), y5 = Real(0.), qsw = Real(0.), qsi = Real(0.), ssi = Real(0.), esi = Real(0.), rtair = Real(0.),
                              dm = Real(0.), rsub1 = Real(0.), ssw = Real(0.), esw = Real(0.);
      (void)pgaut;
      (void)phacs;
      (void)dhacs;
      (void)dhacg;
      (void)dhaci;
      // libmvec's lanes (WRF's vectorised loop over the chunk's columns)
      y1 = Real(P.c149) * vm::pow(tair, Real(1.5), ic, irestrict) / (tair + Real(120.));
      const Real dwv = dwvp * vm::pow(tair, Real(1.81), ic, irestrict);
      const Real tca = Real(P.c141) * y1;
      const Real scv =
          Real(1.) / (vm::pow(rr0 * y1, Real(.1666667), ic, irestrict) * vm::pow(dwv, Real(.3333333), ic, irestrict));

      // ---- loop 2: ZR, ZS, ZG, ZH and the fall speeds; PSAUT, PSACI, PSACW, PRACI, PIACR, PWACS; PRAUT, PRACW
      if (qr_ > cmin) {
        dd = r00 * qr_;
        y1 = sqrt(dd);
        y2 = sqrt(y1);
        zr = zrc / y2;
      }
      vr = vqrqi(P, 1, r00, fv0, qr_, qc_, tair);
      vi = vqrqi(P, 2, r00, fv0, qi_, qc_, tair);
      ftns = Real(1.);
      ftns0 = Real(1.);
      // sgmap's qg / qh of the level above (WRF's saticel_s inputs qgwrf / qhwrf)
      Real qhz2, qgz2;
      auto above = [&](Real tc) {
        qhz2 = qch[k];
        qgz2 = qcg[k];
        if (k + 1 < kte - 2 && tc >= Real(-5)) {
          qhz2 = qch[k + 1];
          qgz2 = qcg[k + 1];
        }
      };
      auto sg = [&](int isg) { return sgmap(P, isg, qs_, qg_, qgz2, qh_, qhz2, r00, tairc); };
      above(tairc);
      ftns0 = sg(1);
      fros0 = sg(3);
      if (qs_ > cmin) {
        dd = r00 * qs_;
        y1 = pow(dd, Real(.25));
        ftns = Real(1.);
        ftns = pow(ftns0, Real(0.25));
        fros = Real(1);
        fros = pow(fros0, Real(0.25));
        zs = zsc / y1 * ftns * fros;
        ftns = pow(ftns0, bsq);
        fros = pow(fros0, bsq);
        vs = fmax_(Real(0.), vscf * pow(dd, bsq) / ftns / fros);
      }
      ftng = Real(1.);
      ftng0 = Real(1.);
      ftng0 = sg(2);
      if (qg_ > cmin) {
        dd = r00 * qg_;
        y1 = pow(dd, Real(.25));
        ftng = Real(1.);
        ftng = pow(ftng0, Real(0.25));
        zg = zgc / y1 * ftng;
        if (dd > qrog2) zg = zgc2 / y1 * ftng;
        ftng = pow(ftng0, bgq);
        vg = fmax_(Real(0.0), vgcf * pow(dd, bgq) / ftng);
        if (dd > qrog2) {
          ftng = pow(ftng0, bgq2);
          vg = fmax_(Real(0.e0), vgcf2 * pow(dd, bgq2) / ftng);
        }
      }
      ftnh0 = sg(4);
      if (qh_ > cmin) {
        dd = r00 * qh_;
        y1 = pow(dd, Real(.25));
        ftnh = pow(ftnh0, Real(0.25));
        zh = zhc / y1 * ftnh;
        ftnh = pow(ftnh0, bhq);
        vh = fmax_(Real(0.0), vhcr * pow(dd, bhq) / ftnh);
      }
      if (qr_ <= cmin1) vr = Real(0.0);
      if (qs_ <= cmin1) vs = Real(0.0);
      if (qg_ <= cmin1) vg = Real(0.0);
      if (qi_ <= cmin1) vi = Real(0.0);
      if (qh_ <= cmin1) vh = Real(0.0);

      pihms = Real(0.0);
      pihmg = Real(0.0);
      psaut = Real(0.0);
      psaci = Real(0.0);
      praci = Real(0.0);
      piacr = Real(0.0);
      psacw = Real(0.0);
      pwacs = Real(0.0);
      qsacw = Real(0.0);
      ftns = Real(1.);
      ftng = Real(1.);
      ftnh = Real(1.);
      ftns = ftns0;
      ftng = ftng0;
      if (tair < t0) {
        const Real rn1 = Real(1.) / Real(300.);
        const Real bnd1 = Real(6.e-5);
        esi = Real(0.25);
        psaut = r2is * fmax_(Real(0.0), rn1 * esi * (qi_ - bnd1 * fv0 * fv0));
        ftns = ftns0;
        ftng = ftng0;
        fros = fros0;
        ftnh = ftnh0;
        esi = Real(1.0);
        const Real dmicrons =
            pow(r00 * qs_ / (roqs * fros) / cpi / (tns * ftns), Real(.25)) * Real(1.e4);
        esi = fmin_(Real(1.), pow(dmicrons / Real(375.), Real(3.)));
        y1 = Real(1.0);
        if (vs > Real(0.)) y1 = abs((vs - vi) / vs);
        psaci = r2is * y1 * r3f * qi_ / pow(zs, bs3) * ftns * esi;
        if (qs_ <= cmin) psaci = Real(0.);
        psacw = r2is * r4f * qc_ / pow(zs, bs3) * ftns;
        if (qs_ <= cmin) psacw = Real(0.);
        y2 = Real(0.);
        if ((tairc <= hmtemp1) && (tairc >= hmtemp4)) y2 = Real(0.5);
        if ((tairc <= hmtemp2) && (tairc >= hmtemp3)) y2 = Real(1.);
        pihms = r2ih * psacw * y2 * xnsplnt * Real(1000.) * xmsplnt;
        psacw = psacw - pihms;
        pwacs = r2is * r34f * qc_ / pow(zs, bs6) * ftns * fros;
        if (qs_ <= cmin) pwacs = Real(0.);
        y1 = Real(1.) / zr;
        y2 = y1 * y1;
        y3 = y1 * y2;
        y5 = Real(1.0);
        if (vr > Real(0.)) y5 = abs((vr - vi) / vr);
        dd = y5 * r5f * qi_ * y3 * (rn50 + rn51 * y1 + rn52 * y2 + rn53 * y3);
        praci = fmax_(Real(0.0), dd);
        if (qr_ <= cmin) praci = Real(0.);
        y4 = y3 * y3;
        dd1 = y5 * r6f * qi_ * y4 * (rn60 + rn61 * y1 + rn62 * y2 + rn63 * y3);
        piacr = fmax_(Real(0.0), dd1);
        if (qr_ <= cmin) piacr = Real(0.);
      } else {
        qsacw = r2is * r4f * qc_ / pow(zs, bs3) * ftns;
        if (qs_ <= cmin) psacw = Real(0.);
      }
      praut = fmax_(Real(0.0), Real(P.rn21) * (qc_ - Real(P.bnd21)));
      y1 = Real(1.) / zr;
      y2 = y1 * y1;
      y3 = y1 * y2;
      y4 = r22f * qc_ * y3 * (rn50 + rn51 * y1 + rn52 * y2 + rn53 * y3);
      pracw = fmax_(Real(0.0), y4);
      if (qr_ <= cmin) pracw = Real(0.);
      pidep = Real(0.0);
      psfw = Real(0.0);
      psfi = Real(0.0);

      // ---- loop 3: PSFW, PSFI (Bergeron)
      if (tair < t0) {
        y1 = fmax_(fmin_(tairc, Real(-1.)), Real(-31.));
        const int it = int(abs(y1));
        y1 = Real(P.rn12a[it - 1]);
        y2 = Real(P.rn12b[it - 1]);
        y3 = Real(P.rn13[it - 1]);
        psfw = r2is * fmax_(Real(0.0), d2t * y1 * (y2 + r12r * qc_) * qi_);
        psfi = r2is * y3 * qi_;
        y4 = Real(1.) / (tair - c358);
        y5 = Real(1.) / (tair - c76);
        qsw = rp0 * exp(c172 - c409 * y4);
        qsi = rp0 * exp(c218 - c580 * y5);
        Real hfact = (qv_ + qb0 - qsi) / (qsw - qsi + cmin1);
        hfact = ::cppwrf::sel_lt(Real(1.), hfact);  // if (hfact > 1.) hfact = 1.
        ssi = (qv_ + qb0) / qsi - Real(1.);
        // (fssi and Meyers' r_nci: overwritten by Cooper's curve below)
        const Real c_nci = tairc < Real(-40.0) ? Real(P.cnci40) : Real(5.0e-6) * exp(Real(0.304) * abs(tairc));
        Real r_nci = c_nci;
        r_nci = fmax_(r_nci, r00 * qi_ / ami50);
        dd = fmin_((r00 * qi_ / r_nci), ami40);
        const Real yy1 = Real(1.) - Real(P.aa2[it - 1]);
        const Real sfact = (pow(ami50, yy1) - pow(ami40, yy1)) / (pow(ami50, yy1) - pow(dd, yy1));
        esi = qsi / rp0 * c610;
        y3 = Real(1.) / tair;
        const Real term1 = y3 * (rn20a * y3 - rn20b);
        const Real term2 = rn10c * tair / esi;
        dd = term1 + term2;
        const Real fdwv = dd / (term1 + term2 * dwv0 / dwv);
        psfw = fmax_(Real(0.0), d2t * y1 * fdwv * (y2 * fdwv + r12r * qc_) * qi_);
        psfw = Real(0.0);
        if (hfact > Real(0.)) {
          psfi = r2is * psfi * hfact * sfact * fdwv;
        } else {
          psfi = Real(0.);
        }
        if (qi_ <= Real(1.e-5) * fv0 * fv0) psfi = Real(0.0);
      }

      // ---- loop 4: PGACS, WGACS, WHACS, WHACG, DGACW, DHACW, Hallett-Mossop, DGACI, WGACI, WHACI, DGACR, PRACG,
      // DHACR, PGWET, PHWET
      y1 = abs(vg - vs);
      y2 = zs * zg;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      y2 = y1 * (y3 / ipow<5>(zs) + y4 / ipow<3>(zs) + y5 / zs);
      pgacs = r2ig * r2is * r9rf * y2 * ftns * ftng * fros;
      if (qs_ <= cmin) pgacs = Real(0.);
      if (qg_ <= cmin) pgacs = Real(0.);
      dgacs = pgacs;
      dgacs = Real(0.0);
      wgacs = Real(0.0);
      wgacs = Real(10.) * r9rf * y2 * ftns * ftng * fros;
      if (qg_ <= cmin) wgacs = Real(0.);
      if (qs_ <= cmin) wgacs = Real(0.);

      dhacs = Real(0.0);
      whacs = Real(0.0);
      y1 = abs(vh - vs);
      y2 = zs * zh;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      dd = y1 * (y3 / ipow<5>(zs) + y4 / ipow<3>(zs) + y5 / zs);
      whacs = r2ih * r2is * fmin_(h9r * dd * ftnh * ftns * fros, qs_ / d2t);
      if (qs_ <= cmin) whacs = Real(0.);
      if (qh_ <= cmin) whacs = Real(0.);

      dhacg = Real(0.0);
      whacg = Real(0.0);
      y1 = abs(vh - vg);
      y2 = zg * zh;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      dd = y1 * (y3 / ipow<5>(zg) + y4 / ipow<3>(zg) + y5 / zg);
      whacg = r2ih * r2ig * fmin_(h10r * dd * ftnh * ftng, qg_ / d2t);
      if (r00 * qg_ > qrog2) whacg = whacg / roqg * roqg2 * Real(0.5);
      if (qg_ <= cmin) whacg = Real(0.);
      if (qh_ <= cmin) whacg = Real(0.);

      y1 = Real(1.) / pow(zg, bg3);
      esi = Real(1.0);
      Real dmicrong = pow(r00 * qg_ / roqg / cpi / (tng * ftng), Real(.25)) * Real(1.e4);
      if (r00 * qg_ > qrog2) {
        y1 = Real(1.) / pow(zg, bg3_2);
        dmicrong = pow(r00 * qg_ / roqg2 / cpi / (tng * ftng), Real(.25)) * Real(1.e4);
      }
      esi = fmin_(Real(1.), pow(dmicrong / Real(500.), Real(1.1)));
      dgacw = r2ig * esi * r14f * qc_ * y1 * ftng;
      if (r00 * qg_ > qrog2) dgacw = r2ig * esi * r14f2 * qc_ * y1 * ftng;
      if (qg_ <= cmin) dgacw = Real(0.);

      dhacw = Real(0.0);
      y2 = Real(1.) / pow(zh, bh3);
      dhacw = r2ih * fmax_(Real(0.0), h14r * qc_ * y2 * ftnh);
      if (qh_ <= cmin) dhacw = Real(0.);

      y2 = Real(0.);
      if ((tairc <= hmtemp1) && (tairc >= hmtemp4)) y2 = Real(0.5);
      if ((tairc <= hmtemp2) && (tairc >= hmtemp3)) y2 = Real(1.);
      pihmg = r2ig * dgacw * y2 * xnsplnt * Real(1000.) * xmsplnt;
      dgacw = r2ig * (dgacw - pihmg);
      pihmh = Real(0.0);
      pihmh = r2ih * dhacw * y2 * xnsplnt * Real(1000.) * xmsplnt;
      dhacw = r2ih * (dhacw - pihmh);

      qgacw = r2ig * dgacw;
      qhacw = r2ih * dhacw;
      y1 = Real(1.) / pow(zg, bg3);
      y5 = Real(1.0);
      if (vg > Real(0.)) y5 = abs((vg - vi) / vg);
      dgaci = r2ig * y5 * r15f * qi_ * y1 * ftng;
      if (qg_ <= cmin) dgaci = Real(0.);
      dgaci = Real(0.0);
      wgaci = Real(0.0);
      wgaci = y5 * r15af * qi_ * y1 * ftng;
      if (r00 * qg_ > qrog2) {
        y1 = Real(1.) / pow(zg, bg3_2);
        wgaci = y5 * r15af2 * qi_ * y1 * ftng;
      }
      if (qg_ <= cmin) wgaci = Real(0.);

      dhaci = Real(0.0);
      whaci = Real(0.0);
      y5 = Real(1.0);
      if (vh > Real(0.)) y5 = abs((vh - vi) / vh);
      y2 = Real(1.) / pow(zh, bh3);
      whaci = r2ih * fmin_(y5 * h15ar * qi_ * y2 * ftnh, qi_ / d2t);
      if (qh_ <= cmin) whaci = Real(0.);

      y1 = abs(vg - vr);
      y2 = zr * zg;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      dd = r16rf * y1 * (y3 / ipow<5>(zr) + y4 / ipow<3>(zr) + y5 / zr) * ftng;
      dgacr = r2ig * fmax_(Real(0.0), dd);
      if (qg_ <= cmin) dgacr = Real(0.);
      if (qr_ <= cmin) dgacr = Real(0.);
      qgacr = dgacr;

      pracg = Real(0.);
      qracg = Real(0.);
      y2 = zr * zg;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      pracg = r16rf / roqr * roqg * y1 * (y3 / ipow<5>(zg) + y4 / ipow<3>(zg) + y5 / zg) * ftng;
      if (r00 * qg_ > qrog2) pracg = pracg / roqg * roqg2;
      if (qg_ <= cmin) pracg = Real(0.);
      if (qr_ <= cmin) pracg = Real(0.);
      qracg = fmin_(d2t * pracg, qg_);

      y1 = abs(vh - vr);
      y2 = zr * zh;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      dd = h16r * y1 * ftnh * (y3 / ipow<5>(zr) + y4 / ipow<3>(zr) + y5 / zr);
      dhacr = r2ih * fmax_(Real(0.0), dd);
      if (qh_ <= cmin) dhacr = Real(0.);
      if (qr_ <= cmin) dhacr = Real(0.);
      qhacr = dhacr;

      if (tair >= t0) {
        dgacs = Real(0.0);
        wgacs = Real(0.0);
        whacs = Real(0.0);
        whacg = Real(0.0);
        dgacw = Real(0.0);
        dhacw = Real(0.0);
        dgaci = Real(0.0);
        wgaci = Real(0.0);
        whaci = Real(0.0);
        dgacr = Real(0.0);
        pracg = Real(0.0);
        dhacr = Real(0.0);
      } else {
        pgacs = Real(0.0);
        qgacw = Real(0.0);
        qhacw = Real(0.0);
        qgacr = Real(0.0);
        qracg = Real(0.0);
        qhacr = Real(0.0);
      }

      pgwet = Real(0.0);
      if (tair < t0) {
        y1 = Real(1.) / (alf + rn17c * fmax_(tairc, Real(-75.0)));
        y2 = r191r / (zg * zg) + r192rf / pow(zg, bgh5);
        if (r00 * qg_ > qrog2) y2 = (r191r / (zg * zg) + r192rf2 / pow(zg, bgh5_2));
        y4 = alvr * dwv * (rp0 - (qv_ + qb0)) - tca * tairc;
        dd = y1 * (rn20 * ftng * y4 * y2 + (wgaci + wgacs) * (alf + rn17b * tairc));
        pgwet = fmax_(Real(0.0), dd);
        if (qg_ <= cmin) pgwet = Real(0.);
      }

      phwet = Real(0.0);
      if (tair < t0) {
        y1 = Real(1.) / (alf + rn17c * tairc);
        y3 = Real(.78) / (zh * zh) + h17aq * scv / pow(zh, bhh5);
        y4 = alvr * dwv * (rp0 - (qv_ + qb0)) - tca * tairc;
        dd = y1 * (h17r * ftnh * y4 * y3 + (whaci + whacs + whacg) * (alf + rn17b * tairc));
        phwet = r2ih * fmax_(Real(0.0), dd);
        if (qh_ <= cmin) phwet = Real(0.);
      }

      // ---- loop 5: negative cloud water; wet graupel to hail; hail riming
      y1 = qc_ / d2t;
      psacw = fmin_(y1, psacw);
      pihms = fmin_(y1, pihms);
      praut = fmin_(y1, praut);
      pracw = fmin_(y1, pracw);
      psfw = fmin_(y1, psfw);
      dgacw = fmin_(y1, dgacw);
      pihmg = fmin_(y1, pihmg);
      dhacw = fmin_(y1, dhacw);
      pihmh = fmin_(y1, pihmh);
      qsacw = fmin_(y1, qsacw);
      qgacw = fmin_(y1, qgacw);
      qhacw = fmin_(y1, qhacw);

      y1 = d2t * (psacw + praut + pracw + psfw + dgacw + qsacw + qgacw + pihms + pihmg + dhacw + qhacw + pihmh);
      qc_ = qc_ - y1;
      if (qc_ < Real(0.0)) {
        y2 = Real(1.);
        if (y1 != Real(0.)) y2 = qc_ / y1 + Real(1.);
        psacw = psacw * y2;
        praut = praut * y2;
        pracw = pracw * y2;
        psfw = psfw * y2;
        dgacw = dgacw * y2;
        dhacw = dhacw * y2;
        qsacw = qsacw * y2;
        qgacw = qgacw * y2;
        qhacw = qhacw * y2;
        pihms = pihms * y2;
        pihmg = pihmg * y2;
        pihmh = pihmh * y2;
        qc_ = Real(0.0);
      }

      y1 = dgacw + dgacr;
      if (y1 < Real(.95) * pgwet || y1 == Real(0.)) {
        wgaci = Real(0.0);
        wgacs = Real(0.0);
      }
      pg2h = Real(0.0);
      if (y1 > Real(0.) && pgwet > Real(0.) && y1 > Real(1.0) * pgwet) {
        pg2h = qg_ / d2t;
        pg2h = fmin_(pg2h, qg_ / d2t);
      }

      whacr = phwet - dhacw - whaci - whacs - whacg;
      y2 = dhacw + dhacr;
      if (y2 < Real(0.95) * phwet || y2 == Real(0.)) {
        whacr = Real(0.0);
        whaci = Real(0.0);
        whacg = Real(0.0);
        whacs = Real(0.0);
      }

      primh = Real(0.0);
      if (y2 > Real(0.) && phwet > Real(0.) && y2 < Real(.95) * phwet) {
        Real rim_frac = Real(2.0) * fmin_((Real(1.) - y2 / phwet) * (Real(1.) - y2 / phwet), Real(1.0));
        rim_frac = rim_frac * fmin_((tairc / (t00 - t0)) * (tairc / (t00 - t0)), Real(1.0));
        primh = rim_frac * dhacw;
        primh = fmin_(primh, qh_ / d2t);
      }

      // ---- loop 6: negative cloud ice; PR, PS, PG; PRACS, PSACR, PGFR / PHFR; negative rain and snow; graupel,
      // hail; freezing heat; PSMLT, PGMLT, PHMLT; PIHOM, PIDW, PIMLT, PIMM, PCFR
      y1 = qi_ / d2t;
      psaut = fmin_(y1, psaut);
      psaci = fmin_(y1, psaci);
      praci = fmin_(y1, praci);
      psfi = fmin_(y1, psfi);
      dgaci = fmin_(y1, dgaci);
      wgaci = fmin_(y1, wgaci);
      whaci = fmin_(y1, whaci);

      qi_ = qi_ + d2t * (pihms + pihmg + pihmh);
      y1 = d2t * (psaut + psaci + praci + psfi + dgaci + wgaci + whaci);
      qi_ = qi_ - y1;
      if (qi_ < Real(0.0)) {
        y2 = Real(1.);
        if (y1 != Real(0.0)) y2 = qi_ / y1 + Real(1.);
        psaut = psaut * y2;
        psaci = psaci * y2;
        praci = praci * y2;
        psfi = psfi * y2;
        dgaci = dgaci * y2;
        wgaci = wgaci * y2;
        whaci = whaci * y2;
        qi_ = Real(0.0);
      }

      wgacr = qgacr + qgacw;
      dlt3 = Real(0.0);
      if (qr_ < Real(1.e-4)) dlt3 = Real(1.);
      dlt4 = Real(1.);
      if (qc_ > Real(5.e-4)) dlt4 = Real(0.0);
      if (qs_ <= Real(1.e-4)) dlt4 = Real(1.);
      if (tair >= t0) {
        dlt3 = Real(0.0);
        dlt4 = Real(0.0);
      }
      const Real pr = d2t * (qsacw + praut + pracw + wgacr + qhacw - qgacr);
      const Real ps = d2t * (psaut + psaci + dlt4 * psacw + psfw + psfi);
      const Real pg = d2t * (dlt3 * praci + dgaci + wgaci + dgacw + (Real(1.) - dlt4) * psacw + primh);

      qracs = Real(0.0);
      y1 = abs(vr - vs);
      y2 = zr * zs;
      y3 = Real(5.) / y2;
      y4 = Real(.08) * y3 * y3;
      y5 = Real(.05) * y3 * y4;
      pracs = r2ig * r2is * (r7rf * y1 * (y3 / ipow<5>(zs) + y4 / ipow<3>(zs) + y5 / zs) * ftns * fros);
      if (qs_ <= cmin) pracs = Real(0.);
      if (qr_ <= cmin) pracs = Real(0.);
      qracs = r2ig * r2is * fmin_(d2t * pracs, qs_);
      psacr = r2is * (r8rf * y1 * (y3 / ipow<5>(zr) + y4 / ipow<3>(zr) + y5 / zr) * ftns);
      if (qs_ <= cmin) psacr = Real(0.);
      if (qr_ <= cmin) psacr = Real(0.);
      qsacr = psacr;
      if (tair >= t0) {
        pracs = Real(0.0);
        psacr = Real(0.0);
      } else {
        qsacr = Real(0.0);
        qracs = Real(0.0);
      }

      pgaut = Real(0.0);
      pgfr = Real(0.0);
      phfr = Real(0.0);
      if (tair < t0) {
        y1 = exp(Real(P.rn18a) * (t0 - tair));
        if (qr_ >= Real(0.)) {
          Real temp = Real(1.) / zr;
          temp = temp * temp * temp * temp * temp * temp * temp;
          phfr = r2ih * fmax_(Real(0.0), r18r * (y1 - Real(1.)) * temp);
        } else {
          Real temp = Real(1.) / zr;
          temp = temp * temp * temp * temp * temp * temp * temp;
          pgfr = r2ig * fmax_(Real(0.0), r18r * (y1 - Real(1.)) * temp);
          if (qr_ <= cmin) pgfr = Real(0.);
        }
      }

      y1 = qr_ / d2t;
      y2 = -qh_ / d2t;
      piacr = fmin_(y1, piacr);
      dgacr = fmin_(y1, dgacr);
      dhacr = fmin_(y1, dhacr);
      psacr = fmin_(y1, psacr);
      pgfr = fmin_(y1, pgfr);
      phfr = fmin_(y1, phfr);
      Real del = Real(0.);
      if (whacr < Real(0.)) del = Real(1.);
      if (del == Real(1)) whacr = fmax_(whacr, -dhacw);
      dhacr = fmin_((Real(1.) - del) * whacr, dhacr);
      if (del == Real(1)) dhacw = dhacw + del * whacr;
      y1 = (piacr + dgacr + dhacr + psacr + pgfr + phfr) * d2t;
      qr_ = qr_ + pr + qracs - del * whacr * d2t + qracg;
      qr_ = qr_ - y1;
      if (qr_ < Real(0.0)) {
        y2 = Real(1.);
        if (y1 != Real(0.0)) y2 = qr_ / y1 + Real(1.);
        piacr = piacr * y2;
        dgacr = dgacr * y2;
        dhacr = dhacr * y2;
        pgfr = pgfr * y2;
        phfr = phfr * y2;
        psacr = psacr * y2;
        qr_ = Real(0.0);
      }
      dlt2 = Real(1.);
      if (qr_ > Real(1.e-4)) dlt2 = Real(0.);
      if (tair >= t0) dlt2 = Real(0.);
      y1 = qs_ / d2t;
      pgacs = fmin_(y1, pgacs);
      dgacs = fmin_(y1, dgacs);
      wgacs = fmin_(y1, wgacs);
      whacs = fmin_(y1, whacs);
      pracs = fmin_(y1, pracs);
      pwacs = fmin_(y1, pwacs);

      const Real prn = d2t * (dlt3 * piacr + dlt2 * dgacr + pgfr + dlt2 * psacr);
      pracs = (Real(1.) - dlt2) * pracs;
      pwacs = (Real(1.) - dlt4) * pwacs;
      pracg = (Real(1.) - dlt2) * pracg;
      Real psn = d2t * (pgacs + dgacs + wgacs + pracs + pwacs + whacs);

      qs_ = qs_ + ps - qracs - psn;
      if (qs_ < Real(0.0)) {
        y2 = Real(1.);
        if (psn != Real(0.)) y2 = qs_ / psn + Real(1.);
        pgacs = pgacs * y2;
        dgacs = dgacs * y2;
        wgacs = wgacs * y2;
        whacs = whacs * y2;
        pracs = pracs * y2;
        pwacs = pwacs * y2;
        qs_ = Real(0.0);
      }
      psn = d2t * (pgacs + dgacs + wgacs + pracs + pwacs);
      qg_ = qg_ + pg + prn + psn - qracg;
      qg_ = qg_ - d2t * (pracs + whacg + pracg + pg2h);
      if (qg_ < Real(0.0)) {
        y2 = Real(1.);
        if (whacg + pracg + pg2h != Real(0.)) y2 = qg_ / (d2t * (whacg + pracg + pg2h)) + Real(1.);
        whacg = whacg * y2;
        pracg = pracg * y2;
        pg2h = pg2h * y2;
        qg_ = Real(0.0);
      }

      qh_ = qh_ + d2t * (phfr + (Real(1.) - dlt3) * piacr + (Real(1.) - dlt3) * praci + (Real(1.) - dlt2) * psacr +
                         pracs + (Real(1.) - dlt2) * dgacr + pracg + dhacw + dhacr - primh + whaci + whacs + whacg +
                         pg2h);

      y1 = d2t * (psacw + psfw + dgacw + piacr + dgacr + psacr + pgfr + phfr + pihms + pihmg + dhacw + dhacr +
                  pihmh) -
           qracs;
      pt = pt + afcp * y1;
      tair = (pt + tb0) * pi0;

      psmlt = Real(0.0);
      pgmlt = Real(0.0);
      phmlt = Real(0.0);
      above(tairc);
      ftns0 = sg(1);
      ftng0 = sg(2);
      fros0 = sg(3);
      ftnh0 = sg(4);
      if (tair >= t0) {
        tairc = tair - t0;
        ftns = Real(1.);
        ftng = Real(1.);
        ftnh = Real(1.);
        ftns = ftns0;
        ftng = ftng0;
        ftnh = ftnh0;
        dd = r11t * tairc * (r101r / (zs * zs) + r102rf / pow(zs, bsh5)) * ftns;
        psmlt = r2is * fmin_(qs_, fmax_(Real(0.0), dd));
        if (r00 * qg_ > qrog2) {
          y2 = (r191r / (zg * zg) + r192rf2 / pow(zg, bgh5_2)) * ftng;
        } else {
          y2 = (r191r / (zg * zg) + r192rf / pow(zg, bgh5)) * ftng;
        }
        dd1 = tairc * (r19t * y2 + r19at * (qgacw + qgacr));
        pgmlt = r2ig * fmin_(qg_, fmax_(Real(0.0), dd1));
        y1 = tca * tairc - alvr * dwv * (rp0 - (qv_ + qb0));
        y3 = Real(.78) / (zh * zh) + h19aq * scv / pow(zh, bhh5);
        dda0 = h19rt * y1 * y3 * ftnh + r19at * tairc * (qhacw + qhacr);
        phmlt = r2ih * fmax_(Real(0.0), fmin_(dda0, qh_));
        pt = pt - afcp * (psmlt + pgmlt + phmlt);
        tair = (pt + tb0) * pi0;
        qr_ = qr_ + psmlt + pgmlt + phmlt;
        qs_ = qs_ - psmlt;
        qg_ = qg_ - pgmlt;
        qh_ = qh_ - phmlt;
      }

      if (qc_ <= cmin1) qc_ = Real(0.0);
      if (qi_ <= cmin1) qi_ = Real(0.0);
      // (sgmap 1 and 2 here: overwritten before they are read)
      ftns = Real(1.);
      ftng = Real(1.);
      ftns0 = Real(1.);
      ftng0 = Real(1.);
      above(tairc);

      pihom = tair <= t00 ? qc_ : Real(0.0);
      pimlt = tair >= t0 ? qi_ : Real(0.0);
      pidw = Real(0.0);
      if (tair < t0 && tair > t00) {
        tairc = tair - t0;
        y1 = fmax_(fmin_(tairc, Real(-1.)), Real(-31.));
        int it = int(abs(y1));
        y2 = Real(P.aa1[it - 1]);
        y3 = Real(P.aa2[it - 1]);
        if (tairc <= Real(-5.)) {
          rtair = Real(1.) / (tair - c76);
          y5 = exp(c218 - c580 * rtair);
          qsi = rp0 * y5;
          ssi = (qv_ + qb0) / qsi - Real(1.);
          // (fssi and Meyers' r_nci: overwritten by Cooper's curve)
          const Real c_nci = tairc < Real(-40.0) ? Real(P.cnci40) : Real(5.0e-6) * exp(Real(0.304) * abs(tairc));
          Real r_nci = c_nci;
          r_nci = fmax_(r_nci, r00 * qi_ / ami50);
          dd = pow(r00 * qi_ / r_nci, y3);
          esi = qsi / rp0 * c610;
          y4 = Real(1.) / tair;
          const Real term1 = y4 * (rn20a * y4 - rn20b);
          const Real term2 = rn10c * tair / esi;
          const Real fdwv = (term1 + term2) / (term1 + term2 * dwv0 / dwv);
          pidw = fmin_(rr0 * d2t * y2 * r_nci * dd * fdwv, qc_);
        }
        pimm = Real(0.0);
        pcfr = Real(0.0);
        if (qc_ > Real(0.0)) {
          y4 = Real(1.) / (tair - c358);
          qsw = rp0 * exp(c172 - c409 * y4);
          const Real xncld = qc_ / Real(4.e-9);
          const Real esat = Real(0.6112) * exp(Real(17.67) * tairc / (tairc + Real(243.5))) * Real(10.);
          const Real rv = Real(0.622) * esat / (p0k / Real(1000.) - esat);
          const Real rlapse_m =
              Real(980.616) * (Real(1.) + Real(2.5e6) * rv / Real(287.) / tair) /
              (Real(1004.67) + Real(2.5e6 * 2.5e6) * rv * Real(0.622) / (Real(287.) * tair * tair));
          Real delT = rlapse_m * ww1;
          delT = ::cppwrf::sel_gt(Real(0.), delT);  // if (delT < 0.) delT = 0. (-0 stays)
          const Real Bhi = Real(1.01e-2);
          pimm = xncld * Bhi * Real(4.e-9) * exp(-tairc) * delT * d2t * Real(4.e-9);
          const Real xccld = xncld * r00;
          const Real Xknud = Real(7.37) * tair / (Real(288.) * Ra * p0k);
          const Real alpha = Real(1.257) + Real(0.400) * exp(Real(-1.10) / Xknud);
          const Real cunnF = Real(1.) + alpha * Xknud;
          Real dvair;
          if (tairc >= Real(0.)) {
            dvair = (Real(1.718) + Real(0.0049) * tairc) * Real(1.e-4);
          } else {
            dvair = (Real(1.718) + Real(0.0049) * tairc - Real(1.2e-5) * (tairc * tairc)) * Real(1.e-4);
          }
          const Real DIFFar = Real(1.3804e-16) * tair / Real(6.) / cpi / dvair / Ra * cunnF;
          if (qv_ + qb0 - qsw < Real(0.)) pcfr = Real(4.e-9) * Real(4.) * cpi * Rc * DIFFar * xccld * Cna * rr0 * d2t;
        } else {
          tairc = tair - t0;
          y1 = fmax_(fmin_(tairc, Real(-1.)), Real(-31.));
          it = int(abs(y1));
          y2 = Real(P.aa1[it - 1]);
          y3 = Real(P.aa2[it - 1]);
          y4 = exp(abs(Real(.5) * tairc));
          dd = pow(r00 * qi_ / (r25a * y4), y3);
          pidw = fmin_(r25rt * y2 * y4 * dd, qc_);
        }
      }

      // ---- loop 7: the freezing / melting of cloud water and ice; PINT, PIDEP; the saturation adjustment; PSDEP,
      // PGDEP, PHDEP and their sublimation; ERN; PMLTG, PMLTS; the level's results, the latent heating, dBZ
      y1 = pihom + pidw + pimm + pcfr - pimlt;
      const bool over = y1 > qc_;
      y1 = ::cppwrf::sel_if(over, qc_, y1);  // y1 = qc_ in the branch (a selection the device does not fold)
      if (over) {
        y2 = Real(1.);
        y3 = pihom + pidw + pimm + pcfr;
        if (y3 != Real(0.)) y2 = (qc_ + pimlt) / y3;
        pihom = pihom * y2;
        pidw = pidw * y2;
        pimm = pimm * y2;
        pcfr = pcfr * y2;
      }
      pt = pt + afcp * y1;
      tair = (pt + tb0) * pi0;
      qc_ = qc_ - y1;
      qi_ = qi_ + y1;

      tair = (pt + tb0) * pi0;
      if (tair < t0) {
        if (qi_ <= cmin) qi_ = Real(0.);
        tairc = tair - t0;
        rtair = Real(1.) / (tair - c76);
        y2 = exp(c218 - c580 * rtair);
        qsi = rp0 * y2;
        esi = c610 * y2;
        ssi = (qv_ + qb0) / qsi - Real(1.);
        y1 = Real(1.) / tair;
        y3 = sqrt(qi_);
        const Real term1 = y1 * (rn20a * y1 - rn20b);
        const Real term2 = rn10c * tair / esi;
        dd = term1 + term2;
        const Real fdwv = dd / (term1 + term2 * dwv0 / dwv);
        dm = fmax_(Real(0.0), qv_ + qb0 - qsi);
        rsub1 = cs580 * qsi * rtair * rtair;
        dep = dm / (Real(1.) + rsub1);
        if (tairc <= Real(-5.)) {
          // (qsw and Meyers' r_nci: overwritten before they are read)
          Real fssi = rssi;
          const Real wssi = ww1 / Real(100.) - Real(2.0);
          if (wssi > Real(0.)) fssi = rssi + fmin_(xssi, wssi * Real(0.01));
          fssi = fmin_(ssi, fssi);
          const Real c_nci = tairc < Real(-40.0) ? Real(P.cnci40) : Real(5.0e-6) * exp(Real(0.304) * abs(tairc));
          Real r_nci = c_nci;
          r_nci = fmax_(r_nci, r00 * qi_ / ami50);
          pidep = fmax_(r32rt * Real(1.e4) * fssi * sqrt(r_nci) * y3 / dd * fdwv, -qi_);
          if (qi_ <= cmin) pidep = Real(0.);
          dd = fmax_(Real(0.), Real(1.e-9) * r_nci / r00 - qci_in * Real(1.e-9) / ami50);
          pint = fmax_(Real(0.), fmin_(dd, dm));
          pint = fmin_(pint + pidep, dep);
          pt = pt + ascp * pint;
          tair = (pt + tb0) * pi0;
          qv_ = qv_ - pint;
          qi_ = qi_ + pint;
        }
      }

      // Tao et al. (1989) saturation, new_ice_sat 9 (sequential, non-iterative)
      dep = Real(0.0);
      cnd = Real(0.0);
      tair = (pt + tb0) * pi0;
      if (tair >= t00) {
        y1 = Real(1.) / (tair - c358);
        qsw = rp0 * exp(c172 - c409 * y1);
        dd = cp409 * y1 * y1;
        dm = qv_ + qb0 - qsw;
        cnd = dm / (Real(1.) + avcp * dd * qsw);
        cnd = fmax_(-qc_, cnd);
        if (ww1 >= thresh_evap) cnd = fmax_(Real(0.), cnd);
        pt = pt + avcp * cnd;
        tair = (pt + tb0) * pi0;
        qv_ = qv_ - cnd;
        qc_ = qc_ + cnd;
      }
      if (tair <= Real(273.16)) {
        y1 = Real(1.) / (tair - c358);
        qsw = rp0 * exp(c172 - c409 * y1);
        y2 = Real(1.) / (tair - c76);
        qsi = rp0 * exp(c218 - c580 * y2);
        Real fssi = rssi;
        const Real wssi = ww1 / Real(100.) - Real(2.0);
        if (wssi > Real(0.)) fssi = rssi + fmin_(xssi, wssi * Real(0.01));
        y3 = Real(1.) + fmin_((qsw - qsi) / qsi, fssi);
        y4 = qsi * y3;
        if (tair <= Real(268.16) && (qv_ + qb0 > y4)) {
          dd1 = cp580 * y2 * y2;
          dep = (qv_ + qb0 - y4) / (Real(1.) + ascp * dd1 * y4);
        } else if (qv_ + qb0 < xsubi * qsi && qi_ > cmin) {
          dd1 = cp580 * y2 * y2;
          dep = (qv_ + qb0 - xsubi * qsi) / (Real(1.) + ascp * dd1 * xsubi * qsi);
          dep = fmax_(-qi_, dep);
        }
        if (ww1 >= Real(0.)) dep = fmax_(Real(0.), dep);
        pt = pt + ascp * dep;
        tair = (pt + tb0) * pi0;
        qv_ = qv_ - dep;
        qi_ = qi_ + dep;
      }

      psdep = Real(0.0);
      pgdep = Real(0.0);
      phdep = Real(0.0);
      pssub = Real(0.0);
      pgsub = Real(0.0);
      phsub = Real(0.0);
      pvapg = Real(0.0);
      pvaph = Real(0.0);
      if (qc_ + qi_ > Real(1.e-5)) {
        dlt1 = Real(1.);
      } else {
        dlt1 = Real(0.);
      }
      if (tair < t0) {
        rtair = Real(1.) / (tair - c76);
        y2 = exp(c218 - c580 * rtair);
        qsi = rp0 * y2;
        esi = c610 * y2;
        ftns = Real(1.);
        ftng = Real(1.);
        ftnh = Real(1.);
        ssi = (qv_ + qb0) / qsi - Real(1.);
        if (ssi > Real(0.)) dlt1 = Real(1.);
        if (ssi <= Real(0.)) dlt1 = Real(0.);
        dm = qv_ + qb0 - qsi;
        rsub1 = cs580 * qsi * rtair * rtair;
        dd1 = dm / (Real(1.) + rsub1);
        y3 = Real(1.) / tair;
        const Real term1 = y3 * (rn20a * y3 - rn20b);
        const Real term2 = rn10c * tair / esi;
        dd = term1 + term2;
        const Real fdwv = dd / (term1 + term2 * dwv0 / dwv);
        tairc = tair - t0;
        ftns = Real(1.);
        ftng = Real(1.);
        ftnh = Real(1.);
        ftns0 = Real(1.);
        ftng0 = Real(1.);
        above(tairc);
        ftns0 = sg(1);
        ftng0 = sg(2);
        fros0 = sg(3);
        ftnh0 = sg(4);
        ftns = ftns0;
        ftng = ftng0;
        ftnh = ftnh0;

        y4 = r10t * ssi * (r101r / (zs * zs) + r102rf / pow(zs, bsh5)) / dd * ftns * fdwv;
        psdep = r2is * fmax_(-qs_, y4);
        if (qs_ <= cmin) psdep = Real(0.);
        dd = y3 * (rn20a * y3 - rn20b) + rn10c * tair / esi;
        y2 = r191r / (zg * zg) + r192rf / pow(zg, bgh5);
        if (r00 * qg_ > qrog2) y2 = (r191r / (zg * zg) + r192rf2 / pow(zg, bgh5_2));
        pgdep = r2ig * fmax_(-qg_, r20t * ssi * y2 / dd * ftng * fdwv);
        if (qg_ <= cmin) pgdep = Real(0.);
        y1 = h10ar / (tca * (tair * tair)) + Real(1.) / (dwv * qsi);
        y2 = Real(.78) / (zh * zh) + h20bq * scv / pow(zh, bhh5);
        phdep = r2ih * fmax_(-qh_, h20t * ftnh * ssi * y2 / y1);
        if (qh_ <= cmin) phdep = Real(0.);
        pssub = fmin_(Real(0.), psdep);
        psdep = fmax_(Real(0.), psdep);
        pgsub = fmin_(Real(0.), pgdep);
        pgdep = fmax_(Real(0.), pgdep);
        phsub = fmin_(Real(0.), phdep);
        phdep = fmax_(Real(0.), phdep);

        y5 = fmin_(Real(0.), dd1);
        dd1 = fmax_(Real(0.), dd1);
        if (dlt1 == Real(1.)) {
          y1 = psdep + pgdep + phdep;
          if (y1 >= dd1) {
            psdep = psdep / y1 * dd1;
            pgdep = pgdep / y1 * dd1;
            phdep = phdep / y1 * dd1;
          }
        }
        if (qc_ <= Real(1.e-5)) {
          const Real vap_frac = Real(2.0) * fmin_((tairc / (t00 - t0)) * (tairc / (t00 - t0)), Real(1.0));
          pvapg = vap_frac * pgdep;
          pvaph = vap_frac * phdep;
        }
        if (pgdep > Real(0.)) pvapg = fmin_(pvapg, qg_ + pgdep);
        if (phdep > Real(0.)) pvaph = fmin_(pvaph, qh_ + phdep);
        if (dlt1 == Real(0.)) {
          y1 = fmax_(pssub + pgsub + phsub, y5);
          if (y5 > (pssub + pgsub + phsub)) {
            y3 = (pssub + pgsub + phsub);
            if (y3 != Real(0.0)) {
              pssub = pssub / y3 * y5;
              pgsub = pgsub / y3 * y5;
              phsub = phsub / y3 * y5;
            }
          }
        }
        pssub = -pssub;
        pgsub = -pgsub;
        phsub = -phsub;
        y1 = psdep + pgdep + phdep - pssub - pgsub - phsub;
        pt = pt + ascp * y1;
        tair = (pt + tb0) * pi0;
        qv_ = qv_ - y1;
        qs_ = qs_ + psdep - pssub + pvapg + pvaph;
        qg_ = qg_ + pgdep - pgsub - pvapg;
        qh_ = qh_ + phdep - phsub - pvaph;
      }

      // ERN: evaporation of rain
      ern = Real(0.0);
      if (qr_ > Real(0.0)) {
        tair = (pt + tb0) * pi0;
        rtair = Real(1.) / (tair - c358);
        y2 = exp(c172 - c409 * rtair);
        esw = c610 * y2;
        qsw = rp0 * y2;
        ssw = (qv_ + qb0) / qsw - Real(1.);
        dm = qv_ + qb0 - qsw;
        rsub1 = cv409 * qsw * rtair * rtair;
        dd1 = fmax_(Real(0.0), -dm / (Real(1.) + rsub1));
        y3 = Real(1.) / tair;
        const Real term1 = y3 * (rn30a * y3 - rn10b);
        const Real term2 = rn10c * tair / esw;
        dd = term1 + term2;
        const Real fdwv = dd / (term1 + term2 * dwv0 / dwv);
        Real ftnw = Real(1.);
        if (qr_ > cmin && tair > t0) {
          Real bin_factor = Real(0.11) * pow(Real(1000.) * qr_, Real(-1.27)) + Real(0.98);
          bin_factor = fmin_(bin_factor, Real(1.30));
          ftnw = Real(1.) / pow(bin_factor, Real(3.35));
          const Real ftnwmin = r00 * qr_ / Real(P.draimax);
          if (qr_ <= Real(0.001)) ftnw = fmax_(ftnw, ftnwmin / tnw);
          y4 = r00 * qr_;
          y1 = sqrt(y4);
          y2 = sqrt(y1);
          zr = zrc / y2 * pow(ftnw, Real(0.25));
        }
        y1 = -r23t * ssw * (r231r / (zr * zr) + r232rf / ipow<3>(zr)) / dd * ftnw * fdwv;
        ern = fmin_(fmin_(dd1, qr_), fmax_(Real(0.0), y1));
        pt = pt - avcp * ern;
        tair = (pt + tb0) * pi0;
        tairc = tair - t0;
        qv_ = qv_ + ern;
        qr_ = qr_ - ern;
      }

      // PMLTG, PMLTS: evaporation of melting graupel and snow
      pmlts = Real(0.0);
      pmltg = Real(0.0);
      tair = (pt + tb0) * pi0;
      tairc = tair - t0;
      ftns0 = Real(1.);
      ftng0 = Real(1.);
      above(tairc);
      ftns0 = sg(1);
      ftng0 = sg(2);
      fros0 = sg(3);
      if (tair >= t0) {
        ftns = Real(1.);
        ftng = Real(1.);
        ftns = ftns0;
        ftng = ftng0;
        rtair = Real(1.) / (t0 - c358);
        y2 = exp(c172 - c409 * rtair);
        esw = c610 * y2;
        qsw = rp0 * y2;
        ssw = Real(1.) - (qv_ + qb0) / qsw;
        dm = qsw - qv_ - qb0;
        rsub1 = cv409 * qsw * rtair * rtair;
        dd1 = fmax_(Real(0.0), dm / (Real(1.) + rsub1));
        y3 = Real(1.) / tair;
        const Real term1 = y3 * (rn30a * y3 - rn10b);
        const Real term2 = rn10c * tair / esw;
        dd = term1 + term2;
        const Real fdwv = dd / (term1 + term2 * dwv0 / dwv);
        y1 = ftng * r30t * ssw * (r191r / (zg * zg) + r192rf / pow(zg, bgh5)) / dd * fdwv;
        if (r00 * qg_ > qrog2) y1 = ftng * r30t * ssw * (r191r / (zg * zg) + r192rf2 / pow(zg, bgh5_2)) / dd * fdwv;
        pmltg = r2ig * fmin_(qg_, fmax_(Real(0.0), y1));
        y1 = ftns * r33t * ssw * (r331r / (zs * zs) + r332rf / pow(zs, bsh5)) / dd * fdwv;
        pmlts = r2is * fmin_(qs_, fmax_(Real(0.0), y1));
        y1 = fmin_(pmltg + pmlts, dd1);
        pmltg = y1 - pmlts;
        pt = pt - ascp * y1;
        tair = (pt + tb0) * pi0;
        qv_ = qv_ + y1;
        qs_ = qs_ - pmlts;
        qg_ = qg_ - pmltg;
      }

      if (qc_ <= cmin) qc_ = Real(0.);
      if (qr_ <= cmin) qr_ = Real(0.);
      if (qi_ <= cmin) qi_ = Real(0.);
      if (qs_ <= cmin) qs_ = Real(0.);
      if (qg_ <= cmin) qg_ = Real(0.);
      if (qh_ <= cmin) qh_ = Real(0.);

      // the latent heating budget
      dd = fmax_(Real(0.), -cnd);
      cnd = fmax_(Real(0.), cnd);
      dd1 = fmax_(Real(0.), -dep);
      dep = fmax_(Real(0.), dep);
      del = Real(0.);
      if (whacr < Real(0.)) del = Real(1.);
      const Real sccc = cnd;
      const Real seee = dd + ern;
      const Real sddd = dep + fmax_(Real(0.0), pint) + psdep + pgdep + phdep;
      const Real ssss = dd1 - fmin_(Real(0.0), pint) + pssub + pgsub + phsub + pmlts + pmltg;
      const Real smmm = psmlt + pgmlt + pimlt + qracs + phmlt + qracg - del * whacr;
      const Real sfff = psacw * d2t + piacr * d2t + psfw * d2t + pgfr * d2t + dgacw * d2t + dgacr * d2t +
                        psacr * d2t + pihom + pidw + pimm + pcfr + pihms * d2t + pihmg * d2t + phfr * d2t +
                        dhacw * d2t + dhacr * d2t + pihmh * d2t;
      const Real avc = Real(P.avc), asc = Real(P.asc), afc = Real(P.afc);
      const Real physc = avc * sccc / d2t;
      const Real physe = avc * seee / d2t;
      const Real physd = asc * sddd / d2t;
      const Real physs = asc * ssss / d2t;
      const Real physf = afc * sfff / d2t;
      const Real physm = afc * smmm / d2t;
      const Real ac_c = acphysc(i, j, k) + avcp * sccc;
      const Real ac_e = acphyse(i, j, k) + avcp * seee;
      const Real ac_d = acphysd(i, j, k) + ascp * sddd;
      const Real ac_s = acphyss(i, j, k) + ascp * ssss;
      const Real ac_f = acphysf(i, j, k) + afcp * sfff;
      const Real ac_m = acphysm(i, j, k) + afcp * smmm;
      acphysc(i, j, k) = ac_c;
      acphyse(i, j, k) = ac_e;
      acphysd(i, j, k) = ac_d;
      acphyss(i, j, k) = ac_s;
      acphysf(i, j, k) = ac_f;
      acphysm(i, j, k) = ac_m;
      // microphysics_driver's sums (in its order c, e, d, s, m, f)
      phys_tot(i, j, k) = physc + physe + physd + physs + physm + physf;
      acphys_tot(i, j, k) = ac_c + ac_e + ac_d + ac_s + ac_m + ac_f;

      // the radar reflectivity (refl_10cm = max(-35, dbz) at the history steps with do_radar_ref = 1)
      if (radar) {
        ftns0 = sg(1);
        ftng0 = sg(2);
        fros0 = sg(3);
        ftnh0 = sg(4);
        const Real a_1 = Real(1.e6) * r00 * qr_;
        const Real a_2 = Real(1.e6) * r00 * qs_;
        const Real a_3 = Real(1.e6) * r00 * qg_;
        const Real a_4 = Real(1.e6) * r00 * qh_;
        Real ftnw = Real(1.);
        if (qr_ > cmin && qc_ < cmin) {
          Real bin_factor = Real(0.11) * pow(Real(1000.) * qr_, Real(-1.27)) + Real(0.98);
          bin_factor = fmin_(bin_factor, Real(1.30));
          ftnw = Real(1.) / pow(bin_factor, Real(3.50));
          const Real ftnwmin = r00 * qr_ / Real(P.draimax);
          if (qr_ <= Real(0.001)) ftnw = fmax_(ftnw, ftnwmin / tnw);
        }
        const Real a_11 = Real(P.ucor) * pow(fmax_(Real(0.), a_1), Real(1.75)) / pow(ftnw, Real(0.75));
        ftns = pow(ftns0, Real(0.75));
        ftng = pow(ftng0, Real(0.75));
        ftnh = pow(ftnh0, Real(0.75));
        fros = pow(fros0, Real(.25));
        const Real a_22 = Real(P.ucos) * pow(fmax_(Real(0.), a_2), Real(1.75)) / ftns * fros;
        Real a_33 = Real(P.ucog) * pow(fmax_(Real(0.), a_3), Real(1.75)) / ftng;
        if (a_3 >= qrog2) a_33 = Real(P.ucog2) * pow(fmax_(Real(0.), a_3), Real(1.75)) / ftng;
        const Real a_44 = Real(P.ucoh) * pow(fmax_(Real(0.), a_4), Real(1.75)) / ftnh;
        Real dbz;
        if (tair < Real(273.16)) {
          const Real zdry = fmax_(Real(1.e-9), a_11 + a_22 + a_33 + a_44);
          dbz = Real(10.) * log10(zdry);
        } else {
          const Real zwet0 = a_11 + Real(P.uwet) * pow(a_22 + a_33 + a_44, Real(.95));
          const Real zwet = fmax_(Real(1.e-9), zwet0);
          dbz = Real(10.) * log10(zwet);
        }
        refl_10cm(i, j, k) = fmax_(Real(-35.), dbz);
      }

      // the level's results (WRF: dpt ... qch, copied to th ... qh after the last level; the levels above keep
      // fall_flux's values for sgmap)
      th(i, j, k) = pt;
      qv(i, j, k) = qv_;
      qc(i, j, k) = qc_;
      qr(i, j, k) = qr_;
      qi(i, j, k) = qi_;
      qs(i, j, k) = qs_;
      qg(i, j, k) = qg_;
      qh(i, j, k) = qh_;

      // ---- loop 8: effective radii (micron)
      re_rain(i, j, k) = qr_ < cmin ? Real(0.e0) : eff_rad(zr);
      re_snow(i, j, k) = qs_ < cmin ? Real(0.e0) : eff_rad(zs);
      re_graupel(i, j, k) = qg_ < cmin ? Real(0.e0) : eff_rad(zg);
      re_hail(i, j, k) = qh_ < cmin ? Real(0.e0) : eff_rad(zh);
      if (qc_ < cmin) {
        re_cloud(i, j, k) = Real(0.e0);
      } else {
        const Real L_cloud = qc_ * rhok;
        Real ccn_ref, gamfac1, gamfac3;
        if (xl == Real(1.0)) {
          ccn_ref = Real(1500);
          gamfac1 = Real(P.gamfac1_land);
          gamfac3 = Real(P.gamfac3_land);
        } else if (xl == Real(2.0)) {
          ccn_ref = Real(150);
          gamfac1 = Real(P.gamfac1_water);
          gamfac3 = Real(P.gamfac3_water);
        } else {  // wrf_error_fatal(' xland is not 1. or 2., run stopped')
#if defined(CPPWRF_DEVICE_CODE)
          CPPWRF_TRAP();
#endif
          ccn_ref = gamfac1 = gamfac3 = Real(0.) / Real(0.);
        }
        const Real lambda =
            pow(Real(4.e0 / 3.e0) * cpi * roqr * ccn_ref / L_cloud * gamfac1, Real(1.e0 / 3.e0));
        re_cloud(i, j, k) = Real(1.e0) / lambda * gamfac3 * Real(1.e4);
      }
      if (qi_ < cmin) {
        re_ice(i, j, k) = Real(0.e0);
      } else {
        Real r = Real(125.e0) + (tair - Real(243.16)) * Real(5.e0);
        if (tair > Real(243.16)) r = Real(125.e0);
        if (tair < Real(223.16)) r = Real(25.e0);
        re_ice(i, j, k) = r;
      }
    }
  }
};

// gsfcgce_4ice_nuwrf over the tile `range` (WRF's its .. ite, jts .. jte); itimestep: grid%itimestep
template <typename Real>
void run_gsfcgce(const GodParams& P, Real dt, Real thresh_evap, long itimestep, bool radar, const Range2D& range,
                 int nz, View3<Real> th, View3<Real> qv, View3<Real> qc, View3<Real> qr, View3<Real> qi,
                 View3<Real> qs, View3<Real> qg, View3<Real> qh, View3<const Real> rho, View3<const Real> pii,
                 View3<const Real> p, View3<const Real> z, View3<const Real> dz8w, View3<const Real> w,
                 BView2<const Real> ht, View2<const Real> xland, View2<Real> rainnc, View2<Real> rainncv,
                 View2<Real> snownc, View2<Real> snowncv, View2<Real> graupelnc, View2<Real> graupelncv,
                 View2<Real> hailnc, View2<Real> hailncv, View2<Real> sr, View3<Real> re_cloud, View3<Real> re_rain,
                 View3<Real> re_ice, View3<Real> re_snow, View3<Real> re_graupel, View3<Real> re_hail,
                 View3<Real> acphysc, View3<Real> acphyse, View3<Real> acphysd, View3<Real> acphyss,
                 View3<Real> acphysm, View3<Real> acphysf, View3<Real> acphys_tot, View3<Real> phys_tot,
                 View3<Real> refl_10cm);
// the column work buffer for run_gsfcgce over range (GPU builds; CPU: nothing)
template <typename Real>
void gsfcgce_reserve(const Range2D& range, int nz);

}  // namespace cppwrf::phys::gsfcgce
