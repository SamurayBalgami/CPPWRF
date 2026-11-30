// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Purdue Lin microphysics (WRF mp_physics = 2): phys/module_mp_lin.F of WRF v4.8.0 (lin_et_al, clphy1d, satadj,
// parama1, parama2, ggamma). lin_et_al runs clphy1d on one column at a time, so a thread runs one column with the
// statements in WRF's order. C++ level k = Fortran k - 1. gfortran (-O2 -ftree-vectorize -funroll-loops) vectorises
// none of its loops: every exp / pow is the scalar libm (nm module_mp_lin.o: exp, pow; expf, powf in real*4), and
// ggamma's TEMP**K1 is libgcc's __powidf2 (__powisf2) for K1 = 2..8 (cppwrf::powi). The per-level process rates of
// clphy1d are arrays that WRF zeroes before the level loop and reads only at their own level: here scalars zeroed at
// each level. Scalars of clphy1d that WRF does not reset per level (delta4, the dry / wet graupel switch) keep their
// value from the level before, as in WRF. Not ported: refl10cm_lin (DOUBLE PRECISION, REAL*16 in the -r8 build:
// do_radar_ref = 1 with Lin is an error), the prognostic droplet number (progn = 1, flag_qndrop: Liu's
// autoconversion in DOUBLE PRECISION; an error) and the chemistry outputs QLSINK / PRECR / PRECI / PRECS / PRECG
// (WRF-Chem only).

#include <cmath>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "core/libm.hpp"
#include "phys/phys_constants.hpp"

namespace cppwrf::phys::lin {

constexpr int kMaxLevels = 128;

// Fortran MAX(a, b) / MIN(a, b) as gfortran expands them for REAL (b replaces a only when it is larger / smaller:
// MAX(0., -0.) = 0., MAX(-0., 0.) = -0.)
// (on the CUDA device sel_gt / sel_lt: nvcc and ptxas would fold the conditional into PTX max / min)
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

// ggamma(X): WRF's gamma function (recursion down to (1, 2], then the 8-term polynomial; TEMP**K1 = __powidf2)
template <typename Real>
CPPWRF_HD inline Real ggamma(Real x) {
  constexpr double B[8] = {-.577191652, .988205891, -.897056937, .918206857,
                           -.756704078, .482199394, -.193527818, .035868343};
  Real pf = Real(1.);
  Real temp = x;
  for (int j = 1; j <= 200; ++j) {
    if (temp <= Real(2)) break;
    temp = temp - Real(1.);
    pf = pf * temp;
  }
  // (an argument above 201 is a fatal error in WRF; ggamma is called with the constants 2.625 .. 6.8 only)
  Real g1to2 = Real(1.);
  temp = temp - Real(1.);
  for (int k1 = 1; k1 <= 8; ++k1) g1to2 = g1to2 + Real(B[k1 - 1]) * powi(temp, k1);
  return pf * g1to2;
}

// parama1 / parama2: the crystal growth parameters of the Bergeron process (linear in the table between whole
// degrees; temp in (-31, 0])
template <typename Real>
CPPWRF_HD inline Real parama1(Real temp) {
  constexpr double a1[32] = {0.100e-10, 0.7939e-7, 0.7841e-6, 0.3369e-5, 0.4336e-5, 0.5285e-5, 0.3728e-5, 0.1852e-5,
                             0.2991e-6, 0.4248e-6, 0.7434e-6, 0.1812e-5, 0.4394e-5, 0.9145e-5, 0.1725e-4, 0.3348e-4,
                             0.1725e-4, 0.9175e-5, 0.4412e-5, 0.2252e-5, 0.9115e-6, 0.4876e-6, 0.3473e-6, 0.4758e-6,
                             0.6306e-6, 0.8573e-6, 0.7868e-6, 0.7192e-6, 0.6513e-6, 0.5956e-6, 0.5333e-6, 0.4834e-6};
  const int i1 = int(-temp) + 1;  // Fortran index
  const int i1p1 = i1 + 1;
  const Real ratio = -(temp) - Real(i1 - 1);
  return Real(a1[i1 - 1]) + ratio * (Real(a1[i1p1 - 1]) - Real(a1[i1 - 1]));
}
template <typename Real>
CPPWRF_HD inline Real parama2(Real temp) {
  constexpr double a2[32] = {0.0100, 0.4006, 0.4831, 0.5320, 0.5307, 0.5319, 0.5249, 0.4888, 0.3849, 0.4047, 0.4318,
                             0.4771, 0.5183, 0.5463, 0.5651, 0.5813, 0.5655, 0.5478, 0.5203, 0.4906, 0.4447, 0.4126,
                             0.3960, 0.4149, 0.4320, 0.4506, 0.4483, 0.4460, 0.4433, 0.4413, 0.4382, 0.4361};
  const int i1 = int(-temp) + 1;
  const int i1p1 = i1 + 1;
  const Real ratio = -(temp) - Real(i1 - 1);
  return Real(a2[i1 - 1]) + ratio * (Real(a2[i1p1 - 1]) - Real(a2[i1 - 1]));
}

// clphy1d's constants (its set-up statements, which depend only on the microphysics_driver arguments; computed once
// on the host). The module PARAMETERs are double literals here (default REAL: real*8 in the -r8 build, real*4 in
// FP32). gfortran folds the powers of constants correctly rounded: 0.01**(1-constb), 0.01**(1-constd), di50**constd,
// pi = acos(-1.) (the literals below, FP64 / FP32).
template <typename Real>
struct LinParams {
  static constexpr double RH = 1.0, xnor = 8.0e6, xnos = 3.0e6, xnog = 4.0e6, rhograul = 400., qi0 = 1.0e-3,
                          ql0 = 7.0e-4, qs0 = 6.0E-4, xmi50 = 4.8e-10, xmi40 = 2.46e-10, constb = 0.8, constd = 0.25,
                          o6 = 1. / 6., cdrag = 0.6, avisc = 1.49628e-6, adiffwv = 8.7602e-5, axka = 1.4132e3,
                          di50 = 1.0e-4, xmi = 4.19e-13, cw = 4.187e3, vf1s = 0.78, vf2s = 0.31, xni0 = 1.0e-2,
                          xmnin = 1.05e-18, bni = 0.5, ci = 2.093e3;
  // the microphysics_driver arguments (module_model_constants)
  Real grav{}, cp{}, rair{}, rvapor{}, xls{}, xlv{}, xlf{}, rhowater{}, rhosnow{}, ep2{}, svp1{}, svp2{}, svp3{},
      svpt0{};
  // clphy1d's set-up
  Real pi{}, pio4{}, pio6{}, ocp{}, oxlf{}, xlvocp{}, xlfocp{}, consta{}, constc{}, ocdrag{}, episp0k{}, gambp4{},
      gamdp4{}, gam4pt5{}, oxmi{}, gambp3{}, gamdp3{}, gambp6{}, gam3pt5{}, gam2pt75{}, gambp5o2{}, gamdp5o2{},
      cwoxlf{}, bp3{}, bp5{}, bp6{}, dp3{}, dp5{}, di50d{};
};

template <typename Real>
inline LinParams<Real> lin_params() {
  namespace pc = phys::cst;
  using P = LinParams<Real>;
  LinParams<Real> c;
  c.grav = Real(pc::g);
  c.cp = Real(pc::cp);
  c.rair = Real(pc::r_d);
  c.rvapor = Real(pc::r_v);
  c.xls = Real(pc::xls);
  c.xlv = Real(pc::xlv);
  c.xlf = Real(pc::xlf);
  c.rhowater = Real(pc::rhowater);
  c.rhosnow = Real(pc::rhosnow);
  c.ep2 = Real(pc::ep_2);
  c.svp1 = Real(pc::svp1);
  c.svp2 = Real(pc::svp2);
  c.svp3 = Real(pc::svp3);
  c.svpt0 = Real(pc::svpt0);
  constexpr bool f32 = sizeof(Real) == 4;
  // acos(-1.), 0.01**(1-constb), 0.01**(1-constd), di50**constd: gfortran's correctly rounded folds
  c.pi = f32 ? Real(0x1.921fb6p+1f) : Real(0x1.921fb54442d18p+1);
  const Real p_b = f32 ? Real(0x1.97a96ap-2f) : Real(0x1.97a967f7524b4p-2);
  const Real p_d = f32 ? Real(0x1.030dc4p-5f) : Real(0x1.030dc4ea03a72p-5);
  c.di50d = f32 ? Real(0x1.99999ap-4f) : Real(0x1.999999999999ap-4);
  c.pio4 = c.pi / Real(4.);
  c.pio6 = c.pi / Real(6.);
  c.ocp = Real(1.) / c.cp;
  c.oxlf = Real(1.) / c.xlf;
  c.xlvocp = c.xlv / c.cp;
  c.xlfocp = c.xlf / c.cp;
  c.consta = Real(2115.0) * p_b;
  c.constc = Real(152.93) * p_d;
  c.ocdrag = Real(1.) / Real(P::cdrag);
  c.episp0k = Real(P::RH) * c.ep2 * Real(1000.) * c.svp1;
  const Real constb = Real(P::constb), constd = Real(P::constd);
  c.gambp4 = ggamma(constb + Real(4.));
  c.gamdp4 = ggamma(constd + Real(4.));
  c.gam4pt5 = ggamma(Real(4.5));
  c.oxmi = Real(1.0) / Real(P::xmi);
  c.gambp3 = ggamma(constb + Real(3.));
  c.gamdp3 = ggamma(constd + Real(3.));
  c.gambp6 = ggamma(constb + Real(6));
  c.gam3pt5 = ggamma(Real(3.5));
  c.gam2pt75 = ggamma(Real(2.75));
  c.gambp5o2 = ggamma((constb + Real(5.)) / Real(2.));
  c.gamdp5o2 = ggamma((constd + Real(5.)) / Real(2.));
  c.cwoxlf = Real(P::cw) / c.xlf;
  c.bp3 = constb + Real(3.0);
  c.bp5 = constb + Real(5.0);
  c.bp6 = constb + Real(6.0);
  c.dp3 = constd + Real(3.0);
  c.dp5 = constd + Real(5.0);
  return c;
}

// satadj(k): Newton iteration for the saturation temperature, the liquid / ice fractions kept (module_mp_lin.F:2527)
template <typename Real>
CPPWRF_HD inline void lin_satadj(const LinParams<Real>& c, Real& qvz, Real& qlz, Real& qiz, Real prez, Real theiz,
                                 Real& thz, Real tothz) {
  using std::abs;
  const Real xlvocp = c.xlvocp, xlfocp = c.xlfocp;
  thz = theiz - (xlvocp * qvz - xlfocp * qiz) / tothz;
  const Real tem = tothz * thz;
  const Real tem_noliqice = tem - xlvocp * qlz - (xlvocp + xlfocp) * qiz;
  Real qsat_noliqice;
  if (tem_noliqice > Real(273.15)) {
    const Real es = Real(1000.) * c.svp1 *
                    libm::exp(c.svp2 * (tem_noliqice - c.svpt0) / (tem_noliqice - c.svp3));
    qsat_noliqice = c.ep2 * es / (prez - es);
  } else {
    qsat_noliqice = c.episp0k / prez *
                    libm::exp(Real(21.8745584) * (tem_noliqice - Real(273.15)) / (tem_noliqice - Real(7.66)));
  }
  const Real qpz = qvz + qlz + qiz;
  if (qpz < qsat_noliqice) {
    qvz = qpz;
    qiz = Real(0.0);
    qlz = Real(0.0);
    return;
  }
  const Real qlpqi = qlz + qiz;
  Real ratql, ratqi;
  if (qlpqi >= Real(1.0e-5)) {
    ratql = qlz / qlpqi;
    ratqi = qiz / qlpqi;
  } else {
    const Real t0 = Real(273.15), t1 = Real(248.15);
    Real tmp1 = (t0 - tem) / (t0 - t1);
    tmp1 = fmin_(Real(1.0), tmp1);
    tmp1 = fmax_(Real(0.0), tmp1);
    ratqi = tmp1;
    ratql = Real(1.0) - tmp1;
  }
  Real tsat = tem;
  Real absft = Real(1.0);
  Real qvsbar = Real(0.);
  for (int n = 1; n <= 20; ++n) {
    const Real denom1 = Real(1.0) / (tsat - c.svp3);
    const Real denom2 = Real(1.0) / (tsat - Real(7.66));
    Real es = Real(1000.) * c.svp1 * libm::exp(c.svp2 * denom1 * (tsat - c.svpt0));
    Real qswz = c.ep2 * es / (prez - es);
    Real qsiz;
    if (tem < Real(273.15)) {
      es = Real(1000.) * c.svp1 * libm::exp(Real(21.8745584) * denom2 * (tsat - Real(273.15)));
      qsiz = c.ep2 * es / (prez - es);
      if (tem < Real(233.15)) qswz = qsiz;
    } else {
      qsiz = qswz;
    }
    qvsbar = ratql * qswz + ratqi * qsiz;
    if (absft < Real(0.01)) break;
    const Real dqvsbar = ratql * qswz * c.svp2 * Real(243.5) * denom1 * denom1 +
                         ratqi * qsiz * Real(21.8745584) * Real(265.5) * denom2 * denom2;
    const Real ftsat = tsat + (xlvocp + ratqi * xlfocp) * qvsbar - tothz * theiz -
                       xlfocp * ratqi * (qvz + qlz + qiz);
    const Real dftsat = Real(1.0) + (xlvocp + ratqi * xlfocp) * dqvsbar;
    tsat = tsat - ftsat / dftsat;
    absft = abs(ftsat);
  }
  if (qpz > qvsbar) {
    qvz = qvsbar;
    qiz = ratqi * (qpz - qvz);
    qlz = ratql * (qpz - qvz);
  } else {
    qvz = qpz;
    qiz = Real(0.0);
    qlz = Real(0.0);
  }
}

// lin_et_al for one column (i, j): clphy1d on the column, then the precipitation sums and SR. th is th_phy (dry
// theta), q the vapour; z the mass-level heights and ht the terrain height (zsfc); rho, pii, p, dz8w of
// moist_physics_prep_em. qg is always there (F_QG); qndrop is not (flag_qndrop = .false.: qndropz = 100e6, unused).
template <typename Real, int NL>
struct LinKernel {
  LinParams<Real> c;
  Real dt;
  int nz;
  View3<Real> th, q, qc, qr, qi, qs, qg;
  View3<const Real> rho, pii, p, z, dz8w;
  BView2<const Real> ht;
  View2<Real> rainnc, rainncv, snownc, snowncv, graupelnc, graupelncv, sr;

  CPPWRF_HD void operator()(int i, int j) const {
    using std::abs;
    using std::sqrt;
    using P = LinParams<Real>;
    const int kte = nz;
    Real qvz[NL], qlz[NL], qrz[NL], qiz[NL], qsz[NL], qgz[NL], thz[NL], tothz[NL], rhoz[NL], orho[NL], sqrho[NL],
        prez[NL], zz[NL], dzw[NL];
    Real tem[NL], qswz[NL], qsiz[NL], qvoqswz[NL], qvoqsiz[NL], theiz[NL];
    Real vtrold[NL], vtsold[NL], vtgold[NL], vtiold[NL];
    const Real rhoe_s = Real(1.29);
    const Real gindex = Real(1.0);  // F_QG
    for (int k = 0; k < kte; ++k) {
      qvz[k] = q(i, j, k);
      qlz[k] = qc(i, j, k);
      qrz[k] = qr(i, j, k);
      thz[k] = th(i, j, k);
      rhoz[k] = rho(i, j, k);
      orho[k] = Real(1.) / rhoz[k];
      prez[k] = p(i, j, k);
      sqrho[k] = sqrt(rhoe_s * orho[k]);
      tothz[k] = pii(i, j, k);
      zz[k] = z(i, j, k);
      dzw[k] = dz8w(i, j, k);
    }
    for (int k = 0; k < kte; ++k) {
      qiz[k] = qi(i, j, k);
      qsz[k] = qs(i, j, k);
      qgz[k] = qg(i, j, k);
    }
    Real pptrain = Real(0.), pptsnow = Real(0.), pptgraul = Real(0.), pptice = Real(0.);
    const Real zsfc = ht(i, j);

    // ---- clphy1d
    const Real dtb = dt;
    const Real odtb = Real(1.) / dtb;
    const Real pi = c.pi, pio4 = c.pio4, pio6 = c.pio6;
    const Real xlvocp = c.xlvocp, xlfocp = c.xlfocp, consta = c.consta, constc = c.constc, ocdrag = c.ocdrag;
    const Real rhowater = c.rhowater, rhosnow = c.rhosnow, grav = c.grav, rvapor = c.rvapor, xls = c.xls,
               xlv = c.xlv, xlf = c.xlf, ep2 = c.ep2, svp1 = c.svp1, svp2 = c.svp2, svp3 = c.svp3;
    const Real constb = Real(P::constb), constd = Real(P::constd), o6 = Real(P::o6);
    const Real xnor = Real(P::xnor), xnos = Real(P::xnos), xnog = Real(P::xnog), rhograul = Real(P::rhograul);
    const Real cdrag = Real(P::cdrag), vf1s = Real(P::vf1s), vf2s = Real(P::vf2s);
    const Real qvmin = Real(1.e-20);
    Real delta2 = Real(0.), delta3 = Real(0.), delta4 = Real(0.);

    for (int k = 0; k < kte; ++k) {
      qlz[k] = fmax_(Real(0.0), qlz[k]);
      qiz[k] = fmax_(Real(0.0), qiz[k]);
      qvz[k] = fmax_(qvz[k], qvmin);
      qsz[k] = fmax_(Real(0.0), qsz[k]);
      qrz[k] = fmax_(Real(0.0), qrz[k]);
      qgz[k] = fmax_(Real(0.0), qgz[k]);
      tem[k] = thz[k] * tothz[k];
      const Real temcc = tem[k] - Real(273.15);
      Real es = Real(1000.) * svp1 * libm::exp(svp2 * temcc / (tem[k] - svp3));
      qswz[k] = ep2 * es / (prez[k] - es);
      if (tem[k] < Real(273.15)) {
        es = Real(1000.) * svp1 * libm::exp(Real(21.8745584) * (tem[k] - Real(273.16)) / (tem[k] - Real(7.66)));
        qsiz[k] = ep2 * es / (prez[k] - es);
        if (temcc < Real(-40.0)) qswz[k] = qsiz[k];
      } else {
        qsiz[k] = qswz[k];
      }
      qvoqswz[k] = qvz[k] / qswz[k];
      qvoqsiz[k] = qvz[k] / qsiz[k];
      theiz[k] = thz[k] + (xlvocp * qvz[k] - xlfocp * qiz[k]) / tothz[k];
    }

    // precipitation fluxes from the terminal velocities, in sub-steps (rain, snow, graupel, cloud ice)
    auto fall = [&](Real* qz, Real* vt, int kind, Real& ppt) {
      Real t_del_tv = Real(0.);
      Real del_tv = dtb;
      bool notlast = true;
      while (notlast) {
        int min_q = kte - 1;
        int max_q = -1;
        for (int k = 0; k < kte - 1; ++k) {
          if (qz[k] > Real(1.0e-8)) {
            min_q = min_q < k ? min_q : k;
            max_q = max_q > k ? max_q : k;
            if (kind == 0) {
              Real tmp1 = sqrt(pi * rhowater * xnor / rhoz[k] / qz[k]);
              tmp1 = sqrt(tmp1);
              vt[k] = o6 * consta * c.gambp4 * sqrho[k] / libm::pow(tmp1, constb);
            } else if (kind == 1) {
              Real tmp1 = sqrt(pi * rhosnow * xnos / rhoz[k] / qz[k]);
              tmp1 = sqrt(tmp1);
              vt[k] = o6 * constc * c.gamdp4 * sqrho[k] / libm::pow(tmp1, constd);
            } else if (kind == 2) {
              Real tmp1 = sqrt(pi * rhograul * xnog / rhoz[k] / qz[k]);
              tmp1 = sqrt(tmp1);
              const Real term0 = sqrt(Real(4.) * grav * rhograul * Real(0.33334) / rhoz[k] / cdrag);
              vt[k] = o6 * c.gam4pt5 * term0 * sqrt(Real(1.) / tmp1);
            } else {
              vt[k] = Real(3.29) * libm::pow(rhoz[k] * qz[k], Real(0.16));  // Heymsfield and Donner
            }
            if (k == 0)
              del_tv = fmin_(del_tv, Real(0.9) * (zz[k] - zsfc) / vt[k]);
            else
              del_tv = fmin_(del_tv, Real(0.9) * (zz[k] - zz[k - 1]) / vt[k]);
          } else {
            vt[k] = Real(0.);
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
            const Real fluxout = rhoz[k] * vt[k] * qz[k];
            const Real flux = (fluxin - fluxout) / rhoz[k] / dzw[k];
            qz[k] = qz[k] + del_tv * flux;
            if (kind != 0) qz[k] = fmax_(Real(0.), qz[k]);
            fluxin = fluxout;
          }
          if (min_q == 0)
            ppt = ppt + fluxin * del_tv;
          else
            qz[min_q - 1] = qz[min_q - 1] + del_tv * fluxin / rhoz[min_q - 1] / dzw[min_q - 1];
        } else {
          notlast = false;
        }
      }
    };
    fall(qrz, vtrold, 0, pptrain);
    fall(qsz, vtsold, 1, pptsnow);
    fall(qgz, vtgold, 2, pptgraul);
    fall(qiz, vtiold, 3, pptice);

    // microphysics processes (DO 2000 k)
    for (int k = 0; k < kte; ++k) {
      const Real qvzodt = fmax_(Real(0.0), odtb * qvz[k]);
      const Real qlzodt = fmax_(Real(0.0), odtb * qlz[k]);
      const Real qizodt = fmax_(Real(0.0), odtb * qiz[k]);
      const Real qszodt = fmax_(Real(0.0), odtb * qsz[k]);
      const Real qrzodt = fmax_(Real(0.0), odtb * qrz[k]);
      const Real qgzodt = fmax_(Real(0.0), odtb * qgz[k]);
      Real tmp = qiz[k] + qlz[k] + qsz[k] + qrz[k] + qgz[k] * gindex;
      if (qvz[k] + qlz[k] + qiz[k] < qsiz[k] && tmp == Real(0.0)) continue;  // go to 2000

      Real psnow = 0, psaut = 0, psfw = 0, psfi = 0, praci = 0, piacr = 0, psaci = 0, psacw = 0, psdep = 0,
           pssub = 0, pracs = 0, psacr = 0, psmlt = 0, psmltevp = 0, prain = 0, praut = 0, pracw = 0, prevp = 0,
           pvapor = 0, pclw = 0, pcli = 0, pimlt = 0, pihom = 0, pidw = 0;
      Real pgraupel = 0, pgaut = 0, pgfr = 0, pgacw = 0, pgaci = 0, pgacr = 0, pgacs = 0, pgacip = 0, pgacrp = 0,
           pgacsp = 0, pgwet = 0, pdry = 0, pgsub = 0, pgdep = 0, pgmlt = 0, pgmltevp = 0, qschg = 0, qgchg = 0;
      (void)psnow; (void)prain; (void)pvapor; (void)pclw; (void)pcli; (void)pgraupel; (void)pdry;
      Real tmp1, tmp2, tmp3, tmp4, tmpa, tmpb, tmpc, tmpd;
      Real temcc = tem[k] - Real(273.15);
      const Real oprez = Real(1.) / prez[k];
      const Real rs0 = ep2 * Real(1000.) * svp1 / (prez[k] - Real(1000.) * svp1);

      // terminal velocities and slopes of rain, snow, graupel
      Real vtr, olambdar, vts, olambdas, vtg, olambdag;
      if (qrz[k] > Real(1.0e-8)) {
        tmp1 = sqrt(pi * rhowater * xnor * orho[k] / qrz[k]);
        const Real xlambdar = sqrt(tmp1);
        olambdar = Real(1.0) / xlambdar;
        vtr = o6 * consta * c.gambp4 * sqrho[k] * libm::pow(olambdar, constb);
      } else {
        vtr = Real(0.);
        olambdar = Real(0.);
      }
      if (qsz[k] > Real(1.0e-8)) {
        tmp1 = sqrt(pi * rhosnow * xnos * orho[k] / qsz[k]);
        const Real xlambdas = sqrt(tmp1);
        olambdas = Real(1.0) / xlambdas;
        vts = o6 * constc * c.gamdp4 * sqrho[k] * libm::pow(olambdas, constd);
      } else {
        vts = Real(0.);
        olambdas = Real(0.);
      }
      if (qgz[k] > Real(1.0e-8)) {
        tmp1 = sqrt(pi * rhograul * xnog * orho[k] / qgz[k]);
        const Real xlambdag = sqrt(tmp1);
        olambdag = Real(1.0) / xlambdag;
        const Real term0 = sqrt(Real(4.) * grav * rhograul * Real(0.33334) * orho[k] * ocdrag);
        vtg = o6 * c.gam4pt5 * term0 * sqrt(olambdag);
      } else {
        vtg = Real(0.);
        olambdag = Real(0.);
      }
      // viscosity, diffusivity, thermal conductivity, Schmidt number
      const Real viscmu = Real(P::avisc) * libm::pow(tem[k], Real(1.5)) / (tem[k] + Real(120.0));
      const Real visc = viscmu * orho[k];
      const Real diffwv = Real(P::adiffwv) * libm::pow(tem[k], Real(1.81)) * oprez;
      const Real schmidt = visc / diffwv;
      const Real xka = Real(P::axka) * viscmu;

      if (tem[k] < Real(273.15)) {
        // snow production for T < 0 C
        // (1) ice crystal aggregation to snow (psaut)
        const Real alpha1 = Real(1.0e-3) * libm::exp(Real(0.025) * temcc);
        Real qic;
        if (temcc < Real(-20.0)) {
          tmp1 = Real(-7.6) +
                 Real(4.0) * libm::exp(-Real(0.2443e-3) * libm::pow(abs(temcc) - Real(20), Real(2.455)));
          qic = Real(1.0e-3) * libm::exp(tmp1) * orho[k];
        } else {
          qic = Real(P::qi0);
        }
        tmp1 = odtb * (qiz[k] - qic) * (Real(1.0) - libm::exp(-alpha1 * dtb));
        psaut = fmax_(Real(0.0), tmp1);
        // (2) Bergeron process, cloud water to snow (psfw); (3) cloud ice reduction (psfi)
        if (qlz[k] > Real(1.0e-10)) {
          const Real temc1 = fmax_(Real(-30.99), temcc);
          Real a1 = parama1(temc1);
          const Real a2 = parama2(temc1);
          tmp1 = Real(1.0) - a2;
          a1 = a1 * libm::pow(Real(0.001), tmp1);
          const Real odtberg = (a1 * tmp1) / (libm::pow(Real(P::xmi50), tmp1) - libm::pow(Real(P::xmi40), tmp1));
          const Real vti50 = constc * c.di50d * sqrho[k];
          const Real eiw = Real(1.0);
          const Real save1 = a1 * libm::pow(Real(P::xmi50), a2);
          const Real save2 = Real(0.25) * pi * eiw * rhoz[k] * Real(P::di50) * Real(P::di50) * vti50;
          tmp2 = (save1 + save2 * qlz[k]);
          const Real xni50mx = qlzodt / tmp2;
          Real xni50 = qiz[k] * (Real(1.0) - libm::exp(-dtb * odtberg)) / Real(P::xmi50);
          xni50 = fmin_(xni50mx, xni50);
          tmp3 = odtb * tmp2 / save2 * (Real(1.0) - libm::exp(-save2 * xni50 * dtb));
          psfw = fmin_(tmp3, qlzodt);
          tmp1 = xni50 * Real(P::xmi50) - psfw;
          psfi = fmin_(tmp1, qizodt);
        }
        if (qrz[k] > Real(0.0)) {
          // (4) cloud ice accretion by rain (praci); (5) rain accretion by cloud ice (piacr)
          const Real eri = Real(1.0);
          const Real save1 = pio4 * eri * xnor * consta * sqrho[k];
          tmp1 = save1 * c.gambp3 * libm::pow(olambdar, c.bp3);
          praci = qizodt * (Real(1.0) - libm::exp(-tmp1 * dtb));
          tmp2 = qiz[k] * save1 * rhoz[k] * pio6 * rhowater * c.gambp6 * c.oxmi * libm::pow(olambdar, c.bp6);
          piacr = fmin_(tmp2, qrzodt);
        }
        if (qsz[k] > Real(0.0)) {
          // (6) ice crystal accretion by snow (psaci)
          const Real esi = libm::exp(Real(0.025) * temcc);
          const Real save1 = pio4 * xnos * constc * c.gamdp3 * sqrho[k] * libm::pow(olambdas, c.dp3);
          tmp1 = esi * save1;
          psaci = qizodt * (Real(1.0) - libm::exp(-tmp1 * dtb));
          // (7) cloud water accretion by snow (psacw)
          const Real esw = Real(1.0);
          tmp1 = esw * save1;
          psacw = qlzodt * (Real(1.0) - libm::exp(-tmp1 * dtb));
          // (8) deposition / sublimation of snow (psdep / pssub)
          tmpa = rvapor * xka * tem[k] * tem[k];
          tmpb = xls * xls * rhoz[k] * qsiz[k] * diffwv;
          tmpc = tmpa * qsiz[k] * diffwv;
          const Real abi = Real(2.0) * pi * (qvoqsiz[k] - Real(1.0)) * tmpc / (tmpa + tmpb);
          tmp1 = constc * sqrho[k] * libm::pow(olambdas, c.dp5) / visc;
          tmp2 = abi * xnos *
                 (vf1s * olambdas * olambdas + vf2s * libm::pow(schmidt, Real(0.33334)) * c.gamdp5o2 * sqrt(tmp1));
          tmp3 = odtb * (qvz[k] - qsiz[k]);
          if (tmp3 <= Real(0.0)) {
            tmp2 = fmax_(tmp2, tmp3);
            pssub = fmin_(Real(0.), fmax_(tmp2, -qszodt));
            psdep = Real(0.0);
          } else {
            psdep = c_min_r4first(tmp3, tmp2);
            pssub = Real(0.0);
          }
          if (qrz[k] > Real(0.0)) {
            // (9) accretion of snow by rain (pracs); (10) accretion of rain by snow (psacr)
            const Real esr = Real(1.0);
            tmpa = olambdar * olambdar;
            tmpb = olambdas * olambdas;
            tmpc = olambdar * olambdas;
            tmp1 = pi * pi * esr * xnor * xnos * abs(vtr - vts) * orho[k];
            tmp2 = tmpb * tmpb * olambdar * (Real(5.0) * tmpb + Real(2.0) * tmpc + Real(0.5) * tmpa);
            tmp3 = tmp1 * rhosnow * tmp2;
            pracs = fmin_(tmp3, qszodt);
            tmp3 = tmpa * tmpa * olambdas * (Real(5.0) * tmpa + Real(2.0) * tmpc + Real(0.5) * tmpb);
            tmp4 = tmp1 * rhowater * tmp3;
            psacr = fmin_(tmp4, qrzodt);
          }
        }
      } else if (qsz[k] > Real(0.0)) {
        // snow processes for T > 0 C: (1) cloud water accretion by snow (psacw)
        const Real esw = Real(1.0);
        tmp1 = esw * pio4 * xnos * constc * c.gamdp3 * sqrho[k] * libm::pow(olambdas, c.dp3);
        psacw = qlzodt * (Real(1.0) - libm::exp(-tmp1 * dtb));
        // (2) accretion of rain by snow (psacr)
        const Real esr = Real(1.0);
        tmpa = olambdar * olambdar;
        tmpb = olambdas * olambdas;
        tmpc = olambdar * olambdas;
        tmp1 = pi * pi * esr * xnor * xnos * abs(vtr - vts) * orho[k];
        tmp2 = tmpa * tmpa * olambdas * (Real(5.0) * tmpa + Real(2.0) * tmpc + Real(0.5) * tmpb);
        tmp3 = tmp1 * rhowater * tmp2;
        psacr = fmin_(tmp3, qrzodt);
        // (3) melting of snow (psmlt, negative)
        const Real delrs = rs0 - qvz[k];
        const Real term1 = Real(2.0) * pi * orho[k] * (xlv * diffwv * rhoz[k] * delrs - xka * temcc);
        tmp1 = constc * sqrho[k] * libm::pow(olambdas, c.dp5) / visc;
        tmp2 = xnos *
               (vf1s * olambdas * olambdas + vf2s * libm::pow(schmidt, Real(0.33334)) * c.gamdp5o2 * sqrt(tmp1));
        tmp3 = term1 * c.oxlf * tmp2 - c.cwoxlf * temcc * (psacw + psacr);
        tmp4 = fmin_(Real(0.0), tmp3);
        psmlt = fmax_(tmp4, -qszodt);
        // (4) evaporation of melting snow (psmltevp, negative)
        tmpa = rvapor * xka * tem[k] * tem[k];
        tmpb = xlv * xlv * rhoz[k] * qswz[k] * diffwv;
        tmpc = tmpa * qswz[k] * diffwv;
        tmpd = fmin_(Real(0.0), (qvoqswz[k] - Real(0.90)) * qswz[k] * odtb);
        const Real abr = Real(2.0) * pi * (qvoqswz[k] - Real(0.90)) * tmpc / (tmpa + tmpb);
        tmp1 = constc * sqrho[k] * libm::pow(olambdas, c.dp5) / visc;
        tmp2 = abr * xnos *
               (vf1s * olambdas * olambdas + vf2s * libm::pow(schmidt, Real(0.33334)) * c.gamdp5o2 * sqrt(tmp1));
        tmp3 = fmin_(Real(0.0), tmp2);
        tmp3 = fmax_(tmp3, tmpd);
        psmltevp = fmax_(tmp3, -qszodt);
      }

      // rain production: (1) autoconversion (praut)
      {
        const Real araut = Real(0.001);
        tmp1 = odtb * (qlz[k] - Real(P::ql0)) * (Real(1.0) - libm::exp(-araut * dtb));
        praut = fmax_(Real(0.0), tmp1);
      }
      // (2) accretion of cloud water by rain (pracw)
      {
        const Real erw = Real(1.0);
        tmp1 = pio4 * erw * xnor * consta * sqrho[k] * c.gambp3 * libm::pow(olambdar, c.bp3);
        pracw = qlzodt * (Real(1.0) - libm::exp(-tmp1 * dtb));
      }
      // (3) evaporation of rain (prevp, negative)
      {
        tmpa = rvapor * xka * tem[k] * tem[k];
        tmpb = xlv * xlv * rhoz[k] * qswz[k] * diffwv;
        tmpc = tmpa * qswz[k] * diffwv;
        tmpd = qswz[k] * xlv / (rvapor * (tem[k] * tem[k]));  // d(qsat_liq)/dT
        tmpd = fmin_(Real(0.), Real(0.9) * odtb * (qvz[k] + qlz[k] - qswz[k]) / (Real(1.) + xlvocp * tmpd));
        const Real abr = Real(2.0) * pi * (qvoqswz[k] - Real(1.0)) * tmpc / (tmpa + tmpb);
        const Real vf1r = Real(0.78), vf2r = Real(0.31);
        tmp1 = consta * sqrho[k] * libm::pow(olambdar, c.bp5) / visc;
        tmp2 = abr * xnor *
               (vf1r * olambdar * olambdar + vf2r * libm::pow(schmidt, Real(0.33334)) * c.gambp5o2 * sqrt(tmp1));
        tmp3 = fmin_(Real(0.0), tmp2);
        tmp3 = fmax_(tmp3, tmpd);
        prevp = fmax_(tmp3, -qrzodt);
      }

      if (tem[k] < Real(273.15)) {
        // graupel production for T < 0 C: (1) autoconversion of snow (pgaut)
        const Real alpha2 = Real(1.0e-3) * libm::exp(Real(0.09) * temcc);
        tmp1 = odtb * (qsz[k] - Real(P::qs0)) * (Real(1.0) - libm::exp(-alpha2 * dtb));
        pgaut = fmax_(Real(0.0), tmp1);
        // (2) freezing of rain (pgfr)
        if (qrz[k] > Real(1.e-8)) {
          const Real Bp = Real(100.), Ap = Real(0.66);
          tmp1 = olambdar * olambdar * olambdar;
          tmp2 = Real(20.) * pi * pi * Bp * xnor * rhowater * orho[k] * (libm::exp(-Ap * temcc) - Real(1.0)) * tmp1 *
                 tmp1 * olambdar;
          pgfr = fmin_(tmp2, qrzodt);
        } else {
          pgfr = Real(0);
        }
        if (qgz[k] != Real(0.0)) {
          // dry processes: (3) pgacw, (4) pgaci, (5) pgacs, (6) pgacr
          const Real egw = Real(1.0);
          const Real constg = sqrt(Real(4.) * grav * rhograul * Real(0.33334) * orho[k] * ocdrag);
          tmp1 = pio4 * xnog * c.gam3pt5 * constg * libm::pow(olambdag, Real(3.5));
          tmp2 = qlz[k] * egw * tmp1;
          pgacw = fmin_(tmp2, qlzodt);
          const Real egi = Real(0.1);
          tmp2 = qiz[k] * egi * tmp1;
          pgaci = fmin_(tmp2, qizodt);
          const Real egs = libm::exp(Real(0.09) * temcc);
          tmpa = olambdas * olambdas;
          tmpb = olambdag * olambdag;
          tmpc = olambdas * olambdag;
          tmp1 = pi * pi * xnos * xnog * abs(vts - vtg) * orho[k];
          tmp2 = tmpa * tmpa * olambdag * (Real(5.0) * tmpa + Real(2.0) * tmpc + Real(0.5) * tmpb);
          tmp3 = tmp1 * egs * rhosnow * tmp2;
          pgacs = fmin_(tmp3, qszodt);
          const Real egr = Real(1.);
          tmpa = olambdar * olambdar;
          tmpb = olambdag * olambdag;
          tmpc = olambdar * olambdag;
          tmp1 = pi * pi * xnor * xnog * abs(vtr - vtg) * orho[k];
          tmp2 = tmpa * tmpa * olambdag * (Real(5.0) * tmpa + Real(2.0) * tmpc + Real(0.5) * tmpb);
          tmp3 = tmp1 * egr * rhowater * tmp2;
          pgacr = fmin_(tmp3, qrzodt);
          // (7) total dry process
          pdry = pgacw + pgaci + pgacs + pgacr;
          // wet processes: pgacip, pgacsp, (5) wet growth (pgwet)
          tmp2 = Real(10.) * pgaci;
          pgacip = fmin_(tmp2, qizodt);
          tmp3 = pgacs * Real(1.0) / egs;
          pgacsp = fmin_(tmp3, qszodt);
          if (temcc > Real(-40.)) {
            const Real term0 = constg * libm::pow(olambdag, Real(5.5)) / visc;
            const Real delrs = rs0 - qvz[k];
            const Real tmp0 = Real(1.) / (xlf + Real(P::cw) * temcc);
            tmp1 = Real(2.) * pi * xnog * (rhoz[k] * xlv * diffwv * delrs - xka * temcc) * orho[k] * tmp0;
            const Real constg2 = vf1s * olambdag * olambdag +
                                 vf2s * libm::pow(schmidt, Real(0.33334)) * c.gam2pt75 * sqrt(term0);
            tmp3 = tmp1 * constg2 + (pgacip + pgacsp) * (Real(1) - Real(P::ci) * temcc * tmp0);
            tmp3 = fmax_(Real(0.0), tmp3);
            pgwet = fmin_(tmp3, qlzodt + qszodt + qizodt);
            delta4 = pdry < pgwet ? Real(1.0) : Real(0.0);
          } else {
            delta4 = Real(1.0);
          }
          // (6) pgacrp: rain frozen to graupel (> 0) or cloud water shed as rain (< 0)
          pgacrp = pgwet - pgacw - pgacip - pgacsp;
          // (8) deposition / sublimation of graupel (pgdep / pgsub)
          tmpa = rvapor * xka * tem[k] * tem[k];
          tmpb = xls * xls * rhoz[k] * qsiz[k] * diffwv;
          tmpc = tmpa * qsiz[k] * diffwv;
          const Real abg = Real(2.0) * pi * (qvoqsiz[k] - Real(1.0)) * tmpc / (tmpa + tmpb);
          const Real term0 = constg * libm::pow(olambdag, Real(5.5)) / visc;
          const Real constg2 = vf1s * olambdag * olambdag +
                               vf2s * libm::pow(schmidt, Real(0.33334)) * c.gam2pt75 * sqrt(term0);
          tmp2 = abg * xnog * constg2;
          pgdep = fmax_(Real(0.0), tmp2);
          pgsub = fmin_(Real(0.0), tmp2);
          pgsub = fmax_(pgsub, -qgzodt);
        }
      } else {
        // graupel production for T > 0 C: (1) pgacw, (2) pgacr
        const Real egw = Real(1.0);
        const Real constg = sqrt(Real(4.) * grav * rhograul * Real(0.33334) * orho[k] * ocdrag);
        tmp1 = pio4 * xnog * c.gam3pt5 * constg * libm::pow(olambdag, Real(3.5));
        tmp2 = qlz[k] * egw * tmp1;
        pgacw = fmin_(tmp2, qlzodt);
        const Real egr = Real(1.);
        tmpa = olambdar * olambdar;
        tmpb = olambdag * olambdag;
        tmpc = olambdar * olambdag;
        tmp1 = pi * pi * xnor * xnog * abs(vtr - vtg) * orho[k];
        tmp2 = tmpa * tmpa * olambdag * (Real(5.0) * tmpa + Real(2.0) * tmpc + Real(0.5) * tmpb);
        tmp3 = tmp1 * egr * rhowater * tmp2;
        pgacr = fmin_(tmp3, qrzodt);
        // (3) graupel melting (pgmlt, negative)
        const Real delrs = rs0 - qvz[k];
        const Real term1 = Real(2.0) * pi * orho[k] * (xlv * diffwv * rhoz[k] * delrs - xka * temcc);
        const Real term0 = sqrt(Real(4.) * grav * rhograul * Real(0.33334) * orho[k] * ocdrag) *
                           libm::pow(olambdag, Real(5.5)) / visc;
        const Real constg2 = vf1s * olambdag * olambdag +
                             vf2s * libm::pow(schmidt, Real(0.33334)) * c.gam2pt75 * sqrt(term0);
        tmp2 = xnog * constg2;
        tmp3 = term1 * c.oxlf * tmp2 - c.cwoxlf * temcc * (pgacw + pgacr);
        tmp4 = fmin_(Real(0.0), tmp3);
        pgmlt = fmax_(tmp4, -qgzodt);
        // (4) evaporation of melting graupel (pgmltevp, negative)
        tmpa = rvapor * xka * tem[k] * tem[k];
        tmpb = xlv * xlv * rhoz[k] * qswz[k] * diffwv;
        tmpc = tmpa * qswz[k] * diffwv;
        tmpd = fmin_(Real(0.0), (qvoqswz[k] - Real(0.90)) * qswz[k] * odtb);
        const Real abg = Real(2.0) * pi * (qvoqswz[k] - Real(0.90)) * tmpc / (tmpa + tmpb);
        tmp2 = abg * xnog * constg2;
        tmp3 = fmin_(Real(0.0), tmp2);
        tmp3 = fmax_(tmp3, tmpd);
        pgmltevp = fmax_(tmp3, -qgzodt);
        // (5) accretion of snow by graupel (pgacs)
        const Real egs = Real(1.);
        tmpa = olambdas * olambdas;
        tmpb = olambdag * olambdag;
        tmpc = olambdas * olambdag;
        tmp1 = pi * pi * xnos * xnog * abs(vts - vtg) * orho[k];
        tmp2 = tmpa * tmpa * olambdag * (Real(5.0) * tmpa + Real(2.0) * tmpc + Real(0.5) * tmpb);
        tmp3 = tmp1 * egs * rhosnow * tmp2;
        pgacs = fmin_(tmp3, qszodt);
      }

      // combine the processes, no negative water
      Real factor;
      if (temcc < Real(0.0)) {
        const Real gdelta4 = gindex * delta4;
        const Real g1sdelt4 = gindex * (Real(1.) - delta4);
        // water vapour depletion
        tmp = psdep + pgdep * gindex;
        if (tmp > qvzodt) {
          factor = qvzodt / tmp;
          psdep = psdep * factor;
          pgdep = pgdep * factor * gindex;
        }
        // cloud water depletion
        tmp = praut + psacw + psfw + pracw + gindex * pgacw;
        if (tmp > qlzodt) {
          factor = qlzodt / tmp;
          praut = praut * factor;
          psacw = psacw * factor;
          psfw = psfw * factor;
          pracw = pracw * factor;
          pgacw = pgacw * factor * gindex;
        }
        // cloud ice depletion
        tmp = psaut + psaci + praci + psfi + pgaci * gdelta4 + pgacip * g1sdelt4;
        if (tmp > qizodt) {
          factor = qizodt / tmp;
          psaut = psaut * factor;
          psaci = psaci * factor;
          praci = praci * factor;
          psfi = psfi * factor;
          pgaci = pgaci * factor * gdelta4;
          pgacip = pgacip * factor * g1sdelt4;
        }
        // rain
        Real tmp_r = piacr + psacr - prevp - praut - pracw + pgfr * gindex + pgacr * gdelta4 + pgacrp * g1sdelt4;
        if (tmp_r > qrzodt) {
          factor = qrzodt / tmp_r;
          piacr = piacr * factor;
          psacr = psacr * factor;
          prevp = prevp * factor;
          pgfr = pgfr * factor * gindex;
          pgacr = pgacr * factor * gdelta4;
          pgacrp = pgacrp * factor * g1sdelt4;
        }
        delta2 = (qrz[k] < Real(1.0E-4) && qsz[k] < Real(1.0E-4)) ? Real(1.0) : Real(0.0);
        delta3 = qrz[k] < Real(1.0e-4) ? Real(1.0) : Real(0.0);
        if (gindex == Real(0.)) {
          delta2 = Real(1.0);
          delta3 = Real(1.0);
        }
        // snow
        auto snow_sum = [&]() {
          return -pssub -
                 (psaut + psaci + psacw + psfw + psfi + praci * delta3 + piacr * delta3 + psdep) +
                 pgaut * gindex + pgacs * gdelta4 + pgacsp * g1sdelt4 + pracs * (Real(1.) - delta2) -
                 psacr * delta2;
        };
        Real tmp_s = snow_sum();
        if (tmp_s > qszodt) {
          factor = qszodt / tmp_s;
          pssub = pssub * factor;
          pracs = pracs * factor;
          pgaut = pgaut * factor * gindex;
          pgacs = pgacs * factor * gdelta4;
          pgacsp = pgacsp * factor * g1sdelt4;
        }
        // graupel
        if (delta4 < Real(0.5)) pgwet = pgacrp + pgacw + pgacip + pgacsp;
        auto graupel_sum = [&]() {
          return -pgaut - pgfr - pgacw * delta4 - pgaci * delta4 - pgacr * delta4 - pgacs * delta4 -
                 pgwet * (Real(1.) - delta4) - pgsub - pgdep - psacr * (Real(1) - delta2) -
                 pracs * (Real(1) - delta2) - praci * (Real(1) - delta3) - piacr * (Real(1) - delta3);
        };
        Real tmp_g = graupel_sum();
        if (tmp_g > qgzodt) {
          factor = qgzodt / tmp_g;
          pgsub = pgsub * factor;
        }
        // new water substances, thetae, tem
        pvapor = -pssub - psdep - prevp - pgsub * gindex - pgdep * gindex;
        qvz[k] = fmax_(qvmin, qvz[k] + dtb * pvapor);
        pclw = -praut - pracw - psacw - psfw - pgacw * gindex;
        qlz[k] = fmax_(Real(0.0), qlz[k] + dtb * pclw);
        pcli = -psaut - psfi - psaci - praci - pgaci * gdelta4 - pgacip * g1sdelt4;
        qiz[k] = fmax_(Real(0.0), qiz[k] + dtb * pcli);
        tmp_r = piacr + psacr - prevp - praut - pracw + pgfr * gindex + pgacr * gdelta4 + pgacrp * g1sdelt4;
        prain = -tmp_r;
        qrz[k] = fmax_(Real(0.0), qrz[k] + dtb * prain);
        tmp_s = snow_sum();
        psnow = -tmp_s;
        qsz[k] = fmax_(Real(0.0), qsz[k] + dtb * psnow);
        qschg = psnow;
        tmp_g = graupel_sum();
        pgraupel = -tmp_g;
        pgraupel = pgraupel * gindex;
        qgz[k] = fmax_(Real(0.0), qgz[k] + dtb * pgraupel);
        qgchg = pgraupel;
        qgz[k] = qgz[k] * gindex;
        tmp = c.ocp / tothz[k] * xlf * (qschg + qgchg);
        theiz[k] = theiz[k] + dtb * tmp;
        thz[k] = theiz[k] - (xlvocp * qvz[k] - xlfocp * qiz[k]) / tothz[k];
        tem[k] = thz[k] * tothz[k];
        temcc = tem[k] - Real(273.15);
      } else {
        // cloud water depletion
        tmp = praut + psacw + pracw + pgacw * gindex;
        if (tmp > qlzodt) {
          factor = qlzodt / tmp;
          praut = praut * factor;
          psacw = psacw * factor;
          pracw = pracw * factor;
          pgacw = pgacw * factor * gindex;
        }
        // snow
        Real tmp_s = -(psmlt + psmltevp) + pgacs * gindex;
        if (tmp_s > qszodt) {
          factor = qszodt / tmp_s;
          psmlt = psmlt * factor;
          psmltevp = psmltevp * factor;
          pgacs = pgacs * factor * gindex;
        }
        // graupel
        Real tmp_g = -pgmlt - pgacs - pgmltevp;
        if (tmp_g > qgzodt) {
          factor = qgzodt / tmp_g;
          pgmltevp = pgmltevp * factor;
          pgmlt = pgmlt * factor;
        }
        // rain
        Real tmp_r = -prevp - (praut + pracw + psacw - psmlt) + pgmlt * gindex - pgacw * gindex;
        if (tmp_r > qrzodt) {
          factor = qrzodt / tmp_r;
          prevp = prevp * factor;
        }
        // new water substances and thetae
        pvapor = -psmltevp - prevp - pgmltevp * gindex;
        qvz[k] = fmax_(qvmin, qvz[k] + dtb * pvapor);
        pclw = -praut - pracw - psacw - pgacw * gindex;
        qlz[k] = fmax_(Real(0.0), qlz[k] + dtb * pclw);
        pcli = Real(0.0);
        qiz[k] = fmax_(Real(0.0), qiz[k] + dtb * pcli);
        tmp_r = -prevp - (praut + pracw + psacw - psmlt) + pgmlt * gindex - pgacw * gindex;
        prain = -tmp_r;
        qrz[k] = fmax_(Real(0.0), qrz[k] + dtb * prain);
        tmp_s = -(psmlt + psmltevp) + pgacs * gindex;
        psnow = -tmp_s;
        qsz[k] = fmax_(Real(0.0), qsz[k] + dtb * psnow);
        qschg = psnow;
        tmp_g = -pgmlt - pgacs - pgmltevp;
        pgraupel = -tmp_g * gindex;
        qgz[k] = fmax_(Real(0.0), qgz[k] + dtb * pgraupel);
        qgchg = pgraupel;
        qgz[k] = qgz[k] * gindex;
        tmp = c.ocp / tothz[k] * xlf * (qschg + qgchg);
        theiz[k] = theiz[k] + dtb * tmp;
        thz[k] = theiz[k] - (xlvocp * qvz[k] - xlfocp * qiz[k]) / tothz[k];
        tem[k] = thz[k] * tothz[k];
        temcc = tem[k] - Real(273.15);
      }

      // saturation adjustment: the saturation mixing ratio at the temperature with all cloud water and ice
      // evaporated (a lower bound: ice below 0 C, liquid above)
      Real tmp_tem = tem[k];
      if (qlz[k] + qiz[k] > Real(0.)) tmp_tem = tem[k] - xlvocp * qlz[k] - (xlvocp + xlfocp) * qiz[k];
      const Real tmp_temcc = tmp_tem - Real(273.15);
      Real es;
      if (tmp_temcc < Real(0.))
        es = Real(1000.) * svp1 * libm::exp(Real(21.8745584) * (tmp_tem - Real(273.16)) / (tmp_tem - Real(7.66)));
      else
        es = Real(1000.) * svp1 * libm::exp(svp2 * tmp_temcc / (tmp_tem - svp3));
      const Real qvsbar = ep2 * es / (prez[k] - es);
      const Real rsat = Real(1.0);
      if (qvz[k] + qlz[k] + qiz[k] < rsat * qvsbar) {
        // unsaturated
        qvz[k] = qvz[k] + qlz[k] + qiz[k];
        qlz[k] = Real(0.0);
        qiz[k] = Real(0.0);
        thz[k] = theiz[k] - (xlvocp * qvz[k] - xlfocp * qiz[k]) / tothz[k];
        tem[k] = thz[k] * tothz[k];
        continue;  // go to 1800
      }
      // saturated (the process sums that satadj's changes enter, pclw / pcli / pvapor, are not used again)
      lin_satadj(c, qvz[k], qlz[k], qiz[k], prez[k], theiz[k], thz[k], tothz[k]);
      thz[k] = theiz[k] - (xlvocp * qvz[k] - xlfocp * qiz[k]) / tothz[k];
      tem[k] = thz[k] * tothz[k];
      temcc = tem[k] - Real(273.15);
      // (WRF then recomputes qswz, qsiz and qvsbar at the new temperature; nothing reads them again)

      // melting and freezing of cloud ice and cloud water
      Real qlpqi = qlz[k] + qiz[k];
      if (qlpqi <= Real(0.0)) continue;  // go to 1800
      // (1) homogeneous nucleation below -40 C (pihom)
      if (temcc < Real(-40.0)) pihom = qlz[k] * odtb;
      // (2) melting of ice crystals above 0 C (pimlt)
      if (temcc > Real(0.0)) pimlt = qiz[k] * odtb;
      // (3) cloud ice by the Bergeron process (pidw), -31 C < T < 0 C
      if (temcc < Real(0.0) && temcc > Real(-31.0)) {
        Real a1 = parama1(temcc);
        const Real a2 = parama2(temcc);
        a1 = a1 * libm::pow(Real(0.001), Real(1.0) - a2);
        const Real xnin = Real(P::xni0) * libm::exp(-Real(P::bni) * temcc);
        pidw = xnin * orho[k] * (a1 * libm::pow(Real(P::xmnin), a2));
      }
      qlz[k] = fmax_(Real(0.0), qlz[k] + dtb * (-pihom + pimlt - pidw));
      qiz[k] = fmax_(Real(0.0), qiz[k] + dtb * (pihom - pimlt + pidw));
      lin_satadj(c, qvz[k], qlz[k], qiz[k], prez[k], theiz[k], thz[k], tothz[k]);
      thz[k] = theiz[k] - (xlvocp * qvz[k] - xlfocp * qiz[k]) / tothz[k];
      tem[k] = thz[k] * tothz[k];
      // (the saturation values at the new temperature are again dead)
    }

    // below qvmin: qv = qvmin, no cloud water or ice (levels kts+1 .. kte)
    for (int k = 1; k < kte; ++k) {
      if (qvz[k] < qvmin) {
        qlz[k] = Real(0.0);
        qiz[k] = Real(0.0);
        qvz[k] = fmax_(qvmin, qvz[k] + qlz[k] + qiz[k]);
      }
    }
    // ---- end of clphy1d

    sr(i, j) = (pptice + pptsnow + pptgraul) / (pptice + pptsnow + pptgraul + pptrain + Real(1.e-12));
    rainncv(i, j) = pptrain + pptsnow + pptgraul + pptice;
    rainnc(i, j) = rainnc(i, j) + pptrain + pptsnow + pptgraul + pptice;
    snowncv(i, j) = pptsnow + pptice;
    snownc(i, j) = snownc(i, j) + pptsnow + pptice;
    graupelncv(i, j) = pptgraul;
    graupelnc(i, j) = graupelnc(i, j) + pptgraul;
    for (int k = 0; k < kte; ++k) {
      q(i, j, k) = qvz[k];
      qc(i, j, k) = qlz[k];
      qr(i, j, k) = qrz[k];
      th(i, j, k) = thz[k];
      qi(i, j, k) = qiz[k];
      qs(i, j, k) = qsz[k];
      qg(i, j, k) = qgz[k];
    }
  }
};

}  // namespace cppwrf::phys::lin
