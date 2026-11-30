// SPDX-License-Identifier: GPL-3.0-or-later
// Goddard 4-ice microphysics: the module constants of consat_s (module_mp_gsfcgce_4ice_nuwrf.F:1347-1826, run at
// every call in WRF with the same result), fall_flux's and saticel_s's module-level constants, and gamma_toshi in
// REAL*16 (WRF's -r8 build). Host code only (C++ also in the GPU builds: __float128).
#include <cmath>
#include <stdexcept>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "phys/mp_gsfcgce/gsfcgce.hpp"

namespace cppwrf::phys::gsfcgce {

namespace {
// gammagce(xx): Lanczos (real*8 coefficients; default REAL is real*8 in the -r8 build). WRF calls it at run time
// (gammagce.isra.0: scalar log and exp)
double gammagce(double xx) {
  const double cof[6] = {76.18009173, -86.50532033, 24.01409822, -1.231739516, .120858003e-2, -.536382e-5};
  const double stp = 2.50662827465, half = .5, one = 1., fpf = 5.5;
  double x = xx - one;
  double tmp = x + fpf;
  tmp = (x + half) * libm::log(tmp) - tmp;
  double ser = one;
  for (int j = 0; j < 6; ++j) {
    x = x + one;
    ser = ser + cof[j] / x;
  }
  const double gammln = tmp + libm::log(stp * ser);
  return libm::exp(gammln);
}
}  // namespace

// gamma_toshi (implicit double precision: REAL*16 in -r8, libgcc's soft binary128 operations, as GCC's __float128)
double gamma_toshi_r8(double x) {
  using Q = __float128;
  static const Q g[26] = {1.0Q,
                          0.5772156649015329Q,
                          -0.6558780715202538Q,
                          -0.420026350340952e-1Q,
                          0.1665386113822915Q,
                          -.421977345555443e-1Q,
                          -.96219715278770e-2Q,
                          .72189432466630e-2Q,
                          -.11651675918591e-2Q,
                          -.2152416741149e-3Q,
                          .1280502823882e-3Q,
                          -.201348547807e-4Q,
                          -.12504934821e-5Q,
                          .11330272320e-5Q,
                          -.2056338417e-6Q,
                          .61160950e-8Q,
                          .50020075e-8Q,
                          -.11812746e-8Q,
                          .1043427e-9Q,
                          .77823e-11Q,
                          -.36968e-11Q,
                          .51e-12Q,
                          -.206e-13Q,
                          -.54e-14Q,
                          .14e-14Q,
                          .1e-15Q};
  // volatile: every binary128 operation at run time (libgcc), as in WRF's object
  volatile Q xq = Q(x);
  Q ga;
  if (x == double(int(x))) {
    if (x > 0.0) {
      ga = 1.0Q;
      const int m1 = int(x) - 1;
      for (int k = 2; k <= m1; ++k) ga = ga * Q(k);
    } else {
      ga = 1.0e+300Q;
    }
  } else {
    Q z, r = 1.0Q;
    const bool big = std::fabs(x) > 1.0;
    if (big) {
      z = xq < 0 ? -xq : Q(xq);
      const int m = int(z);
      r = 1.0Q;
      for (int k = 1; k <= m; ++k) r = r * (z - Q(k));
      z = z - Q(m);
    } else {
      z = xq;
    }
    Q gr = g[25];
    for (int k = 24; k >= 0; --k) gr = gr * z + g[k];
    ga = 1.0Q / (gr * z);
    if (big) {
      ga = ga * r;
      // x < 0 (ga = -pi / (x ga sin(pi x)), libquadmath's sinf128): saticel_s's arguments are above 1
      if (x < 0.0) throw std::runtime_error("gamma_toshi: negative argument (not ported)");
    }
  }
  return double(ga);
}

double god_thresh_evap(double dx) { return -39.974 * libm::exp(-1.194 * dx / 1000.); }

GodParams god_params() {
  GodParams P{};
  using libm::pow;
  using std::sqrt;
  // ---- consat_s (itaobraun = 0)
  P.cmin = 1.e-20;
  P.al = 2.5e10;
  P.cp = 1.004e7;
  P.cpi = 4. * libm::atan(1.);
  const double cpi = P.cpi, cpi2 = cpi * cpi, grvt = 980.;
  P.c358 = 35.86;
  P.c610 = 6.1078e3;
  P.c149 = 1.496286e-5;
  P.c879 = 8.794142;
  P.c172 = 17.26939;
  P.c409 = 4098.026;
  P.c76 = 7.66;
  P.c218 = 21.87456;
  P.c580 = 5807.695;
  P.c141 = 1.414435e7;
  const double tca = 2.43e3, dwv = .226, dva = 1.718e-4, amw = 18.016, ars = 8.314e7;
  P.t0 = 273.16;
  P.t00 = 238.16;
  P.alv = 2.5e10;
  P.alf = 3.336e9;
  P.als = 2.8336e10;
  P.avc = P.alv / P.cp;
  P.afc = P.alf / P.cp;
  P.asc = P.als / P.cp;
  P.rw = 4.615e6;
  P.cw = 4.187e7;
  P.ci = 2.093e7;
  // hail
  P.tnh = 0.01;
  P.roqh = 0.9;
  const double cd1 = 6.e-1, cd2 = 4. * grvt / (3. * cd1);
  P.ah = sqrt(cd2 * P.roqh);
  P.bh = 0.5;
  // graupel
  P.roqg = .3;
  P.ag = 330.22;
  P.bg = .36;
  P.ag2 = 544.83;
  P.bg2 = .54;
  P.tng = .04;
  P.roqg2 = 0.5;
  P.qrog2 = 2.0 * 1.e-6;
  // snow (the second set)
  P.roqs = .05;
  P.tns = 0.1;
  P.as = 151.01;
  P.bs = 0.24;
  // rain
  P.aw = 2115.;
  P.bw = .8;
  P.roqr = 1.;
  P.tnw = .08;
  P.bgh = .5 * P.bg;
  P.bgh2 = .5 * P.bg2;
  P.bsh = .5 * P.bs;
  P.bwh = .5 * P.bw;
  P.bhh = .5 * P.bh;
  P.bgq = .25 * P.bg;
  P.bgq2 = .25 * P.bg2;
  P.bsq = .25 * P.bs;
  P.bwq = .25 * P.bw;
  P.bhq = .25 * P.bh;
  // saticel_s: bh3 = bh + 3, bhh5 = 2.5 + bhh (module variables)
  P.bh3 = P.bh + 3;
  P.bhh5 = 2.5 + P.bhh;
  P.tslopes = 0.11177209;
  P.tslopeg = 0.05756866;
  P.draimax = pow(0.0500, 4.) * P.roqr * cpi;
  const double dsnomin = 0.0100;
  P.dsnomin4 = pow(dsnomin, 4.) * 0.900 * cpi;
  const double dgrpmin = 0.0135;
  P.dgrpmin4 = pow(dgrpmin, 4.) * P.roqg * cpi;
  P.xs = 0.97;
  P.sno11 = 0.70;
  P.sno00 = -0.24;
  P.dsno11 = 3.25;
  P.dsno00 = 0.40;
  P.sexp11 = 1.5;
  P.sexp00 = 0.9;
  P.stt = -35.;
  P.stexp = 0.42;
  P.slim = 1.00;
  P.sbase = 0.04000;
  P.xg = 0.98;
  P.grp11 = 0.30;
  P.grp00 = 0.30;
  P.dgrp11 = 2.70;
  P.dgrp00 = 2.60;
  P.gexp11 = 0.20;
  P.gexp00 = 0.20;
  P.gtt = -35.;
  P.gtexp = 0.40;
  P.glim = 0.90;
  P.gbase = 0.0130;
  P.hai00 = 3.25;
  P.hai11 = 0.50;
  P.htt0 = -5.00;
  P.htt1 = -50.00;
  P.haixp = 2.7;
  // gamma functions (the overwritten ga3g ... ga5dh: their constants)
  const double ga3 = 2., ga4 = 6., ga5 = 24., ga6 = 120., ga7 = 720., ga8 = 5040., ga9 = 40320.;
  double ga4g2 = 0., ga3g2 = 0., ga5gh2 = 0.;
  double ga4g = 11.63177, ga3g = 3.3233625, ga5gh = 1.608355;
  if (P.bg == 0.37) {
    ga4g = 9.730877;
    ga3g = 2.887512;
    ga5gh = 1.526425;
  }
  if (P.bg == 0.36) {
    ga4g = 9.599978;
    ga3g = 2.857136;
    ga5gh = 1.520402;
  }
  if (P.bg2 == 0.54) {
    ga4g2 = 12.298653;
    ga3g2 = 3.474196;
    ga5gh2 = 1.635061;
  }
  double ga3d = 2.54925, ga4d = 8.285063, ga5dh = 1.456943;
  if (P.bs == 0.57) {
    ga3d = 3.59304;
    ga4d = 12.82715;
    ga5dh = 1.655588;
  }
  if (P.bs == 0.24) {
    ga3d = 2.523508;
    ga4d = 8.176166;
    ga5dh = 1.451396;
  }
  if (P.bs == 0.11) {
    ga3d = 2.218906;
    ga4d = 6.900796;
    ga5dh = 1.382792;
  }
  double ga6d = 144.93124;
  if (P.bs == 0.24) ga6d = 181.654791;
  const double ga3h = gammagce(3. + P.bh), ga4h = gammagce(4. + P.bh), ga5hh = gammagce((5. + P.bh) / 2.);
  const double ga4b = gammagce(4. + P.bw), ga5bh = gammagce((5. + P.bw) / 2.);
  (void)ga4b;
  (void)ga5bh;
  P.zrc = pow(cpi * P.roqr * P.tnw, 0.25);
  P.zsc = pow(cpi * P.roqs * P.tns, 0.25);
  P.zgc = pow(cpi * P.roqg * P.tng, 0.25);
  P.zgc2 = pow(cpi * P.roqg2 * P.tng, 0.25);
  P.zhc = pow(cpi * P.roqh * P.tnh, 0.25);
  P.vrc0 = -26.7;
  P.vrc1 = 20600. / P.zrc;
  P.vrc2 = -204500. / (P.zrc * P.zrc);
  P.vrc3 = 906000. / (P.zrc * P.zrc * P.zrc);
  P.vsc = P.as * ga4d / (6. * pow(P.zsc, P.bs));
  P.vgc = P.ag * ga4g / (6. * pow(P.zgc, P.bg));
  P.vgc2 = P.ag2 * ga4g2 / (6. * pow(P.zgc2, P.bg2));
  P.vhc = P.ah * ga4h / (6. * pow(P.zhc, P.bh));
  const double esi = 0.70;
  P.rn3 = .25 * cpi * P.tns * P.as * esi * ga3d;
  const double esc = 0.45;
  P.rn4 = .25 * cpi * esc * P.tns * P.as * ga3d;
  const double eri = .1;
  P.rn5 = .25 * cpi * eri * P.tnw;
  P.rn50 = -.267e2 * ga3;
  P.rn51 = 5.15e3 * ga4;
  P.rn52 = -1.0225e4 * ga5;
  P.rn53 = 7.55e3 * ga6;
  const double ami = 1. / (24. * 6.e-9);
  P.rn6 = cpi2 * eri * P.tnw * P.roqr * ami;
  P.rn60 = -.267e2 * ga6;
  P.rn61 = 5.15e3 * ga7;
  P.rn62 = -1.0225e4 * ga8;
  P.rn63 = 7.55e3 * ga9;
  const double ESR = 1.;
  P.rn7 = cpi2 * ESR * P.tnw * P.tns * P.roqs;
  P.rn8 = cpi2 * ESR * P.tnw * P.tns * P.roqr;
  const double egs = .1;
  P.rn9 = cpi2 * egs * P.tns * P.tng * P.roqs;
  P.rn10 = 4. * P.tns;
  P.rn101 = .65;
  P.rn102 = .44 * sqrt(P.as / dva) * ga5dh;
  P.rn10b = P.alv / tca;
  P.rn10c = ars / (dwv * amw);
  P.rn11 = 2. * cpi * P.tns * tca / P.alf;
  P.ami50 = 4.8e-7 * pow(dsnomin * 1.e4 / 2. / 50., 3.);
  P.ami40 = 2.46e-7 * pow(.875, 3.);
  const double eiw = 1., ui50 = 100., ri50 = dsnomin / 2.;
  const double cmn = 1.05e-15;
  P.rn12 = cpi * eiw * ui50 * ri50 * ri50;
  static const double aa1[31] = {.7939e-7, .7841e-6, .3369e-5, .4336e-5, .5285e-5, .3728e-5, .1852e-5, .2991e-6,
                                 .4248e-6, .7434e-6, .1812e-5, .4394e-5, .9145e-5, .1725e-4, .3348e-4, .1725e-4,
                                 .9175e-5, .4412e-5, .2252e-5, .9115e-6, .4876e-6, .3473e-6, .4758e-6, .6306e-6,
                                 .8573e-6, .7868e-6, .7192e-6, .6513e-6, .5956e-6, .5333e-6, .4834e-6};
  static const double aa2[31] = {.4006, .4831, .5320, .5307, .5319, .5249, .4888, .3894, .4047, .4318, .4771,
                                 .5183, .5463, .5651, .5813, .5655, .5478, .5203, .4906, .4447, .4126, .3960,
                                 .4149, .4320, .4506, .4483, .4460, .4433, .4413, .4382, .4361};
  // the k loop: gfortran vectorises it (libmvec's _ZGVbN2vv_pow in pairs of k, the 31st with the scalar pow)
  for (int k = 0; k < 31; ++k) {
    P.aa1[k] = aa1[k];
    P.aa2[k] = aa2[k];
    const double y1 = 1. - aa2[k];
    P.rn13[k] = aa1[k] * y1 / (vm::pow(P.ami50, y1, k, 31) - vm::pow(P.ami40, y1, k, 31));
    P.rn12a[k] = P.rn13[k] / P.ami50;
    P.rn12b[k] = aa1[k] * vm::pow(P.ami50, aa2[k], k, 31);
    (void)cmn;  // rn25a = aa1 cmn**aa2, BergCon1..4: not read by saticel_s
  }
  const double egc = 0.65;
  P.rn14 = .25 * cpi * egc * P.ag * P.tng * ga3g;
  P.rn142 = .25 * cpi * egc * P.ag2 * P.tng * ga3g2;
  const double egi = .1;
  P.rn15 = .25 * cpi * egi * P.tng * P.ag * ga3g;
  P.rn15a = .25 * cpi * egi * P.tng * P.ag * ga3g;
  P.rn15a2 = .25 * cpi * egi * P.tng * P.ag2 * ga3g2;
  const double egr = 1.;
  P.rn16 = cpi2 * egr * P.tng * P.tnw * P.roqr;
  P.rn17b = P.cw - P.ci;
  P.rn17c = P.cw;
  const double apri = .66;
  double bpri = 1.e-4;
  bpri = 0.5 * bpri;
  P.rn18 = 20. * cpi2 * bpri * P.tnw * P.roqr;
  P.rn18a = apri;
  P.rn191 = .78;
  P.rn192 = .31 * ga5gh * sqrt(P.ag / dva);
  P.rn192_2 = .31 * ga5gh2 * sqrt(P.ag2 / dva);
  P.rn19 = 2. * cpi * P.tng * tca / P.alf;
  P.rn19a = P.cw / P.alf;
  P.rn20 = 2. * cpi * P.tng;
  P.rn20a = P.als * P.als * amw / (tca * ars);
  P.rn20b = P.als / tca;
  P.rn30a = P.alv * P.alv * amw / (tca * ars);
  P.rn30 = 2. * cpi * P.tng;
  P.rn21 = 1.e-3;
  P.bnd21 = 1.5e-3;
  const double erc = 1.;
  P.rn22 = .25 * cpi * erc * P.tnw;
  P.rn23 = 2. * cpi * P.tnw;
  P.rn231 = .78;
  P.rn232 = .31 * ga3 * sqrt(3.e3 / dva);
  const double cn0 = 1.e-8;
  P.rn25 = cn0;
  P.rn32 = 4. * 51.545e-4;
  P.rn33 = 4. * P.tns;
  P.rn331 = .65;
  P.rn332 = .44 * sqrt(P.as / dva) * ga5dh;
  const double amc = 1. / (24. * 4.e-9);
  P.rn34 = cpi2 * esc * amc * P.as * P.roqs * P.tns * ga6d;
  const double ehs = 1.;
  P.hn9 = cpi2 * ehs * P.tns * P.tnh * P.roqs;
  const double ehg = 0.3;
  P.hn10 = cpi2 * ehg * P.tng * P.tnh * P.roqg;
  const double ehw = 1.;
  P.hn14 = .25 * cpi * ehw * P.tnh * ga3h * P.ah;
  const double ehi = 1.;
  P.hn15a = .25 * cpi * ehi * P.tnh * ga3h * P.ah;
  const double ehr = 1.;
  P.hn16 = cpi2 * ehr * P.tnh * P.tnw * P.roqr;
  P.hn17 = 2. * cpi * P.tnh;
  P.hn17a = .31 * ga5hh * sqrt(P.ah);
  P.hn19 = 2. * cpi * P.tnh / P.alf;
  P.hn19a = .31 * ga5hh * sqrt(P.ah);
  P.hn10a = P.als * P.als / P.rw;
  P.hn20 = 2. * cpi * P.tnh;
  P.hn20b = .31 * ga5hh * sqrt(P.ah);
  const double sc13 = 0.8420526;
  P.rn102 = P.rn102 * sc13;
  P.rn192 = P.rn192 * sc13;
  P.rn192_2 = P.rn192_2 * sc13;
  P.rn232 = P.rn232 * sc13;
  P.rn332 = P.rn332 * sc13;

  // ---- saticel_s
  P.ucor = 3071.29 / pow(P.tnw, 0.75);
  P.ucos = 687.97 * pow(P.roqs, 0.25) / pow(P.tns, 0.75);
  P.ucog = 687.97 * pow(P.roqg, 0.25) / pow(P.tng, 0.75);
  P.ucog2 = 687.97 * pow(P.roqg2, .25) / pow(P.tng, .75);
  P.ucoh = 687.97 * pow(P.roqh, 0.25) / pow(P.tnh, 0.75);
  P.uwet = pow(4.464, 0.95);
  P.cnci40 = 5.0e-6 * libm::exp(0.304 * 40.0);
  // gamma_toshi's ratios: mu = min(15, 1000 / ccn_ref + 2), ccn_ref = 1500 (land) and 150 (water)
  for (int s = 0; s < 2; ++s) {
    const double ccn_ref = s == 0 ? 1500. : 150.;
    const double mu = std::fmin(15.e0, 1000.E0 / ccn_ref + 2.e0);
    const double g4 = gamma_toshi_r8(mu + 4.e0), g3 = gamma_toshi_r8(mu + 3.e0), g1 = gamma_toshi_r8(mu + 1.e0);
    (s == 0 ? P.gamfac3_land : P.gamfac3_water) = g4 / g3;
    (s == 0 ? P.gamfac1_land : P.gamfac1_water) = g4 / g1;
  }
  return P;
}

}  // namespace cppwrf::phys::gsfcgce
