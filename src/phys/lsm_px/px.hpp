// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Pleim-Xiu land surface model, sf_surface_physics = 7: WRF v4.8.0 phys/module_sf_pxlsm.F (pxlsm, VEGELAND, SURFPX,
// QFLUX, SOILPROP, PXSNOW; SMASS is the soil nudging's, not ported) and its tables (module_sf_pxlsm_data.F,
// px_tables.hpp), for one surface point. WRF runs VEGELAND over the tile and then the main loop over the same
// points; every point is independent except for one carry (below), so a point runs VEGELAND and the main loop in one
// go. Every statement follows the Fortran in order and parenthesisation (REAL is real*8 in WRF's -r8 build).
// Ported: pxlsm_soil_nudge = 0 (the nudging terms are 0; SMASS, the T2 / Q2 analysis interpolation and the
// wrfsfdda input are not ported: refused by the suite), pxlsm_modis_veg 0 / 1, pxlsm_smois_init 0 / 1, the land-use
// sets MODIS (20, 21, 61 categories), USGS (24), USGS28 (28), NLCD40 (40) and NLCD50 (50), 16 soil categories.
// libm: gfortran vectorises VEGELAND's land-use sum (K = 1..NLCAT, in-order sums) and calls libmvec's 2-lane log for
// ALOG(Z0(K)) there (vm::log with lane K of the NLCAT-trip loop); every other exp / log / pow / cos is scalar libm,
// and x**0.5 is a pow call in WRF's build. Integer powers are gfortran's power tree (ipow).
// The carry: a water point that the sea-ice test turns into ice (XICE >= 0.5, or SST <= 270 K on water) calls SURFPX
// with the soil parameter B of the last land point before it in WRF's loop (FB is a local of pxlsm that SOILPROP
// sets only on land; the ice point's heat capacity CG reads it). The kernel finds that point (prev_land_b): the
// last earlier point of the row-major loop over the domain (one patch: the serial WRF run) whose VEGELAND XLAND is
// < 1.5; a frozen water point with none before it reads an undefined value in WRF (refused: kFatalPxIceNoLand).
#include <cmath>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/lsm_px/px_tables.hpp"

namespace cppwrf::phys::pxlsm {

// the land-use sets of VEGELAND (LAND_USE_TYPE)
enum LandUse : int { kUsgs = 0, kUsgs28 = 1, kNlcd50 = 2, kNlcd40 = 3, kModis = 4 };
inline constexpr int kMaxCat = 61;   // the largest table (MODIS with the 11 LCZ urban classes)
inline constexpr int kSoilCat = 16;  // SOILPROP's NSCAT

// the tables of one land-use set (VEGELAND's pointers RSMIN => RSMIN_MODIS, ...), KWAT
struct PxTables {
  int lut = kModis, nlcat = 0, kwat = 0;
  real rsmin[kMaxCat], z00[kMaxCat], veg0[kMaxCat], vegmn0[kMaxCat], lai0[kMaxCat], laimn0[kMaxCat],
      snup0[kMaxCat], albf[kMaxCat], snoalb[kMaxCat];
};

// pxlsm's land-use set by NLCAT (num_land_cat) and VEGELAND's tables; false for an NLCAT WRF stops on ("Error:
// Unknown Land Use Category")
inline bool make_px_tables(int nlcat, PxTables& t) {
  const real *rs, *z0, *v0, *vm0, *l0, *lm0, *sn, *al, *sa;
  int n;
  if (nlcat == 50) {
    t.lut = kNlcd50; t.kwat = 1; n = 50;
    rs = rsmin_nlcd50; z0 = z00_nlcd50; v0 = veg0_nlcd50; vm0 = vegmn0_nlcd50; l0 = lai0_nlcd50;
    lm0 = laimn0_nlcd50; sn = snup0_nlcd50; al = albf_nlcd50; sa = snoalb_nlcd50;
  } else if (nlcat == 40) {
    t.lut = kNlcd40; t.kwat = 17; n = 40;
    rs = rsmin_nlcd40; z0 = z00_nlcd40; v0 = veg0_nlcd40; vm0 = vegmn0_nlcd40; l0 = lai0_nlcd40;
    lm0 = laimn0_nlcd40; sn = snup0_nlcd40; al = albf_nlcd40; sa = snoalb_nlcd40;
  } else if (nlcat == 20 || nlcat == 21 || nlcat == 61) {
    t.lut = kModis; t.kwat = 17; n = 61;
    rs = rsmin_modis; z0 = z00_modis; v0 = veg0_modis; vm0 = vegmn0_modis; l0 = lai0_modis;
    lm0 = laimn0_modis; sn = snup0_modis; al = albf_modis; sa = snoalb_modis;
  } else if (nlcat == 24) {
    t.lut = kUsgs; t.kwat = 16; n = 24;
    rs = rsmin_usgs; z0 = z00_usgs; v0 = veg0_usgs; vm0 = vegmn0_usgs; l0 = lai0_usgs;
    lm0 = laimn0_usgs; sn = snup0_usgs; al = albf_usgs; sa = snoalb_usgs;
  } else if (nlcat == 28) {
    t.lut = kUsgs28; t.kwat = 16; n = 28;
    rs = rsmin_usgs28; z0 = z00_usgs28; v0 = veg0_usgs28; vm0 = vegmn0_usgs28; l0 = lai0_usgs28;
    lm0 = laimn0_usgs28; sn = snup0_usgs28; al = albf_usgs28; sa = snoalb_usgs28;
  } else {
    return false;
  }
  t.nlcat = nlcat;
  for (int k = 0; k < kMaxCat; ++k) {
    const bool in = k < n;
    t.rsmin[k] = in ? rs[k] : real(0); t.z00[k] = in ? z0[k] : real(0); t.veg0[k] = in ? v0[k] : real(0);
    t.vegmn0[k] = in ? vm0[k] : real(0); t.lai0[k] = in ? l0[k] : real(0); t.laimn0[k] = in ? lm0[k] : real(0);
    t.snup0[k] = in ? sn[k] : real(0); t.albf[k] = in ? al[k] : real(0); t.snoalb[k] = in ? sa[k] : real(0);
  }
  return true;
}

// module_sf_pxlsm parameters (REAL; ROVCP = RD / CPD folded by the compiler, correctly rounded)
inline constexpr real rd = real(287.04), cpd = real(1004.67), rovcp = rd / cpd;
inline constexpr real crankp = real(0.5), denw = real(1000.0), tauinv = real(1.0) / real(86400.0);
inline constexpr real t2tfac = real(1.0) / real(10.0), pi = real(3.1415926), pr0 = real(0.95);
inline constexpr real czo = real(0.032), ozo = real(1.E-4);
// gfortran folds ALOG(10.0) and PXSNOW's EXP(-SALP) (correctly rounded): the double values; FP32 is refused
inline constexpr real aln10 = real(2.302585092994046);
inline constexpr real exp_msalp = real(0.07427357821433388);

// gfortran's x**n for an integer constant n (powi_as_mults, GCC's power tree: x**3 = x**2 * x, x**4 = x**2 * x**2,
// x**5 = x**2 * x**3)
template <int N>
CPPWRF_HD inline real ipow(real x) {
  if constexpr (N == 1) return x;
  else if constexpr (N == 2) return x * x;
  else if constexpr (N == 3) return (x * x) * x;
  else if constexpr (N == 4) return (x * x) * (x * x);
  else if constexpr (N == 5) return (x * x) * ((x * x) * x);
  else static_assert(N >= 1 && N <= 5, "ipow: 1..5");
}

// the constants of module_model_constants the scheme reads
struct PxConst {
  real g, karman, stbolt, svp1, svp2, svp3, svpt0, ep_2, r_d;
};

// VEGELAND's per-category values for category k (0-based) after the crop adjustment: LAIMX, LAIMN, Z0, VEG, VEGMN
struct VegK {
  real laimx, laimn, z0, veg, vegmn;
};
CPPWRF_HD inline VegK veg_k(const PxTables& t, int k, bool crop, real vseas, real znotc) {
  VegK v{t.lai0[k], t.laimn0[k], t.z00[k], t.veg0[k], t.vegmn0[k]};
  if (!crop) return v;
  const int K = k + 1;
  bool adj = false, zc = false, za = false;  // the VEGFRAC adjustment; Z0 = ZNOTC; Z0 = 0.5 * (ZNOTC + Z00(K))
  switch (t.lut) {
    case kModis: adj = K == 12 || K == 14; zc = K == 12; za = K == 14; break;
    case kNlcd50: adj = K == 20 || K == 43 || K == 45; zc = K == 20 || K == 43; za = K == 45; break;
    case kNlcd40: adj = K == 12 || K == 14 || K == 38; zc = K == 12 || K == 38; za = K == 14; break;
    default:  // USGS, USGS28
      adj = K >= 2 && K <= 6; zc = K >= 2 && K <= 4; za = K >= 5 && K <= 6; break;
  }
  if (adj) {
    v.laimx = t.laimn0[k] * (real(1) - vseas) + t.lai0[k] * vseas;
    v.laimn = v.laimx;
    v.veg = t.vegmn0[k] * (real(1) - vseas) + t.veg0[k] * vseas;
    v.vegmn = v.veg;
    if (zc) v.z0 = znotc;
    else if (za) v.z0 = real(0.5) * (znotc + t.z00[k]);
  }
  return v;
}

// VEGELAND for one point: lu(k) = LANDUSEF(I,k+1,J); sets ZNT and XLAND (the point's) and the outputs
struct VegOut {
  real xlai, xlaimn, rstmin, xveg, xvegmn, xsnup, xalb, xsnoalb, wetfra;
};
template <class LU>
CPPWRF_HD inline void vegeland(const PxTables& t, const LU& lu, real vegfra, real shdmax, real imperv, real canfra,
                               real& znt, real& xland, VegOut& o) {
  const int nlcat = t.nlcat, kw = t.kwat - 1;
  constexpr real znotcmn = real(5.0), znotcmx = real(15.0);
  real sumlai = 0, sumlmn = 0, sumrsi = 0, sumlz0 = 0, sumveg = 0, sumvmn = 0, alai = 0, sumsnup = 0, sumalb = 0,
       sumsnoalb = 0;
  const real vfmx = shdmax, vegf = vegfra;
  const bool crop = vfmx > real(0.0) && lu(kw) < real(1.00);  // computations for vegetation cells only
  real vseas = 0, znotc = 0;
  if (crop) {
    vseas = vegf / vfmx;
    if (vseas > real(1.0) || vseas < real(0.0)) {
      vseas = c_min(vseas, real(1.0));
      vseas = c_max(vseas, real(0.0));
    }
    znotc = znotcmn * (real(1) - vseas) + znotcmx * vseas;  // Zo for crops
  }
  for (int k = 0; k < nlcat; ++k) {  // vectorised: libmvec's log on lane k of the NLCAT-trip loop
    const VegK v = veg_k(t, k, crop, vseas, znotc);
    const real farea = lu(k);
    sumlai = sumlai + v.laimx * farea;
    sumlmn = sumlmn + v.laimn * farea;
    alai = alai + farea;
    sumrsi = sumrsi + farea * v.laimx / t.rsmin[k];
    sumlz0 = sumlz0 + farea * vm::log(v.z0, k, nlcat);
    sumveg = sumveg + farea * v.veg;
    sumvmn = sumvmn + farea * v.vegmn;
    sumsnup = sumsnup + farea * t.snup0[k];
    sumalb = sumalb + farea * t.albf[k];
    sumsnoalb = sumsnoalb + farea * t.snoalb[k];
  }
  const real fwat = lu(kw);
  const VegK w = veg_k(t, kw, crop, vseas, znotc);
  if (fwat >= real(0.50)) {  // check for water (WRFV3.7)
    o.xlai = w.laimx;
    o.xlaimn = w.laimn;
    o.rstmin = t.rsmin[kw];
    znt = w.z0;
    o.xveg = w.veg;
    o.xvegmn = w.vegmn;
    o.xsnup = t.snup0[kw];
    o.xalb = t.albf[kw];
    o.xsnoalb = t.snoalb[kw];
  } else {
    if (fwat > real(0.10)) {
      alai = alai - fwat;
      sumlz0 = sumlz0 - fwat * libm::log(w.z0);
    }
    o.xlai = sumlai / alai;
    o.xlaimn = sumlmn / alai;
    o.rstmin = sumlai / sumrsi;
    znt = libm::exp(sumlz0 / alai);
    o.xveg = sumveg / alai;
    o.xvegmn = sumvmn / alai;
    o.xsnup = sumsnup;
    o.xalb = sumalb;
    o.xsnoalb = sumsnoalb;
  }
  if (fwat > real(0.50)) {
    znt = w.z0;
    o.xalb = t.albf[kw];
    o.xsnoalb = t.snoalb[kw];
  }
  // wetlands fraction (hard-coded categories of each land-use set)
  switch (t.lut) {
    case kUsgs: case kUsgs28: o.wetfra = lu(16) + lu(17); break;
    case kNlcd50: o.wetfra = lu(21) + lu(22) + lu(26) + lu(27) + lu(41); break;
    case kNlcd40: o.wetfra = lu(38) + lu(39) + lu(10); break;
    default: o.wetfra = lu(10); break;  // MODIS
  }
  znt = znt * real(0.01);  // to m
  o.xveg = o.xveg * real(0.01);  // to a fraction
  o.xvegmn = o.xvegmn * real(0.01);
  xland = real(1.0) + fwat;
  o.xalb = o.xalb * real(0.01);
  o.xsnoalb = o.xsnoalb * real(0.01);
  // the CANFRA and IMPERV adjustment, NLCD40 only
  const real fimp = imperv * real(0.01), fcan = canfra * real(0.01);
  if (t.lut == kNlcd40) {
    o.xveg = c_min(o.xveg, real(1.0) - fimp);
    o.xvegmn = c_min(o.xvegmn, real(1.0) - fimp);
    o.xveg = c_max(o.xveg, fcan);
    o.xvegmn = c_max(o.xvegmn, fcan);
    const real forfra = lu(38) + lu(29) + lu(28) + lu(27);
    const real extfor = fcan - forfra;
    if (extfor >= real(0.01)) {
      const VegK f = veg_k(t, 29, crop, vseas, znotc);  // LAIMX(30), LAIMN(30)
      o.xlai = f.laimx * extfor + o.xlai * (real(1) - extfor);
      o.xlaimn = f.laimn * extfor + o.xlaimn * (real(1) - extfor);
    }
  }
}

// SOILPROP: the soil parameters from the bottom-layer soil fractions sc(s) = SOILCBOT(I,s+1,J), s < 16
struct SoilOut {
  real wsat, wfc, wwlt, clay, csand, fmsand, b, cgsat, jp, as, c2r, c1sat, wres, c3;
  int isti;
};
template <class SC>
CPPWRF_HD inline void soilprop(const SC& sc, int itimestep, real mavail, int smois_init, SoilOut& o, real& wg,
                               real& w2) {
  using std::sqrt;
  // DATA CSAND, FMSAND, CLAY (Menut et al., 2013)
  constexpr real csand[kSoilCat] = {real(46.0), real(40.0), real(29.0), real(0.0), real(0.0), real(0.0), real(29.0),
                                    real(0.0), real(0.0), real(0.0), real(0.0), real(0.0), real(0.0), real(0.0),
                                    real(46.0), real(0.0)};
  constexpr real fmsand[kSoilCat] = {real(46.0), real(40.0), real(29.0), real(17.0), real(10.0), real(43.0),
                                     real(29.0), real(10.0), real(32.0), real(52.0), real(6.0), real(22.0),
                                     real(43.0), real(43.0), real(46.0), real(32.0)};
  constexpr real clay[kSoilCat] = {real(3.0), real(4.0), real(10.0), real(13.0), real(5.0), real(18.0),
                                   real(27.0), real(34.0), real(34.0), real(42.0), real(47.0), real(58.0),
                                   real(18.0), real(18.0), real(3.0), real(34.0)};
  real cfrac = 0, sumcsnd = 0, sumfmsnd = 0, sumcly = 0, tfracbot = 0;
  int isti = 0;
  for (int s = 0; s < kSoilCat; ++s) {
    const real f = sc(s);
    tfracbot = tfracbot + f;
    sumcsnd = sumcsnd + csand[s] * f;
    sumfmsnd = sumfmsnd + fmsand[s] * f;
    sumcly = sumcly + clay[s] * f;
    if (f >= cfrac) {  // the dominant category and its fraction
      isti = s + 1;
      cfrac = f;
    }
  }
  real avs, avcs, avfms, avc, avslt;
  if (tfracbot > real(0.001)) {
    avcs = sumcsnd / tfracbot;
    avfms = sumfmsnd / tfracbot;
    avs = avcs + avfms;
    avc = sumcly / tfracbot;
    avslt = real(100.0) - avs - avc;
    if (avs > (real(85.) + real(0.5) * avc)) isti = 1;
    else if (avs > (real(70.) + avc)) isti = 2;
    else if ((avc < real(20.) && avs > real(52.)) || (avc <= real(7.5) && avslt < real(50.))) isti = 3;
    else if (avc < real(35.) && avs > real(45.) && avslt < real(28.)) isti = 7;
    else if (avc >= real(35.) && avs > real(45.)) isti = 10;
    else if (avc < real(27.0) && avslt < real(50.)) isti = 6;
    else if (avc < real(12.) && avslt > real(80.)) isti = 5;
    else if (avc < real(27.)) isti = 4;
    else if (avc < real(40.) && avs > real(20.)) isti = 9;
    else if (avc < real(40.)) isti = 8;
    else if (avslt >= real(40.)) isti = 11;
    else isti = 12;
  } else {  // no soil: 9 (clay loam)
    isti = 9;
    avcs = csand[isti - 1];
    avfms = fmsand[isti - 1];
    avs = avcs + avfms;
    avc = clay[isti - 1];
    avslt = real(100.0) - avs - avc;
  }
  o.isti = isti;
  o.csand = avcs;
  o.fmsand = avfms;
  o.clay = avc;
  // the continuous secondary soil parameters (Noilhan and Mahfouf 1996)
  o.wsat = (-real(1.08) * avs + real(494.305)) * real(1.0E-3);
  o.wwlt = real(37.1342E-3) * sqrt(avc);
  o.wfc = real(89.0467E-3) * libm::pow(avc, real(0.3496));
  o.b = real(0.137) * avc + real(3.501);
  o.cgsat = -real(1.557E-2) * avs - real(1.441E-2) * avc + real(4.7021);
  o.c1sat = (real(5.58) * avc + real(84.88)) * real(1.0E-2);
  o.c2r = real(13.815) * libm::pow(avc, real(-0.954));
  o.c3 = real(5.327) * libm::pow(avc, real(-1.043));
  o.as = real(732.42E-3) * libm::pow(avc, real(-0.539));
  o.jp = real(0.134) * avc + real(3.4);
  o.wres = real(0.00123) * avc - real(0.00066) * avslt + real(0.0405);  // J. Pleim fitted function
  o.wres = c_max(o.wres, real(0.01));                                     // L. Ran set minimum
  // W2 from the moisture availability (pxlsm_smois_init > 0) on the first step
  if (itimestep == 1 && smois_init > 0) {
    wg = o.wwlt + (real(0.5) * (o.wsat + o.wfc) - o.wwlt) * mavail;
    w2 = o.wwlt + (real(0.5) * (o.wsat + o.wfc) - o.wwlt) * mavail;
  }
}

// PXSNOW (ASNOW = SNOW: the snow stays the model's; CSNOW and SHDFAC, SHDMIN are not read)
CPPWRF_HD inline void pxsnow(real asnow, real snup, real alb, real snoalb, real& snow, real& snowh, real& snowc,
                             real& hc_snow, real& snow_fra, real& snowalb) {
  constexpr real cs_snowpack = real(2092.0), salp = real(2.6);
  const real sneqv = asnow * real(0.001);  // snow water in metres
  const real rho_snowpack = real(450);
  const real liqsn_ratio = denw / rho_snowpack;
  const real conv_wat2snow = liqsn_ratio / real(1000);
  snow = asnow;
  snowh = snow * conv_wat2snow;
  snowc = real(0.0);
  if (snowh > real(0.005)) snowc = real(1.0);
  hc_snow = rho_snowpack * cs_snowpack * snowh;
  if (sneqv < snup) {
    const real rsnow = sneqv / snup;
    snow_fra = real(1.) - (libm::exp(-(salp * rsnow)) - rsnow * exp_msalp);
  } else {
    snow_fra = real(1.0);
  }
  snowc = snow_fra;
  snowalb = alb + snowc * (snoalb - alb);
}

// QFLUX: soil evaporation, canopy evaporation and transpiration (RSOIL in-out; RS and the canopy outputs are set
// only for vegetated land, as in WRF: RS keeps its value otherwise)
CPPWRF_HD inline void qflux(real dens1, real qv1, real ta1, real rg, real raw, real qss, real vegfrc, real ifland,
                            real lai, real wr, real w2, real rstmin, real wwlt, real wfc, real& rsoil, real rinc,
                            real& eg, real& er, real& etr, real& cq4, real& rs, real& fass, real& sigg) {
  using std::sqrt;
  constexpr real rsmax = real(5000.0), f3min = real(0.25);
  er = real(0.0);
  etr = real(0.0);
  cq4 = real(0.0);
  // ground evaporation (deposition)
  if (qss < qv1) rsoil = real(0.0);
  eg = dens1 * (qss - qv1) * ((real(1.0) - vegfrc) / (raw + rsoil) + vegfrc / (raw + rinc + rsoil));
  const bool veg = ifland < real(1.5) && vegfrc > real(0.0);
  real ftot = 0, f1 = 0, f4 = 0;
  if (veg) {  // canopy
    const real wrmax = real(0.2E-3) * vegfrc * lai;  // in m
    real delta;
    if (wr <= real(0.0)) delta = real(0.0);
    else delta = wr / wrmax;  // the SiB model
    if (qss >= qv1) sigg = delta;
    else sigg = real(1.0);
    er = dens1 * vegfrc * sigg * (qss - qv1) / raw;
    // transpiration: radiation
    real f1max;
    if (rstmin > real(130.0)) f1max = real(1.) - real(0.02) * lai;  // Echer 2015: trees
    else f1max = real(1.) - real(0.07) * lai;                       // crops / grass
    const real par = real(0.45) * rg * real(4.566);  // W/m2 to umoles/m2/s
    f1 = f1max * (real(1.0) - libm::exp(-real(0.0017) * par));
    f1 = c_max(f1, rstmin / rsmax);
    // soil moisture
    const real w2avail = w2 - wwlt;
    const real w2mxav = wfc - wwlt;
    const real f2 = real(1.0) / (real(1.0) + libm::exp(-real(5.0) * (w2avail / w2mxav - (w2mxav / real(3.0) + wwlt))));
    // air temperature (Avissar 1985, AX 7/95)
    if (ta1 <= real(302.15)) f4 = real(1.0) / (real(1.0) + libm::exp(-real(0.41) * (ta1 - real(282.05))));
    else f4 = real(1.0) / (real(1.0) + libm::exp(real(0.5) * (ta1 - real(314.0))));
    ftot = lai * f1 * f2 * f4;
    constexpr real fshelt = real(1.0);  // NP89
    const real gs = ftot / (rstmin * fshelt);
    const real ga = real(1.0) / raw;
    // humidity effect from the RH at the leaf surface
    real f3 = real(0.5) * (gs - ga + sqrt(ga * ga + ga * gs * (real(4.0) * qv1 / qss - real(2.0)) + gs * gs)) / gs;
    f3 = c_min(c_max(f3, f3min), real(1.0));
    rs = real(1.0) / (gs * f3);
    // the assimilation factor for the soil moisture nudging
    real fx;
    if (rg < real(0.00001)) fx = real(0.0);  // no nudging at night
    else fx = real(30.0) * f1 * f4 * lai / (rstmin * fshelt);
    fass = fx;
    etr = dens1 * vegfrc * (real(1.0) - sigg) * (qss - qv1) / (raw + rs);
    cq4 = dens1 * vegfrc * ((real(1.0) - sigg) / (raw + rs) + sigg / raw);  // the implicit TG of SURFPX
  }
}

// SURFPX's inputs that do not change in the sub-steps
struct SurfIn {
  real dtpbl, ifland, isnow, xice1, soldn, gsw, lwdn, emissi, z1, mol, znt, ust, psurf, dens1, qv1, qss, ta1, theta1,
      precip, cpair, vegfrc, lai, imperv, rstmin, snow_fra, wetfra, wwlt, wfc, wres, cgsat, wsat, b, c1sat, c2r, as,
      jp, c3, ds1, ds2, qst12;
};
// SURFPX with NUDGEX = 0 (no soil nudging: WGNUDG = W2NUDG = T2NUD = 0 on land); RADNET, EG, ER, ETR and QST are
// locals of pxlsm that nothing reads afterwards
CPPWRF_HD inline void surfpx(const PxConst& c, const SurfIn& s, real& grdflx, real& hfx, real& qfx, real& lh,
                             real& capg, real& rs, real& ra, real& psih, real& tg, real& t2, real& wg, real& w2,
                             real& wr, real& ta2, real& qa2) {
  using std::sqrt;
  constexpr real zobs = real(1.5), gamah = real(16.), betah = real(5.0), sigf = real(0.5), dwat = real(0.2178);
  constexpr real cv = real(1.2E-5), ct_snow = real(2.0E-5), ct_imperv = real(3.268E-6);
  const real ust = s.ust, mol = s.mol, znt = s.znt, z1 = s.z1;
  const real cpot = libm::pow(real(100.0) / s.psurf, rovcp);
  const real thetag = tg * cpot;
  const real zol = z1 / mol, zobol = zobs / mol, zntol = znt / mol;
  real psih15, psiob, phih;
  if (mol < real(0.0)) {
    const real y = libm::pow(real(1.0) - gamah * zol, real(0.5));
    const real y0 = libm::pow(real(1.0) - gamah * zobol, real(0.5));
    const real ynt = libm::pow(real(1.0) - gamah * zntol, real(0.5));
    psih15 = real(2.0) * libm::log((y + real(1.0)) / (y0 + real(1.0)));
    psih = real(2.0) * libm::log((y + real(1.0)) / (ynt + real(1.0)));
    psiob = real(2.0) * libm::log((y0 + real(1.0)) / (ynt + real(1.0)));
    phih = real(1.0) / y;
  } else {
    if ((zol - zntol) <= real(1.0)) psih = -betah * (zol - zntol);
    else psih = real(1.) - betah - (zol - zntol);
    if ((zobol - zntol) <= real(1.0)) psiob = -betah * (zobol - zntol);
    else psiob = real(1.0) - betah - (zobol - zntol);
    psih15 = psih - psiob;
    if (zol <= real(1.0)) phih = real(1.0) + betah * zol;
    else phih = betah + zol;
  }
  // RA, and RB for heat (5 / UST) and water vapour (4.503 / UST)
  ra = pr0 * (libm::log(z1 / znt) - psih) / (c.karman * ust);
  const real rah = ra + real(5.0) / ust;
  const real raw = ra + real(4.503) / ust;
  real rsoil;
  if (s.ifland < real(1.5) && s.xice1 < real(0.5)) {
    const real ldry = real(1.75) * s.ds1 * (libm::exp(ipow<5>(real(1.) - wg / s.wsat)) - real(1.)) / real(1.718);
    const real dp = dwat * real(1.E-4) * ipow<2>(s.wsat) * libm::pow(real(1.) - s.wres / s.wsat, real(2.) + real(3.) / s.b);
    rsoil = ldry / dp;
  } else {
    rsoil = real(0.0);
  }
  // layer 2 no drier than the saturated wetland fraction
  if (s.ifland < real(1.5)) {
    const real wetsat = real(1.00) * s.wsat;
    const real sm2 = (s.wetfra * wetsat);
    w2 = c_max(sm2, w2);
  }
  // in-canopy resistance (Erisman et al 1994)
  const real hcan = znt * real(10.0);
  const real rinc = real(14.0) * s.lai * hcan / ust;
  real eg, er, etr, cq4, fass = 0, sigg = 0;
  qflux(s.dens1, s.qv1, s.ta1, s.soldn, raw, s.qss, s.vegfrc, s.ifland, s.lai, wr, w2, s.rstmin, s.wwlt, s.wfc, rsoil,
        rinc, eg, er, etr, cq4, rs, fass, sigg);
  (void)fass;
  const real et = eg + er + etr;
  const real qst = -et / (s.dens1 * ust);
  real lv = real(2.83E6);  // latent heat of sublimation at 0 C (Stull 1988)
  if (s.isnow < real(0.5) && tg > real(273.15)) lv = (real(2.501) - real(0.00237) * (tg - real(273.15))) * real(1.E6);
  qfx = et;
  lh = lv * qfx;
  // sensible heat flux
  const real tst = (s.theta1 - thetag) / (ust * rah);
  const real hf = ust * tst;
  hfx = c_max(-s.dens1 * s.cpair * hf, real(-250.0));
  // the 2 m Q and T of the PX LSM
  const real qst1 = real(0.5) * (qst + s.qst12 / phih);
  ta2 = (thetag + tst * (pr0 / c.karman * (libm::log(zobs / znt) - psiob) + real(5.))) / cpot;
  qa2 = s.qv1 - qst1 * pr0 / c.karman * (libm::log(z1 / zobs) - psih15);
  if (qa2 <= real(0.0)) qa2 = s.qv1;
  // (VAPPRS, QSBT, RH2MOD: the nudging's)
  real ct = 0;
  if (s.ifland < real(1.5)) {
    const real w2cg = c_max(w2, s.wwlt);
    const real cg = s.cgsat * real(1.0E-6) * libm::pow(s.wsat / w2cg, (real(0.5) * s.b / aln10));
    // the impervious fraction, then ground and vegetation (a weighted average of CT), then snow
    const real imf = c_max(real(0.0), s.imperv / real(100.0));
    const real vegf = (real(1.0) - imf) * s.vegfrc;
    const real soilf = (real(1.0) - imf) * (real(1.0) - s.vegfrc);
    ct = real(1.) / (imf / ct_imperv + vegf / cv + soilf / cg);
    ct = real(1.) / (s.snow_fra / ct_snow + (real(1) - s.snow_fra) / ct);
    capg = real(1.0) / ct;
    const real soilflx = real(2.0) * pi * tauinv * (tg - t2);
    grdflx = soilflx / ct;
  }
  // new TS, T2 (Crank-Nicolson; no change over water)
  if (s.ifland < real(1.5)) {
    constexpr real wgnudg = 0, t2nud = 0;
    (void)wgnudg;
    const real cq1 = (real(1.0) - real(0.622) * lv * crankp / (c.r_d * tg)) * s.qss;
    const real cq2 = real(0.622) * lv * s.qss * crankp / (c.r_d * tg * tg);
    const real cq3bg = s.dens1 * (real(1.0) - s.vegfrc) / (raw + rsoil);
    const real cq3vw = s.dens1 * s.vegfrc * sigg / raw;
    const real cq3vg = s.dens1 * s.vegfrc / (raw + rsoil + rinc);
    const real cq3 = cq3bg + cq3vw + cq3vg;
    const real dtpbl = s.dtpbl, emissi = s.emissi, stbolt = c.stbolt;
    const real coeffnp1 = real(1.0) +
                          dtpbl * crankp *
                              (real(4.0) * emissi * stbolt * ipow<3>(tg) * ct + s.dens1 * s.cpair / rah * cpot * ct +
                               real(2.0) * pi * tauinv) +
                          dtpbl * (ct * lv * cq2 * (cq3 + cq4));
    const real coeffn = ct * (s.gsw + emissi * (stbolt * (real(4.0) * crankp - real(1.0)) * tg * tg * tg * tg + s.lwdn) +
                              s.dens1 * s.cpair / rah * (s.theta1 - (real(1.0) - crankp) * thetag) -
                              lv * (cq3 * (cq1 - s.qv1) + cq4 * (cq1 - s.qv1))) -
                        real(2.0) * pi * tauinv * ((real(1.0) - crankp) * tg - t2);
    real tsnew = (tg + dtpbl * coeffn) / coeffnp1;
    if (s.xice1 > real(0.5)) tsnew = c_min(tsnew, real(273.15));  // the ice surface at or below freezing
    const real tshlf = real(0.5) * (tsnew + tg);
    const real t2new = (t2 + dtpbl * tauinv * t2tfac * (tshlf - (real(1) - crankp) * t2) + dtpbl * t2nud) /
                       (real(1.0) + dtpbl * tauinv * t2tfac * crankp);
    tg = tsnew;
    t2 = t2new;
  }
  // new soil and canopy moisture (land without ice)
  real pg = 0, w2hlf = 0;
  if (s.ifland < real(1.5) && s.xice1 < real(0.5)) {
    const real dtpbl = s.dtpbl;
    real wrmax = real(0.2E-3) * s.vegfrc * s.lai;  // m
    real pc, wrnew;
    if (wrmax > real(0.0)) {
      pc = s.vegfrc * sigf * s.precip;  // precipitation intercepted by the vegetation (m/s)
      const real dwr = (wrmax - wr) / dtpbl;
      const real pnet = pc - er / denw;
      if (pnet > dwr) {
        const real roff = pnet - dwr;
        pc = pc - roff;
      }
      if (s.qss < s.qv1) {
        const real tendwr = pc - er / denw;
        wrnew = wr + dtpbl * tendwr;
      } else {
        const real cof1 = s.dens1 / denw * s.vegfrc * (s.qss - s.qv1) / raw;
        const real cfnp1wr = real(1.0) + dtpbl * cof1 * crankp / wrmax;
        const real cfnwr = pc - cof1 * (real(1.0) - crankp) * wr / wrmax;
        wrnew = (wr + dtpbl * cfnwr) / cfnp1wr;
      }
    } else {
      pc = real(0.0);
      wrnew = real(0.0);
    }
    pg = denw * (s.precip - pc);  // precipitation reaching the soil
    constexpr real w2nudg = 0, wgnudg = 0;
    const real tendw2 = real(1.0) / (denw * s.ds2) * (pg - eg - etr) -
                        s.c3 / s.ds2 * tauinv * c_max(real(0.0), (w2 - s.wfc)) + (w2nudg + wgnudg) / s.ds2;
    real w2new = w2 + dtpbl * tendw2;
    w2new = c_min(w2new, s.wsat);
    w2new = c_max(w2new, s.wres);
    w2hlf = real(0.5) * (w2 + w2new);
    w2 = w2new;
    wr = c_min(wrmax, wrnew);
  }
  // new surface soil moisture (a snow-covered surface is saturated)
  if (s.ifland < real(1.5) && s.xice1 < real(0.5)) {
    if (s.isnow > real(0.5)) {
      wg = s.wsat;
    } else {
      const real dtpbl = s.dtpbl, wsat = s.wsat, wwlt = s.wwlt;
      const real w2rel = w2hlf / wsat;
      real c1;
      if (wg > wwlt) {
        c1 = s.ds1 * s.c1sat * libm::pow(wsat / wg, real(0.5) * s.b + real(1.0));
      } else {  // C1 below the wilting point (Noilhan and Mahfouf 1996; Giard-Bazile)
        const real zy2 = s.c1sat * libm::pow(wsat / wwlt, real(0.5) * s.b + real(1.0));
        real c1max = (real(1.19) * wwlt - real(5.09)) * tg - real(146.) * wwlt + real(1786.);
        c1max = c_max(c_max(c1max, zy2), real(10.));
        const real zly = libm::log(c1max / real(10.));
        const real zza = -libm::log(zy2 / real(10.));
        const real zzb = real(2.) * wwlt * zly;
        const real zdel = real(4.) * (zly + zza) * zly * ipow<2>(wwlt);
        const real za = (-zzb + sqrt(zdel)) / (real(2.) * zza);
        const real zb = ipow<2>(za) / zly;
        c1 = s.ds1 * c1max * libm::exp(-ipow<2>(wg - za) / zb);
      }
      const real c2 = s.c2r * w2hlf / (wsat - w2hlf + real(1.E-11));
      real weq;
      if (w2hlf >= wsat) weq = wsat;
      else weq = w2hlf - s.as * wsat * libm::pow(w2rel, s.jp) * (real(1.0) - libm::pow(w2rel, (real(8.0) * s.jp)));
      // the diffusion method of Sakaguchi and Zeng (2009)
      constexpr real wgnudg = 0;
      const real cfnp1 = real(1.0) + dtpbl * c2 * tauinv * crankp;
      const real cfn = c1 / (denw * s.ds1) * (pg - eg) - c2 * tauinv * ((real(1.0) - crankp) * wg - weq) +
                       wgnudg / s.ds1;
      const real wgnew = c_max((wg + dtpbl * cfn) / cfnp1, s.wres);
      wg = c_min(wgnew, wsat);
    }
  }
}

// the B of the last land point before (i, j) in WRF's row-major loop over the nx x ny domain (VEGELAND's XLAND < 1.5),
// as SOILPROP gives it there; false without one
template <class LU3, class SC3>
CPPWRF_HD inline bool prev_land_b(const PxTables& t, const LU3& landusef, const SC3& soilcbot, int i, int j, int nx,
                                  real& b) {
  for (int jj = j; jj >= 0; --jj)
    for (int ii = (jj == j ? i - 1 : nx - 1); ii >= 0; --ii) {
      if (real(1.0) + landusef(ii, jj, t.kwat - 1) < real(1.5)) {
        SoilOut so{};
        real wg = 0, w2 = 0;
        soilprop([&](int s) { return soilcbot(ii, jj, s); }, 0, real(0), 0, so, wg, w2);
        b = so.b;
        return true;
      }
    }
  return false;
}

// pxlsm for one point (module_surface_driver.F:3743-3761 with fractional_seaice = 0, pxlsm_soil_nudge = 0): VEGELAND
// and the main loop's body. Level kts (k = 0) of dz8w, qv, t_phy, th_phy, rho, and level 2 (k = 1) of dz8w, qv
struct KPx {
  View3<const real> dz8w, qv3d, t3d, th3d, rho, landusef, soilcbot;
  View2<const real> psfc, gsw, glw, rainbl, emiss, mavail, sst, shdmin, shdmax, pblh, rmol, ust, imperv, canfra, vegfra;
  View2<real> xland, xice, albedo, snoalb, t2, q2, qsfc, psih, vegf_px, ra, rs, lai, hfx, qfx, lh, tsk, znt, canwat,
      grdflx, snowc, capg, snow, snowh, lai_px, wwlt_px, wfc_px, wsat_px, clay_px, csand_px, fmsand_px;
  View3<real> smois, tslb;
  View2<int> isltyp;
  const PxTables* tb;
  PxConst c;
  real dt, dtbl, dzs1, dzs2;
  int itimestep, smois_init, modis_veg, nx;

  CPPWRF_HD void operator()(int i, int j) const {
    const PxTables& t = *tb;
    const int kw = t.kwat - 1;
    auto lu = [&](int k) { return landusef(i, j, k); };
    // VEGELAND
    VegOut v{};
    real znt_ = znt(i, j), xland_ = real(0);
    vegeland(t, lu, vegfra(i, j), shdmax(i, j), imperv(i, j), canfra(i, j), znt_, xland_, v);
    xland(i, j) = xland_;
    real ifland = xland_;
    // the soil properties from the soil fractions
    SoilOut so{};
    real wg = smois(i, j, 0), w2 = smois(i, j, 1);
    real fwwlt, fwfc, fwsat, fclay, fcsand, ffmsand, fcgsat;
    bool water_carry = false;
    if (ifland < real(1.5)) {
      soilprop([&](int s) { return soilcbot(i, j, s); }, itimestep, mavail(i, j), smois_init, so, wg, w2);
      isltyp(i, j) = so.isti;
      fwwlt = so.wwlt; fwfc = so.wfc; fwsat = so.wsat; fclay = so.clay; fcsand = so.csand; ffmsand = so.fmsand;
      fcgsat = so.cgsat;
    } else {
      isltyp(i, j) = 14;  // STATSGO type for water
      fwwlt = real(0.1); fwfc = real(1.0); fwsat = real(1.0);
      fclay = real(0.0); fcsand = real(0.0); ffmsand = real(0.0);
      fcgsat = real(0);   // not read on water (the sea-ice branch sets it)
      water_carry = true;  // the other parameters are the last land point's
    }
    wwlt_px(i, j) = fwwlt;
    wfc_px(i, j) = fwfc;
    wsat_px(i, j) = fwsat;
    clay_px(i, j) = fclay * real(0.01);  // percent to fraction
    csand_px(i, j) = fcsand * real(0.01);
    fmsand_px(i, j) = ffmsand * real(0.01);
    // the inputs of SURFPX
    const real sfcprs = psfc(i, j) / real(1000.0);  // cb
    const real ta1 = t3d(i, j, 0), dens1 = rho(i, j, 0), qv1 = qv3d(i, j, 0), qv2 = qv3d(i, j, 1);
    const real zlvl = real(0.5) * dz8w(i, j, 0);
    const real zf1 = dz8w(i, j, 0);
    const real za2 = zf1 + real(0.5) * dz8w(i, j, 1);
    const real lwdn = glw(i, j), emissi = emiss(i, j);
    const real precip = c_max(real(1.0E-3) * rainbl(i, j) / dtbl, real(0.0));  // m/s
    real wr = real(1.0E-3) * canwat(i, j);  // mm to m
    const real theta1 = th3d(i, j, 0);
    const real snobs = snow(i, j);  // the snow stays the model's (no snow analysis)
    const real ust_ = ust(i, j);
    const real ustar = c_max(ust_, real(0.005));
    if (ifland >= real(1.5)) znt_ = czo * ust_ * ust_ / c.g + ozo;  // over water
    znt(i, j) = znt_;
    const real z0 = znt_;
    const real cpair = cpd * (real(1.0) + real(0.84) * qv1);  // J/(K kg)
    // the PX snow albedo from the land-use fractions, fractional snow area
    snoalb(i, j) = v.xsnoalb;
    real hc_snow, snow_fra, snow_ = snow(i, j), snowh_ = snowh(i, j), snowc_ = snowc(i, j), albedo_ = albedo(i, j);
    pxsnow(snobs, v.xsnup, v.xalb, v.xsnoalb, snow_, snowh_, snowc_, hc_snow, snow_fra, albedo_);
    (void)hc_snow;
    real b = so.b;
    // sea ice, and water colder than 270 K, become ice / snow
    if ((xice(i, j) >= real(0.5)) || (sst(i, j) <= real(270.0) && xland(i, j) >= real(1.50))) {
      xland(i, j) = real(1.0);
      ifland = real(1.0);
      znt(i, j) = real(0.001);
      wg = real(1.0);
      w2 = real(1.0);
      xice(i, j) = real(1.0);
      albedo_ = real(0.7);
      snowc_ = real(1.0);
      snow_fra = real(1.0);
      lai(i, j) = real(0.0);
      fcgsat = real(3.670);
      if (water_carry && !prev_land_b(t, landusef, soilcbot, i, j, nx, b)) raise_fatal(kFatalPxIceNoLand);
    }
    const real z0x = znt(i, j);
    (void)z0x;
    // LAI and vegetation fraction (the tables, with FSEAS of the root-zone temperature)
    const real t2i = tslb(i, j, 1);
    real fseas = c_max(real(1.0) - real(0.015625) * ipow<2>(real(290.0) - t2i), real(0.0));
    if (t2i >= real(290.0)) fseas = real(1.0);
    real laipx = v.xlaimn + fseas * (v.xlai - v.xlaimn);
    real vegfpx = v.xvegmn + fseas * (v.xveg - v.xvegmn);
    if (modis_veg == 1) {  // the MODIS LAI and VEGFRA (wrflowinp)
      const real vf = vegfra(i, j);
      if (vf > real(0.0)) laipx = lai(i, j) / (vf / real(100.0));  // LAI of the vegetated area
      else laipx = real(0.0);
      vegfpx = vf / real(100.0);
      if (lu(kw) < real(1.0)) vegfpx = vegfpx / (real(1.0) - lu(kw));  // land only
      else vegfpx = real(0.0);
    }
    laipx = c_min(laipx, real(8.0));
    laipx = c_max(laipx, real(0.0001));
    vegfpx = c_min(vegfpx, real(1.0));
    vegfpx = c_max(vegfpx, real(0.0001));
    if (ifland >= real(1.5)) {  // no vegetation over water
      vegfpx = real(0.0);
      laipx = real(0.0);
    }
    lai_px(i, j) = laipx;
    vegf_px(i, j) = vegfpx;
    const real soldn = gsw(i, j) / (real(1.0) - albedo_);  // downward shortwave
    const real isnow = snowc_;
    const real rmol_ = rmol(i, j);
    real molx;
    if (rmol_ > real(0.0)) molx = c_min(real(1) / rmol_, real(1000.0));
    else if (rmol_ < real(0.0)) molx = c_max(real(1) / rmol_, real(-1000.0));
    else molx = real(1000);
    const real zfunc = zf1 * ipow<2>(real(1.0) - zf1 / c_max(real(100.), pblh(i, j)));
    const real qst12 = c.karman * zfunc * (qv2 - qv1) / (za2 - zlvl);
    // the LSM sub-steps (dt <= 40 s)
    constexpr real dtpblx = real(40.0);
    const int ntsps = int(dt / (dtpblx + real(0.000001)) + real(1.0));
    const real dtpbl = dt / real(ntsps);
    real tg = tslb(i, j, 0), t2s = tslb(i, j, 1);
    real grdflx_ = grdflx(i, j), hfx_ = hfx(i, j), qfx_ = qfx(i, j), lh_ = lh(i, j), capg_ = capg(i, j),
         rs_ = rs(i, j), ra_ = ra(i, j), psih_ = psih(i, j), ta2 = t2(i, j), qa2 = q2(i, j);
    SurfIn s{};
    s.dtpbl = dtpbl; s.ifland = ifland; s.isnow = isnow; s.xice1 = xice(i, j); s.soldn = soldn; s.gsw = gsw(i, j);
    s.lwdn = lwdn; s.emissi = emissi; s.z1 = zlvl; s.mol = molx; s.znt = z0; s.ust = ustar; s.psurf = sfcprs;
    s.dens1 = dens1; s.qv1 = qv1; s.ta1 = ta1; s.theta1 = theta1; s.precip = precip; s.cpair = cpair;
    s.vegfrc = vegfpx; s.lai = laipx; s.imperv = imperv(i, j); s.rstmin = v.rstmin; s.snow_fra = snow_fra;
    s.wetfra = v.wetfra; s.wwlt = fwwlt; s.wfc = fwfc; s.wres = so.wres; s.cgsat = fcgsat; s.wsat = fwsat; s.b = b;
    s.c1sat = so.c1sat; s.c2r = so.c2r; s.as = so.as; s.jp = so.jp; s.c3 = so.c3; s.ds1 = dzs1; s.ds2 = dzs2;
    s.qst12 = qst12;
    for (int it = 1; it <= ntsps; ++it) {
      // saturation vapour pressure
      real es;
      if (tg <= c.svpt0) es = c.svp1 * libm::exp(real(22.514) - real(6.15E3) / tg);  // frozen ground (cb)
      else es = c.svp1 * libm::exp(c.svp2 * (tg - c.svpt0) / (tg - c.svp3));
      s.qss = es * real(0.622) / (sfcprs - es);
      // beta method (Lee and Pielke, JAM May 1992): BETAP is not read by SURFPX / QFLUX
      surfpx(c, s, grdflx_, hfx_, qfx_, lh_, capg_, rs_, ra_, psih_, tg, t2s, wg, w2, wr, ta2, qa2);
    }
    if (ifland >= real(1.5)) {
      tsk(i, j) = sst(i, j);  // open water: the sea surface temperature
      grdflx_ = real(0.0);
    } else {
      tsk(i, j) = tg;  // the 1 cm soil temperature
    }
    canwat(i, j) = wr * real(1000.);  // m to mm
    const real raw = ra_ + real(4.503) / ustar;
    qsfc(i, j) = qfx_ * raw / dens1 + qv1;
    tslb(i, j, 0) = tg; tslb(i, j, 1) = t2s; smois(i, j, 0) = wg; smois(i, j, 1) = w2;
    grdflx(i, j) = grdflx_; hfx(i, j) = hfx_; qfx(i, j) = qfx_; lh(i, j) = lh_; capg(i, j) = capg_; rs(i, j) = rs_;
    ra(i, j) = ra_; psih(i, j) = psih_; t2(i, j) = ta2; q2(i, j) = qa2;
    snow(i, j) = snow_; snowh(i, j) = snowh_; snowc(i, j) = snowc_; albedo(i, j) = albedo_;
  }
};

}  // namespace cppwrf::phys::pxlsm
