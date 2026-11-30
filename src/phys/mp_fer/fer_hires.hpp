// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The Ferrier-Aligo (HRW) microphysics, WRF v4.8.0 phys/module_mp_fer_hires.F (mp_physics = 5, FER_MP_HIRES):
// FER_HIRES -> EGCP01DRV -> EGCP01COLUMN (CONDENSE, DEPOSIT), one column per call of FerKernel. fer_hires_init's
// tables (ETAMPNEW_DATA.expanded_rain, GPVS) and constants are made on the host (fer_init); MY_GROWTH_RATES and the
// constants FER_HIRES recomputes from the time step (CIACW, CIACR, CRACW, BRAUT) by fer_step_params.
//
// What WRF's -r8 object (module_mp_fer_hires.o) calls: scalar exp, log, log10, pow and lround only (no libmvec), so
// every math call here is the scalar libm one. CONDENSE / DEPOSIT keep COND, DEP, SSAT, WCdum in
// Selected_Real_Kind(15) (double in both WRF builds). The diagnostics EGCP01COLUMN computes but EGCP01DRV drops
// (radar reflectivity, rain and snow numbers, the process rates, the PRINT_diag block and the WARN messages) are
// not ported: they change no state. GET_INDEXR is not called in WRF's version.
//
// C++ k = WRF k - 1 (bottom up); EGCP01DRV's column runs top down: L (1-based, 1 = top) is C++ level nz - L.
#include <cstdint>
#include <climits>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "core/libm.hpp"

namespace cppwrf::phys::fer {

static constexpr int kMaxLevels = 128;

// module_mp_fer_hires.F parameters (REAL: double in the -r8 build; gfortran folds them in double, operation by
// operation as written)
constexpr double CP = 1004.6, EPSQ = 1.E-12, GRAV = 9.806, RHOL = 1000., RD = 287.04, RV = 461.5, T0C = 273.15,
                 XLV = 2.5E6, XLF = 3.3358e+5, PI = 3.141592653589793;
constexpr double EPS = RD / RV, EPS1 = RV / RD - 1., EPSQ1 = 1.001 * EPSQ, RCP = 1. / CP, RCPRV = RCP / RV,
                 RGRAV = 1. / GRAV, RRHOL = 1. / RHOL, XLS = XLV + XLF, XLV1 = XLV / CP, XLF1 = XLF / CP,
                 XLS1 = XLS / CP, XLV2 = XLV * XLV / RV, XLS2 = XLS * XLS / RV, XLV3 = XLV * XLV * RCPRV,
                 XLS3 = XLS * XLS * RCPRV;
constexpr double CLIMIT = 10. * EPSQ, C1 = 1. / 3.;
constexpr double DMRmin = .05e-3, DMRmax = 1.0e-3, XMRmin = 1.e6 * DMRmin, XMRmax = 1.e6 * DMRmax;
constexpr double DMImin = .05e-3, DMImax = 1.e-3, XMImin = 1.e6 * DMImin, XMImax = 1.e6 * DMImax, XMIexp = .0536;
constexpr int MDImin = 50, MDImax = 1000, MDRmin = 50, MDRmax = 1000;  // INT(XMImin), ... (exactly 50 and 1000)
constexpr int INDEXRstrmax = 500, MY_T1 = 1, MY_T2 = 35, Nrime = 40, NX = 7501;
constexpr double XMIN = 180.0, XMAX = 330.0;
constexpr double RHgrd_in = 1., RHgrd_out = 0.975, P_RHgrd_out = 850.E2, T_ICE = -40., T_ICEK = T0C + T_ICE,
                 T_ICE_init = -12., NSI_max = 250.E3, NLImin = 1.E3, N0r0 = 8.E6, NCW = 250.E6;
constexpr int MAX_ITERATIONS = 10;
// EGCP01COLUMN's parameters
constexpr double TOLER = 5.E-7, C2 = 1. / 6., RHO0 = 1.194, Xratio = .025, BLEND = 1.;

// the lookup tables in one array (device memory): fer_hires_init's 11 rain / ice tables over the mean diameters
// 50 ... 1000 microns, VEL_RF(2:9, 0:Nrime) (column-major) and GPVS's TBPVS, TBPVS0
constexpr int kNd = 951;
enum : int {
  kVENTR1 = 0, kVENTR2 = kNd, kACCRR = 2 * kNd, kMASSR = 3 * kNd, kVRAIN = 4 * kNd, kRRATE = 5 * kNd,
  kVENTI1 = 6 * kNd, kVENTI2 = 7 * kNd, kACCRI = 8 * kNd, kMASSI = 9 * kNd, kVSNOWI = 10 * kNd,
  kVELRF = 11 * kNd, kTBPVS = kVELRF + 8 * (Nrime + 1), kTBPVS0 = kTBPVS + NX, kTableSize = kTBPVS0 + NX
};

// fer_hires_init's module values and the ones FER_HIRES recomputes from DT (fer_step_params)
struct FerParams {
  real abfr, cbfr, ciacw, ciacr, cracw, braut, araut, cn0r0, esw0, rfmax, rfmx1, arcw, rh_ngc, rh_ngt, rqhail,
      avhail, bvhail, qaut0, rqr_drmin, rqr_drmax, c1xpvs, c2xpvs, c1xpvs0, c2xpvs0;
  real my_growth[MY_T2];
};

// gfortran's INT(x) of a REAL on x86-64 (cvttsd2si): truncation, INT_MIN for NaN and out-of-range values (the
// device's conversion saturates)
CPPWRF_HD inline int fint(double x) {
  if (!(x > -2147483649.0 && x < 2147483648.0)) return INT_MIN;
  return static_cast<int>(x);
}

CPPWRF_HD inline int imin(int a, int b) { return a < b ? a : b; }
CPPWRF_HD inline int imax(int a, int b) { return a > b ? a : b; }
CPPWRF_HD inline int iabs(int a) { return a < 0 ? -a : a; }
// SQRT (correctly rounded on the host and the device)
template <class T>
CPPWRF_HD inline T fsqrt(T x) {
  using std::sqrt;
  return sqrt(x);
}

struct FerTab {
  const real* t;
  CPPWRF_HD real ventr1(int i) const { return t[kVENTR1 + i - MDRmin]; }
  CPPWRF_HD real ventr2(int i) const { return t[kVENTR2 + i - MDRmin]; }
  CPPWRF_HD real accrr(int i) const { return t[kACCRR + i - MDRmin]; }
  CPPWRF_HD real massr(int i) const { return t[kMASSR + i - MDRmin]; }
  CPPWRF_HD real vrain(int i) const { return t[kVRAIN + i - MDRmin]; }
  CPPWRF_HD real venti1(int i) const { return t[kVENTI1 + i - MDImin]; }
  CPPWRF_HD real venti2(int i) const { return t[kVENTI2 + i - MDImin]; }
  CPPWRF_HD real accri(int i) const { return t[kACCRI + i - MDImin]; }
  CPPWRF_HD real massi(int i) const { return t[kMASSI + i - MDImin]; }
  CPPWRF_HD real vsnowi(int i) const { return t[kVSNOWI + i - MDImin]; }
  CPPWRF_HD real vel_rf(int ixs, int irf) const { return t[kVELRF + (ixs - 2) + 8 * irf]; }
  // FPVS / FPVS0: linear interpolation in TBPVS / TBPVS0, Magnus-Tetens outside 180 ... 330 K
  CPPWRF_HD real fpvs(real T, const FerParams& c) const {
    if (T >= real(XMIN) && T <= real(XMAX)) {
      const real XJ = c_min(c_max(c.c1xpvs + c.c2xpvs * T, real(1.)), real(NX));
      const int JX = fint(c_min(XJ, real(NX - 1.)));
      const real* tb = t + kTBPVS - 1;
      return tb[JX] + (XJ - real(JX)) * (tb[JX + 1] - tb[JX]);
    } else if (T > real(XMAX)) {
      return real(0.61078) * libm::exp(real(17.2694) * (T - real(273.16)) / (T - real(35.86)));
    }
    return real(0.61078) * libm::exp(real(21.8746) * (T - real(273.16)) / (T - real(7.66)));
  }
  CPPWRF_HD real fpvs0(real T, const FerParams& c) const {
    if (T >= real(XMIN) && T <= real(XMAX)) {
      const real XJ1 = c_min(c_max(c.c1xpvs0 + c.c2xpvs0 * T, real(1.)), real(NX));
      const int JX1 = fint(c_min(XJ1, real(NX - 1.)));
      const real* tb = t + kTBPVS0 - 1;
      return tb[JX1] + (XJ1 - real(JX1)) * (tb[JX1 + 1] - tb[JX1]);
    }
    return real(0.61078) * libm::exp(real(17.2694) * (T - real(273.16)) / (T - real(35.86)));
  }
};

// EGCP01COLUMN's CONDENSE (Asai 1965): cloud water condensation (> 0) or evaporation (< 0)
CPPWRF_HD inline real condense(const FerTab& tb, const FerParams& c, real PP, real QW, real TK, real WV, real RHgrd) {
  constexpr double RHLIMIT = .001, RHLIMIT1 = -RHLIMIT;
  real Tdum = TK, WVdum = WV;
  double WCdum = QW;
  real ESW = c_min(real(1000.) * tb.fpvs0(Tdum, c), real(0.99) * PP);
  real WS = RHgrd * real(EPS) * ESW / (PP - ESW);
  real DWV = WVdum - WS;
  double SSAT = double(DWV / WS);
  real CONDENSE = 0;
  const real DWVinp = DWV;
  int NITER;
  for (NITER = 1; NITER <= MAX_ITERATIONS; ++NITER) {
    double COND = DWV / (real(1.) + real(XLV3) * WS / (Tdum * Tdum));
    COND = c_max(COND, -WCdum);
    Tdum = real(Tdum + real(XLV1) * COND);
    WVdum = real(WVdum - COND);
    WCdum = WCdum + COND;
    CONDENSE = real(CONDENSE + COND);
    ESW = c_min(real(1000.) * tb.fpvs0(Tdum, c), real(0.99) * PP);
    WS = RHgrd * real(EPS) * ESW / (PP - ESW);
    DWV = WVdum - WS;
    SSAT = double(DWV / WS);
    if (SSAT >= RHLIMIT1 && SSAT <= RHLIMIT) break;
    if (SSAT < RHLIMIT1 && WCdum <= EPSQ) break;
  }
  if (NITER > MAX_ITERATIONS) CONDENSE = DWVinp;  // WARN3: too many iterations
  return CONDENSE;
}

// EGCP01COLUMN's DEPOSIT: ice deposition (not sublimation), Tdum and WVdum updated (INTENT(INOUT))
CPPWRF_HD inline real deposit(const FerTab& tb, const FerParams& c, real PP, real& Tdum, real& WVdum, real RHgrd) {
  constexpr double RHLIMIT = .001, RHLIMIT1 = -RHLIMIT;
  real ESI = c_min(real(1000.) * tb.fpvs(Tdum, c), real(0.99) * PP);
  real WS = RHgrd * real(EPS) * ESI / (PP - ESI);
  real DWV = WVdum - WS;
  double SSAT = double(DWV / WS);
  real DEPOSIT = 0;
  const real DWVinp = DWV;
  int NITER;
  for (NITER = 1; NITER <= MAX_ITERATIONS; ++NITER) {
    double DEP = DWV / (real(1.) + real(XLS3) * WS / (Tdum * Tdum));
    Tdum = real(Tdum + real(XLS1) * DEP);
    WVdum = real(WVdum - DEP);
    DEPOSIT = real(DEPOSIT + DEP);
    ESI = c_min(real(1000.) * tb.fpvs(Tdum, c), real(0.99) * PP);
    WS = RHgrd * real(EPS) * ESI / (PP - ESI);
    DWV = WVdum - WS;
    SSAT = double(DWV / WS);
    if (SSAT >= RHLIMIT1 && SSAT <= RHLIMIT) break;
  }
  if (NITER > MAX_ITERATIONS) DEPOSIT = DWVinp;  // WARN2: too many iterations
  return DEPOSIT;
}

// EGCP01COLUMN for one column, top (index 0) to the surface (LSFC - 1): the state arrays in, updated; ARAIN, ASNOW
// the surface rain and snow (kg m-2)
CPPWRF_HD inline void egcp01column(const FerTab& tb, const FerParams& c, real& ARAIN, real& ASNOW, real DTPH,
                                   const real* RHC_col, int LSFC, const real* P_col, real* QI_col, real* QR_col,
                                   real* Q_col, real* QW_col, real* RimeF_col, real* T_col, const real* THICK_col,
                                   real* WC_col) {
  ARAIN = 0;
  real VRAIN1 = 0, VSNOW1 = 0;
  ASNOW = 0;
  int INDEXS0C = MDImin;
  real RHOX0C = real(22.5), TIMLT = 0;
  bool STRAT = false, DRZL = false;
  int INDEXRmin = MDRmin;  // set before any read in WRF's order (a clear level, T <= 0C or a reset)
  for (int L = 0; L < LSFC; ++L) {
    bool CLEAR;
    if (ARAIN > real(CLIMIT)) {
      CLEAR = false;
      VRAIN1 = 0;
    } else {
      CLEAR = true;
      ARAIN = 0;
    }
    if (ASNOW > real(CLIMIT)) {
      CLEAR = false;
      VSNOW1 = 0;
    } else {
      ASNOW = 0;
    }
    const real TK = T_col[L];
    const real TC = TK - real(T0C);
    const real PP = P_col[L];
    const real Q = Q_col[L];
    const real WV = Q / (real(1.) - Q);
    const real WC = WC_col[L];
    const real RHgrd = RHC_col[L];
    real ESW = c_min(real(1000.) * tb.fpvs0(TK, c), real(0.99) * PP);
    const real QSW = real(EPS) * ESW / (PP - ESW);
    real WS = QSW, QSI = QSW;
    if (TC < real(0.)) {
      const real ESI = c_min(real(1000.) * tb.fpvs(TK, c), real(0.99) * PP);
      QSI = real(EPS) * ESI / (PP - ESI);
      WS = QSI;
    }
    const real QSWgrd = RHgrd * QSW, QSIgrd = RHgrd * QSI, WSgrd = RHgrd * WS;
    if (WV > WSgrd || WC > real(EPSQ)) CLEAR = false;
    if (CLEAR) {
      STRAT = false;
      DRZL = false;
      INDEXRmin = MDRmin;
      TIMLT = 0;
      continue;
    }
    const real RHO = PP / (real(RD) * TK * (real(1.) + real(EPS1) * Q));
    const real RRHO = real(1.) / RHO;
    const real DTRHO = DTPH * RHO;
    const real BLDTRH = real(BLEND) * DTRHO;
    const real THICK = THICK_col[L];
    real ARAINnew = 0, ASNOWnew = 0;
    const real QI = QI_col[L];
    real QInew = 0;
    const real QR = QR_col[L];
    real QRnew = 0;
    const real QW = QW_col[L];
    real QWnew = 0;
    real PCOND = 0, PIDEP = 0, PINIT = 0, PIACW = 0, PIACWI = 0, PIACWR = 0, PIACR = 0, PICND = 0, PIEVP = 0,
         PIMLT = 0, PRAUT = 0, PRACW = 0, PREVP = 0, NSmICE = 0;
    int INDEXR = MDRmin, INDEXR1 = INDEXR, INDEXR2 = INDEXR;
    real N0r = 0;
    real DUM1 = c_min(TC, real(0.));
    real DUM = real(XMImax) * libm::exp(real(XMIexp) * DUM1);
    int INDEXS = imin(MDImax, imax(MDImin, fint(DUM)));
    real VCI = 0, VSNOW = 0, VRAIN2 = 0, RimeF1 = 1;
    const real TK2 = real(1.) / (TK * TK);
    const real TFACTOR = fsqrt(TK * TK * TK) / (TK + real(120.));
    const real DYNVIS = real(1.496E-6) * TFACTOR;
    const real THERM_COND = real(2.116E-3) * TFACTOR;
    const real DIFFUS = real(8.794E-5) * libm::pow(TK, real(1.81)) / PP;
    const real GAMMAS = c_min(real(1.5), libm::pow(real(1.E5) / PP, real(C1)));
    const real GAMMAR = libm::pow(real(RHO0) / RHO, real(.4));
    bool ICE_logical;
    real QLICE = 0, QTICE = 0;
    if (TC < real(0.) || QI > real(EPSQ) || ASNOW > real(CLIMIT)) {
      ICE_logical = true;
    } else {
      ICE_logical = false;
      QLICE = 0;
      QTICE = 0;
    }
    bool RAIN_logical = false;
    if (ARAIN > real(CLIMIT) || QR > real(EPSQ)) RAIN_logical = true;
    // set in the ice branch whenever a later statement reads them (WRF leaves them undefined otherwise)
    real NInuclei = 0, Rcw = 0, TOT_ICE = 0, PILOSS = 0, VEL_INC = GAMMAS, FLIMASS = 1, NLICE = 0;
    if (ICE_logical) {
      NInuclei = 0;
      NSmICE = 0;
      real QSmICE = 0;
      Rcw = 0;
      if (TC < real(0.)) {
        const real NSImax = c_max(real(NSI_max), real(0.1) * RHO * QI / tb.massi(MDImin));
        NInuclei = c_min(real(0.01) * libm::exp(real(-0.6) * TC), NSImax);
        NInuclei = c_min(real(5.) * libm::exp(real(-0.304) * TC), NInuclei);
        if (QI > real(EPSQ)) {
          DUM = RRHO * tb.massi(MDImin);
          NSmICE = c_min(QI / DUM, NInuclei);
          QSmICE = NSmICE * DUM;
        }
      }
      if (QI <= real(EPSQ) && ASNOW <= real(CLIMIT)) {
        TOT_ICE = 0;
        PILOSS = 0;
        RimeF1 = 1;
        VEL_INC = GAMMAS;
        VSNOW = 0;
        VSNOW1 = 0;
        VCI = 0;
        FLIMASS = 1;
        QLICE = 0;
        QTICE = 0;
        NLICE = 0;
      } else {
        TOT_ICE = THICK * QI + real(BLEND) * ASNOW;
        PILOSS = -TOT_ICE / THICK;
        const real QLgICE = c_max(QI - QSmICE, real(0.));
        VCI = GAMMAS * tb.vsnowi(MDImin);
        const int LBEF = imax(0, L - 1);
        RimeF1 = (RimeF_col[L] * THICK * QLgICE + RimeF_col[LBEF] * real(BLEND) * ASNOW) / TOT_ICE;
        if (RimeF1 > real(2.)) {
          const real DUM3 = c.rh_ngc * libm::pow(RHO * QLgICE, real(C1));
          const real DUM2 = c.rh_ngt * libm::pow(RHO * QLgICE, real(C1));
          if (RimeF1 >= real(10.)) {
            DUM = DUM3;
          } else if (RimeF1 >= real(5.)) {
            DUM = real(0.2) * (RimeF1 - real(5.));
            DUM = DUM3 * DUM + DUM2 * (real(1.) - DUM);
          } else {
            DUM1 = real(INDEXS);
            DUM = real(0.33333) * (RimeF1 - real(2.));
            DUM = DUM2 * DUM + DUM1 * (real(1.) - DUM);
          }
          INDEXS = imin(MDImax, imax(MDImin, fint(DUM)));
        }
        const real EMAIRI = THICK + BLDTRH * VSNOW1;
        QLICE = (THICK * QLgICE + real(BLEND) * ASNOW) / EMAIRI;
        const real RQLICE = RHO * QLICE;
        QTICE = QLICE + QSmICE;
        FLIMASS = QLICE / QTICE;
        for (int IPASS = 1; IPASS <= 2; ++IPASS) {
          DUM = real(1.E-6) * real(INDEXS);
          const real RFmx = c.rfmx1 * DUM * DUM * DUM / tb.massi(INDEXS);
          RimeF1 = c_min(RimeF1, RFmx);
          real VrimeF;
          if (RimeF1 <= real(1.)) {
            RimeF1 = 1;
            VrimeF = 1;
          } else {
            RimeF1 = c_min(RimeF1, c.rfmax);
            const int IXS = imax(2, imin(INDEXS / 100, 9));
            const real XRF = real(10.492) * libm::log(RimeF1);
            const int IXRF = imax(0, imin(fint(XRF), Nrime));
            if (IXRF >= Nrime) {
              VrimeF = tb.vel_rf(IXS, Nrime);
            } else {
              VrimeF = tb.vel_rf(IXS, IXRF) + (XRF - real(IXRF)) * (tb.vel_rf(IXS, IXRF + 1) - tb.vel_rf(IXS, IXRF));
            }
            VrimeF = c_max(real(1.), VrimeF);
          }
          VEL_INC = GAMMAS * VrimeF;
          VSNOW = VEL_INC * tb.vsnowi(INDEXS);
          if (RimeF1 >= real(5.) && INDEXS == MDImax && RQLICE > c.rqhail) {
            DUM = GAMMAS * c.avhail * libm::pow(RQLICE, c.bvhail);
            if (DUM > VSNOW) {
              VSNOW = DUM;
              VEL_INC = VSNOW / tb.vsnowi(INDEXS);
            }
          }
          const real XLIMASS = RimeF1 * tb.massi(INDEXS);
          NLICE = RQLICE / XLIMASS;
          if (IPASS >= 2 || (NLICE >= real(NLImin) && NLICE <= real(NSI_max))) break;
          NLICE = c_max(real(NLImin), c_min(real(NSI_max), NLICE));
          const real XLI = RQLICE / (NLICE * RimeF1);
          if (XLI <= tb.massi(MDImin)) {
            INDEXS = MDImin;
          } else if (XLI <= tb.massi(450)) {
            const real DLI = real(9.5885E5) * libm::pow(XLI, real(.42066));
            INDEXS = imin(MDImax, imax(MDImin, fint(DLI)));
          } else if (XLI < tb.massi(MDImax)) {
            const real DLI = real(3.9751E6) * libm::pow(XLI, real(.49870));
            INDEXS = imin(MDImax, imax(MDImin, fint(DLI)));
          } else {
            INDEXS = MDImax;
          }
        }
      }
    }
    if (TC <= real(0.)) {
      STRAT = false;
      INDEXRmin = MDRmin;
      TIMLT = 0;
      INDEXS0C = INDEXS;
      RHOX0C = real(22.5) * c_max(real(1.), c_min(RimeF1, real(40.)));
    } else {
      if (!RAIN_logical) {
        STRAT = false;
        INDEXRmin = MDRmin;
        if (!ICE_logical) TIMLT = 0;
      } else {
        if (TIMLT > real(EPSQ) && RHOX0C <= real(225.)) {
          STRAT = true;
        } else {
          STRAT = false;
          INDEXRmin = MDRmin;
        }
        if (STRAT && INDEXRmin <= MDRmin) {
          INDEXRmin = fint(real(INDEXS0C) * libm::pow(real(0.001) * RHOX0C, real(C1)));
          INDEXRmin = imax(MDRmin, imin(INDEXRmin, INDEXRstrmax));
        }
      }
    }
    if (STRAT || TIMLT > real(EPSQ)) DRZL = false;
    else DRZL = true;
    // cloud water autoconversion to rain (PRAUT) and collection by precipitation ice (PIACW)
    if (QW > real(EPSQ) && TC >= real(T_ICE)) {
      real DUM2 = RHO * QW;
      if (DUM2 > c.qaut0) {
        DUM2 = DUM2 * DUM2;
        DUM = c.braut * DUM2 * QW;
        DUM1 = c.araut * DUM2;
        PRAUT = c_min(QW, DUM * (real(1.) - libm::exp(-DUM1 * DUM1)));
      }
      if (QLICE > real(EPSQ)) {
        const real FWS = c_min(real(1.), c.ciacw * VEL_INC * NLICE * tb.accri(INDEXS));
        PIACW = FWS * QW;
        if (TC < real(0.)) {
          PIACWI = PIACW;
          Rcw = c.arcw * libm::pow(DUM2, real(C1));
        }
      }
    }
    // homogeneous freezing of cloud water and ice deposition (with ice initiation PINIT)
    if (TC < real(T_ICE) && (WV > QSWgrd || QW > real(EPSQ))) {
      PIACW = QW;
      PIACWI = PIACW;
      Rcw = 0;
      real DUMT = TK + real(XLF1) * PIACW;
      real DUMV = WV;
      DUM = c_min(real(1000.) * tb.fpvs(DUMT, c), real(0.99) * PP);
      DUM = RHgrd * real(EPS) * DUM / (PP - DUM);
      if (DUMV > DUM) PIDEP = deposit(tb, c, PP, DUMT, DUMV, RHgrd);
    } else if (TC < real(0.)) {
      const real DENOMI = real(1.) + real(XLS3) * QSI * TK2;
      const real DWVi = WV - QSIgrd;
      const real PIDEP_max = c_max(DWVi / DENOMI, PILOSS);
      real DIDEP = 0;
      if (QTICE > real(0.)) {
        const real ABI = real(1.) / (RHO * real(XLS2) * QSI * TK2 / THERM_COND + real(1.) / DIFFUS);
        DUM = libm::pow(RHO / (DIFFUS * DIFFUS * DYNVIS), real(C2));
        real SFACTOR = fsqrt(GAMMAS) * DUM;
        const real VENTIS = (tb.venti1(MDImin) + SFACTOR * tb.venti2(MDImin)) * NSmICE;
        SFACTOR = fsqrt(VEL_INC) * DUM;
        const real VENTIL = (tb.venti1(INDEXS) + SFACTOR * tb.venti2(INDEXS)) * NLICE;
        DIDEP = ABI * (VENTIL + VENTIS) * DTPH;
      }
      if (WV > QSWgrd && TC < real(T_ICE_init) && NSmICE < NInuclei) {
        const int INDEX_MY = imax(MY_T1, imin(fint(real(.5) - TC), MY_T2));
        DUM = c_max(NInuclei - NSmICE, real(0.));
        PINIT = c_max(DUM * c.my_growth[INDEX_MY - 1] * RRHO, real(0.));
      }
      if (DWVi > real(0.)) PIDEP = c_min(DWVi * DIDEP + PINIT, PIDEP_max);
      else if (DWVi < real(0.)) PIDEP = c_max(DWVi * DIDEP, PIDEP_max);
    }
    // cloud water condensation
    if (TC >= real(T_ICE) && (QW > real(EPSQ) || WV > QSWgrd)) {
      DUM1 = QW - PIACWI;
      const real DUM2 = TK + real(XLS1) * PIDEP + real(XLF1) * PIACWI;
      const real DUM3 = WV - PIDEP;
      PCOND = condense(tb, c, PP, DUM1, DUM2, DUM3, RHgrd);
    }
    // a crude Schumann-Ludlam limit on the freezing of accreted rime
    real TCC = TC + real(XLV1) * PCOND + real(XLS1) * PIDEP + real(XLF1) * PIACWI;
    if (TCC > real(0.)) {
      PIACWI = 0;
      Rcw = 0;
      PIDEP = 0;
      TCC = TC + real(XLV1) * PCOND;
    }
    // melting and evaporation / condensation of melting ice
    if (TC > real(0.) && TCC > real(0.) && ICE_logical) {
      const real SFACTOR = fsqrt(VEL_INC) * libm::pow(RHO / (DIFFUS * DIFFUS * DYNVIS), real(C2));
      const real VENTIL = NLICE * (tb.venti1(INDEXS) + SFACTOR * tb.venti2(INDEXS));
      const real AIEVP = VENTIL * DIFFUS * DTPH;
      real DIEVP;
      if (AIEVP < real(Xratio)) DIEVP = AIEVP;
      else DIEVP = real(1.) - libm::exp(-AIEVP);
      const real QSW0 = real(EPS) * c.esw0 / (PP - c.esw0);
      const real DWV0 = c_min(WV, QSW) - QSW0;
      DUM = QW + PCOND;
      if (WV < QSW && DUM <= real(EPSQ)) {
        DUM = DWV0 * DIEVP;
        PIEVP = c_max(c_min(DUM, real(0.)), PILOSS);
        PICND = c_max(DUM, real(0.));
      }
      PIMLT = THERM_COND * TCC * VENTIL * RRHO * DTPH / real(XLF);
      DUM1 = c_max((TCC + real(XLV1) * PIEVP) / real(XLF1), real(0.));
      PIMLT = c_min(PIMLT, DUM1);
      DUM = PIEVP - PIMLT;
      if (DUM < PILOSS) {
        DUM1 = PILOSS / DUM;
        PIMLT = PIMLT * DUM1;
        PIEVP = PIEVP * DUM1;
      }
    }
    // rain
    real TOT_RAIN = 0, QTRAIN = 0, PRLOSS = 0, RQR = 0;
    if (RAIN_logical) {
      TOT_RAIN = THICK * QR + real(BLEND) * ARAIN;
      PRLOSS = -TOT_RAIN / THICK;
      QTRAIN = TOT_RAIN / (THICK + BLDTRH * VRAIN1);
      RQR = RHO * QTRAIN;
      if (STRAT && RQR > real(1.E-3)) STRAT = false;
      if (DRZL && PIMLT > real(EPSQ)) DRZL = false;
      if (RQR <= c.rqr_drmin) {
        INDEXR = MDRmin;
        N0r = RQR / tb.massr(INDEXR);
      } else if (DRZL) {
        DUM = c_max(real(1.0), real(0.5E-3) / RQR);
        N0r = c_min(real(1.E9), real(N0r0) * DUM * fsqrt(DUM));
        DUM1 = RQR / (real(PI * RHOL) * N0r);
        DUM = real(1.E6) * fsqrt(fsqrt(DUM1));
        INDEXR = fint(c_max(real(XMRmin), c_min(DUM, real(XMRmax))));
        N0r = RQR / tb.massr(INDEXR);
      } else if (RQR >= c.rqr_drmax) {
        INDEXR = MDRmax;
        N0r = RQR / tb.massr(INDEXR);
      } else {
        N0r = real(N0r0);
        DUM = c.cn0r0 * fsqrt(fsqrt(RQR));
        INDEXR = fint(c_max(real(XMRmin), c_min(DUM, real(XMRmax))));
        if (STRAT && INDEXR < INDEXRmin) {
          INDEXR = INDEXRmin;
          N0r = RQR / tb.massr(INDEXR);
        }
      }
      VRAIN2 = GAMMAR * tb.vrain(INDEXR);
      if (TC < real(T_ICE)) {
        PIACR = -PRLOSS;
      } else {
        const real DWVr = WV - PCOND - QSW;
        DUM = QW + PCOND;
        if (DWVr < real(0.) && DUM <= real(EPSQ)) {
          const real RFACTOR = fsqrt(GAMMAR) * libm::pow(RHO / (DIFFUS * DIFFUS * DYNVIS), real(C2));
          const real ABW = real(1.) / (RHO * real(XLV2) * QSW * TK2 / THERM_COND + real(1.) / DIFFUS);
          const real VENTR = N0r * (tb.ventr1(INDEXR) + RFACTOR * tb.ventr2(INDEXR));
          const real CREVP = ABW * VENTR * DTPH;
          PREVP = c_max(DWVr * CREVP, PRLOSS);
        } else if (QW > real(EPSQ)) {
          const real FWR = c.cracw * GAMMAR * N0r * tb.accrr(INDEXR);
          PRACW = c_min(real(1.), FWR) * QW;
        }
        if (ICE_logical && TC < real(0.) && TCC < real(0.)) {
          // Biggs (1953) heterogeneous freezing; collisions with large ice
          DUM = real(.001) * real(INDEXR);
          DUM = (libm::exp(c.abfr * TC) - real(1.)) * DUM * DUM * DUM * DUM * DUM * DUM * DUM;
          PIACR = c_min(c.cbfr * N0r * RRHO * DUM, QTRAIN);
          if (QLICE > real(EPSQ)) {
            DUM = GAMMAR * tb.vrain(INDEXR);
            DUM1 = DUM - VSNOW;
            const real DUM2 = fsqrt(DUM1 * DUM1 + real(.04) * DUM * VSNOW);
            DUM1 = real(5.E-12) * real(INDEXR) * real(INDEXR) + real(2.E-12) * real(INDEXR) * real(INDEXS) +
                   real(.5E-12) * real(INDEXS) * real(INDEXS);
            const real FIR = c_min(real(1.), c.ciacr * NLICE * DUM1 * DUM2);
            PIACR = c_min(PIACR + FIR * QTRAIN, QTRAIN);
          }
          DUM = PREVP - PIACR;
          if (DUM < PRLOSS) {
            DUM1 = PRLOSS / DUM;
            PREVP = DUM1 * PREVP;
            PIACR = DUM1 * PIACR;
          }
        }
      }
    }
    INDEXR1 = INDEXR;
    // budget: limit the sinks of cloud water
    DUM1 = PIACW + PRAUT + PRACW - c_min(PCOND, real(0.));
    if (DUM1 > QW) {
      DUM = QW / DUM1;
      PIACW = DUM * PIACW;
      PIACWI = DUM * PIACWI;
      PRAUT = DUM * PRAUT;
      PRACW = DUM * PRACW;
      if (PCOND < real(0.)) PCOND = DUM * PCOND;
    }
    PIACWR = PIACW - PIACWI;
    const real DELW = PCOND - PIACW - PRAUT - PRACW;
    QWnew = QW + DELW;
    if (QWnew <= real(EPSQ)) QWnew = 0;
    if (QW > real(0.) && QWnew != real(0.)) {
      DUM = QWnew / QW;
      if (DUM < real(TOLER)) QWnew = 0;
    }
    const real DELT = real(XLV1) * (PCOND + PIEVP + PICND + PREVP) + real(XLS1) * PIDEP +
                      real(XLF1) * (PIACWI + PIACR - PIMLT);
    const real Tnew = TK + DELT;
    const real DELV = -PCOND - PIDEP - PIEVP - PICND - PREVP;
    const real WVnew = WV + DELV;
    // ice
    real RimeF = 1;
    if (ICE_logical) {
      const real DELI = PIDEP + PIEVP + PIACWI + PIACR - PIMLT;
      real TOT_ICEnew = TOT_ICE + THICK * DELI;
      if (TOT_ICE > real(0.) && TOT_ICEnew != real(0.)) {
        DUM = TOT_ICEnew / TOT_ICE;
        if (DUM < real(TOLER)) TOT_ICEnew = 0;
      }
      if (TOT_ICEnew <= real(CLIMIT)) {
        TOT_ICEnew = 0;
        RimeF = 1;
        QInew = 0;
        ASNOWnew = 0;
      } else {
        real PSDEP;
        if (PINIT <= real(EPSQ)) PSDEP = c_max(PIDEP, real(0.));
        else PSDEP = 0;
        const real DELS = PIACWI + PIACR + PSDEP;
        if (DELS <= real(EPSQ) || Tnew >= real(T0C)) {
          RimeF = RimeF1;
        } else {
          DUM = real(1.E-6) * real(INDEXS);
          DUM1 = DUM * DUM * DUM / tb.massi(INDEXS);
          const real RFmx = c.rfmx1 * DUM1;
          real RFrime;
          if (PIACWI > real(0.) && Rcw > real(0.)) {
            DUM = -Rcw * VSNOW / c_min(real(-0.5), TC);
            DUM = c_min(real(12.14), c_max(real(0.275), DUM));
            DUM = real(300.) * libm::pow(DUM, real(0.44));
            DUM = c_min(real(900.), c_max(real(170.), DUM));
            RFrime = real(PI) * DUM * DUM1;
          } else {
            RFrime = 1;
          }
          const real RFnew = (PSDEP + RFrime * PIACWI + RFmx * PIACR) / DELS;
          const real DUM2 = TOT_ICE + THICK * DELS;
          const real DUM3 = RimeF1 * TOT_ICE + RFnew * THICK * DELS;
          if (DUM2 <= real(CLIMIT)) RimeF = RimeF1;
          else RimeF = c_min(c_max(real(1.), DUM3 / DUM2), RFmx);
        }
        DUM1 = BLDTRH * (FLIMASS * VSNOW + (real(1.) - FLIMASS) * VCI);
        QInew = TOT_ICEnew / (THICK + DUM1);
        if (QInew <= real(EPSQ)) QInew = 0;
        if (QI > real(0.) && QInew != real(0.)) {
          DUM = QInew / QI;
          if (DUM < real(TOLER)) QInew = 0;
        }
        ASNOWnew = QInew * DUM1;
        if (ASNOW > real(0.) && ASNOWnew != real(0.)) {
          DUM = ASNOWnew / ASNOW;
          if (DUM < real(TOLER)) ASNOWnew = 0;
        }
      }
    }
    // rain
    TIMLT = TIMLT + PIMLT * THICK;
    const real DELR = PRAUT + PRACW + PIACWR - PIACR + PIMLT + PREVP + PICND;
    real TOT_RAINnew = TOT_RAIN + THICK * DELR;
    if (TOT_RAIN > real(0.) && TOT_RAINnew != real(0.)) {
      DUM = TOT_RAINnew / TOT_RAIN;
      if (DUM < real(TOLER)) TOT_RAINnew = 0;
    }
    if (TOT_RAINnew <= real(CLIMIT)) {
      TOT_RAINnew = 0;
      VRAIN2 = 0;
      QRnew = 0;
      ARAINnew = 0;
    } else {
      QRnew = TOT_RAINnew / (THICK + BLDTRH * VRAIN2);
      real RQRnew = RHO * QRnew;
      if (STRAT && RQRnew > real(1.E-3)) STRAT = false;
      if (DRZL && TIMLT > real(EPSQ)) DRZL = false;
      INDEXR2 = INDEXR1;
      for (int IPASS = 1; IPASS <= 3; ++IPASS) {
        if (RQRnew <= c.rqr_drmin) {
          INDEXR = MDRmin;
          N0r = RQRnew / tb.massr(INDEXR);
        } else if (DRZL) {
          DUM = c_max(real(1.0), real(0.5E-3) / RQRnew);
          N0r = c_min(real(1.E9), real(N0r0) * DUM * fsqrt(DUM));
          DUM1 = RQRnew / (real(PI * RHOL) * N0r);
          DUM = real(1.E6) * fsqrt(fsqrt(DUM1));
          INDEXR = fint(c_max(real(XMRmin), c_min(DUM, real(XMRmax))));
          N0r = RQRnew / tb.massr(INDEXR);
        } else if (RQRnew >= c.rqr_drmax) {
          INDEXR = MDRmax;
          N0r = RQRnew / tb.massr(INDEXR);
        } else {
          N0r = real(N0r0);
          DUM = c.cn0r0 * fsqrt(fsqrt(RQRnew));
          INDEXR = fint(c_max(real(XMRmin), c_min(DUM, real(XMRmax))));
          if (STRAT && INDEXR < INDEXRmin) {
            INDEXR = INDEXRmin;
            N0r = RQRnew / tb.massr(INDEXR);
          }
        }
        VRAIN2 = GAMMAR * tb.vrain(INDEXR);
        QRnew = TOT_RAINnew / (THICK + BLDTRH * VRAIN2);
        RQRnew = RHO * QRnew;
        const int IDR = iabs(INDEXR - INDEXR2);
        INDEXR2 = INDEXR;
        if (IDR <= 5) break;
      }
      if (QRnew <= real(EPSQ)) QRnew = 0;
      if (QR > real(0.) && QRnew != real(0.)) {
        DUM = QRnew / QR;
        if (DUM < real(TOLER)) QRnew = 0;
      }
      ARAINnew = BLDTRH * VRAIN2 * QRnew;
      if (ARAIN > real(0.) && ARAINnew != real(0.)) {
        DUM = ARAINnew / ARAIN;
        if (DUM < real(TOLER)) ARAINnew = 0;
      }
    }
    const real WCnew = QWnew + QRnew + QInew;
    T_col[L] = Tnew;
    Q_col[L] = c_max(real(EPSQ), WVnew / (real(1.) + WVnew));
    WC_col[L] = c_max(real(EPSQ), WCnew);
    QI_col[L] = c_max(real(EPSQ), QInew);
    QR_col[L] = c_max(real(EPSQ), QRnew);
    QW_col[L] = c_max(real(EPSQ), QWnew);
    RimeF_col[L] = RimeF;
    ASNOW = ASNOWnew;
    VSNOW1 = VSNOW;
    ARAIN = ARAINnew;
    VRAIN1 = VRAIN2;
  }
}

// FER_HIRES for one column (i, j): the conversions to temperature and specific humidity, QT and the fractions F_ICE,
// F_RAIN from QC, QR, QI, EGCP01DRV (GID: grid%id, RHgrd_out = 0.975 above 850 hPa on domain 1), the split of the
// total condensate back into QC, QR, QI, the rain accumulation (RAINNC, RAINNCV; mm) and SR
template <int NL>
struct FerKernel {
  FerParams c;
  FerTab tb;
  real dt;
  int nz, gid;
  View3<real> th, qv, qc, qr, qi, qt, f_ice, f_rain, f_rimef;
  View3<const real> rho, pii, p, dz8w;
  View2<real> rainnc, rainncv, sr;
  CPPWRF_HD void operator()(int i, int j) const {
    real t_phy[NL];
    for (int k = 0; k < nz; ++k) {
      t_phy[k] = th(i, j, k) * pii(i, j, k);
      qv(i, j, k) = qv(i, j, k) / (real(1.) + qv(i, j, k));  // specific humidity
    }
    for (int k = 0; k < nz; ++k) {  // 6/11/2010: QT, F_ice, F_rain
      const real QC = qc(i, j, k), QR = qr(i, j, k), QI = qi(i, j, k);
      const real QT = QC + QR + QI;
      qt(i, j, k) = QT;
      if (QI <= real(EPSQ)) {
        f_ice(i, j, k) = 0;
        f_rimef(i, j, k) = 1;
        if (t_phy[k] < real(T_ICEK)) f_ice(i, j, k) = 1;
      } else {
        f_ice(i, j, k) = c_max(c_min(real(1.), QI / QT), real(0.));
      }
      if (QR <= real(EPSQ)) f_rain(i, j, k) = 0;
      else f_rain(i, j, k) = QR / (QR + QC);
    }
    // EGCP01DRV: the column top down (L = 0 is C++ level nz - 1)
    real P_col[NL], Q_col[NL], T_col[NL], QV_col[NL], WC_col[NL], RimeF_col[NL], QI_col[NL], QR_col[NL],
        QW_col[NL], THICK_col[NL], RHC_col[NL], CWM[NL], F_ice[NL], F_rain[NL], F_RimeF[NL];
    const int LSFC = nz;  // LMH = KTE - LOWLYR + 1, LOWLYR = 1
    for (int L = 0; L < nz; ++L) {
      const int k = nz - 1 - L;
      CWM[L] = qt(i, j, k);
      T_col[L] = t_phy[k];
      Q_col[L] = qv(i, j, k);
      P_col[L] = p(i, j, k);
      F_ice[L] = f_ice(i, j, k);
      F_rain[L] = f_rain(i, j, k);
      F_RimeF[L] = f_rimef(i, j, k);
      THICK_col[L] = rho(i, j, k) * real(GRAV) * dz8w(i, j, k) * real(RGRAV);  // DPCOL * RGRAV
    }
    if (CWM[0] <= real(EPSQ)) CWM[0] = real(EPSQ);
    F_ice[0] = 1;
    F_rain[0] = 0;
    F_RimeF[0] = 1;
    for (int L = 0; L < LSFC; ++L) {
      const real TC = T_col[L] - real(T0C);
      QV_col[L] = c_max(real(EPSQ), Q_col[L]);
      if (CWM[L] <= real(EPSQ1)) {
        WC_col[L] = 0;
        F_ice[L] = TC < real(T_ICE) ? real(1.) : real(0.);
        F_rain[L] = 0;
        F_RimeF[L] = 1;
      } else {
        WC_col[L] = CWM[L];
      }
      const real WC = WC_col[L];
      real QI = 0, QR = 0, QW = 0;
      const real Fice = F_ice[L], Frain = F_rain[L];
      if (Fice >= real(1.)) {
        QI = WC;
      } else if (Fice <= real(0.)) {
        QW = WC;
      } else {
        QI = Fice * WC;
        QW = WC - QI;
      }
      if (QW > real(0.) && Frain > real(0.)) {
        if (Frain >= real(1.)) {
          QR = QW;
          QW = 0;
        } else {
          QR = Frain * QW;
          QW = QW - QR;
        }
      }
      if (QI <= real(0.)) F_RimeF[L] = 1;
      RimeF_col[L] = F_RimeF[L];
      QI_col[L] = QI;
      QR_col[L] = QR;
      QW_col[L] = QW;
      RHC_col[L] = gid == 1 && P_col[L] < real(P_RHgrd_out) ? real(RHgrd_out) : real(RHgrd_in);
    }
    real ARAIN, ASNOW;
    egcp01column(tb, c, ARAIN, ASNOW, dt, RHC_col, LSFC, P_col, QI_col, QR_col, QV_col, QW_col, RimeF_col, T_col,
                 THICK_col, WC_col);
    for (int L = 0; L < LSFC; ++L) {  // the storage arrays and the fractions
      const int k = nz - 1 - L;
      t_phy[k] = T_col[L];
      qv(i, j, k) = QV_col[L];
      qt(i, j, k) = WC_col[L];
      if (QI_col[L] <= real(EPSQ)) {
        f_ice(i, j, k) = 0;
        if (T_col[L] < real(T_ICEK)) f_ice(i, j, k) = 1;
        f_rimef(i, j, k) = 1;
      } else {
        f_ice(i, j, k) = c_max(c_min(real(1.), QI_col[L] / WC_col[L]), real(0.));
        f_rimef(i, j, k) = c_max(real(1.), RimeF_col[L]);
      }
      real DUM;
      if (QR_col[L] <= real(EPSQ)) DUM = 0;
      else DUM = QR_col[L] / (QR_col[L] + QW_col[L]);
      f_rain(i, j, k) = DUM;
    }
    const real APREC = (ARAIN + ASNOW) * real(RRHOL);  // surface precipitation (m)
    if (APREC < real(1.E-8)) sr(i, j) = 0;
    else sr(i, j) = real(RRHOL) * ASNOW / APREC;
    // FER_HIRES: back to theta and mixing ratio, QT split into QC, QR, QI
    for (int k = 0; k < nz; ++k) {
      th(i, j, k) = t_phy[k] / pii(i, j, k);
      qv(i, j, k) = qv(i, j, k) / (real(1.) - qv(i, j, k));
      const real WC = qt(i, j, k);
      real QI = 0, QR = 0, QC = 0;
      const real fi = f_ice(i, j, k), fr = f_rain(i, j, k);
      if (fi >= real(1.)) {
        QI = WC;
      } else if (fi <= real(0.)) {
        QC = WC;
      } else {
        QI = fi * WC;
        QC = WC - QI;
      }
      if (QC > real(0.) && fr > real(0.)) {
        if (fr >= real(1.)) {
          QR = QC;
          QC = 0;
        } else {
          QR = fr * QC;
          QC = QC - QR;
        }
      }
      qi(i, j, k) = QI;
      qr(i, j, k) = QR;
      qc(i, j, k) = QC;
    }
    rainnc(i, j) = APREC * real(1000.) + rainnc(i, j);
    rainncv(i, j) = APREC * real(1000.);
  }
};

// ---- host set-up (fer_hires_init) ----

// FPVSX / FPVSX0: saturation vapour pressure (kPa) over ice (T < TTP) / water
inline double fpvsx(double T, bool ice) {
  constexpr double TTP = 2.7316E+2, HVAP = 2.5000E+6, PSAT = 6.1078E+2, CLIQ = 4.1855E+3, CVAP = 1.8460E+3,
                   CICE = 2.1060E+3, HSUB = 2.8340E+6;
  constexpr double PSATK = PSAT * 1.E-3, DLDT = CVAP - CLIQ, XA = -DLDT / RV, XB = XA + HVAP / (RV * TTP);
  constexpr double DLDTI = CVAP - CICE, XAI = -DLDTI / RV, XBI = XAI + HSUB / (RV * TTP);
  const double TR = TTP / T;
  if (!ice || T >= TTP) return PSATK * libm::pow(TR, XA) * libm::exp(XB * (1. - TR));
  return PSATK * libm::pow(TR, XAI) * libm::exp(XBI * (1. - TR));
}

struct FerHost {
  std::vector<real> tab;  // kTableSize values
  FerParams c;            // fer_hires_init's values (the step's: fer_step_params)
  double beta6 = 0, pi_e = 0;
};

// ETAMPNEW_DATA.expanded_rain: Fortran unformatted, big-endian, 4-byte record markers; records of REAL*4 (WRF's
// default file) or REAL*8 (the _DBL file, the same values widened): 11 tables of 951 values and VEL_RF (8 x 41)
inline std::string read_etampnew(const std::string& path, std::vector<double>& out) {
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) return "cannot open " + path;
  std::vector<unsigned char> b;
  unsigned char buf[65536];
  std::size_t n;
  while ((n = std::fread(buf, 1, sizeof buf, f)) > 0) b.insert(b.end(), buf, buf + n);
  std::fclose(f);
  auto be32 = [&](std::size_t p) {
    return std::uint32_t(b[p]) << 24 | std::uint32_t(b[p + 1]) << 16 | std::uint32_t(b[p + 2]) << 8 | b[p + 3];
  };
  out.clear();
  std::size_t p = 0;
  const int want[12] = {kNd, kNd, kNd, kNd, kNd, kNd, kNd, kNd, kNd, kNd, kNd, 8 * (Nrime + 1)};
  for (int r = 0; r < 12; ++r) {
    if (p + 4 > b.size()) return path + ": record " + std::to_string(r + 1) + " missing";
    const std::uint32_t len = be32(p);
    const std::size_t esz = len == std::uint32_t(want[r]) * 4 ? 4 : len == std::uint32_t(want[r]) * 8 ? 8 : 0;
    if (esz == 0 || p + 8 + len > b.size() || be32(p + 4 + len) != len)
      return path + ": record " + std::to_string(r + 1) + " is not " + std::to_string(want[r]) +
             " big-endian REAL*4 or REAL*8 values (ETAMPNEW_DATA.expanded_rain or its _DBL version)";
    for (int v = 0; v < want[r]; ++v) {
      const std::size_t q = p + 4 + std::size_t(v) * esz;
      if (esz == 4) {
        const std::uint32_t u = be32(q);
        float x;
        std::memcpy(&x, &u, 4);
        out.push_back(double(x));
      } else {
        const std::uint64_t u = std::uint64_t(be32(q)) << 32 | be32(q + 4);
        double x;
        std::memcpy(&x, &u, 8);
        out.push_back(x);
      }
    }
    p += 8 + len;
  }
  return "";
}

// fer_hires_init (GSMDT = 0: DTPH = DT): the tables, GPVS and the module constants
inline FerHost fer_init(const std::string& table_path, double dt) {
  FerHost h;
  std::vector<double> t;
  const std::string err = read_etampnew(table_path, t);
  if (!err.empty()) throw std::runtime_error("mp_physics = 5 (Ferrier-Aligo): " + err);
  std::vector<double> d(kTableSize);
  for (std::size_t n = 0; n < t.size(); ++n) d[n] = t[n];
  // GPVS
  const double XINC = (XMAX - XMIN) / double(NX - 1);
  const double c1x = 1. - XMIN / XINC, c2x = 1. / XINC;
  for (int jx = 1; jx <= NX; ++jx) {
    const double X = XMIN + double(jx - 1) * XINC;
    d[kTBPVS + jx - 1] = fpvsx(X, true);
    d[kTBPVS0 + jx - 1] = fpvsx(X, false);
  }
  h.tab.assign(d.begin(), d.end());
  FerParams& c = h.c;
  std::memset(&c, 0, sizeof c);
  c.c1xpvs = real(c1x); c.c2xpvs = real(c2x); c.c1xpvs0 = real(c1x); c.c2xpvs0 = real(c2x);
  const double DTPH = dt;  // NINT(MAX(GSMDT*60, DT)/DT)*DT with GSMDT = 0 (start_em's MPDT)
  const double PI_E = libm::acos(-1.);
  h.pi_e = PI_E;
  const double ABFR = -0.66, BBFR = 100.;
  c.abfr = real(ABFR);
  c.cbfr = real(20. * PI_E * PI_E * BBFR * RHOL * 1.E-21 * DTPH);
  auto massr = [&](int i) { return d[kMASSR + i - MDRmin]; };
  c.rqr_drmin = real(N0r0 * massr(MDRmin));
  c.rqr_drmax = real(N0r0 * massr(MDRmax));
  const double C_N0r0 = PI_E * RHOL * N0r0;
  c.cn0r0 = real(1.E6 / fsqrt(fsqrt(C_N0r0)));
  {  // ESW0 = 1000*FPVS0(T0C) on the table just made
    FerTab tb{h.tab.data()};
    c.esw0 = real(1000. * double(tb.fpvs0(real(T0C), c)));
  }
  c.rfmax = real(libm::pow(1.1, double(Nrime)));
  c.rfmx1 = real(PI * 900.);
  const double RDIS = 0.5;
  h.beta6 = ((1. + 3. * RDIS * RDIS) * (1. + 4. * RDIS * RDIS) * (1. + 5. * RDIS * RDIS) /
             ((1. + RDIS * RDIS) * (1. + 2. * RDIS * RDIS)));
  c.araut = real(1.03e19 / (NCW * fsqrt(NCW)));
  c.qaut0 = real(PI * RHOL * NCW * libm::pow(20.E-6, 3.) / 6.);
  c.arcw = real(1.E6 * libm::pow(0.75 / (PI * NCW * RHOL), C1));
  double RH_NgC = PI * 500. * 1.E3;
  c.rqhail = real(RH_NgC * libm::pow(1.E-3, 3.));
  const double Bvhail = 0.82 * C1;
  c.bvhail = real(Bvhail);
  c.avhail = real(1353. * libm::pow(1. / RH_NgC, Bvhail));
  c.rh_ngc = real(1.E6 * libm::pow(1. / RH_NgC, C1));
  const double RH_NgT = PI * 300. * 5.E3;
  c.rh_ngt = real(1.E6 * libm::pow(1. / RH_NgT, C1));
  return h;
}

// FER_HIRES's set-up at every call: MY_GROWTH_RATES(DT) and CIACW, CIACR, CRACW, BRAUT from the time step
inline FerParams fer_step_params(const FerHost& h, double DT) {
  FerParams c = h.c;
  static constexpr double MY_600[MY_T2] = {5.5e-8, 1.4E-7, 2.8E-7, 6.E-7, 3.3E-6, 2.E-6, 9.E-7, 8.8E-7, 8.2E-7,
                                           9.4e-7, 1.2E-6, 1.85E-6, 5.5E-6, 1.5E-5, 1.7E-5, 1.5E-5, 1.E-5, 3.4E-6,
                                           1.85E-6, 1.35E-6, 1.05E-6, 1.E-6, 9.5E-7, 9.0E-7, 9.5E-7, 9.5E-7, 9.E-7,
                                           9.E-7, 9.E-7, 9.E-7, 9.E-7, 9.E-7, 9.E-7, 9.E-7, 9.E-7};
  const double DT_ICE = libm::pow(DT / 600., 1.5);
  for (int n = 0; n < MY_T2; ++n) c.my_growth[n] = real(DT_ICE * MY_600[n] * 1.E-3);
  const double PI_E = h.pi_e;
  c.ciacw = real(DT * 0.25 * PI_E * 0.5 * libm::pow(1.E5, C1));
  c.ciacr = real(PI_E * DT);
  c.cracw = real(DT * 0.25 * PI_E * 1.0);
  c.braut = real(DT * 1.1E10 * h.beta6 / NCW);
  return c;
}

}  // namespace cppwrf::phys::fer
