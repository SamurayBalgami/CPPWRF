// SPDX-License-Identifier: GPL-3.0-or-later AND LicenseRef-AER-RRTMG
#pragma once

#include "core/backend.hpp"
#include "phys/ra_rrtmg_common/parkind.hpp"
#include "phys/ra_rrtmg_common/strided.hpp"
#include "phys/ra_rrtmg_sw/rrtmg_sw_tables.hpp"
#include <algorithm>
#include <cmath>

namespace cppwrf::phys {

// setcoef_sw for layer lay; returns whether the layer counts into laytrop (plog > 4.56; laylow: plog >= 6.62,
// *low). setcoef_sw runs it over the layers in order; the GPU batch once per (column, layer) (rrtmg_sw_setcoef_stage).
CPPWRF_HD inline bool setcoef_sw_layer(
    int lay,
    SD pavel, SD tavel, SD coldry, SD2 wkl, SI jp, SI jt, SI jt1, SD colh2o, SD colco2, SD colo3, SD coln2o,
    SD colch4, SD colo2, SD colmol, SD co2mult, SI indself, SI indfor, SD selffac, SD selffrac, SD forfac,
    SD forfrac, SD fac00, SD fac01, SD fac10, SD fac11, const RrtmgSwTables& tables, bool* low = nullptr) {
  constexpr rb stpfac = rb(296.0) / rb(1013.0);
  bool lower = false;

  rb plog = libm::log(pavel[lay]);
  jp[lay] = static_cast<int>(rb(36.0) - rb(5.0) * (plog + rb(0.04)));
  if (jp[lay] < 1) {
    jp[lay] = 1;
  } else if (jp[lay] > 58) {
    jp[lay] = 58;
  }
  int jp1 = jp[lay] + 1;
  rb fp = rb(5.0) * (tables.preflog[jp[lay] - 1] - plog);

  jt[lay] = static_cast<int>(rb(3.0) + (tavel[lay] - tables.tref[jp[lay] - 1]) / rb(15.0));
  if (jt[lay] < 1) {
    jt[lay] = 1;
  } else if (jt[lay] > 4) {
    jt[lay] = 4;
  }
  rb ft = ((tavel[lay] - tables.tref[jp[lay] - 1]) / rb(15.0)) - static_cast<rb>(jt[lay] - 3);

  jt1[lay] = static_cast<int>(rb(3.0) + (tavel[lay] - tables.tref[jp1 - 1]) / rb(15.0));
  if (jt1[lay] < 1) {
    jt1[lay] = 1;
  } else if (jt1[lay] > 4) {
    jt1[lay] = 4;
  }
  rb ft1 = ((tavel[lay] - tables.tref[jp1 - 1]) / rb(15.0)) - static_cast<rb>(jt1[lay] - 3);

  rb water = wkl[0][lay] / coldry[lay];
  rb scalefac = pavel[lay] * stpfac / tavel[lay];

  colh2o[lay] = rb(1.0e-20) * wkl[0][lay];
  colco2[lay] = rb(1.0e-20) * wkl[1][lay];
  colo3[lay]  = rb(1.0e-20) * wkl[2][lay];
  coln2o[lay] = rb(1.0e-20) * wkl[3][lay];
  colch4[lay] = rb(1.0e-20) * wkl[5][lay];
  colo2[lay]  = rb(1.0e-20) * wkl[6][lay];
  colmol[lay] = rb(1.0e-20) * coldry[lay] + colh2o[lay];

  if (colco2[lay] == rb(0.0)) colco2[lay] = rb(1.0e-32) * coldry[lay];
  if (coln2o[lay] == rb(0.0)) coln2o[lay] = rb(1.0e-32) * coldry[lay];
  if (colch4[lay] == rb(0.0)) colch4[lay] = rb(1.0e-32) * coldry[lay];
  if (colo2[lay] == rb(0.0))  colo2[lay]  = rb(1.0e-32) * coldry[lay];

  rb co2reg = rb(3.55e-24) * coldry[lay];
  co2mult[lay] = (colco2[lay] - co2reg) * rb(272.63) * libm::exp(-rb(1919.4) / tavel[lay]) / (rb(8.7604e-4) * tavel[lay]);

  if (plog > rb(4.56)) {
    // Lower atmosphere
    lower = true;
    if (low) *low = plog >= rb(6.62);

    forfac[lay] = scalefac / (rb(1.0) + water);
    rb factor = (rb(332.0) - tavel[lay]) / rb(36.0);
    indfor[lay] = ::cppwrf::std_min(2, ::cppwrf::std_max(1, static_cast<int>(factor)));
    forfrac[lay] = factor - static_cast<rb>(indfor[lay]);

    selffac[lay] = water * forfac[lay];
    factor = (tavel[lay] - rb(188.0)) / rb(7.2);
    indself[lay] = ::cppwrf::std_min(9, ::cppwrf::std_max(1, static_cast<int>(factor) - 7));
    selffrac[lay] = factor - static_cast<rb>(indself[lay] + 7);
  } else {
    // Upper atmosphere
    forfac[lay] = scalefac / (rb(1.0) + water);
    rb factor = (tavel[lay] - rb(188.0)) / rb(36.0);
    indfor[lay] = 3;
    forfrac[lay] = factor - rb(1.0);

    selffac[lay] = rb(0.0);
    selffrac[lay] = rb(0.0);
    indself[lay] = 0;
  }

  rb compfp = rb(1.0) - fp;
  fac10[lay] = compfp * ft;
  fac00[lay] = compfp * (rb(1.0) - ft);
  fac11[lay] = fp * ft1;
  fac01[lay] = fp * (rb(1.0) - ft1);
  return lower;
}

CPPWRF_HD inline void setcoef_sw(
    int nlayers,
    SD pavel,      // (nlayers)
    SD tavel,      // (nlayers)
    SD coldry,     // (nlayers)
    SD2 wkl, // wkl[imol][lay], 1-based in WRF: wkl[0]=h2o, wkl[1]=co2, wkl[2]=o3, wkl[3]=n2o, wkl[5]=ch4, wkl[6]=o2
    int& laytrop,
    int& layswtch,
    int& laylow,
    SI jp,                  // (nlayers)
    SI jt,                  // (nlayers)
    SI jt1,                 // (nlayers)
    SD colh2o,           // (nlayers)
    SD colco2,           // (nlayers)
    SD colo3,            // (nlayers)
    SD coln2o,           // (nlayers)
    SD colch4,           // (nlayers)
    SD colo2,            // (nlayers)
    SD colmol,           // (nlayers)
    SD co2mult,          // (nlayers)
    SI indself,             // (nlayers)
    SI indfor,              // (nlayers)
    SD selffac,          // (nlayers)
    SD selffrac,         // (nlayers)
    SD forfac,           // (nlayers)
    SD forfrac,          // (nlayers)
    SD fac00,            // (nlayers)
    SD fac01,            // (nlayers)
    SD fac10,            // (nlayers)
    SD fac11,            // (nlayers)
    const RrtmgSwTables& tables
) {
  laytrop = 0;
  layswtch = 0;
  laylow = 0;
  for (int lay = 0; lay < nlayers; ++lay) {
    bool low = false;
    if (setcoef_sw_layer(lay, pavel, tavel, coldry, wkl, jp, jt, jt1, colh2o, colco2, colo3, coln2o, colch4, colo2,
                         colmol, co2mult, indself, indfor, selffac, selffrac, forfac, forfrac, fac00, fac01, fac10,
                         fac11, tables, &low)) {
      laytrop++;
      if (low) laylow++;
    }
  }
}

}  // namespace cppwrf::phys
