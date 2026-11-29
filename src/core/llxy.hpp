// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// WRF share/module_llxy.F for the Lambert conformal projection (PROJ_LC): map_set (set_lc, lc_cone) and latlon_to_ij
// (llij_lc), in WRF's REAL arithmetic, host only. The same expressions as phys/driver/obs_nudging.cpp's copy (the
// observation nudging keeps its own, verified one).
#include <cmath>

#include "core/backend.hpp"
#include "core/libm.hpp"

namespace cppwrf::llxy {

struct LcProj {
  real truelat1 = 0, truelat2 = 0, stdlon = 0, lat1 = 0, lon1 = 0, knowni = 0, knownj = 0, dx = 0;
  real hemi = 0, rebydx = 0, cone = 0, rsw = 0, polei = 0, polej = 0;

  // map_set(PROJ_LC, truelat1, truelat2, stdlon, lat1, lon1, knowni, knownj, dx)
  void set(real tl1, real tl2, real stand_lon, real known_lat, real known_lon, real ki, real kj, real dxm) {
    const real rad_per_deg = real(3.141592653589793) / real(180.);
    auto wrap = [](real x) {  // map_set's longitude normalisation
      if (std::fabs(x) > real(180.)) {
        int iter = 0;
        while (std::fabs(x) > real(180.) && iter < 10) {
          if (x < real(-180.)) x = x + real(360.);
          if (x > real(180.)) x = x - real(360.);
          ++iter;
        }
      }
      return x;
    };
    truelat1 = tl1;
    truelat2 = tl2;
    stdlon = wrap(stand_lon);
    lat1 = known_lat;
    lon1 = wrap(known_lon);
    knowni = ki;
    knownj = kj;
    dx = dxm;
    hemi = truelat1 < real(0.) ? real(-1.0) : real(1.0);
    rebydx = real(6370000.) / dx;
    if (std::fabs(truelat2) > real(90.)) truelat2 = truelat1;
    // lc_cone
    if (std::fabs(truelat1 - truelat2) > real(0.1)) {
      cone = libm::log10(libm::cos(truelat1 * rad_per_deg)) - libm::log10(libm::cos(truelat2 * rad_per_deg));
      cone = cone / (libm::log10(libm::tan((real(45.0) - std::fabs(truelat1) / real(2.0)) * rad_per_deg)) -
                     libm::log10(libm::tan((real(45.0) - std::fabs(truelat2) / real(2.0)) * rad_per_deg)));
    } else {
      cone = libm::sin(std::fabs(truelat1) * rad_per_deg);
    }
    // set_lc
    real deltalon1 = lon1 - stdlon;
    if (deltalon1 > real(+180.)) deltalon1 = deltalon1 - real(360.);
    if (deltalon1 < real(-180.)) deltalon1 = deltalon1 + real(360.);
    const real tl1r = truelat1 * rad_per_deg;
    const real ctl1r = libm::cos(tl1r);
    rsw = rebydx * ctl1r / cone *
          rpow(libm::tan((real(90.) * hemi - lat1) * rad_per_deg / real(2.)) /
                   libm::tan((real(90.) * hemi - truelat1) * rad_per_deg / real(2.)),
               cone);
    const real arg = cone * (deltalon1 * rad_per_deg);
    polei = hemi * knowni - hemi * rsw * libm::sin(arg);
    polej = hemi * knownj + rsw * libm::cos(arg);
  }

  // llij_lc: the (fractional, 1-based) grid point of (lat, lon)
  void latlon_to_ij(real lat, real lon, real& i, real& j) const {
    const real rad_per_deg = real(3.141592653589793) / real(180.);
    real deltalon = lon - stdlon;
    if (deltalon > real(+180.)) deltalon = deltalon - real(360.);
    if (deltalon < real(-180.)) deltalon = deltalon + real(360.);
    const real tl1r = truelat1 * rad_per_deg;
    const real ctl1r = libm::cos(tl1r);
    const real rm = rebydx * ctl1r / cone *
                    rpow(libm::tan((real(90.) * hemi - lat) * rad_per_deg / real(2.)) /
                             libm::tan((real(90.) * hemi - truelat1) * rad_per_deg / real(2.)),
                         cone);
    const real arg = cone * (deltalon * rad_per_deg);
    i = polei + hemi * rm * libm::sin(arg);
    j = polej - rm * libm::cos(arg);
    i = hemi * i;
    j = hemi * j;
  }
};

}  // namespace cppwrf::llxy
