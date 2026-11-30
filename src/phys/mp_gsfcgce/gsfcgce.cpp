// SPDX-License-Identifier: GPL-3.0-or-later
// Goddard 4-ice microphysics: the column kernel's launch (device source in the GPU builds)
#include "phys/mp_gsfcgce/gsfcgce.hpp"

#include "core/limits.hpp"

namespace cppwrf::phys::gsfcgce {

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
                 View3<Real> refl_10cm) {
  check_limit("Goddard", "nz", nz, kMaxLevels);
  auto launch = [&](auto nl) {
    GodKernel<Real, decltype(nl)::value> k{P,          dt,         thresh_evap, nz,       itimestep, range.i0,
                                           range.i1 - range.i0, radar, th,     qv,        qc,        qr,
                                           qi,         qs,         qg,          qh,       rho,       pii,
                                           p,          z,          dz8w,        w,        ht,        xland,
                                           rainnc,     rainncv,    snownc,      snowncv,  graupelnc, graupelncv,
                                           hailnc,     hailncv,    sr,          re_cloud, re_rain,   re_ice,
                                           re_snow,    re_graupel, re_hail,     acphysc,  acphyse,   acphysd,
                                           acphyss,    acphysm,    acphysf,     acphys_tot, phys_tot, refl_10cm};
    column_for_work(range, k);
  };
  if (nz <= 48) launch(std::integral_constant<int, 48>{});
  else if (nz <= 64) launch(std::integral_constant<int, 64>{});
  else launch(std::integral_constant<int, kMaxLevels>{});
}

template <typename Real>
void gsfcgce_reserve(const Range2D& range, int nz) {
  const std::size_t b = nz <= 48   ? GodKernel<Real, 48>::kWorkBytes
                        : nz <= 64 ? GodKernel<Real, 64>::kWorkBytes
                                   : GodKernel<Real, kMaxLevels>::kWorkBytes;
  column_work_reserve(range, b);
}

#define CPPWRF_GOD_INST(R)                                                                                          \
  template void gsfcgce_reserve<R>(const Range2D&, int);                                                            \
  template void run_gsfcgce<R>(const GodParams&, R, R, long, bool, const Range2D&, int, View3<R>, View3<R>,          \
                               View3<R>, View3<R>, View3<R>, View3<R>, View3<R>, View3<R>, View3<const R>,           \
                               View3<const R>, View3<const R>, View3<const R>, View3<const R>, View3<const R>,       \
                               BView2<const R>, View2<const R>, View2<R>, View2<R>, View2<R>, View2<R>, View2<R>,  \
                               View2<R>, View2<R>, View2<R>, View2<R>, View3<R>, View3<R>, View3<R>, View3<R>,      \
                               View3<R>, View3<R>, View3<R>, View3<R>, View3<R>, View3<R>, View3<R>, View3<R>,      \
                               View3<R>, View3<R>, View3<R>);
CPPWRF_GOD_INST(double)
CPPWRF_GOD_INST(float)
#undef CPPWRF_GOD_INST

}  // namespace cppwrf::phys::gsfcgce
