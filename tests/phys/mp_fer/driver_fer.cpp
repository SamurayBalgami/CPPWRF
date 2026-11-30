// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the Ferrier-Aligo column test: fer::fer_init and FerKernel (src/phys/mp_fer/fer_hires.hpp) on the
// slab of generate_inputs.py, nsteps calls in a row in double (the forcing dth, dqv added before each); the output
// layout of driver_fer.f90. ETAMPNEW_DATA.expanded_rain (the _DBL file, or argv[3]) in the working directory.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/mp_fer/fer_hires.hpp"

using namespace cppwrf;
using namespace cppwrf::phys;

int main(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: driver_fer_cpu IN OUT [TABLE]\n"); return 2; }
  FILE* f = std::fopen(argv[1], "rb");
  if (!f) return 1;
  int32_t hdr[5];
  double dt;
  if (std::fread(hdr, 4, 5, f) != 5 || std::fread(&dt, 8, 1, f) != 1) return 1;
  const int ni = hdr[0], nj = hdr[1], nz = hdr[2], nsteps = hdr[3], gid = hdr[4];
  const std::size_t m3 = std::size_t(ni) * nz * nj, m2 = std::size_t(ni) * nj;
  auto rd = [&](std::size_t n) {
    std::vector<double> v(n);
    if (std::fread(v.data(), 8, n, f) != n) { std::fprintf(stderr, "short input\n"); std::exit(1); }
    return v;
  };
  std::vector<double> th = rd(m3), qv = rd(m3), qc = rd(m3), qr = rd(m3), qi = rd(m3), f_ice = rd(m3), f_rain = rd(m3),
                      f_rimef = rd(m3), dz8w = rd(m3), rho = rd(m3), p = rd(m3), pii = rd(m3), dth = rd(m3),
                      dqv = rd(m3), rainnc = rd(m2), rainncv = rd(m2);
  std::fclose(f);
  std::vector<double> qt(m3, 0.), sr(m2, 0.);
  if (nz > fer::kMaxLevels) { std::fprintf(stderr, "nz > %d\n", fer::kMaxLevels); return 2; }
  const fer::FerHost h = fer::fer_init(argc > 3 ? argv[3] : "ETAMPNEW_DATA.expanded_rain", dt);
  // Fortran (i, k, j) order: index i + k * ni + j * ni * nz
  auto V3 = [&](std::vector<double>& a) { return View3<real>{a.data(), ni * nz, ni}; };
  auto C3 = [&](std::vector<double>& a) { return View3<const real>{a.data(), ni * nz, ni}; };
  auto V2 = [&](std::vector<double>& a) { return View2<real>{a.data(), ni}; };
  FILE* o = std::fopen(argv[2], "wb");
  if (!o) return 1;
  for (int s = 1; s <= nsteps; ++s) {
    for (std::size_t n = 0; n < m3; ++n) {
      th[n] = th[n] + dth[n];
      qv[n] = qv[n] + dqv[n];
    }
    fer::FerKernel<fer::kMaxLevels> k{fer::fer_step_params(h, dt), fer::FerTab{h.tab.data()}, real(dt), nz, gid,
                                      V3(th), V3(qv), V3(qc), V3(qr), V3(qi), V3(qt), V3(f_ice), V3(f_rain),
                                      V3(f_rimef), C3(rho), C3(pii), C3(p), C3(dz8w), V2(rainnc), V2(rainncv), V2(sr)};
    for (int j = 0; j < nj; ++j)
      for (int i = 0; i < ni; ++i) k(i, j);
    for (auto* a : {&th, &qv, &qc, &qr, &qi, &qt, &f_ice, &f_rain, &f_rimef, &rainnc, &rainncv, &sr})
      std::fwrite(a->data(), 8, a->size(), o);
  }
  std::fclose(o);
  return 0;
}
