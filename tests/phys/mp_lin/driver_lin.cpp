// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the Lin column test: lin_params (clphy1d's set-up) and LinKernel on the slab of
// generate_inputs.py, in double (FP64, against WRF -r8) or with --fp32 in float (against WRF real*4); the output
// layout of driver_lin.f90.
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/mp_lin/lin.hpp"

using namespace cppwrf;
using namespace cppwrf::phys;

template <typename Real>
int run(FILE* f, FILE* o, int ni, int nj, int nz, int nsteps, double dt8) {
  const std::size_t m = std::size_t(ni) * nz * nj, m2 = std::size_t(ni) * nj;
  std::vector<double> b3(m), b2(m2);
  auto rd3 = [&](std::vector<Real>& v) {
    if (std::fread(b3.data(), 8, m, f) != m) return false;
    v.resize(m);
    for (std::size_t n = 0; n < m; ++n) v[n] = Real(b3[n]);
    return true;
  };
  auto rd2 = [&](std::vector<Real>& v) {
    if (std::fread(b2.data(), 8, m2, f) != m2) return false;
    v.resize(m2);
    for (std::size_t n = 0; n < m2; ++n) v[n] = Real(b2[n]);
    return true;
  };
  std::vector<Real> th, qv, qc, qr, qi, qs, qg, rho, pii, p, z, dz8w, ht, rainnc, snownc, graupelnc;
  for (auto* v : {&th, &qv, &qc, &qr, &qi, &qs, &qg, &rho, &pii, &p, &z, &dz8w})
    if (!rd3(*v)) return 1;
  for (auto* v : {&ht, &rainnc, &snownc, &graupelnc})
    if (!rd2(*v)) return 1;
  std::vector<Real> rainncv(m2, Real(0)), snowncv(m2, Real(0)), graupelncv(m2, Real(0)), sr(m2, Real(0));
  // Fortran (i, k, j) order: index i + k * ni + j * ni * nz
  const int sj = ni * nz, sk = ni;
  auto V = [&](std::vector<Real>& a) { return View3<Real>{a.data(), sj, sk}; };
  auto CV = [&](std::vector<Real>& a) { return View3<const Real>{a.data(), sj, sk}; };
  auto V2 = [&](std::vector<Real>& a) { return View2<Real>{a.data(), ni}; };
  const lin::LinParams<Real> c = lin::lin_params<Real>();
  const Real gam[10] = {c.gambp4, c.gamdp4, c.gam4pt5, c.gambp3, c.gamdp3, c.gambp6, c.gam3pt5, c.gam2pt75,
                        c.gambp5o2, c.gamdp5o2};
  std::fwrite(gam, sizeof(Real), 10, o);
  const Range2D r{0, ni, 0, nj};
  const Real dt = Real(dt8);
  for (int s = 0; s < nsteps; ++s) {
    column_for(r, lin::LinKernel<Real, 128>{c, dt, nz, V(th), V(qv), V(qc), V(qr), V(qi), V(qs), V(qg), CV(rho),
                                            CV(pii), CV(p), CV(z), CV(dz8w), BView2<const Real>{ht.data(), 1, ni},
                                            V2(rainnc), V2(rainncv), V2(snownc), V2(snowncv), V2(graupelnc),
                                            V2(graupelncv), V2(sr)});
    for (auto* v : {&th, &qv, &qc, &qr, &qi, &qs, &qg}) std::fwrite(v->data(), sizeof(Real), m, o);
    for (auto* v : {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &sr})
      std::fwrite(v->data(), sizeof(Real), m2, o);
  }
  return 0;
}

int main(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: driver_lin_cpu IN OUT [--fp32]\n"); return 2; }
  const bool fp32 = argc > 3 && std::strcmp(argv[3], "--fp32") == 0;
  FILE* f = std::fopen(argv[1], "rb");
  if (!f) return 1;
  int32_t hdr[5];
  double dt;
  if (std::fread(hdr, 4, 5, f) != 5 || std::fread(&dt, 8, 1, f) != 1) return 1;
  FILE* o = std::fopen(argv[2], "wb");
  if (!o) return 1;
  const int rc = fp32 ? run<float>(f, o, hdr[0], hdr[1], hdr[2], hdr[3], dt)
                      : run<double>(f, o, hdr[0], hdr[1], hdr[2], hdr[3], dt);
  std::fclose(f);
  std::fclose(o);
  return rc;
}
