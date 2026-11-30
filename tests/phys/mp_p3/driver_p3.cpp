// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the P3 column test: p3_init and run_p3 (CPU FP64, or FP32) on the slab of generate_inputs.py, the same
// calls and output layout as driver_p3.f90; with --fp32 in float (against WRF real*4).
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/mp_p3/p3.hpp"

using namespace cppwrf;
using namespace cppwrf::phys::mp_p3;

template <typename Real>
int run(FILE* f, const char* out, int n, int nz, int nsteps, bool predict, double dt8, int start_it) {
  const std::size_t m = std::size_t(n) * nz;
  std::vector<double> b(m);
  std::vector<Real> th(m), qv(m), qc(m), qr(m), qnr(m), qi(m), qni(m), qir(m), qib(m), qnc(m), tho(m), qvo(m), p(m),
      dz(m), refl(m, Real(0)), effc(m, Real(0)), effi(m, Real(0)), vmi(m, Real(0)), di(m, Real(0)), rhopo(m, Real(0));
  for (auto* v : {&th, &qv, &qc, &qr, &qnr, &qi, &qni, &qir, &qib, &qnc, &tho, &qvo, &p, &dz}) {
    if (std::fread(b.data(), 8, m, f) != m) return 1;
    for (std::size_t q = 0; q < m; ++q) (*v)[q] = Real(b[q]);
  }
  std::vector<Real> rainnc(n, Real(0)), rainncv(n, Real(0)), sr(n, Real(0)), snownc(n, Real(0)), snowncv(n, Real(0));
  const P3Host<Real> h = p3_init<Real>(".");
  P3Tables<Real> tab{h.itab.data(), h.itabcoll.data(), h.vn.data(), h.vm.data(), h.revap.data()};
  // (i, k) slab with j = 0: View3 index i + k * n
  auto V = [&](std::vector<Real>& a) { return View3<Real>{a.data(), 0, n}; };
  auto CV = [&](std::vector<Real>& a) { return View3<const Real>{a.data(), 0, n}; };
  auto V2 = [&](std::vector<Real>& a) { return View2<Real>{a.data(), 0}; };
  FILE* o = std::fopen(out, "wb");
  const Real dt = Real(dt8);
  for (int s = 0; s < nsteps; ++s) {
    run_p3<Real>(h.c, tab, dt, start_it + s, predict, Range2D{0, n, 0, 1}, nz, V(th), V(qv), V(qc), V(qr), V(qnr),
                 V(qi), V(qni), V(qir), V(qib), V(qnc), V(tho), V(qvo), CV(p), CV(dz), V(refl), V(effc), V(effi),
                 V(vmi), V(di), V(rhopo), V2(rainnc), V2(rainncv), V2(sr), V2(snownc), V2(snowncv));
    for (auto* v : {&th, &qv, &qc, &qr, &qnr, &qi, &qni, &qir, &qib, &qnc, &tho, &qvo, &refl, &effc, &effi, &vmi, &di,
                    &rhopo})
      std::fwrite(v->data(), sizeof(Real), m, o);
    for (auto* v : {&rainnc, &rainncv, &sr, &snownc, &snowncv}) std::fwrite(v->data(), sizeof(Real), std::size_t(n), o);
  }
  std::fclose(o);
  return 0;
}

int main(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: driver_p3_cpu IN OUT [--fp32]\n"); return 2; }
  const bool fp32 = argc > 3 && std::string(argv[3]) == "--fp32";
  FILE* f = std::fopen(argv[1], "rb");
  if (!f) return 1;
  int32_t hdr[4];
  double dt;
  int32_t start_it;
  if (std::fread(hdr, 4, 4, f) != 4 || std::fread(&dt, 8, 1, f) != 1 || std::fread(&start_it, 4, 1, f) != 1) return 1;
  const int rc = fp32 ? run<float>(f, argv[2], hdr[0], hdr[1], hdr[2], hdr[3] == 1, dt, start_it)
                      : run<double>(f, argv[2], hdr[0], hdr[1], hdr[2], hdr[3] == 1, dt, start_it);
  std::fclose(f);
  return rc;
}
