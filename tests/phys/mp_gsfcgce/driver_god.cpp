// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the Goddard 4-ice column test: gsfcgce::god_params and GodKernel (src/phys/mp_gsfcgce) on the slab
// of generate_inputs.py (memory i 0..ni+1, tile 1..ni), nsteps calls in a row in double (the forcing dth, dqv added
// before each); the output layout of driver_god.f90.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/mp_gsfcgce/gsfcgce.hpp"

using namespace cppwrf;
using namespace cppwrf::phys;

int main(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: driver_god_cpu IN OUT\n"); return 2; }
  FILE* f = std::fopen(argv[1], "rb");
  if (!f) return 1;
  int32_t hdr[6];
  double hd[2];
  if (std::fread(hdr, 4, 6, f) != 6 || std::fread(hd, 8, 2, f) != 2) return 1;
  const int ni = hdr[0], nj = hdr[1], nz = hdr[2], nsteps = hdr[3], it0 = hdr[4], radar = hdr[5];
  const double dt = hd[0], dx = hd[1];
  const int nim = ni + 2, nz1 = nz + 1;
  const std::size_t m3 = std::size_t(nim) * nz1 * nj, m2 = std::size_t(nim) * nj;
  auto rd = [&](std::size_t n) {
    std::vector<double> v(n);
    if (std::fread(v.data(), 8, n, f) != n) { std::fprintf(stderr, "short input\n"); std::exit(1); }
    return v;
  };
  std::vector<double> th = rd(m3), qv = rd(m3), qc = rd(m3), qr = rd(m3), qi = rd(m3), qs = rd(m3), qg = rd(m3),
                      qh = rd(m3), rho = rd(m3), pii = rd(m3), p = rd(m3), z = rd(m3), dz8w = rd(m3), w = rd(m3),
                      dth = rd(m3), dqv = rd(m3), acc = rd(m3), ace = rd(m3), acd = rd(m3), acs = rd(m3),
                      acm = rd(m3), acf = rd(m3), ht = rd(m2), xland = rd(m2), rainnc = rd(m2), snownc = rd(m2),
                      graupelnc = rd(m2), hailnc = rd(m2);
  std::fclose(f);
  std::vector<double> phys_tot(m3, 0.), acphys_tot(m3, 0.), rec(m3, 0.), rer(m3, 0.), rei(m3, 0.), res(m3, 0.),
      reg(m3, 0.), reh(m3, 0.), refl(m3, -99.), rainncv(m2, 0.), snowncv(m2, 0.), graupelncv(m2, 0.),
      hailncv(m2, 0.), sr(m2, 0.);
  if (nz > gsfcgce::kMaxLevels) { std::fprintf(stderr, "nz > %d\n", gsfcgce::kMaxLevels); return 2; }
  const gsfcgce::GodParams P = gsfcgce::god_params();
  const double thresh = gsfcgce::god_thresh_evap(dx);
  // Fortran (i, k, j) order: index i + k * nim + j * nim * nz1
  auto V3 = [&](std::vector<double>& a) { return View3<real>{a.data(), nim * nz1, nim}; };
  auto C3 = [&](std::vector<double>& a) { return View3<const real>{a.data(), nim * nz1, nim}; };
  auto V2 = [&](std::vector<double>& a) { return View2<real>{a.data(), nim}; };
  auto C2 = [&](std::vector<double>& a) { return View2<const real>{a.data(), nim}; };
  const BView2<const real> htv{ht.data(), 1, nim};
  FILE* o = std::fopen(argv[2], "wb");
  if (!o) return 1;
  for (int s = 1; s <= nsteps; ++s) {
    for (std::size_t n = 0; n < m3; ++n) {
      th[n] = th[n] + dth[n];
      qv[n] = qv[n] + dqv[n];
    }
    gsfcgce::GodKernel<real, gsfcgce::kMaxLevels> k{
        P, dt, real(thresh), nz, long(it0 + s - 1), 1, ni, radar == 1, V3(th), V3(qv), V3(qc), V3(qr), V3(qi),
        V3(qs), V3(qg), V3(qh), C3(rho), C3(pii), C3(p), C3(z), C3(dz8w), C3(w), htv, C2(xland), V2(rainnc),
        V2(rainncv), V2(snownc), V2(snowncv), V2(graupelnc), V2(graupelncv), V2(hailnc), V2(hailncv), V2(sr),
        V3(rec), V3(rer), V3(rei), V3(res), V3(reg), V3(reh), V3(acc), V3(ace), V3(acd), V3(acs), V3(acm), V3(acf),
        V3(acphys_tot), V3(phys_tot), V3(refl)};
    for (int j = 0; j < nj; ++j)
      for (int i = 1; i <= ni; ++i) k(i, j);
    for (auto* a : {&th, &qv, &qc, &qr, &qi, &qs, &qg, &qh, &rec, &rer, &rei, &res, &reg, &reh, &acc, &ace, &acd,
                    &acs, &acm, &acf, &phys_tot, &acphys_tot, &refl})
      std::fwrite(a->data(), 8, a->size(), o);
    for (auto* a : {&rainnc, &rainncv, &snownc, &snowncv, &graupelnc, &graupelncv, &hailnc, &hailncv, &sr})
      std::fwrite(a->data(), 8, a->size(), o);
  }
  std::fclose(o);
  return 0;
}
