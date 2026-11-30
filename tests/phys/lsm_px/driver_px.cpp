// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the Pleim-Xiu LSM column test: pxlsm::KPx (src/phys/lsm_px/px.hpp) on the slab of
// generate_inputs.py, nsteps calls in a row, in double; the output layout of driver_px.f90. Exit 3 when the kernel
// raised a fatal flag (generate_inputs.py makes none).
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/driver/wrf_constants.hpp"
#include "phys/lsm_px/px.hpp"

using namespace cppwrf;
using namespace cppwrf::phys;

static const char* const kF2[] = {"psfc", "gsw", "glw", "rainbl", "emiss", "xland", "xice", "albedo", "snoalb",
                                  "mavail", "t2", "q2", "qsfc", "psih", "vegfra", "vegf_px", "ra", "rs", "lai",
                                  "imperv", "canfra", "hfx", "qfx", "lh", "tsk", "sst", "znt", "canwat", "grdflx",
                                  "shdmin", "shdmax", "snowc", "pblh", "rmol", "ust", "capg", "snow", "snowh",
                                  "isltyp"};
constexpr int kN2 = sizeof(kF2) / sizeof(kF2[0]);

int main(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: driver_px_cpu IN OUT\n"); return 2; }
  FILE* f = std::fopen(argv[1], "rb");
  if (!f) return 1;
  int32_t hdr[8];
  double h8[4];
  if (std::fread(hdr, 4, 8, f) != 8 || std::fread(h8, 8, 4, f) != 4) return 1;
  const int ni = hdr[0], nj = hdr[1], nlcat = hdr[2], nscat = hdr[3], nsteps = hdr[4], it0 = hdr[5];
  const std::size_t m2 = std::size_t(ni) * nj;
  auto rd = [&](std::size_t n) {
    std::vector<double> v(n);
    if (std::fread(v.data(), 8, n, f) != n) { std::fprintf(stderr, "short input\n"); std::exit(1); }
    return v;
  };
  std::vector<double> dz8w = rd(m2 * 2), qv = rd(m2 * 2), t3d = rd(m2 * 2), th3d = rd(m2 * 2), rho = rd(m2 * 2),
                      smois = rd(m2 * 2), tslb = rd(m2 * 2), landusef = rd(m2 * nlcat), soilcbot = rd(m2 * nscat);
  std::vector<std::vector<double>> a2(kN2);
  for (int n = 0; n < kN2; ++n) a2[n] = rd(m2);
  std::fclose(f);
  auto F = [&](const char* name) -> std::vector<double>& {
    for (int n = 0; n < kN2; ++n)
      if (std::string(kF2[n]) == name) return a2[n];
    std::fprintf(stderr, "no field %s\n", name);
    std::exit(1);
  };
  std::vector<int> isltyp(m2);
  for (std::size_t p = 0; p < m2; ++p) isltyp[p] = int(F("isltyp")[p] + (F("isltyp")[p] >= 0 ? 0.5 : -0.5));
  std::vector<double> lai_px(m2, 0.), wwlt_px(m2, 0.), wfc_px(m2, 0.), wsat_px(m2, 0.), clay_px(m2, 0.),
      csand_px(m2, 0.), fmsand_px(m2, 0.);
  // Fortran (i, k, j) order: index i + k * ni + j * ni * nk
  auto C3 = [&](std::vector<double>& a, int nk) { return View3<const real>{a.data(), ni * nk, ni}; };
  auto V3 = [&](std::vector<double>& a, int nk) { return View3<real>{a.data(), ni * nk, ni}; };
  auto C2 = [&](const char* n) { return View2<const real>{F(n).data(), ni}; };
  auto V2 = [&](const char* n) { return View2<real>{F(n).data(), ni}; };
  auto W2 = [&](std::vector<double>& a) { return View2<real>{a.data(), ni}; };
  pxlsm::PxTables tb;
  if (!pxlsm::make_px_tables(nlcat, tb)) { std::fprintf(stderr, "nlcat %d\n", nlcat); return 1; }
  pxlsm::KPx k{};
  k.dz8w = C3(dz8w, 2); k.qv3d = C3(qv, 2); k.t3d = C3(t3d, 2); k.th3d = C3(th3d, 2); k.rho = C3(rho, 2);
  k.landusef = C3(landusef, nlcat); k.soilcbot = C3(soilcbot, nscat);
  k.psfc = C2("psfc"); k.gsw = C2("gsw"); k.glw = C2("glw"); k.rainbl = C2("rainbl"); k.emiss = C2("emiss");
  k.mavail = C2("mavail"); k.sst = C2("sst"); k.shdmin = C2("shdmin"); k.shdmax = C2("shdmax"); k.pblh = C2("pblh");
  k.rmol = C2("rmol"); k.ust = C2("ust"); k.imperv = C2("imperv"); k.canfra = C2("canfra"); k.vegfra = C2("vegfra");
  k.xland = V2("xland"); k.xice = V2("xice"); k.albedo = V2("albedo"); k.snoalb = V2("snoalb"); k.t2 = V2("t2");
  k.q2 = V2("q2"); k.qsfc = V2("qsfc"); k.psih = V2("psih"); k.vegf_px = V2("vegf_px"); k.ra = V2("ra");
  k.rs = V2("rs"); k.lai = V2("lai"); k.hfx = V2("hfx"); k.qfx = V2("qfx"); k.lh = V2("lh"); k.tsk = V2("tsk");
  k.znt = V2("znt"); k.canwat = V2("canwat"); k.grdflx = V2("grdflx"); k.snowc = V2("snowc"); k.capg = V2("capg");
  k.snow = V2("snow"); k.snowh = V2("snowh");
  k.lai_px = W2(lai_px); k.wwlt_px = W2(wwlt_px); k.wfc_px = W2(wfc_px); k.wsat_px = W2(wsat_px);
  k.clay_px = W2(clay_px); k.csand_px = W2(csand_px); k.fmsand_px = W2(fmsand_px);
  k.smois = V3(smois, 2); k.tslb = V3(tslb, 2); k.isltyp = View2<int>{isltyp.data(), ni};
  k.tb = &tb;
  k.c = pxlsm::PxConst{wrfc::g, wrfc::karman, wrfc::stbolt, wrfc::svp1, wrfc::svp2, wrfc::svp3, wrfc::svpt0,
                       wrfc::ep_2, wrfc::r_d};
  k.dt = h8[0]; k.dtbl = h8[1]; k.dzs1 = h8[2]; k.dzs2 = h8[3];
  k.smois_init = hdr[6]; k.modis_veg = hdr[7]; k.nx = ni;
  FILE* o = std::fopen(argv[2], "wb");
  if (!o) return 1;
  const Range2D r{0, ni, 0, nj};
  std::vector<double> isl(m2);
  for (int s = 0; s < nsteps; ++s) {
    k.itimestep = it0 + s;
    column_for(r, k);
    if (int code = fatal_code_host[0]) { std::fprintf(stderr, "fatal %d\n", code); return 3; }
    for (const char* n : {"xland", "xice", "albedo", "snoalb", "t2", "q2", "qsfc", "psih", "vegf_px", "ra", "rs",
                          "lai", "hfx", "qfx", "lh", "tsk", "znt", "canwat", "grdflx", "snowc", "capg", "snow",
                          "snowh"})
      std::fwrite(F(n).data(), 8, m2, o);
    for (auto* v : {&lai_px, &wwlt_px, &wfc_px, &wsat_px, &clay_px, &csand_px, &fmsand_px}) std::fwrite(v->data(), 8, m2, o);
    for (std::size_t p = 0; p < m2; ++p) isl[p] = isltyp[p];
    std::fwrite(isl.data(), 8, m2, o);
    std::fwrite(smois.data(), 8, m2 * 2, o);
    std::fwrite(tslb.data(), 8, m2 * 2, o);
  }
  std::fclose(o);
  return 0;
}
