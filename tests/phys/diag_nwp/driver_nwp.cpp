// SPDX-License-Identifier: GPL-3.0-or-later
// nwp_diagnostics column test, CPPWRF side: src/phys/driver/diag_nwp.hpp's KHelicity / helicity_launch and KDiagNwp
// with the host parameters of PhysicsSuite (idump, reset_arrays, hail_params, helicity_coefs) on the inputs of
// generate_inputs.py, NT steps; the output layout of driver_nwp.F90.
//   driver_nwp_cpu INPUT OUTPUT
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "phys/driver/diag_nwp.hpp"

using namespace cppwrf;
namespace nwp = cppwrf::phys::driver::nwp;

static std::FILE* in;
static std::vector<double> rd(std::size_t n) {
  std::vector<double> v(n);
  if (std::fread(v.data(), sizeof(double), n, in) != n) {
    std::fprintf(stderr, "short input\n");
    std::exit(1);
  }
  return v;
}
// (i, j, k) of the file (i fastest) into f over i < n1, j < n2, k < n3
template <class F> static void r3(F& f, int n1, int n2, int n3) {
  const std::vector<double> v = rd(std::size_t(n1) * n2 * n3);
  f.fill_host([&](int i, int j, int k) {
    return (i < n1 && j < n2 && k < n3) ? v[(std::size_t(k) * n2 + j) * n1 + i] : 0.0;
  });
}
template <class F> static void r2(F& f, int n1, int n2) {
  const std::vector<double> v = rd(std::size_t(n1) * n2);
  f.fill_host([&](int i, int j, int) { return (i < n1 && j < n2) ? v[std::size_t(j) * n1 + i] : 0.0; });
}

int main(int argc, char** argv) {
  if (argc != 3) return 2;
  in = std::fopen(argv[1], "rb");
  std::FILE* out = std::fopen(argv[2], "wb");
  if (!in || !out) return 2;
  const std::vector<double> h = rd(16);
  const int nx = int(h[0]), ny = int(h[1]), nz = int(h[2]), nt = int(h[3]), mp = int(h[4]), hist = int(h[5]);
  Grid g;
  g.nx = nx; g.ny = ny; g.nz = nz; g.dt = h[6]; g.dx = g.dy = 1.0 / h[7];
  g.bc_x = g.bc_y = BC::Specified;
  Grid gp = g;
  gp.nz = nz + 1;
  Array1 znw(nz + 1), dn(nz + 1), fnm(nz + 1), fnp(nz + 1), dnw(nz);
  for (Array1* a : {&znw, &dn, &fnm, &fnp}) {
    const std::vector<double> v = rd(std::size_t(nz) + 1);
    for (int k = 0; k <= nz; ++k) (*a)[k] = double(real(v[std::size_t(k)]));
    a->upload();
  }
  {
    const std::vector<double> v = rd(std::size_t(nz));
    for (int k = 0; k < nz; ++k) dnw[k] = double(real(v[std::size_t(k)]));
  }
  // C++ dn(k) = Fortran dn(k + 1): the file holds Fortran's dn(1 .. nz+1)
  Array1 dnc(nz + 1);
  for (int k = 0; k < nz; ++k) dnc[k] = dn[k + 1];
  BaseField2 ht(g, Stagger::M, "ht", false), msfux(g, Stagger::U, "msfux", false), msfvy(g, Stagger::V, "msfvy", false);
  r2(ht, nx, ny); r2(msfux, nx + 1, ny); r2(msfvy, nx, ny + 1);
  BaseField3 phb(g, Stagger::W, "phb", false);
  Field3 zx(gp, Stagger::U, "zx"), zy(gp, Stagger::V, "zy"), rdzw(g, Stagger::M, "rdzw");
  r3(phb, nx, ny, nz + 1); r3(zx, nx + 1, ny, nz + 1); r3(zy, nx, ny + 1, nz + 1); r3(rdzw, nx, ny, nz);
  Field3 u(g, Stagger::U, "u"), v(g, Stagger::V, "v"), w(g, Stagger::W, "w"), ph(g, Stagger::W, "ph"),
      p8w(g, Stagger::W, "p8w"), rho(g, Stagger::M, "rho"), qg(g, Stagger::M, "qg"), refl(g, Stagger::M, "refl");
  Field2 u10(g, Stagger::M, "u10"), v10(g, Stagger::M, "v10");
  std::vector<Field2> o;
  for (int n = 0; n < 13; ++n) o.emplace_back(g, Stagger::M, "o");
  Field2 ok(g, Stagger::M, "ok");
  for (int it = 1; it <= nt; ++it) {
    r3(u, nx + 1, ny, nz); r3(v, nx, ny + 1, nz); r3(w, nx, ny, nz + 1); r3(ph, nx, ny, nz + 1);
    r3(p8w, nx, ny, nz + 1); r3(rho, nx, ny, nz); r3(qg, nx, ny, nz); r3(refl, nx, ny, 1);
    r2(u10, nx, ny); r2(v10, nx, ny);
    // order of o: wspd10max, up_heli_max, w_up_max, w_dn_max, w_mean, grpl_max, refd_max, hail_maxk1, hail_max2d,
    // uh, w_colmean, numcolpts, grpl_colint
    nwp::KHelicity k{};
    k.u = u.cview(); k.v = v.cview(); k.w = w.cview(); k.ph = ph.cview(); k.zx = zx.cview(); k.zy = zy.cview();
    k.rdzw = rdzw.cview(); k.phb = phb.view(); k.ht = ht.view(); k.msfux = msfux.view(); k.msfvy = msfvy.view();
    k.fnm = fnm.view(); k.fnp = fnp.view();
    k.rdx = real(h[7]); k.rdy = real(h[8]); k.cf1 = real(h[9]); k.cf2 = real(h[10]); k.cf3 = real(h[11]);
    nwp::helicity_coefs(k, dnw[nz - 1], dnc[nz - 1], nz);
    k.g = real(9.81);
    k.uh = o[9].view(); k.ok = ok.view();
    nwp::helicity_launch(k, o[1].view(), nx, ny);
    nwp::KDiagNwp d{};
    d.w = w.cview(); d.p8w = p8w.cview(); d.ph = ph.cview(); d.rho = rho.cview(); d.refl = refl.cview();
    d.p8w_mp = p8w.cview(); d.rho_mp = rho.cview();  // (the box is empty: p8w / rho as given)
    d.qg = qg.cview(); d.has_qg = true; d.has_ng = false;  // (a scheme without qg: the input holds zeros, as WRF's moist slot 1)
    d.phb = phb.view(); d.znw = znw.view(); d.u10 = u10.cview(); d.v10 = v10.cview();
    d.wspd10max = o[0].view(); d.up_heli_max = o[1].view(); d.w_up_max = o[2].view(); d.w_dn_max = o[3].view();
    d.w_mean = o[4].view(); d.grpl_max = o[5].view(); d.refd_max = o[6].view(); d.hail_maxk1 = o[7].view();
    d.hail_max2d = o[8].view(); d.w_colmean = o[10].view(); d.numcolpts = o[11].view(); d.grpl_colint = o[12].view();
    d.hp = nwp::hail_params(mp);
    d.set_bins();
    d.g = real(9.81);
    d.nz = nz;
    d.idump = nwp::idump(hist, real(g.dt));
    d.reset = nwp::reset_arrays(false, it, d.idump, real(0), hist, real(0));
    d.mean_div = it % d.idump == 0;
    column_for(g.columns(), d);
    dev_sync();
    for (Field2& f : o) {
      std::vector<real> hv;
      f.download(hv);
      const Layout& L = f.layout();
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          const double x = double(hv[L.index(i, j, 0)]);
          std::fwrite(&x, sizeof x, 1, out);
        }
    }
  }
  std::fclose(in);
  std::fclose(out);
  return 0;
}
