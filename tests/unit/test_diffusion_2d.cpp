// SPDX-License-Identifier: GPL-3.0-or-later
// diff_opt 2 and damp_opt 2 on a 2-D (x-z) domain (ny == 1, the j stride 0: rows -1, 0 and 1 are one row). The
// launches over the v rows run once over row 0 (DiffusionParams::two_d) instead of over rows 0 and 1, which wrote
// the same points from two iterations (a race in the threaded and GPU builds) and added the v tendencies twice; the
// v tendencies are not computed at all (the dycore does not advance v in 2-D). Every other output must be the one
// of the launches over both rows (two_d false: the code before), bit for bit, and rv_tendf must stay untouched.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "core/field.hpp"
#include "dyn/diffusion/diffusion.hpp"
#include "dyn/diffusion_driver.hpp"

using namespace cppwrf;
namespace dif = cppwrf::dyn::diffusion;
static int fails = 0;

namespace {

struct Arr1 {  // a 1-D device array (View1)
  Buffer b;
  explicit Arr1(const std::vector<real>& h) : b(h.size()) { copy_to_dev(b.get(), h.data(), h.size() * sizeof(real)); }
  View1<const real> view() const { return View1<const real>{b.get()}; }
};

template <int R> std::vector<char> bytes(const FieldT<R>& f) {
  std::vector<real> h;
  f.download(h);
  std::vector<char> c(h.size() * sizeof(real));
  std::memcpy(c.data(), h.data(), c.size());
  return c;
}

// the outputs of one pass
struct Out {
  Field3 z, rdz, rdzw, zx, zy, d11, d22, d33, d12, d13, d23, div;
  Field3 t11, t22, t33, t12, t13, t23, ru, rv, rw, tt, qt;
  Out(const Grid& g, const Grid& gp)
      : z(g, Stagger::M, "z"), rdz(g, Stagger::M, "rdz"), rdzw(g, Stagger::M, "rdzw"), zx(gp, Stagger::U, "zx"),
        zy(gp, Stagger::V, "zy"), d11(g, Stagger::M, "d11"), d22(g, Stagger::M, "d22"), d33(g, Stagger::M, "d33"),
        d12(g, Stagger::U, "d12"), d13(gp, Stagger::U, "d13"), d23(gp, Stagger::V, "d23"), div(g, Stagger::M, "div"),
        t11(g, Stagger::M, "t11"), t22(g, Stagger::M, "t22"), t33(g, Stagger::M, "t33"), t12(g, Stagger::U, "t12"),
        t13(gp, Stagger::U, "t13"), t23(gp, Stagger::V, "t23"), ru(g, Stagger::U, "ru"), rv(g, Stagger::V, "rv"),
        rw(g, Stagger::W, "rw"), tt(g, Stagger::M, "tt"), qt(g, Stagger::M, "qt") {}
  std::vector<const Field3*> compared() const {  // all but rv
    return {&z, &rdz, &rdzw, &zx, &zy, &d11, &d22, &d33, &d12, &d13, &d23, &div,
            &t11, &t22, &t33, &t12, &t13, &t23, &ru, &rw, &tt, &qt};
  }
};

}  // namespace

int main() {
  Grid g;
  g.nx = 12; g.ny = 1; g.nz = 9; g.dx = g.dy = 1000.0; g.bc_x = BC::Periodic; g.bc_y = BC::Periodic;
  Grid gp = g;
  gp.nz = g.nz + 1;
  const int nx = g.nx, ny = g.ny, nz = g.nz;
  auto wave = [](double a, int i, int j, int k) { return std::sin(0.7 * i + 1.3 * j + 0.45 * k + a); };

  Field3 u(g, Stagger::U, "u"), v(g, Stagger::V, "v"), w(g, Stagger::W, "w"), ph(g, Stagger::W, "ph");
  Field3 th(g, Stagger::M, "th"), qv(g, Stagger::M, "qv"), rho(g, Stagger::M, "rho");
  Field3 xkmh(g, Stagger::M, "xkmh"), xkmv(g, Stagger::M, "xkmv"), xkhh(g, Stagger::M, "xkhh"), xkhv(g, Stagger::M, "xkhv");
  Field2 mut(g, Stagger::M, "mut"), muu(g, Stagger::U, "muu"), muv(g, Stagger::V, "muv");
  Field2 ust(g, Stagger::M, "ust"), hfx(g, Stagger::M, "hfx"), qfx(g, Stagger::M, "qfx");
  BaseField3 phb(g, Stagger::W, "phb", false);
  BaseField2 msftx(g, Stagger::M, "msftx", false), msfty(g, Stagger::M, "msfty", false);
  BaseField2 msfux(g, Stagger::U, "msfux", false), msfuy(g, Stagger::U, "msfuy", false);
  BaseField2 msfvx(g, Stagger::V, "msfvx", false), msfvy(g, Stagger::V, "msfvy", false);
  u.fill_host([&](int i, int j, int k) { return 10.0 + 3.0 * wave(0.1, i, j, k); });
  v.fill_host([&](int i, int j, int k) { return 4.0 + 2.0 * wave(0.9, i, j, k); });  // v != 0: the v kernels add
  w.fill_host([&](int i, int j, int k) { return 0.5 * wave(1.7, i, j, k); });
  ph.fill_host([&](int i, int j, int k) { return 20.0 * wave(2.3, i, j, k) * (k > 0); });
  th.fill_host([&](int i, int j, int k) { return 300.0 + 0.5 * k + wave(2.9, i, j, k); });
  qv.fill_host([&](int i, int j, int k) { return 0.01 * (1.0 + 0.2 * wave(3.1, i, j, k)); });
  rho.fill_host([&](int i, int j, int k) { return 1.1 - 0.05 * k + 0.01 * wave(3.7, i, j, k); });
  xkmh.fill_host([&](int i, int j, int k) { return 50.0 + 20.0 * wave(4.1, i, j, k); });
  xkmv.fill_host([&](int i, int j, int k) { return 30.0 + 10.0 * wave(4.3, i, j, k); });
  xkhh.fill_host([&](int i, int j, int k) { return 60.0 + 20.0 * wave(4.7, i, j, k); });
  xkhv.fill_host([&](int i, int j, int k) { return 40.0 + 10.0 * wave(5.3, i, j, k); });
  mut.fill_host([&](int i, int j, int) { return 9.0e4 + 100.0 * wave(5.9, i, j, 0); });
  muu.fill_host([&](int i, int j, int) { return 9.0e4 + 100.0 * wave(6.1, i, j, 0); });
  muv.fill_host([&](int i, int j, int) { return 9.0e4 + 100.0 * wave(6.7, i, j, 0); });
  ust.fill_host([&](int i, int j, int) { return 0.3 + 0.1 * wave(7.1, i, j, 0); });
  hfx.fill_host([&](int i, int j, int) { return 100.0 + 50.0 * wave(7.3, i, j, 0); });
  qfx.fill_host([&](int i, int j, int) { return 1e-4 * (1.0 + 0.5 * wave(7.9, i, j, 0)); });
  phb.fill_host([&](int i, int j, int k) { return 9.81 * 1500.0 * k * (1.0 + 0.01 * wave(8.3, i, j, 0)); });
  for (BaseField2* f : {&msftx, &msfty, &msfux, &msfuy, &msfvx, &msfvy})
    f->fill_host([&](int i, int j, int) { return 1.0 + 0.01 * wave(8.9, i, j, 0); });

  std::vector<real> fnm(nz + 1), fnp(nz + 1), dn(nz + 1), dnw(nz + 1), base(nz + 1), zb(nz + 1), c1(nz + 1), c2(nz + 1);
  for (int k = 0; k <= nz; ++k) {
    fnm[k] = real(0.5 + 0.01 * k); fnp[k] = real(1.0) - fnm[k];
    dn[k] = real(-0.1 - 0.002 * k); dnw[k] = real(-0.1 - 0.003 * k);
    base[k] = real(5.0 + k); zb[k] = real(1500.0 * k + 750.0);
    c1[k] = real(1.0 - 0.02 * k); c2[k] = real(10.0 * k);
  }
  const Arr1 Fnm(fnm), Fnp(fnp), Dn(dn), Dnw(dnw), Base(base), Zb(zb), C1(c1), C2(c2);
  const real rdx = real(1.0 / g.dx), rdy = real(0.0);  // rdy 0 in 2-D, as State's
  const real cf1 = real(1.9), cf2 = real(-1.2), cf3 = real(0.3);

  auto pass = [&](bool two_d, Out& o) {
    dif::DiffusionParams p;
    p.diff_opt = 2; p.km_opt = 2; p.damp_opt = 2; p.dampcoef = real(0.2); p.zdamp = real(5000.0);
    p.periodic_x = p.periodic_y = true;
    p.two_d = two_d;
    dif::compute_diff_metrics(p, ph.cview(), phb.view(), o.z.view(), o.rdz.view(), o.rdzw.view(), o.zx.view(),
                              o.zy.view(), rdx, rdy, nx, ny, nz, true);
    dif::cal_deform_and_div(p, u.cview(), v.cview(), w.cview(), Base.view(), Base.view(), o.zx.cview(), o.zy.cview(),
                            o.rdz.cview(), o.rdzw.cview(), msftx.view(), msfty.view(), msfux.view(), msfuy.view(),
                            msfvx.view(), msfvy.view(), Fnm.view(), Fnp.view(), Dn.view(), Dnw.view(), cf1, cf2, cf3,
                            rdx, rdy, o.d11.view(), o.d22.view(), o.d33.view(), o.d12.view(), o.d13.view(),
                            o.d23.view(), o.div.view(), nx, ny, nz);
    dif::cal_titau_vert(rho.cview(), xkmh.cview(), xkmv.cview(), o.d13.cview(), o.d23.cview(), o.d33.cview(),
                        Fnm.view(), Fnp.view(), o.t13.view(), o.t23.view(), o.t33.view(), false, nx, ny, nz, p);
    dif::vertical_diffusion_2(p, o.t13.cview(), o.t23.cview(), o.t33.cview(), th.cview(), Base.view(), xkhv.cview(),
                              rho.cview(), o.rdz.cview(), Fnm.view(), Fnp.view(), Dn.view(), Dnw.view(), o.ru.view(),
                              o.rv.view(), o.rw.view(), o.tt.view(), qv.cview(), o.qt.view(), true, nx, ny, nz, {}, {},
                              xkmv.cview(), false, u.cview(), v.cview(), th.cview(), Base.view(), true, ust.cview(),
                              true, hfx.cview(), true, qfx.cview(), true);
    dif::horizontal_diffusion_2(p, o.d11.cview(), o.d22.cview(), o.d33.cview(), o.d12.cview(), o.d13.cview(),
                                o.d23.cview(), rho.cview(), xkmh.cview(), xkmv.cview(), xkhh.cview(), o.zx.cview(),
                                o.zy.cview(), o.rdz.cview(), o.rdzw.cview(), msftx.view(), msfty.view(), msfux.view(),
                                msfuy.view(), msfvx.view(), msfvy.view(), Fnm.view(), Fnp.view(), Dn.view(),
                                Dnw.view(), cf1, cf2, cf3, rdx, rdy, o.t11.view(), o.t22.view(), o.t33.view(),
                                o.t12.view(), o.t13.view(), o.t23.view(), o.ru.view(), o.rv.view(), o.rw.view(),
                                th.cview(), o.tt.view(), qv.cview(), o.qt.view(), true, nx, ny, nz);
    dif::rk_rayleigh_damp(p, u.cview(), v.cview(), w.cview(), th.cview(), ph.cview(), phb.view(), mut.cview(),
                          muu.cview(), muv.cview(), C1.view(), C2.view(), C1.view(), C2.view(), Base.view(),
                          Base.view(), Base.view(), Zb.view(), o.ru.view(), o.rv.view(), o.rw.view(), o.tt.view(), nx,
                          ny, nz);
    dev_sync();
  };
  Out both(g, gp), once(g, gp);
  pass(false, both);
  pass(true, once);
  const std::vector<const Field3*> a = both.compared(), b = once.compared();
  for (std::size_t n = 0; n < a.size(); ++n)
    if (bytes(*a[n]) != bytes(*b[n])) {
      std::printf("FAIL: %s differs between the launches over rows 0 and 1 and over row 0 once\n", a[n]->name().c_str());
      ++fails;
    }
  std::vector<real> hv, hv0;
  once.rv.download(hv);
  both.rv.download(hv0);
  bool zero = true, touched = false;
  for (real x : hv) zero = zero && x == real(0);
  for (real x : hv0) touched = touched || x != real(0);
  if (!zero) { std::printf("FAIL: rv_tendf written in 2-D (v is not advanced)\n"); ++fails; }
  if (!touched) { std::printf("FAIL: the test's v kernels added nothing (the inputs do not exercise them)\n"); ++fails; }
  {  // the driver (the production path) sets two_d from the grid: 2-D true, 3-D false
    dyn::DiffusionConfig c;
    c.diff_opt = 2; c.km_opt = 2; c.damp_opt = 2;
    Grid g3 = g;
    g3.ny = 6;
    const dyn::DiffusionDriver d2(g, c), d3(g3, c);
    if (!d2.params().two_d || d3.params().two_d) {
      std::printf("FAIL: DiffusionDriver two_d %d on the 2-D grid, %d on the 3-D grid (1, 0 expected)\n",
                  int(d2.params().two_d), int(d3.params().two_d));
      ++fails;
    }
  }
  if (fails == 0) std::printf("test_diffusion_2d: PASS (%zu outputs identical, rv_tendf untouched)\n", a.size());
  return fails == 0 ? 0 : 1;
}
