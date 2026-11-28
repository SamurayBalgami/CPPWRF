// SPDX-License-Identifier: GPL-3.0-or-later
// The decomposition's field registry and its reductions over the workers (core/tiles.cpp), on 2 x 1 tiles:
// (a) a worker finds a field by the data pointer of its views (element (0, 0, 0), outside the allocation of a patch
//     that does not start at the domain's origin): no two live fields may have the same one, else exchange_ptrs and
//     wrap_line would exchange the wrong field. A new field whose view data pointer is taken gets another allocation
//     (tile::data_taken / alloc_view_unique); the registry drops a field's address only for that field. The exchange
//     by the view's data pointer fills the halo column at the boundary between the workers.
// (b) tile::max_each leaves the same bits on every worker, a NaN of one worker and signed zeros included.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <mutex>
#include <vector>

#include "core/field.hpp"
#include "core/tiles.hpp"

using namespace cppwrf;
static int fails = 0;
static std::mutex m;
#define CHECK(c, ...)                                                                                  \
  do {                                                                                                 \
    if (!(c)) {                                                                                        \
      const std::lock_guard<std::mutex> lk(m);                                                        \
      std::printf("FAIL %s:%d %s: ", __FILE__, __LINE__, #c); std::printf(__VA_ARGS__); std::printf("\n"); \
      ++fails;                                                                                         \
    }                                                                                                  \
  } while (0)

namespace {
std::uintptr_t addr(const void* p) { return reinterpret_cast<std::uintptr_t>(p); }
thread_local bool (*g_real)(std::uintptr_t) = nullptr;  // the registry's hook
thread_local std::uintptr_t g_rejected = 0;             // the data pointer the test hook reported taken
bool test_taken(std::uintptr_t a) {  // the first query: taken (as if another field had that view data pointer)
  if (g_rejected == 0) { g_rejected = a; return true; }
  return g_real(a);
}
}  // namespace

int main() {
  tile::Options o;
  o.px = 2;
  o.py = 1;
  std::vector<std::vector<double>> got(2);
  tile::run(o, [&](int t) {
    Grid g;
    g.nx = 42; g.ny = 27; g.nz = 4; g.dx = g.dy = 1000.0; g.bc_x = BC::Periodic; g.bc_y = BC::Periodic;
    tile::set_domain(g);
    CHECK(tile::data_taken != nullptr, "worker %d: no data_taken hook", t);
    {  // (a)
      Field3 a(g, Stagger::M, "a");
      Field2 b(g, Stagger::U, "b");
      CHECK(tile::data_taken(addr(a.data())) && tile::data_taken(addr(b.data())), "worker %d: live fields not found", t);
      CHECK(a.data() != b.data(), "worker %d: two fields share a view data pointer", t);
      std::uintptr_t first = 0;
      {
        Field3 c(g, Stagger::U, "c");
        first = addr(c.data());
      }
      CHECK(!tile::data_taken(first), "worker %d: a freed field's address is still registered", t);
      // the next field: its first allocation's view data pointer is reported taken
      g_real = tile::data_taken;
      g_rejected = 0;
      tile::data_taken = &test_taken;
      Field3 c2(g, Stagger::U, "c2");
      tile::data_taken = g_real;
      CHECK(g_rejected != 0, "worker %d: the hook was not asked", t);
      CHECK(addr(c2.data()) != g_rejected, "worker %d: the field kept a taken view data pointer", t);
      CHECK(tile::data_taken(addr(c2.data())), "worker %d: the new field is not registered by its view", t);
      CHECK(tile::field_index(c2.base()) == tile::field_index(a.base()) + 3,
            "worker %d: the retried allocation changed the field count (%d vs %d)", t, tile::field_index(c2.base()),
            tile::field_index(a.base()));
      auto val = [](int i, int j, int k) { return 1000.0 * k + 37.0 * j + i + 1.0; };  // never 0
      // the worker's own points (tile::ctx); its halo 0 (fill_host fills the window, halo included)
      c2.fill_host([&](int i, int j, int k) { return i >= tile::ctx.i0 && i < tile::ctx.i1 ? val(i, j, k) : 0.0; });
      tile::exchange_ptrs({c2.view().p});  // by the view's data pointer (as diffusion's exchanges)
      {  // a halo column inside the other worker's points (owned: tile::ctx) came from the other worker
        const Layout& L = c2.layout();
        const int ic = t == 0 ? tile::ctx.i1 + 1 : tile::ctx.i0 - 2;
        std::vector<real> h;
        c2.download(h);
        int bad = 0;
        for (int k = 0; k < L.nz; ++k)
          for (int j = L.j0(); j < L.j1(); ++j)
            if (h[L.index(ic, j, k)] != real(val(ic, j, k))) ++bad;
        CHECK(ic >= 0 && ic < L.nx && bad == 0, "worker %d: exchange_ptrs by view left %d halo points of column %d unset",
              t, bad, ic);
      }
      tile::exchange_base(c2.base());
    }
    {  // (b)
      const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
      std::vector<double> v = t == 0 ? std::vector<double>{nan, -inf, 1.0, 0.0, -inf, 3.0}
                                     : std::vector<double>{-inf, 2.0, -inf, -0.0, nan, 4.0};
      tile::max_each(v.data(), v.size());
      got[std::size_t(t)] = v;
    }
    return 0;
  });
  CHECK(got[0].size() == 6 && got[1].size() == 6, "max_each results missing");
  if (got[0].size() == 6 && got[1].size() == 6) {
    CHECK(std::memcmp(got[0].data(), got[1].data(), 6 * sizeof(double)) == 0, "max_each: the workers' bits differ");
    CHECK(std::isnan(got[0][0]) && std::isnan(got[0][4]), "max_each: a worker's NaN lost");
    CHECK(got[0][1] == 2.0 && got[0][2] == 1.0 && got[0][5] == 4.0, "max_each: wrong maximum");
    CHECK(got[0][3] == 0.0 && !std::signbit(got[0][3]), "max_each: of +0 and -0 worker 0's +0 expected");
  }
  if (fails == 0) std::printf("test_tiles_registry: PASS\n");
  return fails == 0 ? 0 : 1;
}
