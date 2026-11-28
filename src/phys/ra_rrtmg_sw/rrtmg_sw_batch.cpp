// SPDX-License-Identifier: GPL-3.0-or-later AND LicenseRef-AER-RRTMG
#include "phys/ra_rrtmg_sw/rrtmg_sw_batch.hpp"

#include <algorithm>
#include <stdexcept>

#include "core/backend.hpp"
#include "phys/ra_rrtmg_common/parkind.hpp"
#include "phys/ra_rrtmg_lw/rrtmg_lw.hpp"

namespace cppwrf::phys {

namespace {

// chunk column ci on threadIdx.x (GPU) or as the outer collapsed loop (OpenMP)
#if defined(CPPWRF_USE_GPU)
#define SW_CI(a, c) (a)
#define SW_X(b, c) (c)
inline Range3D sw_range(int n, int nx) { return Range3D{0, n, 0, 1, 0, nx}; }
// the per-column kernels (one thread per column). CUDA: column_for, blocks of one warp (column_block(), 32 x 1)
// spread the few columns of a chunk over more SMs than parallel_for's 64-thread blocks. HIP keeps parallel_for's 64
// (a 32 x 1 block would leave half of each wave64 idle). Each thread's work is unchanged.
#if defined(CPPWRF_USE_HIP)
template <class K> void sw_per_column(int n, const K& k) { parallel_for(sw_range(n, 1), k); }
#else
template <class K> struct SwPerColumn {
  K k;
  CPPWRF_HD void operator()(int a, int) const { k(a, 0, 0); }
};
template <class K> void sw_per_column(int n, const K& k) { column_for(Range2D{0, n, 0, 1}, SwPerColumn<K>{k}); }
#endif
#else
#define SW_CI(a, c) (c)
#define SW_X(b, c) (b)
inline Range3D sw_range(int n, int nx) { return Range3D{0, 1, 0, nx, 0, n}; }
template <class K> void sw_per_column(int n, const K& k) { parallel_for(sw_range(n, 1), k); }
#endif

struct SwChunk {
  SwLayout lay;
  rb* d;
  int* ip;
  int n;
  int col0;
  CPPWRF_FORCEINLINE SwViews views(int ci) const { return lay.views(d, ip, ci, n); }
};

struct KSwPrep {
  SwChunk ch;
  RrtmgSwCallConfig c;
  SwBatchInput in;
  const RrtmgSwTables* t;
  const RrtmgLwConsts* k;
  CPPWRF_HD void operator()(int a, int, int cc) const {
    const int ci = SW_CI(a, cc);
    const int col = ch.col0 + ci, nc = in.ncol;
    SwColumnIn x{};
    x.coszen = in.coszen[col]; x.albedo = in.albedo[col]; x.xland = in.xland[col]; x.xice = in.xice[col];
    x.snow = in.snow[col]; x.xlat = in.xlat[col]; x.dz8w = col_view(in.dz8w, col, nc);
    x.p8w = col_view(in.p8w, col, nc); x.t8w = col_view(in.t8w, col, nc); x.p3d = col_view(in.p3d, col, nc);
    x.pi3d = col_view(in.pi3d, col, nc); x.t3d = col_view(in.t3d, col, nc); x.qv3d = col_view(in.qv, col, nc);
    x.cldfra3d = col_view(in.cldfra, col, nc); x.o33d = col_view(in.o3, col, nc);
    x.has_qc = in.qc != nullptr; x.has_qi = in.qi != nullptr; x.has_qs = in.qs != nullptr;
    x.qc3d = x.has_qc ? col_view(in.qc, col, nc) : SD{nullptr, 0};
    x.qi3d = x.has_qi ? col_view(in.qi, col, nc) : SD{nullptr, 0};
    x.qs3d = x.has_qs ? col_view(in.qs, col, nc) : SD{nullptr, 0};
    x.split3 = in.split3;
    x.qr3d = in.split3 ? col_view(in.qr, col, nc) : SD{nullptr, 0};
    x.re_cloud = in.re_cloud ? col_view(in.re_cloud, col, nc) : SD{nullptr, 0};
    x.re_ice = in.re_ice ? col_view(in.re_ice, col, nc) : SD{nullptr, 0};
    x.re_snow = in.re_snow ? col_view(in.re_snow, col, nc) : SD{nullptr, 0};
    rrtmg_sw_prep(c, x, ch.views(ci), *t, *k, false);
  }
};

// inatm_sw and setcoef_sw per (column, layer), taumol_sw's solar-source layers per column, taumol_sw per (column,
// layer): the column prep's serial layer loops (KSwPrep was latency-bound) in parallel, the same operations per value
struct KSwSetcoef {
  SwChunk ch;
  const RrtmgSwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const { rrtmg_sw_setcoef_stage(SW_X(b, cc), ch.views(SW_CI(a, cc)), *t); }
};

struct KSwSolfr {
  SwChunk ch;
  int nlayers;
  const RrtmgSwTables* t;
  CPPWRF_HD void operator()(int a, int, int cc) const { rrtmg_sw_solfr_stage(nlayers, ch.views(SW_CI(a, cc)), *t); }
};

struct KSwLayer {
  SwChunk ch;
  int nlayers;
  const RrtmgSwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    rrtmg_sw_layer(nlayers, SW_X(b, cc), ch.views(SW_CI(a, cc)), *t);
  }
};

template <int ML>
struct KSwGpoint {
  SwChunk ch;
  RrtmgSwCallConfig c;
  const RrtmgSwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    rrtmg_sw_gpoint<ML>(c, SW_X(b, cc), ch.views(SW_CI(a, cc)), *t);
  }
};

struct KSwLevel {
  SwChunk ch;
  const RrtmgSwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const { rrtmg_sw_level(SW_X(b, cc), ch.views(SW_CI(a, cc)), *t); }
};

struct KSwFinish {
  SwChunk ch;
  RrtmgSwCallConfig c;
  SwBatchInput in;
  SwBatchOutput out;
  CPPWRF_HD void operator()(int a, int, int cc) const {
    const int ci = SW_CI(a, cc);
    const int col = ch.col0 + ci, nc = in.ncol;
    const SwColumnOut o =
        rrtmg_sw_finish(c, ch.views(ci), col_view(in.pi3d, col, nc), SD{out.rthraten + col, nc},
                        out.rthratenc ? SD{out.rthratenc + col, nc} : SD{nullptr, 0});
    out.gsw[col] = o.gsw;
    if (out.cf) out.cf[col] = o.swcf;
    if (out.diag) {
      const rb d[8] = {o.swupt, o.swuptc, o.swdnt, o.swdntc, o.swupb, o.swupbc, o.swdnb, o.swdnbc};
      for (int q = 0; q < 8; ++q) out.diag[std::size_t(q) * nc + col] = d[q];
    }
    if (out.sfc) {
      const rb d[7] = {o.swvisdir, o.swvisdif, o.swnirdir, o.swnirdif, o.swddir, o.swddif, o.swddirc};
      for (int q = 0; q < 7; ++q) out.sfc[std::size_t(q) * nc + col] = d[q];
    }
  }
};

}  // namespace

RrtmgSwBatch::RrtmgSwBatch(const RrtmgSwTables& tables, int nlayers, int ncol)
    : lay_(nlayers), chunk_(rrtmg_chunk_columns(ncol, lay_.nd * sizeof(rb) + lay_.ni * sizeof(int))) {
  if (nlayers > RRTMG_SW_COL_MAX) throw std::runtime_error("RRTMG SW: too many layers");
  d_tables_ = static_cast<RrtmgSwTables*>(rrtmg_shared_dev_copy(&tables, sizeof(RrtmgSwTables)));
  d_consts_ = static_cast<RrtmgLwConsts*>(rrtmg_shared_dev_copy(&rrtmg_lw_consts(), sizeof(RrtmgLwConsts)));
  work_ = std::make_unique<RrtmgScratch>(lay_.nd * std::size_t(chunk_), lay_.ni * std::size_t(chunk_));
}

RrtmgSwBatch::~RrtmgSwBatch() {
  rrtmg_shared_dev_release(d_tables_);
  rrtmg_shared_dev_release(d_consts_);
}

void RrtmgSwBatch::run(const RrtmgSwCallConfig& c, const SwBatchInput& in, const SwBatchOutput& out) {
  if (c.nlayers != lay_.nl) throw std::runtime_error("RrtmgSwBatch: nlayers differs from the constructor's");
  rb* const d = work_->d();
  int* const ip = work_->i();
  const tile::Whole whole;  // (chunk column, x) index space
  const int col_end = in.col_end < 0 ? in.ncol : in.col_end;
  for (int col0 = in.col_begin; col0 < col_end; col0 += chunk_) {
    const int n = ::cppwrf::std_min(chunk_, col_end - col0);
    const SwChunk ch{lay_, d, ip, n, col0};
    sw_per_column(n, KSwPrep{ch, c, in, d_tables_, d_consts_});
    parallel_for(sw_range(n, c.nlayers), KSwSetcoef{ch, d_tables_});
    sw_per_column(n, KSwSolfr{ch, c.nlayers, d_tables_});
    parallel_for(sw_range(n, c.nlayers), KSwLayer{ch, c.nlayers, d_tables_});
    if (c.nlayers <= 48)
      parallel_for(sw_range(n, 112), KSwGpoint<48>{ch, c, d_tables_});
    else
      parallel_for(sw_range(n, 112), KSwGpoint<RRTMG_SW_COL_MAX>{ch, c, d_tables_});
    parallel_for(sw_range(n, c.nlayers + 1), KSwLevel{ch, d_tables_});
    sw_per_column(n, KSwFinish{ch, c, in, out});
  }
}

}  // namespace cppwrf::phys
