// SPDX-License-Identifier: GPL-3.0-or-later AND LicenseRef-AER-RRTMG
#include "phys/ra_rrtmg_lw/rrtmg_lw_batch.hpp"

#include <algorithm>
#include <stdexcept>

#include "core/backend.hpp"
#include "phys/ra_rrtmg_common/parkind.hpp"
#include "phys/ra_rrtmg_lw/rrtmg_lw.hpp"

namespace cppwrf::phys {

namespace {

// Kernel index mapping: chunk column ci and a second index x. GPU: ci on threadIdx.x (coalesced
// column-fastest arrays); OpenMP: ci and x are the two collapsed parallel loops.
#if defined(CPPWRF_USE_GPU)
#define LW_CI(a, b, c) (a)
#define LW_X(a, b, c) (c)
inline Range3D lw_range(int n, int nx) { return Range3D{0, n, 0, 1, 0, nx}; }
// the per-column kernels (one thread per column). CUDA: column_for, blocks of one warp (column_block(), 32 x 1)
// spread the few columns of a chunk over more SMs than parallel_for's 64-thread blocks. HIP keeps parallel_for's 64
// (a 32 x 1 block would leave half of each wave64 idle). Each thread's work is unchanged.
#if defined(CPPWRF_USE_HIP)
template <class K> void lw_per_column(int n, const K& k) { parallel_for(lw_range(n, 1), k); }
#else
template <class K> struct LwPerColumn {
  K k;
  CPPWRF_HD void operator()(int a, int) const { k(a, 0, 0); }
};
template <class K> void lw_per_column(int n, const K& k) { column_for(Range2D{0, n, 0, 1}, LwPerColumn<K>{k}); }
#endif
#else
#define LW_CI(a, b, c) (c)
#define LW_X(a, b, c) (b)
inline Range3D lw_range(int n, int nx) { return Range3D{0, 1, 0, nx, 0, n}; }
template <class K> void lw_per_column(int n, const K& k) { parallel_for(lw_range(n, 1), k); }
#endif

// common part of the kernels: the views of chunk column ci (global column col0 + ci)
struct LwChunk {
  LwLayout lay;
  rb* d;
  int* ip;
  int n;     // columns in this chunk
  int col0;  // first global column
  CPPWRF_FORCEINLINE LwViews views(int ci) const { return lay.views(d, ip, ci, n); }
};

struct KLwPrep {
  LwChunk ch;
  RrtmgLwCallConfig c;
  LwBatchInput in;
  const RrtmgLwTables* t;
  const RrtmgLwConsts* k;
  rb* o3_out;  // LwBatchOutput::o3
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    const int ci = LW_CI(a, b, cc);
    const int col = ch.col0 + ci, nc = in.ncol;
    LwColumnIn x{};
    x.o3_out = o3_out ? SD{o3_out + col, nc} : SD{nullptr, 0};
    x.tsk = in.tsk[col]; x.emiss = in.emiss[col]; x.xland = in.xland[col]; x.xice = in.xice[col];
    x.snow = in.snow[col]; x.xlat = in.xlat[col];
    x.dz8w = col_view(in.dz8w, col, nc);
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
    rrtmg_lw_prep(c, x, ch.views(ci), *t, *k, false);
  }
};

// setcoef per (column, layer): the serial per-column prep is latency-bound, its layer loop runs here in parallel
struct KLwSetcoef {
  LwChunk ch;
  const rb* tsk;
  const RrtmgLwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    const int ci = LW_CI(a, b, cc);
    rrtmg_lw_setcoef_stage(LW_X(a, b, cc), tsk[ch.col0 + ci], ch.views(ci), *t);
  }
};

// taumol per (column, layer) in band groups [B0, B1), one kernel each (cldprmc with the first): all 16 bands inlined
// in one kernel took ~250 registers per thread; every value is computed by the same band routine from the same
// inputs whatever the grouping (rrtmg_lw_layer)
template <int B0, int B1>
struct KLwLayer {
  LwChunk ch;
  int nlayers;
  const RrtmgLwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    rrtmg_lw_layer<B0, B1>(nlayers, LW_X(a, b, cc), ch.views(LW_CI(a, b, cc)), *t);
  }
};

// rtrnmc per g-point: the sweeps of 140 g-points run in parallel (the band loop's g-points one after another
// were a chain of 2..16 sweeps per thread); KLwLevel adds them per band in g-point order and forms the level's fluxes
template <int MAX_LAY>
struct KLwGpoint {
  LwChunk ch;
  int nlayers;
  const RrtmgLwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    rrtmg_lw_gpointstage<MAX_LAY>(nlayers, LW_X(a, b, cc), ch.views(LW_CI(a, b, cc)), *t);
  }
};

struct KLwLevel {
  LwChunk ch;
  int nlayers;
  const RrtmgLwTables* t;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    const LwViews v = ch.views(LW_CI(a, b, cc));
    const int lev = LW_X(a, b, cc);
    rrtmg_lw_bandsum_level(nlayers, lev, v, *t);
  }
};

struct KLwFinish {
  LwChunk ch;
  RrtmgLwCallConfig c;
  LwBatchInput in;
  LwBatchOutput out;
  CPPWRF_HD void operator()(int a, int b, int cc) const {
    const int ci = LW_CI(a, b, cc);
    const int col = ch.col0 + ci, nc = in.ncol;
    const LwColumnOut o = rrtmg_lw_finish(c, ch.views(ci), col_view(in.pi3d, col, nc),
                                          SD{out.rthraten + col, nc},
                                          out.rthratenc ? SD{out.rthratenc + col, nc} : SD{nullptr, 0});
    out.glw[col] = o.glw;
    if (out.cf) out.cf[col] = o.lwcf;
    if (out.olr) out.olr[col] = o.olr;
    if (out.diag) {
      const rb d[8] = {o.lwupt, o.lwuptc, o.lwdnt, o.lwdntc, o.lwupb, o.lwupbc, o.lwdnb, o.lwdnbc};
      for (int q = 0; q < 8; ++q) out.diag[std::size_t(q) * nc + col] = d[q];
    }
  }
};

}  // namespace

RrtmgLwBatch::RrtmgLwBatch(const RrtmgLwTables& tables, int nlayers, int ncol)
    : lay_(nlayers, false), chunk_(rrtmg_chunk_columns(ncol, lay_.nd * sizeof(rb) + lay_.ni * sizeof(int))) {
  if (nlayers > RRTMG_LW_SWEEP_MAX) throw std::runtime_error("RRTMG LW: too many layers");
  d_tables_ = static_cast<RrtmgLwTables*>(rrtmg_shared_dev_copy(&tables, sizeof(RrtmgLwTables)));
  d_consts_ = static_cast<RrtmgLwConsts*>(rrtmg_shared_dev_copy(&rrtmg_lw_consts(), sizeof(RrtmgLwConsts)));
  work_ = std::make_unique<RrtmgScratch>(lay_.nd * std::size_t(chunk_), lay_.ni * std::size_t(chunk_));
}

RrtmgLwBatch::~RrtmgLwBatch() {
  rrtmg_shared_dev_release(d_tables_);
  rrtmg_shared_dev_release(d_consts_);
}

void RrtmgLwBatch::run(const RrtmgLwCallConfig& c, const LwBatchInput& in, const LwBatchOutput& out) {
  if (c.nlayers != lay_.nl) throw std::runtime_error("RrtmgLwBatch: nlayers differs from the constructor's");
  rb* const d = work_->d();
  int* const ip = work_->i();
  const tile::Whole whole;  // (chunk column, x) index space
  const int col_end = in.col_end < 0 ? in.ncol : in.col_end;
  for (int col0 = in.col_begin; col0 < col_end; col0 += chunk_) {
    const int n = ::cppwrf::std_min(chunk_, col_end - col0);
    const LwChunk ch{lay_, d, ip, n, col0};
    lw_per_column(n, KLwPrep{ch, c, in, d_tables_, d_consts_, out.o3});
    parallel_for(lw_range(n, c.nlayers), KLwSetcoef{ch, in.tsk, d_tables_});
#if defined(CPPWRF_USE_GPU)
    parallel_for(lw_range(n, c.nlayers), KLwLayer<0, 3>{ch, c.nlayers, d_tables_});
    parallel_for(lw_range(n, c.nlayers), KLwLayer<3, 6>{ch, c.nlayers, d_tables_});
    parallel_for(lw_range(n, c.nlayers), KLwLayer<6, 10>{ch, c.nlayers, d_tables_});
    parallel_for(lw_range(n, c.nlayers), KLwLayer<10, 13>{ch, c.nlayers, d_tables_});
    parallel_for(lw_range(n, c.nlayers), KLwLayer<13, 16>{ch, c.nlayers, d_tables_});
#else
    parallel_for(lw_range(n, c.nlayers), KLwLayer<0, 16>{ch, c.nlayers, d_tables_});
#endif
    if (c.nlayers <= 60)
      parallel_for(lw_range(n, 140), KLwGpoint<60>{ch, c.nlayers, d_tables_});
    else
      parallel_for(lw_range(n, 140), KLwGpoint<RRTMG_LW_SWEEP_MAX>{ch, c.nlayers, d_tables_});
    parallel_for(lw_range(n, c.nlayers + 1), KLwLevel{ch, c.nlayers, d_tables_});
    lw_per_column(n, KLwFinish{ch, c, in, out});
  }
}

}  // namespace cppwrf::phys
