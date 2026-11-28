// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The filter of WRF's spectral nudging (phys/module_fdda_spnudging.F spectral_nudging_filter_3dx / _3dy and
// spectralnudgingfilterfft2dncar, the serial path), on a row or column of the analysis differences. Shared by the
// model (src/phys/driver/fdda_driver.cpp) and its test against WRF's Fortran (tests/phys/fftpack5/).
#include <cstddef>

#include "core/backend.hpp"
#include "phys/fdda/fftpack5.hpp"

namespace cppwrf::phys::fdda {

// dif(i, j, k) of WRF's dif_analysis on the transform's grid: nxf = e_we points per row (i = 0..nx-1 used, i = nx the
// zero WRF's filter puts at ide), nyf = e_sn rows (j = ny likewise)
template <class R> struct SnGridT {
  R* dif;
  int nxf, nyf;
  CPPWRF_HD R& at(int i, int j, int k) const { return dif[i + std::size_t(nxf) * (j + std::size_t(nyf) * k)]; }
};
using SnGrid = SnGridT<real>;

// spectral_nudging_filter_3dx / _3dy + spectralnudgingfilterfft2dncar for one row (x: row j of level k; y: column
// i of level k): the sheet (n values, the last 0), rfftmf, the wave numbers above nwave times 0 (fp = 0.), rfftmb.
// Each sequence of FFTPACK5's multiple transform is computed on its own (lot 1 here, the levels in WRF).
struct KSnFilter {
  SnGrid d;
  float* scratch;           // 2 n per row: the sheet and FFTPACK's work array
  float* wsave;             // rfftmi of n (n + 15)
  int n, nwave, ny_rows;    // ny_rows: the rows (x: ny, y: nx) of one level
  bool along_x;
  CPPWRF_HD void operator()(int row, int k) const {
    float* r = scratch + std::size_t(2) * n * (row + std::size_t(ny_rows) * k);
    float* w = r + n;
    for (int m = 0; m < n - 1; ++m) r[m] = along_x ? d.at(m, row, k) : d.at(row, m, k);
    r[n - 1] = 0.f;
    namespace fp = ::cppwrf::phys::fftpack5;
    fp::rfftmf<float>(1, n, n, 1, r, n, wsave, n + 15, w, n, 0);
    int nh = 1 + 2 * nwave;
    nh = nh > 0 ? nh : 0;
    nh = nh < n ? nh : n;
    for (int m = nh; m < n; ++m) r[m] = 0.f * r[m];  // fin = fp * fin with fp = 0. (fp = 1. leaves fin as it is)
    fp::rfftmb<float>(1, n, n, 1, r, n, wsave, n + 15, w, n, 0);
    for (int m = 0; m < n - 1; ++m) (along_x ? d.at(m, row, k) : d.at(row, m, k)) = r[m];
  }
};

}  // namespace cppwrf::phys::fdda
