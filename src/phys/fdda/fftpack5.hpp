// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// FFTPACK5 (WRF v4.8.0 external/fftpack/fftpack5), the subset of WRF's spectral nudging: rfftmi / rfftmf / rfftmb
// (multiple real forward / backward transforms) with mrfti1, mrftf1 / mrftb1, mradf2..5 / mradb2..5, mradfg / mradbg,
// xercon. The routines are fftpack5_gen.hpp, generated statement by statement by tools/fftpack5_to_cpp.py; this header
// gives them the intrinsics as gfortran compiles them in WRF (FFTPACK is built at -O0, so every operation is one IEEE
// operation in the operands' type):
//   - real(kind=4) arrays and variables are float in both WRF builds; literals without a kind (2.0E+00) are the
//     template type L: float in WRF's default build, double in the -r8 build (-fdefault-real-8), which therefore
//     computes e.g. mradf5's cos(2.0E+00 * arg) as glibc's double cos of a double, rounded to float;
//   - cos / sin / log of a float are glibc's cosf / sinf / logf, of a double glibc's cos / sin;
//   - atan(1.0E+00) and sqrt(2.0E+00) are folded by gfortran, correctly rounded in the literal's kind.
#include <cstdint>

#include "core/glibc_math.hpp"
#include "core/glibc_mathf.hpp"

#if defined(__CUDACC__) || defined(__HIP__)
#define FFTPACK5_HD __host__ __device__ inline
#else
#define FFTPACK5_HD inline
#endif

namespace cppwrf::phys::fftpack5 {

FFTPACK5_HD float fcos(float x) { return ::cppwrf::glibcf::cosf(x); }
FFTPACK5_HD float fsin(float x) { return ::cppwrf::glibcf::sinf(x); }
FFTPACK5_HD float flog(float x) { return ::cppwrf::glibcf::logf(x); }
FFTPACK5_HD double fcos(double x) { return ::cppwrf::glibc::cos(x); }
FFTPACK5_HD double fsin(double x) { return ::cppwrf::glibc::sin(x); }

template <class T> FFTPACK5_HD T fold_atan1();
template <> FFTPACK5_HD float fold_atan1<float>() { return 0x1.921fb6p-1f; }            // atan(1.0E+00), float
template <> FFTPACK5_HD double fold_atan1<double>() { return 0x1.921fb54442d18p-1; }   // atan(1.0D+00), double
template <class T> FFTPACK5_HD T fold_sqrt2();
template <> FFTPACK5_HD float fold_sqrt2<float>() { return 0x1.6a09e6p+0f; }           // sqrt(2.0E+00), float
template <> FFTPACK5_HD double fold_sqrt2<double>() { return 0x1.6a09e667f3bcdp+0; }   // sqrt(2.0E+00), double

FFTPACK5_HD int fmod_i(int a, int b) { return a % b; }                            // Fortran MOD of integers
FFTPACK5_HD int ftrunc_i(float x) { return static_cast<int>(x); }                 // INT: toward zero
FFTPACK5_HD int ftrunc_i(double x) { return static_cast<int>(x); }
// the iteration count of DO v = a, b, s, fixed when the loop starts
FFTPACK5_HD int fortran_trips(int a, int b, int s) {
  const int t = (b - a + s) / s;
  return t > 0 ? t : 0;
}
// xerfft: WRF stops (wrf_error_fatal). The callers check every length before (spectral nudging's sizes are the
// domain's), so this is not reached; the error code ier is returned as in FFTPACK.
FFTPACK5_HD void xerfft(int) {}

}  // namespace cppwrf::phys::fftpack5

#include "phys/fdda/fftpack5_gen.hpp"
