// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cmath>
// Minimal single-source execution backend (CPU/OpenMP or CUDA).
//   parallel_for(Range3D, k)  : k(i,j,k) for every cell, cells independent.
//   column_for(Range2D, k)    : k(i,j) once per column (vertical sweeps in registers).
//   Reducer::max/sum(Range3D, f): f(i,j,k)->double; deterministic (per-k partials,
//                                 combined on the host in fixed order).
// Ranges are half-open. Kernels are trivially-copyable structs, no virtuals/exceptions.
#include <climits>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <type_traits>
#include <typeinfo>
#include <stdexcept>
#include <vector>

#include "core/gpu_runtime.hpp"
#include "core/precision.hpp"  // CPPWRF_SPLIT_PATHS (kFuseMulAdd below, the column-work and stage gates)

#if defined(CPPWRF_GPUCC)
#define CPPWRF_HD __host__ __device__
#define CPPWRF_DEV __device__
#define CPPWRF_FORCEINLINE __host__ __device__ __forceinline__
#else
#define CPPWRF_HD
#define CPPWRF_DEV
#define CPPWRF_FORCEINLINE inline
#endif

#if defined(__GNUC__) || defined(__clang__) || defined(CPPWRF_GPUCC)
#define CPPWRF_RESTRICT __restrict__
#else
#define CPPWRF_RESTRICT
#endif

// GPU FP64 build: glibc's libm and libmvec algorithms on the device and the host (core/glibc_math.hpp), the
// results of WRF's real*8 build and of the CPU build; CMake option CPPWRF_CUDA_GLIBC_MATH / CPPWRF_HIP_GLIBC_MATH
// (default ON; OFF: CPPWRF_CUDA_LIBM / CPPWRF_HIP_LIBM, device math library). The kernels call the math library as
// cppwrf::libm (core/libm.hpp).
// GPU FP32 identity build (CPPWRF_FP32_IDENTITY; default for GPU FP32 builds: CPPWRF_CUDA_FP32_IDENTITY /
// CPPWRF_HIP_FP32_IDENTITY default ON): the CPU FP32 build's arithmetic and math on the device, bit for bit: glibc's
// double functions as in the FP64 build, glibc's float functions (core/glibc_mathf.hpp) and libmvec's 4-lane float
// functions (core/libmvec_f4.hpp) on the device.
#if defined(CPPWRF_FP32_IDENTITY) && \
    (!defined(CPPWRF_USE_GPU) || defined(CPPWRF_DOUBLE) || defined(CPPWRF_CUDA_LIBM) || defined(CPPWRF_HIP_LIBM))
#error "CPPWRF_FP32_IDENTITY: GPU FP32 builds with glibc's math only"
#endif
#if defined(CPPWRF_USE_GPU) && (defined(CPPWRF_DOUBLE) || defined(CPPWRF_FP32_IDENTITY)) && \
    !defined(CPPWRF_CUDA_LIBM) && !defined(CPPWRF_HIP_LIBM)
#define CPPWRF_GLIBC_MATH 1
#endif
#include "core/libm.hpp"
// the device's float functions: glibc's in the default identity build, or device libm in the fast build (CPPWRF_GF)
#if defined(CPPWRF_FP32_IDENTITY)
#include "core/glibc_mathf_compat.hpp"
#define CPPWRF_GF(f) ::cppwrf::glibcf::f
#else
#define CPPWRF_GF(f) ::f
#endif

// pow in the working precision on host and device (powf for float, as Fortran REAL ** REAL);
// unqualified pow(float, float) would resolve to the double C function on the host.
CPPWRF_HD inline float rpow(float a, float b) {
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(powf)(a, b);
#else
  return std::pow(a, b);
#endif
}
CPPWRF_HD inline float rlog(float a) {
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(logf)(a);
#else
  return std::log(a);
#endif
}
CPPWRF_HD inline double rlog(double a) {
#if defined(CPPWRF_GLIBC_MATH)
  return cppwrf::libm::log(a);
#elif defined(CPPWRF_DEVICE_CODE)
  return ::log(a);
#else
  return std::log(a);
#endif
}
CPPWRF_HD inline double rpow(double a, double b) {
#if defined(CPPWRF_GLIBC_MATH)
  return cppwrf::libm::pow_d(a, b);
#elif defined(CPPWRF_DEVICE_CODE)
  return ::pow(a, b);
#else
  return std::pow(a, b);
#endif
}
// gfortran's NINT on x86-64 (lround / lroundf): LONG_MIN for NaN, +-Inf and values at or beyond 2^63. The device's
// conversion saturates (+Inf -> LONG_MAX, whose int is -1, where the CPU's int is 0): the same result on both. Below
// -2^63 x86 gives LONG_MIN too; CUDA's conversion saturates there to the same value, while an AMD GPU has no 64-bit
// conversion instruction (an out-of-range double -> long is undefined in LLVM): the HIP device tests that side as well.
CPPWRF_HD inline long lround_x86(double x) {
#if defined(CPPWRF_DEVICE_CODE)
  if (!(x < 9223372036854775808.0)) return LONG_MIN;
#if defined(__HIP_DEVICE_COMPILE__)
  if (x < -9223372036854775808.0) return LONG_MIN;
#endif
  return ::lround(x);
#else
  return std::lround(x);
#endif
}
CPPWRF_HD inline long lround_x86(float x) {
#if defined(CPPWRF_DEVICE_CODE)
  if (!(x < 9223372036854775808.0f)) return LONG_MIN;
#if defined(__HIP_DEVICE_COMPILE__)
  if (x < -9223372036854775808.0f) return LONG_MIN;
#endif
  return ::lroundf(x);
#else
  return std::lround(x);
#endif
}
// a < b ? a : b and a > b ? a : b: the comparison and the selection as written, the value the CPU build's minsd /
// maxsd (or compare and blend) gives, on the host and the device alike: b when a == b (+0.0 against -0.0) and when
// either operand is a NaN, the selected operand's bits unchanged (a NaN's sign and payload included). On the CUDA
// device the C++ conditional is not kept as written: nvcc folds a comparison with a constant into PTX min / max
// (nvcc 12.4 and 13.0, -O3 --fmad=false: `x < 0.0 ? x : 0.0` is `min.f64 %fd2, %fd1, 0d0000000000000000`,
// std::min(0.0, x) likewise), and min / max order -0.0 below +0.0 and return the non-NaN operand: c_min(-0.0, 0.0)
// would be -0.0 on the device and +0.0 on the CPU. A floating-point setp + selp in PTX is not safe either: ptxas
// (13.0 and 13.1, sm_89 and sm_120) folds `setp.lt.f32 p, 0, x; selp.f32 r, 0, x, p` into FMNMX.NAN RZ, x, which
// returns the canonical NaN 0x7fffffff for a NaN x where x86 returns x itself. So the device compares and selects
// in the integer domain, in inline PTX (no floating-point instruction that nvcc or ptxas could turn into a min /
// max): each operand's bits become a signed key, its magnitude with the sign applied (+0.0 and -0.0 both 0, the
// order of the non-NaN values kept, subnormals included), a NaN (magnitude above infinity's) makes the comparison
// false, and selp.b32 / selp.b64 picks the operand's bits. Other types and the host: the conditional itself (the
// host's code unchanged). tests/unit/test_device_minmax.cpp checks them bit for bit (NaN sign and payload included)
// on +-0, subnormals, infinities, NaNs and ordinary operands, with variables and with constants in the call.
namespace cppwrf {
#if defined(__CUDA_ARCH__)
namespace detail {
// CPPWRF_SEL_BITS32 / 64(cmp): a cmp b (lt or gt; false when either is a NaN) ? a : b on the operands' bits
#define CPPWRF_SEL_BITS32(cmp)                                                                                     \
  "{\n\t.reg .b32 ma, mb, sa, sb;\n\t.reg .pred p, na, nb;\n\t"                                                \
  "and.b32 ma, %1, 0x7fffffff;\n\tand.b32 mb, %2, 0x7fffffff;\n\t"                                               \
  "setp.gt.u32 na, ma, 0x7f800000;\n\tsetp.gt.u32 nb, mb, 0x7f800000;\n\t"                                       \
  "shr.s32 sa, %1, 31;\n\tshr.s32 sb, %2, 31;\n\t"                                                              \
  "xor.b32 ma, ma, sa;\n\tsub.s32 ma, ma, sa;\n\txor.b32 mb, mb, sb;\n\tsub.s32 mb, mb, sb;\n\t"               \
  "or.pred na, na, nb;\n\tsetp." cmp ".and.s32 p, ma, mb, !na;\n\tselp.b32 %0, %1, %2, p;\n\t}"
#define CPPWRF_SEL_BITS64(cmp)                                                                                     \
  "{\n\t.reg .b64 ma, mb, sa, sb;\n\t.reg .pred p, na, nb;\n\t"                                                \
  "and.b64 ma, %1, 0x7fffffffffffffff;\n\tand.b64 mb, %2, 0x7fffffffffffffff;\n\t"                               \
  "setp.gt.u64 na, ma, 0x7ff0000000000000;\n\tsetp.gt.u64 nb, mb, 0x7ff0000000000000;\n\t"                       \
  "shr.s64 sa, %1, 63;\n\tshr.s64 sb, %2, 63;\n\t"                                                              \
  "xor.b64 ma, ma, sa;\n\tsub.s64 ma, ma, sa;\n\txor.b64 mb, mb, sb;\n\tsub.s64 mb, mb, sb;\n\t"               \
  "or.pred na, na, nb;\n\tsetp." cmp ".and.s64 p, ma, mb, !na;\n\tselp.b64 %0, %1, %2, p;\n\t}"
// op: 0 a > b, 1 a < b, 2 a >= b, 3 a <= b (false when either is a NaN); the result is a's bits when it holds, else b's
template <int op>
__device__ inline unsigned sel_bits(unsigned a, unsigned b) {
  unsigned r;
  if constexpr (op == 0)
    asm(CPPWRF_SEL_BITS32("gt") : "=r"(r) : "r"(a), "r"(b));
  else if constexpr (op == 1)
    asm(CPPWRF_SEL_BITS32("lt") : "=r"(r) : "r"(a), "r"(b));
  else if constexpr (op == 2)
    asm(CPPWRF_SEL_BITS32("ge") : "=r"(r) : "r"(a), "r"(b));
  else
    asm(CPPWRF_SEL_BITS32("le") : "=r"(r) : "r"(a), "r"(b));
  return r;
}
template <int op>
__device__ inline unsigned long long sel_bits(unsigned long long a, unsigned long long b) {
  unsigned long long r;
  if constexpr (op == 0)
    asm(CPPWRF_SEL_BITS64("gt") : "=l"(r) : "l"(a), "l"(b));
  else if constexpr (op == 1)
    asm(CPPWRF_SEL_BITS64("lt") : "=l"(r) : "l"(a), "l"(b));
  else if constexpr (op == 2)
    asm(CPPWRF_SEL_BITS64("ge") : "=l"(r) : "l"(a), "l"(b));
  else
    asm(CPPWRF_SEL_BITS64("le") : "=l"(r) : "l"(a), "l"(b));
  return r;
}
#undef CPPWRF_SEL_BITS32
#undef CPPWRF_SEL_BITS64
template <int op, class T>
__device__ inline T sel_fp(T a, T b) {
  if constexpr (std::is_same_v<T, double>)
    return __longlong_as_double(static_cast<long long>(sel_bits<op>(
        static_cast<unsigned long long>(__double_as_longlong(a)), static_cast<unsigned long long>(__double_as_longlong(b)))));
  else
    return __uint_as_float(sel_bits<op>(__float_as_uint(a), __float_as_uint(b)));
}
}  // namespace detail
#endif
template <class T>
CPPWRF_HD inline T sel_lt(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double> || std::is_same_v<T, float>) {
    return detail::sel_fp<1>(a, b);
  } else {
    return (a < b) ? a : b;
  }
#else
  return (a < b) ? a : b;
#endif
}
template <class T>
CPPWRF_HD inline T sel_gt(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double> || std::is_same_v<T, float>) {
    return detail::sel_fp<0>(a, b);
  } else {
    return (a > b) ? a : b;
  }
#else
  return (a > b) ? a : b;
#endif
}
// a >= b ? a : b and a <= b ? a : b, as sel_lt / sel_gt (b when either is a NaN): a branch such as
// `if (x <= 0) x = 0;` is x = sel_ge(0, x) (a NaN x passes through, -0 becomes +0)
template <class T>
CPPWRF_HD inline T sel_ge(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double> || std::is_same_v<T, float>) {
    return detail::sel_fp<2>(a, b);
  } else {
    return (a >= b) ? a : b;
  }
#else
  return (a >= b) ? a : b;
#endif
}
template <class T>
CPPWRF_HD inline T sel_le(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double> || std::is_same_v<T, float>) {
    return detail::sel_fp<3>(a, b);
  } else {
    return (a <= b) ? a : b;
  }
#else
  return (a <= b) ? a : b;
#endif
}
// c ? a : b with the selection in PTX on the CUDA device (a branch such as `if (x < 0) { e = x; x = 0; }` that nvcc
// would fold into min / max)
template <class T>
CPPWRF_HD inline T sel_if(bool c, T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double>) {
    double r;
    asm("{\n\t.reg .pred p;\n\tsetp.ne.s32 p, %1, 0;\n\tselp.f64 %0, %2, %3, p;\n\t}" : "=d"(r) : "r"(int(c)), "d"(a), "d"(b));
    return r;
  } else if constexpr (std::is_same_v<T, float>) {
    float r;
    asm("{\n\t.reg .pred p;\n\tsetp.ne.s32 p, %1, 0;\n\tselp.f32 %0, %2, %3, p;\n\t}" : "=f"(r) : "r"(int(c)), "f"(a), "f"(b));
    return r;
  } else {
    return c ? a : b;
  }
#else
  return c ? a : b;
#endif
}
// std::min(a, b) and std::max(a, b) as libstdc++ writes them (b < a ? b : a, a < b ? b : a: a on a tie and when either
// is a NaN) and std::min({a, b, ...}) (std::min_element: the first of the smallest), for device code
template <class T>
CPPWRF_HD inline T std_min(T a, T b) { return sel_lt(b, a); }
template <class T>
CPPWRF_HD inline T std_max(T a, T b) { return sel_gt(b, a); }
template <class T>
CPPWRF_HD inline T std_min(std::initializer_list<T> l) {
  const T* p = l.begin();
  T r = *p;
  for (++p; p != l.end(); ++p) r = sel_lt(*p, r);
  return r;
}
template <class T>
CPPWRF_HD inline T std_max(std::initializer_list<T> l) {
  const T* p = l.begin();
  T r = *p;
  for (++p; p != l.end(); ++p) r = sel_gt(*p, r);  // std::max_element: r < *p
  return r;
}
// the min / max names for unqualified calls after `using CPPWRF_MINMAX_NS::max;`
namespace minmax_std {
template <class T>
CPPWRF_HD inline T min(T a, T b) { return ::cppwrf::std_min(a, b); }
template <class T>
CPPWRF_HD inline T max(T a, T b) { return ::cppwrf::std_max(a, b); }
}  // namespace minmax_std
}  // namespace cppwrf
// std::min / std::max in code that runs on the device: CPPWRF_STD_MIN(a, b) is std::min(a, b) token for token on the
// host (the CPU build's code unchanged) and ::cppwrf::std_min on the CUDA device; `using CPPWRF_MINMAX_NS::max;` is
// `using std::max;` on the host
#if defined(__CUDA_ARCH__)
#define CPPWRF_STD_MIN ::cppwrf::std_min
#define CPPWRF_STD_MAX ::cppwrf::std_max
#define CPPWRF_MINMAX_NS ::cppwrf::minmax_std
#else
#define CPPWRF_STD_MIN std::min
#define CPPWRF_STD_MAX std::max
#define CPPWRF_MINMAX_NS std
#endif
// the C++ conditional on the host (the CPU build's code unchanged), sel_lt / sel_gt on the CUDA device
#if defined(__CUDA_ARCH__)
#define CPPWRF_SEL_LT(a, b) ::cppwrf::sel_lt(a, b)
#define CPPWRF_SEL_GT(a, b) ::cppwrf::sel_gt(a, b)
#else
#define CPPWRF_SEL_LT(a, b) ((a) < (b) ? (a) : (b))
#define CPPWRF_SEL_GT(a, b) ((a) > (b) ? (a) : (b))
#endif

// fmax / fmin as x86-64 computes them: glibc 2.41's fmax / fmin (sysdeps/x86_64/fpu/s_fmax.S, s_fmin.S), which the
// CPU build calls, are SSE's maxsd / minsd with x as the destination: x when x > y (fmin: x < y), else y, so two
// zeros of opposite sign give y (fmax(-0, +0) = +0, fmax(+0, -0) = -0); a quiet NaN gives the other operand, a
// signaling NaN or two NaNs x + y. g++ passes a constant as the second argument whatever the source order, so
// MAX(k, x) with a constant k first keeps k on a tie, as gfortran's maxsd / minsd do: fmax_x86_k(k, x).
// CPU builds and the CUDA host pass: fmax_x86 is v1.5.0's std::fmax (a macro: the same tokens, the same code),
// glibc's. The CUDA device and HIP builds (host pass and device): the comparisons written out, in the source's
// operand order, with the selection as sel_gt / sel_lt (CUDA's fmax / fmin are PTX max / min: +0 for fmax and -0 for
// fmin of two opposite zeros, where the CPU build's glibc call gives y; ROCm's fmax is v_max_f64, which can return
// either zero, and clang's host pass inlines std::fmax as a maxsd of its own operand order);
// tests/unit/test_device_ieee.cpp checks them.
#if defined(CPPWRF_USE_HIP) || defined(__HIP__) || defined(__CUDA_ARCH__)
namespace cppwrf::detail {
#if defined(__CUDA_ARCH__)
__device__ inline bool snan_x86(double v) {
  return v != v && !((static_cast<unsigned long long>(__double_as_longlong(v)) >> 51) & 1u);
}
__device__ inline bool snan_x86(float v) { return v != v && !((__float_as_uint(v) >> 22) & 1u); }
#else
CPPWRF_HD inline bool snan_x86(double v) {
  return v != v && !((__builtin_bit_cast(unsigned long long, v) >> 51) & 1u);
}
CPPWRF_HD inline bool snan_x86(float v) { return v != v && !((__builtin_bit_cast(unsigned, v) >> 22) & 1u); }
#endif
template <class T>
CPPWRF_HD inline T fmax_glibc(T x, T y) {
  if (x == x && y == y) return ::cppwrf::sel_gt(x, y);  // maxsd
  if (y != y && x == x) return snan_x86(y) ? x + y : x;
  if (x != x && y == y) return snan_x86(x) ? x + y : y;
  return x + y;
}
template <class T>
CPPWRF_HD inline T fmin_glibc(T x, T y) {
  if (x == x && y == y) return ::cppwrf::sel_lt(x, y);  // minsd
  if (y != y && x == x) return snan_x86(y) ? x + y : x;
  if (x != x && y == y) return snan_x86(x) ? x + y : y;
  return x + y;
}
CPPWRF_HD inline double fmax_x86_fn(double x, double y) { return fmax_glibc(x, y); }
CPPWRF_HD inline double fmin_x86_fn(double x, double y) { return fmin_glibc(x, y); }
CPPWRF_HD inline float fmax_x86_fn(float x, float y) { return fmax_glibc(x, y); }
CPPWRF_HD inline float fmin_x86_fn(float x, float y) { return fmin_glibc(x, y); }
}  // namespace cppwrf::detail
#endif
#if defined(CPPWRF_USE_HIP) || defined(__HIP__)
CPPWRF_HD inline double fmax_x86(double x, double y) { return ::cppwrf::detail::fmax_glibc(x, y); }
CPPWRF_HD inline double fmin_x86(double x, double y) { return ::cppwrf::detail::fmin_glibc(x, y); }
CPPWRF_HD inline float fmax_x86(float x, float y) { return ::cppwrf::detail::fmax_glibc(x, y); }
CPPWRF_HD inline float fmin_x86(float x, float y) { return ::cppwrf::detail::fmin_glibc(x, y); }
// MAX(k, x) / MIN(k, x) with a constant k first in the Fortran: the constant on a tie, as the CPU build's call
#define fmax_x86_k(k, x) fmax_x86((x), (k))
#define fmin_x86_k(k, x) fmin_x86((x), (k))
#elif defined(__CUDA_ARCH__)
// CUDA device pass: glibc's fmax / fmin in the CPU build's operand order (the constant second)
#define fmax_x86 ::cppwrf::detail::fmax_x86_fn
#define fmin_x86 ::cppwrf::detail::fmin_x86_fn
#define fmax_x86_k(k, x) ::cppwrf::detail::fmax_x86_fn((x), (k))
#define fmin_x86_k(k, x) ::cppwrf::detail::fmin_x86_fn((x), (k))
#else
// CPU builds and the CUDA host pass: the very calls of v1.5.0 (std::fmax / std::fmin: glibc's), token for token, so
// that g++'s operand order at every call site, and with it the code, stays the same (g++ passes a constant second:
// fmax_x86_k(k, x) is glibc's fmax(x, k))
#define fmax_x86 std::fmax
#define fmin_x86 std::fmin
#define fmax_x86_k(k, x) std::fmax(k, x)
#define fmin_x86_k(k, x) std::fmin(k, x)
#endif
// x**2.0 with the constant exponent 2.0: gcc folds pow(x, 2.0) into x * x (WRF's gfortran build and the CPU build);
// the device cannot test for a constant, so the GPU FP64 build writes the product out
template <typename T>
CPPWRF_HD inline T rpow2c(T a) {
  if constexpr (sizeof(T) == sizeof(float)) return a * a;  // REAL x**2.0: x * x on the host and the device alike
#if defined(CPPWRF_GLIBC_MATH)
  if constexpr (sizeof(T) == sizeof(double)) return a * a;
#endif
  return rpow(a, T(2.0));
}
CPPWRF_HD inline float rexp(float a) {
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(expf)(a);
#else
  return std::exp(a);
#endif
}
CPPWRF_HD inline double rexp(double a) {
#if defined(CPPWRF_GLIBC_MATH)
  return cppwrf::libm::exp(a);
#elif defined(CPPWRF_DEVICE_CODE)
  return ::exp(a);
#else
  return std::exp(a);
#endif
}

// Fortran MIN(a, b) / MAX(a, b) with the operands in the Fortran source's order. CPPWRF's explicit policy for ties
// and NaN: b when a == b or when either is NaN, the source-order semantics of gfortran's MIN / MAX. This is not a
// promise about every compiled WRF site on exceptional inputs: gfortran's code generation (SSE minsd / maxsd operand
// order, two variables versus a variable and a constant) can pick the other operand for a NaN or a signed zero at a
// given site, so a NaN reaching a clamp may differ from a particular WRF binary
template <class T>
CPPWRF_HD inline T c_min(T a, T b) {
#if defined(__CUDA_ARCH__)
  return ::cppwrf::sel_lt(a, b);
#else
  return (a < b) ? a : b;
#endif
}
template <class T>
CPPWRF_HD inline T c_max(T a, T b) {
#if defined(__CUDA_ARCH__)
  return ::cppwrf::sel_gt(a, b);
#else
  return (a > b) ? a : b;
#endif
}
// MIN / MAX whose tie side differs between WRF's real*8 and real*4 builds (gfortran's register allocation puts the
// operands of maxsd / minsd in another order; tools/varmax.py reads it from the final RTL of each build): b on a tie
// (or a NaN) in FP64, a in FP32
template <class T>
CPPWRF_HD inline T c_min_r4first(T a, T b) {
  if constexpr (sizeof(T) == sizeof(float)) return c_min(b, a);
  else return c_min(a, b);
}
template <class T>
CPPWRF_HD inline T c_max_r4first(T a, T b) {
  if constexpr (sizeof(T) == sizeof(float)) return c_max(b, a);
  else return c_max(a, b);
}

// ---- WRF's vectorised libm ----
// WRF (gfortran -O2 -ftree-vectorize on x86-64) computes exp/log/pow/sin/... inside vectorised loops
// with glibc's libmvec (2-lane SSE2 ABI for REAL*8): pairs of iterations from the start of the loop,
// a trailing odd iteration (and a 1-trip loop) with the scalar libm. The vector results are lane
// independent and differ from the scalar libm in the last bit for ~30% of arguments. On the host the
// v* functions below give WRF's value for iteration i (0-based) of an n-trip loop; double only (float
// and the device use the scalar functions).
#if defined(__x86_64__) && !defined(CPPWRF_DEVICE_CODE) && !defined(CPPWRF_NO_LIBMVEC) && !defined(CPPWRF_GLIBC_MATH)
#include <emmintrin.h>
extern "C" __m128d _ZGVbN2vv_pow(__m128d, __m128d);
extern "C" __m128d _ZGVbN2v_log(__m128d);
extern "C" __m128d _ZGVbN2v_exp(__m128d);
extern "C" __m128d _ZGVbN2v_sin(__m128d);
extern "C" __m128d _ZGVbN2v_atan(__m128d);
extern "C" __m128d _ZGVbN2v_cos(__m128d);
extern "C" __m128d _ZGVbN2v_log10(__m128d);
#define CPPWRF_HAVE_LIBMVEC 1
#endif
// log and log10: glibc's SSE4 variants with Intel's rcpps (core/libmvec_x86.hpp), the same on any x86-64 CPU
#include "core/libmvec_x86.hpp"
// float expf / logf / powf / sinf / cosf as libmvec's 4-lane SSE4 variants (CPU builds on x86-64; the GPU FP32
// identity build on the device and the host)
#if (defined(__x86_64__) && !defined(CPPWRF_USE_GPU) && !defined(CPPWRF_GPUCC) && !defined(CPPWRF_NO_LIBMVEC)) || \
    defined(CPPWRF_FP32_IDENTITY)
#define CPPWRF_HAVE_MVEC_F4 1
#include "core/libmvec_f4.hpp"
#endif
// the 4-lane functions in this compilation pass (CPU builds; the identity build's host and device passes)
#if defined(CPPWRF_HAVE_MVEC_F4) && (!defined(CPPWRF_DEVICE_CODE) || defined(CPPWRF_FP32_IDENTITY))
#define CPPWRF_MVEC_F4_PASS 1
#endif
namespace cppwrf {
// x**n for a variable INTEGER n as gfortran computes it: libgcc's __powidf2 (square-and-multiply,
// 1/y for n < 0); differs from pow(x, double(n)) in the last bit for some arguments.
template <typename T>
CPPWRF_HD inline T powi(T x, int m) {
  unsigned int n = m < 0 ? 0u - unsigned(m) : unsigned(m);
  T y = (n % 2) ? x : T(1);
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? T(1) / y : y;
}
}  // namespace cppwrf
namespace cppwrf::vm {
CPPWRF_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }
#if defined(CPPWRF_GLIBC_MATH)
// CUDA FP64: libmvec's lanes and the scalar libm as glibc computes them, on the device and the host
CPPWRF_HD inline double pow(double a, double b, int i, int n) {
  return lane(i, n) ? glibc::mvec::pow(a, b) : cppwrf::libm::pow_d(a, b);
}
CPPWRF_HD inline double log(double a, int i, int n) {
  return lane(i, n) ? mvec::log(a) : cppwrf::libm::log(a);
}
CPPWRF_HD inline double exp(double a, int i, int n) {
  return lane(i, n) ? glibc::mvec::exp(a) : cppwrf::libm::exp(a);
}
CPPWRF_HD inline double atan(double a, int i, int n) {
  return lane(i, n) ? glibc::mvec::atan(a) : cppwrf::libm::atan(a);
}
CPPWRF_HD inline double sin(double a, int i, int n) {
  return lane(i, n) ? glibc::mvec::sin(a) : cppwrf::libm::sin(a);
}
CPPWRF_HD inline double cos(double a, int i, int n) {
  return lane(i, n) ? glibc::mvec::cos(a) : cppwrf::libm::cos(a);
}
CPPWRF_HD inline double log10(double a, int i, int n) {
  return lane(i, n) ? mvec::log10(a) : cppwrf::libm::log10(a);
}
#else
CPPWRF_HD inline double pow(double a, double b, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2vv_pow(_mm_set1_pd(a), _mm_set1_pd(b)));
#endif
  (void)i; (void)n;
  return rpow(a, b);
}
CPPWRF_HD inline double log(double a, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC) && defined(CPPWRF_PORTABLE_LOG)
  if (lane(i, n)) return mvec::log(a);
#elif defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2v_log(_mm_set1_pd(a)));
#endif
  (void)i; (void)n;
  return rlog(a);
}
CPPWRF_HD inline double exp(double a, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2v_exp(_mm_set1_pd(a)));
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return ::exp(a);
#else
  return std::exp(a);
#endif
}
CPPWRF_HD inline double atan(double a, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2v_atan(_mm_set1_pd(a)));
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return ::atan(a);
#else
  return std::atan(a);
#endif
}
CPPWRF_HD inline double sin(double a, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2v_sin(_mm_set1_pd(a)));
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return ::sin(a);
#else
  return std::sin(a);
#endif
}
CPPWRF_HD inline double cos(double a, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2v_cos(_mm_set1_pd(a)));
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return ::cos(a);
#else
  return std::cos(a);
#endif
}
CPPWRF_HD inline double log10(double a, int i, int n) {
#if defined(CPPWRF_HAVE_LIBMVEC) && defined(CPPWRF_PORTABLE_LOG)
  if (lane(i, n)) return mvec::log10(a);
#elif defined(CPPWRF_HAVE_LIBMVEC)
  if (lane(i, n)) return _mm_cvtsd_f64(_ZGVbN2v_log10(_mm_set1_pd(a)));
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return ::log10(a);
#else
  return std::log10(a);
#endif
}
#endif
// float (FP32 builds): WRF's real*4 build vectorises the same loops with 4 floats per call (_ZGVbN4v_expf,
// _ZGVbN4v_logf, _ZGVbN4vv_powf; sin / cos below: _ZGVbN4v_sinf, _ZGVbN4v_cosf): iterations 0 ... 4*(n/4)-1 of an n-trip loop through the vector function, the
// remaining n mod 4 (and a loop of fewer than 4 trips) through the scalar libm. The CPU build computes those lanes
// as libmvec does (core/libmvec_f4.hpp), and so does the default GPU FP32 identity build; the opt-in fast build keeps
// the scalar functions (device libm).
CPPWRF_HD inline bool lane4(int i, int n) { return i < (n & ~3); }
CPPWRF_HD inline float pow(float a, float b, int i, int n) {
#if defined(CPPWRF_MVEC_F4_PASS)
  if (lane4(i, n)) return mvec4::powf(a, b);
#endif
  (void)i; (void)n;
  return rpow(a, b);
}
CPPWRF_HD inline float log(float a, int i, int n) {
#if defined(CPPWRF_MVEC_F4_PASS)
  if (lane4(i, n)) return mvec4::logf(a);
#endif
  (void)i; (void)n;
  return rlog(a);
}
CPPWRF_HD inline float exp(float a, int i, int n) {
#if defined(CPPWRF_MVEC_F4_PASS)
  if (lane4(i, n)) return mvec4::expf(a);
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(expf)(a);
#else
  return std::exp(a);
#endif
}
// float overloads (reached only in the FP32 builds), so that a float argument is not promoted to the double function:
// WRF real*4 calls the single-precision function (atanf, sinf, cosf, log10f), on the CPU and the GPU alike; atan
// in a vectorised loop _ZGVbN4v_atanf (MYNN surface layer's psi tables).
CPPWRF_HD inline float atan(float a, int i, int n) {
#if defined(CPPWRF_MVEC_F4_PASS)
  if (lane4(i, n)) return mvec4::atanf(a);
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(atanf)(a);
#else
  return std::atan(a);
#endif
}
CPPWRF_HD inline float sin(float a, int i, int n) {
#if defined(CPPWRF_MVEC_F4_PASS)
  if (lane4(i, n)) return mvec4::sinf(a);
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(sinf)(a);
#else
  return std::sin(a);
#endif
}
CPPWRF_HD inline float cos(float a, int i, int n) {
#if defined(CPPWRF_MVEC_F4_PASS)
  if (lane4(i, n)) return mvec4::cosf(a);
#endif
  (void)i; (void)n;
#if defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(cosf)(a);
#else
  return std::cos(a);
#endif
}
CPPWRF_HD inline float log10(float a, int, int) {
#if defined(CPPWRF_DEVICE_CODE) && defined(CPPWRF_FP32_IDENTITY)
  return ::cppwrf::glibcf::compat::log10f(a);  // libm's log10f: the SVID wrapper (core/glibc_mathf_compat.hpp)
#elif defined(CPPWRF_DEVICE_CODE)
  return CPPWRF_GF(log10f)(a);
#else
  return std::log10(a);
#endif
}
}  // namespace cppwrf::vm

namespace cppwrf {

struct Range3D { int i0, i1, j0, j1, k0, k1; };
struct Range2D { int i0, i1, j0, j1; };

// ---- domain decomposition (src/core/tiles.*, docs/MPI.md): one domain as several patches, each run by a worker (a
// host thread or an MPI rank) with its own fields (allocated for the patch and its halo, indexed with the domain's
// indices), stream and device; halos are exchanged between the workers ----
// In a worker (tile::ctx.on) every launch over (i, j) is clipped to the points the worker owns: its patch, extended
// without bound at the domain's edges (so the edge patches own the faces nx / ny and the lateral halos). Launches
// whose index space is not (i, j) (halo lines, boundary rings, column batches) run under tile::Whole on the range
// given, which they keep inside the worker's allocation themselves. Off (no decomposition): every range as given.
namespace tile {
struct Ctx {
  bool on = false;     // launches are clipped to the worker's points (off inside tile::Whole)
  bool patch = false;  // the calling thread is a worker with a patch (the bounds below), also inside tile::Whole
  int i0 = 0, i1 = 0, j0 = 0, j1 = 0;  // owned i0 <= i < i1, j0 <= j < j1 (INT_MIN / INT_MAX at the domain's edges)
};
inline thread_local Ctx ctx;
inline thread_local bool in_step = false;  // this thread is inside a time step (workers and the check's reference run)
inline void clip(Range3D& r) {
  if (!ctx.on) return;
  r.i0 = r.i0 > ctx.i0 ? r.i0 : ctx.i0; r.i1 = r.i1 < ctx.i1 ? r.i1 : ctx.i1;
  r.j0 = r.j0 > ctx.j0 ? r.j0 : ctx.j0; r.j1 = r.j1 < ctx.j1 ? r.j1 : ctx.j1;
}
inline void clip(Range2D& r) {
  if (!ctx.on) return;
  r.i0 = r.i0 > ctx.i0 ? r.i0 : ctx.i0; r.i1 = r.i1 < ctx.i1 ? r.i1 : ctx.i1;
  r.j0 = r.j0 > ctx.j0 ? r.j0 : ctx.j0; r.j1 = r.j1 < ctx.j1 ? r.j1 : ctx.j1;
}
// The x (axis 0) or y (axis 1) faces of the cells of r the tile owns, up to the face after its last cell (the next
// tile owns that face; this tile computes its flux again from the values around it): launch under Whole. No tiles:
// the faces of r's cells.
inline Range3D faces_of(Range3D cells, int axis) {
  clip(cells);
  if (axis == 0) ++cells.i1;
  else ++cells.j1;
  return cells;
}
// the launches in this scope run on the range given, not clipped to the points the worker owns: the caller keeps
// the points they read and write inside the worker's allocation
class Whole {
 public:
  Whole() : saved_(ctx.on) { ctx.on = false; }
  ~Whole() { ctx.on = saved_; }
  Whole(const Whole&) = delete;
  Whole& operator=(const Whole&) = delete;

 private:
  bool saved_;
};
// The launches in this scope are clipped further to the box [i0, i1) x [j0, j1) (with the worker's points: a part of
// them). Without a decomposition: no effect (the launches cover their whole range). Used to launch one kernel as
// parts that cover its points once each (tile::split_launch in core/halo.hpp): every point is computed by the same
// operations from the same inputs as by the whole launch.
class Region {
 public:
  Region(int i0, int i1, int j0, int j1) : saved_(ctx) {
    if (!ctx.on) return;
    ctx.i0 = ctx.i0 > i0 ? ctx.i0 : i0; ctx.i1 = ctx.i1 < i1 ? ctx.i1 : i1;
    ctx.j0 = ctx.j0 > j0 ? ctx.j0 : j0; ctx.j1 = ctx.j1 < j1 ? ctx.j1 : j1;
  }
  ~Region() { ctx = saved_; }
  Region(const Region&) = delete;
  Region& operator=(const Region&) = delete;

 private:
  Ctx saved_;
};
// set by the decomposition (src/core/tiles.cpp); null without one
struct Hooks {
  bool multi = false;                                   // several workers (tiles) in this process
  void (*check)(const char* what) = nullptr;            // CPPWRF_TILE_CHECK: after every launch inside a step
  double (*max)(double v) = nullptr;                    // the maximum over the workers (collective)
  // halo exchange of registered fields (collective): their allocations, or (data) their views' data pointers
  void (*exchange)(const void* const* bases, int n, bool data) = nullptr;
  // the same exchange in two calls (fields by their allocations): begin packs and queues the send buffer's copy and
  // returns; finish moves the messages and unpacks. Between them the worker may only launch kernels that neither
  // write the fields' points it sends nor read their halo (FillAsync, core/halo.hpp); one exchange at a time
  void (*exchange_begin)(const void* const* bases, int n) = nullptr;
  void (*exchange_finish)() = nullptr;
  // a periodic direction (axis 0: x, 1: y) of decomposition dom has several patches along it; then the halo of
  // that direction comes from the worker that owns the wrapped point (collective)
  bool (*wraps)(int dom, int axis) = nullptr;
  void (*wrap)(const void* const* bases, int n, int axis) = nullptr;
  // the sum over r of the values v of the worker's points own (k slowest, i fastest), added in the order of a run
  // with one patch (collective)
  double (*sum)(const Range3D& r, const Range3D& own, const double* v) = nullptr;
  // the line `dst` along axis (0: the column i = dst, 1: the row j = dst) of the field with the view data pointer
  // `data` takes the values of the line `src`, for the tangential positions t0 <= t < t1, when the two lines belong
  // to different workers (a periodic direction with several patches along it; collective). false: the caller
  // copies the line itself.
  bool (*line)(const void* data, int axis, int dst, int src, int t0, int t1) = nullptr;
  // the smallest non-zero fatal code over the workers (collective; every worker calls fatal_check at the same
  // points); 0: none
  int (*first_code)(int code) = nullptr;
};
inline Hooks hooks;
// halo exchange of the fields whose allocations hold these pointers (views' data); see tile::exchange (field.hpp)
inline void exchange_ptrs(std::initializer_list<const void*> ps) {
  if (ctx.on && hooks.exchange) hooks.exchange(ps.begin(), int(ps.size()), true);
}
inline void after_launch(const char* what) {
  if (hooks.check && in_step) hooks.check(what);
}
inline bool wrap_line(const void* data, int axis, int dst, int src, int t0, int t1) {
  if (!(ctx.patch && hooks.line && hooks.line(data, axis, dst, src, t0, t1))) return false;
  after_launch("edge line");  // the check counts the launch of a run with one patch
  return true;
}
// Launches over a line of the domain's edge (their index is a position along the edge, not the point they write):
// the positions a0 <= a < a1 of the edge the worker owns, none when its patch is not at that edge. Launch the
// range under tile::Whole. No decomposition: the range given.
enum class Edge { West, East, South, North };
inline void edge_clip(Edge e, int& a0, int& a1) {
  if (!ctx.patch) return;
  const bool at = e == Edge::West ? ctx.i0 == INT_MIN : e == Edge::East ? ctx.i1 == INT_MAX
                  : e == Edge::South ? ctx.j0 == INT_MIN : ctx.j1 == INT_MAX;
  const bool x_edge = e == Edge::West || e == Edge::East;
  const int lo = x_edge ? ctx.j0 : ctx.i0, hi = x_edge ? ctx.j1 : ctx.i1;
  a0 = a0 > lo ? a0 : lo;
  a1 = a1 < hi ? a1 : hi;
  if (!at || a1 < a0) a1 = a0;
}
// the rows j0 <= j < j1 of the west / east edge as a column_for range {0, 1, rows}, and the columns of the south /
// north edge as {columns, 0, 1}
inline Range2D edge_rows(Edge e, int j0, int j1) {
  edge_clip(e, j0, j1);
  return Range2D{0, 1, j0, j1};
}
inline Range2D edge_cols(Edge e, int i0, int i1) {
  edge_clip(e, i0, i1);
  return Range2D{i0, i1, 0, 1};
}
}  // namespace tile

// ---- the fatal flags' slots (raise_fatal, fatal_check below) ----
constexpr int kFatalSlots = 1025;
extern int fatal_code_host[kFatalSlots];
const char* fatal_message(int code);
[[noreturn]] void fatal_stop(int code);  // prints WRF's FATAL block, throws FatalError
namespace detail {
inline thread_local int fatal_slot = 0;  // the calling host thread's slot
// the dynamic shared memory of a launch: its slot (CUDA), 0 otherwise
inline unsigned fatal_launch_smem() {
#if defined(CPPWRF_USE_CUDA)
  return unsigned(fatal_slot);
#else
  return 0u;
#endif
}
// HIP: a launch carries its slot as a last kernel argument, which every thread of the kernel stores into a word of
// the block's shared memory (fatal_slot_lds) before it runs the kernel's body; raise_fatal reads it back. (A HIP
// kernel cannot read the size of its dynamic shared memory, which carries the slot on CUDA.) The stores and the load
// are relaxed atomics: every thread of the block stores the same value and then reads its own store or another
// thread's equal one, with no data race and no barrier. CUDA and CPU builds: the kernels and launches are unchanged
// (the macros are empty). CPPWRF_HIP_KSLOT: a HIP compilation of the model (CPPWRF_USE_HIP); a HIP translation unit
// without it (a standalone tool) raises into slot 0.
#if defined(CPPWRF_USE_HIP) && defined(__HIP__)
#define CPPWRF_HIP_KSLOT 1
#define CPPWRF_KSLOT_PARAM , int fatal_slot_arg
#define CPPWRF_KSLOT_ARG , ::cppwrf::detail::fatal_slot
#define CPPWRF_KSLOT_ARG0 , 0
#if !defined(CPPWRF_HIP_MAX_KERNARG)
#define CPPWRF_HIP_MAX_KERNARG 4096  // the kernarg segment of a launch, hidden arguments included (bytes)
#endif
#define CPPWRF_KSLOT_SET() \
  __hip_atomic_store(&::cppwrf::detail::fatal_slot_lds, fatal_slot_arg, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_WORKGROUP)
#else
#define CPPWRF_KSLOT_PARAM
#define CPPWRF_KSLOT_ARG
#define CPPWRF_KSLOT_ARG0
#define CPPWRF_KSLOT_SET() ((void)0)
#endif
// a failed transfer or wait of a fatal check: throws (the run stops with the runtime's message, also when the flag
// could not be read)
void fatal_transfer_failed(int err, const char* what);
}  // namespace detail
// ---- memory (implemented in backend.cpp) ----
void* dev_alloc(std::size_t bytes);   // zero-initialised
void dev_free(void* p);
void copy_to_host(void* dst, const void* src, std::size_t bytes);
void copy_to_dev(void* dst, const void* src, std::size_t bytes);
void copy_dev(void* dst, const void* src, std::size_t bytes);
void dev_sync();
// The calling thread's stream, for the halo exchanges of a decomposed run (core/tiles.cpp): copies queued behind the
// thread's launches without waiting (GPU: the host buffer must be pinned and stay untouched until the stream has been
// waited for). host_section_begin waits for everything queued on the stream (inside a time step it ends the graph
// segment first, as dev_sync does); host_section_end resumes the step's capture. Between the two the host may make
// any device or MPI call. dev_sync = host_section_begin + host_section_end (and a device-wide wait unless
// set_thread_stream_sync). CPU build:
// plain copies; no-ops.
void copy_to_host_async(void* dst, const void* src, std::size_t bytes);
void copy_to_dev_async(void* dst, const void* src, std::size_t bytes);
void host_section_begin();
void host_section_end();
// An exchange whose transfer overlaps later launches (core/tiles.cpp; FillAsync in core/halo.hpp): host_mark ends the open graph
// segment (launches it, without waiting for it), records a marker on the stream behind the work queued so far and
// resumes the capture. host_section_begin_at_mark launches what was queued since (the launches that overlap the
// transfer) and waits for the marker only: the host may then make any MPI or device call while that work runs.
// host_section_end_running ends that host section without waiting for the work queued after the marker (the capture
// resumes behind it). CPU build: no-ops.
void host_mark();
void host_section_begin_at_mark();
void host_section_end_running();
// Ensemble members (cases/ensemble.hpp; one host thread each, all on one device): dev_sync of the calling thread
// waits for the thread's own stream only, so the other members' work runs on. Off (the default): the whole device.
// CPU build: no effect.
void set_thread_stream_sync(bool on);
// The fatal checks of the calling thread's launched segments are dropped unread and an open capture is ended (an
// error is already being reported: the destructors that free device memory then wait for nothing that could raise)
void discard_pending_checks() noexcept;
// An ensemble member's thread at its end: its stream waited for and destroyed, its graphs, events, pinned flag slots
// and column work buffer freed (a later use on the thread creates them anew). CPU build: no effect.
void release_thread_device() noexcept;
// A host buffer of at least `bytes` to build an upload in (Field::fill_host): one per host thread, reused (grown as
// needed, kept for the run) instead of a new allocation per field, pinned on the GPU (a faster copy). A nested use
// while the thread's buffer is held gets a buffer of its own.
class HostStaging {
 public:
  explicit HostStaging(std::size_t bytes);
  ~HostStaging();
  HostStaging(const HostStaging&) = delete;
  HostStaging& operator=(const HostStaging&) = delete;
  void* data() const { return p_; }

 private:
  void* p_ = nullptr;
  bool held_ = false;  // the thread's buffer
  std::vector<unsigned char> own_;
};
// frees the calling thread's staging buffer (a worker thread at its exit; the device must still be there)
void release_host_staging();
int current_device();  // the calling thread's CUDA device (0 on the CPU)
const char* backend_name();
// CPPWRF_MEMINFO=1: prints the device memory in use and the stack (local memory) reserved per GPU thread
void device_memory_report(const char* when);
// The bytes one shared work buffer (the column physics' work arrays, the RRTMG batch scratch) may take: an eighth
// of the device memory and at most a quarter of what is free. CPPWRF_DEVICE_MEMORY_MIB=N counts the device as
// having N MiB when it has more (the buffers of a smaller GPU on a larger one, or a GPU shared with other
// processes). CPU build: 0.
std::size_t device_work_budget();
// The processes that share this process's device (mpi_run: the ranks of the node on the same device): the budget
// above is divided by it. Default 1. CPU build: no effect.
void set_device_work_share(int processes);
// That count (1 by default and in the CPU build): fixed work-space sizes of one process (the RRTMG batch's minimum
// columns, NSSL's rows) are divided by it as well
int device_work_share();

// One model time step (dyn::RK3::step). CUDA: the step's launches and device copies are captured into CUDA graphs
// and replayed (an instantiated graph per domain and segment, updated with the new launch parameters), so the
// device runs the same kernels in the same order with the same arguments as without graphs. An operation that
// waits for the device (copy_to_host, copy_to_dev, dev_alloc, dev_free, dev_sync, Reducer) ends the current graph
// segment, launches it, and the capture resumes after it. Inside the step fatal_check() only copies the device
// flag asynchronously; the flags are read once, when the host next waits for the step (end() launches this step,
// then waits for the previous one: the device runs the steps back to back). CPPWRF_GRAPHS=0 (or CPPWRF_KTIME)
// launches without graphs; CPPWRF_GRAPHS=stats prints the graph counts at exit. CPU build: no-op.
class StepScope {
 public:
  explicit StepScope(const void* key);
  ~StepScope();
  StepScope(const StepScope&) = delete;
  StepScope& operator=(const StepScope&) = delete;
  void end();  // launches the step's last segment (does not wait for it)

 private:
  bool open_ = false;
};
bool step_graphs_on();  // the steps run as CUDA graphs (the caller need not wait for each step)

// column_for's thread block (x along i, y along j): 32 x 1, or CPPWRF_COLUMN_BLOCK=XxY (X a multiple of 32)
struct ColumnBlock {
  int x, y;
};
ColumnBlock column_block();

// nvcc 13.1 (sm_120): a non-inlined operator() of a by-value kernel parameter reads its members with local loads
// through the parameter's address (illegal memory access). Built with nvcc 13.1, k3d, k2d, kred and kred_seq call a
// local copy of the functor (CPPWRF_KFUNCTOR); with any other compiler a reference to it, the code as before (CUDA
// 13.0 and 13.2+ are unaffected; there the copy would cost registers and stack). Same arithmetic either way. kbatch
// and kfused call their parts in place: nvcc 13.1 emits no local loads in them, and a copy there puts functors with
// run-time indexed arrays (lateral_bc's SlabSet) on the stack.
#if defined(CPPWRF_GPUCC)
#if defined(__CUDACC_VER_MAJOR__) && __CUDACC_VER_MAJOR__ == 13 && __CUDACC_VER_MINOR__ == 1
#define CPPWRF_KFUNCTOR(T, name, expr) T name = expr
#else
#define CPPWRF_KFUNCTOR(T, name, expr) auto& name = expr
#endif
#endif
#if defined(CPPWRF_USE_GPU)
void gpu_check_launch(const char* where);
void* gpu_stream_raw();  // the stream of every launch and copy (created on first use; blocking w.r.t. stream 0)
namespace detail {
// Before the first launch of a kernel: on CUDA the driver reserves the kernel's local memory (its stack frame) for
// every thread the GPU can hold at once and never gives it back; the stack limit (cudaLimitStackSize) is raised to the
// largest frame launched so far, with an error naming the kernel when the device memory is short for it.
void reserve_local_memory(const void* kernel, const char* kernel_type);
int* fatal_poll_slot(void (*reset)());  // inside a step: pinned host slot for this check's flag; else nullptr
void fatal_flush();                     // reads the flags of the launched, unchecked checks (waits for them)
}  // namespace detail
// Developer kernel timer: CPPWRF_KTIME=1 synchronises around every parallel_for/column_for and
// prints the time per kernel type at exit (no performance counters needed). Off: one branch.
namespace ktime {
bool on();
void begin();
void end(const char* kernel_type);
}  // namespace ktime
#if defined(CPPWRF_GPUCC)
inline gpuStream_t gpu_launch_stream() {
  return static_cast<gpuStream_t>(gpu_stream_raw());
}
namespace detail {
#if defined(CPPWRF_HIP_KSLOT)
// the slot of the running launch (CPPWRF_KSLOT_SET; each thread stores the same value before it reads it)
static __shared__ int fatal_slot_lds;
#endif
template <class K> __global__ void k3d(K k, Range3D r CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  int i = r.i0 + blockIdx.x * blockDim.x + threadIdx.x;
  int j = r.j0 + blockIdx.y * blockDim.y + threadIdx.y;
  int kk = r.k0 + blockIdx.z;
  if (i < r.i1 && j < r.j1) {
    CPPWRF_KFUNCTOR(K, kl, k);
    kl(i, j, kk);
  }
}
template <class K> __global__ void k2d(K k, Range2D r CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  int i = r.i0 + blockIdx.x * blockDim.x + threadIdx.x;
  int j = r.j0 + blockIdx.y * blockDim.y + threadIdx.y;
  if (i < r.i1 && j < r.j1) {
    CPPWRF_KFUNCTOR(K, kl, k);
    kl(i, j);
  }
}
// One block per k plane; fixed-order tree => deterministic.
template <class F, bool MAX> __global__ void kred(F f, Range3D r, double* part CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  __shared__ double sh[256];
  int kk = r.k0 + blockIdx.x;
  double acc = MAX ? -1e308 : 0.0;
  int ni = r.i1 - r.i0, n = ni * (r.j1 - r.j0);
  CPPWRF_KFUNCTOR(F, fl, f);
  for (int t = threadIdx.x; t < n; t += 256) {
    double v = fl(r.i0 + t % ni, r.j0 + t / ni, kk);
    acc = MAX ? (v > acc ? v : acc) : acc + v;
  }
  sh[threadIdx.x] = acc;
  __syncthreads();
  for (int s = 128; s > 0; s >>= 1) {
    if (threadIdx.x < s) {
      double a = sh[threadIdx.x], b = sh[threadIdx.x + s];
      sh[threadIdx.x] = MAX ? (a > b ? a : b) : a + b;
    }
    __syncthreads();
  }
  if (threadIdx.x == 0) part[blockIdx.x] = sh[0];
}
// The GPU FP64 and FP32 identity builds' sums: one thread per k plane adds its values in the CPU build's (j, i) order
template <class F> __global__ void kred_seq(F f, Range3D r, double* part CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  const int kk = r.k0 + blockIdx.x;
  double acc = 0.0;
  CPPWRF_KFUNCTOR(F, fl, f);
  for (int j = r.j0; j < r.j1; ++j)
    for (int i = r.i0; i < r.i1; ++i) acc = acc + fl(i, j, kk);
  part[blockIdx.x] = acc;
}
#if defined(CPPWRF_HIP_KSLOT)
// AMDGPU kernel arguments (HIP): the explicit ones laid out as a struct's members, then (code object v5) 256 bytes of
// hidden arguments at the next multiple of 8; .amdhsa_kernarg_size is the sum. ROCm does not document a kernarg
// segment above 4 KiB: a launch whose segment would exceed CPPWRF_HIP_MAX_KERNARG (default 4096, the whole segment,
// hidden arguments included) does not pass its functors as arguments. A single kernel (parallel_for, column_for)
// then reads its functor from a device copy (k3d_ref, k2d_ref); a batch or fused launch runs its parts one by one.
// The same kernel bodies and the same results; CUDA builds are unchanged (none of this exists there).
inline constexpr std::size_t kHipHiddenKernarg = 256;
template <class... A>
constexpr std::size_t hip_kernarg_bytes() {
  std::size_t o = 0;
  ((o = (o + alignof(A) - 1) / alignof(A) * alignof(A) + sizeof(A)), ...);
  return (o + 7) / 8 * 8 + kHipHiddenKernarg;
}
template <class... A>
inline constexpr bool hip_kernarg_fits = hip_kernarg_bytes<A...>() <= std::size_t(CPPWRF_HIP_MAX_KERNARG);
template <class K> __global__ void k3d_ref(const K* kp, Range3D r CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  int i = r.i0 + blockIdx.x * blockDim.x + threadIdx.x;
  int j = r.j0 + blockIdx.y * blockDim.y + threadIdx.y;
  int kk = r.k0 + blockIdx.z;
  if (i < r.i1 && j < r.j1) (*kp)(i, j, kk);
}
template <class K> __global__ void k2d_ref(const K* kp, Range2D r CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  int i = r.i0 + blockIdx.x * blockDim.x + threadIdx.x;
  int j = r.j0 + blockIdx.y * blockDim.y + threadIdx.y;
  if (i < r.i1 && j < r.j1) (*kp)(i, j);
}
// the functor of a launch in device memory: one buffer per host thread and functor type, refilled on the thread's
// stream before each launch (stream order: the previous launch has read it). The source is the caller's functor in
// pageable memory, which hipMemcpyAsync has copied (staged) when it returns.
template <class K> const K* functor_on_device(const K& k) {
  static thread_local K* d = nullptr;
  if (!d) d = static_cast<K*>(dev_alloc(sizeof(K)));
  copy_to_dev_async(d, &k, sizeof(K));
  return d;
}
#endif
}  // namespace detail

template <class K> void parallel_for(const Range3D& r0, const K& k) {
  static_assert(CPPWRF_IS_GPU_KERNEL_TYPE(K),
                "kernels are copied to the device: trivially copyable structs/lambdas only (no std::string, std::vector, ...)");
  Range3D r = r0;
  tile::clip(r);
  if (r.i1 <= r.i0 || r.j1 <= r.j0 || r.k1 <= r.k0) return;
  const unsigned int by = (r.j1 - r.j0 == 1) ? 1u : 2u;
  dim3 b(64, by, 1);
  dim3 g((r.i1 - r.i0 + 63) / 64, (r.j1 - r.j0 + by - 1) / by, r.k1 - r.k0);
#if !defined(CPPWRF_HIP_KSLOT)
  static thread_local const bool reserved = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::k3d<K>), typeid(K).name()), true);
  (void)reserved;
#endif
  const bool kt = ktime::on();
  if (kt) ktime::begin();
#if defined(CPPWRF_HIP_KSLOT)
  if constexpr (!detail::hip_kernarg_fits<K, Range3D, int>) {
    static thread_local const bool reserved_ref = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::k3d_ref<K>), typeid(K).name()), true);
    (void)reserved_ref;
    detail::k3d_ref<K><<<g, b, 0, gpu_launch_stream()>>>(detail::functor_on_device(k), r CPPWRF_KSLOT_ARG);
  } else {
    static thread_local const bool reserved = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::k3d<K>), typeid(K).name()), true);
    (void)reserved;
    detail::k3d<<<g, b, detail::fatal_launch_smem(), gpu_launch_stream()>>>(k, r CPPWRF_KSLOT_ARG);
  }
#else
  detail::k3d<<<g, b, detail::fatal_launch_smem(), gpu_launch_stream()>>>(k, r CPPWRF_KSLOT_ARG);
#endif
  gpu_check_launch("parallel_for");
  if (kt) ktime::end(typeid(K).name());
}
template <class K> void column_for(const Range2D& r0, const K& k) {
  static_assert(CPPWRF_IS_GPU_KERNEL_TYPE(K),
                "kernels are copied to the device: trivially copyable structs/lambdas only (no std::string, std::vector, ...)");
  Range2D r = r0;
  tile::clip(r);
  if (r.i1 <= r.i0 || r.j1 <= r.j0) return;
  static const ColumnBlock cb = column_block();
  dim3 b(cb.x, cb.y, 1);
  dim3 g((r.i1 - r.i0 + cb.x - 1) / cb.x, (r.j1 - r.j0 + cb.y - 1) / cb.y, 1);
#if !defined(CPPWRF_HIP_KSLOT)
  static thread_local const bool reserved = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::k2d<K>), typeid(K).name()), true);
  (void)reserved;
#endif
  const bool kt = ktime::on();
  if (kt) ktime::begin();
#if defined(CPPWRF_HIP_KSLOT)
  if constexpr (!detail::hip_kernarg_fits<K, Range2D, int>) {
    static thread_local const bool reserved_ref = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::k2d_ref<K>), typeid(K).name()), true);
    (void)reserved_ref;
    detail::k2d_ref<K><<<g, b, 0, gpu_launch_stream()>>>(detail::functor_on_device(k), r CPPWRF_KSLOT_ARG);
  } else {
    static thread_local const bool reserved = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::k2d<K>), typeid(K).name()), true);
    (void)reserved;
    detail::k2d<<<g, b, detail::fatal_launch_smem(), gpu_launch_stream()>>>(k, r CPPWRF_KSLOT_ARG);
  }
#else
  detail::k2d<<<g, b, detail::fatal_launch_smem(), gpu_launch_stream()>>>(k, r CPPWRF_KSLOT_ARG);
#endif
  gpu_check_launch("column_for");
  if (kt) ktime::end(typeid(K).name());
}
#endif  // CPPWRF_GPUCC
#else   // ---- CPU / OpenMP ----
template <class K> void parallel_for(const Range3D& r0, const K& k) {
  static_assert(std::is_trivially_copyable_v<K>, "kernels are copied to the device: trivially copyable structs/lambdas only (no std::string, std::vector, ...)");
  Range3D r = r0;
  tile::clip(r);
  const int fs = detail::fatal_slot;  // the OpenMP threads raise into the launching thread's flag (raise_fatal)
#pragma omp parallel
  {
    detail::fatal_slot = fs;
#pragma omp for collapse(2) schedule(static)
    for (int kk = r.k0; kk < r.k1; ++kk)
      for (int j = r.j0; j < r.j1; ++j)
#pragma omp simd
        for (int i = r.i0; i < r.i1; ++i) k(i, j, kk);
  }
  tile::after_launch(typeid(K).name());
}
template <class K> void column_for(const Range2D& r0, const K& k) {
  static_assert(std::is_trivially_copyable_v<K>, "kernels are copied to the device: trivially copyable structs/lambdas only (no std::string, std::vector, ...)");
  Range2D r = r0;
  tile::clip(r);
  const int fs = detail::fatal_slot;  // the OpenMP threads raise into the launching thread's flag (raise_fatal)
#pragma omp parallel
  {
    detail::fatal_slot = fs;
#pragma omp for collapse(2) schedule(static)
    for (int j = r.j0; j < r.j1; ++j)
      for (int i = r.i0; i < r.i1; ++i) k(i, j);
  }
  tile::after_launch(typeid(K).name());
}
#endif

#if !defined(CPPWRF_USE_GPU) || defined(CPPWRF_GPUCC)
// column_for on the whole range also in a tiled step: launches whose index is not the point they write (the copies of
// an edge row or column, (0, j) or (i, 0) for the points (nx, j), (i, ny)); every tile writes every point of the edge
template <class K> void column_for_whole(const Range2D& r, const K& k) {
  const tile::Whole whole;
  column_for(r, k);
}
#endif

// ---- launch fusion: independent kernels in one launch ----
// LaunchBatch<K, N> collects up to N kernels of the type K, each with its own range, and launches them as one GPU
// kernel (a full batch launches by itself, run() launches the rest); parallel_fused(part(r1, k1), part(r2, k2), ...)
// does the same for kernels of different types. Every part computes what its own parallel_for computes: part m
// takes the blocks z0[m] <= blockIdx.z < z0[m + 1] (its k range) with parallel_for's thread mapping in x and y.
// The parts must be independent (no part reads or writes what another part writes): on the GPU their cells run
// in any order. The CPU build runs each part at once as its own parallel_for, in the order given.
// Fast CUDA FP32 (-DCPPWRF_CUDA_FP32_IDENTITY=OFF, nvcc's default --fmad=true): ptxas contracts a*b + c into an fma
// depending on the code around it, so a kernel with such arithmetic can round differently inside a batched kernel
// (FP64 and the default FP32 identity build compile with --fmad=false: every operation is rounded on its own).
// GPU builds without CPPWRF_SPLIT_PATHS (core/precision.hpp: the fast CUDA FP32 build and the HIP FP32 builds) batch
// only kernels that declare `static constexpr bool kNoMulAdd = true` (copies, zeros, comparisons); the others are
// launched one by one with parallel_for, the kernel they had before.
#if !defined(CPPWRF_USE_GPU) || defined(CPPWRF_GPUCC)
#if defined(CPPWRF_USE_GPU) && !defined(CPPWRF_SPLIT_PATHS)
inline constexpr bool kFuseMulAdd = false;
#else
inline constexpr bool kFuseMulAdd = true;
#endif
// The largest kernel parameters one launch passes: CUDA 12.1 and later take 32764 bytes (the batches stay below
// 32000); HIP: detail::hip_kernarg_fits (the whole kernarg segment within CPPWRF_HIP_MAX_KERNARG), else a batch or
// fused launch runs its parts one by one (the same results: the parts are independent), and its fused kernel is not
// instantiated at all.
template <class K> concept Fusable = kFuseMulAdd || requires { requires K::kNoMulAdd; };
namespace detail {
template <class A> constexpr bool args_fit() {
#if defined(CPPWRF_HIP_KSLOT)
  return hip_kernarg_fits<A, int>;
#else
  return true;
#endif
}
}  // namespace detail
template <class K> struct Part {
  Range3D r;
  K k;
};
template <class K> Part<K> part(const Range3D& r, const K& k) { return Part<K>{r, k}; }
namespace detail {
inline bool range_empty(const Range3D& r) { return r.i1 <= r.i0 || r.j1 <= r.j0 || r.k1 <= r.k0; }
#if defined(CPPWRF_USE_GPU)
struct LaunchShape {  // the grid over every part: x and y as the largest part, z = the parts' k ranges in turn
  unsigned int gx = 0, nj = 0, nz = 0;
  void add(const Range3D& r) {
    if (range_empty(r)) return;
    const unsigned int x = unsigned(r.i1 - r.i0 + 63) / 64u, y = unsigned(r.j1 - r.j0);
    gx = x > gx ? x : gx;
    nj = y > nj ? y : nj;
    nz += unsigned(r.k1 - r.k0);
  }
  unsigned int by() const { return nj == 1 ? 1u : 2u; }
};
template <class K, int N> struct BatchArgs {
  K k[N];
  Range3D r[N];
  int z0[N + 1];
  int n;
};
// compile-time part indices only: a run-time index into the kernel parameters would copy them to local memory
template <int M, class K, int N> __device__ __forceinline__ void batch_call(const BatchArgs<K, N>& a, int z) {
  if (M + 1 == N || M + 1 >= a.n || z < a.z0[M + 1]) {
    const Range3D& r = a.r[M];
    const int i = r.i0 + blockIdx.x * blockDim.x + threadIdx.x;
    const int j = r.j0 + blockIdx.y * blockDim.y + threadIdx.y;
    if (i < r.i1 && j < r.j1) a.k[M](i, j, r.k0 + (z - a.z0[M]));
  } else if constexpr (M + 1 < N) {
    batch_call<M + 1>(a, z);
  }
}
template <class K, int N> __global__ void kbatch(const BatchArgs<K, N> a CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  batch_call<0>(a, int(blockIdx.z));
}
template <class... K> struct FusedArgs {};
template <class K0, class... R> struct FusedArgs<K0, R...> {
  K0 k;
  Range3D r;
  int z0, z1;
  FusedArgs<R...> rest;
};
template <class K0, class... R> __device__ __forceinline__ void fused_call(const FusedArgs<K0, R...>& a, int z) {
  if (z >= a.z0 && z < a.z1) {
    const int i = a.r.i0 + blockIdx.x * blockDim.x + threadIdx.x;
    const int j = a.r.j0 + blockIdx.y * blockDim.y + threadIdx.y;
    if (i < a.r.i1 && j < a.r.j1) a.k(i, j, a.r.k0 + (z - a.z0));
  } else if constexpr (sizeof...(R) > 0) {
    fused_call(a.rest, z);
  }
}
template <class... K> __global__ void kfused(const FusedArgs<K...> a CPPWRF_KSLOT_PARAM) {
  CPPWRF_KSLOT_SET();
  fused_call(a, int(blockIdx.z));
}
inline void fused_fill(FusedArgs<>&, LaunchShape&) {}
template <class K0, class... R>
void fused_fill(FusedArgs<K0, R...>& a, LaunchShape& s, const Part<K0>& p, const Part<R>&... rest) {
  a.k = p.k;
  a.r = p.r;
  a.z0 = int(s.nz);
  s.add(p.r);
  a.z1 = int(s.nz);
  fused_fill(a.rest, s, rest...);
}
#endif
}  // namespace detail

template <class K, int N = 8> class LaunchBatch {
  static_assert(std::is_trivially_copyable_v<K>, "kernels are copied to the device: trivially copyable structs only");

 public:
  LaunchBatch() = default;
  LaunchBatch(const LaunchBatch&) = delete;
  LaunchBatch& operator=(const LaunchBatch&) = delete;
#if defined(CPPWRF_USE_GPU)
  // fused: the parts go to one kbatch launch (CUDA: every Fusable K; HIP: and its arguments fit, detail::args_fit)
  static constexpr bool kFused = Fusable<K> && detail::args_fit<detail::BatchArgs<K, N>>();
  static_assert(!kFused || sizeof(detail::BatchArgs<K, N>) <= 32000, "kernel parameters too large: use a smaller batch");
  ~LaunchBatch() { run(); }
  void add(const Range3D& r0, const K& k) {
    if constexpr (!kFused) {
      parallel_for(r0, k);
      return;
    } else {
      Range3D r = r0;
      tile::clip(r);
      if (detail::range_empty(r)) return;
      a_.k[a_.n] = k;
      a_.r[a_.n] = r;
      if (++a_.n == N) run();
    }
  }
  void run() {
    if constexpr (kFused) launch();
  }

 private:
  void launch() {
    if (a_.n == 0) return;
    detail::LaunchShape s;
    for (int m = 0; m < a_.n; ++m) {
      a_.z0[m] = int(s.nz);
      s.add(a_.r[m]);
    }
    a_.z0[a_.n] = int(s.nz);
    const unsigned int by = s.by();
    const dim3 b(64, by, 1), g(s.gx, (s.nj + by - 1) / by, s.nz);
#if !defined(CPPWRF_HIP_KSLOT)
    static thread_local const bool reserved = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::kbatch<K, N>), typeid(K).name()), true);
    (void)reserved;
#endif
    const bool kt = ktime::on();
    if (kt) ktime::begin();
    detail::kbatch<K, N><<<g, b, detail::fatal_launch_smem(), gpu_launch_stream()>>>(a_ CPPWRF_KSLOT_ARG);
    a_.n = 0;
    gpu_check_launch("LaunchBatch");
    if (kt) ktime::end(typeid(K).name());
  }
  detail::BatchArgs<K, N> a_{};
#else
  void add(const Range3D& r, const K& k) { parallel_for(r, k); }
  void run() {}
#endif
};

template <class... K> void parallel_fused(const Part<K>&... parts) {
#if defined(CPPWRF_USE_GPU)
  using Args = detail::FusedArgs<K...>;
  if constexpr (!(Fusable<K> && ...) || !detail::args_fit<Args>()) {
    (parallel_for(parts.r, parts.k), ...);
    return;
  } else {
  static_assert(sizeof(Args) <= 32000, "kernel parameters too large");
  Args a{};
  detail::LaunchShape s;
  const auto clipped = [](auto p) { tile::clip(p.r); return p; };
  detail::fused_fill(a, s, clipped(parts)...);
  if (s.nz == 0) return;
  const unsigned int by = s.by();
  const dim3 b(64, by, 1), g(s.gx, (s.nj + by - 1) / by, s.nz);
#if !defined(CPPWRF_HIP_KSLOT)
  static thread_local const bool reserved = (detail::reserve_local_memory(reinterpret_cast<const void*>(&detail::kfused<K...>), typeid(Args).name()), true);
  (void)reserved;
#endif
  const bool kt = ktime::on();
  if (kt) ktime::begin();
  detail::kfused<K...><<<g, b, detail::fatal_launch_smem(), gpu_launch_stream()>>>(a CPPWRF_KSLOT_ARG);
  gpu_check_launch("parallel_fused");
  if (kt) ktime::end(typeid(Args).name());
  }
#else
  (parallel_for(parts.r, parts.k), ...);
#endif
}
#endif

// WRF's wrf_error_fatal inside a physics kernel. A kernel cannot stop the run: it records the
// condition (raise_fatal: an atomic minimum on host and device, so that of several codes raised in one call the
// smallest is reported whatever the order of the threads; a decomposed run takes the smallest over its workers,
// tile::hooks.first_code) and the host calls fatal_check() right after the physics call, which prints WRF's FATAL
// block and throws FatalError. The device flag is local to each GPU translation unit: call fatal_check() in the
// file that launches the kernel.
enum FatalCode : int {
  kFatalNone = 0,
  kFatalSnowDensity = 1,  // Noah land / sea ice / glacial ice: SNEQV / SNOWH > 1
  kFatalKfQgSurface = 2,  // Kain-Fritsch: QG(1) < 0 after the feedback
  kFatalKfIstop = 3,      // Kain-Fritsch: mass does not balance at LTOP (ISTOP = 1)
  kFatalNoahSoilTypes = 4,     // Noah REDPRM: SOILTYP > SLCATS
  kFatalNoahLanduseTypes = 5,  // VEGTYP > LUCATS
  kFatalNoahSlopeTypes = 6,    // SLOPETYP > SLPCATS
  kFatalNoahRootLayers = 7,    // NROOT > NSOIL
  kFatalNoahmpWater = 8,       // Noah-MP (and glacier) water balance error > 0.1 kg m-2
  kFatalNoahmpSolar = 9,       // shortwave balance error > 0.01 W m-2
  kFatalNoahmpEnergy = 10,     // land energy balance error > 0.01 W m-2
  kFatalNoahmpLongwave = 11,   // emitted longwave <= 0
  kFatalNoahmpZeroPlane = 12,  // canopy height <= zero-plane displacement
  kFatalNoahmpRefHeightCanopy = 13,  // reference height <= zero-plane displacement (above canopy)
  kFatalNoahmpRefHeightBare = 14,    // reference height <= zero-plane displacement (bare ground)
  kFatalNoahmpGlacierEnergy = 15,    // glacier surface energy balance error > 0.01 W m-2
  kFatalNoahUrbanLai = 16,           // Noah rdlai2d: urban point with VEGFRA = 0 and LAI <= 0 (not a WRF stop)
  kFatalAcmRibx = 17,                // ACM2 PBL: the bulk Richardson number never exceeds RIC in a column
  kFatalUrbanZa = 18,                // SLUCM: ZDC + Z0C + 2 m >= the first level height (WRF stops)
  kFatalUrbanSurface = 19,           // SLUCM: an urban category point that is water or sea ice (not a WRF stop)
  kFatalUrbanInput = 20,             // SLUCM: NUDAPT morphology (HGT_URB2D > 0)
  kFatalRucVilka = 30,               // RUC LSM VILKA: the saturation table index leaves 1..5000
  kFatalObsRegime = 31,              // obs nudging compute_VIH: a REGIME other than 1 ... 4 (WRF stops)
  kFatalObsKpblObs = 32,             // obs nudging nudob: kpbl_obs read (never set in WRF's serial build)
  kFatalObsSoundingLevels = 33,      // obs nudging nudob: a sounding's last level is not its count (WRF stops)
  kFatalLakeSnl = 40,                // lake model ShalLakeFluxes: snl outside -5..0 (WRF stops)
  kFatalLakeTsoisno = 41,            // lake model ShalLakeTemperature: |t_soisno - 288| > 150 (WRF stops)
  kFatalLakeImelt = 42,              // lake model: a new snow layer compacted by WRF's undefined imelt (not a WRF stop)
};
struct FatalError : std::runtime_error {
  int code;
  FatalError(int c, const char* msg) : std::runtime_error(msg), code(c) {}
};
// The flags of a run: slot 0, or an ensemble member's own (cases/ensemble.cpp, one host thread per member on one
// device: set_fatal_slot). On the host one flag per slot; the CPU kernels' OpenMP threads take the slot of the
// thread that launches them (column_for / parallel_for). On a CUDA device each translation unit's flag has one
// word per slot; a launch of column_for / parallel_for / LaunchBatch / parallel_fused carries its slot as the bytes
// of dynamic shared memory it asks for (0 outside an ensemble: the launches are unchanged), which raise_fatal reads
// back (%dynamic_smem_size) only when it raises. HIP: the launches carry the slot as a last kernel argument, which
// each thread of the kernel stores into a shared-memory word that raise_fatal reads (CPPWRF_KSLOT_PARAM): the same
// per-member flags as on CUDA.
// the calling thread's slot (0 <= slot < kFatalSlots; an ensemble member's thread before its first launch)
void set_fatal_slot(int slot);
#if defined(CPPWRF_GPUCC)
namespace detail {
static __device__ int fatal_code_dev[kFatalSlots];
}
#endif
// the flag becomes the smallest non-zero code raised (codes are positive; 0: none)
CPPWRF_HD inline void raise_fatal(int code) {
#if defined(CPPWRF_DEVICE_CODE)
#if defined(CPPWRF_USE_CUDA) || (defined(__CUDACC__) && !defined(__HIP__))
  unsigned slot;
  asm("mov.u32 %0, %%dynamic_smem_size;" : "=r"(slot));
  if (slot >= unsigned(kFatalSlots)) slot = 0;
#elif defined(CPPWRF_HIP_KSLOT)
  // HIP: the launch's kernel argument, stored in the block's shared memory (CPPWRF_KSLOT_SET)
  unsigned slot =
      unsigned(__hip_atomic_load(&detail::fatal_slot_lds, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_WORKGROUP));
  if (slot >= unsigned(kFatalSlots)) slot = 0;
#else
  const unsigned slot = 0;  // a HIP translation unit outside the model (no CPPWRF_USE_HIP): slot 0
#endif
  int* f = &detail::fatal_code_dev[slot];
  int old = *static_cast<volatile int*>(f);
  while (old == 0 || code < old) {
    const int seen = atomicCAS(f, old, code);
    if (seen == old) break;
    old = seen;
  }
#else
  int* f = &fatal_code_host[detail::fatal_slot];
  int old = __atomic_load_n(f, __ATOMIC_RELAXED);
  while ((old == 0 || code < old) && !__atomic_compare_exchange_n(f, &old, code, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
  }
#endif
}
#if defined(CPPWRF_USE_GPU) && defined(CPPWRF_GPUCC)
namespace detail {
// the device word of the calling thread's checks: the one its launches raise into (the thread's slot: CUDA's launches
// carry it as their dynamic shared memory, HIP's as a kernel argument)
#if defined(CPPWRF_USE_CUDA)
inline std::size_t fatal_offset() { return std::size_t(fatal_launch_smem()) * sizeof(int); }
#else
inline std::size_t fatal_offset() { return std::size_t(fatal_slot) * sizeof(int); }
#endif
inline void fatal_ck(gpuError_t e, const char* what) {
  if (e != gpuSuccess) fatal_transfer_failed(int(e), what);
}
// clears this translation unit's device flag of the calling thread's slot after a stop, on the thread's own stream
// (a copy on the legacy stream would join another ensemble member's capture)
static inline void fatal_reset_dev() {
  const int zero = 0;
  gpuStream_t s = gpu_launch_stream();
  fatal_ck(gpuMemcpyToSymbolAsync(fatal_code_dev, &zero, sizeof(int), fatal_offset(), gpuMemcpyHostToDevice, s),
           "fatal flag reset");
  fatal_ck(gpuStreamSynchronize(s), "fatal flag reset");
}
}  // namespace detail
#endif
static inline void fatal_check() {
#if defined(CPPWRF_USE_GPU) && defined(CPPWRF_GPUCC)
  // inside a time step (StepScope): the flag is copied to a pinned slot on the stream and read at the step's end
  if (int* slot = detail::fatal_poll_slot(&detail::fatal_reset_dev)) {
    detail::fatal_ck(gpuMemcpyFromSymbolAsync(slot, detail::fatal_code_dev, sizeof(int), detail::fatal_offset(),
                                              gpuMemcpyDeviceToHost, gpu_launch_stream()),
                     "fatal flag copy");
    return;
  }
  detail::fatal_flush();
#endif
  // A decomposed run (tile::hooks.first_code): the flags are read, the smallest code over the workers is taken,
  // and only then cleared. The flags are shared by the tiles of one process (and of one device), never lowered
  // by a read, and every worker reads them after its own kernels and before the collective: every worker gets
  // the smallest code raised by any worker in this call. Nothing raised: nothing to clear.
  int* hf = &fatal_code_host[detail::fatal_slot];
  int code = tile::hooks.first_code ? __atomic_load_n(hf, __ATOMIC_RELAXED) : __atomic_exchange_n(hf, 0, __ATOMIC_RELAXED);
#if defined(CPPWRF_USE_GPU) && defined(CPPWRF_GPUCC)
  // the flag is read now (a decomposed run inside a step: the graph segment so far is launched and waited for, the
  // capture resumes after the collective)
  host_section_begin();
  int dcode = 0;
  const int zero = 0;
  const std::size_t off = detail::fatal_offset();
  gpuStream_t s = gpu_launch_stream();
  detail::fatal_ck(gpuMemcpyFromSymbolAsync(&dcode, detail::fatal_code_dev, sizeof(int), off, gpuMemcpyDeviceToHost, s),
                   "fatal flag copy");
  detail::fatal_ck(gpuStreamSynchronize(s), "fatal flag copy");
  if (dcode != 0) {
    if (!tile::hooks.first_code) {
      detail::fatal_ck(gpuMemcpyToSymbolAsync(detail::fatal_code_dev, &zero, sizeof(int), off, gpuMemcpyHostToDevice, s),
                       "fatal flag reset");
      detail::fatal_ck(gpuStreamSynchronize(s), "fatal flag reset");
    }
    if (code == 0 || dcode < code) code = dcode;
  }
#endif
  if (tile::hooks.first_code) {
    code = tile::hooks.first_code(code);
    if (code != 0) {
      __atomic_store_n(hf, 0, __ATOMIC_RELAXED);
#if defined(CPPWRF_USE_GPU) && defined(CPPWRF_GPUCC)
      detail::fatal_ck(gpuMemcpyToSymbolAsync(detail::fatal_code_dev, &zero, sizeof(int), off, gpuMemcpyHostToDevice, s),
                       "fatal flag reset");
      detail::fatal_ck(gpuStreamSynchronize(s), "fatal flag reset");
#endif
    }
  }
#if defined(CPPWRF_USE_GPU) && defined(CPPWRF_GPUCC)
  host_section_end();
#endif
  if (code != 0) fatal_stop(code);
}

// Deterministic reductions (diagnostics only; not in the hot path).
class Reducer {
 public:
  explicit Reducer(int max_k);
  ~Reducer();
  Reducer(const Reducer&) = delete;
  Reducer& operator=(const Reducer&) = delete;
  template <class F> double max(const Range3D& r, const F& f) { return run<F, true>(r, f); }
  template <class F> double sum(const Range3D& r, const F& f) { return run<F, false>(r, f); }

 private:
  int max_k_;
  double* dpart_ = nullptr;  // device partials (GPU) or unused
  std::vector<double> hpart_;
  // a worker of a decomposed run: the maximum over its points, then over the workers (every worker gets the maximum
  // of the whole range; a maximum does not depend on the order). A sum: the values of the worker's points go to one
  // worker, which adds them in the order of a run with one patch (tile::hooks.sum).
 public:  // a kernel type (GPU: the template argument of a launch must be accessible)
  template <class F> struct Values {
    F f;
    double* out;
    Range3D r;
    CPPWRF_HD void operator()(int i, int j, int k) const {
      out[(std::size_t(k - r.k0) * std::size_t(r.j1 - r.j0) + std::size_t(j - r.j0)) * std::size_t(r.i1 - r.i0) +
          std::size_t(i - r.i0)] = f(i, j, k);
    }
  };

 private:
  template <class F, bool MAX> double run(const Range3D& r0, const F& f) {
    if (tile::ctx.on) {
      Range3D r = r0;
      tile::clip(r);
      if (r.i1 < r.i0) r.i1 = r.i0;
      if (r.j1 < r.j0) r.j1 = r.j0;
      const tile::Ctx saved = tile::ctx;
      tile::ctx.on = false;
      double v = -1e308;
      std::vector<double> vals;
      try {
        if constexpr (MAX) {
          v = run<F, MAX>(r, f);
        } else {
          const std::size_t n = std::size_t(r.i1 - r.i0) * std::size_t(r.j1 - r.j0) * std::size_t(r.k1 > r.k0 ? r.k1 - r.k0 : 0);
          vals.resize(n);
          if (n > 0) {
            double* d = static_cast<double*>(dev_alloc(n * sizeof(double)));
            try {
              parallel_for(r, Values<F>{f, d, r});
              copy_to_host(vals.data(), d, n * sizeof(double));
            } catch (...) {
              dev_free(d);
              throw;
            }
            dev_free(d);
          }
        }
      } catch (...) {
        tile::ctx = saved;
        throw;
      }
      tile::ctx = saved;
      if constexpr (MAX) return tile::hooks.max ? tile::hooks.max(v) : v;
      else return tile::hooks.sum(r0, r, vals.data());
    }
    const Range3D& r = r0;
    int nk = r.k1 - r.k0;
    if (nk <= 0) return MAX ? -1e308 : 0.0;
    if (nk > max_k_) throw std::runtime_error("Reducer: k range exceeds max_k");
#if defined(CPPWRF_USE_GPU)
#if defined(CPPWRF_GPUCC)
#if defined(CPPWRF_FP32_IDENTITY) || defined(CPPWRF_DOUBLE)
    // the FP64 and FP32 identity builds: the CPU build's order (diag.csv as the CPU build's)
    if constexpr (!MAX) detail::kred_seq<F><<<nk, 1, 0, gpu_launch_stream()>>>(f, r, dpart_ CPPWRF_KSLOT_ARG0);
    else detail::kred<F, MAX><<<nk, 256, 0, gpu_launch_stream()>>>(f, r, dpart_ CPPWRF_KSLOT_ARG0);
#else
    detail::kred<F, MAX><<<nk, 256, 0, gpu_launch_stream()>>>(f, r, dpart_ CPPWRF_KSLOT_ARG0);
#endif
    gpu_check_launch("Reducer");
    copy_to_host(hpart_.data(), dpart_, sizeof(double) * nk);
#endif
#else
#pragma omp parallel for schedule(static)
    for (int kk = r.k0; kk < r.k1; ++kk) {
      double acc = MAX ? -1e308 : 0.0;
      for (int j = r.j0; j < r.j1; ++j)
        for (int i = r.i0; i < r.i1; ++i) {
          double v = f(i, j, kk);
          acc = MAX ? (v > acc ? v : acc) : acc + v;
        }
      hpart_[kk - r.k0] = acc;
    }
#endif
    double acc = MAX ? -1e308 : 0.0;
    for (int t = 0; t < nk; ++t) acc = MAX ? (hpart_[t] > acc ? hpart_[t] : acc) : acc + hpart_[t];
    return acc;
  }
};

}  // namespace cppwrf
