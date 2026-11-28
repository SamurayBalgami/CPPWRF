// SPDX-License-Identifier: GPL-3.0-or-later
// The min / max selections of core/backend.hpp on the device against the host and an explicit oracle, bit for bit,
// in double and float: c_min / c_max (a < b ? a : b, a > b ? a : b), sel_if, std_min / std_max and CPPWRF_STD_MIN /
// CPPWRF_STD_MAX (libstdc++'s std::min / std::max), fmin_x86 / fmax_x86 / fmin_x86_k / fmax_x86_k (glibc's fmin /
// fmax, the constant second), each with two variables and with the constants +0, -0, 1 and -1 written in the call,
// where nvcc folds a C++ conditional into PTX min / max (which order -0 below +0 and return the non-NaN operand).
// Inputs: every ordered pair of edge values (zeros of both signs, subnormals, infinities, quiet and signaling NaNs,
// ordinary numbers) and pseudo-random bit patterns. Two NaNs count as equal (exact.py compares NaN with NaN alike).
// Besides, the plain C++ forms (x < 0 ? x : 0, std::min(0, x), std::fmin(x, 0)) are evaluated on the device and
// their differences from the host counted and printed, not failed: they show what the helpers prevent.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

#include "core/backend.hpp"

namespace {
constexpr int kOps = 26, kChecked = 23;  // ops kChecked.. are the plain C++ forms (counted, not failed)
const char* kNames[kOps] = {
    "c_min(a,b)",      "c_max(a,b)",      "c_min(a,0)",      "c_min(0,a)",       "c_max(a,0)",
    "c_max(0,a)",      "c_min(a,-0)",     "c_max(a,-0)",     "c_min(a,1)",       "c_max(a,-1)",
    "std_min(a,b)",    "std_max(a,b)",    "STD_MIN(0,a)",    "STD_MAX(0,a)",     "STD_MIN(a,0)",
    "STD_MAX(a,0)",    "fmin_x86_k(0,a)", "fmax_x86_k(0,a)", "fmin_x86(a,0)",    "fmax_x86(a,0)",
    "sel_lt(a,b)",     "sel_gt(a,b)",     "sel_if(a<0,a,0)", "plain a<0?a:0",    "plain std::min(0,a)",
    "plain std::fmin(a,0)"};

template <class T>
CPPWRF_HD inline void eval(const T* in, int i, T* out) {
  const T a = in[2 * i], b = in[2 * i + 1];
  T* r = out + std::size_t(i) * kOps;
  r[0] = c_min(a, b);
  r[1] = c_max(a, b);
  r[2] = c_min(a, T(0));
  r[3] = c_min(T(0), a);
  r[4] = c_max(a, T(0));
  r[5] = c_max(T(0), a);
  r[6] = c_min(a, -T(0));
  r[7] = c_max(a, -T(0));
  r[8] = c_min(a, T(1));
  r[9] = c_max(a, T(-1));
  r[10] = cppwrf::std_min(a, b);
  r[11] = cppwrf::std_max(a, b);
  r[12] = CPPWRF_STD_MIN(T(0), a);  // std::min on the host, ::cppwrf::std_min on the device
  r[13] = CPPWRF_STD_MAX(T(0), a);
  r[14] = CPPWRF_STD_MIN(a, T(0));
  r[15] = CPPWRF_STD_MAX(a, T(0));
  r[16] = fmin_x86_k(T(0), a);
  r[17] = fmax_x86_k(T(0), a);
  r[18] = fmin_x86(a, T(0));
  r[19] = fmax_x86(a, T(0));
  r[20] = cppwrf::sel_lt(a, b);
  r[21] = cppwrf::sel_gt(a, b);
  r[22] = cppwrf::sel_if(a < T(0), a, T(0));  // Morrison's `if (x < 0) e = x;` with e = 0
  r[23] = a < T(0) ? a : T(0);
  r[24] = std::min(T(0), a);
  r[25] = std::fmin(a, T(0));
}

template <class T>
struct K {
  const T* in;
  T* out;
  CPPWRF_HD void operator()(int i, int) const { eval(in, i, out); }
};

template <class T>
bool is_snan(T v) {
  if constexpr (sizeof(T) == 8) {
    std::uint64_t u;
    std::memcpy(&u, &v, 8);
    return std::isnan(v) && !((u >> 51) & 1u);
  } else {
    std::uint32_t u;
    std::memcpy(&u, &v, 4);
    return std::isnan(v) && !((u >> 22) & 1u);
  }
}
template <class T>
bool same(T a, T b) {
  if (std::isnan(a) && std::isnan(b)) return true;
  return std::memcmp(&a, &b, sizeof(T)) == 0;
}
// the selections spelled out: x when (x < y) (lt) or (x > y) (gt) holds, else y; both false for a NaN operand
template <class T>
T pick(T x, T y, bool gt) {
  const bool ordered = !std::isnan(x) && !std::isnan(y);
  return ordered && (gt ? x > y : x < y) ? x : y;
}
// glibc 2.41's fmin / fmax on x86-64 (s_fmin.S / s_fmax.S): minsd / maxsd with x the destination, a quiet NaN the
// other operand, a signaling NaN or two NaNs a NaN
template <class T>
T glibc_minmax(T x, T y, bool gt) {
  const bool xn = std::isnan(x), yn = std::isnan(y);
  if (!xn && !yn) return pick(x, y, gt);
  if (yn && !xn) return is_snan(y) ? T(NAN) : x;
  if (xn && !yn) return is_snan(x) ? T(NAN) : y;
  return T(NAN);
}
template <class T>
T oracle(int op, T a, T b) {
  const T z = T(0), nz = -T(0);
  switch (op) {
    case 0: return pick(a, b, false);
    case 1: return pick(a, b, true);
    case 2: return pick(a, z, false);
    case 3: return pick(z, a, false);
    case 4: return pick(a, z, true);
    case 5: return pick(z, a, true);
    case 6: return pick(a, nz, false);
    case 7: return pick(a, nz, true);
    case 8: return pick(a, T(1), false);
    case 9: return pick(a, T(-1), true);
    case 10: return pick(b, a, false);  // std::min(a, b): b < a ? b : a
    case 11: return pick(b, a, true);   // std::max(a, b): a < b ? b : a
    case 12: return pick(a, z, false);
    case 13: return pick(a, z, true);
    case 14: return pick(z, a, false);
    case 15: return pick(z, a, true);
    case 16: return glibc_minmax(a, z, false);  // the constant second
    case 17: return glibc_minmax(a, z, true);
    case 18: return glibc_minmax(a, z, false);
    case 19: return glibc_minmax(a, z, true);
    case 20: return pick(a, b, false);
    case 21: return pick(a, b, true);
    case 22: return pick(a, z, false);
    case 23: return pick(a, z, false);
    case 24: return pick(a, z, false);
    default: return glibc_minmax(a, z, false);
  }
}

template <class T>
T from_bits(std::uint64_t u) {
  T v;
  if constexpr (sizeof(T) == 8) {
    std::memcpy(&v, &u, 8);
  } else {
    const std::uint32_t w = std::uint32_t(u);
    std::memcpy(&v, &w, 4);
  }
  return v;
}
std::uint64_t mix(std::uint64_t z) {
  z += 0x9e3779b97f4a7c15ull;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}

template <class T>
int run(const char* tname) {
  std::vector<T> ed = {T(0), -T(0), T(1), T(-1), T(0.5), T(-2.5), T(1e30), T(-1e30), T(INFINITY), T(-INFINITY),
                       T(NAN), -T(NAN), std::numeric_limits<T>::denorm_min(), -std::numeric_limits<T>::denorm_min(),
                       std::numeric_limits<T>::min(), std::numeric_limits<T>::max()};
  ed.push_back(sizeof(T) == 8 ? from_bits<T>(0x7ff0000000000001ull) : from_bits<T>(0x7f800001u));  // signaling NaNs
  ed.push_back(sizeof(T) == 8 ? from_bits<T>(0xfff4000000000000ull) : from_bits<T>(0xffa00000u));
  const int ne = int(ed.size()), nedge = ne * ne, nrand = 1 << 14;
  const int n = nedge + nrand;
  std::vector<T> in(2 * std::size_t(n));
  std::uint64_t s = 0x5e1ec7ull;
  for (int t = 0; t < n; ++t) {
    if (t < nedge) {
      in[2 * t] = ed[t / ne], in[2 * t + 1] = ed[t % ne];
    } else {  // random bits; every eighth pair with a zero or a copy of the other operand's magnitude
      const std::uint64_t r0 = mix(s++), r1 = mix(s++);
      in[2 * t] = from_bits<T>(sizeof(T) == 8 ? r0 : r0 >> 32);
      in[2 * t + 1] = from_bits<T>(sizeof(T) == 8 ? r1 : r1 >> 32);
      if ((r1 & 7) == 0) in[2 * t + 1] = (r1 & 8) ? -T(0) : T(0);
      if ((r1 & 7) == 1) in[2 * t + 1] = -in[2 * t];
    }
  }
  std::vector<T> h(std::size_t(n) * kOps);
  for (int t = 0; t < n; ++t) eval(in.data(), t, h.data());
#if defined(CPPWRF_USE_GPU)
  std::vector<T> g(h.size());
  T* din = static_cast<T*>(cppwrf::dev_alloc(in.size() * sizeof(T)));
  T* dout = static_cast<T*>(cppwrf::dev_alloc(g.size() * sizeof(T)));
  cppwrf::copy_to_dev(din, in.data(), in.size() * sizeof(T));
  cppwrf::column_for(cppwrf::Range2D{0, n, 0, 1}, K<T>{din, dout});
  cppwrf::copy_to_host(g.data(), dout, g.size() * sizeof(T));
  cppwrf::dev_free(din);
  cppwrf::dev_free(dout);
#endif
  int fails = 0;
  for (int op = 0; op < kOps; ++op) {
    int bad = 0, plain_diff = 0;
    for (int t = 0; t < n; ++t) {
      const T a = in[2 * std::size_t(t)], b = in[2 * std::size_t(t) + 1];
      const T want = oracle(op, a, b), hv = h[std::size_t(t) * kOps + op];
      if (op < kChecked && !same(hv, want)) {
        if (bad++ < 3)
          std::printf("%s %-20s a=%a b=%a: host %a, oracle %a\n", tname, kNames[op], double(a), double(b), double(hv),
                      double(want));
      }
#if defined(CPPWRF_USE_GPU)
      const T gv = g[std::size_t(t) * kOps + op];
      if (op < kChecked && !same(gv, want)) {
        if (bad++ < 3)
          std::printf("%s %-20s a=%a b=%a: device %a, host %a, oracle %a\n", tname, kNames[op], double(a), double(b),
                      double(gv), double(hv), double(want));
      }
      if (op >= kChecked && !same(gv, hv)) {
        if (plain_diff++ < 2)
          std::printf("%s %-20s (plain C++, not a failure) a=%a b=%a: device %a, host %a\n", tname, kNames[op],
                      double(a), double(b), double(gv), double(hv));
      }
#endif
    }
    if (bad) std::printf("%s %-20s %d of %d differ\n", tname, kNames[op], bad, n);
    if (plain_diff) std::printf("%s %-20s device differs from host on %d of %d inputs (plain C++)\n", tname,
                                kNames[op], plain_diff, n);
    fails += bad;
  }
  return fails;
}
}  // namespace

int main() {
  const int fails = run<double>("d") + run<float>("f");
#if defined(CPPWRF_USE_GPU)
  std::printf("%s: min / max selections, device against host and the oracle\n", cppwrf::backend_name());
#else
  std::printf("CPU build: min / max selections on the host against the oracle (no device to compare)\n");
#endif
  std::printf(fails ? "FAIL (%d)\n" : "PASS\n", fails);
  return fails ? 1 : 0;
}
