// SPDX-License-Identifier: GPL-3.0-or-later
// The min / max selections of core/backend.hpp on the device against the host and an explicit oracle, bit for bit,
// in double and float: c_min / c_max (a < b ? a : b, a > b ? a : b), sel_if, std_min / std_max and CPPWRF_STD_MIN /
// CPPWRF_STD_MAX (libstdc++'s std::min / std::max), sel_lt / sel_gt / sel_ge / sel_le, fmin_x86 / fmax_x86 /
// fmin_x86_k / fmax_x86_k (glibc's fmin / fmax, the constant second), each with two variables and with the constants +0, -0, 1 and -1 written in the call,
// where nvcc folds a C++ conditional into PTX min / max (which order -0 below +0 and return the non-NaN operand).
// Inputs: every ordered pair of edge values (zeros of both signs, subnormals, infinities, quiet and signaling NaNs of
// both signs and with payloads, ordinary numbers) and pseudo-random bit patterns (some with a zero, a negated copy or
// a NaN with a random payload as the other operand).
// Strict: every result is compared bit for bit, a NaN's sign and payload included (the suites' exact.py counts two
// NaNs equal and would not see a canonical NaN in place of the operand's own), device against the oracle, host
// against the oracle and device against host. The one exception is glibc's x + y for a signaling NaN or two NaNs
// (fmin_x86 / fmax_x86): a NaN computed by an addition, whose payload the device's adder does not keep (x86 quiets
// the first NaN operand, CUDA returns 0x7fffffff); there any NaN passes.
// Besides, the plain C++ forms (x < 0 ? x : 0, std::min(0, x), std::fmin(x, 0)) are evaluated on the device and
// their differences from the host counted and printed, not failed: they show what the helpers prevent.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "core/backend.hpp"

namespace {
constexpr int kOps = 41, kChecked = 38;  // ops kChecked.. are the plain C++ forms (counted, not failed)
const char* kNames[kOps] = {
    "c_min(a,b)",      "c_max(a,b)",      "c_min(a,0)",      "c_min(0,a)",       "c_max(a,0)",
    "c_max(0,a)",      "c_min(a,-0)",     "c_max(a,-0)",     "c_min(a,1)",       "c_max(a,-1)",
    "std_min(a,b)",    "std_max(a,b)",    "STD_MIN(0,a)",    "STD_MAX(0,a)",     "STD_MIN(a,0)",
    "STD_MAX(a,0)",    "fmin_x86_k(0,a)", "fmax_x86_k(0,a)", "fmin_x86(a,0)",    "fmax_x86(a,0)",
    "sel_lt(a,b)",     "sel_gt(a,b)",     "sel_if(a<0,a,0)", "c_min(-0,a)",      "c_max(-0,a)",
    "sel_lt(0,a)",     "sel_gt(0,a)",     "sel_lt(a,0)",     "sel_gt(a,0)",      "STD_MIN(-0,a)",
    "STD_MAX(-0,a)",   "c_min(1,a)",      "c_max(-1,a)",     "sel_if(a>0,0,a)",  "sel_ge(a,b)",
    "sel_le(a,b)",     "sel_ge(0,a)",     "sel_le(0,a)",     "plain a<0?a:0",
    "plain std::min(0,a)", "plain std::fmin(a,0)"};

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
  r[23] = c_min(-T(0), a);  // the constant first: a NaN a passes through (ptxas's FMNMX.NAN form)
  r[24] = c_max(-T(0), a);
  r[25] = cppwrf::sel_lt(T(0), a);
  r[26] = cppwrf::sel_gt(T(0), a);
  r[27] = cppwrf::sel_lt(a, T(0));
  r[28] = cppwrf::sel_gt(a, T(0));
  r[29] = CPPWRF_STD_MIN(-T(0), a);
  r[30] = CPPWRF_STD_MAX(-T(0), a);
  r[31] = c_min(T(1), a);
  r[32] = c_max(T(-1), a);
  r[33] = cppwrf::sel_if(a > T(0), T(0), a);  // a NaN a passes through
  r[34] = cppwrf::sel_ge(a, b);
  r[35] = cppwrf::sel_le(a, b);
  r[36] = cppwrf::sel_ge(T(0), a);  // `if (a <= 0) a = 0;`
  r[37] = cppwrf::sel_le(T(0), a);
  r[38] = a < T(0) ? a : T(0);
  r[39] = std::min(T(0), a);
  r[40] = std::fmin(a, T(0));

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
// bit for bit; `computed`: the expected value is a NaN made by an addition (glibc's x + y), where any NaN passes
template <class T>
bool same(T a, T b, bool computed) {
  if (computed) return std::isnan(a) && std::isnan(b);
  return std::memcmp(&a, &b, sizeof(T)) == 0;
}
// the selections spelled out: x when (x < y) (lt) or (x > y) (gt) holds, else y; both false for a NaN operand. The
// result is one of the operands itself (its bits)
template <class T>
T pick(T x, T y, bool gt) {
  const bool ordered = !std::isnan(x) && !std::isnan(y);
  return ordered && (gt ? x > y : x < y) ? x : y;
}
// x when (x >= y) (ge) or (x <= y) (le) holds, else y (both false for a NaN operand)
template <class T>
T pick_e(T x, T y, bool ge) {
  const bool ordered = !std::isnan(x) && !std::isnan(y);
  return ordered && (ge ? x >= y : x <= y) ? x : y;
}
// glibc 2.41's fmin / fmax on x86-64 (s_fmin.S / s_fmax.S): minsd / maxsd with x the destination, a quiet NaN the
// other operand, a signaling NaN or two NaNs x + y (computed = true: a NaN whose payload is the adder's)
template <class T>
T glibc_minmax(T x, T y, bool gt, bool& computed) {
  const bool xn = std::isnan(x), yn = std::isnan(y);
  computed = false;
  if (!xn && !yn) return pick(x, y, gt);
  if (yn && !xn && !is_snan(y)) return x;
  if (xn && !yn && !is_snan(x)) return y;
  computed = true;
  return T(NAN);
}
template <class T>
T oracle(int op, T a, T b, bool& computed) {
  const T z = T(0), nz = -T(0);
  computed = false;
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
    case 16: return glibc_minmax(a, z, false, computed);  // the constant second
    case 17: return glibc_minmax(a, z, true, computed);
    case 18: return glibc_minmax(a, z, false, computed);
    case 19: return glibc_minmax(a, z, true, computed);
    case 20: return pick(a, b, false);
    case 21: return pick(a, b, true);
    case 22: return pick(a, z, false);
    case 23: return pick(nz, a, false);
    case 24: return pick(nz, a, true);
    case 25: return pick(z, a, false);
    case 26: return pick(z, a, true);
    case 27: return pick(a, z, false);
    case 28: return pick(a, z, true);
    case 29: return pick(a, nz, false);  // std::min(-0, a): a < -0 ? a : -0
    case 30: return pick(a, nz, true);   // std::max(-0, a): -0 < a ? a : -0
    case 31: return pick(T(1), a, false);
    case 32: return pick(T(-1), a, true);
    case 33: return !std::isnan(a) && a > z ? z : a;
    case 34: return pick_e(a, b, true);
    case 35: return pick_e(a, b, false);
    case 36: return pick_e(z, a, true);
    case 37: return pick_e(z, a, false);
    case 38: return pick(a, z, false);
    case 39: return pick(a, z, false);
    default: return glibc_minmax(a, z, false, computed);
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
// the bit pattern (a NaN's sign and payload visible)
template <class T>
std::string hex(T v) {
  char buf[24];
  if constexpr (sizeof(T) == 8) {
    std::uint64_t u;
    std::memcpy(&u, &v, 8);
    std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(u));
  } else {
    std::uint32_t u;
    std::memcpy(&u, &v, 4);
    std::snprintf(buf, sizeof buf, "%08x", u);
  }
  return buf;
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
  // quiet NaNs with payloads, of both signs, and a signaling NaN with a payload
  ed.push_back(sizeof(T) == 8 ? from_bits<T>(0x7ff8000000012345ull) : from_bits<T>(0x7fc12345u));
  ed.push_back(sizeof(T) == 8 ? from_bits<T>(0xfffc0000000abcdeull) : from_bits<T>(0xffd0abcdu));
  ed.push_back(sizeof(T) == 8 ? from_bits<T>(0x7ff00000000fedcbull) : from_bits<T>(0x7f80fedcu));
  const int ne = int(ed.size()), nedge = ne * ne, nrand = 1 << 14;
  const int n = nedge + nrand;
  std::vector<T> in(2 * std::size_t(n));
  std::uint64_t s = 0x5e1ec7ull;
  for (int t = 0; t < n; ++t) {
    if (t < nedge) {
      in[2 * t] = ed[t / ne], in[2 * t + 1] = ed[t % ne];
    } else {  // random bits; every eighth pair with a zero, a negated copy of the first operand or a NaN first
      const std::uint64_t r0 = mix(s++), r1 = mix(s++);
      in[2 * t] = from_bits<T>(sizeof(T) == 8 ? r0 : r0 >> 32);
      in[2 * t + 1] = from_bits<T>(sizeof(T) == 8 ? r1 : r1 >> 32);
      if ((r1 & 7) == 0) in[2 * t + 1] = (r1 & 8) ? -T(0) : T(0);
      if ((r1 & 7) == 1) in[2 * t + 1] = -in[2 * t];
      if ((r1 & 7) == 2)  // a NaN with a random payload and sign as the first operand
        in[2 * t] = sizeof(T) == 8 ? from_bits<T>(r0 | 0x7ff0000000000001ull)
                                   : from_bits<T>(std::uint64_t(std::uint32_t(r0 >> 32) | 0x7f800001u));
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
      bool computed = false;
      const T want = oracle(op, a, b, computed), hv = h[std::size_t(t) * kOps + op];
      if (op < kChecked && !same(hv, want, computed)) {
        if (bad++ < 3)
          std::printf("%s %-20s a=%s b=%s: host %s, oracle %s\n", tname, kNames[op], hex(a).c_str(), hex(b).c_str(),
                      hex(hv).c_str(), hex(want).c_str());
      }
#if defined(CPPWRF_USE_GPU)
      const T gv = g[std::size_t(t) * kOps + op];
      if (op < kChecked && (!same(gv, want, computed) || !same(gv, hv, computed))) {
        if (bad++ < 3)
          std::printf("%s %-20s a=%s b=%s: device %s, host %s, oracle %s\n", tname, kNames[op], hex(a).c_str(),
                      hex(b).c_str(), hex(gv).c_str(), hex(hv).c_str(), hex(want).c_str());
      }
      if (op >= kChecked && !same(gv, hv, false)) {
        if (plain_diff++ < 2)
          std::printf("%s %-20s (plain C++, not a failure) a=%s b=%s: device %s, host %s\n", tname, kNames[op],
                      hex(a).c_str(), hex(b).c_str(), hex(gv).c_str(), hex(hv).c_str());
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
