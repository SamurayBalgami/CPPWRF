// SPDX-License-Identifier: GPL-3.0-or-later
// The rcpps / rsqrtps emulation of src/core/libmvec_sse4_trig.hpp (hw_rcp1, hw_rsqrt1: Intel's tables, or AMD's
// with -DCPPWRF_LIBMVEC_AMD) over all 2^32 float bit patterns, hashed as the hardware fingerprint program hashes the
// CPU's instructions (FNV-1a 64 over the result bytes, four lanes at a time in input order). The measured
// fingerprints (2026-11-27, every input): Intel Comet Lake, Emerald Rapids, Granite Rapids rcpps 4609b335c9aaaa83,
// rsqrtps ad542f29103b13ba; AMD Zen 3, Zen 4, Zen 5 rcpps 87e0266d8c70ca83, rsqrtps 1ed48778d4ae93ba. Runs on any
// x86-64 CPU (the emulation only); exit 1 if the hashes differ from the build's vendor's.
//   g++ -std=c++20 -O2 -Isrc [-DCPPWRF_LIBMVEC_AMD] tools/rcpps_fingerprint.cpp -o rcpps_fingerprint
#include <cstdint>
#include <cstdio>
#include <cstring>

#include "core/libmvec_sse4_trig.hpp"

namespace {
std::uint64_t fnv(std::uint64_t h, const std::uint32_t* w, int n) {
  unsigned char b[16];
  std::memcpy(b, w, std::size_t(n) * 4);
  for (int i = 0; i < n * 4; ++i) h = (h ^ b[i]) * 1099511628211ull;
  return h;
}
}  // namespace

int main() {
  std::uint64_t hr = 1469598103934665603ull, hs = hr;
  for (std::uint64_t x = 0; x <= 0xffffffffull; x += 4) {
    std::uint32_t r[4], s[4];
    for (int l = 0; l < 4; ++l) {
      r[l] = cppwrf::mvec_sse4::hw_rcp1(std::uint32_t(x + std::uint64_t(l)));
      s[l] = cppwrf::mvec_sse4::hw_rsqrt1(std::uint32_t(x + std::uint64_t(l)));
    }
    hr = fnv(hr, r, 4);
    hs = fnv(hs, s, 4);
  }
#if defined(CPPWRF_LIBMVEC_AMD)
  const char* vendor = "AMD";
  const std::uint64_t wr = 0x87e0266d8c70ca83ull, ws = 0x1ed48778d4ae93baull;
#else
  const char* vendor = "Intel";
  const std::uint64_t wr = 0x4609b335c9aaaa83ull, ws = 0xad542f29103b13baull;
#endif
  const bool ok = hr == wr && hs == ws;
  std::printf("emulation (%s tables): rcpps=%016llx rsqrtps=%016llx; measured %s rcpps=%016llx rsqrtps=%016llx: %s\n",
              vendor, (unsigned long long)hr, (unsigned long long)hs, vendor, (unsigned long long)wr,
              (unsigned long long)ws, ok ? "equal" : "DIFFERENT");
  return ok ? 0 : 1;
}
