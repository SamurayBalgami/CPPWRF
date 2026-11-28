// SPDX-License-Identifier: GPL-3.0-or-later
// FFTPACK5 port (src/phys/fdda/fftpack5.hpp) against WRF's Fortran FFTPACK5, bit for bit: rfftmi, rfftmf, rfftmb
// for every length n in [1, NMAX] and several lots, on random data and on smooth fields. Linked with WRF's
// fftpack5 objects built as WRF builds them (gfortran -O0, without / with -fdefault-real-8): template L = float /
// double accordingly (the LITERAL_DOUBLE define). Exit 1 on any difference.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include "phys/fdda/fftpack5.hpp"

extern "C" {
void rfftmi_(int* n, float* wsave, int* lensav, int* ier);
void rfftmf_(int* lot, int* jump, int* n, int* inc, float* r, int* lenr, float* wsave, int* lensav, float* work,
             int* lenwrk, int* ier);
void rfftmb_(int* lot, int* jump, int* n, int* inc, float* r, int* lenr, float* wsave, int* lensav, float* work,
             int* lenwrk, int* ier);
// WRF's error hooks that xerfft references (not reached)
void wrf_error_fatal_(const char*, int) {}
void wrf_message_(const char*, int) {}
}

#ifdef LITERAL_DOUBLE
using L = double;
#else
using L = float;
#endif
namespace fp = cppwrf::phys::fftpack5;

static std::uint32_t bits(float x) { std::uint32_t u; std::memcpy(&u, &x, 4); return u; }

int main(int argc, char** argv) {
  const int nmax = argc > 1 ? std::atoi(argv[1]) : 400;
  std::mt19937 g(12345);
  std::uniform_real_distribution<float> uni(-3.0f, 3.0f);
  long tests = 0, bad = 0;
  for (int n = 1; n <= nmax; ++n) {
    for (int lot : {1, 3, 46}) {
      int lensav = n + 15, inc = 1, jump = n, lenr = n * lot, lenwrk = lenr, ier = 0, ier2 = 0;
      std::vector<float> ws1(lensav, 0.f), ws2(lensav, 0.f), r1(lenr), r2, w1(lenwrk), w2(lenwrk);
      rfftmi_(&n, ws1.data(), &lensav, &ier);
      fp::rfftmi<L>(n, ws2.data(), lensav, ier2);
      for (int i = 0; i < lensav; ++i)
        if (bits(ws1[i]) != bits(ws2[i])) { if (bad < 10) std::printf("wsave n=%d i=%d %a %a\n", n, i, ws1[i], ws2[i]); ++bad; break; }
      for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < lenr; ++i)
          r1[i] = pass ? std::sin(0.37f * float(i % n)) * 2.5f + 0.01f * float(i / n) : uni(g);
        r2 = r1;
        rfftmf_(&lot, &jump, &n, &inc, r1.data(), &lenr, ws1.data(), &lensav, w1.data(), &lenwrk, &ier);
        fp::rfftmf<L>(lot, jump, n, inc, r2.data(), lenr, ws2.data(), lensav, w2.data(), lenwrk, ier2);
        ++tests;
        for (int i = 0; i < lenr; ++i)
          if (bits(r1[i]) != bits(r2[i])) { if (bad < 10) std::printf("rfftmf n=%d lot=%d i=%d %a %a\n", n, lot, i, r1[i], r2[i]); ++bad; break; }
        // zero the high waves as the spectral filter does, then back
        for (int j = 0; j < lot; ++j)
          for (int i = std::min(1 + 2 * 3, n); i < n; ++i) { r1[i + j * n] = 0.f; r2[i + j * n] = 0.f; }
        rfftmb_(&lot, &jump, &n, &inc, r1.data(), &lenr, ws1.data(), &lensav, w1.data(), &lenwrk, &ier);
        fp::rfftmb<L>(lot, jump, n, inc, r2.data(), lenr, ws2.data(), lensav, w2.data(), lenwrk, ier2);
        ++tests;
        for (int i = 0; i < lenr; ++i)
          if (bits(r1[i]) != bits(r2[i])) { if (bad < 10) std::printf("rfftmb n=%d lot=%d i=%d %a %a\n", n, lot, i, r1[i], r2[i]); ++bad; break; }
      }
    }
  }
  std::printf("fftpack5 %s literals: n = 1..%d, %ld transforms, %ld differing\n", sizeof(L) == 8 ? "double" : "float",
              nmax, tests, bad);
  return bad ? 1 : 0;
}
