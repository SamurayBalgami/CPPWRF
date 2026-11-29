// SPDX-License-Identifier: GPL-3.0-or-later
// WRF's spectral-nudging filter (wrf_filter.F90: spectral_nudging_filter_3dx then _3dy, WRF real*4) against CPPWRF's
// (src/phys/fdda/spnudging_filter.hpp KSnFilter, the rows the model filters), bit for bit, on a 3-D field of the P4
// domain's shape (e_we = 120, e_sn = 90, 44 levels) with u-, v- and mass-like contents and several wave numbers.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include "phys/fdda/spnudging_filter.hpp"

extern "C" {
void __sn_filter_MOD_spectral_nudging_filter_3dx(float* f, int* nwave, int* ids, int* ide, int* jds, int* jde, int* kds,
                                               int* kde, int* ims, int* ime, int* jms, int* jme, int* kms, int* kme,
                                               int* its, int* ite, int* jts, int* jte, int* kts, int* kte);
void __sn_filter_MOD_spectral_nudging_filter_3dy(float* f, int* nwave, int* ids, int* ide, int* jds, int* jde, int* kds,
                                               int* kde, int* ims, int* ime, int* jms, int* jme, int* kms, int* kme,
                                               int* its, int* ite, int* jts, int* jte, int* kts, int* kte);
void wrf_error_fatal_(const char*, int) {}
void wrf_message_(const char*, int) {}
}

int main() {
  int e_we = 120, e_sn = 90, e_vert = 45;  // mass nx = 119, ny = 89, nz = 44
  const int nx = e_we - 1, ny = e_sn - 1, nz = e_vert - 1;
  std::mt19937 g(7);
  std::normal_distribution<float> nd(0.f, 1.f);
  long bad = 0, cells = 0;
  for (int nw0 : {0, 2, 3, 5}) {
    int nwx = nw0, nwy = nw0 == 0 ? 6 : nw0 + 1;
    // WRF memory: f(ims:ime, kms:kme, jms:jme) with ims = 1, ime = e_we, kms = 1, kme = e_vert, jms = 1, jme = e_sn
    int ids = 1, ide = e_we, jds = 1, jde = e_sn, kds = 1, kde = e_vert, ims = 1, ime = e_we, jms = 1, jme = e_sn,
        kms = 1, kme = e_vert, its = 1, ite = e_we, jts = 1, jte = e_sn, kts = 1, kte = e_vert - 1;
    std::vector<float> fw(std::size_t(e_we) * e_vert * e_sn, 0.f);
    auto F = [&](int i, int k, int j) -> float& { return fw[(i - 1) + std::size_t(e_we) * ((k - 1) + std::size_t(e_vert) * (j - 1))]; };
    // CPPWRF: dif(i, j, k), nxf = e_we, nyf = e_sn
    cppwrf::phys::fdda::SnGridT<float> d{nullptr, e_we, e_sn};
    std::vector<float> dif(std::size_t(e_we) * e_sn * nz, 0.f);
    d.dif = dif.data();
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          const float v = 2.f * std::sin(0.07f * float(i) + 0.03f * float(k)) * std::cos(0.05f * float(j)) + 0.3f * nd(g);
          F(i + 1, k + 1, j + 1) = v;
          d.at(i, j, k) = v;
        }
    __sn_filter_MOD_spectral_nudging_filter_3dx(fw.data(), &nwx, &ids, &ide, &jds, &jde, &kds, &kde, &ims, &ime, &jms,
                                               &jme, &kms, &kme, &its, &ite, &jts, &jte, &kts, &kte);
    __sn_filter_MOD_spectral_nudging_filter_3dy(fw.data(), &nwy, &ids, &ide, &jds, &jde, &kds, &kde, &ims, &ime, &jms,
                                               &jme, &kms, &kme, &its, &ite, &jts, &jte, &kts, &kte);
    std::vector<float> wsx(e_we + 15), wsy(e_sn + 15), scr(std::size_t(2) * nz * std::max(std::size_t(e_we) * ny, std::size_t(e_sn) * nx));
    cppwrf::phys::fftpack5::rfftmi<float>(e_we, wsx.data(), e_we + 15, 0);
    cppwrf::phys::fftpack5::rfftmi<float>(e_sn, wsy.data(), e_sn + 15, 0);
    const cppwrf::phys::fdda::KSnFilter fx{d, scr.data(), wsx.data(), e_we, nwx, ny, true};
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j) fx(j, k);
    const cppwrf::phys::fdda::KSnFilter fy{d, scr.data(), wsy.data(), e_sn, nwy, nx, false};
    for (int k = 0; k < nz; ++k)
      for (int i = 0; i < nx; ++i) fy(i, k);
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          ++cells;
          std::uint32_t a, b;
          const float wv = F(i + 1, k + 1, j + 1), cv = d.at(i, j, k);
          std::memcpy(&a, &wv, 4);
          std::memcpy(&b, &cv, 4);
          if (a != b) {
            if (bad < 8) std::printf("nw %d/%d i=%d j=%d k=%d wrf %a cppwrf %a\n", nwx, nwy, i, j, k, wv, cv);
            ++bad;
          }
        }
  }
  std::printf("spectral nudging filter: %ld points, %ld differing\n", cells, bad);
  return bad ? 1 : 0;
}
