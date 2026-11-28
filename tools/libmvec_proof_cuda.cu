// SPDX-License-Identifier: GPL-3.0-or-later
// The vendor's rcpps on the GPU: cppwrf::mvec::log / log10 (src/core/libmvec_x86.hpp) over the input set of
// tests/unit/test_libmvec.cpp and cppwrf::mvec4::powf (src/core/libmvec_f4.hpp) over 2^22 pseudo-random pairs and
// the special values, device against host, bit for bit; and the device's log / log10 hashed as test_libmvec hashes
// them, against glibc libmvec's hashes on a CPU of the build's vendor (Intel by default, AMD with
// -DCPPWRF_LIBMVEC_AMD, CMake CPPWRF_LIBMVEC_VENDOR=amd): the device reads the same vendor table as the host.
//   nvcc -std=c++20 -O3 --fmad=false -arch=native -DCPPWRF_GLIBC_MATH -DCPPWRF_FP32_IDENTITY [-DCPPWRF_LIBMVEC_AMD] \
//        -Isrc -Itools -Xcompiler -ffp-contract=off --expt-relaxed-constexpr tools/libmvec_proof_cuda.cu -o mvec_cuda
//   ./mvec_cuda          (exit 1 when any result or hash differs)
#include "proof_gpu_runtime.hpp"  // <cuda_runtime.h>, or HIP's

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "core/libmvec_f4.hpp"
#include "core/libmvec_x86.hpp"

namespace {
std::uint64_t bits_of(double v) {
  std::uint64_t b;
  std::memcpy(&b, &v, sizeof b);
  return b;
}
double from_bits(std::uint64_t b) {
  double v;
  std::memcpy(&v, &b, sizeof v);
  return v;
}
std::uint32_t fbits(float v) {
  std::uint32_t b;
  std::memcpy(&b, &v, sizeof b);
  return b;
}
// tests/unit/test_libmvec.cpp's input set (tools/libmvec_tables.py builds the same)
std::vector<double> inputs() {
  std::uint64_t s = 0;
  auto sm = [&s] {  // splitmix64
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
  };
  std::vector<double> x;
  for (std::uint64_t b : {0x0ull, 0x8000000000000000ull, 0x1ull, 0x000fffffffffffffull, 0x8000000000000001ull,
                          0x0010000000000000ull, 0x0010000000000001ull, 0x7fefffffffffffffull, 0x7ff0000000000000ull,
                          0xfff0000000000000ull, 0x7ff8000000000000ull, 0xfff8000000000000ull, 0x7ff0000000000001ull,
                          0x7ff4000000000000ull, 0xbff0000000000000ull, 0x3ff0000000000000ull, 0x3fefffffffffffffull,
                          0x3ff0000000000001ull, 0x4024000000000000ull})
    x.push_back(from_bits(b));
  const std::uint64_t low_mask = (1ull << 41) - 1, tie = (0xfffull << 29) | (1ull << 28);
  for (std::uint64_t e : {1, 2, 512, 1000, 1021, 1022, 1023, 1024, 1025, 1100, 1536, 2045, 2046})
    for (std::uint64_t t = 0; t < 2048; ++t)
      for (std::uint64_t low : {std::uint64_t(0), low_mask, tie, tie - 1, sm() & low_mask})
        x.push_back(from_bits(e << 52 | t << 41 | low));
  for (int i = 0; i < 65536; ++i) x.push_back(from_bits(sm()));
  for (int i = 0; i < 65536; ++i) x.push_back(from_bits(0x0010000000000000ull + sm() % 0x7fe0000000000000ull));
  for (int i = 0; i < 65536; ++i) x.push_back(0.5 + 1.5 * double(sm() >> 11) * 0x1p-53);
  return x;
}
std::uint64_t hash(const std::vector<double>& y) {
  std::uint64_t h = 0xcbf29ce484222325ull;
  for (double v : y) h = (h ^ bits_of(v)) * 0x100000001b3ull;
  return h;
}
}  // namespace

__global__ void klog(const double* x, double* l, double* l10, long long n) {
  const long long i = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (i < n) {
    l[i] = cppwrf::mvec::log(x[i]);
    l10[i] = cppwrf::mvec::log10(x[i]);
  }
}
__global__ void kpow(const float* x, const float* y, float* r, long long n) {
  const long long i = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (i < n) r[i] = cppwrf::mvec4::powf(x[i], y[i]);
}

int main() {
#if defined(CPPWRF_LIBMVEC_AMD)
  const std::uint64_t kHashLog = 0x630f04970e0c393full, kHashLog10 = 0x9750005cbbaf3fdfull;  // AMD Zen 5 libmvec
#else
  const std::uint64_t kHashLog = 0x0df23b47a0a5826bull, kHashLog10 = 0x6031508ce600671full;  // Intel libmvec
#endif
  long fails = 0;
  const std::vector<double> x = inputs();
  const long long n = (long long)x.size();
  std::vector<double> dl(x.size()), dl10(x.size());
  double *gx, *gl, *gl10;
  cudaMalloc(&gx, n * 8);
  cudaMalloc(&gl, n * 8);
  cudaMalloc(&gl10, n * 8);
  cudaMemcpy(gx, x.data(), n * 8, cudaMemcpyHostToDevice);
  klog<<<unsigned((n + 255) / 256), 256>>>(gx, gl, gl10, n);
  cudaMemcpy(dl.data(), gl, n * 8, cudaMemcpyDeviceToHost);
  cudaMemcpy(dl10.data(), gl10, n * 8, cudaMemcpyDeviceToHost);
  if (cudaGetLastError() != cudaSuccess) {
    std::printf("CUDA error\n");
    return 1;
  }
  long dlog = 0, dlog10 = 0;
  for (long long i = 0; i < n; ++i) {
    dlog += bits_of(dl[i]) != bits_of(cppwrf::mvec::log(x[i]));
    dlog10 += bits_of(dl10[i]) != bits_of(cppwrf::mvec::log10(x[i]));
  }
  const bool hok = hash(dl) == kHashLog && hash(dl10) == kHashLog10;
  std::printf("%s tables, %lld inputs: device log / log10 differ from the host for %ld / %ld; device hashes %016llx / "
              "%016llx (%s libmvec %016llx / %016llx): %s\n",
              cppwrf::mvec::kVendor, n, dlog, dlog10, (unsigned long long)hash(dl), (unsigned long long)hash(dl10),
              cppwrf::mvec::kVendor, (unsigned long long)kHashLog, (unsigned long long)kHashLog10,
              hok ? "equal" : "DIFFERENT");
  fails += dlog + dlog10 + (hok ? 0 : 1);
  // powf: x over every 1021st positive float bit pattern and random values, y from a set of exponents and random
  std::vector<float> px, py;
  std::uint64_t s = 7;
  auto sm = [&s] {
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
  };
  const float ys[] = {0.0f, 1.0f, -1.0f, 0.5f, -0.5f, 2.0f / 7.0f, 0.4f, 3.5f};
  for (std::uint32_t b = 0; b < 0x7f800000u; b += 1021)
    for (float y : ys) {
      float xv;
      std::memcpy(&xv, &b, 4);
      px.push_back(xv);
      py.push_back(y);
    }
  for (int i = 0; i < (1 << 22); ++i) {
    px.push_back(float(1e-3 + double(sm() >> 11) * 0x1p-53 * 1e6));
    py.push_back(float((double(sm() >> 11) * 0x1p-53 - 0.5) * 8.0));
  }
  // pairs whose powf differs between Intel's and AMD's rcpps (tests/unit/test_libmvec_f4.cpp): the device must
  // follow the host's table there too
  const float vp[8][2] = {{0x1.c83b2ep-116f, -1.f}, {0x1.2d884ep+67f, -1.f}, {0x1.c1470ap-32f, -1.f},
                          {0x1.c79feap-21f, 2.f},   {0x1.c9d93p-23f, 2.f},   {0x1.3fe9fcp-62f, 1.5f},
                          {0x1.03bd44p+61f, 1.5f},  {0x1.b2662p+95f, 0.5f}};
  for (const auto& v : vp) {
    px.push_back(v[0]);
    py.push_back(v[1]);
  }
  const long long m = (long long)px.size();
  std::vector<float> dr(px.size());
  float *fx, *fy, *fr;
  cudaMalloc(&fx, m * 4);
  cudaMalloc(&fy, m * 4);
  cudaMalloc(&fr, m * 4);
  cudaMemcpy(fx, px.data(), m * 4, cudaMemcpyHostToDevice);
  cudaMemcpy(fy, py.data(), m * 4, cudaMemcpyHostToDevice);
  kpow<<<unsigned((m + 255) / 256), 256>>>(fx, fy, fr, m);
  cudaMemcpy(dr.data(), fr, m * 4, cudaMemcpyDeviceToHost);
  if (cudaGetLastError() != cudaSuccess) {  // (an allocation or the kernel failed: not a difference)
    std::printf("CUDA error (powf)\n");
    return 1;
  }
  for (void* q : {(void*)gx, (void*)gl, (void*)gl10, (void*)fx, (void*)fy, (void*)fr}) cudaFree(q);
  long dpow = 0;
  for (long long i = 0; i < m; ++i) {
    const float h = cppwrf::mvec4::powf(px[i], py[i]);
    dpow += fbits(h) != fbits(dr[i]) && !(h != h && dr[i] != dr[i]);
  }
  std::printf("powf: %lld pairs, device differs from the host for %ld\n", m, dpow);
  fails += dpow;
  std::printf("%s\n", fails ? "libmvec_proof_cuda FAILED" : "libmvec_proof_cuda passed");
  return fails ? 1 : 0;
}
