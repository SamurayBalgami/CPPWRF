// What WRF's -r8 spectralnudgingfilterfft2dncar does to double data (nx = 120, ny = 45 levels, wave number 3)
#include <cmath>
#include <cstdio>
#include <vector>
extern "C" void spectralnudgingfilterfft2dncar_(int* nx, int* ny, int* nwave, double* fin);
extern "C" void wrf_error_fatal_(const char*, int) {}
extern "C" void wrf_message_(const char*, int) {}
int main() {
  int nx = 120, ny = 45, nw = 3;
  std::vector<double> f(nx * ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) f[i + j * nx] = (i == nx - 1) ? 0.0 : 1.5 * std::sin(0.05 * i + 0.1 * j) + 0.3 * std::cos(0.9 * i);
  std::vector<double> in = f;
  spectralnudgingfilterfft2dncar_(&nx, &ny, &nw, f.data());
  int nan = 0, same = 0;
  double maxabs = 0;
  for (size_t k = 0; k < f.size(); ++k) {
    if (std::isnan(f[k]) || std::isinf(f[k])) ++nan; else maxabs = std::fmax(maxabs, std::fabs(f[k]));
    if (f[k] == in[k]) ++same;
  }
  std::printf("r8 filter: %zu values, %d NaN/inf, %d unchanged, max |finite| %g\n", f.size(), nan, same, maxabs);
  for (int i = 0; i < 6; ++i) std::printf("  in %.6f out %.6g\n", in[i], f[i]);
  for (int k = nx * ny - 3; k < nx * ny; ++k) std::printf("  [%d] in %.6f out %.6g\n", k, in[k], f[k]);
}
