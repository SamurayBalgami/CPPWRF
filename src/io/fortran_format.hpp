// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Fortran formatted output (gfortran), for text files WRF writes with explicit formats (the tslist time series):
//   Fw.d  the value rounded correctly to d decimals (the same digits as printf's %.*f of the binary value, a minus
//         sign also for negative zero and values that round to zero), right-justified in w; when it does not fit, a
//         leading zero of |x| < 1 is dropped, then w asterisks
//   Iw    right-justified, w asterisks when it does not fit
//   Aw    the string's first w characters, or right-justified when shorter
#include <cmath>
#include <cstdio>
#include <string>

namespace cppwrf::io::fortran {

inline std::string F(double x, int w, int d) {
  if (std::isnan(x)) return std::string(std::size_t(w > 3 ? w - 3 : 0), ' ') + (w >= 3 ? "NaN" : std::string(std::size_t(w), '*'));
  if (std::isinf(x)) {
    const std::string s = x < 0 ? "-Infinity" : "Infinity";
    if (int(s.size()) <= w) return std::string(std::size_t(w) - s.size(), ' ') + s;
    const std::string t = x < 0 ? "-Inf" : "Inf";
    if (int(t.size()) <= w) return std::string(std::size_t(w) - t.size(), ' ') + t;
    return std::string(std::size_t(w), '*');
  }
  char buf[512];
  std::snprintf(buf, sizeof buf, "%.*f", d, x);
  std::string s = buf;
  if (int(s.size()) > w) {  // the optional leading zero of a magnitude below 1
    if (s.rfind("0.", 0) == 0) s.erase(0, 1);
    else if (s.rfind("-0.", 0) == 0) s.erase(1, 1);
  }
  if (int(s.size()) > w) return std::string(std::size_t(w), '*');
  return std::string(std::size_t(w) - s.size(), ' ') + s;
}

inline std::string I(long v, int w) {
  const std::string s = std::to_string(v);
  if (int(s.size()) > w) return std::string(std::size_t(w), '*');
  return std::string(std::size_t(w) - s.size(), ' ') + s;
}

// Iw.m (I2.2: zero padded to m digits)
inline std::string I(long v, int w, int m) {
  std::string s = std::to_string(v < 0 ? -v : v);
  if (int(s.size()) < m) s = std::string(std::size_t(m) - s.size(), '0') + s;
  if (v < 0) s = "-" + s;
  if (int(s.size()) > w) return std::string(std::size_t(w), '*');
  return std::string(std::size_t(w) - s.size(), ' ') + s;
}

inline std::string A(const std::string& s, int w) {
  if (int(s.size()) >= w) return s.substr(0, std::size_t(w));
  return std::string(std::size_t(w) - s.size(), ' ') + s;
}

}  // namespace cppwrf::io::fortran
