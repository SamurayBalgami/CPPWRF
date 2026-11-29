// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// WRF's pressure-level and height-level diagnostics (phys/module_diag_pld.F pld, phys/module_diag_zld.F zld; WRF
// 4.8.0 without CORDEXDIAG) for the auxhist23 / auxhist22 streams: the fields interpolated to press_levels (Pa) or
// z_levels (m; below 1: |z| above the ground), missing below the ground (pld's extrap_below_grnd = 2: extrapolated)
// and above the model top. Operation for operation as WRF computes them in REAL, on the host.
#include <map>
#include <string>
#include <vector>

#include "core/field.hpp"

namespace cppwrf::cases {

struct PlzOptions {
  int p_lev_diags = 0;
  std::vector<double> press_levels;  // num_press_levels entries (Pa)
  int use_tot_or_hyd_p = 2;          // 1: p + pb, 2: p_hyd
  int extrap_below_grnd = 1;         // 1: missing, 2: extrapolated (pld)
  double p_lev_missing = -999.;
  int z_lev_diags = 0;
  std::vector<double> z_levels;  // num_z_levels entries (m)
  double z_lev_missing = -999.;
};

// the inputs, NetCDF order (k, j, i), i fastest: u (nz, ny, nx + 1), v (nz, ny + 1, nx), t (th_phy_m_t0, or the
// initial t_2 at start_em), qv, pp (p), pb, p (p_hyd) (nz, ny, nx), zp (ph), zb (phb), pw (p_hyd_w) (nz + 1, ny, nx),
// ht (ny, nx)
struct PlzInput {
  int nx = 0, ny = 0, nz = 0;
  std::vector<double> u, v, t, qv, zp, zb, pp, pb, p, pw, ht;
};

// pld: P_PL and U_PL, V_PL, T_PL, RH_PL, GHT_PL, S_PL, TD_PL, Q_PL (num_press_levels, ny, nx)
void pld(const PlzInput& in, const PlzOptions& o, std::map<std::string, std::vector<double>>& out);
// zld: Z_ZL and U_ZL, V_ZL, T_ZL, RH_ZL, GHT_ZL, S_ZL, TD_ZL, Q_ZL, P_ZL (num_z_levels, ny, nx)
void zld(const PlzInput& in, const PlzOptions& o, std::map<std::string, std::vector<double>>& out);

}  // namespace cppwrf::cases
