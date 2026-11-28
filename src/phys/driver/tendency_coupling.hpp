// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Coupling of the column-physics tendencies to the dynamics (statement ports, WRF v4.8.0):
//   calculate_phy_tend      dyn_em/module_em.F
//   update_phy_ten          phys/module_physics_addtendc.F (phy_ra_ten, phy_bl_ten; add_a2a,
//                           add_a2c_u, add_a2c_v with the specified-boundary ranges)
//   conv_t_tendf_to_moist   dyn_em/module_big_step_utilities_em.F (use_theta_m = 1)
//   phy_prep_part2          dyn_em/module_big_step_utilities_em.F (decoupling with muts)
//   phy_fg_ten              phys/module_physics_addtendc.F (PSUFDDAGD: add_a2a, add_c2c_u, add_c2c_v)
// Only the radiation and PBL tendencies of the P1 suite are held here (cumulus and shallow
// cumulus coupling are added with those schemes).
#include "core/backend.hpp"
#include "core/field.hpp"
#include "core/grid.hpp"
#include "dyn/state.hpp"

namespace cppwrf::phys::driver {

struct PhysicsTendencies {
  explicit PhysicsTendencies(const Grid& g);
  Field3 rthraten;                                                 // radiation [K/s]
  Field3 rublten, rvblten, rthblten, rqvblten, rqcblten, rqiblten;  // PBL, mass points
  Field3 rucuten, rvcuten, rthcuten, rqvcuten, rqccuten, rqrcuten, rqicuten, rqscuten;  // cumulus, mass points
  // advective forcing of New Tiedtke (WRF RTHFTEN, RQVFTEN): set_tend in rk_tendency / rk_scalar_tend
  // (advection * msfty, last RK stage), decoupled in phy_prep_part2
  Field3 rthften, rqvften;
  // grid nudging (grid_fdda = 1 / 2; allocated by the suite then): RUNDGDTEN at u points, RVNDGDTEN at v points,
  // RTHNDGDTEN and RQVNDGDTEN at mass points; RPHNDGDTEN at w points with grid_fdda = 2 only (it stays 0 with
  // grid_fdda = 1, as RMUNDGDTEN does with both)
  Field3 rundgdten, rvndgdten, rthndgdten, rqvndgdten, rphndgdten;
};

struct CouplingFlags {
  bool radiation = false;  // ra_lw_physics > 0 .or. ra_sw_physics > 0
  bool pbl = false;        // bl_pbl_physics > 0 (YSU: phy_bl_ten adds th, u, v, qv, qc, qi)
  int cu_physics = 0;      // cu_physics (1 = KFETASCHEME: phy_cu_ten adds th, qv, qc, qr, qi, qs;
                           // 3 = GFLSCHEME: th, qv, qc, qi; 16 = NTIEDTKESCHEME: u, v, th, qv, qc, qi)
  bool theta_m = false;    // use_theta_m = 1 (phy_prep_part2: dry-theta RTHFTEN)
  int grid_fdda = 0;       // 1 / 2: the grid nudging tendencies (calculate_phy_tend, phy_fg_ten, phy_prep_part2)
  bool pbl_qi = true;      // phy_bl_ten adds RQIBLTEN (every ported PBL scheme but BOULACSCHEME, which has no qi
                           // tendency; calculate_phy_tend still couples it)
};

void calculate_phy_tend(PhysicsTendencies& pt, const dyn::State& s, const dyn::BaseState& b, const Grid& g,
                        const CouplingFlags& f);
void update_phy_ten(dyn::Tendencies& t, PhysicsTendencies& pt, const dyn::State& s, const Grid& g,
                    const CouplingFlags& f);
// t_1 = WRF grid%t_1 at first_rk_step_part2: small_step_prep refreshes it only after part2, so in
// step n it holds theta_m at the start of step n-1 (the initial state in step 1).
void conv_t_tendf_to_moist(dyn::Tendencies& t, const Field3& t_1, const dyn::State& s, const Grid& g);
void phy_prep_part2(PhysicsTendencies& pt, const dyn::State& s, const dyn::BaseState& b, const Grid& g,
                    const CouplingFlags& f);

}  // namespace cppwrf::phys::driver
