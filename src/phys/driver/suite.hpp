// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// P1 physics suite: the column physics of WRF v4.8.0 first_rk_step_part1/part2 and
// phy_prep_part2 for
//   sf_sfclay_physics = 1 (sfclayrev), sf_surface_physics = 2 (Noah, 4 soil layers),
//   bl_pbl_physics = 1 (YSU), mp/cu/ra = 0, isfflx = 1, fractional_seaice = 0, use_theta_m = 1,
//   real data (specified boundaries), sf_urban_physics = 0 or 1 (single-layer UCM with Noah), sf_lake_physics = 0 or 1,
//   no SST update.
// Statement-by-statement port of the WRF driver path (call map: docs/PHYSICS_SUITE.md); the
// column schemes are the verified ports in src/phys/{sf_sfclayrev,lsm_noah,bl_ysu}.
//
// Device resident: every field below is allocated once in the constructor (WRF grid% names,
// C++ k = WRF k - 1), the Noah and sfclayrev tables are read/built and uploaded once. Fields
// WRF keeps as locals of solve_em / surface_driver (th_phy, pi_phy, p_phy, dz8w, p8w, t8w,
// psim, psih, gz1oz0, chklowq, QGH, CHS, CHS2, CQS2, CPM, u_phytmp) are scratch members.
// The initial surface state (what wrfinput + phy_init provide) is filled by the caller.
#include <functional>
#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/wrf_time.hpp"
#include "dyn/column_physics.hpp"
#include "dyn/state.hpp"
#include "phys/bl_mynn/mynnedmf_common.hpp"
#include "phys/cu_bmj/bmj.hpp"
#include "phys/cu_kf/kf.hpp"
#include "phys/cu_kf/kf_tables.hpp"
#include "phys/sf_urban/urban.hpp"
#include "phys/driver/obs_nudging.hpp"
#include "phys/driver/phy_prep.hpp"
#include "phys/driver/radiation.hpp"
#include "phys/driver/tendency_coupling.hpp"
#include "phys/lsm_noah/noah_tables.hpp"
#include "phys/lsm_noahmp/noahmp.hpp"
#include "phys/lsm_noahmp/noahmp_tables.hpp"
#include "phys/sf_myjsfc/myjsfc.hpp"
#include "phys/sf_qnsesfc/qnsesfc.hpp"
#include "phys/sf_mynn/mynnsfc_common.hpp"
#include "phys/sf_sfclayrev/sfclayrev.hpp"

namespace cppwrf::phys::ruc {
struct RucTables;
}
namespace cppwrf::phys::pxlsm {
struct PxTables;
}

namespace cppwrf::phys::driver {

// whether an allocation is an IntField2's (the moving nests' field registry holds every field by its allocation)
bool is_int_field2(const void* base);

// Integer 2D field (ivgtyp, isltyp, kpbl), mass points, same layout as Field2.
class IntField2 {
 public:
  IntField2() = default;
  IntField2(const Grid& g, std::string name);
  ~IntField2();
  IntField2(IntField2&& o) noexcept;
  IntField2& operator=(IntField2&& o) noexcept;
  IntField2(const IntField2&) = delete;
  IntField2& operator=(const IntField2&) = delete;
  const std::string& name() const { return name_; }
  const Layout& layout() const { return L_; }
  int* data() const { return buf_ + L_.offset; }
  const void* base() const { return buf_; }
  View2<int> view() const { return {data(), int(L_.sj)}; }
  View2<const int> cview() const { return {data(), int(L_.sj)}; }
  void upload(const std::vector<int>& h);   // whole buffer (layout total)
  void download(std::vector<int>& h) const;

 private:
  std::string name_;
  Layout L_;
  int* buf_ = nullptr;
};

// &fdda options of the analysis nudging (grid_fdda = 1: phys/module_fddagd_driver.F, module_fdda_psufddagd.F;
// grid_fdda = 2: phys/module_fdda_spnudging.F; WRF Registry defaults). The analyses come from wrffdda_d0N
// (auxinput10, real.exe with grid_fdda > 0).
struct FddaOptions {
  int grid_fdda = 0;                // 0, 1 (PSUFDDAGD) or 2 (SPNUDGING, spectral nudging: FP32 builds only)
  int interval_m = 0;               // auxinput10_interval_m (gfdda_interval_m): minutes between the analyses
  int end_h = 0;                    // auxinput10_end_h (gfdda_end_h): end of the nudging, hours from the start
  int if_no_pbl_nudging_uv = 0, if_no_pbl_nudging_t = 0, if_no_pbl_nudging_q = 0;
  int if_zfac_uv = 0, k_zfac_uv = 0, if_zfac_t = 0, k_zfac_t = 0, if_zfac_q = 0, k_zfac_q = 0;
  double guv = 0, gt = 0, gq = 0;   // nudging coefficients [s-1]
  int if_ramping = 0;               // 1: ramp the nudging down over dtramp_min minutes around end_h
  double dtramp_min = 0;
  double fgdt = 0;                  // minutes between the nudging calls (0: every step; STEPFG)
  int fgdtzero = 0;                 // 1: the tendencies are 0 between the calls
  // spectral nudging (grid_fdda = 2) only: the geopotential coefficient, the wave numbers kept in x and y, the PBL /
  // lowest-layer weights of the geopotential, the ramp widths of the weights (dk_zfac_*, levels) and the tropopause
  // level above which temperature and moisture are not nudged (ktrop, 0: off)
  double gph = 0;
  int xwavenum = 0, ywavenum = 0;
  int if_no_pbl_nudging_ph = 0, if_zfac_ph = 0, k_zfac_ph = 0;
  int dk_zfac_uv = 1, dk_zfac_t = 1, dk_zfac_ph = 1, dk_zfac_q = 1;
  int ktrop = 0;
  // WRF's serial build (-DDM_PARALLEL -DSTUBMPI) filters q through its transposes (XPOSE_SPECTRAL_NUDGING_*.inc,
  // #ifdef DM_PARALLEL), which are empty stubs there (trans_z2x / trans_x2y: return): the q differences reach the
  // tendency unfiltered. Its dm build filters them as u, v, t and ph (one rank). true: the serial build's result.
  bool spn_q_unfiltered = false;
};

// Namelist options of the P1/P2 suite (WRF Registry defaults unless noted).
struct SuiteOptions {
  int sf_sfclay_physics = 1;     // 1 = SFCLAYREVSCHEME, 2 = MYJSFCSCHEME, 4 = QNSESFCSCHEME, 5 = MYNNSFCSCHEME,
                                 // 7 = PXSFCSCHEME
  int sf_surface_physics = 2;    // 1 = SLABSCHEME, 2 = LSMSCHEME (Noah), 3 = RUCLSMSCHEME,
                                 // 4 = NOAHMPSCHEME (Noah-MP v5.1.2), 7 = PXLSMSCHEME (Pleim-Xiu)
  // Pleim-Xiu LSM (sf_surface_physics = 7): pxlsm_smois_init (1: SMOIS from MAVAIL on the first step),
  // pxlsm_modis_veg (1: LAI and VEGFRA of the input), pxlsm_soil_nudge (1: soil nudging, not ported); the input's
  // land-use and soil category counts (num_land_cat, num_soil_cat: LANDUSEF, SOILCBOT)
  int pxlsm_smois_init = 1, pxlsm_modis_veg = 0, pxlsm_soil_nudge = 0;
  int num_land_cat = 21, num_soil_cat = 16;
  int bl_pbl_physics = 1;        // 1 = YSUSCHEME, 2 = MYJPBLSCHEME, 4 = QNSEPBLSCHEME, 5 = MYNNPBLSCHEME,
                                 // 7 = ACMPBLSCHEME, 8 = BOULACSCHEME
  int mfshconv = 1;              // QNSE's EDKF mass flux (WRF's default 1: module_bl_mfshconvpbl.F; or 0)
  int icloud_bl = 1;             // MYNN subgrid clouds in the radiation (CLDFRA_BL, QC_BL, QI_BL)
  mynnedmf::Options mynn;        // bl_mynn_* options of the MYNN-EDMF PBL
  int bl_mynn_mixscalars = 0;    // MYNN mixing of WRF's generic scalar (not connected in WRF: no effect)
  int bl_mynn_output = 0;        // 1: EDMF_A, EDMF_W, EDMF_THL, EDMF_QT, EDMF_ENT, EDMF_QC (and zero SUB_/DET_*3D)
  int tke_budget = 0;            // 1: the MYNN TKE budget (QSHEAR, QBUOY, QDISS, QWT, DQKE)
  int grav_settling = 0;         // 1, 2: fog water deposition (module_sf_fogdes.F / module_bl_fogdes.F)
  int cu_physics = 0;            // 0 = none, 1 = KFETASCHEME, 2 = BMJSCHEME, 3 = GFLSCHEME, 5 = G3SCHEME,
                                 // 6 = TIEDTKESCHEME, 16 = NTIEDTKESCHEME
  bool bmj_rad_feedback = false;  // BMJ: its convective clouds in the radiation (rad.bmj_feedback)
  int gwd_opt = 0;                // 1 = KIM orographic gravity wave drag (bl_gwdo)
  double gwd_dx_factor = 2.0;     // effective grid factor of the gwd stress (WRF gwd_dx_factor)
  bool gwd_if_nonhyd = true;      // nonhydrostatic effect (WRF gwd_if_nonhyd)
  int ishallow = 0;              // Grell-Freitas-Li shallow convection (WRF ishallow)
  int gf_ichoice = 0;            // Grell-Freitas-Li and Grell-3D closure (WRF clos_choice)
  int cugd_avedx = 1;            // Grell-3D subsidence spreading (WRF cugd_avedx: 1 or 3)
  int num_soil_layers = 4;
  double bldt = 0;               // minutes; 0 = every step
  double cudt = 0;               // minutes; 0 = every step
  double convtrans_avglen_m = 30.0;  // minutes (module_convtrans_prep.F averaging window)
  int kfeta_trigger = 1;         // 1 = default KF trigger, 3 = RH perturbation
  bool warm_rain = false;        // mp_init: true for mp_physics == 1 (Kessler)
  RadiationOptions rad;          // rad.ra_lw_physics/ra_sw_physics = 0: no radiation
  noahmp::NoahmpOptions noahmp;  // Noah-MP options (sf_surface_physics == 4)
  int isfflx = 1;
  int ifsnow = 1;  // slab: snow cover limits TSK and the top soil layer to 273.16 K
  int fractional_seaice = 0;
  bool tice2tsk_if2cold = false;  // fractional_seaice: ice temperature = min(TSK, 273.15)
  int sst_update = 0;             // 1: SST, SEAICE, VEGFRA, ALBBCK, LAI from wrflowinp (read_lowinp)
  // 1: skin SST over water (module_sf_sstskin.F, Zeng and Beljaars 2005: warm layer and cool skin), TSK = SSTSK
  int sst_skin = 0;
  // 1: TMN from the daily mean TSK of the last lagday days and the annual mean (module_sf_tmnupdate.F)
  int tmn_update = 0;
  int lagday = 150;               // days of TLAG (Registry default; check_a_mundo stops tmn_update = 1 with 1)
  int use_theta_m = 1;
  int ysu_topdown_pblmix = 1;
  int isftcflx = 0, iz0tlnd = 0, shalwater_z0 = 0, scm_force_flux = 0;
  int sf_mynn_sfcflux_land = 0, sf_mynn_sfcflux_water = 1;  // MYNN surface layer z0 / zt forms
  bool kim_tofd = false;         // sfclayrev turbulent orographic form drag (WRF 4.8)
  double tofd_factor = 0.003;
  bool rdlai2d = false, usemonalb = false;
  // single-layer urban canopy model (module_sf_urban.F, called by Noah's lsm): sf_urban_physics = 1 with
  // sf_surface_physics = 2; use_wudapt_lcz 0: URBPARM.TBL (3 categories), 1: URBPARM_LCZ.TBL (11 LCZ categories)
  int sf_urban_physics = 0, use_wudapt_lcz = 0;
  int opt_thcnd = 1;  // Noah soil thermal conductivity (1 or 2)
  // the lake model (module_sf_lake.F, sf_lake_physics = 1): lakeini's options (Registry defaults) and the input's
  // LAKEFLAG / LAKE_DEPTH_FLAG (wrfinput scalars)
  int sf_lake_physics = 0, use_lakedepth = 1;
  double lakedepth_default = 50., lake_min_elev = 5.;
  int seaice_albedo_opt = 0;
  double seaice_albedo_default = 0.65;
  int seaice_thickness_opt = 0;
  double seaice_thickness_default = 3.0;
  int seaice_snowdepth_opt = 0;
  double seaice_snowdepth_max = 1.e10, seaice_snowdepth_min = 0.001;
  // land-use / soil classification (global attributes of the input)
  std::string mminlu = "MODIFIED_IGBP_MODIS_NOAH";
  std::string mminsl = "STAS";
  int iswater = 17, isice = 15, isurban = 13;
  std::string table_dir = ".";   // VEGPARM.TBL, SOILPARM.TBL, GENPARM.TBL, NoahmpTable.TBL
  // diagnostic_output_calc (module_diag_misc.F): the buckets of RAINC / RAINNC (bucket_mm) and of the radiation
  // accumulations (bucket_J; Registry -1: off) and the precipitation over prec_acc_dt minutes (0: off);
  // prec_acc_opt (check_a_mundo): some domain's prec_acc_dt > 0, every domain has the PREC_ACC fields
  double bucket_mm = -1, bucket_j = -1, prec_acc_dt = 0;
  bool prec_acc_opt = false;
  // clwrf_output_calc (module_diag_cl.F): output_diagnostics = 1, statistics over this domain's auxhist3_interval
  // (minutes, WRF's clwrfH)
  int output_diagnostics = 0;
  int auxhist3_interval = 0;
  // nwp_diagnostics = 1 (module_diag_nwp.F, cal_helicity): this domain's history_interval (namelist minutes,
  // grid%history_interval), its microphysics and hail_opt, the adaptive step's max_time_step (seconds)
  int nwp_diagnostics = 0;
  int nwp_history_interval = 0;
  int nwp_mp_physics = 0, nwp_hail_opt = 0;
  double nwp_max_time_step = 0;
  FddaOptions fdda;  // grid nudging (fddagd_driver)
  ObsNudgeOptions obs;  // observation nudging (obs_nudge_opt = 1: fddaobs_driver)
  // terrain options (src/phys/driver/topo.hpp): topo_wind 1 / 2 (start_em's CTOPO / CTOPO2, read by YSU), slope_rad 1
  // (surface_driver: SWDOWN and GSW of the surface schemes over sloping terrain), topo_shading 1
  // (pre_radiation_driver: the shadow mask, searched over shadlen metres)
  int topo_wind = 0, slope_rad = 0, topo_shading = 0;
  double shadlen = 25000.;
};

// The MYJ / QNSE family (MYJSFC or QNSESFC, MYJPBL or QNSEPBL): THZ0, QZ0, UZ0, VZ0, AKHS, AKMS, CT, the shelter
// diagnostics, U10E / V10E, TKE_PBL, EL_PBL and LOWLYR are state (wrfrst)
inline bool myj_family(const SuiteOptions& o) {
  return o.sf_sfclay_physics == 2 || o.sf_sfclay_physics == 4 || o.bl_pbl_physics == 2 || o.bl_pbl_physics == 4;
}

class PhysicsSuite : public dyn::ColumnPhysics {
 public:
  PhysicsSuite(const Grid& g, const SuiteOptions& o);
  ~PhysicsSuite() override;

  void part1(dyn::State& s, const dyn::BaseState& b, dyn::Tendencies& t) override;
  void part2(const dyn::State& s, const dyn::BaseState& b, dyn::Tendencies& t) override;
  void after_rk(const dyn::State& s, const dyn::BaseState& b) override;
  // diagnostics_driver: diagnostic_output_calc (buckets and prec_acc_dt accumulations), clwrf_output_calc
  void after_all_rk_steps() override;
  // nwp_diagnostics = 1: cal_helicity (first_rk_step_part2) and diagnostic_output_nwp (diagnostics_driver)
  void nwp_helicity(const dyn::State& s, const dyn::BaseState& b, const dyn::DiffusionDriver* dd) override;
  void nwp_diagnostics(const dyn::State& s, const dyn::BaseState& b, const dyn::PhysicsCoupling* mp) override;
  Field3* th_forcing() override {
    return o_.cu_physics == 16 || o_.cu_physics == 3 || o_.cu_physics == 5 ? &pt.rthften : nullptr;
  }
  // rk_scalar_tend sets RQVFTEN for Kain-Fritsch and MSKF too (module_em.F), though they do not use it
  Field3* qv_forcing() override {
    return o_.cu_physics == 16 || o_.cu_physics == 3 || o_.cu_physics == 5 || o_.cu_physics == 1 || o_.cu_physics == 6 ||
                   o_.cu_physics == 11
               ? &pt.rqvften
               : nullptr;
  }

  long itimestep = 0;  // WRF grid%itimestep (incremented in part1, as solve_em does per step)
  wrf_time::Interval dt_clock_;  // set_clock_step (the constructor: g.dt in whole seconds or a fraction)
  // WRF solve_em's restart_flag: the restart alarm rings at the end of this step (Is_alarm_tstep); the MYNN
  // surface layer skips its z/L iteration at itimestep 1 when it is set (module_sf_mynnsfc_land.F90 etc.)
  bool restart_flag = false;
  int stepbl = 1;      // WRF grid%stepbl (set_physics_rconfigs: nint(bldt*60/dt), >= 1)
  int stepfg = 1;      // WRF grid%stepfg (fg_init: max(nint(fgdt*60/dt), 1))
  int stepcu = 1;      // WRF grid%stepcu (cu_init: max(nint(cudt*60/dt), 1))
  // use_adaptive_time_step: solve_em's adapt_step_flag (the drivers run by their activation times, not by the
  // step counts), the time of the step start since the simulation start (WRF's clock: XTIME, julian, curr_secs)
  // and the activation times RADTACTTIME, BLDTACTTIME, CUDTACTTIME (restart fields, WRF's REAL)
  bool adapt_step_flag = false;
  wrf_time::Interval elapsed;
  // solve_em's curr_secs2 (the step start since this run's start): itimestep - run_start_step - 1 steps, or the
  // clock's time since the run's start (adaptive time step)
  long run_start_step = 0;
  wrf_time::Interval run_now;
  // a fixed time step: the clock's step (Model::dt_clock), from which the clock values below come exactly
  void set_clock_step(const wrf_time::Interval& dt) { dt_clock_ = dt; }
  // WRF's clock at the start of this step: the time since the simulation start (domain_get_time_since_sim_start,
  // from which grid%xtime and grid%julian come) and since this run's start (solve_em's curr_secs2); the adaptive time
  // step's elapsed / run_now, else itimestep - 1 (- run_start_step) clock steps
  wrf_time::Interval clock_since_start() const {
    return adapt_step_flag ? elapsed : dt_clock_ * int(itimestep - 1);
  }
  wrf_time::Interval clock_since_run_start() const {
    return adapt_step_flag ? run_now : dt_clock_ * int(itimestep - run_start_step - 1);
  }
  // grid%xtime (minutesSinceSimulationStart) of the step start; the FP32 build keeps the fixed time step's in double
  double clock_xtime() const {
    const wrf_time::Interval t = clock_since_start();
    return adapt_step_flag ? double(wrf_time::minutes<real>(t)) : wrf_time::minutes<double>(t);
  }
  real radtacttime = 0, bldtacttime = 0, cudtacttime = 0;
  // the large step of the coming step (adaptive time step)
  void set_dt(double dt);
  // true (model): keep WRF's grid%t_1 for conv_t_tendf_to_moist, i.e. theta_m at the start of the
  // previous step (the dycore's s.t_1 is the current step start); false: s.t_1 already holds it
  // (the differential test passes WRF's t_1).
  bool wrf_t1_lag = true;

  // ---- persistent 2D surface and cumulus state (WRF grid% names) ----
  Field2 tsk, xland, xice, lakemask, water_depth, mavail, tmn, vegfra, shdmin, shdmax, snoalb, albbck, albedo,
      emiss, embck, znt, z0, ust, ustm, mol, rmol, pblh, hfx, qfx, lh, grdflx, qsfc, flhc, flqc, wspd, br, fm, fh,
      zol, regime, u10, v10, t2, th2, q2, psfc, ch, snow, snowh, snowc, canwat, lai, snotime, qz0, rainbl, raincv,
      raincv_a, raincv_b, rainncv, rainshv, rainc, rainsh, pratec, pratesh, nca, htop, hbot, cutop, cubot, cuppt, sr,
      glw, swdown, gsw,
      smstav, smstot, sfcrunoff, udrunoff, acsnom, acsnow, snopcx, potevp, noahres, sfcevp, sfcexc, achfx, aclhf,
      acgrdflx, dx2d, var2d, uoce, voce, ctopo, ctopo2, ck, cka, cd, cda, wstar, delta, hol,
      thz0, uz0, vz0, akhs, akms, ct, tshltr, th10, qshltr, q10, pshltr, u10e, v10e, mixht;
  IntField2 ivgtyp, isltyp, kpbl, lowlyr;
  IntField2 td_icum, td_row_icum;  // Tiedtke: the column's and the row's icum after the first ascent
  Field3 tslb, smois, sh2o, smcrel;  // (i, j, soil layer)
  // ---- Noah-MP persistent state and diagnostics (allocated when sf_surface_physics == 4) ----
  Field2 xlat_sfc, xlong_sfc, tvxy, tgxy, canicexy, canliqxy, eahxy, tahxy, cmxy, chxy, fwetxy, sneqvoxy, alboldxy,
      qsnowxy, qrainxy, wslakexy, zwtxy, waxy, wtxy, lfmassxy, rtmassxy, stmassxy, woodxy, stblcpxy, fastcpxy,
      xsaixy, taussxy, smcwtdxy, deeprechxy, rechxy, grainxy, gddxy, qtdrain, t2mvxy, t2mbxy, q2mvxy, q2mbxy,
      tradxy, neexy, gppxy, nppxy, fvegxy, runsfxy, runsbxy, ecanxy, edirxy, etranxy, fsaxy, firaxy, aparxy, psnxy,
      savxy, sagxy, rssunxy, rsshaxy, bgapxy, wgapxy, tgvxy, tgbxy, chvxy, chbxy, shgxy, shcxy, shbxy, evgxy, evbxy,
      ghvxy, ghbxy, irgxy, ircxy, irbxy, trxy, evcxy, chleafxy, chucxy, chv2xy, chb2xy, chstarxy, acc_ssoilxy,
      acc_qinsurxy, acc_qsevaxy, eflxbxy, acc_dwaterxy, acc_prcpxy, acc_ecanxy, acc_etranxy, acc_edirxy, acc_glaflwxy,
      fsatxy, wsurfxy;  // FSAT / WSURF: the wetland model's state (opt_wetland > 0)
  IntField2 isnowxy, cropcat, pgsxy;
  IntField2 noahmp_ranland;  // not in WRF's restart stream (NoahmpIO is initialised again); in CPPWRF's own file
  Field2 thc, capg;           // slab (sf_surface_physics == 1): thermal inertia (landuse_init), heat capacity
  // Pleim-Xiu LSM (sf_surface_physics == 7, package pxlsmscheme): LANDUSEF (i, j, land-use category), SOILCBOT (i, j,
  // soil category), IMPERV, CANFRA (inputs), VEGF_PX, LAI_PX, WWLT_PX, ... (Registry rh), T2OBS, Q2OBS (the soil
  // nudging's, Registry r: 0 here); CAPG is the slab's field
  Field3 landusef, soilcbot;
  Field2 imperv, canfra, vegf_px, lai_px, wwlt_px, wfc_px, wsat_px, clay_px, csand_px, fmsand_px, t2obs, q2obs;
  // RUC LSM (sf_surface_physics == 3): package ruclsmscheme and LSMRUC's other grid arrays
  Field2 soilt1, tsnav, qvg, qsg, qcg, dew, rhosnf, snowfallac, precipfr, acrunoff;
  Field3 smfr3d, keepfr3dflag;
  Field3 tsnoxy, snicexy, snliqxy, zsnsoxy, albsoildirxy, albsoildifxy, smoiseq, acc_etranixy;
  std::vector<double> dzs;            // soil layer thicknesses (m)
  std::vector<double> zs;             // soil layer centre depths (m; the slab's diffusion)
  Field3 exch_h, exch_m;              // M (WRF kme-sized; levels 0..nz-1 used)
  Field3 tke_pbl, el_pbl;             // MYJ PBL 3D TKE and master length scale (el_pbl: MYNN too; BouLac: TKE, dlk)
  Field3 wu_tur, wv_tur, wt_tur, wq_tur;  // BouLac (bl_pbl_physics = 8) turbulent fluxes (Registry r)
  Field3 rc_mf;  // QNSE's EDKF mass flux (mfshconv = 1): its cloud water (Registry r), the only EDKF state
  // MYNN-EDMF state (bl_pbl_physics = 5): 2*TKE, variances, stability functions, subgrid clouds
  Field3 qke, tsq, qsq, cov, sh3d, sm3d, qc_bl, qi_bl, cldfra_bl;
  Field3 edmf_a, edmf_w, edmf_thl, edmf_qt, edmf_ent, edmf_qc;  // bl_mynn_output = 1
  Field3 qshear, qbuoy, qdiss, qwt, dqke;                        // tke_budget = 1
  Field2 vdfg, dfgdp;                                           // grav_settling > 0 (no I/O in WRF)
  Field2 cqs, maxwidth, maxmf, ztop_plume, excess_h, excess_q;
  // gwd_opt = 1: subgrid orography statistics (wrfinput CON, OA1-4, OL1-4, ELVMAX) and the drag diagnostics
  Field2 oc12d, oa1, oa2, oa3, oa4, ol1, ol2, ol3, ol4, elvmax, dusfcg, dvsfcg;
  Field3 dtaux3d, dtauy3d;
  // fractional_seaice = 1 or sst_update = 1: SST (the surface layer wrappers raise it to 271.4 under ice)
  // and TSK_SAVE; sst_update = 1: XICEM, the sea ice of the previous surface_driver call
  Field2 sst, tsk_save, xicem;
  // sst_skin = 1: SSTSK (skin SST, K) and DTW (warm layer temperature difference, C); tmn_update = 1: TYR (annual
  // mean TSK of the previous year), TYRA (sum of the daily means of the current year), TDLY (TSK * dt summed over
  // the current day), TLAG (i, j, n = 1..lagday: the daily means of the last lagday days) and the scalars NYEAR
  // (days in TYRA) and NDAY (seconds in TDLY); restart fields (Registry SSTSK rhd, DTW r, TYR ... TLAG rd, NYEAR
  // and NDAY r)
  Field2 sstsk, dtw, tyr, tyra, tdly;
  Field3 tlag;
  int nyear = 0;
  real nday = 0;
  // the open-water halves of the sea-ice points (module_surface_driver.F *_SEA and *_HOLD locals)
  struct SeaIceFields {
    explicit SeaIceFields(const Grid& g);
    Field2 tsk_local, tsk_sea, xland_sea, mavail_sea, znt_sea, z0base_sea, br_sea, chs_sea, chs2_sea, cqs2_sea,
        cpm_sea, flhc_sea, flqc_sea, gz1oz0_sea, hfx_sea, qfx_sea, lh_sea, mol_sea, psim_sea, psih_sea, fm_sea,
        fh_sea, qgh_sea, qsfc_sea, regime_sea, rmol_sea, ust_sea, ustm_sea, wspd_sea, zol_sea, u10_sea, v10_sea,
        th2_sea, t2_sea, q2_sea, ck_sea, cka_sea, cd_sea, cda_sea, qz0_sea, thz0_sea, uz0_sea, vz0_sea, pblh_sea,
        akhs_sea, akms_sea, ct_sea, tshltr_sea, th10_sea, qshltr_sea, q10_sea, pshltr_sea, u10e_sea, v10e_sea,
        regime_hold;
  };
  std::unique_ptr<SeaIceFields> sea_;
  // grid_fdda = 1 (allocated then): the analyses before and after the current time (WRF fdda3d / fdda2d members
  // U_NDG_OLD ... MU_NDG_NEW from wrffdda; mass-sized as WRF's 4-D array: u at i < nx, v at j < ny, ph at k < nz)
  // and HFX_FDDA (the pseudo radiative heat flux of the theta nudging); the tendencies are in pt
  Field3 u_ndg_old, v_ndg_old, t_ndg_old, q_ndg_old, ph_ndg_old, u_ndg_new, v_ndg_new, t_ndg_new, q_ndg_new,
      ph_ndg_new, hfx_fdda;
  Field2 mu_ndg_old, mu_ndg_new;
  // grid_fdda = 2 (spectral nudging; allocated then): WRF's dif_analysis as the transform's rows (i fastest, nx + 1
  // points with the zero WRF puts at ide, ny + 1 rows; the levels of the mass grid), the FFTPACK5 work arrays of
  // the x and y transforms (wsave of rfftmi, set once on the host) and a scratch row pair (r, work) per row
  struct SpNudging {
    int nxf = 0, nyf = 0, nk = 0;     // FFT lengths (e_we, e_sn) and levels
    Buffer dif, wsave_x, wsave_y, scratch;
  };
  std::unique_ptr<SpNudging> spn_;
  void spnudging_alloc(const Grid& g);
  void spectral_nudging(const dyn::State& s, const dyn::BaseState& b, real xtime, real curr_mins2);
  // sf_urban_physics = 1 (allocated then): the UCM state of urban_var_init and lsm (Registry grid% names: the
  // history and restart writers find them by name), the urban fraction FRC_URB2D and category UTYPE_URB2D, the
  // roof / wall / road layers (num_soil_layers) and the locals of surface_driver lsm fills for the urban points
  // (U10_URB2D ... AKMS_URB2D, the surface layer's values after SFCDIAGS)
  struct UrbanFields {
    UrbanFields(const Grid& g, const Grid& gs);
    Field2 tr_urb2d, tb_urb2d, tg_urb2d, tc_urb2d, qc_urb2d, uc_urb2d, xxxr_urb2d, xxxb_urb2d, xxxg_urb2d,
        xxxc_urb2d, sh_urb2d, lh_urb2d, g_urb2d, rn_urb2d, ts_urb2d, frc_urb2d, flxhumr_urb2d, flxhumb_urb2d,
        flxhumg_urb2d, cmr_sfcdif, chr_sfcdif, cmc_sfcdif, chc_sfcdif, tgr_urb2d, tvg_urb2d, tt_urb2d;
    Field3 trl_urb3d, tbl_urb3d, tgl_urb3d, tgrl_urb3d, tvgl_urb3d, smr_urb3d, smg_urb3d;
    IntField2 utype_urb2d;
    Field2 u10_urb, v10_urb, psim_urb, psih_urb, gz1oz0_urb, akms_urb;  // surface_driver locals (scratch)
    Field2 xlat_urb;  // grid%XLAT (XLAT_URB2D)
    IntField2 is_urb;  // lsm ran the UCM at the point this step
  };
  std::unique_ptr<UrbanFields> urb_;
  // sf_lake_physics = 1 (allocated then): the Registry package simple_lake (lake2d aside: no I/O, not read by Lake),
  // grid% names; levels 1..10 (lake_sll), -4..10 (lake_ssl: k = level + 4), -5..10 (lake_intl: k = level + 5); XLAT
  // (Lake's XLAT_URB2D)
  struct LakeFields {
    LakeFields(const Grid& g);
    Field2 lakedepth2d, savedtke12d, snowdp2d, h2osno2d, snl2d, t_grnd2d, xlat;
    Field3 t_lake3d, lake_icefrac3d, z_lake3d, dz_lake3d, watsat3d, csol3d, tkmg3d, tkdry3d, tksatu3d;  // 10
    Field3 t_soisno3d, h2osoi_ice3d, h2osoi_liq3d, h2osoi_vol3d, z3d, dz3d;                            // 15
    Field3 zi3d;                                                                                        // 16
  };
  std::unique_ptr<LakeFields> lake_;
  // bl_init's lakeini (module_sf_lake.F:4886-5397; not on restarts): call after the LSM's init with XLAT, TSK, SNOW,
  // XICE, XLAND, IVGTYP, ISLTYP and LAKEMASK of the input in place; ht, lake_depth: wrfinput HGT and LAKE_DEPTH
  // (i + nx*j); lakeflag, lake_depth_flag: wrfinput LAKEFLAG, LAKE_DEPTH_FLAG. Changes IVGTYP, XLAND, XICE at lake
  // points with sea ice and LAKEMASK (LAKEFLAG 0) as WRF does; xland_host (i + nx*j), when given, gets the patch's
  // XLAND after lakeini (start_em's topo_wind reads grid%xland after phy_init).
  void init_lake(const std::vector<double>& ht, const std::vector<double>& lake_depth, int lakeflag,
                 int lake_depth_flag, std::vector<double>* xland_host = nullptr);
  urban::UrbanTables urban_tables_;  // urban_param_init (URBPARM.TBL / URBPARM_LCZ.TBL)
  // phy_init's urban_var_init (module_sf_urban.F:3525-4044, not a restart): UTYPE, FRC_URB2D (frc_in: wrfinput's
  // FRC_URB2D, empty: 0), the state from TSK and TSLB; call after TSK, TSLB and IVGTYP hold the input's values.
  // hgt_urb (wrfinput's HGT_URB2D, may be empty): NUDAPT morphology at an urban point is refused (not ported).
  void init_urban(const std::vector<double>& frc_in, const std::vector<double>& hgt_urb);
  Field3 w0avg, cldfra_dp, cldfra_sh, qc_cu, qi_cu, gd_cloud, gd_cloud2, gd_cloud_a, gd_cloud2_a, gd_cldfr;  // cumulus 3D state and diagnostics
  Field2 cldefi, convcld;           // BMJ (cu_physics = 2): precipitation efficiency (restart), convective cloud
  Field3 ccldfra, qcconv, qiconv;   // BMJ: convective cloud fraction, cloud water and ice (restart)
  // Grell-3D (cu_physics = 5): G3DRV's tendencies before CONV_GRELL_SPREAD3D (restart) and its precipitation
  // closures APR_* (restart only; MASS_FLUX stays 0), the shallow mass flux
  Field3 cugd_tten, cugd_qvten, cugd_ttens, cugd_qvtens, cugd_qcten;
  Field2 apr_gr, apr_w, apr_mc, apr_st, apr_as, apr_capma, apr_capme, apr_capmi, mass_flux, xmb_shallow;
  // G3DRV's XF_ENS / PR_ENS (ensdim = 144 levels; Registry r, state without a package) and the shallow
  // convection's K22 / KBCON / KTOP levels (integer, Registry r): restart only, as G3DRV leaves them
  Field3 xf_ens, pr_ens;
  IntField2 k22_shallow, kbcon_shallow, ktop_shallow;
  // every persistent field above, the physics tendencies and the phy_prep diagnostics (by WRF name)
  std::vector<const Field2*> fields2() const;
  std::vector<const Field3*> fields3() const;
  PhysicsTendencies pt;               // R*BLTEN, R*CUTEN, RTHRATEN at mass points
  PhyPrepFields prep;                 // phy_prep diagnostics (incl. t_phy, rho, u_phy, ...)

  // ---- locals of solve_em / surface_driver (scratch) ----
  Field2 psim, psih, gz1oz0, chklowq, qgh, chs, chs2, cqs2, cpm;
  Field3 u_phytmp, v_phytmp;
  Field3 t1_lag_;  // WRF grid%t_1 as seen by first_rk_step_part2 (wrf_t1_lag)
  Field2 coszen;   // radiation: cosine of the solar zenith angle (middle of the radiation interval)
  // radiation diagnostics (radiation_driver): LW/SW heating rates, fluxes and their accumulations (every step)
  Field3 rthratenlw, rthratensw, rthratenlwc, rthratenswc, o3rad;
  Field2 lwcf, swcf, hrang;
  // surface_driver diagnostics: uratx, vratx, tratx (obs-nudging ratios), ra (Noah), rs (Noah canopy
  // resistance), shall (KF shallow flag)
  Field2 uratx, vratx, tratx, ra, rs, shall;
  // cumulus_driver's AKPBL (Registry r): KPBL of the last cumulus call
  Field2 akpbl;
  Field2 lwupt, lwuptc, lwdnt, lwdntc, lwupb, lwupbc, lwdnb, lwdnbc, olr, swupt, swuptc, swdnt, swdntc, swupb, swupbc, swdnb, swdnbc;
  // RRTMG_SWRAD's surface components (restart fields): visible / near-IR direct and diffuse, direct, direct normal,
  // diffuse, clear-sky direct and direct normal irradiance; the diffuse fraction (radiation_driver)
  Field2 swvisdir, swvisdif, swnirdir, swnirdif, swddir, swddni, swddif, swddirc, swddnic, diffuse_frac;
  Field2 aclwupt, aclwuptc, aclwdnt, aclwdntc, aclwupb, aclwupbc, aclwdnb, aclwdnbc, acswupt, acswuptc, acswdnt, acswdntc, acswupb, acswupbc, acswdnb, acswdnbc;
  // diagnostic_output_calc: PREC_ACC_C, PREC_ACC_NC, SNOW_ACC_NC (prec_acc_opt), the bucket counters I_RAINC,
  // I_RAINNC (bucket_mm > 0) and I_ACSWUPT ... I_ACLWDNBC (bucket_J > 0, in the order of acrad()); restart fields
  Field2 prec_acc_c, prec_acc_nc, snow_acc_nc;
  IntField2 i_rainc, i_rainnc;
  std::array<IntField2, 16> i_acrad;
  std::array<Field2*, 16> acrad();  // ACSWUPT, ACSWUPTC, ACSWDNT, ..., ACLWDNBC (module_diag_misc.F order)
  // a bucket counter by its lower-case WRF name (i_rainc, i_acswupt, ...); nullptr when its package is off
  IntField2* bucket_int(const std::string& name);
  // clwrf_output_calc (output_diagnostics = 1, package maxmin_output): the statistics of T2, Q2, U10 / V10, RAINCV,
  // RAINNCV and TSK over the auxhist3 interval (Registry rh3: restart and auxhist3 fields) and grid%nsteps
  Field2 t2min, t2max, tt2min, tt2max, t2mean, t2std, q2min, q2max, tq2min, tq2max, q2mean, q2std, skintempmin,
      skintempmax, tskintempmin, tskintempmax, skintempmean, skintempstd, u10max, v10max, spduv10max, tspduv10max,
      u10mean, v10mean, spduv10mean, u10std, v10std, spduv10std, raincvmax, rainncvmax, traincvmax, trainncvmax,
      raincvmean, rainncvmean, raincvstd, rainncvstd;
  int nsteps = 0;
  std::vector<Field2*> clwrf_;  // the fields above in Registry order (empty when the package is off)
  // nwp_diagnostics = 1: package nwp_output (Registry rh02 / rh) and REFD_MAX (radar_refl), UH (r) and the per-step
  // W_COLMEAN, NUMCOLPTS, GRPL_COLINT; uh_ok: cal_helicity's use_column (scratch); zero diffusion metrics for a run
  // without them (WRF's zx, zy, rdzw stay 0 without diff_opt 1 / 2)
  Field2 wspd10max, w_up_max, w_dn_max, up_heli_max, w_mean, grpl_max, hail_maxk1, hail_max2d, refd_max, uh,
      w_colmean, numcolpts, grpl_colint;
  Field2 uh_ok_;
  Field3 nwp_zx0_, nwp_zy0_, nwp_rdzw0_;
  std::vector<Field2*> nwp_;  // the history / restart fields above (empty when the package is off)
  std::unique_ptr<RadiationDriver> rad_;
  Field3 *re_cloud_ = nullptr, *re_ice_ = nullptr, *re_snow_ = nullptr;
  // radiation needs latitude/longitude (wrfinput XLAT/XLONG, i + nx*j); call before the first step
  void init_radiation(const std::vector<double>& xlat, const std::vector<double>& xlong);
  // a moved nest: the radiation driver's copies of the latitudes and longitudes (init_radiation's)
  void move_latlon(const std::vector<double>& xlat, const std::vector<double>& xlong);
  // phy_init with tmn_update = 1 (module_physics_init.F:1287-1301, not on restarts): NYEAR = 1, NDAY = 0, TYR = TMN,
  // TYRA = TDLY = 0, TLAG(n) = TMN; call after TMN holds the input's values
  void init_tmn_update();
  // Noah-MP initialization (NoahmpWRFinit -> NoahmpInitMain + NoahmpSnowInitMain)
  void init_noahmp(bool fndsnowh);
  // slope_rad = 1 or topo_shading = 1 (allocated then): start_em's SLOPE and SLP_AZI, the terrain height with
  // WRF's halo (pre_radiation_driver's HT_LOC: start_em's boundary copy of HGT, topo::ht_bc), XLAT, XLONG, SINALPHA,
  // COSALPHA,
  // HT_SHAD (Registry r: wrfrst HGT_SHAD), SWNORM (Registry rhd), surface_driver's GSWSAVE and SHADOWMASK (no I/O:
  // 0 after a restart until pre_radiation_driver computes it again)
  struct TopoFields {
    explicit TopoFields(const Grid& g);
    Field2 slope, slp_azi, ht_loc, xlat, xlong, sina, cosa, ht_shad, swnorm, gswsave;
    IntField2 shadowmask;
    // a nest (topo_nested): HT_SHAD_B* (Registry ht_shad rdf=(bdy_interp:dt): bdy_interp1 keeps the nest's own
    // HT_SHAD of the boundary points at med_nest_force) and pre_radiation_driver's ht_loc of the call
    Field2 ht_shad_b, ht_loc_call;
  };
  std::unique_ptr<TopoFields> topo_;
  // start_em's terrain arrays of a real-data run (not a restart; i + nx*j of the domain): CTOPO / CTOPO2 for
  // topo_wind (xland after landuse_init, var_sso, var2d) and, with slope_rad or topo_shading, the fields above
  void init_topo(const std::vector<double>& ht, const std::vector<double>& msftx, const std::vector<double>& msfty,
                 const std::vector<double>& sina, const std::vector<double>& cosa, const std::vector<double>& xlat,
                 const std::vector<double>& xlong, const std::vector<double>& xland,
                 const std::vector<double>& var_sso, const std::vector<double>& var2d);
  // pre_radiation_driver with topo_shading = 1 (every radiation call and the first step)
  void topo_shading_step();
  // a nest's domain (toposhad's nested branches: the boundary's HT_SHAD from HT_SHAD_B*, toposhad_init keeps it)
  bool topo_nested = false;
  // med_nest_force of a nest with topo_shading: bdy_interp1's HT_SHAD_B* = the nest's HT_SHAD
  void topo_shading_force();
  // radiation_driver's work before the radiation of each step that belongs to the microphysics (Goddard 4-ice:
  // RE_CLOUD / RE_ICE / RE_SNOW from its RE_*_GSFC, PhysicsCoupling::god_radii)
  std::function<void()> before_radiation;
  // WSM6 effective radii (PhysicsCoupling, has_reqc = has_reqi = has_reqs = 1) seen by the radiation
  void set_effective_radii(Field3* re_cloud, Field3* re_ice, Field3* re_snow) {
    re_cloud_ = re_cloud; re_ice_ = re_ice; re_snow_ = re_snow;
  }
  // the effective radii set above (nullptr: has_reqc = 0); a moved nest's phy_init resets them in the new points
  Field3* re_cloud_field() const { return re_cloud_; }
  Field3* re_ice_field() const { return re_ice_; }
  Field3* re_snow_field() const { return re_snow_; }
  // grid-scale precipitation of the last step (PhysicsCoupling): WRF's grid%rainncv and grid%sr, read by
  // surface_driver (RAINBL) and the Noah LSM (FFROZP = SR); sr = nullptr for schemes without it (WRF: 0)
  void set_microphysics_precip(const Field2* rainncv_mp, const Field2* sr_mp,
                               const Field2* snowncv_mp = nullptr, const Field2* graupelncv_mp = nullptr,
                               const Field2* hailncv_mp = nullptr) {
    rainncv_mp_ = rainncv_mp; sr_mp_ = sr_mp;
    snowncv_mp_ = snowncv_mp; graupelncv_mp_ = graupelncv_mp; hailncv_mp_ = hailncv_mp;
  }
  const Field2 *rainncv_mp_ = nullptr, *sr_mp_ = nullptr, *snowncv_mp_ = nullptr, *graupelncv_mp_ = nullptr;
  const Field2* hailncv_mp_ = nullptr;  // NSSL's HAILNCV (Noah-MP's MP_HAIL; WRF passes zeros otherwise)
  // the microphysics' grid%rainnc (PhysicsCoupling), changed by bucket_mm; nullptr without microphysics (WRF: 0)
  void set_microphysics_accum(Field2* rainnc_mp) { rainnc_mp_ = rainnc_mp; }
  Field2* rainnc_mp_ = nullptr;
  Field3 cldfra;  // radiation cloud fraction (WRF CLDFRA)
  const RadiationDriver* radiation() const { return rad_.get(); }
  bool radiation_on() const { return o_.rad.ra_lw_physics != 0 || o_.rad.ra_sw_physics != 0; }
  bool t1_lag_set_ = false;

  const SuiteOptions& options() const { return o_; }
  // obs_nudge_opt = 1 (allocated then): grid%fdob and obs_savwt (src/phys/driver/obs_nudging.hpp)
  std::unique_ptr<ObsNudging> obs_;
  // med_before_solve_io's wrf_fddaobs_in before the step after itimestep steps (grid%xtime of the step start)
  void obs_before_step() {
    if (obs_) obs_->in4dob(itimestep, wrf_time::minutes<real>(dt_clock_ * int(itimestep)));
  }

  // State WRF carries between steps (written to and read from restart files): the persistent
  // grid% fields above, R*BLTEN/RTHRATEN, EXCH_H/M, the soil state and the lagged t_1.
  std::vector<std::pair<std::string, Field2*>> carried2();
  std::vector<std::pair<std::string, Field3*>> carried3();
  // native: CPPWRF's own restart file, which also continues state WRF's restart stream leaves out (topo_shading's
  // SHADOWMASK between two radiation calls), so that a resumed run is the uninterrupted one
  std::vector<std::pair<std::string, IntField2*>> carried_int(bool native = false);
  // a run resumed at step `step`. From WRF's restart file (wrf_file) the run starts there as wrf.exe's resumed run
  // (solve_em's curr_secs2 counts from it; NOAHMP_INIT's CROPCAT); from CPPWRF's own file it goes on as the run that
  // wrote it, which started at run_start (its curr_secs2, CROPCAT as that run has it)
  void restarted(long step, bool wrf_file, long run_start) {
    itimestep = step;
    run_start_step = wrf_file ? step : run_start;
    t1_lag_set_ = true;
    // NOAHMP_INIT on a restart (NoahmpWRFinitMod.F90:463): CROPCAT is an output only, NoahmpIO%CROPCAT keeps its
    // allocation value undefined_int, which replaces the restart file's values
    if (wrf_file && o_.sf_surface_physics == 4) cropcat.upload(std::vector<int>(cropcat.layout().total, -9999));
  }
  // module_convtrans_prep.F's SAVE stepave_count (cumulus_driver.cpp): one counter per run, which every domain of
  // the run shares (share_convtrans_counter: the nest driver gives the nests domain 1's), 0 at the run's start; not
  // in WRF's restart stream (0 in wrf.exe's resumed run); CPPWRF's own restart file carries it
  int convtrans_stepave_count() const { return *stepave_count_; }
  void set_convtrans_stepave_count(int n) { *stepave_count_ = n; }
  void share_convtrans_counter(const PhysicsSuite& run) { stepave_count_ = run.stepave_count_; }

 private:
  std::shared_ptr<int> stepave_count_ = std::make_shared<int>(0);
  Grid g_, gs_;
  SuiteOptions o_;
  noah::NoahTables noah_tables_;
  noah::NoahTables* d_noah_tables_ = nullptr;                     // device copy, uploaded once
  noahmp::NoahmpTables noahmp_tables_;
  noahmp::NoahmpTables* d_noahmp_tables_ = nullptr;              // device copy, uploaded once
  ruc::RucTables* d_ruc_tables_ = nullptr;                       // RUC LSM tables (RUCLSMINIT), device copy
  pxlsm::PxTables* d_px_tables_ = nullptr;                       // Pleim-Xiu land-use tables, device copy
  sfclayrev::SFClayRevTables<real>* d_sfclay_tables_ = nullptr;  // device copy, uploaded once
  sf_myjsfc::MYJSFCTableManager myjsfc_tables_;                  // host/device copy, uploaded once
  std::unique_ptr<sf_qnsesfc::QNSESFCTableManager> qnsesfc_tables_;  // QNSESFCINIT's (sf_sfclay_physics = 4)
  cu_kf::KFTables<real>* d_kf_tables_ = nullptr;                 // device copy, uploaded once
  cu_bmj::BmjTables<real>* d_bmj_tables_ = nullptr;              // BMJINIT's tables, device copy
  mynnsfc::PsiTables* d_mynn_psi_ = nullptr;                     // MYNN psi_init tables, device copy
  // Noah driver scratch (inputs/outputs of SFLX per point)
  Field2 n_lwdn, n_soldn, n_solnet, n_sfcprs, n_prcp, n_sfctmp, n_th2, n_q2, n_q2sat, n_dqsdt2, n_ffrozp,
      n_shdfac, n_shmin, n_shmax, n_albbrd, n_snoalb1, n_tbot, n_z0brd, n_emissi, n_embrd, n_cmc, n_t1,
      n_snowhk, n_sneqv, n_chk, n_cm, n_albedok, n_z0k, n_xlai, n_snotime1, n_ribb, n_eta, n_sheat, n_eta_kin,
      n_fdown, n_ec, n_edir, n_ett, n_esnow, n_drip, n_dew, n_beta, n_etp, n_ssoil, n_flx1, n_flx2, n_flx3,
      n_snomlt, n_sncovr, n_runoff1, n_runoff2, n_runoff3, n_rc, n_pc, n_rsmin, n_soilw, n_soilm, n_q1;
  Field3 n_stc, n_smc, n_swc, n_et, n_smav;
  IntField2 n_vegtyp, n_soiltyp, n_slopetyp, n_ice, n_active, n_rclast;
  Field3 zero3_;  // qc/qi stand-ins for YSU/MYJ (flag_qc = flag_qi = false)

  void surface_driver(const dyn::State& s, const dyn::BaseState& b);
  void pbl_driver(dyn::State& s, const dyn::BaseState& b);
  void cumulus_driver(const dyn::State& s, const dyn::BaseState& b);
  void convtrans_prep(const dyn::State& s);
  void advance_ppt(const dyn::State& s);
  void fddagd_driver(const dyn::State& s, const dyn::BaseState& b);
  void fddaobs_driver(const dyn::State& s, const dyn::BaseState& b, dyn::Tendencies& t);
};

}  // namespace cppwrf::phys::driver
