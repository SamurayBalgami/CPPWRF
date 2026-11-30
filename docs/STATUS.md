# CPPWRF: status and verification

Version 1.6.1. See [RELEASE_NOTES.md](RELEASE_NOTES.md) for the verified scope of the release.

CPPWRF reproduces WRF-ARW v4.8.0 statement by statement. This page lists what is implemented, how it
is verified against WRF, and the current results. The full CPU suite for v1.6.1 passed all 40 jobs at `418e0e60`
in CI run `46286135536`. Colab G4 (`sm_120`, `nvcc` 13.1.115) at `06429864` passed 465/465 CUDA FP64 and
63/63 CUDA FP32 identity checks at tolerance 0, and 47/47 fast CUDA FP32 checks at suite tolerances.

At `8e8b1fc` (v1.6.0), `tests/verify/wrf_suite.py` defined 1223 cases (654 CPU FP64, 428 CUDA FP64, 45 fast CUDA
FP32, 48 CPU FP32 (`cpu_sp`) and 48 CUDA FP32 identity (`cuda_sp_id`)), plus 19 restart configurations. CPU CI at
`8e8b1fc` passed 567 suite checks at tolerance 0 against
WRF: 500 CPU FP64 cases outside `--slow`, 19 restart checks and 48 `cpu_sp` cases. CPU CI also passed 43 WRF output
file checks, 14 ideal file checks, `ctest -L diff` 34/34 and CTest 48/48. The 154 slow CPU cases are 9 runs of 24 h, 30 h and 72 h and 145 Noah-MP option cases. The
`ideal_grav2d_x` cases verify the Straka density current against WRF real*8 at tolerance 0 on CPU and CUDA.

For v1.6.0 at `8e8b1fc`, two Tesla T4 GPUs on Kaggle (sm_75, CUDA 13.0.88) passed all 446 CUDA FP64 and 48 CUDA
FP32 identity checks against WRF at tolerance 0. For v1.5.0 at `40628eb`, the Colab G4 passed all 423 CUDA FP64 and
44 CUDA FP32 identity checks. For 1.1.0 the Colab G4 reported 338 CUDA FP64 passes, including all 319 cases at tolerance 0, 18 GPU
restart checks and the legacy `straka_wrf_cuda` RMS check. The 43 CUDA FP32 cases with `restart_p1_fp32_cuda` gave
44 runs within their tolerances. See [RELEASE_NOTES.md](RELEASE_NOTES.md) for the GPU runs from v1.2.0 through v1.6.1.

## Implemented

| Component | WRF options | Tier |
|---|---|---|
| Dynamics | RK3 split-explicit, adaptive time step (use_adaptive_time_step, single-domain real-data runs: target_cfl, target_hcfl, max_step_increase_pct, starting / max / min_time_step, step_to_output_time, restarts), hybrid_opt 0/2, hypsometric_opt 1/2, map factors, Coriolis and curvature, terrain, specified (spec_zone 1, relax_zone 4), open, periodic and symmetric lateral boundaries (symmetric: no wind across the walls), w_damping, damp_opt 1, 2 and 3, h_adv_order 5/6, v_adv_order 3/4, positive-definite moisture, scalar and TKE advection (h_adv_order 5 and 6), monotonic (2) and WENO (3, 4) moist / scalar / TKE advection (moist_adv_opt, scalar_adv_opt, tke_adv_opt), WENO momentum advection (momentum_adv_opt 3) | verified |
| Diffusion | diff_opt 1 with km_opt 1 (constant K), 3 (3-D Smagorinsky) and 4 (2-D Smagorinsky); diff_opt 2 with km_opt 2 (1.5-order TKE, advected TKE); 6th-order diffusion (diff_6th_opt 1, 2) | verified |
| Microphysics | Kessler (1), WSM6 (6, with effective radii), Thompson (8), Morrison two-moment (10: morr_rimed_ice 0 / 1, progn 0, real data), aerosol-aware Thompson (28: aer_init_opt 0, wif_input_opt 0 / 1; not with MYNN; on two-way nests in FP64 and FP32: the nest's QNWFA / QNIFA / QNWFA2D interpolated from the parent, fed back, suite cases TAN3 / TAN3R, in FP32 against WRF real*4), P3 with one ice category (50, 51: predicted droplet number; real data, not with do_radar_ref 1 or MYNN; on two-way nests in FP64 and FP32: TH_OLD / QV_OLD fed back and smoothed, suite cases P3N3 / P3N3R / P3NCN3), NSSL 2-moment with hail, CCN and graupel / hail volume (18 with the default nssl_* options, and 17; real data; on two-way nests in FP64 and FP32: suite cases NSN3 / NSN3R) | verified |
| Microphysics | Purdue Lin (2): module_mp_lin.F bit for bit in the column driver tests/phys/mp_lin (WRF -r8 and real*4: ggamma's values and every output); real data, not with do_radar_ref 1 / nwp_diagnostics or progn 1; CPU FP64 against WRF -r8 (suite cases L4, L4R restarted at 30 min; two-way nests: LINN3, LINN3R) and CPU FP32 against WRF real*4 (L4; nests LINN3, LINN3R) | verified |
| Microphysics | WSM3 (3, simple ice: qc and qr hold the ice and the snow below 0 C) and WSM5 (4, with qi and qs), both with the effective radii for RRTMG; real data, not with do_radar_ref 1: module_mp_wsm3.F / module_mp_wsm5.F bit for bit in the column driver tests/phys/mp_wsm35 (wsm3init / wsm5init constants and every output); suite cases W3 / W5 | verified |
| Microphysics | WDM6 (16, `hail_opt` 0 / 1) and WDM5 (14): double-moment warm rain with the CCN, cloud and rain numbers QNCCN / QNCLOUD / QNRAIN (start_em's ccn_conc fill, the first step's CCN reset, flow_dep_bdy_qnn at the boundaries), the effective radii for RRTMG; real data, one domain or two-way nests in FP64 and FP32 (the numbers interpolated, fed back and smoothed as the other scalars; FP32 nests against WRF real*4: D6N3, D6N3R, D5N3), not with do_radar_ref 1: module_mp_wdm6.F / module_mp_wdm5.F bit for bit in the column driver tests/phys/mp_wdm; suite cases D6, D6H, D6C, D5, on nests D6N3, D6N3R, D5N3, D6HN3, D6CN3 | verified |
| Microphysics | Ferrier-Aligo (5, FER_MP_HIRES, module_mp_fer_hires.F): FER_HIRES, EGCP01DRV / EGCP01COLUMN with CONDENSE and DEPOSIT, fer_hires_init's tables (ETAMPNEW_DATA.expanded_rain, REAL*4 or the _DBL file) and GPVS; the advected total condensate QT (CWM), F_ICE_PHY / F_RAIN_PHY / F_RIMEF_PHY in the history and restart files, SR to the land surface, cal_cldfra1's FER_MP_HIRES branch; real data, one domain, FP64, with the column physics; not with nests, the adaptive time step, do_radar_ref 1 / nwp_diagnostics, RRTMG with icloud 0 or the ideal cases: fer_hires_init and FER_HIRES bit for bit in the column driver tests/phys/mp_fer (domain 1 and a nest's GID, dt 10-180 s); suite cases FER1 (P4 with Ferrier-Aligo) and FERN (NAM-like: Ferrier-Aligo, BMJ, MYJ, Eta surface layer, Noah, RRTMG), 3 steps and 1 h, restarted at 30 min, FER1 as 2 x 2 tiles, the restart checks restart_fer1 / restart_fern | verified |
| Microphysics | Goddard 4-ice (7, NUWRF4ICESCHEME, module_mp_gsfcgce_4ice_nuwrf.F): fall_flux's sub-stepped sedimentation of rain, snow, graupel, hail and cloud ice, saticel_s (4-ice processes, new_ice_sat 9 saturation, latent heating budget ACPHYS* / PHYS_TOT, effective radii RE_*_GSFC, the inline REFL_10CM with do_radar_ref 1), sgmap, vqrqi, consat_s's constants; WRF's libmvec lanes (consat_s's k loop, saticel_s's chunks of 16 columns from the tile's first column) and gamma_toshi's REAL*16 (binary128) arithmetic of the -r8 build; radiation_driver's RE_CLOUD / RE_ICE / RE_SNOW from RE_*_GSFC before RRTMG; real data, one domain, FP64, with the column physics and RRTMG LW / SW (use_mp_re 1 or 0); not with nests, the adaptive time step, nwp_diagnostics, other radiation, the ideal cases or the WRF-Chem coupling: gsfcgce_4ice_nuwrf bit for bit in the column driver tests/phys/mp_gsfcgce (1 to 47 columns per tile, dt 10-120 s, dx 1-30 km, land and water); suite cases GOD1 (P4 with Goddard) and GODR (no cumulus, use_mp_re 0, do_radar_ref 1), 3 steps and 1 h, restarted at 30 min, GOD1 as 2 x 2 tiles, GODV (V3, 3 km, Noah-MP: snow, graupel and hail at the ground; 3 steps, 30 min, restarted at 15 min), the restart checks restart_god1 / restart_godr | verified |
| Cumulus | Kain-Fritsch (1), multi-scale Kain-Fritsch (11: scale-aware trigger, entrainment and closure, cloud fractions in the radiation, momentum transport RUCUTEN / RVCUTEN; aercu_opt 0, kf_edrates 0; column driver tests/phys/cu_mskf), Grell-Freitas-Li (3, deep and shallow), Tiedtke (6), New Tiedtke (16), Betts-Miller-Janjic (2: deep and shallow convection, CLDEFI, BMJINIT's tables; column driver tests/phys/cu_bmj) with bmj_rad_feedback (its convective clouds in the radiation) | verified |
| Cumulus | Grell-3D ensemble (5: G3DRV, CUP_enss_3d with its 144-member closure ensemble and the 3 x 3 neighbour forcing, ishallow 0 / 1, cugd_avedx 1 / 3, clos_choice 0-16, CONV_GRELL_SPREAD3D; patch driver tests/phys/cu_g3 bit-identical with WRF's module_cu_g3.o). Grell-Devenyi (93) is not ported; suite cases G3P8, G3P4, G3P4A3 | verified |
| PBL, surface layer, land surface | YSU (1), MYJ (2), ACM2 (7, over the surface layer 1 or 7), MYNN-EDMF (5, icloud_bl 0 / 1, with the surface layers 1, 2 and 5; bl_mynn_tkeadvect, bl_mynn_cloudpdf -2..2, bl_mynn_mixlength 0..2, bl_mynn_closure 2.5 / 2.6 / 3.0, bl_mynn_edmf 0 / 1, bl_mynn_edmf_mom, bl_mynn_edmf_tke, bl_mynn_cloudmix, bl_mynn_mixqt, bl_mynn_ess, bl_mynn_mixscalars, bl_mynn_output 0 / 1, tke_budget 0 / 1), MYNN surface layer options sf_mynn_sfcflux_land 0..3 and sf_mynn_sfcflux_water 0..4, fog deposition (grav_settling 1, 2), revised MM5 surface layer (1), Eta surface layer (2), MYNN surface layer (5), Pleim-Xiu surface layer (7, with ACM2 over Noah or the Pleim-Xiu LSM), 5-layer thermal diffusion (1, ifsnow 0 / 1; also in cppwrf_real), Noah LSM (2, including glacial and sea-ice points; usemonalb and rdlai2d: background albedo and LAI from wrfinput), Noah-MP v5.1.2 (4; dveg 1-9, opt_crs, opt_btr, opt_runsrf / opt_runsub 1-4, 6, 7, opt_sfc, opt_frz, opt_inf, opt_rad, opt_alb 1 / 2, opt_snf, opt_tbot, opt_stc, opt_gla, opt_rsf, opt_tksno, opt_compact, opt_scf, opt_wetland 0 / 1, soiltstep), fractional sea ice (fractional_seaice = 1), SST update (sst_update = 1, wrflowinp), skin SST (sst_skin = 1: warm layer and cool skin, with Noah), deep soil temperature update (tmn_update = 1, lagday, with Noah), gravity wave drag (gwd_opt = 1, GWDO) | verified |
| Land surface | RUC LSM (3, 6 or 9 soil levels; land, snow, sea ice, land ice and water points; USGS-RUC / MODI-RUC tables; with sfclayrev or MYJSFC; not with mosaic_lu / mosaic_soil, fractional_seaice, sst_update or MYNNSFC; on two-way nests in FP64 and FP32 with 9 soil levels and sfclayrev (the RUC fields fed back, RUCLSMINIT on the parent after the feedback; MYJSFC / MYJ and 6 levels refused on nests); input from WRF's real.exe): RUCLSMINIT, LSMRUC and SFCDIAGS_RUCLSM bit for bit in the column driver tests/phys/lsm_ruc; suite cases RUC4 (9 levels) and RUC4J (MYJSFC + MYJ, 6 levels), restarted at 30 min, and the nest RUCN3 / RUCN3R | verified |
| Land surface | Pleim-Xiu LSM (7, 2 soil layers; with the Pleim-Xiu surface layer and ACM2; pxlsm_smois_init 0 / 1, pxlsm_modis_veg 0 / 1, no soil nudging; MODIS (20, 21, 61 categories), USGS (24, 28) and NLCD (40, 50) land-use tables, 16 soil categories; land, water, sea-ice and frozen-water points; one domain, FP64; input from WRF's real.exe, which needs IMPERV and CANFRA): pxlsm (VEGELAND, SOILPROP, PXSNOW, SURFPX, QFLUX) bit for bit in the column driver tests/phys/lsm_px for every land-use set; suite cases PX1 and PX1M (pxlsm_modis_veg 1), 3 steps and 1 h, restarted at 30 min, as 2 x 2 tiles, and the restart check restart_px1 | verified |
| PBL | BouLac (8, Bougeault-Lacarrere TKE scheme, over the surface layer 1 or 2; without the BEP urban terms, as CPPWRF has no BEP urban model): module_bl_boulac.F bit for bit in the column driver tests/phys/bl_boulac; suite cases BL1, BL4, BL9 | verified |
| PBL and surface layer | QNSE PBL (4) with the QNSE surface layer (sf_sfclay_physics 4), mfshconv = 0 or 1 (the EDKF mass-flux shallow convection, WRF's default), fractional_seaice 0: module_bl_qnsepbl.F and module_sf_qnsesfc.F (with QNSESFCINIT's tables) bit for bit in the column driver tests/phys/bl_qnse, module_bl_mfshconvpbl.F's MFSHCONVPBL in tests/phys/bl_mfshconv; suite cases Q1, Q4 (mfshconv 0) and Q1M, Q4M (mfshconv 1) | verified |
| Radiation | RRTMG LW and SW (4), RRTM LW (1, with RRTMG or Dudhia SW), Dudhia SW (1, with RRTMG or RRTM LW; swrad_scat), CAM ozone and greenhouse gases, cal_cldfra1, McICA (cldovrlp 1-5) and clear sky only (cldovrlp 0), cumulus clouds in the radiation (cu_rad_feedback: Kain-Fritsch, Grell-Freitas; no effect with Tiedtke / New Tiedtke as in WRF) | verified |
| Terrain options | YSU topographic wind correction (topo_wind 1: start_em's CTOPO / CTOPO2 from VAR_SSO and the terrain Laplacian, stops without VAR_SSO as WRF; 2: from VAR), slope-dependent surface shortwave (slope_rad 1, TOPO_RAD_ADJ_DRVR) and terrain shadows (topo_shading 1 with shadlen, toposhad); real data, one domain or two-way nests (FP64, the same terrain options and shadlen on every domain: start_em's CTOPO / CTOPO2, SLOPE and SLP_AZI on the nest's blended and the parent's fed-back terrain, fed back after every parent step; the nest's HGT_SHAD boundary rows from its own values, toposhad_init's nested branch), fixed time step; topo_shading not with tiles or MPI ranks: column test tests/phys/topo (radconst, toposhad, TOPO_RAD_ADJ_DRVR bit for bit with WRF's objects); suite cases TW1, TW2, TW4 (1 h), SR1-SR4 (5 h through sunrise), restarted at 30 / 150 min, tiles, and on nests TWN3, TWN3R, TW2N3, SRN3, SRN3R, TSN3, TSN3R | verified |
| Urban canopy | single-layer urban canopy model (sf_urban_physics = 1, module_sf_urban.F) with the Noah LSM: URBPARM.TBL (use_wudapt_lcz = 0) and URBPARM_LCZ.TBL (use_wudapt_lcz = 1) with their default options, no restart; on two-way nests in FP64 with URBPARM.TBL (urban_var_init on the parent after the feedback, suite case UCN3); column test tests/phys/sf_urban (urban_param_init and SUBROUTINE urban bit-identical to WRF) | verified |
| Lake model | CLM lake model (sf_lake_physics = 1, module_sf_lake.F: lakeini and Lake) with Noah or Noah-MP, use_lakedepth 0 / 1, lakedepth_default, lake_min_elev; a real-data domain or two-way nests (CPU FP64, the same lake options on every domain; the nest's lake state from the parent, lakeini on the parent after the feedback), fixed time step, inputs from WRF's real.exe with LAKEFLAG = 1 and no lake depth in use (use_lakedepth = 0 or LAKE_DEPTH_FLAG = 0); restart fields; not with sst_update, sst_skin or fractional_seaice: column test tests/phys/sf_lake (lakeini and Lake bit for bit with WRF's object, snow layers, lake ice); suite cases LK1, LK2, LK3, LKV, LKN (3 steps and 1 h), restart_lk1 and on nests LKN3, LKN3R (restarted), LKN3M (CPU FP64) identical to WRF at tolerance 0 on the CPU and in CUDA FP64 | verified |
| Nudging | grid (analysis) nudging, grid_fdda = 1 (PSUFDDAGD: guv, gt, gq, if_no_pbl_nudging_uv / t / q, if_zfac_* / k_zfac_*, fgdt, fgdtzero, if_ramping / dtramp_min, gfdda_end_h, gfdda_interval_m, per domain; wrffdda_d0N from real.exe or cppwrf_real; restarts, nests); spectral nudging, grid_fdda = 2 (domain 1; module_fdda_spnudging.F with WRF's FFTPACK5 rfftmi / rfftmf / rfftmb translated statement by statement; gph, xwavenum / ywavenum, if_no_pbl_nudging_ph, if_zfac_ph / k_zfac_ph, dk_zfac_*, ktrop) in the FP32 build against WRF real*4: suite cases SN4A-C (serial WRF, fdda.spnudging_serial_q = true) and SN5A-C (dmpar WRF, the default); refused in the FP64 builds, because WRF 4.8.0's -r8 build passes real(8) arrays to FFTPACK5's real(kind=4) routines and stops (WRF issue #2506); no nests, tiles or MPI ranks | verified |
| Nudging | observation nudging, obs_nudge_opt = 1 (module_fddaobs_rtfdda.F: OBS_DOMAINd01 read by in4dob, errob, nudob for wind, temperature and moisture; obs_coef_*, obs_rinxy, obs_twindo, obs_ionf, obs_idynin / obs_dtramp, fdda_end, obs_no_pbl_nudge_*, obs_sfc_scheme_horiz / vert, obs_sfcfact / sfcfacr, obs_dpsmx, obs_max_sndng_gap, obs_nudgez*, obs_scl_neg_qv_innov, max_obs; per domain, nests, resumed from WRF wrfrst files; Lambert conformal grids, one tile / one MPI rank; not obs_nudge_pstr) | verified (the suite cases OB1, OB2, OB3, OB4, OB9, OBN, OB1R and the files test ob1 identical to WRF at tolerance 0 on the CPU, and in CUDA FP64 for OB1 ... OBN) |
| Nesting | static one-way and two-way nests (interp_fcn_sint, bdy_interp1, copy_fcn feedback, sm121/smdsm smoothers, blend_terrain, adjust_tempqv); Noah-MP on two-way nests (the nest's NoahmpWRFinit, the Registry-driven feedback of the Noah-MP state, NoahmpWRFinit on the parent after the feedback, restart): CPU FP64 against WRF 4.8.0 -r8 with the Registry fix of the Noah-MP integer fields' nest interpolation (cropcat, pgsxy, IRNUMSI / MI / FI: interp_fcni / copy_fcni instead of the REAL interp_mask_field / copy_fcnm; stock -r8 aborts at the nest's start with heap corruption, wrfref flavor r8nmp), suite cases NMPN3 / NMPN3R; CPU FP32 against stock WRF 4.8.0 real*4 (4-byte integers through the REAL arguments: no overrun), opt_crop = opt_irr = 0, suite cases NMPN3 / NMPN3R FP32 (with crops or irrigation the FP32 build refuses Noah-MP nests) | verified |
| Moving nests | prescribed moves (num_moves, move_id, move_interval, move_cd_x / move_cd_y of -1, 0, 1, corral_dist; WRF dmpar built with preset moves, med_nest_move: time_for_move2 and the corral check, shift_domain_em, med_interp_domain, start_domain of the moved nest) of a nest of domain 1 without nests of its own or siblings, parent_grid_ratio up to 3, the nest's interpolation window inside domain 1, the moving nest's physics mp_physics 0 / 6, cu_physics 0 / 1, bl_pbl_physics 0 / 1, sf_sfclay_physics 0 / 1, sf_surface_physics 0 / 2, ra_lw / ra_sw_physics 0 / 4 (without urban, fractional_seaice, sst_update, tmn_update, usemonalb, gwd_opt, the terrain options and grid_fdda); fixed time step, no tiles or MPI ranks, not resumed from a restart file: suite cases MV1 (four moves, 3 parent steps and 1 h) and MV2 (moves cancelled by the corral) identical to WRF on both domains at tolerance 0 on the CPU and in CUDA FP64, MV1 also in CPU FP32 against WRF real*4; time_to_move with prescribed moves is not ported | verified |
| Vortex-following nests | `[domains] vortex_following = true` (WRF built with configure nesting 3, -DVORTEX_CENTER: time_for_move2's vortex branch, compute_500mb_height, vortex_interval, max_vortex_speed, track_level, time_to_move, corral_dist) with the restrictions of the moving-nests row and one nest (max_dom = 2), no restart file written within the run: differential test tests/nest/vortex; suite cases VX1 (moves at 1 and 2 min, 3 parent steps and 1 h) and VX2 (10 min, moves cancelled by the corral) identical to WRF dmpar (r8dmvortex) on both domains at tolerance 0 on the CPU and in CUDA FP64, VX1 also in CPU FP32 against WRF real*4 (r4dmvortex) | verified |
| Namelist | physics_suite CONUS and tropical (the -1 options), in tools/wrf2cppwrf.py and in the WRF I/O schema | verified |
| Diagnostics | accumulation buckets bucket_mm and bucket_J (I_RAINC, I_RAINNC, I_ACSWUPT ... I_ACLWDNBC) and the precipitation windows prec_acc_dt (PREC_ACC_C, PREC_ACC_NC, SNOW_ACC_NC, per domain), output_diagnostics = 1 (T2MIN ... RAINNCVSTD over auxhist3_interval, the auxhist3 files), with the column physics; radar reflectivity (do_radar_ref); nwp_diagnostics = 1 (diagnostic_output_nwp and cal_helicity: WSPD10MAX, UP_HELI_MAX, W_UP_MAX, W_DN_MAX, W_MEAN, GRPL_MAX, REFD_MAX, HAIL_MAXK1, HAIL_MAX2D over the history interval; specified boundaries, one patch, not with Thompson); p_lev_diags = 1 and z_lev_diags = 1 (module_diag_pld.F / module_diag_zld.F: U_PL ... Q_PL on auxhist23, U_ZL ... P_ZL on auxhist22, auxhistN_interval from the start, frames_per_auxhistN, auxhistN_outname, iofields +:h:N:; one domain with the column physics, not resumed) | verified |
| I/O | reads wrfinput_d0N / wrfbdy_d01; writes WRF v4.8.0 wrfout_d0N and wrfrst_d0N files (WRF I/O schema, iofields_filename, history_outname / rst_outname, frames_per_outfile, use_netcdf_classic) and its own restart files; native binary output; cppwrf_real (real.exe) | verified |
| Domain decomposition | One domain and its nests run as P x Q patches with separate memory for their points and halos. Patches can be tiles (`run.tiles`) or MPI ranks (`CPPWRF_MPI`, `run.ranks`). Halo exchanges, layout-independent reductions and one output writer give the same bits across the tested layouts, including up to 48 CPU ranks and CUDA FP64 on two Tesla T4 GPUs on one node. See [MPI.md](MPI.md) and [RELEASE_NOTES.md](RELEASE_NOTES.md). | verified |
| Ideal cases | WRF's ideal.exe for em_hill2d_x, em_quarter_ss, em_squall2d_x/y, em_grav2d_x; CPPWRF's own analytic tests (rest state, warm bubble, Straka, inertia-gravity wave, 2-D squall line) | verified |

Tier: every row is **verified**, its whole-model output identical to WRF's at tolerance 0 (CPU FP64 and CUDA FP64,
the suite below). A port may be merged before that proof at a lower tier: **column_verified** (the scheme's routines
match WRF's Fortran bit for bit in a column driver, tests/phys) or **unverified** (ported and compiling only, where a
column driver is impossible). Such options are listed in `data/option_tiers.txt`, the one table the model, cppwrf_real
and tools/wrf2cppwrf.py read; the model stops on them unless `[cppwrf] allow_unverified = true` (namelist.input:
`&cppwrf allow_unverified = .true. /`), and a run with the switch logs a warning per option and writes the global
attribute `CPPWRF_UNVERIFIED_OPTIONS` (e.g. `mp_physics=4:column_verified`) into its wrfout and wrfrst files. The
table has no row. A whole-model proof removes the option's row.

## Verification method

1. **Column and kernel tests** (`tests/phys`, `tests/dyn`, `tests/nest`, ctest label `diff`): each scheme
   and kernel runs on the same inputs in C++ and in WRF v4.8.0's own compiled code: the test's Fortran driver
   is linked to the objects of the WRF build that made the model references (`tests/phys/wrf_fortran.sh`;
   `WRF_DIR` = the -r8 build for Kessler, WSM6, KF, Noah, Noah-MP, MYJ, the revised MM5 surface layer,
   YSU, the diffusion kernels, the nest numerics and the physics suite driver; `WRF_R8D8_DIR` = -r8
   -fdefault-double-8 for Thompson, MYNN and the cumulus replays). No WRF source is copied or compiled by
   a test. Every output must be bit-identical in CPU FP64 (tolerance 0, compared as tests/verify/exact.py:
   NaN equals only NaN, -0 differs from +0; an empty or truncated output fails). This covers Kessler
   (one and several fall steps), WSM6 (hail_opt 0 and 1, effective radii), Thompson (its tables and the
   table files it writes), YSU (ysu_topdown_pblmix 0 and 1, with and without the cloud tendencies), MYJ and
   the Eta surface layer, the revised MM5 surface layer (isfflx 0/1, isftcflx 0-2, iz0tlnd 0-2, kim_tofd),
   Noah (opt_thcnd 1 and 2) and its sea-ice path, Noah-MP, MYNN-EDMF and the MYNN surface layer (default
   options; the other options are covered by the model runs, 2.), Kain-Fritsch (its tables bit by bit, both
   triggers, three moisture sets), the diffusion and damping kernels (km_opt 1-4), the nest interpolation
   (the model's KSintView3D and the host references; feedback, blending, the nest boundary and coupling are
   covered by the nest model runs N1-N3), and the physics suite driver. Grell-Freitas-Li and New Tiedtke are
   checked by replaying the model's own column inputs through WRF's objects (the scheme call; their pre- and
   post-processing by the model runs P8 and P7). RRTMG has no ctest (its checks need WRF debug dumps); the
   model runs P3 and P4 cover it. Run them with `cmake -DCPPWRF_DOUBLE=ON -DCPPWRF_ENABLE_CUDA=OFF
   -DCPPWRF_DIFF_TESTS=ON` and `ctest -L diff`, with `WRF_DIR`, `WRF_R8D8_DIR` and `CPPWRF_WRF_RUNS` set;
   without them a test is skipped (77). Every full VM suite runs them (`tools/gcp/run_diff_tests.sh`
   with `diff_data.tar`: the WRF objects and the input subsets; a skipped test fails the suite);
   `tools/gcp/gcp_difftests.sh --faults DIR` and `tools/colab/colab_suite.sh --diff-only [--tests REGEX]
   [--faults DIR]` run them alone, with deliberate faults that must be caught. WRF's side is computed on the test
   machine, so the Fortran drivers get glibc libmvec's vector log / log10 as on Intel
   (`tests/phys/libmvec_intel.cpp`, linked by `wrf_fortran.sh`; see below): the tests give the same bits on Intel
   and AMD CPUs.
2. **Model runs against WRF** (`tests/verify/wrf_suite.py`): WRF v4.8.0 and CPPWRF are run from the same
   wrfinput/wrfbdy files (119 x 89 x 44, 15 km, dt 60 s; nests 120 x 90 x 44 at 5 km). The CPU FP64 cases
   compare CPPWRF's wrfout files with WRF's at tolerance 0 (tests/verify/exact.py: NaN equals only NaN, -0
   differs from +0) in every variable the reference holds, every reference frame up to the case's time, types and
   attributes, and check that the configuration sets the options of the reference run's namelist.input; so do the
   CUDA FP64 cases. The CPU FP32 cases (`cpu_sp`) and their GPU twins (`cuda_sp_id`, the default CUDA FP32 identity
   build) compare with WRF real*4's history files in the same way, at tolerance 0 (section "FP32 against WRF real*4"
   below). The fast CUDA FP32 cases (`cuda`, `-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) compare fields by relative L2 over the
   domain. The comparators' own test
   (tests/verify/selftest.py: one ulp, NaN, -0, a missing variable or frame must fail) runs before the VM suite.
3. **WRF output files** (`tests/verify/run_wrf_files_test.sh`, ctest `wrf_files_vs_wrf`): the
   wrfout and wrfrst files of the CPU FP64 runs, and the runs resumed from WRF's restart files,
   compared with WRF's files at tolerance 0 (values, variables, attributes, global attributes).
   With `CPPWRF_FILES_TRANSLATED=1` the CPPWRF configuration is generated from the WRF run's
   `namelist.input` by `tools/wrf2cppwrf.py`.
4. **Checkpoint dumps** (`tests/verify/wrf_dycore_dumps`): a WRF build that writes intermediate arrays
   inside solve_em and the physics drivers, used to locate the first differing operation.
5. **Quick start** (`tools/colab/colab_quickstart.sh`): the builds and runs of README.md and docs/USER_GUIDE.md from
   a clean source tree on a Colab G4 runtime (CPU FP64, GPU FP32 and FP64 builds, ctest, the translator's tests, the
   Straka and em_quarter_ss cases, `examples/quickstart/run.sh` from GFS through WPS and cppwrf_real to wrfout), with
   the example's GPU FP64 wrfout files compared with the CPU FP64 ones at tolerance 0.

Bit identity on the CPU requires reproducing WRF's arithmetic exactly: the order of every sum and
product, constant folding done by the Fortran compiler, the halo refresh schedule, and the vector math
functions (glibc libmvec) that gfortran uses in vectorised loops. CPPWRF calls the same libmvec
functions for the same loop iterations (`cppwrf::vm` in src/core/backend.hpp). The physics reference
runs of the schemes with DOUBLE PRECISION variables (Thompson, MYNN, radar reflectivity, New Tiedtke,
Grell-Freitas, WENO advection, NSSL, P3) use WRF built with `-fdefault-real-8 -fdefault-double-8`, so that these
variables are 8-byte as in CPPWRF.

## Results

CPU, FP64 against WRF real*8 (tolerance 0: every compared value identical):

<!-- generated: tests/verify/wrf_suite.py --status-table docs/STATUS.md (rows: STATUS in tests/verify/cases) -->
| Case | Configuration | Duration |
|---|---|---|
| R1 | dynamics only | 5 steps |
| T1 | R1 with diff_opt 2 / km_opt 2 (TKE) | 5 steps |
| R1D6 | R1 with diff_opt 1 / km_opt 4, damp_opt 1, diff_6th_opt 2 | 10 min |
| P1 | sfclayrev + Noah + YSU | 1 h |
| A01 / A01V | P1 / V2 with usemonalb and rdlai2d (wrfinput ALBBCK and LAI; V2: snow-covered points start with ALBEDO = SNOALB) | 1 h |
| P5 | P1 + WSM6 + diff_opt 1 / km_opt 4 | 1 h |
| P2 | P1 + Kain-Fritsch | 1 h |
| P3 | P1 + RRTMG LW/SW (radt 1 min) | 3 steps |
| P4 | P2 + WSM6 + RRTMG (cloudy, effective radii) + diff_opt 1 / km_opt 4 | 1 h |
| A05 / A05C / A05G | P4 with cu_rad_feedback (Kain-Fritsch cloud fraction and water in RRTMG) / P4 with cldovrlp 0 (RRTMG without clouds) / P8 + WSM6 + RRTMG with cu_rad_feedback (Grell-Freitas QC_CU / QI_CU) | 1 h |
| A08 | P4 with bucket_mm 0.05, bucket_J 1e4 and prec_acc_dt 2 min (RAINC / RAINNC and the LW accumulations tip at the first step: I_RAINC, I_ACLW*; PREC_ACC_C, PREC_ACC_NC, SNOW_ACC_NC) | 3 min, 1 h |
| A09 | P4 with output_diagnostics = 1, auxhist3_interval 3 min (the auxhist3 files T2MIN ... RAINNCVSTD compared as wrfout) | 3 min, 1 h, 1 h restarted at 30 min |
| PL1 / PL2 | P4 with p_lev_diags = 1 (the auxhist23 files U_PL ... Q_PL compared as wrfout): 7 levels every 10 min (hydrostatic pressure, missing below the ground) / 6 levels every 20 min (total pressure, extrap_below_grnd 2, p_lev_missing -888, 2 frames per file, T2, PSFC, U10 added by iofields_filename) | 1 h |
| ZL1 / ZL2 | P4 with z_lev_diags = 1 (the auxhist22 files U_ZL ... P_ZL): 6 heights above sea level every 10 min / 4 above the ground and 2 above sea level every 30 min (z_lev_missing -777, 1 frame per file, auxhist22_outname) | 1 h |
| C01 | P6 with the aerosol-aware Thompson (mp_physics 28, aer_init_opt 0: thompson_init's QNWFA / QNIFA profiles and QNWFA2D emission) | 1 h |
| RADW / RADT | P4 (WSM6) / P6 (Thompson) with do_radar_ref 1 (REFL_10CM at the history times: radar_init's bins, Rayleigh scattering of rain, snow and graupel, melting snow and graupel as Maxwell-Garnett water-ice spheroids) | 3 min, 1 h |
| KESSKF | P4 with Kessler instead of WSM6 (Kain-Fritsch rain in Kessler's split sedimentation steps) | 1 h |
| DUD | V1 with the Dudhia shortwave and RRTMG longwave (00 UTC: sunrise over the Bay of Bengal, the whole domain sunlit within the hour) | 1 h |
| RRTM | V1 with the RRTM longwave and RRTMG shortwave | 3 steps, 1 h |
| OB1 | P4 with observation nudging (obs_nudge_opt 1, synthetic OBS_DOMAIN101; OB1R: obs_ionf 4, restarted at 30 min) | 1 h |
| OB2 | OB1 with the MM5 surface schemes, no PBL nudging, scaled qv innovations, sfcfact / sfcfacr, dpsmx | 1 h |
| OB3 | OB1 with dynamic initialisation (idynin, dtramp 30 min), regime-based vertical ramps, nudgezmax | 1 h |
| OB4 | OB1 with wind nudging only, MM5 horizontal weights | 1 h |
| OB9 | P9 (MYJ surface layer, REGIME from PBLH) with observation nudging | 1 h |
| OBN | N3 with observation nudging on both domains (OBS_DOMAIN201) | 1 h |
| FD1 | P4 with grid nudging (grid_fdda 1, wrffdda from real.exe every 6 h; restart and resumed run) | 1 h |
| FD2 / FD3 | FD1 without PBL / lowest-level nudging, fgdt 3 / other coefficients, fgdt 2, fgdtzero 1 | 1 h |
| FD4 / FD5 | FD1 ending at 1 h with if_ramping 1 (dtramp_min -30 / +30) | 90 / 100 min |
| FD7 | FD1 nudging until 12 h (the 6 h analyses read during the run) | 7 h |
| FD9 | P9 (MYJ surface layer, REGIME from PBLH) with grid nudging | 1 h |
| FDN | N3 with grid nudging on both domains (wrffdda_d02) | 1 h |
| ACM1 | P4 with the ACM2 PBL over the revised MM5 surface layer (bl_pbl_physics 7; restarted at 30 min) | 1 h |
| ACM7 | P4 with ACM2 over the Pleim-Xiu surface layer (sf_sfclay_physics 7; restarted at 30 min) | 1 h |
| ACMB | ACM7 with bldt 3 | 1 h |
| ACMN | N3 with ACM2 and the Pleim-Xiu surface layer on both domains | 1 h |
| MORR | P4 with the Morrison two-moment microphysics (mp_physics 10, hail) and KF (restarted at 30 min) | 1 h |
| MORG | P4 with Morrison with graupel (morr_rimed_ice 0), no cumulus | 1 h |
| MORN | N3 with Morrison on both domains | 1 h |
| P6 | P5 with Thompson | 1 h |
| P7 | P2 with New Tiedtke | 1 h |
| P8 | P2 with Grell-Freitas-Li (deep and shallow) | 1 h |
| P9 | P1 with MYJ PBL and the Eta surface layer | 1 h |
| P3MP | P4 with P3, one ice category (mp_physics 50) and KF (restarted at 30 min) | 1 h |
| P3NC | P4 with P3 with predicted droplet number (mp_physics 51) and KF | 1 h |
| L4 | P4 with the Purdue Lin microphysics (mp_physics 2) instead of WSM6; restarted at 30 min (L4R) | 1 h |
| LINN3 | N3 with Lin on both domains; restarted at 30 min (LINN3R) | 1 h |
| D6 | P4 with WDM6 (mp_physics 16) instead of WSM6; restarted at 30 min | 1 h |
| D6H | D6 with hail_opt 1 | 1 h |
| D6C | D6 with ccn_conc 3e8 | 10 min |
| D5 | P4 with WDM5 (mp_physics 14) instead of WSM6 | 1 h |
| MYNN | P6 with the MYNN surface layer and the MYNN-EDMF PBL (icloud_bl 1) + RRTMG (radt 10 min) | 1 h |
| MYNNSF1 / MYNNSF2 | MYNN with the revised MM5 / Eta surface layer instead of the MYNN one | 1 h |
| MYNNX1 / MYNNX2 | MYNN with non-default MYNN options (X1: tkeadvect, cloudpdf 1, mixlength 2, closure 3.0, edmf_tke 1, mixqt 1, output 1, tke_budget 1, sfcflux land 2 / water 3, grav_settling 2; X2: edmf 0, cloudmix 0, cloudpdf 0, mixlength 0, closure 2.5, ess 0, mixscalars 1, sfcflux land 3 / water 4, grav_settling 1) | 1 h |
| P9BMJ | P9 with the Betts-Miller-Janjic cumulus (cu_physics 2; restarted at 30 min; cudt 5) | 1 h |
| P4BMJ | P4 with BMJ instead of Kain-Fritsch, without and with bmj_rad_feedback | 1 h |
| P4BMJFI0 | P4BMJF with icloud 0 (no cloud fraction in RRTMG) | 1 h |
| BL1 | P1 with the BouLac PBL (bl_pbl_physics 8; restarted at 30 min) | 1 h |
| BL4 | P4 with the BouLac PBL | 1 h |
| BL9 | P9 with the BouLac PBL over the Eta surface layer | 1 h |
| W5 | P4 with WSM5 (mp_physics 4) instead of WSM6; restarted at 30 min | 1 h |
| W3 | P4 with WSM3 (mp_physics 3) instead of WSM6; restarted at 30 min | 1 h |
| G3P8 | P8 with the Grell-3D cumulus (cu_physics 5, ishallow 1; restarted at 30 min) | 1 h |
| G3P4 | P4 with Grell-3D instead of Kain-Fritsch (cugd_avedx 1 and 3) | 1 h |
| V1 | tropics (Bay of Bengal), Mercator, 15 km, P4 physics | 6 h |
| V2 | Arctic (Svalbard), polar stereographic, 15 km, P4 physics (sea ice, glacier land ice) | 6 h |
| V3 | Alps, Lambert, 3 km, Thompson + MYJ + Eta + Noah-MP + RRTMG (radt 5), no cumulus | 2 h |
| Q1 | P1 with the QNSE PBL and surface layer (bl_pbl_physics 4, sf_sfclay_physics 4, mfshconv 0) | 1 h |
| Q4 | P4 with the QNSE PBL and surface layer (restarted at 30 min) | 1 h |
| Q1M | Q1 with the EDKF mass flux of the QNSE PBL (mfshconv 1; restarted at 30 min) | 1 h |
| Q4M | Q4 with the EDKF mass flux of the QNSE PBL (mfshconv 1; restarted at 30 min) | 1 h |
| U4 | P4 with the single-layer urban canopy model (sf_urban_physics 1, URBPARM.TBL) | 1 h |
| U4L | U4 with use_wudapt_lcz 1 (URBPARM_LCZ.TBL) | 1 h |
| M4 | P4 with the multi-scale Kain-Fritsch (cu_physics 11) instead of KF; restarted at 30 min | 1 h |
| M4C5 | M4 with cudt = 5 | 1 h |
| M9 | P9 (MYJ, no microphysics) with the multi-scale Kain-Fritsch | 1 h |
| M3N | N3 two-way nest with the multi-scale Kain-Fritsch on both domains | 1 h |
| T6 | P2 with Tiedtke (cu_physics 6) | 3 h |
| G2 | P2 with gravity wave drag (gwd_opt 1; ELVMAX = HGT + 3 VAR, WPS 4.6 writes none) | 3 h |
| F1 / F2 | V2 with fractional sea ice (real.exe with fractional_seaice 1), sfclayrev + YSU / Eta + MYJ | 3 h |
| D0 / D0V | WRF's default em_real namelist (physics_suite CONUS, fractional sea ice, gwd_opt 1, diff_opt 2 / km_opt 4, w_damping 0) on the P2 / V2 domains, configuration from tools/wrf2cppwrf.py | 6 h |
| SU1 / SU2 | D0V with sst_update 1 (wrflowinp from real.exe, read every 6 h); SU2: changed sea ice at the start (water/ice transitions) | 7 h / 20 min |
| MO4 | P4 with monotonic moist / scalar advection (moist_adv_opt 2, scalar_adv_opt 2) | 1 h |
| MOK4 | P4 with diff_opt 2 / km_opt 2, monotonic moist and TKE advection (moist_adv_opt 2, tke_adv_opt 2) | 1 h |
| MOMY | MYNN with monotonic moist / scalar advection (qni, qnr, qke_adv) | 1 h |
| MON3 | two-way nest N3 with monotonic moist / scalar advection on both domains | 1 h |
| WE4 | P4 with WENO moist / scalar advection (moist_adv_opt 3, scalar_adv_opt 3) | 1 h |
| WP4 | P4 with positive-definite WENO moist / scalar advection (4, 4) | 1 h |
| WM4 | P4 with WENO momentum advection (momentum_adv_opt 3) | 1 h |
| WK4 | P4 with km_opt 2, WENO moist (3) and positive-definite WENO TKE (tke_adv_opt 4) advection | 1 h |
| WMY | MYNN with positive-definite WENO moist (4) and WENO scalar (3) advection | 1 h |
| WN3 | two-way nest N3 with positive-definite WENO moist / scalar and WENO momentum advection | 1 h |
| SKV | V1 with the skin SST (sst_skin 1, without sst_update) and the deep soil temperature update (tmn_update 1; restarted at 3 h, against WRF's run restarted there) | 6 h |
| SKU | SU1 (sst_update 1, fractional sea ice) with sst_skin 1 and tmn_update 1 | 7 h |
| SKN | N3 with sst_skin 1, tmn_update 1 and lagday 5 on both domains (restarted at 30 min) | 1 h |
| N18 | P4 with NSSL 2-moment (mp_physics 18: hail, CCN, graupel / hail volume) and KF; restarted at 30 min | 1 h |
| N17 | P4 with WRF mp_physics 17 (= 18 with its defaults) | 3 steps |
| N18V | V3 (3 km, Noah-MP, no cumulus) with NSSL 2-moment (mp_physics 18) | 30 min |
| TW1 | P1 with YSU topo_wind = 1 (VAR_SSO = VAR**2); restarted at 30 min | 1 h |
| TW2 | P1 with YSU topo_wind = 2; restarted at 30 min | 1 h |
| TW4 | P4 with YSU topo_wind = 1 (VAR_SSO = VAR**2) | 1 h |
| SR1 | P4 with slope_rad = 1 and topo_shading = 1 (radt 10, through sunrise); restarted at 150 min, and at 245 min (between two radiation calls) from its own restart file | 5 h |
| SR2 | SR1 with shadlen = 100 km | 5 h |
| SR3 | P4 with slope_rad = 1 alone (radt 1) | 5 h |
| SR4 | SR1 with the Dudhia shortwave (ra_sw_physics 1) | 5 h |
| HY1 | P1 with hypsometric_opt 1 (real.exe and wrf.exe) | 1 h |
| LK1 | P4 with the CLM lake model (sf_lake_physics 1, use_lakedepth 0, lakedepth_default 50 m) | 1 h |
| LK2 / LK3 | LK1 with lakedepth_default 10 m / 0 (spval column) | 1 h |
| LKV | V2 (Svalbard, polar night) with the CLM lake model | 1 h |
| LKN | NMP1 (Noah-MP) with the CLM lake model | 1 h |
| SLAB1 / SLAB4 | P1 / P4 with the 5-layer thermal diffusion land surface (sf_surface_physics 1; inputs from real.exe) | 1 h |
| NMP1 | P1 with Noah-MP | 1 h |
| RUC4 | P4 with the RUC LSM (sf_surface_physics 3, 9 levels) instead of Noah; restarted at 30 min | 1 h |
| RUC4J | RUC4 with MYJSFC + MYJ PBL and 6 soil levels; restarted at 30 min | 1 h |
| N* (37 runs) | NMP1 with one Noah-MP option changed (dveg 1-3/5-9, opt_crs 2, opt_btr 2/3, opt_runsrf/sub 1/2/4/6/7 and 1/2, opt_sfc 2, opt_frz 2, opt_inf 2, opt_rad 1/2, opt_alb 1, opt_tbot 1, opt_stc 2/3, opt_rsf 2-4, opt_tksno 2-5, opt_compact 1, opt_scf 2, opt_wetland 1, soiltstep 180; 5 restarted at 30 min) | 1 h |
| X4 | NMP1 inputs with P4 physics (WSM6, KF, RRTMG radt 10) and Noah-MP; restarted at 30 min | 1 h |
| X4L, X4* (23 runs) | X4 with dveg 1-3/5-9, opt_crs 2, opt_btr 2/3, opt_rad 1/2, opt_rsf 2/3, opt_sfc 2, opt_runsrf/sub 1/2/4/6/7, opt_wetland 1 (X4WET1 also restarted at 3 h) | 6 h |
| X4SNF* (4 runs) | X4 with opt_snf 2-5 | 1 h |
| VB, V* (20 runs) | V3 (Alps snow and glacier) with opt_tksno 2-5, opt_compact 1, opt_scf 2, opt_gla 2, opt_alb 1, opt_stc 2/3, opt_frz 2, opt_inf 2, opt_tbot 1, opt_rsf 4, dveg 2, opt_snf 2-5; VB restarted at 15 min | 30 min |
| PX1 | P4 with the Pleim-Xiu LSM under the Pleim-Xiu surface layer and ACM2 (sf_surface_physics 7, 2 soil layers; restarted at 30 min) | 1 h |
| PX1M | PX1 with pxlsm_modis_veg 1 (restarted at 30 min) | 1 h |
| FER1 | P4 with the Ferrier-Aligo microphysics (mp_physics 5) instead of WSM6 (restarted at 30 min) | 1 h |
| FERN | NAM-like suite on P4: Ferrier-Aligo, Betts-Miller-Janjic, MYJ PBL, Eta surface layer, Noah, RRTMG (restarted at 30 min) | 1 h |
| GOD1 | P4 with the Goddard 4-ice microphysics (mp_physics 7) instead of WSM6, its effective radii in RRTMG (restarted at 30 min) | 1 h |
| GODR | GOD1 without cumulus, use_mp_re 0, do_radar_ref 1 (restarted at 30 min) | 1 h |
| GODV | V3 (3 km, Noah-MP, no cumulus) with the Goddard 4-ice microphysics (restarted at 15 min) | 30 min |
| N1 | one-way nest (both domains) | 3 parent steps |
| N2 | two-way nest (both domains) | 1 h |
| N2S1 / N2S2 | N2 with smooth_option 1 / 2 (smoothing of the fed-back fields, ht included) | 1 h |
| N3F1 / N3M | N3 with d02 land use differing at the fed-back points / with MYNN and km_opt 4, 2 | 3 parent steps |
| N3 | two-way nest with the P4 physics on both domains (physics feedback, nest ozone from the parent) | 1 h |
| NMPN3 / NMPN3R | N3 with Noah-MP on both domains (WRF with the Registry fix of the Noah-MP integer fields' nest interpolation); NMPN3R restarted at 30 min | 3 parent steps, 1 h |
| TAN3 / TAN3R | N3 with the aerosol-aware Thompson (mp_physics 28) on both domains (nest aerosols from the parent, fed back); TAN3R restarted at 30 min | 3 parent steps, 1 h |
| P3N3 / P3N3R / P3NCN3 | N3 with P3 (mp_physics 50; P3NCN3: 51) on both domains (TH_OLD / QV_OLD fed back and smoothed); P3N3R restarted at 30 min | 3 parent steps, 1 h |
| RUCN3 / RUCN3R | N3 with the RUC LSM (9 soil levels) on both domains, inputs from real.exe with RUC (RUCLSMINIT on the parent after the feedback); RUCN3R restarted at 30 min | 3 parent steps, 1 h |
| UCN3 | N3 with the single-layer UCM (sf_urban_physics 1) on both domains (urban_var_init on the parent after the feedback) | 3 parent steps, 1 h |
| LKN3 / LKN3R | N3 with the CLM lake model (sf_lake_physics 1) on both domains (lakeini on the parent after the feedback); LKN3R restarted at 30 min | 3 parent steps, 1 h |
| LKN3M | LKN3 with lake points of one domain only under the nest (the nest LAKEMASK changed at three points) | 3 parent steps, 1 h |
| NSN3 / NSN3R | N3 with the NSSL 2-moment microphysics (mp_physics 18) on both domains; NSN3R restarted at 30 min | 3 parent steps, 1 h |
| D6N3 / D6N3R / D5N3 | N3 with WDM6 / WDM5 (mp_physics 16 / 14) on both domains; D6N3R restarted at 30 min | 3 parent steps, 1 h |
| D6HN3 / D6CN3 | D6N3 with hail_opt 1 / ccn_conc 3e8 | 3 parent steps |
| TWN3 / TWN3R / TW2N3 | N3 with topo_wind 1 (VAR_SSO = VAR**2) / 2 on both domains; TWN3R restarted at 30 min | 3 parent steps, 1 h |
| SRN3 / SRN3R / TSN3 / TSN3R | N3 with slope_rad 1 / slope_rad 1 + topo_shading 1 on both domains through sunrise; *R restarted at 150 min | 3 parent steps, 5 h |
| N3T | three domains, d03 (1.67 km) inside d02 (5 km) inside d01 (15 km), two-way feedback, smooth_option 2, P4 physics on every domain: every domain bit-identical with WRF (3 steps and 1 h) | 1 h |
| MV1 | N3 with d02 moved by one parent cell at 1, 2, 20 and 40 min ((+1, 0), (0, +1), (-1, -1), (+1, -1); num_moves, WRF dmpar with one MPI rank built with preset moves): both domains (3 parent steps and 1 h) | 1 h |
| MV2 | N3 with two moves cancelled by the corral (corral_dist 39 on d02: the x part of the move at 1 min, the whole move at 2 min) | 3 parent steps |
| P4, P6, P9, N3 long runs | inputs from real.exe for 24 h / 72 h (wrfbdy every 6 h; 24-72 h from the GFS forecast through WPS), history every 3 h, CPPWRF restarted in the middle from its own wrfrst files | 24 h; 72 h (P4, P6, P9) |
| D0, P4, G2, P8, NMP1, SR1, SLAB1, N3 chains | resumed from CPPWRF's wrfrst and native restart files (SR1: native only) between the radiation, PBL and cumulus calls (radt, bldt, cudt > dt): every later wrfout frame and wrfrst file equals the straight run's, and the straight and resumed runs equal WRF's run of the same configuration (every domain) at tolerance 0 | 15-20 min |
| P4D16 | P4 with dt = 16 s and radt = 10 min on the 72 h inputs, history every hour (WRF's clock past one day: XTIME, coszen) | 30 h |
| N3D50 | N3 with d01 dt = 50 s, so a nest step of 50/3 s (WRF's clock with a fraction of a second: XTIME, julian) | 1 h |
| RSA | P4 with dt = 50 s and restart_interval = 2 min (not a multiple of dt), history every 150 s; the wrfrst files too; resumed from its wrfrst file of 150 s with restart_interval = 2 and = 0 (WRF's restart alarm of a resumed run: the first ring at the file's seconds to the next ring) | 700 s |
| OVL1 | P4 with cldovrlp 1 (RRTMG McICA random overlap) | 1 h |
| OVL3 | P4 with cldovrlp 3 (maximum overlap) | 1 h |
| OVL4I | P4 with cldovrlp 4 (exponential overlap) and idcor 1 (latitude-dependent decorrelation length) | 1 h |
| OVL5 | P4 with cldovrlp 5 (exponential-random overlap, constant decorrelation length) | 1 h |
| ICL0 | P4 with icloud 0 (no cloud fraction in RRTMG) | 1 h |
| D6O1 | P4 with diff_6th_opt 1 (sixth-order diffusion without the flux limiter) | 1 h |
| KM3 | P4 with diff_opt 2 / km_opt 3 (3-D Smagorinsky; WRF is NaN from the third step on) | 2 steps |
| KM3H | P4 with diff_opt 1 / km_opt 3 (3-D Smagorinsky Km, horizontal diffusion along the model surfaces) | 1 h |
| TKA0 | P4 with diff_opt 2 / km_opt 2 (1.5-order TKE) and tke_adv_opt 0 | 1 h |
| ADV0 | MYNN with moist_adv_opt 0 and scalar_adv_opt 0 | 1 h |
| MPDFM1 | MYNN with bl_mynn_cloudpdf -1 (subgrid clouds zeroed) | 1 h |
| MPDFM2 | MYNN with bl_mynn_cloudpdf -2 (subgrid clouds zeroed) | 1 h |
| G9F6C | N3 with the multi-scale Kain-Fritsch on d01 only and icloud = 0 (WRF: icloud 1 on both domains) | 3 steps |
| G9F2 | P4 with output_diagnostics and QVAPOR / QCLOUD added to auxhist3 by iofields_filename | 3 steps |
| TROP | WRF's tropical suite on P4 (WSM6, New Tiedtke, RRTMG, YSU, sfclayrev, Noah) | 10 min |
| CONL | WRF's CONUS suite on the two-way nest N3 (Thompson, Tiedtke, MYJ / Eta, radt 15, gwd_opt 1 on d01, fractional_seaice 1, diff_opt 2 / km_opt 4) | 20 min |
| ADCB | P4 with the adaptive time step and cudt 5 / bldt 2 | 20 min |
| ADGT | P8 (Grell-Freitas-Li) with the adaptive time step, target_cfl 1.0, cudt 5 / bldt 3 | 20 min |
| CB53 | P4 with cudt 5 and bldt 3 | 20 min |
| MYKR | MYNN with Kain-Fritsch and cu_rad_feedback, RRTMG every step | 10 min |
| MYBR | MYNN with BMJ, bmj_rad_feedback and icloud_bl 0, RRTMG every step | 10 min |
| UMYJ | P4 with the urban canopy model under MYJ / Eta | 10 min |
| RRDD | P4 in daylight (06 UTC) with RRTM LW and Dudhia SW (swrad_scat 1.5) | 10 min |
| G3N / GFN | N3 (two-way nest) with Grell-3D / Grell-Freitas-Li and cu_rad_feedback on both domains | 10 min |
| N3OW | N3 one-way (feedback 0) with the P4 physics on both domains | 10 min |
| MPRE0 | P4 with use_mp_re 0 | 10 min |
| O3G0 | P4 with o3input 0 and ghg_input 0 | 10 min |
| ISF0 | P4 with isfflx 0 | 10 min |
| ADV64 | P4 with the advection orders 6 (horizontal) and 4 (vertical) | 10 min |
| HAIL | P4 with hail_opt 1 (WSM6) and do_radar_ref 1 | 10 min |
| SFT1 | P4 with isftcflx 1 and iz0tlnd 1 | 10 min |
| LESK2 | P4 with bl_pbl_physics 0 (no PBL) and diff_opt 2 / km_opt 2 (1.5-order TKE) over the Noah LSM | 10 min |
| NMPMY | P6 in daylight (06 UTC) with Noah-MP, MYNN surface layer and MYNN-EDMF PBL, RRTMG every step | 10 min |
| NMPAC | P4 in daylight (06 UTC) with Noah-MP and the ACM2 PBL over sfclayrev | 10 min |
| NMPBL | P4 in daylight (06 UTC) with Noah-MP and the BouLac PBL over sfclayrev | 10 min |
| NMPQN | P4 in daylight (06 UTC) with Noah-MP and the QNSE surface layer and PBL (mfshconv 1) | 10 min |
| RUCL | P4 in daylight (06 UTC) with the RUC LSM (9 soil levels) and rdlai2d | 10 min |
| GS1Y | P4 with grav_settling 1 and the YSU PBL | 10 min |
| GS2J | P4 with grav_settling 2 and the MYJ PBL / Eta surface layer | 10 min |
| MX2I | P6 with diff_opt 2 / km_opt 2, diff_6th_opt 2, mix_isotropic 1 and all *_mix2_off / *_mix6_off flags | 10 min |
| MX1I | P6 with diff_opt 1 / km_opt 3, diff_6th_opt 2, mix_isotropic 1 and moist/scalar *_mix2_off / *_mix6_off | 10 min |
| MOGF | P4 with Morrison two-moment microphysics and Grell-Freitas-Li cumulus (ishallow 1) | 10 min |
| MOMK | P4 with Morrison two-moment microphysics and multi-scale Kain-Fritsch cumulus | 10 min |
| NSNT | P4 with NSSL 2-moment microphysics and New Tiedtke cumulus | 10 min |
| NSMK | P4 with NSSL 2-moment microphysics and multi-scale Kain-Fritsch cumulus | 10 min |
| SFT2 | P4 with isftcflx 2 and iz0tlnd 2 | 10 min |
| MYF10 | MYNN in daylight (06 UTC) with sf_mynn_sfcflux_land 1 and sf_mynn_sfcflux_water 0, RRTMG every step | 10 min |
| MYFW2 | MYNN in daylight (06 UTC) with sf_mynn_sfcflux_water 2, RRTMG every step | 10 min |
| L58P4 | P4 with 57 layers (e_vert 58, real.exe) | 10 min |
| L58MOGF | MOGF (Morrison, Grell-Freitas-Li) with 57 layers (e_vert 58, real.exe) | 10 min |
| L58NSMK | NSMK (NSSL 2-moment, multi-scale KF) with 57 layers (e_vert 58, real.exe) | 10 min |
| L58MYF10 | MYF10 (Thompson, MYNN, RRTMG every step; 06 UTC) with 57 layers (e_vert 58, real.exe) | 10 min |
| L58NMPBL | NMPBL (Noah-MP, BouLac; 06 UTC) with 57 layers (e_vert 58, real.exe) | 10 min |
| L58NMPAC | NMPAC (Noah-MP, ACM2; 06 UTC) with 57 layers (e_vert 58, real.exe) | 10 min |
| L58NMPQN | NMPQN (Noah-MP, QNSE + EDKF; 06 UTC) with 57 layers (e_vert 58, real.exe) | 10 min |
| L58GS2J | GS2J (MYJ, Eta surface layer, grav_settling 2) with 57 layers (e_vert 58, real.exe) | 10 min |
| L90P4 | P4 with 89 layers (e_vert 90, real.exe) | 10 min |
| L90MOGF | MOGF (Morrison, Grell-Freitas-Li) with 89 layers (e_vert 90, real.exe) | 10 min |
| L90NSMK | NSMK (NSSL 2-moment, multi-scale KF) with 89 layers (e_vert 90, real.exe) | 10 min |
| L90MYF10 | MYF10 (Thompson, MYNN, RRTMG every step; 06 UTC) with 89 layers (e_vert 90, real.exe) | 10 min |
| L90NMPBL | NMPBL (Noah-MP, BouLac; 06 UTC) with 89 layers (e_vert 90, real.exe) | 10 min |
| L90NMPAC | NMPAC (Noah-MP, ACM2; 06 UTC) with 89 layers (e_vert 90, real.exe) | 10 min |
| L90NMPQN | NMPQN (Noah-MP, QNSE + EDKF; 06 UTC) with 89 layers (e_vert 90, real.exe) | 10 min |
| L90GS2J | GS2J (MYJ, Eta surface layer, grav_settling 2) with 89 layers (e_vert 90, real.exe) | 10 min |
| YSUT0 | P4 in daylight (06 UTC) with YSU ysu_topdown_pblmix = 0 | 10 min |
| KFT3 | P4 with Kain-Fritsch kfeta_trigger = 3 (RH-dependent trigger) | 10 min |
| GFSH0 | P8 (Grell-Freitas-Li) with ishallow = 0 | 10 min |
| GFC1 | P8 (Grell-Freitas-Li) with clos_choice = 1 (Grell stability closure) | 10 min |
| GFC4 | P8 (Grell-Freitas-Li) with clos_choice = 4 (low-level vertical velocity closure) | 10 min |
| GFC7 | P8 (Grell-Freitas-Li) with clos_choice = 7 (moisture-convergence closure) | 10 min |
| GFC10 | P8 (Grell-Freitas-Li) with clos_choice = 10 (CAPE / Arakawa-Schubert closure) | 10 min |
| G3SH0 | P8 with Grell-3D (cu_physics = 5) and ishallow = 0 | 10 min |
| G3C1 | P8 with Grell-3D (cu_physics = 5) and clos_choice = 1 (Grell stability closure) | 10 min |
| G3C4 | P8 with Grell-3D (cu_physics = 5) and clos_choice = 4 (low-level vertical velocity closure) | 10 min |
| G3C7 | P8 with Grell-3D (cu_physics = 5) and clos_choice = 7 (moisture-convergence closure) | 10 min |
| G3C10 | P8 with Grell-3D (cu_physics = 5) and clos_choice = 10 (CAPE / Arakawa-Schubert closure) | 10 min |
| NTN3 | N3 (two-way nest, d02 dx 5 km < 15 km) with New Tiedtke (cu_physics = 16) on both domains | 10 min |
| THCND2 | P4 in daylight (06 UTC) with Noah opt_thcnd = 2 (McCumber-Pielke thermal conductivity) | 10 min |
| SLAB0 | P4 in daylight (06 UTC) with the 5-layer thermal diffusion (slab) LSM and ifsnow = 0 | 10 min |
| KTOFD | P4 in daylight (06 UTC) with sfclayrev kim_tofd = true (turbulent orographic form drag) | 10 min |
| DMP1 | P4 with damp_opt = 1 and dampcoef 0.01 (upper diffusive damping, cal_dampkm) | 10 min |
| TOPLID | P4 with top_lid = true (rigid-lid top boundary condition) | 10 min |
| DUDW3 | P4 in daylight (06 UTC) with WSM3 (mp_physics = 3), RRTMG LW and Dudhia SW (qi absent) | 10 min |
| AU1DT | N3s with dt = 50 s (d02 50 / 3 s), restart files every 250 s (DTBC of wrfrst_d02) | 500 s |
| AU1RS | N3s with restart_interval_s = 100 (domain 1's alarm writes every domain's files), resumed at 120 s with 120 s (d02's own alarm rings at 200 s, files at 240 and 360 s) | 6 min |
| AU1FD | FD7 with gfdda_end_h = 1 resumed from its wrfrst file of 30 min to 6 h 30 min (the auxinput10 alarm without StopTime reads the 6 h analyses) | 6 h |
| AU2N3T | N3T for 3 min with d03's history every 20 s (med_last_solve_io of a nest of a nest in domain 1's last step: the rewritten record, frames_per_outfile) | 3 min |
| M | P4 physics on 239 x 179 x 44 cells (4 x P4; WPS + real.exe), the domain of the multi-GPU timings | 10 min |
| W1 | active w_damping (dt 450 s) | 10 steps |

V1-V3, T6, G2, F1, F2, D0, D0V, SU1 and SU2 are compared in every wrfout variable over the whole run; V1-V3 start from the
global GFS of 2026-10-12 00 UTC through WPS, so the domains, projections and surface types differ from the P
cases. The Thompson, MYNN and radar reflectivity references (P6, RADW, RADT, MYNN, MYNNSF1, MYNNSF2, MYNNX1, MYNNX2, mp8, V3, D0, D0V, SU1, SU2, and the MYNN nest N3M) come from WRF built with -r8 -double-8: with -r8 alone
gfortran makes the DOUBLE PRECISION variables of Thompson and of MYNN's locals 16-byte (and the reflectivity code of
WSM6 and Thompson). N3M's first reference came from the stock -r8 build and differed for that reason; against its
WRF-4.8.0-r8d8 reference it is bit-identical.

The long runs compare every 3-hourly frame of both halves (the run stopped one step after 12 h / 36 h and the run
resumed from its wrfrst files) and the wrfrst files at the restart with WRF's uninterrupted run, every variable at
tolerance 0: 24 h for P4, P6, P9 and the two-way nest N3 (both domains), 72 h for P4, P6 and P9. N3's 72 h reference
comes from wrf.exe in 12 h parts resumed from WRF's own wrfrst files (run.segment; each part runs 3 h past its end,
since at a run's last step WRF's nest history differs in the last bits); the N3 72 h comparison is still open. The references come
from tools/gcp/gcp_wrfref.sh (real.exe inputs, run.real), the met_em files beyond 24 h from tools/gcp/gcp_wps.sh
(GFS 0.25 degree, NOAA open data; the 24 h met_em file it makes is identical to the existing one). All long-run cases
are slow (`wrf_suite.py --slow`, `tools/gcp/gcp_run.sh --slow` with long_data.tar, long72_data.tar and long72n3_data.tar
in `--data`): the 24 h ones alone made the default VM suite 65 instead of 43 minutes.

Bit identity holds for references made with gfortran 14.2 and glibc 2.41 on x86-64 (another gfortran version
vectorises other loops, e.g. in Thompson): WRF's vectorised loops and CPPWRF call the same glibc libmvec
functions. glibc's vector log and log10 (`_ZGVbN2v_log`, `_ZGVbN2v_log10`, their SSE4 variants on every CPU with
SSE4.1) take an approximate reciprocal with `rcpps`, which Intel and AMD compute differently, so WRF itself
differs between Intel and AMD EPYC (about 1e-14 after one step); the references are made on Intel. CPPWRF
computes these two as libmvec does on Intel on every x86-64 CPU (src/core/libmvec_x86.hpp: glibc's SSE4
algorithms statement by statement with Intel's rcpps from a table, src/core/libmvec_tables.hpp made by
tools/libmvec_tables.py; CMake option `CPPWRF_PORTABLE_LIBMVEC`, default ON), so its CPU result is the Intel one
on AMD too. The other libmvec functions it calls (exp, pow, sin, cos, atan) and glibc's scalar libm use no
approximate instructions (the scalar ifunc variants depend only on FMA / AVX2, which both vendors have).
The AMD mode (CMake `CPPWRF_LIBMVEC_VENDOR=amd`, default `intel`) reproduces plain WRF as it runs on AMD CPUs instead:
the same glibc algorithms (vector log / log10, the float powf and the SSE4 acos / asin / tan routines) with AMD's
rcpps / rsqrtps, on the CPU of any vendor and on the GPU (the device reads the AMD table too). Measured over all 2^32
float inputs (2026-11-27), the tested CPUs have exactly two tables: Intel (Comet Lake, Emerald Rapids, Granite
Rapids) and AMD (Zen 3 EPYC 7763, Zen 4 EPYC 9V74, Zen 5 EPYC 9V45 and Ryzen 7 9700X). On AMD, rcpps and rsqrtps of
a normal float depend on its top 12 mantissa bits (Intel: 11, and 10 with the exponent parity for rsqrtps) and scale
with the exponent as on Intel. src/core/libmvec_tables_amd.hpp comes from `tools/libmvec_tables.py --amd`, run on the
Ryzen 7 9700X. Hashed the way the hardware was fingerprinted, the emulation over all 2^32 inputs gives the AMD
fingerprint (tools/rcpps_fingerprint.cpp). Older CPUs (Zen 2 and earlier, Intel before Comet Lake) were not tested
and may have other tables. The proofs are listed under "AMD mode" in the Results.
The differential tests run WRF's objects on the test machine: their Fortran drivers link
tests/phys/libmvec_intel.cpp, whose `_ZGVbN2v_log` / `_ZGVbN2v_log10` are these Intel-equivalent functions
(on Intel identical to libmvec), so WRF's side gives Intel's bits on AMD too (with libmvec's own log / log10 it
differed on AMD EPYC by 1 ulp in KF, Noah-MP, the MYNN surface layer and the WSM6 / Thompson reflectivity).
The WRF reference runs preload the same object; it also replaces the float powf and the other SSE4 functions of
WRF's objects that take rsqrtps / rcpps, acos / asin / tan and acosf / asinf / tanf (src/core/libmvec_sse4_trig.hpp,
glibc's routines instruction by instruction with Intel's rsqrtps / rcpps; tests/unit/test_libmvec_trig.cpp). WRF
calls those six only in configurations CPPWRF does not run (map_proj 6 / polar curvature, Gaussian grids, FARMS,
urban trees).
The full CPU suite therefore runs on AMD CPUs: for every commit before it is pushed to main (tools/ci/ci_submit.sh) on GitHub-hosted runners (AMD EPYC or Intel Xeon; for 1.1.0
at 78e46c2: suite PASS 342, WRF output files 42, ideal files 14, `ctest -L diff` 32/32, ctest 33/33; for
1.2.0 at 0bc4652, in a Debian 13 container: suite PASS 386 with the 44 `cpu_sp` cases, WRF output files 42, ideal
files 14, `ctest -L diff` 32/32, ctest 35/35; for 1.2.1 at 4a57df7: suite PASS 387, WRF output files 42,
ideal files 14, `ctest -L diff` 32/32, ctest 36/36; for 1.2.2 at fbbcf57: suite PASS 423, WRF output files
42, ideal files 14, `ctest -L diff` 32/32, ctest 40/40; for 1.2.3 at c29a32d / ca4de31: suite PASS 527, WRF
output files 42, ideal files 14, `ctest -L diff` 32/32, ctest 40/40; for 1.3.0 at 318159a: suite PASS 527,
WRF output files 42, ideal files 14, `ctest -L diff` 32/32, ctest 39/40 (the generated option tables, fixed in c0de113);
for 1.4.0 at fbded83: suite PASS 531 FAIL 0 SKIP 0 at tolerance 0 against WRF, WRF output files 42, ideal files 14,
`ctest -L diff` 32/32, ctest 42/42), and
on the AMD CPU of Colab's G4 runtime (`tools/colab/colab_suite.sh --gpu G4 --any-cpu --jobs 12 --threads 4`: the CPU
suite, the output files, ideal files, differential and ctest tests); the Intel L4 runtime and the GCP VMs stay
possible. The historical CPU suite totals include the legacy `straka_wrf` RMS check at 1e-4 K. The CPU FP64 cases
against WRF real*8, including `ideal_grav2d_x`, use tolerance 0.
For 1.5.0 at `ac13ebe`, CPU CI reported suite PASS 533 FAIL 0 at tolerance 0 against WRF. CPU CI also passed
42 WRF output file checks, 14 ideal file checks, `ctest -L diff` 32/32 and CTest 44/44.
For 1.6.0 at `8e8b1fc` (run 45830990704), CPU CI reported suite PASS 567 FAIL 0 at tolerance 0 against WRF. CPU CI
also passed 43 WRF output file checks, 14 ideal file checks, `ctest -L diff` 34/34 and CTest 48/48.
The CPU result does not depend on the OpenMP thread count or on the Intel machine: P4, P6, P8, P9, MYNN,
P1 with Noah-MP and the two-way nest N3s (1 h, both domains) and em_quarter_ss (30 min) with 1, 16 and 44
threads are bit-identical to serial WRF on c3 (Sapphire Rapids) and n2 machines (`run.threads` in
tools/gcp/gcp_matrix.sh). The required build flags are in [USER_GUIDE.md](USER_GUIDE.md#required-flags-and-determinism).

Restarts reproduce an uninterrupted run bit for bit (P1, A01, A05, A05G, P7, P8, P9, NMP1, SLAB1, ACM7, MYNN, MYNNSF1, MYNNSF2, MYNNX1, MYNNX2, T1, MORR, P3MP; P1 also in FP32 on the GPU), and a run
resumed from WRF's own wrfrst files continues as WRF does (also the two-way physics nest N3, both domains).
The restart variants of tests/verify/matrix_restart_io.txt (tools/gcp/gcp_matrix.sh) write restart files in the
middle of a run and resume both models from WRF's: the wrfrst files of the straight and the resumed runs (data and
alarm attributes) and the resumed history are identical to WRF's for P1, P4 (radt 10), Kessler, Thompson, New
Tiedtke, Tiedtke, Grell-Freitas, MYJ, MYNN, Noah-MP, G2, V2, diff_opt 2 / km_opt 2, diff_6th_opt, A01, the 5-layer thermal diffusion LSM (P1), em_quarter_ss
(also diff_opt 2), SU1 across the 6 h wrflowinp and boundary update, and history intervals that are not a divisor
of the restart time (after a restart WRF's input_wrf takes the seconds to the next history time as the history
interval, which the resumed runs reproduce); the same holds for the two-way nest N3s (P4 physics, also with
Kessler, Thompson, New Tiedtke, Tiedtke, Grell-Freitas, MYJ, MYNN, diff_opt 2 / km_opt 2, A01, feedback 0), the
sibling nests N3sib and the nest in a nest N3gc. Where WRF's resumed run differs from its straight
run (sst_update, the history quirk), CPPWRF's differs in the same way.

Output files: the `wrfout_d0N` files of P1-P9, NMP1, MYNN, mp8, V1-V3, T6, G2, F1, F2, D0, D0V, SU1, HY1, R1, T1, N1, N2 and N3 (both
domains) and the `wrfrst_d0N` files of P1, P3, P4, P6, P7, P8, P9, NMP1, MYNN, mp8, N2, N3, T6, G2, F1, F2, D0, D0V and SU1 are
identical to WRF v4.8.0's. This covers
every variable, value, dimension, attribute and global attribute
(`tests/verify/run_wrf_files_test.sh`). Runs of these cases resumed from WRF's
`wrfrst` files, give the same files as WRF's resumed runs. The exceptions are values WRF leaves uninitialised:
RQCBLTEN / RQIBLTEN in runs without qc / qi, and QZ0 / USTM at fractional sea-ice points with the revised MM5
surface layer (restart fields). `cppwrf_real` output is identical to real.exe for 43 cases
([REAL.md](REAL.md)).

WRF's clock: XTIME, julian and the year come from the exact clock (n times the rational time step; a nest's is the
parent's / parent_time_step_ratio), as WRF's ESMF clock gives them. P4D16 (P4 with dt 16 s and radt 10 min on the 72 h
inputs, 30 h, every hourly frame) covers XTIME past one day (days*1440 + seconds/60; the radiation call of 27.7 h is
the first whose coszen depends on it) and N3D50 (N3 with d01 dt 50 s, a nest step of 50/3 s, 1 h) a step that is a
fraction of a second; both pass at tolerance 0 on the CPU (Colab L4, Intel) and in CUDA FP64 (L4).

CUDA FP64 is bit-identical to WRF and to the CPU build: every `cuda_dp` case of the suite passes with tolerance 0
(tests/verify/exact.py, every frame and variable of the history). For 1.1.0 the Colab G4 (RTX PRO 6000 Blackwell
Server Edition, sm_120, CUDA 13.0, 2026-11-20) ran all of them at fb158f3, which has the model code of 78e46c2: 319
cases, 18 GPU restart checks and the legacy `straka_wrf_cuda` RMS check, 338 PASS, 0 FAIL; the device glibc math proof was identical
and ctest passed 35/35 in the FP64 and the FP32 CUDA build. For 1.2.2 (fbbcf57, 2026-11-22): 337 cases, 18 GPU
restart checks and the legacy RMS check, 356 PASS, 0 FAIL. For 1.2.3 (c29a32d, 2026-11-22): 404 cases, 18 GPU
restart checks and the legacy RMS check, 422 PASS, 0 FAIL, 1 not run (its data tar was missing from the GPU data list).
For 1.3.0 (318159a, 2026-11-22): 404 cases, 18 GPU restart checks and the legacy RMS check, 423 PASS, 0 FAIL, 0 SKIP.
For 1.4.0 (`a63ed9f`, 2026-11-23), 405 cases and 18 GPU restart checks passed against WRF at tolerance 0
(423 PASS, 0 FAIL, 0 SKIP).
For 1.5.0 (`40628eb`, 2026-11-24), all 405 cases and 18 GPU restart checks passed against WRF at tolerance 0
(423 PASS, 0 FAIL, 0 SKIP).
For 1.6.0 (`8e8b1fc`, 2026-11-26/27, two Tesla T4 on Kaggle, sm_75, CUDA 13.0.88, driver 580.178.04), all 446 CUDA
FP64 checks passed against WRF real*8 at tolerance 0; the device glibc math proof was identical.
The legacy RMS check used WRF real*4 and a tolerance of 1e-4 K. The `ideal_grav2d_x` case uses tolerance 0 against
WRF real*8. Earlier subsets also ran on Colab's L4 (sm_89) and A100
(sm_80); H100 was not available. The FP64 device code
computes as WRF's gfortran real*8 build on x86-64:

- no FMA contraction (`--fmad=false` for every CUDA FP64 kernel; gfortran without -march emits none);
- glibc 2.41's libm (the FMA variants WRF's executable selects) and libmvec (SSE4 2-lane pow, exp, log, atan, sin,
  cos, log10; the lane of each call as gfortran vectorises the loop) ported to the device (src/core/glibc_math.hpp,
  CMake option `CPPWRF_CUDA_GLIBC_MATH`, default ON); tools/glibc_math_proof.cpp and tools/glibc_math_proof_cuda.cu
  prove the port equal to glibc (10^9 random inputs per function on the CPU; 10^7 per function on each GPU against
  the host, the `CPPWRF_JOB_GLIBC_PROOF` default of tools/colab/remote_job.py that the release GPU proofs ran, e.g.
  the 1.2.1 G4 proof; the tool's own default without an argument is 10^8);
- the folds gcc and gfortran make: x**2.0 with a constant exponent as x * x (`rpow2c`), functions of constants as
  constants;
- no atomics in floating-point sums; division and sqrt correctly rounded (`-prec-div`, `-prec-sqrt`).

CUDA 13.0's ptxas for sm_120 compiles an integer add of an immediate to the bits of a double register as a
floating-point add (`mov.b64; add.s64` became `DADD`); log's |x - 1| test then sent inputs near 1 to its table path.
The device code makes these adds with two 32-bit adds with carry (`glibc::detail::addk`). FP64 stepping time against
main before the FP64 bit-identity work (a862af3, CUDA's math library and FMA contraction; the work, e09fe5e to
86d8aa7: glibc's math on the device, `--fmad=false`, this work-around and the folds, measured together; 1 h, no
history; P1 / P4 / D0): L4 +7 % / +2 % / +3 %, G4 +6 % / -4 % / 0 %, A100 +5 % / +2 % / +6 %. No other measurement
of the device math's cost exists (in particular none of `CPPWRF_CUDA_GLIBC_MATH=OFF` against `ON` alone). The fast
CUDA FP32 build (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`: CUDA's math library, FMA contraction) is not affected by this. Its
relative L2 at 1 h in the 1.1.0 G4 run (fb158f3; docs/FP32_ACCURACY.md, section 1.1.0, has the values that moved
with this release's FP32 fixes):

| Case | Precision | U | W | THM | QV |
|---|---|---|---|---|---|
| R0 (dynamics) | FP32 vs WRF FP32 | 1.6e-4 | 4.9e-3 | 1.0e-6 | 2.0e-5 |
| P1 | FP32 vs WRF FP32 | 1.9e-4 | 3.9e-3 | 7.5e-7 | 4.7e-5 |
| P3 | FP32 vs WRF FP32 | 1.9e-4 | 4.0e-3 | 7.4e-7 | 4.5e-5 |
| P4 / P6 / P8 | FP32 vs WRF FP32 | 2.1e-4 to 6.3e-4 | up to 2.1e-2 | up to 9.4e-6 | up to 5.4e-4 |
| N1 (1 h) | FP32 vs WRF FP32 | 1.9e-4 (d01), 2.8e-4 (d02) | 3.6e-3 / 4.7e-3 | 6.5e-7 / 9.7e-7 | 2.0e-5 / 3.1e-5 |

On the GPU a run restarted after its first step reproduces the uninterrupted run bit for bit
(restart_<case>_fp64_cuda for P1, A01, A05, A05G, P7, P8, P9, NMP1, SLAB1, ACM7, MYNN, MYNNSF1, MYNNSF2, MYNNX1, MYNNX2, T1, MORR, P3MP), and the
wrfout / wrfrst files of a GPU run (P1, P4, MYNN, N2, also resumed from WRF's wrfrst) have WRF's variables,
dimensions, attributes, global attributes and times (run_wrf_files_test.sh with CPPWRF_FILES_NO_VALUES=1).

Ideal cases (CPPWRF's port of WRF's ideal.exe, `run.case = em_*`), CPU FP64 against WRF v4.8.0
real*8: em_hill2d_x (1 h), em_grav2d_x (Straka, 900 s), em_quarter_ss (Kessler supercell, 2 h, periodic and with open boundaries in x and y) and
em_squall2d_x / em_squall2d_y (open lateral boundaries in x / y, TKE diffusion, 10 min) are bit-identical
in every field; em_quarter_ss also with diff_opt 2 / km_opt 2 (and isfflx 0). Their wrfout files equal WRF's in every
variable and attribute (tests/verify/ideal_files_test.py).
Symmetric lateral boundaries (WRF symmetric_xs/xe/ys/ye, rigid walls) with soundings without wind are bit-identical
too, with the storm and the cold pools against the walls: em_quarter_ss on all four sides (21 x 21 cells, 1 h), the
Straka density current and em_squall2d_x (TKE) in x (40 min); in the variant matrix also x or y alone, diff_opt 2 /
km_opt 2, km_opt 3 / 4, 6th-order diffusion, h_adv_order 6, moist_adv_opt 0, em_hill2d_x and winds along the walls. A
wind across a symmetric wall is rejected: WRF keeps the wall value of the normal velocity while the sign of muu flips
there, and its solution breaks down within a minute.
On the GPU the ideal cases (also symmetric, open and diff_opt 2) are bit-identical in FP64, and em_squall2d_x in fast
FP32 is within WRF's own single/double difference (U 6.8e-5; WRF real*8 vs. WRF FP32: 8.2e-5).

Namelist variants (tools/gcp/gcp_matrix.sh, 3-minute runs from the P1, P4, P6, P8 and P9 inputs, every wrfout
variable at tolerance 0): kfeta_trigger 3, ysu_topdown_pblmix 0, icloud 0, cldovrlp 0-5 (1-5 with idcor 0 and 1; 0 also with restart files, MYNN and the N3s nest), cu_rad_feedback (Kain-Fritsch: also cudt 5, Kessler, icloud 0, cldovrlp 0, wrfrst at 30 min; Grell-Freitas with WSM6 or Kessler and RRTMG, ishallow 0 and 1, wrfrst at 30 min; Tiedtke and New Tiedtke 1 h; the N3s nest on both or one domain; 3 min and 1 h), shallowcu_forced_ra,
o3input 0, ghg_input 0, use_mp_re 0, rdmaxalb false, ifsnow 0, kim_tofd, isfflx 0, Kessler on real data (also with
Kain-Fritsch: cudt, kfeta_trigger 3, dt 30 s and 90 s, radiation off, 4.5 h with restart files),
radt / bldt / cudt > dt, Grell-Freitas clos_choice 1, 4, 10 and ishallow 0, hybrid_opt (input-file check),
diff_6th_opt 1 and 2, moist/scalar_adv_opt 0, w_damping 0 and w_crit_cfl, damp_opt 0, dampcoef / zdamp,
epssm, time_step_sound, smdiv / emdiv, c_s, km_opt 1 / 3 / 4 with diff_opt 1 (km_opt 3 also on em_quarter_ss with
diff_opt 2), diff_opt 2 / km_opt 4 (also mix_full_fields), mix_isotropic 1, PD advection with h_adv_order 6,
moist_mix2_off, the RRTM longwave with RRTMG and Dudhia shortwave (P4 at night and V1 in daylight: 3 min, 1 h, 3 h, radt 15, icloud 0, o3input 0, ghg_input 0, Kessler, Thompson, MYNN with icloud_bl 1, cu_rad_feedback with Kain-Fritsch and Grell-Freitas, wrfrst at 30 min; two-way nest N3s with both pairs and wrfrst), the Dudhia shortwave with RRTMG longwave (P4 at night and V1 in daylight: radt 1 and 15, icloud 0, swrad_scat, Kessler (warm_rain), Thompson, MYNN with icloud_bl 1, 3 min / 1 h / 3 h, wrfrst at 30 min; two-way nest N3s with wrfrst), MYNN (P6 inputs) with RRTMG, icloud_bl 0, bldt 2, WSM6, Kain-Fritsch and restart_interval 1 (the restart alarm in the first step), the MYNN PBL on the revised MM5 and Eta surface layers (P6 inputs, 3 min: without radiation, RRTMG with icloud_bl 0, bldt 2, WSM6, Kain-Fritsch, Noah-MP, isfflx 0, iz0tlnd 1, isftcflx 1, wrfrst with restart_interval 1; 1 h with RRTMG and wrfrst at 30 min; two-way nest N3s on d01 and d02), every non-default MYNN option value with a port (P6 inputs, MYNN surface layer, RRTMG: 3 min and 1 h each, wrfrst at 30 min with bl_mynn_tkeadvect, closure 3.0, grav_settling 2 and the combined X1 / X2 options, bldt 2, and the N3s two-way nest with tkeadvect, edmf 0 / closure 3.0 / mixlength 2, the MYNN surface-layer forms and grav_settling), grav_settling 1 and 2 with YSU, usemonalb and rdlai2d (together and alone, also false) on P1, P4, P9, P1 with Noah-MP, V2 (snow, sea ice, glacier) and the N3s nest (both domains), 3 min and 1 h, with wrfrst files at 30 min (P1) and 15 min (V2), and on SU1 over 6 h 20 min across the 6 h wrflowinp update of LAI and ALBBCK, open-boundary 6th-order diffusion (em_squall2d_x, em_quarter_ss open), v_adv_order 4, and surface layer + LSM without a PBL scheme (bl_pbl_physics 0, with
diff_opt 1 or diff_opt 2 / km_opt 2) are bit-identical to WRF. output_diagnostics = 1 (clwrf_output_calc: T2MIN ... RAINNCVSTD and the auxhist3 files) is bit-identical on P4 (3 min, 1 h, auxhist3 every 2 / 3 / 10 / 30 min, frames_per_auxhist3 1 with an auxhist3_outname, io_form_auxhist3 0), P1, P6 and the two-way nest N3s (10 / 5 min), with wrfrst files at 25 and 30 min and runs resumed from them (the auxhist3 alarm of WRF's restart file). The accumulation buckets and precipitation windows (bucket_mm, bucket_J, prec_acc_dt) are bit-identical on P1 (no microphysics, no radiation: WRF stops with bucket_J there and CPPWRF rejects it), P4 (also Kessler, the adaptive time step, bucket_J alone, which does nothing as in WRF, and 61 min: the buckets of the step at 1 h), P6 (also with RRTMG), P8, V1 (daytime: the SW accumulations tip) and the two-way nest N3s (prec_acc_dt 10 / 5 and 0 / 5), 3 min and 1 h, with wrfrst files at 30 min and runs resumed from them (WRF's resumed run tips the buckets at its first step, its curr_secs2 starting at 0; CPPWRF's resumed run does the same). Two-way nest N3 variants: smooth_option 0 / 1,
feedback 0, parent_time_step_ratio 2, per-domain cu_physics (cumulus off on d02), cudt, radt and bldt. New Tiedtke
(cu_physics 16, 30-minute runs) on the P1, P4 (also cudt 5), P6 and P9 inputs and on the N3s (also off on d02), N3sib
and N3gc nests, whose dx below 15 km takes the scheme's log scale factor, is bit-identical. (WRF leaves RQCBLTEN / RQIBLTEN of runs without qc / qi
and LH with isfflx 0 uninitialised; they are not compared.)

### AMD mode (`CPPWRF_LIBMVEC_VENDOR=amd`)

The AMD mode reproduces plain WRF 4.8.0 as it runs on an AMD CPU: glibc's libmvec with no Intel-equivalent preload.
Its results differ from the default (Intel) mode only through the approximate reciprocals rcpps / rsqrtps inside
glibc's vector log / log10, the float powf and the SSE4 acos / asin / tan routines. The Intel mode is unchanged:
the same tables, the same code path and the same unit-test hashes. What was checked (2026-11-27 / 28):
- Tables: `tools/libmvec_tables.py --amd` on an AMD Ryzen 7 9700X (Zen 5) checked every positive normal float.
  rcpps and rsqrtps depend only on the top 12 mantissa bits and scale with the exponent. k(t) of the log falls
  monotonically from 1024 to 512. tools/rcpps_fingerprint.cpp hashes the emulation (src/core/libmvec_sse4_trig.hpp,
  AMD tables) over all 2^32 inputs. It gives rcpps 87e0266d8c70ca83 and rsqrtps 1ed48778d4ae93ba, the fingerprint
  measured on Zen 3, Zen 4 and Zen 5 hardware. The Intel tables give the Intel fingerprint.
- Unit tests: test_libmvec and test_libmvec_trig choose the vendor's expected hashes; test_libmvec_f4 checks 8 powf
  pairs whose result differs between Intel's and AMD's rcpps against the vendor's bits (any CPU); all of them and
  test_libm_special compare against the CPU's own libmvec on a CPU of that vendor. On an AMD EPYC 7763 (Zen 3; the tables
  were dumped on Zen 5), the AMD mode equals that CPU's glibc libmvec bit for bit, and the hashes are the tests'
  AMD constants. The checks:
  - log and log10 on test_libmvec's 329747 inputs;
  - the rcpps table for the 2^23 + 1 inputs of the log;
  - powf on 8.4e6 pairs (none of them differs between the vendors' tables: the 8 vendor pairs, added after that
    run, are what tells the tables apart);
  - acos, asin and tan on 2.7e6 inputs;
  - acosf, asinf and tanf on all 2^32 inputs;
  - rcpps and rsqrtps emulated for all 2^32 inputs.
  The run also hashed that CPU's own rcpps / rsqrtps over all 2^32 inputs and got the AMD fingerprint. The Intel
  mode passes there and on the Intel workstation with its old hashes. On the Intel workstation, the AMD-mode log /
  log10 hash to the AMD values too.
- GPU: tools/libmvec_proof_cuda.cu checks the device's log / log10 / powf against the host's and against the vendor's
  hashes. It has not been compiled or run yet (no GPU slot).
- Whole model, CPU FP64, tolerance 0, on an AMD EPYC 7763 GitHub runner (wrfref run 46126565475). Plain WRF 4.8.0
  (no preload, the runner's glibc 2.41 libmvec) made the references there. Earlier, wrfref run 46039610661 made the
  same references on an EPYC 9V45 (assets `amdmode-plain-3`). Every WRF frame and variable was compared:
  - The AMD mode is bit-identical to plain WRF for P4 (Kain-Fritsch, WSM6), NMP1 (Noah-MP) and MYNN (MYNN surface
    layer and PBL), 3 minutes and 1 h each. RQCBLTEN and RQIBLTEN are not counted: WRF leaves them uninitialised.
  - The Intel mode differs from the same references in all six (U by 1e-12 after one step, up to 0.15 m/s at 10 min
    in P4).
  - The AMD mode differs from the suite's Intel-made P4 and NMP1 references.
  - RADW and RADT (WSM6 / Thompson reflectivity, log10) were not compared. The suite's namelist check expects
    their reference directories to hold the inputs (real.dir), and the proof's references took them from P4 / P6.
- Not tested: AMD CPUs before Zen 3 and Intel CPUs before Comet Lake (their tables may differ), the reflectivity
  cases RADW / RADT, the CUDA FP64 whole-model comparison against the plain-AMD WRF references, the HIP builds and
  the differential tests in AMD mode.

### FP32 against WRF real*4

The CPU FP32 build (`-DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=OFF`) is bit-identical to stock WRF v4.8.0 real*4 (gfortran 14.2, glibc 2.41,
the default real*4 build) on 38 configurations: P1, P2, P3, P4, P9, NMP1 (Noah-MP), P6 (Thompson), MYNN, C01
(aerosol-aware Thompson), D6 (WDM6), D5 (WDM5), L4 (Lin), MORR and MORG (Morrison with hail / graupel), G2 (GWDO), the nests N1
(one-way) and N3 (two-way, P4 physics), MON3 (monotonic advection on N3), KESSKF (Kessler), ACM7 (ACM2 + Pleim-Xiu),
Q4 (QNSE), T6 (Tiedtke), P7 (New Tiedtke), DUD4 (Dudhia shortwave), SLAB1 (5-layer slab LSM) and the moving nests MV1
(prescribed moves), VX1 (vortex following) and the two-way nests with Lin (LINN3), WDM6 (D6N3), WDM5 (D5N3), the
aerosol-aware Thompson (TAN3), Noah-MP (NMPN3), P3 (P3N3), NSSL (NSN3) and RUC (RUCN3), and on one domain RUC4 (RUC LSM),
N18 (NSSL 2-moment) and P3MP (P3), these restarted at 30 min from their own wrfrst files (LINN3R, D6N3R, TAN3R,
NMPN3R, P3N3R, NSN3R, RUCN3R, RUC4, N18, P3MP; the wrfrst files identical to WRF real*4's, but RUC4's TSNAV: WRF's
uninitialised ILNB, src/phys/lsm_ruc/ruc.hpp). The 83 `cpu_sp` cases run each of them for 1 h and 34 of them also for
3 minutes or 3 parent steps with history every step (every minute on the nests of N3 and MON3), every variable of the WRF
real*4 history at tolerance 0. The default CUDA FP32 build (`-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF`,
`CPPWRF_CUDA_FP32_IDENTITY=ON` by default: no FMA contraction, glibc 2.41's float functions on the device) gives the
same bits on the GPU: the `cuda_sp_id` cases passed on an RTX 2060 (sm_75) and on a Colab G4 (sm_120) (44 cases
for v1.5.0), and all 48 on two Tesla T4 on Kaggle (sm_75) for v1.6.0. The FP32
executables define glibc 2.41's float functions themselves (src/core/glibc_mathf_host.cpp), so binaries built on Ubuntu
24.04 (glibc 2.39) pass these cases too. The opt-in fast CUDA FP32 build (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) is compared
by relative L2 (above and docs/FP32_ACCURACY.md). In the [v1.3.0 paper benchmark](#performance), the identity build
takes 2.1 to 18.0 % longer in steady stepping than the fast build (identity time / fast time - 1). docs/FP32_IDENTITY.md
has the method, the case table, the proofs of the ported functions, the cost and what is not identical yet (moving
nests, more than two domains, restarts, configurations without a WRF real*4 reference, other compilers for WRF).
The moving nests MV1 and VX1 (the `cpu_sp` cases real_mv1_fp32_cpu* and real_vx1_fp32_cpu*) are identical to WRF
real*4's dmpar runs with preset moves and with vortex following on the CPU; their `cuda_sp_id` twins are among the 48
cases of the v1.6.0 Kaggle proof.

### Verification coverage

Option values that CPPWRF accepts and whose code paths are checked at model level against WRF (the coverage audit of
2026-11, closed in tests/verify/cases/69_coverage.py): RRTMG `cldovrlp` 1, 3, 4, 5 and `idcor` 1, `icloud` 0,
`diff_6th_opt` 1, `km_opt` 3 (with `diff_opt` 1 for 1 h; with `diff_opt` 2 two steps, after which WRF itself is NaN
on the 15 km test domain), `tke_adv_opt` 0, `moist_adv_opt` / `scalar_adv_opt` 0 and `bl_mynn_cloudpdf` -1 / -2, each
CPU and CUDA FP64 at tolerance 0. WRF's MYNN defaults (`bl_mynn_edmf` 1, `bl_mynn_edmf_mom` 1, `bl_mynn_mixlength` 1,
`bl_mynn_cloudmix` 1, `bl_mynn_cloudpdf` 2, `bl_mynn_closure` 2.6) are what the MYNN, MYNNSF1 and MYNNSF2 cases run
(their WRF namelists leave them at the Registry defaults); MYNNX1 / MYNNX2 run the other values with a port.
`moist_adv_opt` / `scalar_adv_opt` / `tke_adv_opt` 2 (monotonic, advect_scalar_mono), 3 (WENO) and 4 (positive-definite
WENO), and `momentum_adv_opt` 3 (WENO, advect_weno_u / _v / _w) are verified at model level (tests/verify/cases/46_advection.py:
MO4, MOK4, MOMY, MON3, WE4, WP4, WM4, WK4, WMY, WN3, 3 min and 1 h at tolerance 0) and column by column against WRF's
advection routines (tests/dyn/advection). The WENO references come from WRF built with -r8 -double-8: in the plain -r8
build the WENO routines' DOUBLE PRECISION locals are real*16. Monotonic advection needs h_sca_adv_order 5 and
v_sca_adv_order 3 (WRF stops with other orders).

Order and initialisation: every CPU FP64 suite configuration, including the 56 whose inputs the audit did not have,
gives the same bytes over 3 steps in the normal OpenMP run, serially with every launch's points in reversed order,
serially with i outermost, and in a build with `-ftrivial-auto-var-init=pattern -fsanitize=bounds` (no bounds
report). GPU: NVIDIA compute-sanitizer memcheck, initcheck, synccheck and racecheck report no error or hazard on
CUDA FP64 and FP32 builds (one step each) of P4 (with and without CUDA graphs), MYNN-EDMF, Thompson, Morrison, RRTMG
with cldovrlp 5, the two-way nest N3, P4 on 2x2 tiles and em_quarter_ss (racecheck of the FP32 2x2 tiled run did
not finish within 40 min and reported nothing up to then).

Not reached at model level: the option values of "Not yet implemented" below, and the GPU-only code paths of
schemes that no suite case runs on the GPU.

## Performance

The v1.3.0 paper benchmark (CPPWRF commit `9f9bb77`) ran WRF v4.8.0 and CPPWRF on a Google Colab G4 with an AMD
EPYC 9B45 (24 cores, 48 hardware threads) and an NVIDIA RTX PRO 6000 Blackwell. Each case ran for 6 to 24 h. WRF uses
its stock GNU real*4 and real*8 builds and the fastest of eight screened MPI or MPI + OpenMP layouts for each case
and precision. The CPU FP64 column uses the selected thread count for each case.

The table gives steady stepping seconds per simulated hour with history off from the unrounded `step_s` medians in
the benchmark's `runs.csv` and `summary.json`.

| Case | WRF real*4 | WRF real*8 | CPPWRF GPU FP32 (fast) | CPPWRF GPU FP64 | CPPWRF CPU FP64 |
|---|---|---|---|---|---|
| C1: P4, radt 15 min | 2.90 | 4.36 | 0.46 | 1.54 | 5.49 |
| C2: L (359 x 269 x 44), radt 15 min | 28.60 | 50.38 | 2.78 | 9.16 | 49.83 |
| C3: MORR, radt 1 min | 11.77 | 14.43 | 1.61 | 5.00 | 11.99 |
| C4: N3 | 30.00 | 39.63 | 3.32 | 9.78 | 36.05 |

Across the four cases, the steady stepping medians give speed-ups over WRF real*4 of 6.33x to 10.28x for fast GPU
FP32 and 5.36x to 10.07x for identity GPU FP32. GPU FP64 runs 2.83x to 5.50x faster than WRF real*8.

The earlier `c9c95c5` benchmark (2026-11-16, docs/PERF.md) also measured these 1 h cases with history off, before
RRTMG computed in single precision in CUDA FP32 builds. `tools/bench/colab_bench.sh` reproduces that benchmark.

| Case | WRF real*4 | WRF real*8 | CPPWRF GPU FP32 (fast) | CPPWRF GPU FP64 | CPPWRF CPU FP64 (48 threads) |
|---|---|---|---|---|---|
| R1 | 0.84 | 1.99 | 0.11 | 0.44 | 4.69 |
| P4 | 7.46 | 10.71 | 1.47 | 2.35 | 11.40 |

No new benchmark was run for 1.1.0 or 1.2.0 (docs/PERF.md says what was and was not measured again; 1.2.0's GPU
changes left the G4's 1 h stepping times within a second, docs/RELEASE_NOTES.md).

Agreement in the five `c9c95c5` cases:
- The CPU FP64 output is bit-identical to the suite's WRF real*8 references for P4 and N3 (both domains).
- The GPU FP64 output is bit-identical to the CPU FP64 output in all five cases.
- With this CPU's own libmvec log (`CPPWRF_PORTABLE_LIBMVEC=OFF`), the CPU FP64 output is bit-identical over the
  hour to WRF real*8 built and run on the runtime in one process, for R1, P4 and L.

WRF run with MPI ranks differs from its own one-process run, so exact comparisons use one-process WRF.

The NetCDF-4 history and restart files are compressed on host threads (the same bytes as HDF5's own filter): with a
frame every 10 minutes and a restart file, L's hour takes 13 s in GPU FP32 and 33 s in FP64 (58 s and 123 s with
serial compression). Wall times, GPU memory and the details are in docs/PERF.md.

## Not yet implemented

nwp_diagnostics, p_lev_diags / z_lev_diags and the tslist time series in the FP32 build (no real*4 reference), Lin (mp_physics 2) with do_radar_ref 1, nwp_diagnostics, progn 1, MYNN or ACM2, in the ideal cases, Milbrandt-Yau (mp_physics 9), Ferrier-Aligo with the advected rime factor (15), the old Eta Ferrier (95), Ferrier-Aligo (5) on nests, in FP32, with the adaptive time step, do_radar_ref 1 / nwp_diagnostics, RRTMG with icloud 0 or in the ideal cases, Goddard 4-ice (7) on nests, in FP32, with the adaptive time step, nwp_diagnostics, radiation other than RRTMG LW and SW, the WRF-Chem coupling or in the ideal cases, the legacy Goddard 3-ice scheme (97), WSM7 (24), WDM7 (26), WSM6R (106), WSM3 / WSM5 / WDM5 / WDM6 with do_radar_ref 1, in the ideal cases, KF-CuP (cu_physics 10), Grell-Devenyi (93), the old Kain-Fritsch (99), multi-scale Kain-Fritsch with aercu_opt > 0 or kf_edrates 1, Shin-Hong (bl_pbl_physics 11), shcu_physics, the QNSE surface layer with fractional_seaice = 1, BEP and BEP+BEM (sf_urban_physics 2, 3), the single-layer urban model with a land surface model other than Noah, on nests in FP32 or with use_wudapt_lcz, or with a restart, the lake model (sf_lake_physics = 1) with a land surface model other than Noah / Noah-MP, on nests, with the adaptive time step, sst_update, sst_skin or fractional_seaice, on LAKEFLAG = 0 input or with WRF's lake depth (LAKE_DEPTH_FLAG = 1 and use_lakedepth = 1), CLM and SSiB (sf_surface_physics 5, 8), the RUC LSM with mosaic_lu / mosaic_soil, fractional_seaice, sst_update, the MYNN surface layer or cppwrf_real input, CAM radiation (ra_lw_physics / ra_sw_physics 3), NSSL other than mp_physics 18 / 17 with the default nssl_* options (19, 21, 22, nssl_3moment, nssl_hail_on 0, non-default nssl_cccn ... nssl_icdxhl, nssl_ssat_output, &nssl_mp_params, nests, the ideal cases, a domain decomposition in x), P3 with two ice categories (52) or three-moment ice (53), P3 in ideal cases or with do_radar_ref 1 (REFD_MAX), Morrison with aerosols (mp_physics 40), Morrison's prognostic droplet number (progn 1) and its 10 cm reflectivity (do_radar_ref 1 with mp_physics 10), cumulus, radiation or PBL physics without both a surface layer and a land surface model (wrf.exe runs them), the Dudhia shortwave with cu_rad_feedback and Grell-Freitas (wrf.exe writes NaN cloud fractions there), the Pleim-Xiu LSM with soil nudging (pxlsm_soil_nudge 1), on nests, in FP32, with fractional_seaice, sst_update, sst_skin, tmn_update, urban or lake physics, without the Pleim-Xiu surface layer and ACM2 or from cppwrf_real input, the Pleim-Xiu surface layer without ACM2 or without Noah / the Pleim-Xiu LSM or with fractional_seaice = 1, sf_sfclay_physics 91, km_opt 5, the MYNN PBL with fractional_seaice = 1, the MYNN options bl_mynn_edmf 2, bl_mynn_edmf_dd, bl_mynn_mixnumcon, bl_mynn_mixaerosols 0, bl_mynn_output 2, other bl_mynn_closure values and the GFS surface-layer forms (sf_mynn_sfcflux_land 4, sf_mynn_sfcflux_water 5), the Noah-MP options that need input fields (opt_soil 2-4 / opt_pedo, opt_crop, opt_irr / opt_irrm, opt_tdrn, opt_wetland 2, opt_runsrf / opt_runsub 5), the dynamic VIC runoff (opt_runsrf / opt_runsub 8, opt_infdv: WRF 4.8.0 reads an uninitialised local) and SNICAR (opt_alb 3), sst_skin and tmn_update with land surface models other than Noah, the adaptive time step with nests, sst_update, sst_skin, tmn_update, grid_fdda or ideal cases, spectral nudging (grid_fdda = 2) in the FP64 builds, on nests or with tiles / MPI ranks,
surface analysis nudging (grid_sfdda, needs OBSGRID's wrfsfdda_d0N), observation nudging (obs_nudge_opt) on grids other than Lambert conformal, with tiles or MPI ranks, the adaptive time step, a native CPPWRF restart file or obs_nudge_pstr = 1, time_to_move with prescribed moves, prescribed moves of a nest of a nest, of a nest with nests or siblings, with the adaptive time step, in a decomposed run (tiles, MPI ranks) or in a resumed run (the row Moving nests above has what is ported), ndown.exe (one-way nesting from a parent run's wrfout), I/O forms other than NetCDF
(io_form 2) and auxiliary history / input streams other than sst_update's wrflowinp and grid_fdda's wrffdda (WRF writes none by default),
and runs on several nodes or more than two GPUs (docs/MPI.md, section 7). Options without a port are rejected by `tools/wrf2cppwrf.py` and by the model with an
error; docs/USER_GUIDE.md, "Rejected Options and Why", lists each with its reason. Noah-MP with nests: the FP64 references come from WRF 4.8.0 -r8 with
the Registry fix of the Noah-MP integer fields' nest interpolation (stock -r8 aborts at the nest's start with heap
corruption); the FP32 build matches stock WRF real*4, which passes those integer fields through the same REAL arguments
without an overrun (with opt_crop = opt_irr = 0; with crops or irrigation the FP32 build refuses Noah-MP nests).

Restart and input limits that remain (each refused with an error):
- the single-layer urban model resumed from any restart file (WRF's urban_var_init on a restart is not ported);
- CPPWRF's own restart files (`restart_<step>.nc`) with nests, the adaptive time step or `tmn_update`: resume from
  the run's wrfrst files;
- two-way nest feedback with Noah and the NLCD40 land use (phy_init after the feedback);
- the debug dump `CPPWRF_VM_DUMP` with `run.tiles` or MPI ranks.

`CPPWRF_KTIME=1` with `run.tiles` on one GPU synchronises the whole device around each launch: a tile's kernel times
include the other tiles' kernels running at the same time (use it without tiles for kernel timings).
