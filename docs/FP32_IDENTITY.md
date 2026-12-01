# CPPWRF CPU FP32 identity with WRF real*4

The CPU FP32 and default CUDA FP32 identity builds match WRF v4.8.0 default real*4 (gfortran 14.2, glibc 2.41, one process)
at tolerance 0 for the verified cases listed here. Spectral nudging has both serial and one-rank dmpar
references. See [STATUS.md](STATUS.md) for FP64 and [FP32_ACCURACY.md](FP32_ACCURACY.md) for fast CUDA FP32.

## What is identical

| Case | Physics | Reference | Compared | Result |
|---|---|---|---|---|
| `real_p1_fp32_cpu` | P1: revised MM5 surface layer, Noah, YSU, no microphysics / cumulus / radiation | WRF real*4 run_P1/steps (3 minutes, history every step) | 4 frames x 175 variables | identical |
| `real_p1_fp32_cpu_1h` | P1 | WRF real*4 run_P1 (1 h) | 13 variables at 1 h | identical |
| `real_p9_fp32_cpu_1h` | P9: Eta surface layer, Noah, MYJ | WRF real*4 run_P9 (1 h) | 13 variables at 1 h | identical |
| `real_p2_fp32_cpu_1h` | P2: P1 + Kain-Fritsch | WRF real*4 run_P2 (1 h) | 13 variables at 1 h | identical |
| `real_p3_fp32_cpu_1h` | P3: P1 + RRTMG LW/SW (radt 1 min) | WRF real*4 run_P3 (1 h) | 13 variables at 1 h | identical |
| `real_p4_fp32_cpu` | P4: P1 + Kain-Fritsch + WSM6 + RRTMG LW/SW (radt 1 min, clouds, WSM6 effective radii), diff_opt 1 / km_opt 4 | WRF real*4 run_P4_cpu_sp/steps (3 minutes, history every step) | 4 frames x 197 variables | identical |
| `real_p4_fp32_cpu_1h` | P4 | WRF real*4 run_P4_cpu_sp (1 h, history every 10 minutes) | 7 frames x 219 variables | identical |
| `real_nmp1_fp32_cpu_1h` | NMP1: Noah-MP | WRF real*4 run_NMP1 (1 h) | 13 variables at 1 h | identical |
| `real_p6_fp32_cpu` | P6: P1 + Thompson (mp_physics 8) | WRF real*4 run_P6_cpu_sp/steps (3 minutes, history every step) | 4 frames x 167 variables | identical |
| `real_p6_fp32_cpu_1h` | P6 | WRF real*4 run_P6_cpu_sp (1 h, history at 0 and 1 h) | 2 frames x 167 variables | identical |
| `real_mynn_fp32_cpu` | MYNN: P6 with the MYNN surface layer and the MYNN-EDMF PBL (icloud_bl 1) + RRTMG LW/SW (radt 10 min) | WRF real*4 run_MYNN_cpu_sp/steps (3 minutes, history every step) | 4 frames x 217 variables | identical |
| `real_mynn_fp32_cpu_1h` | MYNN | WRF real*4 run_MYNN_cpu_sp (1 h, history every 10 minutes) | 7 frames x 217 variables | identical |
| `real_c01_fp32_cpu` | C01: P6 with the aerosol-aware Thompson (mp_physics 28, aer_init_opt 0: thompson_init's QNWFA / QNIFA profiles and QNWFA2D) | WRF real*4 run_C01_cpu_sp/steps (3 minutes, history every step) | 4 frames x 174 variables | identical |
| `real_c01_fp32_cpu_1h` | C01 | WRF real*4 run_C01_cpu_sp (1 h, history every 10 minutes) | 7 frames x 174 variables | identical |
| `real_p4d6_fp32_cpu` | D6: P4 with WDM6 (mp_physics 16; CCN from ccn_conc) | WRF real*4 run_D6_cpu_sp/steps (3 minutes, history every step) | 4 frames x 200 variables | identical |
| `real_p4d6_fp32_cpu_1h` | D6 | WRF real*4 run_D6_cpu_sp (1 h, history every 10 minutes) | 7 frames x 222 variables | identical |
| `real_p4d5_fp32_cpu` | D5: P4 with WDM5 (mp_physics 14) | WRF real*4 run_D5_cpu_sp/steps | 4 frames x 199 variables | identical |
| `real_p4d5_fp32_cpu_1h` | D5 | WRF real*4 run_D5_cpu_sp (1 h) | 7 frames x 221 variables | identical |
| `real_morr_fp32_cpu` | MORR: P4 with Morrison (mp_physics 10, hail) | WRF real*4 run_MORR_cpu_sp/steps | 4 frames x 201 variables | identical |
| `real_morr_fp32_cpu_1h` | MORR | WRF real*4 run_MORR_cpu_sp (1 h) | 7 frames x 223 variables | identical |
| `real_morg_fp32_cpu` | MORG: P4 with Morrison (graupel, morr_rimed_ice 0), no cumulus | WRF real*4 run_MORG_cpu_sp/steps | 4 frames x 201 variables | identical |
| `real_morg_fp32_cpu_1h` | MORG | WRF real*4 run_MORG_cpu_sp (1 h) | 7 frames x 219 variables | identical |
| `real_g2_fp32_cpu` | G2: P2 with the gravity wave drag (gwd_opt 1) | WRF real*4 run_G2_cpu_sp/steps | 4 frames x 174 variables | identical |
| `real_g2_fp32_cpu_1h` | G2 | WRF real*4 run_G2_cpu_sp (1 h) | 7 frames x 196 variables | identical |
| `real_n1_fp32_cpu` | N1: one-way nest (d02 5 km, ratio 3), no physics | WRF real*4 run_N1_cpu_sp/steps (3 minutes, history every d01 and d02 step) | 14 frames x 318 variables (both domains) | identical |
| `real_n1_fp32_cpu_1h` | N1 | WRF real*4 run_N1_cpu_sp (1 h, history every 10 minutes) | 14 frames x 318 variables | identical |
| `real_n3_fp32_cpu` | N3: two-way nest (feedback, smooth_option 2) with the P4 physics on both domains | WRF real*4 run_N3_cpu_sp/steps (3 minutes, history every minute) | 8 frames x 394 variables | identical |
| `real_n3_fp32_cpu_1h` | N3 | WRF real*4 run_N3_cpu_sp (1 h) | 14 frames x 394 variables | identical |
| `real_mon3_fp32_cpu` | MON3: N3 with monotonic moist and scalar advection (moist_adv_opt / scalar_adv_opt 2) | WRF real*4 run_MON3_cpu_sp/steps | 8 frames x 394 variables | identical |
| `real_mon3_fp32_cpu_1h` | MON3 | WRF real*4 run_MON3_cpu_sp (1 h) | 14 frames x 394 variables | identical |
| `real_linn3_fp32_cpu` | LINN3: N3 with Lin (mp_physics 2) on both domains | WRF real*4 run_LINN3_r4/steps (3 parent steps, history every parent step) | 8 frames x 394 variables | identical |
| `real_linn3_fp32_cpu_1h` | LINN3 | WRF real*4 run_LINN3_r4 (1 h) | 14 frames x 394 variables | identical |
| `real_linn3r_fp32_cpu_1h` | LINN3R: LINN3 restarted at 30 min from its own wrfrst files | WRF real*4 run_LINN3_r4 (1 h, wrfrst at 30 min) | 14 frames x 394 variables, and the wrfrst files at 30 min | identical |
| `real_d6n3_fp32_cpu` | D6N3: N3 with WDM6 (mp_physics 16) on both domains | WRF real*4 run_D6N3_r4/steps (3 parent steps, history every parent step) | 8 frames x 400 variables | identical |
| `real_d6n3_fp32_cpu_1h` | D6N3 | WRF real*4 run_D6N3_r4 (1 h) | 14 frames x 400 variables | identical |
| `real_d6n3r_fp32_cpu_1h` | D6N3R: D6N3 restarted at 30 min from its own wrfrst files | WRF real*4 run_D6N3_r4 (1 h, wrfrst at 30 min) | 14 frames x 400 variables, and the wrfrst files at 30 min | identical |
| `real_d5n3_fp32_cpu` | D5N3: N3 with WDM5 (mp_physics 14) on both domains | WRF real*4 run_D5N3_r4/steps (3 parent steps, history every parent step) | 8 frames x 398 variables | identical |
| `real_d5n3_fp32_cpu_1h` | D5N3 | WRF real*4 run_D5N3_r4 (1 h) | 14 frames x 398 variables | identical |
| `real_tan3_fp32_cpu` | TAN3: N3 with the aerosol-aware Thompson (mp_physics 28) on both domains | WRF real*4 run_TAN3_r4/steps (3 parent steps, history every parent step) | 8 frames x 412 variables | identical |
| `real_tan3_fp32_cpu_1h` | TAN3 | WRF real*4 run_TAN3_r4 (1 h) | 14 frames x 412 variables | identical |
| `real_tan3r_fp32_cpu_1h` | TAN3R: TAN3 restarted at 30 min from its own wrfrst files | WRF real*4 run_TAN3_r4 (1 h, wrfrst at 30 min) | 14 frames x 412 variables, and the wrfrst files at 30 min | identical |
| `real_nmpn3_fp32_cpu` | NMPN3: N3 with Noah-MP (sf_surface_physics 4) on both domains | WRF real*4 run_NMPN3_r4/steps (3 parent steps, history every parent step) | 8 frames x 556 variables | identical |
| `real_nmpn3_fp32_cpu_1h` | NMPN3 | WRF real*4 run_NMPN3_r4 (1 h) | 14 frames x 556 variables | identical |
| `real_nmpn3r_fp32_cpu_1h` | NMPN3R: NMPN3 restarted at 30 min from its own wrfrst files | WRF real*4 run_NMPN3_r4 (1 h, wrfrst at 30 min) | 14 frames x 556 variables, and the wrfrst files at 30 min | identical |
| `real_ruc4_fp32_cpu` | RUC4: P4 with the RUC LSM (sf_surface_physics 3, 9 levels) | WRF real*4 run_RUC4_r4/steps | 4 frames x 222 variables | identical |
| `real_ruc4_fp32_cpu_1h` | RUC4 | WRF real*4 run_RUC4_r4 (1 h) | 7 frames x 222 variables | identical |
| `real_ruc4_fp32_cpu_1h_rst` | RUC4 restarted at 30 min from its own wrfrst file | WRF real*4 run_RUC4_r4 (1 h, wrfrst at 30 min) | 7 frames x 222 variables, and 649 of the 650 wrfrst variables (TSNAV waived: WRF's uninitialised ILNB) | identical |
| `real_p4n18_fp32_cpu` | N18: P4 with NSSL 2-moment (mp_physics 18) | WRF real*4 run_N18_r4/steps | 4 frames x 231 variables | identical |
| `real_p4n18_fp32_cpu_1h` | N18 | WRF real*4 run_N18_r4 (1 h) | 7 frames x 231 variables | identical |
| `real_p4n18_fp32_cpu_1h_rst` | N18 restarted at 30 min from its own wrfrst file | WRF real*4 run_N18_r4 (1 h, wrfrst at 30 min) | 7 frames x 231 variables, and the wrfrst file (656 variables) | identical |
| `real_p3mp_fp32_cpu` | P3MP: P4 with P3 (mp_physics 50) | WRF real*4 run_P3MP_r4/steps | 4 frames x 225 variables | identical |
| `real_p3mp_fp32_cpu_1h` | P3MP | WRF real*4 run_P3MP_r4 (1 h) | 7 frames x 225 variables | identical |
| `real_p3mp_fp32_cpu_1h_rst` | P3MP restarted at 30 min from its own wrfrst file | WRF real*4 run_P3MP_r4 (1 h, wrfrst at 30 min) | 7 frames x 225 variables, and the wrfrst file (648 variables) | identical |
| `real_rucn3_fp32_cpu` | RUCN3: N3 with the RUC LSM on both domains | WRF real*4 run_RUCN3_r4/steps (3 parent steps, history every parent step) | 8 frames x 400 variables | identical |
| `real_rucn3_fp32_cpu_1h` | RUCN3 | WRF real*4 run_RUCN3_r4 (1 h) | 14 frames x 400 variables | identical |
| `real_rucn3r_fp32_cpu_1h` | RUCN3R: RUCN3 restarted at 30 min from its own wrfrst files | WRF real*4 run_RUCN3_r4 (1 h, wrfrst at 30 min) | 14 frames x 400 variables, and the wrfrst files at 30 min | identical |
| `real_nsn3_fp32_cpu` | NSN3: N3 with NSSL 2-moment (mp_physics 18) on both domains | WRF real*4 run_NSN3_r4/steps (3 parent steps, history every parent step) | 8 frames x 418 variables | identical |
| `real_nsn3_fp32_cpu_1h` | NSN3 | WRF real*4 run_NSN3_r4 (1 h) | 14 frames x 418 variables | identical |
| `real_nsn3r_fp32_cpu_1h` | NSN3R: NSN3 restarted at 30 min from its own wrfrst files | WRF real*4 run_NSN3_r4 (1 h, wrfrst at 30 min) | 14 frames x 418 variables, and the wrfrst files at 30 min | identical |
| `real_p3n3_fp32_cpu` | P3N3: N3 with P3 (mp_physics 50) on both domains | WRF real*4 run_P3N3_r4/steps (3 parent steps, history every parent step) | 8 frames x 406 variables | identical |
| `real_p3n3_fp32_cpu_1h` | P3N3 | WRF real*4 run_P3N3_r4 (1 h) | 14 frames x 406 variables | identical |
| `real_p3n3r_fp32_cpu_1h` | P3N3R: P3N3 restarted at 30 min from its own wrfrst files | WRF real*4 run_P3N3_r4 (1 h, wrfrst at 30 min) | 14 frames x 406 variables, and the wrfrst files at 30 min | identical |
| `real_lk1_fp32_cpu` | LK1: P4 with the CLM lake model (sf_lake_physics 1, use_lakedepth 0) | WRF real*4 run_LK1_r4/steps | 4 frames x 241 variables | identical |
| `real_lk1_fp32_cpu_1h` | LK1 | WRF real*4 run_LK1_r4 (1 h) | 7 frames x 241 variables | identical |
| `real_lk1_fp32_cpu_1h_rst` | LK1 restarted at 30 min from its own wrfrst file | WRF real*4 run_LK1_r4 (1 h, wrfrst at 30 min) | 7 frames x 241 variables, and the wrfrst file (667 variables) | identical |
| `real_p4u_fp32_cpu` | U4: P4 with the single-layer UCM (sf_urban_physics 1, URBPARM.TBL) | WRF real*4 run_U4_r4/steps | 4 frames x 219 variables | identical |
| `real_p4u_fp32_cpu_1h` | U4 | WRF real*4 run_U4_r4 (1 h) | 7 frames x 219 variables | identical |
| `real_lkn3_fp32_cpu` | LKN3: N3 with the lake model on both domains | WRF real*4 run_LKN3_r4/steps (3 parent steps, history every parent step) | 8 frames x 438 variables | identical |
| `real_lkn3_fp32_cpu_1h` | LKN3 | WRF real*4 run_LKN3_r4 (1 h) | 14 frames x 438 variables | identical |
| `real_lkn3r_fp32_cpu_1h` | LKN3R: LKN3 restarted at 30 min from its own wrfrst files | WRF real*4 run_LKN3_r4 (1 h, wrfrst at 30 min) | 14 frames x 438 variables, and the wrfrst files at 30 min | identical |
| `real_lkn3m_fp32_cpu` | LKN3M: LKN3 with lake points of one domain only under the nest | WRF real*4 run_LKN3M_r4/steps | 8 frames x 438 variables | identical |
| `real_lkn3m_fp32_cpu_1h` | LKN3M | WRF real*4 run_LKN3M_r4 (1 h) | 14 frames x 438 variables | identical |
| `real_ucn3_fp32_cpu` | UCN3: N3 with the UCM on both domains | WRF real*4 run_UCN3_r4/steps | 8 frames x 394 variables | identical |
| `real_ucn3_fp32_cpu_1h` | UCN3 | WRF real*4 run_UCN3_r4 (1 h) | 14 frames x 394 variables | identical |
| `real_kesskf_fp32_cpu` | KESSKF: P4 with Kessler (mp_physics 1) | WRF real*4 run_KESSKF_cpu_sp/steps | 4 frames x 194 variables | identical |
| `real_kesskf_fp32_cpu_1h` | KESSKF | WRF real*4 run_KESSKF_cpu_sp (1 h) | 7 frames x 216 variables | identical |
| `real_acm7_fp32_cpu` | ACM7: P4 with the ACM2 PBL over the Pleim-Xiu surface layer | WRF real*4 run_ACM7_cpu_sp/steps | 4 frames x 197 variables | identical |
| `real_acm7_fp32_cpu_1h` | ACM7 | WRF real*4 run_ACM7_cpu_sp (1 h) | 7 frames x 219 variables | identical |
| `real_q4_fp32_cpu` | Q4: P4 with the QNSE PBL and surface layer | WRF real*4 run_Q4_cpu_sp/steps | 4 frames x 201 variables | identical |
| `real_q4_fp32_cpu_1h` | Q4 | WRF real*4 run_Q4_cpu_sp (1 h) | 7 frames x 223 variables | identical |
| `real_t6_fp32_cpu` | T6: P2 with Tiedtke (cu_physics 6) | WRF real*4 run_T6_cpu_sp/steps | 4 frames x 160 variables | identical |
| `real_t6_fp32_cpu_1h` | T6 | WRF real*4 run_T6_cpu_sp (1 h) | 7 frames x 181 variables | identical |
| `real_p7_fp32_cpu` | P7: P2 with New Tiedtke (cu_physics 16) | WRF real*4 run_P7_cpu_sp/steps | 4 frames x 160 variables | identical |
| `real_p7_fp32_cpu_1h` | P7 | WRF real*4 run_P7_cpu_sp (1 h) | 7 frames x 181 variables | identical |
| `real_dud4_fp32_cpu` | DUD4: P4 with the Dudhia shortwave (ra_sw_physics 1) | WRF real*4 run_DUD_cpu_sp/steps | 4 frames x 181 variables | identical |
| `real_dud4_fp32_cpu_1h` | DUD4 | WRF real*4 run_DUD_cpu_sp (1 h) | 7 frames x 203 variables | identical |
| `real_slab1_fp32_cpu` | SLAB1: P1 with the 5-layer thermal diffusion land surface (sf_surface_physics 1) | WRF real*4 run_SLAB1_cpu_sp/steps | 4 frames x 159 variables | identical |
| `real_slab1_fp32_cpu_1h` | SLAB1 | WRF real*4 run_SLAB1_cpu_sp (1 h) | 7 frames x 174 variables | identical |
| `real_l4_fp32_cpu{,_1h}` | L4: Purdue Lin | WRF real*4, short and 1 h | history | identical |
| `real_mv1_fp32_cpu{,_1h}` | MV1: prescribed nest moves | WRF real*4 dmpar, short and 1 h | both domains | identical |
| `real_vx1_fp32_cpu{,_1h}` | VX1: vortex-following nest | WRF real*4 dmpar, short and 1 h | both domains | identical |
| SN4A–C (short and 1 h) | Spectral nudging, serial water-vapor treatment | WRF real*4 serial | history | identical |
| SN5A–C (short and 1 h) | Spectral nudging, dmpar water-vapor treatment | WRF real*4 dmpar with one rank | history | identical |
| `dropin_au2dt_fp32_cpu` | Adaptive time step via the drop-in launcher | WRF real*4, 3 min | history | CPU suite case |

The five two-way physics variants LINN3, D6N3, D5N3, TAN3 and NMPN3 above have unreleased CPU results.
The branch defines 107 cases per identity backend. The [1.6.2 release proof](RELEASE_NOTES.md#162-verification)
completed 63 CUDA FP32 identity checks.

The P4 references are WRF real*4 runs made on a local Linux host, as run_P1/steps (both in fp32id_data.tar), and so
are the P6 references (fp32id2_data.tar) and the MYNN and C01 ones (fp32id3_data.tar, from the P6 real*4 inputs;
run_C01_cpu_sp holds CCN_ACTIVATE.BIN). The CPU FP32 build of the branch base (before the MYNN and C01 changes)
differs from both 3-minute references from the first step on (MYNN: U at 19896 of 469920 points; C01: QNWFA, QNIFA
and QNWFA2D already at t = 0). The P6 run directories hold no Thompson table files (qr_acr_qg_V4.dat,
qr_acr_qsV2.dat, freezeH2O.dat): CPPWRF computes the tables as WRF real*4 does, about three minutes at start. All 89
tables and coefficients of thompson_init were compared with WRF real*4's in a dump; WRF v4.8.0 does not compute
t1_qg_qc, t2_qg_sd and t2_qg_me there, scheme 8 does not read them.
The references of D6 ... SLAB1 (fp32id4_data.tar) are WRF real*4 runs made on a local Linux host from run_P4_cpu_sp's
real*4 inputs (D6, D5, MORR, MORG, KESSKF, ACM7, Q4, DUD4), from run_P2's (T6, P7), and from real.exe real*4 runs on
the met_em files of run_P1 (SLAB1: the 5-layer soil input), of run_P2 (G2: gwd_opt 1 writes CON, OA1-4, OL1-4;
ELVMAX = HGT + 3 VAR set in REAL, as in the FP64 G2 input) and of run_N1 (N3, MON3: both domains with the P4
physics); N1 uses run_N1's real*4 inputs. Each case checks its configuration against the reference's namelist. The
CPU FP32 build of the branch base (ce0718d) differs from WRF real*4 on D6 / D5 (QCLOUD at 63 points after the first
step), MORR / MORG (QICE at 52), N1 (the d01 base state PHB / MUB at t = 0) and N3; KESSKF, ACM7, Q4, T6, P7, G2,
SLAB1 and DUD4 needed no change.
The older WRF real*4 run_P4 of port_fp32r4_data.tar, the reference of the fast CUDA FP32 case `real_p4_fp32_1h`,
differs from a rerun of the same `wrf.exe` with the same inputs and namelist here from the first 10 minutes on
(U at 176903 of 469920 points), with or without glibc's FMA variants; it was made by another run of WRF real*4 and
is not used for the CPU FP32 cases.
The LK1 / U4 and LKN3 / LKN3M / UCN3 references (v17fp32lu_data.tar) are WRF real*4 runs of wrfref (flavor r4) from
P4's and N3's real*4 inputs with the lake model or the UCM switched on (U4 / UCN3 with SF_URBAN_PHYSICS = 1 in the
inputs and WRF 4.8.0's URBPARM.TBL; LKN3M with the nest's LAKEMASK changed as in the FP64 case).
The lake model and the UCM needed no change. WRF real*4 vectorises lakeini's soil conductivity loop 4 iterations per
vector (levels 1 to 8 in libmvec's 2-lane pow, levels 9 and 10 in the scalar pow; the -r8 build has all 10 in vector
lanes), but for every soil category the double results lie at least 775373 double ulps from a float rounding
midpoint, so both give the same REAL.
The RUC4 / N18 / P3MP and RUCN3 / NSN3 / P3N3 references (v17fp32s_data.tar) are WRF real*4 runs of wrfref (flavor
r4) from P4's real*4 inputs (RUC4: real.exe real*4 on N3's met_em files, whose d01 is P4's domain) and from N3's.
Before them the CPU FP32 build differed: P3 in cons3 / cons7 (gfortran folds (25.e-6)**3 and (5.e-6)**3 in the
literal's kind, and float(the -r8 fold) is 1 ulp off), NSSL in 19 module PARAMETERs and 10 literal powers of the
same kind (the column test tests/phys/mp_nssl with WRF_R4_DIR, against a gfortran real*4 dump of every module
constant), in its five vectorised pows (real*4 calls _ZGVbN4vv_powf there as -r8 calls the 2-lane pow) and in
MAX / MIN with a literal: gfortran moves the constant to the second operand, so a -0.0 against 0.0 (and a NaN)
gives the constant whichever side the source writes it on (QNCCN at a few points after 10 minutes). RUC needed no
change; its wrfrst TSNAV differs where WRF reads the uninitialised local ILNB (thin snow, src/phys/lsm_ruc/ruc.hpp).

The platform is x86-64 Linux. The references are WRF real*4 runs on Debian 13, against its glibc 2.41's libm and
libmvec; WRF real*4 is built with gfortran 14.2 `-O2 -ftree-vectorize -funroll-loops` (SSE2, its configure default),
CPPWRF with GCC and the suite's flags (`-march=skylake`, `CPPWRF_NATIVE=OFF` in CI). The functions CPPWRF ports are
sequences of IEEE operations (expf, logf, sinf, cosf); glibc's powf starts from the SSE `rcpps` estimate, which
differs between Intel and AMD, and the port reads Intel's values from a table instead of executing `rcpps`, so CPPWRF
reproduces the references (made on Intel) on either vendor's CPUs.

### Independent of the host's libm

glibc's float functions differ between versions: 2.40 and 2.41 replaced several with CORE-MATH's correctly rounded
ones, and a CPU FP32 build on Ubuntu 24.04 (glibc 2.39) calling its own libm differed from WRF real*4 from t = 0 (P1:
W at 204905 of 476595 points, 1 ulp). The FP32 builds therefore do not call libm's float functions: the executables
`cppwrf` of an FP32 build (CPU, and the host code of the CUDA builds) and `cppwrf_real` of every x86-64 build define them
(src/core/glibc_mathf_host.cpp), so every call in the program, `std::exp(float)`, `libm::exp(float)`, the scalar
iterations of the vectorised loops, the `sincosf` g++ makes of a sinf and a cosf of one argument, table and
initialisation code, computes glibc 2.41's result (src/core/glibc_mathf.hpp):

| Function | glibc 2.41's implementation | Proof against glibc 2.41 (every float input) |
|---|---|---|
| expf, logf, powf, sinf, cosf | the FMA variants libm's ifuncs select (`__expf_fma`, ...), from libm's machine code | 0 differ (powf: 2^32 pairs + special values) |
| sincosf | sinf's and cosf's results | 0 differ |
| atanf, atan2f, tanf, tanhf, log10f, asinf, acosf, sinhf, erff, tgammaf | CORE-MATH (generic C, no FMA variants) | 0 differ (atan2f: 2^32 pairs + special values) |

tools/glibc_mathf_proof.cpp makes the comparison (also built without `-march`, where `fma()` is libm's exact fma: the
same results); the libm compared is Debian's 2.41-12, whose sinhf takes the CORE-MATH exceptional case
x = 0x1.250bfep-11 that the 2.41 tarball's code misses (the port follows the libm). The ctest `fp32_host_libm` checks
that `cppwrf` imports none of these functions and no libmvec vector variant of them (`nm -D --undefined-only`). Calls with constant arguments are folded by
g++ (correctly rounded) as before. Still libm's: sqrtf, fmodf, roundf, lroundf, llroundf, fminf, fmaxf, strtof
(exact or correctly rounded by definition, the same in every version), and the double functions (exp, log, pow, sin,
cos, atan, tanh, log10, tgamma, the complex cabs / clog / csqrt of the radar reflectivity, libmvec's 2-lane exp and
pow), which the FP64 builds call as well. The FP64 builds are unchanged.

## GPU: the identity build

`cmake -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF` (`CPPWRF_CUDA_FP32_IDENTITY=ON` by default; passing it explicitly
is also accepted) builds a CUDA FP32 binary whose results are the CPU FP32 build's, bit for bit (and so WRF real*4's
on the cases above). It differs from the opt-in fast CUDA FP32 build (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) in:

- arithmetic: `--fmad=false` in every kernel (no fused multiply-add contraction), `--ftz=false --prec-div=true
  --prec-sqrt=true` stated explicitly;
- math functions on the device: glibc's scalar float functions as Debian's glibc 2.41 computes them on CPUs with
  FMA (src/core/glibc_mathf.hpp: expf, logf, powf, sinf, cosf transcribed from libm's FMA variants with their
  fused multiply-adds as fma(); atanf, atan2f, tanf, tanhf, log10f, asinf, acosf, sinhf, erff, tgammaf from
  CORE-MATH's correctly rounded sources; the same functions as the host's, section
  [Independent of the host's libm](#independent-of-the-hosts-libm)),
  glibc's double functions and libmvec's 2-lane double functions as in the CUDA FP64 build
  (src/core/glibc_math.hpp), and libmvec's 4-lane float functions (src/core/libmvec_f4.hpp) with the CPU build's
  lane rule (iterations 0 .. 4*(n/4)-1 of the loop vectorised, the rest scalar);
- sums: `Reducer::sum` (the `diag.csv` masses and energy) adds each level in the CPU build's (j, i) order, one
  thread per level.

The kernels, launches and their order are the fast build's. Proof:

- tools/glibc_mathf_proof.cpp: the ports against the system libm, every float input of expf, logf, sinf, cosf,
  atanf, tanf, tanhf, log10f, asinf, acosf, sinhf, erff, tgammaf and sincosf and 2^32 pseudo-random powf and atan2f
  pairs plus special values: 0 differ.
- tools/glibc_mathf_proof_cuda.cu: the device against the host, every float input of the same functions and of the
  4-lane expf, logf, sinf, cosf, atanf, and 2^32 pairs of the scalar and the 4-lane powf: 0 differ (RTX 2060, sm_75);
  tanf (every input) and atan2f (2^32 pairs) likewise (`proof_cuda 32 tanf,atan2f`), and asinf, acosf, sinhf, erff,
  tgammaf (every input, `proof_cuda 32 asinf,acosf,erff,tgammaf,sinhf`).
  tests/unit/test_glibc_mathf.cpp repeats both checks on a sample in every build (the device part in CUDA builds).
- The suite's backend `cuda_sp_id` (`tests/verify/wrf_suite.py --cuda-sp-id BIN`) runs every `cpu_sp` case on the
  GPU (names `..._cuda_id...`, e.g. `real_p4_fp32_cuda_id_1h`) against the same WRF real*4 references at tolerance 0.
  The v1.6.2 GCP G4 run at `bc9d2b4d` (RTX PRO 6000 Blackwell, sm_120, nvcc 13.1.115) passed 63 checks.
  Earlier verified cases on an RTX 2060 (sm_75) included: P1 and P4 (3 minutes with history every step, and 1 h), P2, P3, P9, NMP1
  (1 h), P6, MYNN and C01 (3 minutes and 1 h), and D6, D5, MORR, MORG, G2, N1, N3, MON3, KESSKF, ACM7, Q4, T6, P7,
  SLAB1, DUD4 (3 minutes and 1 h). T6 (Tiedtke's tan) and G2 (GWDO's atan2) differed after 30 / 60 minutes while the
  device took CUDA's tanf / atan2f; the CORE-MATH ports (glibc 2.41's are the same correctly rounded functions) fixed
  them.
- Without a WRF real*4 reference, the identity build against the CPU FP32 build (P4's inputs, 3 minutes, every
  model state variable of every step and the `diag.csv` sums): identical for P5 (WSM6), MYNN (Thompson, MYNN surface
  layer and PBL), Morrison, WSM5, Kessler + Kain-Fritsch, ACM2 with the Pleim-Xiu surface layer, multi-scale
  Kain-Fritsch, Dudhia shortwave, BouLac and MYJ / Eta surface layer configurations (configs/real_p5_r8.ini,
  real_mynn_r8, real_morr_r8, real_p4w5_r8, real_kesskf_r8, real_acm7_r8, real_m4_r8, real_dud_r8, real_bl4_r8,
  real_f2_r8).

Cost (RTX 2060, sm_75, P4 10 steps, `CPPWRF_KTIME=1`; one machine, indicative only): kernel time 0.98 s
fast, 1.00 s identity (+3 %); the stepping time without KTIME 0.98-1.06 s against 1.01 s, within the run-to-run
spread. By kernel group (fast -> identity, ms over the 10 steps): RRTMG LW 626 -> 634 (its batch kernels have
`--fmad=false` in the fast build already), dynamics 178 -> 185, WSM6 45 -> 50, Kain-Fritsch 23 -> 27, YSU 26.6 ->
27.1, Noah and the surface layer 2.8 -> 4.5. GPUs with a larger share of time in FMA-heavy kernels, or with slow
FP64 (the glibc ports compute in double), pay more.

In the v1.3.0 paper benchmark (`9f9bb77`, Colab G4), the identity build takes 2.1 to 18.0 % longer in steady stepping
than the fast build (identity time / fast time - 1). The history-off `step_s` medians in `runs.csv` and `summary.json`
give these steady stepping times in seconds per simulated hour (fast / identity): C1 0.46 / 0.54, C2 2.78 / 2.84,
C3 1.61 / 1.71, C4 3.32 / 3.80. The identity build is the default from 1.3.0.

## How it is proven

- The suite's backend `cpu_sp` (`tests/verify/wrf_suite.py --cpu-sp BIN`) runs these cases at tolerance 0 against
  the WRF real*4 history files; each case also checks the configuration against WRF's namelist. CI runs them when
  cppwrf-data builds the FP32 binary as well (a second CMake build with `-DCPPWRF_DOUBLE=OFF`).
- Each change was found by checkpoint dumps: a WRF real*4 `wrf.exe` linked from copies of solve_em.F and
  module_first_rk_step_part1.F with dumps at one time step (the WRF tree is untouched), against CPPWRF's
  `CPPWRF_VM_DUMP` / `CPPWRF_VM_DUMP_STEP` dumps of the same arrays, compared bit for bit up to the first differing
  checkpoint.
- WRF's vectorised loops call glibc's 4-lane SSE4 float functions (`_ZGVbN4v_expf`, `_ZGVbN4v_logf`,
  `_ZGVbN4v_sinf`, `_ZGVbN4v_cosf`, `_ZGVbN4v_atanf`, `_ZGVbN4vv_powf`) for iterations 0 .. 4*(n/4)-1 and scalar libm for the rest
  (gfortran's `-fopt-info-vec` lists the loops). src/core/libmvec_f4.hpp ports them lane by lane from glibc's
  sources, with tables generated by tools/libmvec_f4_tables.py; tests/unit/test_libmvec_f4.cpp checks them against
  the system libmvec (`test_libmvec_f4 all`: expf, logf, sinf, cosf and atanf over all 2^32 inputs, 0 differ).
  `vm::exp / log / pow / sin / cos / atan (float, i, n)` choose the
  vector or the scalar function by the loop index as WRF's loop does.
- Init-time constants are compared with WRF real*4's module variables directly: a small program calls WRF real*4's
  wdm6init / wdm5init (63 / 25 variables, hail_opt 0 and 1) and MORR_TWO_MOMENT_INIT (87 variables, morr_rimed_ice
  0 and 1) from the real*4 build's libwrflib.a and prints them next to CPPWRF's Wdm6Params<float> /
  MorrisonParams<float>: 0 differ. gfortran folds a constant expression in the build's REAL, each operation rounded
  and powers correctly rounded: r0**3., (dimax/dicon)**2, dimax**8, (24.)**(.3333333), (actr*1.E-6)**3, (10.E-6)**3
  ... are the binary32 results, not the real*8 values rounded to float.
- Nests: start_em's base state for max_dom > 1 (pb, t_init, alb from MUB; phb of the first pass), blend_terrain,
  adjust_tempqv, the press_adj of the nest's mu, copy_fcn's feedback average (cfld += 1./REAL(n) * nfld), sm121 and
  smdsm in REAL; the nest's lateral tendencies keep WRF's REAL*8 rdt (already so).
- Values WRF real*4 stores in REAL are rounded where WRF rounds them (base state, lateral boundary coefficients,
  Noah init, history T, WSM6's mp_wsm6_init products, the MYNN surface layer's psi tables (entry 0 a constant, 1 ..
  1000 four lanes at a time; powf(x, 0.5) in the scalar fallback), MYNN-EDMF's vectorised plume powers, R_v/R_d of moist_physics_prep_em, Thompson's REAL constants,
  gamma coefficients and the REAL subexpressions of its table builders, ...): a constant WRF folds
  in REAL (r_v/r_d is 1 ulp below the double quotient rounded to float) or a product it evaluates in REAL from left
  to right; the FP64 build keeps its code path unchanged (`if constexpr` on the real type), and
  FP64 results are checked byte for byte against main.
- Decimal constants: gfortran rounds a REAL literal once, decimal to binary32; CPPWRF's `real(c)` of a double
  literal rounds twice (decimal to binary64 to binary32), which gives the neighbouring float for a decimal whose
  nearest double is exactly halfway between two floats. tools/fp32_double_rounding.py checks every decimal literal of
  src/ (ctest `fp32_double_rounding`, `-L unit`): none rounds differently. Tables WRF READs into REAL (LANDUSE.TBL,
  SOILPARM / VEGPARM / GENPARM.TBL for Noah and RUC, URBPARM.TBL, the CAM ozone files, P3's itab) are converted with
  strtof in FP32 builds (src/core/parse_real.hpp), as libgfortran does; values WRF reads into double precision
  (CAMtr_volume_mixing_ratio, P3's itabcoll through dp_dum1 / dp_dum2) keep strtod. `--data PATH` checks text files
  read through a double: no value of WRF v4.8.0's run directory, of data/ or of the reference runs' namelists
  rounds differently.

## What is not identical yet

- The opt-in fast CUDA FP32 build (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`): FMA contraction and CUDA's math library; it
  stays measured in [FP32_ACCURACY.md](FP32_ACCURACY.md). The default identity build covers the cases above only; hypotf (no FP32
  code calls it) is CUDA's on its device (the optional radar reflectivity's complex logarithm is glibc's port there, as
  in the FP64 build).
- Schemes and options other than those of the cases above are not checked against WRF real*4: aerosol-aware Thompson
  (mp_physics 28) with aerosol input fields or wif_input_opt 2, the MYNN options other than the defaults
  (MYNNX1 / MYNNX2, SPP), WDM6 with hail_opt 1, the other microphysics, cumulus, PBL, surface and radiation schemes,
  nests other than N1 / N3 / MON3 / MV1 / VX1 and the N3 physics variants above (more than two domains, vertical
  refinement), restarts other than those of LINN3R / D6N3R / TAN3R / NMPN3R / RUCN3R / NSN3R / P3N3R / LKN3R / RUC4 / N18 /
  P3MP / LK1 (the UCM has no restart); P3 with mp_physics 51 and NSSL with mp_physics 17 (column tests only). Each needs
  the same work: its WRF real*4 reference, the dumps, its vectorised loops, its REAL constants.
- The lake model and the UCM in FP32: the cases above run at night (00-01 UTC, no shortwave on any lake or urban
  point) over unfrozen lakes without snow, with the Noah LSM and the UCM's URBPARM.TBL. The UCM's daytime shortwave
  and shadow branches, the LCZ tables (use_wudapt_lcz = 1), frozen or snow-covered lakes (phase change, the snow
  layers) and the lake model with Noah-MP are not checked against WRF real*4 (the FP64 build checks them: U4L, LK2,
  LK3, LKV, LKN and the column tests). On nests the FP32 build refuses the lake model over an LSM other than Noah.
- Other compilers or libm versions for WRF real*4 (Intel, AVX2 builds use the 8-lane functions): not covered; the
  references are WRF real*4 built against glibc 2.41, and CPPWRF computes glibc 2.41's float functions on any host.
