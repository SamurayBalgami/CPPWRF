# SPDX-License-Identifier: GPL-3.0-or-later
"""Nesting: N1 (one-way), N2 / N2S1 / N2S2 (two-way, smoothers), N3 (two-way with the P4 physics), NMPN3 (N3 with
Noah-MP), TAN3 (N3 with the aerosol-aware Thompson), P3N3 (N3 with P3), RUCN3 (N3 with RUC), UCN3 (N3 with the UCM), LKN3 (N3 with the lake model), NSN3 (N3 with NSSL), D6N3 / D5N3 (N3 with WDM6 / WDM5), TWN3 / TW2N3 (N3 with topo_wind), SRN3 / TSN3 (N3 with slope_rad / topo_shading).

CASES: see tests/verify/cases/__init__.py."""
from cases.common import WR  # noqa: F401

_NMP = ["phys.sf_surface_physics=4"]
_TA = ["phys.mp_physics=28", "moist.species=qv,qc,qr,qi,qs,qg,qni,qnr,qnc,qnwfa,qnifa,qnbca"]
_TAN3 = ["real.dir=" + f"{WR}/run_TAN3_r8d8", "phys.table_dir=" + f"{WR}/run_TAN3_r8d8"] + _TA
_TAN3S = ["real.dir=" + f"{WR}/run_TAN3_r8d8/steps", "phys.table_dir=" + f"{WR}/run_TAN3_r8d8/steps"] + _TA
_P3 = ["moist.species=qv,qc,qr,qi,qni,qnr,qir,qib"]
_P3N3 = ["real.dir=" + f"{WR}/run_P3N3_r8d8", "phys.table_dir=" + f"{WR}/run_P3N3_r8d8", "phys.mp_physics=50"] + _P3
_P3N3S = ["real.dir=" + f"{WR}/run_P3N3_r8d8/steps", "phys.table_dir=" + f"{WR}/run_P3N3_r8d8/steps",
          "phys.mp_physics=50"] + _P3
_P3NC = ["real.dir=" + f"{WR}/run_P3NCN3_r8d8", "phys.table_dir=" + f"{WR}/run_P3NCN3_r8d8", "phys.mp_physics=51",
         "moist.species=qv,qc,qr,qi,qnc,qni,qnr,qir,qib"]
_P3V = ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QICE", "QNICE", "QNRAIN", "QIR", "QIB", "REFL_10CM", "RAINNC")
_RUC = ["phys.sf_surface_physics=3", "phys.num_soil_layers=9"]
_RUCN3 = ["real.dir=" + f"{WR}/run_RUCN3_r8", "phys.table_dir=" + f"{WR}/run_RUCN3_r8"] + _RUC
_RUCN3S = ["real.dir=" + f"{WR}/run_RUCN3_r8/steps", "phys.table_dir=" + f"{WR}/run_RUCN3_r8/steps"] + _RUC
_RUCV = ("U", "W", "THM", "QV", "TSK", "HFX", "LH", "TSLB", "SMOIS", "SH2O")
_UCN3 = ["real.dir=" + f"{WR}/run_UCN3_r8", "phys.table_dir=" + f"{WR}/run_UCN3_r8", "phys.sf_urban_physics=1"]
_UCN3S = ["real.dir=" + f"{WR}/run_UCN3_r8/steps", "phys.table_dir=" + f"{WR}/run_UCN3_r8/steps",
          "phys.sf_urban_physics=1"]
_UCV = ("U", "W", "THM", "QV", "TSK", "HFX", "LH", "T2", "U10")
_LK = ["phys.sf_lake_physics=1", "phys.use_lakedepth=0"]
_LKN3 = ["real.dir=" + f"{WR}/run_LKN3_r8", "phys.table_dir=" + f"{WR}/run_LKN3_r8"] + _LK
_LKN3S = ["real.dir=" + f"{WR}/run_LKN3_r8/steps", "phys.table_dir=" + f"{WR}/run_LKN3_r8/steps"] + _LK
_LKN3M = ["real.dir=" + f"{WR}/run_LKN3M_r8", "phys.table_dir=" + f"{WR}/run_LKN3M_r8"] + _LK
_LKN3MS = ["real.dir=" + f"{WR}/run_LKN3M_r8/steps", "phys.table_dir=" + f"{WR}/run_LKN3M_r8/steps"] + _LK
_LKV = ("U", "W", "THM", "QV", "TSK", "HFX", "LH", "T2", "T_LAKE3D", "T_SOISNO3D", "LAKE_ICEFRAC3D")
_NS = ["phys.mp_physics=18", "moist.species=qv,qc,qr,qi,qs,qg,qh,qndrop,qnr,qni,qns,qng,qnh,qnn,qvolg,qvolh"]
_NSN3 = ["real.dir=" + f"{WR}/run_NSN3_r8d8", "phys.table_dir=" + f"{WR}/run_NSN3_r8d8"] + _NS
_NSN3S = ["real.dir=" + f"{WR}/run_NSN3_r8d8/steps", "phys.table_dir=" + f"{WR}/run_NSN3_r8d8/steps"] + _NS
_NSV = ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QGRAUP", "QHAIL", "QNDROP", "QNRAIN", "QNHAIL", "QNCCN",
        "QVGRAUPEL", "QVHAIL", "RAINNC", "HAILNC")
_D6 = ["phys.mp_physics=16", "moist.species=qv,qc,qr,qi,qs,qg,qnn,qnc,qnr"]
_D5 = ["phys.mp_physics=14", "moist.species=qv,qc,qr,qi,qs,qnn,qnc,qnr"]
_WDV = ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP", "QNCCN", "QNCLOUD", "QNRAIN", "RAINNC")


def _wd(run, steps, mp):
    d = f"{WR}/run_{run}_r8" + ("/steps" if steps else "")
    return ["real.dir=" + d, "phys.table_dir=" + d] + mp


_TWV = ("U", "V", "W", "THM", "QV", "TSK", "HFX", "LH", "UST", "PBLH", "U10", "V10")


def _tw(run, steps, tw):
    d = f"{WR}/run_{run}_r8" + ("/steps" if steps else "")
    return ["real.dir=" + d, "phys.table_dir=" + d, f"phys.topo_wind={tw}"]


_SRV = ("U", "V", "W", "THM", "QV", "TSK", "HFX", "LH", "SWDOWN", "GSW", "SWNORM")
_5HN = ["run.run_time=18000", "output.out_interval=30", "output.diag_interval=30", "d02.out_interval=90"]


def _sr(run, steps, shading):
    d = f"{WR}/run_{run}_r8" + ("/steps" if steps else "")
    return ["real.dir=" + d, "phys.table_dir=" + d, "phys.slope_rad=1"] + (["phys.topo_shading=1"] if shading else [])


_TAV = ("U", "W", "THM", "QV", "QCLOUD", "QNCLOUD", "QNWFA", "QNIFA", "QNWFA2D")
_NMPN3 = ["real.dir=" + f"{WR}/run_NMPN3_r8", "phys.table_dir=" + f"{WR}/run_NMPN3_r8"] + _NMP
_NMPN3S = ["real.dir=" + f"{WR}/run_NMPN3_r8/steps", "phys.table_dir=" + f"{WR}/run_NMPN3_r8/steps"] + _NMP

CASES = [
    # Nesting: one-way (N1) and two-way (N2, feedback) vs WRF r8, bit-identical on the CPU (both domains;
    # N2 for 1 h)
    ("real_n1_r8_fp64_cpu", "cpu_dp", "configs/real_n1_steps.ini", ["real.dir=" + f"{WR}/run_N1_r8/steps"],
     {d: f"{WR}/run_N1_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {"d01.U": 0.0, "d01.THM": 0.0, "d01.QV": 0.0, "d02.U": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    ("real_n1_r8_fp64_cuda", "cuda_dp", "configs/real_n1_steps.ini", ["real.dir=" + f"{WR}/run_N1_r8/steps"],
     {d: f"{WR}/run_N1_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {}),
    # N1 for 1 h in FP32 against WRF's single-precision run
    ("real_n1_fp32_1h", "cuda", "configs/real_n1.ini", [],
     {d: f"{WR}/run_N1/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": t for d in ("d01", "d02") for x, t in (("U", 9e-4), ("W", 1.5e-2), ("THM", 3e-6), ("QV", 1e-4))}),
    # CPU FP32 against WRF real*4, bit for bit: run_N1_cpu_sp (fp32id4_data.tar) is WRF real*4's N1 run on the
    # workstation from run_N1's real*4 inputs; steps/: 3 minutes, history every minute on both domains; 1 h, every 10
    ("real_n1_fp32_cpu", "cpu_sp", "configs/real_n1_steps.ini", ["real.dir=" + f"{WR}/run_N1_cpu_sp/steps"],
     {d: f"{WR}/run_N1_cpu_sp/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "V", "W", "PH", "MU", "THM", "QV")}),
    ("real_n1_fp32_cpu_1h", "cpu_sp", "configs/real_n1.ini", ["real.dir=" + f"{WR}/run_N1_cpu_sp"],
     {d: f"{WR}/run_N1_cpu_sp/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "V", "W", "PH", "MU", "THM", "QV")}),
    ("real_n2_r8_fp64_cpu", "cpu_dp", "configs/real_n2_steps.ini", ["real.dir=" + f"{WR}/run_N2_r8/steps"],
     {d: f"{WR}/run_N2_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {"d01.U": 0.0, "d01.THM": 0.0, "d01.QV": 0.0, "d02.U": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    ("real_n2_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n2.ini", ["real.dir=" + f"{WR}/run_N2_r8"],
     {d: f"{WR}/run_N2_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {"d01.U": 0.0, "d01.W": 0.0, "d01.THM": 0.0, "d02.U": 0.0, "d02.W": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    # N2S1 = N2 with smooth_option = 1 (sm121) of the fed-back parent fields
    ("real_n2s1_r8_fp64_cpu", "cpu_dp", "configs/real_n2_steps.ini",
     ["real.dir=" + f"{WR}/run_N2S1_r8/steps", "domains.smooth_option=1"],
     {d: f"{WR}/run_N2S1_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {"d01.U": 0.0, "d01.THM": 0.0, "d01.QV": 0.0, "d02.U": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    ("real_n2s1_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n2.ini",
     ["real.dir=" + f"{WR}/run_N2S1_r8", "domains.smooth_option=1"],
     {d: f"{WR}/run_N2S1_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {"d01.U": 0.0, "d01.W": 0.0, "d01.THM": 0.0, "d02.U": 0.0, "d02.W": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    ("real_n2s1_r8_fp64_cuda_1h", "cuda_dp", "configs/real_n2.ini",
     ["real.dir=" + f"{WR}/run_N2S1_r8", "domains.smooth_option=1"],
     {d: f"{WR}/run_N2S1_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {}),
    # N2S2 = N2 with smooth_option = 2 (smdsm, WRF default) of the fed-back parent fields
    ("real_n2s2_r8_fp64_cpu", "cpu_dp", "configs/real_n2_steps.ini",
     ["real.dir=" + f"{WR}/run_N2S2_r8/steps", "domains.smooth_option=2"],
     {d: f"{WR}/run_N2S2_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {"d01.U": 0.0, "d01.THM": 0.0, "d01.QV": 0.0, "d02.U": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    ("real_n2s2_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n2.ini",
     ["real.dir=" + f"{WR}/run_N2S2_r8", "domains.smooth_option=2"],
     {d: f"{WR}/run_N2S2_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {"d01.U": 0.0, "d01.W": 0.0, "d01.THM": 0.0, "d02.U": 0.0, "d02.W": 0.0, "d02.THM": 0.0, "d02.QV": 0.0}),
    ("real_n2s2_r8_fp64_cuda_1h", "cuda_dp", "configs/real_n2.ini",
     ["real.dir=" + f"{WR}/run_N2S2_r8", "domains.smooth_option=2"],
     {d: f"{WR}/run_N2S2_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {}),
    # N3 = two-way nest with the P4 physics on both domains (physics feedback, nest ozone from the parent)
    ("real_n3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", [],
     {d: f"{WR}/run_N3s_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")}),
    # CPU FP32 against WRF real*4, bit for bit: run_N3_cpu_sp (fp32id4_data.tar) is WRF real*4's N3 run on the
    # workstation from real*4 inputs (real.exe real*4 with the N3 namelist on run_N1's met_em files); steps/:
    # 3 minutes, history every minute on both domains; 1 h, every 10 minutes
    ("real_n3_fp32_cpu", "cpu_sp", "configs/real_n3_steps.ini",
     ["real.dir=" + f"{WR}/run_N3_cpu_sp/steps", "phys.table_dir=" + f"{WR}/run_N3_cpu_sp/steps"],
     {d: f"{WR}/run_N3_cpu_sp/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")}),
    ("real_n3_fp32_cpu_1h", "cpu_sp", "configs/real_n3.ini",
     ["real.dir=" + f"{WR}/run_N3_cpu_sp", "phys.table_dir=" + f"{WR}/run_N3_cpu_sp"],
     {d: f"{WR}/run_N3_cpu_sp/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")}),
    # N3F1 = N3 (3 parent steps) with wrfinput_d02's LU_INDEX / IVGTYP changed at 173 fed-back land points: the parent's
    # landuse_init / Noah init rerun after the t = 0 feedback (start_domain's second phy_init)
    ("real_n3f1_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini",
     ["real.dir=" + f"{WR}/base_N3F1", "phys.table_dir=" + f"{WR}/base_N3F1"],
     {d: f"{WR}/run_N3F1_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "ALBEDO", "EMISS", "ZNT", "MAVAIL")}),
    # N3M = N3 with MYNN (bl_pbl / sf_sfclay 5, tke advection) and km_opt 4 / 2: the domains' scalars paired by name.
    # Reference WRF-4.8.0-r8d8 as every MYNN case (the stock r8 build makes MYNN's DOUBLE PRECISION locals real*16;
    # port_gem78_data.tar's run_N3M_r8 is such a run and differs in the last bits)
    ("real_n3m_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini",
     ["real.dir=" + f"{WR}/run_N3M_r8d8", "phys.table_dir=" + f"{WR}/run_N3M_r8d8", "phys.bl_pbl_physics=5", "phys.sf_sfclay_physics=5", "phys.bl_mynn_tkeadvect=true", "d02.km_opt=2"],
     {d: f"{WR}/run_N3M_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "QKE")}),
    ("real_n3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", [],
     {d: f"{WR}/run_N3h_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")}),
    # NMPN3 / NMPN3R = N3 with Noah-MP (sf_surface_physics 4) on both domains (the Noah-MP state interpolated to the
    # nest, fed back, NoahmpWRFinit on the parent after the feedback), 3 parent steps / 1 h, NMPN3R restarted at
    # 30 min. Reference wrfref flavor r8nmp (v17nmn_data.tar run_NMPN3_r8): WRF 4.8.0 -r8 with the Registry fix of
    # the Noah-MP integer fields' nest interpolation (stock -r8 aborts at the nest's start)
    ("real_nmpn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _NMPN3S,
     {d: f"{WR}/run_NMPN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "TSK", "HFX", "LH")}),
    ("real_nmpn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _NMPN3,
     {d: f"{WR}/run_NMPN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "TSK", "HFX", "LH")}),
    ("real_nmpn3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _NMPN3 + ["suite.restart_at=1800"],
     {d: f"{WR}/run_NMPN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "TSK", "HFX", "LH")}),
    # TAN3 / TAN3R = N3 with the aerosol-aware Thompson (mp_physics 28, aer_init_opt 0) on both domains: the nest's
    # QNWFA / QNIFA / QNWFA2D interpolated from the parent (its input has none; thompson_init keeps them), fed back;
    # 3 parent steps / 1 h, TAN3R restarted at 30 min. Reference WRF-4.8.0-r8d8 (wrfref, v17tan_data.tar run_TAN3_r8d8:
    # the N3 inputs with run_P6_r8's CCN_ACTIVATE.BIN; the Thompson tables WRF computed)
    ("real_tan3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _TAN3S,
     {d: f"{WR}/run_TAN3_r8d8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TAV}),
    ("real_tan3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _TAN3,
     {d: f"{WR}/run_TAN3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TAV}),
    ("real_tan3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _TAN3 + ["suite.restart_at=1800"],
     {d: f"{WR}/run_TAN3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TAV}),
    # P3N3 / P3N3R = N3 with P3 (mp_physics 50) on both domains: TH_OLD / QV_OLD (Registry rusd) fed back and smoothed
    # with the state; 3 parent steps / 1 h, P3N3R restarted at 30 min. P3NCN3 = the same with mp_physics 51 (QNCLOUD),
    # 1 h. Reference WRF-4.8.0-r8d8 (wrfref, v17p3n_data.tar: the N3 inputs with run_P3MP_r8's P3 lookup table and
    # CCN_ACTIVATE.BIN)
    ("real_p3n3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _P3N3S,
     {d: f"{WR}/run_P3N3_r8d8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _P3V}),
    ("real_p3n3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _P3N3,
     {d: f"{WR}/run_P3N3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _P3V}),
    ("real_p3n3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _P3N3 + ["suite.restart_at=1800"],
     {d: f"{WR}/run_P3N3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _P3V}),
    ("real_p3ncn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _P3NC,
     {d: f"{WR}/run_P3NCN3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _P3V + ("QNCLOUD",)}),
    # RUCN3 / RUCN3R = N3 with the RUC LSM (sf_surface_physics 3, 9 soil levels) on both domains: the RUC fields fed
    # back (Registry), RUCLSMINIT on the parent after the feedback; 3 parent steps / 1 h, RUCN3R restarted at 30 min.
    # Reference WRF-4.8.0-r8 on real.exe's RUC inputs of both domains (wrfref run.real on v17rucn_met.tar's met_N3:
    # the N3 met_em files of d01 and d02; v17rucn_data.tar run_RUCN3_r8)
    ("real_rucn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _RUCN3S,
     {d: f"{WR}/run_RUCN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _RUCV}),
    ("real_rucn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _RUCN3,
     {d: f"{WR}/run_RUCN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _RUCV}),
    ("real_rucn3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _RUCN3 + ["suite.restart_at=1800"],
     {d: f"{WR}/run_RUCN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _RUCV}),
    # UCN3 = N3 with the single-layer UCM (sf_urban_physics 1, URBPARM.TBL) on both domains: the UCM state fed back
    # (Registry), urban_var_init on the parent after the feedback; 3 parent steps / 1 h (restarts with the UCM are not
    # ported). Reference WRF-4.8.0-r8 (wrfref, v17ucmn_data.tar run_UCN3_r8: the N3 inputs with SF_URBAN_PHYSICS = 1)
    ("real_ucn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _UCN3S,
     {d: f"{WR}/run_UCN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _UCV}),
    ("real_ucn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _UCN3,
     {d: f"{WR}/run_UCN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _UCV}),
    # LKN3 / LKN3R = N3 with the CLM lake model (sf_lake_physics 1, use_lakedepth 0) on both domains (1715 / 68 lake
    # points, 8 parent ones under the nest): the lake state fed back (Registry), lakeini on the parent after the
    # feedback; 3 parent steps / 1 h, LKN3R restarted at 30 min. Reference WRF-4.8.0-r8 (wrfref, v17lakn_data.tar
    # run_LKN3_r8)
    ("real_lkn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _LKN3S,
     {d: f"{WR}/run_LKN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _LKV}),
    ("real_lkn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _LKN3,
     {d: f"{WR}/run_LKN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _LKV}),
    ("real_lkn3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _LKN3 + ["suite.restart_at=1800"],
     {d: f"{WR}/run_LKN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _LKV}),
    # LKN3M = LKN3 with the nest's LAKEMASK changed at three nest centre points (lake on the parent only at two,
    # on the nest only at one): lakeini keeps SAVEDTKE12D, T_GRND2D, WATSAT3D, ... off the lakes (the nest's from
    # the parent, the parent's fed back). Reference WRF-4.8.0-r8 (wrfref, v17lakn_data.tar run_LKN3M_r8)
    ("real_lkn3m_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _LKN3MS,
     {d: f"{WR}/run_LKN3M_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _LKV}),
    ("real_lkn3m_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _LKN3M,
     {d: f"{WR}/run_LKN3M_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _LKV}),
    # NSN3 / NSN3R = N3 with the NSSL 2-moment microphysics (mp_physics 18, its defaults) on both domains: the NSSL
    # species interpolated, fed back and smoothed as the other scalars; 3 parent steps / 1 h, NSN3R restarted at
    # 30 min. Reference WRF-4.8.0-r8d8 (wrfref, v17nssln_data.tar run_NSN3_r8d8)
    ("real_nsn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _NSN3S,
     {d: f"{WR}/run_NSN3_r8d8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _NSV}),
    ("real_nsn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _NSN3,
     {d: f"{WR}/run_NSN3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _NSV}),
    ("real_nsn3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _NSN3 + ["suite.restart_at=1800"],
     {d: f"{WR}/run_NSN3_r8d8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _NSV}),
    # D6N3 / D6N3R / D5N3 = N3 with WDM6 / WDM5 (mp_physics 16 / 14) on both domains: QNCCN / QNCLOUD / QNRAIN
    # interpolated, fed back and smoothed as the other scalars (NN = ccn_conc at each domain's first step, the nest's
    # QNCCN boundaries from the parent); 3 parent steps / 1 h, D6N3R restarted at 30 min. Reference WRF-4.8.0-r8
    # (wrfref, v17wdmn_data.tar run_D6N3_r8 / run_D5N3_r8)
    ("real_d6n3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _wd("D6N3", True, _D6),
     {d: f"{WR}/run_D6N3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    ("real_d6n3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _wd("D6N3", False, _D6),
     {d: f"{WR}/run_D6N3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    ("real_d6n3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _wd("D6N3", False, _D6) + ["suite.restart_at=1800"],
     {d: f"{WR}/run_D6N3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    ("real_d5n3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _wd("D5N3", True, _D5),
     {d: f"{WR}/run_D5N3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    ("real_d5n3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _wd("D5N3", False, _D5),
     {d: f"{WR}/run_D5N3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    # D6HN3 / D6CN3 = D6N3 with hail_opt 1 / ccn_conc 3e8 (one value for all domains), 3 parent steps (wrfref
    # v17wdmo, v17wdmn_data.tar run_D6HN3_r8 / run_D6CN3_r8)
    ("real_d6hn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _wd("D6HN3", True, _D6 + ["phys.hail_opt=1"]),
     {d: f"{WR}/run_D6HN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    ("real_d6cn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _wd("D6CN3", True, _D6 + ["phys.ccn_conc=3.e8"]),
     {d: f"{WR}/run_D6CN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _WDV}),
    # TWN3 / TWN3R / TW2N3 = N3 with topo_wind 1 (the inputs' VAR_SSO = VAR**2, GOT_VAR_SSO = 1) / 2 on both domains:
    # start_em's CTOPO / CTOPO2 on the nest's blended terrain and on the parent's fed-back one, CTOPO / CTOPO2 fed back
    # after every parent step; 3 parent steps / 1 h, TWN3R restarted at 30 min. Reference WRF-4.8.0-r8 (wrfref
    # v17topn, v17topn_data.tar run_TWN3_r8 / run_TW2N3_r8)
    ("real_twn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _tw("TWN3", True, 1),
     {d: f"{WR}/run_TWN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TWV}),
    ("real_twn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _tw("TWN3", False, 1),
     {d: f"{WR}/run_TWN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TWV}),
    ("real_twn3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _tw("TWN3", False, 1) + ["suite.restart_at=1800"],
     {d: f"{WR}/run_TWN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TWV}),
    ("real_tw2n3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _tw("TW2N3", True, 2),
     {d: f"{WR}/run_TW2N3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TWV}),
    ("real_tw2n3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _tw("TW2N3", False, 2),
     {d: f"{WR}/run_TW2N3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 3600,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _TWV}),
    # SRN3 / TSN3 = N3 with slope_rad 1 / slope_rad 1 + topo_shading 1 on both domains, 5 h from 00 UTC (sunrise
    # over the domain near 03-04 UTC): SLOPE / SLP_AZI on the nest's blended and the parent's fed-back terrain;
    # toposhad_init's nested branch (the nest's boundary HT_SHAD from HT_SHAD_B*), SLOPE / SLP_AZI fed back after every
    # parent step and read from the restart file; 3 parent steps / 5 h, *R restarted at
    # 150 min. Reference WRF-4.8.0-r8 (wrfref v17srn, v17srn_data.tar run_SRN3_r8 / run_TSN3_r8)
    ("real_srn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _sr("SRN3", True, False),
     {d: f"{WR}/run_SRN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _SRV}),
    ("real_srn3_r8_fp64_cpu_5h", "cpu_dp", "configs/real_n3.ini", _sr("SRN3", False, False) + _5HN,
     {d: f"{WR}/run_SRN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 18000,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _SRV}),
    ("real_srn3r_r8_fp64_cpu_5h", "cpu_dp", "configs/real_n3.ini",
     _sr("SRN3", False, False) + _5HN + ["suite.restart_at=9000"],
     {d: f"{WR}/run_SRN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 18000,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _SRV}),
    ("real_tsn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _sr("TSN3", True, True),
     {d: f"{WR}/run_TSN3_r8/steps/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 180,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _SRV}),
    ("real_tsn3_r8_fp64_cpu_5h", "cpu_dp", "configs/real_n3.ini", _sr("TSN3", False, True) + _5HN,
     {d: f"{WR}/run_TSN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 18000,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _SRV}),
    ("real_tsn3r_r8_fp64_cpu_5h", "cpu_dp", "configs/real_n3.ini",
     _sr("TSN3", False, True) + _5HN + ["suite.restart_at=9000"],
     {d: f"{WR}/run_TSN3_r8/wrfout_{d}_2026-10-12_00:00:00" for d in ("d01", "d02")}, 18000,
     {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in _SRV}),
]

# the rows of docs/STATUS.md's table of the CPU FP64 cases (wrf_suite.py --status-table): case, configuration,
# duration
STATUS = [
    ('N1', 'one-way nest (both domains)', '3 parent steps'),
    ('N2', 'two-way nest (both domains)', '1 h'),
    ('N2S1 / N2S2', 'N2 with smooth_option 1 / 2 (smoothing of the fed-back fields, ht included)', '1 h'),
    ('N3F1 / N3M', 'N3 with d02 land use differing at the fed-back points / with MYNN and km_opt 4, 2', '3 parent steps'),
    ('N3', 'two-way nest with the P4 physics on both domains (physics feedback, nest ozone from the parent)', '1 h'),
    ('NMPN3 / NMPN3R', 'N3 with Noah-MP on both domains (WRF with the Registry fix of the Noah-MP integer fields\' nest interpolation); NMPN3R restarted at 30 min', '3 parent steps, 1 h'),
    ('TAN3 / TAN3R', 'N3 with the aerosol-aware Thompson (mp_physics 28) on both domains (nest aerosols from the parent, fed back); TAN3R restarted at 30 min', '3 parent steps, 1 h'),
    ('P3N3 / P3N3R / P3NCN3', 'N3 with P3 (mp_physics 50; P3NCN3: 51) on both domains (TH_OLD / QV_OLD fed back and smoothed); P3N3R restarted at 30 min', '3 parent steps, 1 h'),
    ('RUCN3 / RUCN3R', 'N3 with the RUC LSM (9 soil levels) on both domains, inputs from real.exe with RUC (RUCLSMINIT on the parent after the feedback); RUCN3R restarted at 30 min', '3 parent steps, 1 h'),
    ('UCN3', 'N3 with the single-layer UCM (sf_urban_physics 1) on both domains (urban_var_init on the parent after the feedback)', '3 parent steps, 1 h'),
    ('LKN3 / LKN3R', 'N3 with the CLM lake model (sf_lake_physics 1) on both domains (lakeini on the parent after the feedback); LKN3R restarted at 30 min', '3 parent steps, 1 h'),
    ('LKN3M', 'LKN3 with lake points of one domain only under the nest (the nest LAKEMASK changed at three points)', '3 parent steps, 1 h'),
    ('NSN3 / NSN3R', 'N3 with the NSSL 2-moment microphysics (mp_physics 18) on both domains; NSN3R restarted at 30 min', '3 parent steps, 1 h'),
    ('D6N3 / D6N3R / D5N3', 'N3 with WDM6 / WDM5 (mp_physics 16 / 14) on both domains; D6N3R restarted at 30 min', '3 parent steps, 1 h'),
    ('D6HN3 / D6CN3', 'D6N3 with hail_opt 1 / ccn_conc 3e8', '3 parent steps'),
    ('TWN3 / TWN3R / TW2N3', 'N3 with topo_wind 1 (VAR_SSO = VAR**2) / 2 on both domains; TWN3R restarted at 30 min', '3 parent steps, 1 h'),
    ('SRN3 / SRN3R / TSN3 / TSN3R', 'N3 with slope_rad 1 / slope_rad 1 + topo_shading 1 on both domains through sunrise; *R restarted at 150 min', '3 parent steps, 5 h'),
]

# the data tars (tests/verify/vm_data.txt) each case reads, in that file's order (tests/verify/case_data.py
# derives them from the tars' file lists; tools/colab/colab_suite.sh --cases fetches only these)
DATA = {
    'real_n1_r8_fp64_cpu': 'suite_data.tar,v05_files_data.tar',
    'real_n1_r8_fp64_cuda': 'suite_data.tar,v05_files_data.tar',
    'real_n1_fp32_1h': 'port_fp32r4_data.tar',
    'real_n1_fp32_cpu': 'fp32id4_data.tar',
    'real_n1_fp32_cpu_1h': 'fp32id4_data.tar',
    'real_n3_fp32_cpu': 'fp32id4_data.tar',
    'real_n3_fp32_cpu_1h': 'fp32id4_data.tar',
    'real_n2_r8_fp64_cpu': 'suite_data.tar,v05_files_data.tar',
    'real_n2_r8_fp64_cpu_1h': 'v05_suite_refs.tar,v05_files_links.tar',
    'real_n2s1_r8_fp64_cpu': 'nest_data.tar,v05_files_data.tar,v05_files_links.tar',
    'real_n2s1_r8_fp64_cpu_1h': 'nest_data.tar,v05_suite_refs.tar',
    'real_n2s1_r8_fp64_cuda_1h': 'nest_data.tar,v05_suite_refs.tar',
    'real_n2s2_r8_fp64_cpu': 'nest_data.tar,v05_files_data.tar,v05_files_links.tar',
    'real_n2s2_r8_fp64_cpu_1h': 'nest_data.tar,v05_suite_refs.tar',
    'real_n2s2_r8_fp64_cuda_1h': 'nest_data.tar,v05_suite_refs.tar',
    'real_n3_r8_fp64_cpu': 'n3_data.tar,v05_suite_refs.tar',
    'real_n3f1_r8_fp64_cpu': 'port_gem78_data.tar',
    'real_n3m_r8_fp64_cpu': 'n3_data.tar,v05_suite_refs.tar,port_gem14_data.tar',
    'real_n3_r8_fp64_cpu_1h': 'n3_data.tar,v05_suite_refs.tar',
    'real_nmpn3_r8_fp64_cpu': 'v17nmn_data.tar',
    'real_nmpn3_r8_fp64_cpu_1h': 'v17nmn_data.tar',
    'real_nmpn3r_r8_fp64_cpu_1h': 'v17nmn_data.tar',
    'real_tan3_r8_fp64_cpu': 'v17tan_data.tar',
    'real_tan3_r8_fp64_cpu_1h': 'v17tan_data.tar',
    'real_tan3r_r8_fp64_cpu_1h': 'v17tan_data.tar',
    'real_p3n3_r8_fp64_cpu': 'v17p3n_data.tar',
    'real_p3n3_r8_fp64_cpu_1h': 'v17p3n_data.tar',
    'real_p3n3r_r8_fp64_cpu_1h': 'v17p3n_data.tar',
    'real_p3ncn3_r8_fp64_cpu_1h': 'v17p3n_data.tar',
    'real_rucn3_r8_fp64_cpu': 'v17rucn_data.tar',
    'real_rucn3_r8_fp64_cpu_1h': 'v17rucn_data.tar',
    'real_rucn3r_r8_fp64_cpu_1h': 'v17rucn_data.tar',
    'real_ucn3_r8_fp64_cpu': 'v17ucmn_data.tar',
    'real_ucn3_r8_fp64_cpu_1h': 'v17ucmn_data.tar',
    'real_lkn3_r8_fp64_cpu': 'v17lakn_data.tar',
    'real_lkn3_r8_fp64_cpu_1h': 'v17lakn_data.tar',
    'real_lkn3r_r8_fp64_cpu_1h': 'v17lakn_data.tar',
    'real_lkn3m_r8_fp64_cpu': 'v17lakn_data.tar',
    'real_lkn3m_r8_fp64_cpu_1h': 'v17lakn_data.tar',
    'real_nsn3_r8_fp64_cpu': 'v17nssln_data.tar',
    'real_nsn3_r8_fp64_cpu_1h': 'v17nssln_data.tar',
    'real_nsn3r_r8_fp64_cpu_1h': 'v17nssln_data.tar',
    'real_d6n3_r8_fp64_cpu': 'v17wdmn_data.tar',
    'real_d6n3_r8_fp64_cpu_1h': 'v17wdmn_data.tar',
    'real_d6n3r_r8_fp64_cpu_1h': 'v17wdmn_data.tar',
    'real_d5n3_r8_fp64_cpu': 'v17wdmn_data.tar',
    'real_d5n3_r8_fp64_cpu_1h': 'v17wdmn_data.tar',
    'real_d6hn3_r8_fp64_cpu': 'v17wdmo_data.tar',
    'real_d6cn3_r8_fp64_cpu': 'v17wdmo_data.tar',
    'real_twn3_r8_fp64_cpu': 'v17topn_data.tar',
    'real_twn3_r8_fp64_cpu_1h': 'v17topn_data.tar',
    'real_twn3r_r8_fp64_cpu_1h': 'v17topn_data.tar',
    'real_tw2n3_r8_fp64_cpu': 'v17topn_data.tar',
    'real_tw2n3_r8_fp64_cpu_1h': 'v17topn_data.tar',
    'real_srn3_r8_fp64_cpu': 'v17srn_data.tar',
    'real_srn3_r8_fp64_cpu_5h': 'v17srn_data.tar',
    'real_srn3r_r8_fp64_cpu_5h': 'v17srn_data.tar',
    'real_tsn3_r8_fp64_cpu': 'v17srn_data.tar',
    'real_tsn3_r8_fp64_cpu_5h': 'v17srn_data.tar',
    'real_tsn3r_r8_fp64_cpu_5h': 'v17srn_data.tar',
}

# CUDA FP64 twins (tolerance 0) of the cases of v1.6.1 / v1.6.2 that had only cpu_dp ones: the same configuration,
# reference and variables (cases.gpu_twin_gaps: wrf_suite.py --cuda-dp skipped them)
_GPU_TWINS = ("nmpn3", "nmpn3r", "tan3", "tan3r", "p3n3", "p3n3r", "p3ncn3", "rucn3", "rucn3r", "ucn3", "lkn3", "lkn3r",
              "lkn3m", "nsn3", "nsn3r", "d6n3", "d6n3r", "d5n3", "d6hn3", "d6cn3", "twn3", "twn3r", "tw2n3", "srn3",
              "srn3r", "tsn3", "tsn3r", "pl1", "pl2", "zl1", "zl2")
_names = {c[0] for c in CASES}
_twins = [(c[0].replace("_fp64_cpu", "_fp64_cuda"), "cuda_dp") + tuple(c[2:]) for c in CASES
          if c[1] == "cpu_dp" and c[0].split("_")[1] in _GPU_TWINS and c[0].replace("_fp64_cpu", "_fp64_cuda") not in _names]
CASES += _twins
DATA.update({t[0]: DATA[t[0].replace("_fp64_cuda", "_fp64_cpu")] for t in _twins})

# CPU FP32 against WRF real*4, bit for bit (each also a cuda_sp_id case, cases/__init__.py), of the nest physics
# proven in FP32 on a single domain (Noah-MP NMP1, the aerosol-aware Thompson C01, WDM6 / WDM5 P4D6 / P4D5): the
# FP64 case's configuration and variables on run_<CASE>_r4, WRF 4.8.0 real*4 (wrfref flavor r4, tag v17fp32n; data
# v17fp32n_data.tar) from run_N3_cpu_sp's real*4 inputs (TAN3: base_TAN3SP, those with run_C01_cpu_sp's
# CCN_ACTIVATE.BIN); 3 parent steps, 1 h, and restarted at 30 min (wrfrst at 30 min in the real*4 runs)
_FP32N = ("nmpn3", "nmpn3r", "tan3", "tan3r", "d6n3", "d6n3r", "d5n3")
# RUC (RUCN3, the nest's real*4 9-level input from real.exe real*4 on met_N3), NSSL and P3 on nests: tag v17fp32s,
# data v17fp32s_data.tar
_FP32S = ("rucn3", "rucn3r", "nsn3", "nsn3r", "p3n3", "p3n3r")
# the lake model (LKN3 / LKN3R, LKN3M: base_LKN3MR4, run_N3_cpu_sp's inputs with the nest's LAKEMASK changed as
# base_LKN3M's) and the UCM (UCN3: base_UCN3R4, run_N3_cpu_sp's inputs with SF_URBAN_PHYSICS = 1 and WRF 4.8.0's
# URBPARM.TBL) on nests: tag v17fp32lu, data v17fp32lu_data.tar
_FP32LU = ("lkn3", "lkn3r", "lkn3m", "ucn3")


def _r4(x):
    if isinstance(x, dict):
        return {k: _r4(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return type(x)(_r4(v) for v in x)
    if isinstance(x, str):
        import re
        return re.sub(r"/run_([A-Z0-9]+)_r8(d8)?\b", r"/run_\1_r4", x)
    return x


_fp32n = [(c[0].replace("_r8_fp64_cpu", "_fp32_cpu"), "cpu_sp", c[2], _r4(c[3]), _r4(c[4])) + tuple(c[5:])
          for c in CASES if c[1] == "cpu_dp" and c[0].split("_")[1] in _FP32N + _FP32S + _FP32LU and "_r8_fp64_cpu" in c[0]]
CASES += _fp32n
DATA.update({c[0]: 'v17fp32s_data.tar' if c[0].split("_")[1] in _FP32S else
             'v17fp32lu_data.tar' if c[0].split("_")[1] in _FP32LU else 'v17fp32n_data.tar' for c in _fp32n})
