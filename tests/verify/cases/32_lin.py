# SPDX-License-Identifier: GPL-3.0-or-later
"""The Purdue Lin microphysics (mp_physics = 2, phys/module_mp_lin.F): L4 = P4 (Kain-Fritsch, RRTMG LW / SW, YSU,
Noah) with Lin instead of WSM6, LINN3 = N3 with Lin on both domains, against WRF v4.8.0 real*8 runs, and L4 in FP32
against WRF real*4 (wrfref workflow of Xassemblianist/cppwrf-data, tag v17lin; data v17lin_data.tar: run_LIN4_r8
from run_P4_r8's inputs, run_LIN4_sp from run_P4_cpu_sp's (base_LIN4SP: those with the real*4 build's RRTMG
tables), run_LINN3_r8 from run_N3h_r8's; wrfrst at 30 min in the real*8 runs).

CASES: see tests/verify/cases/__init__.py."""
from cases.common import WR  # noqa: F401

_D = "2026-10-12_00:00:00"
_T = {"U": 0.0, "V": 0.0, "W": 0.0, "PH": 0.0, "THM": 0.0, "QV": 0.0, "MU": 0.0, "QCLOUD": 0.0, "QRAIN": 0.0,
      "QICE": 0.0, "QSNOW": 0.0, "QGRAUP": 0.0, "RAINNC": 0.0, "SNOWNC": 0.0, "GRAUPELNC": 0.0}
_TN = {f"{d}.{x}": 0.0 for d in ("d01", "d02") for x in ("U", "W", "THM", "QV", "QRAIN", "QSNOW", "QGRAUP", "RAINNC")}
_1H = ["run.run_time=3600", "output.out_interval=10", "output.diag_interval=10"]
_CFG = "configs/real_l4_r8.ini"
_RUN, _RSP, _RN3 = f"{WR}/run_LIN4_r8", f"{WR}/run_LIN4_sp", f"{WR}/run_LINN3_r8"
_N3 = ["real.dir=" + _RN3, "phys.table_dir=" + _RN3, "phys.mp_physics=2"]
_N3S = ["real.dir=" + f"{_RN3}/steps", "phys.table_dir=" + f"{_RN3}/steps", "phys.mp_physics=2"]

CASES = [
    # L4: 3 steps (history every step), 1 h, and 1 h restarted at 30 min (L4R: its wrfrst identical to WRF's)
    ("real_l4_r8_fp64_cpu", "cpu_dp", _CFG, [], f"{_RUN}/steps/wrfout_d01_{_D}", 180, _T),
    ("real_l4_r8_fp64_cpu_1h", "cpu_dp", _CFG, ["real.dir=" + _RUN] + _1H, f"{_RUN}/wrfout_d01_{_D}", 3600, _T),
    ("real_l4r_r8_fp64_cpu_1h", "cpu_dp", _CFG, ["real.dir=" + _RUN] + _1H + ["suite.restart_at=1800"],
     f"{_RUN}/wrfout_d01_{_D}", 3600, _T),
    # LINN3: 3 parent steps (history every parent step), 1 h, 1 h restarted at 30 min (LINN3R)
    ("real_linn3_r8_fp64_cpu", "cpu_dp", "configs/real_n3_steps.ini", _N3S,
     {d: f"{_RN3}/steps/wrfout_{d}_{_D}" for d in ("d01", "d02")}, 180, _TN),
    ("real_linn3_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _N3,
     {d: f"{_RN3}/wrfout_{d}_{_D}" for d in ("d01", "d02")}, 3600, _TN),
    ("real_linn3r_r8_fp64_cpu_1h", "cpu_dp", "configs/real_n3.ini", _N3 + ["suite.restart_at=1800"],
     {d: f"{_RN3}/wrfout_{d}_{_D}" for d in ("d01", "d02")}, 3600, _TN),
    # CPU FP32 against WRF real*4, bit for bit (3 minutes with history every step, 1 h); each also runs as a
    # cuda_sp_id case on the GPU (the CUDA FP32 identity build)
    ("real_l4_fp32_cpu", "cpu_sp", _CFG, ["real.dir=" + f"{_RSP}/steps"], f"{_RSP}/steps/wrfout_d01_{_D}", 180, _T),
    ("real_l4_fp32_cpu_1h", "cpu_sp", _CFG, ["real.dir=" + _RSP] + _1H, f"{_RSP}/wrfout_d01_{_D}", 3600, _T),
    # the fast CUDA FP32 build against the real*8 run: placeholder tolerances (WSM5's W5 values, about 3x the ones
    # measured on a G4); not yet run on a GPU
    ("real_l4_fp32_1h", "cuda", _CFG, ["real.dir=" + _RUN] + _1H, f"{_RUN}/wrfout_d01_{_D}", 3600,
     {"U": 1.9e-3, "W": 5.1e-2, "THM": 2.6e-5, "QV": 1.6e-3}),
]
# LINN3 in FP32 against WRF real*4 (wrfref flavor r4, tag v17fp32n; data v17fp32n_data.tar: run_LINN3_r4 from
# run_N3_cpu_sp's real*4 inputs, wrfrst at 30 min): the FP64 case's configuration and variables
_R4 = f"{WR}/run_LINN3_r4"
CASES += [(c[0].replace("_r8_fp64_cpu", "_fp32_cpu"), "cpu_sp", c[2], [x.replace(_RN3, _R4) for x in c[3]],
           {d: f.replace(_RN3, _R4) for d, f in c[4].items()}) + tuple(c[5:]) for c in list(CASES)
          if c[0].startswith("real_linn3") and c[1] == "cpu_dp"]
# CUDA FP64 twins (tolerance 0) of the CPU FP64 cases: the same configuration, reference and variables
CASES += [(c[0].replace("_fp64_cpu", "_fp64_cuda"), "cuda_dp") + tuple(c[2:]) for c in list(CASES)
          if c[1] == "cpu_dp"]

# the rows of docs/STATUS.md's table of the CPU FP64 cases (wrf_suite.py --status-table): case, configuration,
# duration
STATUS = [
    ('L4', 'P4 with the Purdue Lin microphysics (mp_physics 2) instead of WSM6; restarted at 30 min (L4R)', '1 h'),
    ('LINN3', 'N3 with Lin on both domains; restarted at 30 min (LINN3R)', '1 h'),
]

# the data tars (tests/verify/vm_data.txt) each case reads
DATA = {c[0]: 'v17fp32n_data.tar' if c[0].startswith('real_linn3') and '_fp32_' in c[0] else 'v17lin_data.tar'
        for c in CASES}
