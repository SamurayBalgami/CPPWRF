# SPDX-License-Identifier: GPL-3.0-or-later
"""M: a domain four times P4's columns (the multi-GPU measurements, docs/MPI.md section 6).

CASES: see tests/verify/cases/__init__.py."""
from cases.common import WR  # noqa: F401

# M: 239 x 179 x 44 cells (1.88 M, 4.0 times P4) at 15 km, a Lambert domain centred at 39 N 35 E as the benchmark
# domain L (tools/bench/namelist.wps with e_we 240, e_sn 180): WPS 4.6.0 on the GFS 0.25 degree analysis and 6 h
# forecast of 2026-10-12 00 UTC, real.exe of WRF 4.8.0 real*8, P4's namelist and physics (KF, WSM6, YSU, Noah,
# RRTMG with radt 1). The reference: WRF 4.8.0 real*8 (serial) for 10 minutes, a wrfout frame every 5 minutes. The
# data tar also holds L's inputs (run_L_r8: 359 x 269 x 44, the same recipe with e_we 360, e_sn 270), timed only.
_M = ["real.dir=" + f"{WR}/run_M_r8", "run.run_time=600", "output.out_interval=5", "output.diag_interval=5"]
_REF = f"{WR}/run_M_r8/wrfout_d01_2026-10-12_00:00:00"
_TOL = {"U": 0.0, "V": 0.0, "W": 0.0, "PH": 0.0, "THM": 0.0, "QV": 0.0, "MU": 0.0}
CASES = [
    ("real_m_r8_fp64_cpu_10m", "cpu_dp", "configs/real_p4_r8.ini", list(_M), _REF, 600, dict(_TOL)),
    ("real_m_r8_fp64_cuda_10m", "cuda_dp", "configs/real_p4_r8.ini", list(_M), _REF, 600, dict(_TOL)),
]

# the rows of docs/STATUS.md's table of the CPU FP64 cases (wrf_suite.py --status-table): case, configuration,
# duration
STATUS = [
    ('M', 'P4 physics on 239 x 179 x 44 cells (4 x P4; WPS + real.exe), the domain of the multi-GPU timings', '10 min'),
]

# the data tars (tests/verify/vm_data.txt) each case reads
DATA = {c[0]: 'mgpu3_bench_data.tar' for c in CASES}
