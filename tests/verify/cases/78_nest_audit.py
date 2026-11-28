# SPDX-License-Identifier: GPL-3.0-or-later
"""Nests of the nesting audit against WRF v4.8.0 (drop-in runs of WRF's own run directories, tools/cppwrf-wrf).
References tests/verify/refs/nest_audit_refs.txt (cppwrf-data wrfref, portable), data auda2_data.tar:
- AU2DT: N3 (d02 at (40, 30) of d01, ratio 3, the P4 physics) from WRF real*4's inputs with d01 dt = 20 s, so d02's
  dt is real*4's 20 / 3 s, against WRF real*4 (CPU FP32): solve_em's dt_rk = grid%dt / 3. and dts = grid%dt / 6. and
  bdy_interp's rdt = 1.D0 / cdt from the REAL time step (dividing the double 20 / 3 first was 1 ulp off from the first
  nest step: 56 fields of both domains differed);
- AU2N3T: N3T (d03 inside d02 inside d01, ratios 3, d03 dt 20 / 3 s) for 3 min with d03's history every 20 s:
  in domain 1's last step, integrate's should_do_last_io writes d03's ringing frame in med_last_solve_io after every
  d02 step and again in the next med_before_solve_io (the ringer stays on): the second write of a time rewrites its
  record (the netCDF layer's GetTimeIndex), but counts as a frame of frames_per_outfile (10), so d03's tenth write
  (2:40, the first of two) closes wrfout_d03_..._00:00:00 and the second opens wrfout_d03_..._00:02:40.

CASES: see tests/verify/cases/__init__.py."""
from cases.common import WR  # noqa: F401

_D = "2026-10-12_00:00:00"
_N3 = {f"{d}.{v}": 0.0 for d in ("d01", "d02") for v in ("U", "W", "THM", "QV", "MU")}
_N3T = {f"{d}.{v}": 0.0 for d in ("d01", "d02", "d03") for v in ("U", "W", "THM", "QV", "MU")}

CASES = [
    ("dropin_au2dt_fp32_cpu", "cpu_sp", f"dropin:{WR}/run_AU2DT_cpu_sp", [],
     {d: f"{WR}/run_AU2DT_cpu_sp/wrfout_{d}_{_D}" for d in ("d01", "d02")}, 180, _N3),
    ("dropin_au2n3t_r8_fp64_cpu", "cpu_dp", f"dropin:{WR}/run_AU2N3T_r8", [],
     {d: f"{WR}/run_AU2N3T_r8/wrfout_{d}_{_D}" for d in ("d01", "d02", "d03")}, 180, _N3T),
    ("dropin_au2n3t_r8_fp64_cuda", "cuda_dp", f"dropin:{WR}/run_AU2N3T_r8", [],
     {d: f"{WR}/run_AU2N3T_r8/wrfout_{d}_{_D}" for d in ("d01", "d02", "d03")}, 180, _N3T),
]

STATUS = [
    ('AU2N3T', 'N3T for 3 min with d03\'s history every 20 s (med_last_solve_io of a nest of a nest in domain 1\'s last '
     'step: the rewritten record, frames_per_outfile)', '3 min'),
]

DATA = {c[0]: 'auda2_data.tar' for c in CASES}
