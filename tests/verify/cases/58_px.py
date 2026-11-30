# SPDX-License-Identifier: GPL-3.0-or-later
"""The Pleim-Xiu land surface model (sf_surface_physics = 7, phys/module_sf_pxlsm.F, 2 soil layers) under the
Pleim-Xiu surface layer and the ACM2 PBL: PX1 = P4 with PX instead of Noah (ACM7's surface layer and PBL), PX1M = PX1
with pxlsm_modis_veg = 1 (LAI and VEGFRA of the input instead of the PX tables). Each against its WRF v4.8.0 real*8
run on real.exe's Pleim-Xiu input from run_P4_r8's met_em files with IMPERV / CANFRA added (tests/verify/refs/
px_refs.txt; wrfrst at 30 min).

CASES: see tests/verify/cases/__init__.py."""
from cases.common import WR  # noqa: F401

_D = "2026-10-12_00:00:00"
_T = {"U": 0.0, "V": 0.0, "W": 0.0, "PH": 0.0, "THM": 0.0, "QV": 0.0, "MU": 0.0, "PBLH": 0.0, "HFX": 0.0, "UST": 0.0,
      "TSK": 0.0, "SMOIS": 0.0, "TSLB": 0.0}
_1H = ["run.run_time=3600", "output.out_interval=10", "output.diag_interval=10"]
_C = "configs/real_px1_r8.ini"

CASES = []
for _n, _x in (("PX1", []), ("PX1M", ["phys.pxlsm_modis_veg=1"])):
    _run, _c = f"{WR}/run_{_n}_r8", _n.lower()
    CASES += [
        # 3 steps (history every step), 1 h, and 1 h restarted at 30 min (its wrfrst identical to WRF's)
        (f"real_{_c}_r8_fp64_cpu", "cpu_dp", _C, (["real.dir=" + _run + "/steps"] if _x else []) + _x,
         f"{_run}/steps/wrfout_d01_{_D}", 180, _T),
        (f"real_{_c}_r8_fp64_cpu_1h", "cpu_dp", _C, ["real.dir=" + _run] + _x + _1H, f"{_run}/wrfout_d01_{_D}", 3600, _T),
        (f"real_{_c}_r8_fp64_cpu_1h_rst", "cpu_dp", _C, ["real.dir=" + _run] + _x + _1H + ["suite.restart_at=1800"],
         f"{_run}/wrfout_d01_{_D}", 3600, _T),
    ]
# CUDA FP64 twins (tolerance 0) of the CPU cases that are not restarted: the same configuration, overrides, reference
# and variables, kind cuda_dp
CASES += [(c[0].replace("_fp64_cpu", "_fp64_cuda"), "cuda_dp") + tuple(c[2:]) for c in list(CASES)
          if c[1] == "cpu_dp" and not c[0].endswith("_rst")]

STATUS = [
    ('PX1', 'P4 with the Pleim-Xiu LSM under the Pleim-Xiu surface layer and ACM2 (sf_surface_physics 7, 2 soil '
            'layers; restarted at 30 min)', '1 h'),
    ('PX1M', 'PX1 with pxlsm_modis_veg 1 (restarted at 30 min)', '1 h'),
]

DATA = {c[0]: 'v17px_data.tar' for c in CASES}
