# SPDX-License-Identifier: GPL-3.0-or-later
"""The Goddard 4-ice microphysics (mp_physics = 7, phys/module_mp_gsfcgce_4ice_nuwrf.F): GOD1 = P4 with Goddard
instead of WSM6 (Kain-Fritsch, YSU, Noah, RRTMG with Goddard's effective radii: use_mp_re = 1), GODR = GOD1 without
cumulus, with use_mp_re = 0 (RRTMG's own radii) and do_radar_ref = 1 (saticel_s's REFL_10CM at the history steps).
Each against its WRF v4.8.0 real*8 run on real.exe's input from run_P4_r8's met_em files (tests/verify/refs/
god_refs.txt; wrfrst at 30 min).

CASES: see tests/verify/cases/__init__.py."""
from cases.common import WR  # noqa: F401

_D = "2026-10-12_00:00:00"
_T = {"U": 0.0, "V": 0.0, "W": 0.0, "PH": 0.0, "THM": 0.0, "QV": 0.0, "MU": 0.0, "QCLOUD": 0.0, "QRAIN": 0.0,
      "QICE": 0.0, "QSNOW": 0.0, "QGRAUP": 0.0, "QHAIL": 0.0, "RAINNC": 0.0, "HAILNC": 0.0, "SR": 0.0,
      "RE_CLOUD_GSFC": 0.0, "RE_ICE_GSFC": 0.0, "PHYS_TOT": 0.0, "CLDFRA": 0.0, "SWDOWN": 0.0, "GLW": 0.0}
_TR = dict(_T, REFL_10CM=0.0)
_1H = ["run.run_time=3600", "output.out_interval=10", "output.diag_interval=10"]

CASES = []
for _n, _t in (("GOD1", _T), ("GODR", _TR)):
    _run, _c, _cfg = f"{WR}/run_{_n}_r8", _n.lower(), f"configs/real_{_n.lower()}_r8.ini"
    CASES += [
        # 3 steps (history every step), 1 h, and 1 h restarted at 30 min (its wrfrst identical to WRF's)
        (f"real_{_c}_r8_fp64_cpu", "cpu_dp", _cfg, [], f"{_run}/steps/wrfout_d01_{_D}", 180, _t),
        (f"real_{_c}_r8_fp64_cpu_1h", "cpu_dp", _cfg, ["real.dir=" + _run] + _1H, f"{_run}/wrfout_d01_{_D}", 3600, _t),
        (f"real_{_c}_r8_fp64_cpu_1h_rst", "cpu_dp", _cfg, ["real.dir=" + _run] + _1H + ["suite.restart_at=1800"],
         f"{_run}/wrfout_d01_{_D}", 3600, _t),
    ]
# CUDA FP64 twins (tolerance 0) of the CPU cases that are not restarted: the same configuration, overrides, reference
# and variables, kind cuda_dp
CASES += [(c[0].replace("_fp64_cpu", "_fp64_cuda"), "cuda_dp") + tuple(c[2:]) for c in list(CASES)
          if c[1] == "cpu_dp" and not c[0].endswith("_rst")]

STATUS = [
    ('GOD1', 'P4 with the Goddard 4-ice microphysics (mp_physics 7) instead of WSM6, its effective radii in RRTMG '
             '(restarted at 30 min)', '1 h'),
    ('GODR', 'GOD1 without cumulus, use_mp_re 0, do_radar_ref 1 (restarted at 30 min)', '1 h'),
]

DATA = {c[0]: 'v17god_data.tar' for c in CASES}
