# SPDX-License-Identifier: GPL-3.0-or-later
"""The Goddard 4-ice microphysics (mp_physics = 7, phys/module_mp_gsfcgce_4ice_nuwrf.F): GOD1 = P4 with Goddard
instead of WSM6 (Kain-Fritsch, YSU, Noah, RRTMG with Goddard's effective radii: use_mp_re = 1), GODR = GOD1 without
cumulus, with use_mp_re = 0 (RRTMG's own radii) and do_radar_ref = 1 (saticel_s's REFL_10CM at the history steps).
Each against its WRF v4.8.0 real*8 run on real.exe's input from run_P4_r8's met_em files (tests/verify/refs/
god_refs.txt; wrfrst at 30 min). GODV = V3 (Alps, 3 km, no cumulus, MYJ, Noah-MP) with Goddard instead of Thompson,
from run_V3_r8's inputs (wrfrst at 15 min): snow, graupel and hail reach the ground (SR, SNOWNCV, GRAUPELNCV, HAILNCV
into Noah-MP).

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
# GODV: 3 steps (history every step), 30 min, and 30 min restarted at 15 min
_RV, _CV = f"{WR}/run_GODV_r8", "configs/real_godv_r8.ini"
_TV = dict(_T, SNOWNC=0.0, GRAUPELNC=0.0, ACSNOW=0.0, SNOW=0.0, TSK=0.0)
CASES += [
    ("real_godv_r8_fp64_cpu", "cpu_dp", _CV, ["real.dir=" + f"{_RV}/steps", "run.run_time=54", "output.out_interval=1",
                                             "output.diag_interval=1"], f"{_RV}/steps/wrfout_d01_{_D}", 54, _TV),
    ("real_godv_r8_fp64_cpu_30min", "cpu_dp", _CV, [], f"{_RV}/wrfout_d01_{_D}", 1800, _TV),
    ("real_godv_r8_fp64_cpu_30min_rst", "cpu_dp", _CV, ["suite.restart_at=900"], f"{_RV}/wrfout_d01_{_D}", 1800, _TV),
]
# CUDA FP64 twins (tolerance 0) of the CPU cases that are not restarted: the same configuration, overrides, reference
# and variables, kind cuda_dp
CASES += [(c[0].replace("_fp64_cpu", "_fp64_cuda"), "cuda_dp") + tuple(c[2:]) for c in list(CASES)
          if c[1] == "cpu_dp" and not c[0].endswith("_rst")]

STATUS = [
    ('GOD1', 'P4 with the Goddard 4-ice microphysics (mp_physics 7) instead of WSM6, its effective radii in RRTMG '
             '(restarted at 30 min)', '1 h'),
    ('GODR', 'GOD1 without cumulus, use_mp_re 0, do_radar_ref 1 (restarted at 30 min)', '1 h'),
    ('GODV', 'V3 (3 km, Noah-MP, no cumulus) with the Goddard 4-ice microphysics (restarted at 15 min)', '30 min'),
]

DATA = {c[0]: 'v17godv_data.tar' if '_godv_' in c[0] else 'v17god_data.tar' for c in CASES}
