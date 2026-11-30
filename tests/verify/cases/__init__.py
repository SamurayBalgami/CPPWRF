# SPDX-License-Identifier: GPL-3.0-or-later
"""The cases of tests/verify/wrf_suite.py, one file per group: NN_<group>.py (loaded in the order of their names, so
the case order is fixed; a new group takes a free number) defines CASES, a list of
  (name, binary key, config, extra --set, WRF wrfout, time [s], {var: max rel L2 (whole domain)})
(binary key cpu_dp, cpu_sp (the CPU FP32 build, against WRF real*4 references; each also derived as a cuda_sp_id case,
below), cuda_dp or cuda (the fast CUDA FP32 build, -DCPPWRF_CUDA_FP32_IDENTITY=OFF); WRF wrfout: a file, or
{domain: file} for nests; tolerances all 0.0: compared
exactly in every variable of the wrfout file, the list names the variables that matter most for the case). A config
"dropin:<WRF run directory>" runs tools/cppwrf-wrf in a copy of that directory instead (wrf_suite.dropin_spec).
A group file may define STATUS, its rows of docs/STATUS.md's table of the CPU FP64 cases (wrf_suite.py
--status-table), and DATA, the data tars (tests/verify/vm_data.txt) each case reads, {name: "TAR,TAR"} in
vm_data.txt's order (tests/verify/case_data.py derives and checks them; tools/colab/colab_suite.sh --cases fetches
only those). restarts.py defines RESTARTS, the restart checks, and DATA for wrf_suite.py's special checks (Straka, the
restart checks). Case names are unique."""
import glob
import importlib.util
import os
import sys

_DIR = os.path.dirname(os.path.abspath(__file__))
if os.path.dirname(_DIR) not in sys.path:  # the group files import cases.common
    sys.path.insert(0, os.path.dirname(_DIR))


def _load(path):
    spec = importlib.util.spec_from_file_location(f"cases._{os.path.basename(path)[:-3]}", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


GROUPS = [_load(p) for p in sorted(glob.glob(os.path.join(_DIR, "[0-9][0-9]_*.py")))]
CASES = [c for g in GROUPS for c in g.CASES]
STATUS = [r for g in GROUPS for r in getattr(g, "STATUS", [])]
_dup = sorted({c[0] for c in CASES if [x[0] for x in CASES].count(c[0]) > 1})
if _dup:
    raise SystemExit(f"tests/verify/cases: case names defined twice: {', '.join(_dup)}")
from cases.restarts import RESTARTS  # noqa: E402,F401
import cases.restarts as _restarts  # noqa: E402
# the data tars each case and special check reads ("TAR,TAR" in tests/verify/vm_data.txt's order)
DATA = {n: t for g in GROUPS + [_restarts] for n, t in getattr(g, "DATA", {}).items()}
# The default CUDA FP32 identity build (CMake CPPWRF_CUDA_FP32_IDENTITY=ON by default; wrf_suite.py --cuda-sp-id):
# every cpu_sp case again on the GPU (key cuda_sp_id), against the same WRF real*4 reference at tolerance 0;
# real_p1_fp32_cpu -> real_p1_fp32_cuda_id. Its data are the cpu_sp case's.


def _id_name(n):
    return n.replace("_cpu", "_cuda_id", 1) if "_cpu" in n else n + "_cuda_id"


_ID = [(_id_name(c[0]), "cuda_sp_id") + tuple(c[2:]) for c in CASES if c[1] == "cpu_sp"]
CASES += _ID
DATA.update({_id_name(c[0]): DATA[c[0]] for c in CASES if c[1] == "cpu_sp" and c[0] in DATA})


# GPU blind spots: wrf_suite.py --cuda-dp runs only the cuda_dp cases, so a configuration with only cpu_dp cases is
# never run on the GPU. Every case tag (real_<tag>_...) with a cpu_dp case needs a cuda_dp case of the same tag,
# unless it is listed here with the reason (a CPU-only feature, or a variant whose code the GPU suite runs through
# another tag's case). tests/verify/selftest.py fails on a tag missing from both; wrf_suite.py --cuda-dp prints them.
NO_GPU_TWIN = {
    "bl1": "BouLac restart check only (real_bl1_r8_fp64_cpu_1h_rst); BouLac runs on the GPU in BL4",
    "g9f2": "output metadata (global attributes) of A09's run; the A09 physics has its cuda_dp case",
    "g9f6c": "output metadata of N3 steps; N3 has its cuda_dp cases",
    "m4c5": "MSKF with cudt 5, a variant of M4 (cuda_dp case real_m4_r8_fp64_cuda_1h)",
    "n3f1": "fed-back land use at the nest's start (host code at the nest's initialisation, the same on the GPU)",
    "n3m": "MYNN on nests: the domains' scalars paired by name (host code); MYNN runs on the GPU in its own cases",
    "ob1r": "observation nudging restart check (OB1R against WRF restarted); OB1 has its cuda_dp case",
    "p4bmj": "BMJ in P4, a variant of the BMJ cases with cuda_dp twins (P9BMJ)",
    "p9bmj5": "BMJ with cudt 5, a variant of P9BMJ (its cuda_dp case)",
    "q1": "QNSE PBL; the GPU suite runs QNSE in Q4",
    "q1m": "QNSE with mfshconv 1; the GPU suite runs it in Q4M",
    "skvr": "skin SST restart check (6 h); SKV has its cuda_dp case",
}


def _tag(name):
    return name.split("_")[1] if name.startswith("real_") and name.count("_") >= 2 else None


def gpu_twin_gaps(cases=None):
    """The case tags with a cpu_dp case and no cuda_dp case, not in NO_GPU_TWIN (sorted); and the NO_GPU_TWIN tags
    that have a cuda_dp case now or no case at all (stale entries)."""
    cases = CASES if cases is None else cases
    cpu = {_tag(c[0]) for c in cases if c[1] == "cpu_dp"} - {None}
    gpu = {_tag(c[0]) for c in cases if c[1] == "cuda_dp"} - {None}
    gaps = sorted(cpu - gpu - set(NO_GPU_TWIN))
    stale = sorted(t for t in NO_GPU_TWIN if t in gpu or t not in cpu)
    return gaps, stale
