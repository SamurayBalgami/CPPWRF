#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Options the FP32 build refuses because they have no WRF real*4 reference (proven against WRF -r8 only).

On P4 (configs/real_p4_r8.ini, one step): the time series (output.tslist; suite cases TS1 / TS2), the pressure- and
height-level diagnostics (diags.p_lev_diags / z_lev_diags; PL1, PL2, ZL1, ZL2), nwp_diagnostics = 1 (NWP1), the
Pleim-Xiu LSM (sf_surface_physics = 7; PX1, PX1M: the FP32 build stops before it reads P4's Noah input) and the
Ferrier-Aligo microphysics (mp_physics = 5; FER1, FERN: the FP32 build stops before it reads the input), the Goddard
4-ice microphysics (mp_physics = 7; GOD1, GODR: likewise). The
FP32 build must stop with "... supported in FP64 only (no real*4 reference)"; the FP64 build must not print that
refusal (a tslist run there writes the time series of the one station given).

  fp32_guard_test.py CPPWRF_BINARY WORK_DIR   (from the repository root; exit 77 without
                                              ${CPPWRF_WRF_RUNS}/run_P4_r8/steps/wrfinput_d01 or without NetCDF)
"""
import os
import shutil
import subprocess
import sys

REFUSAL = "supported in FP64 only (no real*4 reference)"


def main():
    binary, work = sys.argv[1], sys.argv[2]
    data = os.path.join(os.environ.get("CPPWRF_WRF_RUNS", ""), "run_P4_r8", "steps")
    if not os.path.isfile(os.path.join(data, "wrfinput_d01")):
        print(f"skip: no {data}/wrfinput_d01")
        return 77
    fp32 = "float32" in subprocess.run([binary, "--version"], capture_output=True, text=True).stdout
    os.makedirs(work, exist_ok=True)
    tslist = os.path.join(work, "tslist.txt")
    with open(tslist, "w") as f:  # WRF's tslist: three header lines, then name, prefix, lat, lon
        f.write("#-----------------------------------------------#\n# 24 characters for name | pfx |  LAT  |   LON  |\n"
                "#-----------------------------------------------#\n")
        f.write(f"{'Station one':<25} st1  39.000  -98.000\n")
    fails = 0

    def expect(name, sets, option):
        nonlocal fails
        d = os.path.join(work, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        cmd = [binary, "configs/real_p4_r8.ini", "--set", f"output.dir={d}", "--set", f"real.dir={data}",
               "--set", "run.run_time=60", "--set", "output.diag_interval=1000"]
        for s in sets:
            cmd += ["--set", s]
        r = subprocess.run(cmd, capture_output=True, text=True)
        out = r.stdout + r.stderr
        if "require NetCDF" in out or "requires NetCDF" in out:
            print("skip: no NetCDF in this build")
            sys.exit(77)
        refused = REFUSAL in out and option in out
        ok = (r.returncode != 0 and refused) if fp32 else not refused
        tail = out.strip().splitlines()[-1:] if out.strip() else []
        print(f"{'ok  ' if ok else 'FAIL'} {name} ({'FP32' if fp32 else 'FP64'}): exit {r.returncode} {tail}")
        fails += not ok

    expect("tslist", [f"output.tslist={tslist}"], "output.tslist")
    expect("p_lev", ["diags.p_lev_diags=1", "diags.press_levels=85000,50000", "output.auxhist23=true",
                     "output.auxhist23_interval=1", "output.format=wrfout"], "diags.p_lev_diags")
    expect("z_lev", ["diags.z_lev_diags=1", "diags.z_levels=1000,3000", "output.auxhist22=true",
                     "output.auxhist22_interval=1", "output.format=wrfout"], "diags.z_lev_diags")
    expect("nwp", ["phys.nwp_diagnostics=1", "phys.nwp_history_interval=1", "phys.do_radar_ref=1"],
           "phys.nwp_diagnostics")
    expect("px", ["phys.sf_surface_physics=7", "phys.sf_sfclay_physics=7", "phys.bl_pbl_physics=7",
                  "phys.num_soil_layers=2"], "sf_surface_physics=7")
    expect("fer", ["phys.mp_physics=5", "moist.species=qv,qc,qr,qi,qt"], "mp_physics=5")
    expect("god", ["phys.mp_physics=7", "moist.species=qv,qc,qr,qi,qs,qg,qh"], "mp_physics=7")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
