#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Nest combinations CPPWRF refuses with a clear error instead of writing output that differs from WRF's.

On N3s (configs/real_n3_steps.ini, d02 at (40, 30), ratio 3) with d02 moved one cell east after a minute:
 - observation nudging on the moving nest (d02.fdda_obs_nudge_opt = 1): WRF's should_not_move disables the nest's
   movement (mediation_nest_move.F, "Observation nudging can not be specified with moving nests"); CPPWRF moved it;
 - passive tracers (tracers.names): a move does not interpolate them onto the uncovered strip;
 - the same nest without either starts (the check is not a blanket refusal of moving nests).
In the FP32 build also: a nest of a nest whose time step rounds differently from WRF real*4's (d01 dt 20 s, ratios
3, 3) is refused; in the FP64 build that configuration passes the check (domain 3 is not opened here: the time step
check is in the nest specification, before any input is read), also with d02's dt given as 6.666666667.

  nest_guard_test.py CPPWRF_BINARY WORK_DIR   (from the repository root; exit 77 without
                                              ${CPPWRF_WRF_RUNS}/run_N3s_r8/wrfinput_d01 or without NetCDF)
"""
import os
import shutil
import subprocess
import sys

MOVE = ["domains.num_moves=1", "domains.move_id=2", "domains.move_interval=1", "domains.move_cd_x=1",
        "domains.move_cd_y=0"]


def main():
    binary, work = sys.argv[1], sys.argv[2]
    data = os.path.join(os.environ.get("CPPWRF_WRF_RUNS", ""), "run_N3s_r8")
    if not os.path.isfile(os.path.join(data, "wrfinput_d01")):
        print(f"skip: no {data}/wrfinput_d01")
        return 77
    fails = 0

    def run(name, sets):
        d = os.path.join(work, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        cmd = [binary, "configs/real_n3_steps.ini", "--set", f"output.dir={d}", "--set", f"real.dir={data}",
               "--set", f"phys.table_dir={data}", "--set", "run.run_time=60", "--set", "output.diag_interval=1000"]
        for s in sets:
            cmd += ["--set", s]
        r = subprocess.run(cmd, capture_output=True, text=True)
        out = r.stdout + r.stderr
        if "require NetCDF" in out or "requires NetCDF" in out:
            print("skip: no NetCDF in this build")
            sys.exit(77)
        return r.returncode, out

    def expect(name, sets, message):
        nonlocal fails
        rc, out = run(name, sets)
        ok = (rc != 0 and message in out) if message else rc == 0
        tail = out.strip().splitlines()[-1:] if out.strip() else []
        print(f"{'ok  ' if ok else 'FAIL'} {name}: exit {rc} {tail}")
        fails += not ok

    expect("move_obs", MOVE + ["d02.fdda_obs_nudge_opt=1", "fdda.max_obs=1000"],
           "moving nests with observation nudging (obs_nudge_opt = 1) are not supported")
    expect("move_tracer", MOVE + ["tracers.names=tr1"], "moving nests with passive tracers (tracers.names)")
    expect("move_plain", MOVE, None)

    # the time step check (parse_nest_specs) needs no domain-3 input: it stops before reading any in the FP32 build;
    # in the FP64 build the run goes on and stops at the missing wrfinput_d03 instead
    deep = ["time.dt=20", "d02.dt=6.666666666666667", "domains.max_dom=3", "d03.parent_id=2",
            "d03.i_parent_start=10", "d03.j_parent_start=10", "d03.parent_grid_ratio=3",
            "d03.parent_time_step_ratio=3", "d03.wrfinput=wrfinput_d03"]
    rc, out = run("deep_dt", deep)
    fp32 = "float32" in subprocess.run([binary, "--version"], capture_output=True, text=True).stdout
    msg = "differs from WRF real*4's (the parent's real dt / parent_time_step_ratio)"
    ok = (msg in out) == fp32 and rc != 0
    print(f"{'ok  ' if ok else 'FAIL'} deep_dt ({'FP32' if fp32 else 'FP64'}): exit {rc} "
          f"{out.strip().splitlines()[-1:] if out.strip() else []}")
    fails += not ok
    # a [d02] dt equal to 20 / 3 within rounding (6.666666667): the exact quotient is kept, so the FP64 build does not
    # stop with the FP32 build's time step error (it did: d02's dt replaced the quotient and d03's differed)
    rc, out = run("deep_dt_rounded", [s if not s.startswith("d02.dt=") else "d02.dt=6.666666667" for s in deep])
    ok = (msg in out) == fp32 and rc != 0
    print(f"{'ok  ' if ok else 'FAIL'} deep_dt_rounded ({'FP32' if fp32 else 'FP64'}): exit {rc} "
          f"{out.strip().splitlines()[-1:] if out.strip() else []}")
    fails += not ok
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
