#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The drop-in wrf.exe and the namelist checker (tools/cppwrf-wrf, tools/cppwrf-check; python/cppwrf/dropin.py) on a
tiny em_quarter_ss run (10 x 10 x 10 points, 5 steps of 12 s, a generated sounding): WRF's file names in the run
directory (history_outname, rst_outname), the rsl logs with WRF's timing lines and SUCCESS COMPLETE WRF, the exit
status and the FATAL message of an option without a port and of a failing model, a run resumed from its wrfrst file
with restart = .true., and the checker's exit status. The one-command tool cppwrf-run (tools/cppwrf-run, and
`cppwrf run` of the binary): the option it refuses by name before running, a directory without model inputs, a
namelist given under another name, the build chosen without a GPU, and the ideal run end to end.

  CPPWRF_BIN=<build>/cppwrf CPPWRF_REAL_BIN=<build>/src/init_real/cppwrf_real CPPWRF_TEST_DIR=<dir> \
      python3 -m unittest tests/tools/test_dropin.py
Without CPPWRF_BIN (CPPWRF_REAL_BIN) the model (cppwrf_real) runs are skipped. cppwrf-realexe is checked on its
failures only (no met_em files here): the FATAL message, the exit status, no SUCCESS line."""
import os
import shutil
import subprocess
import sys
import unittest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WRF = os.path.join(REPO, "tools", "cppwrf-wrf")
CHECK = os.path.join(REPO, "tools", "cppwrf-check")
REALEXE = os.path.join(REPO, "tools", "cppwrf-realexe")
RUN = os.path.join(REPO, "tools", "cppwrf-run")
BIN = os.environ.get("CPPWRF_BIN", "")
REAL_BIN = os.environ.get("CPPWRF_REAL_BIN", "")
WORK = os.environ.get("CPPWRF_TEST_DIR", os.path.join(REPO, "build", "dropin_test"))

NAMELIST = """&time_control
 run_minutes = 1, start_year = 0001, start_month = 01, start_day = 01, start_hour = 00, start_minute = 00,
 start_second = 00, end_year = 0001, end_month = 01, end_day = 01, end_hour = 01,
 history_interval_s = 24, frames_per_outfile = 2, restart = {restart}, restart_interval = 1,
 io_form_history = 2, io_form_restart = 2, {extra_tc}
/
&domains
 time_step = 12, max_dom = 1, e_we = 11, e_sn = 11, e_vert = 11, dx = 2000, dy = 2000, ztop = 20000,
/
&physics
 mp_physics = {mp}, ra_lw_physics = 0, ra_sw_physics = 0, sf_sfclay_physics = 0, sf_surface_physics = 0,
 bl_pbl_physics = 0, cu_physics = 0,
/
&dynamics
 hybrid_opt = 0, diff_opt = 1, km_opt = 1, damp_opt = 3, zdamp = 5000., dampcoef = 0.2, khdif = 500, kvdif = 500,
 time_step_sound = 6, non_hydrostatic = .true., moist_adv_opt = 1, scalar_adv_opt = 1, mix_full_fields = .true.,
/
&bdy_control
 periodic_x = .true., periodic_y = .true.,
/
&ideal
 ideal_case = 2,
/
"""


def sounding() -> str:
    """A conditionally unstable sounding in WRF's input_sounding format (surface p, theta, qv; then z, theta, qv, u, v)."""
    rows = ["1000.0 300.0 14.0"]
    for k in range(1, 41):
        z = 500.0 * k
        th = 300.0 + (3.0 * z / 1000.0 if z > 12000 else 1.0 * z / 1000.0)
        qv = max(14.0 * (1.0 - z / 12000.0), 0.0)
        rows.append(f"{z:.1f} {th:.3f} {qv:.4f} {min(z / 1000.0, 10.0) - 5.0:.3f} 0.0")
    return "\n".join(rows) + "\n"


def make_dir(name, restart=".false.", mp=1, extra_tc="", with_sounding=True):
    d = os.path.join(WORK, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(d, "namelist.input"), "w") as f:
        f.write(NAMELIST.format(restart=restart, mp=mp, extra_tc=extra_tc))
    if with_sounding:
        with open(os.path.join(d, "input_sounding"), "w") as f:
            f.write(sounding())
    return d


def run(tool, d, *args):
    env = dict(os.environ, OMP_NUM_THREADS="2", OMP_WAIT_POLICY="passive")
    return subprocess.run([sys.executable, tool, *args], cwd=d, env=env, capture_output=True, text=True)


def text(path):
    with open(path) as f:
        return f.read()


class Checker(unittest.TestCase):
    def test_supported(self):
        d = make_dir("check_ok")
        r = run(CHECK, d)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("CPPWRF runs this namelist", r.stdout)

    def test_not_ported(self):
        d = make_dir("check_bad", mp=24)
        r = run(CHECK, d, "namelist.input")
        self.assertEqual(r.returncode, 1)
        self.assertIn("NOT PORTED  &physics.mp_physics", r.stdout)
        self.assertIn("suggestion: use one of 0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 14, 16, 28", r.stdout)

    def test_json_and_missing(self):
        d = make_dir("check_json")
        r = run(CHECK, d, "--json")
        self.assertEqual(r.returncode, 0)
        self.assertIn('"status": "ported"', r.stdout)
        self.assertEqual(run(CHECK, d, "nonexistent.input").returncode, 2)

    def test_restart_io_form(self):
        # restart = .true. is translated as .false. (cppwrf-wrf resumes itself): what the translator would refuse with
        # it the checker refuses too (input_restart reads io_form_restart)
        d = make_dir("check_rst_io", restart=".true.")
        p = os.path.join(d, "namelist.input")
        with open(p) as f:
            t = f.read().replace("io_form_restart = 2", "io_form_restart = 1")
        with open(p, "w") as f:
            f.write(t)
        r = run(CHECK, d)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("io_form_restart", r.stdout)



def run_env(tool, d, *args, env_extra=None):
    env = dict(os.environ, OMP_NUM_THREADS="2", OMP_WAIT_POLICY="passive")
    env.update(env_extra or {})
    return subprocess.run([sys.executable, tool, *args], cwd=d, env=env, capture_output=True, text=True)


REAL_NAMELIST = """&time_control
 run_hours = 1, start_year = 2026, start_month = 10, start_day = 12, start_hour = 00,
 end_year = 2026, end_month = 10, end_day = 12, end_hour = 01, interval_seconds = 21600,
 history_interval = 60, frames_per_outfile = 1, io_form_history = 2, io_form_input = 2,
/
&domains
 time_step = 60, max_dom = 1, e_we = 20, e_sn = 20, e_vert = 30, dx = 12000, dy = 12000,
 num_metgrid_levels = 34, p_top_requested = 5000,
/
&physics
 mp_physics = {mp}, ra_lw_physics = 0, ra_sw_physics = 0, sf_sfclay_physics = 0, sf_surface_physics = 0,
 bl_pbl_physics = 0, cu_physics = 0,
/
&dynamics
 diff_opt = 1, km_opt = 4,
/
&bdy_control
 specified = .true.,
/
"""


def stand_in(bin_dir, name, backend, precision):
    """A shell script that answers --version as a cppwrf binary of this backend and precision does."""
    os.makedirs(bin_dir, exist_ok=True)
    p = os.path.join(bin_dir, name)
    with open(p, "w") as f:
        f.write(f'#!/bin/sh\n[ "$1" = --version ] && echo "cppwrf 0.0 commit stand-in backend {backend} precision '
                f'{precision}" && exit 0\nexit 3\n')
    os.chmod(p, 0o755)
    return p


class OneCommand(unittest.TestCase):
    """cppwrf-run's checks that need no model binary."""

    def real_dir(self, name, mp=1):
        d = os.path.join(WORK, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        with open(os.path.join(d, "namelist.input"), "w") as f:
            f.write(REAL_NAMELIST.format(mp=mp))
        return d

    def test_unported_option_named(self):
        d = self.real_dir("run_bad", mp=24)
        r = run_env(RUN, d)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("does not port these options", r.stderr)
        self.assertIn("mp_physics", r.stderr)
        self.assertEqual([f for f in os.listdir(d) if f.startswith(("rsl.", "wrfout"))], [])  # nothing ran

    def test_no_inputs(self):
        d = self.real_dir("run_noinput")
        # (without a binary a stand-in that answers --version; --mode is checked against the installed builds)
        exe = BIN if BIN and os.path.exists(BIN) else stand_in(os.path.join(WORK, "stand_in"), "cppwrf-cpu-fp64",
                                                                 "cpu", "float64")
        r = run_env(RUN, d, "--exe", exe)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("no model input", r.stderr)
        self.assertIn("wrfinput_d01 and wrfbdy_d01", r.stderr)
        self.assertIn("met_em.d01.2026-10-12_00:00:00.nc", r.stderr)

    def test_other_namelist_name(self):
        d = self.real_dir("run_name")
        shutil.copyfile(os.path.join(d, "namelist.input"), os.path.join(d, "namelist.wrf"))
        r = run_env(RUN, os.path.join(d, ".."), os.path.join(d, "namelist.wrf"))
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertIn("namelist.input", r.stderr)

    @unittest.skipUnless(BIN and os.path.exists(BIN), "CPPWRF_BIN (a cppwrf binary) not set")
    def test_auto_mode_without_gpu(self):
        # no GPU visible: the CPU build of the directory the binary is in, with the reason (a GPU-only build directory
        # has no CPU build to fall back to: cppwrf-run then refuses, which is correct)
        sys.path.insert(0, os.path.join(REPO, "python"))
        from cppwrf import _locate
        if not (_locate.mode_of(BIN) or "").startswith("cpu-"):
            self.skipTest(f"{BIN} is not a CPU build")
        d = make_dir("run_auto")
        # (no CPPWRF_EXE: it comes before the GPU check)
        r = run_env(RUN, d, "--dry-run", env_extra={"CUDA_VISIBLE_DEVICES": "", "HIP_VISIBLE_DEVICES": "",
                                                     "CPPWRF_BIN_DIR": os.path.dirname(BIN), "CPPWRF_EXE": ""})
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertRegex(r.stdout, r"build: cpu-fp(64|32) \(no GPU is visible\)")
        self.assertIn("steps: model", r.stdout)


@unittest.skipUnless(BIN and os.path.exists(BIN), "CPPWRF_BIN (a cppwrf binary) not set")
class OneCommandRun(unittest.TestCase):
    def test_ideal_end_to_end(self):
        d = make_dir("run_ideal")
        r = run_env(RUN, d, "--exe", BIN)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("SUCCESS COMPLETE WRF", text(os.path.join(d, "rsl.out.0000")))
        self.assertIn("files written", r.stdout)
        self.assertTrue(any(f.startswith("wrfout_d01_") for f in os.listdir(d)))

    def test_binary_run_subcommand(self):
        # `cppwrf run DIR` and `cppwrf DIR/namelist.input` hand over to cppwrf-run (tools/ next to ../ of a build dir,
        # else PATH): give it PATH
        d = make_dir("run_sub")
        env = dict(os.environ, OMP_NUM_THREADS="2", PATH=os.path.join(REPO, "tools") + os.pathsep + os.environ["PATH"])
        r = subprocess.run([BIN, "run", d, "--exe", BIN, "--dry-run"], env=env, capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("steps: model", r.stdout)
        r = subprocess.run([BIN, os.path.join(d, "namelist.input"), "--exe", BIN, "--dry-run"], env=env,
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("steps: model", r.stdout)

@unittest.skipUnless(BIN and os.path.exists(BIN), "CPPWRF_BIN (a cppwrf binary) not set")
class DropIn(unittest.TestCase):
    def test_run_names_logs(self):
        d = make_dir("run")
        r = run(WRF, d, "--exe", BIN)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr + text(os.path.join(d, "rsl.error.0000")))
        self.assertIn("d01 0001-01-01_00:01:00 wrf: SUCCESS COMPLETE WRF", r.stdout)
        files = sorted(os.listdir(d))
        # frames_per_outfile = 2 with a frame every 24 s: two history files, as WRF names them
        for f in ("wrfout_d01_0001-01-01_00:00:00", "wrfout_d01_0001-01-01_00:00:48", "wrfrst_d01_0001-01-01_00:01:00",
                  "rsl.out.0000", "rsl.error.0000"):
            self.assertIn(f, files)
        out = text(os.path.join(d, "rsl.out.0000"))
        self.assertIn("Timing for main: time 0001-01-01_00:00:12 on domain   1:", out)
        self.assertIn("Timing for Writing wrfout_d01_0001-01-01_00:00:48 for domain        1:", out)
        self.assertIn("Timing for Writing restart for domain        1:", out)
        self.assertEqual(out.rstrip("\n").splitlines()[-1], "d01 0001-01-01_00:01:00 wrf: SUCCESS COMPLETE WRF")
        self.assertIn("SUCCESS COMPLETE WRF", text(os.path.join(d, "rsl.error.0000")))
        # CPPWRF's own files: the configuration and run.json in cppwrf_work, no restart_<step>.nc by default
        self.assertTrue(os.path.exists(os.path.join(d, "cppwrf_work", "run.ini")))
        for root, _, fs in os.walk(d):
            self.assertFalse([f for f in fs if f.startswith("restart_")], root)
        self.assertFalse([f for f in files if f.startswith("d0")])

        # the same run resumed from its wrfrst file at minute 1... of a 1-minute run: WRF's restart = .true. with the
        # start date of the file and one more minute
        d2 = make_dir("resumed", restart=".true.")
        nl = text(os.path.join(d2, "namelist.input")).replace("start_minute = 00", "start_minute = 01")
        with open(os.path.join(d2, "namelist.input"), "w") as f:
            f.write(nl)
        os.symlink(os.path.join(d, "wrfrst_d01_0001-01-01_00:01:00"), os.path.join(d2, "wrfrst_d01_0001-01-01_00:01:00"))
        r = run(WRF, d2, "--exe", BIN)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr + text(os.path.join(d2, "rsl.error.0000")))
        self.assertIn("d01 0001-01-01_00:02:00 wrf: SUCCESS COMPLETE WRF", r.stdout)
        self.assertIn("wrfout_d01_0001-01-01_00:01:12", os.listdir(d2))  # WRF: no frame at the restart time

    def test_restart_timers_refused(self):
        # WRF's override_restart_timers / write_hist_at_0h_rst change a resumed run's alarms: not ported, refused
        for k in ("override_restart_timers", "write_hist_at_0h_rst"):
            d = make_dir(f"rst_{k}", restart=".true.", extra_tc=f"{k} = .true.,")
            r = run(WRF, d, "--exe", BIN)
            self.assertEqual(r.returncode, 1, k)
            err = text(os.path.join(d, "rsl.error.0000"))
            self.assertIn("FATAL CALLED", err)
            self.assertIn(f"{k} = .true. with restart = .true. is not supported", err)

    def test_outnames(self):
        d = make_dir("outnames", extra_tc="history_outname = 'hist_d<domain>_<date>.nc', "
                                          "rst_outname = 'rst_d<domain>_<date>',")
        r = run(WRF, d, "--exe", BIN)
        self.assertEqual(r.returncode, 0, text(os.path.join(d, "rsl.error.0000")))
        files = os.listdir(d)
        self.assertIn("hist_d01_0001-01-01_00:00:00.nc", files)
        self.assertIn("rst_d01_0001-01-01_00:01:00", files)

    def test_not_ported_option(self):
        d = make_dir("bad_option", mp=24)
        r = run(WRF, d, "--exe", BIN)
        self.assertEqual(r.returncode, 1)
        err = text(os.path.join(d, "rsl.error.0000"))
        self.assertIn("FATAL CALLED", err)
        self.assertIn("mp_physics = 24 (WSM7", err)
        self.assertNotIn("SUCCESS", err + r.stdout)
        self.assertFalse([f for f in os.listdir(d) if f.startswith("wrfout")])

    def test_model_failure(self):
        d = make_dir("no_sounding", with_sounding=False)
        r = run(WRF, d, "--exe", BIN)
        self.assertNotEqual(r.returncode, 0)
        err = text(os.path.join(d, "rsl.error.0000"))
        self.assertIn("FATAL CALLED", err)
        self.assertIn("input_sounding", err)
        self.assertNotIn("SUCCESS COMPLETE WRF", err)

    def test_wrong_mode(self):
        d = make_dir("wrong_mode")
        other = "gpu-fp32" if "float64" in subprocess.run([BIN, "--version"], capture_output=True, text=True).stdout \
            else "cpu-fp64"
        r = run(WRF, d, "--exe", BIN, "--mode", other)
        self.assertEqual(r.returncode, 1)
        self.assertIn(f"mode {other}", text(os.path.join(d, "rsl.error.0000")))


@unittest.skipUnless(REAL_BIN and os.path.exists(REAL_BIN), "CPPWRF_REAL_BIN (cppwrf_real) not set")
class RealExe(unittest.TestCase):
    def test_no_met_em(self):
        d = make_dir("realexe")
        r = run(REALEXE, d, "--exe", REAL_BIN)
        self.assertEqual(r.returncode, 1)
        err = text(os.path.join(d, "rsl.error.0000"))
        self.assertIn("FATAL CALLED", err)
        self.assertIn("met_em.d01.0001-01-01_00:00:00.nc not found", err)
        self.assertNotIn("SUCCESS COMPLETE REAL_EM INIT", err + r.stdout)

    def test_cppwrf_real_failure(self):
        # a met_em file that is not NetCDF: cppwrf_real's own error, passed on with its exit status
        d = make_dir("realexe_bad")
        open(os.path.join(d, "met_em.d01.0001-01-01_00:00:00.nc"), "w").write("not netcdf\n")
        r = run(REALEXE, d, "--exe", REAL_BIN)
        self.assertNotEqual(r.returncode, 0)
        err = text(os.path.join(d, "rsl.error.0000"))
        self.assertIn("FATAL CALLED", err)
        self.assertIn("cppwrf_real stopped with exit status", err)

    def test_unported_real_options(self):
        # real.exe fills LAKE_DEPTH, OM_*, ALBSI, SNOWSI, ICEDEPTH for these options (module_initialize_real.F);
        # cppwrf_real stops before reading met_em instead of writing their fields as zeros
        for opt, msg in (("sf_lake_physics = 1", "sf_lake_physics = 1 is not ported"),
                         ("sf_ocean_physics = 2", "sf_ocean_physics = 2 (3-D PWP ocean"),
                         ("seaice_albedo_opt = 2", "seaice_albedo_opt = 2 (ALBSI, FNDALBSI) is not ported"),
                         ("seaice_snowdepth_opt = 1", "seaice_snowdepth_opt = 1 (SNOWSI, FNDSNOWSI) is not ported"),
                         ("seaice_thickness_opt = 1", "seaice_thickness_opt = 1 (ICEDEPTH, FNDICEDEPTH) is not ported")):
            d = make_dir("realexe_" + opt.split()[0])
            p = os.path.join(d, "namelist.input")
            nml = text(p).replace(" cu_physics = 0,", f" cu_physics = 0, {opt},")
            with open(p, "w") as f:
                f.write(nml)
            r = subprocess.run([REAL_BIN, "--namelist", p, "--met-dir", d, "--out-dir", d], capture_output=True,
                               text=True)
            self.assertEqual(r.returncode, 1, opt)
            self.assertIn(msg, r.stderr, opt)
            self.assertNotIn("met_em", r.stderr, opt)




class VortexFollowing(unittest.TestCase):
    def test_translate_passes_the_build(self):
        # cppwrf-wrf --vortex-following: the namelist is translated as for a wrf.exe built with vortex following
        sys.path.insert(0, os.path.join(REPO, "python"))
        from cppwrf import namelist as nlm
        d = os.path.join(WORK, "vortex_nml")
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, "namelist.input")
        with open(p, "w") as f:
            f.write("&time_control input_from_file = .true., .true. /\n"
                    "&domains time_step = 60, max_dom = 2, e_we = 120, 121, e_sn = 90, 91, e_vert = 45, 45,"
                    " dx = 15000, dy = 15000, parent_id = 0, 1, i_parent_start = 1, 40, j_parent_start = 1, 30,"
                    " parent_grid_ratio = 1, 3, parent_time_step_ratio = 1, 3, vortex_interval = 15, 5 /\n"
                    "&bdy_control specified = .true., .false. /\n")
        tr = nlm.translate(p, vortex_following=True)
        self.assertEqual(tr.sections["domains"].get("vortex_following"), True, tr.errors)
        self.assertEqual(tr.sections["d02"].get("vortex_interval"), 5)
        self.assertTrue(any("--vortex-following" in e for e in nlm.translate(p).errors))


VORTEX_NAMELIST = """&time_control
 run_hours = 1, start_year = 2026, 2026, start_month = 10, 10, start_day = 12, 12, start_hour = 00, 00,
 end_year = 2026, 2026, end_month = 10, 10, end_day = 12, 12, end_hour = 01, 01, interval_seconds = 21600,
 input_from_file = .true., .true., history_interval = 60, 60, frames_per_outfile = 1, 1, io_form_history = 2,
 io_form_input = 2,
/
&domains
 time_step = 60, max_dom = 2, e_we = 60, 31, e_sn = 60, 31, e_vert = 30, 30, dx = 12000, dy = 12000,
 num_metgrid_levels = 34, p_top_requested = 5000, parent_id = 0, 1, i_parent_start = 1, 20,
 j_parent_start = 1, 20, parent_grid_ratio = 1, 3, parent_time_step_ratio = 1, 3, vortex_interval = 15, 5,
/
&physics
 mp_physics = 6, 6, ra_lw_physics = 0, 0, ra_sw_physics = 0, 0, sf_sfclay_physics = 1, 1,
 sf_surface_physics = 2, 2, bl_pbl_physics = 1, 1, cu_physics = 0, 0,
/
&dynamics
 diff_opt = 1, km_opt = 4,
/
&bdy_control
 specified = .true., .false., nested = .false., .true.,
/
"""


class OneCommandBuilds(unittest.TestCase):
    """cppwrf-run's build choice and input checks with stand-in binaries (shell scripts that answer --version as
    cppwrf does) and a stand-in nvidia-smi: CPPWRF_EXE, --exe against --mode, a GPU hidden by CUDA_VISIBLE_DEVICES,
    a HIP build on an NVIDIA machine, the nest's wrfinput, --vortex-following, --real always on a restart, and a run
    directory whose path would change run.ini."""

    def setUp(self):
        self.bin = os.path.join(WORK, "fake_bin")
        shutil.rmtree(self.bin, ignore_errors=True)
        os.makedirs(self.bin)
        # CPPWRF_HOME: an installed-layout home (<prefix>/share/cppwrf, links to the source tree's tools / data /
        # tests) so that the binaries found are the stand-ins only: from the source tree itself, the locator also
        # takes the tree's build* directories (a real CUDA build in build-cuda made --mode gpu-fp64 found there)
        self.home = os.path.join(WORK, "fake_prefix", "share", "cppwrf")
        shutil.rmtree(os.path.join(WORK, "fake_prefix"), ignore_errors=True)
        os.makedirs(self.home)
        for n in ("tools", "data", "tests"):
            os.symlink(os.path.join(REPO, n), os.path.join(self.home, n))

    def fake(self, name, backend, precision):
        return stand_in(self.bin, name, backend, precision)

    def nvidia_smi(self):
        p = os.path.join(self.bin, "nvidia-smi")
        with open(p, "w") as f:
            f.write('#!/bin/sh\necho "GPU 0: Stand-in GPU (UUID: GPU-0)"\n')
        os.chmod(p, 0o755)

    def case(self, name, namelist=REAL_NAMELIST.format(mp=1), files=("wrfinput_d01", "wrfbdy_d01")):
        d = os.path.join(WORK, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        with open(os.path.join(d, "namelist.input"), "w") as f:
            f.write(namelist)
        for n in files:
            open(os.path.join(d, n), "w").close()
        return d

    def run_tool(self, d, *args, env=None, tool=RUN):
        e = {"PATH": self.bin + os.pathsep + "/usr/bin:/bin", "CPPWRF_BIN_DIR": self.bin, "CPPWRF_EXE": "",
             "CPPWRF_HOME": self.home}
        for k in ("CUDA_VISIBLE_DEVICES", "HIP_VISIBLE_DEVICES", "ROCR_VISIBLE_DEVICES"):
            os.environ.pop(k, None)
        e.update(env or {})
        return run_env(tool, d, *args, env_extra=e)

    def test_cppwrf_exe(self):
        self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        exe = self.fake("other", "cpu", "float32")
        r = self.run_tool(self.case("b_exe"), "--dry-run", env={"CPPWRF_EXE": exe})
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("build: cpu-fp32 (CPPWRF_EXE)", r.stdout)

    def test_exe_against_mode(self):
        exe = self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        r = self.run_tool(self.case("b_exemode"), "--exe", exe, "--mode", "gpu-fp64", "--dry-run")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("is a cpu-fp64 build, not --mode gpu-fp64", r.stderr)
        r = self.run_tool(self.case("b_mode"), "--mode", "gpu-fp64", "--dry-run")  # no such build installed
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("mode gpu-fp64 was not found", r.stderr)

    def test_hidden_gpu(self):
        self.nvidia_smi()
        self.fake("cppwrf-gpu-fp32", "cuda", "float32")
        self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        d = self.case("b_gpu")
        r = self.run_tool(d, "--dry-run")
        self.assertIn("build: gpu-fp32 (a CUDA GPU is visible)", r.stdout, r.stderr)
        for v in ("NoDevFiles", "-1", ""):  # Slurm's value in a job without GPUs, and the usual ways to hide them
            r = self.run_tool(d, "--dry-run", env={"CUDA_VISIBLE_DEVICES": v})
            self.assertIn("build: cpu-fp64 (no GPU is visible)", r.stdout, (v, r.stderr))

    def test_hip_build_on_nvidia(self):
        self.nvidia_smi()
        self.fake("cppwrf-hip-fp32", "hip", "float32")
        self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        r = self.run_tool(self.case("b_hip"), "--dry-run")
        self.assertIn("build: cpu-fp64 (a GPU is visible but no build for it is installed)", r.stdout, r.stderr)

    def test_nest_input(self):
        self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        d = self.case("b_nest", VORTEX_NAMELIST)
        r = self.run_tool(d, "--dry-run", "--vortex-following")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("wrfinput_d02 missing", r.stderr)
        open(os.path.join(d, "wrfinput_d02"), "w").close()
        r = self.run_tool(d, "--dry-run", "--vortex-following")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)  # the vortex options pass the check
        r = self.run_tool(d, "--dry-run")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("--vortex-following", r.stderr)

    def test_restart_real_always(self):
        self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        nml = REAL_NAMELIST.format(mp=1).replace("io_form_input = 2,", "io_form_input = 2, restart = .true.,")
        d = self.case("b_rst", nml, files=("wrfbdy_d01", "met_em.d01.2026-10-12_00:00:00.nc"))
        r = self.run_tool(d, "--dry-run", "--real", "always")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("--real always with restart", r.stderr)
        r = self.run_tool(d, "--dry-run")  # no wrfinput_d01 needed, and real does not run
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertNotIn("real (", r.stdout)

    def test_run_dir_path(self):
        exe = self.fake("cppwrf-cpu-fp64", "cpu", "float64")
        for name in ("b_semi;x", "b_env${HOME}"):
            d = self.case(name)
            r = self.run_tool(d, "--exe", exe, "--dry-run", tool=WRF)
            self.assertEqual(r.returncode, 1, (name, r.stdout + r.stderr))
            self.assertIn("which a CPPWRF configuration value cannot hold", r.stdout + r.stderr, name)


if __name__ == "__main__":
    unittest.main()
