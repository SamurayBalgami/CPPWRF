# SPDX-License-Identifier: GPL-3.0-or-later
"""Drop-in wrf.exe and real.exe: cppwrf-wrf, cppwrf-realexe, cppwrf-check, and cppwrf-run for both in one command.

Run inside a WRF run directory, cppwrf-wrf reads namelist.input there, translates it with tools/wrf2cppwrf.py, runs
the model and writes WRF's files (wrfout_d0N_<date>, wrfrst_d0N_<date>, auxhist3_d0N_<date>, by history_outname,
rst_outname and auxhist3_outname) into that directory, with WRF's logs: rsl.out.0000 and rsl.error.0000 with the
"Timing for main" and "Timing for Writing" lines and "d01 <date> wrf: SUCCESS COMPLETE WRF" at the end. CPPWRF's
own files (the configuration run.ini, run.json, diag.csv) go to cppwrf_work/. A failure is a nonzero exit status
and WRF's "FATAL CALLED" block in the logs. The model runs exactly as `cppwrf run.ini` does: only the directory of
the WRF files, the timing lines and CPPWRF's own restart files (off by default; --native-restart) differ."""
import argparse
import datetime
import os
import signal
import subprocess
import sys
import threading
from typing import IO, List, Optional, Sequence

from . import _locate
from . import namelist as nlm
from ._version import __version__

WORK = "cppwrf_work"


class Fatal(Exception):
    """A drop-in run that cannot start or failed: the message of WRF's FATAL CALLED block."""

    def __init__(self, message: str, status: int = 1):
        super().__init__(message)
        self.status = status


def add_seconds(date: str, s: float) -> str:
    t = datetime.datetime.strptime(date[:19], "%Y-%m-%d_%H:%M:%S") + datetime.timedelta(seconds=round(s))
    return f"{t.year:04d}-{t.month:02d}-{t.day:02d}_{t.hour:02d}:{t.minute:02d}:{t.second:02d}"  # %Y: no 0001


def seconds_between(a: str, b: str) -> float:
    f = "%Y-%m-%d_%H:%M:%S"
    return (datetime.datetime.strptime(b[:19], f) - datetime.datetime.strptime(a[:19], f)).total_seconds()


def global_att(path: str, name: str) -> str:
    """A global attribute of a NetCDF file (netCDF4-python, else ncdump -h)."""
    try:
        import netCDF4
        with netCDF4.Dataset(path) as ds:
            v = ds.getncattr(name)
            return v.decode() if isinstance(v, bytes) else str(v)
    except ImportError:
        pass
    try:
        out = subprocess.run(["ncdump", "-h", path], capture_output=True, text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError) as e:
        raise Fatal(f"cannot read {path} (install python3-netcdf4 or ncdump): {e}")
    for line in out.splitlines():
        s = line.strip()
        if s.startswith(f":{name} ="):
            return s.split("=", 1)[1].strip().rstrip(";").strip().strip('"')
    raise Fatal(f"{path} has no global attribute {name}")


class Logs:
    """rsl.out.0000 (the model's standard output) and rsl.error.0000 (standard output and error), as WRF's
    distributed-memory build writes them for task 0; echo: also to this process's standard output / error."""

    def __init__(self, run_dir: str, echo: bool = False):
        self.out = open(os.path.join(run_dir, "rsl.out.0000"), "w", encoding="utf-8")
        self.err = open(os.path.join(run_dir, "rsl.error.0000"), "w", encoding="utf-8")
        self.echo = echo
        self.lock = threading.Lock()
        self.tail: List[str] = []  # the last lines of standard error, for the FATAL message

    def line(self, text: str, stderr: bool = False, terminal: bool = False) -> None:
        with self.lock:
            if not stderr:
                self.out.write(text + "\n")
                self.out.flush()
            self.err.write(text + "\n")
            self.err.flush()
            if stderr:
                self.tail = (self.tail + [text])[-20:]
            if self.echo or terminal:
                s = sys.stderr if stderr else sys.stdout
                s.write(text + "\n")
                s.flush()

    def pump(self, stream: IO[str], stderr: bool) -> threading.Thread:
        def run():
            for raw in stream:
                self.line(raw.rstrip("\n"), stderr)
        th = threading.Thread(target=run, daemon=True)
        th.start()
        return th

    def fatal(self, message: str, terminal: bool = True) -> None:
        """WRF's wrf_error_fatal block (both logs and, with terminal, this process's standard error)."""
        block = ["-------------- FATAL CALLED ---------------", "FATAL CALLED FROM FILE:  <cppwrf>"]
        block += message.rstrip("\n").split("\n") + ["-------------------------------------------"]
        with self.lock:
            for b in block:
                self.out.write(b + "\n")
                self.err.write(b + "\n")
                if terminal or self.echo:
                    sys.stderr.write(b + "\n")
            self.out.flush()
            self.err.flush()

    def close(self) -> None:
        self.out.close()
        self.err.close()


def run_logged(cmd: Sequence[str], cwd: str, env: dict, logs: Logs) -> int:
    """Run a binary with its output in the logs; Ctrl-C stops it."""
    p = subprocess.Popen(list(cmd), cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         bufsize=1, errors="replace")
    threads = [logs.pump(p.stdout, False), logs.pump(p.stderr, True)]
    try:
        rc = p.wait()
    except KeyboardInterrupt:
        p.send_signal(signal.SIGINT)
        try:
            p.wait(timeout=30)
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()
        rc = 130
    for t in threads:
        t.join()
    return rc


def failure_message(logs: Logs, rc: int, what: str) -> str:
    return failure_message_from(logs.tail, rc, what)


def failure_message_from(tail: Sequence[str], rc: int, what: str) -> str:
    """The FATAL message of a failed binary: its error lines (the end of its standard error) and its exit status."""
    errs = [x for x in tail if x.strip()]
    main = [x.split("error: ", 1)[1] if "error: " in x else x for x in errs if "error" in x.lower()] or errs[-3:]
    sig = f" (signal {-rc})" if rc < 0 else ""
    return "\n".join(main[-5:] + [f"{what} stopped with exit status {rc}{sig}"])


def exit_status(rc: int) -> int:
    return rc if 0 < rc < 256 else (128 - rc if rc < 0 else 1)


# -----------------------------------------------------------------------------------------------------------------
# cppwrf-wrf

class WrfRun:
    """A drop-in wrf.exe run of a WRF run directory: its configuration and command line (prepare), then the run."""

    def __init__(self, run_dir: str = ".", mode: Optional[str] = None, threads: Optional[int] = None,
                 exe: Optional[str] = None, sets: Sequence[str] = (), native_restart: bool = False,
                 vortex_following: bool = False):
        self.run_dir = os.path.abspath(run_dir)
        self.mode, self.threads, self.exe_arg = mode, threads, exe
        self.user_sets = list(sets)
        self.native_restart = native_restart
        self.vortex_following = vortex_following  # wrf.exe built with vortex following (configure nesting 3)
        self.work = os.path.join(self.run_dir, WORK)
        self.nml_path = os.path.join(self.run_dir, "namelist.input")
        self.exe = ""
        self.cmd: List[str] = []
        self.env: dict = {}
        self.start = self.end = ""
        self.max_dom = 1
        self.translation: Optional[nlm.Translation] = None

    def prepare(self) -> List[str]:
        """Translate namelist.input and write cppwrf_work/run.ini; the command line. Raises Fatal."""
        if not os.path.isfile(self.nml_path):
            raise Fatal(f"namelist.input not found in {self.run_dir} (cppwrf-wrf runs in a WRF run directory)")
        # the run directory goes into run.ini and --set values: the INI reader ends a line at a line break, cuts a value
        # at '#' / ';' and expands ${...}
        bad = [c for c in ("\n", "\r", "#", ";", "${") if c in self.run_dir]
        if bad:
            raise Fatal(f"the run directory's path {self.run_dir!r} contains {' and '.join(map(repr, bad))}, which a "
                        "CPPWRF configuration value cannot hold: run it from a directory without them")
        try:
            self.exe = _locate.model_binary(self.mode, self.exe_arg)
        except (_locate.NotFound, ValueError) as e:
            raise Fatal(str(e))
        self.mode = _locate.mode_of(self.exe)
        try:
            nml = nlm.read(self.nml_path)
        except Exception as e:  # noqa: BLE001 - the parser's message names the line
            raise Fatal(f"ERROR reading namelist.input: {e}")
        nml_t, restart = nlm.without_restart(nml)
        self.max_dom = int(nlm.get(nml, "domains", "max_dom", 1))
        tables = self.run_dir if os.path.exists(os.path.join(self.run_dir, "LANDUSE.TBL")) else None
        tr = nlm.translate(nml_t, namelist_path=self.nml_path, output_format="wrfout", real_dir=self.run_dir,
                           table_dir=tables, vortex_following=self.vortex_following)
        if restart:
            tr.errors.extend(nlm.restart_errors(nml))
        self.translation = tr
        if tr.errors:
            res = nlm.check(self.nml_path, vortex_following=self.vortex_following)
            bad = nlm.format_check(res, errors_only=True).splitlines()
            raise Fatal("CPPWRF does not port these options of namelist.input:\n" + "\n".join(bad)
                        + "\n(cppwrf-check namelist.input lists every option)")
        sets = [f"output.dir={os.path.join(self.work, 'out')}", f"output.wrf_dir={self.run_dir}",
                "output.wrf_timing=true", "output.format=wrfout"]
        if not self.native_restart:
            sets.append("restart.native=false")
        run_time = float(tr.sections["run"].get("run_time", 0))
        self.start = nlm.start_date(nml)
        if restart:
            # WRF: override_restart_timers takes the namelist's restart / history intervals instead of the file's,
            # write_hist_at_0h_rst writes a history frame at the restart time; neither is ported
            for k in ("override_restart_timers", "write_hist_at_0h_rst"):
                if any(bool(v) for v in nml.get("time_control", {}).get(k, [])):
                    raise Fatal(f"{k} = .true. with restart = .true. is not supported")
            pat = nlm.get(nml, "time_control", "rst_inname", "wrfrst_d<domain>_<date>")
            rst = os.path.join(self.run_dir, nlm.stream_filename(pat, 1, self.start))
            if not os.path.exists(rst):
                raise Fatal(f"restart = .true.: {os.path.basename(rst)} not found in {self.run_dir}")
            sim_start = global_att(rst, "SIMULATION_START_DATE")
            # CPPWRF counts run.run_time from the simulation start, WRF's run_* from the restart time
            run_time += seconds_between(sim_start, self.start)
            # every digit (:g keeps 6: 1036815 s would be 1.03682e+06)
            sets += [f"run.restart_file={rst}", f"run.run_time={run_time!r}"]
            # run.start_date is the simulation start (the translation of an ideal case takes the namelist's start,
            # which is the restart time here)
            if "start_date" in tr.sections["run"]:
                sets.append(f"run.start_date={sim_start}")
            self.end = add_seconds(sim_start, run_time)
        else:
            self.end = add_seconds(self.start, run_time)
        os.makedirs(self.work, exist_ok=True)
        ini = os.path.join(self.work, "run.ini")
        with open(ini, "w", encoding="utf-8") as f:
            f.write(tr.ini)
        self.cmd = [self.exe, ini]
        for s in sets + self.user_sets:
            self.cmd += ["--set", s]
        self.env = dict(os.environ)
        if self.threads:
            self.env["OMP_NUM_THREADS"] = str(self.threads)
        return self.cmd

    def header(self, logs: Logs) -> None:
        d = _locate.describe(self.exe) or {}
        logs.line(f"CPPWRF V{d.get('version', __version__)} MODEL (port of WRF V4.8.0), commit {d.get('commit', '?')}")
        logs.line(f" mode {self.mode}: {self.exe}")
        if self.threads:
            logs.line(f" OMP_NUM_THREADS = {self.threads}")
        for n in self.translation.notices if self.translation else []:
            logs.line(f" namelist: {n}")
        for w in self.translation.warnings if self.translation else []:
            logs.line(f" WARNING: namelist: {w}")
        logs.line(f" command: {' '.join(self.cmd)}")

    def success_line(self) -> str:
        return f"d01 {self.end} wrf: SUCCESS COMPLETE WRF"


def wrf_main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="cppwrf-wrf",
        description="Drop-in wrf.exe: run CPPWRF in a WRF run directory (namelist.input, wrfinput_d0N, wrfbdy_d01, "
                    "the tables of WRF's run/). Writes WRF's wrfout / wrfrst files there and the logs rsl.out.0000 "
                    "and rsl.error.0000.")
    ap.add_argument("--mode", choices=list(_locate.MODES), help="the build to run (default: the first cppwrf found)")
    ap.add_argument("--threads", type=int, help="OpenMP threads (default: OMP_NUM_THREADS or all)")
    ap.add_argument("--exe", help="the cppwrf binary (default: by --mode; CPPWRF_EXE)")
    ap.add_argument("--dir", default=".", help="the run directory (default: the current one)")
    ap.add_argument("--set", action="append", default=[], metavar="SECTION.KEY=VALUE",
                    help="an extra CPPWRF configuration key (advanced; repeatable)")
    ap.add_argument("--native-restart", action="store_true",
                    help="also write CPPWRF's own restart_<step>.nc files (cppwrf_work/out)")
    ap.add_argument("--vortex-following", action="store_true",
                    help="run the nest as a wrf.exe built with vortex following (configure nesting option 3)")
    ap.add_argument("--echo", action="store_true", help="also print the log on the terminal")
    ap.add_argument("--dry-run", action="store_true", help="translate and print the command, do not run")
    ap.add_argument("--version", action="version", version=f"cppwrf-wrf {__version__}")
    a = ap.parse_args(argv)
    r = WrfRun(a.dir, a.mode, a.threads, a.exe, a.set, a.native_restart, a.vortex_following)
    if not os.path.isdir(r.run_dir):
        sys.stderr.write(f"cppwrf-wrf: {r.run_dir}: no such directory\n")
        return 2
    logs = Logs(r.run_dir, a.echo)
    try:
        try:
            r.prepare()
        except Fatal as e:
            logs.fatal(str(e))
            return e.status
        r.header(logs)
        if a.dry_run:
            print(" ".join(r.cmd))
            return 0
        if not a.echo:
            print(f"cppwrf-wrf: {r.mode} run of {r.run_dir} (log: rsl.out.0000, rsl.error.0000)", flush=True)
        rc = run_logged(r.cmd, r.run_dir, r.env, logs)
        if rc != 0:
            logs.fatal(failure_message(logs, rc, "cppwrf"))
            return exit_status(rc)
        logs.line(r.success_line(), terminal=True)
        return 0
    finally:
        logs.close()


# -----------------------------------------------------------------------------------------------------------------
# cppwrf-realexe

def realexe_main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="cppwrf-realexe",
        description="Drop-in real.exe: cppwrf_real in a WRF run directory (namelist.input and the met_em files). "
                    "Writes wrfinput_d0N, wrfbdy_d01 (wrflowinp_d0N with sst_update, wrffdda_d0N with grid_fdda) "
                    "there and the logs rsl.out.0000 and rsl.error.0000.")
    ap.add_argument("--exe", help="the cppwrf_real binary (default: next to cppwrf; CPPWRF_REAL_EXE)")
    ap.add_argument("--dir", default=".", help="the run directory (default: the current one)")
    ap.add_argument("--met-dir", help="the directory of the met_em files (default: the run directory)")
    ap.add_argument("--precision", choices=["double", "float"], default="double",
                    help="the real kind of the files: double as WRF's -r8 build (default; for results identical to "
                         "WRF real*8), float as WRF's default build")
    ap.add_argument("--echo", action="store_true", help="also print the log on the terminal")
    ap.add_argument("--version", action="version", version=f"cppwrf-realexe {__version__}")
    a = ap.parse_args(argv)
    run_dir = os.path.abspath(a.dir)
    if not os.path.isdir(run_dir):
        sys.stderr.write(f"cppwrf-realexe: {run_dir}: no such directory\n")
        return 2
    logs = Logs(run_dir, a.echo)
    try:
        nml_path = os.path.join(run_dir, "namelist.input")
        if not os.path.isfile(nml_path):
            logs.fatal(f"namelist.input not found in {run_dir}")
            return 1
        try:
            exe = _locate.real_binary(a.exe)
        except _locate.NotFound as e:
            logs.fatal(str(e))
            return 1
        met = os.path.abspath(a.met_dir or run_dir)
        try:
            first = nlm.stream_filename("met_em.d<domain>.<date>.nc", 1, nlm.start_date(nlm.read(nml_path)))
        except Exception as e:  # noqa: BLE001
            logs.fatal(f"ERROR reading namelist.input: {e}")
            return 1
        if not os.path.exists(os.path.join(met, first)):
            logs.fatal(f"real_em: {first} not found in {met} (link the met_em files of metgrid.exe here or use "
                       "--met-dir)")
            return 1
        cmd = [exe, "--namelist", nml_path, "--met-dir", met, "--out-dir", run_dir, "--precision", a.precision]
        logs.line(f"CPPWRF V{__version__} REAL_EM (port of WRF V4.8.0 real.exe)")
        logs.line(f" command: {' '.join(cmd)}")
        if not a.echo:
            print(f"cppwrf-realexe: {run_dir} (log: rsl.out.0000, rsl.error.0000)", flush=True)
        rc = run_logged(cmd, run_dir, dict(os.environ), logs)
        if rc != 0:
            logs.fatal(failure_message(logs, rc, "cppwrf_real"))
            return exit_status(rc)
        logs.line("real_em: SUCCESS COMPLETE REAL_EM INIT", terminal=True)
        return 0
    finally:
        logs.close()


# -----------------------------------------------------------------------------------------------------------------
# cppwrf-run: one command for a WRF run directory (real.exe when only met_em files are there, then wrf.exe)

# CUDA_VISIBLE_DEVICES / HIP_VISIBLE_DEVICES / ROCR_VISIBLE_DEVICES values that hide every GPU (Slurm sets
# NoDevFiles in a job without GPUs on a GPU node; nvidia-smi and rocm-smi still list the node's GPUs)
HIDDEN = ("", "-1", "nodevfiles", "none", "void")


def _hidden(var: str) -> bool:
    v = os.environ.get(var)
    return v is not None and v.strip().lower() in HIDDEN


def gpu_backends() -> "set[str]":
    """The GPU backends this process can use: 'cuda' when nvidia-smi -L lists a GPU (and CUDA_VISIBLE_DEVICES does
    not hide them), 'hip' when rocm-smi lists one with /dev/kfd there (and HIP_VISIBLE_DEVICES /
    ROCR_VISIBLE_DEVICES do not hide them)."""
    out = set()
    if not _hidden("CUDA_VISIBLE_DEVICES"):
        try:
            r = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True, timeout=20)
            if r.returncode == 0 and any(ln.startswith("GPU ") for ln in r.stdout.splitlines()):
                out.add("cuda")
        except (OSError, subprocess.SubprocessError):
            pass
    if not _hidden("HIP_VISIBLE_DEVICES") and not _hidden("ROCR_VISIBLE_DEVICES") and os.path.exists("/dev/kfd"):
        try:
            r = subprocess.run(["rocm-smi", "--showid"], capture_output=True, text=True, timeout=20)
            if r.returncode == 0 and "GPU[" in r.stdout:
                out.add("hip")
        except (OSError, subprocess.SubprocessError):
            pass
    return out


def gpu_visible() -> bool:
    """A CUDA or ROCm GPU this process can use (gpu_backends)."""
    return bool(gpu_backends())


# the order cppwrf-run picks a build in: on a GPU the WRF real*4 build (CPPWRF's FP32 identity build) first, as the
# CUDA image does; without one the CPU FP64 build (WRF real*8), as the CPU image does
GPU_ORDER = ("gpu-fp32", "gpu-fp64")
CPU_ORDER = ("cpu-fp64", "cpu-fp32")


def auto_mode() -> "tuple[str, str, str]":
    """(mode, why, binary) for cppwrf-run without --mode / --exe / CPPWRF_EXE. A GPU build runs only on its own
    backend's GPU (a CUDA build on an NVIDIA GPU, a HIP build on an AMD GPU). Raises Fatal when no usable build is
    installed."""
    found = {}  # mode -> {backend: binary}
    for b in _locate.model_binaries():
        m = _locate.mode_of(b)
        if not m:
            continue
        d = _locate.describe(b) or {}
        found.setdefault(m, {}).setdefault(d.get("backend", "cpu"), b)
    if not found:
        raise Fatal("no cppwrf binary found (build CPPWRF, install it, or set CPPWRF_EXE)")
    gpus = gpu_backends()
    for m in GPU_ORDER:
        for be in ("cuda", "hip"):
            if be in gpus and be in found.get(m, {}):
                return m, f"a {'CUDA' if be == 'cuda' else 'ROCm'} GPU is visible", found[m][be]
    for m in CPU_ORDER:
        if m in found:
            why = "no GPU is visible" if not gpus else "a GPU is visible but no build for it is installed"
            return m, why, next(iter(found[m].values()))
    have = ", ".join(sorted(f"{m} ({'/'.join(sorted(v))})" for m, v in found.items()))
    raise Fatal("only GPU builds are installed (" + have + ") and no GPU of their backend is visible "
                "(nvidia-smi -L / rocm-smi list none); run on a GPU machine (docker: --gpus all) or install a CPU "
                "build")


def inputs_of(run_dir: str, met_dir: str) -> "tuple[bool, bool, str, str]":
    """(model inputs there, met_em files there, the missing model inputs (all of them when none is), the first met_em
    name)."""
    nml = nlm.read(os.path.join(run_dir, "namelist.input"))
    start = nlm.start_date(nml)
    wrfinput = os.path.join(run_dir, "wrfinput_d01")
    specified = bool(nlm.get(nml, "bdy_control", "specified", False))
    ideal_case = nlm.get(nml, "ideal", "ideal_case", None)
    if (ideal_case is not None and int(ideal_case) != 0) or (ideal_case is None and not specified):
        # an idealized case: CPPWRF runs WRF's ideal.exe itself (input_sounding), no real.exe step
        return True, False, "wrfinput_d01", nlm.stream_filename("met_em.d<domain>.<date>.nc", 1, start)
    def entry(group: str, key: str, d: int, default):  # domain d's entry (an absent one: WRF's default)
        vals = nml.get(group, {}).get(key, [])
        return vals[d] if d < len(vals) else default
    # every file real.exe writes that wrf.exe will read: wrfinput of d01 and of each nest read from a file
    # (input_from_file), wrfbdy_d01 (specified), wrflowinp of every domain with sst_update = 1, wrffdda of each domain
    # with grid_fdda
    restart = bool(nlm.get(nml, "time_control", "restart", False))  # (a restart reads the wrfrst files instead)
    need = ([] if restart else ["wrfinput_d01"]) + (["wrfbdy_d01"] if specified else [])
    max_dom = int(nlm.get(nml, "domains", "max_dom", 1))
    for d in range(1, max_dom):
        if entry("time_control", "input_from_file", d, True) and not restart:
            need.append(f"wrfinput_d{d + 1:02d}")
    if int(nlm.get(nml, "physics", "sst_update", 0)) == 1:
        pat = nlm.get(nml, "time_control", "auxinput4_inname", "wrflowinp_d<domain>")
        need += [nlm.stream_filename(pat, d + 1, nlm.start_date(nml, d)) for d in range(max_dom)]
    for d in range(max_dom):
        if int(entry("fdda", "grid_fdda", d, 0)) != 0:
            pat = nlm.get(nml, "fdda", "gfdda_inname", "wrffdda_d<domain>")
            need.append(nlm.stream_filename(pat, d + 1, nlm.start_date(nml, d)))
    missing = [f for f in need if not os.path.exists(os.path.join(run_dir, f))]
    model_ready = not missing
    met = nlm.stream_filename("met_em.d<domain>.<date>.nc", 1, start)
    names = missing or need
    listed = names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1] if names else ""
    return model_ready, os.path.exists(os.path.join(met_dir, met)), listed, met


def run_main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="cppwrf-run",
        description="Run a WRF case with CPPWRF in one command. PATH is a WRF run directory or its namelist.input "
                    "(default: the current directory). With wrfinput_d01 / wrfbdy_d01 there it runs the model "
                    "(as wrf.exe); with only the met_em files of metgrid.exe it makes them first (as real.exe). "
                    "It picks the build (a GPU build when a GPU is visible, else the CPU build; --mode chooses), "
                    "writes WRF's wrfout / wrfrst files and rsl logs in the directory, and stops with the option's "
                    "name if namelist.input uses an option CPPWRF does not port.")
    ap.add_argument("path", nargs="?", default=".", help="the run directory or its namelist.input")
    ap.add_argument("--mode", choices=list(_locate.MODES), help="the build to run (default: chosen as above)")
    ap.add_argument("--exe", help="the cppwrf binary to run (its mode follows from it; cppwrf_real is looked for "
                                  "next to it)")
    ap.add_argument("--threads", type=int, help="OpenMP threads (default: OMP_NUM_THREADS or all)")
    ap.add_argument("--met-dir", help="the directory of the met_em files (default: the run directory)")
    ap.add_argument("--real", choices=["auto", "always", "never"], default="auto",
                    help="the real.exe step: auto (only when wrfinput_d01 is missing and met_em files are there; "
                         "default), always (remake wrfinput / wrfbdy from the met_em files), never")
    ap.add_argument("--set", action="append", default=[], metavar="SECTION.KEY=VALUE",
                    help="an extra CPPWRF configuration key for the model (advanced; repeatable)")
    ap.add_argument("--dir", help="the run directory (as cppwrf-wrf --dir; the same as PATH)")
    ap.add_argument("--native-restart", action="store_true", help="as cppwrf-wrf --native-restart")
    ap.add_argument("--vortex-following", action="store_true", help="as cppwrf-wrf --vortex-following")
    ap.add_argument("--echo", action="store_true", help="also print the logs on the terminal")
    ap.add_argument("--dry-run", action="store_true", help="say what would run, run nothing")
    ap.add_argument("--version", action="version", version=f"cppwrf-run {__version__}")
    a = ap.parse_args(argv)

    def fail(msg: str, status: int = 1) -> int:
        sys.stderr.write(f"cppwrf-run: {msg}\n")
        return status

    if a.dir and a.path != ".":
        return fail("give the run directory once: PATH or --dir", 2)
    path = os.path.abspath(a.dir or a.path)
    if os.path.isfile(path):
        if os.path.basename(path) != "namelist.input":
            return fail(f"{path}: give the run directory or its namelist.input (WRF reads namelist.input; copy or "
                        "link your namelist to that name)", 2)
        path = os.path.dirname(path)
    if not os.path.isdir(path):
        return fail(f"{path}: no such directory", 2)
    if not os.path.isfile(os.path.join(path, "namelist.input")):
        return fail(f"namelist.input not found in {path} (cppwrf-run runs in a WRF run directory)", 2)
    met_dir = os.path.abspath(a.met_dir or path)

    # the namelist first: an option CPPWRF does not port stops here, with its name, before anything runs
    try:
        res = nlm.check(os.path.join(path, "namelist.input"), vortex_following=a.vortex_following)
    except Exception as e:  # noqa: BLE001 - the parser's message names the line
        return fail(f"ERROR reading namelist.input: {e}")
    if not res.ok:
        sys.stderr.write("cppwrf-run: CPPWRF does not port these options of namelist.input:\n"
                         + nlm.format_check(res, errors_only=True) + "\n"
                         "(cppwrf-check namelist.input lists every option)\n")
        return 1

    try:
        # the build: --exe (with --mode, they must agree), else --mode, else CPPWRF_EXE, else by the visible GPU
        exe = None
        if a.exe:
            exe = os.path.abspath(a.exe)
            mode, why = _locate.mode_of(exe), "--exe"
            if not mode:
                raise Fatal(f"{a.exe} is not a cppwrf binary")
            if a.mode and a.mode != mode:
                raise Fatal(f"--exe {a.exe} is a {mode} build, not --mode {a.mode}")
            # cppwrf_real next to it or in its build tree (the cppwrf launcher may have set CPPWRF_BIN_DIR to its own
            # directory)
            d = os.path.dirname(exe)
            if any(os.path.isfile(os.path.join(d, *r)) for r in (("cppwrf_real",), ("src", "init_real", "cppwrf_real"))):
                os.environ["CPPWRF_BIN_DIR"] = d
        elif a.mode:
            mode, why = a.mode, "--mode"
            exe = _locate.model_binary(mode)
        elif os.environ.get("CPPWRF_EXE"):
            exe = os.path.abspath(os.environ["CPPWRF_EXE"])
            mode, why = _locate.mode_of(exe), "CPPWRF_EXE"
            if not mode:
                raise Fatal(f"CPPWRF_EXE={os.environ['CPPWRF_EXE']} is not a cppwrf binary")
        else:
            mode, why, exe = auto_mode()
        model_ready, met_there, wrfin, met_first = inputs_of(path, met_dir)
    except Fatal as e:
        return fail(str(e), e.status)
    except _locate.NotFound as e:
        return fail(str(e))
    except Exception as e:  # noqa: BLE001
        return fail(f"ERROR reading namelist.input: {e}")
    restart = bool(nlm.get(nlm.read(os.path.join(path, "namelist.input")), "time_control", "restart", False))
    if restart and a.real == "always":
        return fail("--real always with restart = .true.: a restart resumes from the wrfrst files (no real.exe step)")
    do_real = a.real == "always" or (a.real == "auto" and not restart and not model_ready and met_there)
    if a.real == "always" and not met_there:
        return fail(f"--real always: {met_first} not found in {met_dir}")
    if not do_real and not model_ready:
        return fail(f"no model input in {path}: {wrfin} missing" + (
            "" if restart else f" and {met_first} (metgrid.exe's output{', in --met-dir' if a.met_dir else ''}) "
            "not there"))
    if do_real:  # the real step's binary before anything runs
        try:
            _locate.real_binary()
        except _locate.NotFound as e:
            return fail(str(e))
    precision = "float" if mode.endswith("fp32") else "double"
    steps = (["real (cppwrf-realexe, " + precision + ", met_em from " + met_dir + ")"] if do_real else []) + \
        [f"model (cppwrf-wrf --mode {mode})"]
    print(f"cppwrf-run: {path}\n  build: {mode} ({why})\n  steps: " + "; then ".join(steps), flush=True)
    if a.dry_run:
        return 0

    if do_real:
        rargs = ["--dir", path, "--precision", precision] + (["--met-dir", met_dir] if a.met_dir else []) + \
            (["--echo"] if a.echo else [])
        rc = realexe_main(rargs)
        if rc != 0:
            return fail(f"the real step failed (exit {rc}); see {os.path.join(path, 'rsl.error.0000')}", rc)
        os.makedirs(os.path.join(path, WORK), exist_ok=True)
        for f in ("rsl.out.0000", "rsl.error.0000"):  # wrf.exe's logs take these names next, as in WRF
            src = os.path.join(path, f)
            if os.path.exists(src):
                os.replace(src, os.path.join(path, WORK, "real." + f))
    t0 = datetime.datetime.now().timestamp()
    wargs = ["--dir", path, "--exe", exe] + (["--threads", str(a.threads)] if a.threads else []) + \
        sum((["--set", s] for s in a.set), []) + (["--echo"] if a.echo else []) + \
        (["--native-restart"] if a.native_restart else []) + (["--vortex-following"] if a.vortex_following else [])
    rc = wrf_main(wargs)
    if rc != 0:
        return fail(f"the model failed (exit {rc}); see {os.path.join(path, 'rsl.error.0000')}", rc)
    def fresh(f: str) -> bool:  # (a dangling link of an earlier run: not written now)
        try:
            return os.path.getmtime(os.path.join(path, f)) >= t0 - 1
        except OSError:
            return False
    written = sorted(f for f in os.listdir(path) if f.startswith(("wrfout_", "wrfrst_", "auxhist")) and fresh(f))
    print(f"cppwrf-run: done, {len(written)} file{'' if len(written) == 1 else 's'} written in {path}" +
          ("".join(f"\n  {f}" for f in written[:20])) + ("\n  ..." if len(written) > 20 else ""), flush=True)
    return 0


# -----------------------------------------------------------------------------------------------------------------
# cppwrf-check

def check_main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="cppwrf-check",
        description="Which options of a WRF namelist.input CPPWRF ports, without running anything: each option is "
                    "ported, ignored (no effect, in WRF too or for CPPWRF's run) or not ported (with the reason and a "
                    "suggestion). Exit status 0 when CPPWRF runs the namelist, 1 when it does not.")
    ap.add_argument("namelist", nargs="?", default="namelist.input")
    ap.add_argument("-v", "--verbose", action="store_true", help="also list the ported options")
    ap.add_argument("--json", action="store_true", help="the result as JSON")
    ap.add_argument("--version", action="version", version=f"cppwrf-check {__version__}")
    a = ap.parse_args(argv)
    if not os.path.isfile(a.namelist):
        sys.stderr.write(f"cppwrf-check: {a.namelist}: no such file\n")
        return 2
    try:
        res = nlm.check(a.namelist)
    except Exception as e:  # noqa: BLE001 - a namelist the parser rejects
        sys.stderr.write(f"cppwrf-check: {a.namelist}: {e}\n")
        return 2
    if a.json:
        import json
        print(json.dumps({"ok": res.ok, "general": res.general,
                          "options": [{"group": o.group, "option": o.option, "values": o.values, "status": o.status,
                                       "reason": o.reason, "suggestion": o.suggestion} for o in res.options]},
                         indent=1, default=str))
    else:
        print(nlm.format_check(res, a.verbose))
    return 0 if res.ok else 1
