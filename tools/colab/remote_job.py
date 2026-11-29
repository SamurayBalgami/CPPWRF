#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The Colab VM side of tools/colab/colab_run.sh (runs detached under nohup; /content/job/done marks the end).

Expects /content/src.tar.gz (git archive of the repository) and /content/data.tar (tools/colab/stage_data.py; or,
with CPPWRF_JOB_DATA_TARS and CPPWRF_JOB_DATA_URL, the cppwrf-data release tars, fetched here),
and the environment CPPWRF_JOB_CASES (wrf_suite.py case names, comma-separated), CPPWRF_JOB_FILES (cases of
tests/verify/run_wrf_files_test.sh, may be empty) and CPPWRF_JOB_BENCH (suite case names to time again without
output, may be empty; NAME@cuda or NAME@cuda_dp runs the case with that build). Builds the CUDA FP32 and FP64
binaries for the VM's GPU, runs the suite cases against the WRF references, the files test with the FP64 binary
(CPPWRF_FILES_NO_VALUES=1), times the bench cases, and leaves everything in /content/job (summary.txt, logs) and
/content/results.tar.gz.
CPPWRF_JOB_ROOT (default /content) replaces /content in every path: colab_run.sh --attach keeps the job's files under
/content/cppwrf_<session> on a runtime the owner opened, and removes that directory at the end. (Setup still installs
libnetcdf-dev and the netCDF4 Python module on the runtime.)

CPPWRF_JOB_GLIBC_PROOF (default 10^7, 0: none): random inputs per function of tools/glibc_math_proof_cuda.cu, the
device's glibc math functions (the CUDA FP64 build's libm) against the host's ("glibc device math" in summary.txt).

CPPWRF_JOB_BASE=1 (colab_run.sh --base REV): /content/base.tar.gz is a second source tree, built as build-base-cuda
and build-base-cuda_dp. Every bench case then runs with both builds in turn ("ab" lines of summary.txt): the
stepping time twice each (base, new, base, new), the peak device memory and the CPPWRF_MEMINFO lines of both, the
kernel times of both when CPPWRF_KTIME is among the --env variables (bench-env-base-NAME.log), and once each with
the case's own outputs, compared byte for byte (IDENTICAL / DIFFERENT with the files). With CPPWRF_JOB_AB=quick
(colab_run.sh --env CPPWRF_JOB_AB=quick) each build runs the case once and nothing else is done with it.

CPPWRF_JOB_DEVICE_MIB=N (colab_run.sh --device-mib N): after the builds a second process allocates device memory
until N MiB are free and holds it to the end, and the runs get CPPWRF_DEVICE_MEMORY_MIB=N (the work buffers'
budget of such a GPU), so every run sees the memory of a smaller GPU ("device memory
limit" in summary.txt; a run that needs more stops with CPPWRF's "device memory too small" message, which the
bench lines then show).

Profiling (colab_run.sh --env / --nsys / --ncu):
- CPPWRF_JOB_ENV_KEYS: the variables of the environment that colab_run.sh --env set (e.g. CPPWRF_KTIME). The suite
  runs with them; each bench case runs once without them (the stepping time) and once more with them.
- CPPWRF_JOB_NSYS=1: each bench case also runs under nsys for its whole time and for half of it; the difference
  of the two gives the time loop per step (kernel launches and time, copies, synchronisations, allocations), the
  whole run the top kernels (profile/NAME.txt).
- CPPWRF_JOB_NCU=REGEX (searched in the mangled kernel names, e.g. KTendU|YSURunner) or "top" (the nsys top 15):
  ncu on those kernels' launches in the first 2 steps (at most 500) (achieved occupancy, local-memory traffic, DRAM bytes), joined with the registers and stack
  of every kernel (cuobjdump -res-usage).
The bench run without the extra variables also samples the GPU's used memory (nvidia-smi every 0.2 s): the peak
minus the idle value is the device memory the run reserves (cudaMemGetInfo's total - free of the only process).
The profiler runs leave out CPPWRF_KTIME, whose synchronisation after every launch would be in the trace.
"""
import csv
import glob
import os
import re
import shlex
import subprocess
import sys
import threading
import time

R = os.environ.get("CPPWRF_JOB_ROOT", "/content")  # colab_run.sh --attach: /content/cppwrf_<session>
JOB = f"{R}/job"
SRC = f"{R}/cppwrf"
WR = f"{R}/data/wrf_runs"


def fetch_release_data(tars, url, dest, log, links=True):
    """CPPWRF_JOB_DATA_TARS (colab_run.sh --release-data): the cases' data tars of the cppwrf-data release (as
    tools/kaggle/kg_proof_body.py fetch_tar): each tar's assets (NAME or NAME.partNNN in order) checked against the
    release's SHA256SUMS and streamed into tar -x in DEST, then NAME.links where the release has one."""
    import hashlib
    sums = {}
    for line in subprocess.run(["curl", "-fsSL", "--retry", "3", f"{url}/SHA256SUMS"], capture_output=True, text=True,
                               check=True).stdout.splitlines():
        if line.strip():
            d, a = line.split()
            sums[a.lstrip("*")] = d.lower()

    def assets(name):
        if name in sums:
            return [name]
        parts = sorted(a for a in sums if re.fullmatch(re.escape(name) + r"\.part\d+", a))
        if not parts:
            raise RuntimeError(f"DATA_FAILED {name}: not in SHA256SUMS")
        return parts

    def stream(names):
        with open(os.path.join(JOB, log), "a") as f, subprocess.Popen(
                ["tar", "--no-same-owner", "--ignore-zeros", "-xf", "-", "-C", dest], stdin=subprocess.PIPE) as tar:
            for a in names:
                part = f"{R}/data_part"
                for attempt in range(3):
                    rc = subprocess.call(["curl", "-fsSL", "--retry", "2", "--connect-timeout", "20", "--max-time", "900",
                                          "-o", part, f"{url}/{a}"])
                    if rc == 0 and hashlib.sha256(open(part, "rb").read()).hexdigest() == sums[a]:
                        break
                    time.sleep(8)
                else:
                    raise RuntimeError(f"DATA_FAILED {a} (download or SHA256)")
                with open(part, "rb") as src:
                    while chunk := src.read(1 << 24):
                        tar.stdin.write(chunk)
                os.remove(part)
                f.write(f"data {a} sha256 ok\n")
            tar.stdin.close()
            if tar.wait():
                raise RuntimeError(f"DATA_FAILED {names[0]} (unpack)")

    for name in tars:
        stream(assets(name))
    for name in tars:
        if links and name + ".links" in sums:
            stream([name + ".links"])


def fetch_drive_data(tars, url, dest, log):
    """CPPWRF_JOB_DATA_SOURCE=drive (colab_run.sh --release-data, the default source): the same tars from the Drive
    mirror of the release (tools/colab/drive_data.py fetch: rclone with {R}/rclone.conf, several downloads ahead of
    the unpacking, each tar checked part by part against the release's SHA256SUMS before tar -x); a tar the mirror
    does not have for this SHA256SUMS, or whose download or check fails, comes from the release. rclone.conf is
    deleted afterwards. Returns {name: (source, bytes, seconds)}."""
    sys.path.insert(0, R)
    import drive_data
    conf = f"{R}/rclone.conf"
    try:
        if subprocess.call("command -v rclone > /dev/null", shell=True):
            sh("apt-get -qq install -y rclone > /dev/null", log)
        sums = subprocess.run(["curl", "-fsSL", "--retry", "3", f"{url}/SHA256SUMS"], capture_output=True, text=True,
                              check=True).stdout
        with open(os.path.join(JOB, log), "a") as f:
            return drive_data.fetch(tars, dest, f"{R}/data_dl", conf, sums,
                                    lambda t: fetch_release_data([t], url, dest, log, links=False), f,
                                    par=int(os.environ.get("CPPWRF_JOB_DATA_PAR", "3")))
    finally:
        for p in (conf, f"{R}/data_dl"):
            subprocess.call(["rm", "-rf", p])


def sh(cmd, log, cwd=None, env=None):
    with open(os.path.join(JOB, log), "a") as f:
        f.write(f"$ {cmd}\n")
        f.flush()
        t = time.time()
        r = subprocess.run(cmd, shell=True, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT)
        f.write(f"[exit {r.returncode}, {time.time() - t:.0f} s]\n")
    return r.returncode


def out(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()


def timings(log):
    """(steps, stepping seconds, ns/cell/step) of each domain's "cppwrf: done" line in the log."""
    return [(int(k), s, n) for k, s, n in
            re.findall(r"cppwrf: done, (\d+) steps, stepping ([0-9.]+) s, ([0-9.]+) ns/cell/step", open(log).read())]


class GpuMemory:
    """The GPU's peak used memory (nvidia-smi every 0.2 s) while the block runs, and the value before it."""

    def __enter__(self):
        q = ["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"]
        self.idle = int((out(shlex.join(q)).split() or ["0"])[0])
        self.vals = []
        self.p = subprocess.Popen(q + ["-lms", "200"], stdout=subprocess.PIPE, text=True)
        self.th = threading.Thread(target=self.read, daemon=True)
        self.th.start()
        return self

    def read(self):
        for line in self.p.stdout:
            if line.strip().isdigit():
                self.vals.append(int(line))

    def __exit__(self, *exc):
        self.p.terminate()
        self.th.join(5)

    def text(self):
        if not self.vals:
            return "? (no nvidia-smi samples)"
        return f"{max(self.vals) - self.idle} MiB (peak {max(self.vals)} MiB, idle {self.idle} MiB)"


HOG = r"""
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>
int main(int, char** v) {
  std::size_t keep = std::size_t(std::atol(v[1])) << 20, f = 0, t = 0;
  cudaMemGetInfo(&f, &t);
  void* p = nullptr;
  if (f > keep && cudaMalloc(&p, f - keep) != cudaSuccess) { std::printf("hog: allocation failed\n"); return 1; }
  cudaMemGetInfo(&f, &t);
  std::printf("hog: %zu MiB free of %zu MiB\n", f >> 20, t >> 20);
  std::fflush(stdout);
  pause();
}
"""


def hold_device_memory(mib, note):
    """A process that leaves mib MiB of device memory free (it lives as long as this job)."""
    open(f"{R}/hog.cu", "w").write(HOG)
    if sh(f"nvcc -O2 {R}/hog.cu -o {R}/hog", "setup.log") != 0:
        note("device memory limit: the holder did not build")
        return
    p = subprocess.Popen([f"{R}/hog", str(mib)], stdout=subprocess.PIPE, text=True)
    note(f"device memory limit: {p.stdout.readline().strip()}")


def oom(log):
    """CPPWRF's "device memory too small" message of a log, shortened ('' when there is none)."""
    m = re.search(r"device memory too small: [^\n]*", open(log).read())
    return m.group(0)[:260] if m else ""


def meminfo(log):
    """The last CPPWRF_MEMINFO line of a log: (MiB used, stack limit in bytes, its reserve in MiB) or None."""
    m = re.findall(r"cppwrf: device memory at the end: (\d+) MiB used of \d+ MiB; stack limit (\d+) bytes x \d+ "
                   r"resident threads \((\d+) MiB\)", open(log).read())
    return tuple(int(x) for x in m[-1]) if m else None


def same_outputs(a, b):
    """The output files of two runs of a case (snapshots, NetCDF streams, restart files; no logs, diag.csv or
    json): (files compared, the names that differ or exist on one side only)."""
    def files(root):
        r = {}
        for d, _, fs in os.walk(root):
            for f in fs:
                if f.endswith(".bin") or f.endswith(".nc") or re.match(r"(wrfout|wrfrst|auxhist\d+)_d\d\d", f):
                    r[os.path.relpath(os.path.join(d, f), root)] = os.path.join(d, f)
        return r
    fa, fb = files(a), files(b)
    bad = sorted(set(fa) ^ set(fb))
    for f in sorted(set(fa) & set(fb)):
        if open(fa[f], "rb").read() != open(fb[f], "rb").read():
            bad.append(f)
    return len(set(fa) | set(fb)), bad


def base(name):
    """A demangled kernel name without "void " and its parameter list (templates kept); anonymous namespaces
    (nsys and cu++filt: <unnamed>, c++filt: (anonymous namespace)) as "anon"."""
    name = name.replace("(anonymous namespace)", "anon").replace("<unnamed>", "anon")
    name = name[5:] if name.startswith("void ") else name
    depth = 0
    for i, ch in enumerate(name):
        depth += (ch == "<") - (ch == ">")
        if ch == "(" and depth == 0:
            return name[:i]
    return name


def key(name):  # the demanglers space template arguments and print integer arguments differently
    k = re.sub(r"\s+", "", base(name)).replace("(bool)1", "true").replace("(bool)0", "false")
    return re.sub(r"\((unsigned)?(int|long|short|char)\)(-?\d+)", r"\3", k)


def key_regex(k):
    """An ncu -k regex on the mangled names for key k: its launcher and the functor's unqualified name."""
    m = re.match(r"[^<]*?(\w+)<(.*)>$", k)
    if not m:
        return re.escape(k.split("::")[-1])
    f = re.split(r"[<,]", m.group(2))[0].split("::")[-1]
    return f"{len(m.group(1))}{m.group(1)}I.*{len(f)}{f}[IE]"


def demangle(names):
    """cu++filt of mangled names (ncu prints its own shortened demangling; cuobjdump only mangled names)."""
    try:
        dem = subprocess.run(["cu++filt"], input="\n".join(names) + "\n", capture_output=True,
                             text=True).stdout.splitlines()
    except OSError:
        dem = []
    return dem if len(dem) == len(names) else list(names)


def short(name):
    return base(name).replace("cppwrf::detail::", "").replace("cppwrf::", "")


def res_usage(binary):
    """key -> (registers, stack bytes, local bytes, shared bytes) of every kernel in the binary (cuobjdump)."""
    cur, raw = None, {}
    for line in out(f"cuobjdump -res-usage {binary}").splitlines():
        m = re.match(r"\s*Function (\S+):", line)
        if m:
            cur = m.group(1)
        v = dict(re.findall(r"\b(REG|STACK|SHARED|LOCAL):(\d+)", line))
        if cur and "REG" in v:
            old = raw.get(cur, (0, 0, 0, 0))
            raw[cur] = tuple(max(o, int(v.get(f, 0))) for o, f in zip(old, ("REG", "STACK", "LOCAL", "SHARED")))
            cur = None
    names = list(raw)
    dem = demangle(names)
    res = {key(d): raw[n] for n, d in zip(names, dem)}
    with open(os.path.join(JOB, f"res-usage-{os.path.basename(os.path.dirname(binary))}.txt"), "w") as f:
        f.write("REG STACK LOCAL SHARED kernel\n")
        for n, d in sorted(zip(names, dem), key=lambda x: -raw[x[0]][1]):
            f.write("%3d %6d %6d %6d %s\n" % (*raw[n], short(d)))
    return res


PROF = f"{R}/prof"
NSYS_REPORTS = ("cuda_gpu_kern_sum", "cuda_api_sum", "cuda_gpu_mem_size_sum")


def nsys_run(tag, part, cmd, run_time, env):
    """nsys of the case for run_time; (steps of the first domain, stepping seconds), {report: rows}."""
    rep, o = f"{PROF}/{tag}_{part}", os.path.join(JOB, "nsys", f"{tag}_{part}")
    os.makedirs(PROF, exist_ok=True)
    os.makedirs(os.path.dirname(o), exist_ok=True)
    log, d = f"nsys-{tag}-{part}.log", f"{R}/bench/{tag}_nsys"
    c = cmd(d, run_time)
    sh(f"rm -rf {d} && nsys profile --trace=cuda --sample=none --cpuctxsw=none --force-overwrite=true -o {rep} "
       f"{shlex.join(c)}", log, cwd=SRC, env=env)
    sh(f"nsys stats -q -f csv -r {','.join(NSYS_REPORTS)} -o {o} {rep}.nsys-rep", log)
    for f in glob.glob(rep + ".*"):  # the reports are large: only the tables come back
        os.remove(f)
    rows = {}
    for r in NSYS_REPORTS:
        fs = glob.glob(f"{o}*{r}*.csv")
        rows[r] = list(csv.DictReader(open(fs[0]))) if fs else []
    done = timings(os.path.join(JOB, log))
    return (done[0][0], float(done[0][1])) if done else (0, 0.0), rows


def profile_nsys(tag, cmd, t, env, note):
    """The time loop per step from the whole and the half run; the top 15 kernels (keys) for ncu."""
    (sf, wf), f = nsys_run(tag, "full", cmd, t, env)
    (sh_, wh), h = nsys_run(tag, "half", cmd, t // 2, env)
    ds = sf - sh_
    if ds <= 0:
        note(f"nsys {tag}: no steps (see nsys-{tag}-*.log)")
        return []

    def table(rows, name, cols):
        d = {}
        for r in rows:
            v = d.setdefault(r.get(name, "?"), [0.0] * len(cols))
            for i, c in enumerate(cols):
                v[i] += float(r.get(c) or 0)
        return d

    kc = ("Total Time (ns)", "Instances")
    kf = table(f["cuda_gpu_kern_sum"], "Name", kc)
    kh = table(h["cuda_gpu_kern_sum"], "Name", kc)
    ac = ("Num Calls", "Total Time (ns)")
    af, ah = table(f["cuda_api_sum"], "Name", ac), table(h["cuda_api_sum"], "Name", ac)
    mc = ("Count", "Total (MB)")
    mf, mh = table(f["cuda_gpu_mem_size_sum"], "Operation", mc), table(h["cuda_gpu_mem_size_sum"], "Operation", mc)

    def per_step(a, b, n, i):
        return (a.get(n, [0, 0])[i] - b.get(n, [0, 0])[i]) / ds

    ks = {}  # kernels merged by key (one functor can be launched from several translation units)
    for n in kf:
        e = ks.setdefault(key(n), [n, 0.0, 0.0, 0.0, 0.0])
        e[1] += kf[n][0]
        e[2] += kf[n][1]
        e[3] += per_step(kf, kh, n, 0)
        e[4] += per_step(kf, kh, n, 1)
    launches = sum(e[4] for e in ks.values())
    kms = sum(e[3] for e in ks.values()) / 1e6
    top = sorted((x for x in ks.items() if x[1][4] > 0), key=lambda x: -x[1][3])[:15]
    api = sorted(((n, per_step(af, ah, n, 0), per_step(af, ah, n, 1) / 1e6) for n in af), key=lambda x: -x[1])
    mem = [(n, per_step(mf, mh, n, 0), per_step(mf, mh, n, 1)) for n in mf]
    os.makedirs(os.path.join(JOB, "profile"), exist_ok=True)
    with open(os.path.join(JOB, "profile", f"{tag}.txt"), "w") as o:
        o.write(f"{tag}: nsys runs of {sf} and {sh_} steps (first domain), stepping {wf:.3f} s and {wh:.3f} s under "
                f"nsys; per step of the time loop (difference / {ds} steps):\n")
        o.write(f"  wall {1e3 * (wf - wh) / ds:.3f} ms, kernels {kms:.3f} ms, {launches:.1f} kernel launches\n")
        o.write("  CUDA API calls per step (calls, ms):\n")
        for n, c, ms in api:
            if abs(c) >= 0.05:
                o.write(f"    {c:10.2f} {ms:9.3f}  {n}\n")
        o.write("  device memory operations per step (count, MB):\n")
        for n, c, mb in mem:
            o.write(f"    {c:10.2f} {mb:10.4f}  {n}\n")
        o.write("  top 15 kernels by time per step: ms/step, launches/step, us/launch, whole run ms, launches\n")
        for k, (n, tt, ni, dt, dn) in top:
            o.write(f"    {dt / 1e6:8.3f} {dn:7.1f} {dt / dn / 1e3 if dn else 0:9.1f} {tt / 1e6:10.1f} {ni:8.0f}  "
                    f"{short(n)}\n")
    calls = {n: c for n, c, _ in api}
    syncs = sum(c for n, c in calls.items() if "Synchronize" in n)
    allocs = sum(c for n, c in calls.items() if re.search(r"Malloc|Free|HostAlloc", n))
    copies = " ".join(f"{n.strip('[]').replace('CUDA ', '')} {c:.1f} ({mb:.3f} MB)" for n, c, mb in mem if abs(c) >= 0.05)
    note(f"nsys {tag}: per step {1e3 * (wf - wh) / ds:.2f} ms wall, {kms:.2f} ms kernels, {launches:.0f} launches, "
         f"{syncs:.1f} syncs, {allocs:.1f} alloc/free; copies: {copies or 'none'}")
    return [k for k, _ in top]


NCU_METRICS = ["gpu__time_duration.sum", "sm__warps_active.avg.pct_of_peak_sustained_active",
               "sm__maximum_warps_per_active_cycle_pct", "launch__registers_per_thread",
               "l1tex__t_bytes_pipe_lsu_mem_local_op_ld.sum", "l1tex__t_bytes_pipe_lsu_mem_local_op_st.sum",
               "dram__bytes.sum", "sm__throughput.avg.pct_of_peak_sustained_elapsed"]


def profile_ncu(tag, cmd, run_time, env, ncu, top, res, note):
    """ncu on the chosen kernels' launches of the first steps, aggregated per kernel (profile/NAME_ncu.txt)."""
    if ncu == "top":
        if not top:
            note(f"ncu {tag}: --ncu top needs the nsys top kernels")
            return
        rx = "|".join(key_regex(k) for k in top)
    else:
        rx = ncu
    rep, d = f"{PROF}/{tag}_ncu", f"{R}/bench/{tag}_ncu"
    os.makedirs(PROF, exist_ok=True)
    for metrics in (NCU_METRICS, NCU_METRICS[:4]):  # the smaller set when a metric is unknown to this GPU
        for f in glob.glob(rep + ".*"):
            os.remove(f)
        sh(f"rm -rf {d} && ncu --kernel-name-base mangled -k {shlex.quote('regex:' + rx)} --launch-count 500 "
           f"--metrics {','.join(metrics)} -f -o {rep} {shlex.join(cmd(d, max(1, int(run_time))))}",
           f"ncu-{tag}.log", cwd=SRC, env=env)
        if os.path.exists(rep + ".ncu-rep"):
            break
    raw = os.path.join(JOB, "profile", f"{tag}_ncu.csv")
    os.makedirs(os.path.dirname(raw), exist_ok=True)
    sh(f"ncu --import {rep}.ncu-rep --csv --page raw --print-units base --print-kernel-base mangled > {raw}",
       f"ncu-{tag}.log")
    rows = list(csv.reader(open(raw))) if os.path.exists(raw) else []
    if len(rows) < 3 or "Kernel Name" not in rows[0]:
        note(f"ncu {tag}: no kernels profiled (see ncu-{tag}.log)")
        return
    hd = rows[0]
    agg = {}
    mangled = sorted({r[hd.index("Kernel Name")] for r in rows[2:]})
    dem = dict(zip(mangled, demangle(mangled)))
    for r in rows[2:]:  # rows[1]: units
        d = dict(zip(hd, r))
        n = dem[d["Kernel Name"]]
        e = agg.setdefault(key(n), {"name": n, "n": 0})
        e["n"] += 1
        for m in NCU_METRICS:
            try:
                e[m] = e.get(m, 0.0) + float(d.get(m, "").replace(",", ""))
            except ValueError:
                pass
    order = [k for k in top if k in agg] + sorted(k for k in agg if k not in top)
    with open(os.path.join(JOB, "profile", f"{tag}_ncu.txt"), "w") as o:
        o.write(f"{tag}: ncu, {run_time:.0f} s of run time, kernels {'nsys top 15' if ncu == 'top' else rx}; means per "
                "launch: launches, us, achieved / theoretical occupancy %, SM throughput %, registers (cuobjdump: "
                "stack bytes), local load / store KB, DRAM GB/s\n")
        for k in order:
            e, n = agg[k], agg[k]["n"]
            g = (lambda m: e.get(m, float("nan")) / n)
            r = res.get(k, (0, 0, 0, 0))
            us = g("gpu__time_duration.sum") / 1e3
            o.write(f"  {n:4d} {us:9.1f} {g(NCU_METRICS[1]):6.1f} {g(NCU_METRICS[2]):6.1f} {g(NCU_METRICS[7]):6.1f} "
                    f"{g(NCU_METRICS[3]):4.0f} ({r[1]:6d}) {g(NCU_METRICS[4]) / 1e3:10.1f} {g(NCU_METRICS[5]) / 1e3:10.1f} "
                    f"{g(NCU_METRICS[6]) / us / 1e3 if us else 0:8.1f}  {short(e['name'])}\n")
    note(f"ncu {tag}: {sum(e['n'] for e in agg.values())} launches of {len(agg)} kernels (profile/{tag}_ncu.txt)")


def main():
    os.makedirs(JOB, exist_ok=True)
    summary = open(os.path.join(JOB, "summary.txt"), "w")

    def note(s):
        summary.write(s + "\n")
        summary.flush()

    try:
        job(note)
    except Exception as e:  # noqa: BLE001 - colab_run.sh waits for the done file: always write it
        note(f"job error: {type(e).__name__}: {e}")
    summary.close()
    sh(f"tar czf {R}/results.tar.gz -C {R} job", "pack.log")
    open(os.path.join(JOB, "done"), "w").write("done\n")


def job(note):
    cases = os.environ.get("CPPWRF_JOB_CASES", "")
    files = [f for f in os.environ.get("CPPWRF_JOB_FILES", "").split(",") if f]
    bench = [b for b in os.environ.get("CPPWRF_JOB_BENCH", "").split(",") if b]
    gpu = out("nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader")
    cpu = out("grep -m1 'model name' /proc/cpuinfo")
    nvcc = out("nvcc --version | tail -2 | head -1")
    commit = open(f"{R}/commit.txt").read().strip() if os.path.exists(f"{R}/commit.txt") else "?"
    note(f"GPU: {gpu}")
    note(f"CPU: {out('nproc')} cores, {cpu}")
    note(f"nvcc: {nvcc}")
    note(f"commit: {commit}")

    sh("apt-get -qq update && apt-get -qq install -y libnetcdf-dev > /dev/null", "setup.log")
    sh("pip -q install netCDF4 numpy", "setup.log")
    rel = [t for t in os.environ.get("CPPWRF_JOB_DATA_TARS", "").split(",") if t]
    sh(f"rm -rf {SRC} {R}/data && mkdir -p {SRC} {R}/data && tar xzf {R}/src.tar.gz -C {SRC} "
       + ("" if rel else f"&& tar xf {R}/data.tar -C {R}/data"), "setup.log")
    if rel and os.environ.get("CPPWRF_JOB_DATA_SOURCE") == "drive":
        t = time.time()
        got = fetch_drive_data(rel, os.environ["CPPWRF_JOB_DATA_URL"], f"{R}/data", "setup.log")
        by = {k: [n for n, v in got.items() if v[0] == k] for k in ("drive", "release")}
        note(f"data: drive tars {', '.join(by['drive']) or '-'} ({sum(got[n][1] for n in by['drive']) / 1e9:.1f} GB); "
             f"release tars {', '.join(by['release']) or '-'} ({time.time() - t:.0f} s)")
    elif rel:
        t = time.time()
        fetch_release_data(rel, os.environ["CPPWRF_JOB_DATA_URL"], f"{R}/data", "setup.log")
        note(f"data: release tars {', '.join(rel)} ({time.time() - t:.0f} s)")
    nproc = int(out("nproc") or "4")
    bins = {}
    for name, dp in (("cuda", "OFF"), ("cuda_dp", "ON")):
        b = f"{R}/build-{name}"
        t = time.time()
        rc = sh(f"cmake -S {SRC} -B {b} -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE={dp} -DCPPWRF_CUDA_FP32_IDENTITY=OFF "
                f"&& cmake --build {b} -j{nproc} --target cppwrf"
                # cppwrf_real for the cppwrf-run cases that start from met_em files (tests/verify/cases/90_dropin.py)
                + (" cppwrf_real" if dp == "ON" else ""), f"build-{name}.log")
        note(f"build {name}: exit {rc}, {time.time() - t:.0f} s")
        if rc == 0:
            bins[name] = f"{b}/cppwrf"
    base_bins, BASE_SRC = {}, f"{R}/cppwrf-base"
    if os.environ.get("CPPWRF_JOB_BASE") == "1":
        sh(f"rm -rf {BASE_SRC} && mkdir -p {BASE_SRC} && tar xzf {R}/base.tar.gz -C {BASE_SRC}", "setup.log")
        for name, dp in (("cuda", "OFF"), ("cuda_dp", "ON")):
            b = f"{R}/build-base-{name}"
            t = time.time()
            rc = sh(f"cmake -S {BASE_SRC} -B {b} -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON "
                    f"-DCPPWRF_DOUBLE={dp} -DCPPWRF_CUDA_FP32_IDENTITY=OFF && cmake --build {b} -j{nproc} --target cppwrf", f"build-base-{name}.log")
            note(f"build base {name}: exit {rc}, {time.time() - t:.0f} s")
            if rc == 0:
                base_bins[name] = f"{b}/cppwrf"

    if os.environ.get("CPPWRF_JOB_DEVICE_MIB"):
        hold_device_memory(int(os.environ["CPPWRF_JOB_DEVICE_MIB"]), note)
        os.environ["CPPWRF_DEVICE_MEMORY_MIB"] = os.environ["CPPWRF_JOB_DEVICE_MIB"]  # the work buffers' budget too

    # glibc's math functions on this GPU (src/core/glibc_math.hpp, the CUDA FP64 build's libm) against the same code
    # on the host: CPPWRF_JOB_GLIBC_PROOF random inputs per function (default 10^7; 0: none)
    n_proof = int(os.environ.get("CPPWRF_JOB_GLIBC_PROOF", "10000000"))
    if n_proof > 0:
        rc = sh(f"nvcc -std=c++20 -O3 --fmad=false -arch=native -DCPPWRF_GLIBC_MATH -Isrc -Itools "
                f"-Xcompiler -fopenmp,-ffp-contract=off tools/glibc_math_proof_cuda.cu -o {R}/glibc_math_proof_cuda "
                f"&& {R}/glibc_math_proof_cuda {n_proof}", "glibc_proof.log", cwd=SRC)
        lines = [l for l in open(os.path.join(JOB, "glibc_proof.log")) if l.startswith("glibc_math_proof_cuda:")]
        note(f"glibc device math: exit {rc}, {lines[-1].strip() if lines else 'no result'}")

    env = dict(os.environ, CPPWRF_WRF_RUNS=WR, CPPWRF_WRF_REF=f"{R}/data/wrf_ref", OMP_NUM_THREADS="4")
    if cases and bins:
        args = " ".join(f"--{k.replace('_', '-')} {v}" for k, v in bins.items())
        sh(f"python3 tests/verify/wrf_suite.py {args} --only {cases} --exact --out {R}/suite", "suite.log", cwd=SRC,
           env=env)
        for line in open(os.path.join(JOB, "suite.log")):
            if re.match(r"(PASS|FAIL|SKIP|ERROR|SUITE)\s", line):
                note("suite " + line.rstrip())

    if files and "cuda_dp" in bins:  # the GPU's wrfout / wrfrst files: variables, attributes and times as WRF's
        sh(f"bash tests/verify/run_wrf_files_test.sh {R}/build-cuda_dp {' '.join(files)}", "files.log", cwd=SRC,
           env=dict(env, CPPWRF_FILES_NO_VALUES="1", CPPWRF_SCRATCH=f"{R}/files"))
        for line in open(os.path.join(JOB, "files.log")):
            if re.match(r"(PASS|FAIL|SKIP|compared)\s", line):
                note("files " + line.rstrip())

    if bench:  # the suite cases again, without history output, for the stepping time
        sys.path.insert(0, os.path.join(SRC, "tests", "verify"))
        os.environ.update(CPPWRF_WRF_RUNS=WR)
        import wrf_suite
        keys = [k for k in os.environ.get("CPPWRF_JOB_ENV_KEYS", "").split(",") if k]
        plain = {k: v for k, v in env.items() if k not in keys}
        prof = {k: v for k, v in env.items() if k != "CPPWRF_KTIME"}
        nsys = os.environ.get("CPPWRF_JOB_NSYS") == "1"
        ncu = os.environ.get("CPPWRF_JOB_NCU", "")
        if nsys or ncu:
            res = {k: res_usage(b) for k, b in bins.items()}
        cases = {c[0]: c for c in wrf_suite.CASES}
        for spec in bench:
            name, _, over = spec.partition("@")
            if name not in cases:
                note(f"bench {spec}: no such suite case")
                continue
            _, key, cfg, sets, wo, t, tol = cases[name]
            key = over or key
            if key not in bins:
                continue
            tag = name + (f"@{over}" if over else "")

            def cmd(o, run_time, binary=None, quiet=True):
                c = [binary or bins[key], cfg, "--set", f"output.dir={o}"]
                for s in sets + [f"run.run_time={int(run_time)}"] + (
                        ["output.out_interval=1000000", "output.diag_interval=1000000"] if quiet else []):
                    c += ["--set", s]
                return c

            if key in base_bins:  # the base build and this one in turn (the base runs in its own source tree)
                st, pk, mi = {"base": [], "new": []}, {}, {}
                menv = dict(plain, CPPWRF_MEMINFO="1")
                quick = os.environ.get("CPPWRF_JOB_AB") == "quick"
                for rnd in (1,) if quick else (1, 2):
                    for v, b, cwd in (("base", base_bins[key], BASE_SRC), ("new", bins[key], SRC)):
                        log, o = f"ab-{v}{rnd}-{tag}.log", f"{R}/bench/ab_{v}"
                        with GpuMemory() as mem:
                            sh(f"rm -rf {o} && {shlex.join(cmd(o, t, b))}", log, cwd=cwd, env=menv)
                        d = timings(os.path.join(JOB, log))
                        st[v].append(d[0][1] if d else "? " + oom(os.path.join(JOB, log)))
                        pk[v] = max(mem.vals) - mem.idle if mem.vals else -1
                        mi[v] = meminfo(os.path.join(JOB, log))
                note(f"ab {tag}: stepping s base {', '.join(st['base'])} new {', '.join(st['new'])}; peak MiB "
                     f"{pk['base']} -> {pk['new']}; stack limit B (reserve MiB) "
                     + " -> ".join(f"{mi[v][1]} ({mi[v][2]})" if mi[v] else "?" for v in ("base", "new")))
                if quick:  # one run of each build only (does the case fit, its time and memory)
                    continue
                if "CPPWRF_KTIME" in keys:
                    sh(f"rm -rf {R}/bench/ab_base && {shlex.join(cmd(R + '/bench/ab_base', t, base_bins[key]))}",
                       f"bench-env-base-{tag}.log", cwd=BASE_SRC, env=env)
                for v, b, cwd in (("base", base_bins[key], BASE_SRC), ("new", bins[key], SRC)):
                    o = f"{R}/bench/out_{v}"
                    sh(f"rm -rf {o} && {shlex.join(cmd(o, t, b, quiet=False))}", f"ab-out-{v}-{tag}.log", cwd=cwd,
                       env=plain)
                n, bad = same_outputs(f"{R}/bench/out_base", f"{R}/bench/out_new")
                note(f"ab {tag}: outputs of base and new: {n} files, " +
                     ("IDENTICAL" if n and not bad else "DIFFERENT: " + " ".join(bad[:8]) if bad else "none written"))
                sh(f"rm -rf {R}/bench/out_base {R}/bench/out_new", "setup.log")

            o = f"{R}/bench/{tag}"
            with GpuMemory() as mem:
                sh(f"rm -rf {o} && {shlex.join(cmd(o, t))}", f"bench-{tag}.log", cwd=SRC, env=plain)
            # one line per domain (a nest's parent first: its stepping time contains the nests' steps)
            done = timings(os.path.join(JOB, f"bench-{tag}.log"))
            note(f"bench {tag}: " + ("; ".join(f"{s} s stepping, {n} ns/cell/step, {k} steps" for k, s, n in done)
                                     if done else "no timing (see log) " + oom(os.path.join(JOB, f"bench-{tag}.log")))
                 + f"; device memory {mem.text()}")
            if keys:
                ev = " ".join(f"{k}={os.environ[k]}" for k in keys)
                sh(f"rm -rf {o} && {shlex.join(cmd(o, t))}", f"bench-env-{tag}.log", cwd=SRC, env=env)
                d2 = timings(os.path.join(JOB, f"bench-env-{tag}.log"))
                note(f"bench {tag} ({ev}): " + (f"{d2[0][1]} s stepping" if d2 else "no timing (see log)"))
            if not done:
                continue
            top = profile_nsys(tag, cmd, t, prof, note) if nsys else []
            if ncu:
                profile_ncu(tag, cmd, 2 * t / done[0][0], prof, ncu, top, res[key], note)


if __name__ == "__main__":
    main()
