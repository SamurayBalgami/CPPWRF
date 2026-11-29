#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The Drive mirror of the cppwrf-data release (data-v1): Google Drive folder cppwrf-data of the rclone remote
cppwrf-drive holds each release tar whole (its 512 MiB .partNNN assets joined, the name tools/colab/colab_suite.sh's
chroot job reads), the release's whole assets as they are (NAME.links, ...), RELEASE_SHA256SUMS (the release's
SHA256SUMS of the last sync) and MANIFEST.tsv: per file the bytes, the part size, the digest of its SHA256SUMS lines
(which release version of the tar the copy is), Drive's MD5, the whole file's SHA256, when and how it was checked.

  drive_data.py sync [--par N] [--only TAR,...] [--remote R] [--conf FILE] [--url URL]
      on a machine with fast links to GitHub and Google (tools/colab/drive_release_sync.sh runs it on the cloud
      box): every release file whose Drive copy is missing, stale or unchecked. A Drive copy with the release's size
      is read back and checked part by part against SHA256SUMS ("verified"); any other is streamed from the release
      (each part's SHA256 checked on the way, nothing on disk) to NAME.partial, renamed to NAME when every part
      matched and Drive's MD5 equals the streamed bytes' MD5 ("copied"). MANIFEST.tsv is rewritten after each file.
      Exit 0 when every file is on Drive and checked.
  drive_data.py check [--only TAR,...]   what sync would do (no transfer)

The GPU side (tools/colab/remote_job.py, colab_run.sh --release-data with --data-source drive, the default) uses
fetch(): the tars a case set needs from Drive, PAR downloads ahead of the unpacking, each checked part by part
against the release's SHA256SUMS before tar -x; a tar that is not in the manifest for the current SHA256SUMS, or
whose download or check fails, comes from the release instead (fallback).
"""
import argparse
import concurrent.futures as cf
import datetime
import hashlib
import io
import os
import re
import subprocess
import sys
import threading
import time

URL = "https://github.com/Xassemblianist/cppwrf-data/releases/download/data-v1"
API = "https://api.github.com/repos/Xassemblianist/cppwrf-data/releases/tags/data-v1"
REMOTE = "cppwrf-drive:cppwrf-data"
MANIFEST = "MANIFEST.tsv"
COLS = ("name", "bytes", "part_bytes", "parts_digest", "drive_md5", "sha256", "checked_utc", "how")
CHUNK = 1 << 24


def parse_sums(text):
    """SHA256SUMS -> {file: [(asset, sha256), ...]}: a tar's .partNNN assets in order, a whole asset alone."""
    files = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        d, a = line.split()
        a = a.lstrip("*")
        m = re.fullmatch(r"(.+)\.part(\d+)", a)
        files.setdefault(m.group(1) if m else a, []).append((int(m.group(2)) if m else -1, a, d.lower()))
    return {f: [(a, d) for _, a, d in sorted(v)] for f, v in files.items()}


def digest(parts):
    return hashlib.sha256("".join(f"{d} {a}\n" for a, d in parts).encode()).hexdigest()


def read_manifest(text):
    m = {}
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        v = line.split("\t")
        if len(v) == len(COLS):
            m[v[0]] = dict(zip(COLS, v))
    return m


def write_manifest(m):
    out = io.StringIO()
    out.write("# " + "\t".join(COLS) + "\n")
    for k in sorted(m):
        out.write("\t".join(str(m[k][c]) for c in COLS) + "\n")
    return out.getvalue()


class Segments:
    """Bytes in, SHA256 per part of `part_bytes` (the last one shorter) and of the whole, MD5 of the whole."""

    def __init__(self, part_bytes):
        self.size, self.n = part_bytes, 0
        self.cur, self.left = hashlib.sha256(), part_bytes
        self.parts, self.whole, self.md5, self.done = [], hashlib.sha256(), hashlib.md5(), False

    def update(self, b):
        self.whole.update(b)
        self.md5.update(b)
        self.n += len(b)
        mv = memoryview(b)
        while len(mv):
            k = min(self.left, len(mv))
            self.cur.update(mv[:k])
            mv, self.left = mv[k:], self.left - k
            if self.left == 0:
                self.parts.append(self.cur.hexdigest())
                self.cur, self.left = hashlib.sha256(), self.size

    def finish(self):
        if not self.done and (self.left != self.size or not self.parts):
            self.parts.append(self.cur.hexdigest())
        self.done = True
        return self.parts

    def matches(self, parts):
        return self.finish() == [d for _, d in parts]


def check_file(path, parts, part_bytes):
    """A local file against the release's parts (SHA256 of each part_bytes piece). (ok, sha256)."""
    s = Segments(part_bytes)
    with open(path, "rb") as f:
        while b := f.read(CHUNK):
            s.update(b)
    return s.matches(parts), s.whole.hexdigest()


# ---------------------------------------------------------------- sync (release -> Drive)

def rclone(args, conf=None, **kw):
    return subprocess.run(["rclone", *(["--config", conf] if conf else []), *args], **kw)


def asset_sizes(api):
    """{asset: bytes} of the release (GitHub API, unauthenticated: one call per 100 assets)."""
    import json
    rel = json.loads(subprocess.run(["curl", "-fsSL", "--retry", "3", api], capture_output=True, check=True).stdout)
    sizes, page = {}, 1
    while True:
        a = json.loads(subprocess.run(["curl", "-fsSL", "--retry", "3",
                                       f"{rel['assets_url']}?per_page=100&page={page}"],
                                      capture_output=True, check=True).stdout)
        sizes.update({x["name"]: x["size"] for x in a})
        if len(a) < 100:
            return sizes
        page += 1


def drive_listing(remote, conf):
    import json
    r = rclone(["lsjson", "--hash", "--files-only", remote], conf, capture_output=True, text=True, timeout=900, check=True)
    out = {}
    for e in json.loads(r.stdout):
        out[e["Name"]] = (e["Size"], (e.get("Hashes") or {}).get("md5", ""))
    return out


def plan(sums, sizes, listing, manifest):
    """[(file, parts, total, part_bytes, action)]: ok (manifest, size and MD5 agree), verify (Drive copy has the
    release's size), copy (missing or other size)."""
    out = []
    for f, parts in sorted(sums.items()):
        if f == "SHA256SUMS":
            continue
        total = sum(sizes[a] for a, _ in parts)
        pb = sizes[parts[0][0]]
        m, d = manifest.get(f), listing.get(f)
        if m and d and m["parts_digest"] == digest(parts) and int(m["bytes"]) == total == d[0] and m["drive_md5"] == d[1]:
            act = "ok"
        elif d and d[0] == total:
            act = "verify"
        else:
            act = "copy"
        out.append((f, parts, total, pb, act))
    return out


AHEAD = 3


def get_part(url, asset, want):
    """One release asset in memory, its SHA256 checked (3 tries)."""
    for attempt in range(3):
        r = subprocess.run(["curl", "-fsSL", "--retry", "3", "--connect-timeout", "20", "--max-time", "1800",
                            f"{url}/{asset}"], stdout=subprocess.PIPE)
        if r.returncode == 0 and hashlib.sha256(r.stdout).hexdigest() == want:
            return r.stdout
        time.sleep(10)
    raise RuntimeError(f"{asset}: download or SHA256 failed")


RC = ["--low-level-retries", "20", "--drive-chunk-size", "256M"]  # rclone's shared client ID is rate limited: few, retried calls


def rc_args(a):
    return ["rclone", *(["--config", a.conf] if a.conf else [])]


def verify_once(f, parts, total, pb, a):
    """(Segments, ok): the Drive copy read back; None when rclone failed (try again)."""
    s = Segments(pb)
    p = subprocess.Popen(rc_args(a) + ["cat", f"{a.remote}/{f}", *RC], stdout=subprocess.PIPE)
    while b := p.stdout.read(CHUNK):
        s.update(b)
    if p.wait() != 0:
        return None
    return s, s.n == total and s.matches(parts)


def copy_once(f, parts, total, pb, a):
    """The release's parts streamed to NAME.partial on Drive and renamed to NAME; the Segments or raises."""
    s = Segments(pb)
    tmp = f"{a.remote}/{f}.partial"
    up = subprocess.Popen(rc_args(a) + ["rcat", tmp, *RC], stdin=subprocess.PIPE)
    try:
        # the parts are fetched (and checked) up to AHEAD at a time while the earlier ones go to Drive
        with cf.ThreadPoolExecutor(AHEAD) as dl:
            pend = [dl.submit(get_part, a.url, asset, want) for asset, want in parts[:AHEAD]]
            for k in range(len(parts)):
                data = pend[k].result()
                pend[k] = None
                if k + AHEAD < len(parts):
                    pend.append(dl.submit(get_part, a.url, *parts[k + AHEAD]))
                s.update(data)
                up.stdin.write(data)
                del data
        up.stdin.close()
        if up.wait() != 0:
            raise RuntimeError(f"{f}: rcat to Drive failed")
        if s.n != total or not s.matches(parts):
            raise RuntimeError(f"{f}: streamed bytes do not match the release")
        r = rclone(["md5sum", tmp, *RC], a.conf, capture_output=True, text=True)
        got = r.stdout.split()[0] if r.returncode == 0 and r.stdout.split() else ""
        if got != s.md5.hexdigest():
            raise RuntimeError(f"{f}: Drive MD5 {got or '?'} != streamed {s.md5.hexdigest()}")
        if rclone(["moveto", tmp, f"{a.remote}/{f}", *RC], a.conf).returncode != 0:
            raise RuntimeError(f"{f}: rename on Drive failed")
    except BaseException:
        up.kill()
        up.wait()
        rclone(["deletefile", tmp], a.conf, capture_output=True)
        raise
    return s


def sync_one(f, parts, total, pb, act, a):
    """verify or copy one file (each up to TRIES times, a minute apart); the manifest row or raises."""
    t0, how, s, tries = time.time(), None, None, a.tries
    if act == "verify":
        for k in range(tries):
            r = verify_once(f, parts, total, pb, a)
            if r is not None:
                s, ok = r
                if ok:
                    how = "verified"
                else:
                    log(f"STALE {f}: the Drive copy differs from the release, copying")
                break
            log(f"RETRY {f}: reading the Drive copy failed")
            time.sleep(60)
    if how is None:
        for k in range(tries):
            try:
                s = copy_once(f, parts, total, pb, a)
                how = "copied"
                break
            except Exception as e:  # noqa: BLE001 - rate limits: the whole file again
                if k == tries - 1:
                    raise
                log(f"RETRY {f}: {e}")
                time.sleep(60 * (k + 1))
    dt = time.time() - t0
    log(f"{how.upper()} {f} {total} {dt:.0f} s ({total / 1e6 / max(dt, 1e-3):.0f} MB/s)")
    return dict(name=f, bytes=total, part_bytes=pb, parts_digest=digest(parts), drive_md5=s.md5.hexdigest(),
                sha256=s.whole.hexdigest(),
                checked_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), how=how)


_log_lock = threading.Lock()


def log(s):
    with _log_lock:
        print(f"[drive_data] {time.strftime('%H:%M:%S')} {s}", flush=True)


def cmd_sync(a):
    sums_text = subprocess.run(["curl", "-fsSL", "--retry", "3", f"{a.url}/SHA256SUMS"], capture_output=True,
                               text=True, check=True).stdout
    sums = parse_sums(sums_text)
    if a.only:
        want = set(a.only.split(","))
        want |= {w + ".links" for w in want if w + ".links" in sums}
        missing = want - set(sums)
        if missing:
            sys.exit(f"not in the release: {', '.join(sorted(missing))}")
        sums = {f: p for f, p in sums.items() if f in want}
    sizes = asset_sizes(a.api)
    rclone(["mkdir", a.remote], a.conf, check=True, timeout=120)
    listing = drive_listing(a.remote, a.conf)
    mt = rclone(["cat", f"{a.remote}/{MANIFEST}"], a.conf, capture_output=True, text=True) if MANIFEST in listing else None
    manifest = read_manifest(mt.stdout) if mt and mt.returncode == 0 else {}
    todo = plan(sums, sizes, listing, manifest)
    n = {k: sum(1 for t in todo if t[4] == k) for k in ("ok", "verify", "copy")}
    gib = {k: sum(t[2] for t in todo if t[4] == k) / 2**30 for k in n}
    log(f"{len(todo)} files: ok {n['ok']}, verify {n['verify']} ({gib['verify']:.1f} GiB), "
        f"copy {n['copy']} ({gib['copy']:.1f} GiB)")
    if a.cmd == "check":
        for f, _, total, _, act in todo:
            if act != "ok":
                print(f"{act} {f} {total}")
        return 0
    lock = threading.Lock()
    failed = []

    def save():
        p = rclone(["rcat", f"{a.remote}/{MANIFEST}"], a.conf, input=write_manifest(manifest).encode())
        if p.returncode:
            log("WARNING: MANIFEST.tsv not written")

    def run(t):
        try:
            row = sync_one(*t, a)
        except Exception as e:  # noqa: BLE001 - one file's failure must not stop the others
            log(f"FAILED {t[0]}: {e}")
            with lock:
                failed.append(t[0])
                manifest.pop(t[0], None)
                save()
            return
        with lock:
            manifest[t[0]] = row
            save()

    # largest first: the long transfers start early
    with cf.ThreadPoolExecutor(a.par) as ex:
        list(ex.map(run, sorted((t for t in todo if t[4] != "ok"), key=lambda t: -t[2])))
    with lock:
        for f in [f for f in manifest if f not in parse_sums(sums_text) and not a.only]:
            manifest.pop(f)  # no longer in the release
        save()
    rclone(["rcat", f"{a.remote}/RELEASE_SHA256SUMS"], a.conf, input=sums_text.encode())
    if failed:
        log(f"FAILED {len(failed)}: {', '.join(failed)}")
        return 1
    log(f"all {len(todo)} files on Drive and checked against SHA256SUMS ({a.remote}/{MANIFEST})")
    return 0


# ---------------------------------------------------------------- fetch (Drive -> GPU runtime)

def fetch(tars, dest, work, conf, sums_text, release_fallback, logf, remote=REMOTE, par=3):
    """The tars (and their NAME.links) into DEST: from Drive when MANIFEST.tsv has them for this SHA256SUMS, each
    downloaded into WORK (PAR ahead of the unpacking), checked part by part, unpacked in order and deleted;
    release_fallback(name) for any other. Returns {name: (source, bytes, seconds)}."""
    sums = parse_sums(sums_text)
    for t in tars:
        if t not in sums:
            raise RuntimeError(f"DATA_FAILED {t}: not in SHA256SUMS")
    items = list(tars) + [t + ".links" for t in tars if t + ".links" in sums]
    mt = rclone(["cat", f"{remote}/{MANIFEST}"], conf, capture_output=True, text=True, timeout=300)
    manifest = read_manifest(mt.stdout) if mt.returncode == 0 else {}
    os.makedirs(work, exist_ok=True)

    def on_drive(t):
        m = manifest.get(t)
        return m if m and m["parts_digest"] == digest(sums[t]) else None

    def download(t):
        p, t0 = os.path.join(work, t), time.time()
        r = rclone(["copyto", f"{remote}/{t}", p, "--multi-thread-streams", "8", "--multi-thread-cutoff", "64M",
                    "--retries", "3", "--low-level-retries", "20"], conf, stdout=logf, stderr=logf)
        return p, r.returncode, time.time() - t0

    res = {}
    with cf.ThreadPoolExecutor(par) as ex:
        fut = {}

        def ahead(i):
            for t in items[i:i + par]:
                if t not in fut and on_drive(t):
                    fut[t] = ex.submit(download, t)

        for i, t in enumerate(items):
            ahead(i)
            t0, m = time.time(), on_drive(t)
            ok = False
            if m:
                p, rc, dl = fut.pop(t).result()
                if rc == 0 and os.path.getsize(p) == int(m["bytes"]):
                    tc = time.time()
                    ok, _ = check_file(p, sums[t], int(m["part_bytes"]))
                    logf.write(f"drive {t}: download {dl:.0f} s, check {time.time() - tc:.0f} s, "
                               f"{'sha256 ok' if ok else 'SHA256 MISMATCH'}\n")
                else:
                    logf.write(f"drive {t}: download failed (rclone {rc})\n")
                logf.flush()
                if ok and subprocess.call(["tar", "--no-same-owner", "--ignore-zeros", "-xf", p, "-C", dest],
                                          stdout=logf, stderr=logf):
                    raise RuntimeError(f"DATA_FAILED {t} (unpack)")
                if os.path.exists(p):
                    os.remove(p)
            if ok:
                res[t] = ("drive", int(m["bytes"]), time.time() - t0)
            else:
                logf.write(f"release {t}: {'not in the Drive manifest' if not m else 'fallback'}\n")
                logf.flush()
                release_fallback(t)
                res[t] = ("release", 0, time.time() - t0)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("cmd", choices=("sync", "check"))
    ap.add_argument("--par", type=int, default=6)
    ap.add_argument("--only", default="")
    ap.add_argument("--tries", type=int, default=5, help="tries per file (Drive rate limits)")
    ap.add_argument("--remote", default=REMOTE)
    ap.add_argument("--conf", default="", help="rclone config file (default: rclone's own)")
    ap.add_argument("--url", default=URL)
    ap.add_argument("--api", default=API)
    a = ap.parse_args()
    return cmd_sync(a)


if __name__ == "__main__":
    sys.exit(main())
