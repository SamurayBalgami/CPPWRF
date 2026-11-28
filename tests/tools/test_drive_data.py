#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/colab/drive_data.py offline: SHA256SUMS grouping, the part-by-part check, the sync plan, and fetch() with
a fake rclone (a local directory as the Drive folder): Drive tars checked and unpacked in order, stale or corrupt
ones and those missing from the manifest taken from the release fallback."""
import hashlib
import io
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(REPO, "tools", "colab"))
import drive_data as dd  # noqa: E402

FAKE_RCLONE = r"""#!/bin/sh
# --config FILE first (as drive_data.py passes it), then: cat REMOTE:PATH | copyto REMOTE:PATH LOCAL [flags]
[ "$1" = --config ] && { [ -f "$2" ] || exit 9; shift 2; }
root=$FAKE_DRIVE
p() { echo "$root/${1#*:cppwrf-data/}"; }
case $1 in
  cat) exec cat "$(p "$2")" ;;
  copyto) cp "$(p "$2")" "$3" ;;
  *) exit 7 ;;
esac
"""


def make_tar(members):
    b = io.BytesIO()
    with tarfile.open(fileobj=b, mode="w") as t:
        for name, data in members.items():
            i = tarfile.TarInfo(name)
            i.size = len(data)
            t.addfile(i, io.BytesIO(data))
    return b.getvalue()


def split(name, data, part):
    """release assets of a tar cut into PART-byte pieces: ({asset: bytes}, SHA256SUMS lines)"""
    assets = {f"{name}.part{k:03d}": data[i:i + part] for k, i in enumerate(range(0, len(data), part))}
    return assets, "".join(f"{hashlib.sha256(v).hexdigest()}  {a}\n" for a, v in assets.items())


class Units(unittest.TestCase):
    def test_parse_sums_orders_parts_and_keeps_whole_assets(self):
        s = dd.parse_sums("bb  x.tar.part001\naa  x.tar.part000\ncc  x.tar.links\ndd  SHA256SUMS\n")
        self.assertEqual(s["x.tar"], [("x.tar.part000", "aa"), ("x.tar.part001", "bb")])
        self.assertEqual(s["x.tar.links"], [("x.tar.links", "cc")])

    def test_segments_match_the_release_parts(self):
        data = os.urandom(10_000)
        for part in (1000, 4096, 10_000, 3333):
            _, sums = split("t.tar", data, part)
            parts = dd.parse_sums(sums)["t.tar"]
            s = dd.Segments(part)
            for i in range(0, len(data), 777):  # chunks that do not line up with the parts
                s.update(data[i:i + 777])
            self.assertTrue(s.matches(parts), part)
            self.assertTrue(s.matches(parts), "finish() is idempotent")
            self.assertEqual(s.whole.hexdigest(), hashlib.sha256(data).hexdigest())
            bad = dd.Segments(part)
            bad.update(data[:-1] + bytes([data[-1] ^ 1]))
            self.assertFalse(bad.matches(parts))
            short = dd.Segments(part)
            short.update(data[:-part])
            self.assertFalse(short.matches(parts))

    def test_plan(self):
        sums = dd.parse_sums("aa  a.tar.part000\nbb  a.tar.part001\ncc  b.tar.part000\ndd  c.tar.part000\n"
                             "ee  d.tar.part000\n")
        sizes = {"a.tar.part000": 10, "a.tar.part001": 5, "b.tar.part000": 7, "c.tar.part000": 3,
                 "d.tar.part000": 4}
        listing = {"a.tar": (15, "m1"), "b.tar": (7, "m2"), "c.tar": (9, "m3"), "d.tar": (4, "m4")}
        manifest = {"a.tar": dict(name="a.tar", bytes="15", parts_digest=dd.digest(sums["a.tar"]), drive_md5="m1"),
                    "d.tar": dict(name="d.tar", bytes="4", parts_digest="old", drive_md5="m4")}
        acts = {f: act for f, _, _, _, act in dd.plan(sums, sizes, listing, manifest)}
        # a: checked before; b: same size, never checked; c: other size; d: an older release version
        self.assertEqual(acts, {"a.tar": "ok", "b.tar": "verify", "c.tar": "copy", "d.tar": "verify"})
        pb = {f: p for f, _, _, p, _ in dd.plan(sums, sizes, listing, manifest)}
        self.assertEqual(pb["a.tar"], 10)

    def test_manifest_round_trip(self):
        m = {"a.tar": dict(name="a.tar", bytes=1, part_bytes=1, parts_digest="d", drive_md5="m", sha256="s",
                           checked_utc="t", how="copied")}
        back = dd.read_manifest(dd.write_manifest(m))
        self.assertEqual(back["a.tar"]["how"], "copied")
        self.assertEqual(back["a.tar"]["bytes"], "1")


class Fetch(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="drive_data_test.")
        d = self.tmp.name
        self.drive, self.dest, self.work = (os.path.join(d, x) for x in ("drive", "dest", "work"))
        for x in (self.drive, self.dest, os.path.join(d, "bin")):
            os.makedirs(x)
        rc = os.path.join(d, "bin", "rclone")
        with open(rc, "w") as f:
            f.write(FAKE_RCLONE)
        os.chmod(rc, 0o755)
        self.conf = os.path.join(d, "rclone.conf")
        open(self.conf, "w").close()
        self.env = {"PATH": os.path.join(d, "bin") + os.pathsep + os.environ["PATH"], "FAKE_DRIVE": self.drive}
        self.old = {k: os.environ.get(k) for k in self.env}
        os.environ.update(self.env)

    def tearDown(self):
        for k, v in self.old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        self.tmp.cleanup()

    def put(self, name, data):
        with open(os.path.join(self.drive, name), "wb") as f:
            f.write(data)

    def test_drive_check_order_and_fallback(self):
        part = 4096
        tars = {
            "a.tar": make_tar({"x/f1": b"a1" * 3000, "x/shared": b"from a"}),
            "b.tar": make_tar({"x/f2": b"b2" * 5000, "x/shared": b"from b"}),   # later tar wins
            "c.tar": make_tar({"x/f3": b"c3" * 100}),     # on Drive but corrupt
            "d.tar": make_tar({"x/f4": b"d4" * 100}),     # not in the manifest
            "e.tar": make_tar({"x/f5": b"e5" * 100}),     # manifest from an older release
        }
        links = make_tar({"x/f1.lnk": b"link"})
        sums, manifest = "", {}
        for name, data in tars.items():
            _, s = split(name, data, part)
            sums += s
        sums += f"{hashlib.sha256(links).hexdigest()}  a.tar.links\n"
        groups = dd.parse_sums(sums)
        for name, data in list(tars.items()) + [("a.tar.links", links)]:
            stored = data if name != "c.tar" else data[:-1] + b"\x01"
            self.put(name, stored)
            if name == "d.tar":
                continue
            manifest[name] = dict(name=name, bytes=len(stored), part_bytes=part if name.endswith(".tar") else len(data),
                                  parts_digest=dd.digest(groups[name]) if name != "e.tar" else "older",
                                  drive_md5="-", sha256="-", checked_utc="-", how="copied")
        self.put(dd.MANIFEST, dd.write_manifest(manifest).encode())
        fell = []

        def fallback(t):
            fell.append(t)
            with tarfile.open(fileobj=io.BytesIO(tars[t])) as tf:
                tf.extractall(self.dest)

        with open(os.path.join(self.tmp.name, "log"), "w") as log:
            res = dd.fetch(list(tars), self.dest, self.work, self.conf, sums, fallback, log, par=2)
        self.assertEqual(fell, ["c.tar", "d.tar", "e.tar"])
        self.assertEqual({k: v[0] for k, v in res.items()},
                         {"a.tar": "drive", "b.tar": "drive", "c.tar": "release", "d.tar": "release",
                          "e.tar": "release", "a.tar.links": "drive"})
        def rd(p):
            with open(os.path.join(self.dest, p), "rb") as f:
                return f.read()
        self.assertEqual(rd("x/shared"), b"from b")
        self.assertEqual(rd("x/f1.lnk"), b"link")
        for f, t in (("x/f1", "a.tar"), ("x/f3", "c.tar"), ("x/f5", "e.tar")):
            self.assertTrue(os.path.exists(os.path.join(self.dest, f)), f)
        self.assertEqual(os.listdir(self.work), [], "the downloaded tars are deleted after unpacking")

    def test_no_config_means_release(self):
        data = make_tar({"y": b"1"})
        _, sums = split("a.tar", data, 512)
        self.put("a.tar", data)
        fell = []
        with open(os.path.join(self.tmp.name, "log"), "w") as log:
            dd.fetch(["a.tar"], self.dest, self.work, os.path.join(self.tmp.name, "missing.conf"), sums,
                     fell.append, log)
        self.assertEqual(fell, ["a.tar"])

    def test_unknown_tar_fails(self):
        with open(os.path.join(self.tmp.name, "log"), "w") as log, self.assertRaises(RuntimeError):
            dd.fetch(["zz.tar"], self.dest, self.work, self.conf, "", lambda t: None, log)


class ColabRun(unittest.TestCase):
    def test_data_source_values(self):
        run = os.path.join(REPO, "tools", "colab", "colab_run.sh")
        r = subprocess.run(["bash", run, "--data-source", "bogus"], capture_output=True, text=True, timeout=60,
                           env={k: v for k, v in os.environ.items() if not k.startswith("CPPWRF_COLAB")})
        self.assertEqual(r.returncode, 2)
        self.assertIn("--data-source drive|release", r.stdout)


if __name__ == "__main__":
    unittest.main()
