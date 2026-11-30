# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/varmax.py: the tie side of WRF's MAX / MIN of two variables, read from gfortran's final RTL (operand 2 of
smax / smin, maxsd's source operand), checked against what the compiled code returns (tests/tools/varmax_probe: every
operand a NaN of its own payload, which maxsd / minsd treat as a tie), and the C++ comparison with its mutants."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import varmax  # noqa: E402

PROBE = os.path.join(ROOT, "tests", "tools", "varmax_probe")
WRF_FLAGS = ["-O2", "-ftree-vectorize", "-funroll-loops"]  # configure.wrf FCOPTIM (gfortran)


def work_dir():
    base = os.environ.get("CPPWRF_TEST_DIR") or tempfile.gettempdir()
    d = tempfile.mkdtemp(prefix="varmax_", dir=base)
    return d


class Probe(unittest.TestCase):
    """The oracle's tie side against the probe program's, real*4 and real*8 (-fdefault-real-8), WRF's flags."""

    def run_kind(self, kind):
        if not shutil.which("gfortran"):
            self.skipTest("no gfortran")
        d = work_dir()
        try:
            prom = ["-fdefault-real-8"] if kind == 8 else []
            lib = os.path.join(PROBE, "probe_lib.F90")
            subprocess.run(["gfortran", "-c"] + WRF_FLAGS + prom + [lib, "-o", "probe_lib.o", "-J", d,
                            "-fdump-tree-optimized-lineno", "-fdump-rtl-final", "-dumpdir", d + "/"],
                           cwd=d, check=True)
            subprocess.run(["gfortran", "-cpp", f"-DRK={kind}", "-O0"] + prom + ["-I", d,
                            os.path.join(PROBE, "probe_main.F90"), "probe_lib.o", "-o", "probe"], cwd=d, check=True)
            got = dict(l.split() for l in subprocess.run(["./probe"], cwd=d, check=True, capture_output=True,
                                                         text=True).stdout.split("\n") if l.strip())
            fs = os.listdir(d)
            opt = [f for f in fs if f.endswith("optimized")][0]
            fin = [f for f in fs if f.endswith("final")][0]
            recs = varmax.oracle_file(lib, os.path.join(d, opt), os.path.join(d, fin))
            seen = set()
            for r in recs:
                w = varmax.winner(r)
                self.assertIsNotNone(w, r)
                self.assertEqual(w + 1, int(got[r["func"]]), (kind, r))
                seen.add(r["func"])
            self.assertEqual(seen, set(got), "a probe call without an oracle record")
            # the GIMPLE operand order is not the tie side: expr_late's MAX_EXPR is <cxch, ustar / simm>, its maxsd
            # returns cxch (the register allocator puts the quotient in the destination)
            g = {r["func"]: varmax.winner(r) for r in varmax.oracle_file(lib, os.path.join(d, opt))}
            self.assertNotEqual(g["expr_late"], int(got["expr_late"]) - 1)
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def test_real4(self):
        self.run_kind(4)

    def test_real8(self):
        self.run_kind(8)


def oracle(winner, args=("qa", "qb"), kind="max", file="phys/module_mp_x.F", line=10, ids=None):
    ids = ids or [[x] for x in args]
    return {"file": file, "line": line, "kind": kind, "func": "f", "stmt": f"r = {kind}({', '.join(args)})",
            "args": list(args), "ids": ids, "nodes": [[winner]], "winner": winner, "mixed": False}


class Compare(unittest.TestCase):
    """The C++ side: the helper's tie side and the operand order against the oracle, and --fix."""

    def setUp(self):
        self.root = work_dir()
        os.makedirs(os.path.join(self.root, "phys", "mp_x"))
        varmax.SOURCES["phys/mp_x"] = ["module_mp_x"]

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def verdicts(self, code, recs):
        p = os.path.join(self.root, "phys", "mp_x", "x.hpp")
        open(p, "w").write(code)
        return [x["verdict"] for x in varmax.compare(self.root, recs)]

    def test_helpers(self):
        # WRF returns qb on a tie (operand 2 of its maxsd is qb)
        recs = [oracle(1)]
        for code, want in [("r = c_max(qa, qb);", "ok"), ("r = c_max(qb, qa);", "swap"),
                           ("r = CPPWRF_STD_MAX(qb, qa);", "ok"), ("r = CPPWRF_STD_MAX(qa, qb);", "swap"),
                           ("r = std::max(qb, qa);", "ok"), ("r = std::max(qa, qb);", "swap"),
                           ("r = fmax_x86(qa, qb);", "ok"), ("r = fmax_x86(qb, qa);", "swap"),
                           ("r = c_min(qa, qb);", "nomatch"),  # a MIN does not port a MAX
                           ("r = c_max(qb, qa);  // varmax: keep (test)", "keep")]:
            self.assertEqual(self.verdicts(code, recs), [want], code)
        # WRF returns qa: every verdict turns over (the mutant of each accepted form is caught)
        recs = [oracle(0)]
        for code, want in [("r = c_max(qa, qb);", "swap"), ("r = c_max(qb, qa);", "ok"),
                           ("r = CPPWRF_STD_MAX(qa, qb);", "ok"), ("r = std::max(qb, qa);", "swap")]:
            self.assertEqual(self.verdicts(code, recs), [want], code)

    def test_mixed_unknown_ambiguous(self):
        r = oracle(1); r["mixed"] = True; r["winner"] = None
        self.assertEqual(self.verdicts("r = c_max(qa, qb);", [r]), ["mixed"])
        r = oracle(None); r["no_node"] = True; r["nodes"] = []
        self.assertEqual(self.verdicts("r = c_max(qa, qb);", [r]), ["unknown"])
        self.assertEqual(self.verdicts("r = c_max(qa, qb);", [oracle(1), oracle(0, line=20)]), ["ambiguous"])

    def test_fix(self):
        p = os.path.join(self.root, "phys", "mp_x", "x.hpp")
        open(p, "w").write("r = c_max(qb, c_min(qc, qd)) + std::max(qa, qb);\n")
        recs = [oracle(0, args=("qb", "min(qc, qd)"), ids=[["qb"], ["qc", "qd"]], line=1),
                oracle(1, args=("qa", "qb"), line=2)]
        n = 1
        while n:
            n = varmax.fix(self.root, recs, None)
        self.assertEqual(open(p).read(), "r = c_max(c_min(qc, qd), qb) + std::max(qb, qa);\n")
        self.assertEqual(set(x["verdict"] for x in varmax.compare(self.root, recs)), {"ok", "nomatch"})


class Data(unittest.TestCase):
    """The committed oracles (tools/data/varmax_*.json.gz) and ctest varmax's scan of src/."""

    def test_scan_clean(self):
        files = varmax.default_oracles()
        self.assertTrue(files)
        p = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "varmax.py"), "check", "--bad"],
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout[-2000:])

    def test_mutant_of_a_fixed_site(self):
        """Swapping a site the oracles decide makes ctest varmax fail."""
        recs = varmax.load_oracle(varmax.default_oracles()[0])
        src = os.path.join(ROOT, "src")
        res = [x for x in varmax.compare(src, recs, ["phys/lsm_noah"]) if x["verdict"] == "ok"]
        self.assertTrue(res)
        x = res[0]
        d = work_dir()
        try:
            shutil.copytree(os.path.join(src, "phys", "lsm_noah"), os.path.join(d, "phys", "lsm_noah"))
            p = os.path.join(d, "phys", "lsm_noah", os.path.basename(x["file"]))
            s = open(p).read()
            body = s[x["ae"]:x["end"] - 1]
            a0, a1 = x["args"]
            i0 = body.index(a0); i1 = body.rindex(a1)
            mut = body[:i0] + a1 + body[i0 + len(a0):i1] + a0 + body[i1 + len(a1):]
            open(p, "w").write(s[:x["ae"]] + mut + s[x["end"] - 1:])
            v = {(y["file"], y["line"]): y["verdict"] for y in varmax.compare(d, recs, ["phys/lsm_noah"])}
            self.assertEqual(v[(x["file"], x["line"])], "swap")
        finally:
            shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
