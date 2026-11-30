# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/maxlit.py: the zero-literal MIN / MAX rule (gfortran returns the constant on a -0.0 tie, whichever side the
source writes it on) checked on each helper's tie semantics, with mutants of every rule-following form, and
tests/phys/negzero (the column tests' -0.0 inputs)."""

import os
import struct
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import maxlit  # noqa: E402

# helper -> (the operand it returns on a tie: 1 or 2)
TIE = {"c_max": 2, "c_min": 2, "fmaxr": 2, "fminr": 2, "fmax_x86": 2, "fmin_x86": 2,
       "std::max": 1, "std::min": 1, "CPPWRF_STD_MAX": 1, "CPPWRF_STD_MIN": 1, "fmax_": 1, "fmin_": 1,
       "fmax_x86_k": 1, "fmin_x86_k": 1}
ZEROS = ["0.0", "0.", "NR(0.0)", "Real(0.)", "real(0.0)", "static_cast<Real>(0.0)", "0.0f", "-0.0", "0.e0", "R(0.0)"]


def py_helper(name):
    """The helper's semantics on a tie / strict order: the operand it returns."""
    first = TIE[name] == 1
    is_max = "max" in name.lower()

    def f(a, b):
        if is_max:
            return (b if b > a else a) if first else (a if a > b else b)
        return (b if b < a else a) if first else (a if a < b else b)
    return f


def gfortran(is_max, x):
    """gfortran -O2's MAX(0.0, x) / MAX(x, 0.0) (either order): the constant on a tie."""
    return (x if x > 0.0 else 0.0) if is_max else (x if x < 0.0 else 0.0)


class Rule(unittest.TestCase):
    def test_helpers_follow_gfortran_when_classified_ok(self):
        """Every call the tool accepts gives gfortran's answer for x = -0.0, +0.0, 1, -1; every call it rejects
        (the mutant: the operands swapped) gives a different sign for x = -0.0 (or for x = +0.0 with a -0.0 literal)."""
        for name in TIE:
            f = py_helper(name)
            is_max = "max" in name.lower()
            for z in ZEROS:
                zv = -0.0 if z.startswith("-") else 0.0
                for x in (-0.0, 0.0, 1.0, -1.0):
                    for args in (("x", z), (z, "x")):
                        v = maxlit.verdict(name, list(args))
                        self.assertIn(v, ("ok", "swap"), (name, args))
                        a = x if args[0] == "x" else zv
                        b = x if args[1] == "x" else zv
                        got = f(a, b)
                        want = (x if (x > zv if is_max else x < zv) else zv)
                        same = struct.pack("<d", got) == struct.pack("<d", want)
                        if v == "ok":
                            self.assertTrue(same, (name, args, x, got, want))
                    # the mutant of the accepted form must be caught on the tie that tells them apart
                    ok_args = [a for a in (("x", z), (z, "x")) if maxlit.verdict(name, list(a)) == "ok"][0]
                    bad = ok_args[::-1]
                    self.assertEqual(maxlit.verdict(name, list(bad)), "swap", (name, bad))
                x = -0.0 if struct.pack("<d", zv) == struct.pack("<d", 0.0) else 0.0  # the tie against the literal
                bad = [a for a in (("x", z), (z, "x")) if maxlit.verdict(name, list(a)) == "swap"][0]
                a = x if bad[0] == "x" else zv
                b = x if bad[1] == "x" else zv
                self.assertNotEqual(struct.pack("<d", f(a, b)), struct.pack("<d", zv), (name, z, "mutant not caught"))

    def test_gfortran_model(self):
        self.assertEqual(struct.pack("<d", gfortran(True, -0.0)), struct.pack("<d", 0.0))
        self.assertEqual(struct.pack("<d", gfortran(False, -0.0)), struct.pack("<d", 0.0))

    def test_not_zero_or_not_literal(self):
        self.assertIsNone(maxlit.verdict("c_max", ["a", "b"]))
        self.assertEqual(maxlit.verdict("c_max", ["1.0", "2.0"]), "const")
        self.assertTrue(maxlit.is_lit("NR(1.0e-20)"))
        self.assertFalse(maxlit.zero("NR(1.0e-20)"))
        self.assertTrue(maxlit.zero("static_cast<Real>(0.0)"))
        self.assertFalse(maxlit.is_lit("0"))  # integers: no signed zero
        self.assertFalse(maxlit.is_lit("P.zero"))


class Sources(unittest.TestCase):
    def run_tool(self, root, *args):
        return subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools", "maxlit.py"), "--root", root, *args],
                              capture_output=True, text=True)

    def test_scan_fix_keep(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get("CPPWRF_TEST_DIR")) as d:
            os.makedirs(os.path.join(d, "phys", "x"))
            p = os.path.join(d, "phys", "x", "x.hpp")
            with open(p, "w") as fh:
                fh.write("a = c_max(NR(0.0), b);\n"
                         "a = c_min(c_max(Real(0.), q), NR(0.0)) + std::max(q, 0.0);\n"
                         "a = c_max(\n    0.0,  // a comment\n    b * c);\n"
                         "a = c_max(0.0, b);  // maxlit: keep (Fortran: IF (b < 0.) b = 0.)\n"
                         "a = c_max(b, NR(0.0)) + std::min(0.0, q) + c_max(1.0, b) + c_max(0, n);\n"
                         "a = b;  // was c_max(0.0, b)\n/* c_max(0.0, b) */\n")
            r = self.run_tool(d, "--bad")
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertEqual(r.stdout.count(": swap:"), 5, r.stdout)
            r = self.run_tool(d, "--fix", "phys/x")
            self.assertEqual(r.returncode, 0, r.stderr)
            s = open(p).read()
            self.assertIn("a = c_max(b, NR(0.0));", s)
            self.assertIn("c_min(c_max(q, Real(0.)), NR(0.0)) + std::max(0.0, q)", s)
            self.assertIn("c_max(\n    b * c,  // a comment\n    0.0);", s)
            self.assertIn("c_max(0.0, b);  // maxlit: keep", s)
            self.assertIn("// was c_max(0.0, b)\n/* c_max(0.0, b) */", s)  # comments are not sites
            r = self.run_tool(d, "--bad")
            self.assertEqual(r.stdout.count(": swap:"), 1, r.stdout)  # the kept one


class NegZero(unittest.TestCase):
    def test_generator_inputs(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get("CPPWRF_TEST_DIR")) as d:
            gen = os.path.join(d, "generate_inputs.py")
            with open(gen, "w") as fh:
                fh.write("import struct, sys\nimport numpy as np\n"
                         "with open(sys.argv[1], 'wb') as f:\n"
                         "    f.write(struct.pack('<iid', 0, 3, 0.0))\n"
                         "    np.array([0.0, 1.5, -2.0, 0.0]).tofile(f)\n"
                         "    f.write(np.array([0, 4], dtype='<i4').tobytes())\n"
                         "    f.write(np.array([[0.0, 2.0]], dtype='<f4').tobytes())\n")
            out = []
            for neg in ("0", "1"):
                o = os.path.join(d, f"o{neg}.bin")
                env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "tests", "phys", "negzero"), CPPWRF_NEGZERO=neg)
                subprocess.run([sys.executable, gen, o], check=True, env=env)
                out.append(open(o, "rb").read())
            plain, neg = out
            self.assertEqual(plain, struct.pack("<iid", 0, 3, 0.0) + struct.pack("<4d", 0.0, 1.5, -2.0, 0.0)
                             + struct.pack("<2i", 0, 4) + struct.pack("<2f", 0.0, 2.0))
            self.assertEqual(neg, struct.pack("<iid", 0, 3, -0.0) + struct.pack("<4d", -0.0, 1.5, -2.0, -0.0)
                             + struct.pack("<2i", 0, 4) + struct.pack("<2f", -0.0, 2.0))


if __name__ == "__main__":
    unittest.main()
