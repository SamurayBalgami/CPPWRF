#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Translate the FFTPACK5 subset WRF's spectral nudging calls (external/fftpack/fftpack5: rfftmi / rfftmf / rfftmb and
what they call) into C++, statement by statement, for src/phys/fdda/fftpack5_gen.hpp.

    tools/fftpack5_to_cpp.py WRF/external/fftpack/fftpack5 > src/phys/fdda/fftpack5_gen.hpp

The translation keeps every expression as written: the parentheses, the left-to-right order of the operators, the types
of the operands (real(kind=4) float, real(kind=8) double, integer(kind=4) int) and Fortran's mixed-mode promotion
(C++'s rules give the same). Literals without a kind (2.0E+00) are of the template type L: float in WRF's default build,
double in its -r8 build (gfortran -fdefault-real-8 makes them real(8) but leaves the explicit real(kind=4) arrays and
variables alone); D literals are double. Intrinsics go to glibc's ports by the argument type (cos/sin/log: cosf/sinf/
logf for float, cos/sin for double); atan(1.0) and sqrt(2.0) of a literal are folded as gfortran folds them (correctly
rounded in the literal's kind). DO loops keep Fortran's trip count. Arrays are 1-based column-major views
(dimension (d1,...,dn), the last extent free). Only the constructs these files use are handled; anything else stops
the translation with the line."""
import os
import re
import sys

FILES = ["xercon", "mrfti1", "rfftmi", "mradf2", "mradf3", "mradf4", "mradf5", "mradfg", "mrftf1", "rfftmf",
         "mradb2", "mradb3", "mradb4", "mradb5", "mradbg", "mrftb1", "rfftmb"]


def logical_lines(text):
    """Free-form statements: comments dropped, & continuations joined, lower case."""
    out, cur = [], ""
    for raw in text.splitlines():
        line = raw.split("!", 1)[0].rstrip()
        if not line.strip():
            continue
        s = line.strip()
        if s.startswith("&"):
            s = s[1:].lstrip()
        if s.endswith("&"):
            cur += s[:-1] + " "
            continue
        cur += s
        out.append(cur.strip().lower())
        cur = ""
    return out


DECL = re.compile(r"^(integer|real|logical)\s*(\(\s*kind\s*=\s*(\d)\s*\))?\s+(.*)$")


class Unit:
    def __init__(self, name, kind, args, lines):
        self.name, self.kind, self.args, self.lines = name, kind, args, lines
        self.types, self.dims = {}, {}
        body = []
        for ln in lines:
            m = DECL.match(ln)
            if m:
                t, k = m.group(1), m.group(3)
                if t == "real" and k not in ("4", "8"):
                    sys.exit(f"real without an explicit kind in {name}: {ln}")
                ctype = {"integer": "int", "logical": "bool"}.get(t) or ("double" if k == "8" else "float")
                for item in split_top(m.group(4)):
                    mm = re.match(r"^([a-z_][a-z0-9_]*)\s*(\((.*)\))?$", item.strip())
                    nm = mm.group(1)
                    self.types[nm] = ctype
                    if mm.group(2):
                        self.dims[nm] = [d.strip() for d in split_top(mm.group(3))]
                continue
            if ln in ("implicit none",):
                continue
            body.append(ln)
        self.body = body


def split_top(s):
    parts, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        parts.append(cur)
    return parts


def parse_units(directory):
    units = {}
    for f in FILES:
        lines = logical_lines(open(os.path.join(directory, f + ".F")).read())
        head = lines[0]
        m = re.match(r"^(subroutine|function)\s+([a-z0-9_]+)\s*\((.*)\)$", head)
        if not m:
            sys.exit(f"unexpected header in {f}: {head}")
        kind, name, args = m.group(1), m.group(2), [a.strip() for a in m.group(3).split(",")]
        assert lines[-1] == "end", (f, lines[-1])
        units[name] = Unit(name, kind, args, lines[1:-1])
    return units


LIT = re.compile(r"(?<![a-z0-9_.])(\d+\.\d*|\.\d+)(?:([ed])([+-]?\d+))?(?![a-z0-9_])")


class Translator:
    def __init__(self, units):
        self.units = units
        self.label = 0

    # -- expressions -----------------------------------------------------------------------------------------------
    def expr(self, s, u):
        s = s.strip()
        # Fortran relational / logical operators
        for a, b in ((".and.", " && "), (".or.", " || "), (".not.", " ! "), (".true.", " true "),
                     (".false.", " false ")):
            s = s.replace(a, b)
        s = s.replace("/=", "!=")
        if "**" in s:
            sys.exit(f"** not handled: {s}")
        # folded intrinsics of literals (gfortran folds them, correctly rounded in the literal's kind)
        s = re.sub(r"atan\s*\(\s*1\.0e\+00\s*\)", " fold_atan1<L>() ", s)
        s = re.sub(r"atan\s*\(\s*1\.0d\+00\s*\)", " fold_atan1<double>() ", s)
        s = re.sub(r"sqrt\s*\(\s*2\.0e\+00\s*\)", " fold_sqrt2<L>() ", s)
        if re.search(r"\b(atan|sqrt)\s*\(", s):
            sys.exit(f"intrinsic of a non-literal not handled: {s}")

        def lit(m):
            mant, e, ex = m.group(1), m.group(2), m.group(3)
            v = mant + ("e" + ex if e else "")
            return f"double({v})" if e == "d" else f"L({v})"
        s = LIT.sub(lit, s)
        # real(x, kind = k) / int(x) / mod(a, b) / float
        s = re.sub(r"\breal\s*\(([^,()]*(?:\([^()]*\))?[^,()]*),\s*kind\s*=\s*4\s*\)", r"float(\1)", s)
        s = re.sub(r"\breal\s*\(([^,()]*(?:\([^()]*\))?[^,()]*),\s*kind\s*=\s*8\s*\)", r"double(\1)", s)
        if re.search(r"\breal\s*\(", s):
            sys.exit(f"real() not handled: {s}")
        s = re.sub(r"\bmod\s*\(", "fmod_i(", s)
        s = re.sub(r"\bint\s*\(", "ftrunc_i(", s)
        s = re.sub(r"\bcos\s*\(", "fcos(", s)
        s = re.sub(r"\bsin\s*\(", "fsin(", s)
        s = re.sub(r"\blog\s*\(", "flog(", s)
        for name, other in self.units.items():
            if other.kind == "function":
                s = re.sub(rf"\b{name}\s*\(", f"{name}<L>(", s)
        return s

    def actual(self, a, u, callee_arg, callee):
        """An actual argument: an array (whole or element) passes its address when the dummy is an array."""
        a = a.strip()
        dummy_is_array = callee_arg in callee.dims
        if not dummy_is_array:
            return self.expr(a, u)
        m = re.match(r"^([a-z_][a-z0-9_]*)\s*(\((.*)\))?$", a)
        if not m or m.group(1) not in u.dims:
            sys.exit(f"array argument not understood: {a} in {u.name}")
        if m.group(2):
            return f"&{m.group(1)}({self.expr(m.group(3), u)})"
        return f"{m.group(1)}_p"

    # -- statements ------------------------------------------------------------------------------------------------
    def body(self, u):
        out, depth = [], 1
        ind = lambda: "  " * depth  # noqa: E731
        for ln in u.body:
            if ln == "return":
                out.append(ind() + ("return r_;" if u.kind == "function" else "return;"))
            elif ln in ("end do", "enddo", "end if", "endif"):
                depth -= 1
                out.append(ind() + "}")
            elif ln == "else":
                out.append("  " * (depth - 1) + "} else {")
            elif m := re.match(r"^else\s*if\s*\((.*)\)\s*then$", ln):
                out.append("  " * (depth - 1) + f"}} else if ({self.expr(m.group(1), u)}) {{")
            elif m := re.match(r"^if\s*\((.*)\)\s*then$", ln):
                out.append(ind() + f"if ({self.expr(m.group(1), u)}) {{")
                depth += 1
            elif m := re.match(r"^do\s+while\s*\((.*)\)$", ln):
                out.append(ind() + f"while ({self.expr(m.group(1), u)}) {{")
                depth += 1
            elif ln == "do":
                out.append(ind() + "for (;;) {")
                depth += 1
            elif ln == "exit":
                out.append(ind() + "break;")
            elif m := re.match(r"^do\s+([a-z0-9_]+)\s*=\s*(.*)$", ln):
                v = m.group(1)
                parts = split_top(m.group(2))
                a, b = self.expr(parts[0], u), self.expr(parts[1], u)
                st = self.expr(parts[2], u) if len(parts) > 2 else "1"
                self.label += 1
                t = f"t{self.label}_"
                # Fortran's trip count, fixed at the start: max(0, (b - a + s) / s)
                out.append(ind() + f"for (int {t} = fortran_trips({a}, {b}, {st}), {v}_s = ({st}); {t} > 0; --{t}, "
                           f"{v} += {v}_s) {{")
                out.insert(len(out) - 1, ind() + f"{v} = {a};")
                depth += 1
            elif m := re.match(r"^if\s*\((.*)\)\s*(return|exit)$", ln):
                out.append(ind() + f"if ({self.expr(m.group(1), u)}) {'return;' if m.group(2) == 'return' else 'break;'}")
            elif m := re.match(r"^call\s+([a-z0-9_]+)\s*\((.*)\)$", ln):
                name, args = m.group(1), split_top(m.group(2))
                if name == "xerfft":
                    out.append(ind() + f"xerfft({args[1].strip()});  // {args[0].strip()}")
                    continue
                callee = self.units[name]
                acts = [self.actual(a, u, d, callee) for a, d in zip(args, callee.args)]
                out.append(ind() + f"{name}<L>({', '.join(acts)});")
            elif m := re.match(r"^([a-z_][a-z0-9_]*)\s*(\((.*?)\))?\s*=\s*(.*)$", ln):
                lhs, idx, rhs = m.group(1), m.group(3), m.group(4)
                rhs_c = self.expr(rhs, u)
                if lhs == u.name and u.kind == "function":
                    out.append(ind() + f"r_ = {rhs_c};")
                    continue
                t = u.types.get(lhs)
                if t is None:
                    sys.exit(f"undeclared {lhs} in {u.name}")
                target = f"{lhs}({self.expr(idx, u)})" if idx is not None else lhs
                out.append(ind() + f"{target} = static_cast<{t}>({rhs_c});")
            else:
                sys.exit(f"statement not handled in {u.name}: {ln}")
        return out

    def unit(self, u):
        params, views = [], []
        for a in u.args:
            t = u.types[a]
            if a in u.dims:
                params.append(f"{t}* {a}_p")
            else:
                params.append(f"{t} {a}")
        for a, dims in u.dims.items():
            n = len(dims)
            idx = ", ".join(f"int i{k}" for k in range(n))
            # column-major, 1-based: offset = (i0-1) + d0*((i1-1) + d1*(...)); the last extent is free ('*')
            off = f"(i{n - 1} - 1)"
            for k in range(n - 2, -1, -1):
                off = f"(i{k} - 1) + ({self.expr(dims[k], u)}) * ({off})"
            ptr = f"{a}_p" if a in u.args else f"{a}_s"
            if a not in u.args:
                size = " * ".join(f"({d})" for d in dims)
                views.append(f"  {u.types[a]} {a}_s[{size}];")
            views.append(f"  auto {a} = [&]({idx}) -> {u.types[a]}& {{ return {ptr}[{off}]; }};")
        funcs = {n for n, o in self.units.items() if o.kind == "function"}
        locs = [f"  {t} {v}{' = 0' if t == 'int' else ''};" for v, t in u.types.items()
                if v not in u.args and v not in u.dims and v != u.name and v not in funcs]
        ret = "bool" if u.kind == "function" else "void"
        head = [f"// {u.name}.F", "template <class L>", f"FFTPACK5_HD {ret} {u.name}({', '.join(params)}) {{"]
        pre = locs + views + (["  bool r_ = false;"] if u.kind == "function" else [])
        tail = (["  return r_;"] if u.kind == "function" else []) + ["}", ""]
        return head + pre + self.body(u) + tail


def main():
    d = sys.argv[1]
    units = parse_units(d)
    tr = Translator(units)
    print("// SPDX-License-Identifier: LicenseRef-FFTPACK5")
    print("// GENERATED by tools/fftpack5_to_cpp.py from WRF v4.8.0 external/fftpack/fftpack5 (FFTPACK 5.1, UCAR; see")
    print("// licenses/). Do not edit: change the generator. Included by src/phys/fdda/fftpack5.hpp, which defines")
    print("// FFTPACK5_HD, fcos / fsin / flog, atan1 / sqrt2, fmod_i, ftrunc_i, fortran_trips and xerfft.")
    print("#pragma once")
    print("namespace cppwrf::phys::fftpack5 {")
    print("")
    # declarations first (mutual calls)
    for name in FILES:
        u = units[name]
        params = ", ".join((f"{u.types[a]}* {a}_p" if a in u.dims else f"{u.types[a]} {a}") for a in u.args)
        print(f"template <class L> FFTPACK5_HD {'bool' if u.kind == 'function' else 'void'} {u.name}({params});")
    print("")
    for name in FILES:
        print("\n".join(tr.unit(units[name])))
    print("}  // namespace cppwrf::phys::fftpack5")


if __name__ == "__main__":
    main()
