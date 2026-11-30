#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Lists the MIN / MAX calls of the C++ ports whose operands include a literal constant.

gfortran -O2 (WRF's build) lowers MAX(a, b) / MIN(a, b) of two variables to "b unless a wins strictly": a tie
(-0.0 against 0.0) or a NaN gives the second operand, which is CPPWRF's c_max / c_min (src/core/backend.hpp). With a
compile-time constant (a literal or a PARAMETER) it moves the constant to the second operand, so a tie or a NaN gives
the constant whichever side the source writes it on; MAX / MIN of more operands fold from the left pair by pair. A
tie with a constant differs only for a floating zero (-0.0 against 0.0), so the C++ form of a zero literal operand is
the second one: c_max(x, 0.0), not c_max(0.0, x). std::max / std::min return the FIRST operand on a tie (the zero
must come first there), fmax / fmin choose by the C library. NaN operands are not covered: gfortran's choice for a
NaN against a constant varies between sites (scalar or vectorised code) and kinds.

  maxlit.py [--root DIR] [--bad] [--summary] [--wrf WRF_DIR]
      default: every site with a floating zero literal; --bad: the ones that do not follow the rule (exit 1 if any);
      --wrf: match each site to the MAX / MIN calls with a zero literal of WRF's Fortran (phys, dyn_em, share): the
      call whose other operands hold the site's identifiers, its file and line, and where the zero stands
"""
import argparse
import os
import re
import sys

# the helpers and the operand each returns on a tie (1: the first, 2: the second); fmax_x86_k(k, x) passes k second
SECOND = {'c_max', 'c_min', 'fmaxr', 'fminr', 'fmax_x86', 'fmin_x86', 'sel_gt', 'sel_lt', 'c_max_r4first',
          'c_min_r4first'}  # c_m*_r4first: the second in FP64 (tools/varmax.py)
FIRST = {'std::max', 'std::min', 'max', 'min', 'CPPWRF_STD_MAX', 'CPPWRF_STD_MIN', 'std_max', 'std_min', 'fmax_',
         'fmin_', 'fmax_x86_k', 'fmin_x86_k'}
LIBM = {'std::fmax', 'std::fmin', 'fmax', 'fmin', 'fmaxf', 'fminf', '::fmax', '::fmin'}
CALL = re.compile(r'(?<![\w.:>])(' + '|'.join(sorted((re.escape(n) for n in SECOND | FIRST | LIBM), key=len, reverse=True))
                  + r')\s*(<[^<>()]*>)?\s*\(')
# a literal constant, possibly negated and wrapped in a cast / the ports' literal macros
LIT = re.compile(r'^\(*\s*-?\s*(?:(?:NR|R|Real|real|T|F|double|float|static_cast<[^<>]+>)\s*\(\s*)*-?\s*'
                 r'(?:\d+\.\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)[fFlL]?\s*\)*\s*$')


def split_args(s, i):
    """s[i] is just after '('; returns (args, index after the closing paren). C++ comments are skipped."""
    depth, cur, args = 0, '', []
    while i < len(s):
        if s.startswith('//', i):
            j = s.find('\n', i)
            i = len(s) if j < 0 else j
            continue
        if s.startswith('/*', i):
            j = s.find('*/', i)
            i = len(s) if j < 0 else j + 2
            continue
        c = s[i]
        if c in '([{':
            depth += 1
        elif c in ')]}':
            if depth == 0:
                args.append(cur.strip())
                return args, i + 1
            depth -= 1
        elif c == ',' and depth == 0:
            args.append(cur.strip()); cur = ''; i += 1
            continue
        cur += c
        i += 1
    return None, i


def is_lit(a):
    return bool(LIT.match(a.replace('\n', ' ')))


def zero(a):
    m = re.search(r'(\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?)', a)
    try:
        return m is not None and float(m.group(1)) == 0.0
    except ValueError:
        return False


def in_comment(s, pos):
    """Whether pos lies in a // or /* */ comment (string literals are not tracked)."""
    ls = s.rfind('\n', 0, pos) + 1
    if '//' in s[ls:pos]:
        return True
    return s.rfind('/*', 0, pos) > s.rfind('*/', 0, pos)


def sites(root, with_pos=False):
    for dp, _, fs in os.walk(root):
        for f in sorted(fs):
            if not f.endswith(('.hpp', '.cpp', '.cu', '.cuh', '.h')):
                continue
            p = os.path.join(dp, f)
            s = open(p, encoding='utf-8', errors='replace').read()
            for m in CALL.finditer(s):
                if in_comment(s, m.start()):
                    continue
                args, end = split_args(s, m.end())
                if not args or len(args) != 2:
                    continue
                line = s.count('\n', 0, m.start()) + 1
                if with_pos:
                    yield p, line, m.group(1), args, m.start(), m.end(), end
                else:
                    yield p, line, m.group(1), args


def verdict(fn, args):
    l0, l1 = is_lit(args[0]), is_lit(args[1])
    if not (l0 or l1):
        return None
    if l0 and l1:
        return 'const'
    if fn in SECOND:
        return 'ok' if l1 else 'swap'
    if fn in FIRST:
        return 'ok' if l0 else 'swap'
    return 'libm'  # fmax / fmin: the C library's choice on a tie


FCALL = re.compile(r'\b(a?max1?|a?min1?|dmax1|dmin1)\s*\(', re.I)
FZERO = re.compile(r'^[-+]?(?:0+\.0*|\.0+|0+)(?:[edq][-+]?\d+)?(?:_\w+)?$', re.I)
NOISE = {'p', 'a', 'c', 'r', 'nr', 'real', 'double', 'float', 'static_cast', 'const', 't', 'f', 'std', 'cppwrf',
         'v', 'w', 'k', 'i', 'j', 'self', 'this', 'p_', 'cfg', 'st', 'g', 'gp', 's', 'x_', 'm'}


def fortran_calls(wrf):
    """Every MAX / MIN call of WRF's Fortran (free and fixed form, continuations joined) with a zero literal operand."""
    out = []
    for sub in ('phys', 'dyn_em', 'share'):
      for d, _, fs in os.walk(os.path.join(wrf, sub)):
        for f in sorted(fs):
            if not f.endswith(('.F', '.F90')):
                continue
            text = open(os.path.join(d, f), encoding='latin-1').read()
            f = os.path.relpath(os.path.join(d, f), os.path.join(wrf, 'phys')) if 'noahmp' in d else f
            lines = text.split('\n')
            stmt, start = '', 0
            for n, raw in enumerate(lines, 1):
                l = re.sub(r'!.*', '', raw)
                if re.match(r'^[cC*]', raw) and not f.endswith(('.F90', '.f90')):
                    continue
                st = l.strip()
                if st.startswith('&') or (len(l) > 5 and l[5] not in ' 0' and not l[:5].strip() and f.endswith('.F')):
                    stmt += ' ' + (st[1:] if st.startswith('&') else l[6:])
                else:
                    if stmt:
                        out.extend(_calls(stmt, f, start))
                    stmt, start = l, n
                if stmt.rstrip().endswith('&'):
                    stmt = stmt.rstrip()[:-1]
            if stmt:
                out.extend(_calls(stmt, f, start))
    return out


def _calls(stmt, f, line):
    res = []
    for m in FCALL.finditer(stmt):
        args, _ = split_args(stmt, m.end())
        if not args:
            continue
        zpos = [i for i, x in enumerate(args) if FZERO.match(x.replace(' ', ''))]
        if zpos:
            ids = set(w.lower() for w in re.findall(r'[A-Za-z_]\w*', ' '.join(a for i, a in enumerate(args) if i not in zpos)))
            ids = {w for w in ids if len(w) > 1}  # loop indices
            res.append((m.group(1).lower(), len(args), zpos, ids, f, line, stmt.strip()[:160]))
    return res


# the Fortran sources of each C++ directory (file name prefixes; a site matches calls of these files first)
SOURCES = {
    'cases': ['module_diag_pld', 'module_diag_zld', 'module_physics_init', 'module_initialize_ideal', 'module_first_rk_step', 'module_em', 'start_em',
              'solve_em', 'module_big_step'],
    'init_real': ['module_initialize_real', 'module_soil_pre', 'module_optional_input', 'module_diag'],
    'phys/bl_boulac': ['module_bl_boulac'], 'phys/bl_qnse': ['module_bl_qnsepbl', 'module_bl_mfshconvpbl'],
    'phys/cu_g3': ['module_cu_g3'], 'phys/cu_gfl': ['module_cu_gfl'], 'phys/cu_mskf': ['module_cu_mskf'],
    'phys/cu_tiedtke': ['module_cu_tiedtke'],
    'phys/driver': ['module_surface_driver', 'module_fddaobs', 'module_radiation_driver', 'module_pbl_driver',
                    'module_microphysics_driver', 'module_cumulus_driver', 'module_fdda', 'module_diag'],
    'phys/lsm_noah': ['module_sf_noahlsm', 'module_sf_noahdrv'], 'phys/lsm_noahmp': ['noahmp/'],
    'phys/lsm_ruc': ['module_sf_ruclsm', 'module_sf_sfcdiags_ruclsm'], 'phys/mp_kessler': ['module_mp_kessler'],
    'phys/mp_morrison': ['module_mp_morr_two_moment'], 'phys/mp_nssl': ['module_mp_nssl_2mom'],
    'phys/mp_p3': ['module_mp_p3'], 'phys/mp_thompson': ['module_mp_thompson', 'module_mp_radar'],
    'phys/mp_wdm5': ['module_mp_wdm5'], 'phys/mp_wdm6': ['module_mp_wdm6'], 'phys/mp_wsm3': ['module_mp_wsm3'],
    'phys/mp_wsm5': ['module_mp_wsm5'], 'phys/mp_wsm6': ['module_mp_wsm6', 'mp_wsm6'], 'phys/sf_lake': ['module_sf_lake'],
}


def cxx_ids(arg):
    ids = set(w.lower() for w in re.findall(r'[A-Za-z_]\w*', arg)) - NOISE
    return {i for i in ids if not re.match(r'^[a-z]$', i)}


def match(fn, arg, calls, d=None):
    kind = 'max' if 'max' in fn.lower() else 'min'
    ids = cxx_ids(arg)
    if not ids:
        return None
    best = None
    pref = SOURCES.get(d)
    pool = [c for c in calls if pref and any(c[4].startswith(x) for x in pref)] or calls
    for c in pool:
        if kind not in c[0]:
            continue
        common = len(ids & c[3])
        if common == 0:
            continue
        score = common / len(ids | c[3])
        if best is None or score > best[0]:
            best = (score, c)
    return best


def fix(root, dirs):
    total = 0
    while True:  # one pass swaps the innermost of nested bad calls; repeat until none is left
        edits = {}
        for p, line, fn, args, st, ae, end in sites(root, True):
            rel = os.path.relpath(p, root)
            if dirs and not any(rel.startswith(d.rstrip('/') + '/') for d in dirs):
                continue
            if verdict(fn, args) != 'swap' or not zero(args[0] if is_lit(args[0]) else args[1]):
                continue
            edits.setdefault(p, []).append((ae, end, args))
        n = 0
        for p, es in edits.items():
            s = open(p).read()
            done = []
            for ae, end, args in sorted(es, reverse=True):
                if any(ae <= a0 < end for a0, _ in done):
                    continue
                ls = s.rfind('\n', 0, ae) + 1
                le = s.find('\n', end)
                if 'maxlit: keep' in s[ls:le if le >= 0 else len(s)]:
                    continue
                # the operands' own text (comments and line breaks inside them kept)
                body = s[ae:end - 1]
                i0 = body.index(args[0]); i1 = body.rindex(args[1])
                s = s[:ae] + body[:i0] + args[1] + body[i0 + len(args[0]):i1] + args[0] + body[i1 + len(args[1]):] + s[end - 1:]
                done.append((ae, end))
                n += 1
            open(p, 'w').write(s)
        total += n
        if n == 0:
            break
    print(f'swapped {total} calls')
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
    ap.add_argument('--bad', action='store_true')
    ap.add_argument('--summary', action='store_true')
    ap.add_argument('--wrf', help='WRF source tree (match the sites to its Fortran)')
    ap.add_argument('--fix', metavar='DIR', nargs='*',
                    help='swap the operands of the bad sites under these directories (relative to --root); a line '
                         'with the comment "maxlit: keep" is left as it is')
    a = ap.parse_args()
    root = os.path.normpath(a.root)
    if a.fix is not None:
        sys.exit(fix(root, a.fix))
    calls = fortran_calls(a.wrf) if a.wrf else None
    count, bad = {}, 0
    for p, line, fn, args in sites(root):
        v = verdict(fn, args)
        if v is None or v == 'const':
            continue
        lit = args[0] if is_lit(args[0]) else args[1]
        if not zero(lit):
            continue
        rel = os.path.relpath(p, root)
        key = (os.path.dirname(rel), v)
        count[key] = count.get(key, 0) + 1
        if v in ('swap', 'libm'):
            bad += 1
        if a.summary or (a.bad and v == 'ok'):
            continue
        a0, a1 = (' '.join(x.split())[:60] for x in args)
        msg = f'{rel}:{line}: {v}: {fn}({a0}, {a1})'
        if calls is not None:
            other = args[1] if is_lit(args[0]) else args[0]
            b = match(fn, other, calls, os.path.dirname(rel))
            if b:
                sc, c = b
                msg += f'  <= {c[4]}:{c[5]} score {sc:.2f} {c[0]}/{c[1]} zero at {c[2]}: {c[6]}'
            else:
                msg += '  <= no Fortran MAX/MIN with a zero literal holds these identifiers'
        print(msg)
    if a.summary:
        for (d, v), n in sorted(count.items()):
            print(f'{n:5d} {v:5s} {d}')
    if a.bad and bad:
        sys.exit(1)


if __name__ == '__main__':
    main()
