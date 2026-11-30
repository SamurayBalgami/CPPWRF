#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Which operand of WRF's MAX / MIN of two variables wins a tie, site by site, and whether the C++ port agrees.

gfortran 14.2 -O2 (WRF's build) lowers MAX(a, b, ...) / MIN to the middle end's MAX_EXPR / MIN_EXPR, and x86 expands
MAX_EXPR <x, y> as maxsd / maxss with x as the destination: x > y ? x : y, so y wins a tie (-0.0 against +0.0) and a
NaN. The operand order of the MAX_EXPR is not the source's: the front end writes MAX_EXPR <arg, accumulated>, then the
middle end puts commutative operands in SSA-version order (fold_stmt, tree_swap_operands_p), reassociates chains of
three or more operands, and the vectoriser can give a loop's vector body and its scalar epilogue different orders.
Measured (tools/varmax.py probe): MAX(a, b) of two dummy arguments gives b on a tie, MAX(USTARK / SIMM, CXCH) in Noah's
SFCDIF_OFF gives USTARK / SIMM (CXCH, a dummy argument loaded first, becomes the first operand), the scalar MAX(a, b, c)
gives a (MAX_EXPR <a, MAX_EXPR <b, c>>) while the vectorised loop gives c (left fold). So no source-level rule decides
a site; the compiler's own optimized GIMPLE does.

  varmax.py oracle --wrf-build DIR --out FILE.json [--only REGEX] [-j N]
      preprocesses and compiles WRF's Fortran (phys, dyn_em, share) as its build does (the make rule's cpp pipeline,
      FCOPTIM, PROMOTION) with -fdump-tree-optimized-lineno and records, for every real MAX_EXPR / MIN_EXPR of two
      non-constant operands, which source arguments each operand holds (the SSA definitions traced to the variables they
      load). A call whose operands differ between code paths (vector body, scalar epilogue) is 'mixed'.
  varmax.py [--root DIR] --oracle FILE.json [--bad] [--summary] [--dirs D ...]
      maps every C++ MIN / MAX call of two variables to the oracle's call (identifiers, kind, the directory's Fortran
      files) and compares the operand that wins a tie: 'ok', 'swap' (the C++ returns the other operand), 'mixed' (WRF
      itself differs between paths), 'nomatch'. A line with `varmax: keep (reason)` is reported as 'keep'. --bad exits
      1 on any 'swap'.
  varmax.py --fix --oracle FILE.json DIR...  rewrites the 'swap' sites: c_max(a, b) -> c_max(b, a) (helpers that return
      the first operand on a tie likewise).
"""
import argparse
import concurrent.futures as cf
import json
import os
import re
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import maxlit  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------------
# the oracle: WRF's optimized GIMPLE

FINTR = {'max', 'min', 'amax1', 'amin1', 'dmax1', 'dmin1', 'max0', 'min0', 'max1', 'min1', 'amax0', 'amin0', 'real',
         'float', 'dble', 'sngl', 'int', 'nint', 'abs', 'sqrt', 'exp', 'log', 'log10', 'sign', 'mod', 'kind', 'sin',
         'cos', 'tan', 'atan', 'atan2', 'asin', 'acos', 'tanh', 'sinh', 'cosh', 'ifix', 'aint', 'anint', 'floor',
         'ceiling', 'merge', 'huge', 'tiny', 'epsilon', 'sum', 'maxval', 'minval', 'size', 'alog', 'alog10', 'dexp',
         'dlog', 'dsqrt', 'dabs', 'iabs', 'ishft', 'iand', 'ior', 'present', 'not', 'and', 'or', 'true', 'false',
         'eq', 'ne', 'lt', 'gt', 'le', 'ge', 'e', 'd', 'r8', 'r4', 'kind_phys', 'rkind', 'kind_noahmp', 'wp', 'dp', 'sp'}
GNOISE = {'real', 'kind', 'integer', 'logical', 'vector', 'void', 'mem', 'restrict', 'unsigned', 'long', 'int',
          'char', 'character', 'complex', 'sizetype', 'bit_field_ref', 'view_convert_expr', 'realpart_expr',
          'imagpart_expr', 'abs_expr', 'nop_expr', 'pow', 'sqrt', 'exp', 'log', 'log10', 'fabs', 'copysign',
          'D'}
SSA = re.compile(r'^(.*)_(\d+)(?:\(D\))?$')
LOC = re.compile(r'\[([^\]:]+):(\d+):(\d+)(?: discrim \d+)?\]\s*')
STMT = re.compile(r'^\s*(?:\[([^\]:]+):(\d+):(\d+)(?: discrim \d+)?\]\s*)?(#\s*)?([\w.$]+(?:\(D\))?)\s*=\s*(.*?);?\s*$')
NODE = re.compile(r'^(MAX|MIN)_EXPR\s*<\s*(.*)\s*>$')
CONST = re.compile(r'^[-+]?(?:\d|\.\d|inf|nan|\{)', re.I)


def temp_base(base):
    """Whether an SSA base name is a compiler temporary (its value is traced through its definition)."""
    if base == '' or base.startswith('_') or base.startswith(('M.', 'D.', 'ivtmp', 'prephitmp', 'pretmp', 'iftmp',
                                                               'cstore', 'stmp', 'vect_', 'mask_', 'patt_', 'slp',
                                                               '_ifc', 'ret', 'retval', 'tmp', 'saved', 'S.', 'A.',
                                                               'parm.', 'atmp', 'val.', 'ivtmp')):
        return True
    return '.' in base and '__lsm' not in base


def clean_base(base):
    b = re.sub(r'__lsm\.\d+$', '', base)
    b = re.sub(r'^__\w+?_MOD_', '', b)
    b = re.sub(r'\.\d+$', '', b)
    return b.lower()


def split_top(s):
    """Splits 'a, b' of a MAX_EXPR's operands at the top-level comma."""
    depth = 0
    for i, c in enumerate(s):
        if c in '<([{':
            depth += 1
        elif c in '>)]}':
            depth -= 1
        elif c == ',' and depth == 0:
            return s[:i].strip(), s[i + 1:].strip()
    return None


class Func:
    def __init__(self, name):
        self.name, self.types, self.defs, self.nodes = name, {}, {}, []


def parse_dump(path):
    funcs, f, in_decl = [], None, False
    for raw in open(path, encoding='latin-1'):
        if raw.startswith(';; Function '):
            f = Func(raw.split()[2]); funcs.append(f); in_decl = True
            continue
        if f is None:
            continue
        line = raw.rstrip('\n')
        m = re.match(r'^\s+([\w()=,\[\] *]+?)\s+([\w.$]+);$', line)
        if in_decl and m and '=' not in line.split('(')[0]:
            f.types[m.group(2)] = m.group(1)
            continue
        if line.startswith('  <bb'):
            in_decl = False
            continue
        m = STMT.match(line)
        if not m:
            continue
        file_, ln, _, phi, lhs, rhs = m.groups()
        rhs = LOC.sub('', rhs)
        if phi:
            rhs = 'PHI ' + rhs[rhs.find('<'):] if 'PHI' in rhs else rhs
        f.defs.setdefault(lhs, []).append(rhs)
        n = NODE.match(rhs)
        if n and file_:
            ops = split_top(n.group(2))
            if ops:
                f.nodes.append((n.group(1).lower(), int(ln), lhs, ops[0], ops[1]))
    return funcs


def is_real(f, name):
    base = SSA.match(name).group(1) if SSA.match(name) else name
    t = f.types.get(base) or f.types.get(name) or ''
    return 'real' in t


def leaves(f, expr, depth=0, seen=None):
    """The variables an operand's value is computed from: named SSA values and the arrays / module variables it loads
    (index expressions skipped); 'CONST' for a constant."""
    seen = set() if seen is None else seen
    expr = expr.strip()
    if CONST.match(expr):
        return {'CONST'}
    out = set()
    if depth > 40:
        return out
    # MEM <type> [(type *) base + off]: the base pointer
    for m in re.finditer(r'MEM\s*(?:<[^\[]*?>)?\s*\[\((?:[^()]|\([^()]*\))*\)\s*&?([\w.$]+(?:\(D\))?)', expr):
        out |= name_leaves(f, m.group(1), depth, seen)
    e = re.sub(r'MEM\s*(?:<[^\[]*?>)?\s*\[[^\]]*\]', ' ', expr)
    prev = None
    while prev != e:  # array indices
        prev = e
        e = re.sub(r'\[[^\[\]]*\]', ' ', e)
    e = re.sub(r'\((?:real|integer|logical|vector)\([^)]*\)[^)]*\)', ' ', e)  # casts
    e = re.sub(r'<[^<>]*>', lambda mm: ' ' + mm.group(0)[1:-1] + ' ', e) if e.startswith(('PHI', 'VEC_PERM')) else e
    e = re.sub(r'\(\d+\)', ' ', e)  # PHI edges
    for tok in re.findall(r'[A-Za-z_$][\w.$]*(?:\(D\))?', e):
        if tok in ('PHI', 'MAX_EXPR', 'MIN_EXPR', 'VEC_PERM_EXPR', 'REDUC_MAX', 'REDUC_MIN', 'MEM') or tok.startswith('__builtin'):
            continue
        if tok.lower() in GNOISE:
            continue
        out |= name_leaves(f, tok, depth, seen)
    return out


def name_leaves(f, tok, depth, seen):
    m = SSA.match(tok)
    if not m:  # a declaration in memory (a module variable, a local the optimiser kept in memory)
        if tok.startswith(('_', 'D.')) and not tok.startswith('__'):
            return set()
        return {clean_base(tok)}
    base = m.group(1)
    if base.startswith('vect_') and not base.startswith(('vect__', 'vect_M.', 'vect_cst', 'vect_patt')):
        inner = SSA.match(base[5:].rsplit('.', 1)[0]) if '.' in base else None
        if inner and not temp_base(inner.group(1)):
            return {clean_base(inner.group(1))}
    if not temp_base(base):
        return {clean_base(base)}
    key = tok.replace('(D)', '')
    if key in seen:
        return set()
    seen.add(key)
    out = set()
    for rhs in f.defs.get(tok, []) + (f.defs.get(key, []) if key != tok else []):
        if '__builtin_malloc' in rhs or '__builtin_alloca' in rhs:
            return {'?heap'}  # an automatic or allocatable array: its name is gone
        out |= leaves(f, rhs, depth + 1, seen)
    return out


RTL_START = re.compile(r'^\((insn|jump_insn|call_insn|debug_insn|note|barrier|code_label|jump_table_data)[: ]')


def sexpr(s, i):
    """The balanced (...) or [...] starting at s[i]; returns (text, end)."""
    depth, j = 0, i
    while j < len(s):
        c = s[j]
        if c in '([':
            depth += 1
        elif c in ')]':
            depth -= 1
            if depth == 0:
                return s[i:j + 1], j + 1
        j += 1
    return s[i:], len(s)


def rtl_operand(op):
    """The tree an RTL operand of the final insn stands for: a register's original pseudo (its SSA name), a memory
    reference's MEM_EXPR, None for a constant or an operand without one."""
    op = op.strip()
    if op.startswith('(mem'):
        m = re.search(r'\[\d+ (.*?)(?:\+-?\d+)? S\d+ A\d+\]', op)
        if m and not m.group(1).startswith('*.LC'):
            return m.group(1)
        return None
    if op.startswith('(reg') or op.startswith('(subreg'):
        m = re.search(r'\[orig:\d+ ([^\]]+?) \]', op) or re.search(r'\[ ([^\]]+?) \]', op)
        return m.group(1) if m else None
    if op.startswith('(vec_select') or op.startswith('(vec_duplicate'):
        inner = op[op.index(' ') + 1:]
        k = inner.find('(')
        return rtl_operand(sexpr(inner, k)[0]) if k >= 0 else None
    return None


def parse_final(path):
    """The smax / smin insns of the final RTL (x86: maxsd / minsd and the packed forms, operand 2 the source, which the
    instruction returns on a tie or a NaN): [(function, kind, line, operand 1 tree, operand 2 tree)]."""
    out, fn, cur = [], None, []

    def flush():
        if not cur:
            return
        t = ' '.join(x.strip() for x in cur)
        m = re.search(r'\(set \(', t)
        k = re.search(r'\((smax|smin):(?:DF|SF|V\dDF|V\dSF|V\d+SF|V\d+DF) ', t)
        loc = re.search(r'"([^"]+)":(\d+):\d+', t)
        if m and k and loc:
            ops, i = [], k.end()
            while len(ops) < 2 and i < len(t):
                while i < len(t) and t[i] == ' ':
                    i += 1
                if i >= len(t) or t[i] != '(':
                    break
                e, i = sexpr(t, i)
                ops.append(e)
            if len(ops) == 2:
                out.append((fn, k.group(1)[1:], int(loc.group(2)), rtl_operand(ops[0]), rtl_operand(ops[1]), ops[1]))
        cur.clear()
    for raw in open(path, encoding='latin-1'):
        if raw.startswith(';; Function '):
            flush(); fn = raw.split()[2]
            continue
        if RTL_START.match(raw):
            flush(); cur.append(raw)
        elif cur:
            cur.append(raw)
    flush()
    return out


def fortran_stmt(lines, ln):
    """The whole statement (continuations joined) that contains line ln (1-based) of a preprocessed .f90."""
    a = ln - 1
    while a > 0 and lines[a - 1].split('!')[0].rstrip().endswith('&'):
        a -= 1
    b = ln - 1
    while b < len(lines) - 1 and lines[b].split('!')[0].rstrip().endswith('&'):
        b += 1
    parts = []
    for l in lines[a:b + 1]:
        l = re.sub(r"!.*", '', l).strip()
        if l.startswith('&'):
            l = l[1:]
        if l.endswith('&'):
            l = l[:-1]
        parts.append(l)
    return ' '.join(parts), a + 1


def fcalls(stmt):
    """The MAX / MIN calls of a statement: (kind, [args], [ids per arg], start offset)."""
    out = []
    for m in maxlit.FCALL.finditer(stmt):
        if m.start() > 0 and (stmt[m.start() - 1].isalnum() or stmt[m.start() - 1] in '_%'):
            continue
        args, _ = maxlit.split_args(stmt, m.end())
        if not args or len(args) < 2:
            continue
        kind = 'max' if 'max' in m.group(1).lower() else 'min'
        ids = [set(w.lower() for w in re.findall(r'[A-Za-z_]\w*', a)) - FINTR for a in args]
        out.append((kind, args, ids, m.start()))
    return out


def assign(lv, ids):
    """The arguments a set of leaves comes from (a leaf found in several arguments counts for none)."""
    s = set()
    for x in lv:
        hit = [i for i, a in enumerate(ids) if x in a]
        if len(hit) == 1:
            s.add(hit[0])
    return s


def oracle_file(f90, dump, final=None):
    lines = open(f90, encoding='latin-1').read().split('\n')
    if final:
        return oracle_final(lines, dump, final)
    sites = {}
    for fn in parse_dump(dump):
        for kind, ln, lhs, op0, op1 in fn.nodes:
            if not is_real(fn, lhs):
                continue
            l0, l1 = leaves(fn, op0), leaves(fn, op1)
            if 'CONST' in l0 or 'CONST' in l1:
                continue
            if not l0 or not l1:
                continue
            stmt, start = fortran_stmt(lines, ln)
            best = None
            for ci, (k, args, ids, off) in enumerate(fcalls(stmt)):
                if k != kind:
                    continue
                a0, a1 = assign(l0, ids), assign(l1, ids)
                var = [i for i, x in enumerate(ids) if x]
                if len(var) == 2 and len(args) == 2:  # one operand traced to the expression a variable was set from
                    if a0 and not a1 and len(a0) == 1:
                        a1 = set(var) - a0
                    elif a1 and not a0 and len(a1) == 1:
                        a0 = set(var) - a1
                if not a0 or not a1 or a0 & a1:
                    continue
                cov = sum(1 for x in l0 | l1 if any(x in i for i in ids))
                # the innermost call that holds both operands: the fewest arguments, then the best coverage
                key = (cov, -len(args), -ci)
                if best is None or key > best[0]:
                    best = ((key), ci, args, ids, sorted(a0), sorted(a1))
            rec_key = (start, kind, best[1] if best else -1)
            r = sites.setdefault(rec_key, {'line': start, 'kind': kind, 'func': fn.name, 'stmt': stmt[:300],
                                           'args': best[2] if best else None,
                                           'ids': [sorted(i) for i in best[3]] if best else None, 'nodes': []})
            node = [best[4], best[5]] if best else [sorted(l0), sorted(l1), 'unmapped']
            if node not in r['nodes']:
                r['nodes'].append(node)
    return list(sites.values())


def oracle_final(lines, dump, final):
    """The tie side of each MAX / MIN from the final RTL: operand 2 of the smax / smin insn wins; its tree (an SSA name
    or a memory reference) traced through the optimized GIMPLE to the variables, which name the source argument."""
    funcs = {f.name: f for f in parse_dump(dump)}
    sites = {}
    for fname, kind, ln, t1, t2, raw2 in parse_final(final):
        f = funcs.get(fname)
        if f is None:
            continue
        if t2 is None:
            if re.match(r'^\((const|mem/u/c)', raw2.strip()):
                continue  # a constant: tools/maxlit.py's case
            l2 = set()
        else:
            l2 = leaves(f, t2)
        if 'CONST' in l2:
            continue
        l2.discard('?heap')
        stmt, start = fortran_stmt(lines, ln)
        calls = [c for c in fcalls(stmt) if c[0] == kind]
        if not calls:
            continue
        best = None
        for ci, (k, args, ids, off) in enumerate(fcalls(stmt)):
            if k != kind:
                continue
            a2 = assign(l2, ids)
            var = [i for i, x in enumerate(ids) if x]
            if len(var) < 2:
                continue
            key = (1 if len(a2) == 1 else 0, -len(args), -ci)
            if best is None or key > best[0]:
                best = (key, ci, args, ids, sorted(a2))
        if best is None:
            continue
        rec = sites.setdefault((start, kind, best[1]), {'line': start, 'kind': kind, 'func': fname,
                                                        'stmt': stmt[:300], 'args': best[2],
                                                        'ids': [sorted(i) for i in best[3]], 'nodes': []})
        node = best[4] if best[4] else ['?'] + sorted(l2)[:6]
        if node not in rec['nodes']:
            rec['nodes'].append(node)
    return list(sites.values())


def source_calls(f90, rel, recs):
    """Adds the MAX / MIN calls of two or more non-constant arguments that the optimized GIMPLE has no node for (folded
    into other code, or real operands the trace did not reach): a C++ site that ports one is 'unknown', not matched to
    a neighbour."""
    lines = open(f90, encoding='latin-1').read().split('\n')
    have = {(r['line'], r['kind'], r['stmt'][:300]) for r in recs if r['file'] == rel and r['args']}
    seen_lines = {r['line'] for r in recs if r['file'] == rel}
    out, n = [], 0
    while n < len(lines):
        stmt, start = fortran_stmt(lines, n + 1)
        nxt = n + 1
        while nxt < len(lines) and lines[nxt - 1].split('!')[0].rstrip().endswith('&'):
            nxt += 1
        n = nxt
        for ci, (k, args, ids, off) in enumerate(fcalls(stmt)):
            if sum(1 for i in ids if i) < 2:
                continue
            if start in seen_lines and any(h[0] == start and h[1] == k for h in have):
                continue
            out.append({'file': rel, 'line': start, 'kind': k, 'func': '', 'stmt': stmt[:300], 'args': args,
                        'ids': [sorted(i) for i in ids], 'nodes': [], 'winner': None, 'mixed': False,
                        'no_node': True})
    return out


def winner(rec):
    """Which source argument wins a tie of all the call's operands: final-RTL records (nodes: the arguments operand 2
    holds, one per insn) when every insn's operand 2 is the same single argument; GIMPLE records: the second operand
    of the root node, recursively. None when the code paths differ or the nodes are not mapped."""
    if rec['nodes'] and not isinstance(rec['nodes'][0][0], list):
        if len(rec['args']) > 2:
            # three or more operands, one insn per pair in program order: the last insn's operand 2 wins a tie of all
            # (other ties follow the order of the insns); several code paths: undecided
            if len(rec['nodes']) != len(rec['args']) - 1 or len(rec['nodes'][-1]) != 1 or rec['nodes'][-1][0] == '?':
                return None
            return rec['nodes'][-1][0]
        ws = {tuple(n) for n in rec['nodes']}
        if len(ws) != 1:
            return None
        w = ws.pop()
        if len(w) != 1 or w[0] == '?':
            return None
        return w[0]
    nodes = [n for n in rec['nodes'] if len(n) == 2]
    if not nodes or len(nodes) != len(rec['nodes']):
        return None
    n = len(rec['args'])
    var = set(i for i, ids in enumerate(rec['ids']) if ids)
    roots = [nd for nd in nodes if set(nd[0]) | set(nd[1]) >= var]
    if len(roots) != 1 and n == 2:
        return None if len(roots) > 1 else None
    ws = set()
    for nd in (roots or nodes):
        side = nd[1]
        while len(side) > 1:  # descend into the node that combines those arguments
            sub = [x for x in nodes if sorted(set(x[0]) | set(x[1])) == side]
            if not sub:
                break
            side = sub[0][1]
        ws.add(tuple(side))
    if len(ws) != 1:
        return None
    w = ws.pop()
    return w[0] if len(w) == 1 else None


def build_one(job):
    src, wrf, out_dir, flags, modi = job[:5]
    stem = os.path.splitext(os.path.basename(src))[0]
    rel = os.path.relpath(src, wrf)
    wd = os.path.join(out_dir, os.path.dirname(rel))
    if len(job) > 5 and job[5]:  # --reparse: the preprocessed source and the dump of an earlier run
        f90 = os.path.join(wd, stem + '.f90')
        dumps = [x for x in os.listdir(wd) if x.startswith(stem + '.f90.') and x.endswith('optimized')] \
            if os.path.isdir(wd) else []
        finals = [x for x in os.listdir(wd) if x.startswith(stem + '.f90.') and x.endswith('final')] \
            if os.path.isdir(wd) else []
        if not os.path.exists(f90) or not dumps or not finals:
            return rel, None, 'no earlier dump'
        recs = oracle_file(f90, os.path.join(wd, dumps[0]), os.path.join(wd, finals[0]))
        for r in recs:
            r['file'] = rel
        return rel, recs + source_calls(f90, rel, recs), ''
    os.makedirs(wd, exist_ok=True)
    f90 = os.path.join(wd, stem + '.f90')
    shutil.copy(src, os.path.join(wd, os.path.basename(src)))
    sed = subprocess.run(['sed', '-e', r"s/^\!.*'.*//", '-e', r"s/^ *\!.*'.*//", os.path.basename(src)], cwd=wd,
                         capture_output=True, text=True).stdout
    open(os.path.join(wd, stem + '.G'), 'w').write(sed)
    bb = subprocess.run(['/lib/cpp', '-P', '-nostdinc', '-I' + os.path.join(wrf, 'inc')] + flags['cpp'] +
                        ['-I.', '-I' + os.path.dirname(src), stem + '.G'], cwd=wd, capture_output=True, text=True).stdout
    open(os.path.join(wd, stem + '.bb'), 'w').write(bb)
    std = subprocess.run([os.path.join(wrf, 'tools', 'standard.exe'), stem + '.bb'], cwd=wd, capture_output=True,
                         text=True).stdout
    txt = subprocess.run(['/lib/cpp', '-P', '-nostdinc', '-traditional-cpp'] + flags['cpp2'], input=std, cwd=wd,
                         capture_output=True, text=True).stdout
    open(f90, 'w').write(txt)
    for x in os.listdir(wd):
        if x.startswith(stem + '.f90.') and x.endswith(('optimized', 'final')):
            os.remove(os.path.join(wd, x))
    p = subprocess.run(['gfortran', '-c'] + flags['fc'] + modi + ['-J', wd, stem + '.f90', '-o', stem + '.o',
                                                                   '-fdump-tree-optimized-lineno', '-fdump-rtl-final'],
                       cwd=wd, capture_output=True, text=True)
    dumps = [x for x in os.listdir(wd) if x.startswith(stem + '.f90.') and x.endswith('optimized')]
    finals = [x for x in os.listdir(wd) if x.startswith(stem + '.f90.') and x.endswith('final')]
    if p.returncode or not dumps or not finals:
        return rel, None, p.stderr[-400:]
    recs = oracle_file(f90, os.path.join(wd, dumps[0]), os.path.join(wd, finals[0]))
    for r in recs:
        r['file'] = rel
    return rel, recs + source_calls(f90, rel, recs), ''


def make_flags(wrf):
    out = subprocess.run(['make', '-n', '-W', 'module_mp_kessler.F', 'module_mp_kessler.o', 'WRF_SRC_ROOT_DIR=' + wrf],
                         cwd=os.path.join(wrf, 'phys'), capture_output=True, text=True).stdout.split('\n')
    cpp1 = next(l for l in out if l.startswith('/lib/cpp') and '.G' in l).split()
    cpp1 = [x for x in cpp1[3:] if x not in ('module_mp_kessler.G', '>', 'module_mp_kessler.bb') and not x.startswith('-I')]
    cpp2 = next(l for l in out if 'standard.exe' in l).split('|')[1].split('>')[0].split()[3:]
    fc = next(l for l in out if 'gfortran' in l and ' -c ' in l).split()
    i = fc.index('-c')
    fc = [x for x in fc[i + 1:] if x != 'module_mp_kessler.f90']
    return {'cpp': cpp1, 'cpp2': [x for x in cpp2 if x != '-traditional-cpp'], 'fc': fc}


def oracle(a):
    wrf = os.path.abspath(a.wrf_build)
    flags = make_flags(wrf) if not a.reparse else None
    modi = [] if a.reparse else sorted(set('-I' + d for d, _, fs in os.walk(wrf) if any(x.endswith('.mod') for x in fs)))
    srcs = []
    for sub in ('phys', 'dyn_em', 'share'):
        for d, _, fs in os.walk(os.path.join(wrf, sub)):
            for x in sorted(fs):
                if x.endswith(('.F', '.F90')) and os.path.exists(os.path.join(d, os.path.splitext(x)[0] + '.o')):
                    p = os.path.join(d, x)
                    if a.only and not re.search(a.only, os.path.relpath(p, wrf)):
                        continue
                    srcs.append(p)
    out_dir = os.path.abspath(a.work)
    allrecs, fails = [], []
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        for rel, recs, err in ex.map(build_one, [(s, wrf, out_dir, flags, modi, a.reparse) for s in srcs]):
            if recs is None:
                fails.append((rel, err))
                print(f'oracle: {rel} failed: {err.strip()[-200:]}', file=sys.stderr)
            else:
                allrecs.extend(recs)
    for r in allrecs:
        if r.get('no_node'):
            continue
        w = winner(r) if r['args'] else None
        r['winner'] = w
        r['mixed'] = r['args'] is not None and w is None
    prev = []
    if a.merge and os.path.exists(a.out):
        done = {r['file'] for r in allrecs}
        prev = [r for r in json.load(open(a.out))['sites'] if r['file'] not in done]
    allrecs = prev + allrecs
    allrecs.sort(key=lambda r: (r['file'], r['line'], r['kind']))
    json.dump({'wrf_build': os.path.basename(wrf), 'fc': flags['fc'] if flags else None, 'sites': allrecs}, open(a.out, 'w'), indent=0)
    n = len(allrecs)
    print(f'oracle: {len(srcs)} files ({len(fails)} failed), {n} calls: '
          f'{sum(1 for r in allrecs if r["winner"] is not None)} with a winner, '
          f'{sum(1 for r in allrecs if r["mixed"])} mixed, {sum(1 for r in allrecs if not r["args"])} unmapped')
    return 1 if fails else 0


# ---------------------------------------------------------------------------------------------------------------------
# the C++ side

SOURCES = dict(maxlit.SOURCES)
SOURCES.update({
    'phys/bl_acm': ['module_bl_acm'], 'phys/bl_gwdo': ['module_bl_gwdo', 'bl_gwdo'], 'phys/bl_myj': ['module_bl_myjpbl'],
    'phys/bl_mynn': ['module_bl_mynnedmf'], 'phys/bl_ysu': ['module_bl_ysu', 'bl_ysu'], 'phys/cu_bmj': ['module_cu_bmj'],
    'phys/cu_kf': ['module_cu_kfeta'], 'phys/cu_ntiedtke': ['module_cu_ntiedtke', 'cu_ntiedtke'],
    'phys/fdda': ['module_fdda', 'module_fddagd', 'module_fddaobs'], 'phys/fogdes': ['module_bl_fogdes', 'module_sf_fogdes'],
    'phys/lsm_noah': ['module_sf_noahlsm', 'module_sf_noahdrv', 'module_sf_noah_seaice'], 'phys/lsm_slab': ['module_sf_slab'],
    'phys/mp_lin': ['module_mp_lin'], 'phys/mp_radar': ['module_mp_radar', 'mp_radar'],
    'phys/mp_wsm6': ['module_mp_wsm6', 'mp_wsm6'], 'phys/ra_rrtmg_common': ['module_ra_rrtmg_lw', 'module_ra_rrtmg_sw'],
    'phys/ra_rrtmg_lw': ['module_ra_rrtmg_lw'], 'phys/ra_rrtmg_sw': ['module_ra_rrtmg_sw'], 'phys/ra_rrtm_lw': ['module_ra_rrtm'],
    'phys/ra_sw_dudhia': ['module_ra_sw'], 'phys/sf_myjsfc': ['module_sf_myjsfc'],
    'phys/sf_mynn': ['module_sf_mynnsfc'], 'phys/sf_pxsfclay': ['module_sf_pxsfclay'],
    'phys/sf_qnsesfc': ['module_sf_qnsesfc'], 'phys/sf_sfclayrev': ['module_sf_sfclayrev', 'sf_sfclayrev'],
    'phys/sf_urban': ['module_sf_urban'], 'phys/cu_gfl': ['module_cu_gfl'],
    'phys/driver': maxlit.SOURCES['phys/driver'] + ['module_physics_addtendc', 'module_diagnostics_driver', 'module_diag_'],
    'dyn': ['module_', 'solve_em', 'start_em'], 'dyn/diffusion': ['module_diffusion_em'],
    'nest': ['interp_fcn', 'module_'], 'core': ['module_'],
    'phys/lsm_px': ['module_sf_pxlsm'], 'phys/mp_fer': ['module_mp_fer_hires'],
    'phys/mp_gsfcgce': ['module_mp_gsfcgce_4ice_nuwrf'],
})
TIE2 = maxlit.SECOND | maxlit.LIBM  # helpers that return the second operand on a tie (glibc fmax(x, y): y)


# the schemes whose FP64 references come from WRF's -r8 -fdefault-double-8 build (tests/phys/*/run_test.sh
# `wrf_need r8d8`, docs/PHYSICS_SUITE.md); the others from -r8. FP32: the real*4 build.
R8D8_DIRS = {'phys/bl_mynn', 'phys/sf_mynn', 'phys/mp_thompson', 'phys/mp_radar', 'phys/cu_ntiedtke', 'phys/cu_gfl'}
# c_max_r4first(a, b) / c_min_r4first: b on a tie in FP64, a in FP32 (sites whose WRF r8 and r4 builds differ)
SPLIT = {'c_max_r4first', 'c_min_r4first'}


def flavor_of(path):
    m = re.search(r'(r8d8|r8|r4)', os.path.basename(path))
    return m.group(1) if m else None


def flavor_applies(flavor, d):
    if flavor == 'r8':
        return d not in R8D8_DIRS
    if flavor == 'r8d8':
        return d in R8D8_DIRS
    return True


def cxx_tie(fn, flavor=None):
    if fn in ('fmax_x86_k', 'fmin_x86_k'):
        return 1  # fmax_x86_k(k, x): k wins (passed second)
    if fn in SPLIT:
        return 0 if flavor == 'r4' else 1
    return 1 if fn in TIE2 else 0


def ids_of(arg):
    return maxlit.cxx_ids(arg) - FINTR


def cxx_sites(root, dirs=None):
    for p, line, fn, args, st, ae, end in maxlit.sites(root, True):
        rel = os.path.relpath(p, root)
        if dirs and not any(rel.startswith(d.rstrip('/') + '/') for d in dirs):
            continue
        if maxlit.is_lit(args[0]) or maxlit.is_lit(args[1]):
            continue
        yield rel, line, fn, args, st, ae, end


def fortran_pool(recs, d):
    pref = SOURCES.get(d)
    if pref is None:
        return []
    def ok(r):
        b = os.path.basename(r['file'])
        if b.startswith(('module_mp_wsm6r', 'module_mp_wsm7', 'module_mp_wdm7')):  # other schemes of the same prefix
            return False
        return any(b.startswith(x) or r['file'].startswith(x) for x in pref) or ('noahmp/' in pref and 'noahmp/' in r['file'])
    return [r for r in recs if ok(r)]


def match_site(fn, args, pool):
    """The oracle call a C++ call ports: the same kind, the C++ operands' identifiers against the Fortran arguments'.
    Returns (score, rec, i0, i1): the Fortran arguments the C++ operands port."""
    kind = 'max' if 'max' in fn.lower() else 'min'
    c0, c1 = ids_of(args[0]), ids_of(args[1])
    if not c0 or not c1:
        return None
    best, cands = None, []
    for r in pool:
        if r['kind'] != kind or not r['args']:
            continue
        ids = [set(i) for i in r['ids']]
        for i0 in range(len(ids)):
            for i1 in range(len(ids)):
                if i0 == i1 or not ids[i0] or not ids[i1]:
                    continue
                if len(ids) > 2:
                    continue
                s = (len(c0 & ids[i0]) + len(c1 & ids[i1])) / len((c0 | c1) | (ids[i0] | ids[i1]))
                if len(c0 & ids[i0]) == 0 or len(c1 & ids[i1]) == 0:
                    continue
                cands.append((s, r, i0, i1))
                if best is None or s > best[0]:
                    best = (s, r, i0, i1)
    if best is None:
        return None
    # the calls that match as well: when they disagree about the operand that wins a tie, the site is ambiguous
    tie = {(c[1]['winner'] == c[3], c[1]['mixed']) for c in cands if abs(c[0] - best[0]) < 1e-9}
    return best + (len(tie) > 1,)


def compare(root, recs, dirs=None, threshold=0.5, flavor=None):
    out = []
    pools = {}
    for rel, line, fn, args, st, ae, end in cxx_sites(root, dirs):
        d = os.path.dirname(rel)
        if flavor and not flavor_applies(flavor, d):
            continue
        if d not in pools:
            pools[d] = fortran_pool(recs, d)
        src = open(os.path.join(root, rel), encoding='utf-8', errors='replace').read()
        ls = src.rfind('\n', 0, st) + 1
        le = src.find('\n', end)
        text = src[ls:le if le >= 0 else len(src)]
        keep = re.search(r'varmax: keep(?: \(([^)]*)\))?', text) or re.search(r'varmax: keep(?: \(([^)]*)\))?',
                                                                              src[src.rfind('\n', 0, ls - 1) + 1:ls])
        m = match_site(fn, args, pools[d]) if pools[d] else None
        if m is None or m[0] < threshold:
            v, r = 'nomatch', (m[1] if m else None)
        else:
            s, r, i0, i1, amb = m
            w = r['winner']
            cw = i1 if cxx_tie(fn, flavor) == 1 else i0
            if r.get('no_node'):
                v = 'unknown'
            elif amb:
                v = 'ambiguous'
            elif r['mixed'] or w is None:
                v = 'mixed'
            else:
                v = 'ok' if cw == w else 'swap'
        if keep and v == 'swap':
            v = 'keep'
        out.append({'file': rel, 'line': line, 'fn': fn, 'args': args, 'verdict': v, 'start': st, 'ae': ae,
                    'end': end, 'score': round(m[0], 2) if m else 0,
                    'fortran': f"{r['file']}:{r['line']} {r['stmt'][:120]}" if r else '',
                    'wrf_nodes': r['nodes'] if r else None})
    return out


def fix(root, recs, dirs, min_score=0.0, flavor=None):
    res = [x for x in compare(root, recs, dirs, flavor=flavor) if x['verdict'] == 'swap' and x['score'] >= min_score]
    by = {}
    for x in res:
        by.setdefault(x['file'], []).append(x)
    n = 0
    for rel, xs in by.items():
        p = os.path.join(root, rel)
        s = open(p).read()
        done = []
        for x in sorted(xs, key=lambda y: y['ae'], reverse=True):
            ae, end, args = x['ae'], x['end'], x['args']
            if any(ae <= a0 < end or a0 <= ae < e0 for a0, e0 in done):
                continue  # nested: the next run takes it
            body = s[ae:end - 1]
            i0 = body.index(args[0]); i1 = body.rindex(args[1])
            s = s[:ae] + body[:i0] + args[1] + body[i0 + len(args[0]):i1] + args[0] + body[i1 + len(args[1]):] + s[end - 1:]
            done.append((ae, end))
            n += 1
        open(p, 'w').write(s)
    print(f'swapped {n} calls')
    return n


DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')


def default_oracles():
    """The committed oracles: tools/data/varmax_<flavor>.json.gz (WRF 4.8.0 r4, r8, r8d8 builds)."""
    if not os.path.isdir(DATA):
        return []
    return sorted(os.path.join(DATA, f) for f in os.listdir(DATA) if f.startswith('varmax_') and f.endswith('.json.gz'))


def load_oracle(path):
    if path.endswith('.gz'):
        import gzip
        return json.load(gzip.open(path, 'rt'))['sites']
    return json.load(open(path))['sites']


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd')
    o = sub.add_parser('oracle')
    o.add_argument('--wrf-build', required=True)
    o.add_argument('--out', required=True)
    o.add_argument('--work', default=os.path.expanduser('~/cppwrf_scratch/varmax/oracle_work'))
    o.add_argument('--only')
    o.add_argument('--merge', action='store_true', help='keep the other files of an existing --out')
    o.add_argument('-j', '--jobs', type=int, default=2)
    o.add_argument('--reparse', action='store_true', help='parse the dumps an earlier run left in --work (no compiling)')
    g = sub.add_parser('augment', help='add the source calls without a GIMPLE node to an oracle (from its --work)')
    g.add_argument('--work', required=True)
    g.add_argument('--out', required=True)
    c = sub.add_parser('check')
    c.add_argument('--root', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
    c.add_argument('--oracle', action='append', help='default: tools/data/varmax_*.json.gz')
    c.add_argument('--bad', action='store_true')
    c.add_argument('--summary', action='store_true')
    c.add_argument('--verdict', action='append')
    c.add_argument('--dirs', nargs='*')
    c.add_argument('--fix', action='store_true')
    c.add_argument('--min-score', type=float, default=0.0, help='--fix: only the sites matched at least this well')
    a = ap.parse_args()
    if a.cmd == 'oracle':
        sys.exit(oracle(a))
    if a.cmd == 'augment':
        d = json.load(open(a.out))
        recs = [r for r in d['sites'] if not r.get('no_node')]
        files = sorted({r['file'] for r in recs} | {os.path.relpath(os.path.join(dp, f), a.work)[:-4] + ext
                        for dp, _, fs in os.walk(a.work) for f in fs if f.endswith('.f90') and not f.endswith('.tmp.f90')
                        for ext in ['.F'] if os.path.exists(os.path.join(dp, f[:-4] + '.F'))}
                       | {os.path.relpath(os.path.join(dp, f), a.work)[:-4] + '.F90'
                          for dp, _, fs in os.walk(a.work) for f in fs if f.endswith('.f90')
                          and os.path.exists(os.path.join(dp, f[:-4] + '.F90'))})
        add = []
        for rel in files:
            f90 = os.path.join(a.work, os.path.splitext(rel)[0] + '.f90')
            if os.path.exists(f90):
                add += source_calls(f90, rel, recs)
        d['sites'] = sorted(recs + add, key=lambda r: (r['file'], r['line'], r['kind']))
        json.dump(d, open(a.out, 'w'), indent=0)
        print(f'augment: {len(add)} source calls without a node')
        return
    if a.cmd != 'check':
        ap.print_help(); sys.exit(2)
    root = os.path.normpath(a.root)
    allbad = 0
    for of in (a.oracle or default_oracles()):
        recs = load_oracle(of)
        tag = os.path.basename(of)
        if a.fix:
            while fix(root, recs, a.dirs, a.min_score, flavor_of(of)):
                pass
            continue
        res = compare(root, recs, a.dirs, flavor=flavor_of(of))
        count = {}
        for x in res:
            count[(os.path.dirname(x['file']), x['verdict'])] = count.get((os.path.dirname(x['file']), x['verdict']), 0) + 1
            if x['verdict'] == 'swap':
                allbad += 1
            if a.summary or (a.bad and x['verdict'] != 'swap') or (a.verdict and x['verdict'] not in a.verdict):
                continue
            a0, a1 = (' '.join(y.split())[:50] for y in x['args'])
            print(f"{tag}: {x['file']}:{x['line']}: {x['verdict']}: {x['fn']}({a0}, {a1}) score {x['score']} <= "
                  f"{x['fortran']} nodes {x['wrf_nodes']}")
        if a.summary:
            for (d, v), n in sorted(count.items()):
                print(f'{tag}: {n:5d} {v:8s} {d}')
    if a.bad and allbad:
        sys.exit(1)


if __name__ == '__main__':
    main()
