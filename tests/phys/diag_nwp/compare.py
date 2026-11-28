#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# compare.py FORTRAN.bin CPP.bin NX NY: the 13 fields of every step byte for byte (tolerance 0); exit 1 on a difference
import sys
import numpy as np
NAMES = ["WSPD10MAX", "UP_HELI_MAX", "W_UP_MAX", "W_DN_MAX", "W_MEAN", "GRPL_MAX", "REFD_MAX", "HAIL_MAXK1",
         "HAIL_MAX2D", "UH", "W_COLMEAN", "NUMCOLPTS", "GRPL_COLINT"]
a = np.fromfile(sys.argv[1], "<f8"); b = np.fromfile(sys.argv[2], "<f8")
nx, ny = int(sys.argv[3]), int(sys.argv[4])
if a.size != b.size or a.size % (13 * nx * ny):
    print(f"FAIL: sizes {a.size} / {b.size}"); sys.exit(1)
nt = a.size // (13 * nx * ny)
a = a.reshape(nt, 13, ny, nx); b = b.reshape(nt, 13, ny, nx)
bad = 0
for n, name in enumerate(NAMES):
    d = a[:, n].view("<u8") != b[:, n].view("<u8")
    nz = int(np.count_nonzero(a[:, n]))
    if d.any():
        bad += 1
        t, j, i = np.argwhere(d)[0]
        print(f"FAIL {name}: {int(d.sum())} of {d.size} differ (first step {t+1} i={i} j={j}: {a[t,n,j,i]!r} vs "
              f"{b[t,n,j,i]!r}); nonzero {nz}")
    else:
        print(f"ok   {name}: {d.size} values identical, {nz} nonzero")
sys.exit(1 if bad else 0)
