#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compares the outputs of driver_fer.f90 and driver_fer.cpp bit for bit (tolerance 0: -0 differs from +0, NaN equals
only a NaN), every field of every step; prints how much cloud water, rain, ice, rimed ice and surface snow the last
step holds, so that a configuration that exercises nothing is visible."""
import struct
import sys

import numpy as np

F3 = "th qv qc qr qi qt f_ice f_rain f_rimef".split()
F2 = "rainnc rainncv sr".split()


def main():
    inp, a, b = sys.argv[1:4]
    ni, nj, nz, steps, _ = struct.unpack("<5i", open(inp, "rb").read(20))
    x = np.fromfile(a, "<f8")
    y = np.fromfile(b, "<f8")
    m3, m2 = ni * nj * nz, ni * nj
    per = len(F3) * m3 + len(F2) * m2
    if x.size != steps * per or y.size != x.size:
        print(f"FAIL: sizes {x.size} {y.size}, expected {steps * per}")
        return 1
    bad = 0
    off = 0
    for s in range(steps):
        for name, cnt in [(f, m3) for f in F3] + [(f, m2) for f in F2]:
            xu, yv = x[off:off + cnt], y[off:off + cnt]
            same = (xu.view("<u8") == yv.view("<u8")) | (np.isnan(xu) & np.isnan(yv))
            if not same.all():
                idx = np.flatnonzero(~same)
                i0 = idx[0]
                d = np.nanmax(np.abs(xu[idx] - yv[idx]))
                ij = (i0 % ni, (i0 // (ni * nz)) if cnt == m3 else i0 // ni, (i0 // ni) % nz if cnt == m3 else 0)
                print(f"step {s + 1} {name}: {idx.size} differ, first #{i0} (i, j, k {ij}) wrf={xu[i0]!r} "
                      f"cpp={yv[i0]!r}, max |d| {d:g}")
                bad += 1
            if s == steps - 1 and name in ("qc", "qr", "qi"):
                print(f"  {name} > 1e-6 at {np.count_nonzero(xu > 1e-6)} of {cnt} points, max {xu.max():.3g}")
            if s == steps - 1 and name == "f_rimef":
                print(f"  f_rimef > 2 at {np.count_nonzero(xu > 2)}, > 10 at {np.count_nonzero(xu > 10)}")
            if s == steps - 1 and name == "sr":
                print(f"  sr > 0 at {np.count_nonzero(xu > 0)} of {cnt} columns")
            off += cnt
    print("PASS" if bad == 0 else f"FAIL: {bad} differences")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
