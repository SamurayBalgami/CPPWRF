#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compares the outputs of driver_lin.f90 and driver_lin.cpp bit for bit (tolerance 0: -0 differs from +0, NaN
equals only a NaN): ggamma's values, then every field of every step, in REAL*8 or (--fp32) REAL*4. Also prints how
many columns precipitated, so that a configuration that exercises nothing is visible."""
import struct
import sys

import numpy as np

GAM = "gambp4 gamdp4 gam4pt5 gambp3 gamdp3 gambp6 gam3pt5 gam2pt75 gambp5o2 gamdp5o2".split()
F3 = "th qv qc qr qi qs qg".split()
F2 = "rainnc rainncv snownc snowncv graupelnc graupelncv sr".split()


def main():
    inp, a, b = sys.argv[1:4]
    fp32 = "--fp32" in sys.argv[4:]
    dt, ut = ("<f4", "<u4") if fp32 else ("<f8", "<u8")
    ni, nj, nz, steps, _ = struct.unpack("<iiiii", open(inp, "rb").read(20))
    x = np.fromfile(a, dt)
    y = np.fromfile(b, dt)
    m, m2 = ni * nj * nz, ni * nj
    per = len(F3) * m + len(F2) * m2
    if x.size != len(GAM) + steps * per or y.size != x.size:
        print(f"FAIL: sizes {x.size} {y.size}, expected {len(GAM) + steps * per}")
        return 1
    bad = 0
    for n, name in enumerate(GAM):
        if x[n].view(ut) != y[n].view(ut):
            print(f"ggamma {name}: wrf={x[n]!r} cpp={y[n]!r}")
            bad += 1
    off = len(GAM)
    for s in range(steps):
        for name, cnt in [(f, m) for f in F3] + [(f, m2) for f in F2]:
            xu, yv = x[off:off + cnt], y[off:off + cnt]
            same = (xu.view(ut) == yv.view(ut)) | (np.isnan(xu) & np.isnan(yv))
            if not same.all():
                idx = np.flatnonzero(~same)
                d = np.nanmax(np.abs(xu[idx].astype(float) - yv[idx]))
                i0 = idx[0]
                print(f"step {s + 1} {name}: {idx.size} differ, first (i={i0 % ni}, k={(i0 // ni) % nz if cnt == m else 0}, "
                      f"j={i0 // (ni * nz) if cnt == m else i0 // ni}) wrf={xu[i0]!r} cpp={yv[i0]!r}, max |d| {d:g}")
                bad += 1
            if s == steps - 1 and name in ("rainncv", "snowncv", "graupelncv", "sr"):
                print(f"  {name}: {np.count_nonzero(xu)} of {cnt} columns non-zero")
            off += cnt
    print("PASS" if bad == 0 else f"FAIL: {bad} differences")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
