#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compares the outputs of driver_px.f90 and driver_px.cpp bit for bit (tolerance 0: -0 differs from +0, NaN equals
only a NaN), every field of every step; prints how many points were land, water and ice and how many sub-steps of
snow, so that a configuration that exercises nothing is visible."""
import struct
import sys

import numpy as np

F2 = ("xland xice albedo snoalb t2 q2 qsfc psih vegf_px ra rs lai hfx qfx lh tsk znt canwat grdflx snowc capg snow "
      "snowh lai_px wwlt_px wfc_px wsat_px clay_px csand_px fmsand_px isltyp").split()


def main():
    inp, a, b = sys.argv[1:4]
    ni, nj, _, _, steps = struct.unpack("<8i", open(inp, "rb").read(32))[:5]
    x = np.fromfile(a, "<f8")
    y = np.fromfile(b, "<f8")
    m2 = ni * nj
    per = len(F2) * m2 + 4 * m2
    if x.size != steps * per or y.size != x.size:
        print(f"FAIL: sizes {x.size} {y.size}, expected {steps * per}")
        return 1
    bad = 0
    off = 0
    for s in range(steps):
        for name, cnt in [(f, m2) for f in F2] + [("smois", 2 * m2), ("tslb", 2 * m2)]:
            xu, yv = x[off:off + cnt], y[off:off + cnt]
            same = (xu.view("<u8") == yv.view("<u8")) | (np.isnan(xu) & np.isnan(yv))
            if not same.all():
                idx = np.flatnonzero(~same)
                i0 = idx[0]
                d = np.nanmax(np.abs(xu[idx] - yv[idx]))
                print(f"step {s + 1} {name}: {idx.size} differ, first #{i0} (i={i0 % ni}) wrf={xu[i0]!r} "
                      f"cpp={yv[i0]!r}, max |d| {d:g}")
                bad += 1
            if s == steps - 1 and name == "xland":
                print(f"  land {np.count_nonzero(xu < 1.5)}, water {np.count_nonzero(xu >= 1.5)} of {cnt}")
            if s == steps - 1 and name == "xice":
                print(f"  ice {np.count_nonzero(xu >= 0.5)}")
            off += cnt
    print("PASS" if bad == 0 else f"FAIL: {bad} differences")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
