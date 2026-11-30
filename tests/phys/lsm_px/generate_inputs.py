#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Slabs for the Pleim-Xiu LSM column test (ni x nj points): land, water, coastal points with water fractions around
VEGELAND's thresholds (0.1, 0.5, 1.0), sea ice (XICE >= 0.5) and water colder than 270 K (the ice branch, which reads
the soil parameter of the previous land point), wetlands, crops (the VEGFRAC adjustment), snow, frozen and warm soil,
soil below the wilting point, day and night, stable, neutral and unstable surface layers, rain on the canopy, the
NLCD40 impervious and canopy fractions. The first point is land (a frozen water point before any land point reads an
undefined value in WRF)."""
import argparse
import struct

import numpy as np

F2 = ("psfc gsw glw rainbl emiss xland xice albedo snoalb mavail t2 q2 qsfc psih vegfra vegf_px ra rs lai imperv "
      "canfra hfx qfx lh tsk sst znt canwat grdflx shdmin shdmax snowc pblh rmol ust capg snow snowh isltyp").split()
KWAT = {20: 17, 21: 17, 61: 17, 24: 16, 28: 16, 40: 17, 50: 1}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ni", type=int, default=23)
    ap.add_argument("--nj", type=int, default=17)
    ap.add_argument("--nlcat", type=int, default=21)
    ap.add_argument("--dt", type=float, default=60.0)
    ap.add_argument("--dtbl", type=float, default=0.0, help="0: dt")
    ap.add_argument("--steps", type=int, default=3)
    ap.add_argument("--it0", type=int, default=1)
    ap.add_argument("--smois-init", type=int, default=1)
    ap.add_argument("--modis-veg", type=int, default=0)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    ni, nj, nl, ns = a.ni, a.nj, a.nlcat, 16
    kw = KWAT[nl] - 1
    sh = (nj, ni)  # C order (j, i) = Fortran (i, j)
    u = lambda lo, hi: rng.uniform(lo, hi, sh)
    # land-use fractions: a dominant category and a few others; the water fraction by point type
    lu = rng.random((nj, nl, ni)) ** 6
    if nl == 61:  # MODIS with the 11 LCZ urban classes: categories 22-50 are unassigned (no values in the tables)
        lu[:, 21:50, :] = 0.0
    typ = rng.choice(6, size=sh, p=[0.45, 0.12, 0.13, 0.1, 0.1, 0.1])  # land, water, 5-10 %, 10-50 %, 50-99 %, wet
    typ[0, 0] = 0
    fw = np.select([typ == 0, typ == 1, typ == 2, typ == 3, typ == 4], [0.0, 1.0, u(0.0, 0.1), u(0.1, 0.5),
                                                                       u(0.5, 0.99)], 0.0)
    fw[typ == 3] = np.where(rng.random(sh)[typ == 3] < 0.2, 0.5, fw[typ == 3])  # exactly 0.5
    lu[:, kw, :] = 0.0
    land = lu.sum(axis=1)
    lu = lu / land[:, None, :] * (1.0 - fw)[:, None, :]
    lu[:, kw, :] = fw
    # crops / wetlands of each set
    crop = {20: [11, 13], 21: [11, 13], 61: [11, 13], 24: [1, 2, 3, 4, 5], 28: [1, 2, 3, 4, 5], 40: [11, 13, 37],
            50: [19, 42, 44]}[nl]
    for c in crop:
        lu[:, c, :] += 0.2 * (typ == 0) * (rng.random(sh) < 0.4)
    lu /= lu.sum(axis=1)[:, None, :]
    # soil categories: one dominant, mixtures, and no soil (TFRACBOT <= 0.001)
    sc = rng.random((nj, ns, ni)) ** 8
    sc /= sc.sum(axis=1)[:, None, :]
    sc[:, :, :] = np.where(rng.random(sh)[:, None, :] < 0.08, 0.0, sc)
    soilt = rng.uniform(255.0, 305.0, (nj, 2, ni))
    soilt[:, 1, :] = np.where(rng.random(sh) < 0.3, u(285.0, 295.0), soilt[:, 1, :])
    smois = rng.uniform(0.02, 0.48, (nj, 2, ni))
    f = {}
    f["psfc"] = u(70000.0, 102500.0)
    night = rng.random(sh) < 0.25
    f["gsw"] = np.where(night, 0.0, u(0.0, 850.0))
    f["glw"] = u(220.0, 430.0)
    f["rainbl"] = np.where(rng.random(sh) < 0.4, u(0.0, 6.0), 0.0)
    f["emiss"] = u(0.88, 0.99)
    f["xland"] = np.where(fw >= 0.5, 2.0, 1.0)
    f["xice"] = np.where((fw >= 0.5) & (rng.random(sh) < 0.25), u(0.5, 1.0), 0.0)
    f["xice"] = np.where((fw < 0.5) & (rng.random(sh) < 0.04), 1.0, f["xice"])  # land points with sea ice
    f["albedo"] = u(0.08, 0.35)
    f["snoalb"] = u(0.3, 0.8)
    f["mavail"] = u(0.0, 1.0)
    f["t2"] = u(260.0, 305.0)
    f["q2"] = u(0.001, 0.015)
    f["qsfc"] = u(0.001, 0.02)
    f["psih"] = u(-1.0, 2.0)
    f["vegfra"] = u(0.0, 100.0)
    f["vegf_px"] = u(0.0, 1.0)
    f["ra"] = u(5.0, 200.0)
    f["rs"] = u(50.0, 500.0)
    f["lai"] = np.where(rng.random(sh) < 0.1, 0.0, u(0.0, 6.0))
    f["imperv"] = np.where(rng.random(sh) < 0.5, u(0.0, 90.0), 0.0)
    f["canfra"] = np.where(rng.random(sh) < 0.5, u(0.0, 95.0), 0.0)
    f["hfx"] = u(-50.0, 300.0)
    f["qfx"] = u(-1e-5, 2e-4)
    f["lh"] = f["qfx"] * 2.5e6
    f["tsk"] = soilt[:, 0, :]
    f["sst"] = np.where(rng.random(sh) < 0.2, u(262.0, 270.0), u(270.5, 302.0))
    f["znt"] = u(0.0001, 1.0)
    f["canwat"] = np.where(rng.random(sh) < 0.5, u(0.0, 0.6), 0.0)
    f["grdflx"] = u(-50.0, 100.0)
    f["shdmax"] = np.where(rng.random(sh) < 0.1, 0.0, u(10.0, 99.0))
    f["shdmin"] = np.minimum(f["shdmax"], u(0.0, 40.0))
    f["vegfra"] = np.where(rng.random(sh) < 0.1, f["shdmax"] * 1.2, f["vegfra"])  # VSEAS > 1
    f["snowc"] = 0.0 * f["psfc"]
    f["pblh"] = u(20.0, 3000.0)
    f["rmol"] = np.select([rng.random(sh) < 0.1, rng.random(sh) < 0.5], [0.0 * f["psfc"], u(-0.2, -1e-4)],
                          u(1e-4, 0.2))
    f["ust"] = u(0.001, 1.0)
    f["capg"] = u(1e5, 3e6)
    f["snow"] = np.where(rng.random(sh) < 0.2, u(0.0, 120.0), 0.0)
    f["snowh"] = f["snow"] * 0.005
    f["isltyp"] = rng.integers(1, 17, sh).astype(float)
    dz = np.stack([u(20.0, 60.0), u(25.0, 70.0)], axis=1)
    t3 = np.stack([u(250.0, 310.0), u(248.0, 308.0)], axis=1)
    qv = np.stack([u(1e-4, 0.02), u(1e-4, 0.02)], axis=1)
    pp = f["psfc"] - 600.0
    th = t3 * ((1e5 / pp) ** 0.285)[:, None, :]
    rho = (pp / (287.0 * t3[:, 0, :]))[:, None, :] * np.ones((1, 2, 1))
    dtbl = a.dtbl if a.dtbl > 0 else a.dt
    with open(a.out, "wb") as o:
        o.write(struct.pack("<8i", ni, nj, nl, ns, a.steps, a.it0, a.smois_init, a.modis_veg))
        o.write(struct.pack("<4d", a.dt, dtbl, 0.01, 0.99))
        for v in (dz, qv, t3, th, rho, smois, soilt, lu, sc):
            o.write(np.ascontiguousarray(v, dtype="<f8").tobytes())
        for n in F2:
            o.write(np.ascontiguousarray(f[n], dtype="<f8").tobytes())


if __name__ == "__main__":
    main()
