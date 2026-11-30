#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Inputs of the Goddard 4-ice column test (driver_god.f90 / driver_god.cpp): a slab of plausible soundings (surface
700 ... 1030 hPa, top 50 hPa; surface 250 ... 308 K, a lapse rate to a 195 ... 215 K tropopause), relative humidities
30 ... 115 %, cloud water, rain, cloud ice, snow, graupel and hail from none through traces near cmin = 1e-20 to heavy
amounts (--heavy 1: rain, graupel and hail to 30 g/kg; --warm 1: some columns above -5 C to the top), vertical velocities -4 ... 20 m/s, land and water points
(XLAND 1 / 2), and per-step forcing (cooling, moistening) added before each call. The memory i range is ni + 2 points,
the tile its..ite = 2..ni+1 (the chunks of 16 start at the tile's first column).

Layout (little-endian): int32 ni, nj, nz, nsteps, it0, radar; float64 dt, dx; then float64 Fortran-order
(ni+2, nz+1, nj) arrays th, qv, qc, qr, qi, qs, qg, qh, rho, pii, p, z, dz8w, w, dth, dqv, acphysc, acphyse, acphysd,
acphyss, acphysm, acphysf; (ni+2, nj) ht, xland, rainnc, snownc, graupelnc, hailnc."""
import argparse
import struct

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    for a in ("ni", "nj", "nz", "steps", "seed", "it0", "radar"):
        ap.add_argument("--" + a, type=int, required=True)
    ap.add_argument("--dt", type=float, required=True)
    ap.add_argument("--dx", type=float, required=True)
    ap.add_argument("--heavy", type=int, default=0)
    ap.add_argument("--warm", type=int, default=0)
    ap.add_argument("--out", required=True)
    o = ap.parse_args()
    rng = np.random.default_rng(o.seed)
    ni, nj, nz = o.ni + 2, o.nj, o.nz
    sh = (nj, nz, ni)  # C order of a Fortran (ni, nz, nj) array (mass levels)
    psfc = rng.uniform(70000., 103000., (nj, 1, ni))
    ptop = 5000.
    eta = np.linspace(1.0, 0.0, nz + 1) ** 1.3
    pw = ptop + (psfc - ptop) * eta[None, :, None]  # w levels, bottom up
    p = 0.5 * (pw[:, :-1, :] + pw[:, 1:, :])
    tsfc = rng.uniform(250., 308., (nj, 1, ni))
    ttrop = rng.uniform(195., 215., (nj, 1, ni))
    if o.warm:  # columns above -5 C to the top (sgmap's qg / qh of the level above, up to kte - 3)
        ttrop = np.where(rng.random((nj, 1, ni)) < 0.15, rng.uniform(269., 285., (nj, 1, ni)), ttrop)
    zp = -7500. * np.log(p / 101325.)
    t = np.maximum(tsfc - 0.0065 * (zp - zp[:, :1, :]), ttrop)
    t = t + rng.normal(0., 0.7, sh)
    es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
    qsat = 0.622 * es / np.maximum(p - es, 1.)
    rh = rng.uniform(0.3, 1.15, sh)
    rh = np.where(rng.random(sh) < 0.35, rng.uniform(0.97, 1.05, sh), rh)
    qv = np.minimum(rh * qsat, 0.03)

    def amount(prob, lo, hi):
        a = np.where(rng.random(sh) < prob, 10.0 ** rng.uniform(np.log10(lo), np.log10(hi), sh), 0.0)
        tiny = rng.random(sh) < 0.03  # values near cmin = 1e-20 and the thresholds
        return np.where(tiny, rng.choice([0.5e-20, 1.0e-20, 1.1e-20, 1e-12, 1e-6, 1e-5, 1e-4, 1.0001e-4], sh), a)
    hv = 3e-2 if o.heavy else 8e-3
    qc = amount(0.45, 1e-7, 3e-3)
    qr = amount(0.4, 1e-8, hv)
    qi = amount(0.4, 1e-8, 3e-3)
    qs = amount(0.4, 1e-8, 6e-3)
    qg = amount(0.35, 1e-8, hv)
    qh = amount(0.3, 1e-8, hv)
    qc = np.where(rng.random(sh) < 0.03, -1e-9, qc)  # small negative values (advection undershoots)
    rho = p / (287.04 * t * (1. + 0.608 * qv))
    dz8w = (pw[:, :-1, :] - pw[:, 1:, :]) / (rho * 9.81)
    ht = rng.uniform(0., 1500., (nj, ni))
    zw = ht[:, None, :] + np.concatenate([np.zeros((nj, 1, ni)), np.cumsum(dz8w, axis=1)], axis=1)
    z = 0.5 * (zw[:, :-1, :] + zw[:, 1:, :])
    pii = (p / 1.e5) ** (287. / 1004.)
    th = t / pii
    w = rng.uniform(-4., 20., (nj, nz + 1, ni)) * (rng.random((nj, nz + 1, ni)) < 0.8)
    w = np.where(rng.random(w.shape) < 0.1, rng.uniform(-0.05, 0.05, w.shape), w)
    dth = np.where(rng.random(sh) < 0.5, -rng.uniform(0., 0.8, sh), rng.uniform(0., 0.3, sh))
    dqv = np.where(rng.random(sh) < 0.4, rng.uniform(0., 3e-4, sh), 0.0)
    acph = [rng.uniform(-2., 2., sh) for _ in range(6)]
    xland = np.where(rng.random((nj, ni)) < 0.5, 1.0, 2.0)
    pr = [rng.uniform(0., 20., (nj, ni)) for _ in range(4)]

    def pad(a):  # (nj, nz, ni) -> (nj, nz + 1, ni): the top memory level kme
        return np.concatenate([a, a[:, -1:, :]], axis=1)
    with open(o.out, "wb") as f:
        f.write(struct.pack("<6i", o.ni, nj, nz, o.steps, o.it0, o.radar))
        f.write(struct.pack("<2d", o.dt, o.dx))
        for a in [th, qv, qc, qr, qi, qs, qg, qh, rho, pii, p, z, dz8w]:
            f.write(np.ascontiguousarray(pad(a), dtype="<f8").tobytes())
        f.write(np.ascontiguousarray(w, dtype="<f8").tobytes())
        for a in [dth, dqv] + acph:
            f.write(np.ascontiguousarray(pad(a), dtype="<f8").tobytes())
        for a in [ht, xland] + pr:
            f.write(np.ascontiguousarray(a, dtype="<f8").tobytes())


if __name__ == "__main__":
    main()
