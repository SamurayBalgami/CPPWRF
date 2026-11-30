#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Inputs of the Ferrier-Aligo column test (driver_fer.f90 / driver_fer.cpp): an ni x nj slab of nz levels of
plausible soundings (surface 700 ... 1030 hPa, top 50 hPa; surface 245 ... 305 K, a lapse rate to a 195 ... 215 K
tropopause, a few columns with a top below 180 K), relative humidities 30 ... 115 %, cloud water, rain and ice from
none through traces near EPSQ to heavy amounts (rain contents above RQR_DRmax, graupel / hail with rime factors to
60; --heavy 1: rain to 35 g/kg, ice to 25 g/kg; --supersat 1: relative humidities to 600 % at some points), and per-step forcing (cooling, moistening) added before each call.

Layout (little-endian): int32 ni, nj, nz, nsteps, gid; float64 dt; then float64 Fortran-order (ni, nz, nj) arrays
th, qv, qc, qr, qi, f_ice, f_rain, f_rimef, dz8w, rho, p, pii, dth, dqv; (ni, nj) rainnc, rainncv."""
import argparse
import struct

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    for a in ("ni", "nj", "nz", "steps", "gid", "seed"):
        ap.add_argument("--" + a, type=int, required=True)
    ap.add_argument("--dt", type=float, required=True)
    ap.add_argument("--heavy", type=int, default=0)
    ap.add_argument("--supersat", type=int, default=0)
    ap.add_argument("--out", required=True)
    o = ap.parse_args()
    rng = np.random.default_rng(o.seed)
    ni, nj, nz = o.ni, o.nj, o.nz
    sh = (nj, nz, ni)  # C order of a Fortran (ni, nz, nj) array
    psfc = rng.uniform(70000., 103000., (nj, 1, ni))
    ptop = 5000.
    eta = np.linspace(1.0, 0.0, nz + 1) ** 1.3
    pw = ptop + (psfc - ptop) * eta[None, :, None]          # w levels, bottom up
    p = 0.5 * (pw[:, :-1, :] + pw[:, 1:, :])
    z = -7500. * np.log(p / 101325.)
    tsfc = rng.uniform(245., 305., (nj, 1, ni))
    ttrop = rng.uniform(195., 215., (nj, 1, ni))
    cold = rng.random((nj, 1, ni)) < 0.1
    ttrop = np.where(cold, 172., ttrop)                      # a few columns reach below XMIN = 180 K
    t = np.maximum(tsfc - 0.0065 * (z - z[:, :1, :]), ttrop)
    t = t + rng.normal(0., 0.7, sh)
    es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
    qs = 0.622 * es / np.maximum(p - es, 1.)
    rh = rng.uniform(0.3, 1.15, sh)
    rh = np.where(rng.random(sh) < 0.35, rng.uniform(0.97, 1.05, sh), rh)
    if o.supersat:  # strong supersaturation (CONDENSE / DEPOSIT reach their iteration limit)
        rh = np.where(rng.random(sh) < 0.15, rng.uniform(1.5, 6.0, sh), rh)
    qv = np.minimum(rh * qs, 0.06 if o.supersat else 0.03)

    def amount(prob, lo, hi):
        a = np.where(rng.random(sh) < prob, 10.0 ** rng.uniform(np.log10(lo), np.log10(hi), sh), 0.0)
        tiny = rng.random(sh) < 0.03                         # values near EPSQ = 1e-12
        return np.where(tiny, rng.choice([0.5e-12, 1.0e-12, 1.0011e-12, 2e-12, 9e-12, 1.1e-11], sh), a)
    qc = amount(0.45, 1e-7, 3e-3)
    qr = amount(0.4, 1e-8, 3.5e-2 if o.heavy else 9e-3)  # heavy: rain contents above RQR_DRmax
    qi = amount(0.45, 1e-8, 2.5e-2 if o.heavy else 6e-3)  # heavy: graupel / hail contents above RQhail
    qc = np.where(rng.random(sh) < 0.05, -1e-9, qc)          # small negative values (advection undershoots)
    f_ice = rng.random(sh)
    f_rain = rng.random(sh)
    f_rimef = np.where(rng.random(sh) < 0.5, 1.0, 10.0 ** rng.uniform(0., np.log10(60.), sh))
    rho = p / (287.04 * t * (1. + 0.608 * qv))
    dz8w = (pw[:, :-1, :] - pw[:, 1:, :]) / (rho * 9.81)
    pii = (p / 1.e5) ** (287. / 1004.)
    th = t / pii
    dth = np.where(rng.random(sh) < 0.5, -rng.uniform(0., 0.8, sh), rng.uniform(0., 0.3, sh))
    dqv = np.where(rng.random(sh) < 0.4, rng.uniform(0., 3e-4, sh), 0.0)
    rainnc = rng.uniform(0., 20., (nj, ni))
    rainncv = rng.uniform(0., 1., (nj, ni))
    with open(o.out, "wb") as f:
        f.write(struct.pack("<5i", ni, nj, nz, o.steps, o.gid))
        f.write(struct.pack("<d", o.dt))
        for a in (th, qv, qc, qr, qi, f_ice, f_rain, f_rimef, dz8w, rho, p, pii, dth, dqv):
            f.write(np.ascontiguousarray(a, dtype="<f8").tobytes())
        for a in (rainnc, rainncv):
            f.write(np.ascontiguousarray(a, dtype="<f8").tobytes())


if __name__ == "__main__":
    main()
