#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Inputs of the nwp_diagnostics column test (driver_nwp.F90 / driver_nwp.cpp): a real-data-like domain with
# geopotential heights from 0 to ~16 km (so the 2-5 km helicity layer exists), updrafts and downdrafts, graupel mixing
# ratios across the hail-size thresholds, map factors, diffusion metrics, NT time steps.
#   generate_inputs.py OUT --seed S --nx NX --ny NY --nz NZ --nt NT --mp MP --hist MIN --dt DT
# Layout (float64, Fortran order (i, j, k), i fastest): header h(16), then the 1-D arrays, the static 2-D / 3-D
# fields, then per step the dynamic fields (see the readers).
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--nx", type=int, default=24)
ap.add_argument("--ny", type=int, default=19)
ap.add_argument("--nz", type=int, default=33)
ap.add_argument("--nt", type=int, default=7)
ap.add_argument("--mp", type=int, default=6)
ap.add_argument("--hist", type=int, default=3)
ap.add_argument("--dt", type=float, default=60.0)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
nx, ny, nz, nt = a.nx, a.ny, a.nz, a.nt
g = 9.81
# eta levels: stretched, znw(1) = 1 .. znw(nz+1) = 0
s = np.linspace(0.0, 1.0, nz + 1)
znw = 1.0 - (0.6 * s + 0.4 * s ** 2.2)
znw[0], znw[-1] = 1.0, 0.0
znu = 0.5 * (znw[:-1] + znw[1:])
dnw = znw[1:] - znw[:-1]                     # nz
dn = np.zeros(nz + 1)                        # Fortran dn(k), k = 2..nz (C++ dn(k-1)); dn(1) = dn(nz+1) = 0
dn[1:nz] = znu[1:] - znu[:-1]
fnm = np.zeros(nz + 1); fnp = np.zeros(nz + 1)
fnm[1:nz] = 0.5 * dnw[1:] / dn[1:nz]
fnp[1:nz] = 0.5 * dnw[:-1] / dn[1:nz]
cof1 = (2. * dn[1] + dn[2]) / (dn[1] + dn[2]) * dnw[0] / dn[1]
cof2 = dn[1] / (dn[1] + dn[2]) * dnw[0] / dn[2]

cf1 = fnp[1] + cof1
cf2 = -cof1 - fnm[1] - cof2 + fnm[1]
cf3 = 1.0 - cf1 - cf2
dx = 3000.0 + 12000.0 * rng.random()
rdx, rdy = 1.0 / dx, 1.0 / dx
ii = np.arange(nx + 1)[:, None]; jj = np.arange(ny + 1)[None, :]
ht = (600.0 * np.exp(-((ii[:nx] - nx / 2) ** 2 + (jj[:, :ny] - ny / 3) ** 2) / 30.0) + 50 * rng.random((nx, ny)))
msfux = 1.0 + 0.05 * rng.random((nx + 1, ny))
msfvy = 1.0 + 0.05 * rng.random((nx, ny + 1))
# geopotential: heights from ht to ~16 km following eta, phb the base part
ztop = 16000.0
z = ht[:, :, None] + (ztop - ht[:, :, None]) * (1.0 - znw[None, None, :]) ** 0.9
phb = g * z * 0.97
ph0 = g * z * 0.03
zx = 0.02 * (rng.random((nx + 1, ny, nz + 1)) - 0.5)
zy = 0.02 * (rng.random((nx, ny + 1, nz + 1)) - 0.5)
rdzw = 1.0 / np.maximum(50.0, np.diff(z, axis=2) + 10 * rng.random((nx, ny, nz)))
h = np.zeros(16)
h[:12] = [nx, ny, nz, nt, a.mp, a.hist, a.dt, rdx, rdy, cf1, cf2, cf3]
with open(a.out, "wb") as f:
    f.write(h.astype("<f8").tobytes())
    for arr in (znw, dn, fnm, fnp, dnw):
        f.write(np.asarray(arr, "<f8").tobytes())
    for arr in (ht, msfux, msfvy, phb, zx, zy, rdzw):
        f.write(np.asfortranarray(arr).astype("<f8").tobytes(order="F"))
    for it in range(nt):
        # updraft cells: w > 0 in a band of columns (helicity needs w > 0 throughout 2-5 km), noise elsewhere
        cell = ((ii[:nx] + it) % 7 < 4)[:, :, None] & ((jj[:, :ny] % 5) < 3)[:, :, None]
        w = np.where(cell, 2.0 + 8.0 * rng.random((nx, ny, nz + 1)), 3.0 * (rng.random((nx, ny, nz + 1)) - 0.6))
        w[:, :, 0] = 0.0
        u = 10.0 + 15.0 * np.sin(0.3 * ii[:, :, None] + 0.2 * np.arange(nz)[None, None, :] + it) \
            + 2.0 * rng.random((nx + 1, ny, nz))
        v = -5.0 + 12.0 * np.cos(0.25 * jj[:, :, None] + 0.15 * np.arange(nz)[None, None, :] - it) \
            + 2.0 * rng.random((nx, ny + 1, nz))
        ph = ph0 + 30.0 * (rng.random((nx, ny, nz + 1)) - 0.5)
        ph[:, :, 0] = 0.0
        pz = 100000.0 * np.exp(-z / 7500.0)
        p8w = pz * (1.0 + 0.01 * (rng.random((nx, ny, nz + 1)) - 0.5))
        rho = 1.2 * np.exp(-0.5 * (z[:, :, :-1] + z[:, :, 1:]) / 8500.0) * (1 + 0.02 * rng.random((nx, ny, nz)))
        qg = 10.0 ** (-9.0 + 7.0 * rng.random((nx, ny, nz)))  # 1e-9 .. 1e-2 kg/kg
        qg[rng.random((nx, ny, nz)) < 0.3] = 0.0
        if a.mp not in (6, 8, 28):  # no graupel: WRF passes moist slot 1 (zeros) as QG_CURR
            qg[:] = 0.0
        refl = -30.0 + 90.0 * rng.random((nx, ny))
        u10 = 25.0 * (rng.random((nx, ny)) - 0.5)
        v10 = 25.0 * (rng.random((nx, ny)) - 0.5)
        for arr in (u, v, w, ph, p8w, rho, qg, refl, u10, v10):
            f.write(np.asfortranarray(arr).astype("<f8").tobytes(order="F"))
