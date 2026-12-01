# CPPWRF

[![Latest release](https://img.shields.io/github/v/release/Xassemblianist/CPPWRF)](https://github.com/Xassemblianist/CPPWRF/releases/latest)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24442751.svg)](https://doi.org/10.5281/zenodo.24442751)
[![Site](https://img.shields.io/badge/site-cppwrf.org-006477)](https://cppwrf.org)
[![Sponsor](https://img.shields.io/badge/sponsor-GitHub%20Sponsors-ea4aaa)](https://github.com/sponsors/Xassemblianist)

CPPWRF is a C++20 / CUDA port of the WRF-ARW v4.8.0 weather model: the dynamical core, the physics, static and moving
nests, `real.exe` and `ideal.exe`. One source tree builds for CPUs (OpenMP, MPI) and NVIDIA GPUs (CUDA), in FP64 or
FP32. It runs in an existing WRF run directory: it reads `namelist.input` and WRF's `wrfinput` / `wrfbdy` (or WPS's
`met_em`) files and writes WRF's `wrfout` and `wrfrst` files. An option that is not ported stops the run with a
message; it is never ignored silently.

![Steady-stepping speed-up of CPPWRF 1.6.1 on one RTX PRO 6000 Blackwell against GNU WRF v4.8.0 on 24 EPYC 9B45 cores, cases C1-C4](docs/img/speedup_v161.svg)

*CPPWRF 1.6.1 (`418e0e60`) on one NVIDIA RTX PRO 6000 Blackwell (Colab G4, nvcc 13.1.115, 4 host threads) against
GNU WRF v4.8.0 (gfortran 14.2, MPICH) on the same machine type's 24-core / 48-vCPU AMD EPYC 9B45, the fastest of eight
screened MPI and MPI + OpenMP layouts per case. Steady stepping, history off, medians of 5 timed runs. The WRF times
come from the v1.2.1 benchmark session on another VM of the same type and were not re-measured, so the ratios include
the variation between sessions. This is one GPU against a 24-core slice, not against a full two-socket node or
non-GNU compilers. Cases and protocol: [Performance](#performance), [tools/bench/PROTOCOL.md](tools/bench/PROTOCOL.md).*

## Verification at a glance

CPPWRF is checked against WRF itself: the same inputs go through WRF v4.8.0 and CPPWRF, and every compared value of
every variable and output time must match. "Bit-identical" below means tolerance 0 (signed zeros distinguished, NaN
matched with NaN) in the verified configurations of [docs/STATUS.md](docs/STATUS.md), against WRF v4.8.0 built with
gfortran 14.2 and glibc 2.41 and run as one process. WRF's own last bits change with the compiler, its flags and the
MPI layout.

| Build | Compared with | v1.7.0 results (`1884e3fa`) |
|---|---|---|
| CPU and CUDA FP64 | WRF real*8 (`-r8`, or `-r8 -fdefault-double-8` where noted) | bit-identical: CPU CI 40/40 jobs ([run 46543352972](https://github.com/Xassemblianist/cppwrf-data/actions/runs/46543352972)); 533/533 CUDA FP64 checks on a Colab G4 (RTX PRO 6000 Blackwell, sm_120, nvcc 13.1.115) |
| CPU and CUDA FP32 identity (default FP32) | WRF real*4 (default build) | bit-identical in the cases of [docs/FP32_IDENTITY.md](docs/FP32_IDENTITY.md): 95/95 CUDA FP32 identity checks on the same G4 |
| CUDA FP32 fast (opt-in, `-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) | WRF, by relative L2 error | 47/47 checks within their suite tolerances on the same G4 |

Each scheme is also tested alone: its C++ port and WRF's own compiled Fortran object run on the same column inputs
and must give the same bits (`ctest -L diff`). FP32 identity covers fewer configurations than FP64; options without a
WRF real*4 reference are refused in FP32 builds. Terms are explained in the [glossary](docs/GLOSSARY.md).

## Quick start

With Docker on x86-64 (add `--gpus all` and use the `latest-cuda` image on an NVIDIA GPU):

```bash
# 1. A three-hour demo forecast with a map, from GFS data (writes to ./out)
docker run --rm -v "$PWD/out:/out" ghcr.io/xassemblianist/cppwrf:latest-cpu quickstart

# 2. In your own WRF run directory: which namelist options are ported?
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" ghcr.io/xassemblianist/cppwrf:latest-cpu cppwrf-check namelist.input

# 3. Run the case there (wrfinput / wrfbdy, or met_em files) and write wrfout and rsl logs
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" ghcr.io/xassemblianist/cppwrf:latest-cpu
```

The images bundle WPS 4.6.0 and the WRF 4.8.0 physics tables. Copy linked inputs whose targets are outside the mounted
directory (`cp -L`), or mount a parent directory. The CUDA image is Ubuntu 24.04 (glibc 2.39): its FP32 builds do not
depend on that libm, but compare its FP64 results with a reference before relying on bit identity
([details](docs/QUICKSTART.md#docker-one-command)). Without Docker, `cppwrf-check namelist.input` and `cppwrf run` do
the same in an installed CPPWRF.

- **Install:** [docs/INSTALL.md](docs/INSTALL.md) (builds, `cmake --install`, release tarballs, containers, the
  self-test). Turkish: [docs/tr/KURULUM.md](docs/tr/KURULUM.md).
- **Quick start:** [docs/QUICKSTART.md](docs/QUICKSTART.md) goes from GFS through WPS, `cppwrf-realexe` and
  `cppwrf-wrf` to a map. Turkish: [docs/tr/HIZLI_BASLANGIC.md](docs/tr/HIZLI_BASLANGIC.md).
- **Migrating from WRF:** [docs/MIGRATING_FROM_WRF.md](docs/MIGRATING_FROM_WRF.md). `cppwrf-wrf` replaces `wrf.exe`
  and `cppwrf-realexe` replaces `real.exe` in a WRF run directory: the same file names, `rsl` logs and
  `SUCCESS COMPLETE WRF`. `cppwrf run` runs both and picks the GPU or the CPU build; `--dry-run` shows the plan.
- **Questions:** [docs/FAQ.md](docs/FAQ.md) and the [glossary](docs/GLOSSARY.md).
- **Python:** [docs/PYTHON.md](docs/PYTHON.md) (`pip install ./python`: namelists, runs, wrfout files with diagnostics).
- **Tools:** [docs/TOOLS.md](docs/TOOLS.md): `cppwrf-compare` compares two runs' output, `cppwrf-bench` measures
  this machine, `cppwrf-fit namelist.input` estimates a run's memory and time.
- **Post-processing:** [docs/POST.md](docs/POST.md): `cppwrf-post` writes forecaster fields (wrf-python's methods)
  as CF NetCDF and GRIB2. Turkish: [docs/tr/SON_ISLEM.md](docs/tr/SON_ISLEM.md).
- **Scoring against observations:** [docs/VERIFY_OBS.md](docs/VERIFY_OBS.md): `cppwrf-verify-obs` scores a run
  against METAR, ISD or your own station observations. Turkish: [docs/tr/GOZLEM_DOGRULAMA.md](docs/tr/GOZLEM_DOGRULAMA.md).

Version 1.7.0 ([release notes](docs/RELEASE_NOTES.md), [changelog](CHANGELOG.md#170-2026-12-01)). Concept DOI for
all versions: [10.5281/zenodo.24442751](https://doi.org/10.5281/zenodo.24442751); v1.7.0:
[10.5281/zenodo.24710145](https://doi.org/10.5281/zenodo.24710145).

## What is ported

| Area | WRF options |
|---|---|
| Dynamics | RK3 split-explicit, adaptive time step, hybrid coordinate, map projections (Lambert, Mercator, polar), terrain; specified, open, periodic and symmetric boundaries; damping, 5th/6th-order, monotonic and WENO advection, positive-definite moisture |
| Diffusion | diff_opt 1 and 2; km_opt 1-4 (constant K, Smagorinsky, 1.5-order TKE); 6th-order diffusion |
| Microphysics | Kessler, Purdue Lin, WSM3, WSM5, WSM6, WDM5, WDM6, Thompson, aerosol-aware Thompson (`mp_physics = 28`), Morrison two-moment, P3 (one ice category), NSSL 2-moment with hail (18 / 17); Ferrier-Aligo (5) and Goddard 4-ice (7) in FP64 on one domain; radar reflectivity |
| Cumulus | Kain-Fritsch, multi-scale Kain-Fritsch, Betts-Miller-Janjic, Grell-Freitas-Li, Grell-3D ensemble, Tiedtke, New Tiedtke |
| PBL and surface layer | YSU, MYJ, ACM2, MYNN-EDMF with most of its options, BouLac, QNSE with the EDKF mass flux; revised MM5, Eta, Pleim-Xiu, MYNN and QNSE surface layers; gravity wave drag |
| Land surface | 5-layer slab, Noah, Noah-MP (its options without extra input fields), RUC; Pleim-Xiu LSM (FP64, one domain); single-layer urban canopy model; CLM lake model with Noah or Noah-MP (one domain or two-way nests in FP64 and FP32; FP32 lake on nests: Noah only); the lake model and the UCM not on moving nests; fractional sea ice, SST update |
| Radiation | RRTMG LW and SW, RRTM LW, Dudhia SW, cumulus clouds in radiation, McICA |
| Nesting and nudging | one-way and two-way nests with feedback and smoothing (the schemes verified on nests, in FP64 and FP32, are listed in [docs/STATUS.md](docs/STATUS.md)); prescribed moves and vortex following of a nest of domain 1; grid (analysis) nudging; spectral nudging in FP32; observation nudging (Lambert conformal grids) |
| Pre-processing | `cppwrf_real` (real.exe from WPS met_em files, for no LSM, slab, Noah and Noah-MP; RUC, Pleim-Xiu, lake and urban inputs come from WRF's `real.exe`) and WRF's ideal.exe cases |
| Diagnostics and I/O | buckets, precipitation windows, output_diagnostics (auxhist3), nwp_diagnostics, pressure and height diagnostics (auxhist23 and auxhist22), tslist time series and profiles, WRF NetCDF wrfout / wrfrst, iofields |

WRF's `namelist.input` works as is: `tools/wrf2cppwrf.py` translates it, including `physics_suite`. An option
without a port is reported as an error and never silently ignored. MPI runs give WRF's bits in every tested layout
on one machine: up to 48 CPU ranks, and CUDA FP64 and FP32 identity on two GPUs (Kaggle, 2 x Tesla T4: 1.87 - 2.00x
one T4's steady-stepping speed on 1.9 M and 4.3 M cell domains, history off, [docs/MPI.md](docs/MPI.md#62-speed-one-t4-against-two)).
Runs across several nodes, more than two GPUs and GPU-aware MPI use the same code but have not been tested yet.

Not ported, among others: WRF-Chem, WRF-Hydro, WRF-Fire, WRFDA, stochastic physics (`sppt`, `skebs`, `spp`), the
multilayer urban models (BEP, BEP+BEM), `ndown.exe`, vertical nest refinement and I/O forms other than NetCDF. Several
ported options are limited to certain combinations (for example moving nests, the adaptive time step and spectral or
observation nudging). `cppwrf-check namelist.input` checks a given case; the full lists are in
[docs/STATUS.md](docs/STATUS.md#not-yet-implemented) and [docs/USER_GUIDE.md](docs/USER_GUIDE.md#rejected-options-and-why).

Version 1.7.0 adds the Ferrier-Aligo (`mp_physics = 5`) and Goddard 4-ice (`mp_physics = 7`) microphysics and the
Pleim-Xiu LSM (`sf_surface_physics = 7`) in FP64, FP32 identity for RUC, NSSL and P3 and for two-way nests with Lin,
WDM5/6, aerosol-aware Thompson, Noah-MP, RUC, NSSL and P3, and two-GPU runs verified at v1.7. See the
[changelog](CHANGELOG.md#170-2026-12-01) for restrictions and case results.

## How it is verified

- **Column and kernel tests** (`tests/phys`, `tests/dyn`, `tests/nest`): each scheme runs on the same inputs in
  C++ and in WRF's own compiled Fortran objects, and the outputs must be bit-identical.
- **Model runs and restart checks** (`tests/verify/wrf_suite.py`) cover real-data cases, idealized cases, nests
  and restarts. Most run for 3 steps to 1 h; 24 h and 72 h forecasts run separately (`--slow`). The release results
  and reference builds are in [STATUS.md](docs/STATUS.md). The exact suite comparisons use tolerance 0. Historical
  Straka RMS tests and fast CUDA FP32 use their own tolerances.
- **WRF output files:** The file checks compare values, attributes and metadata, including runs resumed from WRF restart files.

To be bit-identical, the port must repeat WRF's arithmetic exactly. That means the order of every sum, the
constants gfortran folds, the halo schedule, and the glibc vector math (libmvec) that gfortran calls. On the
GPU, CPPWRF runs a device port of the same glibc functions and turns FMA contraction off. The CPU result is
the same on Intel and AMD processors (`CPPWRF_PORTABLE_LIBMVEC`). On x86-64 the FP32 builds carry glibc 2.41's
float functions in the executable, so their result does not depend on the host's glibc version.

## Performance

All timings are steady stepping (the time steps after start-up) with history output off, on one Google Colab G4
runtime: an AMD EPYC 9B45 slice of 24 cores / 48 vCPUs and one NVIDIA RTX PRO 6000 Blackwell. WRF v4.8.0 is GNU
(gfortran 14.2, MPICH) at the fastest of eight screened MPI or MPI + OpenMP layouts per case, with the stock flags
(`-O2 -ftree-vectorize -funroll-loops`) or, as "tuned", real*4 with `-O3 -march=native -funroll-loops`. Intel, AMD and
NVIDIA Fortran compilers, a tuned real*8 build, WRF's I/O quilting and parallel NetCDF were not measured. The cases
(protocol: [tools/bench/PROTOCOL.md](tools/bench/PROTOCOL.md)):

- **C1:** 119 x 89 x 44 at 15 km (0.47 M cells), WSM6, Kain-Fritsch, YSU, revised MM5 surface layer, Noah, RRTMG
  with radiation every 15 min, 24 h.
- **C2:** the same physics on 359 x 269 x 44 at 15 km (4.25 M cells), 6 h in daylight.
- **C3:** C1 with Morrison two-moment microphysics and radiation every minute, 6 h.
- **C4:** C1 with a two-way 5 km nest (120 x 90 x 44) and radiation every minute, 6 h.

**CPPWRF 1.6.1** (`418e0e60`, nvcc 13.1.115, 4 host threads, median ms per step of 5 timed runs), divided into the
WRF medians of the v1.2.1 session (WRF not re-run; another VM of the same type):

| Case | CUDA FP32 identity, ms/step | vs WRF real*4 | vs tuned WRF real*4 | CUDA FP64, ms/step | vs WRF real*8 |
|---|---|---|---|---|---|
| C1 | 7.7 | 6.04x | 5.31x | 25.2 | 2.89x |
| C2 | 42.8 | 11.18x | 9.99x | 150.4 | 5.60x |
| C3 | 25.9 | 7.60x | 5.85x | 80.2 | 3.01x |
| C4 | 51.9 | 9.66x | 7.75x | 154.4 | 4.56x |

**The v1.3.0 paper benchmark** (`9f9bb77`) measured WRF and CPPWRF in the same session. Seconds of steady stepping per
simulated hour (unrounded `step_s` medians of its `runs.csv` and `summary.json`; speed-ups against WRF real*4 for FP32
and WRF real*8 for FP64):

| Case | WRF real*4 | WRF real*8 | CPPWRF GPU FP32 (fast) | CPPWRF GPU FP64 | CPPWRF CPU FP64 |
|---|---|---|---|---|---|
| C1 | 2.90 | 4.36 | 0.46 (6.33x) | 1.54 (2.83x) | 5.49 |
| C2 | 28.60 | 50.38 | 2.78 (10.28x) | 9.16 (5.50x) | 49.83 |
| C3 | 11.77 | 14.43 | 1.61 (7.31x) | 5.00 (2.89x) | 11.99 |
| C4 | 30.00 | 39.63 | 3.32 (9.05x) | 9.78 (4.05x) | 36.05 |

GPU FP32 identity ran 5.36x to 10.07x faster than WRF real*4 there, and took 2.1 to 18.0 % longer than fast FP32
(identity time / fast time - 1). CPPWRF's CPU FP64 build runs at about WRF real*8's speed (0.79x to 1.20x in this
table); the speed-up comes from the GPU. These are one GPU against a 24-core slice, not against a full two-socket node.
Peak GPU memory, history output and NetCDF-4 compression are covered in [docs/FAQ.md](docs/FAQ.md#how-big-a-domain-fits)
and [docs/PERF.md](docs/PERF.md).

## Build

```bash
# CPU, FP64 (compared with WRF real*8)
cmake -S . -B build-cpu -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=ON
cmake --build build-cpu -j "$(nproc)"

# NVIDIA GPU, FP32 identity (compared with WRF real*4); -DCPPWRF_DOUBLE=ON for FP64
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF
cmake --build build -j "$(nproc)"
```

You need a C and a C++20 compiler (GNU on x86-64 Linux is the verified toolchain), CMake 3.24 or later, OpenMP,
NetCDF-C and zlib development headers; HDF5 C headers for parallel NetCDF-4 compression; for GPU builds CUDA 12.1 or
later and an NVIDIA GPU of compute capability 7.0 or later. The Python tools use `numpy` and `netCDF4`. An AMD HIP /
ROCm build compiles (`-DCPPWRF_ENABLE_HIP=ON`, [docs/HIP.md](docs/HIP.md)) but has not been run on AMD GPUs; ARM64
hosts are not verified. The other builds (CPU FP32, fast GPU FP32, MPI), `cmake --install` and the self-test are in
[docs/INSTALL.md](docs/INSTALL.md). `ctest --test-dir build-cpu -L unit --output-on-failure` runs the unit tests.

## Run

In a WRF run directory, use `cppwrf run` as shown above. To use a specific source build, pass its absolute path
with `cppwrf-run --exe`. The low-level interface translates `namelist.input` with `tools/wrf2cppwrf.py` and
starts the model with `cppwrf run.ini`. See [USER_GUIDE.md](docs/USER_GUIDE.md) for that workflow.

## Documentation

- [docs/USER_GUIDE.md](docs/USER_GUIDE.md): building, the way from WPS to wrfout, the translator, every supported
  and rejected option, nests, GPU runs, restarts, output streams, configuration keys
- [CHANGELOG.md](CHANGELOG.md), [docs/RELEASE_NOTES.md](docs/RELEASE_NOTES.md): versions and the verified scope of
  each release
- [docs/STATUS.md](docs/STATUS.md): what is ported, how it is verified, every case and result
- [docs/PERF.md](docs/PERF.md): the benchmark against WRF, the GPU profile and the performance roadmap
- [docs/FP32_IDENTITY.md](docs/FP32_IDENTITY.md): verified FP32 cases and the reference builds
- [docs/FP32_ACCURACY.md](docs/FP32_ACCURACY.md): how close the fast GPU FP32 build is to WRF real*8, against stock
  WRF real*4
- [docs/PHYSICS_SUITE.md](docs/PHYSICS_SUITE.md), [docs/PHYSICS_DRIVER.md](docs/PHYSICS_DRIVER.md),
  [docs/PHYSICS_INTERFACE.md](docs/PHYSICS_INTERFACE.md): the physics port
- [docs/NESTING.md](docs/NESTING.md), [docs/NEST_NUMERICS.md](docs/NEST_NUMERICS.md): nesting
- [docs/REAL.md](docs/REAL.md): `cppwrf_real`
- [docs/MPI.md](docs/MPI.md): MPI runs, tiles and two GPUs; [docs/HIP.md](docs/HIP.md): the AMD HIP build (compiles,
  not run on AMD GPUs)
- [docs/FAQ.md](docs/FAQ.md) and [docs/GLOSSARY.md](docs/GLOSSARY.md)

## Contributing

Bug reports, questions and requests for WRF options go to the issue tracker, with its templates. See
[CONTRIBUTING.md](CONTRIBUTING.md) for how changes are tested, [SECURITY.md](SECURITY.md) for reporting security
problems, and the [Code of Conduct](CODE_OF_CONDUCT.md).

## License

Copyright (C) 2026 Ömer Kaan Yılmaz. CPPWRF's own code and ports of public-domain WRF modules are licensed
under [GPL-3.0-or-later](LICENSE). The ports of AER RRTMG/RRTM and UCAR Noah-MP keep their upstream terms, as in WRF:
copies that contain them may be used, changed and passed on free of charge but not sold (GPLv3 section 7 additional
permission). See the WRF, FFTPACK5, wrf-python, glibc and CORE-MATH notices in [NOTICE.md](NOTICE.md) and
[docs/LICENSING.md](docs/LICENSING.md).

WRF is developed by NCAR/MMM and its partners. CPPWRF is an independent port by Ömer Kaan Yılmaz (Türkiye),
developed with help from AI coding assistants, and is not affiliated with or endorsed by NCAR or UCAR. Contact:
[omer@cppwrf.org](mailto:omer@cppwrf.org).
