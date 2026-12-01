# CPPWRF

Version 1.7.0 ([release notes](docs/RELEASE_NOTES.md)). The Zenodo concept DOI for all versions is
[doi:10.5281/zenodo.24442751](https://doi.org/10.5281/zenodo.24442751). The v1.7.0 DOI is
[doi:10.5281/zenodo.24710145](https://doi.org/10.5281/zenodo.24710145). Project site:
[cppwrf.org](https://cppwrf.org).

CPPWRF is a C++20 / CUDA port of the WRF-ARW v4.8.0 model: the dynamical core, the physics, static and moving nests,
`real.exe` and `ideal.exe`. One source tree builds for the CPU (OpenMP) and for NVIDIA GPUs (CUDA), in FP64
or FP32. It reads WRF's `wrfinput` / `wrfbdy` files and writes WRF's `wrfout` and `wrfrst` files.

The port follows WRF statement by statement. The verification suite compares every variable and output time
within its tested cases.

- **CPU and CUDA FP64** match WRF v4.8.0 real*8 (gfortran 14.2, glibc 2.41, one process, `-r8` or `-r8 -fdefault-double-8` as noted)
  at tolerance 0 in verified configurations. For v1.7.0 at `1884e3fa`, CPU CI passed 40/40 jobs
  ([run 46543352972](https://github.com/Xassemblianist/cppwrf-data/actions/runs/46543352972)). Colab G4 at `1884e3fa`
  (RTX PRO 6000 Blackwell, sm_120, nvcc 13.1.115) passed 533/533 CUDA FP64 checks (509 cases and 24 restart
  checks). The v1.6.0 run at `8e8b1fc` also passed 446 CUDA FP64 checks on two Tesla T4 GPUs (sm_75, CUDA 13.0.88).
- **CPU and CUDA FP32 identity** match WRF v4.8.0 default real*4 (gfortran 14.2, glibc 2.41, one process) at tolerance 0
  in the configurations in [FP32_IDENTITY.md](docs/FP32_IDENTITY.md). The same v1.7.0 G4 run passed 95/95 CUDA
  FP32 identity checks. The CUDA FP32 build defaults to identity mode (`CPPWRF_CUDA_FP32_IDENTITY=ON`).
- **Fast CUDA FP32** is opt-in (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`, FMA contraction and CUDA math). It is
  compared with WRF by relative L2 error. The same v1.7.0 G4 run passed 47/47 fast CUDA FP32 checks at their
  suite tolerances. In the v1.3.0 paper benchmark (`9f9bb77`, Colab G4 RTX PRO 6000 Blackwell, history off), identity takes 2.1 to
  18.0 % longer in steady stepping than fast mode (identity time / fast time - 1).

The details are in [docs/STATUS.md](docs/STATUS.md).

## Install, quick start, migrating from WRF

**Try it on your own WRF case.** In a WRF run directory (`namelist.input` with `wrfinput_d0N` / `wrfbdy_d01`, or only
metgrid.exe's `met_em` files), one command runs it and writes WRF's `wrfout` files and `rsl` logs there:

```bash
cppwrf run                       # installed CPPWRF
# From a source checkout: /path/to/CPPWRF/tools/cppwrf-run --exe /path/to/CPPWRF/build-cpu/cppwrf
docker run --rm -u $(id -u):$(id -g) -v "$PWD:/work" ghcr.io/xassemblianist/cppwrf:latest-cpu
docker run --rm --gpus all -u $(id -u):$(id -g) -v "$PWD:/work" ghcr.io/xassemblianist/cppwrf:latest-cuda
```

For your own real-data case, copy or link the WRF v4.8.0 physics tables into the case directory. The Docker quick
start stages its bundled tables automatically. With only the current directory mounted, copy any linked inputs
whose targets are outside it (`cp -L`), or mount a parent directory that includes the targets.

`cppwrf run` invokes `cppwrf-realexe` if model inputs are missing and the `met_em` files are present. Use WRF's
`real.exe` for configurations outside the [supported initialization options](docs/REAL.md#not-covered).
`--dry-run` shows the plan. Pass `--mode` to select precision explicitly, for example FP32 for spectral nudging
or FP64 for pressure and height diagnostics. If switching precision after CPPWRF generated the inputs, use
`--real always` to regenerate them. See [Migrating from WRF](docs/MIGRATING_FROM_WRF.md).

- **Docker:** [Run a GFS forecast and generate a map in one command](docs/QUICKSTART.md#docker-one-command) with the CPU or CUDA image.
- **Install:** [docs/INSTALL.md](docs/INSTALL.md) (builds, `cmake --install`, release tarballs, containers, the
  self-test). Turkish: [docs/tr/KURULUM.md](docs/tr/KURULUM.md).
- **Quick start:** [docs/QUICKSTART.md](docs/QUICKSTART.md) goes from GFS through WPS, `cppwrf-realexe` and
  `cppwrf-wrf` to a map. Turkish: [docs/tr/HIZLI_BASLANGIC.md](docs/tr/HIZLI_BASLANGIC.md).
- **Migrating from WRF:** [docs/MIGRATING_FROM_WRF.md](docs/MIGRATING_FROM_WRF.md) and [docs/FAQ.md](docs/FAQ.md).
  In a WRF run directory, `cppwrf-wrf` replaces `wrf.exe` and `cppwrf-realexe` replaces `real.exe`: the same file
  names, `rsl` logs and `SUCCESS COMPLETE WRF`. `cppwrf-check namelist.input` says which options are ported.
- **Python:** [docs/PYTHON.md](docs/PYTHON.md) covers `pip install ./python`: namelists, runs and wrfout files with
  diagnostics.
- **Tools:** [docs/TOOLS.md](docs/TOOLS.md): `cppwrf-compare` compares two runs' output, `cppwrf-bench` measures
  this machine, and `cppwrf-fit namelist.input` estimates a run's memory and time.
- **Post-processing:** [docs/POST.md](docs/POST.md): `cppwrf-post` writes forecaster fields (wrf-python's methods)
  as CF NetCDF and GRIB2. Turkish: [docs/tr/SON_ISLEM.md](docs/tr/SON_ISLEM.md).
- **Verification:** [docs/VERIFY_OBS.md](docs/VERIFY_OBS.md): `cppwrf-verify-obs` scores a run against METAR, ISD
  or your own station observations. Turkish: [docs/tr/GOZLEM_DOGRULAMA.md](docs/tr/GOZLEM_DOGRULAMA.md).

## What is ported

| Area | WRF options |
|---|---|
| Dynamics | RK3 split-explicit, adaptive time step, hybrid coordinate, map projections (Lambert, Mercator, polar), terrain; specified, open, periodic and symmetric boundaries; damping, 5th/6th-order, monotonic and WENO advection, positive-definite moisture |
| Diffusion | diff_opt 1 and 2; km_opt 1-4 (constant K, Smagorinsky, 1.5-order TKE); 6th-order diffusion |
| Microphysics | Kessler, Purdue Lin (mp 2), WSM3, WSM5, WSM6, WDM5, WDM6, Thompson, aerosol-aware Thompson (mp 28), Morrison two-moment, P3 (one ice category), NSSL 2-moment with hail (mp 18 / 17); radar reflectivity |
| Cumulus | Kain-Fritsch, multi-scale Kain-Fritsch, Betts-Miller-Janjic, Grell-Freitas-Li, Grell-3D ensemble, Tiedtke, New Tiedtke |
| PBL and surface layer | YSU, MYJ, ACM2, MYNN-EDMF with most of its options, BouLac, QNSE with the EDKF mass flux; revised MM5, Eta, Pleim-Xiu, MYNN and QNSE surface layers; gravity wave drag |
| Land surface | 5-layer slab, Noah, Noah-MP (its options without extra input fields), RUC; single-layer urban canopy model; CLM lake model with Noah or Noah-MP (one domain or two-way nests in FP64); fractional sea ice, SST update |
| Radiation | RRTMG LW and SW, RRTM LW, Dudhia SW, cumulus clouds in radiation, McICA |
| Nesting and nudging | one-way and two-way nests with feedback and smoothing, including P3, aerosol-aware Thompson and Noah-MP on two-way nests in FP64; prescribed moves and vortex following of a nest of domain 1; grid (analysis) nudging; spectral nudging in FP32; observation nudging (Lambert conformal grids) |
| Pre-processing | `cppwrf_real` (real.exe from WPS met_em files) and WRF's ideal.exe cases |
| Diagnostics and I/O | buckets, precipitation windows, output_diagnostics (auxhist3), nwp_diagnostics, pressure and height diagnostics (auxhist23 and auxhist22), tslist time series and profiles, WRF NetCDF wrfout / wrfrst, iofields |

WRF's `namelist.input` works as is: `tools/wrf2cppwrf.py` translates it, including `physics_suite`. An option
without a port is reported as an error and never silently ignored. MPI runs give WRF's bits in every tested layout
on one machine: up to 48 CPU ranks, and CUDA FP64 and FP32 identity on two GPUs (Kaggle, 2 x Tesla T4: 1.9 - 2.0x
one T4's speed on 1.9 M and 4.3 M cell domains, history off); runs across several nodes use the same code and have
not been tested yet ([docs/MPI.md](docs/MPI.md)). The BEP urban models and other missing schemes are listed in
[docs/STATUS.md](docs/STATUS.md#not-yet-implemented) and in [docs/USER_GUIDE.md](docs/USER_GUIDE.md#rejected-options-and-why).

Version 1.7.0 adds the Ferrier-Aligo (`mp_physics = 5`) and Goddard 4-ice (`mp_physics = 7`) microphysics and the
Pleim-Xiu LSM (`sf_surface_physics = 7`) in FP64, FP32 identity for RUC, NSSL and P3 and for two-way nests with Lin,
WDM5/6, aerosol-aware Thompson, Noah-MP, RUC, NSSL and P3, and two-GPU runs verified at v1.7. See the
[changelog](CHANGELOG.md#170-2026-12-01) for restrictions and case results.

## How it is verified

- **Column and kernel tests** (`tests/phys`, `tests/dyn`, `tests/nest`): each scheme runs on the same inputs in
  C++ and in WRF's own compiled Fortran objects, and the outputs must be bit-identical.
- **Model runs and restart checks** (`tests/verify/wrf_suite.py`) cover real-data cases, idealized cases, nests
  and restarts. The release results and reference builds are in [STATUS.md](docs/STATUS.md). The exact suite
  comparisons use tolerance 0. Historical Straka RMS tests and fast CUDA FP32 use their own tolerances.

- **WRF output files:** The file checks compare values, attributes and metadata, including runs resumed from WRF restart files.

To be bit-identical, the port must repeat WRF's arithmetic exactly. That means the order of every sum, the
constants gfortran folds, the halo schedule, and the glibc vector math (libmvec) that gfortran calls. On the
GPU, CPPWRF runs a device port of the same glibc functions and turns FMA contraction off. The CPU result is
the same on Intel and AMD processors (`CPPWRF_PORTABLE_LIBMVEC`). On x86-64 the FP32 builds carry glibc 2.41's
float functions in the executable, so their result does not depend on the host's glibc version.

## Performance

The v1.3.0 paper benchmark (CPPWRF commit `9f9bb77`) ran WRF v4.8.0 and CPPWRF on a Google Colab G4 with an AMD
EPYC 9B45 (24 cores, 48 hardware threads) and an NVIDIA RTX PRO 6000 Blackwell (97887 MiB). WRF used its stock GNU
real*4 and real*8 builds, with the fastest of eight screened MPI or MPI + OpenMP layouts for each case and precision.
The table gives steady stepping seconds per simulated hour for the 6 to 24 h runs with history off. Times and
speed-ups use the unrounded `step_s` medians in the benchmark's `runs.csv` and `summary.json`.

| Case | WRF real*4, best layout | WRF real*8, best layout | CPPWRF GPU FP32 (fast) | CPPWRF GPU FP64 |
|---|---|---|---|---|
| C1: P4, 119 x 89 x 44 at 15 km, radt 15 min | 2.90 | 4.36 | 0.46 (6.33x) | 1.54 (2.83x) |
| C2: L, 359 x 269 x 44 at 15 km, radt 15 min | 28.60 | 50.38 | 2.78 (10.28x) | 9.16 (5.50x) |
| C3: MORR, P4 with Morrison microphysics and radt 1 min | 11.77 | 14.43 | 1.61 (7.31x) | 5.00 (2.89x) |
| C4: N3, P4 with a two-way 5 km nest | 30.00 | 39.63 | 3.32 (9.05x) | 9.78 (4.05x) |

The speed-ups in brackets are against WRF real*4 for FP32 and against WRF real*8 for FP64. Across the four cases,
steady stepping speed-ups are 6.33x to 10.28x for fast GPU FP32, 5.36x to 10.07x for identity GPU FP32 and 2.83x
to 5.50x for GPU FP64. The speed-up is larger on the bigger P4 domain (C2 vs C1). With history off, the median
`wall` times give speed-ups over WRF real*4 of 5.92x to 8.73x for fast GPU FP32 and 5.06x to 8.32x for identity GPU FP32.

The earlier `c9c95c5` benchmark measured one simulated hour with history off on the same RTX PRO 6000 Blackwell
and EPYC 9B45 (48 hardware threads), against stock GNU WRF v4.8.0 real*4 and real*8. The measurements predate
single-precision RRTMG in CUDA FP32. See [PERF.md](docs/PERF.md).

| Case | WRF real*4, best layout | WRF real*8, best layout | CPPWRF GPU FP32 (fast) | CPPWRF GPU FP64 |
|---|---|---|---|---|
| P4: 119 x 89 x 44, 15 km, full physics, radt 1 min | 7.46 | 10.71 | 1.47 (5.1x) | 2.35 (4.6x) |

[PERF.md](docs/PERF.md) also reports the effects of history output and parallel NetCDF-4 compression. The
comparison and timing sections there give the conditions for each benchmark.

## Build

```bash
# CPU build, FP64
cmake -S . -B build-cpu -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=ON
cmake --build build-cpu -j "$(nproc)"

# GPU build, FP32 (default identity mode)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF
cmake --build build -j "$(nproc)"

# GPU build, FP64
cmake -S . -B build-gpu-dp -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=ON
cmake --build build-gpu-dp -j "$(nproc)"

# CPU build, FP32
cmake -S . -B build-cpu-sp -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=OFF
cmake --build build-cpu-sp -j "$(nproc)"

# GPU build, FP32 fast mode (opt-in, with FMA contraction and CUDA math)
cmake -S . -B build-gpu-sp-fast -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF \
  -DCPPWRF_CUDA_FP32_IDENTITY=OFF
cmake --build build-gpu-sp-fast -j "$(nproc)"
```

Build with a C compiler, a C++20 compiler, CMake 3.24 or later, OpenMP, NetCDF-C and zlib development headers.
Parallel NetCDF-4 compression also needs HDF5 C headers. CUDA builds require CUDA 12.1 or later and compute
capability 7.0 or later. The Python tools use `numpy` and `netCDF4`. See [INSTALL.md](docs/INSTALL.md).

`ctest --test-dir build-cpu -L unit --output-on-failure` runs the labelled unit tests. Checks that need missing
WRF reference data or glibc 2.41 can skip.

## Run

In a WRF run directory, use `cppwrf run` as shown above. To use a specific source build, pass its absolute path
with `cppwrf-run --exe`. The low-level interface translates `namelist.input` with `tools/wrf2cppwrf.py` and
starts the model with `cppwrf run.ini`. See [USER_GUIDE.md](docs/USER_GUIDE.md) for that workflow.

## Documentation

- [docs/USER_GUIDE.md](docs/USER_GUIDE.md): building, the way from WPS to wrfout, the translator, every supported
  and rejected option, nests, GPU runs, restarts, output streams, configuration keys
- [CHANGELOG.md](CHANGELOG.md), [docs/RELEASE_NOTES.md](docs/RELEASE_NOTES.md): versions and the verified scope of
  v1.6.2 (and of the earlier releases)
- [docs/STATUS.md](docs/STATUS.md): what is ported, how it is verified, every case and result
- [docs/PERF.md](docs/PERF.md): the benchmark against WRF, the GPU profile and the performance roadmap
- [docs/FP32_IDENTITY.md](docs/FP32_IDENTITY.md): verified FP32 cases and the reference builds
- [docs/FP32_ACCURACY.md](docs/FP32_ACCURACY.md): how close the fast GPU FP32 build is to WRF real*8, against stock
  WRF real*4
- [docs/PHYSICS_SUITE.md](docs/PHYSICS_SUITE.md), [docs/PHYSICS_DRIVER.md](docs/PHYSICS_DRIVER.md),
  [docs/PHYSICS_INTERFACE.md](docs/PHYSICS_INTERFACE.md): the physics port
- [docs/NESTING.md](docs/NESTING.md), [docs/NEST_NUMERICS.md](docs/NEST_NUMERICS.md): nesting
- [docs/REAL.md](docs/REAL.md): `cppwrf_real`

## Contributing

Bug reports, questions and requests for WRF options go to the issue tracker, with its templates. See
[CONTRIBUTING.md](CONTRIBUTING.md) for how changes are tested, [SECURITY.md](SECURITY.md) for reporting security
problems, and the [Code of Conduct](CODE_OF_CONDUCT.md).

## License

Copyright (C) 2026 Ömer Kaan Yılmaz. CPPWRF's own code and ports of public-domain WRF modules are licensed
under [GPL-3.0-or-later](LICENSE). The distribution includes AER RRTMG/RRTM and UCAR Noah-MP components under
separate no-sale terms. See the GPLv3 section 7 additional permission and the WRF, FFTPACK5, wrf-python, glibc
and CORE-MATH notices in [NOTICE.md](NOTICE.md) and [LICENSING.md](docs/LICENSING.md).

WRF is developed by NCAR/MMM and its partners. CPPWRF is an independent port and is not affiliated with or endorsed
by NCAR or UCAR.
