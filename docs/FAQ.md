# CPPWRF: frequently asked questions

### Is it really identical to WRF?

In verified configurations, CPU and CUDA FP64 match WRF v4.8.0 real*8 (gfortran 14.2, glibc 2.41, one process, `-r8` or `-r8 -fdefault-double-8` as noted) at tolerance 0. CPU and CUDA FP32 identity
match WRF v4.8.0 default real*4 (gfortran 14.2, glibc 2.41, one process) in the [FP32 case list](FP32_IDENTITY.md).
The comparison distinguishes signed zeros and matches NaNs with NaNs. WRF's output can vary with its own compiler
flags or MPI layout.

For v1.6.2, CPU CI passed 40/40 jobs at `b60770c2` (run `46355378550`). GCP G4 at `bc9d2b4d` (RTX PRO 6000
Blackwell, sm_120, nvcc 13.1.115, same device code as the release) passed 510 CUDA FP64 checks and 63 CUDA FP32
identity checks at tolerance 0. The full comparison workflow is manually dispatched. See
[release notes](RELEASE_NOTES.md) and [verification status](STATUS.md).

Run `examples/selftest/run.sh` to check your installation, then use `cppwrf-compare` to compare your own runs.
See [Check the installation](INSTALL.md#5-check-the-installation) and [Comparing your WRF run with CPPWRF](MIGRATING_FROM_WRF.md#comparing-your-wrf-run-with-cppwrf).

### Why FP32?

In the v1.3.0 paper benchmark (`9f9bb77`, history off, NVIDIA RTX PRO 6000 Blackwell, AMD EPYC 9B45 with 48 hardware threads, stock GNU WRF v4.8.0 real*4 and real*8), the fast GPU FP32 build (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) is 2.9 to
3.4 times faster than GPU FP64 in steady stepping. Both FP32 builds use 60 to 70 % of FP64's peak GPU memory across
the benchmark cases. On a 359 x 269 x 44 domain (C2, 6 h run), steady stepping takes 2.78 s per simulated hour in fast
FP32, 2.84 s in identity FP32, and 9.16 s in GPU FP64. WRF real*4 at its best stock layout on the same machine
(48 hardware threads) takes 28.60 s. These figures use the history-off medians from `runs.csv` and `summary.json`.

The default `gpu-fp32` build uses FP32 identity mode. See [FP32_IDENTITY.md](FP32_IDENTITY.md) for the verified
cases. In the paper benchmark above, identity takes 2.1 to 18.0 % longer in steady stepping than fast mode
(identity time / fast time - 1). [FP32_ACCURACY.md](FP32_ACCURACY.md) documents the fast build's error norms.

### What GPU do I need?

Use an NVIDIA GPU with a driver compatible with the CUDA toolkit used to build CPPWRF (CUDA 12.1 or later). The runs that prove bit identity used:

- the Tesla T4 (sm_75, v1.6.0, CUDA 13.0.88);
- the A100 (sm_80);
- the L4 (sm_89);
- the RTX PRO 6000 Blackwell (sm_120, v1.6.2, CUDA 13.1.115).

A single process uses one GPU. Single-node MPI and tile results are described in [MPI.md](MPI.md).

On many consumer GeForce GPUs, FP64 arithmetic throughput is 1/32 to 1/64 of FP32 throughput. Use `gpu-fp32`
on those cards when your configuration supports it. See [PERF.md](PERF.md) for measurements and [HIP.md](HIP.md)
for the compile-only AMD HIP backend. The portable CPU build uses OpenMP on x86-64 (SSE2) or aarch64
(`-DCPPWRF_NATIVE=OFF`).

### How big a domain fits?

On the GPU, the domain has to fit in the GPU's memory. Measured peaks with full P4 physics on an RTX PRO 6000 Blackwell
in the v1.3.0 paper benchmark (`9f9bb77`), from the history-off `mem_used_peak_mib` medians in `runs.csv`:

| Domain | FP32 (identity, default) | FP32 (fast) | FP64 |
|---|---|---|---|
| 119 x 89 x 44 (0.47 M cells) | 6.1 GiB (6209 MiB) | 6.1 GiB (6205 MiB) | 8.8 GiB (9051 MiB) |
| the same with a 120 x 90 x 44 nest | 7.0 GiB (7191 MiB) | 7.0 GiB (7187 MiB) | 10.4 GiB (10667 MiB) |
| 359 x 269 x 44 (4.25 M cells) | 16.5 GiB (16935 MiB) | 16.5 GiB (16931 MiB) | 27.5 GiB (28115 MiB) |

Part of each peak is a stack reserve. CUDA reserves a kernel's local arrays for every thread the GPU can hold.
The benchmark's `CPPWRF_MEMINFO` warm-up logs give 3018 MiB in FP32 and 2965 MiB in FP64 on the RTX PRO 6000.
See [GPU memory](USER_GUIDE.md#gpu-memory) for the work buffer limits.
From the difference between the two single-domain P4 cases (C2 and C1), peak memory grows by about 2.9 KiB per cell
in FP32 and 5.2 KiB in FP64.

`cppwrf-fit namelist.input` estimates the memory and the run time of your namelist on your machine. On the CPU, the
limit is the machine's RAM. All verified MPI and tile layouts ran on one node. The CUDA FP64 checks covered up to
two GPUs. See [MPI.md](MPI.md).

### Can I use my WRF namelist?

Yes, as it is. Run `cppwrf-check namelist.input` in your run directory. It lists every option as ported, ignored
(no effect, in WRF too or for CPPWRF), or not ported, with the reason and a suggestion. Then run `cppwrf-wrf` instead
of `wrf.exe`. An option without a port always stops the run at start-up with a clear message; it is never ignored
silently. `physics_suite` and the `-1` options work as in WRF.

### What is not ported?

- moving nests beyond a single nest of domain 1 (prescribed moves and vortex following of a nest of domain 1 are
  ported), vertical nest refinement, ndown.exe;
- the urban canopy models other than the single-layer UCM (sf_urban_physics = 1 with Noah); the lake model (sf_lake_physics = 1) is
  verified on one real-data domain with Noah or Noah-MP, and on two-way nests in FP64. Unsupported cases include
  FP32 nests, other land surface models, and WRF lake depth in use (LAKE_DEPTH_FLAG = 1 and use_lakedepth = 1);
- the schemes outside the ported list: other microphysics, cumulus, PBL, surface-layer and land-surface schemes. The Pleim-Xiu LSM is available in FP64 on the unreleased branch;
- Noah-MP's options outside the listed values;
- spectral nudging in FP64, on nests or with domain decomposition, and observation nudging on grids other than Lambert conformal or with tiles / MPI ranks, stochastic physics, chemistry;
- the adaptive time step with nests;
- I/O forms other than NetCDF.

[MIGRATING_FROM_WRF.md](MIGRATING_FROM_WRF.md) lists every ported value, generated from the translator, and [STATUS.md](STATUS.md) keeps the
list of what is missing. Requests for a WRF option use the "feature request" issue template.

### Does it work with WPS, real.exe and my post-processing?

Yes:

- WPS is unchanged.
- `cppwrf-realexe` supports land surface schemes 0, 1, 2 and 4 with `surface_input_source = 3`. Use WRF's
  `real.exe` for RUC, Pleim-Xiu, lake or urban inputs, or other surface input sources. See
  [REAL.md](REAL.md#not-covered).
- The wrfout files are WRF's, so wrf-python, NCL, UPP and ncview read them.
- The `cppwrf` Python package ([PYTHON.md](PYTHON.md)) reads them too, with a few standard diagnostics.

### Does the CPU result depend on the number of threads?

No. Every kernel writes its own grid points, and the few sums over the domain use a fixed order whatever the thread
count. `cpu-fp64` with 1 thread and with 48 threads gives the same bits.

### Can I restart a run?

Yes, as in WRF. `restart_interval` writes `wrfrst_d0N_<date>` files, and `restart = .true.` with the start date of
a restart file resumes from it. WRF's and CPPWRF's restart files are interchangeable: a `cpu-fp64` run resumed
from a WRF restart file matches the corresponding WRF v4.8.0 run in the verified FP64 cases
(one process, gfortran 14.2, glibc 2.41, `-r8` with case-specific flags).

### How do I report a bug?

Open an issue at <https://github.com/Xassemblianist/CPPWRF/issues> with the "bug report" template. Include:

- the CPPWRF version and commit (`cppwrf --version`);
- the build flags, the compiler and the CUDA version;
- the GPU or CPU;
- your `namelist.input`, the output of `cppwrf-check namelist.input`, and `rsl.error.0000`.

If CPPWRF and WRF differ on the same case, say how WRF was built and run (real*4 or real*8, the compiler, MPI or not),
and include the output of `cppwrf-compare`. A small case that shows the problem in a few steps helps the most.
Report vulnerabilities through [GitHub private vulnerability reporting](https://github.com/Xassemblianist/CPPWRF/security/advisories/new) or email [omer@cppwrf.org](mailto:omer@cppwrf.org). See [SECURITY.md](../SECURITY.md).
