# CPPWRF 1.7.0 release notes

CPPWRF 1.7.0 adds three FP64 physics schemes, extends FP32 identity to more two-way nests, and matches the
compiled WRF `MIN` and `MAX` operand choices at audited sites. The release also reports CUDA FP64 and FP32 identity
verification on one node with two Tesla T4 GPUs.

## Added

The three new schemes matched WRF v4.8.0 `-r8` in CPU FP64 at tolerance 0 on single-domain real-data cases,
including restarts and 2 × 2 tiles. Each scheme has CUDA FP64 suite counterparts.

- **Goddard 4-ice microphysics** (`mp_physics = 7`). `GOD1` and `GODR` cover restarts, effective radii for RRTMG,
  and inline 10 cm reflectivity. `GODV` covers a 3 km Noah-MP case with snow, graupel, and hail reaching the ground.
- **Ferrier-Aligo microphysics** (`mp_physics = 5`). `FER1` and the NAM-like `FERN` matched WRF through one hour,
  including runs restarted at 30 minutes.
- **Pleim-Xiu land surface model** (`sf_surface_physics = 7`). Uses two soil layers with the Pleim-Xiu surface layer
  and ACM2. `PX1` and `PX1M` include restarts. Column tests cover the MODIS, USGS, and NLCD land-use tables.
- **FP32 identity on two-way nests.** Purdue Lin, WDM5/6, aerosol-aware Thompson, and Noah-MP matched WRF real\*4
  in CPU FP32 on both domains at tolerance 0 (`LINN3`, `D5N3`, `D6N3`, `TAN3`, `NMPN3` and available restart cases).
- **FP32 identity for RUC, NSSL two-moment, and P3.** CPU FP32 matched WRF real\*4 at tolerance 0 in `RUC4`,
  `N18`, and `P3MP` on one domain and in `RUCN3`, `NSN3`, and `P3N3` on two-way nests, including runs restarted
  at 30 minutes. The new FP32 cases have CUDA FP32 identity counterparts.

## Fixed

- CPPWRF follows the operand choices in WRF's gfortran 14.2 `-O2` output at corrected zero-literal and two-variable
  `MIN` and `MAX` sites on CPU and CUDA in both precisions. The operand order can affect the sign of zero on a tie
  or the propagation, sign, and payload of a NaN. NSSL's FP32 `QNCCN` exposed a signed-zero difference.
- Thompson adds the zero precipitation totals on its no-microphysics path as WRF does, matching the sign of zero
  in `RAINNC`, `SNOWNC`, and `GRAUPELNC`. FP32 fixes also match WRF's constant folding in P3 and NSSL, vector
  powers in NSSL, and Noah's snow albedo arithmetic after nest feedback.
- Signed-zero column tests cover the Noah and Thompson fixes. The audit tools check zero-literal selections and
  variable-operand selections against gfortran's final compiler output.
  [tools/maxlit.py](../tools/maxlit.py) and [tools/varmax.py](../tools/varmax.py).

## 1.7.0 verification

| Where | Result |
|---|---|
| CPU CI at `1884e3fa` ([run 46543352972](https://github.com/Xassemblianist/cppwrf-data/actions/runs/46543352972)) | 40/40 jobs passed, covering the full CPU suite, file and ideal tests, differential tests, and CTest. |
| Colab G4 at `1884e3fa` (NVIDIA RTX PRO 6000 Blackwell, sm_120, driver 580.82.07, nvcc 13.1.115) | CUDA FP64 passed 533/533 (509 cases and 24 restart checks) and CUDA FP32 identity passed 95/95 at tolerance 0. Fast CUDA FP32 passed 47/47 (46 at suite relative L2 tolerances against WRF and one bit-identical restart self-check). |

The exact suite comparisons used WRF v4.8.0 real\*8 and real\*4 references (gfortran 14.2, glibc 2.41, one process).
The FP32 `RUC4` restart comparison waives `TSNAV` in `wrfrst` because WRF reads an uninitialised local. All other
restart variables and the full history matched at tolerance 0. See [STATUS.md](STATUS.md) for verification scope.

On Colab G4, `test_device_minmax` and `test_device_ieee` passed in all three CUDA builds. CTest skipped
`test_libm_special` on the Colab host's glibc 2.39 and `test_wrf_readers` because its data was unavailable in this
layout. Inspection of the three model binaries found zero `FMNMX` or `DSETP.MIN/MAX` instructions with a zero operand.

## Two GPUs on one node

- **Correctness at `93d74e75`.** Six CUDA FP64 and four CUDA FP32 identity cases matched WRF v4.8.0 at tolerance 0
  across seven layouts on a Kaggle node with two Tesla T4 GPUs. The cases covered P4, two-way N3, P3 on N3 with
  a restart at 30 minutes, and FP64 restart chains for P4 and N3. All 93 output files, including native restarts,
  had identical SHA-256 hashes across `plain`, `1`, `1x2`, `2x1`, `2x2`, `t1x2`, and `t2x1`. Both builds enabled
  MPI. The `2x2` layout used four ranks across the two GPUs.
- The FP32 identity NSSL restart passed in `plain`, `1`, `1x2`, and `t1x2`. NSSL refused the three layouts that
  split x. At `598fbb02` on the same node type, the 10-minute M case matched WRF `-r8` in CUDA FP64 at tolerance 0
  in `plain`, `1x2`, `2x1`, and `t1x2` (219 variables across three frames), with byte-identical `wrfout` files.
  See [MPI correctness cases](MPI.md#61-v17-fp64-and-fp32-identity-nests-and-restarts).
- **Timing at `598fbb02`.** Each run took 60 steps of 60 s with history off and P4 physics (WSM6, Kain–Fritsch,
  YSU, Noah, and RRTMG with `radt = 1` min). M and L used 15 km inputs prepared with WPS 4.6.0, the 2026-10-12
  GFS analysis, and WRF `-r8` `real.exe`. The median steady-step times use all 60 steps, with three repeats for M
  and two each for L and P4 in alternating order. Median wall time includes startup, input, and the initial frame.
  Peak device memory is for the largest rank, from `CPPWRF_MEMINFO`.
- **Hardware and layout.** The Kaggle node had two Tesla T4s (15 GB each, 70 W cap, PCIe with peer access), 4 vCPUs,
  and 31 GB RAM, with Ubuntu 24.04, GCC 13.3, driver 580.178.04, CUDA 13.0.88 (`sm_75`), and Open MPI 4.1.6 over
  shared memory. `plain` used one T4 with CUDA graphs on. `1x2` and `2x1` used one MPI rank per T4 with graphs off,
  halo overlap on, and pinned host halo buffers. MPI ran without CUDA support.

| Case | CUDA build | 1 T4 (s/step) | `1x2` (s/step) | `2x1` (s/step) | Wall time, 1 T4 → `1x2` | Peak MiB, 1 T4 / `1x2` |
|---|---|---:|---:|---:|---:|---:|
| L (359 × 269 × 44, 4.25 M cells) | FP64 | 2.127 | 1.061 (2.00×) | 1.112 (1.91×) | 143.6 → 83.6 s | 13331 / 9229 |
| L | FP32 identity | 0.799 | 0.401 (1.99×) | 0.425 (1.88×) | 59.1 → 36.0 s | 8535 / 5565 |
| M (239 × 179 × 44, 1.88 M cells) | FP64 | 0.926 | 0.480 (1.91×) | 0.505 (1.83×) | 63.1 → 37.6 s | 7991 / 5389 |
| M | FP32 identity | 0.342 | 0.182 (1.87×) | 0.190 (1.80×) | 26.2 → 17.5 s | 4759 / 3699 |
| P4 (119 × 89 × 44, 0.47 M cells) | FP64 | 0.245 | 0.138 (1.78×) | 0.139 (1.76×) | 18.1 → 12.5 s | — |
| P4 | FP32 identity | 0.093 | 0.058 (1.61×) | 0.058 (1.60×) | 8.3 → 6.9 s | — |

Wall-time speedups with `1x2` ranged from 1.20× (P4 FP32 identity) to 1.72× (L FP64). L fit on one T4 in both
precisions, and higher GPU clocks contributed to its two-GPU speedup. On M and L, `1x2` (a north–south split)
was about 4–6% faster per step than `2x1`. M's FP32 identity runs were timing-only, and L used benchmark inputs
without WRF output references. The effect of halo overlap with one rank per GPU remains unmeasured.
See [MPI benchmark conditions](MPI.md#62-speed-one-t4-against-two).

## Known issues and limitations

- The three new schemes are FP64 and single-domain only. Goddard 4-ice and Ferrier-Aligo require real data, fixed
  time steps, and column physics. Both refuse NWP diagnostics.
- Goddard 4-ice requires RRTMG longwave and shortwave and refuses `swint_opt = 2`. WRF-Chem coupling and legacy
  3-ice (`mp_physics = 97`) are unsupported.
- Ferrier-Aligo refuses `do_radar_ref = 1` and RRTMG with `icloud = 0`. RRTMG is the verified radiation pairing.
  Ferrier variants `mp_physics = 15` and `95` are unsupported.
- Pleim-Xiu requires 16 soil categories, the Pleim-Xiu surface layer, and ACM2. It refuses soil nudging, fractional
  sea ice, SST and deep soil temperature updates, skin SST, urban or lake physics, and input from `cppwrf_real`.
- FP32 refuses `nwp_diagnostics`, `p_lev_diags`, `z_lev_diags`, `tslist`, and nests with the CLM lake model,
  single-layer UCM, or terrain corrections. Noah-MP nests require `opt_crop = opt_irr = 0`. Deep FP32 nests whose
  time steps differ from WRF require `cppwrf.allow_unverified = true`.
- FP64 nests with terrain corrections or the CLM lake model require matching options across domains and refuse
  decomposition. Terrain corrections also require matching `shadlen`. Lake nests refuse `LU_INDEX = ISLAKE`.
  UCM nests refuse `use_wudapt_lcz = 1` and UCM refuses restarts. RUC nests require nine soil levels and the revised
  MM5 surface layer (`sfclayrev`). NSSL refuses decomposition in x.
- Two-GPU verification covers one node. GPU-aware MPI, more than two GPUs, and multi-node GPU runs remain unverified.
- On `sm_89` and `sm_120`, some CUDA min/max clamps against non-zero constants can still lower to hardware min/max
  (`FMNMX` in FP32) and return a canonical NaN, losing the selected NaN's sign and payload. Some variable-operand
  sites remain unresolved where WRF's vector and scalar paths differ or the compiled operand could not be traced.
- Whole-model CUDA FP64 with `CPPWRF_LIBMVEC_VENDOR=amd` remains unverified. HIP remains compile-only.

## Upgrading

- Resume across versions from WRF-format `wrfrst` files. Native `restart_<step>.nc` files are tied to the commit
  that wrote them.
- Run `cppwrf-check namelist.input` to check a WRF case and use `cppwrf run --mode` to select precision explicitly.
  If changing precision on a case whose inputs CPPWRF generated, regenerate them with `--real always`.
- Prepare Pleim-Xiu inputs with WRF v4.8.0 `real.exe` using `met_em` files with `IMPERV` and `CANFRA`. For
  Ferrier-Aligo, place the standard or `_DBL` lookup table in the run directory as `ETAMPNEW_DATA.expanded_rain`.
- For CUDA MPI ranks, build with `-DCPPWRF_MPI=ON`. See the [migration guide](MIGRATING_FROM_WRF.md).

See [the 1.7.0 changelog](../CHANGELOG.md#170-2026-12-01) for case details. Cite this version with
[DOI 10.5281/zenodo.24710145](https://doi.org/10.5281/zenodo.24710145) or use the
[concept DOI 10.5281/zenodo.24442751](https://doi.org/10.5281/zenodo.24442751) for all versions.
Project contact is `omer@cppwrf.org`.

# CPPWRF 1.6.2 release notes

CPPWRF 1.6.2 extends two-way nesting and CUDA test coverage. The verified CPU FP64 configurations below match
WRF v4.8.0 real*8 (gfortran 14.2, glibc 2.41, one process, `-r8` or `-r8 -fdefault-double-8` as noted) at tolerance 0.
NSSL uses `-r8 -fdefault-double-8`.

| Two-way nest option | CPU FP64 cases |
|---|---|
| YSU topographic wind correction | TWN3, TWN3R, TW2N3 |
| Slope-dependent radiation and terrain shadows | SRN3, SRN3R, TSN3, TSN3R (five hours through sunrise, restarts at 150 minutes) |
| WDM5 and WDM6, including WDM6 hail and CCN | D5N3, D6N3, D6N3R, D6HN3, D6CN3 |
| NSSL two-moment microphysics | NSN3, NSN3R |
| CLM lake with Noah or Noah-MP | LKN3, LKN3R, LKN3M |
| Single-layer urban canopy with Noah | UCN3 |
| RUC with nine soil levels and revised MM5 surface layer | RUCN3, RUCN3R |

The suite added 72 CUDA FP64 counterparts for the 1.6.1 and 1.6.2 nest options and pressure and height diagnostics.
The FP32 build rejects NWP diagnostics, pressure and height diagnostics, and `tslist`, which have FP64 references.

The CUDA FP32 and FP64 selection helpers preserve the sign and payload of a selected NaN. The device tests check
signed zeros, subnormals and NaNs, including min/max selections with zero and nonzero constants.

## 1.6.2 verification

| Where | Result |
|---|---|
| CPU CI at `b60770c2` ([run 46355378550](https://github.com/Xassemblianist/CPPWRF/actions/runs/46355378550)) | 40/40 jobs passed |
| GCP G4 at `bc9d2b4d` (same device code as the release, RTX PRO 6000 Blackwell, sm_120, nvcc 13.1.115) | CUDA FP64 510/510 (491 cases and 19 restart checks) and CUDA FP32 identity 63/63 at tolerance 0. Fast CUDA FP32 47/47 at suite tolerances. FP32 identity used WRF v4.8.0 default real*4 (gfortran 14.2, glibc 2.41, one process). |
| CUDA math table check at `418e0e60` (Colab G4, NVIDIA) | Device `log`, `log10` and `powf` matched the host in Intel and AMD libmvec table modes. HIP remains compile-only, and whole-model CUDA FP64 with AMD tables remains unverified. |

See [the 1.6.2 changelog](../CHANGELOG.md#162-2026-11-30) and [STATUS.md](STATUS.md) for restrictions and references.

# CPPWRF 1.6.1 release notes

CPPWRF 1.6.1 adds Purdue Lin microphysics, options for two-way nests, FP32 spectral nudging, pressure and height
diagnostics, NWP diagnostics, station output, and a launcher for WRF run directories.

## Added

- **Purdue Lin microphysics** (`mp_physics = 2`). CPU FP64 matched WRF in `L4`, `L4R`, `LINN3`, and `LINN3R`,
  including restarts and two-way nests. CPU FP32 matched WRF real\*4 in `L4`. Colab G4 passed 6/6 FP64 and 2/2
  FP32 identity cases.
- **Two-way nests.** P3 (`mp_physics = 50, 51`) and aerosol-aware Thompson (`mp_physics = 28`) matched WRF in CPU
  FP64 in `P3N3`, `P3N3R`, `P3NCN3`, `TAN3`, and `TAN3R`, including restarts. Noah-MP (`sf_surface_physics = 4`)
  matched WRF `-r8` with the Registry fix for integer interpolation in CPU FP64 in `NMPN3` and `NMPN3R`.
- **Pressure and height diagnostics** (`p_lev_diags = 1`, `z_lev_diags = 1`). The `auxhist23` and `auxhist22` streams
  share a writer. CPU FP64 matched WRF in `PL1`, `PL2`, `ZL1`, and `ZL2`.
- **Spectral nudging** (`grid_fdda = 2`). CPU FP32 matched WRF real\*4 in CI run `46230039307`. The default matches
  WRF dmpar. `fdda.spnudging_serial_q` matches serial WRF. Colab G4 passed 12/12 FP32 identity cases.
- **NWP diagnostics** (`nwp_diagnostics = 1`). The output includes wind, helicity, reflectivity, and hail fields.
  `NWP1` matched WRF in CPU and CUDA FP64. The FP32 column test matched WRF.
- **Station output.** `tslist` time series and profiles matched WRF byte for byte in CPU FP64 in `TS1` and `TS2`.
  Colab G4 passed 2/2 FP64 cases.
- **AMD libmvec mode** (`CPPWRF_LIBMVEC_VENDOR=amd`). `P4`, `NMP1`, and `MYNN` matched plain WRF on AMD EPYC
  Zen 3/5 in CPU FP64, and hardware fingerprints checked the tables on CPU. The GPU implementation is built in
  and was checked on NVIDIA hardware as described in the 1.6.2 verification table. Whole-model CUDA FP64 with AMD tables remains unverified.
- **Run-directory launcher.** `cppwrf-run DIR` checks options and inputs, selects a build, and runs `real` when
  needed.

## Changed

- Docker and Apptainer images use `cppwrf-run` by default.
- CMake enables C for `FindHDF5`.
- The Colab tools can attach to an open runtime, compare outputs and timings, and fetch case data from Drive with
  a release fallback.

## Fixed

- Corrected nest time steps, history rewrites, moving-nest terrain, and restart timing and fields. Native restart
  files enforce build precision.
- Corrected CUDA min/max handling of signed zero and NaNs, with the FP32 exception below. Worked around an
  `nvcc` 13.1 kernel-argument bug on `sm_120`.
- Fixed duplicate writes in 2-D diffusion, field-pointer collisions, inconsistent reductions, and MPI rank
  validation. Comparators now catch missing output, metadata differences, and non-finite values.

## Verification

| Where | Result |
|---|---|
| CPU CI at `418e0e60` (run `46286135536`) | Full suite passed 40/40 jobs. |
| Colab G4 at `06429864` (`sm_120`, `nvcc` 13.1.115) | CUDA FP64 passed 465/465 (446 cases and 19 restart checks) and CUDA FP32 identity passed 63/63 at tolerance 0. Fast CUDA FP32 passed 47/47 at suite tolerances. `f6755d8c` fixed the spectral nudging test mapping. The run and release share model source. The commits differ in versions, release text and the CI case map. |
| FP64 CUDA drop-in checks | Passed 10/10 across level diagnostics and P3, Thompson, and Noah-MP nests. |
| RRTMG A/B on Colab L4 | The run reported 14/14 A/B comparisons at tolerance 0 (baseline `7446938`, recorded in `1e50f11b`). |

## Known issues and limitations

- In v1.6.1, `ptxas` could fold an FP32 min/max against zero on `sm_89` and `sm_120` into an instruction that returned
  a canonical NaN, losing the selected NaN's sign and payload. In v1.6.2 the selection helpers preserve those bits
  for both variable and constant operands.
- In v1.6.1, FP32 nests with Lin, P3, aerosol-aware Thompson, or Noah-MP were unsupported. Spectral nudging is limited to FP32
  without nests, tiles, or MPI.
- Lin is unsupported with radar reflectivity, NWP diagnostics, `progn = 1`, MYNN, ACM2, or ideal cases. NWP
  diagnostics require specified boundaries and one patch and refuse Thompson.
- Level diagnostics require a fresh single-domain run with column physics, fixed time steps, and no tiles or MPI.
  `tslist` refuses tiles, MPI, ideal cases, and solar diagnostics.
- P3 options `52` and `53`, `wif_input_opt = 1` with nests, and Noah-MP crop and irrigation options are unsupported.
- Moving nests are unsupported with observation nudging, passive tracers, P3, or aerosol-aware Thompson.
  Prescribed moving nests that write restarts and deep FP32 nests whose time steps differ from WRF require
  `cppwrf.allow_unverified = true`. The compile-only HIP backend requires ROCm support in Open MPI for GPU-aware MPI.

See [STATUS.md](STATUS.md) for the verified configurations and current limitations.

# CPPWRF 1.6.0 release notes

CPPWRF 1.6.0 adds moving nests (prescribed moves and vortex following), the CLM lake model and observation nudging,
all verified against WRF at tolerance 0. It also adds Docker images and a tool for the first run on AMD GPUs.

## Added

- **Moving nests with prescribed moves.** `num_moves`, `move_id`, `move_interval`, `move_cd_x`, `move_cd_y` and
  `corral_dist` run as in WRF 4.8.0 dmpar built with preset moves (`-DMOVE_NESTS`), for a nest of domain 1.
  `tools/wrf2cppwrf.py` translates them. The suite cases MV1 and MV2 equal WRF's dmpar runs on both domains at
  tolerance 0 on the CPU and in CUDA FP64. MV1 also equals WRF real\*4 in CPU FP32. See
  [NESTING.md](NESTING.md) and USER_GUIDE section 6 for the supported options and restrictions.
- **Vortex-following nests.** `[domains] vortex_following = true` runs as WRF built with vortex following
  (`-DMOVE_NESTS -DVORTEX_CENTER`). The translator and `cppwrf-wrf` take `--vortex-following`, because the namelist
  does not say how WRF was built. The suite cases VX1 and VX2 are identical to WRF on both domains on the CPU and in
  CUDA FP64. VX1 is also identical to WRF real\*4 in CPU FP32.
- **CLM lake model** (`sf_lake_physics = 1`) with Noah or Noah-MP on one real-data domain. The suite cases LK1, LK2,
  LK3, LKV, LKN and `restart_lk1` are identical to WRF at tolerance 0 on the CPU and in CUDA FP64.
- **Observation nudging** (`obs_nudge_opt = 1`) on Lambert conformal grids. The suite cases OB1, OB2, OB3, OB4, OB9,
  OBN and OB1R and the `ob1` files test are identical to WRF at tolerance 0 on the CPU; OB1 to OBN also in CUDA FP64.
  See [STATUS.md](STATUS.md) for the restrictions of both options.
- **Docker images.** CPU and CUDA images with WPS 4.6.0, the WRF 4.8.0 run tables and a one-command quick start. A
  workflow builds, smoke-tests and publishes them to GHCR. The CUDA image includes sm_75 (T4, RTX 20xx). See
  [QUICKSTART.md](QUICKSTART.md#docker-one-command).
- **AMD GPUs.** `tools/amd/amd_run.sh` builds the HIP and CPU binaries on a ROCm node and runs ctest, the device math
  proofs and the GPU suite checks. It also compares the HIP FP64 outputs with the CUDA FP64 build's. The new ctest
  `test_device_ieee` checks the device's IEEE arithmetic against the host and explicit oracles. The HIP builds
  still have not run on AMD hardware. See [HIP.md](HIP.md).
- **Kaggle tools.** `tools/kaggle` runs the release GPU proof in shards on two T4 GPUs per session and one
  performance session (`kaggle_perf.sh`).

## Changed

- **FP32 identity optimizations.** The split and batched forms (WSM6 in column stages, launch fusion, the Kain-Fritsch, MYJ and QNSE
  column work buffer) are used only in the FP64 builds and in the CUDA FP32 identity build (`CPPWRF_SPLIT_PATHS`).
  The CUDA FP32 identity build now uses all three. On an RTX 2060 (sm_75, base `7fac5bf` vs `507136c`,
  CUDA FP32 identity, 30 steps, history off), P4 stepping time fell by 2.3 % and Q4 by 1.9 %,
  P1 and P9 were unchanged, and the CUDA FP32 identity output files were byte-identical to the base. See
  [PERF.md](PERF.md).
- **HIP builds.** `fmax` / `fmin` follow x86's `maxsd` / `minsd` as glibc 2.41 computes them, each launch carries
  its fatal slot, and more value-changing HIP flags are refused. CPU and CUDA builds compile the same code as
  before.

## Fixed

- **Kessler on a resumed run.** `grid%sr` is set to 0 before the microphysics for every `mp_physics /= 0`, as in
  `solve_em.F`. A Kessler run resumed from a wrfrst file with SR /= 0 had kept the file's SR.
- **Boundaries.** An ideal domain with specified boundaries on one axis only (other than WRF's channel) is rejected.
- **Nest interpolation.** SINT gives the signs of zero as WRF's `share/sint.F` computes them.
- **Diffusion.** `smag2d_km` leaves the edge rows and columns of a specified or nested domain untouched, as WRF does.
  On domains that do not move the values were already WRF's.
- **glibc math.** `asin`, `acos`, `log10` and `tgamma` (and the float versions) in the GPU builds and the FP32 builds'
  float functions go through libm's SVID wrappers, so domain errors return +NaN as in WRF. In-domain results are
  unchanged.
- **WRF references made on AMD runners.** The `libmvec_intel` preload also covers `acos`, `asin`, `tan`, their
  float versions and the 4-lane `powf`, so these references equal the Intel ones.
- **Tests and harness.** `test_libm_special` uses glibc-independent checks. The verification harness reads WRF's
  later history files of a reference (`frames_per_outfile`). `test_device_ieee` is compiled with `--fmad=false` in
  every CUDA build (`70617e3`).

## Verification

| Where | Result |
|---|---|
| Final CPU CI at `8e8b1fc` (run `45830990704`) | Suite PASS 567 FAIL 0, all against WRF at tolerance 0. WRF output files 43, ideal files 14, `ctest -L diff` 34/34, CTest 48/48. |
| Kaggle at `8e8b1fc` (two Tesla T4, sm_75, CUDA 13.0.88, driver 580.178.04), 2026-11-26/27 | CUDA FP64 446/446 against WRF real\*8 at tolerance 0. CUDA FP32 identity 48/48 against WRF real\*4 at tolerance 0. Fast CUDA FP32 46/46: 45 against WRF by relative L2 error, 1 CPPWRF self-consistency check only. The glibc math proof (CUDA) was identical. CTest: FP64 build 47 passed and 2 skipped (`test_libm_special`, `test_wrf_readers`); FP32 identity build 48 passed and 2 skipped (the same two); fast FP32 build ran 50 checks and recorded one failure (`test_device_ieee`). |
| Fast FP32 build, `test_device_ieee` | Failed at `8e8b1fc`: the fast build's `--fmad=true` contracted the test's own `a * b + c` check. Fixed in `70617e3` (a test-only build flag). Re-run of `test_device_ieee` in the fast FP32 build after `70617e3` on an RTX 5070 Ti (sm_120, CUDA 13.1, WSL2): PASS (135953 inputs, 24 + 24 operations). |

`70617e3` and the release commit change only a test's compile flag, versions and documentation. The model code is
identical to `8e8b1fc`.

The suite defines 1223 cases (654 CPU FP64, 428 CUDA FP64, 45 fast CUDA FP32, 48 `cpu_sp` and 48 `cuda_sp_id`)
and 19 restart configurations. The Kaggle result reports 446 CUDA FP64 passes. The available release record
does not identify which of the 447 enumerated case and restart checks was omitted. The CPU CI suite includes 500 CPU FP64 cases outside `--slow`, 19 restart checks and
the 48 `cpu_sp` cases.

## Known issues and limitations

- On an RTX 5070 Ti (sm_120) under Windows WSL2 (driver 621.24), CUDA FP64 builds made with CUDA 13.1 abort with an
  illegal memory access in the Noah land-surface kernel. The same source built with CUDA 13.0.88 passes there, and
  builds that compile that file without device optimisation (`-G`) pass. Version 1.6.1 added a workaround for this CUDA 13.1 issue.
- `restart_acm7_fp64_cuda` aborted once at `1x2@off` in a Kaggle job before the v1.5.0 fixes. The cause remains
  unexplained. All 14 later repetitions for 1.5.0 passed.

See [STATUS.md](STATUS.md) for the verified configurations and current limitations.

# CPPWRF 1.5.0 release notes

CPPWRF 1.5.0 runs single-domain ensembles in one process, reduces the cost of halo exchanges in decomposed runs,
and writes WRF-format NetCDF output asynchronously in runs without tiling or MPI.

## Added

- **Ensembles.** The `[ensemble]` section runs members sequentially or on separate host threads. Threaded CUDA
  members have their own streams, graphs and fields on one GPU. Each member's output files match its standalone
  run byte for byte. See [ENSEMBLE.md](ENSEMBLE.md).

## Changed

- **Halo exchange and MPI.** Persistent plans reuse buffer layouts and pack and unpack each exchange with one
  launch each. CUDA-aware MPI can use device buffers directly. The staged path uses pinned host buffers, and
  CUDA runs under MPI use graphs between exchanges and fatal checks. See [MPI.md](MPI.md).
- **Acoustic steps.** The decomposed path merges halo fills where their dependencies allow it and overlaps
  the exchange before `advance_uv` with computation on the patch interior. P8 with `n_sound = 4` uses 49 exchanges
  per time step, down from 65. See [PERF.md](PERF.md).
- **NetCDF output.** A writer thread writes `wrfout`, `auxhist3` and `wrfrst` records while stepping continues.
  `output.write_queue_mb` bounds queued records in memory and can select synchronous output. Decomposed runs
  write synchronously. The file bytes are unchanged.

## Fixed

- **Audit fixes.** Ensembles isolate averaging counters, output paths and writer errors. CPU and CUDA members
  have their own fatal flags. The compile-checked HIP path reads fatal flags from the slot its kernels write. The NetCDF writer keeps
  compression chunks with their records and waits before reopening a path. Halo messages validate their box
  fingerprints before unpacking, and fatal flag transfers report errors.
- **CPU tile checking.** Host copies for Noah's land-ice points and Tiedtke's row flag count as the launches
  they replace, keeping later comparisons aligned with the one-patch run. Two `*_chk` suite cases exercise this path.
- **MPI diagnostics.** MPI runs report the rank and operation on failure. Startup refuses `run.gpu_aware_mpi = on`
  when any rank's MPI library reports that it cannot accept device memory.
- **Verification harness.** Failed runs keep their full logs, and the Kaggle launcher supports repeated layouts.
  The fast FP32 comparator can check the periodic-y slab against a packed WRF reference without `namelist.input`
  at `091ffae`. It still requires WRF's rows to match bit for bit before comparing the slab.

## Verification

| Where | Result |
|---|---|
| CPU CI at `ac13ebe` (run `45344364696` and run `45361018450`, which reran the 16 cases from a runner that died) | Suite PASS 533 FAIL 0, all against WRF at tolerance 0. WRF output files 42, ideal files 14, `ctest -L diff` 32/32, CTest 44/44. |
| Final CPU CI at `091ffae` (run `45431693575`) | Suite PASS 533 FAIL 0 SKIP 0, all against WRF at tolerance 0. WRF output files 42, ideal files 14, `ctest -L diff` 32/32, CTest 44/44. |
| Colab G4 at `40628eb` (RTX PRO 6000 Blackwell, sm_120), 2026-11-24 | CUDA FP64 423/423 against WRF real\*8 at tolerance 0. CUDA FP32 identity 44/44 against WRF real\*4 at tolerance 0. CTest recorded 45/45 (FP64 build) and 46/46 (FP32 build) with zero failures and one `test_wrf_readers` skip in each build. Fast CUDA FP32 43/44. The comparator refused `ideal_squall2d_x_fp32` because its packed reference lacks `namelist.input`. |
| RTX 2060 (sm_75) at `091ffae` | `ideal_squall2d_x_fp32` passed with the harness fix and the reference without `namelist.input`. U relative L2 error was 6.6e-5 ≤ 3e-4. |
| Kaggle at `ac13ebe` (two Tesla T4 GPUs, CUDA FP64 + MPI, Open MPI 4.1.6 without CUDA support) | 7 cases × 9 layouts (`plain`, `1`, `1x2`, `2x1`, `2x2`, `1x2@off`, `t1x2`, `t1x2@on`, `t2x1`) all passed against WRF at tolerance 0. Each layout's 56 files were byte-identical to `plain`. `1x2@on` was refused at startup with a message explaining that the MPI library could not accept device memory. |
| Kaggle at `40628eb` (same setup) | `restart_acm7_fp64_cuda` and `real_acmn_r8_fp64_cuda_1h` ran 10 times at `1x2@off` and 4 times at `2x2@off`. All runs passed, with 21 files byte-identical to `plain` in each repetition. |

The changes from `ac13ebe` to `40628eb` affect only the Kaggle launcher. The change from `40628eb` to `091ffae`
affects only the verification harness.

The suite defines 1161 cases (625 CPU FP64, 405 CUDA FP64, 43 fast CUDA FP32, 44 `cpu_sp` and 44 `cuda_sp_id`).
The CPU CI suite includes 471 CPU FP64 cases outside `--slow`, 18 restart checks and the 44 `cpu_sp` cases.
The G4 CUDA FP64 suite includes the 405 CUDA FP64 cases and 18 GPU restart checks.

## Known issues and limitations

`restart_acm7_fp64_cuda` aborted once at `1x2@off` in an earlier Kaggle job before the GPU fixes. The cause
remains unexplained. All 14 subsequent repetitions passed. MPI runs now report the failing rank and operation.
See [STATUS.md](STATUS.md) for the verified configurations and current limitations.

# CPPWRF 1.4.0 release notes

CPPWRF 1.4.0 makes native restart files independent of the tile or MPI layout and expands exact verification
against WRF v4.8.0. The suite checks a three-domain nest and compares restart chains with WRF. This release
also improves CUDA nest stepping and RRTMG shortwave preparation. The 1.3.0 notes follow below.

## Changed

- **Native restarts.** Native restart files carry halo points across tile and MPI layouts. Format version 7
  requires the halo fields and carries orographic variance. The reader directs users with an older native restart
  file to resume from the run's WRF `wrfrst` file.
- **Verification.** Checks report which comparisons they made and require complete coverage of scheduled frames,
  streams, domains and restart files. Restart checks use WRF's `wrfrst` files and the suite compares the covered
  restart chains against WRF at tolerance 0. The N3T case checks every domain of a three-domain, two-way nest on
  CPU and CUDA FP64. The `ideal_grav2d_x` cases now provide the suite's Straka density-current check against WRF
  real*8 at tolerance 0.
- **CUDA.** The CUDA FP64 build with MPI matched WRF at tolerance 0 for seven cases in each of seven layouts on a
  Kaggle node with two T4 GPUs. CUDA nests use graphs for forcing and feedback, reduce field copies and reuse a
  host upload buffer. RRTMG shortwave preparation runs per column and layer. See [MPI.md](MPI.md) and
  [PERF.md](PERF.md).
- **Build and configuration checks.** CMake rejects x87 arithmetic and rejects forced FMA contraction in CUDA
  FP64 and FP32 identity builds. The model rejects nonzero frame velocities and unsupported `shalwater_z0` and
  `scm_force_flux` options.

## Fixed

- **Surface physics.** The revised MM5 surface layer initializes `USTM_SEA` on each fractional-sea-ice open-water
  call and sets `ch` from `chs` only in the non-fractional branch. The revised surface layer and YSU use Fortran's
  `MIN` and `MAX` ordering, and YSU defaults `ysu_topdown_pblmix` to WRF's value.
- **Input and restart readers.** Cold starts read ocean currents, and WRF restarts supply orographic variance.
  The readers validate NetCDF rank, dimensions and extents before reading. The writer publishes the native restart
  file after all fields and halos are written.
- **CUDA errors and CTest.** GPU step segments report the earlier fatal flag first when a later error occurs. Tile
  workers release their upload buffer at exit. The `real_vs_wrf` and `real_vs_wrf_runs` tests use separate work
  directories.

## Verification

| Where | Result |
|---|---|
| CPU CI at `fbded83` (GitHub-hosted runners, run 45255814974) | Suite PASS 531 FAIL 0 SKIP 0, all against WRF at tolerance 0. WRF output files 42, ideal files 14, `ctest -L diff` 32/32, CTest 42/42. |
| Colab G4 at `a63ed9f` (NVIDIA RTX PRO 6000 Blackwell Server Edition, sm_120), 2026-11-23 | CUDA FP64 PASS 423 FAIL 0 SKIP 0, all against WRF at tolerance 0. CUDA FP32 identity 44/44 against WRF real\*4 at tolerance 0. Fast CUDA FP32 43/44, with 42 relative L2 comparisons against WRF and one restart self-check passing. CTest recorded results for 43/43 FP64 tests and 44/44 FP32 tests with zero failures. Each build skipped `test_wrf_readers`. |
| RTX 2060 (sm_75) at `fbded83` | The fast CUDA FP32 case `ideal_squall2d_x_fp32` passed on rerun, with U relative L2 error 6.6e-5 within the 3e-4 tolerance. |

On the G4, the stricter comparator refused `ideal_squall2d_x_fp32` because the WRF reference has two identical
y rows (`e_sn = 3`) and CPPWRF has one. At `fbded83`, `compare_real.py --y-slab` checks that the WRF rows agree
and compares the first row with CPPWRF's. The `a63ed9f..fbded83` changes are confined to the verification harness
under `tests/verify`.

The suite defines 1159 cases (623 CPU FP64, 405 CUDA FP64, 43 fast CUDA FP32, 44 `cpu_sp` and 44 `cuda_sp_id`).
The CPU CI suite includes 469 CPU FP64 cases outside `--slow`, 18 restart checks and the 44 `cpu_sp` cases.
The G4 CUDA FP64 suite includes the 405 CUDA FP64 cases and 18 GPU restart checks.

## Known limitations

See [STATUS.md](STATUS.md) for the verified configurations and current limitations.

# CPPWRF 1.3.0 release notes

CPPWRF 1.3.0 makes WRF real*4's arithmetic the default of the GPU FP32 builds. `-DCPPWRF_ENABLE_CUDA=ON
-DCPPWRF_DOUBLE=OFF` now builds the FP32 identity build: bit-identical to the CPU FP32 build and to stock WRF v4.8.0
real*4 on the configurations of [FP32_IDENTITY.md](FP32_IDENTITY.md). The fast FP32 build stays available with
`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`. The results of every verified configuration are unchanged: CPU FP64 and CUDA FP64
reproduce WRF v4.8.0 real*8 bit for bit, CPU FP32 and the CUDA FP32 identity build reproduce WRF v4.8.0 real*4. It
covers 12 commits (not counting merges) from `v1.2.3` to the 1.3.0 release commit. The 1.2.3 notes follow below.

## Changed

- **GPU FP32 = WRF real*4 by default:** CPPWRF_CUDA_FP32_IDENTITY and CPPWRF_HIP_FP32_IDENTITY default to ON (no
  effect on FP64 and CPU builds). The default `gpu-fp32` build now uses identity mode; the fast
  build (FMA contraction and CUDA's math library) is `-DCPPWRF_CUDA_FP32_IDENTITY=OFF`. In the v1.3.0 paper benchmark
  (`9f9bb77`), the identity build takes 2.1 to 18.0 % longer in steady stepping than the fast build (identity time /
  fast time - 1, from the `step_s` medians in `runs.csv` and `summary.json`). The release tarballs, containers, Spack
  package and Python package's `gpu-fp32` follow the default. The suite, benchmark, tiles and MPI tools that test the
  fast build name it explicitly.
- **Translator as WRF's check_a_mundo:** WRF v4.8.0's automatic resets and refusals (MSKF's icloud and
  cu_rad_feedback, the innermost domain's sf_urban_physics, o3input and ghg_input, sst_update 0, MYNN-only options,
  icloud_bl, scalar_pblmix, grav_settling with mp_physics 28, idcor / hail_opt values, zdamp only with damp_opt 2,
  nest defaults, vert_refine_fact); options without effect are noted instead of refused; MYNN and ACM2 accept every
  ported microphysics scheme carrying their species. The translation of the 173 namelists of the repository is
  unchanged in every value.
- **Licensing:** SPDX expressions name the third-party terms of every derived file (AER's RRTMG / RRTM, UCAR's
  Noah-MP, glibc, CORE-MATH, wrf-python); licenses/ holds the texts, [LICENSING.md](LICENSING.md) explains the combination.

## Fixed

- **CPPWRF's own restart files** carry the simulation start and, at a last step that does not ring, the seconds to
  the earlier of the pending ring and the next interval, so that chains of wrfrst and CPPWRF restart files date and
  ring as WRF; whole seconds of the exact clock with fractional time steps; STEPBL / STEPCU without column physics.
- **Translator:** the adaptive starting time step rounded to 1/100 s as adapt_timestep; negative time step
  denominators and time_step = 0 refused with a message.
- **HIP builds:** the tiled and MPI device paths of src/core/tiles.cpp, hipDeviceGetUuid, NSSL's power table and an
  assertion in device code. Both HIP FP64 and FP32 (identity and fast) now complete the build with ROCm 6.4.1 for
  gfx90a / gfx942; still not run on AMD hardware.
- **Benchmark tools:** failed steps fail the session; timeouts, OOM kills, power integration and thread counts.
- **GPU suite data:** the CUDA tiled KESSKF twin reads its data, so all 423 CUDA FP64 checks run.

## Verification

| Where | Result |
|---|---|
| CPU CI at 318159a (GitHub-hosted runners, Debian 13 container, run 45017066167) | suite PASS 527 FAIL 0 SKIP 0; WRF output files 42 / 42; ideal files 14; differential tests 32 / 32; ctest 39 / 40, the one failure being docs_options_current (generated option tables not regenerated after the translator change), fixed in c0de113 |
| CPU CI at 5de6edb (the FP32 default and its documentation, affected cases, run 45024599983) | PASS 10 FAIL 0 SKIP 0 |
| GPU: Colab G4 at 318159a (NVIDIA RTX PRO 6000 Blackwell Server Edition, sm_120, CUDA 13.0), 2026-11-22 | CUDA FP64 423 / 423, FAIL 0, SKIP 0; CUDA FP32 identity 44 / 44 at tolerance 0; fast CUDA FP32 44 / 44 within the measured tolerances; device glibc math proof identical; ctest: FP64 35 passed, 6 skipped (reference data not on the runtime), 1 failed (docs_options_current, fixed in c0de113); FP32 36 passed, 6 skipped (reference data not on the runtime), 1 failed (docs_options_current, fixed in c0de113) |
| HIP compile on Colab (ROCm 6.4.1, no AMD GPU) | FP64 (gfx90a), fast FP32 and FP32 identity (gfx942) build to the end |

The FP64 comparisons against WRF real*8 used tolerance 0, including `ideal_grav2d_x` for the Straka density current.
The CPU FP32 comparisons against WRF real*4 also used tolerance 0. The FP64 suite totals include the legacy
`straka_wrf` and `straka_wrf_cuda` RMS checks against WRF real*4 at 1e-4 K.

The G4 run's commit 318159a predates the change of the default. For the binaries it tested the change is none: CMake
at 318159a and at 5c1a7de gives the same compile flags for CUDA FP64, for the fast FP32 build (old default, new
`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) and for the identity build (old `=ON`, new default), and the same CPU flags. The
commits after 5c1a7de change documentation, help strings, comments and version strings only.

The suite defines the same 1153 cases as 1.2.3 (618 CPU FP64, 404 CUDA FP64, 43 CUDA FP32, 44 `cpu_sp`, 44
`cuda_sp_id`).

## Known limitations

As 1.2.3 ([STATUS.md](STATUS.md)). The HIP build path compiles but is unverified on AMD hardware ([HIP.md](HIP.md)).

# CPPWRF 1.2.3 release notes

CPPWRF 1.2.3 widens the verified set and fixes restarts and translator details outside it. The results of every
verified configuration are unchanged: CPU FP64 and CUDA FP64 reproduce WRF v4.8.0 real*8 bit for bit, CPU FP32 and
the CUDA FP32 identity build reproduce WRF v4.8.0 real*4 on the configurations of [FP32_IDENTITY.md](FP32_IDENTITY.md). It covers
19 commits (not counting merges) from `v1.2.2` to the 1.2.3 release commit. The 1.2.2 notes follow below.

## Added

- **Coverage waves 3 to 5:** 52 WRF v4.8.0 r8 references and 156 cases (104 CPU FP64, 52 CUDA FP64): Noah-MP with
  fractional sea ice and sst_update, LES-like setups without a PBL scheme, Noah-MP with MYNN / ACM2 / BouLac / QNSE,
  RUC with rdlai2d, grav_settling with other PBL schemes, the diffusion skip flags and mix_isotropic, Morrison and
  NSSL with other cumulus schemes, isftcflx 2 / iz0tlnd 2; eight physics sets with 57 and 89 levels (the GPU
  kernels' level tiers above 48 levels on real data); YSU ysu_topdown_pblmix 0, kfeta_trigger 3, Grell-Freitas and
  Grell-3 without shallow convection and with clos_choice 1 / 4 / 7 / 10, New Tiedtke on a nest, opt_thcnd 2, the
  slab scheme with ifsnow 0, kim_tofd, damp_opt 1, top_lid, Dudhia SW with WSM3 and RRTMG LW.
- **CUDA FP64 twins of the 15 CPU-only tiled real cases** (run.tiles layouts on the GPU).
- **An opt-in AMD HIP / ROCm build path** (CPPWRF_ENABLE_HIP, off by default; [HIP.md](HIP.md)) through a CUDA / HIP
  runtime portability header. CUDA and CPU builds are unchanged (CUDA FP64 P1, P4, P4 tiled and N2 byte-identical
  before and after). Not yet compiled to the end or run on AMD hardware.

## Fixed

- **Restarts as WRF:** a run resumed with a restart interval shorter than the file's seconds to the next ring
  writes WRF_ALARM_SECS_TIL_NEXT_RING_51 as output_wrf; a run resumed from a wrfrst file dates its files from the
  file's SIMULATION_START_DATE (also when run.start_date is the restart time); FP32 builds compute STEPRA / STEPBL /
  STEPCU / STEPFG in WRF's REAL.
- **Translator:** the first adaptive time step as adapt_timestep (starting_time_step / _den between the max and min
  steps, with WRF's dx-based defaults); namelists it refused before are accepted.
- **Nests of an INI** must have parent_grid_ratio >= 2 and lie 2 parent cells inside their parent, as the
  translator checks.
- **Tools:** the benchmark report no longer fails from its second case; the WRF output files test passes
  restart.end only to fixed time step runs; the CI planner keeps each job's data below a runner's disk.

## Verification

| Where | Result |
|---|---|
| CPU CI at c29a32d (GitHub-hosted runners, Debian 13 container, run 44999293731) | suite PASS 527 FAIL 0 SKIP 0 (with the 104 new CPU FP64 cases and the 44 `cpu_sp` cases); ideal files 14; differential tests 32 / 32 |
| CPU CI at ca4de31 (the test fixes on top of c29a32d, run 45004618168) | WRF output files 42 / 42; ideal files 14; differential tests 32 / 32; ctest 40 / 40 |
| GPU: Colab G4 at c29a32d (NVIDIA RTX PRO 6000 Blackwell Server Edition, sm_120, CUDA 13.0), 2026-11-22 | CUDA FP64 422 / 422 run, FAIL 0 (one more check, `real_kesskf_r8_fp64_cuda_t3x1`, was not run: its data tar was missing from the GPU data list); CUDA FP32 identity 44 / 44 at tolerance 0; fast CUDA FP32 44 / 44 within the measured tolerances; device glibc math proof identical; ctest 41 / 42 (FP64) and 42 / 43 (FP32), the one failure being the Python test affected_cases, fixed in ca4de31 |

How the counts relate (`tests/verify/wrf_suite.py --list`): the suite defines 1153 cases, 618 CPU FP64, 404 CUDA
FP64, 43 CUDA FP32, 44 `cpu_sp` and 44 `cuda_sp_id`, 171 more than 1.2.2. The CI's 527 checks are the 464 CPU FP64
cases that are not `--slow`, 18 restart checks, the legacy `straka_wrf` RMS check and the 44 `cpu_sp` cases; the G4's
423 CUDA FP64 checks are the 404 cases, 18 restart checks and the legacy `straka_wrf_cuda` RMS check. The legacy
checks used 1e-4 K against WRF real*4. The FP64 cases against WRF real*8 and the `cpu_sp` cases used tolerance 0.

The commits after c29a32d change tests, documentation and version strings only.

## Known limitations

As 1.2.2 ([STATUS.md](STATUS.md)). The HIP build path is unverified (see [HIP.md](HIP.md)).

# CPPWRF 1.2.2 release notes

CPPWRF 1.2.2 is a fix release of 1.2.1. The results of every verified configuration are unchanged: CPU FP64 and CUDA
FP64 reproduce WRF v4.8.0 real*8 bit for bit, CPU FP32 and the CUDA FP32 identity build reproduce WRF v4.8.0 real*4
on the configurations of [FP32_IDENTITY.md](FP32_IDENTITY.md). What changes are columns, grids, restarts and options outside the
verified set where CPPWRF read outside its arrays, accepted what WRF refuses or continued a run differently from
WRF, and the verified set itself: 18 more WRF references with 54 cases. It covers 18 commits (not
counting merges) from `v1.2.1` (bd0f7d5) to the 1.2.2 release commit. The 1.2.1 notes follow below.

## Fixed

- **Reads outside the arrays** in columns where WRF itself reads outside its arrays (WRF's values are undefined
  there; CPPWRF's are now defined and equal WRF's wherever WRF's are defined): MYNN's PBL-height and mixing-length
  loops at the model top, ACM2 with a mixed layer reaching the top, Kain-Fritsch / multi-scale KF with the LCL at the
  lowest level, Tiedtke with a cloud top at level 2, YSU at kpbl = 0, RRTMG SW and RRTM LW at the edges of their
  tables. None of these columns occurs in the verified cases.
- **Start-up checks** for grids the kernels would index outside their halos (e_vert >= 4, specified boundaries of at
  least 9 x 9 points, a symmetric axis of at least 3 points, RRTM LW with at most 1022 layers, cppwrf_real's smallest
  inputs) and for nest geometry written by hand (the translator checked it already).
- **Restarts as WRF:** CPPWRF's own restart files (format version 6; version 5 files are refused) continue the
  uninterrupted run also in the alarms and attributes of the WRF files, and a resumed run with another restart,
  history or auxhist3 interval follows WRF's rules; runs resumed from wrfrst files take STEPRA / STEPBL / STEPCU /
  STEPFG and the phy_init fields from their own options as wrf.exe does; the adaptive time step resumed from a
  real*4 wrfrst file starts at the second of the file's Times, not 1 s early.
- **Options as WRF:** `sst_update` without an interval, WUDAPT LCZ without URBPARM_LCZ.TBL, unknown `physics_suite`
  values (with WRF's TRIM), iofields lines split as WRF's get_fieldstr, `time_step = 0` with the adaptive time step,
  the WRF ideal cases' start date from the namelist.
- **Fatal stops** report the smallest of several codes on host and device, and a decomposed run (tiles, MPI ranks)
  stops with the same code and message as one patch.
- **A two-way parent without column physics** wrote CTOPO / CTOPO2 of its t = 0 frame from the initial feedback
  where WRF resets them to 1 (visible only where `iofields_filename` puts them in a history stream).
- **FP32 builds:** `cppwrf_real --precision float` no longer calls the host's vector logf / expf; STEPRA / STEPBL /
  STEPCU and the boundary time in WRF's REAL kind.
- **CUDA FP64:** `diag.csv` sums in the CPU build's order, so a CUDA FP64 run's diag.csv equals the CPU build's.

## Changed

- RRTMG LW / SW, the radiation driver and Dudhia SW compute in WRF's kind `rb` (the model's real), with the tables
  templated on the real type; the FP32 builds read the tables WRF READs into REAL with strtof, as libgfortran. No
  value of the shipped or reference tables rounds differently; results unchanged.
- NOTICE.md: the RRTMG / RRTM (AER) and Noah-MP (UCAR) derived parts stay under their own terms, which do not allow
  selling them, and the copyright holder of CPPWRF's own code adds a GPLv3 section 7 permission to convey CPPWRF's
  code combined with those parts under their terms.

## Added

- **Coverage wave 2:** 18 WRF v4.8.0 r8 references and 54 cases (36 CPU FP64, 18 CUDA FP64): WRF's tropical and
  CONUS physics suites, the adaptive time step with cudt / bldt, MYNN with KF and BMJ radiation feedback, the urban
  canopy model under MYJ, RRTM LW with Dudhia SW in daylight, Grell-3D and Grell-Freitas-Li on a two-way nest, a
  one-way nest, use_mp_re 0, o3input / ghg_input 0, isfflx 0, advection orders 6 / 4, hail_opt with radar
  reflectivity, isftcflx / iz0tlnd 1.
- `tools/fp32_double_rounding.py` (no literal or table value of CPPWRF or WRF v4.8.0 rounds differently through
  double) and `tools/colab/colab_wrfref.sh` without a cloud bucket.

## Verification

| Where | Result |
|---|---|
| CPU CI at fbbcf57 (GitHub-hosted runners, Debian 13 container, run 44978966008) | suite PASS 423 FAIL 0 SKIP 0 (with the 36 new CPU FP64 cases and the 44 `cpu_sp` cases); WRF output files 42; ideal files 14; differential tests 32 / 32; ctest 40 / 40 |
| GPU: Colab G4 at fbbcf57 (NVIDIA RTX PRO 6000 Blackwell Server Edition, sm_120, CUDA 13.0), 2026-11-22 | CUDA FP64 356 / 356 (with the 18 new CUDA FP64 cases); CUDA FP32 identity 44 / 44 at tolerance 0; fast CUDA FP32 44 / 44 within the measured tolerances; ctest 42 / 42 (FP64) and 43 / 43 (FP32); device glibc math proof identical |

How the counts relate (`tests/verify/wrf_suite.py --list`): the suite defines 982 cases, 514 CPU FP64, 337 CUDA
FP64, 43 CUDA FP32, 44 `cpu_sp` and 44 `cuda_sp_id`, 54 more than 1.2.1 (the coverage wave). The CI's 423 checks are the 360 CPU FP64 cases that are not `--slow`, 18
restart checks, the legacy `straka_wrf` RMS check and the 44 `cpu_sp` cases; the G4's 356 CUDA FP64 checks are the
337 cases, 18 restart checks and the legacy `straka_wrf_cuda` RMS check. The legacy checks used 1e-4 K against WRF
real*4. The FP64 cases against WRF real*8 and the `cpu_sp` cases used tolerance 0.

The commits after fbbcf57 change documentation and version strings only.

## Known limitations

As 1.2.1 ([STATUS.md](STATUS.md)).

# CPPWRF 1.2.1 release notes

CPPWRF 1.2.1 is a fix release of 1.2.0. The results of every verified configuration are unchanged: CPU FP64 and CUDA
FP64 reproduce WRF v4.8.0 real*8 bit for bit, CPU FP32 and the CUDA FP32 identity build reproduce WRF v4.8.0 real*4
on the configurations of [FP32_IDENTITY.md](FP32_IDENTITY.md). What changes are runs outside the verified set that differed from
WRF without a word: tiled runs with the cumulus diagnostics, runs resumed from CPPWRF's own restart files, a resumed
two-way nest, and a few options CPPWRF accepted where WRF stops or does something else. It also makes several MPI
ranks per node choose their GPU by node-local rank. It covers 6 commits (not counting merges) from `v1.2.0` (db0ea0a)
to the 1.2.1 release commit. The 1.2.0 notes follow below.

## Fixed

- **Tiles with the cumulus diagnostics** (`run.tiles` with `cu_diag = 1`, Grell-Freitas / Grell-3D): the tile
  threads shared convtrans_prep's averaging counter; it is now one per tile thread and the tiled run equals the
  untiled one (new suite case `real_a05g_r8_fp64_cpu_1h_t2x2`). The 1.2.0 limitation is gone.
- **CPPWRF's own restart files** (`restart_<step>.nc`, now format version 5; version 4 files are refused): a resumed
  run continues the uninterrupted one bit for bit also with buckets, `prec_acc_dt`, `output_diagnostics`,
  `grid_fdda`, `sst_update`, the Grell-Freitas / Grell-3D averaging and Noah-MP's crop and land-point state.
- **Runs resumed from wrfrst files** take the history's phy_init fields (THC, LU_STATE, ...) from the restart file,
  as wrf.exe does; a resumed two-way nested parent wrote its wrfinput values before.
- **Options as WRF:** Noah with NLCD40 remaps the urban categories 23 / 25 to 24; `cppwrf_real` stops on the
  cross-domain physics mismatches real.exe stops on; the urban model stops on `use_wudapt_lcz = 1` without LCZ
  classes; the translator rejects `iofields_filename` changes of `i:10`; `phys.num_soil_layers` follows
  `sf_surface_physics` (the slab and RUC read 5- / 6-layer soil fields into 4-layer arrays before).
- **Tooling:** the `CPPWRF_KTIME` table and the `CPPWRF_VM_DUMP` flag are thread-safe with tiles; the FP64 builds
  call the host's float libm again (the glibc 2.41 ports belong to the FP32 executables and `cppwrf_real`);
  test_glibc_mathf compares the ports with the system libm.

## Changed

- `phys.sst_update = 1` needs `phys.auxinput4_interval` (WRF stops without it; the translator writes it).
- `time.interval_seconds` of the adaptive time step defaults to the wrfbdy file's interval.

## Added

- **MPI on CUDA:** a rank's GPU is chosen by its node-local rank (`CPPWRF_RANK_DEVICES=d0,d1,...` or round robin over
  the visible devices); ranks that share a GPU split its work-buffer budget and size their buffers for their own
  patch. Several ranks on one GPU were run on an RTX 2060 (P1 and P4, 2 and 4 ranks) and equal the one-rank run
  ([MPI.md](MPI.md)).

## Verification

| Where | Result |
|---|---|
| CPU CI at 4a57df7 (GitHub-hosted runners, Debian 13 container, run 44908377629) | suite PASS 387 FAIL 0 SKIP 0 (with the new `real_a05g_r8_fp64_cpu_1h_t2x2` and the 44 `cpu_sp` cases); WRF output files 42; ideal files 14; differential tests 32 / 32; ctest 36 / 36 |
| GPU: Colab G4 at 4a57df7 (NVIDIA RTX PRO 6000 Blackwell Server Edition, sm_120, CUDA 13.0), 2026-11-21 | CUDA FP64 338 / 338; CUDA FP32 identity 44 / 44 at tolerance 0; fast CUDA FP32 44 / 44 within the measured tolerances; ctest 38 / 38 (FP64) and 39 / 39 (FP32); device glibc math proof identical |

How the counts relate (`tests/verify/wrf_suite.py --list` at 4a57df7): the suite defines 928 cases, 478 CPU FP64
(154 of them `--slow`), 319 CUDA FP64, 43 CUDA FP32, 44 `cpu_sp` and 44 `cuda_sp_id`, one more CPU FP64 case than
1.2.0 (`real_a05g_r8_fp64_cpu_1h_t2x2`). The CI's 387 checks are the other 324 CPU FP64 cases, 18 restart checks,
the legacy `straka_wrf` RMS check and the 44 `cpu_sp` cases; the G4's 338 CUDA FP64 checks are the 319 cases, 18
restart checks and the legacy `straka_wrf_cuda` RMS check. The legacy checks used 1e-4 K against WRF real*4. The
FP64 cases against WRF real*8 and the `cpu_sp` cases used tolerance 0.

The commits after 4a57df7 change documentation and version strings only.

## Known limitations

As 1.2.0, without the tiles limitation; the restart limits that remain (the urban model's restart, CPPWRF's own
restart files with nests, the adaptive time step or `tmn_update`, all refused with an error) are listed in
[STATUS.md](STATUS.md).

# CPPWRF 1.2.0 release notes

CPPWRF 1.2.0 is a C++20 / CUDA port of WRF-ARW v4.8.0. As before, the CPU FP64 and CUDA FP64 builds reproduce WRF
v4.8.0 real*8 bit for bit in every verified configuration, and their results are unchanged from 1.1.1. New in this
release: the FP32 build is bit-identical to WRF v4.8.0 real*4 on 24 configurations, on the CPU and, with an opt-in
CUDA build, on the GPU, and its result no longer depends on the host's libm. It covers 31 commits (not counting
merges) from `v1.1.1` (7629981) to `main` 0bc4652. The 1.1.1 notes follow below.

## Highlights

- **FP32 bit-identical to WRF real*4.** The CPU FP32 build (`-DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=OFF`) gives the output of stock WRF
  v4.8.0 real*4 (gfortran, WRF's default real*4 build), every history variable and every bit, on 24 configurations:
  P1, P2, P3, P4, P9, Noah-MP (NMP1), Thompson (P6), MYNN, the aerosol-aware Thompson (C01), WDM6, WDM5, Morrison
  with hail and with graupel (MORR, MORG), the gravity wave drag (G2), the one-way nest N1, the two-way nest N3,
  monotonic advection on N3 (MON3), Kessler, ACM2 + Pleim-Xiu, QNSE, Tiedtke, New Tiedtke, the Dudhia shortwave and
  the slab LSM. [FP32_IDENTITY.md](FP32_IDENTITY.md) is the full description: the method, the build switches, the case list, the
  ported glibc functions and what is not identical yet.
- **The same bits on the GPU:** the CUDA FP32 identity build (`-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF
  -DCPPWRF_CUDA_FP32_IDENTITY=ON`) gives the CPU FP32 build's results, and so WRF real*4's on these configurations.
  It turns FMA contraction off in every kernel and runs glibc 2.41's float functions on the device. On an RTX 2060
  it costs 3 % of kernel time on P4. The default CUDA FP32 build stays the fast one, checked against measured
  tolerances ([FP32_ACCURACY.md](FP32_ACCURACY.md)).
- **FP32 independent of the host's libm:** the FP32 executables define glibc 2.41's float functions themselves
  (src/core/glibc_mathf_host.cpp), each proven equal to glibc 2.41's libm on every float input. Binaries built on
  Ubuntu 24.04 (glibc 2.39) reproduce the WRF real*4 references, which were made against Debian 13's glibc 2.41.
- **GPU performance work with the same results:** fewer kernels and less memory traffic in the RK3 step, the vertical
  solve, the nest feedback, Noah, RRTMG LW and the surface driver (Changed). FP64 output is bit-identical to before.

## Added

- **CPU FP32 identity with WRF v4.8.0 real*4.** The FP32 build rounds where WRF real*4 rounds: start_em's base state,
  the lateral boundary coefficients, Noah's initialisation, history T, the initialisation constants of WSM6,
  Thompson, WDM5 / WDM6 and Morrison, the MYNN surface layer's tables, moist_physics_prep_em's R_v/R_d, the nest start
  (blend_terrain, adjust_tempqv, press_adj) and the feedback (copy_fcn's average, sm121, smdsm). gfortran's vectorised
  loops call glibc libmvec's 4-lane SSE4 float functions (expf, logf, powf, sinf, cosf, atanf); CPPWRF ports them lane
  by lane (src/core/libmvec_f4.hpp) and calls them for the same loop iterations.
- **Suite backend `cpu_sp`** (`tests/verify/wrf_suite.py --cpu-sp BIN`): 44 cases, the 24 configurations above at
  1 h and 20 of them also over 3 minutes with history every step (every minute on the nests of N3 and MON3),
  compared with WRF real*4 history files at tolerance 0. New data tars fp32id_data.tar, fp32id2_data.tar,
  fp32id3_data.tar and fp32id4_data.tar hold the new WRF real*4 references; the 1 h references of P1, P2, P3, P9 and
  NMP1 are earlier real*4 runs in suite_data.tar.
- **CUDA FP32 identity build**, CMake option `CPPWRF_CUDA_FP32_IDENTITY` (default `OFF`; needs `CPPWRF_ENABLE_CUDA=ON`,
  `CPPWRF_DOUBLE=OFF` and `CPPWRF_CUDA_GLIBC_MATH=ON`): `--fmad=false` in every kernel, glibc 2.41's scalar float
  functions on the device (from libm's FMA variants and from CORE-MATH's correctly rounded sources), glibc's double
  functions as in the CUDA FP64 build, libmvec's 4-lane float functions with the CPU build's lane rule, and
  `Reducer::sum` in the CPU build's order. It installs as the `gpu-fp32` flavour.
- **Suite backend `cuda_sp_id`** (`--cuda-sp-id BIN`): the 44 `cpu_sp` cases on the GPU (`..._cuda_id...`) against
  the same WRF real*4 references at tolerance 0.
- **Proofs of the math ports:** tools/glibc_mathf_proof.cpp (each port against glibc 2.41's libm on every float input,
  2^32 pairs plus special values for powf and atan2f), tools/glibc_mathf_proof_cuda.cu (the device against the host),
  test_libmvec_f4 and test_glibc_mathf in ctest; the ctest `fp32_host_libm` checks that the FP32 `cppwrf` imports none
  of the float functions it defines.

## Changed

- **GPU performance** (the same operations in the same order; FP64 bit-identical on the Colab G4, 338 / 338 checks at
  b2d320c):
  - KWSolve carries the neighbour level of w in a register; pi = 4 atan(1) is computed once on the host.
  - An RK3 step with microphysics and lateral boundaries runs calc_p_rho_phi once, as WRF's solve_em does.
  - The nest feedback synchronises the device only when CUDA graphs are off, or at the run's last root step.
  - Noah reads its parameter tables through a device pointer instead of a by-value copy in the kernel arguments.
  - RRTMG LW's batch kernel forms the band sums and the level fluxes in registers.
  - The surface driver no longer zeroes u_phytmp / v_phytmp.

  On the G4 the 1 h stepping times stayed within a second (P4 FP64 9 s; N3 FP64 16 -> 15 s; P4 FP32 3 s; N2 FP32
  3 -> 2 s); the gains showed on the smaller RTX 2060. A change of NSSL's kernel launch in the same work made NSSL
  3 to 8 times slower on the G4 (P4N18 1 h: 47 -> 135 s FP64, 19 -> 165 s FP32) and was reverted: NSSL keeps 1.1's
  launch. No new benchmark was run; the numbers of [PERF.md](PERF.md) and README.md are those of 1.1.
- **FP32 results:** the FP32 builds now round as WRF real*4 does in the places listed under Added, so their output
  differs from 1.1.1's. The fast CUDA FP32 build shares these code paths; its suite tolerances are unchanged. The
  FP64 builds are unchanged.

## Fixed

- **FP32 results depended on the host's libm.** glibc 2.40 and 2.41 replaced several float functions with CORE-MATH's
  correctly rounded ones; an FP32 build on Ubuntu 24.04 (glibc 2.39) differed from WRF real*4 from t = 0. The FP32
  executables (`cppwrf`, `cppwrf_real`; the CPU build and the host code of the CUDA builds) now define glibc 2.41's
  expf, logf, powf, sinf, cosf, sincosf, tanf, atanf, atan2f, asinf, acosf, sinhf, tanhf, log10f, erff and tgammaf
  themselves. On a Colab G4 (Ubuntu-built binaries: gcc 13.3, glibc 2.39) the FP32 cases failed before this change
  and pass after it.

## Verification

Full CPU CI on 0bc4652 (GitHub-hosted runners, Debian 13 container, run 44860146094) and the GPU proofs:

| Check | Result |
|---|---|
| `tests/verify/wrf_suite.py`: CPU FP64 and CPU FP32 (`cpu_sp`) | PASS 386, FAIL 0, SKIP 0 (342 CPU FP64 checks and the 44 `cpu_sp` cases) |
| WRF output files (wrfout / wrfrst values, attributes, metadata) | PASS 42 |
| Ideal-case output files | PASS 14 |
| Differential tests against WRF's compiled Fortran (`ctest -L diff`) | PASS 32 / 32 |
| ctest | PASS 35 / 35 |
| Host-libm independence: Colab G4, NVIDIA RTX PRO 6000 Blackwell Server Edition (sm_120), CUDA 13.0, binaries built on Ubuntu 24.04 (gcc 13.3, glibc 2.39), 2026-11-21 | `cpu_sp` 44 / 44 and `cuda_sp_id` 44 / 44 at tolerance 0 |
| GPU: Colab G4 at 0bc4652 (NVIDIA RTX PRO 6000 Blackwell Server Edition, sm_120, CUDA 13.0), 2026-11-21 | CUDA FP64 338 / 338 (319 cases, 18 restart checks, legacy `straka_wrf_cuda` RMS check); CUDA FP32 identity (`cuda_sp_id`) 44 / 44 at tolerance 0; fast CUDA FP32 44 / 44 within the measured tolerances; ctest 37 / 37 (FP64) and 38 / 38 (FP32); device glibc math proof identical |

How the suite counts relate (`tests/verify/wrf_suite.py --list` at 0bc4652): the suite defines 927 cases, 477 CPU
FP64, 319 CUDA FP64, 43 CUDA FP32, 44 CPU FP32 (`cpu_sp`) and 44 CUDA FP32 identity (`cuda_sp_id`), and 18 restart
configurations, each with a CPU and a CUDA FP64 check. The CI's 342 CPU FP64 checks are, as in 1.1, the 323 CPU FP64
cases outside `--slow`, the 18 CPU restart checks and the legacy `straka_wrf` RMS check; the 154 slow CPU cases run on
request. The legacy checks used 1e-4 K against WRF real*4. The FP64 cases against WRF v4.8.0 real*8 and the `cpu_sp`
cases against WRF v4.8.0 real*4 used tolerance 0. The `cuda_sp_id` cases also all passed on an RTX 2060 (sm_75)
during development ([FP32_IDENTITY.md](FP32_IDENTITY.md)).

## Known limitations

- **Tiles with the cumulus diagnostics:** `run.tiles` (host threads of one process) together with `cu_diag = 1`
  (Grell-Freitas, Grell-3D) shares one process-wide counter of convtrans_prep's averaging between the tile threads;
  such a run is not checked and should not be used. One tile, or MPI ranks, are not affected.
- **The fast CUDA FP32 build** (the default) is not bit-identical to anything: FMA contraction and CUDA's math
  library. It is checked against WRF with measured tolerances ([FP32_ACCURACY.md](FP32_ACCURACY.md)).
- **On the identity build's device** hypotf is CUDA's (no FP32 code calls it).
- **FP32 identity needs a WRF real*4 reference:** only the configurations of [FP32_IDENTITY.md](FP32_IDENTITY.md) are checked bit for
  bit. Other configurations are checked against WRF real*8 with tolerances, or not at all in FP32.
- **Not covered by FP32 identity:** moving nests, more than two domains, vertical refinement, restarts, and the
  options listed in [FP32_IDENTITY.md](FP32_IDENTITY.md), "What is not identical yet".
- **The WRF reference compiler:** the references are gfortran builds of WRF; WRF built with other compilers (or with
  AVX2, whose loops call 8-lane functions) is not covered.
- **MPI:** several GPUs and several nodes have not been run. Several MPI ranks on one GPU are not proved
  ([MPI.md](MPI.md)).
- The limitations of 1.1.0 below otherwise hold (scheme scope, the N3 72 h comparison, the options not ported).

## Outlook

Next come a new benchmark report against WRF on current hardware, runs on several GPUs, and later a port to AMD GPUs
through HIP.

## Requirements

As 1.1.0: a C++20 compiler, CMake >= 3.24, OpenMP and NetCDF-C. For the GPU builds, the CUDA toolkit >= 12.1 and an
NVIDIA GPU of compute capability 7.0 or later. An MPI library for `-DCPPWRF_MPI=ON`. Python 3 with `netCDF4` and
`numpy` for the tools.

---

# CPPWRF 1.1.1 release notes

CPPWRF 1.1.1 is a fix release of 1.1.0. Model results are unchanged: the CPU FP64 and CUDA FP64 builds give the same
output as 1.1.0 for every namelist 1.1.0 runs.

## Added

- **`cppwrf_real`: TAVGSFC input** (`FLAG_TAVGSFC = 1`), as real.exe uses it: the surface pressure of `sfcp_to_sfcp`
  (sfcprs2's ez_method), the SST and skin temperature of inland-lake points, the SST repair of water points without
  lake information (`ISLAKE = -1`), the slab's TMN and its terrain adjustment. `use_tavg_for_tsk` stops only when the
  input has neither TSK nor TAVGSFC, as in WRF.
- **`cppwrf_real`: surface pressure from PMSL** (sfcprs) when the met_em files have no PSFC or no SOILHGT, with WRF's
  850 / 700 / 500 hPa lapse rates, its fallback without those levels, and the TAVGSFC variant.
- Both are compared with WRF v4.8.0 real.exe (real*8) at tolerance 0 in eight new runs of ctest `real_vs_wrf_runs`
  (wrfinput and wrfbdy identical): V111TAV, V111TAVT (`use_tavg_for_tsk`), V111TS2P (`sfcp_to_sfcp`), V111TSLAB (the
  slab), V111TNL (`ISLAKE = -1`), V111PMS (no PSFC), V111PMT (no PSFC, with TAVGSFC), V111NSH (no SOILHGT).

## Fixed

- **Translator:** a namelist with cumulus or radiation physics but no surface layer and land surface model was
  translated, and `cppwrf` then stopped at its start. It is now an error at translation time with the model's
  message. wrf.exe runs such namelists; CPPWRF's column physics needs both schemes ([USER_GUIDE.md](USER_GUIDE.md), "Rejected
  Options and Why").

## Verification

Full CPU CI on the release commit's parent ade4b90 (GitHub-hosted runners): suite PASS 342, WRF output files 42,
ideal-case files 14, differential tests 32 / 32, ctest 33 / 33 (real_vs_wrf_runs: 22 WRF real.exe runs), all at
tolerance 0. The CUDA code is unchanged from 1.1.0 (its G4 proof holds).

---

# CPPWRF 1.1.0 release notes

CPPWRF 1.1.0 is a C++20 / CUDA port of WRF-ARW v4.8.0. As in 1.0.0, the CPU FP64 and CUDA FP64 builds reproduce
WRF v4.8.0 real*8 bit for bit in every verified configuration. This release adds microphysics, cumulus, PBL,
land-surface, urban and advection options, domain decomposition with MPI ranks, drop-in replacements for `wrf.exe`
and `real.exe`, Noah-MP option values and terrain options, `cppwrf_real` support for more met_em inputs, the fixes
of a code audit against WRF v4.8.0, and single-precision RRTMG in CUDA FP32 builds. It covers 208 commits (not counting
merges) from `v1.0.0` (e849149) to `main` 78e46c2. The 1.0.0 notes follow below.

## Highlights

- **New schemes, each compared with WRF v4.8.0 real*8 at tolerance 0 (CPU FP64 and CUDA FP64):** WSM3, WSM5, WDM5,
  WDM6, NSSL 2-moment and P3 (one ice category) microphysics; Betts-Miller-Janjic, Grell-3D ensemble and multi-scale
  Kain-Fritsch cumulus; QNSE PBL and surface layer with the EDKF mass flux; BouLac PBL; RUC land surface model;
  single-layer urban canopy model; skin SST and deep soil temperature update; monotonic and WENO advection.
- **Noah-MP option values beyond the defaults** (dynamic vegetation, runoff including VIC and Xinanjiang, the
  wetland model, snow, radiation, soil and glacier options) and **terrain options** (YSU `topo_wind` 1 / 2,
  `slope_rad`, `topo_shading`), verified the same way.
- **Code review fixes:** a code audit against WRF v4.8.0 found namelist options that were silently
  dropped, GPU-only defects, halo and boundary defects of decomposed runs, restart state that was not carried, and
  `cppwrf_real` paths that refused or misread common met_em inputs. Each finding was checked against WRF's source and
  runs; the confirmed ones are fixed and have suite cases or WRF real.exe references (see Fixes).
- **Restart chains:** a new check resumes a run from WRF's wrfrst and from CPPWRF's own restart file at a mid-run
  step and requires every later output frame and restart file to equal the straight run, bit for bit.
- **Domain decomposition and MPI:** a domain and its nests run as P x Q patches, each holding its own memory, as
  thread tiles or as MPI ranks (`-DCPPWRF_MPI=ON`). Every worker count and layout gives the same bits.
- **Drop-in use in a WRF run directory:** `cppwrf-wrf`, `cppwrf-realexe` and `cppwrf-check` replace `wrf.exe` and
  `real.exe` and use WRF's file names, `rsl` logs and `SUCCESS COMPLETE WRF`.
- **Performance:** RRTMG LW / SW compute in single precision in CUDA FP32 builds. CUDA FP64 and all CPU builds are
  unchanged. On the Colab G4, GPU FP32 runs P4 72 h 2.0x faster and N3 24 h 1.65x faster than the GPU FP32 build
  with RRTMG in double precision (the build before this change).
- **Packaging and tools:** `cmake --install`, CPack tarballs, Docker / Apptainer / Spack recipes, the `cppwrf`
  Python package, `cppwrf-compare`, `cppwrf-bench`, `cppwrf-fit`, `cppwrf-post` and `cppwrf-verify-obs`.

## New physics and dynamics options

Every option below is verified: its whole-model output equals WRF v4.8.0 real*8 at tolerance 0 in the named suite
cases. `data/option_tiers.txt` has no rows at 78e46c2, so no option is below the verified tier.

### Microphysics (`&physics mp_physics`)

| Value | Scheme | Scope | Suite cases |
|---|---|---|---|
| 3 | WSM3 (module_mp_wsm3.F) | real data; not with `do_radar_ref = 1` or ideal cases | W3 |
| 4 | WSM5 (module_mp_wsm5.F) | real data; not with `do_radar_ref = 1` or ideal cases | W5 |
| 14 | WDM5 (module_mp_wdm5.F), `ccn_conc` | real data, one domain; not with `do_radar_ref = 1` | D5 |
| 16 | WDM6 (module_mp_wdm6.F), `hail_opt` 0 / 1, `ccn_conc` | real data, one domain; not with `do_radar_ref = 1` | D6, D6H, D6C |
| 18 | NSSL 2-moment with hail, CCN and graupel / hail volume (module_mp_nssl_2mom.F), default `nssl_*` options | real data, one domain, no decomposition in x | N18, N18V |
| 17 | NSSL as WRF's check_a_mundo maps it (= 18 with its defaults) | as 18 | N17 |
| 50 | P3, one ice category, constant droplet number | real data, one domain; not with `do_radar_ref = 1` | P3MP |
| 51 | P3, one ice category, predicted droplet number | as 50 | P3NC |

New fields: QNCCN / QNCLOUD / QNRAIN (WDM), QHAIL, QNDROP, QNHAIL, QVGRAUPEL, QVHAIL, HAILNC / HAILNCV (NSSL),
QIR / QIB, TH_OLD / QV_OLD (P3). Still rejected: Milbrandt-Yau (9), NSSL 19 / 21 / 22 and non-default `nssl_*`
options, WSM7 (24), WDM7 (26), Morrison with aerosols (40), P3 52 / 53, WSM6R (106).

### Cumulus (`&physics cu_physics`)

| Value | Scheme | Options | Suite cases |
|---|---|---|---|
| 2 | Betts-Miller-Janjic (module_cu_bmj.F) | `bmj_rad_feedback` (per domain), `cudt` | P9BMJ, P4BMJ, P4BMJF, P4BMJFI0 |
| 5 | Grell-3D ensemble (module_cu_g3.F) | `ishallow` 0 / 1, `clos_choice` 0-16, `cugd_avedx` 1 / 3 | G3P8, G3P4, G3P4A3 |
| 11 | Multi-scale Kain-Fritsch (module_cu_mskf.F) | `aercu_opt = 0`, `kf_edrates = 0`, `cudt`; nests | M4, M4C5, M9, M3N |

Still rejected: KF-CuP (10), Grell-Devenyi (93), old Kain-Fritsch (99).

### PBL, surface layer, land surface, urban

| Option | Values | Scope | Suite cases |
|---|---|---|---|
| `bl_pbl_physics` / `sf_sfclay_physics` | 4 / 4 (QNSE), `mfshconv` 0 / 1 (EDKF mass flux, WRF's default 1) | `fractional_seaice = 0` | Q1, Q4, Q1M, Q4M |
| `bl_pbl_physics` | 8 (BouLac) | over surface layer 1 or 2; no BEP terms | BL1, BL4, BL9 |
| `sf_surface_physics` | 3 (RUC LSM), `num_soil_layers` 6 / 9 | with `sf_sfclay_physics` 1 or 2; one domain; input from WRF's real.exe; not with mosaic, `fractional_seaice`, `sst_update` | RUC4, RUC4J |
| `sf_urban_physics`, `use_wudapt_lcz` | 1 (single-layer UCM); 0 / 1 (URBPARM.TBL / URBPARM_LCZ.TBL) | Noah only, one domain, no restart, default table options | U4, U4L |
| `sst_skin`, `tmn_update`, `lagday` | 1; 1; any but 1 | Noah only | SKV, SKU, SKN |

Noah-MP (`sf_surface_physics = 4`), option values new in 1.1: `dveg` 1-9, `opt_crs` 2, `opt_btr` 2 / 3,
`opt_runsrf` / `opt_runsub` 1, 2, 4, 6 (VIC), 7 (Xinanjiang), `opt_sfc` 2, `opt_frz` 2, `opt_inf` 2, `opt_rad` 1 / 2,
`opt_alb` 1, `opt_snf` 2-5, `opt_tbot` 1, `opt_stc` 2 / 3, `opt_gla` 2, `opt_rsf` 2-4, `opt_tksno` 2-5,
`opt_compact` 1, `opt_scf` 2, `opt_wetland` 1 (Zhang 2022), `soiltstep` (suite cases N*, X4*, V*, NMP1, V3).
`opt_runsrf` / `opt_runsub` 5 and 8, `opt_infdv`, `opt_alb` 3, `opt_soil` 2-4, crops, irrigation, tile drainage,
`opt_wetland` 2 and `dveg` 10 stay errors.

Terrain (`&physics`): `topo_wind` 1 / 2 with YSU, `slope_rad` 1, `topo_shading` 1 with `shadlen`; real data, one
domain, fixed time step; `topo_shading` not with tiles or MPI ranks (suite cases TW1, TW2, TW4, SR1-SR4).

Still rejected: Shin-Hong (`bl_pbl_physics = 11`), BEP / BEP+BEM (`sf_urban_physics` 2 / 3), the lake model, the
Pleim-Xiu, CLM and SSiB land surface models.

### Advection (`&dynamics`)

| Option | New values | Suite cases |
|---|---|---|
| `moist_adv_opt`, `scalar_adv_opt`, `tke_adv_opt` | 2 (monotonic; needs `h_sca_adv_order = 5`, `v_sca_adv_order = 3`), 3 (WENO), 4 (positive-definite WENO) | MO4, MOK4, MOMY, MON3, WE4, WP4, WK4, WMY, WN3 |
| `momentum_adv_opt` | 3 (WENO) | WM4, WN3 |

### Domain decomposition and MPI

- `run.tiles = PxQ` now also with nests. Each tile holds its patch and a 3-point halo; tile 0 writes the output.
- MPI ranks: build with `-DCPPWRF_MPI=ON` (off by default) and run under `mpirun -np N`. Set the layout with
  `run.ranks = PxQ` or `CPPWRF_RANKS`, and the GPUs of a CUDA build with `CPPWRF_RANK_DEVICES`. A real-data start
  reads only the worker's window of wrfinput's 3-D variables.
- The CPU FP64 result is the same for every worker count and layout. This was checked on one machine: 1 to 8 ranks
  in 13 layouts on eight cases, 53 suite cases in three layouts, and up to 48 ranks against the one-process run
  ([MPI.md](MPI.md)).

## Performance

- **RRTMG in single precision (CUDA FP32 only).** RRTMG's real kind `rb` (WRF's kind_rb, src/phys/ra_rrtmg_common/
  parkind.hpp) is `float` in CUDA FP32 builds, as in WRF real*4, and `double` in CUDA FP64 and every
  CPU build. CUDA FP64 output is unchanged (tolerance 0), and CPU FP32 output was byte-identical at that change.
  GPU FP32 output bytes change. Its distance from WRF real*8 stays at WRF real*4's level (P4 72 h, N3 24 h). GPU
  FP32 on the Colab G4: P4 72 h 2.0x and N3 24 h 1.65x faster than the same build with RRTMG in double precision.
  The RRTM longwave stays in double.
- **FP32 math in CUDA builds.** WSM6, the nest interpolation (SINT, boundary slabs) and the `vm` math functions
  have float paths in CUDA FP32 builds. MYNN-EDMF's DOUBLE PRECISION locals stay double, as in WRF real*4. FP64
  builds are unchanged. (A later change, under Fixes, makes CPU FP32 take the same single-precision paths.)
- **GPU memory.** The column arrays of Tiedtke, New Tiedtke, Grell-Freitas-Li and GWDO (FP32 and FP64), and of
  Kain-Fritsch and MYJ (FP64), moved from the kernels' stack frames to a column work buffer. On an RTX PRO 6000,
  peak memory of a 1 h run on 120 x 90 x 45 is 4.7-15 GB lower (WRF's CONUS suite in FP64: 20.7 -> 8.7 GB). Every
  verified suite fits a 6 GB GPU in FP32 and FP64. The moved kernels are up to 11 % (FP64) and 30 % (FP32) slower
  on the RTX PRO 6000, and the steps of Grell-Freitas and Tiedtke runs 3-7 % slower. Results are unchanged.
- `CPPWRF_DEVICE_MEMORY_MIB=N` sizes the work buffers as for a device with N MiB of memory.
- **Benchmark.** No new benchmark was run for 1.1.0. The latest one is the rerun at c9c95c5 on the Colab G4
  (stepping time per simulated hour, before the RRTMG FP32 change): GPU FP32 is 5.1x to 10.3x faster than WRF
  real*4 at its best MPI layout, and GPU FP64 is 3.1x to 6.0x faster than WRF real*8 ([PERF.md](PERF.md)). A new
  benchmark will come with a later release.

## Verification

Full CPU CI run on 78e46c2 (GitHub-hosted runners, AMD EPYC, run 44689341507) and the GPU
proof on the Colab G4:

| Check | Result |
|---|---|
| `tests/verify/wrf_suite.py`, CPU FP64 | PASS 342, FAIL 0, SKIP 0 |
| WRF output files (wrfout / wrfrst values, attributes, metadata) | PASS 42 |
| Ideal-case output files | PASS 14 |
| Differential tests against WRF's compiled Fortran (`ctest -L diff`) | PASS 32 / 32 |
| ctest (includes `real_vs_wrf_runs`: `cppwrf_real` against WRF real.exe on 14 runs) | PASS 33 / 33 |
| GPU: Colab G4, NVIDIA RTX PRO 6000 Blackwell Server Edition (sm_120), CUDA 13.0, at fb158f3 (the model code of 78e46c2) | CUDA FP64 suite PASS 338, FAIL 0; device glibc math proof identical; ctest 35 / 35 in the FP64 and in the FP32 CUDA build; CUDA FP32 suite 44 runs within their measured tolerances (see below) |

How the suite counts relate (tests/verify/cases at 78e46c2): the suite defines 839 cases, 477 CPU FP64, 319 CUDA
FP64 and 43 CUDA FP32, and 18 restart configurations, each with a CPU and a CUDA FP64 check.
- CPU: 154 of the 477 CPU FP64 cases are `--slow`: the 9 runs of 24 h, 30 h and 72 h, and 145 Noah-MP option cases
  whose reference data do not fit on one GitHub runner next to the rest. The CI's 342 checks are the other 323
  cases, the 18 CPU restart checks and the legacy `straka_wrf` RMS check. The slow cases run on request (`wrf_suite.py --slow`) and
  were not part of this CI run.
- CUDA FP64: the G4's 338 checks are all 319 `cuda_dp` cases (including the 137 slow ones, the CUDA twins of the
  Noah-MP option cases), the 18 GPU restart checks and the legacy `straka_wrf_cuda` RMS check.
- CUDA FP32: the 44 runs are the 43 `cuda` cases and `restart_p1_fp32_cuda`.
- v1.0.0 had 242 cases (153 CPU FP64, 71 CUDA FP64, 18 CUDA FP32; 8 slow) and 17 restart configurations.

The FP64 cases against WRF v4.8.0 real*8 used tolerance 0. The legacy RMS checks used 1e-4 K against WRF real*4.

fb158f3 and 78e46c2 have the same model code: 78e46c2 only adds the CPU case N3M and changes two FP32 tolerances.
In the G4 run, ACM7's W (relative L2 3.02e-2) was just above its earlier tolerance of 3e-2, and Q4's U and QV had
moved up as well (6.5e-4, 5.6e-4). The FP32 tolerances of ACM7 (W) and Q4 (U, QV) were then set to about 3x those
measured values (tests/verify/cases/28_acm.py, 41_qnse.py), so all 44 FP32 runs are within their tolerances. The
FP32 distances changed because of the FP32 fixes of this release ([FP32_ACCURACY.md](FP32_ACCURACY.md), section 1.1.0).

The `real_vs_wrf_runs` test compares `cppwrf_real` with WRF's real.exe on four runs (plain P1 met_em,
`lagrange_order` 1, `default_soiltype`, VAR_SSO input) and ten met_em input variants: sea ice with SST (two runs),
no inland-lake category (`ISLAKE = -1`), specific humidity (with `use_sh_qv` false and true), no GHT, top-down
levels, `sfcp_to_sfcp`, pass-through fields and soil water. For the variant without an inland-lake category, WRF's
own wrf.exe stops on that artificial input ("too many input landuse types"), so only real.exe's output is compared.

The conditions of bit identity are those of 1.0.0 (below): WRF v4.8.0 built with gfortran 14.2 and glibc 2.41 and run
in one process, `configure -r8`, and WRF-4.8.0-r8d8 (`-fdefault-real-8 -fdefault-double-8`) for the schemes with
DOUBLE PRECISION variables (Thompson, MYNN, radar reflectivity, New Tiedtke, Grell-Freitas, WENO advection, NSSL, P3).

New suite coverage since 1.0.0:
- Every new scheme above has CPU FP64 and CUDA FP64 cases against WRF real*8, most with a run restarted at 30 min.
  Each scheme's column or patch driver is bit-identical to WRF's compiled routine: tests/phys/mp_wsm35, mp_wdm,
  mp_nssl, mp_p3, cu_bmj, cu_g3, cu_mskf, bl_qnse, bl_mfshconv, bl_boulac, lsm_ruc, sf_urban, and tests/dyn/advection.
- Coverage cases for option values that had no case before: `cldovrlp` 1, 3, 4 (`idcor` 1), 5; `icloud` 0;
  `diff_6th_opt` 1; `km_opt` 3 with `diff_opt` 1 and 2; `tke_adv_opt` 0; `moist_adv_opt` / `scalar_adv_opt` 0;
  `bl_mynn_cloudpdf` -1 / -2.
- Nests: N3F1 (land use of d02 differing at the fed-back points) and N3M (MYNN on the two-way nest with `km_opt`
  4 / 2). N3M's first WRF reference came from the stock `-r8` build, which computes MYNN's DOUBLE PRECISION locals in
  real*16; like every MYNN case it now uses WRF-4.8.0-r8d8 (`-fdefault-real-8 -fdefault-double-8`) and is
  bit-identical.
- WRF's clock: P4D16 (30 h, dt 16 s) and N3D50 (nest step 50/3 s). Restart alarm: RSA and its resumed runs.
- Order and initialisation checks: reversed and i-outer serial launch order, and a pattern-initialised,
  bounds-checked build. NVIDIA compute-sanitizer (memcheck, racecheck, initcheck, synccheck) passed on CUDA FP64 and
  FP32 builds.
- The CPU FP64 suite runs on GitHub-hosted runners on every push to `main` (`tools/ci/ci_submit.sh` for any local
  commit). The reference data are public assets of the cppwrf-data repository. The GPU suite runs on a Colab G4
  once per release.

## Fixes

From the code review (every finding verified against WRF v4.8.0's source and runs before it was fixed):
- **Namelist options WRF honours that were dropped:** `scalar_adv_opt` without physics, a nest's
  `diff_6th_factor`, per-domain scalar advection orders, nest start / end dates, `sst_update` without the column
  physics; `cppwrf_real` now stops on lake, PWP ocean and sea-ice input options instead of ignoring them.
- **GPU paths:** MSKF's out-of-range levels and `NINT` as on x86-64 on the device; WENO weights and eps in double as
  WRF's DOUBLE PRECISION locals (no NaN in FP32); NSSL over the worker's rows with a bounded work space.
- **Decomposed runs:** the scalars' halo exchanged after `spec_bdy_final`; the periodic wrap of short directions;
  `diff_opt 2` stresses at the halo point beyond a symmetric side; the base state's halos after a wrfrst start.
- **Restart:** the restart files now carry the state WRF carries that was missing (O3RAD, HRANG, DECLIN / SOLCON,
  URATX / VRATX / TRATX, RA / RS, GWDO tendencies, Kain-Fritsch's SHALL, AKPBL); CPPWRF's own restart file
  (format 4) also holds WW / WW_M / PHP / ALT and, for one-patch runs, the halo points, so a resume equals the
  straight run.
- **`cppwrf_real` with met_em input from other sources:** sea ice together with an SST field (the skin and soil
  temperatures at the ice points, which could differ by up to 16 K), land use without an inland-lake category
  (`ISLAKE = -1`, e.g. USGS 24 or MODIS 20), specific-humidity and mixing-ratio input (`FLAG_SH` / `FLAG_QV`,
  `use_sh_qv`), `sfcp_to_sfcp` and top-down level input, GHT rebuilt when it is missing, and the met_em fields
  real.exe copies through (CANWAT, LAKE_DEPTH, FRC_URB2D, ...). The met_em level and dimension checks of WRF's
  input_wrf.F, bounds-checked reads, and WRF's stop on a non-monotonic reference pressure on the hybrid coordinate.
  Ten new WRF real.exe references cover these inputs, each identical. Surface pressure from PMSL alone is refused.
- **Namelist checks:** values that `wrf.exe` runs differently or refuses (per-domain physics, `sf_surface_physics
  = 0` with a surface layer, `num_soil_layers` derived as check_a_mundo does, `wif_input_opt`, MSKF's `icloud`) are
  refused or derived by the translator and the model as WRF does. The wrfout / wrfrst global attributes and the
  stream contents (`iofields` files, auxiliary streams) follow WRF's output for the checked namelists.
- **Nests:** the parent's physics initialisation after the first feedback, scalars paired by name in the force and
  feedback steps, and refusal of per-domain physics WRF does not run.
- **FP32 builds follow WRF real*4 more closely:** the RRTMG tables as real*4 builds them, Thompson's double tables
  and process rates, MSKF's momentum transport, P3's double temporaries, julian from the double day of year, and
  WRF's single-precision constants (small step, sfclayrev, NSSL, Noah-MP, RRTMG SW heating). CPU FP32 now uses the
  same single-precision paths as CUDA FP32. FP64 output is unchanged.
- **GPU paths:** RRTMG with `icloud = 0` and BMJ cloud feedback, radiation boundary-layer clouds without QI,
  Thompson's ice fall speed, MYNN's plume top, coherent loads in the RRTMG batch kernels.

Other fixes:
- **Restart alarm of a resumed run.** When the restart interval is not a multiple of the time step, the first ring
  now comes at the restart time plus `WRF_ALARM_SECS_TIL_NEXT_RING_51`, and later rings count from that step, as in
  WRF.
- **`auxinput4_interval` and `gfdda_interval_m`** that are not multiples of the domain's time step are refused by
  the translator and the model, because WRF stops on them. Before this fix, the model ran on with the first record.
- **WRF's clock on the fixed time step.** xtime, julian, the year, curr_secs2 / curr_mins2 and the history XTIME
  now come from the exact rational clock. Before this fix, they could differ in the last bit after one day, or with
  nest steps that are a fraction of a second. Earlier suite results are unchanged.
- **Acoustic step count with `time_step_sound = 0`:** computed in REAL as solve_em does, so it uses float in the
  FP32 build (e.g. dx 10 km, dt 67 s: 6 steps, not 4). FP64 results are unchanged.
- **Grell-3D restart fields** (XF_ENS / PR_ENS, K22 / KBCON / KTOP_SHALLOW) are written and read as WRF does.
- **RRTMG with WSM3:** WRF's "MP option 3" hydrometeor split is applied on the host and CUDA paths.
- **CUDA versions:** the whole CUDA build compiles with CUDA 12.4; CMake now stops below CUDA 12.1, whose kernel
  parameter limit the batched launches need.
- **Python:** the test fixtures and the self-test read the Times variable correctly with numpy 2.3.
- **Column-test drivers:** they use `-march=native` only with `CPPWRF_NATIVE`, which prevents an illegal
  instruction on other CPUs that share a compiler cache.

## Changed behaviour

- Tiles no longer write `output.dir.tileN` copies. Tile 0 writes the run's files from gathered fields.
- The drop-in `cppwrf-wrf` stops with an error on `override_restart_timers` or `write_hist_at_0h_rst` with
  `restart = .true.`. These were ignored before.
- A QNSE namelist without `mfshconv` now runs WRF's default (`mfshconv = 1`).
- CAM radiation (`ra_lw_physics` / `ra_sw_physics = 3`) is named in the translator's error.
- The CUDA build needs CUDA 12.1 or later and a GPU of compute capability 7.0 or later.
- CPPWRF's own restart files (`restart_<step>.nc`) are now format version 4 and are not read by earlier versions;
  as CHANGELOG.md states, they are bound to the commit that wrote them and are not a stable interface. WRF's
  wrfout / wrfrst files are unchanged in form, so 1.1.0 is a minor version. WRF's own restart does not carry
  SHADOWMASK; a run with `topo_shading = 1` resumed from a wrfrst between radiation steps therefore shades nothing
  until the next radiation call, in WRF and in CPPWRF alike.

## Known limitations

- **Verification tiers:** `data/option_tiers.txt` has no rows at 78e46c2, so no option is column_verified or
  unverified. `[cppwrf] allow_unverified` is kept for later ports.
- **FP32** is checked against WRF with measured tolerances (relative L2), not for bit identity.
- **Translator and model disagree on two namelist shapes:** the translator still accepts cumulus-only and
  radiation-only namelists, which the model then refuses.
- **`cppwrf_real`** does not read TAVGSFC and refuses surface pressure from PMSL alone (WRF's sfcprs path).
- **MPI:** several GPUs and several nodes have not been run. Several MPI ranks on one GPU are not proved
  ([MPI.md](MPI.md)).
- **Scheme scope:** NSSL, P3, WDM5 / WDM6, aerosol-aware Thompson and the urban canopy model run on one domain.
  NSSL, P3, WDM and WSM3 / WSM5 run in real-data cases only. The urban canopy model cannot be restarted. RUC needs
  input from WRF's real.exe (not `cppwrf_real`).
- The N3 72 h comparison is still open ([STATUS.md](STATUS.md)).
- Not ported: moving nests, vertical nest refinement, ndown.exe, I/O forms other than NetCDF, spectral / surface /
  observation nudging, the adaptive time step with nests, and the options listed in [USER_GUIDE.md](USER_GUIDE.md), "Rejected
  Options and Why". Each is rejected with an error.

## Tools and documentation

- Drop-ins: `cppwrf-wrf`, `cppwrf-realexe`, `cppwrf-check`, and `cppwrf --version`.
- Installation: `cmake --install`, CPack tarballs per flavour and CUDA architectures, Docker, Apptainer and Spack
  recipes, `tools/release/make_release.sh`. The data directory is found from the binary (`CPPWRF_DATA_DIR`
  overrides it).
- The `cppwrf` Python package (`pip install ./python`): namelists, runs, wrfout files, diagnostics ([PYTHON.md](PYTHON.md)).
- `cppwrf-compare`, `cppwrf-bench`, `cppwrf-fit` ([TOOLS.md](TOOLS.md)); `cppwrf-post` (CF NetCDF and GRIB2,
  [POST.md](POST.md)); `cppwrf-verify-obs` (scores against METAR / ISD / CSV observations, [VERIFY_OBS.md](VERIFY_OBS.md)).
- New documents: [INSTALL.md](INSTALL.md), QUICKSTART.md, MIGRATING_FROM_WRF.md (option tables generated from the
  translator), FAQ.md, MPI.md, FP32_ACCURACY.md, Turkish translations in docs/tr. Repository files: CONTRIBUTING,
  SECURITY and Code of Conduct, plus issue and pull request templates.
- FP32 accuracy study: tools/verify/fp32_accuracy.py and tools/bench/colab_fp32.sh. The first-hour FP32 outliers
  (ACM7, MORR, SKV) trace back to Kain-Fritsch decisions that are ties at the last bit, not to a port defect
  ([FP32_ACCURACY.md](FP32_ACCURACY.md)). The study (2026-11-09 to 11-15) predates the RRTMG FP32 change and the FP32 real*4
  fixes of this release; its 1.1.0 section gives the suite's FP32 values before and after those fixes.

## Outlook

The goal of the next release is GPU FP32 output bit-identical to WRF real*4, as FP64 already is to WRF real*8. A
new performance benchmark will come with a later release.

## Requirements

A C++20 compiler, CMake >= 3.24, OpenMP and NetCDF-C. For the GPU builds, the CUDA toolkit >= 12.1 and an NVIDIA
GPU of compute capability 7.0 or later. An MPI library for `-DCPPWRF_MPI=ON`. Python 3 with `netCDF4` and `numpy`
for the tools.

## Licence

CPPWRF's own code is GPL-3.0-or-later. The distribution contains AER RRTMG/RRTM and UCAR Noah-MP code under
no-sale terms, combined under the GPLv3 section 7 permission. See [LICENSE](../LICENSE) and [NOTICE.md](../NOTICE.md)
for the third-party and WRF trademark notices.

---

# CPPWRF 1.0.0 release notes

CPPWRF 1.0.0 is a C++20 / CUDA port of the WRF-ARW model v4.8.0. It reads WRF's inputs and writes WRF's output
files, and its CPU FP64 and GPU FP64 builds give WRF v4.8.0 real*8's results bit for bit in every verified
configuration. CHANGELOG.md lists the contents; [USER_GUIDE.md](USER_GUIDE.md) explains the use; [STATUS.md](STATUS.md) lists every
verified case.

## Verified scope

What "verified" means here: WRF v4.8.0 (gfortran 14.2, glibc 2.41, Debian 13, `configure -r8`, serial build, one
process) and CPPWRF run from the same inputs, and every value of every variable of every output time is compared at
tolerance 0 (NaN equals only NaN, -0 differs from +0).

| Check | Scope |
|---|---|
| Model runs against WRF (`tests/verify/wrf_suite.py`) | 242 cases: 153 CPU FP64 and 71 GPU FP64 cases at tolerance 0, 18 GPU FP32 cases by relative L2; 8 of them are the 24 h and 72 h runs of `--slow` |
| Restarts | a run restarted from its own restart files equals the uninterrupted run: 17 CPU and 17 GPU FP64 configurations, also one FP32 |
| Straka | legacy `straka_wrf` and `straka_wrf_cuda` density-current RMS checks against WRF real*4 at 1e-4 K |
| WRF output files | the wrfout and wrfrst files of the CPU FP64 runs equal WRF's in values, variables, dimensions, attributes and global attributes (66 runs), also when resumed from WRF's wrfrst files; the wrfout files of WRF's ideal cases (14 runs) |
| GPU FP64 | the 71 GPU FP64 cases and 17 GPU restart checks (88 runs) at tolerance 0 on NVIDIA RTX PRO 6000 Blackwell (sm_120); earlier subsets also on L4 (sm_89) and A100 (sm_80) |
| Schemes against WRF's own objects | the differential tests (`ctest -L diff`) link each scheme's driver to the objects of the WRF build that made the references: Kessler, WSM6, Thompson, YSU, MYJ, MYNN, the surface layers, Noah, Noah-MP, Kain-Fritsch, diffusion, nest numerics, the physics driver, Grell-Freitas and New Tiedtke column replays |
| real.exe | `cppwrf_real` output equals real.exe's for 43 cases (single domains, nests, `sst_update`, hybrid and hypsometric options) |
| Namelist variants | several hundred 3-minute and 1-hour variants of the namelist options against WRF ([STATUS.md](STATUS.md), "Namelist variants") |

The configurations cover real-data domains in the mid-latitudes (15 km), the tropics (Bay of Bengal, Mercator), the
Arctic (Svalbard, polar stereographic, sea ice) and the Alps (3 km); 24 h and 72 h forecasts with restarts in the
middle; WRF's default `namelist.input` (physics_suite CONUS); one-way and two-way nests; WRF's idealized cases. The
CPU result does not depend on the OpenMP thread count, and it is the same on Intel and AMD CPUs
(`CPPWRF_PORTABLE_LIBMVEC`).

The quick start of README.md and [USER_GUIDE.md](USER_GUIDE.md) (the CPU FP64, GPU FP32 and GPU FP64 builds, `ctest`, the
translator's tests, the Straka and em_quarter_ss cases and the end-to-end example from the GFS analysis through WPS
and `cppwrf_real` to wrfout files) runs from a clean source tree: `tools/colab/colab_quickstart.sh` did it on a
Google Colab G4 runtime, where the example's GPU FP64 output equalled the CPU FP64 output bit for bit.

## Conditions of bit identity

- CPU FP64 builds with the flags the CMake files set (no FMA contraction, no fast-math; [USER_GUIDE.md](USER_GUIDE.md),
  "Required Flags and Determinism"). Any x86-64 CPU with SSE4.1, FMA and AVX2.
- The comparison is with WRF real*8 (`configure -r8`; `-r8 -fdefault-double-8` for Thompson, MYNN and radar
  reflectivity, whose DOUBLE PRECISION variables are 16-byte with `-r8` alone) built with gfortran 14.2 and glibc
  2.41 and run in one process. WRF's own result changes with its MPI process layout, its compiler version
  (another gfortran vectorises other loops) and `-march` (FMA contraction).
- GPU FP64 builds with `--fmad=false` and `CPPWRF_CUDA_GLIBC_MATH` (the CMake defaults).
- The v1.0.0 CUDA FP32 build uses CUDA math and FMA contraction. [FP32_ACCURACY.md](FP32_ACCURACY.md) compares its difference from WRF real*8 with stock
  WRF real*4's (the usual production build), R = FP32's / real*4's, over eleven domains at 1 h (and 24 h / 72 h):
  in the KF / WSM6 / Thompson / MYJ, nest, dry TKE and large-domain cases R is 0.4 to 1.1 for the state and surface
  fields (as close as WRF real*4 or closer); with ACM2 + Pleim-Xiu, Morrison and the skin SST single runs reach up to
  2 at 1 h (2.3 for QVAPOR in ACM7) and higher for sparse hydrometeors. These were traced to Kain-Fritsch decisions
  that are ties at the last bit, not to a port defect: other builds of the same code give 1.1 to 2.0, and from 6 h on
  R is 0.8 to 1.1 there too.

## Performance

On one Google Colab G4 runtime (AMD EPYC 9B45 with 48 hardware threads, NVIDIA RTX PRO 6000 Blackwell), stepping
time per simulated hour against WRF v4.8.0 at its fastest MPI layout on the same machine ([PERF.md](PERF.md)):

| Case | WRF real*4 | WRF real*8 | CPPWRF GPU FP32 | CPPWRF GPU FP64 |
|---|---|---|---|---|
| P4: 119 x 89 x 44, 15 km, full physics, radt 1 min | 7.84 s | 9.72 s | 1.66 s | 2.78 s |
| N3: P4 with a two-way 5 km nest | 23.8 s | 34.0 s | 5.25 s | 10.4 s |
| L: 359 x 269 x 44, radt 15 min | 24.8 s | 45.1 s | 3.01 s | 9.59 s |

## Not included

MPI runs (a run is one process: OpenMP threads or one GPU), moving nests, vertical nest refinement, ndown.exe, I/O
forms other than NetCDF, and the options listed in [USER_GUIDE.md](USER_GUIDE.md) ("Rejected Options and Why"): urban and lake
models, other microphysics, cumulus, PBL and land surface schemes (among them the Pleim-Xiu land surface model), Noah-MP's non-default options, spectral and observation nudging, stochastic
physics, chemistry, the adaptive time step with nests. Each is rejected with an error by the translator and the model.

## Requirements

A C++20 compiler, CMake >= 3.24, OpenMP, NetCDF-C, Python 3 with `netCDF4` and `numpy`; the CUDA toolkit >= 12
and an NVIDIA GPU for the GPU builds. WRF's `run/` directory (WRF v4.8.0 source) for the physics tables, and WPS or
WRF's real.exe output for real-data inputs.

## Licence

GPL-3.0-or-later (LICENSE). NOTICE.md carries the notices of WRF (UCAR), RRTMG (AER), Noah-MP (UCAR) and the GNU C
Library, from which parts of CPPWRF are derived.
