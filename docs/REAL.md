# cppwrf_real: WRF real.exe in C++

`cppwrf_real` makes `wrfinput_d0N` and `wrfbdy_d01` (and `wrflowinp_d0N` with `sst_update = 1`, `wrffdda_d0N`
with `grid_fdda = 1` or `2`) from
WPS `met_em` files, as WRF v4.8.0's
`real.exe` does. Its output files are identical to real.exe's: every value (tolerance 0, for the
default single-precision build and the `-r8` build), the variable list and order, dimensions, types,
attributes and global attributes. The one exception is `TITLE`, which names the program.

## Usage

```bash
build/src/init_real/cppwrf_real --namelist namelist.input --met-dir /path/to/met_em \
    --out-dir . --precision float
```

| Option | Default | Meaning |
|---|---|---|
| `--namelist` | `namelist.input` | WRF namelist (the same file real.exe reads) |
| `--met-dir` | `.` | Directory of the `met_em.d0N.<date>.nc` files |
| `--out-dir` | `.` | Where `wrfinput_d0N`, `wrfbdy_d01`, `wrflowinp_d0N` and `wrffdda_d0N` are written |
| `--precision` | `double` | WRF's default REAL kind: `float` (standard build) or `double` (`-r8`) |
| `--schema` | `${CPPWRF_DATA_DIR}/wrf_schema/wrf-4.8.0.tsv` | WRF I/O schema (below) |

Domain 1 is processed for every time from `start_date` to `end_date` with `wrfbdy_d01`. Nests are
processed for their first time only, as real.exe does. With `sst_update = 1`, `wrflowinp_d0N` gets the
SST, SEAICE, VEGFRA, ALBBCK, LAI, UOCE and VOCE of every time, and, as in real.exe, the later times are
processed over the whole domain (`hold_ups`, also set by grid_fdda, qna_update, all_ic_times and polar).

## What is ported

`src/init_real` follows `main/real_em.F` and `dyn_em/module_initialize_real.F` statement by statement:

- `real_core.hpp`: vertical interpolation (`vert_interp`, `lagrange_setup`, `lagrange_interp`), `p_dry`,
  `p_dts`, `p_dhs`, `integ_moist`, `sfcprs`, `sfcprs2`, `sfcprs3`, `rh_to_mxrat1`, `compute_eta` (including
  `auto_levels_opt = 2`), and `compute_vcoord_1d_coeffs`.
- `real_domain.cpp`: the met_em input of `input_auxinput1` and `optional_input`, and `init_domain_rk`.
  That covers the base state, the hydrostatic dry-pressure loop, the soil levels and soil temperatures,
  the sea-ice adjustments and the land/water consistency checks.
- `real_bdy.hpp`: `couple` (with `calc_mu_staggered`), `stuff_bdy_new` and `stuff_bdytend_new`.

TAVGSFC input (`FLAG_TAVGSFC = 1`: the surface pressure of `sfcprs` / `sfcprs2`, the SST and skin temperature of
inland lakes and of water points without a valid SST, the slab's TMN) and the surface pressure from PMSL alone
(`sfcprs`, without PSFC or SOILHGT) are ported statement by statement and compared with WRF real.exe runs (the
`V111*` cases of `ctest -R real_vs_wrf_runs`, below): every file identical.
`use_tavg_for_tsk` only checks for TSK or TAVGSFC, as in WRF, whose skin temperature from TAVGSFC is overwritten by
SKINTEMP in the metgrid branch.

The arithmetic matches gfortran's. That includes the libmvec vector lanes of `log`/`exp`, the expansion
of constant powers, and the kind of each Fortran literal.

## Output schema

Which variables WRF writes to the input stream, and with which names, dimensions and attributes,
depends on the namelist through the Registry's package conditions. `tools/wrf_schema/gen_wrf_schema.py`
extracts this from a configured WRF tree into `data/wrf_schema/wrf-<version>.tsv`. The extracted data
are:

- the state variables (`inc/allocs_*.f90`) and their stream bits;
- the package conditions;
- the 4-D array members (`inc/scalar_indices.inc`);
- the Registry defaults.

`wrf_schema.cpp` evaluates the conditions for a namelist. `real_output.hpp` writes the files the way
`share/output_wrf.F` and `share/wrf_bdyout` do. That includes the NetCDF-4 chunking, shuffle and
deflate, and the boundary file's order: a state variable's 8 arrays together; for each 4-D array, all
members' values, then all members' tendencies.

## Tests

`tools/init_real/make_real_refs.sh WRF_SP_DIR WRF_R8_DIR` runs WRF's `real.exe` for every
`${CPPWRF_WRF_RUNS}/run_<case>`. Cases named `*_r8*` use the `-r8` build. The results go to
`${CPPWRF_WRF_RUNS}/real/<case>`. `tests/init_real/run_real_test.sh [BUILD_DIR]` then runs
`cppwrf_real` on each case and compares the files with `tests/init_real/compare_real.py`. `ctest -R real_vs_wrf` runs the same test. The test is skipped when `${CPPWRF_WRF_RUNS}/real` does not exist.

The reference set covers 43 cases:

- single domains with Kessler, WSM6 and Thompson microphysics;
- Noah, Noah-MP and no LSM;
- `hybrid_opt` 0 and 2, `hypsometric_opt` 1 and 2;
- 6 h and 12 h boundaries;
- `sst_update = 1` (`wrflowinp_d01`);
- two-domain nests.

All 43 are identical. The slab land surface (`sf_surface_physics = 1`: 5 soil layers, TMN from the input soil
temperature closest to 30 cm, sea ice turned into land ice) is compared with real.exe in the variant matrix
(`tools/gcp/real_variant.py`: the P1 domain, also with `real_data_init_type = 2`, the two-domain nest N3s and the
Arctic V2 domain with sea ice), every file identical.

`ctest -R real_vs_wrf_runs` compares 22 further WRF real.exe runs of the reference workflow (`runs:run_*_r8` in
CMakeLists.txt; data `port_gem10_data.tar`, `port_gem13_data.tar` and `port_v111_data.tar` of
tests/verify/ctest_data.txt, the data of the CI job that runs the ctest tests), every file identical:

- `G10*`: `lagrange_order = 1`, `default_soiltype` 14, met_em files with VAR_SSO / FLAG_VAR_SSO, the plain P1 met_em;
- `G13*`: sea ice with SST, `ISLAKE = -1`, SPECHUMD (`use_sh_qv`), no GHT, top-down levels, `sfcprs2`, the met_em
  pass-through fields, soil water;
- `V111*`: TAVGSFC (also with `use_tavg_for_tsk`, `sfcp_to_sfcp`, the slab and `ISLAKE = -1`) and the surface pressure
  from PMSL (without PSFC, also with TAVGSFC, and without SOILHGT).

## Not covered

The following real.exe paths are not ported. `cppwrf_real` stops with an error when the namelist
selects one:

- `sf_surface_physics` other than 0, 1, 2 and 4 (RUC, PX, CLM and SSiB soil handling);
- `chem_opt` and `tracer_opt` (the 4-D chemistry and tracer arrays);
- `vert_refine_method` and `vert_refine_fact` other than 1 (ndown).
