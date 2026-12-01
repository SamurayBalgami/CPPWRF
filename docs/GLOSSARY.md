# CPPWRF glossary

Short definitions of the WRF, floating-point and verification terms used in the CPPWRF documentation.

## Precision, builds and arithmetic

- **FP64 / FP32:** 64-bit (double precision, `double`) and 32-bit (single precision, `float`) floating-point
  arithmetic.
- **real*4, real*8, `-r8`:** WRF's Fortran precisions. A default WRF build uses 4-byte reals (real*4). WRF configured
  with `configure -r8` makes its default `REAL` 8 bytes (real*8). CPPWRF's FP64 builds are compared with WRF real*8
  and its FP32 builds with WRF real*4.
- **`-r8 -fdefault-double-8` ("r8d8"):** the WRF real*8 build used as the reference for schemes with `DOUBLE PRECISION`
  variables (Thompson, MYNN, NSSL, P3 and others). With `-r8` alone, gfortran makes those variables 16-byte reals.
- **Mode (flavour):** one of the installable builds `cpu-fp64`, `cpu-fp32`, `gpu-fp64` and `gpu-fp32`, chosen with
  `cppwrf-run --mode`.
- **FP32 identity and fast FP32:** CUDA FP32 builds default to identity mode (`CPPWRF_CUDA_FP32_IDENTITY=ON`): no fused
  multiply-add and a GPU port of glibc 2.41's float functions, so the results match `cpu-fp32` and WRF real*4 bit for
  bit in the verified configurations. Fast mode (`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`) uses fused multiply-add and CUDA's
  math library; it is faster and is compared with WRF by error norms, not bits.
- **Bit-identical, tolerance 0:** every compared value of every variable and output time is exactly equal, including
  the sign of zero (-0 and +0 differ) and NaN in the same places.
- **ulp:** unit in the last place, the gap between two neighbouring floating-point numbers.
- **Relative L2 error:** the root-mean-square difference of two fields divided by the root-mean-square of the
  reference field. Fast FP32 is checked with it.
- **FMA contraction:** a compiler turning `a * b + c` into one fused multiply-add with one rounding instead of two. It
  changes the last bits, so the exact builds turn it off (`-ffp-contract=off`, nvcc `--fmad=false`).
- **glibc, libm, libmvec:** the GNU C library, its scalar math library and its vector (SIMD) math library. gfortran
  calls libmvec in vectorised loops; CPPWRF repeats the same functions on the CPU and the GPU to get WRF's bits.

## WRF files, workflow and CPPWRF tools

- **WPS (`geogrid.exe`, `ungrib.exe`, `metgrid.exe`):** the WRF Preprocessing System. CPPWRF does not replace it; it
  reads its `met_em.d0N.<date>.nc` files.
- **`wrfinput_d0N`, `wrfbdy_d01`, `wrfout_d0N_*`, `wrfrst_d0N_*`:** WRF's NetCDF files for the initial state of
  domain N, the lateral boundaries, the history output and the restart files. Extra history streams are
  `auxhistN_*` files (for example `auxhist3` for `output_diagnostics`).
- **`rsl` logs (`rsl.out.0000`, `rsl.error.0000`):** WRF's log files, with the `Timing for main` lines and
  `SUCCESS COMPLETE WRF` at a normal end. CPPWRF's drop-in commands write them too.
- **`cppwrf-wrf`, `cppwrf-realexe`, `cppwrf run`:** the drop-in replacements for `wrf.exe` and `real.exe` in a WRF run
  directory, and the command that runs both. They call the `cppwrf` and `cppwrf_real` executables.
- **`physics_suite` and `-1`:** WRF's namelist shorthand (`CONUS`, `TROPICAL`); a physics option set to `-1` takes the
  suite's scheme.
- **`em_*` ideal cases:** WRF's idealized cases (for example `em_quarter_ss`, a supercell, and `em_grav2d_x`, the
  Straka density current), started from an `input_sounding` profile by `ideal.exe`.

## Parallelism, hardware and benchmarks

- **Patches, halos, tiles, MPI ranks:** a decomposed run splits the grid into rectangles (patches) that exchange their
  border rows (halos). In CPPWRF the patches are host threads of one process (`run.tiles`) or MPI processes
  (`run.ranks`, `-DCPPWRF_MPI=ON`). See [MPI.md](MPI.md).
- **dmpar:** WRF's distributed-memory (MPI) build.
- **Compute capability, `sm_XX`:** NVIDIA's GPU architecture number, for example `sm_75` (Tesla T4, RTX 20xx),
  `sm_80` (A100), `sm_89` (L4) and `sm_120` (RTX PRO 6000 Blackwell). CPPWRF needs 7.0 or later.
- **Steady stepping and wall time:** steady stepping is the time of the model steps after start-up; wall time is the
  whole run, with start-up, input and any output.

## Verification suite names

- **Case names** (`tests/verify/wrf_suite.py`, listed in [STATUS.md](STATUS.md#results)): for example R1 (dynamics
  only), P1 to P4 (real data on a 119 x 89 x 44, 15 km domain, adding physics up to P4: WSM6, Kain-Fritsch, YSU, the
  revised MM5 surface layer, Noah and RRTMG), L (P4's physics on 359 x 269 x 44), N1 (one-way nest), N2 and N3
  (two-way nests, N3 with P4's physics), MV1 and VX1 (prescribed and vortex-following moving nests).
- **C1 to C4:** the cases of the paper benchmark ([tools/bench/PROTOCOL.md](../tools/bench/PROTOCOL.md)).
- **`cpu_sp`, `cuda_sp_id`, `cuda_dp`:** the suite's names for CPU FP32, CUDA FP32 identity and CUDA FP64 cases.
- **Column (differential) tests:** `ctest -L diff` runs one ported routine in C++ and in WRF's compiled Fortran object
  on the same inputs and compares the outputs bit for bit.
