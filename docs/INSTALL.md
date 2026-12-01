# Installing CPPWRF

This guide goes from a clean Debian or Ubuntu system to an installed CPPWRF that passes its self-test. It covers three
ways to get CPPWRF: build it from source, unpack a release tarball, or use a container. [QUICKSTART.md](QUICKSTART.md)
continues with a real forecast. The Turkish version is [tr/KURULUM.md](tr/KURULUM.md).

## 1. Choose the builds

One source tree gives four installable builds, called *flavours*, plus an opt-in fast variant of `gpu-fp32`. They
can be installed side by side, and `cppwrf-wrf --mode` (or `cppwrf-run --mode`) picks one of them at run time.

| Flavour | CMake flags | Use |
|---|---|---|
| `cpu-fp64` | `-DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=ON` | FP64 on the CPU with OpenMP. Bit-identical to WRF v4.8.0 real*8 in the verified configurations of [STATUS.md](STATUS.md). |
| `gpu-fp64` | `-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=ON` | FP64 on one NVIDIA GPU. Bit-identical to WRF real*8 and to `cpu-fp64` in the verified configurations. |
| `gpu-fp32` | `-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF` | FP32 identity mode (the default) on one NVIDIA GPU. Bit-identical to `cpu-fp32`, and to WRF v4.8.0 real*4 in the verified cases of [FP32_IDENTITY.md](FP32_IDENTITY.md). |
| `gpu-fp32` (fast) | `-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF -DCPPWRF_CUDA_FP32_IDENTITY=OFF` | Opt-in fast FP32: FMA contraction and CUDA's math library. Compared with WRF by error norms, not bits ([FP32_ACCURACY.md](FP32_ACCURACY.md)). Installs as `gpu-fp32`. |
| `cpu-fp32` | `-DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=OFF` | FP32 on the CPU with OpenMP. Bit-identical to WRF v4.8.0 real*4 in the verified cases of [FP32_IDENTITY.md](FP32_IDENTITY.md). |

See [STATUS.md](STATUS.md) and [FP32_IDENTITY.md](FP32_IDENTITY.md) for verified configurations and pinned WRF
references. The verified CPUs are x86-64; aarch64 compiles but is not verified. In the v1.3.0 paper benchmark
(`9f9bb77`, one RTX PRO 6000 Blackwell, history off), CUDA FP64 stepped 2.83x to 5.50x as fast as stock GNU WRF v4.8.0
`-r8` at its best MPI / OpenMP layout on the same machine's 24-core / 48-thread EPYC 9B45. In that benchmark,
FP32 identity took 2.1 to 18.0 % longer in steady stepping than fast FP32 (identity time / fast time - 1).

## 2. Packages

Debian 13 is the system of the WRF reference builds that bit identity is checked against (gcc 14.2, glibc 2.41). On it:

```bash
sudo apt install build-essential gcc-14 g++-14 cmake libnetcdf-dev zlib1g-dev libhdf5-dev python3 python3-netcdf4 python3-numpy git
```

Ubuntu 24.04 has the same packages (including GCC 14 in `universe`). To use GCC 14, pass
`-DCMAKE_C_COMPILER=gcc-14 -DCMAKE_CXX_COMPILER=g++-14` at first configuration.

What CPPWRF needs:

- **A C compiler and a C++20 compiler.** The verified builds use g++ 14.2. g++ 11 to 14 are known to work. CPPWRF's arithmetic must match
  gfortran's, so use GNU compilers; clang is not tested.
- **CMake 3.24 or later**, and **OpenMP** (it comes with g++).
- **NetCDF-C, zlib and HDF5 C development headers.** Parallel NetCDF-4 compression uses the HDF5 C headers.
- **Python 3 with `numpy` and `netCDF4`** for the tools. The namelist translator itself needs only the standard
  library.
- **For the GPU builds: the CUDA Toolkit 12.1 or later and an NVIDIA GPU of compute capability 7.0 (Volta) or
  later.** CPPWRF's batched GPU launches pass up to 32 KB of kernel parameters, which older toolkits and GPUs (limited to 4 KB) reject.
  - The whole CUDA build is known to compile with CUDA 12.4, 13.0 and 13.1.
  - Verified CUDA configurations ran on sm_75 (Tesla T4), sm_80 (A100), sm_89 (L4) and sm_120 (RTX PRO 6000 Blackwell).
  - sm_120 needs CUDA 12.8 or later.
  - Install the toolkit from NVIDIA (<https://developer.nvidia.com/cuda-downloads>). nvcc must accept your host
    g++: CUDA 12.4 accepts g++ up to 13, and CUDA 12.8 and 13.x accept g++ 14. If your default g++ is newer than
    nvcc accepts, select an installed compatible compiler with `-DCMAKE_CUDA_HOST_COMPILER`.
    Debian 13 ships GCC 14, supported starting with CUDA 12.8. The v1.6.0 CUDA 13.1 Noah FP64 failure on
    sm_120 under WSL2 was worked around in v1.6.1. See [RELEASE_NOTES.md](RELEASE_NOTES.md).

## 3. Build

From the source tree (`git clone https://github.com/Xassemblianist/CPPWRF.git`):

```bash
# CPU, FP64
cmake -S . -B build-cpu -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=ON
cmake --build build-cpu -j "$(nproc)"

# GPU, FP64 and FP32 (the GPU of this machine, see CMAKE_CUDA_ARCHITECTURES below; default FP32 is the identity build,
# -DCPPWRF_CUDA_FP32_IDENTITY=OFF the fast build)
cmake -S . -B build-gpu-dp -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=ON
cmake --build build-gpu-dp -j "$(nproc)"
cmake -S . -B build-gpu -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF
cmake --build build-gpu -j "$(nproc)"

ctest --test-dir build-cpu -L unit --output-on-failure      # reference-dependent checks can skip
```

CUDA builds take a long time to compile. On a machine with little memory, use fewer jobs (`-j 4`): nvcc takes a few
GB per job on the large physics sources.

### CMake options

| Option | Default | Meaning |
|---|---|---|
| `CPPWRF_ENABLE_CUDA` | `ON` when nvcc is found | The CUDA backend (one GPU) instead of OpenMP on the CPU. |
| `CPPWRF_DOUBLE` | `OFF` | `ON`: FP64. `OFF`: FP32. |
| `CMAKE_CUDA_ARCHITECTURES` | `native` | The GPUs to compile for. `native` means the GPU of the build machine. For binaries that run elsewhere, list them, e.g. `80;86;89;90;120`. |
| `CPPWRF_NATIVE` | `ON` | `-march=native`. Use `OFF` for binaries that must run on other CPUs. The results are the same either way. |
| `CPPWRF_PORTABLE_LIBMVEC` | `ON` | See "The glibc-math options" below. |
| `CPPWRF_LIBMVEC_VENDOR` | `intel` | `intel` or `amd`: see "The glibc-math options" below. |
| `CPPWRF_CUDA_GLIBC_MATH` | `ON` | See "The glibc-math options" below. |
| `CPPWRF_CUDA_FP32_IDENTITY` | `ON` | CUDA FP32 only. `ON` (default): the CPU FP32 build's results on the GPU, bit for bit (WRF real*4's on the cases of [FP32_IDENTITY.md](FP32_IDENTITY.md)). `OFF`: the opt-in fast FP32 build (FMA contraction, CUDA's math; [FP32_ACCURACY.md](FP32_ACCURACY.md)). Both install as `gpu-fp32`. |
| `CMAKE_INSTALL_PREFIX` | `/usr/local` | Where `cmake --install` puts the files. |

### The glibc-math options and why they exist

WRF's results depend on the exact rounding of its math functions. Four CMake options control how CPPWRF repeats that
rounding:

- **`CPPWRF_PORTABLE_LIBMVEC`.** gfortran calls glibc's vector math library, libmvec, in vectorised loops. libmvec's
  `log` and `log10` use an approximate reciprocal instruction whose last bit differs between Intel and AMD CPUs. The
  WRF references were made on Intel. `ON` (default) computes these two functions as libmvec does on the vendor chosen
  by `CPPWRF_LIBMVEC_VENDOR` (Intel by default), on every CPU, so the verified CPU cases reproduce the Intel-made
  references on AMD CPUs too. `OFF` uses the machine's own libmvec for the CPU's double `log` / `log10`: it then
  matches a WRF built and run on the same machine, but not the Intel-made references.
- **`CPPWRF_LIBMVEC_VENDOR`** (`intel` by default, or `amd`). This picks the vendor whose approximate-reciprocal
  results the portable functions use. The choice applies on the CPU and GPU. AMD Zen 3, Zen 4 and Zen 5 share one table.
  The tested Intel generations (Comet Lake, Emerald Rapids and Granite Rapids) share another.
  See [AMD libmvec mode](STATUS.md#amd-mode-cppwrf_libmvec_vendoramd) for CPU case results. NVIDIA CUDA table checks cover both modes. HIP is compile-only
  and whole-model CUDA FP64 with AMD tables remains unverified.
  Older generations were not tested. With `CPPWRF_PORTABLE_LIBMVEC=OFF` only the CPU's double `log` / `log10` follow the
  running CPU instead; the FP32 `powf`, the GPU and `ctest -L diff` keep the vendor's tables, so use OFF only on a
  CPU of the chosen vendor (CMake warns).
- **`CPPWRF_CUDA_GLIBC_MATH`** (CUDA FP64 builds only; `ON` by default). `ON` runs ports of glibc's `exp`, `log`, `pow` and the other
  math functions on the GPU instead of CUDA's math library. The exact tests use this setting. See [STATUS.md](STATUS.md) for reference results. `OFF` uses CUDA's math library, which agrees with WRF to roundoff only.
- **`CPPWRF_CUDA_FP32_IDENTITY`** (CUDA FP32 builds only; needs `CPPWRF_CUDA_GLIBC_MATH=ON`). `ON` (default) turns
  FMA contraction off in every kernel and runs glibc 2.41's float functions on the GPU, so `gpu-fp32` gives the same
  bits as `cpu-fp32`. `OFF` is the opt-in fast mode (FMA contraction, CUDA's math library; [FP32_ACCURACY.md](FP32_ACCURACY.md)).

The FP32 builds do not call the host's libm for float functions: the executables carry glibc 2.41's (checked equal on
every float input, and on 2^32 argument pairs and the special values for powf and atan2f), so `cpu-fp32` gives WRF real*4's bits in the verified cases with other glibc versions too (checked with binaries
built on Ubuntu 24.04, glibc 2.39).

The CMake files set `-ffp-contract=off` and nvcc's `--fmad=false` (FP64 and default FP32) themselves, and refuse
flags that change results, in the flags of every configuration the build can compile (`CMAKE_<LANG>_FLAGS_<CONFIG>`
included):

- **CPU:** `-ffast-math`, `-Ofast`, `-ffp-contract=fast`, and x87 arithmetic (`-mfpmath=387`, `-m32`,
  `-fexcess-precision=fast`; the builds are SSE2 x86-64 or aarch64).
- **GPU:** `--use_fast_math`, `-ftz=true`, `-prec-div=false`, `-prec-sqrt=false` and, in the FP64 and FP32 identity
  builds, `--fmad=true`.

[USER_GUIDE.md](USER_GUIDE.md#required-flags-and-determinism) explains each one.

## 4. Install

```bash
cmake --install build-cpu --prefix "$HOME/cppwrf"       # and build-gpu-dp, build-gpu: one prefix holds them all
export PATH="$HOME/cppwrf/bin:$PATH"
```

The layout is:

| Path | Contents |
|---|---|
| `bin/cppwrf-<flavour>` | The model of each installed flavour. `bin/cppwrf` links to the last one installed. |
| `bin/cppwrf_real` | the real.exe replacement (called by `cppwrf-realexe`) |
| `bin/cppwrf-run`, `bin/cppwrf-wrf`, `bin/cppwrf-realexe`, `bin/cppwrf-check`, `bin/cppwrf-compare`, `bin/cppwrf-bench`, `bin/cppwrf-fit`, `bin/cppwrf-post`, `bin/cppwrf-verify-obs` | The user tools |
| `share/cppwrf/data` | The RRTMG tables and the WRF I/O schema that the binaries read |
| `share/cppwrf/tools`, `share/cppwrf/python`, `share/cppwrf/verify` | The namelist translator, the `cppwrf` Python package, the comparison code |
| `share/cppwrf/configs`, `share/cppwrf/examples` | Example configurations, the quick start and the self-test |
| `share/doc/cppwrf` | The documentation and the licences |

The installed binaries find their data from their own location (`bin/../share/cppwrf/data`), so the source tree can
be deleted. `CPPWRF_DATA_DIR` overrides the location. A build tree that is not installed reads `data/` from the
source tree it was built from.

The Python package can also be installed with pip (`pip install ./python`, see [PYTHON.md](PYTHON.md)). Without pip, set
`PYTHONPATH=$HOME/cppwrf/share/cppwrf/python`.

For native real-data runs, copy or link the physics tables (`LANDUSE.TBL`, `VEGPARM.TBL`, `RRTM_DATA`, ...) from
the `run/` directory of WRF v4.8.0 into your case directory. In an unbuilt source tree, copy or link Noah-MP
parameters such as `NoahmpTable.TBL` from `phys/noahmp/parameters/` into the case directory when needed.
The Docker images bundle the tables, and the one-command quick start stages them for its forecast.

## 5. Check the installation

```bash
$HOME/cppwrf/share/cppwrf/examples/selftest/run.sh cpu-fp64     # and gpu-fp64, gpu-fp32 for the GPU builds
```

The self-test runs a tiny idealized supercell case (`em_quarter_ss`, 10 x 10 x 10 points, 5 steps) through `cppwrf-wrf`. It then hashes
the values of the last frame (SHA-256 over U, V, W, PH, T, MU, P, QVAPOR, QCLOUD and QRAIN as float64). The FP64
flavours must print exactly:

```
selftest cpu-fp64: 1c771835584e049d54934c255fb2a6db152c615e3601bb6d52d25682fce9b993 (...)
PASS: identical to the reference values (expected_fp64.txt)
```

The `gpu-fp64` self-test uses the same reference hash. `gpu-fp32` has no reference hash.
The test checks that its run succeeds with finite values. The hash covers the values only, not the bytes of the
NetCDF file, so it does not depend on the NetCDF or HDF5 version.

`cppwrf-bench` ([TOOLS.md](TOOLS.md)) then measures the speed of this machine.

## 6. Release tarballs

A release has one tarball per flavour, for example `cppwrf-1.7.0-cpu-fp64-linux-x86_64.tar.gz` and
`cppwrf-1.7.0-gpu-fp32-sm80-86-89-90-120-linux-x86_64.tar.gz`. Unpack one anywhere and use its `bin/`; it has the
layout of section 4. The binaries are built portably (`CPPWRF_NATIVE=OFF`) on Debian 13 and need:

- **glibc 2.38 or later** and the **libstdc++ of GCC 13.2 or later** (`GLIBCXX_3.4.32`). Debian 13 and Ubuntu 24.04
  have both.
- **Debian 13's NetCDF and HDF5 libraries** (`libnetcdf.so.22`, `libhdf5_serial.so.310`: `apt install libnetcdf22`)
  and `libgomp1`. Other distributions ship other NetCDF versions: build from source there, or use a container.
- **For the GPU tarballs:**
  - an NVIDIA driver for the CUDA version of the build. The tarball's notes name the version; CUDA 12.8 needs a
    driver of 570 or later, and CUDA 13.0 needs 580 or later;
  - the CUDA runtime library `libcudart.so.<major>` (the `cuda-cudart` package of NVIDIA's repository, or the
    toolkit);
  - a GPU among the architectures in the file name.

`cmake --build build-cpu --target package` makes such a tarball from a build. `tools/release/make_release.sh VERSION`
builds every flavour from the release tag, with checksums.

## 7. Containers

For the prebuilt images and the bundled forecast, see [Docker quick start](QUICKSTART.md#docker-one-command).
Local Docker builds download WRF 4.8.0 and WPS 4.6.0 and build WPS. They target `linux/amd64`
(use `--platform linux/amd64` on ARM hosts). The CUDA build can take about two hours on a hosted runner.
The Apptainer recipes install the model and tools. Supply WRF tables and WPS separately.

To build locally, use the recipes in `packaging/`.

```bash
docker build -f packaging/docker/Dockerfile.cpu -t cppwrf:cpu .        # Debian 13: cpu-fp64, cpu-fp32
docker build -f packaging/docker/Dockerfile.cuda -t cppwrf:cuda .      # CUDA 13.0 on Ubuntu 24.04: gpu-fp32, gpu-fp64, cpu-fp64
docker run --rm --gpus all -u "$(id -u):$(id -g)" -v "$PWD/case:/work" cppwrf:cuda                 # cppwrf-run: met_em or wrfinput -> wrfout

apptainer build cppwrf-cuda.sif packaging/apptainer/cppwrf-cuda.def
cd case && apptainer run --nv ../cppwrf-cuda.sif --mode gpu-fp64
```

- The CUDA images build both GPU precisions and the CPU build. `CUDA_ARCHS` (a build argument) chooses the
  architectures.
- The CUDA image is Ubuntu 24.04 (glibc 2.39). The WRF references for bit identity were made on Debian 13 (glibc 2.41), and the host
  code of the FP64 builds calls glibc's libm. In that image, check `gpu-fp64` against `cpu-fp64` with `cppwrf-compare`
  before relying on bit identity with WRF. The FP32 builds carry glibc 2.41's float functions (x86-64) and their FP32
  results do not depend on the image's libm.
- The Dockerfiles pin the base images by tag and digest. Registry builds record the CPPWRF source revision in the
  image labels.

An untested Spack recipe is in `packaging/spack`. After `spack repo add packaging/spack`, run `spack install cppwrf +cuda cuda_arch=89 precision=single` for CUDA FP32 identity.

## 8. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `cppwrf_real` is missing or a real-data run reports that it requires NetCDF | CMake configured without NetCDF support. Install `libnetcdf-dev` and reconfigure. For a NetCDF in another prefix, pass `-DCMAKE_PREFIX_PATH=/that/prefix`. |
| `CMAKE_CXX_FLAGS: '-ffast-math' changes the floating-point results` | Remove the flag (also check `CXXFLAGS` in the environment). CPPWRF refuses flags that change results. |
| `nvcc fatal: Unsupported gpu architecture 'compute_120'` | Your CUDA is older than 12.8: drop 120 from `CMAKE_CUDA_ARCHITECTURES`. |
| `unsupported GNU version! gcc versions later than 13 are not supported` | nvcc does not accept the default g++: pass `-DCMAKE_CUDA_HOST_COMPILER=g++-13` (or install a newer CUDA). |
| `CMAKE_CUDA_ARCHITECTURES ... native ... no GPU detected` | You are building on a machine without a GPU: list the architectures, e.g. `-DCMAKE_CUDA_ARCHITECTURES=89`. |
| nvcc killed, or `virtual memory exhausted` | Fewer parallel jobs: `cmake --build build-gpu -j 2`. |
| `error while loading shared libraries: libnetcdf.so.22` | A release tarball on a system with another NetCDF: build from source, or use a container. |
| `error while loading shared libraries: libcudart.so.12` or `.13` | Install the runtime for the build's CUDA major version or add the toolkit's `lib64` to `LD_LIBRARY_PATH`. |
| `CUDA driver version is insufficient for CUDA runtime version` | Update the NVIDIA driver, or use a build made with an older CUDA. |
| `cannot open .../wrf_schema/wrf-4.8.0.tsv` | The binary cannot find its data. Run the installed binary from `bin/`, or set `CPPWRF_DATA_DIR` to `share/cppwrf/data` (or to the source tree's `data`). |
| `radiation: cannot find rrtmg_lw_tables.bin` or `rrtmg_lw_tables_r4.bin` | The same: `CPPWRF_DATA_DIR`. |
| `a cppwrf binary for mode gpu-fp64 was not found` | That flavour is not installed in the prefix, or not on `PATH`. Install it, or name the binary with `--exe` or `CPPWRF_EXE`. |
| The self-test hash differs | A build with flags that change results, `CPPWRF_PORTABLE_LIBMVEC=OFF`, `CPPWRF_CUDA_GLIBC_MATH=OFF`, or a non-GNU compiler. Rebuild with the defaults and report it if it persists ([FAQ.md](FAQ.md)). |
