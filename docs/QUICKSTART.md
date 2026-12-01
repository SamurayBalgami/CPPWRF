# CPPWRF quick start

## Docker: one command

With Docker on x86-64, run the bundled three-hour forecast for the southeastern United States:

```bash
docker run --rm -v "$PWD/out:/out" ghcr.io/xassemblianist/cppwrf:latest-cpu quickstart
```

For NVIDIA GPUs, install NVIDIA Container Toolkit and use a CUDA 13.0-compatible driver (Linux 580.65.06 or later).
The CUDA image is compiled for the CUDA compute capabilities `sm_75` (T4, RTX 20xx), `sm_80` (A100), `sm_86`,
`sm_89` (L4), `sm_90` and `sm_120` (RTX PRO 6000 Blackwell).

```bash
docker run --rm --gpus all -v "$PWD/out:/out" ghcr.io/xassemblianist/cppwrf:latest-cuda quickstart
```

Look for `out/slp_t2_d01.png`. Each run keeps its NetCDF files and logs in a new `out/forecast.*/` directory.
The first run downloads about 1 GB from NOAA GFS and a 143 MiB UCAR geography archive (about 1.5 GiB unpacked).
Both inputs are cached in `out/`. Allow several GB of free disk space and more for longer forecasts.
The example uses the archived 2026-10-12 00 UTC GFS cycle. Set `-e GFS_DATE=YYYYMMDD -e GFS_CYCLE=HH`
before the image name to use another archived cycle.

The container runs as root, so on Linux the files in `out/` belong to root. To own them yourself, create `out`
first and add `--user "$(id -u):$(id -g)"` before the image name.

Options and contents:

- **Forecast length:** add `--hours 6` after `quickstart` for a six-hour forecast (any whole number from 1 to 24).
- **Build:** the CPU image has `--mode cpu-fp64` (default) and `--mode cpu-fp32`; the CUDA image has `gpu-fp32`
  (default), `gpu-fp64` and `cpu-fp64`.
- **Included software:** the WRF Preprocessing System (WPS) 4.6.0 with two upstream fixes (listed in
  `/opt/weather/notices/README.md`), the WRF 4.8.0 run tables, CPPWRF's replacement for `real.exe` and the plotting
  dependencies.
- **The run:** two domains, at 15 km and 5 km.

What the images have been checked for: the publishing workflow builds both images on a machine without a GPU, runs
the small self-test case (`examples/selftest`) of the CPU image's two builds and of the CUDA image's `cpu-fp64` build
without network access, and checks that the WPS programs find their libraries. The images themselves have not been
run through the verification suite, and the workflow does not run their GPU builds.

Bit identity in the containers:

- The CPU image is Debian 13 with GCC 14 and glibc 2.41, the system of the WRF reference builds, and its builds use
  the same strict floating-point settings. Bit identity with WRF 4.8.0 applies to the verified configurations of
  [STATUS.md](STATUS.md) and [FP32_IDENTITY.md](FP32_IDENTITY.md), not to every namelist.
- The FP32 builds carry glibc 2.41's float functions, so their results do not depend on the image's math library
  (libm).
- The CUDA image is Ubuntu 24.04 (glibc 2.39), and the CPU-side code of its FP64 builds calls that libm. Compare
  `gpu-fp64` or `cpu-fp64` there with a reference using `cppwrf-compare` before relying on bit identity. See
  [INSTALL.md](INSTALL.md#the-glibc-math-options-and-why-they-exist).

## Without Docker

This page goes from the GFS analysis to a map of a 3-hour forecast in four steps: WPS, `cppwrf-realexe` (real.exe),
`cppwrf-wrf` (wrf.exe) and a plot. If you already have a WRF run directory, only step 3 is new. Run `cppwrf-wrf`
where you would run `wrf.exe`. The Turkish version is [tr/HIZLI_BASLANGIC.md](tr/HIZLI_BASLANGIC.md).

## What you need

- **CPPWRF, built and installed** ([INSTALL.md](INSTALL.md)), with `bin/` on `PATH`. A build tree works too: the
  tools are in the source tree's `tools/`.
- **A built WPS 4.6:** `geogrid.exe`, `ungrib.exe`, `metgrid.exe` and their tables.
- **WPS's low-resolution static data.** Download `geog_low_res_mandatory.tar.gz` from the WPS download page and
  unpack it.
- **WRF v4.8.0's source tree**, for the physics tables in its `run/` directory. For Noah-MP cases, include `NoahmpTable.TBL` from `phys/noahmp/parameters/` if it is missing from `run/`.
- **Python 3** with `netCDF4` and `numpy`, and `matplotlib` for the map.
- **`curl`, `tcsh` and `ncdump`** for downloads, WPS's `link_grib.csh`, and inspecting `met_em` headers.
- **Internet access** for two GFS files of about 500 MB each.

## The whole way in one command

```bash
export CPPWRF=/path/to/CPPWRF
export WPS_DIR=/path/to/WPS WRF_DIR=/path/to/WRF-4.8.0 GEOG_DIR=/path/to/WPS_GEOG_LOW_RES
MODE=gpu-fp32 "$CPPWRF/examples/quickstart/run.sh" ~/qs        # or MODE=cpu-fp64, gpu-fp64
```

The case is WRF's own default:

- the domains of WPS 4.6's default `namelist.wps`: 150 x 130 points at 15 km over the southeastern United States,
  with a two-way nest of 220 x 214 points at 5 km;
- WRF v4.8.0's `test/em_real/namelist.input`, with `physics_suite = 'CONUS'`;
- the date of the GFS run and 3 forecast hours.

Set `GFS_DATE`, `GFS_CYCLE` or `FORECAST_HOURS` to change the date, UTC cycle or duration used by `run.sh`.
The steps below show how to do the same work by hand on your own case.

## 1. WPS: from GFS to met_em files

```bash
mkdir -p ~/qs/wps && cd ~/qs/wps
ln -sfn "$GEOG_DIR" geog-data
sed 's|GEOG_DIR|geog-data|' "$CPPWRF/examples/quickstart/namelist.wps" > namelist.wps
ln -sfn "$WPS_DIR/geogrid" geogrid
ln -sfn "$WPS_DIR/metgrid" metgrid
ln -sf "$WPS_DIR/ungrib/Variable_Tables/Vtable.GFS" Vtable
for h in 000 003; do
  curl -sfo gfs.f$h https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.20261012/00/atmos/gfs.t00z.pgrb2.0p25.f$h
done
"$WPS_DIR/link_grib.csh" gfs.f
"$WPS_DIR/geogrid.exe" && "$WPS_DIR/ungrib.exe" && "$WPS_DIR/metgrid.exe"
```

This step is WPS as usual. CPPWRF does not replace WPS. For another date, change the dates in both namelists.

## 2. cppwrf-realexe: wrfinput and wrfbdy

```bash
mkdir -p ~/qs/run && cd ~/qs/run
cp "$CPPWRF/examples/quickstart/namelist.input" .
ln -sf ~/qs/wps/met_em.d0* .
ncdump -h "$(find . -maxdepth 1 -name 'met_em.d01.*.nc' | sort | head -n 1)" | grep -E 'num_metgrid_levels =|:NUM_LAND_CAT ='
```

Copy those values to `num_metgrid_levels` and `num_land_cat` in `namelist.input`. Use `--precision double` for an FP64 forecast.

```bash
cppwrf-realexe --precision float
```

`cppwrf-realexe` writes the same files as WRF's `real.exe`: `wrfinput_d01`, `wrfinput_d02` and `wrfbdy_d01`. They are
bit-identical to `real.exe`'s in CPPWRF's tests ([REAL.md](REAL.md)). The logs `rsl.out.0000` and `rsl.error.0000`
end with `real_em: SUCCESS COMPLETE REAL_EM INIT`. WRF's own `real.exe` works here too.

As for `real.exe`, `num_metgrid_levels` and `num_land_cat` must match the met_em files; `examples/quickstart/run.sh`
reads them from the first met_em file.

## 3. cppwrf-wrf: the forecast

```bash
for f in "$WRF_DIR"/run/*; do case ${f##*/} in namelist.input|*.exe|README*) ;; *) ln -sfn "$f" . ;; esac; done
cppwrf-check namelist.input          # optional: what CPPWRF ports of this namelist
cppwrf-wrf --mode gpu-fp32           # or cpu-fp64 --threads $(nproc), gpu-fp64
```

`cppwrf-wrf` reads `namelist.input` and writes WRF's files into the run directory:

- `wrfout_d01_2026-10-12_00:00:00` to `_03:00:00` and the same for `d02`, one file per hour because
  `frames_per_outfile = 1`;
- `rsl.out.0000` and `rsl.error.0000`, with WRF's `Timing for main` lines.

The last line of the logs and of the terminal is `d01 2026-10-12_03:00:00 wrf: SUCCESS COMPLETE WRF`, so scripts
that check `wrf.exe` runs work unchanged:

```bash
grep -q "SUCCESS COMPLETE WRF" rsl.out.0000 && echo done
```

The default `gpu-fp32` build uses identity mode. Fast FP32 requires a build with
`-DCPPWRF_CUDA_FP32_IDENTITY=OFF`. Use [cppwrf-bench](TOOLS.md) for local timings.

An option that CPPWRF does not port stops `cppwrf-wrf` at start-up. The message names the option, its value and the
supported values or a suggestion, and the exit status is nonzero. CPPWRF never ignores such an option silently.

## 4. A map

```bash
python3 "$CPPWRF/examples/quickstart/plot.py" ~/qs/run      # ~/qs/run/slp_t2_d01.png
```

The script uses the `cppwrf` Python package ([PYTHON.md](PYTHON.md)):

```python
import cppwrf
from cppwrf import diagnostics as dg

ds = cppwrf.open_wrfout("~/qs/run")          # domain 1, every frame
slp = dg.slp(ds)                             # hPa, as wrf-python's slp
t2 = dg.t2_celsius(ds)
rain_1h = dg.precip_accum(ds, hours=1)       # hourly precipitation
```

## Next

- [MIGRATING_FROM_WRF.md](MIGRATING_FROM_WRF.md): what is identical, every ported option, and how to compare your WRF
  run with CPPWRF (`cppwrf-compare`).
- [FAQ.md](FAQ.md): bit identity, FP32, GPUs, domain sizes, bug reports.
- [USER_GUIDE.md](USER_GUIDE.md): everything else (configuration keys, nests, restarts, output streams).
