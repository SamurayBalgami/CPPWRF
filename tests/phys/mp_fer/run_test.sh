#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Ferrier-Aligo microphysics (mp_physics = 5) column test: WRF v4.8.0's fer_hires_init and FER_HIRES
# (module_mp_fer_hires.o of the -r8 build, WRF_DIR) against the C++ fer_init and FerKernel in double
# (driver_fer_cpu of the CMake build), several calls in a row with forcing between them, tolerance 0 in every output.
# Domain 1 and a nest (GID: RHgrd_out above 850 hPa on domain 1 only), time steps 10 to 180 s, 30 to 70 levels,
# columns reaching below 180 K. The table is WRF's ETAMPNEW_DATA.expanded_rain_DBL (the -r8 build reads REAL*8
# records); the C++ side also reads the REAL*4 file (the same values).
#   run_test.sh BUILD_DIR      (BUILD_DIR: the directory of driver_fer_cpu; the work files go there)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$(cd "${1:?usage: run_test.sh BUILD_DIR}" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
HEAVY="${REPO_ROOT}/tools/heavy.sh"
. "${SCRIPT_DIR}/../wrf_fortran.sh"
CPP_BIN="${RUN_DIR}/driver_fer_cpu"
INPUT_BIN="${RUN_DIR}/fer_input.bin"
FORT_OUT="${RUN_DIR}/fer_output_fortran.bin"
CPP_OUT="${RUN_DIR}/fer_output_cpp.bin"
# ni nj nz steps gid dt seed heavy supersat
CFGS=("23 17 45 4 1 60 7 0 0" "19 13 35 3 2 30 8 0 0" "25 11 60 3 1 180 9 0 0" "17 15 50 5 1 10 10 0 0"
      "31 9 70 3 2 90 11 0 0" "21 21 40 4 1 20 12 0 0" "29 19 45 4 1 60 13 1 0" "15 13 55 3 2 120 14 1 0"
      "23 15 45 3 1 60 15 0 1" "19 17 50 3 2 150 16 1 1")
wrf_need r8
TABLE="$W/run/ETAMPNEW_DATA.expanded_rain_DBL"
[ -f "$TABLE" ] || { echo "no $TABLE in the WRF build"; exit 1; }
FORT="${RUN_DIR}/driver_fer_fortran_r8"
wrf_fortran "$FORT" "${SCRIPT_DIR}/driver_fer.f90"
WORK="${RUN_DIR}/fer_work"
mkdir -p "$WORK"
cp "$TABLE" "$WORK/ETAMPNEW_DATA.expanded_rain"
cd "$WORK"
for cfg in "${CFGS[@]}"; do
  set -- $cfg
  echo "=== Ferrier-Aligo Differential Test: $1 x $2 columns, $3 levels, $4 steps, GID $5, dt $6 s, heavy $8, supersat $9 ==="
  python3 "${SCRIPT_DIR}/generate_inputs.py" --ni "$1" --nj "$2" --nz "$3" --steps "$4" --gid "$5" --dt "$6" \
    --seed "$7" --heavy "$8" --supersat "$9" --out "${INPUT_BIN}"
  # WRF's executables are linked with BYTESWAPIO (-fconvert=big-endian); the driver is not: fer_hires_init's unit
  # (the first free one from 31) reads big-endian records
  GFORTRAN_CONVERT_UNIT='big_endian:31-99' "${HEAVY}" "$FORT" "${INPUT_BIN}" "${FORT_OUT}"
  "${HEAVY}" "${CPP_BIN}" "${INPUT_BIN}" "${CPP_OUT}"
  python3 "${SCRIPT_DIR}/compare.py" "${INPUT_BIN}" "${FORT_OUT}" "${CPP_OUT}"
done
# the REAL*4 table file gives the same tables (and so the same results)
if [ -f "$W/run/ETAMPNEW_DATA.expanded_rain" ]; then
  "${HEAVY}" "${CPP_BIN}" "${INPUT_BIN}" "${CPP_OUT}.r4" "$(readlink -f "$W/run/ETAMPNEW_DATA.expanded_rain")"
  cmp "${CPP_OUT}" "${CPP_OUT}.r4" && echo "REAL*4 table file: identical results"
fi
echo "=== Ferrier-Aligo Differential Test PASSED ==="
