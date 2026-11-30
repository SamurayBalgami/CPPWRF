#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Pleim-Xiu LSM (sf_surface_physics = 7) column test: WRF v4.8.0's pxlsm (module_sf_pxlsm.o of the -r8 build,
# WRF_DIR) against the C++ pxlsm::KPx in double (driver_px_cpu of the CMake build), three calls in a row, tolerance 0
# in every output. Every land-use set (MODIS 20 / 21 / 61, USGS 24, USGS28, NLCD40, NLCD50), pxlsm_modis_veg 0 / 1,
# pxlsm_smois_init 0 / 1, one and several LSM sub-steps (dt 30, 60, 100 s), bldt > dt.
#   run_test.sh BUILD_DIR      (BUILD_DIR: the directory of driver_px_cpu; the work files go there)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$(cd "${1:?usage: run_test.sh BUILD_DIR}" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
HEAVY="${REPO_ROOT}/tools/heavy.sh"
. "${SCRIPT_DIR}/../wrf_fortran.sh"
CPP_BIN="${RUN_DIR}/driver_px_cpu"
INPUT_BIN="${RUN_DIR}/px_input.bin"
FORT_OUT="${RUN_DIR}/px_output_fortran.bin"
CPP_OUT="${RUN_DIR}/px_output_cpp.bin"
# ni nj nlcat dt dtbl it0 smois_init modis_veg seed
CFGS=("23 17 21 60 0 1 1 0 7" "19 13 20 30 0 1 1 1 8" "25 11 61 100 0 4 0 0 9" "17 15 24 60 180 1 1 0 10"
      "21 9 28 40 0 1 1 1 11" "16 14 40 60 0 1 1 0 12" "18 12 50 75 0 2 0 1 13" "31 5 21 60 0 1 0 1 14")
wrf_need r8
FORT="${RUN_DIR}/driver_px_fortran_r8"
wrf_fortran "$FORT" "${SCRIPT_DIR}/driver_px.f90"
cd "${RUN_DIR}"
for cfg in "${CFGS[@]}"; do
  set -- $cfg
  echo "=== Pleim-Xiu LSM Differential Test: $1 x $2 points, num_land_cat $3, dt $4 s, dtbl $5, it0 $6, smois_init $7, modis_veg $8 ==="
  python3 "${SCRIPT_DIR}/generate_inputs.py" --ni "$1" --nj "$2" --nlcat "$3" --dt "$4" --dtbl "$5" --it0 "$6" \
    --smois-init "$7" --modis-veg "$8" --steps 3 --seed "$9" --out "${INPUT_BIN}"
  "${HEAVY}" "$FORT" "${INPUT_BIN}" "${FORT_OUT}"
  "${HEAVY}" "${CPP_BIN}" "${INPUT_BIN}" "${CPP_OUT}"
  python3 "${SCRIPT_DIR}/compare.py" "${INPUT_BIN}" "${FORT_OUT}" "${CPP_OUT}"
done
echo "=== Pleim-Xiu LSM Differential Test PASSED ==="
