#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# P3 (mp_physics = 50 / 51) column test: WRF v4.8.0's p3_init and mp_p3_wrapper_wrf (module_mp_p3.o of the -r8
# -fdefault-double-8 build, WRF_R8D8_DIR) against the C++ p3_init / run_p3 (driver_p3_cpu of the CMake build) in
# double, several calls in a row (TH_OLD / QV_OLD carried), tolerance 0 in every output. With WRF_R4_DIR (a real*4
# build) also WRF real*4's against run_p3 in float.
#   run_test.sh BUILD_DIR      (BUILD_DIR: the directory of driver_p3_cpu; the work files go there)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$(cd "${1:?usage: run_test.sh BUILD_DIR}" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
HEAVY="${REPO_ROOT}/tools/heavy.sh"
. "${SCRIPT_DIR}/../wrf_fortran.sh"
CPP_BIN="${RUN_DIR}/driver_p3_cpu"

INPUT_BIN="${RUN_DIR}/p3_input.bin"
FORT_OUT="${RUN_DIR}/p3_output_fortran.bin"
CPP_OUT="${RUN_DIR}/p3_output_cpp.bin"
run_kind() {  # run_kind r8d8|r4 FLAG
  wrf_need "$1"
  # p3_init reads lookupTable_1 from '.' (WRF's run directory)
  local table="$W/run/p3_lookupTable_1.dat-v5.4_2momI"
  [ -f "$table" ] || { echo "no $table"; exit 1; }
  ln -sf "$table" p3_lookupTable_1.dat-v5.4_2momI
  local fort="${RUN_DIR}/driver_p3_fortran_$1"
  wrf_fortran "$fort" "${SCRIPT_DIR}/driver_p3.f90"
  # columns odd / even (the scalar tail of the vectorised exner pow), levels in the 48 / 64 / 128 tiers, dt 30 ... 300
  # s (sedimentation sub-steps), the cold start (itimestep 1: saturation adjustment, no specified-Nc activation) and a
  # later step with th_old / qv_old given, specified (50) and predicted (51) droplet number
  for cfg in "1001 41 60 1 0 7" "1001 41 60 1 1 8" "1000 50 120 5 0 9" "999 60 30 5 1 10" "601 90 300 2 1 11" \
             "600 44 180 3 0 12"; do
    set -- $cfg
    echo "=== P3 Differential Test ($WRF_KIND): $1 columns, $2 levels, dt $3 s, first itimestep $4, predicted Nc $5 ==="
    python3 "${SCRIPT_DIR}/generate_inputs.py" --cols "$1" --nz "$2" --dt "$3" --steps 3 --start-it "$4" \
      --predict-nc "$5" --seed "$6" --out "${INPUT_BIN}"
    "${HEAVY}" "$fort" "${INPUT_BIN}" "${FORT_OUT}" > /dev/null
    "${HEAVY}" "${CPP_BIN}" "${INPUT_BIN}" "${CPP_OUT}" $FLAG
    python3 "${SCRIPT_DIR}/compare.py" "${INPUT_BIN}" "${FORT_OUT}" "${CPP_OUT}" $FLAG
  done
}
cd "${RUN_DIR}"
FLAG= run_kind r8d8
if [ -n "${WRF_R4_DIR:-}" ]; then FLAG=--fp32 run_kind r4; fi
echo "=== P3 Differential Test PASSED ==="
