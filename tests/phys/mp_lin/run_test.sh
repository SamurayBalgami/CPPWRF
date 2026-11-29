#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Purdue Lin (mp_physics = 2) column test: WRF v4.8.0's lin_et_al (module_mp_lin.o of the -r8 build, WRF_DIR) against
# the C++ LinKernel in double (driver_lin_cpu of the CMake build), three calls in a row, tolerance 0 in every output
# and in ggamma's values. With WRF_R4_DIR (a real*4 build) also WRF real*4's lin_et_al against LinKernel in float.
#   run_test.sh BUILD_DIR      (BUILD_DIR: the directory of driver_lin_cpu; the work files go there)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$(cd "${1:?usage: run_test.sh BUILD_DIR}" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
HEAVY="${REPO_ROOT}/tools/heavy.sh"
. "${SCRIPT_DIR}/../wrf_fortran.sh"
CPP_BIN="${RUN_DIR}/driver_lin_cpu"
INPUT_BIN="${RUN_DIR}/lin_input.bin"
FORT_OUT="${RUN_DIR}/lin_output_fortran.bin"
CPP_OUT="${RUN_DIR}/lin_output_cpp.bin"
# levels in the 48 / 128 tiers, ni = 1, dt 20 s (one fall step) to 300 s (several), seeds
CFGS=("41 25 44 60 7" "40 20 50 180 8" "1 30 60 120 9" "33 9 90 300 10" "64 12 35 20 11")

run_kind() {  # run_kind r8|r4 FLAG
  wrf_need "$1"
  local fort="${RUN_DIR}/driver_lin_fortran_$1"
  wrf_fortran "$fort" "${SCRIPT_DIR}/driver_lin.f90"
  for cfg in "${CFGS[@]}"; do
    set -- $cfg
    echo "=== Lin Differential Test ($WRF_KIND): $1 x $2 columns, $3 levels, dt $4 s ==="
    python3 "${SCRIPT_DIR}/generate_inputs.py" --ni "$1" --nj "$2" --nz "$3" --dt "$4" --steps 3 --seed "$5" \
      --out "${INPUT_BIN}"
    "${HEAVY}" "$fort" "${INPUT_BIN}" "${FORT_OUT}"
    "${HEAVY}" "${CPP_BIN}" "${INPUT_BIN}" "${CPP_OUT}" $FLAG
    python3 "${SCRIPT_DIR}/compare.py" "${INPUT_BIN}" "${FORT_OUT}" "${CPP_OUT}" $FLAG
  done
}
cd "${RUN_DIR}"
FLAG= run_kind r8
if [ -n "${WRF_R4_DIR:-}" ]; then FLAG=--fp32 run_kind r4; fi
echo "=== Lin Differential Test PASSED ==="
