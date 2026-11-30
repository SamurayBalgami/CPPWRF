#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Goddard 4-ice microphysics (mp_physics = 7) column test: WRF v4.8.0's gsfcgce_4ice_nuwrf
# (module_mp_gsfcgce_4ice_nuwrf.o of the -r8 build, WRF_DIR: gamma_toshi in REAL*16, libmvec's pow in the chunk
# loops) against the C++ god_params and GodKernel in double (driver_god_cpu of the CMake build), several calls in a
# row with forcing between them, tolerance 0 in every output. Tiles of 1 to 47 columns (chunks of 16 with odd
# tails: the lanes of the vectorised loop), time steps 10 to 120 s, dx 1 to 30 km (thresh_evap), 30 to 70 levels,
# land and water points, columns warm to the top, the first step (itimestep 1: the latent heating arrays zeroed) and later ones, the radar
# reflectivity of a history step.
#   run_test.sh BUILD_DIR      (BUILD_DIR: the directory of driver_god_cpu; the work files go there)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$(cd "${1:?usage: run_test.sh BUILD_DIR}" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
HEAVY="${REPO_ROOT}/tools/heavy.sh"
. "${SCRIPT_DIR}/../wrf_fortran.sh"
CPP_BIN="${RUN_DIR}/driver_god_cpu"
INPUT_BIN="${RUN_DIR}/god_input.bin"
FORT_OUT="${RUN_DIR}/god_output_fortran.bin"
CPP_OUT="${RUN_DIR}/god_output_cpp.bin"
# ni nj nz steps it0 radar dt dx seed heavy warm
CFGS=("23 7 45 4 1 1 60 3000 7 0 0" "16 5 35 3 1 0 30 1000 8 0 1" "33 4 60 3 5 1 120 12000 9 1 0" "1 9 50 4 1 0 10 3000 10 0 0"
      "47 3 70 3 2 1 90 30000 11 1 1" "17 6 40 4 1 1 20 4000 12 0 0" "31 4 45 4 1 0 60 9000 13 1 0" "2 11 55 3 3 1 45 2000 14 1 1")
wrf_need r8
FORT="${RUN_DIR}/driver_god_fortran_r8"
wrf_fortran "$FORT" "${SCRIPT_DIR}/driver_god.f90"
for cfg in "${CFGS[@]}"; do
  set -- $cfg
  echo "=== Goddard Differential Test: $1 x $2 columns, $3 levels, $4 steps from itimestep $5, radar $6, dt $7 s, dx $8 m, heavy ${10}, warm ${11} ==="
  python3 "${SCRIPT_DIR}/generate_inputs.py" --ni "$1" --nj "$2" --nz "$3" --steps "$4" --it0 "$5" --radar "$6" \
    --dt "$7" --dx "$8" --seed "$9" --heavy "${10}" --warm "${11}" --out "${INPUT_BIN}"
  "${HEAVY}" "$FORT" "${INPUT_BIN}" "${FORT_OUT}" > "${RUN_DIR}/god_fortran.log"
  "${HEAVY}" "${CPP_BIN}" "${INPUT_BIN}" "${CPP_OUT}"
  python3 "${SCRIPT_DIR}/compare.py" "${INPUT_BIN}" "${FORT_OUT}" "${CPP_OUT}"
done
echo "=== Goddard Differential Test PASSED ==="
