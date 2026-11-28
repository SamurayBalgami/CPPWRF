#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# nwp_diagnostics column test: WRF v4.8.0's cal_helicity (module_diffusion_em.o) and diagnostic_output_nwp
# (module_diag_nwp.o) of the -r8 -fdefault-double-8 build (WRF_R8D8_DIR: the hail diameter is DOUBLE PRECISION,
# REAL*16 in a plain -r8 build) against src/phys/driver/diag_nwp.hpp, tolerance 0: WSPD10MAX, UP_HELI_MAX, W_UP_MAX,
# W_DN_MAX, W_MEAN, GRPL_MAX, REFD_MAX, HAIL_MAXK1, HAIL_MAX2D, UH, W_COLMEAN, NUMCOLPTS, GRPL_COLINT every step.
#   run_test.sh WORK_DIR
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "${1:?usage: run_test.sh WORK_DIR}"
WORK_DIR="$(cd "$1" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
. "${SCRIPT_DIR}/../wrf_fortran.sh"
wrf_need r8d8
cd "${WORK_DIR}"
FORT_BIN="${WORK_DIR}/driver_nwp_fortran"
CPP_BIN="${WORK_DIR}/driver_nwp_cpu"
cp "${SCRIPT_DIR}/driver_nwp.F90" driver_nwp_pp.F90
gfortran -E -P -cpp driver_nwp_pp.F90 -o driver_nwp.f90
wrf_fortran "${FORT_BIN}" driver_nwp.f90
g++ -std=c++20 -O2 -ffp-contract=off -DCPPWRF_DOUBLE -I"${REPO_ROOT}/src" "${SCRIPT_DIR}/driver_nwp.cpp" \
  "${REPO_ROOT}/src/core/backend.cpp" "${REPO_ROOT}/src/core/halo.cpp" -o "${CPP_BIN}" -fopenmp -lmvec
# mp 6 (WSM6: the hail size from an exponential graupel distribution), mp 0 (no graupel); history intervals of 2, 3
# and 4 steps (the interval maxima's resets, W_MEAN's division)
for cfg in "1 6 3 24 19 33 7" "2 6 2 31 17 41 9" "3 0 3 24 19 33 7" "4 6 4 18 26 28 9"; do
  set -- $cfg
  echo "=== nwp_diagnostics: seed $1, mp_physics $2, history every $3 steps, ${4} x ${5} x ${6}, $7 steps ==="
  python3 "${SCRIPT_DIR}/generate_inputs.py" nwp_input.bin --seed "$1" --mp "$2" --hist "$3" --dt 60 --nx "$4" \
    --ny "$5" --nz "$6" --nt "$7"
  "${FORT_BIN}" nwp_input.bin nwp_output_fortran.bin
  "${CPP_BIN}" nwp_input.bin nwp_output_cpp.bin
  python3 "${SCRIPT_DIR}/compare.py" nwp_output_fortran.bin nwp_output_cpp.bin "$4" "$5"
done
echo "=== nwp_diagnostics column test PASSED ==="
