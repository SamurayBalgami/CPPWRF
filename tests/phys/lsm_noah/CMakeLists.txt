# SPDX-License-Identifier: GPL-3.0-or-later
cmake_minimum_required(VERSION 3.24)

set(CPPWRF_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../../..")

# The Fortran side (WRF's module_sf_noahlsm.o, module_sf_noahdrv.o) is compiled and linked by run_test.sh
# (tests/phys/wrf_fortran.sh)

# 1. C++ Driver (CPU FP64)
add_executable(driver_noah_cpu
  driver_noah.cpp
  ${CPPWRF_ROOT}/src/phys/lsm_noah/noah.cpp
  ${CPPWRF_ROOT}/src/phys/lsm_noah/noah_tables.cpp
  ${CPPWRF_ROOT}/src/core/backend.cpp
)
target_include_directories(driver_noah_cpu PRIVATE
  ${CPPWRF_ROOT}/src
  ${CMAKE_CURRENT_SOURCE_DIR}
)
target_compile_definitions(driver_noah_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_noah_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_noah_cpu PRIVATE
  OpenMP::OpenMP_CXX
)

# 3. CUDA Drivers (if CUDA enabled)
if(CMAKE_CUDA_COMPILER AND (NOT DEFINED CPPWRF_ENABLE_CUDA OR CPPWRF_ENABLE_CUDA))
  add_executable(driver_noah_cuda_dp
    driver_noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah_tables.cpp
    ${CPPWRF_ROOT}/src/core/backend.cpp
  )
  set_source_files_properties(
    driver_noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah_tables.cpp
    ${CPPWRF_ROOT}/src/core/backend.cpp
    PROPERTIES LANGUAGE CUDA
  )
  target_include_directories(driver_noah_cuda_dp PRIVATE
    ${CPPWRF_ROOT}/src
    ${CMAKE_CURRENT_SOURCE_DIR}
  )
  target_compile_definitions(driver_noah_cuda_dp PRIVATE CPPWRF_USE_CUDA CPPWRF_DOUBLE)
  # FP64: WRF real*8's arithmetic, no fused multiply-add (the build's CUDA flags have it only when CPPWRF_DOUBLE)
  target_compile_options(driver_noah_cuda_dp PRIVATE --expt-relaxed-constexpr --fmad=false)

  add_executable(driver_noah_cuda_sp
    driver_noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah_tables.cpp
    ${CPPWRF_ROOT}/src/core/backend.cpp
  )
  set_source_files_properties(
    driver_noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah.cpp
    ${CPPWRF_ROOT}/src/phys/lsm_noah/noah_tables.cpp
    ${CPPWRF_ROOT}/src/core/backend.cpp
    PROPERTIES LANGUAGE CUDA
  )
  target_include_directories(driver_noah_cuda_sp PRIVATE
    ${CPPWRF_ROOT}/src
    ${CMAKE_CURRENT_SOURCE_DIR}
  )
  target_compile_definitions(driver_noah_cuda_sp PRIVATE CPPWRF_USE_CUDA)
  target_compile_options(driver_noah_cuda_sp PRIVATE --expt-relaxed-constexpr)
endif()

# 4. CTest entry
find_package(Python3 COMPONENTS Interpreter REQUIRED)
add_test(
  NAME test_phys_noah
  COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/run_test.sh ${CMAKE_CURRENT_BINARY_DIR}
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
# CPPWRF_LIBMVEC_VENDOR: WRF's side links the vector functions of the same vendor (tests/phys/wrf_fortran.sh)
set_tests_properties(test_phys_noah PROPERTIES LABELS diff SKIP_RETURN_CODE 77
                     ENVIRONMENT "CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR}")

# The same comparison with every zero of the generated inputs written as -0.0 (tests/phys/negzero): the signed-zero
# ties of MIN / MAX (gfortran -O2 returns a zero constant on a tie, else the second operand) must follow WRF's
add_test(
  NAME test_phys_noah_negzero
  COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/run_test.sh ${CMAKE_CURRENT_BINARY_DIR}
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(test_phys_noah_negzero PROPERTIES LABELS diff SKIP_RETURN_CODE 77
                     ENVIRONMENT "CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR};CPPWRF_NEGZERO=1;PYTHONPATH=${CPPWRF_ROOT}/tests/phys/negzero")
# and with each zero's sign drawn (CPPWRF_NEGZERO=mix: opposite zeros meet in the MIN / MAX of two variables)
add_test(
  NAME test_phys_noah_negzero_mix
  COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/run_test.sh ${CMAKE_CURRENT_BINARY_DIR}
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(test_phys_noah_negzero_mix PROPERTIES LABELS diff SKIP_RETURN_CODE 77
                     ENVIRONMENT "CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR};CPPWRF_NEGZERO=mix;PYTHONPATH=${CPPWRF_ROOT}/tests/phys/negzero")
# all write their inputs and outputs in this directory
set_tests_properties(test_phys_noah test_phys_noah_negzero test_phys_noah_negzero_mix PROPERTIES RESOURCE_LOCK lsm_noah_dir)
