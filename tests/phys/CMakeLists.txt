# SPDX-License-Identifier: GPL-3.0-or-later
cmake_minimum_required(VERSION 3.24)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(cppwrf_phys_tests LANGUAGES C CXX)
  set(CMAKE_CXX_STANDARD 20)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  enable_testing()
  find_package(OpenMP REQUIRED COMPONENTS CXX)
  set(CPPWRF_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../..")
  # the vendor of the rcpps tables (the root CMakeLists.txt's option): the drivers built here and WRF's side
  # (ctest's CPPWRF_LIBMVEC_VENDOR, tests/phys/wrf_fortran.sh) take the same one
  set(CPPWRF_LIBMVEC_VENDOR intel CACHE STRING "CPU vendor whose libmvec results the tests reproduce: intel or amd")
  if(CPPWRF_LIBMVEC_VENDOR STREQUAL "amd")
    add_compile_definitions(CPPWRF_LIBMVEC_AMD)
  elseif(NOT CPPWRF_LIBMVEC_VENDOR STREQUAL "intel")
    message(FATAL_ERROR "CPPWRF_LIBMVEC_VENDOR must be intel or amd, not '${CPPWRF_LIBMVEC_VENDOR}'")
  endif()
else()
  set(CPPWRF_ROOT "${CMAKE_SOURCE_DIR}")
endif()

# -march=native only with CPPWRF_NATIVE (default ON); OFF for portable binaries: a shared compiler cache (the CI's
# ccache) would otherwise hand one runner's AVX-512 objects to a CPU without them (Illegal instruction). The
# parent's CMAKE_CXX_FLAGS (e.g. -march=skylake) apply then; -ffp-contract=off keeps the arithmetic identical.
if(NOT DEFINED CPPWRF_NATIVE OR CPPWRF_NATIVE)
  set(CPPWRF_TEST_MARCH -march=native)
else()
  set(CPPWRF_TEST_MARCH "")
endif()

# Column tests of the physics schemes against WRF v4.8.0's own compiled code. The C++ drivers are built here
# (CPU FP64); each run_test.sh compiles its Fortran driver and links it to the objects of the WRF build that made
# the model's references (tests/phys/wrf_fortran.sh: WRF_DIR = -r8, WRF_R8D8_DIR = -r8 -fdefault-double-8). Without
# that build a test exits 77 (skipped). No WRF source is compiled by a test.

# C++ drivers of Kessler, WSM6 (and its radar reflectivity), the revised MM5 surface layer and YSU (CPU FP64)
foreach(t "mp_kessler;driver_kessler_cpu;driver_kessler.cpp;mp_kessler/kessler.cpp"
          "mp_wsm6;driver_wsm6_cpu;driver_wsm6.cpp;mp_wsm6/wsm6.cpp"
          "mp_radar;driver_radar_cpu;driver_radar.cpp;mp_wsm6/wsm6.cpp"
          "sf_sfclayrev;driver_sfclayrev_cpu;driver_sfclayrev.cpp;sf_sfclayrev/sfclayrev.cpp"
          "bl_ysu;driver_ysu_cpu;driver_ysu.cpp;bl_ysu/ysu.cpp")
  list(GET t 0 dir)
  list(GET t 1 exe)
  list(GET t 2 drv)
  list(GET t 3 src)
  add_executable(${exe} ${dir}/${drv} ${CPPWRF_ROOT}/src/phys/${src} ${CPPWRF_ROOT}/src/core/backend.cpp)
  target_include_directories(${exe} PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
  target_compile_definitions(${exe} PRIVATE CPPWRF_DOUBLE)
  target_compile_options(${exe} PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
  target_link_libraries(${exe} PRIVATE OpenMP::OpenMP_CXX)
endforeach()

# P3 (column work buffers; libmvec: WRF's vectorised exner pow)
add_executable(driver_p3_cpu mp_p3/driver_p3.cpp ${CPPWRF_ROOT}/src/phys/mp_p3/p3.cpp
               ${CPPWRF_ROOT}/src/core/backend.cpp ${CPPWRF_ROOT}/src/core/column_work.cpp)
target_include_directories(driver_p3_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_p3_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_p3_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_p3_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)

# WSM5 and WSM3 (header-only kernels; libmvec: WRF's vectorised log / exp)
add_executable(driver_wsm_cpu mp_wsm35/driver_wsm.cpp ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_wsm_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_wsm_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_wsm_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_wsm_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)

# Purdue Lin (header-only kernel; FP64 and, with WRF_R4_DIR, FP32)
add_executable(driver_lin_cpu mp_lin/driver_lin.cpp ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_lin_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_lin_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_lin_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_lin_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)

# Pleim-Xiu LSM (header-only kernel; libmvec: WRF's vectorised log of VEGELAND's land-use sum)
add_executable(driver_px_cpu lsm_px/driver_px.cpp ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_px_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_px_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_px_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_px_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)

# WDM6 (header-only kernel; libmvec: WRF's vectorised log / exp of the diffac loop)
add_executable(driver_wdm_cpu mp_wdm/driver_wdm.cpp ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_wdm_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_wdm_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_wdm_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_wdm_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)
# NSSL 2-moment (header-only row kernel; libmvec: WRF's vectorised pow in ziegfall1d / nucond / nssl_2mom_gs)
add_executable(driver_nssl_cpu mp_nssl/driver_nssl.cpp ${CPPWRF_ROOT}/src/phys/mp_nssl/nssl.cpp
               ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_nssl_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_nssl_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_nssl_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_nssl_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)

# Ferrier-Aligo (header-only column kernel; no libmvec in WRF's object)
add_executable(driver_fer_cpu mp_fer/driver_fer.cpp ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_fer_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_fer_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_fer_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_fer_cpu PRIVATE OpenMP::OpenMP_CXX m)

# Goddard 4-ice (column kernel + host constants; libmvec: WRF's vectorised pow in the chunk loops)
add_executable(driver_god_cpu mp_gsfcgce/driver_god.cpp ${CPPWRF_ROOT}/src/phys/mp_gsfcgce/gsfcgce_host.cpp
               ${CPPWRF_ROOT}/src/core/backend.cpp)
target_include_directories(driver_god_cpu PRIVATE ${CPPWRF_ROOT}/src ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(driver_god_cpu PRIVATE CPPWRF_DOUBLE)
target_compile_options(driver_god_cpu PRIVATE -O3 ${CPPWRF_TEST_MARCH} -ffp-contract=off)
target_link_libraries(driver_god_cpu PRIVATE OpenMP::OpenMP_CXX mvec m)

# Kain-Fritsch, Noah LSM, Thompson (own CMake files: tables and column drivers)
foreach(scheme cu_kf lsm_noah mp_thompson)
  add_subdirectory(${scheme})
endforeach()

# ctest entries (label diff). Schemes with CMake drivers get this build directory; the others (MYJ, Noah ice,
# Noah-MP, MYNN, BMJ, MSKF, Grell-3D, SLUCM) build their drivers in their own work directory.
set(PHYS_BIN ${CMAKE_CURRENT_BINARY_DIR})
set(PHYS_NEGZERO_MIX wsm6 wsm35 nssl cu_g3 lsm_noahmp bl_mynn sf_mynn bl_qnse sf_urban lsm_ruc)
foreach(t "kessler;mp_kessler;${PHYS_BIN}"
          "wsm6;mp_wsm6;${PHYS_BIN}"
          "radar;mp_radar;${PHYS_BIN}"
          "sfclayrev;sf_sfclayrev;${PHYS_BIN}"
          "ysu;bl_ysu;${PHYS_BIN}"
          "p3;mp_p3;${PHYS_BIN}"
          "wsm35;mp_wsm35;${PHYS_BIN}"
          "lin;mp_lin;${PHYS_BIN}"
          "px;lsm_px;${PHYS_BIN}"
          "wdm;mp_wdm;${PHYS_BIN}"
          "nssl;mp_nssl;${PHYS_BIN}"
          "fer;mp_fer;${PHYS_BIN}"
          "god;mp_gsfcgce;${PHYS_BIN}"
          "bl_myj;bl_myj;${PHYS_BIN}/bl_myj_test"
          "cu_bmj;cu_bmj;${PHYS_BIN}/cu_bmj_test"
          "cu_mskf;cu_mskf;${PHYS_BIN}/cu_mskf_test"
          "cu_g3;cu_g3;${PHYS_BIN}/cu_g3_test"
          "lsm_noah_ice;lsm_noah_ice;${PHYS_BIN}/lsm_noah_ice_test"
          "lsm_noahmp;lsm_noahmp;${PHYS_BIN}/lsm_noahmp_test"
          "bl_mynn;bl_mynn;${PHYS_BIN}/bl_mynn_test"
          "sf_mynn;sf_mynn;${PHYS_BIN}/sf_mynn_test"
          "bl_boulac;bl_boulac;${PHYS_BIN}/bl_boulac_test"
          "bl_qnse;bl_qnse;${PHYS_BIN}/bl_qnse_test"
          "bl_mfshconv;bl_mfshconv;${PHYS_BIN}/bl_mfshconv_test"
          "sf_urban;sf_urban;${PHYS_BIN}/sf_urban_test"
          "sf_lake;sf_lake;${PHYS_BIN}/sf_lake_test"
          "lsm_ruc;lsm_ruc;${PHYS_BIN}/lsm_ruc_test"
          "topo;topo;${PHYS_BIN}/topo_test"
          "diag_nwp;diag_nwp;${PHYS_BIN}/diag_nwp_test")
  list(GET t 0 name)
  list(GET t 1 dir)
  list(GET t 2 work)
  add_test(NAME test_phys_${name} COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/${dir}/run_test.sh ${work}
           WORKING_DIRECTORY ${PHYS_BIN})
  # CPPWRF_LIBMVEC_VENDOR: WRF's side links the vector functions of the same vendor (tests/phys/wrf_fortran.sh)
  set_tests_properties(test_phys_${name} PROPERTIES LABELS diff SKIP_RETURN_CODE 77
                       ENVIRONMENT "CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR}")
  # The same comparison with each zero of the generated inputs given a sign of its own (tests/phys/negzero,
  # CPPWRF_NEGZERO=mix): opposite zeros meet in the scheme's MIN / MAX of two variables, whose tie side is the
  # operand order of WRF's optimized code (tools/varmax.py)
  if(name IN_LIST PHYS_NEGZERO_MIX)
    add_test(NAME test_phys_${name}_negzero COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/${dir}/run_test.sh ${work}
             WORKING_DIRECTORY ${PHYS_BIN})
    set_tests_properties(test_phys_${name}_negzero PROPERTIES LABELS diff SKIP_RETURN_CODE 77
                         ENVIRONMENT "CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR};CPPWRF_NEGZERO=mix;PYTHONPATH=${CPPWRF_ROOT}/tests/phys/negzero"
                         RESOURCE_LOCK phys_${name}_dir)
    set_tests_properties(test_phys_${name} PROPERTIES RESOURCE_LOCK phys_${name}_dir)
  endif()
endforeach()
# the QNSE, EDKF and lake drivers build with the parent's -march choice (CPPWRF_NATIVE)
set_tests_properties(test_phys_bl_qnse test_phys_bl_mfshconv test_phys_sf_lake PROPERTIES ENVIRONMENT
                     "CPPWRF_TEST_MARCH=${CPPWRF_TEST_MARCH};CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR}")
set_tests_properties(test_phys_bl_qnse_negzero PROPERTIES ENVIRONMENT
                     "CPPWRF_TEST_MARCH=${CPPWRF_TEST_MARCH};CPPWRF_LIBMVEC_VENDOR=${CPPWRF_LIBMVEC_VENDOR};CPPWRF_NEGZERO=mix;PYTHONPATH=${CPPWRF_ROOT}/tests/phys/negzero")
