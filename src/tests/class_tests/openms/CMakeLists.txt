# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Stephan Aiche $
# $Authors: Stephan Aiche $
# --------------------------------------------------------------------------


project("OpenMS_class_tests_openms")

#------------------------------------------------------------------------------
# Configure test file to get the TEST_DATA_PATH into the tests
set(CF_OPENMS_TEST_DATA_PATH "${PROJECT_SOURCE_DIR}/data/")
set (CONFIGURED_TEST_CONFIG_H "${PROJECT_BINARY_DIR}/include/OpenMS/test_config.h")
configure_file(${PROJECT_SOURCE_DIR}/include/OpenMS/test_config.h.in ${CONFIGURED_TEST_CONFIG_H})

#------------------------------------------------------------------------------
# get the test executables
include(executables.cmake)

#------------------------------------------------------------------------------
# scan this project's include dir for API docs, so TestFileValidation.h's
# VALIDATE_TMP_FILES / VALIDATE_FILE land on the ClassTest doxygen page
openms_doc_path("${PROJECT_SOURCE_DIR}/include")

#------------------------------------------------------------------------------
# Include directories for tests
set(OPENMS_CLASS_TESTS_INTERNAL_INCLUDE_DIRECTORIES "${PROJECT_BINARY_DIR}/include/;${PROJECT_SOURCE_DIR}/include/")
# add OpenMS directories
set(OPENMS_CLASS_TESTS_EXTERNAL_INCLUDE_DIRECTORIES "${OpenMS_INCLUDE_DIRECTORIES};${Boost_INCLUDE_DIRS}")
include_directories(${OPENMS_CLASS_TESTS_INTERNAL_INCLUDE_DIRECTORIES})
include_directories(SYSTEM ${OPENMS_CLASS_TESTS_EXTERNAL_INCLUDE_DIRECTORIES})

#------------------------------------------------------------------------------
# disable optimization for tests for gcc like compilers
if (CMAKE_COMPILER_IS_INTELCXX OR CMAKE_COMPILER_IS_GNUCXX OR CMAKE_COMPILER_IS_CLANG)
  set(_TMP_CMAKE_CXX_FLAGS_RELEASE ${CMAKE_CXX_FLAGS_RELEASE})
  set(CMAKE_CXX_FLAGS_RELEASE "-O0")
endif()

#------------------------------------------------------------------------------
# Add the actual tests
foreach(_class_test ${TEST_executables})
  add_executable(${_class_test} source/${_class_test}.cpp)
  target_link_libraries(${_class_test} OpenMSTestSupport ${OpenMS_LIBRARIES})
  openms_add_executable_compiler_flags(${_class_test})
  add_test(${_class_test} ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/${_class_test})
  # only add OPENMP flags to gcc linker (except Mac OS X, due to compiler bug
  # see https://sourceforge.net/apps/trac/open-ms/ticket/280 for details)
  if (OPENMP_FOUND AND NOT MSVC AND NOT ${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
    set_target_properties(${_class_test} PROPERTIES LINK_FLAGS ${OpenMP_CXX_FLAGS})
  endif()
endforeach(_class_test)

#------------------------------------------------------------------------------
# some tests need special treatment

# These tests spell UTF-8 text as narrow string literals. MSVC would encode them in
# the build machine's code page instead (and read the source as such).
if (MSVC)
  foreach(_utf8_test StringManager_test XMLHandler_test XMLParserBackend_test)
    if (TARGET ${_utf8_test})
      target_compile_options(${_utf8_test} PRIVATE /utf-8)
    endif()
  endforeach()
endif()

# Class tests of classes that live with a TOPP tool rather than in the library. A tool that
# has a test/CMakeLists.txt gets it added here, and declares its tests with
# openms_add_tool_class_test(), which cmake/class_test_macros.cmake defines. Adding a test/
# folder to a tool is all it takes; nothing in this file changes.
#
# They are declared from this project rather than from the tool's own CMakeLists.txt because
# src/topp is configured before src/tests: at that point OpenMS/test_config.h has not been
# generated, the -O0 test flags and the test runtime output directory are unset, and the
# ENABLE_CLASS_TESTING/PACKAGE_TYPE gating of src/tests/CMakeLists.txt does not exist yet.
#
# TOPP_TOOLS is empty when BUILD_TOPP_TOOLS is OFF, so a build that does not want the tools
# does not compile their sources into test binaries either.

include("${OPENMS_HOST_DIRECTORY}/cmake/class_test_macros.cmake")

foreach(_topp_tool ${TOPP_TOOLS})
  if(EXISTS "${OPENMS_HOST_DIRECTORY}/src/topp/${_topp_tool}/test/CMakeLists.txt")
    add_subdirectory("${OPENMS_HOST_DIRECTORY}/src/topp/${_topp_tool}/test"
                     "topp_${_topp_tool}_tests")
  endif()
endforeach()

# FragmentIndex_test: its main() holds about a hundred FragmentIndex objects of 7 KB each, one or more per section.
# MSVC does not share the stack slots of the sections, so the frame alone comes close to the 1 MB default stack of
# Windows (938 KB without slot reuse at the time of writing), and the singletons initialised in the first section
# overflowed it. Give the test the 8 MB of a Linux main thread.
# ProSEAlgorithm_test: the same, 834 KB without slot reuse (GCC -O2 -fstack-reuse=none -fstack-usage, 2026-11-02), and the
# searches of its chimeric section overflowed what was left (an access violation that CTest reports as a SegFault).
if (MSVC)
  target_link_options(FragmentIndex_test PRIVATE "/STACK:8388608")
  target_link_options(ProSEAlgorithm_test PRIVATE "/STACK:8388608")
endif()

# StopWatch_test needs to be run alone to avoid timing errors
set_tests_properties(StopWatch_test PROPERTIES RUN_SERIAL 1)

# PipEchoAlgorithm_realistic_test synthesises ~10k features across 3 runs and
# drives the LIBSVM-based MBR FDR path over many rounds. It is slow (seconds to
# minutes) and skips silently unless OPENMS_RUN_SLOW_TESTS is set, so it does
# not bloat the default CI run. Labelled "slow" so it can be excluded/selected
# explicitly (e.g. ctest -LE slow) and given a generous timeout for when it runs.
set_tests_properties(PipEchoAlgorithm_realistic_test PROPERTIES LABELS "slow" TIMEOUT 1800)

# Percolator_subprocess_parity_test runs side-by-side comparisons against the
# external `percolator` binary. Tests that need it are gated via the
# PERCOLATOR_BINARY environment variable and skip silently when unset. Search
# PATH first, then fall back to the repo's bundled THIRDPARTY/<os>/<arch>/
# layout so local dev builds pick it up automatically.
set(_percolator_thirdparty_hints)
if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
  list(APPEND _percolator_thirdparty_hints
    "${OpenMS_SOURCE_DIR}/THIRDPARTY/Linux/${CMAKE_SYSTEM_PROCESSOR}/Percolator"
    "${CMAKE_SOURCE_DIR}/THIRDPARTY/Linux/${CMAKE_SYSTEM_PROCESSOR}/Percolator")
elseif (CMAKE_SYSTEM_NAME STREQUAL "Darwin")
  list(APPEND _percolator_thirdparty_hints
    "${OpenMS_SOURCE_DIR}/THIRDPARTY/MacOS/${CMAKE_SYSTEM_PROCESSOR}/Percolator"
    "${CMAKE_SOURCE_DIR}/THIRDPARTY/MacOS/${CMAKE_SYSTEM_PROCESSOR}/Percolator")
endif()
find_program(PERCOLATOR_BINARY_FOR_TEST percolator
  PATHS ENV PATH ${_percolator_thirdparty_hints})

if (PERCOLATOR_BINARY_FOR_TEST)
  set_tests_properties(Percolator_subprocess_parity_test PROPERTIES
    ENVIRONMENT "PERCOLATOR_BINARY=${PERCOLATOR_BINARY_FOR_TEST}")
  # Compute PercolatorAdapter path at configure time.
  # TOPP tools are placed in ${CMAKE_BINARY_DIR}/bin/ (the root build dir's bin/),
  # which is the same directory that the top-level CMakeLists sets as
  # CMAKE_RUNTIME_OUTPUT_DIRECTORY. Generator expressions like $<TARGET_FILE:...>
  # cannot be evaluated in ENVIRONMENT properties across sub-project boundaries.
  if (WIN32)
    set(_percolator_adapter_suffix ".exe")
  else()
    set(_percolator_adapter_suffix "")
  endif()
  set(_percolator_adapter_path "${CMAKE_BINARY_DIR}/bin/PercolatorAdapter${_percolator_adapter_suffix}")
  set_tests_properties(PercolatorAdapter_parity_test PROPERTIES
    ENVIRONMENT "PERCOLATOR_BINARY=${PERCOLATOR_BINARY_FOR_TEST};PERCOLATOR_ADAPTER_BINARY=${_percolator_adapter_path}")
  message(STATUS "Percolator_subprocess_parity_test: enabled (found ${PERCOLATOR_BINARY_FOR_TEST})")
  message(STATUS "PercolatorAdapter_parity_test: enabled (adapter at ${_percolator_adapter_path})")
else()
  message(STATUS "Percolator_subprocess_parity_test: subprocess sections skipped (percolator binary not on PATH nor in THIRDPARTY)")
  message(STATUS "PercolatorAdapter_parity_test: subprocess sections skipped (percolator binary not on PATH nor in THIRDPARTY)")
endif()

#------------------------------------------------------------------------------
# 2 - add link dependencies
target_link_libraries(Base64_test ZLIB::ZLIB)
target_link_libraries(Libzip_test libzip::zip)
target_link_libraries(ZipRandomAccessFile_test libzip::zip)
target_link_libraries(UniqueIdGenerator_test Threads::Threads)
target_link_libraries(SpectraSTSimilarityScore_test Eigen3::Eigen)
target_link_libraries(BinnedSpectrum_test Eigen3::Eigen)
target_link_libraries(BilinearInterpolation_test Eigen3::Eigen)
target_link_libraries(MatrixEigen_test Eigen3::Eigen)
target_link_libraries(MRMScoring_test Eigen3::Eigen)
# The vendored Percolator is linked PRIVATE into libOpenMS with hidden symbols.
# These tests call its classes directly, so they link the static library.
target_link_libraries(PercolatorPosteriorEstimator_test OpenMS_Percolator)
target_link_libraries(PercolatorTron_test OpenMS_Percolator)
target_link_libraries(PercolatorNewton_test OpenMS_Percolator)
target_link_libraries(PercolatorSampler_test OpenMS_Percolator)
target_link_libraries(PercolatorBestPositive_test OpenMS_Percolator)
target_link_libraries(PercolatorScores_test OpenMS_Percolator)

target_link_libraries(OSWParquetFile_test ${OPENMS_ARROW_TARGET})
target_link_libraries(IdentificationDataFile_test ${OPENMS_ARROW_TARGET} ${OPENMS_PARQUET_TARGET})
# Reads the stored matches.parquet with parquet::arrow itself, which libOpenMS does not re-export on every platform.
target_link_libraries(IdentificationDataArrow_test ${OPENMS_ARROW_TARGET} ${OPENMS_PARQUET_TARGET})

target_link_libraries(Arrow_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(MSExperimentArrowExport_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(ConsensusMapArrowExport_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(ProteinGroupArrowExport_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(QPXFile_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
# Reads the mz view's schema and list columns with Arrow itself
target_link_libraries(QPXDatasetExport_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
# Builds its invalid inputs with arrow::FloatBuilder / ArrayData::Make rather than through the
# exporters, so it needs Arrow itself, not just what OpenMS re-exports. On Linux/macOS the symbols
# happen to be reachable through libOpenMS; on Windows they are dllimport and the link fails.
target_link_libraries(QPXValueValidation_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(ProteinIdentificationArrowIO_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(FeatureMapArrowIO_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(ArrowTableStream_test ${OPENMS_ARROW_TARGET})
target_link_libraries(ConsensusMapArrowIO_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(XICParquetFile_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(XIMParquetFile_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(Libzip_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)
target_link_libraries(ZipRandomAccessFile_test
  ${OPENMS_ARROW_TARGET}
  ${OPENMS_PARQUET_TARGET}
)

if (TARGET TransitionParquetFile_test)
  target_link_libraries(TransitionParquetFile_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathOSWParquetReader_test)
  target_link_libraries(OpenSwathOSWParquetReader_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathOSWParquetWriter_test)
  target_link_libraries(OpenSwathOSWParquetWriter_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathOSWParquetRoundTrip_test)
  target_link_libraries(OpenSwathOSWParquetRoundTrip_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathExport_test)
  target_link_libraries(OpenSwathExport_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathPercolatorScoring_test)
  target_link_libraries(OpenSwathPercolatorScoring_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
  #Test calls sqlite3 directly, so linkage required.
  if(OPENMS_USE_VCPKG AND TARGET unofficial::sqlite3::sqlite3)
    target_link_libraries(OpenSwathPercolatorScoring_test unofficial::sqlite3::sqlite3)
  elseif(TARGET SQLite::SQLite3)
    target_link_libraries(OpenSwathPercolatorScoring_test SQLite::SQLite3)
  elseif(TARGET SQLiteCpp)
    target_link_libraries(OpenSwathPercolatorScoring_test SQLiteCpp ${OPENMS_SQLITECPP_EXTRA_LIBS})
  elseif(TARGET sqlite3)
    target_link_libraries(OpenSwathPercolatorScoring_test sqlite3)
  endif()
endif()
if (TARGET ArrowSchemaRegistry_test)
  target_link_libraries(ArrowSchemaRegistry_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathResultsExporter_test)
  target_link_libraries(OpenSwathResultsExporter_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET OpenSwathParquetExporter_test)
  target_link_libraries(OpenSwathParquetExporter_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET ArrowIOHelpers_test)
  target_link_libraries(ArrowIOHelpers_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
# Builds its fixture tables with arrow::*Builder rather than through an exporter, so it needs
# Arrow itself, not just what OpenMS re-exports -- the same reason QPXValueValidation_test does.
if (TARGET ParquetTableComparator_test)
  target_link_libraries(ParquetTableComparator_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()
if (TARGET ParquetFile_test)
  target_link_libraries(ParquetFile_test
    ${OPENMS_ARROW_TARGET}
    ${OPENMS_PARQUET_TARGET}
  )
endif()

if (TARGET BrukerTimsFile_test AND WITH_OPENTIMS)
  target_link_libraries(BrukerTimsFile_test opentims::opentims_cpp)
  if(OPENMS_USE_VCPKG AND TARGET unofficial::sqlite3::sqlite3)
    target_link_libraries(BrukerTimsFile_test unofficial::sqlite3::sqlite3)
  elseif(TARGET SQLite::SQLite3)
    target_link_libraries(BrukerTimsFile_test SQLite::SQLite3)
  elseif(TARGET SQLiteCpp)
    target_link_libraries(BrukerTimsFile_test SQLiteCpp ${OPENMS_SQLITECPP_EXTRA_LIBS})
  elseif(TARGET sqlite3)
    target_link_libraries(BrukerTimsFile_test sqlite3)
  endif()
endif()

if (TARGET BrukerTimsFile_test AND OPENTIMS_DDA_TEST_DATA)
  target_compile_definitions(BrukerTimsFile_test PRIVATE
    OPENTIMS_DDA_TEST_DATA="${OPENTIMS_DDA_TEST_DATA}"
    OPENTIMS_DIA_TEST_DATA="${OPENTIMS_DIA_TEST_DATA}"
    OPENTIMS_TEST_FASTA="${OPENTIMS_TEST_FASTA}")
  # This test loads real Bruker .d files (DDA + DIA) including frame aggregation,
  # a peptide search engine run, and three-way (greedy vs. hill) centroiding
  # comparisons (which add 4 extra full-fixture loads), so it needs a generous timeout.
  set_tests_properties(BrukerTimsFile_test PROPERTIES TIMEOUT 3600)
endif()

# Real Bruker TSF runs (timsTOF without ion mobility), if given: OPENTIMS_TSF_TEST_DATA, the .d directory of an LC-MS run
# with TIMS off (MassIVE MSV000095813, 'Molecular Networking_OE_timsOFF.d'), and OPENTIMS_TSF_IMAGING_TEST_DATA, that of a
# MALDI imaging run (MassIVE MSV000088438, 20210920_vc_rugose_1mMTCA_gordon.d). The tests compare with the Bruker SDK.
if (TARGET BrukerTimsFile_test AND OPENTIMS_TSF_TEST_DATA)
  target_compile_definitions(BrukerTimsFile_test PRIVATE OPENTIMS_TSF_TEST_DATA="${OPENTIMS_TSF_TEST_DATA}")
endif()
if (TARGET BrukerTimsImagingFile_test AND OPENTIMS_TSF_IMAGING_TEST_DATA)
  target_compile_definitions(BrukerTimsImagingFile_test PRIVATE OPENTIMS_TSF_IMAGING_TEST_DATA="${OPENTIMS_TSF_IMAGING_TEST_DATA}")
endif()

# Tests reading real Thermo .raw files: ThermoRawFile_test reads every fixture, the
# random-access tests only the small one.
set(_thermo_raw_tests ThermoRawFile_test OnDiscThermoRawExperiment_test SpectrumAccessOnDisc_test)
foreach(_thermo_test ${_thermo_raw_tests})
  if (TARGET ${_thermo_test} AND WITH_THERMO_RAW AND THERMO_RAW_TEST_DATA)
    target_compile_definitions(${_thermo_test} PRIVATE
      THERMO_RAW_TEST_DATA="${THERMO_RAW_TEST_DATA}")
  endif()
endforeach()

# Optional Thermo FAIMS-DIA integration fixture. It can be supplied explicitly via
# THERMO_FAIMS_DIA_TEST_DATA or downloaded by ENABLE_THERMO_FAIMS_DIA_TESTS.
if (TARGET ThermoRawFile_test AND WITH_THERMO_RAW AND THERMO_FAIMS_DIA_TEST_DATA)
  # Normalize manually supplied native paths (especially Windows paths with
  # backslashes) before embedding the value as a C/C++ string literal.
  file(TO_CMAKE_PATH "${THERMO_FAIMS_DIA_TEST_DATA}" _thermo_faims_dia_test_data)
  target_compile_definitions(ThermoRawFile_test PRIVATE
    THERMO_FAIMS_DIA_TEST_DATA="${_thermo_faims_dia_test_data}")
endif()

# Optional Thermo Orbitrap Ascend regression fixture (scan trailers that leave out fields).
# It can be supplied explicitly via THERMO_ASCEND_TEST_DATA or downloaded by
# ENABLE_THERMO_ASCEND_TESTS.
if (TARGET ThermoRawFile_test AND WITH_THERMO_RAW AND THERMO_ASCEND_TEST_DATA)
  file(TO_CMAKE_PATH "${THERMO_ASCEND_TEST_DATA}" _thermo_ascend_test_data)
  target_compile_definitions(ThermoRawFile_test PRIVATE
    THERMO_ASCEND_TEST_DATA="${_thermo_ascend_test_data}")
endif()

# Optional real SCIEX TripleTOF SWATH run (SCIEX_WIFF_TEST_DATA, .wiff with its .wiff.scan
# next to it) and an mzML conversion of it (SCIEX_WIFF_MZML_TEST_DATA); both are declared
# in the top-level CMakeLists.txt. The .wiff alone enables a load-and-sanity-check section;
# the comparison against the mzML needs both. Sections whose data is unset are skipped.
if (TARGET SciexWiffFile_test AND WITH_SCIEX_WIFF AND SCIEX_WIFF_TEST_DATA)
  # Normalize native (Windows) paths before embedding them as C++ string literals.
  file(TO_CMAKE_PATH "${SCIEX_WIFF_TEST_DATA}" _sciex_wiff_test_data)
  target_compile_definitions(SciexWiffFile_test PRIVATE
    SCIEX_WIFF_TEST_DATA="${_sciex_wiff_test_data}")
  if (SCIEX_WIFF_MZML_TEST_DATA)
    file(TO_CMAKE_PATH "${SCIEX_WIFF_MZML_TEST_DATA}" _sciex_wiff_mzml_test_data)
    target_compile_definitions(SciexWiffFile_test PRIVATE
      SCIEX_WIFF_MZML_TEST_DATA="${_sciex_wiff_mzml_test_data}")
  endif()
  # a full SWATH run is a few GB of .wiff.scan
  set_tests_properties(SciexWiffFile_test PROPERTIES TIMEOUT 1200)
endif()

foreach(_thermo_test ${_thermo_raw_tests})
  if (TARGET ${_thermo_test} AND WITH_THERMO_RAW AND
      (THERMO_RAW_TEST_DATA OR (_thermo_test STREQUAL "ThermoRawFile_test" AND
                                (THERMO_FAIMS_DIA_TEST_DATA OR THERMO_ASCEND_TEST_DATA))))
    set_tests_properties(${_thermo_test} PROPERTIES TIMEOUT 1200)

    # Copy the managed bridge runtime (.dll + .runtimeconfig.json) next to the
    # test binary. The bridge looks first in the executable's own directory; on
    # Windows the test exe is in src/tests/class_tests/bin (not next to
    # libOpenMS), so the OpenMS-target POST_BUILD copy in src/openms/CMakeLists
    # is in a different directory and would not be found at test runtime.
    if (COMMAND openms_thermo_bridge_copy_runtime_files)
      openms_thermo_bridge_copy_runtime_files(TARGET ${_thermo_test})
    endif()
  endif()
endforeach()

#------------------------------------------------------------------------------
# restore old compiler flags
if (CMAKE_COMPILER_IS_INTELCXX OR CMAKE_COMPILER_IS_GNUCXX OR CMAKE_COMPILER_IS_CLANG)
  set(${CMAKE_CXX_FLAGS_RELEASE} ${_TMP_CMAKE_CXX_FLAGS_RELEASE})
endif()

#------------------------------------------------------------------------------
# add filenames to Visual Studio solution tree
set(sources_VS)
foreach(i ${TEST_executables})
  list(APPEND sources_VS "${i}.cpp")
endforeach(i)
source_group("" FILES ${sources_VS})

if(WITH_ONNX)
  # Class tests run from the build-tree test directory and expect models below data/.
  # Reuse the models downloaded by src/openms/CMakeLists.txt instead of downloading
  # them again. No .onnx.data sidecars are needed because the exported models are
  # embedded-weight ONNX files.
  set(TEST_DATA_DIR "${CMAKE_BINARY_DIR}/src/tests/class_tests/openms/data")
  file(MAKE_DIRECTORY "${TEST_DATA_DIR}")

  foreach(MODEL IN LISTS OPENMS_PEPTDEEP_MODELS)
    set(SOURCE_MODEL "${OPENMS_PEPTDEEP_MODEL_DIR}/${MODEL}")
    set(TEST_MODEL "${TEST_DATA_DIR}/${MODEL}")

    if(NOT EXISTS "${SOURCE_MODEL}")
      message(FATAL_ERROR
        "Expected PeptDeep model was not found: ${SOURCE_MODEL}. "
        "The OpenMS ONNX model download step should have created this file.")
    endif()

    configure_file("${SOURCE_MODEL}" "${TEST_MODEL}" COPYONLY)
  endforeach()
endif()

# This test exercises the private Boost graph implementation.
target_link_libraries(IDBoostGraph_test Boost::boost)

# Boost used directly by these implementation/test translation units.
foreach(_boost_consumer IN ITEMS
  DBSuitability_test
  EmgFitter1D_test
  EmgModel_test
  FastLowessSmoothing_test
  HashGrid_test
  LogConfigHandler_test
  LogStream_test
  LowessSmoothing_test
  MRMAssay_test
  MRMDecoy_test
  MRMMapping_test
  MRMTransitionGroupPicker_test
  OpenSwathDataAccessHelper_test
  OpenSwathHelper_test
  OpenSwathMRMFeatureAccessOpenMS_test
  OpenSwathSpectrumAccessOpenMS_test
  PeakPickerChromatogram_test
  PeakPickerMobilogram_test
  StatisticFunctions_test
  TransitionPQPFile_test
  TransitionTSVFile_test
  UniqueIdGenerator_test
)
  if(TARGET ${_boost_consumer})
    target_link_libraries(${_boost_consumer} Boost::boost)
  endif()
endforeach()
unset(_boost_consumer)
