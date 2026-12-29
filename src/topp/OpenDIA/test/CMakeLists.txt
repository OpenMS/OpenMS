# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
# --------------------------------------------------------------------------
# $Maintainer: Justin Sing $
# $Authors: Justin Sing $
# --------------------------------------------------------------------------

# Tests with a scratch directory. Output contracts are tested through both native readers and direct Parquet inspection.
foreach(_output_test IN ITEMS Quantification EntityInferenceParity PeakMapExport ReportExport Annotations IPFReport
                              FastaLibrary PredictionStore StagedFiles)
  add_executable(OpenDIA${_output_test}_test ${_output_test}_test.cpp)
  target_link_libraries(OpenDIA${_output_test}_test PRIVATE OpenDIA_impl)
  add_test(NAME OpenDIA${_output_test}_test COMMAND OpenDIA${_output_test}_test ${CMAKE_CURRENT_BINARY_DIR}/OpenDIA${_output_test}_test_data)
endforeach()
# Tests without files or with their own temporary directory.
foreach(_test IN ITEMS Calibration CrossRun FeatureSpill FragmentGrid GBM Inference Interference IonGrid MzIndex PanelSearch
                       PeakFeatures PeakPicker Peptidoforms RTRefine RunInference Scorer Search SpectrumCache SurveyModel Traces)
  add_executable(OpenDIA${_test}_test ${_test}_test.cpp)
  target_link_libraries(OpenDIA${_test}_test PRIVATE OpenDIA_impl)
  add_test(NAME OpenDIA${_test}_test COMMAND OpenDIA${_test}_test)
endforeach()
# This test reads the nested QPX views OpenDIA writes with Arrow itself, as the QPX class tests of libOpenMS do. It
# links the Arrow and Parquet targets OpenMS is built with, which only a build of OpenMS itself has.
if(OPENMS_ARROW_TARGET AND TARGET "${OPENMS_ARROW_TARGET}" AND OPENMS_PARQUET_TARGET AND TARGET "${OPENMS_PARQUET_TARGET}")
  add_executable(OpenDIAQpxExport_test QpxExport_test.cpp)
  target_link_libraries(OpenDIAQpxExport_test PRIVATE OpenDIA_impl ${OPENMS_ARROW_TARGET} ${OPENMS_PARQUET_TARGET})
  add_test(NAME OpenDIAQpxExport_test COMMAND OpenDIAQpxExport_test ${CMAKE_CURRENT_BINARY_DIR}/OpenDIAQpxExport_test_data)
endif()

add_executable(OpenDIAPreparation_test Preparation_test.cpp)
target_link_libraries(OpenDIAPreparation_test PRIVATE OpenDIA_impl)
add_test(NAME OpenDIAPreparation_test COMMAND OpenDIAPreparation_test ${CMAKE_CURRENT_BINARY_DIR}/preparation_sequences)

# These tests write their PQP fixtures with the SQLite C API. Link the SQLite OpenMS is built with.
if(OPENMS_USE_VCPKG AND TARGET unofficial::sqlite3::sqlite3)
  set(_opendia_test_sqlite unofficial::sqlite3::sqlite3)
else()
  if(NOT TARGET SQLite::SQLite3)
    find_package(SQLite3 REQUIRED)
  endif()
  set(_opendia_test_sqlite SQLite::SQLite3)
endif()
target_link_libraries(OpenDIAAnnotations_test PRIVATE ${_opendia_test_sqlite})

# In-tree builds set WITH_ONNX. A standalone build against an installed OpenMS reads OpenMS_WITH_ONNX from its package.
if(WITH_ONNX OR OpenMS_WITH_ONNX)
  add_test(NAME OpenDIAPreparation_prediction_test COMMAND OpenDIAPreparation_test ${CMAKE_CURRENT_BINARY_DIR}/preparation_prediction --prediction)
endif()

add_executable(OpenDIAWorkflow_test Workflow_test.cpp)
target_link_libraries(OpenDIAWorkflow_test PRIVATE OpenDIA_impl)
if(EXISTS "${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp")
  add_test(NAME OpenDIAWorkflow_test COMMAND OpenDIAWorkflow_test ${CMAKE_CURRENT_BINARY_DIR}
    ${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp)
else()
  add_test(NAME OpenDIAWorkflow_test COMMAND OpenDIAWorkflow_test ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(EXISTS "${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp")
  # Copies the PQP fixture into the build tree first, so no Parquet copy is ever written into src/tests.
  add_executable(OpenDIALibraryParquet_test LibraryParquet_test.cpp)
  target_link_libraries(OpenDIALibraryParquet_test PRIVATE OpenDIA_impl)
  add_test(NAME OpenDIALibraryParquet_test COMMAND OpenDIALibraryParquet_test ${CMAKE_CURRENT_BINARY_DIR}
    ${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp
    ${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathAssayGenerator_output_4.pqp)
endif()
# Design rule: no OpenSWATH code in the OpenDIA core library.
add_test(NAME OpenDIA_no_openswath
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/.. -P ${CMAKE_CURRENT_SOURCE_DIR}/no_openswath.cmake)
# Design rule: Arrow, Parquet and SQLite only through the OpenMS API (issue #11030).
add_test(NAME OpenDIA_api_boundary
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/.. -P ${CMAKE_CURRENT_SOURCE_DIR}/api_boundary.cmake)

if(EXISTS "${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathWorkflow_17_input.mzML" AND
   EXISTS "${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp")
  # OpenDIA fails closed: a library too small to calibrate, and two inputs with one file name (outputs
  # would collide).
  add_test(NAME OpenDIA_fails_closed_on_tiny_library
    COMMAND $<TARGET_FILE:OpenDIA>
      -in ${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathWorkflow_17_input.mzML
      -lib ${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp
      -out_dir ${CMAKE_CURRENT_BINARY_DIR}/OpenDIA_tiny)
  set_tests_properties(OpenDIA_fails_closed_on_tiny_library PROPERTIES WILL_FAIL TRUE)
  add_test(NAME OpenDIA_rejects_duplicate_run_names
    COMMAND $<TARGET_FILE:OpenDIA>
      -in ${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathWorkflow_17_input.mzML ${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathWorkflow_17_input.mzML
      -lib ${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp
      -out_dir ${CMAKE_CURRENT_BINARY_DIR}/OpenDIA_duplicate)
  set_tests_properties(OpenDIA_rejects_duplicate_run_names PROPERTIES WILL_FAIL TRUE)
  # Only a run whose data cannot support the analysis (RunDataError) is skipped. A library that no run can calibrate
  # stops the job at the first run: run 2 is not attempted. RunPool in OpenDIAWorkflow_test covers the skip.
  # The job must fail (UNKNOWN_ERROR, 8: the library error escapes to TOPPBase) with the library diagnostic, before run 2.
  add_test(NAME OpenDIA_library_error_stops_the_job
    COMMAND ${CMAKE_COMMAND}
      "-DCOMMAND=$<TARGET_FILE:OpenDIA>;-in;${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathWorkflow_17_input.mzML;${CMAKE_SOURCE_DIR}/src/tests/topp/OpenSwathWorkflow_1_input.mzML;-lib;${CMAKE_SOURCE_DIR}/src/tests/topp/TargetedFileConverter_10_input.pqp;-out_dir;${CMAKE_CURRENT_BINARY_DIR}/OpenDIA_library_error"
      -DEXPECTED_CODE=8 "-DEXPECTED_OUTPUT_REGEX=at least 50 target-decoy pairs" "-DABSENT_OUTPUT_REGEX=Run 2/2"
      -P ${CMAKE_SOURCE_DIR}/src/tests/topp/check_exit_code.cmake)
endif()
