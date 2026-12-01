# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
# --------------------------------------------------------------------------
# $Maintainer: Justin Sing $
# $Authors: Justin Sing $
# --------------------------------------------------------------------------

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  cmake_minimum_required(VERSION 3.24 FATAL_ERROR)
endif()
project(OpenDIA)

if(NOT TARGET OpenMS::OpenMS_CLI)
  find_package(OpenMS CONFIG REQUIRED COMPONENTS CLI)
endif()

add_library(OpenDIA_impl STATIC
  source/extraction/Search.cpp
  source/extraction/Traces.cpp
  source/calibration/RTMap.cpp
  source/calibration/Calibration.cpp
  source/features/PeakFeatures.cpp
  source/extraction/PeakPicker.cpp
  source/io/SpectrumCache.cpp
  source/features/Interference.cpp
  source/scoring/Scorer.cpp
  source/scoring/GBM.cpp
  source/extraction/FragmentGrid.cpp
  source/workflow/Workflow.cpp
  source/workflow/FastaWorkflow.cpp
  source/calibration/RTRefine.cpp
  source/library/Library.cpp
  source/library/LibraryParquet.cpp
  source/library/preparation/DecoySequences.cpp
  source/library/preparation/AssayPrediction.cpp
  source/library/preparation/Preparation.cpp
  source/library/preparation/FastaLibrary.cpp
  source/results/Annotations.cpp
  source/results/EntityInference.cpp
  source/results/Quantification.cpp
  source/results/QpxExport.cpp
  source/results/ReportExport.cpp
  source/io/PeakMapExport.cpp
  include/results/Annotations.h
  include/results/EntityInference.h
  include/results/Quantification.h
  include/results/QpxExport.h
  include/results/ReportExport.h
  include/io/PeakMapExport.h
  include/library/preparation/Assay.h
  include/library/preparation/DecoySequences.h
  include/library/preparation/AssayPrediction.h
  include/library/preparation/Preparation.h
  include/library/preparation/FastaLibrary.h
  include/library/Library.h
  include/extraction/MzIndex.h
  include/extraction/Search.h
  include/extraction/Traces.h
  include/calibration/RTMap.h
  include/calibration/Calibration.h
  include/features/PeakFeatures.h
  include/extraction/PeakPicker.h
  include/io/SpectrumCache.h
  include/features/Interference.h
  include/scoring/Scorer.h
  include/scoring/GBM.h
  include/extraction/FragmentGrid.h
  include/calibration/RTRefine.h
  include/workflow/Workflow.h
  include/workflow/RunDataError.h
  include/workflow/FastaWorkflow.h)
target_include_directories(OpenDIA_impl PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(OpenDIA_impl PUBLIC OpenMS::OpenMS_CLI)
# OpenDIALibrary reads PQP files with the SQLite C API (the sqlite3 OpenMS itself is built with).
if(OPENMS_USE_VCPKG AND TARGET unofficial::sqlite3::sqlite3)
  target_link_libraries(OpenDIA_impl PRIVATE unofficial::sqlite3::sqlite3)
elseif(TARGET SQLite::SQLite3)
  target_link_libraries(OpenDIA_impl PRIVATE SQLite::SQLite3)
else()
  find_package(SQLite3 REQUIRED)
  target_link_libraries(OpenDIA_impl PRIVATE SQLite::SQLite3)
endif()
# OpenDIACalibration reads its JSON with nlohmann::json, a PRIVATE dependency of libOpenMS.
if(NOT TARGET nlohmann_json::nlohmann_json)
  find_package(nlohmann_json CONFIG REQUIRED)
endif()
target_link_libraries(OpenDIA_impl PRIVATE nlohmann_json::nlohmann_json)
# OpenDIALibraryParquet reads and writes Parquet with the Arrow/Parquet libOpenMS is built with. Link the selected
# dependency targets explicitly because OpenDIA is a separate executable and OpenMS does not export all static Arrow
# implementation symbols through OpenMS::OpenMS on every platform.
set(_opendia_arrow_target)
set(_opendia_parquet_target)
if(OPENMS_ARROW_TARGET AND TARGET "${OPENMS_ARROW_TARGET}")
  set(_opendia_arrow_target ${OPENMS_ARROW_TARGET})
endif()
if(OPENMS_PARQUET_TARGET AND TARGET "${OPENMS_PARQUET_TARGET}")
  set(_opendia_parquet_target ${OPENMS_PARQUET_TARGET})
endif()
if(NOT _opendia_arrow_target OR NOT _opendia_parquet_target)
  find_package(Arrow CONFIG REQUIRED)
  find_package(Parquet CONFIG REQUIRED)
  # Same preference as OpenMS (cmake/cmake_findExternalLibs.cmake): ARROW_USE_STATIC, default ON. The other variant
  # is only a fallback when the preferred one is not installed.
  if(NOT DEFINED ARROW_USE_STATIC OR ARROW_USE_STATIC)
    set(_opendia_arrow_variants static shared)
  else()
    set(_opendia_arrow_variants shared static)
  endif()
  foreach(_opendia_variant IN LISTS _opendia_arrow_variants)
    if(NOT _opendia_arrow_target AND TARGET Arrow::arrow_${_opendia_variant})
      set(_opendia_arrow_target Arrow::arrow_${_opendia_variant})
    endif()
    if(NOT _opendia_parquet_target AND TARGET Parquet::parquet_${_opendia_variant})
      set(_opendia_parquet_target Parquet::parquet_${_opendia_variant})
    endif()
  endforeach()
endif()
if(NOT _opendia_arrow_target OR NOT _opendia_parquet_target)
  message(FATAL_ERROR "OpenDIA requires usable Arrow and Parquet CMake targets")
endif()
foreach(_opendia_arrow IN ITEMS ${_opendia_arrow_target} ${_opendia_parquet_target})
  if(_opendia_arrow MATCHES "_static$")
    target_include_directories(OpenDIA_impl SYSTEM PRIVATE $<TARGET_PROPERTY:${_opendia_arrow},INTERFACE_INCLUDE_DIRECTORIES>)
    target_compile_definitions(OpenDIA_impl PRIVATE $<TARGET_PROPERTY:${_opendia_arrow},INTERFACE_COMPILE_DEFINITIONS>)
  endif()
  target_link_libraries(OpenDIA_impl PUBLIC ${_opendia_arrow})
endforeach()
if(COMMAND openms_add_library_compiler_flags)
  openms_add_library_compiler_flags(OpenDIA_impl)
endif()

add_executable(OpenDIA OpenDIA.cpp)
target_link_libraries(OpenDIA PRIVATE OpenDIA_impl)
if(COMMAND openms_add_executable_compiler_flags)
  openms_add_executable_compiler_flags(OpenDIA)
endif()

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  include(CTest)
  if(BUILD_TESTING)
    add_subdirectory(test)
  endif()
endif()
