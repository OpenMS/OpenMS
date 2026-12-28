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
  source/calibration/PanelSearch.cpp
  source/features/PeakFeatures.cpp
  source/extraction/PeakPicker.cpp
  source/io/SpectrumCache.cpp
  source/features/Interference.cpp
  source/scoring/Scorer.cpp
  source/scoring/GBM.cpp
  source/extraction/FragmentGrid.cpp
  source/workflow/Workflow.cpp
  source/workflow/RunPool.cpp
  source/workflow/RunLog.cpp
  source/workflow/CrossRunRT.cpp
  source/workflow/FastaWorkflow.cpp
  source/workflow/SurveyModel.cpp
  source/calibration/RTRefine.cpp
  source/library/Library.cpp
  source/library/LibraryParquet.cpp
  source/library/openswath/OpenSwathFormats.cpp
  source/library/preparation/DecoySequences.cpp
  source/library/preparation/AssayPrediction.cpp
  source/library/preparation/Preparation.cpp
  source/library/preparation/FastaLibrary.cpp
  source/results/Annotations.cpp
  source/results/EntityInference.cpp
  source/results/Quantification.cpp
  source/results/QpxExport.cpp
  source/results/ReportExport.cpp
  source/results/StagedFiles.cpp
  source/ipf/Inference.cpp
  source/ipf/Peptidoforms.cpp
  source/ipf/RunInference.cpp
  source/ipf/CrossRun.cpp
  source/ipf/Report.cpp
  source/extraction/IonGrid.cpp
  source/io/PeakMapExport.cpp
  include/common/CompetitionQ.h
  include/common/IonMobility.h
  include/common/Median.h
  include/common/ParallelError.h
  include/common/PyProphet.h
  include/common/Random.h
  include/common/ResidueLetters.h
  include/results/Annotations.h
  include/results/EntityInference.h
  include/results/Quantification.h
  include/results/QpxExport.h
  include/results/ReportExport.h
  include/results/StagedFiles.h
  include/io/PeakMapExport.h
  include/ipf/Inference.h
  include/ipf/Peptidoforms.h
  include/ipf/Evidence.h
  include/ipf/RunInference.h
  include/ipf/CrossRun.h
  include/ipf/Report.h
  include/extraction/IonGrid.h
  include/library/preparation/Assay.h
  include/library/preparation/DecoySequences.h
  include/library/preparation/AssayPrediction.h
  include/library/preparation/Preparation.h
  include/library/preparation/FastaLibrary.h
  include/library/preparation/PredictionStore.h
  include/library/Library.h
  include/library/openswath/OpenSwathFormats.h
  include/extraction/MzIndex.h
  include/extraction/Search.h
  include/extraction/ParallelSort.h
  include/extraction/Traces.h
  include/calibration/RTMap.h
  include/calibration/Calibration.h
  include/calibration/PanelSearch.h
  include/features/PeakFeatures.h
  include/extraction/PeakPicker.h
  include/io/SpectrumCache.h
  include/features/Interference.h
  include/scoring/Scorer.h
  include/scoring/GBM.h
  include/extraction/FragmentGrid.h
  include/calibration/RTRefine.h
  include/workflow/Workflow.h
  include/workflow/CrossRunRT.h
  include/workflow/RunDataError.h
  include/workflow/RunPool.h
  include/workflow/RunLog.h
  include/workflow/FastaWorkflow.h
  include/workflow/SurveyModel.h)
target_include_directories(OpenDIA_impl PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(OpenDIA_impl PUBLIC OpenMS::OpenMS_CLI)
# Arrow, Parquet and SQLite stay private dependencies of libOpenMS: OpenDIA reads and writes Parquet and PQP files
# through the OpenMS API only (ArrowIOHelpers, SqliteConnector), as every other TOPP tool does.
# OpenDIACalibration reads its JSON with nlohmann::json, a PRIVATE dependency of libOpenMS.
if(NOT TARGET nlohmann_json::nlohmann_json)
  find_package(nlohmann_json CONFIG REQUIRED)
endif()
target_link_libraries(OpenDIA_impl PRIVATE nlohmann_json::nlohmann_json)
# The prediction store (PredictionStore.h) writes zstd frames with a checksum, which ZstdCompression does not offer,
# and keys its entries with XXH3-128 from the vendored header-only xxHash (extern/xxhash). The OpenMS tree sets
# OPENMS_ZSTD_TARGET (cmake_findExternalLibs.cmake); a build against an installed OpenMS looks zstd up itself.
if(NOT OPENMS_ZSTD_TARGET)
  find_package(zstd CONFIG REQUIRED)
  foreach(_opendia_zstd IN ITEMS zstd::libzstd zstd::libzstd_shared zstd::libzstd_static)
    if(TARGET ${_opendia_zstd})
      set(OPENMS_ZSTD_TARGET ${_opendia_zstd})
      break()
    endif()
  endforeach()
  if(NOT OPENMS_ZSTD_TARGET)
    message(FATAL_ERROR "zstd: no target zstd::libzstd, zstd::libzstd_shared or zstd::libzstd_static")
  endif()
endif()
target_link_libraries(OpenDIA_impl PUBLIC ${OPENMS_ZSTD_TARGET})
target_include_directories(OpenDIA_impl PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/extern)
if(COMMAND openms_add_library_compiler_flags)
  openms_add_library_compiler_flags(OpenDIA_impl)
endif()

add_executable(OpenDIA OpenDIA.cpp)
target_link_libraries(OpenDIA PRIVATE OpenDIA_impl)
if(COMMAND openms_add_executable_compiler_flags)
  openms_add_executable_compiler_flags(OpenDIA)
endif()

# Design rule (#11030): Arrow, Parquet and SQLite only through OpenMS::OpenMS_CLI. A direct link would load a second
# copy next to the one of a shared libOpenMS. The source check is the test OpenDIA_api_boundary.
foreach(_opendia_target IN ITEMS OpenDIA_impl OpenDIA)
  foreach(_opendia_property IN ITEMS LINK_LIBRARIES INTERFACE_LINK_LIBRARIES)
    get_target_property(_opendia_links ${_opendia_target} ${_opendia_property})
    if(_opendia_links AND _opendia_links MATCHES "(^|;)(Arrow::|ArrowDataset::|Parquet::|SQLite::|unofficial::sqlite3|[^;]*(arrow|parquet|sqlite3)[^;]*)")
      message(FATAL_ERROR "${_opendia_target} links Arrow, Parquet or SQLite directly (${_opendia_property}: ${_opendia_links}). "
                          "Use them through the OpenMS API (ArrowIOHelpers, SqliteConnector).")
    endif()
  endforeach()
endforeach()

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  include(CTest)
  if(BUILD_TESTING)
    add_subdirectory(test)
  endif()
endif()
