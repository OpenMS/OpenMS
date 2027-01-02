# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Stephan Aiche, Chris Bielow $
# $Authors: Andreas Bertsch, Chris Bielow, Stephan Aiche $
# --------------------------------------------------------------------------

project("OpenMS")

set(CMAKE_INCLUDE_CURRENT_DIR ON)

#------------------------------------------------------------------------------
# naming conventions:
#
# prefix a variable with 'CF_' if it is used to configure a file!
# e.g., CF_LibOpenMSExport

# Version should not have unescaped "_" because it is used in the Latex tutorials
set(CF_OPENMS_PACKAGE_VERSION "${OPENMS_PACKAGE_VERSION}" CACHE INTERNAL "OpenMS VERSION" FORCE)
set(CF_OPENMS_PACKAGE_VERSION_FULLSTRING "${OPENMS_PACKAGE_VERSION_FULLSTRING}" CACHE INTERNAL "OpenMS version with additional identifier" FORCE)
set(CF_OPENMS_GIT_BRANCH "${OPENMS_GIT_SHORT_REFSPEC}" CACHE INTERNAL "OpenMS Git branch for pyopenms setup.py" FORCE)

#------------------------------------------------------------------------------
# En/disable assertions
if ("${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
    set(CF_OPENMS_ASSERTIONS 1)
else()
    set(CF_OPENMS_ASSERTIONS 0)
endif()
set(CF_OPENMS_ASSERTIONS ${CF_OPENMS_ASSERTIONS} CACHE INTERNAL "Enables debug messages (precondition and postconditions are enabled, a bit slower) - this is NOT changing any compiler flags!" FORCE)


#------------------------------------------------------------------------------
# external third-party libs statically linked to OpenMS
#------------------------------------------------------------------------------
add_subdirectory(extern)

#------------------------------------------------------------------------------
# external libs (vcpkg or system)
#------------------------------------------------------------------------------
#include(${PROJECT_SOURCE_DIR}/cmake_findExternalLibs.cmake)

#------------------------------------------------------------------------------
# configure config.h
#------------------------------------------------------------------------------
include(${PROJECT_SOURCE_DIR}/configh.cmake)

#------------------------------------------------------------------------------
# big include file for headers and cpp files, that fills the OpenMS_sources variable
include (${PROJECT_SOURCE_DIR}/includes.cmake)

#------------------------------------------------------------------------------
# Vendored, namespace-isolated Percolator subtree.
# Built as a standalone static library (OpenMS_Percolator) with its OWN compile
# flags and linked PRIVATE into libOpenMS below. Keeping it a separate target
# isolates the vendored upstream code from the OpenMS target's treat-warning-as-
# error flags (/we4100, /we4189, -Werror) — folding the sources into libOpenMS
# made a clean build depend on the (generator-specific) flag ordering — and
# keeps the upstream sources out of the OpenMS target's file list in IDEs.
add_subdirectory(thirdparty/percolator)

#------------------------------------------------------------------------------
# Vendored mzPeak library (thirdparty/mzpeak/README.OpenMS.md): the same pattern, a static library with its own
# flags, linked PRIVATE below; only MzPeakFile.cpp includes its headers.
if (OPENMS_ENABLE_MZPEAK)
  add_subdirectory(thirdparty/mzpeak)
endif()

#------------------------------------------------------------------------------
# all the dependency libraries are linked into libOpenMS.so
## libxml2 is private: installed headers expose no libxml2 declarations requiring its headers.
## Boost is an implementation dependency: no installed header includes it.
set(OPENMS_DEP_LIBRARIES)

## setup the arguments to 'target_link_libraries(OpenMS PRIVATE ${OPENMS_DEP_PRIVATE_LIBRARIES})'
## Note: Eigen3::Eigen is PRIVATE because Eigen types are not exposed in the public API
## Note: CRoaring (OPENMS_ROARING_TARGET) is PRIVATE because it's only used internally by FLASHGappedTaggerAlgorithm
## Note: LibSVM::LibSVM is PRIVATE because LIBSVM types are not exposed in the public API;
##       they are fully encapsulated by the SimpleSVM wrapper (Pimpl) (see #8547).
set(OPENMS_DEP_PRIVATE_LIBRARIES
  Boost::boost
  CURL::libcurl
  LibXml2::LibXml2
  ${LPTARGET}
  BZip2::BZip2
  Eigen3::Eigen
  ${OPENMS_ROARING_TARGET}
  GTE
  LibSVM::LibSVM
  Quadtree
  SIMDe
  SQLiteCpp
  Threads::Threads
  ${OPENMS_SQLITECPP_EXTRA_LIBS}
  ZLIB::ZLIB
  ${OPENMS_ZSTD_TARGET}
  libzip::zip
  nlohmann_json::nlohmann_json
  IsoSpec
  eol-bspline
  OpenMS_Percolator
  )

if(WITH_ONNX)
  if(OPENMS_USE_VCPKG)
    list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES onnxruntime::onnxruntime)

    #vcpkg's onnxruntime::onnxruntime imported target does not set IMPORTED_LOCATION. Without the fallback,
    #ORT_LIB_PATH silently resolves to NOTFOUND, the install(PROGRAMS ...) step below silently never fires, and cmake
    #only able to find libonnxruntime for build OpenMS library by the proximity to the built tree. An installed build
    #would likely fail at runtime with missing shared library error. Only relevant to dynamic triplets i.e., Linux and Mac.
    #For windows onnxruntime is directly liked to onnxruntime.dll
    get_target_property(ORT_LIB_PATH onnxruntime::onnxruntime IMPORTED_LOCATION)
    if(NOT ORT_LIB_PATH)
      message(STATUS "onnxruntime::onnxruntime has no IMPORTED_LOCATION, falling back to vcpkg installed lib path")
      if(APPLE)
        file(GLOB ORT_LIB_PATH "${_VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/lib/libonnxruntime*.dylib")
      elseif(UNIX)
        file(GLOB ORT_LIB_PATH "${_VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/lib/libonnxruntime.so*")
      elseif(WIN32)
        #Added for symmetry. Current openms build using vcpkg uses a static library linkage triplet so this branch never
        #fires but if in future a dyanmic lib linkage windows triplet is used then this branch will be useful to locate
        #onnxruntime.dll
        file(GLOB ORT_LIB_PATH "${_VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/bin/onnxruntime.dll")
      endif()
      if(ORT_LIB_PATH)
        list(GET ORT_LIB_PATH 0 ORT_LIB_PATH)
      endif()
    endif()

    #On most triplets, INTERFACE_INCLUDE_DIRECTORIES is populated correctly by vcpkg and this fallback is never used. On
    #Windows triplet(x64-windows-static-md-relsease) it comes back empty, which is error "onnxruntime_cxx_api.h: No such file or directory"
    #on Windows CI.
    get_target_property(ORT_INCLUDE_DIRS onnxruntime::onnxruntime INTERFACE_INCLUDE_DIRECTORIES)
    if(NOT ORT_INCLUDE_DIRS)
      message(STATUS "onnxruntime::onnxruntime has no INTERFACE_INCLUDE_DIRECTORIES, falling back to vcpkg installed include path")
      set(ORT_INCLUDE_DIRS "${_VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/include/onnxruntime")
    endif()
    message(STATUS "ORT_INCLUDE_DIRS: ${ORT_INCLUDE_DIRS}")
  else() 
    list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES ONNXRuntime::ONNXRuntime)
    # Bypass IMPORTED_RUNTIME_ARTIFACTS by grabbing the file path directly.
    # This avoids the read-only TYPE property error completely.
    get_target_property(ORT_LIB_PATH ONNXRuntime::ONNXRuntime IMPORTED_LOCATION)
  endif()

  if(ORT_INCLUDE_DIRS)
    list(APPEND OPENMS_ONNX_PRIVATE_INCLUDES ${ORT_INCLUDE_DIRS})
  endif()

  if(ORT_LIB_PATH)
      # Safely install ONNX shared libraries based on the operating system.
      # Component Dependencies, as for the other runtime dependencies
      # (cmake/package_general.cmake): the installers and the SDK select their
      # components by name and never install the unnamed default component.
      if(WIN32)
          install(PROGRAMS "${ORT_LIB_PATH}" DESTINATION "${INSTALL_BIN_DIR}" COMPONENT Dependencies)
      elseif(OPENMS_USE_VCPKG AND "${PACKAGE_TYPE}" STREQUAL "none")
          # Not installed. A plain vcpkg installation takes every dependency from the vcpkg
          # tree through its install RPATH (top-level CMakeLists.txt) and installs no runtime
          # dependency set (cmake/package_general.cmake, which the top-level CMakeLists.txt
          # includes only with a package type). On Linux, a copy of the vcpkg libonnxruntime
          # in lib/ would come before the vcpkg one, but the linker looks for its own
          # dependencies (protobuf, re2, cpuinfo, ...) through its RUNPATH, $ORIGIN, and does
          # not find them there: linking against the installed libOpenMS (an add-on such as
          # OpenMS-MetaProSIP) failed with undefined references. On macOS the copy would work
          # (dyld also searches the LC_RPATHs of libOpenMS, which hold the vcpkg lib dir), but
          # it would only duplicate the vcpkg library, so it is left out there as well.
      else()
          # ORT_LIB_PATH is usually the unversioned symlink (libonnxruntime.so/.dylib), which
          # install() copies as a symlink, i.e. dangling without its target; and libOpenMS records
          # the SONAME/install name (libonnxruntime.so.1, libonnxruntime.1.dylib) anyway. Install
          # the real library together with all its (relative) version symlinks from its directory.
          file(REAL_PATH "${ORT_LIB_PATH}" _ort_real_lib)
          get_filename_component(_ort_lib_dir "${_ort_real_lib}" DIRECTORY)
          if(APPLE)
            file(GLOB _ort_libs "${_ort_lib_dir}/libonnxruntime.*dylib")
          else()
            file(GLOB _ort_libs "${_ort_lib_dir}/libonnxruntime.so*")
          endif()
          install(FILES ${_ort_libs}
                  DESTINATION "${INSTALL_LIB_DIR}"
                  PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE
                  COMPONENT Dependencies)
      endif()
  endif()

  # Download PeptDeep models once to the OpenMS model directory.
  # These ONNX files are embedded-weight models and do not require .onnx.data sidecars.
  set(OPENMS_PEPTDEEP_MODEL_URL "https://archive.openms.de/openms/models" CACHE STRING
      "Base URL for PeptDeep ONNX model downloads")
  set(OPENMS_PEPTDEEP_MODEL_DIR "${PROJECT_BINARY_DIR}/share/OpenMS/models" CACHE INTERNAL
      "Build-tree directory containing downloaded PeptDeep ONNX models")

  # The models and their checksums are listed once, in share/OpenMS/models/peptdeep_models.tsv
  # (file<TAB>sha256), which pyOpenMS reads too, to download them on first use.
  set(_peptdeep_manifest "${OPENMS_HOST_DIRECTORY}/share/OpenMS/models/peptdeep_models.tsv")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_peptdeep_manifest}")
  file(STRINGS "${_peptdeep_manifest}" _peptdeep_manifest_lines REGEX "^[^#]")
  set(_peptdeep_models)
  set(_peptdeep_sha256s)
  foreach(_line IN LISTS _peptdeep_manifest_lines)
    if(NOT _line MATCHES "^([^\t]+)\t([0-9a-f]+)$")
      message(FATAL_ERROR "Malformed line in ${_peptdeep_manifest}: '${_line}' (expected file<TAB>sha256)")
    endif()
    list(APPEND _peptdeep_models "${CMAKE_MATCH_1}")
    list(APPEND _peptdeep_sha256s "${CMAKE_MATCH_2}")
  endforeach()
  set(OPENMS_PEPTDEEP_MODELS ${_peptdeep_models} CACHE INTERNAL "PeptDeep ONNX models required by OpenMS")
  set(OPENMS_PEPTDEEP_MODEL_SHA256S ${_peptdeep_sha256s} CACHE INTERNAL "SHA256 checksums for PeptDeep ONNX models")

  file(MAKE_DIRECTORY "${OPENMS_PEPTDEEP_MODEL_DIR}")

  list(LENGTH OPENMS_PEPTDEEP_MODELS OPENMS_PEPTDEEP_MODEL_COUNT)
  list(LENGTH OPENMS_PEPTDEEP_MODEL_SHA256S OPENMS_PEPTDEEP_HASH_COUNT)

  if(NOT OPENMS_PEPTDEEP_MODEL_COUNT EQUAL OPENMS_PEPTDEEP_HASH_COUNT)
    message(FATAL_ERROR
      "OPENMS_PEPTDEEP_MODELS and OPENMS_PEPTDEEP_MODEL_SHA256S must have the same length")
  endif()

  math(EXPR OPENMS_PEPTDEEP_LAST_MODEL_INDEX "${OPENMS_PEPTDEEP_MODEL_COUNT} - 1")

  set(OPENMS_PEPTDEEP_MODEL_FILES)
  foreach(MODEL_INDEX RANGE 0 ${OPENMS_PEPTDEEP_LAST_MODEL_INDEX})
    list(GET OPENMS_PEPTDEEP_MODELS ${MODEL_INDEX} MODEL)
    list(GET OPENMS_PEPTDEEP_MODEL_SHA256S ${MODEL_INDEX} EXPECTED_SHA256)

    set(MODEL_PATH "${OPENMS_PEPTDEEP_MODEL_DIR}/${MODEL}")
    list(APPEND OPENMS_PEPTDEEP_MODEL_FILES "${MODEL_PATH}")

    set(MODEL_IS_VALID FALSE)

    if(EXISTS "${MODEL_PATH}")
      file(SHA256 "${MODEL_PATH}" ACTUAL_SHA256)

      if(ACTUAL_SHA256 STREQUAL EXPECTED_SHA256)
        set(MODEL_IS_VALID TRUE)
      else()
        message(WARNING
          "Existing PeptDeep model ${MODEL} has SHA256 checksum ${ACTUAL_SHA256}, "
          "expected ${EXPECTED_SHA256}; re-downloading.")
        file(REMOVE "${MODEL_PATH}")
      endif()
    endif()

    if(NOT MODEL_IS_VALID)
      # Retry a few times: a dropped connection (e.g. curl error 56) on a CI
      # runner should not fail the whole configure step.
      foreach(DOWNLOAD_ATTEMPT RANGE 1 3)
        message(STATUS "Fetching PeptDeep model: ${MODEL} from archive (attempt ${DOWNLOAD_ATTEMPT}/3)...")
        file(
          DOWNLOAD "${OPENMS_PEPTDEEP_MODEL_URL}/${MODEL}" "${MODEL_PATH}"
          STATUS DOWNLOAD_STATUS
          SHOW_PROGRESS
          TLS_VERIFY ON
          EXPECTED_HASH "SHA256=${EXPECTED_SHA256}"
        )

        list(GET DOWNLOAD_STATUS 0 DOWNLOAD_CODE)
        list(GET DOWNLOAD_STATUS 1 DOWNLOAD_MESSAGE)

        if(DOWNLOAD_CODE EQUAL 0)
          break()
        endif()
        file(REMOVE "${MODEL_PATH}")
        message(STATUS "Download of PeptDeep model ${MODEL} failed: ${DOWNLOAD_MESSAGE}")
      endforeach()

      if(NOT DOWNLOAD_CODE EQUAL 0)
        file(REMOVE "${MODEL_PATH}")
        message(FATAL_ERROR
          "Failed to download PeptDeep model ${MODEL}: ${DOWNLOAD_MESSAGE}")
      endif()
    endif()
  endforeach()

  # Ensure models are packaged during 'make install'. They are shared data the
  # library loads at runtime, so they belong to the share component the
  # installers and the SDK install (the unnamed default component is never
  # selected by them).
  install(FILES ${OPENMS_PEPTDEEP_MODEL_FILES}
          DESTINATION "${INSTALL_SHARE_DIR}/models"
          COMPONENT share)

  # The models are AlphaPeptDeep's pretrained models, under the Apache License 2.0, which
  # requires its text (and the copyright notice) to accompany them; they go to
  # share/OpenMS/LICENSES/PeptDeep and into THIRD-PARTY-NOTICES.txt.
  set(_peptdeep_licenses "${OPENMS_HOST_DIRECTORY}/cmake/third_party_licenses/PeptDeep/README.txt"
                         "${OPENMS_HOST_DIRECTORY}/cmake/third_party_licenses/PeptDeep/LICENSE.txt")
  install(FILES ${_peptdeep_licenses}
          DESTINATION "${INSTALL_SHARE_DIR}/LICENSES/PeptDeep"
          COMPONENT share)
  foreach(_file IN LISTS _peptdeep_licenses)
    get_filename_component(_name "${_file}" NAME)
    openms_add_third_party_notice("LICENSES/PeptDeep/${_name}" "${_file}")
  endforeach()

endif()

# Parquet support requires Arrow core + compute (filter expressions) + Parquet.
list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES
     ${OPENMS_ARROW_TARGET}
     ${OPENMS_ARROW_COMPUTE_TARGET}
     ${OPENMS_PARQUET_TARGET})
if (OPENMS_ARROW_DATASET_TARGET)
  list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES ${OPENMS_ARROW_DATASET_TARGET})
  # libxml2 is needed by a statically linked Arrow, but listing it here put it
  # ahead of the archive that references it. cmake_findExternalLibs.cmake now
  # appends it to Arrow's own link interface instead, where the order is right.
endif()

if (WITH_OPENTIMS)
  list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES opentims::opentims_cpp)
endif()

if (OPENMS_ENABLE_MZPEAK)
  list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES OpenMS_mzpeak)
endif()

if (WITH_ARROW_S3 AND OPENMS_ARROW_S3_TARGET)
  # S3 (S3InputSource): Arrow's S3 filesystem, a library of its own in newer Arrow releases
  list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES ${OPENMS_ARROW_S3_TARGET})
endif()

if (WITH_THERMO_RAW)
  list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES OpenMSThermoBridge::openms_thermo_bridge)
endif()

if (ENABLE_TDL)
set(OPENMS_DEP_PRIVATE_LIBRARIES
    ${OPENMS_DEP_PRIVATE_LIBRARIES}
    tdl::tdl
    )
endif()

if (OPENMP_FOUND)
  list(APPEND OPENMS_DEP_LIBRARIES OpenMP::OpenMP_CXX)
endif()

# dlsym() in SysInfo.cpp (a library of its own before glibc 2.34, empty where none is needed)
list(APPEND OPENMS_DEP_PRIVATE_LIBRARIES ${CMAKE_DL_LIBS})

# Files that cannot share a unity-build translation unit (ENABLE_UNITYBUILD) with their
# neighbours: boost/sort/spreadsort cannot be combined with boost/range/algorithm/sort.hpp, and
# the vendored mzPeak headers clash with a file-scope "using namespace std". They are compiled on
# their own.
set_source_files_properties(
  source/ANALYSIS/ID/FragmentIndex.cpp
  source/CHEMISTRY/SimpleTSGXLMS.cpp
  source/FORMAT/MzPeakFile.cpp
  PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)

openms_add_library(TARGET_NAME  OpenMS
                   SOURCE_FILES  ${OpenMS_sources}
                   HEADER_FILES  ${OpenMS_sources_h}
                                 ${OpenMS_configured_headers}
                   BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/include
                             ${CMAKE_CURRENT_BINARY_DIR}/include
                   PRIVATE_INCLUDES ${OPENMS_ONNX_PRIVATE_INCLUDES}
                   EXTERNAL_INCLUDES
                   LINK_LIBRARIES OpenSwathAlgo
                                  ${OPENMS_DEP_LIBRARIES}
                   PRIVATE_LINK_LIBRARIES ${OPENMS_DEP_PRIVATE_LIBRARIES}
                   DLL_EXPORT_PATH "OpenMS/")

target_sources(OpenMS PRIVATE FILE_SET private_headers TYPE HEADERS
  BASE_DIRS source include
  FILES ${OpenMS_private_headers})

## Compiled against a glibc before 2.34, libstdc++ decides through a weak reference to
## libpthread whether a program has threads; if not, std::mutex does not lock and
## std::shared_ptr counts its references without atomics. A program that starts threads only
## through OpenMP has no other reference to libpthread: --as-needed drops the library, and
## the linker can settle the weak reference as null (it does for -O0 code, as in the class
## tests, with the default LDFLAGS of conda). Keep libpthread in every program that links
## OpenMS. Where libc contains the threads, libpthread is an empty archive.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(OpenMS INTERFACE "LINKER:--push-state,--no-as-needed,-lpthread,--pop-state")
endif()

## When an in-tree executable links libOpenMS.so, the linker has to locate the
## private shared dependencies of libOpenMS by soname. CMake passes -rpath-link
## for them only when the imported target is typed SHARED; find modules such as
## FindCURL and FindLibXml2 create UNKNOWN targets. Without the hint, a library
## of the same soname earlier on the search path (e.g. a conda environment on
## CMAKE_PREFIX_PATH) is picked instead of the one libOpenMS was linked against,
## and its versioned symbols stay unresolved (#10114). Point the linker at the
## exact directories. BUILD_INTERFACE keeps this out of the installed export;
## installed consumers resolve these through the install RPATH of libOpenMS.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  # Location an imported target resolves to for one build configuration,
  # selected the way CMake itself does it (cmGeneratorTarget::GetMappedConfig):
  # MAP_IMPORTED_CONFIG_<CONFIG> first (an empty entry means the
  # configuration-less property; a mapping that matches nothing means no other
  # configuration is acceptable), then the exact configuration, then the
  # configuration-less property, then the first available configuration.
  function(_openms_imported_location target config out_var)
    if(config STREQUAL "")
      set(config NOCONFIG)
    endif()
    string(TOUPPER "${config}" config)
    set(_location "")
    get_property(_has_map TARGET ${target} PROPERTY MAP_IMPORTED_CONFIG_${config} SET)
    if(_has_map)
      get_target_property(_map ${target} MAP_IMPORTED_CONFIG_${config})
      if(_map STREQUAL "")
        set(_map ";")
      endif()
      foreach(_mapped IN LISTS _map)
        if(_mapped STREQUAL "")
          get_target_property(_location ${target} IMPORTED_LOCATION)
        else()
          string(TOUPPER "${_mapped}" _mapped)
          get_target_property(_location ${target} IMPORTED_LOCATION_${_mapped})
        endif()
        if(_location)
          break()
        endif()
      endforeach()
    else()
      get_target_property(_location ${target} IMPORTED_LOCATION_${config})
      if(NOT _location)
        get_target_property(_location ${target} IMPORTED_LOCATION)
      endif()
      if(NOT _location)
        get_target_property(_available ${target} IMPORTED_CONFIGURATIONS)
        foreach(_candidate IN LISTS _available)
          string(TOUPPER "${_candidate}" _candidate)
          get_target_property(_location ${target} IMPORTED_LOCATION_${_candidate})
          if(_location)
            break()
          endif()
        endforeach()
      endif()
    endif()
    if(NOT _location)
      set(_location "")
    endif()
    set(${out_var} "${_location}" PARENT_SCOPE)
  endfunction()

  get_property(_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
  foreach(_dep IN LISTS OPENMS_DEP_PRIVATE_LIBRARIES)
    if(NOT TARGET "${_dep}")
      continue()
    endif()
    get_target_property(_dep_type ${_dep} TYPE)
    if(NOT _dep_type STREQUAL "UNKNOWN_LIBRARY")
      continue()
    endif()
    # Multi-config generators get one entry per build configuration guarded by
    # $<CONFIG:...>, so each configuration searches the directory of the
    # location it links against (a single entry when they all agree); a
    # single-config build has exactly one location. The directories are
    # literal rather than $<TARGET_FILE_DIR:...>: the build-tree export keeps
    # BUILD_INTERFACE content, and its consumers do not have these targets.
    if(_multi_config)
      set(_dep_options)
      set(_dep_dirs)
      foreach(_build_config IN LISTS CMAKE_CONFIGURATION_TYPES)
        _openms_imported_location(${_dep} "${_build_config}" _dep_location)
        if(_dep_location MATCHES "\\.so(\\.[0-9.]+)?$")
          get_filename_component(_dep_dir "${_dep_location}" DIRECTORY)
          list(APPEND _dep_dirs "${_dep_dir}")
          list(APPEND _dep_options
            "$<BUILD_INTERFACE:$<$<CONFIG:${_build_config}>:-Wl,-rpath-link,${_dep_dir}>>")
        endif()
      endforeach()
      list(REMOVE_DUPLICATES _dep_dirs)
      list(LENGTH _dep_dirs _dep_dir_count)
      list(LENGTH _dep_options _dep_option_count)
      list(LENGTH CMAKE_CONFIGURATION_TYPES _build_config_count)
      if(_dep_dir_count EQUAL 1 AND _dep_option_count EQUAL _build_config_count)
        target_link_options(OpenMS INTERFACE "$<BUILD_INTERFACE:-Wl,-rpath-link,${_dep_dirs}>")
      elseif(_dep_options)
        target_link_options(OpenMS INTERFACE ${_dep_options})
      endif()
    else()
      _openms_imported_location(${_dep} "${CMAKE_BUILD_TYPE}" _dep_location)
      if(_dep_location MATCHES "\\.so(\\.[0-9.]+)?$")
        get_filename_component(_dep_dir "${_dep_location}" DIRECTORY)
        target_link_options(OpenMS INTERFACE "$<BUILD_INTERFACE:-Wl,-rpath-link,${_dep_dir}>")
      endif()
    endif()
  endforeach()
  unset(_multi_config)
  unset(_build_config_count)
  unset(_dep_type)
  unset(_dep_location)
  unset(_dep_options)
  unset(_dep_option_count)
  unset(_dep_dirs)
  unset(_dep_dir_count)
  unset(_dep_dir)
endif()

# The vendored percolator headers (#include "X.h", no subdir) are used only by
# libOpenMS's Percolator pimpl TU. Their directory is made visible via the
# PUBLIC include dir propagated from the linked OpenMS_Percolator target (see
# thirdparty/percolator/CMakeLists.txt), so no explicit include dir is needed.

if (OPENMS_ARROW_DATASET_TARGET)
  target_compile_definitions(OpenMS PRIVATE WITH_ARROW_DATASET)
endif()

# The vendored header-only ips4o (thirdparty/ips4o/README.OpenMS.md) sorts the peptides of the fragment index. Only
# FragmentIndex.cpp sees its include directories (compat/ holds a stand-in for the one TBB class ips4o includes) and
# _REENTRANT, which enables its threads (GCC defines it with -fopenmp, Clang only with -pthread). Its bucket pointers use
# 16-byte atomics, which GCC on x86-64 leaves to libatomic; where these do not link, and with MSVC, the peptides are
# sorted as before.
if (NOT MSVC)
  include(CheckCXXSourceCompiles)
  include(CMakePushCheckState)
  # Static-library try-compiles cannot diagnose unresolved 16-byte atomics.
  function(_openms_probe_atomic16)
    set(CMAKE_TRY_COMPILE_TARGET_TYPE EXECUTABLE)
    set(_atomic16_source "int main() { static __uint128_t v = 0; return int(__atomic_fetch_add(&v, 1, __ATOMIC_ACQ_REL)); }")
    check_cxx_source_compiles("${_atomic16_source}" OPENMS_LINKS_INLINE_ATOMIC16)
    if (NOT OPENMS_LINKS_INLINE_ATOMIC16)
      cmake_push_check_state()
      list(APPEND CMAKE_REQUIRED_LIBRARIES atomic)
      check_cxx_source_compiles("${_atomic16_source}" OPENMS_LINKS_LIBATOMIC16)
      cmake_pop_check_state()
    endif()
  endfunction()
  _openms_probe_atomic16()
  if (OPENMS_LINKS_INLINE_ATOMIC16 OR OPENMS_LINKS_LIBATOMIC16)
    set(_fragment_index_cpp ${CMAKE_CURRENT_SOURCE_DIR}/source/ANALYSIS/ID/FragmentIndex.cpp)
    set_property(SOURCE ${_fragment_index_cpp} APPEND PROPERTY INCLUDE_DIRECTORIES
                 ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/ips4o/include ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/ips4o/compat)
    set_property(SOURCE ${_fragment_index_cpp} APPEND PROPERTY COMPILE_DEFINITIONS OPENMS_WITH_IPS4O _REENTRANT)
    if (NOT OPENMS_LINKS_INLINE_ATOMIC16)
      target_link_libraries(OpenMS PRIVATE atomic)
    endif()
    set_property(GLOBAL PROPERTY OPENMS_IPS4O_ACTIVE TRUE) # its license (cmake/third_party_licenses.cmake)
    message(STATUS "FragmentIndex: peptides sorted with ips4o")
  endif()
endif()

if(OPENMS_PYTHON_WHEEL)
  if(NOT WITH_ARROW_S3)
    message(FATAL_ERROR "The pyOpenMS wheel requires Arrow S3 support.")
  endif()
  foreach(_arrow_lib IN ITEMS "${OPENMS_ARROW_TARGET}" "${OPENMS_PARQUET_TARGET}"
                              "${OPENMS_ARROW_COMPUTE_TARGET}" "${OPENMS_ARROW_DATASET_TARGET}"
                              "${OPENMS_ARROW_S3_TARGET}")
    if(NOT _arrow_lib)
      continue()
    endif()
    if(TARGET "${_arrow_lib}")
      get_target_property(_arrow_lib_type "${_arrow_lib}" TYPE)
      if(NOT _arrow_lib_type STREQUAL "STATIC_LIBRARY")
        message(FATAL_ERROR "The pyOpenMS wheel requires static Arrow libraries, but ${_arrow_lib} has type ${_arrow_lib_type}.")
      endif()
    elseif(WIN32 OR NOT _arrow_lib MATCHES "\\.a$")
      message(FATAL_ERROR "Cannot verify that ${_arrow_lib} is static. Use an Arrow CMake package with a STATIC_LIBRARY target; Windows .lib files may be import libraries.")
    endif()
  endforeach()

  # Keep the C++ ABI needed by the bindings, but never export static dependency
  # definitions (including weak definitions instantiated in OpenMS objects).
  # Mach-O two-level namespaces do not prevent dyld weak coalescing.
  set(_openms_exports)
  foreach(_abi_namespace IN ITEMS 6OpenMS 9OpenSwath)
    list(APPEND _openms_exports "_ZT[VISCT]N${_abi_namespace}*" "_ZGVN${_abi_namespace}*")
    foreach(_prefix IN ITEMS N NK NR NKR NO NKO)
      # Inline functions' local statics and guards must be shared with the bindings.
      list(APPEND _openms_exports
        "_Z${_prefix}${_abi_namespace}*" "_ZT[hvc]*_${_prefix}${_abi_namespace}*"
        "_ZZ${_prefix}${_abi_namespace}*" "_ZGVZ${_prefix}${_abi_namespace}*")
    endforeach()
  endforeach()
  set(_export_file "${CMAKE_CURRENT_BINARY_DIR}/OpenMS_wheel_exports.txt")
  if(APPLE)
    list(TRANSFORM _openms_exports PREPEND "_")
    string(JOIN "\n" _export_lines ${_openms_exports})
    file(CONFIGURE OUTPUT "${_export_file}" CONTENT "@_export_lines@\n" @ONLY)
    target_link_options(OpenMS PRIVATE "LINKER:-exported_symbols_list,${_export_file}")
  elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    string(JOIN ";\n    " _export_lines ${_openms_exports})
    file(CONFIGURE OUTPUT "${_export_file}" CONTENT "{\n  global:\n    @_export_lines@;\n  local: *;\n};\n" @ONLY)
    target_link_options(OpenMS PRIVATE "LINKER:--version-script,${_export_file}" "LINKER:--exclude-libs,ALL")
    target_sources(OpenMS PRIVATE source/CONCEPT/WheelPrivateWeakSymbols.cpp)
  elseif(MSVC)
    # PE symbols are reached by DLL name; only explicit dllexport declarations
    # may enter OpenMS.dll's export table.
    set_property(TARGET OpenMS PROPERTY WINDOWS_EXPORT_ALL_SYMBOLS OFF)
    if(NOT USE_EXTERNAL_ISOSPEC)
      target_compile_definitions(OpenMS PRIVATE OPENMS_WHEEL_PRIVATE_ISOSPEC)
    endif()
  else()
    message(FATAL_ERROR "No native dependency isolation for this pyOpenMS wheel platform.")
  endif()
  if(NOT MSVC)
    set_property(TARGET OpenMS APPEND PROPERTY LINK_DEPENDS "${_export_file}")
  endif()
endif()

# When Arrow is statically linked outside the wheel, hide its bundled third-party symbols from
# libOpenMS.so's dynamic symbol table to avoid conflicts with system libraries.
# NOTE: We intentionally do NOT hide libarrow.a or libparquet.a symbols because
# the OpenMS public API exposes arrow::Table etc., and downstream consumers
# (including test executables) need to resolve those symbols from libOpenMS.so.
if(ARROW_USE_STATIC AND NOT MSVC AND NOT APPLE AND NOT OPENMS_PYTHON_WHEEL)
  target_link_options(OpenMS PRIVATE "LINKER:--exclude-libs,libarrow_bundled_dependencies.a")
endif()

# When Arrow and its AWS SDK (S3) are statically linked on macOS, keep the AWS SDK's
# symbols out of libOpenMS.dylib's exports. The AWS SDK is never part of the OpenMS API.
# dyld merges weak definitions (inline functions, template instances, their static
# locals) of the same name across all loaded images, whatever library they came from.
# So with another AWS SDK in the process, e.g. pyarrow's in the pyOpenMS wheel, one
# copy's S3 client would run the other version's code and data, and the S3 setup aborted
# with "mutex lock failed: Invalid argument" (#11033). Unexported, the copy linked here
# is bound to itself. For the SDK, keep Arrow visible and only hide AWS here.
# The patterns match the C++ namespaces Aws and smithy and the aws-c-*
# libraries' C functions and globals.
if(APPLE AND OPENMS_ARROW_TARGET STREQUAL "Arrow::arrow_static" AND NOT OPENMS_PYTHON_WHEEL)
  set(_openms_unexported "${CMAKE_CURRENT_BINARY_DIR}/OpenMS_unexported_symbols.txt")
  file(WRITE "${_openms_unexported}" "*3Aws*\n*6smithy*\n_aws_*\n_g_aws_*\n")
  target_link_options(OpenMS PRIVATE "LINKER:-unexported_symbols_list,${_openms_unexported}")
  set_property(TARGET OpenMS APPEND PROPERTY LINK_DEPENDS "${_openms_unexported}")
  unset(_openms_unexported)
endif()

# Keep a statically linked libxml2 private on ELF, so another XML library loaded
# by the application cannot interpose parser functions or global state. This
# option has no effect when LibXml2::LibXml2 resolves to a shared library.
if(NOT MSVC AND NOT APPLE AND NOT OPENMS_PYTHON_WHEEL)
  target_link_options(OpenMS PRIVATE "LINKER:--exclude-libs,libxml2.a")
endif()

# The same for a statically linked CRoaring from vcpkg or the system (libroaring.a): only
# FLASHGappedTaggerAlgorithm uses it, so its C functions stay out of the exports of libOpenMS
# and cannot interpose with another copy of CRoaring in the process. No effect with a shared
# libroaring; the fetched sources are compiled with hidden visibility (extern/CMakeLists.txt).
if(NOT MSVC AND NOT APPLE AND NOT OPENMS_PYTHON_WHEEL)
  target_link_options(OpenMS PRIVATE "LINKER:--exclude-libs,libroaring.a")
endif()

if (MSVC)
  ## treat warning of unused function parameter as error, similar to -Werror=unused-variable on GCC
  target_compile_options(OpenMS PRIVATE "/we4100")
  ## treat warning of unused local variable as error, similar to -Werror=unused-variable on GCC
  target_compile_options(OpenMS PRIVATE "/we4189")
endif()

if (ENABLE_TDL)
    target_compile_definitions(OpenMS PUBLIC ENABLE_TDL)
endif()

# Use std::filesystem instead of boost::filesystem in boost::process (avoids linking boost_filesystem)
# Requires Boost >= 1.81 (BOOST_PROCESS_USE_STD_FS was introduced in 1.78)
target_compile_definitions(OpenMS PRIVATE BOOST_PROCESS_USE_STD_FS)

if (WITH_OPENTIMS)
    target_compile_definitions(OpenMS PUBLIC WITH_OPENTIMS=1)
endif()

if (OPENMS_ENABLE_MZPEAK)
    target_compile_definitions(OpenMS PUBLIC WITH_MZPEAK=1)
endif()

if (WITH_ARROW_S3)
    # only S3InputSource.cpp uses Arrow's S3 filesystem
    set_property(SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/source/FORMAT/DATAACCESS/S3InputSource.cpp
                 APPEND PROPERTY COMPILE_DEFINITIONS OPENMS_WITH_ARROW_S3)
    if (OPENMS_PYTHON_WHEEL)
        set_property(SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/source/FORMAT/DATAACCESS/S3InputSource.cpp
                     APPEND PROPERTY COMPILE_DEFINITIONS OPENMS_WHEEL_PRIVATE_S3)
    endif()
endif()

if (WITH_THERMO_RAW)
    target_compile_definitions(OpenMS PUBLIC WITH_THERMO_RAW=1)
    # Copy the thermo bridge managed runtime files (.dll + .runtimeconfig.json)
    # to the OpenMS library output directory so they can be found at runtime.
    if (COMMAND openms_thermo_bridge_copy_runtime_files)
      openms_thermo_bridge_copy_runtime_files(TARGET OpenMS)
    endif()
endif()

if (WITH_SCIEX_WIFF)
    # native SCIEX .wiff/.wiff.scan reader (no third-party dependency)
    target_compile_definitions(OpenMS PUBLIC WITH_SCIEX_WIFF=1)
endif()

if(WITH_WNETALIGN)
  target_include_directories(OpenMS SYSTEM PRIVATE ${WNETALIGN_INCLUDE_DIRS})
  target_compile_definitions(OpenMS PRIVATE LEMON_ONLY_TEMPLATES OPENMS_HAS_WNETALIGN)
endif()

#------------------------------------------------------------------------------
# since the share basically belongs to OpenMS core we control its installation
# here
# Note: that slash(/) is important here, otherwise the whole directory
#       (not its content) will be copied!
#install_directory(${OPENMS_HOST_DIRECTORY}/share/OpenMS/ ${INSTALL_SHARE_DIR} share)

install(DIRECTORY ${OPENMS_HOST_DIRECTORY}/share/OpenMS/
  DESTINATION ${INSTALL_SHARE_DIR}
  COMPONENT share
  FILE_PERMISSIONS      OWNER_WRITE OWNER_READ
                        GROUP_READ
                        WORLD_READ
  DIRECTORY_PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ
                        GROUP_EXECUTE GROUP_READ
                        WORLD_EXECUTE WORLD_READ
  REGEX "^\\..*" EXCLUDE ## Exclude hidden files (svn, git, DSStore)
  REGEX ".*\\/\\..*" EXCLUDE ## Exclude hidden files in subdirectories
  REGEX "OpenMS/examples" EXCLUDE
)

## The TOPP tool registry is generated into the build tree rather than checked in
## (cmake/topp_tool_macros.cmake) and installed from src/CMakeLists.txt, where it is written.
install(FILES ${OPENMS_HOST_DIRECTORY}/License.txt
  DESTINATION ${INSTALL_SHARE_DIR}/LICENSES
  RENAME OpenMS-BSD-3-Clause.txt
  COMPONENT share
)
if(INSTALL_OPENMS_EXAMPLES)
  install_directory(${OPENMS_HOST_DIRECTORY}/share/OpenMS/examples ${INSTALL_SHARE_DIR} examples)
endif()

openms_doc_path("${PROJECT_SOURCE_DIR}/include")

# Add the ONNX source files conditionally
if(WITH_ONNX)
  target_sources(OpenMS PRIVATE
    source/ML/ONNX/ONNXEnvironment.cpp
    source/ML/ONNX/ONNXPredictorBase.cpp
    source/ML/PEPTDEEP/PeptDeepCCSInference.cpp
    source/ML/PEPTDEEP/PeptDeepInput.cpp
    source/ML/PEPTDEEP/PeptDeepRTInference.cpp
    source/ML/PEPTDEEP/PeptDeepMS2Inference.cpp
    source/ANALYSIS/ID/PeptDeepRescoring.cpp
  )
  # Lets dependent code (e.g. ProSEAlgorithm) compile out the PeptDeep calls when the
  # runtime is absent, the same way WITH_OPENTIMS / WITH_THERMO_RAW are handled.
  target_compile_definitions(OpenMS PUBLIC WITH_ONNX=1)
endif()
