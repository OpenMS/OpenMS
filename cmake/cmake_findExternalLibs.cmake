# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Stephan Aiche, Chris Bielow $
# $Authors: Chris Bielow, Stephan Aiche $
# --------------------------------------------------------------------------


#------------------------------------------------------------------------------
# This cmake file handles finding external libs for OpenMS
#------------------------------------------------------------------------------


#------------------------------------------------------------------------------
# find libs (for linking)
# On Windows:
#   * on windows we need the *.lib versions (dlls alone won't do for linking)
#   * never mix Release/Debug versions of libraries. Leads to strange segfaults,
#     stack corruption etc, due to different runtime libs ...
# compiler-wise: build the dependencies with the same compiler as OpenMS!
# libxml2's CMake build (vcpkg, dockerfiles/Dockerfile) installs a package config with a version file
# and exported targets, which carry the private dependencies and LIBXML_STATIC of a static libxml2.
# Its autotools and meson builds (Linux distribution packages) install only an unversioned
# libxml2-config.cmake, which a find_package() with a minimum version rejects; CMake's FindLibXml2
# module finds those installations.
find_package(LibXml2 2.13 CONFIG QUIET NAMES LibXml2 libxml2)
if(NOT LibXml2_FOUND)
  if(LibXml2_NOT_FOUND_MESSAGE)
    message(FATAL_ERROR "The libxml2 package configuration failed: ${LibXml2_NOT_FOUND_MESSAGE}")
  endif()
  find_package(LibXml2 2.13 MODULE REQUIRED)
endif()
if(NOT TARGET LibXml2::LibXml2)
  message(FATAL_ERROR "The libxml2 package must provide the LibXml2::LibXml2 target")
endif()

# OpenMS uses push parsing, the forward-only reader, legacy qualified names, XSD validation and concurrent
# parser contexts. A version-compatible minimal libxml2 build can omit these.
include(CheckSymbolExists)
include(CMakePushCheckState)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_INCLUDES ${LIBXML2_INCLUDE_DIRS})
foreach(feature SAX1 PUSH READER SCHEMAS THREAD ICONV ICU)
  # Recheck when an existing build tree changes its libxml2 installation.
  unset(OPENMS_LIBXML2_${feature} CACHE)
  check_symbol_exists(LIBXML_${feature}_ENABLED "libxml/xmlversion.h" OPENMS_LIBXML2_${feature})
endforeach()
cmake_pop_check_state()
foreach(feature SAX1 PUSH READER SCHEMAS THREAD)
  if(NOT OPENMS_LIBXML2_${feature})
    message(FATAL_ERROR "OpenMS requires libxml2 built with ${feature} support")
  endif()
endforeach()
if(NOT OPENMS_LIBXML2_ICONV AND NOT OPENMS_LIBXML2_ICU)
  message(WARNING "libxml2 has neither iconv nor ICU: XML encodings such as Windows-1252 are unavailable")
endif()

#------------------------------------------------------------------------------
# BOOST
# OpenMS uses only header-only Boost libraries (Boost.Regex is header-only since
# 1.76; FileInfo only needs Boost.Iostreams' filtering_ostream and null_sink,
# which are templates), so no compiled Boost library is linked and static and
# shared Boost installations work alike. A static Boost linked into libOpenMS.so
# failed where it was not built with -fPIC and brought its own dependencies
# (zstd, lzma, ICU) in as plain link flags (#3319); a compiled component would
# bring that choice back.
find_boost()

if(Boost_FOUND)
  message(STATUS "Found Boost version ${Boost_MAJOR_VERSION}.${Boost_MINOR_VERSION}.${Boost_SUBMINOR_VERSION}" )
  set(CF_OPENMS_BOOST_VERSION_MAJOR ${Boost_MAJOR_VERSION})
  set(CF_OPENMS_BOOST_VERSION_MINOR ${Boost_MINOR_VERSION})
  set(CF_OPENMS_BOOST_VERSION_SUBMINOR ${Boost_SUBMINOR_VERSION})
  set(CF_OPENMS_BOOST_VERSION ${Boost_VERSION})
else()
  message(FATAL_ERROR "Boost not found!")
endif()

#------------------------------------------------------------------------------
# libsvm
# creates LibSVM target
find_package(LIBSVM 2.91 REQUIRED) ## will not overwrite LIBSVM_LIBRARY if defined already
if (LIBSVM_FOUND)
	set(CF_OPENMS_LIBSVM_VERSION_MAJOR ${LIBSVM_MAJOR_VERSION})
	set(CF_OPENMS_LIBSVM_VERSION_MINOR ${LIBSVM_MINOR_VERSION})
	set(CF_OPENMS_LIBSVM_VERSION ${LIBSVM_VERSION})
endif()

#------------------------------------------------------------------------------
# LP solver: HiGHS (COIN-OR and GLPK support was removed, see #10551)
# HiGHS is taken from the system/vcpkg if found, otherwise fetched via FetchContent.
if (DEFINED LP_SOLVER AND NOT LP_SOLVER MATCHES "^(HIGHS|AUTO)$")
  message(FATAL_ERROR "LP_SOLVER=${LP_SOLVER} is no longer supported: COIN-OR and GLPK support was removed and HiGHS "
                      "is the only LP solver. Remove LP_SOLVER from your CMake cache/command line.")
endif()

# Try to find a system-installed (or vcpkg) HiGHS first.
# 1.11 is the first release with the probing presolve rule LPWrapper switches off (LPWrapper.cpp guards the
# enumeration rule, added in 1.13, by version).
find_package(highs 1.11 QUIET CONFIG)
if (highs_FOUND)
  set(LPTARGET "highs::highs")
  message(STATUS "LP solver: HiGHS ${highs_VERSION} (system)")
else()
  # Fetch HiGHS via FetchContent
  include(FetchContent)
  FetchContent_Declare(
    highs
    GIT_REPOSITORY https://github.com/ERGO-Code/HiGHS.git
    GIT_TAG        v1.14.0
    GIT_SHALLOW    TRUE
  )
  # Settings for the HiGHS subproject only (normal variables, restored afterwards; HiGHS' option()s honor them):
  # - static + PIC: HiGHS is linked into libOpenMS, so no extra shared library has to be installed or shipped
  #   alongside it (OpenMS sets BUILD_SHARED_LIBS=ON for libOpenMS itself)
  # - no LTO: OpenMS is a CXX-only project, so the C compiler HiGHS enables may differ from the C++ compiler
  #   (e.g. clang vs. gcc), and their LTO objects cannot be linked together
  # - only the library: no tests, examples or the highs executable
  set(_openms_highs_saved_vars BUILD_SHARED_LIBS CMAKE_POSITION_INDEPENDENT_CODE CMAKE_INTERPROCEDURAL_OPTIMIZATION
                               BUILD_TESTING BUILD_EXAMPLES BUILD_CXX_EXE HIGHS_BUILD_TESTING)
  foreach(_var IN LISTS _openms_highs_saved_vars)
    if (DEFINED ${_var})
      set(_openms_highs_saved_${_var} "${${_var}}")
    endif()
  endforeach()
  set(BUILD_SHARED_LIBS OFF)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
  set(CMAKE_INTERPROCEDURAL_OPTIMIZATION OFF)
  set(BUILD_TESTING OFF)
  set(BUILD_EXAMPLES OFF)
  set(BUILD_CXX_EXE OFF)
  set(HIGHS_BUILD_TESTING OFF)
  FetchContent_MakeAvailable(highs)
  foreach(_var IN LISTS _openms_highs_saved_vars)
    if (DEFINED _openms_highs_saved_${_var})
      set(${_var} "${_openms_highs_saved_${_var}}")
      unset(_openms_highs_saved_${_var})
    else()
      unset(${_var})
    endif()
  endforeach()
  set(LPTARGET "highs")
  message(STATUS "LP solver: HiGHS (FetchContent)")
endif()

#------------------------------------------------------------------------------
# zlib
# creates ZLIB::ZLIB target
find_package(ZLIB REQUIRED)
# Detect zlib-ng (drop-in compat mode). zlib-ng produces byte-different but
# functionally equivalent compressed output, which causes FuzzyDiff-based
# tests to fail when comparing mzML binary arrays.
include(CheckSymbolExists)
set(CMAKE_REQUIRED_INCLUDES ${ZLIB_INCLUDE_DIRS})
check_symbol_exists(ZLIBNG_VERSION "zlib.h" _HAVE_ZLIB_NG)
if(_HAVE_ZLIB_NG)
  set(HAVE_ZLIB_NG TRUE CACHE BOOL "zlib-ng detected as system zlib" FORCE)
  message(STATUS "Detected zlib-ng -- will relax compressed-data test comparisons")
else()
  set(HAVE_ZLIB_NG FALSE CACHE BOOL "zlib-ng detected as system zlib" FORCE)
endif()

#------------------------------------------------------------------------------
# bzip2
find_package(BZip2 REQUIRED)

#------------------------------------------------------------------------------
# zstd (Zstandard, used for mzML binary data array compression, MS:1003780 ff.)
# zstd is also a dependency of Apache Arrow/Parquet, so vcpkg and distribution
# packages of Arrow already provide it (an Arrow built with bundled dependencies
# carries a private copy, so install the system package there). Its config
# package exports a shared or a static target depending on how it was built
# (zstd >= 1.5.6 additionally provides zstd::libzstd), so take whichever exists.
# Fall back to a plain header/library search for installations without the
# config package.
find_package(zstd CONFIG QUIET)
if(TARGET zstd::libzstd)
  set(OPENMS_ZSTD_TARGET zstd::libzstd)
elseif(TARGET zstd::libzstd_shared)
  set(OPENMS_ZSTD_TARGET zstd::libzstd_shared)
elseif(TARGET zstd::libzstd_static)
  set(OPENMS_ZSTD_TARGET zstd::libzstd_static)
else()
  find_path(OPENMS_ZSTD_INCLUDE_DIR NAMES zstd.h)
  find_library(OPENMS_ZSTD_LIBRARY NAMES zstd libzstd zstd_static libzstd_static)
  if(NOT OPENMS_ZSTD_INCLUDE_DIR OR NOT OPENMS_ZSTD_LIBRARY)
    message(FATAL_ERROR "zstd (Zstandard) not found. Install the zstd development package "
                        "(e.g. libzstd-dev, libzstd-devel or 'brew install zstd') or point CMake to it "
                        "via CMAKE_PREFIX_PATH.")
  endif()
  add_library(OpenMS_zstd UNKNOWN IMPORTED)
  set_target_properties(OpenMS_zstd PROPERTIES
    IMPORTED_LOCATION "${OPENMS_ZSTD_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${OPENMS_ZSTD_INCLUDE_DIR}")
  set(OPENMS_ZSTD_TARGET OpenMS_zstd)
endif()
message(STATUS "Using zstd target: ${OPENMS_ZSTD_TARGET}")

#------------------------------------------------------------------------------
# libzip (ZIP64 archive support)
# Uses our FindLibzip.cmake module which does a manual header+library search.
# We intentionally avoid CONFIG mode because libzip <= 1.10 ships a CMake
# targets file that references CLI tool binaries (zipcmp, zipmerge, ziptool)
# and raises FATAL_ERROR if those aren't installed (e.g. Ubuntu without
# libzip-tools).
find_package(Libzip REQUIRED)

#------------------------------------------------------------------------------
# CRoaring (compressed bitmaps: the protein window index of FLASHGappedTaggerAlgorithm)
# CRoaring is taken from vcpkg (port "roaring" in vcpkg.json) or the system if found, otherwise its sources are
# fetched via FetchContent and compiled into libOpenMS (src/openms/extern/CMakeLists.txt).
# 4.7 is the release that the vcpkg baseline (vcpkg-configuration.json) provides. The minimum is checked here
# and not given to find_package(): CRoaring's package version file is written with SameMajorVersion
# compatibility, so a request for 4.7 would reject 5.x.
find_package(roaring QUIET CONFIG)
if (roaring_FOUND AND NOT roaring_VERSION VERSION_LESS 4.7)
  set(OPENMS_ROARING_TARGET "roaring::roaring")
  message(STATUS "CRoaring: ${roaring_VERSION} (system, ${roaring_DIR})")
else()
  if (roaring_FOUND)
    message(STATUS "CRoaring: system installation ${roaring_VERSION} (${roaring_DIR}) not used, 4.7 or newer is required")
  endif()
  include(FetchContent)
  FetchContent_Declare(
    croaring
    GIT_REPOSITORY https://github.com/RoaringBitmap/CRoaring.git
    GIT_TAG        v4.7.0  # d1d31bda15c3d077fd0c541958a1ff14e6484521
    GIT_SHALLOW    TRUE
    # A subdirectory without a CMakeLists.txt: FetchContent_MakeAvailable() then only downloads the sources.
    # CRoaring's own CMakeLists.txt would bring its install rules, CTest and CPack settings into the OpenMS build.
    SOURCE_SUBDIR  _no_cmake
  )
  FetchContent_MakeAvailable(croaring)
  set(OPENMS_ROARING_TARGET "CRoaring")
  message(STATUS "CRoaring: 4.7.0 (FetchContent)")
endif()

#------------------------------------------------------------------------------
# Find Eigen
# creates Eigen3::Eigen3 package
# CMake is garbage https://gitlab.kitware.com/cmake/cmake/-/issues/24581
# We also have to check for 3.4.0 because the configversion file in 3.4.0 tells CMake that 5 is incompatible
# Try to find any Eigen3 in the range [3.4.0, 6), quietly
# The package is still called Eigen3.. don't ask!
find_package(Eigen3 3.4.0...<6 QUIET)

if(TARGET Eigen3::Eigen)
    message(STATUS "Found Eigen3 version in range 3.4.0...<6: ${Eigen3_VERSION}")
else()
    # Fall back to the usual version compatibility check (for old/broken configversion files)
    find_package(Eigen3 3.4.0 REQUIRED) # fail if not found now
    if(TARGET Eigen3::Eigen)
        message(STATUS "Found Eigen3 version compatible to 3.4.0: ${Eigen3_VERSION}")
    endif()
endif()

#------------------------------------------------------------------------------
# libcurl (used for HTTP in OpenMS core, e.g. HTTPInputSource, which needs curl_multi_poll() of 7.66; also needed by
# Apache Arrow 23+)
find_package(CURL 7.66 REQUIRED)

#------------------------------------------------------------------------------
# Apache Arrow and Parquet (required dependency).
# Arrow 24+ required: the version that every build we ship uses (vcpkg, the
# Docker image and Bioconda), so the only one tested. We don't pin the
# version in find_package because Arrow's ConfigVersion uses SameMajorVersion
# compatibility, so `find_package(Arrow 24 ...)` rejects 25.x even though
# 25.x remains API-compatible for our usage. Enforce the minimum with an
# explicit VERSION_LESS check after the package is located.
find_package(Arrow CONFIG REQUIRED)
if(Arrow_VERSION VERSION_LESS 24)
  message(FATAL_ERROR "Apache Arrow >= 24 required (found ${Arrow_VERSION}).")
endif()
find_package(Parquet CONFIG REQUIRED)
if(Parquet_VERSION VERSION_LESS 24)
  message(FATAL_ERROR "Apache Parquet >= 24 required (found ${Parquet_VERSION}).")
endif()

# Arrow's CMake config may import nlohmann_json as a transitive dependency.
# If so, force the vendored extern to use the already-imported target instead
# of trying to add_library() a second target with the same name.
if(TARGET nlohmann_json::nlohmann_json)
  set(USE_EXTERNAL_JSON ON CACHE BOOL "Use an external nlohmann::json library" FORCE)
endif()

# Determine Arrow target based on ARROW_USE_STATIC preference
if(ARROW_USE_STATIC AND TARGET Arrow::arrow_static)
  set(OPENMS_ARROW_TARGET Arrow::arrow_static)
elseif(NOT ARROW_USE_STATIC AND TARGET Arrow::arrow_shared)
  set(OPENMS_ARROW_TARGET Arrow::arrow_shared)
elseif(TARGET Arrow::arrow_static)
  set(OPENMS_ARROW_TARGET Arrow::arrow_static)
elseif(TARGET Arrow::arrow_shared)
  set(OPENMS_ARROW_TARGET Arrow::arrow_shared)
else()
  message(FATAL_ERROR "No suitable Arrow target found")
endif()

# Determine Arrow Compute target (may be bundled into Arrow::arrow_* on some distros).
# We need compute kernels (e.g., "equal") for filter expression binding.
unset(OPENMS_ARROW_COMPUTE_TARGET)
if(ARROW_USE_STATIC AND TARGET Arrow::arrow_compute_static)
  set(OPENMS_ARROW_COMPUTE_TARGET Arrow::arrow_compute_static)
elseif(NOT ARROW_USE_STATIC AND TARGET Arrow::arrow_compute_shared)
  set(OPENMS_ARROW_COMPUTE_TARGET Arrow::arrow_compute_shared)
elseif(TARGET Arrow::arrow_compute_static)
  set(OPENMS_ARROW_COMPUTE_TARGET Arrow::arrow_compute_static)
elseif(TARGET Arrow::arrow_compute_shared)
  set(OPENMS_ARROW_COMPUTE_TARGET Arrow::arrow_compute_shared)
else()
  # Since Arrow 20, compute is a package of its own (ArrowCompute). Pick its static/shared target
  # by the same preference as the other Arrow targets: falling through to find_library() below
  # can return libarrow_compute.so next to static Arrow archives (installations with both, e.g.
  # Apache's apt packages). The shared library then loads a second copy of Arrow at run time,
  # which aborts in protobuf's descriptor registration; whether the linker records it depends on
  # link order (GNU ld drops it with --as-needed, lld keeps it).
  find_package(ArrowCompute CONFIG QUIET)
endif()
if(OPENMS_ARROW_COMPUTE_TARGET)
  # found above
elseif(ARROW_USE_STATIC AND TARGET ArrowCompute::arrow_compute_static)
  set(OPENMS_ARROW_COMPUTE_TARGET ArrowCompute::arrow_compute_static)
elseif(NOT ARROW_USE_STATIC AND TARGET ArrowCompute::arrow_compute_shared)
  set(OPENMS_ARROW_COMPUTE_TARGET ArrowCompute::arrow_compute_shared)
elseif(TARGET ArrowCompute::arrow_compute_static)
  set(OPENMS_ARROW_COMPUTE_TARGET ArrowCompute::arrow_compute_static)
elseif(TARGET ArrowCompute::arrow_compute_shared)
  set(OPENMS_ARROW_COMPUTE_TARGET ArrowCompute::arrow_compute_shared)
else()
  # Fallback: compute might be a plain library without a CMake target.
  # Use platform-neutral search with optional hints.
  find_library(OPENMS_ARROW_COMPUTE_LIB
    NAMES arrow_compute
    HINTS ${CMAKE_PREFIX_PATH} ${ARROW_HOME}
    PATH_SUFFIXES lib lib64
  )
  if(OPENMS_ARROW_COMPUTE_LIB)
    set(OPENMS_ARROW_COMPUTE_TARGET ${OPENMS_ARROW_COMPUTE_LIB})
    message(STATUS "Using Arrow Compute library from find_library: ${OPENMS_ARROW_COMPUTE_LIB}")
  else()
    # Last resort: compute is part of the main Arrow target.
    set(OPENMS_ARROW_COMPUTE_TARGET ${OPENMS_ARROW_TARGET})
    message(STATUS "Using Arrow Compute from Arrow target: ${OPENMS_ARROW_TARGET} (no separate compute target/library found)")
  endif()
endif()

# Determine Parquet target based on ARROW_USE_STATIC preference
if(ARROW_USE_STATIC AND TARGET Parquet::parquet_static)
  set(OPENMS_PARQUET_TARGET Parquet::parquet_static)
elseif(NOT ARROW_USE_STATIC AND TARGET Parquet::parquet_shared)
  set(OPENMS_PARQUET_TARGET Parquet::parquet_shared)
elseif(TARGET Parquet::parquet_static)
  set(OPENMS_PARQUET_TARGET Parquet::parquet_static)
elseif(TARGET Parquet::parquet_shared)
  set(OPENMS_PARQUET_TARGET Parquet::parquet_shared)
else()
  message(FATAL_ERROR "No suitable Parquet target found")
endif()

message(STATUS "Using Arrow target: ${OPENMS_ARROW_TARGET}")
message(STATUS "Using Arrow Compute target: ${OPENMS_ARROW_COMPUTE_TARGET}")
message(STATUS "Using Parquet target: ${OPENMS_PARQUET_TARGET}")

# Optional Arrow Dataset (for predicate pushdown)
find_package(ArrowDataset CONFIG QUIET)
if(ArrowDataset_FOUND)
  if(ARROW_USE_STATIC AND TARGET ArrowDataset::arrow_dataset_static)
    set(OPENMS_ARROW_DATASET_TARGET ArrowDataset::arrow_dataset_static)
  elseif(NOT ARROW_USE_STATIC AND TARGET ArrowDataset::arrow_dataset_shared)
    set(OPENMS_ARROW_DATASET_TARGET ArrowDataset::arrow_dataset_shared)
  elseif(TARGET ArrowDataset::arrow_dataset_static)
    set(OPENMS_ARROW_DATASET_TARGET ArrowDataset::arrow_dataset_static)
  elseif(TARGET ArrowDataset::arrow_dataset_shared)
    set(OPENMS_ARROW_DATASET_TARGET ArrowDataset::arrow_dataset_shared)
  endif()

  if(OPENMS_ARROW_DATASET_TARGET)
    message(STATUS "Using Arrow Dataset target: ${OPENMS_ARROW_DATASET_TARGET}")
  endif()
endif()

# A statically linked Arrow needs libxml2: arrow_bundled_dependencies vendors
# azure-storage-common, whose xml_wrapper.cpp (Azure::Storage::_internal::
# XmlReader/XmlWriter) references xmlBufferCreate/xmlBufferFree and friends. It is
# the only object in that archive that does -- the AWS SDK is bundled too but
# brings its own parser (aws_xml_node_*) and needs no libxml2.
#
# This is deliberately outside the ArrowDataset block above: the archive comes in
# through Arrow::arrow_static's own interface, so a static build without Arrow
# Dataset needs libxml2 just the same.
#
# OpenMS already requires libxml2 directly. Also record this edge on Arrow:
# static archives are emitted after direct dependencies, so Arrow's XML writer
# can need a later occurrence of libxml2 to resolve its symbols. Appending keeps
# that order for both a static libxml2 archive and --as-needed shared linking.
if(OPENMS_ARROW_TARGET STREQUAL "Arrow::arrow_static"
   OR (OPENMS_ARROW_DATASET_TARGET AND
       OPENMS_ARROW_DATASET_TARGET STREQUAL "ArrowDataset::arrow_dataset_static"))
  if(TARGET Arrow::arrow_bundled_dependencies)
    set_property(TARGET Arrow::arrow_bundled_dependencies APPEND
                 PROPERTY INTERFACE_LINK_LIBRARIES LibXml2::LibXml2)
  else()
    # Repackaged Arrow configs may not expose the bundled-dependencies target.
    if(OPENMS_ARROW_TARGET STREQUAL "Arrow::arrow_static")
      set_property(TARGET ${OPENMS_ARROW_TARGET} APPEND
                   PROPERTY INTERFACE_LINK_LIBRARIES LibXml2::LibXml2)
    endif()
    if(OPENMS_ARROW_DATASET_TARGET AND
       OPENMS_ARROW_DATASET_TARGET STREQUAL "ArrowDataset::arrow_dataset_static")
      set_property(TARGET ${OPENMS_ARROW_DATASET_TARGET} APPEND
                   PROPERTY INTERFACE_LINK_LIBRARIES LibXml2::LibXml2)
    endif()
  endif()
  message(STATUS "Arrow is linked statically: added LibXml2 to its link interface")
endif()

#------------------------------------------------------------------------------
# S3 (s3:// URIs, S3InputSource): Arrow's S3 filesystem, if Arrow was built with it (ARROW_S3, e.g. vcpkg's
# arrow[s3]). It is part of libarrow in older releases and its own library, ArrowS3, in newer ones. Linking a call
# checks that it is usable (the headers are installed without it, too); without it, s3:// URIs are an error.
set(OPENMS_ARROW_S3_TARGET "")
set(WITH_ARROW_S3 OFF)
if(NOT DEFINED ARROW_S3 OR ARROW_S3)
  find_package(ArrowS3 CONFIG QUIET)
  if(OPENMS_ARROW_TARGET STREQUAL "Arrow::arrow_static" AND TARGET ArrowS3::arrow_s3_static)
    set(OPENMS_ARROW_S3_TARGET ArrowS3::arrow_s3_static)
  elseif(TARGET ArrowS3::arrow_s3_shared)
    set(OPENMS_ARROW_S3_TARGET ArrowS3::arrow_s3_shared)
  elseif(TARGET ArrowS3::arrow_s3_static)
    set(OPENMS_ARROW_S3_TARGET ArrowS3::arrow_s3_static)
  endif()
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_LIBRARIES ${OPENMS_ARROW_TARGET} ${OPENMS_ARROW_S3_TARGET})
  # The check is built in CMAKE_TRY_COMPILE_CONFIGURATION, which is Debug unless set, whatever
  # CMAKE_BUILD_TYPE is. With MSVC a Debug check links the debug CRT, which the libraries of a
  # release-only vcpkg triplet (x64-windows-static-md-release) refuse, so the check failed and S3
  # was off in every Windows build. Build it in the configuration of the build instead.
  set(_openms_try_compile_configuration "${CMAKE_TRY_COMPILE_CONFIGURATION}")
  if(NOT CMAKE_TRY_COMPILE_CONFIGURATION)
    if(CMAKE_BUILD_TYPE)
      set(CMAKE_TRY_COMPILE_CONFIGURATION "${CMAKE_BUILD_TYPE}")
    else()
      set(CMAKE_TRY_COMPILE_CONFIGURATION Release) # multi-config generators
    endif()
  endif()
  check_cxx_source_compiles("
    #include <arrow/filesystem/s3fs.h>
    int main() { return arrow::fs::IsS3Initialized() ? 1 : 0; }" OPENMS_ARROW_S3_LINKS)
  set(CMAKE_TRY_COMPILE_CONFIGURATION "${_openms_try_compile_configuration}")
  unset(_openms_try_compile_configuration)
  unset(CMAKE_REQUIRED_LIBRARIES)
  if(OPENMS_ARROW_S3_LINKS)
    set(WITH_ARROW_S3 ON)
  endif()
endif()
message(STATUS "S3 support (s3:// URIs, via Arrow): ${WITH_ARROW_S3} ${OPENMS_ARROW_S3_TARGET}")

#------------------------------------------------------------------------------
# wnetalign (Wasserstein network spectral alignment)
option(WITH_WNETALIGN "Enable WNet alignment (fetches pylmcf, wnet, wnetalign)" OFF)

set(WNETALIGN_INCLUDE_DIRS "")

if(WITH_WNETALIGN)
  set(_wnetalign_from_vcpkg FALSE)

  if(OPENMS_USE_VCPKG)
    # These ports are only installed when the optional 'wnetalign' manifest feature
    # was requested (-DVCPKG_MANIFEST_FEATURES="...;wnetalign"), which is off by
    # default -- so a miss here is the normal case, not an error. Check the results
    # before using them: feeding an unvalidated -NOTFOUND into
    # target_include_directories() fails at generate time with a message that does
    # not mention wnetalign at all. On a miss we fall through to the FetchContent
    # path below, the same find-then-fetch pattern used for opentims and
    # openms-thermo-bridge.
    # find_path() caches its result, and CMake only repeats the search when the
    # cached value is <VAR>-NOTFOUND. A path found by an earlier configure therefore
    # survives even once it has gone away -- switching VCPKG_TARGET_TRIPLET moves
    # vcpkg_installed/<triplet>/include, and disabling the manifest feature removes
    # the headers altogether. Without this, a stale entry would still satisfy the
    # check below and be handed to target_include_directories() as a non-existent
    # include directory. Drop entries that no longer resolve so the search reflects
    # what is on disk now.
    foreach(_wnetalign_cache_var WNETALIGN_INC WNET_INC PYLMCF_INC)
      if(DEFINED ${_wnetalign_cache_var} AND NOT EXISTS "${${_wnetalign_cache_var}}")
        unset(${_wnetalign_cache_var} CACHE)
      endif()
    endforeach()
    unset(_wnetalign_cache_var)

    find_path(WNETALIGN_INC NAMES aligner.hpp PATH_SUFFIXES wnetalign)
    find_path(WNET_INC NAMES graph_elements.hpp PATH_SUFFIXES wnet)
    find_path(PYLMCF_INC NAMES lmcf.hpp PATH_SUFFIXES pylmcf)

    if(WNETALIGN_INC AND WNET_INC AND PYLMCF_INC)
      set(WNETALIGN_INCLUDE_DIRS ${PYLMCF_INC} ${WNET_INC} ${WNETALIGN_INC})
      set(_wnetalign_from_vcpkg TRUE)
      message(STATUS "wnetalign: using vcpkg ports")
    else()
      message(STATUS "wnetalign: vcpkg ports not installed (enable the 'wnetalign' "
                     "manifest feature to use them), fetching from git instead")
    endif()
  endif()

  if(NOT _wnetalign_from_vcpkg)
    include(FetchContent)

    # Header-only: use GIT_REPOSITORY for reproducible versioned fetch.
    # To override with local checkouts, set FETCHCONTENT_SOURCE_DIR_PYLMCF,
    # FETCHCONTENT_SOURCE_DIR_WNET, FETCHCONTENT_SOURCE_DIR_WNETALIGN.
    FetchContent_Declare(
      pylmcf
      GIT_REPOSITORY https://github.com/michalsta/pylmcf.git
      GIT_TAG        v0.9.8  # d2c9c52bd67d7198ae17b389d77884357260f114
      GIT_SHALLOW    TRUE
      SOURCE_SUBDIR  _no_cmake
    )
    FetchContent_Declare(
      wnet
      GIT_REPOSITORY https://github.com/michalsta/wnet.git
      GIT_TAG        v0.9.11  # 18a15250adb7ed478ef40d26d736bcd873265c74
      GIT_SHALLOW    TRUE
      SOURCE_SUBDIR  _no_cmake
    )
    FetchContent_Declare(
      wnetalign
      GIT_REPOSITORY https://github.com/michalsta/wnetalign.git
      GIT_TAG        v0.9.8  # cff6a19a6b540247d57044e06b1852afe24346a0
      GIT_SHALLOW    TRUE
      SOURCE_SUBDIR  _no_cmake
    )

    # MakeAvailable populates source dirs without running the top-level
    # CMakeLists (SOURCE_SUBDIR points to a nonexistent subdirectory), so
    # nanobind Python modules are never configured.
    FetchContent_MakeAvailable(pylmcf wnet wnetalign)

    set(WNETALIGN_INCLUDE_DIRS
      "${pylmcf_SOURCE_DIR}/src/pylmcf/cpp"
      "${wnet_SOURCE_DIR}/src/wnet/cpp"
      "${wnetalign_SOURCE_DIR}/src/wnetalign/cpp"
    )

    message(STATUS "wnetalign include dirs: ${WNETALIGN_INCLUDE_DIRS}")
  endif()
endif()

#------------------------------------------------------------------------------
# Done finding external libraries
#------------------------------------------------------------------------------

# for the libraries found below, prefer shared libraries
if(NOT MSVC AND NOT APPLE)
	set(CMAKE_FIND_LIBRARY_SUFFIXES ".so;.a")
endif()

#------------------------------------------------------------------------------
# PTHREAD
#------------------------------------------------------------------------------
# Prefer the -pthread compiler flag to be consistent with SQLiteCpp and avoid
# rebuilds
# TODO Do we even need this, when OpenMP is not active?
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package (Threads REQUIRED)


#------------------------------------------------------------------------------
# opentims (Bruker TimsTOF .d file reading)
if (WITH_OPENTIMS)
  # The removed FindOpentims.cmake took an installation from Opentims_ROOT_DIR, and the package was spelled
  # "Opentims". Settings that still use them would now be ignored without a word, so they are rejected.
  foreach(_opentims_old_var Opentims_ROOT_DIR CMAKE_DISABLE_FIND_PACKAGE_Opentims CMAKE_REQUIRE_FIND_PACKAGE_Opentims)
    if(DEFINED ${_opentims_old_var})
      message(FATAL_ERROR "${_opentims_old_var} is no longer used. Select an opentims installation with opentims_ROOT "
                          "or opentims_DIR, and use CMAKE_DISABLE_FIND_PACKAGE_opentims / CMAKE_REQUIRE_FIND_PACKAGE_opentims.")
    endif()
  endforeach()

  # Try to find a system-installed (or vcpkg) opentims first.
  # 1.2.3 is the first release with the const TimsFrame::save_to_buffs() overload that takes a caller-owned
  # decompression buffer and zstd context, with which BrukerTimsImagingReader decodes frames on several threads at
  # once (1.2.1 is the first that leaves the locale of the process alone when it opens a TDF). An installation without
  # opentims's CMake package carries no version and is not used.
  find_package(opentims 1.2.3 QUIET CONFIG)

  if(opentims_FOUND)
    message(STATUS "opentims: using system installation ${opentims_VERSION} (${opentims_DIR})")

    # If the installed library was built with OPENTIMS_LINK_SQLITE_STATICALLY,
    # that compile definition is propagated via the imported target's
    # INTERFACE_COMPILE_DEFINITIONS. OpenMS must then supply sqlite3 headers
    # and the library, just as it does in the FetchContent path.
    get_target_property(_opentims_defs opentims::opentims_cpp INTERFACE_COMPILE_DEFINITIONS)
    if(_opentims_defs MATCHES "OPENTIMS_LINK_SQLITE_STATICALLY")
      #Deferred because unofficial::sqlite3::sqlite3 or SQLite::SQLite3 or SQLiteCpp doesn't exist yet,
      #they are created inside add_subdirectory(src).
      function(_openms_inject_opentims_sqlite)
        if(OPENMS_USE_VCPKG AND TARGET unofficial::sqlite3::sqlite3)
          target_link_libraries(opentims::opentims_cpp INTERFACE unofficial::sqlite3::sqlite3)
          message(STATUS "opentims: injected sqlite3 (unofficial::sqlite3::sqlite3 via vcpkg)")
        elseif(TARGET SQLite::SQLite3)
          target_link_libraries(opentims::opentims_cpp INTERFACE SQLite::SQLite3)
          message(STATUS "opentims: injected sqlite3 (SQLite::SQLite3)")
        elseif(TARGET SQLiteCpp)
          target_link_libraries(opentims::opentims_cpp INTERFACE SQLiteCpp ${OPENMS_SQLITECPP_EXTRA_LIBS})
          message(STATUS "opentims: injected sqlite3 (SQLiteCpp)")
        else()
          message(FATAL_ERROR "opentims requires sqlite3 symbols but no suitable target is available.")
        endif()
      endfunction()
      cmake_language(DEFER CALL _openms_inject_opentims_sqlite)
    endif()
  else()
    if(opentims_CONSIDERED_VERSIONS)
      message(STATUS "opentims: system installation ${opentims_CONSIDERED_VERSIONS} (${opentims_CONSIDERED_CONFIGS}) not used, 1.2.3 or newer is required")
    endif()
    # No system install found — fetch and build from source.
    message(STATUS "opentims: fetching from git")
    include(FetchContent)

    FetchContent_Declare(
      opentims
      GIT_REPOSITORY https://github.com/michalsta/opentims.git
      GIT_TAG        v1.2.3
    )

    # Build opentims as a C++ static library, not a Python module.
    # Use OpenMS's own sqlite3 instead of opentims's runtime dlopen.
    set(OPENTIMS_BUILD_LIB              ON  CACHE BOOL "" FORCE)
    set(OPENTIMS_BUILD_PYTHON           OFF CACHE BOOL "" FORCE)
    set(OPENTIMS_LINK_SQLITE_STATICALLY ON  CACHE BOOL "" FORCE)

    # OpenMS sets BUILD_SHARED_LIBS=true (to build libOpenMS.so). Without this
    # override, opentims's CMakeLists.txt would build libopentims_cpp.so instead
    # of libopentims_cpp.a. A shared opentims would land in _deps/opentims-build/
    # rather than the system lib path, so the build-time linker would fail with
    # "undefined reference to TimsDataHandle" when linking test binaries against
    # libOpenMS.so (because libopentims_cpp.so's directory is not in the test's
    # -L search path). Force static so all opentims symbols get absorbed into
    # libOpenMS.so at link time.
    set(_openms_saved_build_shared_libs ${BUILD_SHARED_LIBS})
    set(BUILD_SHARED_LIBS OFF)
    FetchContent_MakeAvailable(opentims)
    set(BUILD_SHARED_LIBS ${_openms_saved_build_shared_libs})

    # Provide OpenMS's sqlite3 headers to opentims so it compiles with
    # OPENTIMS_LINK_SQLITE_STATICALLY (direct sqlite3 calls vs. dlopen).
    # We intentionally do NOT call target_link_libraries(opentims_cpp PRIVATE sqlite3)
    # here: adding the CMake sqlite3 target as a PRIVATE dep of a STATIC library
    # would require sqlite3 to appear in the CMake export sets, which creates
    # conflicts with SQLiteCpp's own sqlite3 export. The sqlite3 symbols are
    # resolved at final link time through OpenMS's own SQLiteCpp dependency
    # (SQLiteCpp PUBLIC-links sqlite3, so libsqlite3.a already appears in
    # libOpenMS.so's link command after libopentims_cpp.a).
    target_include_directories(opentims_cpp PRIVATE
      "${CMAKE_SOURCE_DIR}/src/openms/extern/SQLiteCpp/sqlite3")

    # ZSTD: use the same zstd that OpenMS itself links (required, see above).
    target_link_libraries(opentims_cpp PRIVATE ${OPENMS_ZSTD_TARGET})

    # Suppress warnings from third-party code
    target_compile_options(opentims_cpp PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/w,-w>)

    # Expose a namespaced alias so downstream CMakeLists always use
    # opentims::opentims_cpp regardless of how the library was obtained.
    add_library(opentims::opentims_cpp ALIAS opentims_cpp)

    # Add opentims_cpp to both the install-tree and build-tree export sets
    # (same pattern as Evergreen, IsoSpec, and other bundled deps).
    # install_library() → OpenMSTargets install export
    # openms_register_export_target() → _OPENMS_EXPORT_TARGETS build-tree export()
    install_library(opentims_cpp)
    openms_register_export_target(opentims_cpp)

    message(STATUS "opentims: built from source (${opentims_SOURCE_DIR})")
  endif()
endif()
#------------------------------------------------------------------------------

#------------------------------------------------------------------------------
# openms-thermo-bridge (Thermo RAW file reading)
if (WITH_THERMO_RAW)
  # ThermoRawFile uses the typed single-pass scan API of the 1.x series.
  find_package(OpenMSThermoBridge 1.0.0 QUIET)

  if(OpenMSThermoBridge_FOUND)
    message(STATUS "openms-thermo-bridge: using system installation")

    # Ship the Thermo Fisher RawFileReader license with the Thermo assemblies, as the
    # from-source branch below does. The vcpkg port installs it next to its CMake
    # package (vcpkg-overlays/ports/openms-thermo-bridge/portfile.cmake).
    set(_openms_thermo_license_file "${OpenMSThermoBridge_DIR}/ThermoRawFileReader-License.doc")
    if(EXISTS "${_openms_thermo_license_file}")
      install(FILES "${_openms_thermo_license_file}"
              DESTINATION "${INSTALL_SHARE_DIR}/LICENSES"
              COMPONENT share)
      openms_add_third_party_notice("LICENSES/ThermoRawFileReader-License.doc"
                                    "${_openms_thermo_license_file}")
    else()
      message(WARNING "openms-thermo-bridge: ${_openms_thermo_license_file} not found; "
                      "the install will not include the Thermo RawFileReader license.")
    endif()
  else()
    # No system install found — fetch and build from source.
    message(STATUS "openms-thermo-bridge: system installation not found, fetching from git")
    include(FetchContent)

    FetchContent_Declare(
      OpenMSThermoBridge
      GIT_REPOSITORY https://github.com/OpenMS/openms-thermo-bridge.git
      # Pin to a specific reviewed upstream revision to keep builds reproducible.
      # This is the commit of the v1.0.0 release tag. tools/ci/fetch_thermo_assets.sh checks
      # that its own pin matches and downloads the matching release assets.
      GIT_TAG        75849ecf6f600a3e52479823043842e571a774ae  # v1.0.0
    )

    # Configure the thermo bridge build options
    set(OPENMS_THERMO_BRIDGE_BUILD_CLI         OFF CACHE BOOL "" FORCE)
    set(OPENMS_THERMO_BRIDGE_ENABLE_VENDOR_DOWNLOAD ON CACHE BOOL "" FORCE)
    set(OPENMS_THERMO_BRIDGE_DOWNLOAD_TEST_DATA OFF CACHE BOOL "" FORCE)

    # Build the bridge as a shared library. This avoids a typeinfo duplication
    # issue on macOS: when the bridge was static, its object files introduced a
    # second copy of typeinfo for std::exception inside libOpenMS.dylib that
    # didn't coalesce with libc++abi's copy, breaking catch(std::exception&) for
    # exceptions thrown across translation-unit boundaries. As a shared library,
    # the bridge resolves standard typeinfo from libc++abi at load time — no
    # duplication.
    #
    # The bridge .so/.dylib is installed alongside libOpenMS and registered in
    # the CMake export set so downstream consumers resolve it via RPATH.
    set(_openms_saved_build_testing ${BUILD_TESTING})
    set(BUILD_TESTING OFF)
    # The sub-project's install() calls have no COMPONENT, so CMake defaults them
    # to "Unspecified". On macOS, that creates an unsigned dylib in Unspecified.pkg
    # that fails Apple notarization. Route them to "library" instead — the same
    # component used by install_library() below — so the existing signing step
    # in cmake/package_mac_productbuild.cmake covers the library.
    set(CMAKE_INSTALL_DEFAULT_COMPONENT_NAME library)
    FetchContent_MakeAvailable(OpenMSThermoBridge)
    unset(CMAKE_INSTALL_DEFAULT_COMPONENT_NAME)
    set(BUILD_TESTING ${_openms_saved_build_testing})

    # Place the bridge shared library next to libOpenMS in the build tree so
    # test executables find it via RPATH without extra configuration.
    if(TARGET openms_thermo_bridge)
      set_target_properties(openms_thermo_bridge PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_LIBRARY_OUTPUT_DIRECTORY}"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}"
        ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_ARCHIVE_OUTPUT_DIRECTORY}"
      )
    endif()

    # Install the bridge alongside libOpenMS and register it in the CMake export
    # set so OpenMSTargets.cmake includes it as an imported shared library.
    # Downstream consumers (e.g. pyOpenMS) don't link it directly — it is a
    # PRIVATE dependency of libOpenMS and is resolved at runtime via RPATH.
    # DotNetHost::nethost is PRIVATE in the bridge's own CMakeLists, so it does
    # NOT appear in the bridge's exported INTERFACE and won't be required from
    # consumers that don't have the .NET SDK.
    install_library(openms_thermo_bridge)
    openms_register_export_target(openms_thermo_bridge)

    if(WIN32)
      # On Windows the bridge links the nethost *import* library, so
      # openms_thermo_bridge.dll needs nethost.dll at run time. The .NET host pack
      # that provides it is not on PATH, so install a copy next to the OpenMS
      # libraries; installers and wheel repair tools (delvewheel) pick it up from
      # there. FindDotNetHost.cmake ran inside the bridge's directory scope, so its
      # result variables are not visible here: run it again in this scope.
      list(APPEND CMAKE_MODULE_PATH "${OpenMSThermoBridge_SOURCE_DIR}/cmake")
      find_package(DotNetHost QUIET)
      list(POP_BACK CMAKE_MODULE_PATH)
      if(DotNetHost_RUNTIME_LIBRARY)
        install(FILES "${DotNetHost_RUNTIME_LIBRARY}"
                DESTINATION ${INSTALL_LIB_DIR}
                COMPONENT library)
        message(STATUS "openms-thermo-bridge: installing ${DotNetHost_RUNTIME_LIBRARY} alongside libOpenMS")
      else()
        message(WARNING
          "openms-thermo-bridge: nethost.dll was not located; openms_thermo_bridge.dll "
          "will only load if nethost.dll is found on PATH at run time.")
      endif()
    endif()

    message(STATUS "openms-thermo-bridge: built from source (${OpenMSThermoBridge_SOURCE_DIR})")

    # Download and install the Thermo Fisher RawFileReader license.
    # OPENMS_THERMO_BRIDGE_THERMO_COMMIT is a CMake cache variable set inside
    # the bridge's CMakeLists.txt and is visible here after FetchContent_MakeAvailable.
    # We pin the download to that exact commit so we always get the license that
    # corresponds to the vendored DLL packages being used.
    if(OPENMS_THERMO_BRIDGE_THERMO_COMMIT)
      set(_openms_thermo_license_url
          "https://raw.githubusercontent.com/thermofisherlsms/RawFileReader/${OPENMS_THERMO_BRIDGE_THERMO_COMMIT}/License.doc")
      set(_openms_thermo_license_file
          "${CMAKE_CURRENT_BINARY_DIR}/ThermoRawFileReader-License.doc")
      if(NOT EXISTS "${_openms_thermo_license_file}")
        message(STATUS "openms-thermo-bridge: downloading Thermo RawFileReader license")
        file(DOWNLOAD
            "${_openms_thermo_license_url}"
            "${_openms_thermo_license_file}"
            STATUS _openms_thermo_license_status
            TLS_VERIFY ON)
        list(GET _openms_thermo_license_status 0 _openms_thermo_license_code)
        list(GET _openms_thermo_license_status 1 _openms_thermo_license_message)
        if(NOT _openms_thermo_license_code EQUAL 0)
          file(REMOVE "${_openms_thermo_license_file}")
          message(WARNING
              "openms-thermo-bridge: failed to download Thermo RawFileReader license "
              "(${_openms_thermo_license_message}). "
              "The install will not include the license file.")
        endif()
      endif()
      if(EXISTS "${_openms_thermo_license_file}")
        install(FILES "${_openms_thermo_license_file}"
                DESTINATION "${INSTALL_SHARE_DIR}/LICENSES"
                RENAME "ThermoRawFileReader-License.doc"
                COMPONENT share)
        openms_add_third_party_notice("LICENSES/ThermoRawFileReader-License.doc"
                                      "${_openms_thermo_license_file}")
      endif()
    endif()
  endif()

  # Ship the managed half of the bridge (ThermoWrapperManaged.dll, its
  # runtimeconfig.json and the Thermo CommonCore assemblies) inside the
  # shared-data directory as well. The bridge installs them to
  # <libdir>/openms_thermo_bridge/managed and locates them relative to its own
  # shared library; that link breaks in relocated layouts such as Python wheels,
  # where wheel repair tools rename and move the library. ThermoRawFile looks in
  # <share>/openms_thermo_bridge/managed first, so every consumer that carries
  # share/OpenMS (pyOpenMS wheels included) gets a working reader. The files are
  # platform-independent IL assemblies (~1.6 MB), so they belong to 'share'.
  # OpenMSThermoBridge_MANAGED_DIR is set by the bridge for both the
  # FetchContent build (internal cache variable) and a system installation
  # (OpenMSThermoBridgeHelpers.cmake). The directory is populated at build time
  # when the bridge publishes the assemblies itself, which is fine for install().
  if(OpenMSThermoBridge_MANAGED_DIR)
    install(DIRECTORY "${OpenMSThermoBridge_MANAGED_DIR}/"
            DESTINATION "${INSTALL_SHARE_DIR}/openms_thermo_bridge/managed"
            COMPONENT share
            PATTERN "*.pdb" EXCLUDE
            PATTERN "*.zip" EXCLUDE)
    # The bridge publishes THIRD-PARTY-NOTICES.txt with these assemblies, so the copy above
    # installs it: the licenses of the bridge's own ThermoWrapperManaged, of CommandLineParser
    # and OpenMcdf (MPL-2.0, with the address of its source code), and of nethost, which the
    # native bridge library links. Thermo's own license is installed under LICENSES. A managed
    # directory without the file (e.g. a pre-built one from a bridge older than 0.3.1) stops
    # the installation instead of shipping the assemblies without their licenses.
    install(CODE "
      if(NOT EXISTS \"${OpenMSThermoBridge_MANAGED_DIR}/THIRD-PARTY-NOTICES.txt\")
        message(FATAL_ERROR \"openms-thermo-bridge: ${OpenMSThermoBridge_MANAGED_DIR} has no \"
                            \"THIRD-PARTY-NOTICES.txt; use openms-thermo-bridge 0.3.1 or newer.\")
      endif()"
      COMPONENT share)
    ## The file may not exist yet: the build publishes the assemblies when it builds the bridge.
    openms_add_third_party_notice("openms_thermo_bridge/managed/THIRD-PARTY-NOTICES.txt"
                                  "${OpenMSThermoBridge_MANAGED_DIR}/THIRD-PARTY-NOTICES.txt")
  else()
    message(WARNING
      "openms-thermo-bridge: OpenMSThermoBridge_MANAGED_DIR is not set; the managed "
      "bridge assemblies will not be installed into ${INSTALL_SHARE_DIR}.")
  endif()
endif()
#------------------------------------------------------------------------------

# yaml-cpp (for tool_description_lib / CWL support when ENABLE_TDL=ON)
if(ENABLE_TDL)
  find_package(yaml-cpp 0.9.0 CONFIG QUIET)
  if(yaml-cpp_FOUND)
    message(STATUS "yaml-cpp (TDL): ${yaml-cpp_DIR}")
  elseif(OPENMS_USE_VCPKG)
    message(WARNING "The vcpkg 'tdl' feature was requested, but yaml-cpp >= 0.9.0 was not found in vcpkg_installed; falling back to FetchContent")
  else()
    message(STATUS "yaml-cpp (TDL): >= 0.9.0 config package not found; falling back to FetchContent")
  endif()
endif()
#------------------------------------------------------------------------------
