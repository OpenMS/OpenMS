# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
# 
# --------------------------------------------------------------------------
# $Maintainer: Chris Bielow $
# $Authors: Stephan Aiche, Chris Bielow $
# --------------------------------------------------------------------------


project("OpenMS-3rd-party-libs")

# For use in the subdirs to cat their license
function(cat IN_FILE OUT_FILE)
    file(READ ${IN_FILE} CONTENTS)
    file(APPEND ${OUT_FILE} "${CONTENTS}")
endfunction()

# Prepare a temporary file to "cat" to:
set(TPLICENSEFILE ${OPENMS_HOST_BINARY_DIRECTORY}/thirdparty_licenses.txt)
file(WRITE ${TPLICENSEFILE} "The OpenMS library links statically to the following libraries with the following licenses:\n")
## TODO install it somewhere? Append to main license to show in installer?
##  At least we can use it in conda-forge after configuration

##
## internal packages (not checked if they exist externally)
##
add_subdirectory(evergreen/src) # evergreen Bayesian inference library (0.9)
add_subdirectory(GTE)
add_subdirectory(Quadtree)

if(ENABLE_TDL)
    unset(INSTALL_TDL CACHE)
    set(INSTALL_TDL OFF CACHE INTERNAL "OpenMS embeds TDL privately; do not install it.")
    add_subdirectory(tool_description_lib)
endif()

##
## external packages (with fallback option to local version)
##
option(USE_EXTERNAL_JSON "Use an external nlohmann::json library" OFF)
message(STATUS "Option USE_EXTERNAL_JSON: ${USE_EXTERNAL_JSON}")
if(USE_EXTERNAL_JSON)
    find_package(nlohmann_json REQUIRED GLOBAL)  ## global propagates the target up to the parent project
    message(STATUS "External 'NLohmann::json' at: '${nlohmann_json_DIR}'")
    target_compile_definitions(nlohmann_json::nlohmann_json INTERFACE JSON_USE_IMPLICIT_CONVERSIONS=0)
else()
    set(JSON_BuildTests OFF CACHE INTERNAL "")
    add_subdirectory(nlohmann_json)
    set(JSON_USE_IMPLICIT_CONVERSIONS=0)
endif()

option(USE_EXTERNAL_SQLITECPP "Use an external SQLiteCpp library" OFF)
message(STATUS "Option USE_EXTERNAL_SQLITECPP: ${USE_EXTERNAL_SQLITECPP}")
#Declaring vcpkg's sqlite3 up front so consumers can prefer it, instead of relying on race condition.
if(OPENMS_USE_VCPKG)
    find_package(unofficial-sqlite3 CONFIG QUIET GLOBAL)
endif()

#Needed when linking SQLiteCpp directly, its own sqlite3 dependency isn't always reliably propogated
#weak linkage on macOS and Linux.
set(OPENMS_SQLITECPP_EXTRA_LIBS "")
if(OPENMS_USE_VCPKG AND TARGET unofficial::sqlite3::sqlite3)
    list(APPEND OPENMS_SQLITECPP_EXTRA_LIBS unofficial::sqlite3::sqlite3)
endif()
set(OPENMS_SQLITECPP_EXTRA_LIBS "${OPENMS_SQLITECPP_EXTRA_LIBS}" CACHE INTERNAL "")

if(USE_EXTERNAL_SQLITECPP)
    find_package(SQLiteCpp REQUIRED GLOBAL)      ## global propagates the target up to the parent project
    message(STATUS "External 'SQLiteCpp' at: '${SQLiteCpp_DIR}'")
else()
    add_subdirectory(SQLiteCpp)
endif()

option(USE_EXTERNAL_SIMDE "Use an external SIMDe library" OFF)
message(STATUS "Option USE_EXTERNAL_SIMDE: ${USE_EXTERNAL_SIMDE}")
if(USE_EXTERNAL_SIMDE)
    find_package(SIMDe REQUIRED GLOBAL)  ## global propagates the target up to the parent project
    message(STATUS "External 'SIMDe' at: '${SIMDe_INCLUDE_DIR}'")
else()
    add_subdirectory(simde)
endif()

option(USE_EXTERNAL_ISOSPEC "Use an external IsoSpec library" OFF)
message(STATUS "Option USE_EXTERNAL_ISOSPEC: ${USE_EXTERNAL_ISOSPEC}")
if(USE_EXTERNAL_ISOSPEC)
    find_package(IsoSpec REQUIRED GLOBAL)  ## global propagates the target up to the parent project
    message(STATUS "External 'IsoSpec' at: '${IsoSpec_DIR}'")
else()
    add_subdirectory(IsoSpec)
endif()

option(USE_EXTERNAL_EOLBSPLINE "Use an external eol-bspline library" OFF)
message(STATUS "Option USE_EXTERNAL_EOLBSPLINE: ${USE_EXTERNAL_EOLBSPLINE}")
if(USE_EXTERNAL_EOLBSPLINE)
    find_package(eol-bspline REQUIRED GLOBAL)  ## global propagates the target up to the parent project
    message(STATUS "External 'eol-bspline' at: '${eol-bspline_DIR}'")
else()
    add_subdirectory(eol-bspline)
endif()

##
## fetched packages (compiled here when cmake/cmake_findExternalLibs.cmake found no installation)
##
if(OPENMS_ROARING_TARGET STREQUAL "CRoaring")
    # CRoaring: a static library that libOpenMS links privately. No LTO: the C compiler may differ from the C++
    # compiler, and their LTO objects cannot be linked together (as for HiGHS, cmake_findExternalLibs.cmake).
    # Hidden visibility: libOpenMS does not export the CRoaring functions, so they cannot be mixed up with those of
    # another CRoaring version that is loaded into the same process.
    file(GLOB_RECURSE CROARING_SOURCES "${croaring_SOURCE_DIR}/src/*.c")
    add_library(CRoaring STATIC ${CROARING_SOURCES})
    target_include_directories(CRoaring SYSTEM PUBLIC "${croaring_SOURCE_DIR}/include" "${croaring_SOURCE_DIR}/cpp")
    target_include_directories(CRoaring PRIVATE "${croaring_SOURCE_DIR}/src")
    set_target_properties(CRoaring PROPERTIES POSITION_INDEPENDENT_CODE ON C_STANDARD 11 C_STANDARD_REQUIRED ON
                                              C_VISIBILITY_PRESET hidden INTERPROCEDURAL_OPTIMIZATION OFF)
    file(APPEND ${TPLICENSEFILE} "\nCRoaring:\n")
    cat(${croaring_SOURCE_DIR}/LICENSE ${TPLICENSEFILE})
endif()
