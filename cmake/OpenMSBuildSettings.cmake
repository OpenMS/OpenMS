# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Timo Sachsenberg $
# $Authors: Timo Sachsenberg $
# --------------------------------------------------------------------------

#------------------------------------------------------------------------------
# The build settings of OpenMS, for projects built against an installed OpenMS
# (OpenMS-TOPP-GUI, OpenMS-MetaProSIP, ...) that compile the way OpenMS does.
#
# Installed by the CMake package (install component cmake) next to OpenMSConfig.cmake, which
# names it OPENMS_BUILD_SETTINGS_FILE. Not included by find_package(OpenMS): it checks the
# compiler and defines options, which a project opts into:
#
#   find_package(OpenMS CONFIG REQUIRED)
#   include("${OPENMS_BUILD_SETTINGS_FILE}")
#   openms_add_library_compiler_flags(MyLibrary)     # or openms_add_executable_compiler_flags()
#
# It includes, under the names the package gives them, the files OpenMS itself is built with:
#   OpenMSCompilerVersions.cmake  (cmake/min_compiler_versions.cmake) the minimum compiler
#       versions of OpenMS (OPENMS_MIN_GCC, OPENMS_MIN_CLANG, OPENMS_MIN_APPLECLANG,
#       OPENMS_MIN_MSVC_*, ...); stops configuration with a readable message on an older
#       compiler. OPENMS_MIN_CMAKE is the cmake_minimum_required() of the including project.
#   OpenMSAddressSanitizer.cmake  (cmake/AddressSanitizer.cmake) add_asan_to_target(), active
#       when the project sets ADDRESS_SANITIZER (Debug builds only)
#   OpenMSCompilerFlags.cmake     (cmake/compiler_flags.cmake) the options ENABLE_GCC_WERROR,
#       CXX_WARN_CONVERSION and MY_CXX_FLAGS, and openms_add_compiler_flags(),
#       openms_add_library_compiler_flags() and openms_add_executable_compiler_flags(),
#       which give a target the language standard, the warning flags and the
#       platform-specific flags of OpenMS
#------------------------------------------------------------------------------

## The included files keep the policies of the CMake versions OpenMS supports, whatever the
## cmake_minimum_required() of the including project: include() gives this file a policy
## scope of its own, the files it includes inherit it, and a function runs with the policies
## of its definition.
cmake_policy(VERSION 3.24...3.31)

include("${CMAKE_CURRENT_LIST_DIR}/OpenMSCompilerVersions.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/OpenMSAddressSanitizer.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/OpenMSCompilerFlags.cmake")
