# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
# 
# --------------------------------------------------------------------------
# $Maintainer: Stephan Aiche $
# $Authors: Stephan Aiche $
# --------------------------------------------------------------------------


include(CMakePackageConfigHelpers)

# a collection of wrapper for export functions that allows easier usage
# througout the OpenMS build system
#
# The export sets (core, CLI, test; see cmake/install_macros.cmake) each get one
# target file, <set>.cmake, in the build tree and in the installation.
# OpenMSConfig.cmake includes the core file and then the files of the layers
# that are present.
set(_OPENMS_EXPORT_FILE "${OPENMS_EXPORT_SET}.cmake")
set(_OPENMS_CLI_EXPORT_FILE "${OPENMS_CLI_EXPORT_SET}.cmake")
set(_OPENMS_TESTFRAMEWORK_EXPORT_FILE "${OPENMS_TESTFRAMEWORK_EXPORT_SET}.cmake")
# The TOPP tool macros (cmake/topp_tool_macros.cmake) under the name the package gives
# them: part of the CLI layer, so OpenMSConfig.cmake finds them next to its target file.
set(_OPENMS_TOOL_MACROS_FILE "OpenMSToolMacros.cmake")
# The build settings of OpenMS (compiler minimums, compiler flags, AddressSanitizer), for
# projects built against the package that compile the way OpenMS does: part of the core
# layer. OpenMSBuildSettings.cmake includes the others under the names given here
# (<file in cmake/>=<name in the package>).
set(_OPENMS_BUILD_SETTINGS_FILE "OpenMSBuildSettings.cmake")
set(_OPENMS_BUILD_SETTINGS_FILES
  "OpenMSBuildSettings.cmake=${_OPENMS_BUILD_SETTINGS_FILE}"
  "min_compiler_versions.cmake=OpenMSCompilerVersions.cmake"
  "AddressSanitizer.cmake=OpenMSAddressSanitizer.cmake"
  "compiler_flags.cmake=OpenMSCompilerFlags.cmake"
)

# clear the lists before we refill them (one list of targets per export set)
foreach(_export_set IN LISTS OPENMS_EXPORT_SETS)
  set(_OPENMS_EXPORT_TARGETS_${_export_set} "" CACHE INTERNAL "Targets exported in ${_export_set}.")
endforeach()

# openms_register_export_target(<target> [<export set>])
# Records that the export set (the core set OpenMSTargets when omitted) has
# targets. What a set contains is install_library()'s association through
# install(TARGETS ... EXPORT <set>), which export(EXPORT) below reuses; this
# list only says which sets exist, since exporting an empty or unknown set is
# an error.
macro(openms_register_export_target target_name)
  set(_export_set ${ARGN})
  if("${_export_set}" STREQUAL "")
    set(_export_set ${OPENMS_EXPORT_SET})
  endif()
  if(NOT "${_export_set}" IN_LIST OPENMS_EXPORT_SETS)
    message(FATAL_ERROR "openms_register_export_target(${target_name}): unknown export set '${_export_set}' (known: ${OPENMS_EXPORT_SETS})")
  endif()
  set(_OPENMS_EXPORT_TARGETS_${_export_set} ${_OPENMS_EXPORT_TARGETS_${_export_set}} ${target_name}
    CACHE INTERNAL "Targets exported in ${_export_set}.")
  unset(_export_set)
endmacro()

macro(openms_export_targets )

  # configure OpenMSConfig.cmake
  configure_package_config_file(
    "${OPENMS_HOST_DIRECTORY}/cmake/OpenMSConfig.cmake.in"
    "${PROJECT_BINARY_DIR}/OpenMSConfig.cmake"
    INSTALL_DESTINATION ${INSTALL_CMAKE_DIR}
    PATH_VARS INSTALL_SHARE_DIR INSTALL_LIB_DIR INSTALL_DOC_DIR INSTALL_BIN_DIR INSTALL_INCLUDE_DIR
  )

  # write OpenMSConfigVersion.cmake
  write_basic_package_version_file(
    "${PROJECT_BINARY_DIR}/OpenMSConfigVersion.cmake"
    VERSION ${OPENMS_PACKAGE_VERSION}
    COMPATIBILITY SameMinorVersion
  )

  # create the corresponding target files for the build tree, one per export
  # set that has targets, with the same OpenMS:: namespace as the installed
  # export (install_export_targets), so a project configured against the build
  # tree sees the same target names. export(EXPORT) exports exactly the targets
  # of the installation export set, so the build tree describes the same layers
  # as an installation. A target of one set refers to targets of another set
  # through that set's file, which CMake resolves across the export() calls of
  # this project. A set without targets must not leave the file of an earlier
  # configuration of this build directory behind: OpenMSConfig.cmake takes the presence of a layer's
  # file as the layer being available.
  foreach(_export_set IN LISTS OPENMS_EXPORT_SETS)
    if(_OPENMS_EXPORT_TARGETS_${_export_set})
      export(EXPORT ${_export_set}
             NAMESPACE OpenMS::
             FILE ${OPENMS_HOST_BINARY_DIRECTORY}/${_export_set}.cmake)
    else()
      file(REMOVE "${OPENMS_HOST_BINARY_DIRECTORY}/${_export_set}.cmake")
    endif()
  endforeach()

  # The TOPP tool macros, with which projects built against this package declare and
  # register their TOPP tools (cmake/topp_tool_macros.cmake): a part of the CLI layer, so
  # next to its target file in the build tree and installed with it (component cmake_cli).
  # Without the CLI layer the copy of an earlier configuration is removed, like its target
  # file.
  if(_OPENMS_EXPORT_TARGETS_${OPENMS_CLI_EXPORT_SET})
    configure_file("${OPENMS_HOST_DIRECTORY}/cmake/topp_tool_macros.cmake"
                   "${OPENMS_HOST_BINARY_DIRECTORY}/${_OPENMS_TOOL_MACROS_FILE}" COPYONLY)
    install(FILES "${OPENMS_HOST_DIRECTORY}/cmake/topp_tool_macros.cmake"
            DESTINATION ${INSTALL_CMAKE_DIR}
            RENAME ${_OPENMS_TOOL_MACROS_FILE}
            COMPONENT ${${OPENMS_CLI_EXPORT_SET}_CMAKE_COMPONENT})
  else()
    file(REMOVE "${OPENMS_HOST_BINARY_DIRECTORY}/${_OPENMS_TOOL_MACROS_FILE}")
  endif()

  # The build settings (cmake/OpenMSBuildSettings.cmake and the files it includes): a part of
  # the core layer, so next to its target file in the build tree and installed with it
  # (component cmake).
  foreach(_build_settings_file IN LISTS _OPENMS_BUILD_SETTINGS_FILES)
    string(REPLACE "=" ";" _build_settings_file "${_build_settings_file}")
    list(GET _build_settings_file 0 _source)
    list(GET _build_settings_file 1 _name)
    configure_file("${OPENMS_HOST_DIRECTORY}/cmake/${_source}"
                   "${OPENMS_HOST_BINARY_DIRECTORY}/${_name}" COPYONLY)
    install(FILES "${OPENMS_HOST_DIRECTORY}/cmake/${_source}"
            DESTINATION ${INSTALL_CMAKE_DIR}
            RENAME ${_name}
            COMPONENT ${${OPENMS_EXPORT_SET}_CMAKE_COMPONENT})
  endforeach()
  unset(_build_settings_file)
  unset(_source)
  unset(_name)

  # install the generated config file
  install_file(${PROJECT_BINARY_DIR}/OpenMSConfig.cmake
               ${INSTALL_CMAKE_DIR}
               cmake)

  # .. and ConfigVersion.cmake
  install_file(${PROJECT_BINARY_DIR}/OpenMSConfigVersion.cmake
               ${INSTALL_CMAKE_DIR}
               cmake)

  # No export(PACKAGE OpenMS): with cmake_minimum_required(VERSION 3.24) policy
  # CMP0090 makes it a no-op, and consumers select an installation explicitly
  # through OpenMS_DIR or CMAKE_PREFIX_PATH rather than via the user package registry.
endmacro()
