# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Timo Sachsenberg $
# $Authors: Timo Sachsenberg $
# --------------------------------------------------------------------------

## Run with 'cmake -P'. Matches the minimum the project requires.
cmake_minimum_required(VERSION 3.24 FATAL_ERROR)

### Installs the stub OpenMS (component share: its OpenMS.tsv) and a probe configured against it
### (component probe_registry: Probe.tsv, installed by openms_install_tool_registry() with its
### default destination) into one prefix, and checks that both registries are in the same
### directory, <SHARE_DIR>/TOOLS: ToolHandler reads only the first directory that holds a
### registry, so a project's registry anywhere else would not be read.
###
### Arguments:
###   STUB_BUILD   the build tree of the stub (src/tests/package_layers)
###   PROBE_BUILD  the build tree of a probe configured against it with the component CLI
###   PREFIX       the scratch installation prefix (emptied first)
###   SHARE_DIR    the INSTALL_SHARE_DIR the stub was configured with

foreach(_required STUB_BUILD PROBE_BUILD PREFIX SHARE_DIR)
  if(NOT DEFINED ${_required})
    message(FATAL_ERROR "registries_together.cmake: -D${_required}= is required")
  endif()
endforeach()

file(REMOVE_RECURSE "${PREFIX}")
foreach(_install IN ITEMS "${STUB_BUILD};share" "${PROBE_BUILD};probe_registry")
  list(GET _install 0 _build)
  list(GET _install 1 _component)
  execute_process(COMMAND "${CMAKE_COMMAND}" --install "${_build}" --prefix "${PREFIX}" --component ${_component}
                  RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "installing the component ${_component} of ${_build} failed")
  endif()
endforeach()

file(GLOB_RECURSE _registries RELATIVE "${PREFIX}" "${PREFIX}/*.tsv")
list(SORT _registries)
set(_expected "${SHARE_DIR}/TOOLS/OpenMS.tsv" "${SHARE_DIR}/TOOLS/Probe.tsv")
if(NOT _registries STREQUAL _expected)
  message(FATAL_ERROR "the registries of OpenMS and of the project built against it are not installed together: "
                      "${PREFIX} holds [${_registries}], expected [${_expected}]")
endif()
message(STATUS "Both registries are installed into ${SHARE_DIR}/TOOLS")
