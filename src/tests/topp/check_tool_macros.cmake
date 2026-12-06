# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Timo Sachsenberg $
# $Authors: Timo Sachsenberg $
# --------------------------------------------------------------------------

## Run with 'cmake -P'. Matches the minimum the project requires.
cmake_minimum_required(VERSION 3.24 FATAL_ERROR)

### The TOPP tool macros (cmake/topp_tool_macros.cmake) on their own: what they write, and
### what they refuse. Projects built against an installed OpenMS use them through the CMake
### package (OpenMSToolMacros.cmake), so their behaviour is part of its contract.
###
### Arguments:
###   MACROS    the macros file
###   WORK_DIR  a scratch directory (emptied first)

foreach(_required MACROS WORK_DIR)
  if(NOT DEFINED ${_required})
    message(FATAL_ERROR "check_tool_macros.cmake: -D${_required}= is required")
  endif()
endforeach()
include("${MACROS}")
file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")

set(_failures)
function(expect_entries file)
  file(STRINGS "${file}" _entries REGEX "^[^#]")
  string(REPLACE ";" "\\;" _expected "${ARGN}")
  if(NOT "${_entries}" STREQUAL "${ARGN}")
    string(REPLACE "\t" "<TAB>" _entries "${_entries}")
    string(REPLACE "\t" "<TAB>" _expected "${ARGN}")
    set(_failures ${_failures} "${file}: expected the entries [${_expected}], found [${_entries}]" PARENT_SCOPE)
  endif()
endfunction()

## A snippet run in a cmake -P of its own after the macros are included: has to fail with a
## message matching <regex>.
set(_case 0)
function(expect_failure regex snippet)
  math(EXPR _n "${_case} + 1")
  set(_case ${_n} PARENT_SCOPE)
  set(_script "${WORK_DIR}/case${_n}.cmake")
  file(WRITE "${_script}" "include(\"${MACROS}\")\nset(WORK_DIR \"${WORK_DIR}\")\n${snippet}\n")
  execute_process(COMMAND "${CMAKE_COMMAND}" -P "${_script}" RESULT_VARIABLE _rc
                  OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
  string(REGEX REPLACE "[ \n]+" " " _err "${_err}")
  if(_rc EQUAL 0)
    set(_failures ${_failures} "accepted (expected a failure matching '${regex}'): ${snippet}" PARENT_SCOPE)
  elseif(NOT _err MATCHES "${regex}")
    set(_failures ${_failures} "failed without a message matching '${regex}': ${snippet}\n    ${_err}" PARENT_SCOPE)
  endif()
endfunction()

#------------------------------------------------------------------------------
# what they write
openms_reset_topp_tools()
openms_topp_tool(beta "Category B")
openms_topp_tool(Alpha "Category A")
openms_topp_tool(AlphaBeta "Category C")

## every declared tool, ordered by name regardless of case and of the declaration order
set(_all "${WORK_DIR}/all.tsv")
openms_write_tool_registry("${_all}")
expect_entries("${_all}" "Alpha\tCategory A" "AlphaBeta\tCategory C" "beta\tCategory B")
file(READ "${_all}" _content)
if(NOT _content MATCHES "^# GENERATED FILE")
  list(APPEND _failures "${_all} does not start with the generated-file header")
endif()

## a subset, in the same order
set(_subset "${WORK_DIR}/subset.tsv")
openms_write_tool_registry("${_subset}" TOOLS beta Alpha)
expect_entries("${_subset}" "Alpha\tCategory A" "beta\tCategory B")

## an empty subset or no declared tools: no file, and the file of an earlier run is removed
openms_write_tool_registry("${_subset}" TOOLS)
if(EXISTS "${_subset}")
  list(APPEND _failures "TOOLS without names left ${_subset} behind")
endif()
openms_reset_topp_tools()
openms_write_tool_registry("${_all}")
if(EXISTS "${_all}")
  list(APPEND _failures "a registry without declared tools left ${_all} behind")
endif()

## a reconfigure that declares the same tools does not rewrite the file
openms_topp_tool(Gamma "Category G")
openms_write_tool_registry("${_all}")
file(TIMESTAMP "${_all}" _before "%s")
execute_process(COMMAND "${CMAKE_COMMAND}" -E sleep 1.1)
openms_write_tool_registry("${_all}")
file(TIMESTAMP "${_all}" _after "%s")
if(NOT _before STREQUAL _after)
  list(APPEND _failures "writing the same registry again restamped ${_all}")
endif()

#------------------------------------------------------------------------------
# what they refuse
expect_failure("already declared"
  "openms_topp_tool(A \"X\")\nopenms_topp_tool(A \"Y\")")
expect_failure("a category is required"
  "openms_topp_tool(A \"\")")
expect_failure("contains a '/'"
  "openms_topp_tool(A \"X/Y\")")
expect_failure("unexpected arguments"
  "openms_topp_tool(A \"X\" extra)")
expect_failure("'B' is not a declared tool"
  "openms_reset_topp_tools()\nopenms_topp_tool(A \"X\")\nopenms_write_tool_registry(\"\${WORK_DIR}/r.tsv\" TOOLS A B)")
expect_failure("TOOLS lists 'A' twice"
  "openms_reset_topp_tools()\nopenms_topp_tool(A \"X\")\nopenms_write_tool_registry(\"\${WORK_DIR}/r.tsv\" TOOLS A A)")
expect_failure("has to end in \\.tsv"
  "openms_reset_topp_tools()\nopenms_topp_tool(A \"X\")\nopenms_write_tool_registry(\"\${WORK_DIR}/r.txt\")")
expect_failure("unexpected arguments"
  "openms_write_tool_registry(\"\${WORK_DIR}/r.tsv\" A)")
expect_failure("Usage: openms_install_tool_registry"
  "openms_install_tool_registry(\"\${WORK_DIR}/r.tsv\")")
expect_failure("Usage: openms_install_tool_registry"
  "openms_install_tool_registry(\"\${WORK_DIR}/r.tsv\" COMPONENT c extra)")

if(_failures)
  string(JOIN "\n  " _list ${_failures})
  message(FATAL_ERROR "The TOPP tool macros misbehave:\n  ${_list}")
endif()
message(STATUS "The TOPP tool macros write what they should and refuse what they should (${_case} refusals checked).")
