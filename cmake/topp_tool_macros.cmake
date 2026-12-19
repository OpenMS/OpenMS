# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Timo Sachsenberg $
# $Authors: Timo Sachsenberg $
# --------------------------------------------------------------------------

# Declaration of TOPP tools, and generation and installation of the tool registry from
# those declarations.
#
# openms_topp_tool(<Name> <Category>) is the single place a TOPP tool is declared. It says
# both that the tool exists (so the build produces it) and which category TOPPAS groups it
# under (so ToolHandler can list it). The registry share/OpenMS/TOOLS/OpenMS.tsv
# (OpenMS-TOPP.tsv in a build against an installed library, see src/CMakeLists.txt) is written
# from these declarations by openms_write_tool_registry(), which is why there is no
# hand-maintained list to keep in step with the build: a tool that a build option does not
# build is not declared, so it is not registered either, and a tool cannot be built without
# being registered or registered without being built.
#
# The same macros register the TOPP tools of projects built against an installed OpenMS
# (OpenMS-TOPP-GUI, OpenMS-MetaProSIP, ...): the CMake package installs this file with the
# CLI layer (install component cmake_cli) as OpenMSToolMacros.cmake next to
# OpenMSConfig.cmake, which includes it when a project requests the component CLI:
#
#   find_package(OpenMS CONFIG REQUIRED COMPONENTS CLI)
#   openms_reset_topp_tools()
#   openms_topp_tool(MyTool "Utilities")              # for each tool, where it is built
#   openms_write_tool_registry("${PROJECT_BINARY_DIR}/share/OpenMS/TOOLS/MyProject.tsv")
#   openms_install_tool_registry("${PROJECT_BINARY_DIR}/share/OpenMS/TOOLS/MyProject.tsv"
#                                COMPONENT Applications)
#
# Installed into the prefix of OpenMS, the registry lands where OpenMS keeps its own
# (OPENMS_TOOL_REGISTRY_DESTINATION of the package, share/OpenMS/TOOLS unless OpenMS was
# configured with another INSTALL_SHARE_DIR): ToolHandler reads the first directory that holds
# a registry, so a registry anywhere else would not be read.
#
# ToolHandler reads every *.tsv in share/OpenMS/TOOLS, so each part of an installation
# registers its tools with a file of its own there. The file names are part of that
# contract, because files of the same name overwrite each other when installed into one
# prefix: OpenMS.tsv and OpenMS-TOPP.tsv belong to the OpenMS core, OpenMS-GUI.tsv to
# OpenMS-TOPP-GUI; any other project names its file after itself (e.g. MetaProSIP.tsv of
# OpenMS-MetaProSIP). A tool name may be registered only once across all files:
# ToolHandler refuses to start any tool otherwise.

## The functions keep the policies of the CMake versions OpenMS supports (e.g. if(IN_LIST)),
## whatever the cmake_minimum_required() of the project that includes this file: include()
## and find_package() give it a policy scope of its own, and a function runs with the
## policies of its definition.
cmake_policy(VERSION 3.24...3.31)

#------------------------------------------------------------------------------
# Forget the tools of an earlier configure of this build directory.
#
# The declarations accumulate in cache variables so that they survive the directory scopes
# they are made in (src/topp and its subdirectories).
# Cache variables also survive a reconfigure, so without this every configure would append
# the whole list again. Call it once per project, before the first openms_topp_tool().
function(openms_reset_topp_tools)
  set(TOPP_TOOLS "" CACHE INTERNAL "OpenMS' TOPP tools" FORCE)
  set(TOPP_TOOL_CATEGORIES "" CACHE INTERNAL "TOPPAS category of the entry of TOPP_TOOLS at the same index" FORCE)
endfunction()

#------------------------------------------------------------------------------
# openms_topp_tool(<Name> <Category>)
#
# @param Name     the tool, built from <Name>.cpp or from the subdirectory <Name>/
# @param Category the TOPPAS category, e.g. "Quantitation". Mirror the set of categories in
#                 doc/doxygen/public/TOPP.doxygen.
function(openms_topp_tool name category)
  if(ARGN)
    message(FATAL_ERROR "openms_topp_tool(${name}): unexpected arguments '${ARGN}'. Usage: openms_topp_tool(<Name> <Category>)")
  endif()
  if("${name}" STREQUAL "")
    message(FATAL_ERROR "openms_topp_tool(): the tool name may not be empty")
  endif()
  if("${category}" STREQUAL "")
    message(FATAL_ERROR "openms_topp_tool(${name}): a category is required; it is what TOPPAS groups the tool under")
  endif()
  if(name IN_LIST TOPP_TOOLS)
    message(FATAL_ERROR "openms_topp_tool(${name}): this tool is already declared. ToolHandler refuses to start any "
                        "tool when a name is registered twice, so the duplicate is rejected here instead.")
  endif()
  ## Some workflow systems read a slash in a category as a subcategory separator.
  if(category MATCHES "/")
    message(FATAL_ERROR "openms_topp_tool(${name}): the category '${category}' contains a '/', which some workflow "
                        "systems read as a subcategory separator. Use a plain category name.")
  endif()
  ## ';' would split the entry into two list elements and desynchronize it from TOPP_TOOLS.
  if(category MATCHES ";")
    message(FATAL_ERROR "openms_topp_tool(${name}): the category '${category}' contains a ';'.")
  endif()

  set(TOPP_TOOLS ${TOPP_TOOLS} "${name}"
      CACHE INTERNAL "OpenMS' TOPP tools" FORCE)
  set(TOPP_TOOL_CATEGORIES ${TOPP_TOOL_CATEGORIES} "${category}"
      CACHE INTERNAL "TOPPAS category of the entry of TOPP_TOOLS at the same index" FORCE)
endfunction()

#------------------------------------------------------------------------------
# openms_write_tool_registry(<out_file> [TOOLS <name>...])
#
# Write the registry of every tool declared so far. Call it once, after every
# add_subdirectory() that declares tools. <out_file> has to end in .tsv: ToolHandler reads
# nothing else.
#
# TOOLS restricts the file to the given declared tools, e.g. for a project whose tools go
# into different install components, each with a registry of its own.
#
# Without any tool to list, no file is written and a file an earlier configure of this build
# directory left behind is removed: a build of the libraries alone registers nothing.
#
# The format is the tab-separated one the rest of share/OpenMS uses for tabular data, read
# back by ToolHandler through CsvFile:
#
#   # comment
#   <tool name>\t<TOPPAS category>[\t<type>;<type>...]
#
# The third column is the list of '-type' sub-modes a tool offers and is omitted by tools
# that have none, which is all of them today.
function(openms_write_tool_registry out_file)
  cmake_parse_arguments(PARSE_ARGV 1 _registry "" "" "TOOLS")
  if(_registry_UNPARSED_ARGUMENTS)
    message(FATAL_ERROR "openms_write_tool_registry(${out_file}): unexpected arguments '${_registry_UNPARSED_ARGUMENTS}'. "
                        "Usage: openms_write_tool_registry(<out_file> [TOOLS <name>...])")
  endif()
  if(NOT out_file MATCHES "\\.tsv$")
    message(FATAL_ERROR "openms_write_tool_registry(${out_file}): the file name has to end in .tsv, the only files "
                        "ToolHandler reads")
  endif()
  list(LENGTH TOPP_TOOLS _tool_count)
  list(LENGTH TOPP_TOOL_CATEGORIES _category_count)
  if(NOT _tool_count EQUAL _category_count)
    message(FATAL_ERROR "The TOPP tool declarations are inconsistent: ${_tool_count} tools but ${_category_count} "
                        "categories. Both lists are only ever appended to by openms_topp_tool().")
  endif()

  set(_names ${TOPP_TOOLS})
  if(DEFINED _registry_TOOLS OR "TOOLS" IN_LIST _registry_KEYWORDS_MISSING_VALUES)
    set(_names ${_registry_TOOLS})
    set(_listed)
    foreach(_name IN LISTS _names)
      if(NOT _name IN_LIST TOPP_TOOLS)
        message(FATAL_ERROR "openms_write_tool_registry(${out_file}): '${_name}' is not a declared tool. Declare it "
                            "with openms_topp_tool() first.")
      endif()
      if(_name IN_LIST _listed)
        message(FATAL_ERROR "openms_write_tool_registry(${out_file}): TOOLS lists '${_name}' twice. ToolHandler "
                            "refuses to start any tool when a name is registered twice.")
      endif()
      list(APPEND _listed "${_name}")
    endforeach()
  endif()
  list(LENGTH _names _tool_count)
  if(_tool_count EQUAL 0)
    file(REMOVE "${out_file}")
    message(STATUS "TOPP tool registry: no tools, ${out_file} not written")
    return()
  endif()
  ## Ordered by tool name, so a reconfigure that declares the same tools produces a
  ## byte-identical file. Sorting the names themselves rather than "name<sep>category" pairs:
  ## any separator sorts somewhere among the letters and would order 'FooBar' before 'Foo'.
  list(SORT _names CASE INSENSITIVE)

  set(_content
"# GENERATED FILE, do not edit and do not commit.
#
# A TOPP tool registry: what ToolHandler lists, and the category TOPPAS groups each tool
# under. Written by openms_write_tool_registry() (the TOPP tool macros of OpenMS) from the
# openms_topp_tool() declarations of the project that builds these tools. To add a tool,
# declare it there; it is built and registered by that one declaration.
#
# A tool describes itself (parameters, formats, documentation) through its own binary, via
# -write_ctd, so the registry carries nothing but the name and the category. Every part of
# an installation (the OpenMS core, OpenMS-TOPP-GUI, other add-ons) installs a registry file
# of its own into share/OpenMS/TOOLS; a name may be registered only once across all of them.
#
# <tool name>\t<TOPPAS category>
")
  foreach(_name IN LISTS _names)
    ## openms_topp_tool() rejects a duplicate name, so this finds the one declaration.
    list(FIND TOPP_TOOLS "${_name}" _index)
    list(GET TOPP_TOOL_CATEGORIES ${_index} _category)
    string(APPEND _content "${_name}\t${_category}\n")
  endforeach()

  ## Only rewrite on a real change, so a reconfigure does not restamp the file.
  set(_previous "")
  if(EXISTS "${out_file}")
    file(READ "${out_file}" _previous)
  endif()
  if(NOT _previous STREQUAL _content)
    file(WRITE "${out_file}" "${_content}")
  endif()
  message(STATUS "TOPP tool registry: ${_tool_count} tools -> ${out_file}")
endfunction()

#------------------------------------------------------------------------------
# openms_install_tool_registry(<file> COMPONENT <component> [DESTINATION <dir>])
#
# Install a registry written by openms_write_tool_registry() with the install component
# <component> (the one that installs the tools it lists) into the directory of the registries
# of the installation prefix, next to those of the other parts of the installation: <dir>,
# else OPENMS_TOOL_REGISTRY_DESTINATION (set by the OpenMS CMake package: where that OpenMS
# installation keeps its registry, relative to its prefix unless OpenMS was configured with an
# absolute INSTALL_SHARE_DIR), else share/OpenMS/TOOLS. Call it after
# openms_write_tool_registry(); when that wrote no file (no tools declared), nothing is
# installed.
function(openms_install_tool_registry file)
  cmake_parse_arguments(PARSE_ARGV 1 _registry "" "COMPONENT;DESTINATION" "")
  if(_registry_UNPARSED_ARGUMENTS OR NOT _registry_COMPONENT)
    message(FATAL_ERROR "openms_install_tool_registry(${file}): Usage: "
                        "openms_install_tool_registry(<file> COMPONENT <component> [DESTINATION <dir>])")
  endif()
  if(NOT _registry_DESTINATION)
    if(OPENMS_TOOL_REGISTRY_DESTINATION)
      set(_registry_DESTINATION "${OPENMS_TOOL_REGISTRY_DESTINATION}")
    else()
      set(_registry_DESTINATION share/OpenMS/TOOLS)
    endif()
  endif()
  if(NOT EXISTS "${file}")
    return()
  endif()
  install(FILES "${file}"
    DESTINATION "${_registry_DESTINATION}"
    COMPONENT ${_registry_COMPONENT}
    PERMISSIONS OWNER_WRITE OWNER_READ GROUP_READ WORLD_READ
  )
endfunction()
