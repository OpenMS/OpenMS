# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Timo Sachsenberg $
# $Authors: Timo Sachsenberg $
# --------------------------------------------------------------------------

project("OpenMS_CLI")

#------------------------------------------------------------------------------
# The TOPP tool framework (TOPPBase, ToolHandler, ParameterInformation,
# SearchEngineBase, TOPPExternalToolBase, MapAlignerBase, OpenSwathBase) as its own
# shared library. It links libOpenMS publicly and nothing in libOpenMS links back,
# so the scientific library's exported interface stays free of the command-line
# framework. TOPP tools, the GUI library and the documentation programs link
# OpenMS_CLI in-tree and OpenMS::OpenMS_CLI from an installed package.
#
# The include paths are unchanged: the headers stay under OpenMS/APPLICATIONS/.
# The export macro is OPENMS_CLI_DLLAPI from the generated
# OpenMS/APPLICATIONS/OpenMS_CLIConfig.h.
#
# The library is the CLI layer of the installed package (export set
# OpenMSCLITargets, install components library_cli and cmake_cli, headers in
# OpenMS_CLI_headers), so an installation can stop at the core layer: the
# pyOpenMS wheels and bioconda's libopenms build against libOpenMS alone.

include(${PROJECT_SOURCE_DIR}/includes.cmake)

openms_add_library(TARGET_NAME OpenMS_CLI
                   SOURCE_FILES ${OpenMS_CLI_sources}
                   HEADER_FILES ${OpenMS_CLI_sources_h}
                   BASE_DIRS ${PROJECT_SOURCE_DIR}/include
                             ${PROJECT_BINARY_DIR}/include
                   LINK_LIBRARIES OpenMS
                   PRIVATE_LINK_LIBRARIES ${CMAKE_DL_LIBS} # dlsym() in TOPPBase.cpp
                                          $<$<PLATFORM_ID:Windows>:shell32> # CommandLineToArgvW() in TOPPBase.cpp
                   DLL_EXPORT_PATH "OpenMS/APPLICATIONS/"
                   EXPORT_SET ${OPENMS_CLI_EXPORT_SET})

if (MSVC)
  ## same strictness as libOpenMS: unused parameters and locals are errors
  target_compile_options(OpenMS_CLI PRIVATE "/we4100" "/we4189")
endif()

if (WIN32)
  ## Every executable that links OpenMS_CLI (the TOPP tools, also when built against an installed
  ## OpenMS, and the GUI tools) embeds this application manifest, which makes UTF-8 the process code
  ## page, so that file names with characters outside the ANSI code page survive the command line and
  ## the narrow-string Windows APIs of OpenMS and its dependencies (issue #11043), and opts in to
  ## paths longer than MAX_PATH (260 characters) where the system enables them (LongPathsEnabled).
  ## The class tests of libOpenMS do not link OpenMS_CLI and run without it, so that they check that
  ## libOpenMS itself handles such file names (as it must in pyOpenMS and other programs that load it).
  set(_openms_utf8_manifest "${OPENMS_HOST_DIRECTORY}/cmake/Windows/OpenMS_UTF8.manifest")
  target_sources(OpenMS_CLI INTERFACE
                 "$<BUILD_INTERFACE:${_openms_utf8_manifest}>"
                 "$<INSTALL_INTERFACE:$<INSTALL_PREFIX>/${INSTALL_CMAKE_DIR}/OpenMS_UTF8.manifest>")
  install(FILES "${_openms_utf8_manifest}"
          DESTINATION "${INSTALL_CMAKE_DIR}"
          COMPONENT "${${OPENMS_CLI_EXPORT_SET}_CMAKE_COMPONENT}")
  unset(_openms_utf8_manifest)
endif()

openms_doc_path("${PROJECT_SOURCE_DIR}/include")
