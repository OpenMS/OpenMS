# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
#
# --------------------------------------------------------------------------
# $Maintainer: Timo Sachsenberg $
# $Authors: Timo Sachsenberg $
# --------------------------------------------------------------------------

project("OpenMSTestFramework")
cmake_minimum_required(VERSION 3.24 FATAL_ERROR)

#------------------------------------------------------------------------------
# The class-test framework (ClassTest.h macros, FuzzyStringComparator,
# MacrosTest.h) as its own STATIC library: standard-library only, no libOpenMS
# headers or symbols, so the tests of every OpenMS library (incl. ones that do
# not link libOpenMS, like OpenSwathAlgo) can use it. Library-specific behavior is
# registered on top of it by support/OpenMSTestSupport.cpp, which does use libOpenMS and
# is therefore not part of this library: in-tree it is the OpenMSTestSupport target of
# src/tests/class_tests, for the package the interface target below, which exists only
# where libOpenMS does. This directory has to stay configurable on its own, which
# src/tests/header_sets builds it to prove.

set(OpenMSTestFramework_sources
  source/CONCEPT/ClassTest.cpp
  source/CONCEPT/FuzzyStringComparator.cpp
)

set(OpenMSTestFramework_sources_h
  include/OpenMS/CONCEPT/ClassTest.h
  include/OpenMS/CONCEPT/ClassTestUtils.h
  include/OpenMS/CONCEPT/FuzzyStringComparator.h
  include/OpenMS/CONCEPT/MacrosTest.h
)

source_group("Source Files\\CONCEPT" FILES ${OpenMSTestFramework_sources})
source_group("Header Files\\OpenMS\\CONCEPT" FILES ${OpenMSTestFramework_sources_h})

add_library(OpenMSTestFramework STATIC ${OpenMSTestFramework_sources})
target_sources(OpenMSTestFramework PUBLIC FILE_SET HEADERS
  BASE_DIRS "${PROJECT_SOURCE_DIR}/include"
  FILES ${OpenMSTestFramework_sources_h})
openms_validate_public_headers(${OpenMSTestFramework_sources_h})
if(OPENMS_VERIFY_INTERFACE_HEADER_SETS)
  set_target_properties(OpenMSTestFramework PROPERTIES VERIFY_INTERFACE_HEADER_SETS ON)
endif()

target_compile_features(OpenMSTestFramework PUBLIC cxx_std_23)

openms_add_library_compiler_flags(OpenMSTestFramework)

#------------------------------------------------------------------------------
# Installation: the test layer of the CMake package (cmake/install_macros.cmake),
# export set OpenMSTestFrameworkTargets, so a project built against an installed
# OpenMS writes its class tests the way OpenMS does:
#   find_package(OpenMS CONFIG REQUIRED COMPONENTS TestFramework)
#   target_link_libraries(MyClass_test OpenMS::OpenMSTestSupport)
# The archive is in the install component OpenMSTestFramework, the headers in
# OpenMSTestFramework_headers, the target file in cmake_testframework. A full
# installation of a build without a PACKAGE_TYPE includes them; the installers do not,
# the SDK does (openms_testframework_install_args()). The target file is a component
# of its own, so an installation of the core or CLI layer alone -- e.g. the one the
# pyOpenMS wheels are built against, which installs component-wise -- carries no file
# naming an archive it lacks. Headers keep their historic include/OpenMS/CONCEPT/
# location, so the includes of the class tests resolve unchanged.
openms_testframework_install_args(_testframework_install_args)
install(TARGETS OpenMSTestFramework
        EXPORT ${OPENMS_TESTFRAMEWORK_EXPORT_SET}
        ARCHIVE DESTINATION ${INSTALL_LIB_DIR} COMPONENT OpenMSTestFramework
        ${_testframework_install_args}
        FILE_SET HEADERS DESTINATION ${INSTALL_INCLUDE_DIR} COMPONENT OpenMSTestFramework_headers
        ${_testframework_install_args})
openms_register_export_target(OpenMSTestFramework ${OPENMS_TESTFRAMEWORK_EXPORT_SET})

#------------------------------------------------------------------------------
# OpenMS::OpenMSTestSupport: the libOpenMS half of the class-test setup
# (support/OpenMSTestSupport.cpp: a fixed UniqueIdGenerator seed and an OpenMS exception
# translator, registered at static init) for projects built against the package. Only
# where libOpenMS is a target of this build: this directory itself stays configurable
# without it (src/tests/header_sets builds it on its own to prove that), and a build
# against an installed OpenMS library exports no package.
#
# An INTERFACE target whose INTERFACE_SOURCES is the installed source file, so every test
# executable that links it compiles the translation unit itself. That is the exported
# form of what the OBJECT library OpenMSTestSupport of src/tests/class_tests does in-tree:
# the file exports no name anyone references, so from a static archive the linker would
# drop it and the seed would silently never be set. Compiling it in the consumer also
# gives it the consumer's flags, so NDEBUG and with it OPENMS_ASSERTIONS agree with the
# test code it is linked to (see src/tests/class_tests/CMakeLists.txt on why that has to
# hold). Link it into executables only: a library that links it would carry the static
# initializer once more into every executable that links both.
if(TARGET OpenMS AND NOT OPENMS_USE_INSTALLED_LIBRARY)
  set(_testsupport_source support/OpenMSTestSupport.cpp)
  ## next to the headers it includes, in their component
  set(_testsupport_destination ${INSTALL_INCLUDE_DIR}/OpenMS/CONCEPT)
  add_library(OpenMSTestSupportInterface INTERFACE)
  set_target_properties(OpenMSTestSupportInterface PROPERTIES EXPORT_NAME OpenMSTestSupport)
  target_sources(OpenMSTestSupportInterface INTERFACE
    "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/${_testsupport_source}>"
    "$<INSTALL_INTERFACE:${_testsupport_destination}/OpenMSTestSupport.cpp>")
  target_link_libraries(OpenMSTestSupportInterface INTERFACE OpenMSTestFramework OpenMS)
  install(TARGETS OpenMSTestSupportInterface EXPORT ${OPENMS_TESTFRAMEWORK_EXPORT_SET})
  install(FILES ${_testsupport_source}
          DESTINATION ${_testsupport_destination}
          COMPONENT OpenMSTestFramework_headers
          ${_testframework_install_args})
  openms_register_export_target(OpenMSTestSupportInterface ${OPENMS_TESTFRAMEWORK_EXPORT_SET})
endif()

openms_doc_path("${PROJECT_SOURCE_DIR}/include")
