cmake_minimum_required(VERSION 3.24 FATAL_ERROR)

### example CMakeLists.txt to develop programs using OpenMS
project("OpenMS_ExternalCodeTest")

include(CTest)

message("Received CMAKE_PREFIX_PATH: ${CMAKE_PREFIX_PATH}")

## list all your executables here (a corresponding .cpp file should exist, e.g. TestExternalCode.cpp)
set(my_executables
	TestExternalCode
)

## list all classes here, which are required by your executables
## (all these classes will be linked into a library)
set(my_sources
	ExampleLibraryFile.cpp
)

## Find the OpenMS package. It provides the imported targets OpenMS::OpenMS and
## OpenMS::OpenSwathAlgo, OpenMS::OpenMS_CLI when the installation includes the TOPP
## tool framework (OpenMS_CLI_FOUND; a TOPP-style tool requests COMPONENTS CLI) and,
## with COMPONENTS GUI, OpenMS::OpenMS_GUI of the GUI layer (OpenMS-TOPP-GUI) when that
## is installed into the same prefix; its OpenMSGUI package also finds the Qt6 modules.
## COMPONENTS TestFramework provides the class-test framework of OpenMS for the class
## tests of this project (OpenMS::OpenMSTestSupport, OpenMS::OpenMSTestFramework).
## Select an installation with -DOpenMS_DIR=<prefix>/lib/cmake/OpenMS
## (<prefix>/CMake on Windows) or by adding <prefix> to CMAKE_PREFIX_PATH.
find_package(OpenMS CONFIG REQUIRED COMPONENTS CLI TestFramework OPTIONAL_COMPONENTS GUI)
message(STATUS "Found OpenMS ${OpenMS_VERSION} at ${OpenMS_DIR}")

#------------------------------------------------------------------------------
## Package contract. This project doubles as the installed-consumer test of the
## OpenMS build (OPENMS_TEST_INSTALLED_CONSUMER) for the full development
## installation (core_only/ covers a core-only one), so it checks what the package
## promises before using it. A plain consumer project does not need this block.

## the CLI layer and the class-test framework of the full installation were found ...
if(NOT OpenMS_CLI_FOUND)
  message(FATAL_ERROR "OpenMSConfig.cmake found the required CLI component without setting OpenMS_CLI_FOUND")
endif()
if(NOT OpenMS_TestFramework_FOUND)
  message(FATAL_ERROR "OpenMSConfig.cmake found the required TestFramework component without setting OpenMS_TestFramework_FOUND")
endif()
## ... the libraries are namespaced imported targets ...
foreach(_target IN ITEMS OpenMS::OpenMS OpenMS::OpenSwathAlgo OpenMS::OpenMS_CLI
                         OpenMS::OpenMSTestFramework OpenMS::OpenMSTestSupport)
  if(NOT TARGET ${_target})
    message(FATAL_ERROR "OpenMSConfig.cmake did not provide the target ${_target}")
  endif()
  get_target_property(_imported ${_target} IMPORTED)
  if(NOT _imported)
    message(FATAL_ERROR "${_target} is not an imported target")
  endif()
endforeach()
## ... the class-test framework exists under the OpenMS:: namespace only, and the test
## setup is compiled from the installed source into each test, not taken from an archive
## (from which the linker would drop it: it exports no name anyone references) ...
foreach(_leaked IN ITEMS OpenMSTestFramework OpenMSTestSupport)
  if(TARGET ${_leaked})
    message(FATAL_ERROR "OpenMSConfig.cmake leaked the un-namespaced test-framework target ${_leaked}")
  endif()
endforeach()
get_target_property(_support_type OpenMS::OpenMSTestSupport TYPE)
get_target_property(_support_sources OpenMS::OpenMSTestSupport INTERFACE_SOURCES)
if(NOT _support_type STREQUAL "INTERFACE_LIBRARY" OR NOT _support_sources MATCHES "OpenMSTestSupport\\.cpp$")
  message(FATAL_ERROR "OpenMS::OpenMSTestSupport is not an interface target compiling the test setup "
                      "(TYPE ${_support_type}, INTERFACE_SOURCES ${_support_sources})")
endif()
foreach(_source IN LISTS _support_sources)
  if(NOT EXISTS "${_source}")
    message(FATAL_ERROR "OpenMS::OpenMSTestSupport names the source ${_source}, which the installation lacks")
  endif()
endforeach()
## ... the un-namespaced names of earlier releases remain as aliases ...
foreach(_alias IN ITEMS OpenMS OpenSwathAlgo OpenMS_CLI)
  if(NOT TARGET ${_alias})
    message(FATAL_ERROR "OpenMSConfig.cmake did not provide the compatibility alias ${_alias}")
  endif()
endforeach()
## ... and the bundled third-party libraries exist under the OpenMS:: namespace only
foreach(_leaked IN ITEMS IsoSpec Evergreen eol-bspline opentims_cpp openms_thermo_bridge)
  if(TARGET ${_leaked})
    message(FATAL_ERROR "OpenMSConfig.cmake leaked the un-namespaced third-party target ${_leaked}")
  endif()
endforeach()

## Qt6 is not part of the core library's link interface: a consumer that wants Qt finds
## and links it itself
get_target_property(_core_interface OpenMS::OpenMS INTERFACE_LINK_LIBRARIES)
if(_core_interface MATCHES "Qt6::")
  message(FATAL_ERROR "OpenMS::OpenMS leaks Qt6 into its link interface: ${_core_interface}")
endif()
## ... and neither is Eigen, for a shared installation: no installed header includes it,
## and CMake omits the PRIVATE dependencies of a SHARED library from the export, so a
## consumer never has to resolve Eigen3::Eigen. A STATIC installation legitimately keeps
## it as $<LINK_ONLY:Eigen3::Eigen>, so ask the imported target how it was built rather
## than trusting a recorded flag -- TYPE is what CMake itself reports, and it is also how
## a consuming project should answer this question. TestExternalCode_noeigen_configure
## configures this project with Eigen made unfindable, which is the other half of the check.
get_target_property(_core_type OpenMS::OpenMS TYPE)
if(_core_type STREQUAL "SHARED_LIBRARY" AND _core_interface MATCHES "Eigen")
  message(FATAL_ERROR "OpenMS::OpenMS leaks Eigen into its link interface: ${_core_interface}")
endif()
## ... and not through the include directories either. The link interface is not the only
## way Eigen can reach a consumer: a soft lookup reinstated in OpenMSConfig.cmake could
## append Eigen's include directories to the imported target, which leaves the link
## interface clean and still hands everyone a path <Eigen/Core> resolves from. Combined
## with an installed header including Eigen that compiles here and breaks for anyone
## without Eigen installed. Asked functionally rather than by matching path names, so a
## build directory that happens to contain "eigen" does not trip it.
## The package reports its header locations through a CMake file set, whose base
## directories reach INTERFACE_INCLUDE_DIRECTORIES as $<BUILD_INTERFACE:...>, so
## the raw property holds no directory to probe and this check would pass on
## every installation; openms_package_include_dirs() resolves them to paths.
include("${CMAKE_CURRENT_LIST_DIR}/openms_package_include_dirs.cmake")
openms_package_include_dirs(OpenMS::OpenMS _core_includes)
if(_core_type STREQUAL "SHARED_LIBRARY" AND _core_includes)
  foreach(_inc IN LISTS _core_includes)
    if(EXISTS "${_inc}/Eigen/Core")
      message(FATAL_ERROR "OpenMS::OpenMS exposes Eigen through its include directories: ${_inc}")
    endif()
  endforeach()
endif()

## the directory variables describe this installation, not the prefix of a dependency
if(NOT EXISTS "${OPENMS_DATA_DIR}/CHEMISTRY/unimod.xml")
  message(FATAL_ERROR "OPENMS_DATA_DIR='${OPENMS_DATA_DIR}' does not hold the OpenMS shared data")
endif()
if(NOT IS_DIRECTORY "${OPENMS_LIB_DIR}")
  message(FATAL_ERROR "OPENMS_LIB_DIR='${OPENMS_LIB_DIR}' is not a directory")
endif()
file(REAL_PATH "${OPENMS_LIB_DIR}" _lib_dir)
get_target_property(_configurations OpenMS::OpenMS IMPORTED_CONFIGURATIONS)
if(NOT _configurations)
  message(FATAL_ERROR "OpenMS::OpenMS has no imported configurations")
endif()
foreach(_configuration IN LISTS _configurations)
  get_target_property(_location OpenMS::OpenMS IMPORTED_LOCATION_${_configuration})
  get_filename_component(_location_dir "${_location}" DIRECTORY)
  file(REAL_PATH "${_location_dir}" _location_dir)
  if(NOT _location_dir STREQUAL _lib_dir)
    message(FATAL_ERROR "OPENMS_LIB_DIR='${OPENMS_LIB_DIR}' but the ${_configuration} OpenMS library is ${_location}")
  endif()
endforeach()

## GUI component: OpenMSConfig.cmake delegates it to the OpenMSGUI package of the GUI
## layer, which OpenMS-TOPP-GUI installs next to it. Without that package (as in the
## installation of the installed-consumer test) it must not be found; the GUI layer has
## its own consumer test in OpenMS-TOPP-GUI.
if(NOT EXISTS "${OpenMS_DIR}/../OpenMSGUI/OpenMSGUIConfig.cmake"
   AND NOT EXISTS "${OpenMS_DIR}/OpenMSGUIConfig.cmake")
  if(OpenMS_GUI_FOUND OR OpenMS_WITH_GUI OR TARGET OpenMS::OpenMS_GUI)
    message(FATAL_ERROR "OpenMSConfig.cmake reports the GUI component for an installation without the GUI layer")
  endif()
elseif(OpenMS_GUI_FOUND AND NOT TARGET OpenMS::OpenMS_GUI)
  message(FATAL_ERROR "OpenMSConfig.cmake reports the GUI component without providing OpenMS::OpenMS_GUI")
endif()

## The build settings of OpenMS (part of the core layer, named by OPENMS_BUILD_SETTINGS_FILE and
## not included by find_package()): a project that compiles the way OpenMS does includes them,
## which checks the compiler against the minimums of OpenMS and provides the functions that give
## a target the compiler flags of OpenMS (and add_asan_to_target(), which they use).
if(NOT OPENMS_BUILD_SETTINGS_FILE OR NOT EXISTS "${OPENMS_BUILD_SETTINGS_FILE}")
  message(FATAL_ERROR "find_package(OpenMS) did not name its build settings "
                      "(OPENMS_BUILD_SETTINGS_FILE: '${OPENMS_BUILD_SETTINGS_FILE}')")
endif()
if(COMMAND openms_add_executable_compiler_flags)
  message(FATAL_ERROR "find_package(OpenMS) included the build settings, which a project opts into")
endif()
include("${OPENMS_BUILD_SETTINGS_FILE}")
foreach(_command IN ITEMS openms_add_compiler_flags openms_add_library_compiler_flags
                          openms_add_executable_compiler_flags add_asan_to_target)
  if(NOT COMMAND ${_command})
    message(FATAL_ERROR "the build settings of OpenMS (${OPENMS_BUILD_SETTINGS_FILE}) did not provide ${_command}()")
  endif()
endforeach()
foreach(_var IN ITEMS OPENMS_MIN_GCC OPENMS_MIN_CLANG OPENMS_MIN_APPLECLANG OPENMS_MIN_MSVC_VERSION)
  if(NOT ${_var})
    message(FATAL_ERROR "the build settings of OpenMS (${OPENMS_BUILD_SETTINGS_FILE}) did not set ${_var}")
  endif()
endforeach()

#------------------------------------------------------------------------------
## library with additional classes from above
add_library(my_custom_lib STATIC ${my_sources})
## Projects written for earlier releases link the un-namespaced name. This library
## keeps that spelling on purpose, so the compatibility alias stays covered.
target_link_libraries(my_custom_lib OpenMS)
## disable auto-linking of boost (mainly needed for Windows. CMake takes care of choosing the right library)
target_compile_definitions(my_custom_lib PUBLIC BOOST_ALL_NO_LIB)

## add targets for the executables
foreach(i ${my_executables})
  # create the executable
  add_executable(${i} ${i}.cpp)
  ## link executables against OpenMS
  target_link_libraries(${i} OpenMS::OpenMS my_custom_lib)
endforeach(i)

## A TOPP-style tool of an external project: derives from TOPPBase, so it links the
## tool framework OpenMS::OpenMS_CLI (which carries OpenMS::OpenMS transitively).
add_executable(TestExternalCodeCLI TestExternalCodeCLI.cpp)
target_link_libraries(TestExternalCodeCLI OpenMS::OpenMS_CLI)
## ... compiled with the flags of OpenMS, from its build settings (included above)
openms_add_executable_compiler_flags(TestExternalCodeCLI)
add_test(TestExternalCodeCLI TestExternalCodeCLI -greeting "hello from OpenMS_CLI")
set_tests_properties(TestExternalCodeCLI PROPERTIES PASS_REGULAR_EXPRESSION "hello from OpenMS_CLI")

## A registered TOPP tool of an external project. Requesting the component CLI also
## provides the TOPP tool macros of the package (OpenMSToolMacros.cmake): the tool is
## declared with openms_topp_tool(), and the registry ToolHandler lists it from is written
## by openms_write_tool_registry() and installed by openms_install_tool_registry() into the
## directory the OpenMS installation keeps its own registries in (OPENMS_TOOL_REGISTRY_DESTINATION,
## share/OpenMS/TOOLS by default), where an installed tool finds it next to them.
## Here the tool runs from the build tree, so the test points ToolHandler at the registry
## of this build with OPENMS_TOOL_REGISTRY_PATH; it starts only when that registry lists it
## (TOPPBase refuses an unregistered tool) and checks the category it is listed in.
foreach(_command IN ITEMS openms_reset_topp_tools openms_topp_tool openms_write_tool_registry
                          openms_install_tool_registry)
  if(NOT COMMAND ${_command})
    message(FATAL_ERROR "find_package(OpenMS COMPONENTS CLI) did not provide the TOPP tool macro ${_command}() "
                        "(OPENMS_TOOL_MACROS_FILE: '${OPENMS_TOOL_MACROS_FILE}')")
  endif()
endforeach()
if(NOT OPENMS_TOOL_REGISTRY_DESTINATION)
  message(FATAL_ERROR "find_package(OpenMS) did not set OPENMS_TOOL_REGISTRY_DESTINATION")
endif()
## ... which is where the installation keeps the registry of OpenMS itself
if(OpenMS_BUILD_TOPP_TOOLS AND NOT IS_ABSOLUTE "${OPENMS_TOOL_REGISTRY_DESTINATION}")
  string(LENGTH "/${OPENMS_TOOL_REGISTRY_DESTINATION}" _tail_length)
  string(LENGTH "${OPENMS_DATA_DIR}/TOOLS" _length)
  if(_length GREATER_EQUAL _tail_length)
    math(EXPR _tail_start "${_length} - ${_tail_length}")
    string(SUBSTRING "${OPENMS_DATA_DIR}/TOOLS" ${_tail_start} -1 _tail)
  else()
    set(_tail "")
  endif()
  if(NOT _tail STREQUAL "/${OPENMS_TOOL_REGISTRY_DESTINATION}" OR NOT EXISTS "${OPENMS_DATA_DIR}/TOOLS/OpenMS.tsv")
    message(FATAL_ERROR "OPENMS_TOOL_REGISTRY_DESTINATION (${OPENMS_TOOL_REGISTRY_DESTINATION}) is not where the "
                        "installation keeps the registry of OpenMS (${OPENMS_DATA_DIR}/TOOLS/OpenMS.tsv)")
  endif()
endif()
set(_tool_registry_dir "${PROJECT_BINARY_DIR}/share/OpenMS/TOOLS")
set(_tool_registry "${_tool_registry_dir}/OpenMS-ExternalCodeTest.tsv")
openms_reset_topp_tools()
openms_topp_tool(TestExternalCodeTool "Utilities")
openms_write_tool_registry("${_tool_registry}")
openms_install_tool_registry("${_tool_registry}" COMPONENT tool_registry)
add_executable(TestExternalCodeTool TestExternalCodeTool.cpp)
target_link_libraries(TestExternalCodeTool OpenMS::OpenMS_CLI)
add_test(TestExternalCodeTool TestExternalCodeTool -category Utilities)
set_tests_properties(TestExternalCodeTool PROPERTIES
  ENVIRONMENT "OPENMS_TOOL_REGISTRY_PATH=${_tool_registry_dir}"
  PASS_REGULAR_EXPRESSION "TestExternalCodeTool is registered in the category Utilities")
## the installed registry: where openms_install_tool_registry() puts it by default, as written,
## in a scratch prefix emptied first (an absolute destination, from an OpenMS configured with an
## absolute INSTALL_SHARE_DIR, ignores the prefix, so it is not installed there)
if(IS_ABSOLUTE "${OPENMS_TOOL_REGISTRY_DESTINATION}")
  message(STATUS "OPENMS_TOOL_REGISTRY_DESTINATION is absolute (${OPENMS_TOOL_REGISTRY_DESTINATION}): "
                 "the installation of the registry is not tested")
else()
  set(_tool_registry_prefix "${PROJECT_BINARY_DIR}/tool-registry-prefix")
  add_test(NAME TestExternalCodeToolRegistryClean
    COMMAND ${CMAKE_COMMAND} -E rm -rf "${_tool_registry_prefix}")
  add_test(NAME TestExternalCodeToolRegistryInstall
    COMMAND ${CMAKE_COMMAND} --install "${PROJECT_BINARY_DIR}"
            --prefix "${_tool_registry_prefix}" --component tool_registry)
  add_test(NAME TestExternalCodeToolRegistryInstalled
    COMMAND ${CMAKE_COMMAND} -E compare_files
            "${_tool_registry_prefix}/${OPENMS_TOOL_REGISTRY_DESTINATION}/OpenMS-ExternalCodeTest.tsv"
            "${_tool_registry}")
  set_tests_properties(TestExternalCodeToolRegistryClean PROPERTIES FIXTURES_SETUP tool_registry_clean)
  set_tests_properties(TestExternalCodeToolRegistryInstall PROPERTIES
    FIXTURES_REQUIRED tool_registry_clean FIXTURES_SETUP tool_registry_installed)
  set_tests_properties(TestExternalCodeToolRegistryInstalled PROPERTIES FIXTURES_REQUIRED tool_registry_installed)
endif()

## OSWPQ storage must build against installed public headers, with no Arrow
## target or source-tree include directory.
add_executable(TestExternalCodeOSWParquet TestExternalCodeOSWParquet.cpp)
target_link_libraries(TestExternalCodeOSWParquet OpenMS::OpenMS)
add_test(TestExternalCodeOSWParquet TestExternalCodeOSWParquet)

## Enable testing - for Nightly Build log
add_test(TestExternalCode TestExternalCode)

## A class test of this project's own code, written with the class-test framework of OpenMS
## (START_TEST, TEST_EQUAL, ...). OpenMS::OpenMSTestSupport links the framework and
## OpenMS::OpenMS and compiles the OpenMS test setup (fixed unique-ID seed, OpenMS exception
## names in failure reports) into the test, which checks that it ran.
add_executable(ExampleLibraryFile_test ExampleLibraryFile_test.cpp)
target_link_libraries(ExampleLibraryFile_test my_custom_lib OpenMS::OpenMSTestSupport)
add_test(ExampleLibraryFile_test ExampleLibraryFile_test)

## A WITH_ONNX installation ships the PeptDeep inference classes and their ONNX
## models under OPENMS_DATA_DIR/models, and the ONNX Runtime library among its
## dependencies. The consumer loads every model from the installation and runs a
## prediction, so a package that carries the classes but not the models, or a
## runtime that cannot be loaded, fails here rather than at a user's.
if(OpenMS_WITH_ONNX)
  set(_peptdeep_models_dir "${OPENMS_DATA_DIR}/models")
  foreach(_model IN ITEMS peptdeep_rt_dynamic.onnx peptdeep_ccs_dynamic.onnx peptdeep_ms2_dynamic.onnx)
    if(NOT EXISTS "${_peptdeep_models_dir}/${_model}")
      message(FATAL_ERROR "OpenMS_WITH_ONNX is set but the installation does not ship ${_peptdeep_models_dir}/${_model}")
    endif()
  endforeach()
  add_executable(TestExternalCodePeptDeep TestExternalCodePeptDeep.cpp)
  target_link_libraries(TestExternalCodePeptDeep OpenMS::OpenMS)
  add_test(TestExternalCodePeptDeep TestExternalCodePeptDeep "${_peptdeep_models_dir}")
endif()

## Windows has no RPATH: executables find OpenMS.dll (and the DLLs of the
## dependencies OpenMS was built against) through PATH. OpenMSConfig.cmake
## tells us where the OpenMS libraries were installed.
if(WIN32)
  foreach(_test IN ITEMS TestExternalCode TestExternalCodeCLI TestExternalCodeTool TestExternalCodePeptDeep
                         TestExternalCodeOSWParquet ExampleLibraryFile_test)
    if(TEST ${_test})
      set_property(TEST ${_test} APPEND PROPERTY
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:${OPENMS_LIB_DIR}")
    endif()
  endforeach()
endif()
