OpenMS SDK
==========

This archive holds what you need to build your own C++ code against OpenMS:

  include/            headers of OpenMS, OpenSwathAlgo, the TOPP tool framework
                      (OpenMS_CLI), the class-test framework and the bundled
                      third-party headers
  lib/ (bin/ on Windows)
                      the OpenMS libraries and the shared libraries they depend on;
                      the static class-test framework library is in lib/ everywhere
  lib/cmake/OpenMS/ (CMake/ on Windows)
                      the CMake package (OpenMSConfig.cmake)
  share/OpenMS/       shared data (CV files, chemistry, databases) needed at runtime;
                      share/OpenMS/models holds the PeptDeep ONNX models for the
                      PeptDeep inference classes, PeptDeepRTInference, PeptDeepCCSInference
                      and PeptDeepMS2Inference (the ONNX Runtime
                      library is bundled with the other dependencies)

It is relocatable: extract it anywhere.


Using it from CMake (3.24 or newer)
-----------------------------------

  find_package(OpenMS CONFIG REQUIRED)              # OpenMS::OpenMS, OpenMS::OpenSwathAlgo
  find_package(OpenMS CONFIG REQUIRED COMPONENTS CLI)
                                                    # + OpenMS::OpenMS_CLI (TOPPBase-style tools)
                                                    #   and the TOPP tool macros (openms_topp_tool(),
                                                    #   openms_write_tool_registry(), ...) that
                                                    #   register such tools with ToolHandler
  find_package(OpenMS CONFIG REQUIRED COMPONENTS TestFramework)
                                                    # + OpenMS::OpenMSTestSupport and
                                                    #   OpenMS::OpenMSTestFramework: the class-test
                                                    #   framework of OpenMS (START_TEST, TEST_EQUAL,
                                                    #   ...) for tests of your own classes

  include("${OPENMS_BUILD_SETTINGS_FILE}")         # after find_package(OpenMS): the build settings
                                                    #   of OpenMS (compiler minimums,
                                                    #   openms_add_executable_compiler_flags(), ...)
                                                    #   for projects that compile the way OpenMS does

  A version request has to name major and minor version (find_package(OpenMS @OPENMS_VERSION_MAJOR_MINOR@ ...)):
  the package is compatible within one minor version only.

  add_executable(mytool mytool.cpp)
  target_link_libraries(mytool PRIVATE OpenMS::OpenMS_CLI)

  add_executable(MyClass_test MyClass_test.cpp)     # a class test, written like those of OpenMS
  target_link_libraries(MyClass_test PRIVATE OpenMS::OpenMSTestSupport)
  add_test(NAME MyClass_test COMMAND MyClass_test)

  OpenMS::OpenMSTestSupport links the framework and OpenMS::OpenMS, and compiles the
  OpenMS test setup (fixed unique-ID seed, OpenMS exception names in failure reports)
  into each test executable: link it into executables only. A test of code that does
  not use libOpenMS can link OpenMS::OpenMSTestFramework alone.

Configure your project with the SDK on the prefix path:

  cmake -S . -B build -DCMAKE_BUILD_TYPE=@BUILD_TYPE@ -DCMAKE_PREFIX_PATH=/path/to/OpenMS-SDK-<version>-<platform>@SDK_SUFFIX@

A complete example project (library, plain program, TOPP-style tool and class
test) is in the OpenMS sources under src/tests/external.


Requirements of your project
----------------------------

  * @BOOST_REQUIREMENT@
  * No Qt: the SDK holds the core and CLI layers, which do not use it. The GUI
    library (OpenMS::OpenMS_GUI) is built by the separate repository
    OpenMS-TOPP-GUI (https://github.com/OpenMS/OpenMS-TOPP-GUI) against this SDK.
  * The same compiler family the SDK was built with:
      - @MSVC_REQUIREMENT@
      - macOS: Apple Clang, arm64@MACOS_MINIMUM@.
      - Linux: GCC with a glibc and libstdc++ at least as new as those of
        Ubuntu 24.04, on which the SDK is built.
  * OpenMP: some OpenMS headers use it, so your code is compiled with it too.
    On Linux and Windows, the compiler's runtime is used. On macOS, the SDK bundles
    the runtime (lib/libomp.dylib, include/omp.h) and find_package(OpenMS) has
    CMake's FindOpenMP use it. Do not link another libomp, such as Homebrew's, into
    the same program: a process that loads two OpenMP runtimes aborts with
    "OMP: Error #15".


Running your programs
---------------------

  * Linux and macOS: the libraries find each other and their bundled
    dependencies by themselves; CMake gives your executables an RPATH to the
    SDK's lib/ directory in the build tree.
  * Windows: put the SDK's bin/ directory on PATH.
  * Set OPENMS_DATA_PATH to the SDK's share/OpenMS directory: OpenMS looks for
    its shared data next to the running executable, which for your programs is
    not inside the SDK.

Other ways to get OpenMS for development: the conda package libopenms
(bioconda, Linux and macOS) or building OpenMS from source
(https://openms.readthedocs.io).
