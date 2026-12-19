# External project example

This project shows how to compile custom code against an installed OpenMS: `find_package(OpenMS CONFIG)`
provides the imported targets `OpenMS::OpenMS` and `OpenMS::OpenSwathAlgo`, `OpenMS::OpenMS_CLI` (the TOPP tool
framework; `TestExternalCodeCLI` derives a tool from `TOPPBase` against it) for an installation that includes
the CLI layer. Requesting the `CLI` component rejects an installation without the tool framework. The GUI
library `OpenMS::OpenMS_GUI` is built by the separate repository
[OpenMS-TOPP-GUI](https://github.com/OpenMS/OpenMS-TOPP-GUI), which installs its own CMake package
`OpenMSGUI` into the same prefix; requesting the `GUI` component (`COMPONENTS GUI` or
`OPTIONAL_COMPONENTS GUI`) finds that package, which also finds the Qt6 modules the GUI library links, and
sets `OpenMS_GUI_FOUND`. The un-namespaced names `OpenMS` and `OpenSwathAlgo` of earlier releases remain
available as aliases, as do `OpenMS_CLI` and `OpenMS_GUI` when their layers are installed.
Building OpenMS and consuming its CMake package both require CMake 3.24 or newer.

Requesting the `TestFramework` component provides the class-test framework of OpenMS (`START_TEST`,
`TEST_EQUAL`, ... from `OpenMS/CONCEPT/ClassTest.h`) for class tests of the project's own code:
`ExampleLibraryFile_test` links `OpenMS::OpenMSTestSupport`, which carries the framework library
`OpenMS::OpenMSTestFramework` and `OpenMS::OpenMS` and compiles the OpenMS test setup (a fixed unique-ID
seed, OpenMS exception names in failure reports) into the test executable. A full `cmake --install` and the
SDK include the framework (install components `OpenMSTestFramework`, `OpenMSTestFramework_headers` and
`cmake_testframework`); the installers do not.

Requesting the `CLI` component also provides the TOPP tool macros of the CLI layer
(`OpenMSToolMacros.cmake`, named by `OPENMS_TOOL_MACROS_FILE`), with which a project registers its TOPP tools
with `ToolHandler`, as OpenMS does: `TestExternalCodeTool` is declared with `openms_topp_tool()`, its registry
`OpenMS-ExternalCodeTest.tsv` is written by `openms_write_tool_registry()` and installed by
`openms_install_tool_registry()` where the installation keeps its own registries (`OPENMS_TOOL_REGISTRY_DESTINATION`,
`share/OpenMS/TOOLS` by default), and the tool starts only when `ToolHandler` lists it
(`TOPPBase` refuses an unregistered tool).

The CMake package also names the build settings of OpenMS, `OPENMS_BUILD_SETTINGS_FILE`
(`OpenMSBuildSettings.cmake`, part of the core layer), which `find_package()` does not include: a project that
compiles the way OpenMS does (an add-on such as OpenMS-TOPP-GUI) includes it, which stops configuration on a
compiler older than OpenMS supports and provides `openms_add_library_compiler_flags()` and
`openms_add_executable_compiler_flags()`, the language standard, warning and platform flags of OpenMS;
`TestExternalCodeCLI` is compiled with them.

It also serves as the test that the CMake package of an OpenMS installation works: when OpenMS is
configured with `-DOPENMS_TEST_INSTALLED_CONSUMER=ON` (on in the CI presets), the CTest tests
`TestExternalCode_*` install the development components (core and CLI layer, class-test framework) into
`<build>/installed-consumer/prefix`, then configure, build and run this project
against that installation. The tests `TestExternalCodeCore_*` do the same for a core-only installation
(the install components the pyOpenMS wheels are built against) with the project in `core_only/`, which
checks that the package works without the CLI and GUI layers and the class-test framework, reports them
absent and refuses a required `CLI` or `TestFramework` component. The tests `TestExternalCodeRelocated_*` install into a prefix of their own, *rename* it
and then build the project in `relocated/` against the new location, which is what unpacking a binary
package into an arbitrary directory does: the package has to derive everything it reports from the
location of `OpenMSConfig.cmake` itself rather than from the prefix it was installed to.

## Usage

 1. Build and install OpenMS (e.g. `cmake --install OpenMS-build --prefix ~/OpenMS-install`).
 2. Create a build directory for this project (e.g. `mkdir ~/example-build`).
 3. Configure it against the installation, using the same compiler, generator and dependency
    provider (vcpkg toolchain file or `CMAKE_PREFIX_PATH`) as OpenMS:

        cmake -S <OpenMS>/src/tests/external -B ~/example-build -G "<generator used for OpenMS>" \
              -DOpenMS_DIR="$HOME/OpenMS-install/lib/cmake/OpenMS"

    Alternatively add the installation prefix to `CMAKE_PREFIX_PATH` instead of setting
    `OpenMS_DIR`. On Windows the CMake package lives in `<prefix>/CMake`.
 4. Build and run the tests: `cmake --build ~/example-build` and `ctest --test-dir ~/example-build`.

For an installation built with `WITH_ONNX=ON` (`OpenMS_WITH_ONNX` in `OpenMSConfig.cmake`),
`TestExternalCodePeptDeep` loads the three PeptDeep models the installation ships under
`OPENMS_DATA_DIR/models` with the PeptDeep inference classes and checks a retention-time
prediction, so the package is verified to carry the models and a loadable ONNX Runtime.

On Windows, `<prefix>/bin` (the OpenMS DLLs) and the directories of the dependency DLLs must be
on `PATH` when running your executables; this project's `CMakeLists.txt` shows how to do that
for CTest using `OPENMS_LIB_DIR` from `OpenMSConfig.cmake`.
