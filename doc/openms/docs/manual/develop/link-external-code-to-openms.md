External Code using OpenMS
==========================

If OpenMS' TOPP tools are not enough in a certain scenario, you can either request a change to OpenMS, if you
feel this functionality is useful for others as well, or modify/extend OpenMS privately. For the latter, there are 
multiple ways to do this:

- Modify the developer version of OpenMS by changing existing tools or adding new ones.
- Use an **External Project** to write a new tool, while not touching OpenMS itself (see below on how to do that).

Once you've finished your new tool, and it only needs to run on the development machine. To ship it to a new client 
machine, see, read further in this document.

## Compiling external code

It is very easy to set up an environment to write your own programs using OpenMS. Build OpenMS from source or
install a development package, then let CMake locate it with `find_package(OpenMS CONFIG)`. The package provides
the OpenMS libraries as imported targets, which carry the include directories, compile features and dependencies
your code needs:

- `OpenMS::OpenMS`: the OpenMS library (link this)
- `OpenMS::OpenSwathAlgo`: the OpenSWATH algorithm library
- `OpenMS::OpenMS_CLI`: the TOPP tool framework (`TOPPBase`, `ToolHandler`, ...); link this instead of
  `OpenMS::OpenMS` when your program derives from `TOPPBase` (it carries `OpenMS::OpenMS` transitively), and request
  the `CLI` component (`find_package(OpenMS CONFIG REQUIRED COMPONENTS CLI)`) so that an installation without the
  framework is rejected when your project is configured
- `OpenMS::OpenMS_GUI`: the Qt-based GUI library. It is not built by OpenMS itself but by
  [OpenMS-TOPP-GUI](https://github.com/OpenMS/OpenMS-TOPP-GUI), which installs it with a CMake package of its own,
  `OpenMSGUI` (`find_package(OpenMSGUI CONFIG)`). When the GUI layer of the same version is installed into the same
  prefix as OpenMS (`cmake --install` of OpenMS-TOPP-GUI with the `CMAKE_INSTALL_PREFIX` of OpenMS),
  `find_package(OpenMS CONFIG REQUIRED COMPONENTS GUI)` finds it as well, together with the Qt6 modules it links.
  As in earlier releases, `find_package(OpenMS CONFIG)` without the `GUI` component also provides
  `OpenMS::OpenMS_GUI` of such an installation, but does not search Qt6: a project that links it then finds Qt6
  itself. Set `OpenMS_IGNORE_GUI_LAYER` to `TRUE` before `find_package(OpenMS)` to leave the GUI layer out.
- `OpenMS::OpenMSTestSupport` and `OpenMS::OpenMSTestFramework`: the class-test framework of OpenMS, provided when
  the `TestFramework` component is requested (see [Class tests of an external project](#class-tests-of-an-external-project))

The installed package is layered. The core layer (the install components `library`, `OpenMS_headers`,
`OpenSwathAlgo_headers`, `thirdparty_headers`, `share` and `cmake`) is always present; the TOPP tool framework
(`library_cli`, `cmake_cli` and `OpenMS_CLI_headers`) is an optional layer on top of it, linking the layer below; the
GUI library of OpenMS-TOPP-GUI is a further layer on top of that. `cmake --install <build>`
installs everything, `cmake --install <build> --component <name>` one component at a time; the pyOpenMS wheels, for
instance, are built against a core-only installation. `OpenMSConfig.cmake` provides the targets of the layers an
installation contains and reports them with `OpenMS_CLI_FOUND` and `OpenMS_WITH_GUI` and, when the `GUI`
component is requested, `OpenMS_GUI_FOUND`. The class-test framework is not a layer the others build on
(`OpenMS_TestFramework_FOUND`): a full `cmake --install` and the SDK include it, the installers do not.

The un-namespaced names `OpenMS` and `OpenSwathAlgo` remain available as aliases for projects written against earlier
releases, as do `OpenMS_CLI` and `OpenMS_GUI` when their layers are installed. The package also reports the version of the installation (`OpenMS_VERSION`, and `OpenMS_VERSION_FULLSTRING` as used
in the package names), its layers
(`OpenMS_CLI_FOUND`, `OpenMS_TestFramework_FOUND`, `OpenMS_WITH_GUI`), its build options (`OpenMS_WITH_OPENTIMS`,
`OpenMS_WITH_THERMO_RAW`, `OpenMS_WITH_SCIEX_WIFF`, `OpenMS_WITH_ONNX`, `OpenMS_WITH_OPENMP`, `OpenMS_WITH_WNETALIGN`,
`OpenMS_BUILD_TOPP_TOOLS`) and its directories (`OPENMS_DATA_DIR`,
`OPENMS_LIB_DIR`, `OPENMS_BIN_DIR`, `OPENMS_DOC_DIR`). Whether an installation is shared or static is not a
separate variable: ask the imported target with `get_target_property(<var> OpenMS::OpenMS TYPE)`.
Building OpenMS and consuming its CMake package both require CMake 3.24 or newer.

```{note}
CMake finds OpenMS through `OpenMS_DIR`, the directory holding `OpenMSConfig.cmake`: `<prefix>/lib/cmake/OpenMS` of an
installation (`<prefix>/CMake` on Windows) or the OpenMS build directory. Alternatively add `<prefix>` to
`CMAKE_PREFIX_PATH`. Use the same compiler, generator and dependency locations as for the OpenMS build. For an
OpenMS built with vcpkg (e.g. with `cmake --preset <preset>`), pass the same toolchain and vcpkg installation, so that
CMake finds the libraries OpenMS depends on:
`-DCMAKE_TOOLCHAIN_FILE=<OpenMS>/vcpkg/scripts/buildsystems/vcpkg.cmake
-DVCPKG_INSTALLED_DIR=<OpenMS>/build/<preset>/vcpkg_installed -DVCPKG_TARGET_TRIPLET=<triplet of the preset>`.
```

The example that follows will be explained in details:

```cmake
cmake_minimum_required(VERSION 3.24 FATAL_ERROR)

### example CMakeLists.txt to develop C++ programs using OpenMS
project("Example_Project_using_OpenMS")

## list all your executables here (a corresponding .cpp file should exist, e.g. Main.cpp)
set(my_executables
  Main
)

## list all classes here, which are required by your executables
## (all these classes will be linked into a library)
set(my_sources
  ExampleLibraryFile.cpp
)

## find OpenMS: provides the imported targets OpenMS::OpenMS (the library) and OpenMS::OpenSwathAlgo, plus
## OpenMS::OpenMS_CLI (the TOPP tool framework, for programs deriving from TOPPBase) when the installation
## includes it (add COMPONENTS CLI to require it).
## If this fails, point CMake at an installation or build tree with -DOpenMS_DIR=<prefix>/lib/cmake/OpenMS
## (<prefix>/CMake on Windows, or the OpenMS build directory), or add <prefix> to CMAKE_PREFIX_PATH.
find_package(OpenMS CONFIG REQUIRED)
message(STATUS "Found OpenMS ${OpenMS_VERSION} at ${OpenMS_DIR}")

## library with additional classes from above
add_library(my_custom_lib STATIC ${my_sources})
target_link_libraries(my_custom_lib PUBLIC OpenMS::OpenMS)

## add targets for the executables
foreach(i ${my_executables})
  add_executable(${i} ${i}.cpp)
  ## link executables against OpenMS
  target_link_libraries(${i} PRIVATE OpenMS::OpenMS my_custom_lib)
endforeach(i)
```

The command `project` defines the name of the project, the name is only of interest of you're working in an IDE or want
to export this project's targets. To compile the program, append it to the `my_executables` list. If you use object
files (classes which do not contain a main program), append them to the `my_sources` list. In the next step CMake
creates a statically linked library of the object files, listed in `my_sources`, and links it against `OpenMS::OpenMS`;
the executables inherit that dependency. This simple CMakeLists.txt example can be extended to also build shared
libraries, include other external libraries and so on.

An example external project can be found in `OpenMS/share/OpenMS/examples/external_code`. Copy these files to a separate
directory and use CMake to configure it (here as an in-source build).

```bash
cd <path_to_external_project>
cmake -G "<generator>" .
```

For more information visit the website of cmake at cmake.org and consult the documentation.

```{important}
Have fun coding with OpenMS!
```

## Compiling the way OpenMS does

`find_package(OpenMS)` gives your targets what they need to use OpenMS, but not the compiler checks and warning flags
OpenMS itself is built with. A project that wants them (an add-on such as OpenMS-TOPP-GUI or OpenMS-MetaProSIP)
includes the build settings of the installation, `OpenMSBuildSettings.cmake`. The file is part of the core layer and
named by `OPENMS_BUILD_SETTINGS_FILE`; `find_package()` does not include it, because it checks the compiler and
defines options:

```cmake
find_package(OpenMS CONFIG REQUIRED)
include("${OPENMS_BUILD_SETTINGS_FILE}")

add_library(my_custom_lib STATIC ${my_sources})
target_link_libraries(my_custom_lib PUBLIC OpenMS::OpenMS)
openms_add_library_compiler_flags(my_custom_lib)   # for an executable: openms_add_executable_compiler_flags()
```

Including it

- stops configuration with a readable message on a compiler older than OpenMS supports (the minimum versions are
  available as `OPENMS_MIN_GCC`, `OPENMS_MIN_CLANG`, `OPENMS_MIN_APPLECLANG`, `OPENMS_MIN_MSVC_*`, ...),
- defines the options `ENABLE_GCC_WERROR`, `CXX_WARN_CONVERSION` and `MY_CXX_FLAGS` and the functions
  `openms_add_library_compiler_flags()` and `openms_add_executable_compiler_flags()`, which give a target the language
  standard, the warning flags and the platform-specific flags of OpenMS,
- provides `add_asan_to_target()`, active in Debug builds when the project sets `ADDRESS_SANITIZER`.

## Class tests of an external project

Requesting the `TestFramework` component provides the class-test framework OpenMS tests its own classes with
(`START_TEST`, `TEST_EQUAL`, ... from `OpenMS/CONCEPT/ClassTest.h`), so that a project can write class tests of its
own code in the same style:

```cmake
find_package(OpenMS CONFIG REQUIRED COMPONENTS TestFramework)

enable_testing()
add_executable(MyClass_test MyClass_test.cpp)
target_link_libraries(MyClass_test PRIVATE OpenMS::OpenMSTestSupport my_custom_lib)
add_test(NAME MyClass_test COMMAND MyClass_test)
```

- `OpenMS::OpenMSTestSupport` is what a class test of code that links the OpenMS library links: it carries the
  framework library `OpenMS::OpenMSTestFramework` and `OpenMS::OpenMS`, and compiles the OpenMS test setup (a fixed
  unique-ID seed, OpenMS exception names in failure reports) into the test executable. Link it into test executables
  only.
- `OpenMS::OpenMSTestFramework` is the framework alone (`ClassTest.h`, `ClassTestUtils.h`, `FuzzyStringComparator.h`,
  `MacrosTest.h`).

The framework is installed by a full `cmake --install` and is part of the SDK (install components
`OpenMSTestFramework`, `OpenMSTestFramework_headers` and `cmake_testframework`); the installers do not contain it, and
requesting the component fails on such an installation. `ExampleLibraryFile_test` in `src/tests/external` of the OpenMS
sources is a complete example.

## TOPP tools of an external project

A program derived from `TOPPBase` is a TOPP tool and has to be listed in the tool registry, which `ToolHandler`
assembles from the `*.tsv` files of `share/OpenMS/TOOLS` (and of a directory named by the `OPENMS_TOOL_REGISTRY_PATH`
environment variable): `TOPPBase` refuses to start a tool it does not list. Requesting the `CLI` component provides the
macros OpenMS registers its own tools with (`OpenMSToolMacros.cmake`, installed with the CLI layer; a project that does
not request the component includes the file named by `OPENMS_TOOL_MACROS_FILE` itself):

```cmake
find_package(OpenMS CONFIG REQUIRED COMPONENTS CLI)

openms_reset_topp_tools()                     # once, before the first declaration
openms_topp_tool(MyTool "Utilities")          # name and TOPPAS category of each tool
add_executable(MyTool MyTool.cpp)
target_link_libraries(MyTool PRIVATE OpenMS::OpenMS_CLI)
install(TARGETS MyTool RUNTIME DESTINATION bin COMPONENT Applications)

## after the last declaration: the registry, installed with the tools into share/OpenMS/TOOLS
set(registry "${PROJECT_BINARY_DIR}/share/OpenMS/TOOLS/MyProject.tsv")
openms_write_tool_registry("${registry}")
openms_install_tool_registry("${registry}" COMPONENT Applications)
```

- `openms_topp_tool(<Name> <Category>)` rejects a name declared twice and a category containing `/` or `;`.
- `openms_write_tool_registry(<file>.tsv [TOOLS <name>...])` writes the declared tools, ordered by name (with `TOOLS`
  only the given ones, e.g. for tools that go into different install components); without any tool it writes no
  file.
- `openms_install_tool_registry(<file>.tsv COMPONENT <component> [DESTINATION <dir>])` installs it where the OpenMS
  installation keeps its own registries (`OPENMS_TOOL_REGISTRY_DESTINATION`, relative to the installation prefix:
  `share/OpenMS/TOOLS` unless OpenMS was configured with another `INSTALL_SHARE_DIR`), or into `<dir>`. Installed into
  the prefix of OpenMS, the project's registry is then next to those of OpenMS: `ToolHandler` reads only the first
  directory that holds a registry (and the one named by `OPENMS_TOOL_REGISTRY_PATH`), so a registry anywhere else is
  not read.

Every part of an installation registers its tools with a file of its own, so the file names must not collide:
`OpenMS.tsv` and `OpenMS-TOPP.tsv` belong to OpenMS and `OpenMS-GUI.tsv` to OpenMS-TOPP-GUI; name the file of your project
after it (e.g. `MetaProSIP.tsv` of [OpenMS-MetaProSIP](https://github.com/OpenMS/OpenMS-MetaProSIP)). A tool name may be
registered only once across all files: `ToolHandler` refuses to start any tool when two files register the same name.
To run a tool from the build tree while the project's registry is not installed into the OpenMS installation the tool
uses, point `OPENMS_TOOL_REGISTRY_PATH` at `<build>/share/OpenMS/TOOLS`. Once it is installed there, leave the variable
unset (or run the installed tool): the build-tree copy and the installed copy register the same names, and `ToolHandler`
then starts no tool. The project
`src/tests/external` of the OpenMS sources is a complete example (`TestExternalCodeTool`).

## Shipping external code to a new machine

If you've modified OpenMS itself and not used an external project use our installer scripts, to build your own OpenMS
installer for your platform (see our internal FAQ which is built using "make doc_internal") and ship that to a client
machine.

If you've used an external project and have a new executable (+ an optional new library), use the installer approach as
well, and manually copy the new executable to the `TOPP` binary directory (e.g. on Windows this could be
`c:/program files/OpenMS/bin`, on Linux it could be `/bin`.

If you do not use the installer, copy all required files manually, plus a few extra steps, see below. What needs to be
done is a little platform dependent, thus very cumbersome to explain. Look at the cmake installer scripts, to see whats
required (for macOS and Linux see `OpenMS/cmake/package*.cmake`).

In short:

- copy the `OpenMS/share/OpenMS` directory to the client machine (e.g `<client/my_dir>/share`) and set the environment
  variable `OPENMS_DATA_PATH` to this directory
- copy the OpenMS library (`OpenMS.dll` for Windows or `OpenMS.so/.dylib` for Linux/macOS) to `<client/my_dir>/bin`.
- only if your code uses the GUI library of OpenMS-TOPP-GUI: copy it and the Qt6 libraries to the client
  `<client/my_dir>/bin`, or on Linux/macOS make sure you have installed the Qt6 package.
- copy the shared libraries OpenMS depends on, if any: an OpenMS built with vcpkg links them statically on Windows, and
  on Linux/macOS they are in `<OpenMS source>/build/<preset>/vcpkg_installed/<triplet>/lib`. A build without vcpkg uses
  the system's libraries, so install the same packages on the client machine.
- [Windows only] install the VS redistributable package (see Microsoft Homepage) on the client machine which corresponds
  to the VS version that was used to compile your code (use the correct redistributable package!, i.e., architecture
  32|64bit, VS version, VS Service Pack version). If you choose the wrong redistributable package, you will get
  "Application failed to initialize properly..." error messages.
