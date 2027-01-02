# OpenMS Agent Notes

This file provides context and instructions for AI coding agents working on OpenMS. It follows the [AGENTS.md](https://agents.md) standard.

## AI Contribution Policy

**Read the [OpenMS AI Policy](https://openms.de/ai-policy/) before contributing.** It applies to every OpenMS repository, including this one. In short:

- AI is a tool, not a contributor. The human contributor is the author and is fully accountable for the quality, license compliance and usefulness of the change. They must understand, review, test and be able to debug every AI-assisted change before it is submitted. Make changes they can review: small, explained and checked.
- **Disclose AI use where authorship is recorded.** Substantial AI work (e.g. agentic tools like you) needs a `Co-authored-by:` trailer in the commit message. Lighter use should get an `Assisted-by:` trailer. Minor grammar or wording help needs no disclosure.
- Tick the AI disclosure box in the pull request template, and for significant changes give the design intent, rationale and expected behavior in the PR description. The human should be able to explain it in their own words.
- AI-assisted work is held to the same standards (correctness, security, maintainability, tests, documentation) as any other. Maintainers may close contributions that cost more to review than to write, or that the author cannot explain (labels `AI-needs-explanation`, `AI-guidelines-not-met`).
- Do not use AI as the sole or final judge of a contribution or of a person's standing in the community.

## Critical Constraints

**NEVER do these things:**
- Modify files in `src/openms/extern/` or `src/openms/thirdparty/` (third-party vendored code; use the provided sync scripts to update vendored libraries)
- Commit secrets, credentials, or `.env` files
- Add `using namespace` or `using std::...` in header files
- Modify the `vcpkg` submodule or third-party dependencies
- Skip tests when making code changes

**Before opening a pull request, always build the changes locally and run the relevant tests.**
Use an out-of-tree build and select the targets and tests affected by the change. Resolve
build or test failures before opening the PR; do not defer this validation to CI.

## Quick Commands

```bash
# Configure with vcpkg-provided dependencies (from the source directory; needs the vcpkg submodule,
# `cmake --list-presets` lists the presets, -B overrides the preset's build/<preset> directory)
cmake --preset linux-x64-debug -B ../OpenMS-build

# Or configure against system packages (from OpenMS-build/ directory, adjust paths as needed)
cmake -DOPENMS_USE_VCPKG=OFF -DCMAKE_BUILD_TYPE=Debug ../OpenMS

# Build everything (includes tests)
cmake --build . -j$(nproc)


# Run tests with verbose output
ctest -R MyTest -V
```


## Known build workarounds
- **CMAKE_PREFIX_PATH separators** (per [CMake docs](https://cmake.org/cmake/help/latest/variable/CMAKE_PREFIX_PATH.html)): When passing via `-D` option, use semicolons (`;`) as list separators (e.g., `-DCMAKE_PREFIX_PATH="/path/one;/path/two"`). Environment variables use OS-native separators (`:` on Unix, `;` on Windows).
- **Build**: CMake 3.24+, out-of-tree builds in `OpenMS-build/`
- **Testing**: CTest, GoogleTest-style macros, pytest for Python
- **Style**: `.clang-format` in repo root
- **Platforms**: Linux, macOS (Apple Clang), Windows

## Repository Layout

```
OpenMS/
├── src/
│   ├── openms/              # Core C++ library
│   │   ├── include/OpenMS/  # Headers (.h)
│   │   └── source/          # Implementation (.cpp)
│   ├── openms_cli/          # TOPP tool framework (TOPPBase, ToolHandler, ...)
│   ├── openswathalgo/       # OpenSWATH algorithms
│   ├── topp/                # Command-line tools (TOPP)
│   ├── pyOpenMS/            # Python bindings (nanobind)
│   │   ├── bindings/        # Hand-maintained nanobind C++ binding files
│   │   │   └── type_casters/# Custom nanobind type casters
│   │   ├── pyopenms/addons/ # Pure Python addon methods
│   │   └── tests/           # Python tests
│   └── tests/
│       ├── class_tests/openms/source/  # C++ unit tests
│       └── topp/            # TOPP integration tests
├── cmake/                   # CMake modules
├── doc/                     # Documentation source
└── share/OpenMS/            # Runtime data files
```

## Build and Install

- **CMake minimum**: 3.24 for both building OpenMS and consuming its CMake package; **C++ standard**: C++23
- Out-of-tree build expected in `OpenMS-build/`; build in place for development (install prefixes are for system installs).
- When adding or removing a public header under `src/openms/include/OpenMS/` (or `src/openms_cli/include/OpenMS/`), update the matching directory's `sources.cmake` header list. These lists control the `OpenMS_headers` (`OpenMS_CLI_headers`) install component, and missing entries break consumers of the installed package.
- Public headers are declared in `FILE_SET HEADERS`; generated export headers are added by `openms_add_library()`. Private headers under `source/` and `include/` belong to the private file set. File sets supply the build and installed include directories.
- Linux x64 CI builds `all_verify_interface_header_sets`; developers can opt in with `OPENMS_VERIFY_INTERFACE_HEADER_SETS=ON`. Keep the configure-time include allowlist (`openms_validate_public_headers()` in `cmake/install_macros.cmake`) because shared include roots can hide private dependencies; a new PUBLIC dependency is allowed per library with `openms_add_library(... ALLOWED_PUBLIC_INCLUDES ...)`, never by widening the allowlist for a PRIVATE one.
- Use `CMAKE_BUILD_TYPE=Debug` for development to keep assertions/pre/post-conditions.
- Dependencies via vcpkg: configure with a preset from `CMakePresets.json` (`cmake --preset <preset>`, `cmake --list-presets`). The presets set `OPENMS_USE_VCPKG=ON` and use the toolchain of the `vcpkg` submodule; vcpkg then builds the dependencies declared in the manifest `vcpkg.json` (optional ones as manifest features: new or migrated options derive their feature in `CMakeLists.txt` before `project()` — `ENABLE_TDL` -> `tdl` is the first migrated example — whereas existing unmigrated `WITH_*` options still require enabling the matching feature in `VCPKG_MANIFEST_FEATURES` alongside `-DWITH_*=ON`), using the overlay ports and triplets in `vcpkg-overlays/`.
- **vcpkg is a git submodule**: run `git submodule update --init vcpkg` (or clone with `--recurse-submodules`) before configuring with a preset.
- Builds without vcpkg use distro or Homebrew packages; set `CMAKE_PREFIX_PATH` as needed.
- pyOpenMS build deps: install via `uv sync --only-group build` or `pip install -e .[dev]` (see `src/pyOpenMS/pyproject.toml`); enable with `-DPYOPENMS=ON`.
- Style checks: formatting is `.clang-format`. Static analysis runs in CI (the `cppcheck-test` workflow), not from the build system.

**Required dependencies:**
- libxml2 2.13+, Boost 1.81+ (date_time, regex, iostreams), Eigen3 (3.4.0+), libSVM (2.91+), HiGHS (LP solver; fetched automatically if not found), ZLIB, BZip2, zstd, libcurl
- No Qt: the Qt-based GUI library and the GUI tools (TOPPView, TOPPAS, INIFileEditor, ExecutePipeline, ImageCreator) live in the separate repository [OpenMS-TOPP-GUI](https://github.com/OpenMS/OpenMS-TOPP-GUI), built against an installed OpenMS of the same version. GUI and Qt questions (build, tests, `QT_QPA_PLATFORM`, WebEngine) belong there.

**Optional:** Bruker TimsTOF `.d` directory support via opentims (`-DWITH_OPENTIMS=ON`, default on; set `-DENABLE_OPENTIMS_TESTS=ON` to also fetch and run integration tests); Thermo RAW file reading via openms-thermo-bridge (`-DWITH_THERMO_RAW=ON`, default on except on Linux/aarch64; requires .NET 8+ runtime at run time; set `-DENABLE_THERMO_RAW_TESTS=ON` to download test data and run integration tests); SCIEX TripleTOF SWATH `.wiff` reading (`-DWITH_SCIEX_WIFF=ON`, default on, no third-party dependency; set `-DSCIEX_WIFF_TEST_DATA=<run.wiff>` and optionally `-DSCIEX_WIFF_MZML_TEST_DATA=<run.mzML>` to run integration tests against a local run)

**Disabled by default (fetched via FetchContent when enabled; requires network or `FETCHCONTENT_SOURCE_DIR_*` override):** WNetAlign/WNet/PyLMCF for `FeatureLinkerWNet` (`-DWITH_WNETALIGN=ON` to enable)

**Always enabled:** Apache Arrow/Parquet (required dependency since 3.6)

## Platform-Specific Build Gotchas

### Windows
- **MSYS/MinGW NOT supported** — must use Visual Studio environment
- **Minimum compiler versions are defined once** in `cmake/min_compiler_versions.cmake`, which both enforces them at configure time and feeds the numbers quoted in the doxygen install docs (via `ALIASES` in `doc/doxygen/Doxyfile.in`). Edit them there, not in the docs
- **64-bit only**. The presets in `CMakePresets.json` build with **Ninja** on every platform, Windows included, so `cmake --preset windows-x64-*` produces a Ninja tree and no `.sln`. Pass `-G "Visual Studio 17 2022" -A x64` on the configure line to get a solution instead
- **Keep build paths short** to avoid path length issues
- **Never mix Release/Debug libraries** — causes stack corruption and segfaults
- The Windows triplets fix the runtime: `windows-x64-debug` uses `x64-windows-static-md` (dependencies in debug and release form, so it is the preset for a Debug or multi-configuration build), the release presets use `x64-windows-static-md-release` (release dependencies only)
- OpenMP requires `/openmp:experimental` flag (set automatically) for SIMD support
- Nested OpenMP (`MT_ENABLE_NESTED_OPENMP`) defaults to OFF on MSVC

### macOS
- **Apple Clang (Xcode) required**; Homebrew for dependencies
- **Xcode 16+ (AppleClang 16+) required** for C++23
- **AppleClang >= 15.0.0**: Requires `-ld_classic` linker flag (set automatically)
- Code signing and notarization required for distribution (see `cmake/MacOSX/README.md`)
- `fix_dependencies.rb` script fixes RPATH for relocatable binaries

### Linux
- Dependencies via the vcpkg presets (`linux-x64-*`, `linux-arm64-*`) or distro packages
- `-fPIC` flag applied automatically for shared library compatibility
- STL debug mode (`_GLIBCXX_DEBUG`) only supported with GCC in Debug builds
- System libraries (libc, libstdc++, libpthread, etc.) excluded from packaging

### Boost
- OpenMS links only Boost's headers (`Boost::boost`), so static and shared Boost installs (distro, Homebrew, vcpkg) work alike
- Do not link compiled Boost libraries (`Boost::regex`, `Boost::iostreams`, ...): a static one has to go into the shared libOpenMS and brings its own link dependencies (#3319)

### Common CMake Issues
- **CMAKE_SIZEOF_VOID_P bug**: Variable vanishes on CMake version updates → delete `CMakeFiles/` and `CMakeCache.txt`, rerun cmake
- **Eigen3 version detection**: Build system handles CMake's version checking quirks with Eigen3 4.0+ automatically

## Testing

- Unit/class tests: `src/tests/class_tests/<lib>/source/`, add to `executables.cmake`; data in `src/tests/class_tests/libs/data/` (prefix files with class name).
- TOPP tests: add to `src/tests/topp/CMakeLists.txt`, data in `src/tests/topp/`.
- Build `all`/`ALL_BUILD` to include tests and `FuzzyDiff` (TOPP tests depend on it).
- Use `NEW_TMP_FILE` for each output file in tests; avoid side effects in comparison macros.
- Run with `ctest`, use `-R` for subset, `-V/-VV` for verbosity, `-C` for multi-config generators.
- Use `FuzzyDiff` for numeric comparisons; keep test data small; use whitelist for unstable lines.
- `START_SECTION` macro pitfalls: wrap template methods with 2+ arguments in parentheses.
- Prefer `TEST_TRUE(expr)`/`TEST_FALSE(expr)` over `TEST_EQUAL(expr, true)`/`TEST_EQUAL(expr, false)` when checking boolean results (clearer intent and better failure messages).
- pyOpenMS tests: `ctest -R pyopenms` or `pytest` with `PYTHONPATH=/path/to/OpenMS-build/pyOpenMS` (run outside the source tree to avoid shadowing).

**Unit test example:**
```cpp
// src/tests/class_tests/openms/source/MyClass_test.cpp
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/PATH/TO/MyClass.h>

START_TEST(MyClass, "$Id$")

MyClass* ptr = nullptr;

START_SECTION(MyClass())
  ptr = new MyClass();
  TEST_NOT_EQUAL(ptr, nullptr)
END_SECTION

START_SECTION(void process(const MSSpectrum&))
  MSSpectrum spec;
  spec.push_back(Peak1D(100.0, 1000.0));
  ptr->process(spec);
  TEST_EQUAL(spec.size(), 1)
END_SECTION

delete ptr;
END_TEST
```

## Coding Conventions

- Indentation: 2 spaces for C++/headers, 4 spaces for Python (PEP 8); no tabs; Unix line endings.
- Spacing: after keywords (`if`, `for`) and around binary operators.
- Braces: opening/closing braces align; use braces even for single-line blocks (trivial one-liners may stay single-line).
- File names: class name matches file name; one class per file; always pair `.h` with `.cpp`.
- Templates: use `_impl.h` only when needed; `.h` must not include `_impl.h`.
- Names: classes/types/namespaces in PascalCase; methods lowerCamel; variables snake_case; private/protected members end with `_`.
- Enums and macros uppercase with underscores; avoid the preprocessor; prefer `enum class`.
- Parameters: lower_case with underscores; document ranges/units.
- File extensions: lowercase, except `ML`/`XML` and `mzData`.
- Use OpenMS primitive types from `OpenMS/CONCEPT/Types.h`.
- No `using namespace` or `using std::...` in headers; allowed in `.cpp`.
- Follow Rule-of-0 or Rule-of-6.
- Accessors: get/set pairs for protected/private members; no reference getters for primitive types.
- Exceptions: derive from `Exception::Base`; throw with file/line/`OPENMS_PRETTY_FUNCTION`; catch by reference; document possible exceptions.
- Doxygen: `@brief` + blank line + details; use `@defgroup/@ingroup`; use `.doxygen` files for free-standing docs; `@todo` includes assignee name.
- Comments: at least ~5% of code, use `//` style, plain English describing the next few lines.
- Each file preamble contains the `$Maintainer:$` marker.
- Formatting: use `./.clang-format` in supporting IDEs.

## Doxygen Documentation Style

OpenMS uses `/** */` block comments with `@` tags (not `\` backslash). `@brief` is **required** (not auto-generated from first line).

**File header (required in every .h file):**
```cpp
// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Your Name $
// $Authors: Original Author, Your Name $
// --------------------------------------------------------------------------
```

**Class documentation:**
```cpp
/**
  @brief An algorithm to decharge features (i.e. as found by FeatureFinder).

  Detailed description goes here after a blank line.
  Can span multiple lines.

  @htmlinclude OpenMS_FeatureDeconvolution.parameters

  @ingroup Analysis
*/
class OPENMS_DLLAPI FeatureDeconvolution : public DefaultParamHandler
```

**Method documentation with parameters:**
```cpp
/**
  @brief Compute a zero-charge feature map from charged features.

  Find putative ChargePairs, then score them and hand over to ILP.

  @param[in] fm_in      Input feature-map
  @param[out] fm_out    Output feature-map (sorted by position)
  @param[in,out] cons   Consensus map modified in place

  @return The number of charge groups found

  @throws Exception::MissingInformation if RT/MZ data missing
  @throws Exception::InvalidParameter if threshold < 0

  @note The original sequence is saved as MetaValue.
  @warning This method modifies fm_out in place.
*/
Size compute(const FeatureMap& fm_in, FeatureMap& fm_out, ConsensusMap& cons);
```

**Parameter direction tags:** Always use `[in]`, `[out]`, or `[in,out]` for all parameters.

**Grouping constructors/destructors:**
```cpp
/** @name Constructors and Destructors
*/
//@{
/// Default constructor
FeatureDeconvolution();

/// Copy constructor
FeatureDeconvolution(const FeatureDeconvolution& source);

/// Destructor
~FeatureDeconvolution() override;
//@}
```

**Simple inline documentation:** Use `///` for brief single-line docs:
```cpp
/// Fragment mass tolerance for spectrum comparisons
double fragment_mass_tolerance_;

/// Is fragment mass tolerance given in ppm (or Da)?
bool fragment_tolerance_ppm_;
```

**Common Doxygen tags:**
| Tag | Usage |
|-----|-------|
| `@brief` | Required first line summary |
| `@param[in/out]` | Parameter with direction |
| `@return` | Return value description |
| `@throws` / `@exception` | Exceptions that may be thrown |
| `@note` | Important notes |
| `@warning` | Warnings about usage |
| `@ingroup` | Category grouping (e.g., `Analysis_ID`) |
| `@see` | Cross-references |
| `@todo` | Include assignee name: `@todo JohnDoe fix this` |

**Naming examples:**
│   ├── openms/           # Core C++ library
│   │   ├── include/OpenMS/  # Headers (.h)
│   │   └── source/          # Implementation (.cpp)
│   ├── openms_cli/       # TOPP tool framework (TOPPBase, ToolHandler, ...)
│   ├── openswathalgo/    # OpenSWATH algorithms
│   ├── topp/             # Command-line tools (TOPP)
│   ├── pyOpenMS/         # Python bindings (nanobind)
│   │   ├── bindings/        # Hand-maintained nanobind C++ binding files
│   │   │   └── type_casters/# Custom nanobind type casters
│   │   ├── pyopenms/addons/ # Pure Python addon methods
│   │   └── tests/        # Python tests
│   └── tests/
│       ├── class_tests/openms/source/  # C++ unit tests
│       └── topp/         # TOPP integration tests
├── cmake/                # CMake modules
├── doc/                  # Documentation source
└── share/OpenMS/         # Runtime data files
```

## Code Style (with Examples)

**Naming conventions:**
```cpp
// Classes/Types/Namespaces: PascalCase
class FeatureMap;
namespace OpenMS { }

// Methods: lowerCamelCase
void processSpectrum();

// Variables: snake_case
int peak_count = 0;

// Private/protected members: trailing underscore
double intensity_;

// Enums/macros: UPPER_SNAKE_CASE
enum class Status { RUNNING, COMPLETE };
#define OPENMS_DLLAPI
```

**File structure:**
```cpp
// MyClass.h - Header file
#pragma once
#include <OpenMS/KERNEL/MSSpectrum.h>

namespace OpenMS
{
  class OPENMS_DLLAPI MyClass  // Export macro required
  {
  public:
    MyClass();
    void process(const MSSpectrum& spectrum);

  private:
    double threshold_;  // Trailing underscore
  };
}

// MyClass.cpp - Implementation file
#include <OpenMS/PATH/TO/MyClass.h>
using namespace OpenMS;  // OK in .cpp files

MyClass::MyClass() : threshold_(0.0) {}

void MyClass::process(const MSSpectrum& spectrum)
{
  // 2-space indentation, braces on own lines
  if (spectrum.empty())
  {
    OPENMS_LOG_WARN << "Empty spectrum\n";  // Use logging macros
    return;
  }
}
```

## C++ Guide (OpenMS-specific)

- `OPENMS_DLLAPI` on all non-template exported classes/structs/functions/vars; not on templates; include in friend operator declarations.
- Use OpenMS logging macros and `OpenMS::LogStream`; avoid `std::cout/err` directly.
- Use `ProgressLogger` in tools for progress reporting.
- Avoid `std::endl` for performance; prefer `\n`.
- Prefer `OpenMS::StringUtils` (`toStr`, `toInt32`/`toInt64`/`toDouble`/`toFloat`, ...) over stream operators for numeric formatting and parsing (precision and speed); OpenMS uses `std::string`/`std::string_view` throughout, not a custom String class.
- File names in a `std::string` are UTF-8. Never hand them to a narrow (`char`) file API: on Windows those interpret the bytes in the ANSI code page, so files with non-ASCII names (e.g. Chinese, or umlauts outside the code page) cannot be opened (#11043). Review new and changed code for this:
  - Streams: `std::ifstream in(to_path(filename));` (also for `ofstream`/`fstream` and `.open()`), never `std::ifstream in(filename)` or `filename.c_str()`.
  - `std::filesystem::path`: build it with `to_path(filename)` (`OpenMS/SYSTEM/PathUtils.h`), never from a `std::string` directly or implicitly (`fs::path p = filename;`, passing a string to a function taking `const fs::path&`); convert back with `from_path()`/`from_path_generic()`, never `path::string()`/`generic_string()`.
  - C APIs: `PathUtils::fopen()` instead of `fopen()`, `PathUtils::getEnv()` instead of `getenv()`; for third-party libraries that take `const char*` paths, use their wide-character variant on Windows (e.g. `gzopen_w`), as the existing callers do.
  - File names written into a file that another program reads (e.g. the parameter file of a search engine): `PathUtils::forExternalProgram(name)` if that program reads them in the ANSI code page, as native Windows programs do (e.g. Comet). For a Java tool, keep the names UTF-8 and pass `JavaInfo::utf8Option()` to the JVM instead. File names on its command line need nothing: `ExternalProcess` passes them as UTF-16.
  - File names read from a text file that a user or another program wrote (e.g. an experimental design): convert them with `from_path(to_path(name))` before comparing them with other names or appending them to a directory. On Windows the file may be in the ANSI code page, and `to_path()` reads a name that is not valid UTF-8 in that code page.
  - New file formats or readers/writers: add a store/load case with a non-ASCII file name to `UnicodeFileNames_test` (the Windows class tests run without the UTF-8 manifest, so they catch narrow-API use).
- Use `Size`/`SignedSize` for STL `.size()` values.
- Avoid pointers; prefer references.
- Prefer forward declarations in headers; include only base class headers, non-pointer members, and templates.

## TOPP Tool Development

- Add new tool source (e.g., `src/topp/<Tool>.cpp`) and register in `src/topp/executables.cmake`.
- Declaring it with `openms_topp_tool(<Tool> "<Category>")` also registers it: the build generates the
  tool registry `share/OpenMS/TOOLS/OpenMS.tsv` from those declarations, so `ToolHandler` lists it and
  Doxygen help output is generated. There is no separate registry file to edit.
- The same macros (`cmake/topp_tool_macros.cmake`) are installed with the CLI layer as
  `OpenMSToolMacros.cmake`, which `OpenMSConfig.cmake` includes for `COMPONENTS CLI`: add-ons
  (OpenMS-TOPP-GUI, OpenMS-MetaProSIP, OpenMS-TopDown) register their tools with them, so keep their
  signatures stable (`check_tool_macros.cmake` and `src/tests/external` test them).
- The classes in `ANALYSIS/TOPDOWN` (`SpectralDeconvolution`, `DeconvolvedSpectrum`, `PeakGroup`,
  `PeakGroupScoring`, `FLASHHelperClasses`) are also the API of the add-on OpenMS-TopDown: do not remove
  public members because nothing in OpenMS calls them. Before changing them, run the "Build and Test"
  workflow of OpenMS-TopDown with `core_ref` set to your branch of OpenMS/OpenMS.
- Define parameters in `registerOptionsAndFlags_()`; read with `getStringOption_` and related helpers.
- Document the tool and add to `doc/doxygen/public/TOPP.doxygen` where applicable.
- Add TOPP tests in `src/tests/topp/CMakeLists.txt`.

## pyOpenMS Wrapping

- Bindings are hand-maintained nanobind C++ files in `src/pyOpenMS/bindings/bind_<domain>.cpp`. No code generator — edit binding files directly.
- Pick the right `bind_<domain>.cpp` based on the C++ header path (e.g., `KERNEL/` → `bind_kernel.cpp`, `FORMAT/` → `bind_format.cpp`).
- Each class has a `// --- ClassName ---` section comment for navigation.
- Add `nb::class_<OpenMS::MyClass>(m, "MyClass", "docstring")` with `.def()` chains for methods.
- Always add default and copy constructors when available: `.def(nb::init<>())`, `.def(nb::init<const OpenMS::MyClass&>())`.
- Addons in `src/pyOpenMS/pyopenms/addons/` inject pure Python methods at import time via `@addon("ClassName")`.
- Use snake_case for Python-facing names and DataFrame columns.
- Do not add Python-only methods to bindings; use addons or `_dataframes.py` wrappers.
- DataFrame pattern: `get_data_dict()` in addon returns numpy arrays; `get_df()` in `src/pyOpenMS/pyopenms/_dataframes.py` wraps with pandas.
- Type casters in `bindings/type_casters/` handle C++ ↔ Python type conversion (std::string ↔ str, DPosition, DataValue, etc.).
- Keep addons minimal; avoid redundant aliases.
- Performance-critical methods should be C++ lambdas in the binding files rather than Python addons.
- All domain modules use `NB_DOMAIN "pyopenms"` for cross-module type sharing.
- See `src/pyOpenMS/README_WRAPPING_NEW_CLASSES.md` for the full wrapping guide.
- Build and test:
  ```bash
  cmake --build OpenMS-build --target pyopenms -j$(nproc)
  cd /tmp && PYTHONPATH=.../OpenMS-build/pyOpenMS python3 -m pytest .../src/pyOpenMS/tests/ -v
  ```

## Change-Impact Checklist

- New C++ class: add `.h`/`.cpp`, Doxygen docs, class test, `OPENMS_DLLAPI`, register in CMake lists.
- C++ API change: update nanobind bindings/addons, pyOpenMS tests, and relevant docs; tag commits with `API` as needed.
- New/changed TOPP tool: declare in `src/topp/executables.cmake` with its category, add docs, add TOPP tests and data.
- Parameter or I/O change: update tool docs/CTD and tests; use `PARAM`/`IO` commit tags (the `CHANGELOG` entry is generated automatically, see below).
- File format change: update `FileHandler::NamesOfTypes[]`, schemas/validators, and tests.

## Contribution Workflow and Commit Messages

- Development follows Gitflow; use forks and open PRs against `develop`.
- Build locally and run the relevant tests before opening a PR (see Critical Constraints).
- Commit format: `[TAG1,TAG2] short summary` (<=120 chars, <=80 preferred), blank line, longer description, and `Fixes #N`/`Closes #N` when applicable.
- Commit tags: NOP, DOC, COMMENT, API, INTERNAL, FEATURE, FIX, TEST, FORMAT, PARAM, IO, LOG, GUI, RESOURCE, BUILD.
- PR checklist: update `AUTHORS`, run/extend tests, update pyOpenMS bindings when needed.
- Do not add `CHANGELOG` entries in PRs: they are generated automatically once per week by a GitHub Action (`.github/workflows/changelog-sync.md`), which opens a `[changelog-sync]` PR from the merged changes. Clear commit messages and tags (`API`, `PARAM`, `IO`, `FEATURE`, `FIX`) are what it works from.
- Minimize pushes on open PRs (CI is heavy).
- Run clang-format for local style checks.

**Commit message example:**
**Formatting rules (C++):**
- 2 spaces indentation, no tabs (Python uses 4 spaces per PEP 8)
- Unix line endings (LF)
- Braces on their own lines, aligned
- Space after keywords (`if`, `for`, `while`)
- Always use braces, even for single-line blocks

## Testing Patterns

**Unit test structure:**
```cpp
// src/tests/class_tests/openms/source/MyClass_test.cpp
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/PATH/TO/MyClass.h>

START_TEST(MyClass, "$Id$")

MyClass* ptr = nullptr;

START_SECTION(MyClass())
  ptr = new MyClass();
  TEST_NOT_EQUAL(ptr, nullptr)
END_SECTION

START_SECTION(void process(const MSSpectrum&))
  MSSpectrum spec;
  spec.push_back(Peak1D(100.0, 1000.0));
  ptr->process(spec);
  TEST_EQUAL(spec.size(), 1)
END_SECTION

delete ptr;
END_TEST
```

**Adding tests:**
1. Create `src/tests/class_tests/openms/source/ClassName_test.cpp`
2. Add to `src/tests/class_tests/openms/executables.cmake`
3. Use `NEW_TMP_FILE(filename)` for temp output files
4. Test data goes in `src/tests/class_tests/libs/data/` (prefix with class name)

## Git Workflow

**Commit message format:**
```
[TAG1,TAG2] Short summary (<=80 chars preferred)

Longer description explaining why, not what.

Fixes #123
```

## Debugging and Profiling

- Linux: use `ldd` to inspect shared libs; `nm -C` for symbols; `perf`/`hotspot` for profiling.
- Windows: Dependency Walker or `dumpbin /DEPENDENTS` and `dumpbin /EXPORTS`.
- Memory checks: AddressSanitizer or valgrind with `tools/valgrind/openms_external.supp`.
**Valid tags:** `NOP`, `DOC`, `COMMENT`, `API`, `INTERNAL`, `FEATURE`, `FIX`, `TEST`, `FORMAT`, `PARAM`, `IO`, `LOG`, `GUI`, `RESOURCE`, `BUILD`

**Branch workflow:**
- Fork the repo, branch from `develop`
- Open PRs against `develop` (Gitflow)
- Minimize pushes on open PRs (CI is resource-heavy)

## Change Impact Checklist

When you change | Also update
----------------|------------
C++ class (new) | Add `.h`/`.cpp`, Doxygen docs, class test, `OPENMS_DLLAPI`, CMake registration
C++ API | nanobind bindings (`bind_<domain>.cpp`), pyOpenMS addons, tests, docs
TOPP tool (new) | `src/topp/executables.cmake` (name + category), docs, TOPP tests
Parameters | Tool docs, CTD, tests (not `CHANGELOG`; it is generated weekly)
File format | `FileHandler::NamesOfTypes[]`, schemas, tests

## pyOpenMS Wrapping

**Key files:**
- Nanobind bindings: `src/pyOpenMS/bindings/bind_<domain>.cpp` (13 domain files)
- Type casters: `src/pyOpenMS/bindings/type_casters/`
- Python addons: `src/pyOpenMS/pyopenms/addons/`
- Wrapping guide: `src/pyOpenMS/README_WRAPPING_NEW_CLASSES.md`

**Common patterns:**
```python
# In pyopenms/addons/myclass.py - inject Python-only methods
from pyopenms.addons import addon

@addon("MyClass")
def get_df(self):
    """Return pandas DataFrame."""
    import pandas as pd
    return pd.DataFrame(self.get_data_dict())
```

**Gotchas:**
- Always add default and copy constructors: `.def(nb::init<>())`, `.def(nb::init<const OpenMS::MyClass&>())`
- Use lambdas for explicit control over method wrapping
- Use snake_case for Python-facing names

## Verification Commands

After making changes, verify with:
```bash
# Check formatting
clang-format --dry-run -Werror <changed-files>

# Run relevant tests
ctest -R <ClassName> -V

# For pyOpenMS changes
cd OpenMS-build && ctest -R pyopenms -V
```

## Key Documentation

**In-repo docs:**
- `README.md` - Project overview
- `CONTRIBUTING.md` - Contribution guidelines
- `src/pyOpenMS/README.md` - pyOpenMS development
- `src/pyOpenMS/README_WRAPPING_NEW_CLASSES.md` - Wrapping guide

**Online resources:**
- [OpenMS Documentation](https://openms.readthedocs.io/en/latest)
- [pyOpenMS API Reference](https://pyopenms.readthedocs.io/en/latest/apidocs/index.html)
- [Developer Coding Conventions](https://archive.openms.de/openms/Documentation/release/latest/html/developer_coding_conventions.html)
- [How to Write Tests](https://archive.openms.de/openms/Documentation/release/latest/html/developer_how_to_write_tests.html)
- [GitHub Wiki](https://github.com/OpenMS/OpenMS/wiki)

## Common Gotchas

1. **Template methods with 2+ args in tests**: Wrap in parentheses for `START_SECTION`
2. **pyOpenMS tests shadow imports**: Run from outside source tree with `PYTHONPATH` set
3. **Windows paths**: Keep build paths short; use 64-bit only
4. **FuzzyDiff for numeric tests**: Build `all`/`ALL_BUILD` to include it

## Debugging Tips

```bash
# Linux: inspect shared libraries
ldd /path/to/binary
nm -C /path/to/library.so | grep MySymbol

# Memory checking
valgrind --suppressions=tools/valgrind/openms_external.supp ./MyTest

# Profile with perf
perf record -g ./MyTool input.mzML
perf report
```

## External Projects and Examples

- Example external CMake project: `share/OpenMS/examples/external_code/`.
- External test project: `src/tests/external/`.
- Use the same compiler/generator as OpenMS; set `OpenMS_DIR` when configuring. For an OpenMS built with vcpkg, also pass its `CMAKE_TOOLCHAIN_FILE`, `VCPKG_INSTALLED_DIR` and `VCPKG_TARGET_TRIPLET` (as the installed-consumer tests in `src/tests/CMakeLists.txt` do).
- `find_package(OpenMS CONFIG)` provides the imported targets `OpenMS::OpenMS`, `OpenMS::OpenSwathAlgo` and
  `OpenMS::OpenMS_CLI` (the TOPP tool framework: TOPPBase, ToolHandler, ...; TOPP-style tools link this one
  and request `COMPONENTS CLI`); every installed target also has its un-namespaced alias (`OpenMS`,
  `OpenSwathAlgo`; `OpenMS_CLI` when that layer is installed).
- The installed package is layered (`cmake/install_macros.cmake`): core (export set `OpenMSTargets`, install
  components `library`/`cmake`) and CLI (`OpenMSCLITargets`, `library_cli`/`cmake_cli`); headers have their own
  `<target>_headers` components. `openms_add_library(... EXPORT_SET <set>)` selects the layer. An installation
  may stop at any layer (the pyOpenMS wheels install the core layer only); `OpenMSConfig.cmake` includes the
  target files that exist and sets `OpenMS_CLI_FOUND`. The CLI layer also carries the TOPP tool macros
  (`OpenMSToolMacros.cmake`, a copy of `cmake/topp_tool_macros.cmake`, written and installed by
  `openms_export_targets()`), included for `COMPONENTS CLI`. The GUI layer (`OpenMS::OpenMS_GUI`) comes from
  OpenMS-TOPP-GUI with a CMake package of its own (`OpenMSGUI`, export set `OpenMSGUITargets`); installed into
  the same prefix, `COMPONENTS GUI` delegates to it and sets `OpenMS_GUI_FOUND`/`OpenMS_WITH_GUI`; without
  that component, the GUI layer's `OpenMSGUITargets.cmake` (of the same version) is included directly, without
  a Qt lookup, and sets `OpenMS_WITH_GUI` (as before the split; `OpenMS_IGNORE_GUI_LAYER` opts out). Keep the
  version and install directories of both repositories in step. When adding a library or an install component,
  keep the layer's library and cmake components together, and update `CPACK_COMPONENTS_ALL` in
  `cmake/package_deb.cmake`/`package_rpm.cmake` and the consumer fixture in `src/tests/CMakeLists.txt`.
  `src/tests/package_layers` exercises the macros and the package template with stub libraries
  (including a stub OpenMSGUI package, with and without `COMPONENTS GUI`) in seconds.

## CI, Packaging, and Containers

- CI runs in GitHub Actions; CDash collects nightly results.
- PR commands: `/reformat`.
- Container images: see `dockerfiles/README.md` and GHCR packages.
- macOS code signing/notarization: see `cmake/MacOSX/README.md`.

## Documentation Links (External)

### OpenMS Docs
- http://www.openms.org/
- http://www.OpenMS.de
- https://openms.readthedocs.io/en/latest
- https://archive.openms.de/openms/Documentation/release/latest/html/index.html
- https://archive.openms.de/openms/Documentation/nightly/latest/html/index.html
- http://www.openms.de/current_doxygen/html/
- https://pyopenms.readthedocs.io/en/latest/index.html
- https://pyopenms.readthedocs.io/en/latest/apidocs/index.html
- https://archive.openms.de/openms/OpenMSInstaller/
- https://archive.openms.de/openms/OpenMSInstaller/nightly/
- http://www.psidev.info/

### Doxygen Developer Pages (release/latest)
- https://archive.openms.de/openms/Documentation/release/latest/html/developer_tutorial.html
- https://archive.openms.de/openms/Documentation/release/latest/html/developer_coding_conventions.html
- https://archive.openms.de/openms/Documentation/release/latest/html/developer_cpp_guide.html
- https://archive.openms.de/openms/Documentation/release/latest/html/developer_how_to_write_tests.html
- https://archive.openms.de/openms/Documentation/release/latest/html/howto_commit_messages.html
- https://archive.openms.de/openms/Documentation/release/latest/html/developer_faq.html

### Developer Workflow and Contribution
- https://github.com/OpenMS/OpenMS
- https://github.com/OpenMS/OpenMS/issues
- https://github.com/OpenMS/OpenMS/wiki#-for-developers
- https://github.com/OpenMS/OpenMS/wiki/Coding-conventions
- https://github.com/OpenMS/OpenMS/wiki/Write-tests
- https://github.com/OpenMS/OpenMS/wiki/pyOpenMS#wrap
- https://pyopenms.readthedocs.io/en/latest/community/wrapping_workflows_new_classes.html
- https://openms.readthedocs.io/en/latest/manual/contribute/pull-request-checklist.html
- https://github.com/OpenMS/OpenMS/wiki/Pull-Request-Checklist
- https://github.com/OpenMS/OpenMS/wiki/Preparation-of-a-new-OpenMS-release#release_developer
- http://nvie.com/posts/a-successful-git-branching-model/
- https://help.github.com/articles/fork-a-repo
- https://help.github.com/articles/syncing-a-fork
- https://help.github.com/articles/using-pull-requests
- http://cdash.seqan.de/index.php?project=OpenMS
- https://github.com/OpenMS/OpenMS/tags

### Build/Install Guides
- https://archive.openms.de/openms/Documentation/release/latest/html/install_linux.html
- https://archive.openms.de/openms/Documentation/release/latest/html/install_mac.html
- https://archive.openms.de/openms/Documentation/release/latest/html/install_win.html
- https://github.com/OpenMS/THIRDPARTY
- https://pkgs.org/search/?q=openms
- http://manpages.ubuntu.com/manpages/hardy/man1/ctest.1.html
- http://www.cmake.org
- http://cmake.org/
- https://visualstudio.microsoft.com/de/downloads/?q=build+tools
- http://www.7-zip.org/
- https://developer.apple.com/xcode/
- https://brew.sh/
- http://www.OpenMS.de/download/

### Coding and Tooling
- https://clang.llvm.org/docs/ClangFormat.html
- https://devblogs.microsoft.com/cppblog/clangformat-support-in-visual-studio-2017-15-7-preview-1/
- https://git-scm.com/
- http://www.doxygen.org
- http://www.doxygen.org/index.html
- https://llvm.org/builds/
- https://docs.microsoft.com/en-us/cpp/error-messages/compiler-errors-1/compiler-error-c2471?view=msvc-170
- https://nanobind.readthedocs.io/

### Testing and Profiling Tools
- https://openms.readthedocs.io/en/latest/manual/develop/adding-new-tool-to-topp.html
- https://perf.wiki.kernel.org/index.php/Main_Page
- https://github.com/KDAB/hotspot
- http://sandsoftwaresound.net/perf/perf-tutorial-hot-spots/
- http://valgrind.org/docs/manual/
- https://github.com/cbielow/wintime
- http://www.dependencywalker.com/

### Packaging and Containers
- https://github.com/orgs/OpenMS/packages
- https://github.com/OpenMS/NSIS
- http://miktex.org/
- https://graphviz.org (optional; only needed for the `doc_dot` documentation target with all dot graphs)
