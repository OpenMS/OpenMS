# pyopenms

pyOpenMS is a Python library for the analysis of mass spectrometry data. It uses nanobind for C++ bindings to the OpenMS C++ library. To see which classes and functions are currently wrapped, check the `bindings/bind_*.cpp` files or consult our [API documentation](https://pyopenms.readthedocs.io/en/latest/apidocs/index.html).

Additionally, it provides convenience functions for plotting and converting from/to DataFrames or NumPy/pyarrow arrays.

For binding-specific development guidance, see [the wrapping guide](README_WRAPPING_NEW_CLASSES.md) and the [thread-safety contract](THREAD_SAFETY.md).

## Build Instructions

There are two main ways to build pyOpenMS:

### 1. Standalone Build with `uv` (For Users and Distribution)

**Prerequisites:**

- A **built OpenMS library** (the C++ library must be compiled or installed first)
- OpenMS build directory or installation

**Required CMake Variables:**

If OpenMS is not installed system-wide, you may need to specify:

- `-DOpenMS_DIR="/path/to/OpenMS-build"` - Path to OpenMS build/install directory with CMake config files
- `-DCMAKE_PREFIX_PATH="/path/to/libxml2;/path/to/other/deps"` - Semicolon-separated paths to dependencies

Depending on how OpenMS was built, you may also need:

- `-DOpenMP_ROOT="/path/to/openmp"` - Path to OpenMP installation (e.g., libomp on macOS)

#### Usage

The recommended way to build pyOpenMS as a standalone Python package is using `uv`:

```bash
# Install uv if you don't have it
pip install uv

# Build wheel from the OpenMS/src/pyOpenMS directory
cd src/pyOpenMS
uv build  # add py-build-cmake options here to discover OpenMS+deps and tweak compilation options

# Install the wheel
pip install dist/pyopenms-*.whl
```

This method uses the PEP 517 build system defined in `pyproject.toml` and will:

- Automatically discover or download an OpenMS installation
- Handle all build dependencies
- Create a distributable wheel package

### 2. In-Tree Development Build with CMake (For OpenMS Developers)

When developing OpenMS and pyOpenMS together, use the integrated CMake build from the same build
directory as OpenMS.

**Prerequisites:**

We recommend using uv which will be looked up at CMake configure time and creates a nice venv for you
automatically.

```bash
# Clone OpenMS to e.g. OpenMS-source
# gh repo clone OpenMS/OpenMS OpenMS-source

# Familiarize with OpenMS C++ build settings

# Install uv
pipx install uv
```

**Build Commands:**

```bash
# Optional: Create a .python-version file in /path/to/OpenMS-source/src/pyOpenMS to steer the python version used by UV
echo "3.12" > /path/to/OpenMS-source/src/pyOpenMS/.python-version

# CMake Configure from your OpenMS build directory (e.g., OpenMS-build/)
# If you have not yet set up an OpenMS build directory, you need to create one first and probably also want to configure
# some OpenMS C++ related build options.
cd /path/to/OpenMS-build
cmake -DPYOPENMS=ON /path/to/OpenMS-source

# UV will create a .venv under /path/to/OpenMS-build/pyOpenMS/.venv with an appropriate python and
# all python build dependencies and sets the CMake Cache variable Python_EXECUTABLE to the corresponding python exe

# Build pyOpenMS
cmake --build . --target pyopenms # or pyopenms_wheel if you want to build wheels, too
```

**Optional CMake Configuration:**

In addition to the usual CMake options you can set for the OpenMS C++ toolkit, enabling pyopenms offers the following:

- `-DPython_EXECUTABLE="/path/to/python"` - Specify Python interpreter
- `-DNO_DEPENDENCIES=ON`- When not distributing a wheel, you can use this to avoid copying dependencies into the pyopenms build folder. Make sure that the pyopenms shared modules find their dependencies at the original places with correct RPATH/INSTALL_NAME_DIR CMake settings.
- `-DWITH_UV=OFF` - Do not use uv to create a new venv. If disabled, make sure the found (or specified, see Python_EXECUTABLE) Python executable has access to all required dependencies.
- `-DPYOPENMS_UV_PYTHON_VERSION=3.12` - Specify the python version that uv should use to create the venv. This will decide with which python version the extension module and the pyopenms wheel will be compatible with. Note: If such a python version is not available on the system, uv will download it for you.
- `-DPYOPENMS_GENERATE_STUBS=OFF` - Do not generate the `.pyi` stub files (type information) for the `pyopenms` package (default: `ON`). If stubs cannot be generated, a wheel build stops with an error, and a local build turns stub generation off with a warning.
- `-DPYOPENMS_STABLE_ABI_VERSION=3.11` - The CPython stable-ABI floor of a split-mode build (`PYOPENMS_SPLIT_MODE=ON`). It defaults to `abi3_minimum_cpython_version` in `pyproject.toml`, which also sets the wheel's `cp<N>-abi3` tag; keep the two in step.

**Available CMake Targets when `PYOPENMS=ON`:**

| Target | Description |
|--------|-------------|
| `pyopenms` | Main target: builds complete pyOpenMS module (runs all sub-targets) |
| `pyopenms_compile` | Compile all C++ nanobind extension modules (13 domain modules + main + arrow) |
| `_pyopenms_kernel`, `_pyopenms_chemistry`, etc. | Individual domain module targets |
| `pyopenms_copy_deps` | Copy OpenMS libraries to pyOpenMS build directory (when `NO_DEPENDENCIES=OFF`) |
| `pyopenms_fix_deps` | Fix library dependencies on macOS (when `NO_DEPENDENCIES=OFF`) |
| `pyopenms_wheel` | Package pyOpenMS as a wheel file (depends on `pyopenms`, creates wheel in `$BUILDDIR/pyopenms_wheels/`) |

### 3. Building Distributable Wheels

Building wheels that can be installed on other machines requires bundling shared library dependencies
and rewriting library paths. This is more involved than a simple development build.

#### How the `pyopenms_wheel` target works

The `pyopenms_wheel` CMake target does **not** recompile anything. It runs `python -m build --wheel`
in **prebuilt mode**, passing the already-compiled extension modules from the build directory:

```
cmake --build . --target pyopenms_wheel
```

Under the hood, this invokes py-build-cmake with:
- `PYOPENMS_USE_PREBUILT=ON` — skip C++ compilation, reuse existing `.so`/`.pyd` files
- `PYOPENMS_PREBUILT_DIR=$BUILDDIR/pyOpenMS` — path to the compiled modules
- `NO_DEPENDENCIES=ON` — don't copy OpenMS libraries into the package (wheel repair tools handle this)

The resulting wheel is written to `$BUILDDIR/pyopenms_wheels/`.

#### Wheel repair: bundling shared libraries

The raw wheel from `pyopenms_wheel` does **not** contain OpenMS shared libraries — it only has the
nanobind extension modules. To create a self-contained, distributable wheel, you must run a
platform-specific wheel repair tool that copies shared libraries into the wheel and rewrites
library paths:

| Platform | Tool | Command |
|----------|------|---------|
| Linux | `auditwheel` | `auditwheel repair -w repaired/ dist/pyopenms-*.whl` |
| macOS | `delocate` | `delocate-wheel --require-archs arm64 -w repaired/ -v dist/pyopenms-*.whl` |
| Windows | `delvewheel` | `delvewheel repair -w repaired/ dist/pyopenms-*.whl` |

**macOS note:** The `-L` flag in `delocate-wheel` specifies a destination subdirectory *inside the
wheel*, **not** a library search path. Use `--require-archs` and `-w` for the output directory.

**Windows note:** You may need `--add-path` to point delvewheel at the directories containing the
OpenMS DLLs and the DLLs of its dependencies: the `bin/` directory of the dependency prefix, e.g.
`vcpkg_installed/<triplet>/bin` for a vcpkg build.

For the repair tools to find the OpenMS shared libraries, they must be discoverable via standard
library search paths (`LD_LIBRARY_PATH`, `DYLD_LIBRARY_PATH`, system paths) or the libraries must
be installed to a standard location. When building with `PYOPENMS_PREPARE_WHEEL_REPAIR=ON`, the
extension modules' RPATHs are set to `$ORIGIN` so that repair tools can properly rewrite them.

#### Using cibuildwheel (recommended for CI)

For automated multi-platform wheel building, use [cibuildwheel](https://cibuildwheel.pypa.io/).
The project includes a full cibuildwheel configuration in `pyproject.toml` and a CI workflow at
`.github/workflows/pyopenms-wheels-cibuildwheel.yml`.

The CI workflow follows this pattern for each platform:

1. Build and install OpenMS C++ library, configured with `-DOPENMS_PYTHON_WHEEL=ON`
2. Run cibuildwheel **once**, for CPython 3.11 only:
   - Creates an isolated build environment
   - Runs py-build-cmake (which finds the installed OpenMS and compiles the nanobind modules)
   - Runs the platform-specific wheel repair tool to bundle shared libraries
   - Tests the repaired wheel: `check_bindings.py --installed` (every extension module imports),
     then pytest with `PYOPENMS_WHEEL_ISOLATED=1`
3. Audit the repaired wheel with `tools/ci/check_wheel_native_isolation.py`
4. Test that one wheel on every supported Python version in a separate job

`OPENMS_PYTHON_WHEEL=ON` builds a core library for the wheel only: Arrow (with S3 support, which
is then required) must be linked statically, `libOpenMS` exports only the OpenMS and OpenSwath
symbols and keeps those of its static dependencies (Arrow, Parquet, the AWS SDK, ...) private, and
the C++ tests are not built. With these private copies, a PyArrow
installed next to the wheel need not have the Arrow version of the wheel. `check_wheel_native_isolation.py` fails if the wheel bundles a library other than the
OpenMS ones and the OpenMP and compiler runtimes, or if a library in it exports the symbols of a private
dependency. `PYOPENMS_WHEEL_ISOLATED=1` makes the PyArrow S3 coexistence test fail instead of skip
when PyArrow has no S3 support.

The extension modules are built in nanobind's **split mode** against the CPython
3.11 stable ABI, so each platform produces a single `cp311-abi3` wheel that serves
3.11 and every later version, instead of one wheel per interpreter. nanobind's
version-specific runtime lives in the separate `nanobind-backend` package, which is
therefore a runtime dependency. `.github/workflows/python_versions.json` is the
list of versions the wheel is *tested* on; the version it is *compiled* for comes
from `abi3_minimum_cpython_version` in `pyproject.toml`.

Split mode needs CMake 3.26 or newer (for `Development.SABIModule`). Configure with
`-DPYOPENMS_SPLIT_MODE=OFF` to build interpreter-specific modules locally instead;
that mode must not be packaged as a wheel, since the wheel is tagged `abi3`.

**Debug builds:** The bindings and `nanobind-backend` must also use compatible C++
platform ABIs. The official Windows backend uses the Release `/MD` runtime.
MSVC Debug builds (`/MDd`) and builds with `_GLIBCXX_DEBUG` are incompatible with
the official backend; nanobind rejects them at import time. For these
configurations, set `-DPYOPENMS_SPLIT_MODE=OFF` so the nanobind runtime is compiled
together with the bindings using matching Debug settings. CMake does not select
this fallback automatically. Use a clean build directory when switching modes.

Ordinary Linux/macOS Debug builds that only add debug symbols or reduce
optimization can generally keep split mode enabled. Python's stable ABI does not
remove these C++ compatibility requirements. Keeping split mode for incompatible
Debug configurations requires building and selecting a matching custom backend;
see [nanobind's split-mode limitations](https://nanobind.readthedocs.io/en/latest/split_mode.html#limitations).

Key cibuildwheel settings (in `pyproject.toml`):

```toml
[tool.cibuildwheel.linux]
# Stock manylinux images; OpenMS and its static vcpkg dependencies are built in the
# same image first (tools/ci/build_openms_manylinux.sh)
manylinux-x86_64-image = "quay.io/pypa/manylinux_2_34_x86_64"
repair-wheel-command = ["auditwheel repair -w {dest_dir} {wheel}"]

[tool.cibuildwheel.macos]
repair-wheel-command = ["delocate-wheel --require-archs {delocate_archs} -w {dest_dir} -v {wheel}"]

[tool.cibuildwheel.windows]
before-build = "pip install delvewheel"
repair-wheel-command = ["delvewheel repair -w {dest_dir} {wheel}"]
```

#### Common pitfalls

- **Missing `.so` files in wheel:** If `install(TARGETS)` uses `COMPONENT` incorrectly, CMake
  silently installs nothing. The `COMPONENT` keyword must be specified per target type
  (`LIBRARY DESTINATION ... COMPONENT python_modules`), not as a trailing keyword.
- **macOS library paths:** Build OpenMS and wheels in the same job/environment. If OpenMS is built
  with absolute install names and then moved, `delocate` cannot find the libraries. Use
  `CMAKE_INSTALL_NAME_DIR` to set stable paths.
- **nanobind domain state:** nanobind uses global state for type/enum registration across modules.
  Never reimport pyopenms by clearing `sys.modules` — this causes "refusing to add duplicate key"
  aborts. Tests must use the module loaded at collection time.
- **Arrow/Parquet in standalone builds:** Arrow must be discoverable
  independently since `OPENMS_ARROW_TARGET` is not exported in `OpenMSConfig.cmake`. The pyOpenMS
  CMakeLists.txt handles this with its own `find_package(Arrow)` fallback.

**Run tests:**

   ```bash
   # With ctest (pyopenms specific tests only)
   cd /path/to/OpenMS-build
   ctest -R pyopenms # add -V for verbose output

   # Or run pytest directly for faster iteration:
   cd /path/to/OpenMS-build/pyOpenMS
   python -m pytest tests/unittests
   python -m pytest tests/integration_tests
   # Note that if you want to make changes to non-compile .py files, you should
   # make these changes in the OpenMS-source folder instead and reconfigure the
   # with CMake from your build directory such that it syncs.
   ```

**Install for development:**

   ```bash
   # in OpenMS-build/pyOpenMS
   pip install -e pyopenms --no-cache-dir --no-binary=pyopenms
   ```

## How pyOpenMS is Built Under the Hood

The build process compiles hand-maintained nanobind C++ binding files:

### Step 1: C++ Compilation and Linking

- **Input:** Hand-maintained `bindings/bind_*.cpp` files (14 files across 13 domains + main)
- **Tools:** C++ compiler (gcc/clang/MSVC), linker, nanobind
- **Output:** Domain-based shared modules: `_pyopenms.*.so` (Linux), `.dylib` (macOS), `.pyd` (Windows)
  - 13 domain modules: `_pyopenms_kernel`, `_pyopenms_chemistry`, `_pyopenms_analysis`, etc.
  - 1 main module: `_pyopenms`
  - 1 Arrow module: `_arrow_zerocopy`
- **What happens:** nanobind C++ code is compiled and linked against OpenMS, OpenSwathAlgo, and Python. All modules share types via `NB_DOMAIN "pyopenms"`.

### Step 2: Addon Injection (at import time)

- **Input:** Pure Python addon files in `pyopenms/addons/`
- **What happens:** When `import pyopenms` runs, the addon system injects Python convenience methods (like `to_df()`, `__repr__()`) into the C++ wrapper classes using the `@addon("ClassName")` decorator.

### Step 3: Dependency Bundling (optional, when `NO_DEPENDENCIES=OFF`)

- **Targets:** `pyopenms_copy_deps`, `pyopenms_fix_deps` (macOS only)
- **What happens:**
  - OpenMS shared libraries are copied to the pyOpenMS module directory
  - On macOS, `install_name_tool` adjusts library paths for relocatability
  - This creates a standalone Python package with all dependencies included

The result is a native Python extension module that can be imported with `import pyopenms`.

## Wrapping New Classes

Bindings are hand-maintained in `bindings/bind_<domain>.cpp` files. See [README_WRAPPING_NEW_CLASSES](./README_WRAPPING_NEW_CLASSES.md) for detailed instructions.

**Quick overview:**

1. Pick the right `bindings/bind_<domain>.cpp` based on the C++ header path
2. Add the `#include` for the C++ header
3. Add `nb::class_<...>(m, "ClassName", "docstring")` with `.def()` chains
4. Rebuild: `cmake --build OpenMS-build --target pyopenms`

## Development Patterns

### Naming Conventions

Use **lowercase snake_case** for all Python-facing names to follow PEP 8:

| Type | Convention | Examples |
|------|------------|----------|
| DataFrame columns | `snake_case` | `precursor_mz`, `native_id`, `ion_mobility` |
| Method names | `snake_case` | `get_peaks()`, `get_data_dict()`, `to_df()` |
| Variables | `snake_case` | `peak_count`, `meta_values` |

**Note**: C++ OpenMS uses camelCase (e.g., `getPrecursorMZ()`), but Python convenience methods
and DataFrame columns should use snake_case for Pythonic consistency.

### DataFrame Export Pattern (get_data_dict + get_df)

To add DataFrame export to a class, implement methods in a pure Python addon file:

1. **`df_columns()`**: Returns list of available column names (for discovery)
2. **`get_data_dict(columns=None)`**: Returns dict of numpy arrays (works without pandas)
3. **`get_df(columns=None)`**: Returns pandas DataFrame (imports pandas lazily)

This pattern ensures:

- Users without pandas can still access data via `get_data_dict()`
- Column selection happens at the data extraction level for efficiency
- All DataFrame logic is in one place (the addon)

**Example addon** (`pyopenms/addons/myclass.py`):

```python
from pyopenms.addons import addon

@addon("MyClass")
def df_columns(self, columns='default'):
    """Returns list of column names that to_df() would produce."""
    cols = ['mz', 'intensity']
    if columns == 'all':
        cols.append('extra_data')
    return cols

@addon("MyClass")
def get_data_dict(self, columns=None):
    """Returns dict of numpy arrays for DataFrame conversion."""
    import numpy as np
    requested = set(columns) if columns is not None else None

    def want(col):
        return requested is None or col in requested

    data = {}
    if want('mz'):
        data['mz'] = self.get_mz_array()
    if want('intensity'):
        data['intensity'] = self.get_intensity_array()
    return data

@addon("MyClass")
def get_df(self, columns=None):
    """Returns pandas DataFrame."""
    import pandas as pd
    return pd.DataFrame(self.get_data_dict(columns=columns))
```

**Standalone utility functions** are kept in `pyopenms/_dataframes.py`:

- `peptide_identifications_to_df()`: Convert PeptideIdentification list to DataFrame
- `update_scores_from_df()`: Update scores in PeptideIdentifications from DataFrame

### Adding Pythonic Methods

Common methods to add for container-like classes:

- `__len__()`: Return `self.size()` or similar
- `__repr__()`: Return `f"ClassName(key_prop={value}, ...)"` with important properties
- `__str__()`: Delegate to `__repr__()` or return simpler output
- `get_data()`: Return safe copy of data (for DataArray classes)
- `data_view()`: Return zero-copy writable view (empty ndarray if empty, document lifetime). Note: `get_data_mv()` is a deprecated alias.

### Zero-copy API Naming Conventions

The prefix is the ownership contract: anything called `get_*` (or `getX()`)
returns a copy the caller owns; aliasing accessors never carry the `get_`
prefix and end in `_view`, `_views`, or `_struct` (see `OWNERSHIP.md` for the
full rule and its exceptions).

When exposing zero-copy access to C++ memory, use these suffixes consistently:

| Suffix | Returns | Empty behavior | Use when |
|--------|---------|----------------|----------|
| `_view` | Typed 1-D `ndarray<T>` (writable) | Empty `ndarray` (not `None`) | Single array column (mz, intensity, rt…) |
| `_struct` | Structured `ndarray` with named fields | Empty structured `ndarray` (not `None`) | Multiple fields together (e.g. mz + intensity) |
| `<singular>_view(i)` / `<singular>_views()` / `iter_<singular>_views()` | Live element view / list / iterator of views (`reference_internal`, parent kept alive) | `IndexError` out of range (indexed form); empty list / exhausted iterator (plural forms) | Aliasing object element access (`spectrum_view(i)`, `feature_views()`) |

**Rules:**
- `_view` methods **must** return an empty typed `ndarray` (never `None`) when the container is empty. Exception: when the underlying array may not exist at all (e.g. `drift_time_array_view()` on a spectrum without IM data — returns `None`).
- `_struct` methods **always** return a structured `ndarray` (empty if container is empty), never `None`.
- The old `_mv` suffix is **deprecated**; use `_view` for new bindings. Deprecated aliases live in `pyopenms/addons/deprecated_mv_aliases.py`.
- Do not use `_as_view` for new methods.

See `src/pyOpenMS/tests/unittests/test_zerocopy_conventions.py` for enforcement tests.

### Rebuilding After Addon Changes

Addons are pure Python files in `pyopenms/addons/` — no recompilation needed. Just rebuild (which copies updated files):

```bash
cmake --build OpenMS-build --target pyopenms -j4
```

### Writing Tests

Tests are located in `src/pyOpenMS/tests/`:

- `unittests/` - Unit tests for individual components
- `integration_tests/` - Integration tests requiring test data files
- `memoryleaktests/` - Memory leak detection tests

**Accessing test data files:**

Tests automatically find test data through the `openms_test_data_dir` pytest fixture defined in `conftest.py`:

```python
import pytest
import os

class TestMyFeature(unittest.TestCase):

    @pytest.fixture(autouse=True)
    def setup_test_data(self, openms_test_data_dir):
        """Setup test with test data directory."""
        self.test_file = os.path.join(openms_test_data_dir, "my_test_file.mzML")

    def test_something(self):
        # Use self.test_file here
        pass
```

The fixture automatically locates test data using multiple strategies:

1. `OPENMS_TEST_DATA_PATH` environment variable (for custom locations)
2. Relative path from source tree (works in development)
3. CMake-configured env.py (backwards compatibility)

To override test data location:

```bash
export OPENMS_TEST_DATA_PATH=/path/to/OpenMS/src/tests/topp
python -m pytest tests/
```
