# The dependencies of the macOS pyOpenMS wheel (.github/workflows/pyopenms-wheels-cibuildwheel.yml):
# static libraries, linked into libOpenMS.dylib, as in the Linux and Windows wheels, so the wheel
# carries no third-party dylib that could meet another copy of the same library in the process
# (pyarrow's Arrow and AWS SDK, #11033). Release only: the wheel is built Release.
#
# VCPKG_OSX_DEPLOYMENT_TARGET must match MACOSX_DEPLOYMENT_TARGET of the wheel workflow and
# src/pyOpenMS/pyproject.toml; tools/ci/check_macos_wheel_target.py checks the finished wheel.
set(VCPKG_TARGET_ARCHITECTURE arm64)
set(VCPKG_CRT_LINKAGE dynamic)
set(VCPKG_LIBRARY_LINKAGE static)
set(VCPKG_BUILD_TYPE release)

set(VCPKG_CMAKE_SYSTEM_NAME Darwin)
set(VCPKG_OSX_ARCHITECTURES arm64)
set(VCPKG_OSX_DEPLOYMENT_TARGET 15.0)

set(VCPKG_OSX_SYSROOT macosx)
