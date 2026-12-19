# syntax=docker/dockerfile:1.3-labs
# default OpenMS version is "latest" for the current tip of master
# when this image is built from releases it will be "3.1.0" or similar
ARG OPENMS_VERSION_TAG=latest
ARG SOURCE_DIR="/tmp/OpenMS"
ARG BUILD_DIR="${SOURCE_DIR}/bld"
ARG INSTALL_DIR="/opt/OpenMS"
ARG THIRDPARTY_DIR="/opt/OpenMS/thirdparty"
ARG NUM_BUILD_CORES=8
ARG MAKEFLAGS="-j${NUM_BUILD_CORES}"
# ONNX Runtime (MIT) for the PeptDeep prediction models (WITH_ONNX=ON). Prebuilt
# Microsoft release, pinned by version and SHA256 per architecture.
ARG ONNXRUNTIME_VERSION=1.30.0
ARG ONNXRUNTIME_SHA256_AMD64=a5ed5a3cac51fbb2e90da632ae43d19212faaa20e76484e62bcb7c23ddb3b3fd
ARG ONNXRUNTIME_SHA256_ARM64=e16a27a8ed330bbc698df7330b0cf56e722f354e3bcc92118682c74ef3c3e3da
ARG ONNXRUNTIME_DIR="/opt/onnxruntime"


### OpenMS base ###
FROM ubuntu:24.04 AS base
ARG OPENMS_VERSION_TAG
ARG CMAKE_VERSION=3.28.1
ARG TARGETARCH

RUN apt-get update \
    && apt-get install -y software-properties-common \
    && add-apt-repository universe \
    && apt-get update \
    && apt-get install -y --no-install-recommends --no-install-suggests \
    g++ \
    make \
    git \
    ca-certificates \
    # curl: tools/ci/fetch_thermo_assets.sh downloads the pre-built managed Thermo bridge with it
    curl \
    build-essential \
    # OpenMS build dependencies
    libsvm-dev \
    libzip-dev \
    zlib1g-dev \
    libzstd-dev \
    libzip4 \
    zlib1g \
    # ICU is needed by the .NET SDK/runtime for the openms-thermo-bridge build
    libicu74 \
    libbz2-dev \
    libcurl4-openssl-dev \
    libomp-dev \
    libeigen3-dev \
    # Boost headers only: OpenMS links no compiled Boost library
    libboost-dev \
  && rm -rf /var/lib/apt/lists/* \
  && update-ca-certificates \
  && apt-get update && apt-get install -y --no-install-recommends wget \
  && wget https://packages.apache.org/artifactory/arrow/ubuntu/apache-arrow-apt-source-latest-noble.deb \
  && apt-get install -y --no-install-recommends ./apache-arrow-apt-source-latest-noble.deb \
  # Self-heal across Arrow APT key rotations: append the canonical armored KEYS
  # to the keyring the .deb pins via Signed-By (see issue #9729). wget already
  # fails the RUN on a bad download, so no extra guard is needed here.
  && wget -qO- https://downloads.apache.org/arrow/KEYS >> /usr/share/keyrings/apache-arrow-apt-source.asc \
  # Pin Arrow/Parquet to v24 so build-time dev libs match the runtime SONAME (libarrow2400/libparquet2400).
  # Keep it at the Arrow version that the vcpkg baseline (vcpkg-configuration.json) gives PR CI: code that
  # builds there then builds here (#10731 fixed a newer Arrow API that only this image could not build).
  && printf 'Package: libarrow* libparquet*\nPin: version 24.*\nPin-Priority: 999\n' > /etc/apt/preferences.d/arrow \
  && apt-get update && apt-get install -y --no-install-recommends --no-install-suggests libparquet-dev \
  && rm apache-arrow-apt-source-latest-noble.deb

# installing cmake
WORKDIR /tmp
RUN <<-EOF
    set -eux
    # Map Docker's TARGETARCH to CMake's architecture naming
    case "${TARGETARCH}" in
        amd64) CMAKE_ARCH="x86_64" ;;
        arm64) CMAKE_ARCH="aarch64" ;;
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;;
    esac
    wget https://github.com/Kitware/CMake/releases/download/v${CMAKE_VERSION}/cmake-${CMAKE_VERSION}-linux-${CMAKE_ARCH}.sh -O cmake.sh
    mkdir -p /opt/cmake
    sh cmake.sh --skip-license --prefix=/opt/cmake
    ln -s /opt/cmake/bin/cmake /usr/local/bin/cmake
    ln -s /opt/cmake/bin/ctest /usr/local/bin/ctest
    rm -rf /tmp/*
EOF

# Ubuntu 24.04's libxml2 is older than the 2.13 context-local API OpenMS needs.
# Build the same pinned version for both image architectures and runtime stages.
ARG LIBXML2_VERSION=2.15.4
ARG LIBXML2_SHA256=98087fd181d9070724f3fbc65c7377db03038eb92bd882374daff44940138821
RUN <<-EOF
    set -eux
    wget "https://download.gnome.org/sources/libxml2/2.15/libxml2-${LIBXML2_VERSION}.tar.xz" -O libxml2.tar.xz
    echo "${LIBXML2_SHA256}  libxml2.tar.xz" | sha256sum -c -
    mkdir libxml2-src
    tar xf libxml2.tar.xz --strip-components=1 -C libxml2-src
    cmake -S libxml2-src -B libxml2-build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=/opt/libxml2 -DBUILD_SHARED_LIBS=ON \
      -DLIBXML2_WITH_PYTHON=OFF -DLIBXML2_WITH_PROGRAMS=OFF -DLIBXML2_WITH_TESTS=OFF \
      -DLIBXML2_WITH_LEGACY=OFF -DLIBXML2_WITH_ZLIB=ON \
      -DLIBXML2_WITH_SAX1=ON -DLIBXML2_WITH_PUSH=ON -DLIBXML2_WITH_SCHEMAS=ON \
      -DLIBXML2_WITH_THREADS=ON -DLIBXML2_WITH_ICONV=ON
    cmake --build libxml2-build --parallel 8
    cmake --install libxml2-build
    mkdir -p /opt/libxml2/share/licenses/libxml2
    cp libxml2-src/Copyright /opt/libxml2/share/licenses/libxml2/
    rm -rf libxml2-src libxml2-build libxml2.tar.xz
EOF

# installing ONNX Runtime (headers + shared library) for WITH_ONNX=ON
ARG ONNXRUNTIME_VERSION
ARG ONNXRUNTIME_SHA256_AMD64
ARG ONNXRUNTIME_SHA256_ARM64
ARG ONNXRUNTIME_DIR
RUN <<-EOF
    set -eux
    case "${TARGETARCH}" in
        amd64) ORT_ARCH="x64"; ORT_SHA256="${ONNXRUNTIME_SHA256_AMD64}" ;;
        arm64) ORT_ARCH="aarch64"; ORT_SHA256="${ONNXRUNTIME_SHA256_ARM64}" ;;
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;;
    esac
    ORT_NAME="onnxruntime-linux-${ORT_ARCH}-${ONNXRUNTIME_VERSION}"
    # Microsoft's release first; PhotoPrism mirrors the byte-identical release
    # archives while github.com/microsoft/onnxruntime is unavailable (#10946, same
    # mirror as the vcpkg overlay port). Each download must match the pinned SHA256.
    ORT_OK=""
    for ORT_URL in \
        "https://github.com/microsoft/onnxruntime/releases/download/v${ONNXRUNTIME_VERSION}/${ORT_NAME}.tgz" \
        "https://dl.photoprism.app/onnx/runtime/v${ONNXRUNTIME_VERSION}/${ORT_NAME}.tgz"
    do
        rm -f ort.tgz
        if wget "${ORT_URL}" -O ort.tgz && echo "${ORT_SHA256}  ort.tgz" | sha256sum -c -; then
            ORT_OK=1
            break
        fi
    done
    test -n "${ORT_OK}"
    mkdir -p "${ONNXRUNTIME_DIR}"
    tar xzf ort.tgz --strip-components=1 -C "${ONNXRUNTIME_DIR}"
    test -f "${ONNXRUNTIME_DIR}/include/onnxruntime_cxx_api.h"
    test -e "${ONNXRUNTIME_DIR}/lib/libonnxruntime.so"
    rm -f ort.tgz
EOF

# Install the .NET 8 SDK for the openms-thermo-bridge build (WITH_THERMO_RAW).
# The bridge's FindDotNetHost.cmake requires the nethost headers/library from
# the official .NET SDK host pack under /usr/share/dotnet/packs/... The managed
# Thermo wrapper normally comes pre-built from the bridge's release (see the
# configure step of the build stage); the bridge builds it with `dotnet publish`
# only when the pinned bridge revision has no release zip. We use Microsoft's
# dotnet-install.sh because Ubuntu's own dotnet-sdk-8.0 installs to /usr/lib/dotnet
# and does not provide the host pack in the expected layout.
# WITH_THERMO_RAW is ON on every Linux target we build (amd64 and aarch64), so
# the SDK is needed on both; dotnet-install.sh auto-detects the host architecture.
ENV DOTNET_ROOT=/usr/share/dotnet
ENV PATH="${DOTNET_ROOT}:${PATH}"
RUN <<-EOF
    set -eux
    wget https://dot.net/v1/dotnet-install.sh -O /tmp/dotnet-install.sh
    chmod +x /tmp/dotnet-install.sh
    /tmp/dotnet-install.sh --channel 8.0 --install-dir "${DOTNET_ROOT}"
    ln -s "${DOTNET_ROOT}/dotnet" /usr/local/bin/dotnet
    rm -f /tmp/dotnet-install.sh
EOF

# The main reason we're pulling this in is to make sure that the metadata
# below is consistently formatted for releases irrespective of the base image
LABEL version="${OPENMS_VERSION_TAG}"
LABEL software.version="${OPENMS_VERSION_TAG}-Ubuntu24.04"
LABEL org.opencontainers.image.source https://github.com/OpenMS/OpenMS


### OpenMS build ###
FROM base AS build
ARG SOURCE_DIR
ARG BUILD_DIR
ARG INSTALL_DIR
ARG THIRDPARTY_DIR
ARG MAKEFLAGS
ARG ONNXRUNTIME_DIR
ENV MAKEFLAGS="${MAKEFLAGS}"

COPY . ${SOURCE_DIR}

WORKDIR ${SOURCE_DIR}
RUN mkdir -p ${THIRDPARTY_DIR}
RUN <<-EOF
    set -eux

    # Map Docker's TARGETARCH to THIRDPARTY directory naming
    case "${TARGETARCH}" in
        amd64) ARCH_DIR="x86_64" ;;
        arm64) ARCH_DIR="aarch64" ;;
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;;
    esac

    ALL_DIR=THIRDPARTY/All
    LINUX_DIR=THIRDPARTY/Linux/${ARCH_DIR}
    if [ ! -d "$ALL_DIR" ] || [ ! -d "$LINUX_DIR" ]; then
      git submodule update --depth=1 --init THIRDPARTY
    fi

    # copying only the binaries that are relevant to Linux
    # Copy All directory (platform-independent files)
    if [ -d "$ALL_DIR" ]; then
      cp -vr "$ALL_DIR"/* ${THIRDPARTY_DIR}
    fi
    
    # Copy architecture-specific binaries if they exist
    if [ -d "$LINUX_DIR" ]; then
      cp -vr "$LINUX_DIR"/* ${THIRDPARTY_DIR}
    else
      echo "Warning: No architecture-specific binaries found at $LINUX_DIR"
      echo "Building without third-party tools for ${ARCH_DIR}"
    fi
    
    rm -rf THIRDPARTY
EOF

# adding thirdparty binaries to the PATH so they will be picked up by the build system
ENV PATH="${THIRDPARTY_DIR}/LuciPHOr2:${THIRDPARTY_DIR}/MSGFPlus:${THIRDPARTY_DIR}/ThermoRawFileParser:${THIRDPARTY_DIR}/Comet:${THIRDPARTY_DIR}/Fido:${THIRDPARTY_DIR}/MaRaCluster:${THIRDPARTY_DIR}/Percolator:${THIRDPARTY_DIR}/SpectraST:${THIRDPARTY_DIR}/Sage:${PATH}"
RUN <<-EOF
    set -eux
    # Thermo RAW support: take the managed half of openms-thermo-bridge
    # (ThermoWrapperManaged.dll and the Thermo CommonCore assemblies) from the zip of
    # the bridge's release (retried, SHA-256 pinned in the script) and hand it to the
    # bridge. Otherwise the bridge runs `dotnet publish` during `make`, which downloads
    # five Thermo .nupkg files from raw.githubusercontent.com in a single attempt and
    # restores their dependencies from nuget.org (#9717). The script leaves the
    # directory empty when the pinned bridge revision has no release zip; the bridge
    # then publishes the assemblies itself, as before.
    case "${TARGETARCH}" in
        amd64) THERMO_PLATFORM="linux-x64" ;;
        arm64) THERMO_PLATFORM="linux-arm64" ;;
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;;
    esac
    bash ${SOURCE_DIR}/tools/ci/fetch_thermo_assets.sh --managed-only "${THERMO_PLATFORM}" ${BUILD_DIR}
    THERMO_MANAGED_OPT=""
    if [ -f ${BUILD_DIR}/thermo-managed/ThermoWrapperManaged.dll ]; then
        THERMO_MANAGED_OPT="-DOPENMS_THERMO_BRIDGE_PREBUILT_MANAGED_DIR=${BUILD_DIR}/thermo-managed"
    fi
    # dependencies from the apt packages above, not from vcpkg
    cmake \
        -DOPENMS_USE_VCPKG=OFF \
        -DCMAKE_BUILD_TYPE='Release' \
        -DCMAKE_PREFIX_PATH="/opt/libxml2;/usr/;/usr/local;${ONNXRUNTIME_DIR}" \
        -DLIBXML2_INCLUDE_DIR=/opt/libxml2/include/libxml2 \
        -DLIBXML2_LIBRARY=/opt/libxml2/lib/libxml2.so \
        -DWITH_ONNX=ON \
        ${THERMO_MANAGED_OPT} \
        -DCMAKE_INSTALL_PREFIX=${INSTALL_DIR} \
        -S ${SOURCE_DIR} \
        -B ${BUILD_DIR}
EOF

WORKDIR ${BUILD_DIR}
RUN make all
RUN make install/strip

# ONNX Runtime: add its MIT licence and third-party notices (the library and its
# SONAME symlinks are installed by `make install`), and check that the PeptDeep
# models were installed.
RUN <<-EOF
    set -eux
    mkdir -p "${INSTALL_DIR}/share/OpenMS/LICENSES/onnxruntime"
    cp "${ONNXRUNTIME_DIR}/LICENSE" "${ONNXRUNTIME_DIR}/ThirdPartyNotices.txt" "${ONNXRUNTIME_DIR}/VERSION_NUMBER" \
       "${INSTALL_DIR}/share/OpenMS/LICENSES/onnxruntime/"
    for m in peptdeep_ms2_dynamic.onnx peptdeep_rt_dynamic.onnx peptdeep_ccs_dynamic.onnx; do
      test -s "${INSTALL_DIR}/share/OpenMS/models/${m}"
    done
    mkdir -p "${INSTALL_DIR}/share/OpenMS/LICENSES/peptdeep_models"
    printf '%s\n' \
      "share/OpenMS/models/peptdeep_*_dynamic.onnx are ONNX exports of the pretrained" \
      "AlphaPeptDeep models (https://github.com/MannLabs/alphapeptdeep)," \
      "Copyright (c) Mann Labs, licensed under the Apache License 2.0" \
      "(https://www.apache.org/licenses/LICENSE-2.0)." \
      > "${INSTALL_DIR}/share/OpenMS/LICENSES/peptdeep_models/NOTICE.txt"
    # the runtime images have no ${ONNXRUNTIME_DIR}: libOpenMS must find ONNX Runtime without it
    mv "${ONNXRUNTIME_DIR}" "${ONNXRUNTIME_DIR}.hidden"
    ldd "${INSTALL_DIR}/lib/libOpenMS.so" | grep onnxruntime
    if ! ldd "${INSTALL_DIR}/lib/libOpenMS.so" | grep -q "libonnxruntime.so.1 => ${INSTALL_DIR}/lib/"; then
      echo "libOpenMS does not resolve ONNX Runtime from ${INSTALL_DIR}/lib"; exit 1
    fi
    mv "${ONNXRUNTIME_DIR}.hidden" "${ONNXRUNTIME_DIR}"
EOF


### OpenMS library ###
FROM ubuntu:24.04 AS library
ARG INSTALL_DIR
ARG TARGETARCH

RUN apt-get update \
  && apt-get install -y --no-install-recommends --no-install-suggests \
    ca-certificates \
    wget \
    libsvm3 \
    libzip4 \
    zlib1g \
    libzstd1 \
    libbz2-1.0 \
    libcurl4 \
    libgomp1 \
    # 16-byte atomics of ips4o (FragmentIndex.cpp) with GCC on x86-64
    libatomic1 \
    # ICU is required by the .NET runtime that hosts the openms-thermo-bridge
    libicu74 \
  && wget https://packages.apache.org/artifactory/arrow/ubuntu/apache-arrow-apt-source-latest-noble.deb \
  && apt-get install -y --no-install-recommends ./apache-arrow-apt-source-latest-noble.deb \
  # Self-heal across Arrow APT key rotations: append the canonical armored KEYS
  # to the keyring the .deb pins via Signed-By (see issue #9729). wget already
  # fails the RUN on a bad download, so no extra guard is needed here.
  && wget -qO- https://downloads.apache.org/arrow/KEYS >> /usr/share/keyrings/apache-arrow-apt-source.asc \
  # Pin Arrow/Parquet to v24 so these runtime libs match the build-time dev libs
  # installed by the same pin in the base stage (see #9890)
  && printf 'Package: libarrow* libparquet*\nPin: version 24.*\nPin-Priority: 999\n' > /etc/apt/preferences.d/arrow \
  && apt-get update && apt-get install -y --no-install-recommends --no-install-suggests \
    libarrow2400 \
    libparquet2400 \
  && rm apache-arrow-apt-source-latest-noble.deb \
  # Install the .NET 8 runtime so the openms-thermo-bridge native library can host
  # the managed Thermo RawFileReader at runtime (managed assemblies are shipped
  # under ${INSTALL_DIR}/lib/openms_thermo_bridge/managed). WITH_THERMO_RAW is ON
  # on every Linux target we build (amd64 and aarch64), so both need the runtime.
  # A runtime (not SDK) install is sufficient here; dotnet-install.sh auto-detects
  # the host architecture.
  && wget https://dot.net/v1/dotnet-install.sh -O /tmp/dotnet-install.sh \
  && chmod +x /tmp/dotnet-install.sh \
  && /tmp/dotnet-install.sh --channel 8.0 --runtime dotnet --install-dir /usr/share/dotnet \
  && ln -s /usr/share/dotnet/dotnet /usr/local/bin/dotnet \
  && rm -f /tmp/dotnet-install.sh \
  && apt-get purge -y wget && apt-get autoremove -y \
  && rm -rf /var/lib/apt/lists/*

# Make the .NET runtime discoverable by the bridge's nethost/hostfxr at runtime.
# Propagates to the tools, tools-thirdparty and test stages (all derived from library).
ENV DOTNET_ROOT=/usr/share/dotnet
ENV PATH="${DOTNET_ROOT}:${PATH}"

# Carry the exact build-time XML library and its license into the runtime image.
COPY --from=base /opt/libxml2 /opt/libxml2
RUN printf '%s\n' /opt/libxml2/lib > /etc/ld.so.conf.d/openms-libxml2.conf && ldconfig

COPY --from=build ${INSTALL_DIR}/lib ${INSTALL_DIR}/lib
COPY --from=build ${INSTALL_DIR}/include ${INSTALL_DIR}/include
COPY --from=build ${INSTALL_DIR}/share ${INSTALL_DIR}/share

LABEL software="OpenMS (library)"
LABEL org.openms.onnxruntime="ONNX Runtime (MIT) in lib/, PeptDeep models (Apache-2.0) in share/OpenMS/models"


### OpenMS tools runtime ###
FROM library AS tools
ARG INSTALL_DIR

COPY --from=build ${INSTALL_DIR}/bin ${INSTALL_DIR}/bin
ENV PATH="${INSTALL_DIR}/bin:${PATH}"

# Ensure a writable home directory for config files (e.g., UpdateCheck .ver files).
# Without this, $HOME may resolve to / in CI environments, causing tools to crash
# when trying to create $HOME/.config/OpenMS.
# This ENV propagates to all child stages (tools-thirdparty, test).
RUN mkdir -p /app && chmod -R 755 /app
ENV HOME=/app

LABEL software="OpenMS (tools)"


### OpenMS tools runtime ###
FROM tools AS tools-thirdparty
ARG THIRDPARTY_DIR

RUN apt-get update \
  && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends --no-install-suggests \
    ## thirdparty dependencies
    # LuciPHOr2 and MSGFPlus:
    openjdk-17-jre-headless \
    # ThermoRawFileParser:
    mono-runtime \
    # NOTE: we need mono-devel because ThermoRawFileParser needs
    #       netstandard.dll, which is not included in mono-runtime.
    #       See: https://github.com/mono/mono/issues/14902,
    #            https://github.com/mono/mono/issues/17148
    #       It's possible that we could re-build it to avoid mono altogther.
    mono-devel \
  && rm -rf /var/lib/apt/lists/*

COPY --from=build ${THIRDPARTY_DIR} ${THIRDPARTY_DIR}

ENV PATH="${THIRDPARTY_DIR}/LuciPHOr2:${THIRDPARTY_DIR}/MSGFPlus:${THIRDPARTY_DIR}/ThermoRawFileParser:${THIRDPARTY_DIR}/Comet:${THIRDPARTY_DIR}/Fido:${THIRDPARTY_DIR}/MaRaCluster:${THIRDPARTY_DIR}/Percolator:${THIRDPARTY_DIR}/SpectraST:${THIRDPARTY_DIR}/Sage:${PATH}"

LABEL software="OpenMS (tools + thirdparty)"


### OpenMS runtime test ###
# this stage is based on the runtime stage, so it's a test to ensure
# that the runtime dependencies satisfy the requirements of the tools,
# binaries and the OpenMS library
FROM tools-thirdparty AS test
ARG SOURCE_DIR
ARG BUILD_DIR
ARG NUM_BUILD_CORES=8
ARG CMAKE_VERSION=3.28.1
ARG TARGETARCH

RUN apt-get update \ 
    && apt-get install -y --no-install-recommends --no-install-suggests \
    wget \
  && rm -rf /var/lib/apt/lists/*

# installing cmake
WORKDIR /tmp
RUN <<-EOF
    set -eux
    # Map Docker's TARGETARCH to CMake's architecture naming
    case "${TARGETARCH}" in
        amd64) CMAKE_ARCH="x86_64" ;;
        arm64) CMAKE_ARCH="aarch64" ;;
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;;
    esac
    wget https://github.com/Kitware/CMake/releases/download/v${CMAKE_VERSION}/cmake-${CMAKE_VERSION}-linux-${CMAKE_ARCH}.sh -O cmake.sh
    mkdir -p /opt/cmake
    sh cmake.sh --skip-license --prefix=/opt/cmake
    ln -s /opt/cmake/bin/cmake /usr/local/bin/cmake
    ln -s /opt/cmake/bin/ctest /usr/local/bin/ctest
    rm -rf /tmp/*
EOF

COPY --from=build ${SOURCE_DIR} ${SOURCE_DIR}
COPY --from=build ${BUILD_DIR} ${BUILD_DIR}
# the build-tree binaries link ONNX Runtime from its build location
ARG ONNXRUNTIME_DIR
COPY --from=build ${ONNXRUNTIME_DIR} ${ONNXRUNTIME_DIR}

WORKDIR ${BUILD_DIR}
RUN ctest --output-on-failure -j${NUM_BUILD_CORES}
