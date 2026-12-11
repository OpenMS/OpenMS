#!/usr/bin/env python3
"""Audit the repaired wheel, not the pre-repair build tree."""

import re
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile


NATIVE = re.compile(r"(?:\.so(?:\.[0-9.]+)?|\.dylib|\.dll|\.pyd)$", re.I)
PRIVATE_LIB = re.compile(
    r"^(?:lib)?(?:arrow|parquet|aws|s2n|ssl|crypto|curl|brotli|snappy|lz4|zstd|"
    r"bzip2|bz2|z(?:lib)?|thrift|protobuf|re2|nghttp2)[-_.0-9]", re.I
)
PRIVATE_SYMBOL = re.compile(
    r"(?:^_?(?:aws_|g_aws_|s2n_|SSL_|OPENSSL_|CRYPTO_|EVP_|HMAC_|curl_|ZSTD_|"
    r"Snappy_|LZ4_|Brotli|BZ2_|inflate|deflate|zlibVersion|crc32|adler32)"
    r"|_Z\w*(?:5arrow|7parquet|3Aws|6smithy|6snappy)|@(?:arrow|parquet|Aws|smithy|snappy)@)"
)
OPENMS_SYMBOL = re.compile(
    r"^_?_Z(?:(?:GVZ?|Z)?N[KRVO]*|T[VISCT]N|T[hvc].*_N[KRVO]*)(?:6OpenMS|9OpenSwath)"
    r"|@(?:OpenMS|OpenSwath)@@"
    r"|^\?\?(?:[0-9A-Z]|_+[0-9A-Z])(?:OpenMS|OpenSwath)@@"
)
CORE = re.compile(r"(?:lib)?OpenMS(?=[-.])", re.I)
# The Linux wheel did not bind to independently loaded Zstd, zlib, or OpenSSL 3.
# Global OpenSSL 1.0.2 resolved HMAC_CTX_init/cleanup to foreign addresses, but
# breakpoints on both stayed unhit during signed HTTPS S3 reads: AWS C CAL
# selected the linked OpenSSL 3 API before trying its legacy fallback.
# Report weak context imports by family, not by name. Revisit if an AWS C CAL
# update or a linkage change makes the legacy path selectable in the wheel.
# Keep rejecting private exports, required imports, and Zstd tracing hooks:
# a foreign provider of those hooks can actually be called.
OPTIONAL_ELF_CONTEXT_IMPORT = re.compile(r"^(?:EVP_MD_CTX_|HMAC_CTX_)")
OPENMS_LIBS = r"OpenMS|OpenSwathAlgo|openms_thermo_bridge|nethost"
WINDOWS_RUNTIME = r"msvcp140(?:_\w+)?|vcomp140|concrt140|vcruntime140(?:_1|_threads)?"
ALLOWED_LIB = re.compile(
    rf"(?:lib)?(?:{OPENMS_LIBS}|omp|gomp|{WINDOWS_RUNTIME})[-_.0-9]", re.I
)
WINDOWS_DLL = re.compile(rf"pyopenms\.libs/({OPENMS_LIBS}|{WINDOWS_RUNTIME})(?:-[0-9a-f]+)?\.dll", re.I)


def output(*args):
    return subprocess.check_output(args, text=True, errors="replace")


def native_symbols(path):
    optional_imports = []
    if sys.platform == "win32":
        report = output("dumpbin", "/nologo", "/exports", "/imports", str(path))
        defined = re.findall(r"^\s+\d+\s+[\dA-F]+\s+[\dA-F]+\s+(\S+)", report, re.M)
        imports = re.findall(r"^\s+[\dA-F]+\s+([?A-Za-z_]\S*)\s*$", report, re.M)
        dependencies = re.findall(r"^\s+(\S+\.dll)\s*$", report, re.M | re.I)
    elif sys.platform == "darwin":
        defined = output("nm", "-gUj", str(path)).splitlines()
        imports = output("nm", "-guj", str(path)).splitlines()
        dependencies = [line.split()[0] for line in output("otool", "-L", str(path)).splitlines()[1:] if line.strip()]
    else:
        defined = [line.split()[0] for line in output("nm", "-D", "--defined-only", "-P", str(path)).splitlines()]
        imports = []
        for line in output("nm", "-D", "--undefined-only", "-P", str(path)).splitlines():
            name, kind, *_ = line.split()
            if kind == "w" and CORE.match(path.name) and OPTIONAL_ELF_CONTEXT_IMPORT.match(name):
                optional_imports.append(name)
            else:
                imports.append(name)
        dependencies = re.findall(r"^\s*NEEDED\s+(\S+)", output("objdump", "-p", str(path)), re.M)
    return defined, imports, dependencies, optional_imports


def audit(wheel):
    errors = []
    seen_core = seen_bridge = False
    windows_dlls = set()
    managed_dlls = 0
    with ZipFile(wheel) as archive, tempfile.TemporaryDirectory() as tmp:
        for member in archive.namelist():
            if not NATIVE.search(member):
                continue
            if "/openms_thermo_bridge/managed/" in member:
                managed_dlls += member.lower().endswith(".dll")
                continue
            name = Path(member).name
            if sys.platform == "win32" and name.lower().endswith(".dll"):
                match = WINDOWS_DLL.fullmatch(member)
                if match is None:
                    errors.append(f"{member}: unexpected bundled Windows DLL")
                else:
                    windows_dlls.add(match[1].lower())
            elif not name.startswith(("_pyopenms", "_arrow_zerocopy")) and not ALLOWED_LIB.match(name):
                errors.append(f"{member}: unexpected bundled native library")
            binary = Path(tmp, name)
            binary.write_bytes(archive.read(member))
            defined, imports, dependencies, optional_imports = native_symbols(binary)
            if CORE.match(name):
                seen_core = True
                if not defined:
                    errors.append(f"{member}: no OpenMS exports found")
                extra = [s for s in defined if not OPENMS_SYMBOL.search(s)]
                if extra:
                    message = f"{member}: {len(extra)} non-OpenMS exports: {extra[:20]}"
                    if sys.platform == "win32":
                        # PE imports identify the provider DLL. MSVC-generated STL exports
                        # and generic C names such as compress do not interpose across DLLs.
                        # Still fail on known private symbol families and dependency DLLs below.
                        print(message, file=sys.stderr)
                    else:
                        errors.append(message)
            if name.startswith("_arrow_zerocopy"):
                seen_bridge = True
            leaked = [s for s in (*defined, *imports)
                      if not OPENMS_SYMBOL.search(s) and PRIVATE_SYMBOL.search(s)]
            external = [d for d in dependencies if PRIVATE_LIB.match(Path(d).name)]
            if leaked or external:
                errors.append(f"{member}: private symbols {leaked[:20]}, library dependencies {external}")
            if optional_imports:
                print(f"{member}: optional weak OpenSSL context imports: {', '.join(optional_imports)}",
                      file=sys.stderr)
            print(f"{member}: {len(defined)} exports; links {', '.join(dependencies)}")
    if not seen_core or not seen_bridge:
        errors.append("Wheel must contain both libOpenMS and _arrow_zerocopy")
    if sys.platform == "win32":
        missing = {"openms", "msvcp140"} - windows_dlls
        if not managed_dlls:
            missing.add("openms_thermo_bridge/managed")
        if missing:
            errors.append(f"Missing bundled Windows DLLs: {', '.join(sorted(missing))}")
    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_wheel_native_isolation.py WHEEL")
    audit(sys.argv[1])
