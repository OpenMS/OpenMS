"""
libcurl must find CA certificates on the system the wheel runs on.

The Linux wheels are built on manylinux (AlmaLinux), whose CA bundle path is compiled
into libcurl; on Debian/Ubuntu that file does not exist (OpenMS::CurlInit::setUpCACertificates()).
Network-free: a local TCP server records whether a TLS ClientHello arrives, then closes
the connection, so every request fails. A missing trust store fails with
CURLE_SSL_CACERT_BADFILE (77): "error adding trust anchors ..." (older libcurl: "error
setting certificate verify locations"), which the tests reject. The ClientHello shows that
the request reached the TLS stage, i.e. it did not fail earlier for another reason (libcurl
with OpenSSL loads the CA certificates after sending it, so it is not a proof of them). On
systems where libcurl's built-in bundle exists, the tests pass trivially.
"""
import os
import re
import socket
import subprocess
import sys
import threading

import pytest
import pyopenms as oms

CA_LOAD_ERROR = re.compile(r"trust anchors|Problem with the SSL CA cert|error setting certificate")
NO_S3 = "built without S3 support"
TLS_HANDSHAKE_RECORD = 0x16  # the content type of the first TLS record, which carries the ClientHello


class ClosingTLSServer:
    """Accepts connections on 127.0.0.1, records whether a TLS ClientHello arrives, and closes them."""

    def __init__(self):
        self.client_hello = threading.Event()
        self._stop = threading.Event()
        self._socket = socket.socket()
        self._socket.bind(("127.0.0.1", 0))
        self._socket.listen(16)
        self._socket.settimeout(0.2)
        self.port = self._socket.getsockname()[1]
        self._thread = threading.Thread(target=self._serve, daemon=True)
        self._thread.start()

    def _serve(self):
        while not self._stop.is_set():
            try:
                connection, _ = self._socket.accept()
            except OSError:
                continue
            try:
                connection.settimeout(2.0)
                first = connection.recv(1)
                if first and first[0] == TLS_HANDSHAKE_RECORD:
                    self.client_hello.set()
            except OSError:
                pass
            finally:
                connection.close()

    def close(self):
        self._stop.set()
        self._thread.join()
        self._socket.close()


@pytest.fixture
def closing_server(monkeypatch):
    # connect directly to 127.0.0.1, never through a proxy of the environment
    for name in ("HTTPS_PROXY", "https_proxy", "ALL_PROXY", "all_proxy"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("NO_PROXY", "127.0.0.1,localhost")
    monkeypatch.setenv("no_proxy", "127.0.0.1,localhost")
    server = ClosingTLSServer()
    yield server
    server.close()


def _load_and_check(uri, server, capfd):
    capfd.readouterr()
    with pytest.raises(Exception) as error:  # the server never sends a file
        oms.MzMLFile().load(uri, oms.MSExperiment())
    log = capfd.readouterr().err + str(error.value)
    if NO_S3 in log:
        pytest.skip("OpenMS was built without S3 support")
    assert not CA_LOAD_ERROR.search(log), log
    # the request reached the TLS stage, where libcurl loads the CA certificates (a failure there is the error above)
    assert server.client_hello.wait(timeout=5), "no TLS ClientHello reached the server:\n" + log


def test_https_finds_ca_certificates(closing_server, capfd):
    _load_and_check(f"https://127.0.0.1:{closing_server.port}/run.mzML", closing_server, capfd)


# The S3 load runs in a child process: the AWS SDK can abort the process (e.g. in the macOS wheel), which would end
# the whole test session without its messages; the child's output shows them
S3_LOAD = """
import os, sys
setup = os.environ.get("S3_TEST_SETUP", "")
if setup in ("import_pyarrow", "init_pyarrow_s3"):
    import pyarrow.fs
if setup == "init_pyarrow_s3":
    pyarrow.fs.S3FileSystem(anonymous=True, region="us-east-1")
import pyopenms as oms
if len(sys.argv) > 2:  # a load before, e.g. https (CurlInit initialized before S3)
    try:
        oms.MzMLFile().load(sys.argv[2], oms.MSExperiment())
    except Exception as error:
        print("FIRST LOAD EXCEPTION:", error, flush=True)
if sys.argv[1] != "none":
    try:
        oms.MzMLFile().load(sys.argv[1], oms.MSExperiment())
        print("LOADED", flush=True)
    except Exception as error:
        print("EXCEPTION:", error, flush=True)
print("REACHED EXIT", flush=True)
if setup == "os_exit":
    os._exit(0)  # skips exit handlers and static destructors
"""


def _s3_env(setup=""):
    env = dict(os.environ)
    # dummy credentials, so that the AWS SDK does not look for any elsewhere
    env.update(AWS_EC2_METADATA_DISABLED="true", AWS_ACCESS_KEY_ID="test", AWS_SECRET_ACCESS_KEY="test",
               S3_TEST_SETUP=setup)
    return env


def _s3_uri(port, scheme="https"):
    return f"s3://bucket/run.mzML?endpoint_override=127.0.0.1:{port}&scheme={scheme}&region=us-east-1"


def _run_s3_load(uri, setup="", first_uri=None, extra_env=None):
    env = _s3_env(setup)
    env.update(extra_env or {})
    result = subprocess.run([sys.executable, "-c", S3_LOAD, uri] + ([first_uri] if first_uri else []), env=env,
                            capture_output=True, text=True, timeout=180)
    return result.returncode, result.stdout + result.stderr


def test_s3_finds_ca_certificates(closing_server):
    returncode, log = _run_s3_load(_s3_uri(closing_server.port))
    if NO_S3 in log:
        pytest.skip("OpenMS was built without S3 support")
    assert returncode == 0, f"the S3 load ended the process (exit code {returncode}):\n{log}"
    assert "EXCEPTION:" in log, log  # the server never sends a file
    assert not CA_LOAD_ERROR.search(log), log
    # the request reached the TLS stage, where libcurl loads the CA certificates (a failure there is the error above)
    assert closing_server.client_hello.wait(timeout=5), "no TLS ClientHello reached the server:\n" + log


# TEMPORARY (to be removed before merging): the S3 initialization aborts the process in the macOS wheel ("mutex lock
# failed: Invalid argument"). Does the CA block this PR added to it (CurlInit::caLocations()) cause that? A/B with
# OPENMS_TEMP_S3_SKIP_CA, which skips the block. An invalid S3 URI initializes S3 without opening anything.
def test_s3_abort_diagnostics_TEMP(closing_server):
    https = f"https://127.0.0.1:{closing_server.port}/run.mzML"
    cases = [
        ("S3 initialization, with the CA block", "s3://", None, {}),
        ("S3 initialization, CA block skipped", "s3://", None, {"OPENMS_TEMP_S3_SKIP_CA": "1"}),
        ("S3 initialization after an https load, with the CA block", "s3://", https, {}),
    ]
    report, aborted = [], []
    for name, uri, first_uri, extra_env in cases:
        returncode, log = _run_s3_load(uri, first_uri=first_uri, extra_env=extra_env)
        report.append(f"=== {name}: exit code {returncode}\n" + "\n".join(log.strip().splitlines()[-25:]))
        if returncode != 0:
            aborted.append(name)
    print("\n\n".join(report))
    assert not aborted, "aborted: " + ", ".join(aborted) + "\n\n" + "\n\n".join(report)
