"""
libcurl must find CA certificates on the system the wheel runs on.

The Linux wheels are built on manylinux (AlmaLinux), whose CA bundle path is compiled
into libcurl; on Debian/Ubuntu that file does not exist (OpenMS::CurlInit::setUpCACertificates()).
Network-free: a local TCP server accepts and closes each connection. libcurl loads its
CA certificates before the TLS handshake, so a missing trust store fails with
CURLE_SSL_CACERT_BADFILE (77, "error adding trust anchors ..."), and a working one
fails later, in the handshake. On systems where libcurl's built-in bundle exists, the
tests pass trivially.
"""
import re
import socket
import threading

import pytest
import pyopenms as oms

CA_LOAD_ERROR = re.compile(r"trust anchors|Problem with the SSL CA cert")
# errors before any connection is made: the test would pass without loading CA certificates
NO_CONNECTION = re.compile(r"Cannot initialize S3|Invalid S3 URI|Not an S3 URI|Unsupported protocol|not supported or disabled")
NO_S3 = "built without S3 support"


@pytest.fixture
def closing_server(monkeypatch):
    # connect directly to 127.0.0.1, never through a proxy of the environment
    for name in ("HTTPS_PROXY", "https_proxy", "ALL_PROXY", "all_proxy"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("NO_PROXY", "127.0.0.1,localhost")
    monkeypatch.setenv("no_proxy", "127.0.0.1,localhost")
    server = socket.socket()
    server.bind(("127.0.0.1", 0))
    server.listen(16)
    server.settimeout(0.2)
    stop = threading.Event()

    def serve():
        while not stop.is_set():
            try:
                connection, _ = server.accept()
            except OSError:
                continue
            connection.close()

    thread = threading.Thread(target=serve, daemon=True)
    thread.start()
    yield server.getsockname()[1]
    stop.set()
    thread.join()
    server.close()


def _load_and_get_log(uri, capfd):
    capfd.readouterr()
    with pytest.raises(Exception) as error:  # the server never sends a file
        oms.MzMLFile().load(uri, oms.MSExperiment())
    log = capfd.readouterr().err + str(error.value)
    if NO_S3 in log:
        pytest.skip("OpenMS was built without S3 support")
    assert not NO_CONNECTION.search(log), log  # the request must reach the server
    return log


def test_https_finds_ca_certificates(closing_server, capfd):
    log = _load_and_get_log(f"https://127.0.0.1:{closing_server}/run.mzML", capfd)
    assert not CA_LOAD_ERROR.search(log), log


def test_s3_finds_ca_certificates(closing_server, capfd, monkeypatch):
    # dummy credentials, so that the AWS SDK does not look for any elsewhere
    monkeypatch.setenv("AWS_EC2_METADATA_DISABLED", "true")
    monkeypatch.setenv("AWS_ACCESS_KEY_ID", "test")
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", "test")
    uri = f"s3://bucket/run.mzML?endpoint_override=127.0.0.1:{closing_server}&scheme=https&region=us-east-1"
    log = _load_and_get_log(uri, capfd)
    assert not CA_LOAD_ERROR.search(log), log
