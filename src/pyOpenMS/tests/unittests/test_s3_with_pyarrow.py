"""Exercise both S3 runtimes without an AWS account.

Child processes surface native crashes and shutdown hangs as test failures.
"""

import os
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import re
import subprocess
import sys
from threading import Thread

import pytest

FIXTURE = Path(__file__).with_name("test.indexed.mzML")
REQUIRE_S3 = os.environ.get("PYOPENMS_REQUIRE_S3") == "1"
ISOLATED_WHEEL = os.environ.get("PYOPENMS_WHEEL_ISOLATED") == "1"

SETUP = """
import sys
port, fixture, parquet_path = sys.argv[1:]
uri = f"s3://bucket/run.mzML?endpoint_override=127.0.0.1:{port}&scheme=http&region=us-east-1"
"""

OPENMS_S3 = """
import pyopenms as oms
from numpy.testing import assert_array_equal
if not oms.S3InputSource.isAvailable():
    sys.exit(77)
def check_openms_s3():
    exp = oms.MSExperiment()
    oms.MzMLFile().load(uri, exp)
    assert exp.size() == 2
    indexed = oms.OnDiscMSExperiment()
    assert oms.IndexedMzMLFileLoader().load(uri, indexed)
    assert indexed.getNrSpectra() == exp.size()
    assert exp.getSpectrum(0).size() == 19914
    for i in range(exp.size()):
        for actual, expected in zip(indexed.getSpectrum(i).get_peaks(), exp.getSpectrum(i).get_peaks()):
            assert_array_equal(actual, expected)
    assert indexed.getNrChromatograms() == len(exp.getChromatograms()) == 1
    for actual, expected in zip(indexed.getChromatogram(0).get_peaks(), exp.getChromatogram(0).get_peaks()):
        assert_array_equal(actual, expected)
check_openms_s3()
"""

FINALIZE_OWNED = """
oms.S3InputSource.finalize()
try:
    oms.MzMLFile().load(uri, oms.MSExperiment())
except Exception:
    print("owned S3 no longer usable", flush=True)
else:
    raise AssertionError("OpenMS S3 still usable after explicit finalization")
"""

PYARROW_S3 = """
import pyarrow as pa
import pyarrow.fs as fs
import pyarrow.parquet as pq
s3 = fs.S3FileSystem(anonymous=True, endpoint_override=f"127.0.0.1:{port}",
                     scheme="http", region="us-east-1")
with open(fixture, "rb") as source:
    expected = source.read(40)
def check_pyarrow_s3():
    with s3.open_input_file("bucket/run.mzML") as remote:
        assert remote.read_at(11, 29) == expected[29:]
check_pyarrow_s3()
"""

LOCAL_PARQUET = """
from pathlib import Path
table = pa.table({"value": [1, 2, 3]})
pq.write_table(table, parquet_path)
assert pq.read_table(parquet_path, memory_map=True).equals(table)
local, path = fs.FileSystem.from_uri(Path(parquet_path).as_uri())
assert isinstance(local, fs.LocalFileSystem)
assert local.get_file_info(path).size > 0
"""

CASES = {
    "native_only": 'sys.modules["pyarrow"] = None\n' + OPENMS_S3 + FINALIZE_OWNED,
    "openms_first": OPENMS_S3 + 'assert "pyarrow.fs" not in sys.modules\n' + PYARROW_S3 + LOCAL_PARQUET
    + "check_openms_s3()\n",
    "pyarrow_first": PYARROW_S3 + LOCAL_PARQUET + 'resolve = getattr(fs, "_resolve_filesystem_and_path", None)\n'
    + OPENMS_S3 + 'assert getattr(fs, "_resolve_filesystem_and_path", None) is resolve\n' + LOCAL_PARQUET,
    "pyarrow_first_finalize": PYARROW_S3 + OPENMS_S3 + "oms.S3InputSource.finalize()\ncheck_pyarrow_s3()\n",
}


@pytest.fixture
def s3_endpoint():
    data = FIXTURE.read_bytes()
    ranges = []

    class ObjectHandler(BaseHTTPRequestHandler):
        def do_HEAD(self):
            self._serve(False)

        def do_GET(self):
            self._serve(True)

        def _serve(self, send_body):
            if self.path != "/bucket/run.mzML":
                self.send_error(404)
                return
            start, end = 0, len(data) - 1
            requested = self.headers.get("Range")
            if requested is not None:
                match = re.fullmatch(r"bytes=(\d+)-(\d*)", requested)
                if match is None:
                    self.send_error(416)
                    return
                start = int(match[1])
                end = min(int(match[2]), end) if match[2] else end
                if start > end:
                    self.send_error(416)
                    return
                ranges.append((start, end))
            self.send_response(206 if requested else 200)
            self.send_header("Content-Length", str(end - start + 1))
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Last-Modified", "Tue, 01 Jan 2019 00:00:00 GMT")
            self.send_header("ETag", '"openms-s3-test"')
            if requested:
                self.send_header("Content-Range", f"bytes {start}-{end}/{len(data)}")
            self.end_headers()
            if send_body:
                self.wfile.write(data[start:end + 1])

        def log_message(self, *_):
            pass

    with ThreadingHTTPServer(("127.0.0.1", 0), ObjectHandler) as server:
        worker = Thread(target=server.serve_forever)
        worker.start()
        try:
            yield server.server_port, ranges
        finally:
            server.shutdown()
            worker.join()


@pytest.mark.parametrize("case", CASES)
def test_s3_coexistence_and_exit(case, s3_endpoint, tmp_path):
    if case != "native_only":
        try:
            from pyarrow import fs

            fs.S3FileSystem
        except (ImportError, AttributeError) as error:
            if ISOLATED_WHEEL:
                pytest.fail(f"The wheel coexistence test requires PyArrow with S3: {error}")
            pytest.skip(f"PyArrow S3 is unavailable: {error}")

    port, ranges = s3_endpoint
    script = SETUP + CASES[case] + 'print("end of script", flush=True)\n'

    child = subprocess.run(
        [sys.executable, "-c", script, str(port), str(FIXTURE), str(tmp_path / "local.parquet")],
        capture_output=True,
        text=True,
        timeout=120,
        env=dict(os.environ, AWS_ACCESS_KEY_ID="local-test", AWS_SECRET_ACCESS_KEY="local-test",
                 AWS_SESSION_TOKEN="", AWS_EC2_METADATA_DISABLED="true",
                 NO_PROXY="127.0.0.1,localhost", no_proxy="127.0.0.1,localhost"),
    )
    output = child.stdout + child.stderr
    if child.returncode == 77:
        if REQUIRE_S3:
            pytest.fail("OpenMS was built without S3 support, but PYOPENMS_REQUIRE_S3=1")
        pytest.skip("OpenMS was built without S3 support")
    assert child.returncode == 0, output
    assert "end of script" in child.stdout
    # The fixture's two spectrum fragments and one chromatogram, excluding the footer.
    assert {(10563, 332143), (332144, 651946), (651947, 655444)} <= set(ranges), ranges
    if case != "native_only":
        assert (29, 39) in ranges, ranges
    else:
        assert "owned S3 no longer usable" in output
        assert "it was shut down (S3InputSource::finalize())" in output
