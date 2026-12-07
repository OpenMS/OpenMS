"""
S3 in a process that has pyarrow's Arrow and AWS SDK loaded too (OpenMS issue #11033).

pyopenms imports pyarrow.fs when pyarrow is installed, so pyarrow's Arrow and AWS SDK are
loaded next to the ones linked into libOpenMS. On macOS, dyld merges weak symbols of the
same name across libraries, so unless libOpenMS keeps its copies private, the two AWS SDK
versions run each other's code: the macOS wheel aborted ("mutex lock failed: Invalid
argument") as soon as either side set up S3.

Each case runs in a child process, so an abort shows up as the child's exit status and
output instead of ending the test session. None of them needs the network: "s3://" is an
invalid URI, rejected after S3 is set up, and the pyarrow client is not used.
"""

import subprocess
import sys

import pytest

pyarrow_fs = pytest.importorskip("pyarrow.fs")
if not hasattr(pyarrow_fs, "S3FileSystem"):
    pytest.skip("pyarrow was built without S3 support", allow_module_level=True)

NO_S3 = "built without S3 support"

OPENMS_S3 = """
try:
    oms.MzMLFile().load("s3://", oms.MSExperiment())
    print("OPENMS-S3: loaded", flush=True)
except Exception as error:
    print("OPENMS-S3: exception:", error, flush=True)
"""

PYARROW_S3 = """
pyarrow.fs.S3FileSystem(anonymous=True, region="us-east-1")
print("PYARROW-S3: ok", flush=True)
"""

CASES = {
    "pyarrow_s3_first": "import pyarrow.fs\n" + PYARROW_S3 + "import pyopenms as oms\n" + OPENMS_S3,
    "openms_s3_first": "import pyopenms as oms\nimport pyarrow.fs\n" + OPENMS_S3 + PYARROW_S3,
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_s3_next_to_pyarrow(case):
    child = subprocess.run([sys.executable, "-c", CASES[case]], capture_output=True, text=True, timeout=300)
    output = child.stdout + child.stderr
    if NO_S3 in output:
        pytest.skip("OpenMS was built without S3 support")
    assert child.returncode == 0, f"exit status {child.returncode}:\n{output}"
    assert "OPENMS-S3: exception:" in child.stdout, output
    assert "PYARROW-S3: ok" in child.stdout, output
