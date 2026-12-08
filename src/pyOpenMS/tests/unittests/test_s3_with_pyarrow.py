"""
S3 in a process that has pyarrow's Arrow and AWS SDK loaded too (OpenMS issue #11033).

pyopenms imports pyarrow.fs when pyarrow is installed, so pyarrow's Arrow and AWS SDK are
loaded next to the ones linked into libOpenMS. On macOS, dyld merges weak symbols of the
same name across libraries, so unless libOpenMS keeps its copies private, the two AWS SDK
versions run each other's code: the macOS wheel aborted ("mutex lock failed: Invalid
argument") as soon as either side set up S3.

Each case runs in a child process, so an abort shows up as the child's exit status and
output instead of ending the test session, and a hang at exit (the shutdown of the AWS SDK
on Windows, see S3InputSource::finalize()) as a timeout. None of them needs the network: OpenMS sets up
S3 and then rejects "s3:///run.mzML" (no bucket) in Arrow's URI parser, before any
request, and the pyarrow client is not used.

Without S3 support in OpenMS the test is skipped, unless PYOPENMS_REQUIRE_S3=1: the wheel
workflow sets it, as every wheel is built with Arrow's S3 filesystem. It is skipped without a
pyarrow with S3; test_openms_has_s3 still requires S3 in OpenMS then.
"""

import os
import subprocess
import sys

import pytest

try:
    import pyarrow.fs

    pyarrow.fs.S3FileSystem  # pyarrow.fs raises ImportError (not AttributeError) for a component it was built without
    NO_PYARROW_S3 = None
except (ImportError, AttributeError) as error:
    NO_PYARROW_S3 = f"needs pyarrow with S3 support ({type(error).__name__}: {error})"

REQUIRE_S3 = os.environ.get("PYOPENMS_REQUIRE_S3") == "1"
NO_S3 = "built without S3 support"
INIT_FAILED = "Cannot initialize S3"
# Arrow's S3Options::FromUri, reached through S3InputSource's openObject() once S3 is set up
REJECTED_URI = "Missing bucket name in S3 URI"

OPENMS_S3 = """
try:
    oms.MzMLFile().load("s3:///run.mzML", oms.MSExperiment())
    print("OPENMS-S3: loaded", flush=True)
except Exception as error:
    print("OPENMS-S3: exception:", error, flush=True)
"""

PYARROW_S3 = """
pyarrow.fs.S3FileSystem(anonymous=True, region="us-east-1")
print("PYARROW-S3: ok", flush=True)
"""

# the last line of each case: if the child then does not end, it hangs at exit
END = 'print("CHILD: end of script", flush=True)\n'

CASES = {
    "pyarrow_s3_first": "import pyarrow.fs\n" + PYARROW_S3 + "import pyopenms as oms\n" + OPENMS_S3 + END,
    "openms_s3_first": "import pyopenms as oms\nimport pyarrow.fs\n" + OPENMS_S3 + PYARROW_S3 + END,
}

TIMEOUT = 120  # seconds; a case takes a few seconds (importing pyopenms)


def _text(output):
    """The output a TimeoutExpired carries: None, bytes or str, depending on the platform"""
    if output is None:
        return ""
    return output.decode(errors="replace") if isinstance(output, bytes) else output


@pytest.mark.skipif(not REQUIRE_S3, reason="S3 support is optional without PYOPENMS_REQUIRE_S3=1")
def test_openms_has_s3():
    """S3 support in OpenMS, whether pyarrow has S3 or not"""
    import pyopenms

    assert pyopenms.S3InputSource.isAvailable(), "OpenMS was built without S3 support, but PYOPENMS_REQUIRE_S3=1"


@pytest.mark.parametrize("case", sorted(CASES))
def test_s3_next_to_pyarrow(case):
    if NO_PYARROW_S3:
        pytest.skip(NO_PYARROW_S3)
    try:
        child = subprocess.run([sys.executable, "-c", CASES[case]], capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired as timeout:
        pytest.fail(f"the child did not end within {TIMEOUT} s (a hang at exit if it printed 'CHILD: end of script'):\n"
                    + _text(timeout.stdout) + _text(timeout.stderr))
    output = child.stdout + child.stderr
    # an abort or crash fails the test whatever else the output says
    assert child.returncode == 0, f"exit status {child.returncode}:\n{output}"
    if NO_S3 in output:
        if REQUIRE_S3:
            pytest.fail("OpenMS was built without S3 support, but PYOPENMS_REQUIRE_S3=1:\n" + output)
        pytest.skip("OpenMS was built without S3 support")
    assert INIT_FAILED not in output, output
    assert "OPENMS-S3: exception:" in child.stdout, output
    assert REJECTED_URI in output, "the S3 URI was not rejected by Arrow after S3 was set up:\n" + output
    assert "PYARROW-S3: ok" in child.stdout, output
    assert "CHILD: end of script" in child.stdout, output
