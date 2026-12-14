"""Locate the PeptDeep ONNX models, downloading them on first use.

The models (AlphaPeptDeep's pretrained generic MS2, RT and CCS models, ~22 MB together) are not
shipped in the pyOpenMS wheel. The first time a PeptDeep predictor is constructed without an
explicit ``model_path``, its model is downloaded from the OpenMS archive into a per-user cache,
checked against the SHA256 listed in ``share/OpenMS/models/peptdeep_models.tsv`` and reused from
then on. A model whose checksum does not match is never used.

Where a model is looked for, in this order:

1. ``$PYOPENMS_PEPTDEEP_MODEL_DIR/<file>`` -- a directory you filled yourself (e.g. offline or on a
   cluster without internet access; see :func:`download_peptdeep_models`). If the variable is set, only
   this directory is used: a missing or corrupted model there is an error, never a download.
2. ``$OPENMS_DATA_PATH/models/<file>`` -- an OpenMS installation that ships the models
3. the cache (in a subdirectory per checksum), ``$PYOPENMS_CACHE_DIR/models`` if set, otherwise the
   platform's user cache directory
   (``~/.cache/pyopenms/models`` on Linux, ``~/Library/Caches/pyopenms/models`` on macOS,
   ``%LOCALAPPDATA%\\pyopenms\\Cache\\models`` on Windows)

``$PYOPENMS_MODEL_URL`` replaces the base URL the models are downloaded from (a mirror).
"""

from __future__ import annotations

import hashlib
import os
import sys
import tempfile
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional

__all__ = ["peptdeep_model_path", "download_peptdeep_models", "peptdeep_model_cache_dir"]

DEFAULT_MODEL_URL = "https://archive.openms.de/openms/models"
MANIFEST_NAME = "peptdeep_models.tsv"
#: a download larger than this is aborted before it fills the disk (the models are 3-16 MB)
MAX_MODEL_BYTES = 1 << 30

#: predictor -> model file
MODELS = {
    "ms2": "peptdeep_ms2_dynamic.onnx",
    "rt": "peptdeep_rt_dynamic.onnx",
    "ccs": "peptdeep_ccs_dynamic.onnx",
}


def _share_dirs() -> List[Path]:
    dirs = []
    env = os.environ.get("OPENMS_DATA_PATH")
    if env:
        dirs.append(Path(env))
    dirs.append(Path(__file__).resolve().parent / "share" / "OpenMS")
    return dirs


def _manifest() -> Dict[str, str]:
    """file name -> SHA256, from share/OpenMS/models/peptdeep_models.tsv"""
    for share in _share_dirs():
        path = share / "models" / MANIFEST_NAME
        if path.is_file():
            checksums = {}
            for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
                if not line.strip() or line.startswith("#"):
                    continue
                # as src/openms/CMakeLists.txt reads it: file<TAB>sha256 (lower-case hex)
                fields = line.split("\t")
                if len(fields) != 2 or not fields[0] or len(fields[1]) != 64 or fields[1].strip("0123456789abcdef"):
                    raise RuntimeError("Malformed line %d in %s: %r (expected file<TAB>sha256, 64 lower-case hex digits)"
                                       % (number, path, line))
                checksums[fields[0]] = fields[1]
            return checksums
    raise RuntimeError(
        "The PeptDeep model list (models/%s) is missing from the OpenMS share directory (%s); "
        "pass model_path= to the predictor instead."
        % (MANIFEST_NAME, ", ".join(str(d) for d in _share_dirs()))
    )


def peptdeep_model_cache_dir() -> Path:
    """The directory downloaded models are kept in."""
    env = os.environ.get("PYOPENMS_CACHE_DIR")
    if env:
        return Path(env) / "models"
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local") / "pyopenms" / "Cache"
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Caches" / "pyopenms"
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "pyopenms"
    return base / "models"


def _cached_path(name: str, sha256: str) -> Path:
    """Where the model with this checksum is kept in the cache"""
    return peptdeep_model_cache_dir() / sha256[:16] / name


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _download(name: str, sha256: str, target: Path) -> None:
    url = os.environ.get("PYOPENMS_MODEL_URL", DEFAULT_MODEL_URL).rstrip("/") + "/" + name
    target.parent.mkdir(parents=True, exist_ok=True)
    print("pyOpenMS: downloading PeptDeep model %s from %s to %s ..." % (name, url, target.parent),
          file=sys.stderr, flush=True)
    # Download next to the target and rename it into place only once its checksum is right, so that
    # an interrupted download, a concurrent one or a corrupted one never leaves a usable-looking file.
    fd, tmp = tempfile.mkstemp(prefix=name + ".", suffix=".part", dir=str(target.parent))
    try:
        digest = hashlib.sha256()
        received = 0
        with os.fdopen(fd, "wb") as out, urllib.request.urlopen(url, timeout=60) as response:
            for block in iter(lambda: response.read(1 << 20), b""):
                received += len(block)
                if received > MAX_MODEL_BYTES:
                    raise RuntimeError("The PeptDeep model downloaded from %s exceeds %d bytes; it was discarded."
                                       % (url, MAX_MODEL_BYTES))
                digest.update(block)
                out.write(block)
        if digest.hexdigest() != sha256:
            raise RuntimeError(
                "The PeptDeep model downloaded from %s has SHA256 %s, expected %s; it was discarded."
                % (url, digest.hexdigest(), sha256)
            )
        os.chmod(tmp, 0o644)  # mkstemp creates 0600; a shared model directory has to be readable by all
        os.replace(tmp, target)
    except (urllib.error.URLError, OSError) as e:
        raise RuntimeError(
            "Could not download the PeptDeep model %s from %s (%s). Download it yourself and either pass "
            "model_path= to the predictor or put it into the directory named by PYOPENMS_PEPTDEEP_MODEL_DIR; "
            "its SHA256 is %s." % (name, url, e, sha256)
        ) from e
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def peptdeep_model_path(model: str, download: bool = True) -> str:
    """Path of a verified PeptDeep model file, downloading it into the cache if needed.

    :param model: ``"ms2"``, ``"rt"``, ``"ccs"`` or a model file name from the manifest
    :param download: download the model if it is not available yet (otherwise raise)
    :return: the path of a file whose SHA256 matches the manifest
    """
    name = MODELS.get(model, model)
    checksums = _manifest()
    if name not in checksums:
        raise ValueError("Unknown PeptDeep model '%s'; known: %s" % (model, ", ".join(sorted(MODELS))))
    sha256 = checksums[name]

    # a directory set aside for the models is meant to be used: a missing or wrong file there is an error, rather
    # than a download (on an offline machine, a timeout) that does not mention it
    if os.environ.get("PYOPENMS_PEPTDEEP_MODEL_DIR"):
        own = Path(os.environ["PYOPENMS_PEPTDEEP_MODEL_DIR"]) / name
        if not own.is_file():
            raise RuntimeError(
                "The PeptDeep model %s is not in PYOPENMS_PEPTDEEP_MODEL_DIR (%s); put it there (e.g. with "
                "pyopenms.download_peptdeep_models(%r)) or unset the variable." % (name, own, str(own.parent)))
        actual = _sha256(own)
        if actual != sha256:
            raise RuntimeError("%s in PYOPENMS_PEPTDEEP_MODEL_DIR has SHA256 %s, expected %s; replace it."
                               % (own, actual, sha256))
        return str(own)

    candidates = [share / "models" / name for share in _share_dirs()]
    # keyed by the checksum: pyOpenMS versions with other models of the same name, sharing the cache, neither
    # replace each other's verified files nor download them in turn
    cached = _cached_path(name, sha256)
    candidates.append(cached)

    mismatched = []
    for path in candidates:
        if path.is_file():
            try:
                actual = _sha256(path)
            except OSError as e:  # e.g. an unreadable copy in OPENMS_DATA_PATH: try the next place
                mismatched.append("%s (%s)" % (path, e))
                continue
            if actual == sha256:
                return str(path)
            mismatched.append(str(path))

    if not download:
        raise RuntimeError(
            "The PeptDeep model %s is not available%s; call pyopenms.download_peptdeep_models() to fetch it."
            % (name, (" (checksum mismatch: %s)" % ", ".join(mismatched)) if mismatched else "")
        )
    _download(name, sha256, cached)  # replaces a cached file with a wrong checksum
    return str(cached)


def _unavailable_predictor(name: str) -> type:
    """A stand-in for a PeptDeep predictor in a pyOpenMS built without ONNX Runtime."""

    def __init__(self, *args, **kwargs):
        raise ImportError(
            "%s is not available: this pyOpenMS was built without ONNX Runtime (pyopenms.HAS_ONNX is False). "
            "Install a pyOpenMS wheel from PyPI, which includes it, or build OpenMS with -DWITH_ONNX=ON." % name
        )

    return type(name, (), {"__init__": __init__, "__doc__": "Unavailable: pyOpenMS was built without ONNX Runtime."})


def download_peptdeep_models(target_dir: Optional[str] = None) -> List[str]:
    """Download all PeptDeep models now (e.g. before going offline), verifying their checksums.

    :param target_dir: where to put them; default: the directory named by ``PYOPENMS_PEPTDEEP_MODEL_DIR``
        if that is set (it is then the only place models are looked for), otherwise the cache. To use
        another directory later, set ``PYOPENMS_PEPTDEEP_MODEL_DIR`` to it.
    :return: the paths of the models
    """
    if target_dir is None and os.environ.get("PYOPENMS_PEPTDEEP_MODEL_DIR"):
        target_dir = os.environ["PYOPENMS_PEPTDEEP_MODEL_DIR"]
    paths = []
    for name, sha256 in _manifest().items():
        if target_dir is None:
            paths.append(peptdeep_model_path(name))
            continue
        target = Path(target_dir) / name
        if not (target.is_file() and _sha256(target) == sha256):
            _download(name, sha256, target)
        paths.append(str(target))
    return paths
