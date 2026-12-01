"""PeptDeep (ONNX) prediction: instrument names, model download cache, and the predictors."""

import csv
import hashlib
import os
from pathlib import Path

import numpy as np
import pytest

import pyopenms as oms
from pyopenms import _peptdeep_models as models

needs_onnx = pytest.mark.skipif(not oms.HAS_ONNX, reason="pyOpenMS built without ONNX Runtime")

# reference predictions shared with the C++ class test (PeptDeepInference_test)
CLASS_TEST_DATA = Path(__file__).resolve().parents[3] / "tests" / "class_tests" / "openms" / "data"


# --------------------------------------------------------------------------------------------
# PeptDeepInstrument (available in every build)
# --------------------------------------------------------------------------------------------

def test_instrument_classes():
    assert oms.PeptDeepInstrument.names() == ["QE", "Lumos", "timsTOF", "SciexTOF", "ThermoTOF"]
    for i, name in enumerate(oms.PeptDeepInstrument.names()):
        assert oms.PeptDeepInstrument.index(name) == i
        assert oms.PeptDeepInstrument.resolve(name.lower()) == name


@pytest.mark.parametrize("name, instrument", [
    ("Astral", "Lumos"),                # peptdeep's instrument_group
    ("Orbitrap Astral", "Lumos"),
    ("Orbitrap Eclipse", "Lumos"),
    ("Orbitrap Fusion Lumos", "Lumos"),
    ("Exploris 480", "QE"),
    ("Q Exactive HF-X", "QE"),
    ("q_exactive_plus", "QE"),
    ("timsTOF Pro 2", "timsTOF"),
])
def test_instrument_aliases(name, instrument):
    assert oms.PeptDeepInstrument.resolve(name) == instrument
    assert oms.PeptDeepInstrument.index(name) == oms.PeptDeepInstrument.names().index(instrument)


def test_instrument_alias_table():
    aliases = oms.PeptDeepInstrument.aliases()
    assert aliases["Astral"] == "Lumos" and aliases["Exploris480"] == "QE"
    assert set(aliases.values()) <= set(oms.PeptDeepInstrument.names())


@pytest.mark.parametrize("name", ["", "Q", "QE2", "Orbitrap", "Synapt"])
def test_unknown_instrument_is_an_error(name):
    with pytest.raises(ValueError, match="Unknown PeptDeep instrument"):
        oms.PeptDeepInstrument.resolve(name)


def test_instrument_index_range():
    assert oms.PeptDeepInstrument.index(7) == 7
    with pytest.raises(ValueError):
        oms.PeptDeepInstrument.index(8)
    with pytest.raises(ValueError):
        oms.PeptDeepInstrument.index(-1)


# --------------------------------------------------------------------------------------------
# Model download and cache (offline: "downloads" from a file:// URL)
# --------------------------------------------------------------------------------------------

@pytest.fixture
def fake_models(tmp_path, monkeypatch):
    """A share directory whose manifest lists a fake model, a 'server' that has it, and an empty cache."""
    payload = b"not really an ONNX model"
    sha256 = hashlib.sha256(payload).hexdigest()
    share = tmp_path / "share"
    (share / "models").mkdir(parents=True)
    (share / "models" / models.MANIFEST_NAME).write_text(
        "# comment\nfake_model.onnx\t%s\n" % sha256, encoding="utf-8")
    server = tmp_path / "server"
    server.mkdir()
    (server / "fake_model.onnx").write_bytes(payload)

    monkeypatch.setenv("OPENMS_DATA_PATH", str(share))
    monkeypatch.setenv("PYOPENMS_MODEL_URL", server.as_uri())
    monkeypatch.setenv("PYOPENMS_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.delenv("PYOPENMS_PEPTDEEP_MODEL_DIR", raising=False)
    return {"payload": payload, "sha256": sha256, "server": server, "cache": tmp_path / "cache" / "models",
            "share": share}


def test_download_on_first_use(fake_models, monkeypatch):
    path = Path(models.peptdeep_model_path("fake_model.onnx"))
    assert path == fake_models["cache"] / fake_models["sha256"][:16] / "fake_model.onnx"
    assert path.read_bytes() == fake_models["payload"]
    assert not list(fake_models["cache"].rglob("*.part"))

    # the second time, the cached file is used without downloading
    def no_download(*args):
        raise AssertionError("downloaded again")
    monkeypatch.setattr(models, "_download", no_download)
    assert Path(models.peptdeep_model_path("fake_model.onnx")) == path


def test_corrupted_cache_is_replaced(fake_models):
    cached = fake_models["cache"] / fake_models["sha256"][:16] / "fake_model.onnx"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(b"truncated")
    path = models.peptdeep_model_path("fake_model.onnx")
    assert Path(path) == cached
    assert cached.read_bytes() == fake_models["payload"]


def test_cache_is_keyed_by_checksum(fake_models):
    """A model of the same name with another checksum (another pyOpenMS version sharing the cache) is kept apart."""
    other = fake_models["cache"] / ("0" * 16) / "fake_model.onnx"
    other.parent.mkdir(parents=True)
    other.write_bytes(b"another version's model")
    path = Path(models.peptdeep_model_path("fake_model.onnx"))
    assert path != other and path.read_bytes() == fake_models["payload"]
    assert other.read_bytes() == b"another version's model"


def test_oversized_download_is_aborted(fake_models, monkeypatch):
    monkeypatch.setattr(models, "MAX_MODEL_BYTES", 4)
    with pytest.raises(RuntimeError, match="exceeds 4 bytes"):
        models.peptdeep_model_path("fake_model.onnx")
    assert not [p for p in fake_models["cache"].rglob("*") if p.is_file()]


def test_unreadable_share_copy_is_skipped(fake_models, monkeypatch):
    """A copy that cannot be read (e.g. no permission) is passed over for the next place, not an error."""
    share_copy = fake_models["share"] / "models" / "fake_model.onnx"
    share_copy.write_bytes(fake_models["payload"])
    real_sha256 = models._sha256

    def unreadable(path):
        if Path(path) == share_copy:
            raise PermissionError("Permission denied")
        return real_sha256(path)
    monkeypatch.setattr(models, "_sha256", unreadable)
    path = Path(models.peptdeep_model_path("fake_model.onnx"))
    assert path == fake_models["cache"] / fake_models["sha256"][:16] / "fake_model.onnx"
    # without a download to fall back to, the error names the unreadable copy
    path.unlink()
    with pytest.raises(RuntimeError, match="Permission denied"):
        models.peptdeep_model_path("fake_model.onnx", download=False)


def test_download_with_wrong_checksum_is_discarded(fake_models):
    (fake_models["server"] / "fake_model.onnx").write_bytes(b"tampered")
    with pytest.raises(RuntimeError, match="SHA256"):
        models.peptdeep_model_path("fake_model.onnx")
    assert not [p for p in fake_models["cache"].rglob("*") if p.is_file()]


def test_download_failure_explains_what_to_do(fake_models):
    (fake_models["server"] / "fake_model.onnx").unlink()
    with pytest.raises(RuntimeError, match="PYOPENMS_PEPTDEEP_MODEL_DIR"):
        models.peptdeep_model_path("fake_model.onnx")


def test_no_download(fake_models):
    with pytest.raises(RuntimeError, match="download_peptdeep_models"):
        models.peptdeep_model_path("fake_model.onnx", download=False)


def test_model_dir_and_share_take_precedence(fake_models, tmp_path, monkeypatch):
    own = tmp_path / "own"
    own.mkdir()
    (own / "fake_model.onnx").write_bytes(fake_models["payload"])
    monkeypatch.setenv("PYOPENMS_PEPTDEEP_MODEL_DIR", str(own))
    assert Path(models.peptdeep_model_path("fake_model.onnx")) == own / "fake_model.onnx"

    monkeypatch.delenv("PYOPENMS_PEPTDEEP_MODEL_DIR")
    (fake_models["share"] / "models" / "fake_model.onnx").write_bytes(fake_models["payload"])
    assert Path(models.peptdeep_model_path("fake_model.onnx")) == fake_models["share"] / "models" / "fake_model.onnx"
    assert not fake_models["cache"].exists()


def test_download_all_fills_the_model_dir(fake_models, tmp_path, monkeypatch):
    """With PYOPENMS_PEPTDEEP_MODEL_DIR set (and empty), download_peptdeep_models() fills it, ready for offline use."""
    own = tmp_path / "own"
    own.mkdir()
    monkeypatch.setenv("PYOPENMS_PEPTDEEP_MODEL_DIR", str(own))
    assert oms.download_peptdeep_models() == [str(own / "fake_model.onnx")]
    assert models.peptdeep_model_path("fake_model.onnx") == str(own / "fake_model.onnx")
    assert not fake_models["cache"].exists()


def test_download_all_to_directory(fake_models, tmp_path):
    paths = oms.download_peptdeep_models(str(tmp_path / "offline"))
    assert paths == [str(tmp_path / "offline" / "fake_model.onnx")]


@pytest.fixture
def manifest():
    """The installed model list; a build without share data (NO_SHARE) has none."""
    try:
        return models._manifest()
    except RuntimeError as e:
        pytest.skip(str(e))


def test_unknown_model(manifest):
    with pytest.raises(ValueError, match="Unknown PeptDeep model"):
        models.peptdeep_model_path("nonexistent")


def test_manifest_lists_the_models(manifest):
    assert set(models.MODELS.values()) <= set(manifest)


@pytest.mark.parametrize("line", ["fake_model.onnx\t%s\t" % ("0" * 64), "fake_model.onnx %s" % ("0" * 64),
                                  "fake_model.onnx\t%s" % ("A" * 64), "fake_model.onnx\tabc"])
def test_malformed_manifest(fake_models, line):
    (fake_models["share"] / "models" / models.MANIFEST_NAME).write_text(line + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="Malformed line 1"):
        models.peptdeep_model_path("fake_model.onnx")


def test_model_dir_is_used_exclusively(fake_models, tmp_path, monkeypatch):
    """A model directory that is set but lacks the model (or has a corrupted one) is an error, not a download."""
    def no_download(*args):
        raise AssertionError("downloaded")
    monkeypatch.setattr(models, "_download", no_download)
    own = tmp_path / "own"
    own.mkdir()
    monkeypatch.setenv("PYOPENMS_PEPTDEEP_MODEL_DIR", str(own))
    with pytest.raises(RuntimeError, match="not in PYOPENMS_PEPTDEEP_MODEL_DIR"):
        models.peptdeep_model_path("fake_model.onnx")
    (own / "fake_model.onnx").write_bytes(b"truncated")
    with pytest.raises(RuntimeError, match="has SHA256"):
        models.peptdeep_model_path("fake_model.onnx")


# --------------------------------------------------------------------------------------------
# Predictors (need ONNX and the real models; skipped if they cannot be downloaded)
# --------------------------------------------------------------------------------------------

def _model(which):
    try:
        return models.peptdeep_model_path(which)
    except RuntimeError as e:
        pytest.skip("PeptDeep model not available: %s" % e)


@pytest.fixture(scope="module")
def ms2():
    return oms.PeptDeepMS2Inference(_model("ms2"), threads=2)


@needs_onnx
def test_default_constructor_finds_the_model():
    _model("ms2")  # skip if it cannot be downloaded
    assert oms.PeptDeepMS2Inference().predictMS2("PEPTIDEK", 2)[0].shape == (7, 8)


@needs_onnx
def test_predict_spectra(ms2):
    spec, = ms2.predictSpectra(["PEPTIDEK"], charges=2, nce=30, instrument="QE")
    assert spec.getMSLevel() == 2
    assert spec.getName() == "PEPTIDEK/2"
    mz, intensity = spec.get_peaks()
    assert np.all(np.diff(mz) > 0)
    names = list(spec.getStringDataArrays()[0])
    assert spec.getStringDataArrays()[0].getName() == "IonNames"
    assert len(names) == spec.size() == len(spec.getIntegerDataArrays()[0])
    # base peak y6+ (reference: Python ONNX Runtime), at its theoretical m/z
    base = int(np.argmax(intensity))
    assert names[base] == "y6+"
    assert intensity[base] == pytest.approx(1.0)
    y6 = oms.AASequence.fromString("PTIDEK").getMonoWeight(oms.Residue.ResidueType.YIon, 1)
    assert mz[base] == pytest.approx(y6, abs=1e-6)
    assert intensity.min() >= 0.01
    prec = spec.getPrecursors()[0]
    assert prec.getCharge() == 2
    assert prec.getMZ() == pytest.approx(oms.AASequence.fromString("PEPTIDEK").getMZ(2))


@needs_onnx
def test_predict_spectra_inputs(ms2):
    peps = ["PEPTIDEK", oms.AASequence.fromString("PEPTM(Oxidation)IDEK")]
    spectra = ms2.predictSpectra(peps, charges=[2, 3], nce=[28, 32], instrument=["QE", "Orbitrap Astral"])
    assert [s.getName() for s in spectra] == ["PEPTIDEK/2", "PEPTM(Oxidation)IDEK/3"]
    # a single peptide (str) is a list of one
    assert ms2.predictSpectra("PEPTIDEK", 2)[0].getName() == "PEPTIDEK/2"
    # an instrument index selects the same as its name
    by_name = ms2.predictMS2("PEPTIDEK", 2, instrument="Lumos")[0]
    by_index = ms2.predictMS2("PEPTIDEK", 2, instrument=1)[0]
    np.testing.assert_array_equal(by_name, by_index)
    # numpy scalars and arrays
    ms2.predictSpectra(["PEPTIDEK", "PEPTIDER"], charges=np.array([2, 3]), nce=np.float32(30))
    # min_intensity=0 keeps every predicted fragment
    assert ms2.predictSpectra("PEPTIDEK", 2, min_intensity=0)[0].size() >= ms2.predictSpectra("PEPTIDEK", 2)[0].size()
    # a singly charged precursor has no doubly charged fragments
    assert set(ms2.predictSpectra("PEPTIDEK", 1)[0].getIntegerDataArrays()[0]) == {1}


@needs_onnx
def test_predict_spectra_modloss(ms2):
    """Phosphorylated S/T fragments lose H3PO4 (peptdeep's modloss channels); nothing else does."""
    spec, = ms2.predictSpectra("PEPS(Phospho)TIDEK", 2, instrument="Lumos", min_intensity=0, modloss=True)
    names = list(spec.getStringDataArrays()[0])
    mz, intensity = spec.get_peaks()
    losses = [n for n in names if "-" in n]
    assert losses and all(n.split("-")[1].rstrip("+") == "H3O4P1" for n in losses)
    # only fragments that contain S4: b4..b8, y6..y8
    for n in losses:
        ordinal = int(n[1:n.index("-")])
        assert ordinal >= (4 if n[0] == "b" else 6)
    # the base peak is y7 - H3PO4, at its m/z
    base = int(np.argmax(intensity))
    assert names[base] == "y7-H3O4P1+"
    y7 = oms.AASequence.fromString("PS(Phospho)TIDEK").getMonoWeight(oms.Residue.ResidueType.YIon, 1)
    assert mz[base] == pytest.approx(y7 - oms.EmpiricalFormula("H3PO4").getMonoWeight(), abs=1e-6)
    # modloss=False: only b and y ions, base peak 1 again
    plain, = ms2.predictSpectra("PEPS(Phospho)TIDEK", 2, instrument="Lumos", min_intensity=0, modloss=False)
    assert not any("-" in n for n in plain.getStringDataArrays()[0])
    assert plain.size() == spec.size() - len(losses)
    assert plain.get_peaks()[1].max() == pytest.approx(1.0)
    # no modloss for oxidised M (as in peptdeep) or unmodified peptides
    for pep in ("PEPTM(Oxidation)IDEK", "PEPTIDEK"):
        assert not any("-" in n for n in ms2.predictSpectra(pep, 2, min_intensity=0, modloss=True)[0].getStringDataArrays()[0])
    # off by default (as in peptdeep, ProSE and its rescoring)
    default, = ms2.predictSpectra("PEPS(Phospho)TIDEK", 2, instrument="Lumos", min_intensity=0)
    assert list(default.getStringDataArrays()[0]) == list(plain.getStringDataArrays()[0])


@needs_onnx
@pytest.mark.skipif(not (CLASS_TEST_DATA / "peptdeep_ms2_layout_4channels.onnx").exists(),
                    reason="needs the OpenMS source tree")
@pytest.mark.parametrize("fixture, message", [("peptdeep_ms2_layout_4channels.onnx", "MS2 model predicts"),
                                              ("peptdeep_ms2_layout_short.onnx", "MS2 model predicts"),
                                              ("peptdeep_ms2_layout_float16.onnx", "read float32")])
def test_incompatible_model_layout_is_refused(fixture, message):
    """A model (model_path) whose output is not PeptDeep's 8-channel float32 layout raises instead of mislabelling
    ions or reading float16 values as float32."""
    model = oms.PeptDeepMS2Inference(str(CLASS_TEST_DATA / fixture), threads=1)
    with pytest.raises(RuntimeError, match=message):
        model.predictMS2("PEPTIDEK", 2)
    with pytest.raises(RuntimeError, match=message):
        model.predictSpectra("PEPTIDEK", 2, modloss=False)


@needs_onnx
@pytest.mark.skipif(not (CLASS_TEST_DATA / "peptdeep_scalar_layout_constant.onnx").exists(),
                    reason="needs the OpenMS source tree")
@pytest.mark.parametrize("fixture, message", [("peptdeep_scalar_layout_constant.onnx", r"shape \[1\]"),
                                              ("peptdeep_scalar_layout_2channels.onnx", r"shape \[2, 2\]"),
                                              ("peptdeep_ms2_layout_float16.onnx", "read float32")])
def test_rt_ccs_output_layout_is_checked(fixture, message):
    """RT and CCS models (model_path) must predict one float32 value per peptide."""
    peps = ["PEPTIDEK", "PEPTIDER"]  # one batch: same length
    with pytest.raises(RuntimeError, match=message):
        oms.PeptDeepRTInference(str(CLASS_TEST_DATA / fixture), threads=1).predictRT(peps)
    with pytest.raises(RuntimeError, match=message):
        oms.PeptDeepCCSInference(str(CLASS_TEST_DATA / fixture), threads=1).predictCCS(peps, 2)


@needs_onnx
def test_to_spectrum(ms2):
    """toSpectrum() decodes a prediction of predictMS2() as predictSpectra() does."""
    peps, charges = ["PEPTIDEK", "AGHS(Phospho)EWQK"], [2, 3]
    preds = ms2.predictMS2(peps, charges, instrument="Lumos")
    for pep, z, pred in zip(peps, charges, preds):
        for modloss in (False, True):
            a = oms.PeptDeepMS2Inference.toSpectrum(pep, z, pred, modloss=modloss)
            b, = ms2.predictSpectra(pep, z, instrument="Lumos", modloss=modloss)
            np.testing.assert_array_equal(a.get_peaks()[0], b.get_peaks()[0])
            np.testing.assert_array_equal(a.get_peaks()[1], b.get_peaks()[1])
            assert list(a.getStringDataArrays()[0]) == list(b.getStringDataArrays()[0])
    # flat lists work too; a prediction of another length is refused
    flat = preds[0].ravel().tolist()
    assert oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, flat).size() == ms2.predictSpectra("PEPTIDEK", 2)[0].size()
    with pytest.raises(ValueError, match=r"has 56 values, but a prediction for a peptide of 9 residues"):
        oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEKK", 2, flat)
    # a one-residue peptide has no cleavage position: the precursor only, also within a batch
    single, other = ms2.predictSpectra(["K", "PEPTIDEK"], [1, 2], instrument="Lumos")
    assert single.size() == 0 and len(single.getPrecursors()) == 1
    assert other.size() == ms2.predictSpectra("PEPTIDEK", 2, instrument="Lumos")[0].size()
    assert oms.PeptDeepMS2Inference.toSpectrum("K", 1, []).size() == 0


@needs_onnx
def test_to_spectrum_checks_the_shape(ms2):
    """A matrix of another shape is refused before it is flattened: a transposed (8, 7) prediction has the same 56
    values as (7, 8), and flattened would put e.g. the value of b3+ at b2+."""
    pred = ms2.predictMS2("PEPTIDEK", 2)[0]
    assert pred.shape == (7, 8)
    with pytest.raises(ValueError, match=r"shape \(8, 7\), but a prediction for a peptide of 8 residues has shape \(7, 8\)"):
        oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred.T)
    with pytest.raises(ValueError, match="shape"):
        oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred.reshape(14, 4))
    with pytest.raises(ValueError, match="3 dimensions"):
        oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred.reshape(7, 2, 4))
    # the same matrix in Fortran order, or float64, is the same prediction
    ref = oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred)
    for same in (np.asfortranarray(pred), pred.astype(np.float64), pred.ravel()):
        got = oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, same)
        np.testing.assert_array_equal(got.get_peaks()[1], ref.get_peaks()[1])
        assert list(got.getStringDataArrays()[0]) == list(ref.getStringDataArrays()[0])


@needs_onnx
def test_min_intensity_is_exclusive():
    """Ions at exactly min_intensity are left out, as ProSE leaves out those at 0.01."""
    pred = np.zeros((7, 8), dtype=np.float32)
    pred[5, 2] = 1.0   # y2+ (cleavage position 5 of 7), the base peak
    pred[0, 0] = 0.5   # b1+
    pred[1, 0] = 0.25  # b2+
    names = lambda spec: sorted(spec.getStringDataArrays()[0])
    assert names(oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred, min_intensity=0.5)) == ["y2+"]
    assert names(oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred, min_intensity=0.25)) == ["b1+", "y2+"]
    assert names(oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", 2, pred, min_intensity=0)) == ["b1+", "b2+", "y2+"]


@needs_onnx
def test_charge_and_scalar_forms(ms2):
    """Charges as whole-number floats (e.g. a float64 DataFrame column) and 0-d numpy arrays are accepted."""
    ref = ms2.predictSpectra(["PEPTIDEK", "PEPTIDER"], [2, 3])
    for charges in (np.array([2.0, 3.0]), [2.0, 3.0], np.array([2, 3], dtype=np.int64)):
        got = ms2.predictSpectra(["PEPTIDEK", "PEPTIDER"], charges)
        assert [s.getName() for s in got] == [s.getName() for s in ref]
    one = ms2.predictSpectra(["PEPTIDEK", "PEPTIDER"], np.array(2), nce=np.asarray(30.0), instrument=np.array(0))
    assert [s.getName() for s in one] == ["PEPTIDEK/2", "PEPTIDER/2"]
    for bad in (2.5, float("inf"), float("nan"), 1e12, 0, -2):
        with pytest.raises(ValueError, match="positive whole number"):
            ms2.predictSpectra("PEPTIDEK", bad)
    with pytest.raises(ValueError, match="positive whole number"):
        oms.PeptDeepMS2Inference.toSpectrum("PEPTIDEK", float("inf"), np.zeros((7, 8), dtype=np.float32))
    # predictMS2 takes the charges as predictSpectra does, rather than passing 2.5 to the model
    np.testing.assert_array_equal(ms2.predictMS2("PEPTIDEK", 2.0)[0], ms2.predictMS2("PEPTIDEK", 2)[0])
    for bad in (2.5, 0):
        with pytest.raises(ValueError, match="positive whole number"):
            ms2.predictMS2("PEPTIDEK", bad)


@needs_onnx
def test_predict_spectra_errors(ms2):
    with pytest.raises(ValueError, match="Unknown PeptDeep instrument"):
        ms2.predictSpectra("PEPTIDEK", 2, instrument="Q Exactiv")
    with pytest.raises(ValueError, match="one per peptide"):
        ms2.predictSpectra(["PEPTIDEK", "PEPTIDER"], charges=[2, 2, 2])
    with pytest.raises(ValueError, match="no peptides"):
        ms2.predictSpectra([], 2)
    with pytest.raises(TypeError):
        ms2.predictSpectra([42], 2)


@needs_onnx
def test_max_fragment_charge():
    assert [oms.PeptDeepMS2Inference.maxFragmentCharge(z) for z in (1, 2, 3, 6)] == [1, 2, 2, 2]
    assert oms.PeptDeepMS2Inference.maxFragmentCharge(2.0) == 2
    for bad in (0, 1.5):
        with pytest.raises(ValueError, match="positive whole number"):
            oms.PeptDeepMS2Inference.maxFragmentCharge(bad)


@needs_onnx
def test_predict_ms2_layout(ms2):
    pred, = ms2.predictMS2(["PEPTIDEK"], 2)
    assert pred.dtype == np.float32 and pred.shape == (7, 8)
    assert pred.max() == pytest.approx(1.0)
    assert len(oms.PeptDeepMS2Inference.CHANNELS) == 8
    # ionIndex addresses the flattened array
    assert pred.ravel()[oms.PeptDeepMS2Inference.ionIndex(8, "y", 6, 1)] == pytest.approx(1.0)


@needs_onnx
@pytest.mark.skipif(not (CLASS_TEST_DATA / "proteomicsml_test_data_ms2_spectra.csv").exists(),
                    reason="needs the OpenMS source tree")
def test_predict_ms2_matches_reference(ms2):
    with open(CLASS_TEST_DATA / "proteomicsml_test_data_ms2_spectra.csv") as f:
        rows = list(csv.DictReader(f))
    preds = ms2.predictMS2([r["sequence"] for r in rows], [float(r["charge"]) for r in rows],
                           [float(r["nce"]) for r in rows], [int(r["instrument_index"]) for r in rows])
    max_error = 0.0
    with open(CLASS_TEST_DATA / "proteomicsml_test_data_ms2_predicted_intensities.csv") as f:
        for r in csv.DictReader(f):
            value = preds[int(r["row_id"])][int(r["fragment_position"]), int(r["ion_index"])]
            assert np.isfinite(value)
            max_error = max(max_error, abs(value - float(r["intensity_onnx"])))
    assert max_error < 1e-4


@needs_onnx
def test_predict_rt():
    rt_model = oms.PeptDeepRTInference(_model("rt"), threads=2)
    # iRT peptides in elution order (iRT -24.9, 0.2, 28.7, 100)
    peps = ["LGGNEQVTR", "GAGSSEPVTGLDAK", "TPVITGAPYEYR", "LFLQFGAQGSPFLK"]
    rt = rt_model.predictRT(peps)
    assert rt.dtype == np.float32 and rt.shape == (4,)
    assert np.all(np.diff(rt) > 0)
    assert 0 < rt.min() and rt.max() < 1.2  # normalised, not seconds


@needs_onnx
def test_predict_ccs():
    ccs_model = oms.PeptDeepCCSInference(_model("ccs"), threads=2)
    ccs = ccs_model.predictCCS(["PEPTIDEK", "PEPTIDEK"], [2, 3])
    assert ccs.shape == (2,)
    assert np.all((ccs > 200) & (ccs < 1000))  # Å²
    assert ccs[1] > ccs[0]
    with pytest.raises(ValueError, match="positive whole number"):
        ccs_model.predictCCS(["PEPTIDEK"], [2.5])
    # to 1/K0 and back with the IMTypes conversion the docstring names
    mz = oms.AASequence.fromString("PEPTIDEK").getMZ(2)
    k0 = oms.IMTypes.ccsToOneOverK0(float(ccs[0]), mz, 2)
    assert 0.5 < k0 < 1.6
    assert oms.IMTypes.oneOverK0ToCCS(k0, mz, 2) == pytest.approx(ccs[0], rel=1e-6)


def test_unavailable_predictors_explain_themselves():
    if oms.HAS_ONNX:
        pytest.skip("pyOpenMS has ONNX Runtime")
    with pytest.raises(ImportError, match="without ONNX Runtime"):
        oms.PeptDeepMS2Inference()
