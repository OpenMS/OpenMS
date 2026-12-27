"""Tests for the BrukerTimsImagingFile loader bindings.

The class is only exposed when OpenMS was built with ``WITH_OPENTIMS=ON``,
so every test feature-detects via ``hasattr(pyopenms, "BrukerTimsImagingFile")``.
The metadata readers and the error paths of load() run on a fake .d folder
(an ``analysis.tdf`` SQLite file without frame data), mirroring the C++
``BrukerTimsImagingFile_test``.
"""
import gc
import sqlite3
import zipfile
from pathlib import Path
import numpy as np
import pytest
import pyopenms

pytestmark = pytest.mark.skipif(
    not hasattr(pyopenms, "BrukerTimsImagingFile"),
    reason="pyOpenMS built without WITH_OPENTIMS",
)


def _make_fake_d(parent: Path, name: str, maldi_application_type: str,
                 rows: list[tuple[int, int, int, int]],
                 with_z_column: bool = False, spot_size_um: str = "", db_file: str = "analysis.tdf") -> str:
    """Writes ``<parent>/<name>.d/<db_file>`` with GlobalMetadata and MaldiFrameInfo.

    Each row in ``rows`` is (frame, x, y, z); z is only written with ``with_z_column``.
    ``db_file`` "analysis.tsf" makes TSF data (timsTOF without ion mobility).
    """
    d = parent / f"{name}.d"
    d.mkdir(parents=True)
    conn = sqlite3.connect(str(d / db_file))
    conn.execute("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT)")
    if maldi_application_type:
        conn.execute("INSERT INTO GlobalMetadata VALUES ('MaldiApplicationType', ?)", (maldi_application_type,))
    if spot_size_um:
        conn.execute("INSERT INTO GlobalMetadata VALUES ('MaldiSpotSize_um', ?)", (spot_size_um,))
    if with_z_column:
        conn.execute("CREATE TABLE MaldiFrameInfo (Frame INTEGER, XIndexPos INTEGER, YIndexPos INTEGER, ZIndexPos INTEGER)")
        conn.executemany("INSERT INTO MaldiFrameInfo VALUES (?, ?, ?, ?)", rows)
    else:
        conn.execute("CREATE TABLE MaldiFrameInfo (Frame INTEGER, XIndexPos INTEGER, YIndexPos INTEGER)")
        conn.executemany("INSERT INTO MaldiFrameInfo VALUES (?, ?, ?)", [r[:3] for r in rows])
    conn.commit()
    conn.close()
    return str(d)


def _load_both_ways(path: str, match: str,
                    config: "pyopenms.BrukerTimsImagingFile.Config | None" = None) -> None:
    """Calls both load styles; each must fail with the check named by ``match``.

    The fake .d has no frame data, so any load that gets past the check under test
    fails later in the frame reader; matching the message pins the check itself.
    """
    f = pyopenms.BrukerTimsImagingFile()
    args = (config,) if config is not None else ()
    with pytest.raises(Exception, match=match) as returned:
        f.load(path, *args)
    with pytest.raises(Exception, match=match) as filled:
        f.load(path, pyopenms.MSImagingExperiment(), *args)
    assert type(returned.value) is type(filled.value)


def test_config_defaults():
    cfg = pyopenms.BrukerTimsImagingFile.Config()
    assert cfg.strict_imaging_only is True
    assert isinstance(cfg.inner_config, pyopenms.BrukerTimsFile.Config)
    assert cfg.inner_config.export_mode == pyopenms.BrukerTimsFile.Config.ExportMode.AUTO


def test_config_field_assignment():
    cfg = pyopenms.BrukerTimsImagingFile.Config()
    cfg.strict_imaging_only = False
    assert cfg.strict_imaging_only is False

    # the nested config is edited in place
    cfg.inner_config.calibrate = True
    assert cfg.inner_config.calibrate is True

    inner = pyopenms.BrukerTimsFile.Config()
    inner.ms1_centroid_mz_ppm = 5.0
    cfg.inner_config = inner
    assert cfg.inner_config.ms1_centroid_mz_ppm == pytest.approx(5.0)


def test_maldi_pixel_fields():
    px = pyopenms.BrukerTimsImagingFile.MaldiPixel()
    assert (px.frame_id, px.x, px.y, px.z) == (0, 0, 0, 0)
    px.frame_id, px.x, px.y = 3, 4, 5
    assert (px.frame_id, px.x, px.y) == (3, 4, 5)
    assert repr(px) == "MaldiPixel(frame_id=3, x=4, y=5, z=0)"


def test_is_imaging_dataset(tmp_path):
    d_img = _make_fake_d(tmp_path, "imaging", "Imaging",
                         [(1, 0, 0, 0), (2, 1, 0, 0), (3, 0, 1, 0), (4, 1, 1, 0)])
    assert pyopenms.BrukerTimsImagingFile.isImagingDataset(d_img) is True

    d_dd = _make_fake_d(tmp_path, "droplet", "SingleSpectra", [(1, 0, 0, 0)])
    assert pyopenms.BrukerTimsImagingFile.isImagingDataset(d_dd) is False

    # missing folder: False, not an exception
    assert pyopenms.BrukerTimsImagingFile.isImagingDataset(str(tmp_path / "does_not_exist.d")) is False


def test_read_global_metadata_value(tmp_path):
    d = _make_fake_d(tmp_path, "gm", "Imaging", [(1, 0, 0, 0)], spot_size_um="50")
    read = pyopenms.BrukerTimsImagingFile.readGlobalMetadataValue
    assert read(d, "MaldiApplicationType") == "Imaging"
    assert read(d, "MaldiSpotSize_um") == "50"
    assert read(d, "UnknownKey") == ""
    with pytest.raises(Exception):
        read(str(tmp_path / "nope.d"), "MaldiApplicationType")


def test_read_maldi_frame_info(tmp_path):
    # raw coordinates are returned, not normalized
    d = _make_fake_d(tmp_path, "grid2x2", "Imaging",
                     [(13, 11, 6, 0), (10, 10, 5, 0), (12, 10, 6, 0), (11, 11, 5, 0)])
    rows = pyopenms.BrukerTimsImagingFile.readMaldiFrameInfo(d)
    assert [(r.frame_id, r.x, r.y) for r in rows] == [(10, 10, 5), (11, 11, 5), (12, 10, 6), (13, 11, 6)]

    # a ZIndexPos column is read: z is the value of the column (2 here), not the default 0
    d_z = _make_fake_d(tmp_path, "withz", "Imaging", [(1, 3, 4, 2), (2, 3, 5, 2)], with_z_column=True)
    assert [(r.x, r.y, r.z) for r in pyopenms.BrukerTimsImagingFile.readMaldiFrameInfo(d_z)] == [(3, 4, 2), (3, 5, 2)]

    d_empty = _make_fake_d(tmp_path, "empty", "Imaging", [])
    with pytest.raises(Exception):
        pyopenms.BrukerTimsImagingFile.readMaldiFrameInfo(d_empty)


def test_load_nonexistent_path_raises(tmp_path):
    _load_both_ways(str(tmp_path / "nope.d"), "is not readable")
    _load_both_ways(str(tmp_path / "nope.d"), "is not readable", pyopenms.BrukerTimsImagingFile.Config())


def test_load_non_imaging_strict_raises(tmp_path):
    d_dd = _make_fake_d(tmp_path, "rej", "SingleSpectra", [(1, 0, 0, 0), (2, 1, 0, 0)])
    _load_both_ways(d_dd, "Not a MALDI imaging dataset")
    _load_both_ways(d_dd, "Not a MALDI imaging dataset", pyopenms.BrukerTimsImagingFile.Config())


def test_reader_on_folder_without_frame_data_raises(tmp_path):
    # the fake .d has GlobalMetadata and MaldiFrameInfo but no Frames table
    d = _make_fake_d(tmp_path, "noframes", "Imaging", [(1, 0, 0, 0), (2, 1, 0, 0)])
    with pytest.raises(RuntimeError, match="Cannot read analysis.tdf or analysis.tsf"):
        pyopenms.BrukerTimsImagingReader(d)


def test_reader_rejected_option_raises(tmp_path):
    d = _make_fake_d(tmp_path, "rejected", "Imaging", [(1, 0, 0, 0), (2, 1, 0, 0)])
    config = pyopenms.BrukerTimsImagingFile.Config()
    config.inner_config.calibrate = True
    with pytest.raises(RuntimeError, match="does not apply these BrukerTimsFile options: calibrate"):
        pyopenms.BrukerTimsImagingReader(d, config)


def _make_two_planes(tmp_path: Path) -> str:
    """Writes a TSF imaging run that loads, with two pixels on each of two z planes, and returns its .d folder."""
    d = _make_fake_d(tmp_path, "two_planes", "Imaging", [(1, 0, 0, 0), (2, 1, 0, 0), (3, 0, 1, 1), (4, 1, 1, 1)],
                     with_z_column=True, db_file="analysis.tsf")
    # four frames without peaks: an m/z calibration, a Frames row each, and an 8-byte block header each in analysis.tsf_bin
    conn = sqlite3.connect(str(Path(d) / "analysis.tsf"))
    conn.execute("INSERT INTO GlobalMetadata VALUES ('TimsCompressionType', '3')")
    conn.execute("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                 "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL)")
    conn.execute("INSERT INTO MzCalibration VALUES (1, 1, 0.2, 25627.6, 25.66, 27.37, 20.0, 0.0, 314.2, 156059.2, -0.002, 0.0, 0.0)")
    conn.execute("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL, Polarity CHAR(1), MsMsType INTEGER, "
                 "TimsId INTEGER, NumPeaks INTEGER, MzCalibration INTEGER, T1 REAL, T2 REAL)")
    conn.executemany("INSERT INTO Frames VALUES (?, ?, '+', 0, ?, 0, 1, 25.69, 27.49)",
                     [(i, i + 0.5, 8 * (i - 1)) for i in range(1, 5)])
    conn.commit()
    conn.close()
    (Path(d) / "analysis.tsf_bin").write_bytes((b"\x08" + bytes(7)) * 4)  # per frame: block size 8, no peak data
    return d


def test_load_two_z_planes(tmp_path):
    """A run with two z planes loads: the geometry maps the lowest plane, and the spectra of the other plane
    are kept without a pixel (as the C++ test of the lowest z plane)."""
    d = _make_two_planes(tmp_path)

    img = pyopenms.BrukerTimsImagingFile().load(d)
    spectra = img.getMSExperiment()
    assert spectra.getNrSpectra() == 4

    geom = img.getGeometry()
    stamp = geom.getRasterStamp()
    assert (stamp.width, stamp.height, stamp.origin_x, stamp.origin_y, stamp.z) == (2, 1, 0, 0, 0)
    assert geom.getNumberOfPixels() == 2
    assert geom.find(x=0, y=0) == 0
    assert geom.find(x=1, y=0) == 1
    assert geom.getPixelOfSpectrum(2) is None
    assert geom.getPixelOfSpectrum(3) is None
    for p in geom.pixels_struct():
        c = geom.toFile(x=int(p["x"]), y=int(p["y"]))
        spec = spectra.getSpectrum(int(p["spectrum_index"]))
        assert (c.x, c.y, c.z) == tuple(spec.getMetaValue(k) for k in ("coordinate_x", "coordinate_y", "coordinate_z"))


def _assert_same_experiment(on_disc: "pyopenms.OnDiscMSImagingExperiment", in_memory: "pyopenms.MSImagingExperiment") -> None:
    assert type(on_disc) is pyopenms.OnDiscMSImagingExperiment
    assert len(on_disc) == len(in_memory) == 4
    assert on_disc.getGeometry().getRasterStamp() == in_memory.getGeometry().getRasterStamp()
    assert np.array_equal(on_disc.getGeometry().pixels_struct(), in_memory.getGeometry().pixels_struct())
    assert np.array_equal(on_disc.getCoordinates(), in_memory.getCoordinates())
    assert list(on_disc) == list(in_memory)


def test_open_on_disc_equals_load(tmp_path):
    # The fixture frames have no peaks, so this compares spectrum metadata only; peaks are compared in BrukerTimsImagingReader_test (C++).
    d = _make_two_planes(tmp_path)
    in_memory = pyopenms.BrukerTimsImagingFile().load(d)
    assert in_memory.getCoordinates()["filtered"].tolist() == [False] * 4
    _assert_same_experiment(pyopenms.OnDiscMSImagingExperiment(pyopenms.BrukerTimsImagingReader(d)), in_memory)
    _assert_same_experiment(pyopenms.FileHandler().openImagingExperiment(d), in_memory)


def test_reader_frame_range_flags_excluded_records(tmp_path):
    d = _make_two_planes(tmp_path)
    config = pyopenms.BrukerTimsImagingFile.Config()
    config.inner_config.frame_id_max = 1
    on_disc = pyopenms.OnDiscMSImagingExperiment(pyopenms.BrukerTimsImagingReader(d, config))
    assert on_disc.getCoordinates()["filtered"].tolist() == [False, True, True, True]
    assert [s.metaValueExists("filtered_by_load_option") for s in on_disc] == [False, True, True, True]
    assert on_disc.getGeometry().pixels_struct()["spectrum_index"].tolist() == [0]
    _assert_same_experiment(on_disc, pyopenms.BrukerTimsImagingFile().load(d, config))


def test_zipped_run_stays_readable_without_the_reader_object(tmp_path, monkeypatch):
    """The experiment, and then an iterator alone, keep the unpacked copy of a .d.zip; it is deleted with the last of them."""
    d = _make_two_planes(tmp_path)
    expected = list(pyopenms.BrukerTimsImagingFile().load(d))
    archive = str(tmp_path / "run.d.zip")
    with zipfile.ZipFile(archive, "w") as z:
        for f in Path(d).iterdir():
            z.write(f, f"run.d/{f.name}")
    unpacked = tmp_path / "openms_tmp"
    unpacked.mkdir()
    monkeypatch.setenv("OPENMS_TMPDIR", str(unpacked))

    reader = pyopenms.BrukerTimsImagingReader(archive)
    on_disc = pyopenms.OnDiscMSImagingExperiment(reader)
    del reader
    gc.collect()
    # the frames have no peaks, so reading them does not open analysis.tsf_bin: the files themselves are looked at too
    assert len(list(unpacked.rglob("analysis.tsf_bin"))) == 1
    assert list(on_disc) == expected

    it = iter(on_disc)
    del on_disc
    gc.collect()
    assert len(list(unpacked.rglob("analysis.tsf_bin"))) == 1
    assert next(it) == expected[0]
    assert list(it) == expected[1:]
    del it
    gc.collect()
    assert list(unpacked.iterdir()) == []
