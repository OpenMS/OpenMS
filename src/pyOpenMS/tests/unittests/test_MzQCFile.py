# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause

import math
import os

import pytest

import pyopenms as poms


from test_data_paths import get_class_test_data_dir


def _data(name):
    return os.path.join(get_class_test_data_dir(), name)


def _load(name):
    mzqc = poms.MzQC()
    poms.MzQCFile().load(_data(name), mzqc)
    return mzqc


def test_load_run():
    mzqc = _load("MzQCFile_intro_run.mzQC")
    assert mzqc.version == "1.0.0"
    assert len(mzqc.run_qualities) == 1
    assert len(mzqc.set_qualities) == 0
    run = mzqc.run_qualities[0]
    assert run.metadata.label == "mzqc_intro_run"
    assert run.metadata.input_files[0].file_format.accession == "MS:1000584"
    assert run.metadata.analysis_software[0].uri == "https://dx.doi.org/10.1021/pr201071t"
    ms1 = run.getMetric("MS:4000059")
    assert ms1.value_type == poms.MzQC.ValueType.SINGLE_VALUE
    assert ms1.value == 5074
    assert ms1.units[0].accession == "UO:0000189"
    assert run.getMetric("MS:4000069").value == [300.1573, 1778.8639]
    assert not run.hasMetric("QC:4000059")


def test_load_table_and_set():
    mzqc = _load("MzQCFile_intro_set.mzQC")
    assert [q.metadata.label for q in mzqc.set_qualities] == ["healthy", "diseased", "all"]
    pca = mzqc.set_qualities[2].getMetric("MS:4000090")
    assert pca.value_type == poms.MzQC.ValueType.TABLE
    assert pca.table[0][0] == "MS:4000086"
    assert pca.getColumn("MS:4000086") == ["healthy", "diseased"]
    assert pca.getColumn("MS:4000081") == [47.2, -30.2]


def test_load_fastag_and_values():
    run = _load("MzQCFile_FASTag.mzQC").run_qualities[0]
    assert run.getMetric("MS:4000063").getColumn("MS:1000041") == [1, 2, 3, 4]
    assert run.metadata.analysis_software[0].value == "FASTag"
    run = _load("MzQCFile_values.mzQC").run_qualities[0]
    assert math.isnan(run.getMetric("MS:4000127").value)
    assert run.getMetric("MS:4000007").matrix == [[1.0, 2.0, 3.0], [4.0, 5.0, 6.5]]
    assert run.getMetric("MS:4000003").value_type == poms.MzQC.ValueType.OTHER
    assert run.getMetric("MS:4000003").json == "true"
    values = _load("MzQCFile_values.mzQC")
    assert values == values  # NaN equals NaN in MzQC comparisons


def test_load_invalid():
    with pytest.raises(RuntimeError, match="missing required member 'label'"):
        _load("MzQCFile_missing_label.mzQC")
    # columns of different length: valid mzQC, kept as JSON text
    ragged = _load("MzQCFile_ragged_table.mzQC").run_qualities[0].quality_metrics[0]
    assert ragged.value_type == poms.MzQC.ValueType.OTHER


def test_store_round_trip(tmp_path):
    mzqc = _load("MzQCFile_FASTag.mzQC")
    out = str(tmp_path / "out.mzQC")
    poms.MzQCFile().store(out, mzqc)
    reloaded = poms.MzQC()
    poms.MzQCFile().load(out, reloaded)
    assert reloaded == mzqc


def test_build_and_store(tmp_path):
    metric = poms.MzQC.QualityMetric()
    metric.accession = "MS:4000060"
    metric.name = "number of MS2 spectra"
    metric.setValue(139)
    unit = poms.MzQC.CVParameter()
    unit.accession = "UO:0000189"
    unit.name = "count unit"
    metric.units = [unit]

    input_file = poms.MzQC.InputFile()
    input_file.name = "run_1.mzML"
    input_file.location = "file:///data/run_1.mzML"
    file_format = poms.MzQC.CVParameter()
    file_format.accession = "MS:1000584"
    file_format.name = "mzML format"
    input_file.file_format = file_format
    software = poms.MzQC.AnalysisSoftware()
    software.accession = "MS:1003399"
    software.name = "quality control software"
    software.version = "3.6.0"
    software.uri = "https://www.openms.de"

    metadata = poms.MzQC.Metadata()
    metadata.label = "run_1"
    metadata.input_files = [input_file]
    metadata.analysis_software = [software]
    run = poms.MzQC.Quality()
    run.metadata = metadata
    run.quality_metrics = [metric]
    cv = poms.MzQC.ControlledVocabulary()
    cv.name = "Proteomics Standards Initiative Mass Spectrometry Ontology"
    cv.uri = "https://github.com/HUPO-PSI/psi-ms-CV/releases/download/v4.2.18/psi-ms.obo"
    mzqc = poms.MzQC()
    mzqc.run_qualities = [run]
    mzqc.controlled_vocabularies = [cv]

    out = str(tmp_path / "built.mzQC")
    poms.MzQCFile().store(out, mzqc)
    reloaded = poms.MzQC()
    poms.MzQCFile().load(out, reloaded)
    assert reloaded.run_qualities[0].getMetric("MS:4000060").value == 139
    assert reloaded.creation_date.endswith("Z")

    # invalid data is not written
    mzqc.controlled_vocabularies = []
    with pytest.raises(RuntimeError, match="controlledVocabularies"):
        poms.MzQCFile().store(str(tmp_path / "invalid.mzQC"), mzqc)
    assert not (tmp_path / "invalid.mzQC").exists()


def test_attributes_are_copies():
    mzqc = _load("MzQCFile_intro_run.mzQC")
    run = mzqc.run_qualities[0]
    run.metadata.label = "changed"  # edits a copy of the metadata of a copy of the run
    assert mzqc.run_qualities[0].metadata.label == "mzqc_intro_run"
    metadata = run.metadata
    metadata.label = "changed"
    run.metadata = metadata
    assert run.metadata.label == "changed"
    mzqc.run_qualities = [run]
    assert mzqc.run_qualities[0].metadata.label == "changed"
    # a list element taken before the list is replaced stays valid
    kept = mzqc.run_qualities[0]
    mzqc.run_qualities = []
    assert kept.metadata.label == "changed"
    assert kept.getMetric("MS:4000059").value == 5074
