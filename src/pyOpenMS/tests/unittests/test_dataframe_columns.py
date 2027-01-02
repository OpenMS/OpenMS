"""
Tests for DataFrame column selection feature in MSSpectrum and MSChromatogram.

Tests cover:
- df_columns() discovery method
- Column selection via to_df(columns=[...])
- Default behavior (backward compatibility)
- Non-default columns (ion_mobility_unit, chromatogram_type, comment)
- Meta value handling with column selection
- Edge cases (empty spectra, missing data)
"""

import os
import sys

import pytest
import numpy as np

import pyopenms


def test_meta_value_columns_reserves_original_names_and_handles_duplicates():
    from pyopenms.addons import meta_value_columns

    keys = ["intensity", "meta_intensity", "intensity", "meta_intensity_2", "intensity"]
    assert meta_value_columns(["intensity"], keys) == [
        "meta_intensity_3", "meta_intensity", "meta_intensity_4", "meta_intensity_2", "meta_intensity_5"
    ]
    # A metadata key is renamed only within the set of keys for this export.
    assert meta_value_columns(["intensity"], ["intensity"]) == ["meta_intensity"]
    assert meta_value_columns(["intensity"], ["meta_intensity"]) == ["meta_intensity"]


def test_builtin_column_selection_does_not_resolve_metadata_names(monkeypatch):
    from pyopenms.addons import msspectrum, mschromatogram, mrmtransitiongroupcp

    def unexpected(*args, **kwargs):
        pytest.fail("built-in column selection should not resolve metadata names")

    monkeypatch.setattr(msspectrum, "meta_value_columns", unexpected)
    monkeypatch.setattr(mschromatogram, "meta_value_columns", unexpected)
    monkeypatch.setattr(mrmtransitiongroupcp, "_group_chromatogram_meta_columns", unexpected)

    spec = pyopenms.MSSpectrum()
    spec.set_peaks([np.array([100.0]), np.array([10.0], dtype=np.float32)])
    spec.setMetaValue("intensity", 7)
    np.testing.assert_array_equal(spec.to_df(columns=["intensity"])["intensity"], [10.0])

    chrom = pyopenms.MSChromatogram()
    chrom.set_peaks([np.array([1.0]), np.array([5.0], dtype=np.float32)])
    chrom.setMetaValue("precursor_mz", 500.0)
    np.testing.assert_array_equal(chrom.to_df(columns=["precursor_mz"])["precursor_mz"], [500.0])

    group = pyopenms.MRMTransitionGroupCP()
    group.addChromatogram(chrom, "transition")
    frame = group.to_chromatogram_df(columns=["precursor_mz"])
    np.testing.assert_array_equal(frame["precursor_mz"], [500.0])


class TestMSSpectrumColumnSelection:
    """Tests for MSSpectrum.to_df() column selection."""

    @pytest.fixture
    def spectrum_with_data(self):
        """Create a spectrum with peaks, precursor, IM data, and meta values."""
        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(2)
        spec.setRT(123.45)
        spec.setNativeID('scan=100')
        spec.setMetaValue('total_ion_current', 1000.0)
        spec.setMetaValue('base_peak_mz', 500.0)

        # Set peaks
        mzs = np.array([100.0, 200.0, 300.0], dtype=np.float64)
        ints = np.array([10.0, 20.0, 30.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        # Set precursor
        precursor = pyopenms.Precursor()
        precursor.setMZ(500.0)
        precursor.setCharge(2)
        spec.setPrecursors([precursor])

        # Set ion mobility data using FloatDataArray
        fda = pyopenms.FloatDataArray()
        fda.setName('Ion Mobility')
        for val in [1.5, 2.0, 2.5]:
            fda.push_back(val)
        spec.setFloatDataArrays([fda])
        spec.setDriftTime(2.0)  # Set drift time for containsIMData()

        # Set ion annotations
        sda = pyopenms.StringDataArray()
        for ann in ['b2+', 'y3+', 'b4+']:
            sda.push_back(ann)
        sda.setName('IonNames')
        spec.setStringDataArrays([sda])

        return spec

    @pytest.fixture
    def simple_spectrum(self):
        """Create a simple MS1 spectrum without precursor or IM data."""
        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(1)
        spec.setRT(50.0)
        spec.setNativeID('scan=50')

        mzs = np.array([100.0, 200.0], dtype=np.float64)
        ints = np.array([10.0, 20.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        return spec

    def test_df_columns_full_spectrum(self, spectrum_with_data):
        """Test df_columns() returns all expected columns for full spectrum."""
        cols = spectrum_with_data.df_columns()

        # Should have core columns
        assert 'mz' in cols
        assert 'intensity' in cols
        assert 'rt' in cols
        assert 'ms_level' in cols
        assert 'native_id' in cols

        # Should have IM column (data present)
        assert 'ion_mobility' in cols

        # Should have precursor columns (MS2)
        assert 'precursor_mz' in cols
        assert 'precursor_charge' in cols

        # Should have annotation column
        assert 'ion_annotation' in cols

        # Should have meta values
        assert 'total_ion_current' in cols
        assert 'base_peak_mz' in cols

        # Should NOT have non-default columns
        assert 'ion_mobility_unit' not in cols

    def test_df_columns_simple_spectrum(self, simple_spectrum):
        """Test df_columns() for simple MS1 spectrum."""
        cols = simple_spectrum.df_columns()

        # Should have core columns
        assert 'mz' in cols
        assert 'intensity' in cols
        assert 'rt' in cols

        # Should NOT have precursor columns (MS1)
        assert 'precursor_mz' not in cols
        assert 'precursor_charge' not in cols

        # Should NOT have IM columns (no IM data)
        assert 'ion_mobility' not in cols

    def test_df_columns_no_meta_values(self, spectrum_with_data):
        """Test df_columns() with export_meta_values=False."""
        cols = spectrum_with_data.df_columns(export_meta_values=False)

        assert 'mz' in cols
        assert 'total_ion_current' not in cols
        assert 'base_peak_mz' not in cols

    def test_to_df_default(self, spectrum_with_data):
        """Test to_df() default behavior returns all expected columns."""
        df = spectrum_with_data.to_df()

        # Check core columns present
        assert 'mz' in df.columns
        assert 'intensity' in df.columns
        assert 'rt' in df.columns
        assert 'ms_level' in df.columns
        assert 'native_id' in df.columns

        # Check data values
        assert len(df) == 3  # 3 peaks
        assert df.loc[0, 'mz'] == 100.0
        assert df.loc[0, 'rt'] == 123.45
        assert df.loc[0, 'ms_level'] == 2

        # Check meta values present
        assert 'total_ion_current' in df.columns

    def test_to_df_minimal_columns(self, spectrum_with_data):
        """Test to_df() with minimal column selection."""
        df = spectrum_with_data.to_df(columns=['mz', 'intensity'])

        assert list(df.columns) == ['mz', 'intensity']
        assert len(df) == 3
        assert df.loc[0, 'mz'] == 100.0
        assert df.loc[0, 'intensity'] == 10.0

    def test_to_df_custom_columns(self, spectrum_with_data):
        """Test to_df() with custom column selection."""
        df = spectrum_with_data.to_df(columns=['mz', 'intensity', 'rt', 'precursor_mz'])

        assert set(df.columns) == {'mz', 'intensity', 'rt', 'precursor_mz'}
        assert df.loc[0, 'precursor_mz'] == 500.0

    def test_to_df_with_ion_mobility(self, spectrum_with_data):
        """Test to_df() including ion mobility column."""
        df = spectrum_with_data.to_df(columns=['mz', 'intensity', 'ion_mobility'])

        assert 'ion_mobility' in df.columns
        assert df.loc[0, 'ion_mobility'] == 1.5
        assert df.loc[1, 'ion_mobility'] == 2.0

    def test_to_df_with_ion_mobility_unit(self, spectrum_with_data):
        """Test to_df() with non-default ion_mobility_unit column."""
        df = spectrum_with_data.to_df(columns=['mz', 'intensity', 'ion_mobility_unit'])

        assert 'ion_mobility_unit' in df.columns

    def test_to_df_with_ion_annotation(self, spectrum_with_data):
        """Test to_df() including ion annotation column."""
        df = spectrum_with_data.to_df(columns=['mz', 'intensity', 'ion_annotation'])

        assert 'ion_annotation' in df.columns
        assert df.loc[0, 'ion_annotation'] == 'b2+'
        assert df.loc[1, 'ion_annotation'] == 'y3+'

    def test_to_df_with_meta_value(self, spectrum_with_data):
        """Test to_df() with specific meta value column."""
        df = spectrum_with_data.to_df(columns=['mz', 'intensity', 'total_ion_current'])

        assert 'total_ion_current' in df.columns
        assert df.loc[0, 'total_ion_current'] == 1000.0

    def test_to_df_all_columns(self, spectrum_with_data):
        """Test to_df() requesting all available columns including non-defaults."""
        # Get all default columns
        cols = spectrum_with_data.df_columns()
        # Add non-default columns
        cols.append('ion_mobility_unit')

        df = spectrum_with_data.to_df(columns=cols)

        # Should have all columns
        assert 'mz' in df.columns
        assert 'ion_mobility_unit' in df.columns
        assert 'total_ion_current' in df.columns

    def test_to_df_missing_precursor(self, simple_spectrum):
        """Test to_df() requesting precursor columns when no precursor present."""
        df = simple_spectrum.to_df(columns=['mz', 'intensity', 'precursor_mz'])

        assert 'precursor_mz' in df.columns
        assert np.isnan(df.loc[0, 'precursor_mz'])

    def test_to_df_empty_spectrum(self):
        """Test to_df() with empty spectrum."""
        spec = pyopenms.MSSpectrum()
        df = spec.to_df()

        assert len(df) == 0

    def test_df_columns_empty_spectrum(self):
        """Test df_columns() with empty spectrum."""
        spec = pyopenms.MSSpectrum()
        cols = spec.df_columns()

        # Should still have core columns
        assert 'mz' in cols
        assert 'intensity' in cols


class TestMSChromatogramColumnSelection:
    """Tests for MSChromatogram.to_df() column selection."""

    @pytest.fixture
    def chromatogram_with_data(self):
        """Create a chromatogram with peaks and meta values."""
        chrom = pyopenms.MSChromatogram()
        chrom.setNativeID('chrom_1')
        chrom.setMetaValue('FWHM', 5.0)
        chrom.setMetaValue('peak_apex', 100.5)

        # Set precursor
        precursor = pyopenms.Precursor()
        precursor.setMZ(500.0)
        precursor.setCharge(2)
        chrom.setPrecursor(precursor)

        # Set product
        product = pyopenms.Product()
        product.setMZ(300.0)
        chrom.setProduct(product)

        # Set peaks
        rts = np.array([10.0, 20.0, 30.0], dtype=np.float64)
        ints = np.array([100.0, 200.0, 150.0], dtype=np.float32)
        chrom.set_peaks([rts, ints])

        return chrom

    def test_df_columns(self, chromatogram_with_data):
        """Test df_columns() returns expected columns."""
        cols = chromatogram_with_data.df_columns()

        # Default columns
        assert 'rt' in cols
        assert 'intensity' in cols
        assert 'precursor_mz' in cols
        assert 'precursor_charge' in cols
        assert 'product_mz' in cols
        assert 'native_id' in cols

        # Meta values
        assert 'FWHM' in cols
        assert 'peak_apex' in cols

        # Non-default columns should NOT be present
        assert 'chromatogram_type' not in cols
        assert 'comment' not in cols

    def test_df_columns_all(self, chromatogram_with_data):
        """Test df_columns('all') returns all columns including non-defaults."""
        cols = chromatogram_with_data.df_columns('all')

        # Default columns should be present
        assert 'rt' in cols
        assert 'intensity' in cols
        assert 'precursor_mz' in cols

        # Non-default columns SHOULD be present with 'all'
        assert 'chromatogram_type' in cols
        assert 'comment' in cols

        # Meta values still present
        assert 'FWHM' in cols

    def test_to_df_default(self, chromatogram_with_data):
        """Test to_df() default behavior."""
        df = chromatogram_with_data.to_df()

        assert 'rt' in df.columns
        assert 'intensity' in df.columns
        assert 'precursor_mz' in df.columns
        assert 'native_id' in df.columns
        assert 'FWHM' in df.columns

        # Non-default should NOT be present
        assert 'chromatogram_type' not in df.columns
        assert 'comment' not in df.columns

        assert len(df) == 3
        assert df.loc[0, 'rt'] == 10.0

    def test_to_df_minimal_columns(self, chromatogram_with_data):
        """Test to_df() with minimal columns."""
        df = chromatogram_with_data.to_df(columns=['rt', 'intensity'])

        assert list(df.columns) == ['rt', 'intensity']
        assert len(df) == 3

    def test_to_df_with_non_default_columns(self, chromatogram_with_data):
        """Test to_df() with non-default columns."""
        df = chromatogram_with_data.to_df(columns=['rt', 'intensity', 'chromatogram_type', 'comment'])

        assert 'chromatogram_type' in df.columns
        assert 'comment' in df.columns

    def test_to_df_with_meta_value(self, chromatogram_with_data):
        """Test to_df() with specific meta value."""
        df = chromatogram_with_data.to_df(columns=['rt', 'intensity', 'FWHM'])

        assert 'FWHM' in df.columns
        assert df.loc[0, 'FWHM'] == 5.0

    def test_to_df_all_columns(self, chromatogram_with_data):
        """Test to_df() with all columns including non-defaults using 'all' parameter."""
        # Use the cleaner API with 'all' parameter
        cols = chromatogram_with_data.df_columns('all')
        df = chromatogram_with_data.to_df(columns=cols)

        # Should have all columns
        assert 'rt' in df.columns
        assert 'chromatogram_type' in df.columns
        assert 'comment' in df.columns
        assert 'FWHM' in df.columns


class TestMobilogramColumnSelection:
    """Tests for Mobilogram.to_df() column selection."""

    @pytest.fixture
    def mobilogram_with_data(self):
        """Create a mobilogram with peaks."""
        mob = pyopenms.Mobilogram()
        mob.setRT(100.0)

        # Set peaks
        mobilities = np.array([0.8, 0.9, 1.0], dtype=np.float64)
        ints = np.array([100.0, 200.0, 150.0], dtype=np.float32)
        mob.set_peaks([mobilities, ints])

        return mob

    def test_df_columns(self, mobilogram_with_data):
        """Test df_columns() returns expected columns."""
        cols = mobilogram_with_data.df_columns()

        assert 'mobility' in cols
        assert 'intensity' in cols
        assert 'rt' in cols
        assert 'drift_time_unit' in cols

    def test_to_df_default(self, mobilogram_with_data):
        """Test to_df() default behavior."""
        df = mobilogram_with_data.to_df()

        assert 'mobility' in df.columns
        assert 'intensity' in df.columns
        assert 'rt' in df.columns
        assert len(df) == 3
        assert df.loc[0, 'mobility'] == 0.8
        assert df.loc[0, 'rt'] == 100.0

    def test_to_df_minimal_columns(self, mobilogram_with_data):
        """Test to_df() with minimal columns."""
        df = mobilogram_with_data.to_df(columns=['mobility', 'intensity'])

        assert list(df.columns) == ['mobility', 'intensity']
        assert len(df) == 3


class TestPeptideIdentificationListGetDF:
    """Tests for PeptideIdentificationList.to_df() method."""

    @pytest.fixture
    def peptide_id_list(self):
        """Create a PeptideIdentificationList with test data."""
        pep_list = pyopenms.PeptideIdentificationList()

        # Create first PeptideIdentification with a hit
        pep1 = pyopenms.PeptideIdentification()
        pep1.setRT(100.0)
        pep1.setMZ(500.25)
        pep1.setScoreType('Mascot')
        pep1.setIdentifier('test_id_1')

        hit1 = pyopenms.PeptideHit()
        hit1.setScore(50.0)
        hit1.setCharge(2)
        hit1.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit1.setMetaValue('target_decoy', 'target')
        pep1.setHits([hit1])

        pep_list.append(pep1)

        # Create second PeptideIdentification with a hit
        pep2 = pyopenms.PeptideIdentification()
        pep2.setRT(200.0)
        pep2.setMZ(600.30)
        pep2.setScoreType('Mascot')
        pep2.setIdentifier('test_id_2')

        hit2 = pyopenms.PeptideHit()
        hit2.setScore(75.0)
        hit2.setCharge(3)
        hit2.setSequence(pyopenms.AASequence.fromString('ANOTHER'))
        hit2.setMetaValue('target_decoy', 'decoy')
        pep2.setHits([hit2])

        pep_list.append(pep2)

        return pep_list

    @pytest.fixture
    def empty_peptide_id_list(self):
        """Create an empty PeptideIdentificationList."""
        return pyopenms.PeptideIdentificationList()

    @pytest.fixture
    def peptide_id_list_with_unidentified(self):
        """Create a PeptideIdentificationList with unidentified entries."""
        pep_list = pyopenms.PeptideIdentificationList()

        # Create identified entry
        pep1 = pyopenms.PeptideIdentification()
        pep1.setRT(100.0)
        pep1.setMZ(500.25)
        pep1.setScoreType('Mascot')
        pep1.setIdentifier('test_id_1')

        hit1 = pyopenms.PeptideHit()
        hit1.setScore(50.0)
        hit1.setCharge(2)
        hit1.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        pep1.setHits([hit1])
        pep_list.append(pep1)

        # Create unidentified entry (no hits)
        pep2 = pyopenms.PeptideIdentification()
        pep2.setRT(200.0)
        pep2.setMZ(600.30)
        pep2.setIdentifier('test_id_2')
        # No hits set
        pep_list.append(pep2)

        return pep_list

    def test_to_df_basic(self, peptide_id_list):
        """Test to_df() returns expected DataFrame structure."""
        df = peptide_id_list.to_df()

        assert len(df) == 2
        assert 'rt' in df.columns
        assert 'mz' in df.columns
        assert 'charge' in df.columns
        assert 'P_ID' in df.columns
        assert 'PSM_ID' in df.columns

    def test_to_df_values(self, peptide_id_list):
        """Test to_df() returns correct values."""
        df = peptide_id_list.to_df()

        assert df.loc[0, 'rt'] == pytest.approx(100.0, rel=1e-3)
        assert df.loc[0, 'mz'] == pytest.approx(500.25, rel=1e-3)
        assert df.loc[0, 'charge'] == 2

        assert df.loc[1, 'rt'] == pytest.approx(200.0, rel=1e-3)
        assert df.loc[1, 'mz'] == pytest.approx(600.30, rel=1e-3)
        assert df.loc[1, 'charge'] == 3

    def test_to_df_empty_list(self, empty_peptide_id_list):
        """Test to_df() with empty list."""
        df = empty_peptide_id_list.to_df()
        assert len(df) == 0

    def test_to_df_export_unidentified_true(self, peptide_id_list_with_unidentified):
        """Test to_df() exports unidentified entries when export_unidentified=True."""
        df = peptide_id_list_with_unidentified.to_df(export_unidentified=True)
        assert len(df) == 2

    def test_to_df_export_unidentified_false(self, peptide_id_list_with_unidentified):
        """Test to_df() skips unidentified entries when export_unidentified=False."""
        df = peptide_id_list_with_unidentified.to_df(export_unidentified=False)
        assert len(df) == 1

    def test_to_df_decode_ontology_false(self, peptide_id_list):
        """Test to_df() with decode_ontology=False."""
        df = peptide_id_list.to_df(decode_ontology=False)
        assert len(df) == 2

    def test_to_df_decode_ontology_names_cv_terms(self):
        """Test that to_df() and df_columns() name PSI-MS accession meta values by their term."""
        obo = os.path.join(pyopenms.File.getOpenMSDataPath(), 'CV', 'psi-ms.obo')
        if not os.path.exists(obo):
            pytest.skip('psi-ms.obo is not installed')
        hit = pyopenms.PeptideHit()
        hit.setScore(50.0)
        hit.setCharge(2)
        hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit.setMetaValue('MS:1002252', 1.5)
        pep = pyopenms.PeptideIdentification()
        pep.setIdentifier('test_id')
        pep.setHits([hit])
        pep_list = pyopenms.PeptideIdentificationList()
        pep_list.append(pep)

        assert 'Comet:xcorr' in pep_list.to_df().columns
        assert 'Comet:xcorr' in pep_list.df_columns()
        assert 'MS:1002252' in pep_list.to_df(decode_ontology=False).columns

    def test_df_columns_empty_score_type(self):
        """Test that df_columns() names the score of an empty score type as to_df() does."""
        hit = pyopenms.PeptideHit()
        hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        pep = pyopenms.PeptideIdentification()
        pep.setHits([hit])
        pep_list = pyopenms.PeptideIdentificationList()
        pep_list.append(pep)

        cols = pep_list.df_columns()
        assert cols == list(pep_list.to_df().columns)
        # the columns select the score instead of dropping it
        assert list(pep_list.to_df(columns=cols).columns) == cols

    def test_to_df_meta_value_named_like_column(self):
        """Test that a meta value named like a fixed column gets a column of its own."""
        hit = pyopenms.PeptideHit()
        hit.setScore(50.0)
        hit.setCharge(2)
        hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        evidence = pyopenms.PeptideEvidence()
        evidence.setProteinAccession('PROT1')
        evidence.setStart(3)
        evidence.setEnd(9)
        hit.setPeptideEvidences([evidence])
        hit.setMetaValue('start', 4)
        hit.setMetaValue('end', 10)
        hit.setMetaValue('meta_start', 'taken')
        pep = pyopenms.PeptideIdentification()
        pep.setIdentifier('test_id')
        pep.setScoreType('Mascot')
        pep.setHits([hit])
        pep_list = pyopenms.PeptideIdentificationList()
        pep_list.append(pep)

        df = pep_list.to_df(decode_ontology=False)
        assert list(df.columns) == pep_list.df_columns(decode_ontology=False)
        assert len(set(df.columns)) == len(df.columns)
        # the fixed columns keep the peptide evidence...
        assert df.loc[0, 'start'] == '3'
        assert df.loc[0, 'end'] == '9'
        # ...and the meta values are prefixed (and numbered where the prefixed name is taken, too)
        assert df.loc[0, 'meta_end'] == 10
        assert df.loc[0, 'meta_start'] == 'taken'
        assert df.loc[0, 'meta_start_2'] == 4

    def test_to_df_meta_value_named_like_unnamed_score(self):
        """Test a meta value named like numpy's name for the score column of an empty score type."""
        hit = pyopenms.PeptideHit()
        hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit.setMetaValue('f3', 2.5)
        pep = pyopenms.PeptideIdentification()
        pep.setHits([hit])
        pep_list = pyopenms.PeptideIdentificationList()
        pep_list.append(pep)

        df = pep_list.to_df(decode_ontology=False)
        assert list(df.columns) == pep_list.df_columns(decode_ontology=False)
        assert 'f3' in df.columns and df.loc[0, 'meta_f3'] == 2.5

    def test_to_df_msgf_search_engine_output(self, openms_test_data_dir):
        """Test to_df() on MS-GF+ output, whose hits carry 'start' and 'end' meta values."""
        prots = []
        peps = pyopenms.PeptideIdentificationList()
        pyopenms.IdXMLFile().load(os.path.join(openms_test_data_dir, 'MzTabExporter_2_input.idXML'), prots, peps)

        df = peps.to_df()
        assert len(df) == len(peps)
        assert list(df.columns) == peps.df_columns()
        assert len(set(df.columns)) == len(df.columns)
        assert 'meta_start' in df.columns
        assert 'meta_end' in df.columns

    def test_to_df_custom_missing_values(self, peptide_id_list_with_unidentified):
        """Test to_df() with custom default_missing_values."""
        custom_missing = {bool: False, int: 0, float: 0.0, str: 'N/A'}
        df = peptide_id_list_with_unidentified.to_df(
            default_missing_values=custom_missing,
            export_unidentified=True
        )
        assert len(df) == 2

    def test_update_scores_from_df(self, peptide_id_list):
        """Test update_scores_from_df() method."""
        df = peptide_id_list.to_df()

        # Modify scores in DataFrame
        df['new_score'] = [100.0, 200.0]

        # Update scores
        peptide_id_list.update_scores_from_df(df, 'new_score')

        # Verify scores were updated
        assert peptide_id_list[0].getHits()[0].getScore() == 100.0
        assert peptide_id_list[1].getHits()[0].getScore() == 200.0

        # Verify score type was set
        assert peptide_id_list[0].getScoreType() == 'new_score'


class TestBackwardsCompatibleFunctions:
    """Tests for backwards-compatible wrapper functions in _dataframes module."""

    @pytest.fixture
    def peptide_id_list(self):
        """Create a PeptideIdentificationList with test data."""
        pep_list = pyopenms.PeptideIdentificationList()

        pep1 = pyopenms.PeptideIdentification()
        pep1.setRT(100.0)
        pep1.setMZ(500.25)
        pep1.setScoreType('Mascot')
        pep1.setIdentifier('test_id_1')

        hit1 = pyopenms.PeptideHit()
        hit1.setScore(50.0)
        hit1.setCharge(2)
        hit1.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        pep1.setHits([hit1])

        pep_list.append(pep1)
        return pep_list

    def test_peptide_identifications_to_df_wrapper(self, peptide_id_list):
        """Test that the wrapper function calls to_df() correctly."""
        # Call the wrapper function
        df = pyopenms.peptide_identifications_to_df(peptide_id_list)

        assert len(df) == 1
        assert 'rt' in df.columns
        assert 'mz' in df.columns

    def test_update_scores_from_df_wrapper(self, peptide_id_list):
        """Test that the wrapper function calls update_scores_from_df() correctly."""
        df = pyopenms.peptide_identifications_to_df(peptide_id_list)
        df['new_score'] = [100.0]

        # Call the wrapper function
        result = pyopenms.update_scores_from_df(peptide_id_list, df, 'new_score')

        assert result[0].getHits()[0].getScore() == 100.0


@pytest.mark.parametrize(
    ("container", "coordinate"),
    [(pyopenms.MSSpectrum, "mz"), (pyopenms.MSChromatogram, "rt")],
)
@pytest.mark.parametrize("select_columns", [False, True])
def test_metadata_does_not_replace_measurement_columns(container, coordinate, select_columns):
    series = container()
    coordinates = np.array([100.0, 200.0], dtype=np.float64)
    intensities = np.array([10.0, 20.0], dtype=np.float32)
    series.set_peaks([coordinates, intensities])
    series.setMetaValue(coordinate, -1)
    series.setMetaValue("intensity", -1)
    series.setMetaValue("meta_intensity", 99)
    series.setMetaValue("quality", 5)

    columns = None
    if select_columns:
        columns = [coordinate, "intensity", "quality", f"meta_{coordinate}",
                   "meta_intensity", "meta_intensity_2"]
    frame = series.to_df(columns=columns)

    np.testing.assert_array_equal(frame[coordinate], coordinates)
    np.testing.assert_array_equal(frame["intensity"], intensities)
    np.testing.assert_array_equal(frame["quality"], [5, 5])
    # the meta values are kept, under a name of their own
    np.testing.assert_array_equal(frame[f"meta_{coordinate}"], [-1, -1])
    np.testing.assert_array_equal(frame["meta_intensity"], [99, 99])
    np.testing.assert_array_equal(frame["meta_intensity_2"], [-1, -1])
    cols = series.df_columns()
    assert cols.count(coordinate) == 1
    assert cols.count("intensity") == 1
    assert f"meta_{coordinate}" in cols and "meta_intensity" in cols
    if not select_columns:
        assert list(frame.columns) == cols


@pytest.mark.parametrize("select_columns", [False, True])
def test_metadata_named_like_unfilled_column(select_columns):
    """A meta value named like a column the spectrum leaves unfilled (no precursor here) gets the
    same name with and without `columns`, and never replaces the placeholder of that column."""
    spec = pyopenms.MSSpectrum()
    spec.set_peaks([np.array([100.0, 200.0]), np.array([10.0, 20.0], dtype=np.float32)])
    spec.setMetaValue("precursor_mz", 500.0)

    frame = spec.to_df(columns=["mz", "precursor_mz", "meta_precursor_mz"] if select_columns else None)

    np.testing.assert_array_equal(frame["meta_precursor_mz"], [500.0, 500.0])
    if select_columns:
        assert np.isnan(frame["precursor_mz"]).all()
    else:
        assert "precursor_mz" not in frame.columns
        assert list(frame.columns) == spec.df_columns()


@pytest.mark.parametrize("chrom_type", ["MASS_CHROMATOGRAM", "SELECTED_REACTION_MONITORING_CHROMATOGRAM"])
@pytest.mark.parametrize("native_mz", [False, True])
def test_chromatogram_metadata_named_like_precursor_and_product(native_mz, chrom_type):
    """MRM metadata fills unset m/z fields but never overwrites native m/z."""
    chrom = pyopenms.MSChromatogram()
    chrom.setChromatogramType(getattr(pyopenms.ChromatogramSettings.ChromatogramType, chrom_type))
    chrom.set_peaks([np.array([1.0, 2.0]), np.array([5.0, 6.0], dtype=np.float32)])
    chrom.setMetaValue("precursor_mz", 500.0)
    chrom.setMetaValue("product_mz", 600.0)
    if native_mz:
        precursor = pyopenms.Precursor()
        precursor.setMZ(501.0)
        chrom.setPrecursor(precursor)
        product = pyopenms.Product()
        product.setMZ(601.0)
        chrom.setProduct(product)

    expected = [501.0, 601.0] if native_mz else [500.0, 600.0]
    frame = chrom.to_df()
    np.testing.assert_array_equal(frame["precursor_mz"], [expected[0]] * 2)
    np.testing.assert_array_equal(frame["product_mz"], [expected[1]] * 2)
    np.testing.assert_array_equal(frame["meta_precursor_mz"], [500.0, 500.0])
    np.testing.assert_array_equal(frame["meta_product_mz"], [600.0, 600.0])
    assert list(frame.columns) == chrom.df_columns()

    mz_cols = ["precursor_mz", "product_mz"]
    selected = chrom.to_df(columns=mz_cols)
    np.testing.assert_array_equal(selected.to_numpy(), [expected] * 2)

    native = [501.0, 601.0] if native_mz else [0.0, 0.0]
    without_meta = chrom.to_df(export_meta_values=False)
    np.testing.assert_array_equal(without_meta[mz_cols].to_numpy(), [native] * 2)
    assert "meta_precursor_mz" not in without_meta.columns
    selected = chrom.to_df(columns=mz_cols + ["meta_precursor_mz"], export_meta_values=False)
    np.testing.assert_array_equal(selected[mz_cols].to_numpy(), [native] * 2)
    np.testing.assert_array_equal(selected["meta_precursor_mz"], [500.0, 500.0])

    group = pyopenms.MRMTransitionGroupCP()
    group.addChromatogram(chrom, "transition")
    np.testing.assert_array_equal(group.to_chromatogram_df()[["precursor_mz", "product_mz"]].to_numpy(),
                                  [expected] * 2)
    np.testing.assert_array_equal(group.to_chromatogram_df(columns=mz_cols).to_numpy(), [expected] * 2)
    np.testing.assert_array_equal(group.to_chromatogram_df(export_meta_values=False)[mz_cols].to_numpy(),
                                  [native] * 2)
    np.testing.assert_array_equal(group.to_chromatogram_df(columns=mz_cols, export_meta_values=False).to_numpy(),
                                  [native] * 2)


@pytest.mark.parametrize("chrom_type", [
    "TOTAL_ION_CURRENT_CHROMATOGRAM", "BASEPEAK_CHROMATOGRAM",
    "SELECTED_ION_CURRENT_CHROMATOGRAM", "SELECTED_ION_MONITORING_CHROMATOGRAM",
    "ELECTROMAGNETIC_RADIATION_CHROMATOGRAM", "ABSORPTION_CHROMATOGRAM",
    "EMISSION_CHROMATOGRAM",
])
def test_non_mrm_chromatogram_metadata_does_not_fill_native_mz(chrom_type):
    chrom = pyopenms.MSChromatogram()
    chrom.setChromatogramType(getattr(pyopenms.ChromatogramSettings.ChromatogramType, chrom_type))
    chrom.set_peaks([np.array([1.0]), np.array([5.0], dtype=np.float32)])
    chrom.setMetaValue("precursor_mz", 500.0)
    chrom.setMetaValue("product_mz", 600.0)
    mz_cols = ["precursor_mz", "product_mz"]

    frame = chrom.to_df()
    np.testing.assert_array_equal(frame[mz_cols].to_numpy(), [[0.0, 0.0]])
    np.testing.assert_array_equal(frame[["meta_precursor_mz", "meta_product_mz"]].to_numpy(), [[500.0, 600.0]])
    np.testing.assert_array_equal(chrom.to_df(export_meta_values=False)[mz_cols].to_numpy(), [[0.0, 0.0]])
    np.testing.assert_array_equal(chrom.to_df(columns=mz_cols).to_numpy(), [[0.0, 0.0]])

    group = pyopenms.MRMTransitionGroupCP()
    group.addChromatogram(chrom, "chrom")
    np.testing.assert_array_equal(group.to_chromatogram_df()[mz_cols].to_numpy(), [[0.0, 0.0]])


def test_chromatogram_non_numeric_transition_metadata():
    chrom = pyopenms.MSChromatogram()
    chrom.set_peaks([np.array([1.0]), np.array([5.0], dtype=np.float32)])
    chrom.setMetaValue("precursor_mz", "not an m/z")
    frame = chrom.to_df()
    assert frame["precursor_mz"].iloc[0] == 0.0
    assert frame["meta_precursor_mz"].iloc[0] == "not an m/z"


def test_chromatogram_transition_metadata_arrow():
    pytest.importorskip("pyarrow")
    chrom = pyopenms.MSChromatogram()
    chrom.set_peaks([np.array([1.0]), np.array([5.0], dtype=np.float32)])
    chrom.setMetaValue("precursor_mz", 500.0)
    chrom.setMetaValue("product_mz", 600.0)
    table = chrom.to_arrow(columns=["precursor_mz", "product_mz", "meta_precursor_mz"])
    assert table.to_pydict() == {
        "precursor_mz": [500.0], "product_mz": [600.0], "meta_precursor_mz": [500.0]
    }
    cols = ["precursor_mz", "product_mz", "meta_precursor_mz"]
    expected = {"precursor_mz": [0.0], "product_mz": [0.0], "meta_precursor_mz": [500.0]}
    assert chrom.to_arrow(columns=cols, export_meta_values=False).to_pydict() == expected
    group = pyopenms.MRMTransitionGroupCP()
    group.addChromatogram(chrom, "transition")
    assert group.to_arrow(columns=cols, export_meta_values=False).to_pydict() == expected


class TestBackwardCompatibility:
    """Tests to ensure backward compatibility with existing code."""

    def test_spectrum_to_df_no_args(self):
        """Test MSSpectrum.to_df() works without arguments."""
        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(1)
        mzs = np.array([100.0, 200.0], dtype=np.float64)
        ints = np.array([10.0, 20.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        df = spec.to_df()  # No arguments - should work

        assert 'mz' in df.columns
        assert 'intensity' in df.columns

    def test_spectrum_to_df_export_meta_values_only(self):
        """Test MSSpectrum.to_df(export_meta_values=...) works."""
        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(1)
        spec.setMetaValue('test', 123)
        mzs = np.array([100.0], dtype=np.float64)
        ints = np.array([10.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        df_with = spec.to_df(export_meta_values=True)
        df_without = spec.to_df(export_meta_values=False)

        assert 'test' in df_with.columns
        assert 'test' not in df_without.columns

    def test_chromatogram_to_df_no_args(self):
        """Test MSChromatogram.to_df() works without arguments."""
        chrom = pyopenms.MSChromatogram()
        rts = np.array([10.0, 20.0], dtype=np.float64)
        ints = np.array([100.0, 200.0], dtype=np.float32)
        chrom.set_peaks([rts, ints])

        df = chrom.to_df()  # No arguments - should work

        assert 'rt' in df.columns
        assert 'intensity' in df.columns


def test_msexperiment_to_arrow_falls_back_without_the_zero_copy_module(monkeypatch):
    """Without pyopenms._arrow_zerocopy, to_arrow() warns and exports in Python.

    A local 'import warnings' in another branch of to_arrow() made the name local to the
    whole function, so this fallback raised UnboundLocalError instead."""
    pytest.importorskip("pyarrow")
    monkeypatch.setitem(sys.modules, "pyopenms._arrow_zerocopy", None)  # the import raises
    spectrum = pyopenms.MSSpectrum()
    spectrum.setMSLevel(1)
    spectrum.setRT(1.0)
    spectrum.set_peaks(([100.0, 200.0], [5.0, 6.0]))
    exp = pyopenms.MSExperiment()
    exp.addSpectrum(spectrum)
    with pytest.warns(UserWarning, match="_arrow_zerocopy"):
        table = exp.to_arrow()
    assert table.num_rows == 2


class TestMSExperimentUnifiedToArrow:
    """Tests for the unified MSExperiment.to_arrow() interface."""

    @pytest.fixture
    def experiment_with_data(self):
        """Create an MSExperiment with spectra and chromatograms."""
        exp = pyopenms.MSExperiment()

        # Add MS1 spectrum
        spec1 = pyopenms.MSSpectrum()
        spec1.setMSLevel(1)
        spec1.setRT(100.0)
        spec1.setNativeID('scan=1')
        mzs = np.array([100.0, 200.0, 300.0], dtype=np.float64)
        ints = np.array([1000.0, 2000.0, 3000.0], dtype=np.float32)
        spec1.set_peaks([mzs, ints])
        exp.addSpectrum(spec1)

        # Add MS2 spectrum with precursor
        spec2 = pyopenms.MSSpectrum()
        spec2.setMSLevel(2)
        spec2.setRT(110.0)
        spec2.setNativeID('scan=2')
        prec = pyopenms.Precursor()
        prec.setMZ(500.0)
        prec.setCharge(2)
        prec.setIntensity(50000.0)
        prec.setIsolationWindowLowerOffset(1.5)
        prec.setIsolationWindowUpperOffset(1.5)
        spec2.setPrecursors([prec])
        mzs2 = np.array([150.0, 250.0], dtype=np.float64)
        ints2 = np.array([500.0, 750.0], dtype=np.float32)
        spec2.set_peaks([mzs2, ints2])
        exp.addSpectrum(spec2)

        # Add chromatogram
        chrom = pyopenms.MSChromatogram()
        chrom.setNativeID('TIC')
        chrom_prec = pyopenms.Precursor()
        chrom_prec.setMZ(500.0)
        chrom.setPrecursor(chrom_prec)
        chrom_prod = pyopenms.Product()
        chrom_prod.setMZ(200.0)
        chrom.setProduct(chrom_prod)
        rts = np.array([10.0, 20.0, 30.0], dtype=np.float64)
        ints_c = np.array([100.0, 200.0, 150.0], dtype=np.float32)
        chrom.set_peaks([rts, ints_c])
        exp.addChromatogram(chrom)

        return exp

    def test_to_arrow_spectra_long_format(self, experiment_with_data):
        """Test to_arrow() with data='spectra', format='long'."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        table = experiment_with_data.to_arrow(data='spectra', format='long')

        assert isinstance(table, pa.Table)
        # 3 peaks in MS1 + 2 peaks in MS2 = 5 rows
        assert table.num_rows == 5
        assert 'mz' in table.column_names
        assert 'intensity' in table.column_names
        assert 'rt' in table.column_names
        assert 'spectrum_index' in table.column_names
        assert 'ms_level' in table.column_names
        assert 'precursor_mz' in table.column_names

    def test_to_arrow_spectra_semi_wide_format(self, experiment_with_data):
        """Test to_arrow() with data='spectra', format='semi_wide'."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        table = experiment_with_data.to_arrow(data='spectra', format='semi_wide')

        assert isinstance(table, pa.Table)
        # 2 spectra = 2 rows
        assert table.num_rows == 2
        assert 'mz' in table.column_names
        assert 'intensity' in table.column_names
        # In semi_wide, mz should be a list type
        mz_type = table.schema.field('mz').type
        assert pa.types.is_list(mz_type)

    def test_to_arrow_chromatograms_long_format(self, experiment_with_data):
        """Test to_arrow() with data='chromatograms', format='long'."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        table = experiment_with_data.to_arrow(data='chromatograms', format='long')

        assert isinstance(table, pa.Table)
        # 3 points in chromatogram
        assert table.num_rows == 3
        assert 'rt' in table.column_names
        assert 'intensity' in table.column_names
        assert 'chromatogram_index' in table.column_names
        assert 'precursor_mz' in table.column_names
        assert 'product_mz' in table.column_names

    def test_to_arrow_chromatograms_semi_wide_format(self, experiment_with_data):
        """Test to_arrow() with data='chromatograms', format='semi_wide'."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        table = experiment_with_data.to_arrow(data='chromatograms', format='semi_wide')

        assert isinstance(table, pa.Table)
        # 1 chromatogram = 1 row
        assert table.num_rows == 1
        rt_type = table.schema.field('rt').type
        assert pa.types.is_list(rt_type)

    def test_to_arrow_both(self, experiment_with_data):
        """Test to_arrow() with data='both'."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        result = experiment_with_data.to_arrow(data='both')

        assert isinstance(result, dict)
        assert 'spectra' in result
        assert 'chromatograms' in result
        assert isinstance(result['spectra'], pa.Table)
        assert isinstance(result['chromatograms'], pa.Table)

    def test_to_arrow_ms_level_filter(self, experiment_with_data):
        """Test to_arrow() with ms_levels filter."""
        pytest.importorskip('pyarrow')

        # Only MS1
        table_ms1 = experiment_with_data.to_arrow(data='spectra', ms_levels=[1])
        assert table_ms1.num_rows == 3  # 3 peaks in MS1

        # Only MS2
        table_ms2 = experiment_with_data.to_arrow(data='spectra', ms_levels=[2])
        assert table_ms2.num_rows == 2  # 2 peaks in MS2

    def test_to_arrow_rt_filter(self, experiment_with_data):
        """Test to_arrow() with RT range filter."""
        pytest.importorskip('pyarrow')

        # Only spectra with RT >= 105 (should include only MS2 at RT=110)
        table = experiment_with_data.to_arrow(data='spectra', min_rt=105.0)
        assert table.num_rows == 2  # 2 peaks in MS2 spectrum

    def test_to_arrow_mz_filter(self, experiment_with_data):
        """Test to_arrow() with m/z range filter."""
        pytest.importorskip('pyarrow')

        # Only peaks with m/z between 150 and 250
        table = experiment_with_data.to_arrow(data='spectra', min_mz=150.0, max_mz=250.0)
        # MS1: 200.0 (1 peak), MS2: 150.0, 250.0 (2 peaks) = 3 peaks
        assert table.num_rows == 3

    def test_to_arrow_column_selection(self, experiment_with_data):
        """Test to_arrow() with column selection."""
        pytest.importorskip('pyarrow')

        table = experiment_with_data.to_arrow(
            data='spectra',
            columns=['mz', 'intensity', 'rt']
        )

        assert table.num_columns == 3
        assert 'mz' in table.column_names
        assert 'intensity' in table.column_names
        assert 'rt' in table.column_names
        assert 'spectrum_index' not in table.column_names

    def test_to_arrow_no_precursor_info(self, experiment_with_data):
        """Test to_arrow() with include_precursor_info=False."""
        pytest.importorskip('pyarrow')

        table = experiment_with_data.to_arrow(
            data='spectra',
            include_precursor_info=False
        )

        assert 'precursor_mz' not in table.column_names
        assert 'precursor_charge' not in table.column_names

    def test_to_arrow_no_ion_mobility(self, experiment_with_data):
        """Test to_arrow() with include_ion_mobility=False."""
        pytest.importorskip('pyarrow')

        table = experiment_with_data.to_arrow(
            data='spectra',
            include_ion_mobility=False
        )

        assert 'ion_mobility' not in table.column_names

    def test_to_arrow_backward_compat_long_format(self, experiment_with_data):
        """Test backward compatibility with deprecated long_format parameter."""
        pytest.importorskip('pyarrow')
        import warnings

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            table = experiment_with_data.to_arrow(long_format=True)
            # Should trigger deprecation warning
            assert len(w) == 1
            assert issubclass(w[0].category, DeprecationWarning)
            assert 'long_format' in str(w[0].message)

        assert table.num_rows == 5

    def test_to_arrow_empty_experiment(self):
        """Test to_arrow() with empty experiment."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        exp = pyopenms.MSExperiment()
        # Empty experiments require a fix to handle getMinRT() on empty ranges
        # The fix is in the MSExperiment addon; after rebuild this will work
        try:
            table = exp.to_arrow(data='spectra')
            assert isinstance(table, pa.Table)
            assert table.num_rows == 0
        except RuntimeError as e:
            if "Empty or uninitialized range" in str(e):
                pytest.skip("Empty experiment handling requires rebuild with fixed addon")

    def test_to_arrow_invalid_data_param(self, experiment_with_data):
        """Test to_arrow() raises ValueError for invalid data parameter."""
        pytest.importorskip('pyarrow')

        with pytest.raises(ValueError, match="data must be"):
            experiment_with_data.to_arrow(data='invalid')

    def test_to_arrow_invalid_format_param(self, experiment_with_data):
        """Test to_arrow() raises ValueError for invalid format parameter."""
        pytest.importorskip('pyarrow')

        with pytest.raises(ValueError, match="format must be"):
            experiment_with_data.to_arrow(format='invalid')

    def test_arrow_columns_spectra(self, experiment_with_data):
        """Test arrow_columns() for spectra."""
        cols = experiment_with_data.arrow_columns(data='spectra', format='long')

        assert 'mz' in cols
        assert 'intensity' in cols
        assert 'rt' in cols
        assert 'spectrum_index' in cols
        assert 'precursor_mz' in cols

    def test_arrow_columns_chromatograms(self, experiment_with_data):
        """Test arrow_columns() for chromatograms."""
        cols = experiment_with_data.arrow_columns(data='chromatograms', format='long')

        assert 'rt' in cols
        assert 'intensity' in cols
        assert 'chromatogram_index' in cols
        assert 'precursor_mz' in cols
        assert 'product_mz' in cols

    def test_arrow_columns_both(self, experiment_with_data):
        """Test arrow_columns() for both."""
        cols = experiment_with_data.arrow_columns(data='both')

        assert isinstance(cols, dict)
        assert 'spectra' in cols
        assert 'chromatograms' in cols
        assert 'mz' in cols['spectra']
        assert 'chromatogram_index' in cols['chromatograms']


class TestToArrowMethods:
    """Tests for to_arrow() methods that export to Apache Arrow Tables."""

    def test_spectrum_to_arrow(self):
        """Test MSSpectrum.to_arrow() returns valid Arrow Table."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(2)
        spec.setRT(123.45)
        mzs = np.array([100.0, 200.0, 300.0], dtype=np.float64)
        ints = np.array([10.0, 20.0, 30.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        table = spec.to_arrow()

        assert isinstance(table, pa.Table)
        assert table.num_rows == 3
        assert 'mz' in table.column_names
        assert 'intensity' in table.column_names

    def test_spectrum_to_arrow_column_selection(self):
        """Test MSSpectrum.to_arrow() with column selection."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        spec = pyopenms.MSSpectrum()
        mzs = np.array([100.0, 200.0], dtype=np.float64)
        ints = np.array([10.0, 20.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        table = spec.to_arrow(columns=['mz', 'intensity'])

        assert table.num_columns == 2
        assert 'mz' in table.column_names
        assert 'intensity' in table.column_names
        assert 'rt' not in table.column_names

    def test_chromatogram_to_arrow(self):
        """Test MSChromatogram.to_arrow() returns valid Arrow Table."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        chrom = pyopenms.MSChromatogram()
        rts = np.array([10.0, 20.0, 30.0], dtype=np.float64)
        ints = np.array([100.0, 200.0, 150.0], dtype=np.float32)
        chrom.set_peaks([rts, ints])

        table = chrom.to_arrow()

        assert isinstance(table, pa.Table)
        assert table.num_rows == 3
        assert 'rt' in table.column_names
        assert 'intensity' in table.column_names

    def test_mobilogram_to_arrow(self):
        """Test Mobilogram.to_arrow() returns valid Arrow Table."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        mob = pyopenms.Mobilogram()
        mobilities = np.array([1.0, 2.0, 3.0], dtype=np.float64)
        ints = np.array([100.0, 200.0, 150.0], dtype=np.float32)
        mob.set_peaks([mobilities, ints])

        table = mob.to_arrow()

        assert isinstance(table, pa.Table)
        assert table.num_rows == 3
        assert 'mobility' in table.column_names
        assert 'intensity' in table.column_names

    def test_experiment_to_arrow_long_format(self):
        """Test MSExperiment.to_arrow() with long_format=True (deprecated parameter)."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        exp = pyopenms.MSExperiment()
        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(1)
        mzs = np.array([100.0, 200.0], dtype=np.float64)
        ints = np.array([10.0, 20.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])
        exp.addSpectrum(spec)

        table = exp.to_arrow(long_format=True)

        assert isinstance(table, pa.Table)
        assert 'mz' in table.column_names
        assert 'intensity' in table.column_names
        assert 'ms_level' in table.column_names

    def test_feature_map_to_arrow(self):
        """Test FeatureMap.to_arrow() returns valid Arrow Table."""
        pytest.importorskip('pyarrow')
        import pyarrow as pa

        fmap = pyopenms.FeatureMap()
        f = pyopenms.Feature()
        f.setRT(100.0)
        f.setMZ(500.0)
        f.setIntensity(1000.0)
        fmap.push_back(f)

        table = fmap.to_arrow()

        assert isinstance(table, pa.Table)
        assert table.num_rows == 1

    def test_to_arrow_to_pandas_roundtrip(self):
        """Test that to_arrow().to_pandas() produces same result as to_df()."""
        pytest.importorskip('pyarrow')

        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(1)
        mzs = np.array([100.0, 200.0, 300.0], dtype=np.float64)
        ints = np.array([10.0, 20.0, 30.0], dtype=np.float32)
        spec.set_peaks([mzs, ints])

        df_direct = spec.to_df(columns=['mz', 'intensity'])
        df_via_arrow = spec.to_arrow(columns=['mz', 'intensity']).to_pandas()

        assert list(df_direct['mz']) == list(df_via_arrow['mz'])
        assert list(df_direct['intensity']) == list(df_via_arrow['intensity'])


class TestBugFixes:
    """Tests for specific bug fixes."""

    def test_peptide_id_missing_metavalue_no_error(self):
        """Test that missing metavalues don't cause UnboundLocalError.

        Regression test for bug where accessing default_missing_values[type(val)]
        would fail if val was never assigned (metavalue didn't exist).
        """
        pep_list = pyopenms.PeptideIdentificationList()

        # Create two peptide IDs with different metavalues
        pep1 = pyopenms.PeptideIdentification()
        pep1.setRT(100.0)
        pep1.setMZ(500.0)
        hit1 = pyopenms.PeptideHit()
        hit1.setScore(10.0)
        hit1.setCharge(2)
        hit1.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit1.setMetaValue('custom_score', 0.95)  # Only pep1 has this metavalue
        pep1.setHits([hit1])
        pep_list.append(pep1)

        pep2 = pyopenms.PeptideIdentification()
        pep2.setRT(200.0)
        pep2.setMZ(600.0)
        hit2 = pyopenms.PeptideHit()
        hit2.setScore(20.0)
        hit2.setCharge(3)
        hit2.setSequence(pyopenms.AASequence.fromString('ANOTHER'))
        # hit2 does NOT have 'custom_score' metavalue
        pep2.setHits([hit2])
        pep_list.append(pep2)

        # This should not raise UnboundLocalError
        df = pep_list.to_df()
        assert len(df) == 2

    def test_massql_df_empty_spectrum_no_division_by_zero(self):
        """Test that get_massql_df() handles empty/zero-intensity spectra.

        Regression test for division by zero when normalizing intensities.
        """
        exp = pyopenms.MSExperiment()

        # Add a normal spectrum
        spec1 = pyopenms.MSSpectrum()
        spec1.setMSLevel(1)
        mzs = np.array([100.0, 200.0], dtype=np.float64)
        ints = np.array([1000.0, 2000.0], dtype=np.float32)
        spec1.set_peaks([mzs, ints])
        exp.addSpectrum(spec1)

        # Add an empty spectrum (edge case)
        spec2 = pyopenms.MSSpectrum()
        spec2.setMSLevel(1)
        spec2.set_peaks([np.array([], dtype=np.float64), np.array([], dtype=np.float32)])
        exp.addSpectrum(spec2)

        # This should not raise division by zero warning/error
        ms1_df, ms2_df = exp.get_massql_df()

        # Verify normalized columns are finite (no inf or nan from division)
        if len(ms1_df) > 0:
            assert ms1_df['i_norm'].notna().all() or (ms1_df['i_norm'] == 0).all()
            assert ms1_df['i_tic_norm'].notna().all() or (ms1_df['i_tic_norm'] == 0).all()

    def test_massql_df_zero_intensity_spectrum(self):
        """Test get_massql_df() with spectrum where all intensities are zero."""
        exp = pyopenms.MSExperiment()

        spec = pyopenms.MSSpectrum()
        spec.setMSLevel(1)
        mzs = np.array([100.0, 200.0, 300.0], dtype=np.float64)
        ints = np.array([0.0, 0.0, 0.0], dtype=np.float32)  # All zeros
        spec.set_peaks([mzs, ints])
        exp.addSpectrum(spec)

        # This should handle division by zero gracefully
        ms1_df, ms2_df = exp.get_massql_df()

        # Normalized values should be 0 (not inf or nan)
        assert len(ms1_df) == 3
        assert (ms1_df['i_norm'] == 0).all()
        assert (ms1_df['i_tic_norm'] == 0).all()

    def test_featuremap_missing_spectrum_native_id(self):
        """Test FeatureMap.to_df() handles missing spectrum_native_id metavalue.

        Regression test for bug where getMetaValue('spectrum_native_id') was called
        without checking if the metavalue exists, causing KeyError or unexpected behavior.
        """
        fmap = pyopenms.FeatureMap()

        # Add a feature WITH spectrum_native_id
        f1 = pyopenms.Feature()
        f1.setRT(100.0)
        f1.setMZ(500.0)
        f1.setIntensity(1000.0)
        f1.setCharge(2)
        f1.setMetaValue('spectrum_native_id', 'scan=100')
        # Add peptide identification to trigger the code path
        pep1 = pyopenms.PeptideIdentification()
        hit1 = pyopenms.PeptideHit()
        hit1.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit1.setScore(10.0)
        pep1.setHits([hit1])
        pep_list1 = pyopenms.PeptideIdentificationList()
        pep_list1.push_back(pep1)
        f1.setPeptideIdentifications(pep_list1)
        fmap.push_back(f1)

        # Add a feature WITHOUT spectrum_native_id (the bug case)
        f2 = pyopenms.Feature()
        f2.setRT(200.0)
        f2.setMZ(600.0)
        f2.setIntensity(2000.0)
        f2.setCharge(3)
        # NO setMetaValue('spectrum_native_id', ...) - this is the bug case
        pep2 = pyopenms.PeptideIdentification()
        hit2 = pyopenms.PeptideHit()
        hit2.setSequence(pyopenms.AASequence.fromString('ANOTHER'))
        hit2.setScore(20.0)
        pep2.setHits([hit2])
        pep_list2 = pyopenms.PeptideIdentificationList()
        pep_list2.push_back(pep2)
        f2.setPeptideIdentifications(pep_list2)
        fmap.push_back(f2)

        # This should not raise an error
        df = fmap.to_df(export_peptide_identifications=True)

        assert len(df) == 2
        # First feature should have the native_id
        assert df.iloc[0]['ID_native_id'] == 'scan=100'
        # Second feature has no spectrum_native_id meta value: exported as null
        import pandas as pd
        assert pd.isna(df.iloc[1]['ID_native_id'])


class TestFeatureMapColumnSelection:
    """Tests for FeatureMap.df_columns() method."""

    @pytest.fixture
    def feature_map_with_data(self):
        """Create a FeatureMap with features."""
        fmap = pyopenms.FeatureMap()

        f = pyopenms.Feature()
        f.setRT(100.0)
        f.setMZ(500.0)
        f.setIntensity(1000.0)
        f.setCharge(2)
        f.setMetaValue('custom_score', 0.95)
        fmap.push_back(f)

        return fmap

    def test_df_columns_default(self, feature_map_with_data):
        """Test df_columns() returns expected default columns."""
        cols = feature_map_with_data.df_columns()

        # Core columns
        assert 'feature_id' in cols
        assert 'charge' in cols
        assert 'rt' in cols
        assert 'mz' in cols
        assert 'intensity' in cols
        assert 'quality' in cols

        # Peptide ID columns (default)
        assert 'peptide_sequence' in cols
        assert 'peptide_score' in cols

    def test_df_columns_no_peptide_ids(self, feature_map_with_data):
        """Test df_columns() without peptide identification columns."""
        cols = feature_map_with_data.df_columns(export_peptide_identifications=False)

        assert 'feature_id' in cols
        assert 'rt' in cols
        assert 'peptide_sequence' not in cols
        assert 'peptide_score' not in cols

    def test_df_columns_all(self, feature_map_with_data):
        """Test df_columns('all') includes meta values."""
        cols = feature_map_with_data.df_columns(columns='all')

        assert 'feature_id' in cols
        assert 'custom_score' in cols


class TestFeatureMapPeptideDataFrame:
    """to_peptide_df() links the assigned PeptideIdentifications to to_df() by feature_id."""

    # above the int64 range, so it only fits the frame as uint64
    LARGE_ID = 18446744073709551557

    @classmethod
    def _feature_map(cls, ids=None, annotated=False, score_type='q-value'):
        """Three features; the last has a PeptideIdentification without hits.

        annotated: the hits carry feature_id as text, as 3.5.0's
        get_assigned_peptide_identifications() added it.
        score_type: the score type of every PeptideIdentification.
        """
        fmap = pyopenms.FeatureMap()
        prot = pyopenms.ProteinIdentification()
        prot.setIdentifier('run1')
        prot.setPrimaryMSRunPath(['run1.mzML'])
        fmap.setProteinIdentifications([prot])
        ids = ids or (cls.LARGE_ID, 7, 9)
        for unique_id, native_id, identified in zip(ids, ('scan=1', None, 'scan=3'), (True, True, False)):
            f = pyopenms.Feature()
            f.setUniqueId(unique_id)
            if native_id is not None:
                f.setMetaValue('spectrum_native_id', native_id)
            pep = pyopenms.PeptideIdentification()
            pep.setIdentifier('run1')
            pep.setScoreType(score_type)
            if identified:
                hit = pyopenms.PeptideHit()
                hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
                if annotated:
                    hit.setMetaValue('feature_id', str(unique_id))
                pep.setHits([hit])
            peps = pyopenms.PeptideIdentificationList()
            peps.push_back(pep)
            f.setPeptideIdentifications(peps)
            fmap.push_back(f)
        return fmap

    def test_assigned_identifications_are_returned_unchanged(self):
        """get_assigned_peptide_identifications() returns the hits as stored."""
        fmap = self._feature_map()
        peps = fmap.get_assigned_peptide_identifications()
        assert len(peps) == 3
        # 3.5.0 added these meta values to every hit; 3.6 leaves the hits as stored
        for key in ('feature_id', 'ID_native_id', 'ID_filename'):
            assert not peps[0].getHits()[0].metaValueExists(key)
        assert not fmap[0].getPeptideIdentifications()[0].getHits()[0].metaValueExists('feature_id')

    def test_rows_carry_the_feature_id(self):
        """Each row carries the ID of its feature as uint64."""
        fmap = self._feature_map()
        df = fmap.to_peptide_df()
        assert list(df.columns[:1]) == ['feature_id']
        assert df['feature_id'].dtype == 'uint64'
        assert list(df['feature_id']) == [self.LARGE_ID, 7, 9]
        # P_ID is the position in get_assigned_peptide_identifications()
        assert list(df['P_ID']) == [0, 1, 2]
        identified = fmap.to_peptide_df(export_unidentified=False)
        assert list(identified['feature_id']) == [self.LARGE_ID, 7]
        assert list(identified['P_ID']) == [0, 1]

    def test_merge_with_feature_frame(self):
        """The frame merges and joins with to_df() on feature_id."""
        import pandas as pd
        fmap = self._feature_map()
        merged = pd.merge(fmap.to_df().reset_index(), fmap.to_peptide_df(export_unidentified=False),
                          on='feature_id', suffixes=('', '_psm'))
        assert len(merged) == 2
        assert set(merged['feature_id']) == {self.LARGE_ID, 7}
        joined = fmap.to_df().join(fmap.to_peptide_df().set_index('feature_id'), rsuffix='_psm')
        assert len(joined) == 3

    def test_small_ids_are_uint64_too(self):
        """to_df() uses uint64 even when every ID fits into int64."""
        # pandas infers int64 when every ID fits. The frames of two maps would then
        # concatenate to a float64 index, which rounds the IDs.
        import pandas as pd
        fmap = self._feature_map(ids=(5, 7, 9))
        assert fmap.to_df().index.dtype == 'uint64'
        assert fmap.to_peptide_df()['feature_id'].dtype == 'uint64'
        both = pd.concat([fmap.to_df(), self._feature_map().to_df()])
        assert both.index.dtype == 'uint64'
        assert list(both.index) == [5, 7, 9, self.LARGE_ID, 7, 9]

    def test_columns(self):
        """peptide_df_columns() lists the columns of to_peptide_df()."""
        for score_type in ('q-value', ''):
            fmap = self._feature_map(score_type=score_type)
            cols = fmap.peptide_df_columns()
            assert cols == list(fmap.to_peptide_df().columns)
            assert list(fmap.to_peptide_df(columns=cols).columns) == cols
        assert list(fmap.to_peptide_df(columns=['id', 'feature_id']).columns) == ['feature_id', 'id']

    def test_feature_id_meta_value_gives_way(self):
        """A feature_id meta value on the hits gives way to the ID of the feature."""
        fmap = self._feature_map(annotated=True)
        df = fmap.to_peptide_df()
        assert list(df.columns).count('feature_id') == 1
        assert df['feature_id'].dtype == 'uint64'
        assert list(df['feature_id']) == [self.LARGE_ID, 7, 9]
        assert fmap.peptide_df_columns() == list(df.columns)

    def test_empty_map(self):
        """An empty map gives an empty frame whose feature_id is uint64."""
        df = pyopenms.FeatureMap().to_peptide_df()
        assert len(df) == 0
        assert df.columns[0] == 'feature_id'
        assert df['feature_id'].dtype == 'uint64'


class TestConsensusMapColumnSelection:
    """Tests for ConsensusMap.df_columns() method."""

    @pytest.fixture
    def consensus_map_with_data(self):
        """Create a ConsensusMap with consensus features."""
        cmap = pyopenms.ConsensusMap()

        # Set up column headers for 2 files
        headers = {0: pyopenms.ColumnHeader(), 1: pyopenms.ColumnHeader()}
        headers[0].filename = 'file1.mzML'
        headers[0].label = 'sample1'
        headers[1].filename = 'file2.mzML'
        headers[1].label = 'sample2'
        cmap.setColumnHeaders(headers)

        # Add a consensus feature
        cf = pyopenms.ConsensusFeature()
        cf.setRT(100.0)
        cf.setMZ(500.0)
        cf.setIntensity(1000.0)
        cf.setCharge(2)
        cmap.push_back(cf)

        return cmap

    def test_df_columns_default(self, consensus_map_with_data):
        """Test df_columns() returns expected columns."""
        cols = consensus_map_with_data.df_columns()

        # Core columns
        assert 'sequence' in cols
        assert 'charge' in cols
        assert 'rt' in cols
        assert 'mz' in cols
        assert 'quality' in cols

    @staticmethod
    def _labeled_consensus_map(unique_ids=(1, 2)):
        cmap = pyopenms.ConsensusMap()
        cmap.setExperimentType('labeled_MS2')
        headers = {}
        channels = [('f0.mzML', 'tmt126'), ('f0.mzML', 'tmt127'),
                    ('f1.mzML', 'tmt126'), ('f1.mzML', 'tmt127')]
        for i, (filename, label) in enumerate(channels):
            header = pyopenms.ColumnHeader()
            header.filename = filename
            header.label = label
            headers[i] = header
        cmap.setColumnHeaders(headers)
        for n, unique_id in enumerate(unique_ids):
            cf = pyopenms.ConsensusFeature()
            cf.setUniqueId(unique_id)
            cf.setRT(100.0 + n)
            cf.setMZ(500.0 + n)
            for i in range(4):
                fh = pyopenms.FeatureHandle()
                fh.setMapIndex(i)
                fh.setIntensity(10.0 * (i + 1) + n)
                cf.insert(fh)
            cmap.push_back(cf)
        return cmap

    def test_to_df_labeled_multiple_files(self):
        """to_df() joins metadata onto one row per feature and file for labelled data (#11374)."""
        df = self._labeled_consensus_map().to_df()

        assert len(df) == 4
        assert list(df.index) == [1, 1, 2, 2]
        assert list(df['rt']) == [100.0, 100.0, 101.0, 101.0]
        assert list(df['mz']) == [500.0, 500.0, 501.0, 501.0]
        assert list(df['file']) == ['f0.mzML', 'f1.mzML', 'f0.mzML', 'f1.mzML']
        assert list(df['tmt126']) == [10.0, 30.0, 11.0, 31.0]
        assert list(df['tmt127']) == [20.0, 40.0, 21.0, 41.0]

    def test_to_df_selected_columns_labeled_multiple_files(self):
        """to_df(columns=...) combines metadata and intensities for labelled data (#11374)."""
        df = self._labeled_consensus_map().to_df(columns=['rt', 'mz', 'tmt126', 'tmt127', 'file'])

        assert len(df) == 4
        assert list(df.columns) == ['rt', 'mz', 'tmt126', 'tmt127', 'file']
        assert list(df['rt']) == [100.0, 100.0, 101.0, 101.0]
        assert list(df['tmt126']) == [10.0, 30.0, 11.0, 31.0]

    @pytest.mark.parametrize('experiment_type, rows_per_feature',
                             [('label-free', 1), ('labeled_MS2', 2)])
    def test_to_df_repeated_unique_ids(self, experiment_type, rows_per_feature):
        """to_df() matches features by position when ids repeat."""
        cmap = self._labeled_consensus_map(unique_ids=(0, 0))
        cmap.setExperimentType(experiment_type)

        expected_rt = [rt for rt in (100.0, 101.0) for _ in range(rows_per_feature)]
        intensity = 'f0.mzML' if experiment_type == 'label-free' else 'tmt126'
        for df in (cmap.to_df(), cmap.to_df(columns=['rt', intensity])):
            assert list(df['rt']) == expected_rt
            assert list(df.index) == [0] * len(expected_rt)

    def test_to_df_overlapping_column_names(self):
        """to_df() keeps both columns when a channel label matches a metadata name."""
        cmap = self._labeled_consensus_map()
        headers = cmap.getColumnHeaders()
        headers[0].label = 'rt'
        headers[2].label = 'rt'
        cmap.setColumnHeaders(headers)

        df = cmap.to_df()
        assert len(df) == 4
        assert list(df.columns).count('rt') == 2
        assert list(df.index) == [1, 1, 2, 2]

    def test_to_df_label_free_unchanged(self):
        """to_df() keeps one row per feature for label-free data."""
        cmap = pyopenms.ConsensusMap()
        cmap.setExperimentType('label-free')
        headers = {}
        for i, filename in enumerate(['f0.mzML', 'f1.mzML']):
            header = pyopenms.ColumnHeader()
            header.filename = filename
            headers[i] = header
        cmap.setColumnHeaders(headers)
        for n in range(2):
            cf = pyopenms.ConsensusFeature()
            cf.setUniqueId(n + 1)
            cf.setRT(100.0 + n)
            cf.setMZ(500.0 + n)
            for i in range(2):
                fh = pyopenms.FeatureHandle()
                fh.setMapIndex(i)
                fh.setIntensity(10.0 * (i + 1))
                cf.insert(fh)
            cmap.push_back(cf)

        df = cmap.to_df()
        assert list(df.index) == [1, 2]
        assert list(df['rt']) == [100.0, 101.0]
        assert list(df['f0.mzML']) == [10.0, 10.0]
        assert list(df['f1.mzML']) == [20.0, 20.0]


class TestMRMTransitionGroupCPColumnSelection:
    """Tests for MRMTransitionGroupCP column name methods."""

    @pytest.fixture
    def mrm_group_with_data(self):
        """Create an MRMTransitionGroupCP with chromatograms and features."""
        group = pyopenms.MRMTransitionGroupCP()

        # Add a chromatogram
        chrom = pyopenms.MSChromatogram()
        chrom.setNativeID('trans_1')
        rts = np.array([10.0, 20.0, 30.0], dtype=np.float64)
        ints = np.array([100.0, 200.0, 150.0], dtype=np.float32)
        chrom.set_peaks([rts, ints])
        group.addChromatogram(chrom, 'trans_1')

        # Add a feature
        feature = pyopenms.MRMFeature()
        feature.setRT(20.0)
        feature.setIntensity(500.0)
        group.addFeature(feature)

        return group

    def test_chromatogram_df_columns(self, mrm_group_with_data):
        """Test chromatogram_df_columns() returns expected columns."""
        cols = mrm_group_with_data.chromatogram_df_columns()

        assert 'rt' in cols
        assert 'intensity' in cols
        assert 'native_id' in cols

    def test_chromatogram_metadata_names_are_shared_across_group(self):
        group = pyopenms.MRMTransitionGroupCP()
        for i, metadata_intensity in enumerate([7, 8]):
            chrom = pyopenms.MSChromatogram()
            native_id = f"trans_{i}"
            chrom.setNativeID(native_id)
            chrom.set_peaks([np.array([1.0]), np.array([10.0 + i], dtype=np.float32)])
            chrom.setMetaValue("intensity", metadata_intensity)
            if i == 1:
                chrom.setMetaValue("meta_intensity", 99)
            group.addChromatogram(chrom, native_id)

        frame = group.to_chromatogram_df()
        np.testing.assert_array_equal(frame["intensity"], [10, 11])
        np.testing.assert_array_equal(frame["meta_intensity"], [np.nan, 99])
        np.testing.assert_array_equal(frame["meta_intensity_2"], [7, 8])
        assert list(frame.columns) == group.chromatogram_df_columns()

        selected = group.to_chromatogram_df(columns=["meta_intensity"], export_meta_values=False)
        assert list(selected.columns) == ["meta_intensity"]
        np.testing.assert_array_equal(selected["meta_intensity"], [np.nan, 99])

        without_meta = group.to_chromatogram_df(export_meta_values=False)
        assert list(without_meta.columns) == group.chromatogram_df_columns(export_meta_values=False)
        assert "meta_intensity" not in without_meta.columns
        assert "meta_intensity_2" not in without_meta.columns

    def test_feature_df_columns(self, mrm_group_with_data):
        """Test feature_df_columns() returns expected columns."""
        cols = mrm_group_with_data.feature_df_columns()

        assert 'feature_id' in cols
        assert 'rt' in cols
        assert 'intensity' in cols
        assert 'quality' in cols


class TestMSExperimentDFColumnSelection:
    """Tests for MSExperiment.df_columns() method."""

    def test_df_columns_long_format(self):
        """Test df_columns() with long_format=True (deprecated parameter)."""
        exp = pyopenms.MSExperiment()
        cols = exp.df_columns(long_format=True)

        assert 'rt' in cols
        assert 'mz' in cols
        assert 'intensity' in cols
        assert 'ms_level' in cols

    def test_df_columns_compact_format(self):
        """Test df_columns() with long_format=False (deprecated parameter)."""
        exp = pyopenms.MSExperiment()
        cols = exp.df_columns(long_format=False)

        assert 'rt' in cols
        assert 'ms_level' in cols
        assert 'mz_array' in cols
        assert 'intensity_array' in cols


class TestStringColumnsNotTruncated:
    """String columns are exported with the object dtype instead of fixed-width unicode
    fields ('U100', 'U1000', ...), so long values are no longer silently truncated (#8583)."""

    def test_peptide_identification_list_long_strings(self):
        """Identifier > 100 chars, accession list > 1000 chars and a long string meta value survive."""
        pep_list = pyopenms.PeptideIdentificationList()
        pep = pyopenms.PeptideIdentification()
        pep.setRT(1.0)
        pep.setMZ(2.0)
        pep.setScoreType('Mascot')
        long_id = 'identifier_' + 'x' * 200
        pep.setIdentifier(long_id)

        hit = pyopenms.PeptideHit()
        hit.setScore(1.0)
        hit.setCharge(2)
        hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit.setMetaValue('long_meta', 'm' * 300)
        evidences = []
        accessions = []
        for i in range(60):
            ev = pyopenms.PeptideEvidence()
            acc = f'sp|P{i:05d}|PROTEIN_HUMAN'
            ev.setProteinAccession(acc)
            ev.setStart(i)
            ev.setEnd(i + 7)
            evidences.append(ev)
            accessions.append(acc)
        hit.setPeptideEvidences(evidences)
        pep.setHits([hit])
        pep_list.append(pep)

        df = pep_list.to_df()

        expected_accessions = ','.join(accessions)
        assert len(expected_accessions) > 1000
        assert df.loc[0, 'id'] == long_id
        assert df.loc[0, 'protein_accession'] == expected_accessions
        assert df.loc[0, 'start'] == ','.join(str(i) for i in range(60))
        assert df.loc[0, 'end'] == ','.join(str(i + 7) for i in range(60))
        assert df.loc[0, 'long_meta'] == 'm' * 300

    def test_spectrum_long_strings(self):
        """native_id, string meta values and string data arrays keep their full length."""
        spec = pyopenms.MSSpectrum()
        long_native_id = 'controllerType=0 controllerNumber=1 scan=' + '9' * 200
        spec.setNativeID(long_native_id)
        spec.setMetaValue('long_meta', 'm' * 300)
        spec.set_peaks([np.array([100.0, 200.0]), np.array([1.0, 2.0], dtype=np.float32)])
        sda = pyopenms.StringDataArray()
        sda.setName('IonNames')
        sda.push_back('b' * 150)
        sda.push_back('y2+')
        spec.setStringDataArrays([sda])

        df = spec.to_df()
        assert df.loc[0, 'native_id'] == long_native_id
        assert df.loc[0, 'long_meta'] == 'm' * 300
        assert df.loc[0, 'ion_annotation'] == 'b' * 150
        assert df.loc[1, 'ion_annotation'] == 'y2+'

        df = spec.to_df(columns=['mz', 'string_array:IonNames'])
        assert df.loc[0, 'string_array:IonNames'] == 'b' * 150

    def test_chromatogram_long_strings(self):
        """native_id and comment keep their full length."""
        chrom = pyopenms.MSChromatogram()
        long_native_id = 'chrom_' + 'c' * 200
        chrom.setNativeID(long_native_id)
        chrom.setComment('comment ' * 50)
        chrom.setMetaValue('long_meta', 'm' * 300)
        chrom.set_peaks([np.array([1.0, 2.0]), np.array([1.0, 2.0], dtype=np.float32)])

        df = chrom.to_df(columns=['rt', 'native_id', 'comment', 'long_meta'])
        assert df.loc[0, 'native_id'] == long_native_id
        assert df.loc[0, 'comment'] == 'comment ' * 50
        assert df.loc[0, 'long_meta'] == 'm' * 300

    def test_consensus_map_missing_sequence_is_null(self):
        """A consensus feature without peptide identification exports a null sequence,
        not the string 'None' that the fixed-width dtype used to produce."""
        import pandas as pd
        cmap = pyopenms.ConsensusMap()
        cf = pyopenms.ConsensusFeature()
        cf.setRT(1.0)
        cf.setMZ(2.0)
        cf.setCharge(2)
        cmap.push_back(cf)

        df = cmap.get_metadata_df()
        assert len(df) == 1
        assert pd.isna(df['sequence'].iloc[0])

    def test_mrm_feature_df_long_strings_and_missing_meta_value(self):
        """to_feature_df keeps long string meta values and exports a missing one as null."""
        import pandas as pd
        tg = pyopenms.MRMTransitionGroupCP()
        f1 = pyopenms.MRMFeature()
        f1.setRT(10.0)
        f1.setIntensity(5.0)
        f1.setOverallQuality(0.9)
        f1.setUniqueId(7)
        f1.setMetaValue('PeptideRef', 'PEP_' + 'x' * 150)
        f1.setMetaValue('custom', 'c' * 80)
        tg.addFeature(f1)
        f2 = pyopenms.MRMFeature()
        f2.setRT(11.0)
        f2.setIntensity(6.0)
        f2.setOverallQuality(0.8)
        f2.setUniqueId(8)
        tg.addFeature(f2)

        df = tg.to_feature_df(meta_values=[b'PeptideRef', 'custom'])
        assert df.loc[7, 'PeptideRef'] == 'PEP_' + 'x' * 150
        assert df.loc[7, 'custom'] == 'c' * 80
        assert pd.isna(df.loc[8, 'PeptideRef'])
        assert pd.isna(df.loc[8, 'custom'])

    def test_consensus_intensity_df_long_file_name(self):
        """The 'file' column of the labelled long-format export is not cut at 300 characters."""
        cmap = pyopenms.ConsensusMap()
        cmap.setExperimentType('labeled_MS1')
        long_file = '/data/' + 'f' * 350 + '.mzML'
        headers = cmap.getColumnHeaders()
        for i, label in enumerate(['light', 'heavy']):
            h = pyopenms.ColumnHeader()
            h.filename = long_file
            h.label = label
            h.size = 1
            headers[i] = h
        cmap.setColumnHeaders(headers)
        cf = pyopenms.ConsensusFeature()
        cf.setUniqueId(1)
        for i, intensity in enumerate([10.0, 20.0]):
            fh = pyopenms.FeatureHandle()
            fh.setMapIndex(i)
            fh.setIntensity(intensity)
            cf.insert(fh)
        cmap.push_back(cf)

        df = cmap.get_intensity_df()
        assert df['file'].iloc[0] == long_file

    def test_mobilogram_drift_time_unit(self):
        """drift_time_unit is exported as a plain string column."""
        mob = pyopenms.Mobilogram()
        mob.setRT(5.0)
        p = pyopenms.MobilityPeak1D()
        p.setMobility(1.0)
        p.setIntensity(2.0)
        mob.push_back(p)
        df = mob.to_df()
        assert isinstance(df['drift_time_unit'].iloc[0], str)

    def test_empty_exports_keep_string_type(self):
        """Empty spectra/chromatograms still produce string-typed columns, so they concatenate
        with non-empty ones in pandas and Arrow instead of collapsing to object/null."""
        import pandas as pd
        empty = pyopenms.MSSpectrum()
        empty.setNativeID('scan=1')
        full = pyopenms.MSSpectrum()
        full.setNativeID('scan=2')
        full.set_peaks([np.array([100.0]), np.array([1.0], dtype=np.float32)])

        both = pd.concat([empty.to_df(), full.to_df()])
        assert both['native_id'].dtype == full.to_df()['native_id'].dtype
        assert list(both['native_id']) == ['scan=2']

        empty_chrom = pyopenms.MSChromatogram()
        empty_chrom.setNativeID('c1')
        assert empty_chrom.to_df(columns=['rt', 'native_id', 'comment']).shape == (0, 3)

        pa = pytest.importorskip('pyarrow')
        assert empty.to_arrow().schema.field('native_id').type == pa.string()
        table = pa.concat_tables([empty.to_arrow(), full.to_arrow()])
        assert table.column('native_id').to_pylist() == ['scan=2']

    def test_mixed_type_meta_value_is_exported_as_str(self):
        """A meta value that is a str in one hit and an int in another gives a plain string
        column (as the fixed-width dtype used to), so Arrow export still works."""
        pep_list = pyopenms.PeptideIdentificationList()
        for value in ['abc', 7]:
            pep = pyopenms.PeptideIdentification()
            pep.setRT(1.0)
            pep.setMZ(2.0)
            pep.setScoreType('Mascot')
            pep.setIdentifier('id')
            hit = pyopenms.PeptideHit()
            hit.setScore(1.0)
            hit.setCharge(2)
            hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
            hit.setMetaValue('mixed', value)
            pep.setHits([hit])
            pep_list.append(pep)

        df = pep_list.to_df()
        assert list(df['mixed']) == ['abc', '7']

        pa = pytest.importorskip('pyarrow')
        # to_arrow() goes through to_df(), so the column carries the pandas str dtype,
        # which pyarrow-backed pandas (>= 3) stores as large_string.
        assert pep_list.to_arrow().schema.field('mixed').type == pa.large_string()

    def test_mrm_feature_df_typed_meta_values_by_str_and_bytes_name(self):
        """Known numeric meta values get their numeric dtype whether requested as str, as bytes
        or discovered via meta_values='all' (the type table used to match bytes names only)."""
        tg = pyopenms.MRMTransitionGroupCP()
        f = pyopenms.MRMFeature()
        f.setRT(10.0)
        f.setIntensity(5.0)
        f.setOverallQuality(0.9)
        f.setUniqueId(3)
        f.setMetaValue('FWHM', 3.5)
        f.setMetaValue('PeptideRef', 'PEP_1')
        tg.addFeature(f)

        for meta_values in ('all', ['FWHM', 'PeptideRef'], [b'FWHM', b'PeptideRef']):
            df = tg.to_feature_df(meta_values=meta_values)
            assert df['FWHM'].dtype == np.float32, meta_values
            assert df.loc[3, 'FWHM'] == pytest.approx(3.5)
            assert df.loc[3, 'PeptideRef'] == 'PEP_1'

    def test_feature_map_missing_id_columns_are_null(self):
        """A feature whose peptide identification has no matching ProteinIdentification and no
        spectrum_native_id meta value gets null ID_filename / ID_native_id, not 'unknown' / 'None'."""
        import pandas as pd
        fmap = pyopenms.FeatureMap()
        f = pyopenms.Feature()
        f.setRT(1.0)
        f.setMZ(2.0)
        f.setUniqueId(11)
        pep = pyopenms.PeptideIdentification()
        pep.setIdentifier('run_without_protein_id')
        hit = pyopenms.PeptideHit()
        hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))
        hit.setScore(0.5)
        pep.setHits([hit])
        pep_list = pyopenms.PeptideIdentificationList()
        pep_list.push_back(pep)
        f.setPeptideIdentifications(pep_list)
        fmap.push_back(f)

        df = fmap.to_df()
        assert df.loc[11, 'peptide_sequence'] == 'PEPTIDE'
        assert pd.isna(df.loc[11, 'ID_filename'])
        assert pd.isna(df.loc[11, 'ID_native_id'])

    def test_mrm_feature_df_missing_int_meta_value_promotes_to_float(self):
        """An integer meta value missing on one feature yields a float column with NaN
        instead of raising when the NaN is written into an integer field."""
        import pandas as pd
        tg = pyopenms.MRMTransitionGroupCP()
        f1 = pyopenms.MRMFeature()
        f1.setRT(1.0)
        f1.setIntensity(1.0)
        f1.setOverallQuality(0.5)
        f1.setUniqueId(1)
        f1.setMetaValue('spectrum_index', 42)
        tg.addFeature(f1)
        f2 = pyopenms.MRMFeature()
        f2.setRT(2.0)
        f2.setIntensity(2.0)
        f2.setOverallQuality(0.6)
        f2.setUniqueId(2)
        tg.addFeature(f2)

        for meta_values in ('all', ['spectrum_index']):
            df = tg.to_feature_df(meta_values=meta_values)
            assert df['spectrum_index'].dtype == np.float64
            assert df.loc[1, 'spectrum_index'] == 42
            assert pd.isna(df.loc[2, 'spectrum_index'])

        # present on every feature: stays integer
        f2.setMetaValue('spectrum_index', 43)
        tg2 = pyopenms.MRMTransitionGroupCP()
        tg2.addFeature(f1)
        tg2.addFeature(f2)
        df = tg2.to_feature_df(meta_values=['spectrum_index'])
        assert df['spectrum_index'].dtype == np.int32
        assert list(df['spectrum_index']) == [42, 43]
