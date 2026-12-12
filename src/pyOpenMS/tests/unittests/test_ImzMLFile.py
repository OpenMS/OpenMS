import os
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_data_paths import get_class_test_data_dir

import pyopenms


class TestImzMLFile(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            data_dir = get_class_test_data_dir()
        except RuntimeError as e:
            raise unittest.SkipTest(str(e)) from e
        cls.imzml_path = os.path.join(
            data_dir,
            "ImzMLFile_1_Example_Continuous.imzML",
        )
        cls.processed_path = os.path.join(
            data_dir,
            "ImzMLFile_2_Example_Processed.imzML",
        )
        if not os.path.isfile(cls.imzml_path):
            raise unittest.SkipTest(f"imzML test data not found: {cls.imzml_path}")

    @staticmethod
    def _make_pixel_spectrum(x, y, mz=100.0, intensity=1000.0):
        spec = pyopenms.MSSpectrum()
        peak = pyopenms.Peak1D()
        peak.setMZ(mz)
        peak.setIntensity(intensity)
        spec.push_back(peak)
        spec.setMetaValue("coordinate_x", x)
        spec.setMetaValue("coordinate_y", y)
        spec.setMetaValue("coordinate_z", 1)
        return spec

    def test_imzml_file_load(self):
        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()
        self.assertGreater(exp.getNrSpectra(), 0)
        self.assertGreater(exp.getSpectrum(0).size(), 0)

    def test_file_handler_load(self):
        exp = pyopenms.MSExperiment()
        with self.assertRaises(Exception):
            pyopenms.FileHandler().loadExperiment(self.imzml_path, exp)

    def test_file_handler_load_imaging(self):
        img, ref = pyopenms.MSImagingExperiment(), pyopenms.MSImagingExperiment()
        pyopenms.FileHandler().loadImagingExperiment(self.imzml_path, img)
        pyopenms.ImzMLFile().load(self.imzml_path, ref)
        self.assertGreater(img.getNumberOfPixels(), 0)
        self.assertEqual(img.getNumberOfPixels(), ref.getNumberOfPixels())

    def test_file_types(self):
        t = pyopenms.FileHandler.getType(self.imzml_path)
        self.assertEqual(t, pyopenms.FileType.IMZML)

    def test_on_disc(self):
        od = pyopenms.OnDiscImzMLExperiment()
        try:
            od.open(self.imzml_path)
            self.assertTrue(od.isOpen())
            self.assertGreater(od.getNrSpectra(), 0)
            s = od.getSpectrum(0)
            self.assertGreater(s.size(), 0)
        finally:
            od.close()
            self.assertFalse(od.isOpen())

    def test_imaging_experiment_ram_lookup(self):
        imaging = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, imaging)
        self.assertEqual(imaging.getGeometry().getWidth(), 3)
        self.assertEqual(imaging.getGeometry().getHeight(), 3)
        self.assertTrue(imaging.hasPixel(0, 0))
        self.assertGreater(imaging.getSpectrum(0, 0).size(), 0)
        self.assertTrue(imaging.hasPixel(2, 2))
        self.assertGreater(imaging.getSpectrum(2, 2).size(), 0)

    def test_on_disc_extract_ion_image(self):
        # On-disc extraction must match the in-memory MSImagingExperiment path:
        # both share the geometry and peak-summation logic, the on-disc path just
        # reads each pixel from the .ibd lazily.
        imaging = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, imaging)

        od = pyopenms.OnDiscImzMLExperiment()
        try:
            od.open(self.imzml_path)
            first = od.getSpectrum(0)
            self.assertGreater(first.size(), 0)
            mz = first[0].getMZ()
            tol_ppm = 1000.0

            mem = imaging.extractIonImage(mz, tol_ppm)
            disc = od.extractIonImage(mz, tol_ppm)

            self.assertEqual(disc.getWidth(), mem.getWidth())
            self.assertEqual(disc.getHeight(), mem.getHeight())
            for y in range(mem.getHeight()):
                for x in range(mem.getWidth()):
                    self.assertEqual(disc.hasPixel(x, y), mem.hasPixel(x, y))
                    if mem.hasPixel(x, y):
                        self.assertAlmostEqual(
                            disc.getIntensity(x, y),
                            mem.getIntensity(x, y),
                            places=3,
                        )

            with self.assertRaises(Exception):
                od.extractIonImage(-1.0, tol_ppm)
        finally:
            od.close()

    def test_load_spectra_index(self):
        meta, index, _spectra = pyopenms.ImzMLFile().loadSpectraIndex(self.imzml_path)
        self.assertEqual(meta.imaging_mode, "continuous")
        self.assertEqual(meta.max_count_x, 3)
        self.assertEqual(meta.max_count_y, 3)
        self.assertEqual(len(index), 9)
        self.assertEqual(index[0].x, 1)
        self.assertEqual(index[0].y, 1)
        self.assertGreater(index[0].mz_length, 0)

    def _assert_grid_metadata_on_experiment(self, exp):
        self.assertEqual(int(exp.getMetaValue("imzml:max_count_x")), 3)
        self.assertEqual(int(exp.getMetaValue("imzml:max_count_y")), 3)
        self.assertEqual(int(exp.getMetaValue("imzml:max_count_z")), 1)
        self.assertAlmostEqual(float(exp.getMetaValue("imzml:pixel_size_x")), 100.0)
        self.assertAlmostEqual(float(exp.getMetaValue("imzml:pixel_size_y")), 100.0)
        self.assertAlmostEqual(float(exp.getMetaValue("imzml:max_dim_x")), 300.0)
        self.assertAlmostEqual(float(exp.getMetaValue("imzml:max_dim_y")), 300.0)
        self.assertTrue(exp.metaValueExists("imzml:ibd_path"))

    def _assert_experiment_matches_imzml_meta(self, exp, meta):
        self.assertEqual(str(exp.getMetaValue("imzml:imaging_mode")), meta.imaging_mode)
        self.assertEqual(int(exp.getMetaValue("imzml:max_count_x")), meta.max_count_x)
        self.assertEqual(int(exp.getMetaValue("imzml:max_count_y")), meta.max_count_y)
        self.assertEqual(int(exp.getMetaValue("imzml:max_count_z")), meta.max_count_z)
        self.assertEqual(str(exp.getMetaValue("imzml:uuid")), meta.uuid)
        if meta.ibd_md5:
            self.assertEqual(str(exp.getMetaValue("imzml:ibd_md5")), meta.ibd_md5)
        if meta.ibd_sha1:
            self.assertEqual(str(exp.getMetaValue("imzml:ibd_sha1")), meta.ibd_sha1)
        if meta.scan_pattern:
            self.assertEqual(str(exp.getMetaValue("imzml:scan_pattern")), meta.scan_pattern)
        if meta.scan_direction:
            self.assertEqual(str(exp.getMetaValue("imzml:scan_direction")), meta.scan_direction)
        if meta.line_scan_direction:
            self.assertEqual(
                str(exp.getMetaValue("imzml:line_scan_direction")), meta.line_scan_direction
            )
        if meta.polarity:
            self.assertEqual(str(exp.getMetaValue("imzml:polarity")), meta.polarity)

    def test_load_dataset_metadata_mirrored_on_experiment(self):
        """ImzMLMeta fields are mirrored as MetaValues on MSExperiment after load."""
        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()

        self.assertEqual(str(exp.getMetaValue("imzml:imaging_mode")), "continuous")
        self._assert_grid_metadata_on_experiment(exp)
        self.assertEqual(
            str(exp.getMetaValue("imzml:uuid")), "12345678-1234-1234-1234-123456789012"
        )
        self.assertEqual(
            str(exp.getMetaValue("imzml:ibd_md5")), "4b5dd9fa84fafc955cfdd301f9ed55d7"
        )
        self.assertFalse(exp.metaValueExists("imzml:ibd_sha1"))
        self.assertEqual(str(exp.getMetaValue("imzml:mz_data_type")), "float32")
        self.assertEqual(str(exp.getMetaValue("imzml:int_data_type")), "float32")

        meta, index, _spectra = pyopenms.ImzMLFile().loadSpectraIndex(self.imzml_path)
        self._assert_experiment_matches_imzml_meta(exp, meta)
        self.assertEqual(len(index), exp.getNrSpectra())

        spec = exp.getSpectrum(0)
        self.assertEqual(int(spec.getMetaValue("coordinate_x")), 1)
        self.assertEqual(int(spec.getMetaValue("coordinate_y")), 1)
        self.assertEqual(int(spec.getMetaValue("coordinate_z")), 1)
        mzs, _ints = spec.get_peaks()
        self.assertAlmostEqual(float(mzs[0]), 100.0, places=4)

        if not os.path.isfile(self.processed_path):
            self.skipTest(f"processed imzML test data not found: {self.processed_path}")

        img_p = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.processed_path, img_p)
        exp_p = img_p.getMSExperiment()

        self.assertEqual(str(exp_p.getMetaValue("imzml:imaging_mode")), "processed")
        self._assert_grid_metadata_on_experiment(exp_p)
        self.assertEqual(
            str(exp_p.getMetaValue("imzml:uuid")), "9d501bdc53444916b7e97e795b02c856"
        )
        self.assertEqual(
            str(exp_p.getMetaValue("imzml:ibd_sha1")),
            "7e8fdb93053915d3edb51b70aa0619ac209964df",
        )
        self.assertFalse(exp_p.metaValueExists("imzml:ibd_md5"))
        self.assertEqual(str(exp_p.getMetaValue("imzml:scan_pattern")), "top down")
        self.assertEqual(str(exp_p.getMetaValue("imzml:scan_direction")), "horizontal")
        self.assertEqual(str(exp_p.getMetaValue("imzml:line_scan_direction")), "left-right")
        self.assertEqual(str(exp_p.getMetaValue("imzml:polarity")), "negative")

        meta_p, index_p, _spectra = pyopenms.ImzMLFile().loadSpectraIndex(self.processed_path)
        self._assert_experiment_matches_imzml_meta(exp_p, meta_p)
        self.assertEqual(len(index_p), exp_p.getNrSpectra())

        mzs_p, _ints_p = exp_p.getSpectrum(0).get_peaks()
        self.assertAlmostEqual(float(mzs_p[0]), 100.083336, places=4)

    def test_on_disc_index_and_meta(self):
        od = pyopenms.OnDiscImzMLExperiment()
        try:
            od.open(self.imzml_path)
            meta = od.getImzMLMeta()
            self.assertEqual(meta.imaging_mode, "continuous")
            entry = od.getIndex(0)
            self.assertEqual(entry.x, 1)
            self.assertEqual(entry.y, 1)
            self.assertGreater(entry.mz_length, 0)
        finally:
            od.close()

    def test_on_disc_and_metadata_only_match_in_memory_metadata(self):
        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        ram = img.getMSExperiment()

        od = pyopenms.OnDiscImzMLExperiment()
        try:
            od.open(self.imzml_path)
            self.assertEqual(od.getNrSpectra(), ram.getNrSpectra())
            for i in range(ram.getNrSpectra()):
                self.assertTrue(od.getSpectrum(i) == ram.getSpectrum(i))
            settings = od.getExperimentalSettings()
            self.assertEqual(str(settings.getMetaValue("imzml:imaging_mode")), str(ram.getMetaValue("imzml:imaging_mode")))
            self.assertEqual(str(settings.getMetaValue("imzml:mz_data_type")), str(ram.getMetaValue("imzml:mz_data_type")))
        finally:
            od.close()

        f = pyopenms.ImzMLFile()
        opts = f.getOptions()
        opts.setMetadataOnly(True)
        f.setOptions(opts)
        md = pyopenms.MSImagingExperiment()
        f.load(self.imzml_path, md)
        self.assertEqual(md.getNumberOfSpectra(), ram.getNrSpectra())
        self.assertEqual(md.getGeometry().getNumberOfPixels(), img.getGeometry().getNumberOfPixels())
        for i in range(ram.getNrSpectra()):
            spec = md.getMSExperiment().getSpectrum(i)
            self.assertEqual(spec.size(), 0)
            self.assertTrue(spec.metaValueExists("coordinate_x"))
            self.assertEqual(spec.getMetaValue("coordinate_x"), ram.getSpectrum(i).getMetaValue("coordinate_x"))
            self.assertEqual(spec.getRT(), -1.0)

    def test_store_round_trip(self):
        import tempfile

        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()
        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            pyopenms.ImzMLFile().store(out_path, exp)
            reloaded_img = pyopenms.MSImagingExperiment()
            pyopenms.ImzMLFile().load(out_path, reloaded_img)
            reloaded = reloaded_img.getMSExperiment()
            self.assertEqual(reloaded.getNrSpectra(), exp.getNrSpectra())
            self.assertGreater(reloaded.getSpectrum(0).size(), 0)
            self.assertEqual(str(reloaded.getMetaValue("imzml:imaging_mode")), "continuous")
            self.assertTrue(reloaded.metaValueExists("imzml:ibd_md5"))
            self.assertTrue(str(reloaded.getMetaValue("imzml:ibd_md5")))
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)

    def test_store_round_trip_processed(self):
        if not os.path.isfile(self.processed_path):
            self.skipTest(f"processed imzML test data not found: {self.processed_path}")

        import tempfile

        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.processed_path, img)
        exp = img.getMSExperiment()
        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            pyopenms.ImzMLFile().store(out_path, exp)
            reloaded_img = pyopenms.MSImagingExperiment()
            pyopenms.ImzMLFile().load(out_path, reloaded_img)
            reloaded = reloaded_img.getMSExperiment()
            self.assertEqual(reloaded.getNrSpectra(), exp.getNrSpectra())
            self.assertGreater(reloaded.getSpectrum(0).size(), 0)
            self.assertEqual(str(reloaded.getMetaValue("imzml:imaging_mode")), "processed")
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)

    def test_is_valid(self):
        import tempfile

        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()
        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            pyopenms.ImzMLFile().store(out_path, exp)
            ok, _msg = pyopenms.ImzMLFile().isValid(out_path)
            self.assertTrue(ok)
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)

    def test_store_rejects_missing_pixel_coordinates(self):
        import tempfile

        exp = pyopenms.MSExperiment()
        spec = pyopenms.MSSpectrum()
        peak = pyopenms.Peak1D()
        peak.setMZ(100.0)
        peak.setIntensity(1000.0)
        spec.push_back(peak)
        exp.addSpectrum(spec)

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            with self.assertRaises(Exception):
                pyopenms.ImzMLFile().store(out_path, exp)
        finally:
            if os.path.isfile(out_path):
                os.remove(out_path)

    def test_store_tolerates_duplicate_pixel_coordinates_by_default(self):
        import tempfile

        exp = pyopenms.MSExperiment()
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 100.0, 1000.0))
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 101.0, 900.0))

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp2:
            out_path2 = tmp2.name
        written = (out_path, out_path[: -len(".imzML")] + ".ibd",
                   out_path2, out_path2[: -len(".imzML")] + ".ibd")
        try:
            f = pyopenms.ImzMLFile()
            f.store(out_path, exp)

            # Both spectra are written; only the first claims the shared pixel on re-read.
            img = pyopenms.MSImagingExperiment()
            f.load(out_path, img)
            self.assertEqual(img.getMSExperiment().getNrSpectra(), 2)
            self.assertEqual(img.getGeometry().getNumberOfPixels(), 1)
            self.assertEqual(img.getGeometry().getSpectrumIndex(0, 0), 0)

            # The imaging overload must round-trip the same dataset: the duplicate spectrum
            # is not in the geometry, but it is still written out with its coordinates.
            f.store(out_path2, img)
            img2 = pyopenms.MSImagingExperiment()
            f.load(out_path2, img2)
            self.assertEqual(img2.getMSExperiment().getNrSpectra(), 2)
            self.assertEqual(img2.getGeometry().getNumberOfPixels(), 1)
            for i in range(2):
                s = img2.getMSExperiment().getSpectrum(i)
                self.assertTrue(s.metaValueExists("coordinate_x"))
                self.assertTrue(s.metaValueExists("coordinate_y"))
                self.assertEqual(s.getMetaValue("coordinate_x"), 1)
                self.assertEqual(s.getMetaValue("coordinate_y"), 1)
        finally:
            for p in written:
                if os.path.isfile(p):
                    os.remove(p)

    def test_load_tolerates_duplicate_pixel_coordinates_by_default(self):
        import tempfile

        exp = pyopenms.MSExperiment()
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 100.0, 1000.0))
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 101.0, 900.0))

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        ibd_path = out_path[: -len(".imzML")] + ".ibd"
        try:
            f = pyopenms.ImzMLFile()
            f.store(out_path, exp)

            # Both spectra are loaded and reachable by index, but the shared pixel (1,1)
            # maps to the first of them only.
            img = pyopenms.MSImagingExperiment()
            f.load(out_path, img)
            self.assertEqual(img.getMSExperiment().getNrSpectra(), 2)
            self.assertEqual(img.getGeometry().getNumberOfPixels(), 1)
            self.assertEqual(img.getGeometry().getSpectrumIndex(0, 0), 0)

            # The on-disc path must agree with the in-memory one.
            od = pyopenms.OnDiscImzMLExperiment()
            try:
                od.open(out_path)
                self.assertEqual(od.getNrSpectra(), 2)
                self.assertEqual(od.getGeometry().getNumberOfPixels(), 1)
                self.assertEqual(od.getGeometry().getSpectrumIndex(0, 0), 0)
            finally:
                od.close()
        finally:
            for p in (out_path, ibd_path):
                if os.path.isfile(p):
                    os.remove(p)

    def test_store_rejects_incompatible_continuous_mode(self):
        import tempfile

        exp = pyopenms.MSExperiment()
        exp.setMetaValue("imzml:imaging_mode", "continuous")
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 100.0, 1000.0))
        exp.addSpectrum(self._make_pixel_spectrum(2, 1, 200.0, 800.0))

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            with self.assertRaises(Exception):
                pyopenms.ImzMLFile().store(out_path, exp)
        finally:
            if os.path.isfile(out_path):
                os.remove(out_path)

    def test_build_imaging_geometry_tolerates_duplicate_pixels_by_default(self):
        exp = pyopenms.MSExperiment()
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 100.0, 1000.0))
        exp.addSpectrum(self._make_pixel_spectrum(1, 1, 101.0, 900.0))
        exp.addSpectrum(self._make_pixel_spectrum(2, 1, 102.0, 800.0))
        geom = pyopenms.MSImagingGeometry()
        pyopenms.ImzMLFile.buildImagingGeometry(exp, geom)
        self.assertEqual(geom.getNumberOfPixels(), 2)
        self.assertEqual(geom.getSpectrumIndex(0, 0), 0)  # first spectrum keeps the shared pixel
        self.assertEqual(geom.getSpectrumIndex(1, 0), 2)

    def test_store_applies_mz_range_filter(self):
        import tempfile

        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()
        full_peaks = exp.getSpectrum(0).size()
        lo = exp.getSpectrum(0)[0].getMZ()
        hi = exp.getSpectrum(0)[full_peaks - 1].getMZ()
        mid = (lo + hi) / 2.0

        f = pyopenms.ImzMLFile()
        opts = pyopenms.PeakFileOptions()
        opts.setMZRange(pyopenms.DRange1(lo, mid))
        f.setOptions(opts)

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            f.store(out_path, exp)
            reloaded_img = pyopenms.MSImagingExperiment()
            pyopenms.ImzMLFile().load(out_path, reloaded_img)
            reloaded = reloaded_img.getMSExperiment()
            self.assertLess(reloaded.getSpectrum(0).size(), full_peaks)
            self.assertLessEqual(reloaded.getSpectrum(0)[reloaded.getSpectrum(0).size() - 1].getMZ(), mid)
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)

    def test_store_binary_precision_options(self):
        import tempfile

        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()

        f = pyopenms.ImzMLFile()
        opts = pyopenms.PeakFileOptions()
        opts.setMz32Bit(False)
        opts.setIntensity32Bit(False)
        f.setOptions(opts)

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            f.store(out_path, exp)
            _meta, index, _spectra = pyopenms.ImzMLFile().loadSpectraIndex(out_path)
            self.assertEqual(index[0].mz_type, pyopenms.ImzMLDataType.FLOAT64)
            self.assertEqual(index[0].int_type, pyopenms.ImzMLDataType.FLOAT64)
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)

    def test_store_metadata_round_trip(self):
        import tempfile

        img = pyopenms.MSImagingExperiment()
        pyopenms.ImzMLFile().load(self.imzml_path, img)
        exp = img.getMSExperiment()
        exp.setMetaValue("imzml:scan_pattern", "top down")
        exp.setMetaValue("imzml:polarity", "positive")
        inst = exp.getInstrument()
        inst.setModel("Test MSI Instrument")
        exp.setInstrument(inst)
        if exp.getNrSpectra() > 0:
            spec = exp.getSpectrum(0)
            spec.setMetaValue("scan_start_time", 12.34)
            spec.setMSLevel(1)
            exp[0] = spec

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            pyopenms.ImzMLFile().store(out_path, exp)
            reloaded_img = pyopenms.MSImagingExperiment()
            pyopenms.ImzMLFile().load(out_path, reloaded_img)
            reloaded = reloaded_img.getMSExperiment()
            self.assertEqual(str(reloaded.getMetaValue("imzml:scan_pattern")), "top down")
            self.assertEqual(str(reloaded.getMetaValue("imzml:polarity")), "positive")
            self.assertTrue(reloaded.metaValueExists("imzml:ibd_sha1"))
            self.assertTrue(str(reloaded.getMetaValue("imzml:ibd_sha1")))
            self.assertAlmostEqual(float(reloaded.getMetaValue("imzml:max_dim_x")), 300.0)
            self.assertAlmostEqual(float(reloaded.getMetaValue("imzml:max_dim_y")), 300.0)
            if reloaded.getNrSpectra() > 0:
                # the stored scan start time comes back as scan_start_time, RT stays unset
                self.assertAlmostEqual(reloaded.getSpectrum(0).getRT(), -1.0)
                self.assertAlmostEqual(float(reloaded.getSpectrum(0).getMetaValue("scan_start_time")), 12.34, places=4)
                self.assertEqual(reloaded.getSpectrum(0).getMSLevel(), 1)
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)

    def test_store_load_ion_mobility_float_data_array(self):
        """Per-peak IM FloatDataArray (MS:1003006) round-trips for in-memory and OnDisc load."""
        import tempfile

        exp = pyopenms.MSExperiment()
        spec = self._make_pixel_spectrum(1, 1, 100.0, 10.0)
        p2 = pyopenms.Peak1D()
        p2.setMZ(200.0)
        p2.setIntensity(20.0)
        spec.push_back(p2)

        im = pyopenms.FloatDataArray()
        im.setName("mean inverse reduced ion mobility array")
        im.push_back(0.85)
        im.push_back(1.15)
        custom = pyopenms.FloatDataArray()
        custom.setName("my custom SNR")
        custom.push_back(3.0)
        custom.push_back(4.5)
        spec.setFloatDataArrays([im, custom])
        exp.addSpectrum(spec)
        exp.setMetaValue("imzml:imaging_mode", "processed")

        with tempfile.NamedTemporaryFile(suffix=".imzML", delete=False) as tmp:
            out_path = tmp.name
        try:
            pyopenms.ImzMLFile().store(out_path, exp)

            img = pyopenms.MSImagingExperiment()
            pyopenms.ImzMLFile().load(out_path, img)
            loaded = img.getMSExperiment().getSpectrum(0)
            self.assertTrue(loaded.containsIMData())
            self.assertEqual(loaded.getIMPeakType(), pyopenms.IMPeakType.IM_PROFILE)
            self.assertEqual(len(loaded.getFloatDataArrays()), 2)
            loaded_by_name = {a.getName(): a for a in loaded.getFloatDataArrays()}
            self.assertIn("mean inverse reduced ion mobility array", loaded_by_name)
            self.assertIn("my custom SNR", loaded_by_name)
            im_idx, unit = loaded.getIMData()
            self.assertEqual(unit, pyopenms.DriftTimeUnit.VSSC)
            self.assertEqual(len(loaded.getFloatDataArrays()[im_idx]), 2)
            self.assertAlmostEqual(loaded.getFloatDataArrays()[im_idx][0], 0.85, places=5)
            self.assertAlmostEqual(loaded.getFloatDataArrays()[im_idx][1], 1.15, places=5)
            custom = loaded_by_name["my custom SNR"]
            self.assertEqual(len(custom), 2)
            self.assertAlmostEqual(custom[0], 3.0, places=5)
            self.assertAlmostEqual(custom[1], 4.5, places=5)

            od = pyopenms.OnDiscImzMLExperiment()
            od.open(out_path)
            try:
                self.assertEqual(len(od.getIndex(0).aux), 2)
                self.assertFalse(od.getIndex(0).mz_compressed)
                self.assertFalse(od.getIndex(0).int_compressed)
                od_spec = od.getSpectrum(0)
                self.assertTrue(od_spec.containsIMData())
                self.assertEqual(od_spec.getIMPeakType(), pyopenms.IMPeakType.IM_PROFILE)
                self.assertEqual(len(od_spec.getFloatDataArrays()), 2)
                od_by_name = {a.getName(): a for a in od_spec.getFloatDataArrays()}
                self.assertIn("mean inverse reduced ion mobility array", od_by_name)
                self.assertIn("my custom SNR", od_by_name)
                od_im_idx, od_unit = od_spec.getIMData()
                self.assertEqual(od_unit, pyopenms.DriftTimeUnit.VSSC)
                self.assertEqual(len(od_spec.getFloatDataArrays()[od_im_idx]), 2)
                self.assertAlmostEqual(od_spec.getFloatDataArrays()[od_im_idx][0], 0.85, places=5)
                self.assertAlmostEqual(od_spec.getFloatDataArrays()[od_im_idx][1], 1.15, places=5)
                od_custom = od_by_name["my custom SNR"]
                self.assertEqual(len(od_custom), 2)
                self.assertAlmostEqual(od_custom[0], 3.0, places=5)
                self.assertAlmostEqual(od_custom[1], 4.5, places=5)
            finally:
                od.close()
        finally:
            os.remove(out_path)
            ibd_path = out_path[:-6] + ".ibd" if out_path.lower().endswith(".imzml") else out_path + ".ibd"
            if os.path.isfile(ibd_path):
                os.remove(ibd_path)


if __name__ == "__main__":
    unittest.main()
