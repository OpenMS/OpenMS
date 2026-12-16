import math
import unittest
import os

import pyopenms

def general_setup(self):
    self.eightplex = pyopenms.ItraqEightPlexQuantitationMethod()
    self.fourplex = pyopenms.ItraqFourPlexQuantitationMethod()
    self.tmt = pyopenms.TMTSixPlexQuantitationMethod()

class TestIsobaricQuantitationMethod(unittest.TestCase):

    def setUp(self):
        pass

    def test_init_fxn(self):
        eightplex = pyopenms.ItraqEightPlexQuantitationMethod()
        fourplex = pyopenms.ItraqFourPlexQuantitationMethod()
        tmt = pyopenms.TMTSixPlexQuantitationMethod()

        for inst in [eightplex, fourplex, tmt]:
            assert inst.getName() is not None
            assert inst.getChannelInformation() is not None
            assert inst.getNumberOfChannels() is not None
            assert inst.getIsotopeCorrectionMatrix() is not None
            assert inst.getReferenceChannel() is not None

        self.assertEqual(tmt.getIsotopeCorrectionMatrix().rows(), 6)
        self.assertEqual(tmt.getIsotopeCorrectionMatrix().cols(), 6)

        self.assertEqual(fourplex.getIsotopeCorrectionMatrix().rows(), 4)
        self.assertEqual(fourplex.getIsotopeCorrectionMatrix().cols(), 4)

        self.assertEqual(eightplex.getIsotopeCorrectionMatrix().rows(), 8)
        self.assertEqual(eightplex.getIsotopeCorrectionMatrix().cols(), 8)

class TestIsobaricChannelExtractor(unittest.TestCase):

    def setUp(self):
        general_setup(self)

    def testInit(self):
        assert pyopenms.IsobaricChannelExtractor(self.eightplex) is not None
        assert pyopenms.IsobaricChannelExtractor(self.fourplex) is not None
        assert pyopenms.IsobaricChannelExtractor(self.tmt) is not None

    def testFunction(self):

        for method in [self.eightplex, self.fourplex, self.tmt]:
            inst = pyopenms.IsobaricChannelExtractor(method)
            map1 = pyopenms.ConsensusMap()
            exp = pyopenms.MSExperiment()
            assert inst.extractChannels is not None
            # Will not work with empty map
            # inst.extractChannels(exp, map1)

class TestIsobaricSpectrumQuantifier(unittest.TestCase):

    def _experiment(self):
        """MS1, MS2 with the six TMT reporter ions, MS1."""
        exp = pyopenms.MSExperiment()
        ms1 = pyopenms.MSSpectrum()
        ms1.setMSLevel(1)
        ms1.setRT(1.0)
        ms1.set_peaks(([500.0, 500.7], [1000.0, 1000.0]))
        exp.addSpectrum(ms1)

        ms2 = pyopenms.MSSpectrum()
        ms2.setMSLevel(2)
        ms2.setRT(2.0)
        prec = pyopenms.Precursor()
        prec.setMZ(500.0)
        prec.setCharge(2)
        prec.setIsolationWindowLowerOffset(1.0)
        prec.setIsolationWindowUpperOffset(1.0)
        ms2.setPrecursors([prec])
        mzs = [126.127726, 127.124761, 128.134436, 129.131471, 130.141145, 131.138180]
        ms2.set_peaks((mzs, [100.0 * (i + 1) for i in range(6)]))
        exp.addSpectrum(ms2)

        ms1b = pyopenms.MSSpectrum(ms1)
        ms1b.setRT(3.0)
        exp.addSpectrum(ms1b)
        return exp

    def test_quantify(self):
        tmt = pyopenms.TMTSixPlexQuantitationMethod()
        quantifier = pyopenms.IsobaricSpectrumQuantifier(tmt)
        params = quantifier.getParameters()
        params.setValue("isotope_correction", "false")
        quantifier.setParameters(params)

        exp = self._experiment()
        self.assertFalse(pyopenms.IsobaricSpectrumQuantifier.hasMS3(exp))

        summary = pyopenms.IsobaricSpectrumQuantifier.Summary()
        results = quantifier.quantify(exp, [1, 0], summary)
        self.assertEqual(len(results), 2)

        res = results[0]
        self.assertEqual(res.status, pyopenms.IsobaricSpectrumQuantifier.Status.QUANTIFIED)
        self.assertEqual(res.id_index, 1)
        self.assertEqual(res.quant_index, 1)
        self.assertEqual(len(res.intensities), 6)
        for i, intensity in enumerate(res.intensities):
            self.assertAlmostEqual(intensity, 100.0 * (i + 1))
        # both MS1 peaks are in the isolation window: half of the intensity is the precursor's
        self.assertAlmostEqual(res.quant_purity, 0.5)

        self.assertEqual(results[1].status, pyopenms.IsobaricSpectrumQuantifier.Status.NOT_MS2)
        self.assertEqual(len(results[1].intensities), 0)

        self.assertEqual(summary.quantified, 1)
        self.assertEqual(summary.not_ms2, 1)
        self.assertFalse(summary.has_ms3)
        self.assertEqual(len(summary.channel_qc), 6)
        quantifier.printStats(summary)

        # without a summary
        all_results = quantifier.quantifyAll(exp)
        self.assertEqual(len(all_results), 1)
        self.assertEqual(all_results[0].id_index, 1)

    def test_signal_to_noise(self):
        tmt = pyopenms.TMTSixPlexQuantitationMethod()
        quantifier = pyopenms.IsobaricSpectrumQuantifier(tmt)
        params = quantifier.getParameters()
        params.setValue("isotope_correction", "false")
        quantifier.setParameters(params)

        exp = self._experiment()
        # the noise sampled by the instrument, on a grid of its own: noise 10 + (m/z - 100), baseline 1 + (m/z - 100) / 10
        ms2 = exp.getSpectrum(1)
        ms2.setMetaValue("sampled noise m/z array", [100.0, 130.0, 160.0])
        ms2.setMetaValue("sampled noise intensity array", [10.0, 40.0, 70.0])
        ms2.setMetaValue("sampled noise baseline array", [1.0, 4.0, 7.0])
        ok, noise, baseline = pyopenms.IsobaricSpectrumQuantifier.interpolateSampledNoise(ms2, [115.0, 170.0])
        self.assertTrue(ok)
        self.assertAlmostEqual(noise[0], 25.0)
        self.assertAlmostEqual(baseline[0], 2.5)
        self.assertTrue(math.isnan(noise[1]))
        ok, noise, baseline = pyopenms.IsobaricSpectrumQuantifier.interpolateSampledNoise(pyopenms.MSSpectrum(), [115.0])
        self.assertFalse(ok)
        self.assertEqual(len(noise), 0)

        new_exp = pyopenms.MSExperiment()
        for i in range(exp.getNrSpectra()):
            new_exp.addSpectrum(ms2 if i == 1 else exp.getSpectrum(i))
        summary = pyopenms.IsobaricSpectrumQuantifier.Summary()
        res = quantifier.quantify(new_exp, [1], summary)[0]
        self.assertEqual(summary.with_sn, 1)
        self.assertEqual(len(res.sn), 6)
        for i, channel in enumerate(tmt.getChannelInformation()):
            mz = channel.center
            expected = (100.0 * (i + 1) - (1.0 + (mz - 100.0) / 10.0)) / (10.0 + (mz - 100.0))
            self.assertAlmostEqual(res.uncorrected_intensities[i], 100.0 * (i + 1))
            self.assertAlmostEqual(res.noise[i], 10.0 + (mz - 100.0))
            self.assertAlmostEqual(res.uncorrected_sn[i], expected)
            self.assertAlmostEqual(res.sn[i], expected)

        # without the noise arrays: quantified without S/N, and the summary says why
        summary = pyopenms.IsobaricSpectrumQuantifier.Summary()
        res = quantifier.quantify(exp, [1], summary)[0]
        self.assertEqual(len(res.sn), 0)
        self.assertEqual(summary.with_sn, 0)
        self.assertEqual(summary.sn_no_noise_data, 1)
        self.assertEqual(summary.sn_outside_noise_grid, 0)
        self.assertEqual(summary.sn_nonpositive_noise, 0)
        self.assertEqual(summary.sn_no_baseline, 0)

    def test_quantify_pairs(self):
        tmt = pyopenms.TMTSixPlexQuantitationMethod()
        quantifier = pyopenms.IsobaricSpectrumQuantifier(tmt)
        params = quantifier.getParameters()
        params.setValue("isotope_correction", "false")
        quantifier.setParameters(params)

        exp = self._experiment()
        # (MS2 spectrum, quantification spectrum): here the MS2 spectrum itself
        results = quantifier.quantifyPairs(exp, [(1, 1)])
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0].status, pyopenms.IsobaricSpectrumQuantifier.Status.QUANTIFIED)
        self.assertEqual(results[0].quant_index, 1)
        self.assertAlmostEqual(results[0].intensities[5], 600.0)
        # a quantification spectrum that is neither the MS2 spectrum nor one of its MS3 spectra
        # (Exception::InvalidValue, which pyOpenMS raises as a RuntimeError with its message)
        with self.assertRaisesRegex(RuntimeError, "must be that spectrum or one of its MS3 product spectra"):
            quantifier.quantifyPairs(exp, [(1, 2)])

    def test_copy(self):
        # copying is refused: the copies inherited from DefaultParamHandler would lack quantify()
        import copy
        quantifier = pyopenms.IsobaricSpectrumQuantifier(pyopenms.TMTSixPlexQuantitationMethod())
        with self.assertRaises(TypeError):
            copy.copy(quantifier)
        with self.assertRaises(TypeError):
            copy.deepcopy(quantifier)

    def test_printStats_empty_summary(self):
        quantifier = pyopenms.IsobaricSpectrumQuantifier(pyopenms.TMTSixPlexQuantitationMethod())
        summary = pyopenms.IsobaricSpectrumQuantifier.Summary()
        quantifier.printStats(summary)
        self.assertEqual(len(summary.channel_qc), 0)

    def test_lifetime(self):
        # the quantifier keeps its quantitation method alive
        quantifier = pyopenms.IsobaricSpectrumQuantifier(pyopenms.TMTSixPlexQuantitationMethod())
        results = quantifier.quantifyAll(self._experiment())
        self.assertEqual(results[0].status, pyopenms.IsobaricSpectrumQuantifier.Status.QUANTIFIED)

class TestIsobaricNormalizer(unittest.TestCase):

    def setUp(self):
        general_setup(self)

    def testInit(self):
        assert pyopenms.IsobaricNormalizer(self.eightplex) is not None
        assert pyopenms.IsobaricNormalizer(self.fourplex) is not None
        assert pyopenms.IsobaricNormalizer(self.tmt) is not None

    def testFunction(self):

        for method in [self.eightplex, self.fourplex, self.tmt]:
            inst = pyopenms.IsobaricNormalizer(method)
            map1 = pyopenms.ConsensusMap()
            assert inst.normalize is not None
            inst.normalize(map1)

    @staticmethod
    def _fourplex_map(rows):
        # one consensus feature per row, one handle per channel (map index = channel of the iTRAQ 4-plex)
        cmap = pyopenms.ConsensusMap()
        headers = {}
        for channel in range(4):
            header = pyopenms.ColumnHeader()
            header.setMetaValue("channel_name", str(114 + channel))
            headers[channel] = header
        cmap.setColumnHeaders(headers)
        for row_id, row in enumerate(rows):
            feature = pyopenms.ConsensusFeature()
            for channel, intensity in enumerate(row):
                peak = pyopenms.Peak2D()
                peak.setIntensity(intensity)
                feature.insert(pyopenms.FeatureHandle(channel, peak, row_id))
            cmap.push_back(feature)
        return cmap

    @staticmethod
    def _intensities(cmap):
        return [[h.getIntensity() for h in sorted(f.getFeatureList(), key=lambda h: h.getMapIndex())] for f in cmap]

    def testReference(self):
        Reference = pyopenms.IsobaricNormalizer.Reference
        # the third feature has no signal in the reference channel 114
        rows = [[100.0, 200.0, 50.0, 400.0], [200.0, 400.0, 100.0, 800.0], [0.0, 300.0, 150.0, 600.0]]

        # reference channel (the default): the median ratios to 114 are 1, 2, 0.5 and 4 (the third feature gives no
        # ratio to it), so the first feature becomes 100 in every channel
        for inst in [pyopenms.IsobaricNormalizer(self.fourplex),
                     pyopenms.IsobaricNormalizer(self.fourplex, Reference.CHANNEL),
                     pyopenms.IsobaricNormalizer(self.fourplex, reference=Reference.CHANNEL)]:
            cmap = self._fourplex_map(rows)
            inst.normalize(cmap)
            values = self._intensities(cmap)
            for got, expected in zip(values[0], [100.0, 100.0, 100.0, 100.0]):
                self.assertAlmostEqual(got, expected, places=3)
            for got, expected in zip(values[2], [0.0, 150.0, 300.0, 150.0]):
                self.assertAlmostEqual(got, expected, places=3)

        # virtual reference (the mean of all channels, 187.5 in the first feature): the median ratios to the mean
        # are 100/187.5, 200/187.5, 50/187.5 and 400/187.5, so the first feature becomes 187.5 in every channel; the
        # third feature (mean 262.5) is normalized too
        cmap = self._fourplex_map(rows)
        pyopenms.IsobaricNormalizer(self.fourplex, Reference.VIRTUAL).normalize(cmap)
        values = self._intensities(cmap)
        for got, expected in zip(values[0], [187.5, 187.5, 187.5, 187.5]):
            self.assertAlmostEqual(got, expected, places=3)
        for got, expected in zip(values[2], [0.0, 281.25, 562.5, 281.25]):
            self.assertAlmostEqual(got, expected, places=3)

#class TestIsobaricIsotopeCorrector(unittest.TestCase):

#    def setUp(self):
#        general_setup(self)

    #method not testable since it contains inherited class member in its signature (is there a way to test it?)
    #def testFunction(self):

        #for method in [self.eightplex, self.fourplex, self.tmt]:
        #    assert correctIsotopicImpurities(map1, map2, method)


if __name__ == '__main__':
    unittest.main()
