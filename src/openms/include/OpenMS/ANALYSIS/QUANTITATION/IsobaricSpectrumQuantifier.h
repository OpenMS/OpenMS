// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Julianus Pfeuffer, Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricChannelExtractor.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/DATASTRUCTURES/Matrix.h>

#include <utility>
#include <vector>

namespace OpenMS
{
  class IsobaricQuantitationMethod;
  class MSExperiment;
  class MSSpectrum;

  /**
    @brief Quantifies the isobaric reporter ions of MS2 spectra, given by their index in an experiment.

    The class knows nothing of identifications: it quantifies the MS2 spectra it is given, e.g. those of
    identified spectra (as IsobaricWorkflow does) or all of them (as a search engine may do before it has
    identifications). For each MS2 spectrum it:

    - chooses the quantification spectrum by MS level alone: if the experiment has any MS3 spectra (SPS-MS3), the
      first usable MS3 spectrum (not empty, with a scan window that reaches every reporter ion; if there is none,
      the first one) whose precursor spectrum is the MS2 spectrum (MSExperiment::getPrecursorSpectrum(): the MS2
      spectrum its precursor references; without a reference, the preceding MS2 spectrum; an MS3 spectrum whose
      reference names no spectrum of the experiment is not assigned); else the MS2 spectrum itself. Spectra are
      not filtered by activation method, since SPS-MS3 reporter scans are frequently labelled as CID rather than
      HCD. A caller that filters the quantification spectra (e.g. by activation method, as IsobaricChannelExtractor
      does) passes them explicitly, as pairs of MS2 and quantification spectrum (quantifyPairs());
    - checks that the scan window(s) of the quantification spectrum reach every reporter ion
      (IsobaricChannelExtractor::scanWindowCoversChannels());
    - computes the precursor purity from the MS1 survey scan (interpolated with the next MS1 scan after the MS2
      spectrum with @p purity_interpolation; with FAIMS, from the MS1 scans of the same compensation voltage: that of
      the MS2 spectrum, else, if it has none, that of its survey scan; see PrecursorPurity, which assumes charge 1 for
      a precursor without charge). For SPS-MS3, the purity of the SPS precursors in the MS2 spectrum is the
      quantification purity (only with @p calculate_ms3_purity), and the MS1 purity of the MS2 precursor is computed
      only with @p calculate_id_purity;
    - extracts the reporter intensities (the non-zero peak closest to each reporter m/z within
      @p reporter_mass_shift, IsobaricChannelExtractor::extractSingleSpec()), corrects them for isotopic impurities
      by non-negative least squares with the correction matrix of the quantitation method (with
      @p isotope_correction) and sets channels below @p min_reporter_intensity to zero;
    - computes the signal-to-noise ratio (S/N) of each reporter ion from the noise measured by the instrument, if the
      quantification spectrum carries it (see below), and corrects it for isotopic impurities like the intensities.

    <b>Signal-to-noise ratio.</b> Thermo Orbitrap spectra carry the noise the instrument sampled along m/z: OpenMS keeps
    it as the spectrum meta values "sampled noise m/z array", "sampled noise intensity array" (the noise amplitude) and
    "sampled noise baseline array" (PSI-MS MS:1002743 to MS:1002745). They are in an mzML converted with
    ThermoRawFileParser (option '-N') or FileConverter ('-RawToMzML:include_noise'), and in a .raw file loaded with
    ThermoRawFile::Options::noise_data (or by FileHandler with PeakFileOptions::SampledNoise::LOAD). The noise N and the
    baseline B of a channel are interpolated linearly in this grid at the theoretical reporter m/z (the grid is sampled
    every few Th: the shift of the observed reporter ion does not matter), and the S/N of a channel with the uncorrected
    intensity I is (I - B) / N (with @p sn_subtract_baseline; else I / N), at least zero: the baseline-corrected signal height over the noise height, as Thermo defines it. A
    channel without a reporter ion has an S/N of zero (also if the baseline is negative). The isotope correction of the S/N uses the same impurities as that
    of the intensities. They describe how the ions of a label spread over the channels (I = A x), and the S/N divides
    each channel by its own noise, so the S/N is corrected with D^-1 A D (D: the noise of the channels on its
    diagonal): a channel without ions keeps an S/N of zero also if the noise differs between the channels. A channel
    set to zero by @p min_reporter_intensity also has a corrected S/N of zero.
    A spectrum has no S/N at all (empty vectors in the Result) if any of its channels has no valid noise: the noise
    arrays are missing, differ in length or hold non-finite values, a reporter m/z lies outside the sampled grid (no
    extrapolation), or the interpolated noise is not positive; with @p sn_subtract_baseline also if the baseline is
    missing. A missing noise measurement is never taken for zero noise, and S/N values are never mixed with intensities.

    Pass the whole experiment, not only its MS2 spectra: without MS1 spectra there is no precursor purity, and
    without MS3 spectra an SPS-MS3 experiment is quantified from its MS2 spectra. The spectra must be centroided.

    Normalization is not done here: it needs the reporter intensities of all spectra of a run (see
    IsobaricNormalizer).

    @htmlinclude OpenMS_IsobaricSpectrumQuantifier.parameters

    @ingroup Quantitation
  */
  class OPENMS_DLLAPI IsobaricSpectrumQuantifier :
    public DefaultParamHandler
  {
public:
    /// What became of an MS2 spectrum
    enum class Status
    {
      QUANTIFIED,             ///< the reporter intensities are set (all zero if no reporter ion was found)
      NOT_MS2,                ///< the index is not that of an MS2 spectrum of the experiment
      NO_MS3,                 ///< the experiment has MS3 spectra, but this MS2 spectrum has no MS3 product spectrum
      SCAN_WINDOW_INCOMPLETE  ///< the scan window of the quantification spectrum does not reach all reporter ions
    };

    /// The quantification of one MS2 spectrum
    struct OPENMS_DLLAPI Result
    {
      Status status = Status::NOT_MS2;
      Size id_index = 0;               ///< the MS2 spectrum, as passed
      int quant_index = -1;            ///< the spectrum the reporter ions were read from (the MS2 or its MS3 spectrum); -1: none
      std::vector<double> intensities; ///< per channel, in the order of IsobaricQuantitationMethod::getChannelInformation(), isotope-corrected (with @p isotope_correction), channels below @p min_reporter_intensity zero; empty unless QUANTIFIED
      std::vector<double> uncorrected_intensities; ///< per channel: the extracted reporter intensities, before isotope correction and @p min_reporter_intensity; empty unless QUANTIFIED
      std::vector<double> noise;          ///< per channel: the noise amplitude N at the reporter m/z; empty if the spectrum has no S/N (see the class description)
      std::vector<double> baseline;       ///< per channel: the baseline B at the reporter m/z (NaN if the spectrum has no baseline array); empty if the spectrum has no S/N
      std::vector<double> uncorrected_sn; ///< per channel: the S/N of the uncorrected intensities; empty if the spectrum has no S/N
      std::vector<double> sn;             ///< per channel: the S/N, isotope-corrected like @p intensities (by its own NNLS: not proportional to them), zero for channels below @p min_reporter_intensity; empty if the spectrum has no S/N
      double quant_purity = -1.0;      ///< precursor purity of the quantification spectrum; -1: unknown (e.g. no survey scan); 0: no precursor signal in the isolation window (only interference, or no signal at all)
      double id_purity = -1.0;         ///< MS1 precursor purity of the MS2 spectrum; -1, 0: as for @p quant_purity (for SPS-MS3: only with @p calculate_id_purity)
    };

    /// Counts and reporter ion statistics of one or more calls of quantify() or quantifyPairs()
    struct OPENMS_DLLAPI Summary
    {
      bool has_ms3 = false;          ///< whether the (last) experiment has MS3 spectra
      Size quantified = 0;           ///< spectra with Status::QUANTIFIED
      Size not_ms2 = 0;              ///< spectra with Status::NOT_MS2
      Size no_ms3 = 0;               ///< spectra with Status::NO_MS3
      Size scan_window_incomplete = 0; ///< spectra with Status::SCAN_WINDOW_INCOMPLETE
      Size with_sn = 0;              ///< spectra with Status::QUANTIFIED that have S/N values
      /// @name Why spectra with Status::QUANTIFIED have no S/N (one reason each; they add up to quantified - with_sn)
      /// @{
      Size sn_no_noise_data = 0;      ///< no usable noise arrays (missing, of different lengths, or not finite)
      Size sn_outside_noise_grid = 0; ///< a reporter ion outside the m/z range of the sampled noise
      Size sn_nonpositive_noise = 0;  ///< a noise of zero (or less) at a reporter ion
      Size sn_no_baseline = 0;        ///< no usable baseline array, with @p sn_subtract_baseline
      /// @}
      /// per channel: the m/z deviation of the observed reporter ion from its theoretical m/z for each spectrum
      /// passed (NaN: none found or not quantified), and how often more than one peak was within @p reporter_mass_shift
      std::vector<ChannelQC> channel_qc;
    };

    /**
      @brief Constructor for the quantitation method @p method.

      @p method must outlive this object. Its correction matrix is read by the first quantify() after the
      construction or after setParameters(): set the parameters of @p method before.
    */
    explicit IsobaricSpectrumQuantifier(const IsobaricQuantitationMethod& method);

    /// Copy constructor
    IsobaricSpectrumQuantifier(const IsobaricSpectrumQuantifier& other) = default;

    /// Assignment operator
    IsobaricSpectrumQuantifier& operator=(const IsobaricSpectrumQuantifier& other) = default;

    /// Destructor
    ~IsobaricSpectrumQuantifier() override = default;

    /// The quantitation method
    const IsobaricQuantitationMethod& getMethod() const;

    /**
      @brief Quantifies the MS2 spectra @p ms2_indices of @p exp.

      The spectra are quantified in parallel (OpenMP). Nothing is logged per spectrum: the status of each
      result says what became of it, @p summary (if given) counts them and collects the reporter ion
      statistics (see printStats()). Counts are added to those already in @p summary; its channel statistics
      are replaced.

      @param[in] exp the experiment, with its MS1 and MS3 spectra (centroided)
      @param[in] ms2_indices the indices of the MS2 spectra in @p exp to quantify
      @param[out] summary optional: counts and reporter ion statistics
      @return one result per index of @p ms2_indices, in the same order

      @throws Exception::InvalidParameter (or Exception::InvalidValue) if the correction matrix of the quantitation
      method cannot be parsed (only with @p isotope_correction)
      @throws Exception::InvalidParameter if reporter_mass_shift is too large for the channels of the quantitation
      method as it is now (see IsobaricChannelExtractor::checkReporterMassShift())
    */
    std::vector<Result> quantify(const MSExperiment& exp, const std::vector<Size>& ms2_indices, Summary* summary = nullptr);

    /**
      @brief Quantifies MS2 spectra of @p exp from the given quantification spectra.

      As quantify(), but the caller chooses the quantification spectrum of each MS2 spectrum: each pair is
      (MS2 spectrum, quantification spectrum), where the quantification spectrum is the MS2 spectrum itself or one
      of its MS3 product spectra (whose precursor spectrum, MSExperiment::getPrecursorSpectrum(), is the MS2
      spectrum). The precursor purities are those of SPS-MS3 for a pair with an MS3 spectrum. An MS2 spectrum may
      occur in more than one pair, e.g. to quantify each of its MS3 spectra. The status of a result is never NO_MS3.

      @param[in] exp the experiment, with its MS1 and MS3 spectra (centroided)
      @param[in] spectrum_pairs the indices in @p exp of the MS2 spectra and of their quantification spectra
      @param[out] summary optional: counts and reporter ion statistics
      @return one result per pair of @p spectrum_pairs, in the same order

      @throws Exception::InvalidValue if the quantification spectrum of an MS2 spectrum is neither that spectrum
      nor one of its MS3 product spectra
      @throws Exception::InvalidParameter (or Exception::InvalidValue) if the correction matrix of the quantitation
      method cannot be parsed (only with @p isotope_correction)
      @throws Exception::InvalidParameter if reporter_mass_shift is too large for the channels of the quantitation
      method as it is now (see IsobaricChannelExtractor::checkReporterMassShift())
    */
    std::vector<Result> quantifyPairs(const MSExperiment& exp, const std::vector<std::pair<Size, Size>>& spectrum_pairs,
                                      Summary* summary = nullptr);

    /// Quantifies every MS2 spectrum of @p exp (see quantify())
    std::vector<Result> quantifyAll(const MSExperiment& exp, Summary* summary = nullptr);

    /// Logs the reporter ion statistics of @p summary (median m/z deviation per channel and ambiguous reporter ions)
    void printStats(const Summary& summary) const;

    /// Whether @p exp has MS3 spectra (and is thus quantified from them)
    static bool hasMS3(const MSExperiment& exp);

    /**
      @brief Interpolates the noise sampled by the instrument (see the class description) at the m/z values @p mzs.

      @param[in] spec the spectrum with the meta values "sampled noise m/z array" and "sampled noise intensity array"
                 (and optionally "sampled noise baseline array")
      @param[in] mzs the m/z values to interpolate at
      @param[out] noise per m/z: the noise amplitude, linearly interpolated (NaN outside the sampled grid and for a non-finite m/z)
      @param[out] baseline per m/z: the baseline, linearly interpolated (NaN outside the sampled grid, for a non-finite m/z or without baseline array)
      @return false (and empty @p noise and @p baseline) if the spectrum has no usable noise arrays: missing, empty,
              of different lengths or with non-finite values
    */
    static bool interpolateSampledNoise(const MSSpectrum& spec, const std::vector<double>& mzs,
                                        std::vector<double>& noise, std::vector<double>& baseline);

protected:
    /// @throws Exception::InvalidParameter if reporter_mass_shift is too large for TMT 10-plex and 11-plex, or for TMT 6-plex
    /// with 'reporter_resolution' "resolved" (see IsobaricChannelExtractor::checkReporterMassShift())
    void updateMembers_() override;

private:
    /// For each spectrum of @p exp: the index of its first usable MS3 product spectrum (see the class description); -1: none
    std::vector<int> ms3Spectra_(const MSExperiment& exp) const;

    /// Quantifies the results whose status is QUANTIFIED, from their quant_index (the others are left as they are)
    void quantify_(const MSExperiment& exp, std::vector<Result>& results, Summary* summary);

    /// Precursor purities (quantification and identification) of an MS2 spectrum; -1: unknown
    std::pair<double, double> purities_(int quant_index, int id_index, int ms1_index, const MSExperiment& exp, bool has_ms3) const;

    const IsobaricQuantitationMethod* method_;
    IsobaricChannelExtractor extractor_;
    Matrix<double> correction_matrix_; ///< parsed by quantify(); empty until then
    bool isotope_correction_ = true;
    bool calculate_id_purity_ = false;
    bool calculate_ms3_purity_ = true;
    bool purity_interpolation_ = true;
    bool sn_subtract_baseline_ = true;
    double reporter_mass_shift_ = 0.002;
    double min_reporter_intensity_ = 0.0;
    double precursor_isotope_deviation_ = 10.0;
  };
} // namespace OpenMS
