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

#include <vector>

namespace OpenMS
{
  class IsobaricQuantitationMethod;
  class MSExperiment;

  /**
    @brief Quantifies the isobaric reporter ions of MS2 spectra, given by their index in an experiment.

    The class knows nothing of identifications: it quantifies the MS2 spectra it is given, e.g. those of
    identified spectra (as IsobaricWorkflow does) or all of them (as a search engine may do before it has
    identifications). For each MS2 spectrum it:

    - chooses the quantification spectrum by MS level alone: the first MS3 product spectrum of the MS2 spectrum
      if the experiment has any MS3 spectra (SPS-MS3), else the MS2 spectrum itself. Spectra are not filtered by
      activation method, since SPS-MS3 reporter scans are frequently labelled as CID rather than HCD;
    - checks that the scan window(s) of the quantification spectrum reach every reporter ion
      (IsobaricChannelExtractor::scanWindowCoversChannels());
    - computes the precursor purity from the MS1 survey scan (interpolated with the next MS1 scan with
      @p purity_interpolation; with FAIMS, from the MS1 scans of the same compensation voltage). For SPS-MS3, the
      purity of the SPS precursors in the MS2 spectrum is the quantification purity, and the MS1 purity of the
      MS2 precursor is computed only with @p calculate_id_purity;
    - extracts the reporter intensities (the non-zero peak closest to each reporter m/z within
      @p reporter_mass_shift, IsobaricChannelExtractor::extractSingleSpec()), corrects them for isotopic impurities
      by non-negative least squares with the correction matrix of the quantitation method (with
      @p isotope_correction) and sets channels below @p min_reporter_intensity to zero.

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
      std::vector<double> intensities; ///< per channel, in the order of IsobaricQuantitationMethod::getChannelInformation(); empty unless QUANTIFIED
      double quant_purity = -1.0;      ///< precursor purity of the quantification spectrum; -1: unknown
      double id_purity = -1.0;         ///< MS1 precursor purity of the MS2 spectrum; -1: unknown (for SPS-MS3: only with @p calculate_id_purity)
    };

    /// Counts and reporter ion statistics of one or more calls of quantify()
    struct OPENMS_DLLAPI Summary
    {
      bool has_ms3 = false;          ///< whether the (last) experiment has MS3 spectra
      Size quantified = 0;           ///< spectra with Status::QUANTIFIED
      Size not_ms2 = 0;              ///< spectra with Status::NOT_MS2
      Size no_ms3 = 0;               ///< spectra with Status::NO_MS3
      Size scan_window_incomplete = 0; ///< spectra with Status::SCAN_WINDOW_INCOMPLETE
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
    */
    std::vector<Result> quantify(const MSExperiment& exp, const std::vector<Size>& ms2_indices, Summary* summary = nullptr);

    /// Quantifies every MS2 spectrum of @p exp (see quantify())
    std::vector<Result> quantifyAll(const MSExperiment& exp, Summary* summary = nullptr);

    /// Logs the reporter ion statistics of @p summary (median m/z deviation per channel and ambiguous reporter ions)
    void printStats(const Summary& summary) const;

    /// Whether @p exp has MS3 spectra (and is thus quantified from them)
    static bool hasMS3(const MSExperiment& exp);

protected:
    /// @throws Exception::InvalidParameter if @p reporter_mass_shift is too large for TMT 10-plex and 11-plex
    void updateMembers_() override;

private:
    /// The index of the first MS3 spectrum of the MS2 spectrum @p ms2_index (-1: none), selected as by
    /// MSExperiment::getFirstProductSpectrum(), but without logging
    static int firstProductSpectrum_(int ms2_index, const MSExperiment& exp);

    /// Indices of the quantification spectrum and of the MS1 survey scan of the MS2 spectrum @p ms2_index (-1: none)
    static std::pair<int, int> spectrumIndices_(int ms2_index, const MSExperiment& exp, bool has_ms3, bool has_ms1);

    /// Precursor purities (quantification and identification) of an MS2 spectrum; -1: unknown
    std::pair<double, double> purities_(int quant_index, int id_index, int ms1_index, const MSExperiment& exp, bool has_ms3) const;

    const IsobaricQuantitationMethod* method_;
    IsobaricChannelExtractor extractor_;
    Matrix<double> correction_matrix_; ///< parsed by quantify(); empty until then
    bool isotope_correction_ = true;
    bool calculate_id_purity_ = false;
    bool purity_interpolation_ = true;
    double reporter_mass_shift_ = 0.002;
    double min_reporter_intensity_ = 0.0;
    double precursor_isotope_deviation_ = 10.0;
  };
} // namespace OpenMS
