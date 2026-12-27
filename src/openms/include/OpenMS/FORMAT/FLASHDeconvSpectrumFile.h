// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHelperClasses.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/config.h>
#include <iomanip>

namespace OpenMS
{
  /**
    @brief FLASHDeconv Spectrum level output *.tsv, *.msalign (for TopPIC) file formats
     @ingroup FileIO
**/

  class OPENMS_DLLAPI FLASHDeconvSpectrumFile
  {
  public:
    /**
            @brief write the header in the tsv output file (spectrum level)

            The columns are listed at writeDeconvolvedMasses().
            @param[out] os output stream to the output file
            @param[in] ms_level ms level of the spectrum
            @param[in] detail if set true, detailed information of the mass (e.g., peak list for the mass) is written
            @param[in] report_decoy if set true, decoy and qvalue information will be written.
            @param[in] write_abundance if set true (FLASHDeconv -quant), the MS1 header ends with the columns Abundance and AbundanceTraceCount.
       */
    static void writeDeconvolvedMassesHeader(std::ostream& os,
                                             uint ms_level,
                                             bool detail,
                                             bool report_decoy,
                                             bool write_abundance = false);
    /**
          @brief write the deconvolved masses in the output file (spectrum level)
          @param[in,out] dspec deconvolved spectrum to write (the row index of each mass is stored in its peak group)
          @param[out] os output stream to the output file
          @param[in] file_name name of the input spectrum file, written in the column FileName
          @param[in] avg averagine information to calculate monoisotopic and average mass difference within this function. In PeakGroup (peaks of DeconvolvedSpectrum) only monoisotopic mass is recorded. To write both monoisotopic and average masses, their mass difference should be calculated using this averagine information.
          @param[in] decoy_avg averagine for noise decoy
          @param[in] tol mass tolerance
          @param[in] write_detail if this is set, more detailed information on each mass will be written in the output file.
          @param[in] report_decoy if set true, decoy and qvalue information will be written.
          @param[in] noise_decoy_weight noise decoy weight of the spectrum's MS level: how often each noise decoy mass is written on average (deterministic)
          @param[in] abundances (FLASHDeconv -quant) per mass of @p dspec (by its position): the abundance and the number of raw mass traces it is
          summed over, appended to each MS1 row (nan and 0 for a decoy). Without it, the rows are written as before.

      The columns (see writeDeconvolvedMassesHeader()) are, for MS1:
        Index, FileName, ScanNum, FeatureIndex, [TargetDecoyType], RetentionTime, MassCountInSpec, AverageMass, MonoisotopicMass,
        SumIntensity, MinCharge, MaxCharge, PeakCount, IsotopeCosine, ChargeCosine, ChargeScore, MassSNR, ChargeSNR, AveragePPMError,
        RepresentativeCharge, RepresentativeMzStart, RepresentativeMzEnd, Qscore, Qscore2D, [Qvalue]

      For MS2 and higher, the columns PrecursorScanNum, PrecursorFeatureIndex, PrecursorMz, PrecursorPeakIntensity, PrecursorCharge,
      PrecursorSNR, PrecursorMonoisotopicMass, PrecursorQscore, PrecursorQscore2D, DeconvolvedPrecursorPeakMzWithinIsolationWindow,
      DeconvolvedPrecursorPeakIntensityWithinIsolationWindow, PrecursorMassIntensityWithinIsolationWindow, MassCountWithinIsolationWindow,
      MassesWithinIsolationWindow, MassIntensityRatiosWithinIsolationWindow, TotalPeakIntensityWithinIsolationWindow and
      [PrecursorQvalue, DecoyPrecursorMass, DecoyPrecursorWeight] follow PeakCount (and the peak columns of @p write_detail).

      With @p write_detail, PeakCount is followed by PeakMZs, PeakIntensities, PeakCharges, PeakMasses, PeakIsotopeIndices, PeakPPMErrors,
      NoisePeakMZs, NoisePeakIntensities, NoisePeakCharges, NoisePeakMasses, NoisePeakIsotopeIndices and NoisePeakPPMErrors, and the
      columns PerChargeIntensity and PerIsotopeIntensity are added after Qscore2D (and Qvalue).

      Columns in brackets are written only with @p report_decoy. With @p abundances, Abundance and AbundanceTraceCount end the MS1 rows.
    */
    static void writeDeconvolvedMasses(DeconvolvedSpectrum& dspec,
                                       std::ostream& os,
                                       const std::string& file_name,
                                       const FLASHHelperClasses::PrecalculatedAveragine& avg,
                                       const FLASHHelperClasses::PrecalculatedAveragine& decoy_avg,
                                       double tol,
                                       bool write_detail,
                                       bool report_decoy, double noise_decoy_weight,
                                       const std::vector<std::pair<double, Size>>* abundances = nullptr);

    /// writeDeconvolvedMasses for every spectrum of @p spectra whose MS level has a file in @p out_files (open in @p streams), in input order and
    /// with the same bytes; the spectra are formatted in parallel (with @p report_decoy, the noise-decoy carries are replayed serially up front; @p noise_decoy_weights by MS level - 1).
    /// @p abundances (FLASHDeconv -quant) is indexed by the position of a spectrum in @p spectra, then of the mass in it
    static void writeDeconvolvedMasses(std::vector<DeconvolvedSpectrum>& spectra, std::vector<std::ofstream>& streams, const std::vector<std::string>& out_files,
                                       const std::string& file_name, const FLASHHelperClasses::PrecalculatedAveragine& avg,
                                       const FLASHHelperClasses::PrecalculatedAveragine& decoy_avg, const std::vector<double>& tols, bool write_detail,
                                       bool report_decoy, const std::vector<double>& noise_decoy_weights,
                                       const std::vector<std::vector<std::pair<double, Size>>>* abundances = nullptr);

    /**
     *
     * @param[in] map
     * @param[in] deconvolved_spectra
     * @param[in] deconvolved_mzML_file
     * @param[in] annotated_mzML_file
     * @param[in] mzml_charge
     * @param[in] tols
     */
    static void writeMzML(const MSExperiment& map,
                          std::vector<DeconvolvedSpectrum>& deconvolved_spectra,
                          const std::string& deconvolved_mzML_file,
                          const std::string& annotated_mzML_file,
                          int mzml_charge, DoubleList tols);

    /// The deconvolved map writeMzML stores as the deconvolved mzML (the experimental settings of @p map and one spectrum per non-empty,
    /// non-decoy deconvolved spectrum with masses, in input order), built in memory, e.g. for FLASHTnT on a raw mzML.
    static void toDeconvolvedMap(const MSExperiment& map, std::vector<DeconvolvedSpectrum>& deconvolved_spectra, int mzml_charge,
                                 const DoubleList& tols, MSExperiment& deconvolved_map);

    /**
     * write isobaric quantification results
     * @param[out] os output stream
     * @param[in] deconvolved_spectra deconvolved spectra to write
     */
    static void writeIsobaricQuantification(std::ostream& os, std::vector<DeconvolvedSpectrum>& deconvolved_spectra);

    /// write topFD header
    static void writeTopFDHeader(std::ostream& os, const Param& param);

    /**
      @brief write the deconvolved masses TopFD output (*.msalign)
      @param[in] dspec deconvolved spectrum to write
      @param[out] os output stream to the output file
      @param[in] filename mzml file name
      @param[in] qval_threshold qvalue threshold to filter out high qvalue precursors.
      @param[in] min_ms_level min ms level of the dataset
    */
    static void writeTopFD(const DeconvolvedSpectrum& dspec, std::ostream& os, const std::string& filename,
                           double qval_threshold = 1.0,
                           uint min_ms_level = 1);

  private:

    /// number of minimum peak count in topFD msalign file
    static const int topFD_min_peak_count_ = 3;
    /// number of maximum peak count in topFD msalign file
    static const int topFD_max_peak_count_ = 500;
  };
}// namespace OpenMS
