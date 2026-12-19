// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMS
{
  class MSExperiment;

  /**
    @brief Isobaric (TMT, iTRAQ) quantification of the spectra searched by OpenNuXL (the 'isobaric:' options).

    The reporter ion intensities are read from each MS2 spectrum, or from its MS3 spectrum for SPS-MS3 data, by
    IsobaricSpectrumQuantifier, and annotated to every hit of the spectrum's identification as the meta values
    "isobaric_intensity_<channel>" (one per channel of the method, isotope corrected if asked for) and
    "isobaric_purity" (the precursor purity of the MS2 spectrum's isolation window; not annotated if unknown). For
    SPS-MS3 data, "isobaric_quant_spectrum" is the native ID of the MS3 spectrum. Spectra that could not be quantified
    (no MS3 spectrum, a scan window that does not reach all reporter ions) get none of them.

    If the quantification spectrum carries the noise sampled by the instrument (Thermo Orbitrap: the spectrum meta values
    "sampled noise m/z array", "sampled noise intensity array" and "sampled noise baseline array", see
    IsobaricSpectrumQuantifier), the signal-to-noise ratio of each reporter ion is annotated too, as
    "isobaric_sn_<channel>" (isotope corrected like the intensities). A spectrum without usable noise data gets no
    "isobaric_sn_<channel>" at all: a missing noise measurement is never taken for an S/N of zero.

    The intensities are neither normalized nor filtered: that needs all spectra of a run (or of several runs) and is
    left to the downstream analysis.
  */
  struct NuXLIsobaricQuantification
  {
    /// The options of the quantification
    struct Settings
    {
      std::string type = "none";           ///< the canonical name of the method (IsobaricQuantitationMethod::methodTypeName()); "none": no quantification
      bool isotope_correction = true;      ///< correct the intensities for isotope impurities (with correction_matrix)
      /// the isotope correction matrix, one row per channel in the method's format (e.g. TMT: "<-2>/<-1>/<+1>/<+2>" in
      /// percent, as on the reagent lot's data sheet; TMT 32/35-plex: the rows of the non-deuterated channels in their
      /// 8-column format, the deuterated ones keeping the method's default, or the rows of all channels in the 14-column
      /// format); empty: the method's default
      StringList correction_matrix;
      /// TMT 6-plex only: the method's 'reporter_resolution', "nominal" (the -1/+1 impurities of correction_matrix add
      /// to the next channels) or "resolved" (they land on the unmeasured C/N partners: they reduce a label's own
      /// channel but add to no other channel)
      std::string reporter_resolution = "nominal";
      double reporter_mass_shift = 0.002;  ///< maximal m/z deviation of a reporter ion from its theoretical m/z, in Th
      double min_reporter_intensity = 0.0; ///< reporter ions below this intensity are ignored
      bool sn_subtract_baseline = true;    ///< S/N of a reporter ion: (I - B) / N with the sampled baseline B (false: I / N)
    };

    /// The quantification of one MS2 spectrum
    struct SpectrumQuantification
    {
      std::vector<double> intensities; ///< per channel, in the order of channelNames()
      double purity = -1.0;            ///< precursor purity of the MS2 spectrum; -1: unknown
      std::string quant_spectrum;      ///< native ID of the MS3 spectrum the reporter ions were read from (SPS-MS3); empty for MS2
      std::vector<double> sn;          ///< per channel, in the order of channelNames(): the signal-to-noise ratio; empty if the spectrum has no noise data
    };

    /// MS2 native ID -> its quantification
    using Quantifications = std::unordered_map<std::string, SpectrumQuantification>;

    /// meta value prefix of the reporter ion intensities (followed by the channel name)
    static constexpr const char* INTENSITY_PREFIX = "isobaric_intensity_";
    /// meta value of the precursor purity
    static constexpr const char* PURITY = "isobaric_purity";
    /// meta value of the native ID of the MS3 spectrum
    static constexpr const char* QUANT_SPECTRUM = "isobaric_quant_spectrum";
    /// meta value prefix of the reporter ion signal-to-noise ratios (followed by the channel name)
    static constexpr const char* SN_PREFIX = "isobaric_sn_";

    /// The valid values of the 'isobaric:type' option: "none" and the canonical names of all methods
    static StringList types();

    /// The channel names of method @p type, in the order of its channels (empty for "none")
    /// @throws Exception::InvalidParameter if @p type is not one of types()
    static std::vector<std::string> channelNames(const std::string& type);

    /**
      @brief Checks the type, the correction matrix and the extraction settings of @p settings (nothing for type
      "none"), as quantify() would.

      @throws Exception::InvalidParameter if the type is unknown, the correction matrix does not have the method's
              number of rows (see Settings::correction_matrix), reporter_resolution is not "nominal" for another type than TMT 6-plex, or reporter_mass_shift is
              too wide for the channels (more than 0.003 Th for TMT 10/11-plex and resolved TMT 6-plex);
              Exception::InvalidValue if a row of the matrix is malformed (columns, numbers)
    */
    static void checkSettings(const Settings& settings);

    /// The meta values annotated for method @p type, for the TSV export (empty for "none"): the intensity per channel,
    /// the purity, the MS3 spectrum and the S/N per channel (empty cells where a value is not annotated, e.g. the MS3
    /// spectrum of MS2 data, or the S/N of a spectrum without noise data)
    static StringList metaValueNames(const std::string& type);

    /**
      @brief Quantifies every MS2 spectrum of @p exp.

      @param[in] exp the experiment, with its MS1 (for the purity) and MS3 spectra (centroided); for the S/N with the
                 noise sampled by the instrument (see the class description)
      @param[in] settings the options; type must not be "none"
      @return the quantified spectra (status QUANTIFIED), by native ID of the MS2 spectrum. Logs how many have an S/N,
              and why the others have none.

      @throws Exception::InvalidParameter if the type is unknown or "none", the correction matrix does not have the
              method's number of rows (Exception::InvalidValue if a row is malformed), reporter_resolution is not "nominal" for
              another type than TMT 6-plex, or reporter_mass_shift is too wide for the channels (see checkSettings())
    */
    static Quantifications quantify(const MSExperiment& exp, const Settings& settings);

    /**
      @brief Puts the peaks of the MS2 and MS3 spectra of @p original back into @p searched, for the reporter ions.

      With 'pcrecalibration', the searched spectra are read from the recalibrated file, which holds the spectra of the
      original file: with corrected precursors, the MS2 peaks shifted by the global fragment error (the reporter ions
      included), possibly sorted by retention time, and with native IDs that the mzML writer renews to 'spectrum=N'
      (N: the index in the original file) if one of them has no '='. Each searched spectrum is paired with its
      original by native ID (or that index), checked by MS level and retention time. The spectra of @p searched keep
      their native IDs (those of the PSMs) and precursors (with their corrected isolation windows); their peaks and
      data arrays become those of their original in @p original, which is consumed. Precursor spectrum references
      (of an MS3 spectrum to its MS2 spectrum), which the writer does not renew, are translated to the searched IDs.

      @return false (and @p searched is left as it is) if a searched spectrum has no original (or not a unique one)
    */
    static bool useOriginalPeaks(MSExperiment& searched, MSExperiment&& original);

    /**
      @brief Annotates the quantification of its spectrum ("spectrum_reference") to every hit of each identification.

      @return the number of identifications annotated
    */
    static Size annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications,
                         const std::vector<std::string>& channel_names);
  };
} // namespace OpenMS
