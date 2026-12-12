// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <map>
#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMS
{
  class FeatureMap;
  class MSExperiment;
  class PeptideHit;
  class ProteinIdentification;

  /**
    @brief Label-free (MS1) quantification of the precursors identified by OpenNuXL (the 'lfq:' options).

    The precursor ions of the identified spectra are quantified in the MS1 spectra of the run by
    FeatureFinderIdentificationAlgorithm: one feature per precursor ion (sequence with its modifications and its
    nucleic acid adduct, and charge), found around the retention times of its identifications. FeatureFinderIdentification
    takes a precursor's m/z and isotope distribution from its sequence, so a cross-link's adduct (the hit's "NuXL:NA",
    whose sum formula the search knows) becomes a modification of the sequence first (precursorSequence()): named by the
    sum formula, so that adducts of the same elemental composition (e.g. U-H2O and C-NH3) are one precursor.

    The hits of an identification that was mapped to a feature get the feature's intensity as "lfq_intensity" (the
    summed areas of its isotope traces), the precursor as "lfq_precursor" and the feature's number in the run as
    "lfq_feature" (to count each feature once in a summary), if they are hits of the feature's precursor (the quantified top hit, or another
    localization of it); identifications outside their precursor's feature (or of a precursor without one) get none.
    Only the targets of the top hits are quantified. With FAIMS, a seed is quantified in the compensation voltage group
    of its spectrum (the identification's "FAIMS_CV"). The intensities are neither normalized nor
    summarized over runs, and there is no transfer of identifications between runs (match between runs): that needs
    all runs and is left to the downstream analysis.
  */
  struct NuXLLabelFreeQuantification
  {
    /// The options of the quantification (the parameters of FeatureFinderIdentificationAlgorithm they set)
    struct Settings
    {
      double mz_window = 10.0;        ///< extract:mz_window: m/z window of the chromatogram extraction (ppm if >= 1, else Th)
      double peak_width = 60.0;       ///< detect:peak_width: expected elution peak width in seconds
      double mapping_tolerance = 0.0; ///< detect:mapping_tolerance: RT tolerance for mapping identifications to features
      Size n_isotopes = 2;            ///< extract:n_isotopes: isotopes per precursor assay
    };

    /// A nucleic acid adduct ("NuXL:NA" of a hit, e.g. "U-H2O") -> its sum formula
    using AdductFormulas = std::map<std::string, EmpiricalFormula>;

    /// The quantification of an identification: its precursor (precursorKey()), its feature and the feature's intensity
    struct Quantification
    {
      std::string precursor;
      double intensity = 0.0;
      Size feature = 0; ///< the index of the feature in the run's features (the identifications of one feature share it)
    };

    /// The quantified identifications: "spectrum_reference" (the native ID of the spectrum) -> its quantification
    using Quantifications = std::unordered_map<std::string, Quantification>;

    /// meta value of the intensity
    static constexpr const char* INTENSITY = "lfq_intensity";

    /// meta value of the quantified precursor ion (precursorKey()): the same for the adducts of one sum formula (e.g.
    /// U-H2O and C-NH3); a precursor ion can have several features in a run (e.g. in two FAIMS CV groups, or isomers
    /// eluting apart)
    static constexpr const char* PRECURSOR = "lfq_precursor";

    /// meta value of the feature (its number in the run): hits with the same one share one measured intensity, so that a
    /// summary over hits counts each feature once (and each of a precursor's features)
    static constexpr const char* FEATURE = "lfq_feature";

    /// The prefix of the modifications of the adducts (followed by the sum formula)
    static constexpr const char* ADDUCT_MODIFICATION_PREFIX = "NuXL_adduct_";

    /**
      @brief The sequence of the precursor of @p hit: its sequence with its adduct ("NuXL:NA") as a modification.

      A localized cross-link carries its adduct as the modification "NuXL:<adduct>" of the cross-linked residue: that is
      taken off first (the residue keeps a modification of its own that the adduct was folded with), so that all hits of
      a precursor have the same sequence, wherever they localize it. The adduct's sum formula (from @p adduct_formulas)
      then becomes a modification of the C-terminus, or else (if the C-terminus is modified already) of the N-terminus,
      or else of the first unmodified residue. Without an adduct (or one without a sum formula, e.g. "none") the hit's
      sequence (without a localized adduct). Empty if the result does not have the m/z the search computed for the hit
      ("CalcMass", if annotated): a localized adduct that is not a "NuXL:" modification (a mass delta) is not taken off.
      Also empty if the sequence has no place left for the adduct (both termini and every residue modified).

      @throws Exception::ElementNotFound if the adduct is not in @p adduct_formulas
    */
    static AASequence precursorSequence(const PeptideHit& hit, const AdductFormulas& adduct_formulas);

    /**
      @brief The precursor ion of @p hit: precursorSequence() and the charge ("<sequence>/<charge>"); empty if the hit's
      precursor cannot be modelled (an empty precursorSequence(), or an adduct not in @p adduct_formulas).
    */
    static std::string precursorKey(const PeptideHit& hit, const AdductFormulas& adduct_formulas);

    /**
      @brief Quantifies the precursors of the top hits of @p peptide_ids (targets only) in the MS1 spectra @p ms1.

      @param[in] peptide_ids the identifications (with RT, the hits sorted, "spectrum_reference" annotated)
      @param[in] proteins the protein identifications of @p peptide_ids
      @param[in] ms1 the MS1 spectra of the run (consumed)
      @param[in] adduct_formulas the sum formulas of the adducts of the hits
      @param[in] settings the options
      @param[out] features if not null, the features (with their identifications)
      @return the identifications mapped to a feature, by spectrum reference, with the precursor of the quantified hit and
      the feature (its index in @p features)
    */
    static Quantifications quantify(const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& proteins,
                                    MSExperiment&& ms1, const AdductFormulas& adduct_formulas, const Settings& settings,
                                    FeatureMap* features = nullptr);

    /**
      @brief Annotates the intensity of its spectrum ("spectrum_reference"), the quantified precursor (PRECURSOR) and the
      feature (FEATURE) to the hits of each identification whose precursor (precursorKey()) is the quantified one; removes
      them from the others (e.g. after the hits were re-ranked).

      @return the number of identifications with an annotated hit
    */
    static Size annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications, const AdductFormulas& adduct_formulas);
  };
} // namespace OpenMS
