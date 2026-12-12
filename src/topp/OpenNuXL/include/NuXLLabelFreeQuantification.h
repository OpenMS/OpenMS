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

    Every hit of an identification that was mapped to a feature gets the feature's intensity as "lfq_intensity" (the
    summed areas of its isotope traces). Identifications outside their precursor's feature (or of a precursor without
    one) get none. Only the targets of the top hits are quantified. The intensities are neither normalized nor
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

    /// The quantified identifications: "spectrum_reference" (the native ID of the spectrum) -> intensity
    using Quantifications = std::unordered_map<std::string, double>;

    /// meta value of the intensity
    static constexpr const char* INTENSITY = "lfq_intensity";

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

      @throws Exception::ElementNotFound if the adduct is not in @p adduct_formulas
      @throws Exception::InvalidValue if the sequence has no place left for the adduct
    */
    static AASequence precursorSequence(const PeptideHit& hit, const AdductFormulas& adduct_formulas);

    /**
      @brief Quantifies the precursors of the top hits of @p peptide_ids (targets only) in the MS1 spectra @p ms1.

      @param[in] peptide_ids the identifications (with RT, the hits sorted, "spectrum_reference" annotated)
      @param[in] proteins the protein identifications of @p peptide_ids
      @param[in] ms1 the MS1 spectra of the run (consumed)
      @param[in] adduct_formulas the sum formulas of the adducts of the hits
      @param[in] settings the options
      @param[out] features if not null, the features (with their identifications)
      @return the identifications mapped to a feature, by spectrum reference
    */
    static Quantifications quantify(const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& proteins,
                                    MSExperiment&& ms1, const AdductFormulas& adduct_formulas, const Settings& settings,
                                    FeatureMap* features = nullptr);

    /**
      @brief Annotates the intensity of its spectrum ("spectrum_reference") to every hit of each identification.

      @return the number of identifications annotated
    */
    static Size annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications);
  };
} // namespace OpenMS
