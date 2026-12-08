// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

/**
  Peptidoform hypotheses and site-determining ions of the inference of peptidoforms (IPF, Rosenberger et al. 2017).

  Unlike the OpenSWATH IPF library (OpenSwathAssayGenerator), nothing here is stored in the library: the hypotheses and
  their ions are computed from a modified sequence at analysis time, once per isomer class.
*/
namespace OpenMS::OpenDIA::IPF
{
  /// Settings of the hypothesis and ion enumeration.
  struct PeptidoformOptions
  {
    /// Modifications whose site is inferred, as "Name (RESIDUES)", e.g. "Phospho (STY)".
    std::vector<std::string> modifications{"Phospho (STY)"};
    /// Classes with more hypotheses (decoy placements included) are not inferred. At most 64 (one support mask).
    std::size_t max_alternatives = 64;
    /// Also generate each b/y ion that holds at least one inferable modification with a neutral loss, minus that loss
    /// (the modification's first UniMod neutral loss, e.g. H3PO4 for Phospho on S and T).
    bool neutral_losses = true;
    /// Residues that get decoy placements of every inferable modification (false localization check), e.g. "A".
    std::string decoy_residues;
    double min_mz = 150.0, max_mz = 2000.0;  ///< Ion m/z range.
    /// Ions closer than this (ppm) are one ion: extraction could not tell them apart.
    double merge_ppm = 10.0;
  };

  /// One placement of the inferable modifications.
  struct Hypothesis
  {
    /// Modified sequence in OpenMS UniMod notation. For a decoy placement this is a label only (it may not parse).
    std::string sequence;
    std::vector<std::uint16_t> sites;   ///< Residue positions (0-based, ascending) that carry an inferable modification.
    bool decoy = false;                 ///< At least one placement on a decoy residue.
  };

  /// A site-determining ion: produced by some but not all hypotheses.
  struct SiteIon
  {
    double mz = 0.0;
    std::uint64_t support = 0;  ///< Bit h set if hypothesis h produces an ion within merge_ppm.
    char type = 'y';            ///< Of the lowest-m/z member ion ('b' or 'y').
    std::uint16_t ordinal = 0;
    std::int8_t charge = 1;
    bool loss = false;
  };

  /// The isomer class of a modified precursor, its hypotheses and its site-determining ions.
  struct IsomerClass
  {
    std::string key;                       ///< Base sequence (inferable modifications removed), their counts and the charge.
    std::vector<Hypothesis> hypotheses;    ///< Empty above the placement cap. A class that is not inferable can still have hypotheses (e.g. one).
    std::vector<SiteIon> ions;             ///< Sorted by m/z.
    std::size_t library_hypothesis = SIZE_MAX;  ///< Hypothesis of the input sequence.
    /// True if the class has at least two hypotheses, at most max_alternatives, and at least one site-determining ion.
    bool inferable = false;
    std::size_t placements = 0;            ///< Number of placements; max_alternatives + 1 means "more than the cap".
  };

  /**
    @brief Builds isomer classes. The modification rules are resolved once (ModificationsDB).
    @throws Exception::InvalidValue for an unknown modification name or residue.
  */
  class PeptidoformEnumerator
  {
  public:
    explicit PeptidoformEnumerator(PeptidoformOptions options);

    /**
      @brief The isomer class of @p modified_sequence at @p charge.

      Inferable modifications of the sequence are removed and placed again on every combination of allowed residues
      (their rule residues and the decoy residues, not N/C-terminal, not on a residue with another modification).
      Other modifications stay. b and y ions of ordinals 1..n-1 at charges 1..max(1, min(2, charge - 1)), plus the
      neutral-loss ions, in [min_mz, max_mz]. Ions within merge_ppm of each other are merged (support OR-ed); ions
      that all or no hypotheses produce are dropped.

      A sequence without an inferable modification gives a class with one hypothesis and inferable = false.
      @throws Exception::ParseError if the sequence cannot be parsed.
    */
    IsomerClass build(const std::string& modified_sequence, int charge) const;

    /**
      @brief Null ions of a target window: every ion m/z of the isomer class of @p null_sequence (all its hypotheses,
      shared ions included; only its own placement if the class is too large) that is not within merge_ppm of any ion
      of any hypothesis of @p target_sequence or of @p exclude_mz (e.g. the detection fragments). Sorted, distinct.
    */
    std::vector<double> nullIons(const std::string& null_sequence, const std::string& target_sequence, int charge,
                                 const std::vector<double>& exclude_mz) const;

    /**
      @brief The null ions of a class, the same in every run: nullIons() of the pseudo-reversed first non-decoy hypothesis
      (residues reversed except the C-terminal one, modifications kept on their residues; also the N-terminal residue
      is kept when the full reversal does not parse, e.g. UniMod:28 on Q), evenly thinned in m/z to at
      most max(8, number of site-determining ions). The exclusion covers every placement of the class, decoy placements
      included. A decoy label is never parsed.
      @return Empty for a class without a non-decoy hypothesis.
    */
    std::vector<double> classNullIons(const IsomerClass& target, int charge) const;

    const PeptidoformOptions& options() const { return options_; }

  private:
    /// One inferable modification (one UniMod ID) with its allowed residues.
    struct Group
    {
      int unimod = 0;              ///< UniMod record ID.
      double delta = 0.0;          ///< Monoisotopic mass difference.
      std::string tag;             ///< "(UniMod:21)".
      std::string residues;        ///< Allowed (real) residues.
      std::vector<double> loss;    ///< Neutral loss mass per allowed residue (0 = none).
      double decoy_loss = 0.0;     ///< Loss for decoy placements (largest rule loss).
      double lossOf(char residue) const;
    };
    struct Enumeration;            ///< Base sequence, placements and all ions of one class (internal).
    Enumeration enumerate_(const std::string& modified_sequence, int charge, bool all_placements_if_too_many) const;
    PeptidoformOptions options_;
    std::vector<Group> groups_;
  };
}
