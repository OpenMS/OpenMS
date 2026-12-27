// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Satyam Yadav, Justin Sing $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <string>
#include <vector>
#include <array>
#include <string_view>

namespace OpenMS {
  namespace ML {

    // --- Shared PeptDeep Architecture Constants ---
    constexpr int64_t PEPTDEEP_MOD_ELEMENTS = 109;

    /// @brief AlphaPeptDeep's exact 109-element array for modification tensor mapping.
    /// Elements missing from this list are binned into the final "Other" channel ("?").
    /// Heavy isotopes (2H, 13C, 15N, 18O) map strictly to their dedicated channels.
    inline constexpr std::array<std::string_view, 109> ALPHAPEPTDEEP_MOD_ELEMENTS = {
    "C", "H", "N", "O", "P", "S", "B", "F", "I", "K", "U", "V", "W", "X", "Y",
    "Ac", "Ag", "Al", "Am", "Ar", "As", "At", "Au", "Ba", "Be", "Bi", "Bk",
    "Br", "Ca", "Cd", "Ce", "Cf", "Cl", "Cm", "Co", "Cr", "Cs", "Cu", "Dy",
    "Er", "Es", "Eu", "Fe", "Fm", "Fr", "Ga", "Gd", "Ge", "He", "Hf", "Hg",
    "Ho", "In", "Ir", "Kr", "La", "Li", "Lr", "Lu", "Md", "Mg", "Mn", "Mo",
    "Na", "Nb", "Nd", "Ne", "Ni", "No", "Np", "Os", "Pa", "Pb", "Pd", "Pm",
    "Po", "Pr", "Pt", "Pu", "Ra", "Rb", "Re", "Rh", "Rn", "Ru", "Sb", "Sc",
    "Se", "Si", "Sm", "Sn", "Sr", "Ta", "Tb", "Tc", "Te", "Th", "Ti", "Tl",
    "Tm", "Xe", "Yb", "Zn", "Zr", "2H", "13C", "15N", "18O", "?"
    };

    /**
     * @brief Width of the instrument one-hot in AlphaPeptDeep's MS2 model.
     *
     * Mirrors @p max_instrument_num in peptdeep's model_const.yaml. Valid instrument indices are
     * [0, PEPTDEEP_MAX_INSTRUMENT_NUM): the MS2 graph feeds the index through a OneHot of this
     * width, so the bound is a property of the trained weights rather than a choice. Out of range
     * is not an error to ONNX -- its OneHot answers with an all-off row, which silently drops the
     * instrument from the prediction -- so it has to be rejected here instead.
     * tools/scripts/export_peptdeep_models_to_onnx.py checks an exported graph against this.
     */
    constexpr int64_t PEPTDEEP_MAX_INSTRUMENT_NUM = 8;

    /// @brief Index peptdeep gives an instrument it does not recognise (featurize.py: max_instrument_num - 1).
    constexpr int64_t PEPTDEEP_UNKNOWN_INSTRUMENT_INDEX = PEPTDEEP_MAX_INSTRUMENT_NUM - 1;

    /**
     * @brief AlphaPeptDeep's instrument names, in the order that *is* their encoding.
     *
     * From model_const.yaml, whose own comment reads "We MUST keep the order of these instruments
     * for models": position is the index the models were trained against, so entries may only be
     * appended, never reordered or removed. The slots between the last name and
     * PEPTDEEP_UNKNOWN_INSTRUMENT_INDEX are the room peptdeep has left for new instruments.
     */
    inline constexpr std::array<std::string_view, 5> ALPHAPEPTDEEP_INSTRUMENTS = {
      "QE", "Lumos", "timsTOF", "SciexTOF", "ThermoTOF"
    };

    /// @brief A modification whose neutral loss the PeptDeep MS2 model predicts in its modloss channels
    struct PeptDeepModLoss
    {
      std::string_view unimod_accession; ///< e.g. "UniMod:21" (Phospho)
      char residue;                      ///< the modified residue (one-letter code)
      std::string_view loss_formula;     ///< the neutral loss (EmpiricalFormula notation)
      double importance;                 ///< which loss a fragment with several such modifications gets: the most important one's
    };

    /**
     * @brief The modification neutral losses of peptdeep's modloss channels (b_modloss, y_modloss)
     *
     * The entries of alphabase's modification.tsv with a non-zero loss whose @p modloss_importance reaches peptdeep's
     * default @p modloss_importance_level (1.0): alphabase gives every other fragment a loss of 0, so peptdeep
     * emits no modloss fragment for it (the model's modloss outputs for e.g. oxidised methionine, importance 0.5, are
     * discarded). A fragment's loss is that of the most important of these modifications it contains.
     */
    inline constexpr std::array<PeptDeepModLoss, 2> ALPHAPEPTDEEP_MOD_LOSSES = {{
      {"UniMod:21", 'S', "H3PO4", 1e8}, // Phospho@S
      {"UniMod:21", 'T', "H3PO4", 1e7}  // Phospho@T
    }};

    /// @brief An instrument name and the instrument class of ALPHAPEPTDEEP_INSTRUMENTS whose model encoding it uses
    struct PeptDeepInstrumentAlias
    {
      std::string_view alias;      ///< as written in peptdeep's settings; matched by normalizeInstrumentName()
      std::string_view instrument; ///< one of ALPHAPEPTDEEP_INSTRUMENTS
    };

    /**
     * @brief Instrument names that are predicted as one of the classes in ALPHAPEPTDEEP_INSTRUMENTS
     *
     * The first block is peptdeep's own @p instrument_group (peptdeep/constants/default_settings.yaml),
     * which peptdeep applies before it encodes an instrument -- e.g. an Astral is predicted as a Lumos
     * and an Exploris as a QE. The second block spells out the same instruments the way vendors and
     * mzML files name them; it maps onto the same classes and adds no new decision.
     */
    inline constexpr std::array<PeptDeepInstrumentAlias, 26> ALPHAPEPTDEEP_INSTRUMENT_ALIASES = {{
      // peptdeep's instrument_group
      {"Astral", "Lumos"}, {"Fusion", "Lumos"}, {"Eclipse", "Lumos"}, {"Velos", "Lumos"}, {"Elite", "Lumos"},
      {"OrbitrapTribrid", "Lumos"}, {"ThermoTribrid", "Lumos"},
      {"QE+", "QE"}, {"QEHF", "QE"}, {"QEHFX", "QE"}, {"Exploris", "QE"}, {"Exploris480", "QE"},
      // the same instruments spelled out (matched without spaces, '-' and '_', and without a leading "Orbitrap")
      {"FusionLumos", "Lumos"}, {"Ascend", "Lumos"},
      {"QExactive", "QE"}, {"QExactivePlus", "QE"}, {"QExactive+", "QE"}, {"QExactiveHF", "QE"},
      {"QExactiveHFX", "QE"}, {"Exploris240", "QE"}, {"Exploris120", "QE"},
      {"timsTOFPro", "timsTOF"}, {"timsTOFPro2", "timsTOF"}, {"timsTOFSCP", "timsTOF"}, {"timsTOFHT", "timsTOF"},
      {"timsTOFUltra", "timsTOF"}
    }};

    /**
     * @brief The form in which instrument names are compared: upper case, without spaces, '-' and '_',
     *        and without a leading "ORBITRAP" (so that "Orbitrap Exploris 480" is "EXPLORIS480")
     */
    inline std::string normalizeInstrumentName(std::string_view name)
    {
      std::string normalized;
      normalized.reserve(name.size());
      for (const char c : name)
      {
        if (c == ' ' || c == '-' || c == '_' || c == '\t') { continue; }
        normalized.push_back((c >= 'a' && c <= 'z') ? static_cast<char>(c - ('a' - 'A')) : c);
      }
      constexpr std::string_view orbitrap = "ORBITRAP";
      if (normalized.size() > orbitrap.size() && normalized.compare(0, orbitrap.size(), orbitrap) == 0)
      {
        normalized.erase(0, orbitrap.size());
      }
      return normalized;
    }

    /**
     * @brief The instrument class of ALPHAPEPTDEEP_INSTRUMENTS that PeptDeep predicts @p name as
     *
     * @p name is either one of ALPHAPEPTDEEP_INSTRUMENTS or one of ALPHAPEPTDEEP_INSTRUMENT_ALIASES,
     * compared in normalizeInstrumentName() form (so case, spaces, '-', '_' and a leading "Orbitrap" do
     * not matter).
     *
     * @param[in] name Instrument name, e.g. "QE", "Lumos", "Orbitrap Astral" or "Q Exactive HF".
     * @return The class, e.g. "Lumos" for "Orbitrap Astral".
     * @throws Exception::IllegalArgument for a name that is neither; the message lists the classes. An
     *         unknown name is not quietly given peptdeep's catch-all slot (PEPTDEEP_UNKNOWN_INSTRUMENT_INDEX):
     *         a misspelt or unlisted instrument would otherwise be predicted without its instrument.
     */
    inline std::string_view resolveInstrument(std::string_view name)
    {
      const std::string normalized = normalizeInstrumentName(name);
      for (const std::string_view candidate : ALPHAPEPTDEEP_INSTRUMENTS)
      {
        if (normalizeInstrumentName(candidate) == normalized) { return candidate; }
      }
      for (const PeptDeepInstrumentAlias& alias : ALPHAPEPTDEEP_INSTRUMENT_ALIASES)
      {
        if (normalizeInstrumentName(alias.alias) == normalized) { return alias.instrument; }
      }

      std::string known;
      for (const std::string_view candidate : ALPHAPEPTDEEP_INSTRUMENTS)
      {
        known += (known.empty() ? "" : ", ") + std::string(candidate);
      }
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Unknown PeptDeep instrument '" + std::string(name) + "'. Use one of the instrument classes the models "
        "were trained on (" + known + ") or a known alias of one (e.g. 'Astral' or 'Exploris 480'); for another "
        "instrument, pick the class closest to it (an Orbitrap: QE or Lumos, a TOF: SciexTOF or ThermoTOF).");
    }

    /**
     * @brief Instrument index (the model's encoding) for @p name, mirroring peptdeep's parse_instrument_indices()
     *
     * Resolves @p name with resolveInstrument(), as peptdeep resolves it through its instrument_group,
     * and returns the position of the class in ALPHAPEPTDEEP_INSTRUMENTS. Prefer this over writing index
     * literals: the order is peptdeep's, not ours.
     *
     * @param[in] name Instrument name, e.g. "QE", "timsTOF" or "Orbitrap Astral".
     * @return Index in [0, ALPHAPEPTDEEP_INSTRUMENTS.size()).
     * @throws Exception::IllegalArgument for an unknown name (see resolveInstrument()).
     */
    inline int64_t instrumentIndex(std::string_view name)
    {
      const std::string_view instrument = resolveInstrument(name);
      for (Size i = 0; i < ALPHAPEPTDEEP_INSTRUMENTS.size(); ++i)
      {
        if (ALPHAPEPTDEEP_INSTRUMENTS[i] == instrument) { return static_cast<int64_t>(i); }
      }
      return PEPTDEEP_UNKNOWN_INSTRUMENT_INDEX; // unreachable: every alias names a listed class
    }

    /**
     * @brief Validates instrument indices for PeptDeep MS2 inference.
     *
     * @param[in] instrument_indices One index per peptide.
     * @throws Exception::IllegalArgument if an index is outside the one-hot the model encodes.
     */
    inline void validateInstrumentIndices(const std::vector<int64_t>& instrument_indices)
    {
      for (int64_t index : instrument_indices)
      {
        if (index < 0 || index >= PEPTDEEP_MAX_INSTRUMENT_NUM)
        {
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "Instrument index " + std::to_string(index) + " is outside the range [0, "
            + std::to_string(PEPTDEEP_MAX_INSTRUMENT_NUM) + ") that the MS2 model encodes. Derive "
            "indices from ML::instrumentIndex() rather than passing literals.");
        }
      }
    }

    /**
     * @brief Maps amino acid characters to 1-based token indices for PeptDeep models.
     *
     * Converts uppercase and lowercase letters A-Z to indices 1-26 using canonical
     * ord-offset encoding. Non-alphabetic characters map to 0, which serves as the
     * padding and unknown token in PeptDeep ONNX input tensors.
     *
     * @param[in] aa Amino acid character (case-insensitive)
     * @return Token index: 1-26 for A-Z/a-z, 0 for padding/unknown
     */
    inline OpenMS::Int64 getAAIndex(char aa) {
      if (aa >= 'A' && aa <= 'Z') return aa - 'A' + 1;
      if (aa >= 'a' && aa <= 'z') return aa - 'a' + 1;
      return 0; // 0 serves as the padding and unknown token
    }

    /**
     * @brief Validates a peptide sequence for PeptDeep inference.
     * Complex character validation and modification parsing is handled downstream by AASequence.
     * @param[in] peptide The raw peptide string to validate.
     */
    inline void validatePeptide(const std::string& peptide) {
        if (peptide.empty()) {
            throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Peptide sequence cannot be empty.");
        }
    }

  }
}