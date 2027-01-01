// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer:  $
// $Authors: Raphael Förster $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/FragmentIndex.h>
#include "../../DATASTRUCTURES/RegularExpressionInternal.h"
#include <OpenMS/CHEMISTRY/AAIndex.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/DigestionEnzyme.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ModifiedPeptideGenerator.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/CHEMISTRY/SimpleTSGXLMS.h>

#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/Macros.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/FORMAT/FASTAFile.h>

#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/Peak1D.h>
#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/QC/QCBase.h>
#ifdef _OPENMP
  #include <omp.h>
#endif
#include <algorithm>
#include <fstream>
#include <unordered_set>
#include <bit>
#include <cmath>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <new>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <boost/sort/sort.hpp>
#ifdef OPENMS_WITH_IPS4O // thirdparty/ips4o (src/openms/CMakeLists.txt)
  #include <ips4o.hpp>
#endif
#if defined(__linux__)
  #include <cstdint>
  #include <type_traits>
  #include <sys/mman.h> // madvise (releasePagesInParallel, adviseHugePages)
  #include <unistd.h>
#endif
#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
  #include <intrin.h> // _mm_prefetch (queryPeaks)
#endif

using namespace std;



namespace OpenMS
{

  // Static member definitions
  std::array<double, 128> FragmentIndex::residue_mass_table_{};
  std::once_flag FragmentIndex::mass_table_once_flag_;
  FragmentIndex::IonOffsets FragmentIndex::ion_offsets_{};

  namespace
  {
    // Characters a peptide in the index may contain: one-letter codes of residues with a known
    // elemental formula. Excludes the ambiguous codes B, X and Z, stop codons ('*') and any other
    // symbol. AASequence parses '*' as a weightless X, so a peptide containing one could be
    // indexed but never scored.
    const std::array<bool, 256>& indexableResidues()
    {
      static const std::array<bool, 256> table = []
      {
        std::array<bool, 256> indexable{};
        const ResidueDB* rdb = ResidueDB::getInstance();
        for (char c = 'A'; c <= 'Z'; ++c)
        {
          const Residue* r = rdb->getResidue(static_cast<unsigned char>(c));
          indexable[static_cast<unsigned char>(c)] = (r != nullptr && !r->getFormula().isEmpty());
        }
        return indexable;
      }();
      return table;
    }
  }

  void FragmentIndex::initResidueMassTable_()
  {
    std::call_once(mass_table_once_flag_, []() {
      residue_mass_table_.fill(0.0);
      const ResidueDB* rdb = ResidueDB::getInstance();
      for (char c = 'A'; c <= 'Z'; ++c)
      {
        const Residue* r = rdb->getResidue(static_cast<unsigned char>(c));
        if (r != nullptr)
        {
          residue_mass_table_[static_cast<size_t>(c)] = r->getMonoWeight(Residue::Internal);
        }
      }

      // Precompute ion-type offsets
      ion_offsets_.b_offset = Residue::getInternalToBIon().getMonoWeight();
      ion_offsets_.y_offset = Residue::getInternalToYIon().getMonoWeight();
      ion_offsets_.a_offset = Residue::getInternalToAIon().getMonoWeight();
      ion_offsets_.c_offset = Residue::getInternalToCIon().getMonoWeight();
      ion_offsets_.x_offset = Residue::getInternalToXIon().getMonoWeight();
      ion_offsets_.z_offset = Residue::getInternalToZIon().getMonoWeight();
      ion_offsets_.zp1_offset = Residue::getInternalToZp1Ion().getMonoWeight();
    });
  }

  namespace
  {
    // The bounds of restrictSearchParameters() (documented there)
    constexpr int MAX_PRECURSOR_CHARGE = 20;
    constexpr int MAX_FRAGMENT_CHARGE = 10;
    constexpr int MAX_ABS_ISOTOPE_ERROR = 5;
    constexpr int MAX_VARIABLE_MODS_PER_PEPTIDE = 5;
    constexpr int MAX_MIN_MATCHED_IONS = 1000;
    constexpr int MAX_REPORTED_HITS = 100;

    // checkSearchParameters() without peptide:motif (the messages name the parameters with name_prefix)
    void checkSearchRanges(const Param& param, const std::string& name_prefix = "")
    {
      const auto check_range = [&](const std::string& min_name, const std::string& max_name, bool zero_max_unlimited)
      {
        if (!param.exists(min_name) || !param.exists(max_name)) return;
        const double min_value = param.getValue(min_name);
        const double max_value = param.getValue(max_name);
        if (zero_max_unlimited && max_value == 0.0) return;
        if (min_value > max_value)
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            name_prefix + min_name + " (" + param.getValue(min_name).toString() + ") is larger than " + name_prefix
            + max_name + " (" + param.getValue(max_name).toString() + "): nothing would be searched. Swap the values or "
            "adjust the range.");
        }
      };
      check_range("precursor:min_charge", "precursor:max_charge", false);
      check_range("precursor:isotope_error_min", "precursor:isotope_error_max", false);
      check_range("peptide:min_size", "peptide:max_size", true);
      check_range("peptide:min_mass", "peptide:max_mass", false);
      check_range("fragment:min_mz", "fragment:max_mz", false);

      // The precursor window: restrictions reject negative tolerances, but NaN and infinity pass them (NaN < 0 is false;
      // NaN would break the strict weak ordering of lower_bound).
      const std::string lower = "precursor:mass_tolerance_lower", upper = "precursor:mass_tolerance_upper";
      if (!param.exists(lower) || !param.exists(upper)) return;
      const double lower_value = param.getValue(lower);
      const double upper_value = param.getValue(upper);
      if (!std::isfinite(lower_value) || !std::isfinite(upper_value))
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          name_prefix + lower + " and " + name_prefix + upper + " must be finite");
      }
      if (lower_value + upper_value <= 0.0)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "The precursor window has zero width: " + name_prefix + lower + " + " + name_prefix + upper + " must be > 0.");
      }
    }

    // The compiled peptide:motif (none if empty), or InvalidParameter
    RegularExpression compileMotif(const std::string& motif, const std::string& name_prefix = "")
    {
      if (motif.empty()) return RegularExpression();
      try
      {
        return RegularExpression(motif);
      }
      catch (const std::exception& e)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          name_prefix + "peptide:motif '" + motif + "' is not a valid regular expression (" + e.what() + ").");
      }
    }
  } // namespace

  void FragmentIndex::restrictSearchParameters(Param& param)
  {
    const auto restrict = [&param](const std::string& name, int min, std::optional<int> max = std::nullopt)
    {
      if (!param.exists(name)) return;
      param.setMinInt(name, min);
      if (max) param.setMaxInt(name, *max);
    };
    restrict("precursor:min_charge", 1, MAX_PRECURSOR_CHARGE);
    restrict("precursor:max_charge", 1, MAX_PRECURSOR_CHARGE);
    restrict("precursor:isotope_error_min", -MAX_ABS_ISOTOPE_ERROR, MAX_ABS_ISOTOPE_ERROR);
    restrict("precursor:isotope_error_max", -MAX_ABS_ISOTOPE_ERROR, MAX_ABS_ISOTOPE_ERROR);
    restrict("fragment:max_charge", 1, MAX_FRAGMENT_CHARGE);
    restrict("modifications:variable_max_per_peptide", 0, MAX_VARIABLE_MODS_PER_PEPTIDE);
    restrict("fragment:min_matched_ions", 0, MAX_MIN_MATCHED_IONS);
    restrict("report:top_hits", 1, MAX_REPORTED_HITS);
    restrict("scoring:max_candidates_per_spectrum", 1);
    for (const char* name : {"peptide:missed_cleavages", "peptide:min_size", "peptide:max_size", "peptide:min_mass",
                             "peptide:max_mass", "fragment:min_mz", "fragment:max_mz"})
    {
      restrict(name, 0);
    }
    if (param.exists("peptide:motif"))
    {
      param.setValue("peptide:motif", param.getValue("peptide:motif"),
        "If set, only peptides whose unmodified sequence (one-letter codes) contains a match of this regular expression "
        "are searched, target and decoy peptides alike, e.g. 'N[^P][ST]' for N-glycosylation sequons or 'C' for "
        "cysteine-containing peptides; '^' and '$' anchor it to the peptide termini.",
        param.getTags("peptide:motif"));
    }
  }

  void FragmentIndex::checkSharedParameters(const Param& defaults, const std::vector<std::string>& not_shared)
  {
    const Param own = FragmentIndex().getDefaults();
    const std::set<std::string> skipped(not_shared.begin(), not_shared.end());
    std::vector<std::string> mismatches;
    for (const std::string& name : skipped)
    {
      if (!own.exists(name))
      {
        mismatches.push_back("'" + name + "' is listed as not shared, but is no FragmentIndex parameter");
      }
    }
    for (Param::ParamIterator it = own.begin(); it != own.end(); ++it)
    {
      const std::string name = it.getName();
      if (skipped.count(name) > 0)
      {
        continue;
      }
      if (!defaults.exists(name))
      {
        mismatches.push_back("'" + name + "' is missing");
        continue;
      }
      const Param::ParamEntry& entry = defaults.getEntry(name);
      if (entry.value.valueType() != it->value.valueType())
      {
        mismatches.push_back("'" + name + "' has another value type");
        continue;
      }
      if (std::set<std::string>(entry.valid_strings.begin(), entry.valid_strings.end())
          != std::set<std::string>(it->valid_strings.begin(), it->valid_strings.end()))
      {
        mismatches.push_back("'" + name + "' has other valid strings");
      }
      if (entry.min_int != it->min_int || entry.max_int != it->max_int
          || entry.min_float != it->min_float || entry.max_float != it->max_float)
      {
        mismatches.push_back("'" + name + "' has other bounds");
      }
    }
    if (!mismatches.empty())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "The parameters shared with the FragmentIndex differ from its own: " + ListUtils::concatenate(mismatches, "; ")
        + ". Define them as the FragmentIndex does, or list them as not shared.");
    }
  }

  void FragmentIndex::checkSearchParameters(const Param& param, const std::string& name_prefix)
  {
    checkSearchRanges(param, name_prefix);
    if (param.exists("peptide:motif")) { compileMotif(param.getValue("peptide:motif").toString(), name_prefix); }
  }

  void FragmentIndex::precursorCharges(const Precursor& precursor, int min_charge, int max_charge, std::vector<uint16_t>& charges,
                                       bool search_outside_range)
  {
    charges.clear();
    const int charge = precursor.getCharge();
    if (charge > 0)
    {
      // 'search' searches a recorded charge outside of the range, but not beyond the parameters' bound (a corrupt
      // charge of thousands would yield precursor masses no peptide has, and fragment charges no table holds)
      if ((search_outside_range && charge <= MAX_PRECURSOR_CHARGE) || (charge >= min_charge && charge <= max_charge))
      {
        charges.push_back(static_cast<uint16_t>(charge));
      }
      return;
    }
    // int, not uint16_t: a loop variable of the type of the bound never passes a bound of 65535
    for (int z = std::max(min_charge, 1); z <= max_charge; ++z) charges.push_back(static_cast<uint16_t>(z));
  }

  bool FragmentIndex::matchesMotif_(const char* sequence, size_t length) const
  {
    return peptide_motif_.empty()
           || boost::regex_search(sequence, sequence + length, Internal::RegularExpressionAccess::get(peptide_motif_));
  }

  void FragmentIndex::checkFixedModifications(const StringList& fixed_modifications, const std::string& name_prefix)
  {
    if (fixed_modifications.empty()) return;
    // The index has one N- and one C-terminal fixed mass for all peptides (fixed_nterm_delta_ / fixed_cterm_delta_,
    // used for the precursor mass, the fragments and the reconstructed sequence alike).
    const ResidueModification* fixed_terminal[2] = {nullptr, nullptr}; // N-, C-terminus
    for (const auto& [mod_ptr, residue_ptr] : ModifiedPeptideGenerator::getModifications(fixed_modifications).val)
    {
      const ResidueModification::TermSpecificity term_spec = mod_ptr->getTermSpecificity();
      if (term_spec == ResidueModification::ANYWHERE) continue;
      const bool n_term = term_spec == ResidueModification::N_TERM || term_spec == ResidueModification::PROTEIN_N_TERM;
      const std::string terminus = n_term ? "N-terminus" : "C-terminus";
      const std::string use_variable = ", but a fixed terminal modification is applied to every peptide. "
                                       "Specify it as a variable modification (" + name_prefix + "modifications:variable) instead.";
      if (term_spec == ResidueModification::PROTEIN_N_TERM || term_spec == ResidueModification::PROTEIN_C_TERM)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Fixed modification '" + mod_ptr->getFullId() + "' applies to the protein " + terminus + " only" + use_variable);
      }
      const char origin = mod_ptr->getOrigin();
      if (origin != 'X' && origin != '.')
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Fixed modification '" + mod_ptr->getFullId() + "' applies only to peptides with " + std::string(1, origin)
          + " at the " + terminus + use_variable);
      }
      const ResidueModification*& previous = fixed_terminal[n_term ? 0 : 1];
      if (previous != nullptr)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Fixed modifications '" + previous->getFullId() + "' and '" + mod_ptr->getFullId() + "' both modify the peptide "
          + terminus + ", which carries one modification. Keep one of them as a fixed modification.");
      }
      previous = mod_ptr;
    }
  }

  namespace
  {
    /// 0 (N) or 1 (C) for a peptide- or protein-terminal modification, also one with a residue preference (AASequence
    /// stores it on the terminus), else -1
    int modifiedTerminus(const ResidueModification& mod)
    {
      switch (mod.getTermSpecificity())
      {
        case ResidueModification::N_TERM:
        case ResidueModification::PROTEIN_N_TERM:
          return 0;
        case ResidueModification::C_TERM:
        case ResidueModification::PROTEIN_C_TERM:
          return 1;
        default:
          return -1;
      }
    }
  } // namespace

  StringList FragmentIndex::shadowedVariableTerminalModifications(const StringList& fixed_modifications,
                                                                  const StringList& variable_modifications)
  {
    StringList shadowed;
    if (fixed_modifications.empty() || variable_modifications.empty()) return shadowed;
    bool fixed_terminus[2] = {false, false}; // N-, C-terminus
    for (const auto& [mod_ptr, residue_ptr] : ModifiedPeptideGenerator::getModifications(fixed_modifications).val)
    {
      if (const int t = modifiedTerminus(*mod_ptr); t >= 0) fixed_terminus[t] = true;
    }
    for (const std::string& name : variable_modifications) // in the given order (getModifications() returns a hash map)
    {
      for (const auto& [mod_ptr, residue_ptr] : ModifiedPeptideGenerator::getModifications({name}).val)
      {
        if (const int t = modifiedTerminus(*mod_ptr); t >= 0 && fixed_terminus[t]) shadowed.push_back(name);
      }
    }
    return shadowed;
  }

  StringList FragmentIndex::shadowedVariableResidueModifications(const StringList& fixed_modifications,
                                                                 const StringList& variable_modifications)
  {
    StringList shadowed;
    if (fixed_modifications.empty() || variable_modifications.empty()) return shadowed;
    std::array<bool, 128> fixed_residue{}; // as fixed_mod_ptrs_
    const auto residue = [](const ResidueModification& mod)
    {
      const char origin = mod.getOrigin();
      return (origin == 'X' || origin == '.' || mod.getTermSpecificity() != ResidueModification::ANYWHERE) ? -1
             : static_cast<int>(static_cast<unsigned char>(origin) & 127);
    };
    for (const auto& [mod_ptr, residue_ptr] : ModifiedPeptideGenerator::getModifications(fixed_modifications).val)
    {
      if (const int r = residue(*mod_ptr); r >= 0) fixed_residue[r] = true;
    }
    for (const std::string& name : variable_modifications) // in the given order (getModifications() returns a hash map)
    {
      for (const auto& [mod_ptr, residue_ptr] : ModifiedPeptideGenerator::getModifications({name}).val)
      {
        if (const int r = residue(*mod_ptr); r >= 0 && fixed_residue[r])
        {
          shadowed.push_back(name);
          break;
        }
      }
    }
    return shadowed;
  }

  void FragmentIndex::initModificationTables_()
  {
    if (mod_tables_initialized_) return;
    checkFixedModifications(modifications_fixed_);

    fixed_mod_deltas_.fill(0.0);
    fixed_mod_ptrs_.fill(nullptr);
    fixed_mod_residues_.fill(nullptr);
    for (auto& v : variable_mod_table_) v.clear();
    variable_nterm_mods_.clear();
    variable_cterm_mods_.clear();
    fixed_nterm_delta_ = 0.0;
    fixed_cterm_delta_ = 0.0;
    fixed_nterm_mod_ptr_ = nullptr;
    fixed_cterm_mod_ptr_ = nullptr;

    // The residue that AASequence::setModification(index, mod) puts at an unmodified residue @p origin of a sequence made by
    // AASequence::fromString(): looked up once, here. nullptr where that fails; reconstruction then calls setModification().
    auto modified_residue = [](char origin, const ResidueModification* mod) -> const Residue*
    {
      try
      {
        const AASequence residue = AASequence::fromString(std::string(1, origin));
        if (residue.size() != 1 || residue[0].isModified()) return nullptr;
        return ResidueDB::getInstance()->getModifiedResidue(&residue[0], mod);
      }
      catch (const Exception::BaseException&)
      {
        return nullptr;
      }
    };

    // Build fixed modification lookup
    if (!modifications_fixed_.empty())
    {
      auto fixed_map = ModifiedPeptideGenerator::getModifications(modifications_fixed_);
      for (const auto& [mod_ptr, residue_ptr] : fixed_map.val)
      {
        auto term_spec = mod_ptr->getTermSpecificity();
        double delta = mod_ptr->getDiffMonoMass();
        char origin = mod_ptr->getOrigin();

        if (origin == 'X' || origin == '.') // terminal-only, no specific AA
        {
          if (term_spec == ResidueModification::N_TERM || term_spec == ResidueModification::PROTEIN_N_TERM)
          {
            fixed_nterm_delta_ = delta;
            fixed_nterm_mod_ptr_ = mod_ptr;
          }
          else if (term_spec == ResidueModification::C_TERM || term_spec == ResidueModification::PROTEIN_C_TERM)
          {
            fixed_cterm_delta_ = delta;
            fixed_cterm_mod_ptr_ = mod_ptr;
          }
        }
        else
        {
          // Residue-specific fixed mod (e.g., Carbamidomethyl on C): applies at all matching positions.
          // Residue-specific terminal ones are rejected by checkFixedModifications() above (they would need a
          // per-peptide terminal mass); the branches below are kept for completeness.
          if (term_spec == ResidueModification::ANYWHERE)
          {
            fixed_mod_deltas_[static_cast<unsigned char>(origin)] = delta;
            fixed_mod_ptrs_[static_cast<unsigned char>(origin)] = mod_ptr;
            fixed_mod_residues_[static_cast<unsigned char>(origin)] = modified_residue(origin, mod_ptr);
          }
          else if (term_spec == ResidueModification::N_TERM || term_spec == ResidueModification::PROTEIN_N_TERM)
          {
            fixed_nterm_delta_ = delta;
            fixed_nterm_mod_ptr_ = mod_ptr;
          }
          else if (term_spec == ResidueModification::C_TERM || term_spec == ResidueModification::PROTEIN_C_TERM)
          {
            fixed_cterm_delta_ = delta;
            fixed_cterm_mod_ptr_ = mod_ptr;
          }
        }
      }
    }

    // Build variable modification lookup
    if (!modifications_variable_.empty())
    {
      auto var_map = ModifiedPeptideGenerator::getModifications(modifications_variable_);
      for (const auto& [mod_ptr, residue_ptr] : var_map.val)
      {
        auto term_spec = mod_ptr->getTermSpecificity();
        double delta = mod_ptr->getDiffMonoMass();
        char origin = mod_ptr->getOrigin();
        VarModEntry entry{delta, mod_ptr, term_spec};

        if (origin == 'X' || origin == '.')
        {
          // Pure terminal mod (no specific AA). A terminus carries one modification, so it is not applied where a
          // fixed terminal modification sits (as in ModifiedPeptideGenerator; shadowedVariableTerminalModifications()).
          // Applying both would give the index the sum of both masses, while the reconstructed sequence keeps one.
          if (term_spec == ResidueModification::N_TERM || term_spec == ResidueModification::PROTEIN_N_TERM)
          {
            if (fixed_nterm_mod_ptr_ == nullptr) variable_nterm_mods_.push_back(entry);
          }
          else if (term_spec == ResidueModification::C_TERM || term_spec == ResidueModification::PROTEIN_C_TERM)
          {
            if (fixed_cterm_mod_ptr_ == nullptr) variable_cterm_mods_.push_back(entry);
          }
        }
        else
        {
          // Residue-specific variable mod — add to the table for this AA
          if (term_spec == ResidueModification::ANYWHERE) entry.residue = modified_residue(origin, mod_ptr);
          variable_mod_table_[static_cast<unsigned char>(origin)].push_back(entry);
        }
      }
    }

    // The slot number also encodes a modification in the peptide mask. Pointer hash
    // order must never decide which options survive the 31-slot limit.
    const auto by_id = [](const VarModEntry& a, const VarModEntry& b)
    {
      return a.mod_ptr->getFullId() < b.mod_ptr->getFullId();
    };
    for (auto& slots : variable_mod_table_) std::sort(slots.begin(), slots.end(), by_id);
    std::sort(variable_nterm_mods_.begin(), variable_nterm_mods_.end(), by_id);
    std::sort(variable_cterm_mods_.begin(), variable_cterm_mods_.end(), by_id);

    mod_tables_initialized_ = true;
  }

  std::vector<std::vector<double>> FragmentIndex::modShiftLevels_(bool include_prot_nterm_mods,
                                                                  bool include_prot_cterm_mods) const
  {
    // Precondition: initModificationTables_() has been called.
    // updateMembers_() guarantees this: it resets mod_tables_initialized_ and
    // calls initModificationTables_() at the end, so any setParameters() call
    // will have populated the tables before this helper is invoked.

    // Collect all per-mod deltas that should participate in the enumeration.
    // Respect term-specificity flags: PROTEIN_N_TERM and PROTEIN_C_TERM mods
    // are gated by the caller.
    std::vector<double> eligible_deltas;
    auto collect = [&](const std::vector<VarModEntry>& entries)
    {
      for (const auto& e : entries)
      {
        if (e.term_spec == ResidueModification::PROTEIN_N_TERM && !include_prot_nterm_mods) continue;
        if (e.term_spec == ResidueModification::PROTEIN_C_TERM && !include_prot_cterm_mods) continue;
        eligible_deltas.push_back(e.delta_mass);
      }
    };
    collect(variable_nterm_mods_);
    collect(variable_cterm_mods_);
    for (const auto& per_aa : variable_mod_table_)
    {
      collect(per_aa);
    }

    // Dedup eligible_deltas: multiple mods sharing the same mass shift (e.g.
    // Deamidated(N) and Deamidated(Q), both +0.984016 Da) produce identical
    // BFS paths. Collapsing them to a single representative halves BFS work.
    std::sort(eligible_deltas.begin(), eligible_deltas.end());
    eligible_deltas.erase(
        std::unique(eligible_deltas.begin(), eligible_deltas.end(),
                    [](double a, double b) { return std::abs(a - b) < 1e-6; }),
        eligible_deltas.end());

    // BFS: level m holds the sums of exactly m deltas (multisets, with replacement), distinct within 1e-6 Da
    // (absorbs FP error across ~16 summed deltas in double precision).
    std::vector<std::vector<double>> levels{{0.0}};
    if (eligible_deltas.empty()) return levels;
    for (size_t m = 1; m <= max_variable_mods_per_peptide_; ++m)
    {
      std::vector<double> next_level;
      next_level.reserve(levels.back().size() * eligible_deltas.size());
      for (double prev : levels.back())
      {
        for (double d : eligible_deltas)
        {
          next_level.push_back(prev + d);
        }
      }
      std::sort(next_level.begin(), next_level.end());
      next_level.erase(
          std::unique(next_level.begin(), next_level.end(),
                      [](double a, double b) { return std::abs(a - b) < 1e-6; }),
          next_level.end());
      levels.push_back(std::move(next_level));
    }
    return levels;
  }

  std::vector<double> FragmentIndex::computeSigmaDeltaSet_(bool include_prot_nterm_mods,
                                                           bool include_prot_cterm_mods) const
  {
    // The distinct sums of 0..max_per_peptide deltas: the levels, merged in order. Store unique Σ values within a
    // 1e-6 Da tolerance.
    std::vector<double> result;
    for (const std::vector<double>& level : modShiftLevels_(include_prot_nterm_mods, include_prot_cterm_mods))
    {
      for (double v : level)
      {
        // Insert into result if not already present (within tolerance).
        auto it = std::lower_bound(result.begin(), result.end(), v - 1e-6);
        if (it == result.end() || std::abs(*it - v) >= 1e-6)
        {
          result.insert(it, v);
        }
      }
    }
    return result;
  }

  bool FragmentIndex::nonemptyZeroSigmaSubsetExists_() const
  {
    // The shifts of all variable modifications, any protein-terminal context
    std::vector<double> deltas;
    for (const auto& e : variable_nterm_mods_) deltas.push_back(e.delta_mass);
    for (const auto& e : variable_cterm_mods_) deltas.push_back(e.delta_mass);
    for (const auto& per_aa : variable_mod_table_)
    {
      for (const auto& e : per_aa) deltas.push_back(e.delta_mass);
    }
    std::sort(deltas.begin(), deltas.end());
    deltas.erase(std::unique(deltas.begin(), deltas.end(), [](double a, double b) { return std::abs(a - b) < 1e-6; }), deltas.end());
    if (deltas.empty()) return false;
    // As computeSigmaDeltaSet_(): the sums of 1..max_variable_mods_per_peptide_ shifts, level by level. A sum
    // within the Σ matching tolerance of querySpectrumPeptideMasses_() (1e-4 Da) of zero is a cancelling subset.
    std::vector<double> level{0.0};
    for (size_t m = 1; m <= max_variable_mods_per_peptide_; ++m)
    {
      std::vector<double> next;
      next.reserve(level.size() * deltas.size());
      for (double prev : level)
      {
        for (double d : deltas)
        {
          if (std::abs(prev + d) < 1e-4) return true;
          next.push_back(prev + d);
        }
      }
      std::sort(next.begin(), next.end());
      next.erase(std::unique(next.begin(), next.end(), [](double a, double b) { return std::abs(a - b) < 1e-6; }), next.end());
      level = std::move(next);
    }
    return false;
  }

  size_t FragmentIndex::buildModSlots_(const char* sequence, size_t seq_len, ModSlot* out_slots,
                                       bool is_protein_nterm, bool is_protein_cterm) const
  {
    size_t n_slots = 0;

    // 1. Pure N-terminal variable mods (not residue-specific, origin='X')
    for (const auto& entry : variable_nterm_mods_)
    {
      // PROTEIN_N_TERM: only for peptides at protein start
      // N_TERM: for any peptide's N-terminus
      if (entry.term_spec == ResidueModification::PROTEIN_N_TERM && !is_protein_nterm) continue;
      if (n_slots >= MAX_MOD_SLOTS) break;
      out_slots[n_slots++] = {ModSlot::NTERM_SLOT, entry.delta_mass, entry.mod_ptr};
    }

    // 2. Per-residue variable mods, left-to-right. As in ModifiedPeptideGenerator, a residue that carries a fixed
    //    modification takes no variable residue modification: reconstructModifiedSequence() would replace the fixed
    //    modification while the index holds the sum of both masses. A residue-specific terminal modification (e.g.
    //    Gln->pyro-Glu (N-term Q)) is a terminal slot: AASequence holds it as the terminal modification, next to a
    //    residue modification and one per terminus, so it is not applied where a fixed terminal modification sits,
    //    but it is applied next to a fixed modification of the residue (e.g. Ammonia-loss (N-term C) with
    //    Carbamidomethyl (C) fixed, as in ModifiedPeptideGenerator).
    //    Its mass is the same wherever it is added: an N-terminal mass shifts the same fragments as one on the
    //    first residue, and a C-terminal one the same as one on the last.
    for (size_t i = 0; i < seq_len; ++i)
    {
      unsigned char aa = static_cast<unsigned char>(sequence[i]);
      const bool fixed_residue = fixed_mod_ptrs_[aa] != nullptr;
      const auto& var_mods = variable_mod_table_[aa];
      for (const auto& entry : var_mods)
      {
        if (n_slots >= MAX_MOD_SLOTS) break;
        // ANYWHERE: any position
        // N_TERM: peptide N-term (position 0)
        // PROTEIN_N_TERM: only position 0 AND peptide is at protein start
        // C_TERM: peptide C-term (last position)
        // PROTEIN_C_TERM: only last position AND peptide is at protein end
        if (entry.term_spec == ResidueModification::ANYWHERE)
        {
          if (!fixed_residue) out_slots[n_slots++] = {static_cast<uint16_t>(i), entry.delta_mass, entry.mod_ptr, entry.residue};
        }
        else if ((entry.term_spec == ResidueModification::N_TERM && i == 0)
                 || (entry.term_spec == ResidueModification::PROTEIN_N_TERM && i == 0 && is_protein_nterm))
        {
          if (fixed_nterm_mod_ptr_ == nullptr) out_slots[n_slots++] = {ModSlot::NTERM_SLOT, entry.delta_mass, entry.mod_ptr};
        }
        else if ((entry.term_spec == ResidueModification::C_TERM && i == seq_len - 1)
                 || (entry.term_spec == ResidueModification::PROTEIN_C_TERM && i == seq_len - 1 && is_protein_cterm))
        {
          if (fixed_cterm_mod_ptr_ == nullptr) out_slots[n_slots++] = {ModSlot::CTERM_SLOT, entry.delta_mass, entry.mod_ptr};
        }
      }
    }

    // 3. Pure C-terminal variable mods (not residue-specific, origin='X')
    for (const auto& entry : variable_cterm_mods_)
    {
      if (entry.term_spec == ResidueModification::PROTEIN_C_TERM && !is_protein_cterm) continue;
      if (n_slots >= MAX_MOD_SLOTS) break;
      out_slots[n_slots++] = {ModSlot::CTERM_SLOT, entry.delta_mass, entry.mod_ptr};
    }

    return n_slots;
  }

  template <typename FragmentSink>
  void FragmentIndex::generateFragmentsLightweight_(
    FragmentSink& fragments,
    FragmentSink& electron_fragments,
    const char* sequence,
    size_t seq_len,
    UInt32 peptide_idx,
    double n_term_mod_mass,
    double c_term_mod_mass,
    const double* residue_masses,
    const double* residue_mod_masses) const
  {
    // Thin wrapper: forward class flags to the series-explicit implementation.
    generateFragmentsForSeries_(fragments, sequence, seq_len, peptide_idx,
                                n_term_mod_mass, c_term_mod_mass, residue_masses, residue_mod_masses,
                                add_b_ions_, add_a_ions_, add_c_ions_,
                                add_y_ions_, add_x_ions_, add_z_ions_, add_zp1_ions_);
    // ions:electron_ions: the c and z+1 ions that the series above lack, in a set of their own
    if (electron_ions_ && !(add_c_ions_ && add_zp1_ions_))
    {
      generateFragmentsForSeries_(electron_fragments, sequence, seq_len, peptide_idx,
                                  n_term_mod_mass, c_term_mod_mass, residue_masses, residue_mod_masses,
                                  /*add_b=*/false, /*add_a=*/false, /*add_c=*/!add_c_ions_,
                                  /*add_y=*/false, /*add_x=*/false, /*add_z=*/false,
                                  /*add_zp1=*/!add_zp1_ions_);
    }
  }

  template <typename FragmentSink>
  void FragmentIndex::generateFragmentsForSeries_(
    FragmentSink& fragments,
    const char* sequence,
    size_t seq_len,
    UInt32 peptide_idx,
    double n_term_mod_mass,
    double c_term_mod_mass,
    const double* residue_masses,
    const double* residue_mod_masses,
    bool add_b,
    bool add_a,
    bool add_c,
    bool add_y,
    bool add_x,
    bool add_z,
    bool add_zp1) const
  {
    const double proton = Constants::PROTON_MASS_U;
    const float min_mz = fragment_min_mz_;
    const float max_mz = fragment_max_mz_;
    const size_t min_ion_index = min_ion_index_;
    const IonOffsets offsets = ion_offsets_;
    const auto add = [&](double mass)
    {
      const float mz = static_cast<float>(mass);
      if (mz >= min_mz && mz <= max_mz) fragments.emplace_back(peptide_idx, mz);
    };

    // Prefix ions (b, a, c) sum up the residues from the left, suffix ions (y, x, z, z+1) from the right:
    // two independent sums, advanced together. Step i yields ion number i + 1 of both (i = 0: b1 / y1).
    // Fragment charge is always 1 for the index (matching original TSG call)
    double prefix = proton + n_term_mod_mass;
    double suffix = proton + c_term_mod_mass;
    for (size_t i = 0; i + 1 < seq_len; ++i)
    {
      const size_t j = seq_len - 1 - i;
      double prefix_residue = residue_masses[static_cast<unsigned char>(sequence[i])];
      double suffix_residue = residue_masses[static_cast<unsigned char>(sequence[j])];
      if (residue_mod_masses)
      {
        prefix_residue += residue_mod_masses[i];
        suffix_residue += residue_mod_masses[j];
      }
      prefix += prefix_residue;
      suffix += suffix_residue;

      if (i + 1 <= min_ion_index) continue; // skip ions below min_ion_index

      if (add_b) add(prefix + offsets.b_offset);
      if (add_a) add(prefix + offsets.a_offset);
      if (add_c) add(prefix + offsets.c_offset);
      if (add_y) add(suffix + offsets.y_offset);
      if (add_x) add(suffix + offsets.x_offset);
      if (add_z) add(suffix + offsets.z_offset);
      if (add_zp1) add(suffix + offsets.zp1_offset);
    }
  }

  template <typename FragmentSink>
  void FragmentIndex::generatePeptidoformFragments_(FragmentSink& fragments, FragmentSink& electron_fragments,
                                                    const char* sequence, size_t seq_len, UInt32 peptide_idx,
                                                    uint32_t slot_bits, const ModSlot* slots, size_t n_slots,
                                                    std::vector<double>& mod_masses) const
  {
    if (modifications_fixed_.empty() && modifications_variable_.empty())
    {
      generateFragmentsLightweight_(fragments, electron_fragments, sequence, seq_len, peptide_idx, 0.0, 0.0,
                                    residue_mass_table_.data(), nullptr);
      return;
    }
    if (slot_bits == 0)
    {
      // Fixed mods only — their deltas are part of fixed_residue_masses_
      generateFragmentsLightweight_(fragments, electron_fragments, sequence, seq_len, peptide_idx, fixed_nterm_delta_,
                                    fixed_cterm_delta_, fixed_residue_masses_.data(), nullptr);
      return;
    }

    // Variable modifications active: per-residue deltas of the fixed modifications and of the active slots
    mod_masses.assign(seq_len, 0.0);
    bool has_residue_mods = false;
    double n_term_mod = fixed_nterm_delta_;
    double c_term_mod = fixed_cterm_delta_;
    for (size_t i = 0; i < seq_len; ++i)
    {
      const double delta = fixed_mod_deltas_[static_cast<unsigned char>(sequence[i])];
      if (delta != 0.0)
      {
        mod_masses[i] = delta;
        has_residue_mods = true;
      }
    }
    for (size_t s = 0; s < n_slots; ++s)
    {
      if (!(slot_bits & (1u << s))) continue;
      if (slots[s].position == ModSlot::NTERM_SLOT)
      {
        n_term_mod += slots[s].delta_mass;
      }
      else if (slots[s].position == ModSlot::CTERM_SLOT)
      {
        c_term_mod += slots[s].delta_mass;
      }
      else
      {
        mod_masses[slots[s].position] += slots[s].delta_mass;
        has_residue_mods = true;
      }
    }
    generateFragmentsLightweight_(fragments, electron_fragments, sequence, seq_len, peptide_idx, n_term_mod, c_term_mod,
                                  residue_mass_table_.data(), has_residue_mods ? mod_masses.data() : nullptr);
  }

  template <typename F>
  void FragmentIndex::forEachPrefixMass_(const char* sequence, size_t len, F&& f) const
  {
    // The order of the additions is that of the precursor mass in generatePeptides()
    static const double water = Residue::getInternalToFull().getMonoWeight();
    double mass = water + Constants::PROTON_MASS_U + fixed_nterm_delta_ + fixed_cterm_delta_;
    for (size_t k = 0; k < len; ++k)
    {
      const unsigned char aa = static_cast<unsigned char>(sequence[k]);
      mass += residue_mass_table_[aa] + fixed_mod_deltas_[aa];
      if (!f(k + 1, mass)) return;
    }
  }

  double FragmentIndex::prefixMass_(const char* sequence, size_t length) const
  {
    // The sum after `length` residues does not depend on the residues behind them, so stopping there gives the
    // double forEachPrefixMass_() hands out for that length when it walks the whole mother
    double mass = 0.0;
    forEachPrefixMass_(sequence, length, [&](size_t k, double prefix_mass)
    {
      mass = prefix_mass;
      return k < length;
    });
    return mass;
  }

  float FragmentIndex::packedEntryMz_(size_t e, const std::vector<FASTAFile::FASTAEntry>& fasta_entries) const
  {
    const UInt32 mother_mask = entry_sites_ ? ENTRY_MOTHER_MASK_ : ~UInt32{0};
    const Peptide& mother = fi_peptides_[entry_words_[e].word_ & mother_mask];
    const char* sequence = fasta_entries[mother.protein_idx].sequence.data() + mother.sequence_.first;
    return static_cast<float>(prefixMass_(sequence, entry_lengths_[e].length_));
  }

#ifdef DEBUG_FRAGMENT_INDEX
    static void print_slice(const std::vector<FragmentIndex::Fragment>& slice, size_t low, size_t high)
    {
      cout << "Slice: ";
      for(size_t i = low; i <= high; i++)
      {
        cout << slice[i].fragment_mz_ << " ";
      }
      cout << endl;
    }


  void FragmentIndex::addSpecialPeptide( OpenMS::AASequence& peptide, Size source_idx)
  {
    float temp_mono = peptide.getMonoWeight();
    fi_peptides_.push_back({AASequence(std::move(peptide)), source_idx,temp_mono});
  }
#endif

  namespace
  {
    // The first exception of the threads of an OpenMP region (std::bad_alloc of their buffers): one that leaves the region
    // ends the program, so it is caught in the region, kept here and rethrown after the region
    struct RegionError
    {
      std::exception_ptr error;
      void keep() noexcept
      {
        #pragma omp critical (FragmentIndex_RegionError)
        if (!error) error = std::current_exception();
      }
      void rethrow() const
      {
        if (error) std::rethrow_exception(error);
      }
    };

    // Gives the memory pages of a large buffer back to the operating system with the OpenMP
    // threads, so that the deallocation that follows has no pages left to unmap. Unmapping the
    // ~2 GB of a proteome-wide index is otherwise a serial step of 0.2 - 0.4 s per search.
    // The content of the buffer is lost: the caller deallocates it right away and does not read
    // it before, so no result depends on this. Failing calls leave the pages to the deallocation.
    template <typename T>
    void releasePagesInParallel(std::vector<T>& buffer)
    {
#if defined(__linux__) && defined(_OPENMP)
      static_assert(std::is_trivially_destructible<T>::value, "destructors would read the released pages");
      const std::uintptr_t page = static_cast<std::uintptr_t>(sysconf(_SC_PAGESIZE));
      const std::uintptr_t slice = (std::uintptr_t(32) << 20) / page * page;
      // whole pages inside the buffer only: its first and last page may hold other data
      const std::uintptr_t begin = (reinterpret_cast<std::uintptr_t>(buffer.data()) + page - 1) / page * page;
      const std::uintptr_t end = (reinterpret_cast<std::uintptr_t>(buffer.data()) + buffer.capacity() * sizeof(T)) / page * page;
      if (omp_get_max_threads() < 2 || omp_in_parallel() || end < begin + 2 * slice) { return; }
      const SignedSize slices = static_cast<SignedSize>((end - begin + slice - 1) / slice);
      #pragma omp parallel for schedule(dynamic)
      for (SignedSize i = 0; i < slices; ++i)
      {
        const std::uintptr_t from = begin + static_cast<std::uintptr_t>(i) * slice;
        madvise(reinterpret_cast<void*>(from), std::min(slice, end - from), MADV_DONTNEED);
      }
#else
      (void) buffer;
#endif
    }

    // Asks Linux to back a large buffer with transparent huge pages (with THP in "madvise" mode, only buffers advised so
    // get them): writing it then takes a 512th of the page faults, and releasing it a fraction of the time. Only the
    // 2 MB pages inside the first @p count elements are advised (default: the size), and the caller writes them in order
    // from the start, so this backs at most one 2 MB page the buffer would not take anyway.
    template <typename T>
    void adviseHugePages(std::vector<T>& buffer, size_t count)
    {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
      constexpr std::uintptr_t huge_page = std::uintptr_t(2) << 20;
      const std::uintptr_t begin = (reinterpret_cast<std::uintptr_t>(buffer.data()) + huge_page - 1) / huge_page * huge_page;
      const std::uintptr_t end = (reinterpret_cast<std::uintptr_t>(buffer.data()) + count * sizeof(T)) / huge_page * huge_page;
      if (end > begin) { madvise(reinterpret_cast<void*>(begin), end - begin, MADV_HUGEPAGE); }
#else
      (void) buffer;
      (void) count;
#endif
    }

    template <typename T>
    void adviseHugePages(std::vector<T>& buffer)
    {
      adviseHugePages(buffer, buffer.size());
    }
  }

  void FragmentIndex::clear()
  {
    bucket_directory_.clear();
    unique_keys_ = false;
    releasePagesInParallel(fi_fragments_);
    releasePagesInParallel(electron_fragments_);
    releasePagesInParallel(entry_words_);
    releasePagesInParallel(entry_lengths_);
    releasePagesInParallel(fi_peptides_);
    // swap-to-empty ensures the underlying heap capacity is actually released.
    // std::vector::clear() alone only resets size; capacity stays resident, which
    // defeats the M1 optimization of freeing the fragment index before downstream
    // PeptideIndexing / Aho-Corasick peaks (fi_fragments_ alone is hundreds of MB
    // on human-proteome builds). The swap idiom is the only portable way to force
    // deallocation across libstdc++/libc++/MSVC.
    std::vector<Fragment>().swap(fi_fragments_);
    std::vector<Fragment>().swap(electron_fragments_);
    std::vector<EntryWord>().swap(entry_words_);
    std::vector<EntryLength>().swap(entry_lengths_);
    std::vector<Peptide>().swap(fi_peptides_);
    std::vector<RemovedOccurrence>().swap(removed_occurrences_);
    std::vector<SpanRepeat_>().swap(span_repeats_);
    span_repeat_entries_ = 0;
    std::vector<float>().swap(bucket_min_mz_);
    std::vector<float>().swap(electron_bucket_min_mz_);
    std::vector<UInt32>().swap(bucket_skip_);
    std::vector<UInt32>().swap(electron_bucket_skip_);
    std::vector<uint32_t>().swap(protein_lengths_);
    is_build_ = false;
    entry_sites_ = false;
    packed_entries_ = false;
    mod_tables_initialized_ = false;
  }

  bool FragmentIndex::isProteinNTerminal_(const std::string& protein, Size start) const
  {
    return start == 0 || (clip_nterm_methionine_ && start == 1 && ! protein.empty() && protein[0] == 'M');
  }

  namespace
  {
    // AASequence::fromString(StringUtils::substr(protein, first, length)) without the string and its parsing when every
    // letter is an upper-case residue letter of ResidueDB (fromString maps those one by one to ResidueDB's residues:
    // nothing to trim, no 'n'/'c' terminus, no modification)
    AASequence unmodifiedSequence(const std::string& protein, size_t first, size_t length)
    {
      static const ResidueDB* rdb = ResidueDB::getInstance();
      if (first < protein.size())
      {
        const size_t n = std::min(length, protein.size() - first);
        std::vector<const Residue*> residues;
        residues.reserve(n);
        for (size_t i = 0; i < n; ++i)
        {
          const char c = protein[first + i];
          const Residue* r = (c >= 'A' && c <= 'Z') ? rdb->getResidue(c) : nullptr;
          if (r == nullptr) break;
          residues.push_back(r);
        }
        if (residues.size() == n && n > 0) return AASequence::fromResidues(std::move(residues));
      }
      return AASequence::fromString(StringUtils::substr(protein, first, length));
    }
  }

  AASequence FragmentIndex::reconstructModifiedSequence(
    const Peptide& peptide,
    const std::vector<FASTAFile::FASTAEntry>& fasta_entries) const
  {
    const string& protein_seq = fasta_entries[peptide.protein_idx].sequence;
    AASequence seq = unmodifiedSequence(protein_seq, peptide.sequence_.first, peptide.sequence_.second);

    const bool has_modifications = !(modifications_fixed_.empty() && modifications_variable_.empty());
    if (!has_modifications) return seq;

    // Apply fixed modifications at each residue
    for (size_t i = 0; i < seq.size(); ++i)
    {
      unsigned char aa = static_cast<unsigned char>(protein_seq[peptide.sequence_.first + i]);
      if (fixed_mod_residues_[aa] != nullptr)
      {
        seq.setModification(i, fixed_mod_residues_[aa]);
      }
      else if (fixed_mod_ptrs_[aa] != nullptr)
      {
        seq.setModification(i, fixed_mod_ptrs_[aa]);
      }
    }
    // Apply fixed terminal modifications
    if (fixed_nterm_mod_ptr_ != nullptr)
    {
      seq.setNTerminalModification(fixed_nterm_mod_ptr_);
    }
    if (fixed_cterm_mod_ptr_ != nullptr)
    {
      seq.setCTerminalModification(fixed_cterm_mod_ptr_);
    }

    // Apply variable modifications from bitmask.
    const uint32_t slot_bits = peptide.mod_bitmask_;
    if (slot_bits != 0)
    {
      const char* seq_ptr = protein_seq.c_str() + peptide.sequence_.first;
      size_t seq_len = peptide.sequence_.second;
      bool is_prot_nterm = isProteinNTerminal_(protein_seq, peptide.sequence_.first);
      bool is_prot_cterm = (peptide.sequence_.first + seq_len == protein_seq.size());
      ModSlot slots[MAX_MOD_SLOTS];
      size_t n_slots = buildModSlots_(seq_ptr, seq_len, slots, is_prot_nterm, is_prot_cterm);

      for (size_t s = 0; s < n_slots; ++s)
      {
        if (!(slot_bits & (1u << s))) continue;

        if (slots[s].position == ModSlot::NTERM_SLOT)
        {
          seq.setNTerminalModification(slots[s].mod_ptr);
        }
        else if (slots[s].position == ModSlot::CTERM_SLOT)
        {
          seq.setCTerminalModification(slots[s].mod_ptr);
        }
        else if (slots[s].residue != nullptr)
        {
          seq.setModification(slots[s].position, slots[s].residue);
        }
        else
        {
          seq.setModification(slots[s].position, slots[s].mod_ptr);
        }
      }
    }

    return seq;
  }

  int FragmentIndex::realizePrefixLength(const Peptide& mother,
                                         const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                         double target_mh_plus,
                                         double tolerance_lower_magnitude,
                                         double tolerance_upper_magnitude,
                                         bool tolerance_ppm) const
  {
    if (!is_peptide_mass_mode_) return -1;

    const double tol_lo_da = tolerance_ppm
      ? (tolerance_lower_magnitude * std::max(target_mh_plus, 0.0) * 1e-6)
      : tolerance_lower_magnitude;
    const double tol_hi_da = tolerance_ppm
      ? (tolerance_upper_magnitude * std::max(target_mh_plus, 0.0) * 1e-6)
      : tolerance_upper_magnitude;

    // The prefixes of the mother of length k in [peptide_min_length_, mother length]: pick the length whose signed
    // delta (realized_mass - target) falls in [-tol_lo_da, +tol_hi_da] and is closest to the target in magnitude.
    // Asymmetric bounds preserve calibrated windows (e.g. [100 ppm, 5 ppm] after bias correction).
    double best_abs_delta = std::numeric_limits<double>::max();
    int best_length = -1;
    const char* sequence = fasta_entries[mother.protein_idx].sequence.c_str() + mother.sequence_.first;
    forEachPrefixMass_(sequence, mother.sequence_.second, [&](size_t length, double realized_mass)
    {
      if (length < peptide_min_length_) return true;
      const double delta = realized_mass - target_mh_plus;        // signed
      if (delta < -tol_lo_da || delta > tol_hi_da) return true;
      const double abs_delta = std::abs(delta);
      if (abs_delta < best_abs_delta)
      {
        best_abs_delta = abs_delta;
        best_length = static_cast<int>(length);
      }
      return true;
    });
    return best_length;
  }

  AASequence FragmentIndex::reconstructRealizedSubSequence(
      const Peptide& mother,
      const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
      size_t realized_length,
      uint32_t subset_bitmask) const
  {
    const std::string& protein_seq = fasta_entries[mother.protein_idx].sequence;
    // the realized sub-peptide is the prefix [mother start, mother start + realized_length)
    const size_t realized_start = mother.sequence_.first;

    AASequence seq = unmodifiedSequence(protein_seq, realized_start, realized_length);

    const bool has_mods = !(modifications_fixed_.empty() && modifications_variable_.empty());
    if (!has_mods && subset_bitmask == 0) return seq;

    // Fixed residue mods — applied to every residue of the realized sub-peptide.
    for (size_t i = 0; i < seq.size(); ++i)
    {
      const unsigned char aa = static_cast<unsigned char>(protein_seq[realized_start + i]);
      if (fixed_mod_residues_[aa] != nullptr)
      {
        seq.setModification(i, fixed_mod_residues_[aa]);
      }
      else if (fixed_mod_ptrs_[aa] != nullptr)
      {
        seq.setModification(i, fixed_mod_ptrs_[aa]);
      }
    }
    if (fixed_nterm_mod_ptr_ != nullptr) seq.setNTerminalModification(fixed_nterm_mod_ptr_);
    if (fixed_cterm_mod_ptr_ != nullptr) seq.setCTerminalModification(fixed_cterm_mod_ptr_);

    // Variable modifications: the active slots of the realized sub-peptide
    if (subset_bitmask != 0)
    {
      const char* seq_ptr = protein_seq.c_str() + realized_start;
      const bool is_prot_nterm = isProteinNTerminal_(protein_seq, realized_start);
      const bool is_prot_cterm = (realized_start + realized_length == protein_seq.size());
      ModSlot slots[MAX_MOD_SLOTS];
      size_t n_slots = buildModSlots_(seq_ptr, realized_length, slots, is_prot_nterm, is_prot_cterm);

      for (size_t s = 0; s < n_slots; ++s)
      {
        if (!(subset_bitmask & (1u << s))) continue;
        if (slots[s].position == ModSlot::NTERM_SLOT)
        {
          seq.setNTerminalModification(slots[s].mod_ptr);
        }
        else if (slots[s].position == ModSlot::CTERM_SLOT)
        {
          seq.setCTerminalModification(slots[s].mod_ptr);
        }
        else if (slots[s].residue != nullptr)
        {
          seq.setModification(slots[s].position, slots[s].residue);
        }
        else
        {
          seq.setModification(slots[s].position, slots[s].mod_ptr);
        }
      }
    }

    return seq;
  }


  /// Compute precursor m/z at charge 1 (M+H)+ directly from amino acid chars.
  /// Formula: (sum_of_internal_masses + H2O + proton) / 1
  static float computePrecursorMzFromChars(const char* seq, size_t len, const std::array<double, 128>& table)
  {
    // M+H = sum(internal masses) + H2O + proton
    static const double water = Residue::getInternalToFull().getMonoWeight(); // 18.0105646834
    double mass = water + Constants::PROTON_MASS_U;
    for (size_t i = 0; i < len; ++i)
    {
      mass += table[static_cast<unsigned char>(seq[i])];
    }
    return static_cast<float>(mass);
  }

#if defined(__GLIBCXX__) && defined(_OPENMP)
  namespace
  {
    // libstdc++'s std::sort (bits/stl_algo.h, std::__sort) is an introsort: __introsort_loop partitions a range
    // around the median of three elements, recurses into the right part, loops on the left part and stops at
    // ranges of at most _S_threshold = 16 elements (heap sort once 2 * floor(log2(n)) partitionings are nested);
    // one insertion sort over the whole range (__final_insertion_sort) finishes the job. The functions below make
    // the same comparisons and swaps, so they leave the same permutation - also among elements that compare
    // equal - but hand the right parts to OpenMP tasks:
    //  - a partitioning step reads and writes only its own range (the scans of __unguarded_partition are stopped
    //    by elements of the range), and the two parts are disjoint, so the order in which they are processed
    //    does not matter;
    //  - after the partitioning the ranges of <= 16 elements ("leaves") are in ascending order relative to each
    //    other, so the final insertion sort never moves an element across a leaf boundary: it is an insertion
    //    sort of each leaf, which can be done as soon as the leaf is known. (__insertion_sort, used for the first
    //    16 elements, and __unguarded_linear_insert differ in their comparisons, not in where an element ends up.)
    // Both points need what std::sort needs anyway: a comparison that is a strict weak ordering and has no state.
    constexpr std::ptrdiff_t STD_SORT_LEAF_SIZE = 16; // _S_threshold

    // std::__unguarded_partition(first + 1, last, first) on one thread, with the same swaps: as long as BLOCK elements
    // are left between the scans, the scans take BLOCK elements at a time from either end and note those they stop at,
    // without a branch per element; the k-th noted on the left is swapped with the k-th noted on the right, which
    // lies beyond it (see partitionLikeStdSortInParallel below). The scans then go on from the last swap, element by
    // element.
    template <typename T, typename Less>
    T* partitionLikeStdSortInBlocks(T* first, T* last, Less less)
    {
      constexpr int BLOCK = 64;
      const T& pivot = *first;
      T* lo = first + 1; // [lo, hi): not looked at yet
      T* hi = last;
      T* left_base = lo;
      T* right_base = hi;
      uint8_t left_stops[BLOCK], right_stops[BLOCK]; // offsets from left_base, and back from right_base
      int left_n = 0, left_i = 0, right_n = 0, right_i = 0;
      T* cut = first + 1; // where the scans go on after the blocks
      T* top = last;
      while (true)
      {
        if (left_i == left_n)
        {
          if (hi - lo < BLOCK) break;
          left_base = lo;
          left_n = left_i = 0;
          for (int i = 0; i < BLOCK; ++i)
          {
            left_stops[left_n] = static_cast<uint8_t>(i);
            left_n += !less(lo[i], pivot);
          }
          lo += BLOCK;
        }
        if (right_i == right_n)
        {
          if (hi - lo < BLOCK) break;
          right_base = hi - 1;
          right_n = right_i = 0;
          for (int i = 0; i < BLOCK; ++i)
          {
            right_stops[right_n] = static_cast<uint8_t>(i);
            right_n += !less(pivot, *(right_base - i));
          }
          hi -= BLOCK;
        }
        const int swaps = std::min(left_n - left_i, right_n - right_i);
        for (int t = 0; t < swaps; ++t) std::iter_swap(left_base + left_stops[left_i + t], right_base - right_stops[right_i + t]);
        if (swaps > 0)
        {
          cut = left_base + left_stops[left_i + swaps - 1] + 1;
          top = right_base - right_stops[right_i + swaps - 1];
        }
        left_i += swaps;
        right_i += swaps;
      }
      while (true)
      {
        while (less(*cut, pivot)) ++cut;
        --top;
        while (less(pivot, *top)) --top;
        if (!(cut < top)) return cut;
        std::iter_swap(cut, top);
        ++cut;
      }
    }

    // std::__unguarded_partition(first + 1, last, first) with the tasks of the OpenMP team, for large ranges, where its
    // sequential scans are the critical path of the sort. The scans swap the k-th element from the left that is not
    // less than the pivot (a_k) with the k-th element from the right that the pivot is not less than (b_k), for
    // k = 0, 1, ... while a_k < b_k, and stop at K, the first k with a_k >= b_k: the scan from the left stops at a_K or,
    // if that lies beyond, at b_{K-1}, which holds a_{K-1}'s element by then. (Each scan only passes elements it would
    // not stop at, which no swap has touched, up to the place of the last swap.) So the same swaps are found from the
    // counts of both kinds of elements: K is the largest k for which some position m has at least k of the first kind
    // left of it and k of the second kind from m on. Both kinds are marked in bit sets by one pass over the elements;
    // K, the a_k and b_k are then found in the bit sets. Returns where the scan from the left stops.
    template <typename T, typename Less>
    T* partitionLikeStdSortInParallel(T* first, T* last, Less less)
    {
      const T& pivot = *first; // not moved: the scans cover [first + 1, last)
      T* const begin = first + 1;
      constexpr std::ptrdiff_t chunk = std::ptrdiff_t(1) << 14; // elements; a multiple of 64
      constexpr std::ptrdiff_t chunk_words = chunk / 64;
      const std::ptrdiff_t n = last - begin;
      const std::ptrdiff_t num_chunks = (n + chunk - 1) / chunk;
      const std::ptrdiff_t num_words = (n + 63) / 64;
      // bit i of word w: the element begin[64 * w + i] stops the scan from the left / from the right; all written below.
      // left[c]: elements of the first kind in chunks [0, c); right[c]: of the second kind in chunks [c, num_chunks).
      // Without the memory (n / 4 bytes and more), on one thread: an exception must not leave the tasks.
      const std::unique_ptr<uint64_t[]> stops_left(new (std::nothrow) uint64_t[num_words]);
      const std::unique_ptr<uint64_t[]> stops_right(new (std::nothrow) uint64_t[num_words]);
      const std::unique_ptr<std::ptrdiff_t[]> left(new (std::nothrow) std::ptrdiff_t[num_chunks + 1]());
      const std::unique_ptr<std::ptrdiff_t[]> right(new (std::nothrow) std::ptrdiff_t[num_chunks + 1]());
      if (!stops_left || !stops_right || !left || !right) return partitionLikeStdSortInBlocks(first, last, less);
      #pragma omp taskloop grainsize(1) default(none) shared(left, right, stops_left, stops_right, pivot, less) firstprivate(begin, n, num_chunks, num_words, chunk_words)
      for (std::ptrdiff_t c = 0; c < num_chunks; ++c)
      {
        std::ptrdiff_t l = 0, r = 0;
        for (std::ptrdiff_t w = c * chunk_words; w < std::min(num_words, (c + 1) * chunk_words); ++w)
        {
          const T* const x = begin + 64 * w;
          const int bits = static_cast<int>(std::min<std::ptrdiff_t>(64, n - 64 * w));
          uint64_t lw = 0, rw = 0;
          for (int i = 0; i < bits; ++i)
          {
            lw |= uint64_t(!less(x[i], pivot)) << i;
            rw |= uint64_t(!less(pivot, x[i])) << i;
          }
          stops_left[w] = lw;
          stops_right[w] = rw;
          l += std::popcount(lw);
          r += std::popcount(rw);
        }
        left[c + 1] = l;
        right[c] = r;
      }
      for (std::ptrdiff_t c = 0; c < num_chunks; ++c) left[c + 1] += left[c];
      for (std::ptrdiff_t c = num_chunks; c-- > 0;) right[c] += right[c + 1];
      const auto bit = [](const std::unique_ptr<uint64_t[]>& set, std::ptrdiff_t i) { return std::ptrdiff_t((set[i >> 6] >> (i & 63)) & 1); };

      // K = max over m of min(#first kind in [begin, m), #second kind in [m, last)); the first count grows with m, the
      // second shrinks, so the maximum lies where they cross: in the chunk where the first passes the second, or at
      // one of its ends
      std::ptrdiff_t cross = 0; // first chunk boundary with left >= right
      while (cross < num_chunks && left[cross] < right[cross]) ++cross;
      std::ptrdiff_t K = std::min(left[cross], right[cross]);
      if (cross > 0)
      {
        std::ptrdiff_t l = left[cross - 1], r = right[cross - 1];
        K = std::max(K, std::min(l, r));
        for (std::ptrdiff_t i = (cross - 1) * chunk; i < std::min(n, cross * chunk); ++i)
        {
          l += bit(stops_left, i);
          r -= bit(stops_right, i);
          K = std::max(K, std::min(l, r));
        }
      }

      // a_k and b_k, as offsets from begin, found from the chunk counts and the bit sets (k < number of such elements;
      // otherwise n, and -1: no such element)
      const auto select = [](uint64_t word, std::ptrdiff_t r) // the r-th (from 0) set bit of word
      {
        for (; r > 0; --r) word &= word - 1;
        return std::countr_zero(word);
      };
      const auto a_at = [&](std::ptrdiff_t k) -> std::ptrdiff_t
      {
        if (k >= left[num_chunks]) return n;
        const std::ptrdiff_t c = std::upper_bound(left.get(), left.get() + num_chunks + 1, k) - left.get() - 1;
        std::ptrdiff_t seen = left[c];
        for (std::ptrdiff_t w = c * chunk_words;; ++w)
        {
          const std::ptrdiff_t count = std::popcount(stops_left[w]);
          if (seen + count > k) return 64 * w + select(stops_left[w], k - seen);
          seen += count;
        }
      };
      const auto b_at = [&](std::ptrdiff_t k) -> std::ptrdiff_t
      {
        if (k >= right[0]) return -1;
        // the chunk c with right[c + 1] <= k < right[c]
        const std::ptrdiff_t c = std::lower_bound(right.get(), right.get() + num_chunks + 1, k, std::greater<std::ptrdiff_t>()) - right.get() - 1;
        std::ptrdiff_t seen = right[c + 1];
        for (std::ptrdiff_t w = std::min(num_words, (c + 1) * chunk_words) - 1;; --w)
        {
          const std::ptrdiff_t count = std::popcount(stops_right[w]);
          if (seen + count > k) return 64 * w + select(stops_right[w], count - 1 - (k - seen));
          seen += count;
        }
      };
      T* const cut = begin + ((K == 0) ? a_at(0) : std::min(a_at(K), b_at(K - 1)));

      // the swaps, in blocks of consecutive k, each from its a_k and b_k on to the next set bits
      const std::ptrdiff_t block = std::max<std::ptrdiff_t>(chunk, (K + 255) / 256);
      const std::ptrdiff_t num_blocks = (K + block - 1) / block;
      #pragma omp taskloop grainsize(1) default(none) shared(stops_left, stops_right, a_at, b_at) firstprivate(begin, num_blocks, block, K)
      for (std::ptrdiff_t j = 0; j < num_blocks; ++j)
      {
        std::ptrdiff_t a = a_at(j * block);
        std::ptrdiff_t b = b_at(j * block);
        for (std::ptrdiff_t k = j * block;;)
        {
          std::iter_swap(begin + a, begin + b);
          if (++k == std::min(K, (j + 1) * block)) break;
          std::ptrdiff_t w = (a + 1) >> 6;
          uint64_t word = stops_left[w] & (~uint64_t(0) << ((a + 1) & 63));
          while (word == 0) word = stops_left[++w];
          a = 64 * w + std::countr_zero(word);
          w = (b - 1) >> 6;
          word = stops_right[w] & (~uint64_t(0) >> (63 - ((b - 1) & 63)));
          while (word == 0) word = stops_right[--w];
          b = 64 * w + 63 - std::countl_zero(word);
        }
      }
      return cut;
    }

    template <typename T, typename Less>
    void introsortLoopLikeStdSort(T* first, T* last, int depth_limit, Less less, std::ptrdiff_t min_task_size,
                                  std::ptrdiff_t min_parallel_partition)
    {
      while (last - first > STD_SORT_LEAF_SIZE)
      {
        if (depth_limit == 0)
        {
          // std::__partial_sort(first, last, last, comp) == __make_heap + __sort_heap; the range is sorted afterwards
          std::make_heap(first, last, less);
          std::sort_heap(first, last, less);
          return;
        }
        --depth_limit;
        // std::__unguarded_partition_pivot: __move_median_to_first(first, first + 1, mid, last - 1) ...
        T* const a = first + 1;
        T* const b = first + (last - first) / 2;
        T* const c = last - 1;
        if (less(*a, *b))
        {
          if (less(*b, *c)) std::iter_swap(first, b);
          else if (less(*a, *c)) std::iter_swap(first, c);
          else std::iter_swap(first, a);
        }
        else if (less(*a, *c)) std::iter_swap(first, a);
        else if (less(*b, *c)) std::iter_swap(first, c);
        else std::iter_swap(first, b);
        // ... and __unguarded_partition(first + 1, last, pivot = first)
        T* const cut = (last - first > min_parallel_partition) ? partitionLikeStdSortInParallel(first, last, less)
                                                               : partitionLikeStdSortInBlocks(first, last, less);
        // right part [cut, last): recursion in std::sort, a task here if it is large enough to be worth one
        if (last - cut > min_task_size)
        {
          #pragma omp task default(none) firstprivate(cut, last, depth_limit, less, min_task_size, min_parallel_partition)
          introsortLoopLikeStdSort(cut, last, depth_limit, less, min_task_size, min_parallel_partition);
        }
        else
        {
          introsortLoopLikeStdSort(cut, last, depth_limit, less, min_task_size, min_parallel_partition);
        }
        last = cut; // left part [first, cut): next iteration
      }
      // leaf: the part of __final_insertion_sort that concerns [first, last)
      for (T* i = first + 1; i < last; ++i)
      {
        T value = std::move(*i);
        T* pos = i;
        for (; pos != first && less(value, *(pos - 1)); --pos) *pos = std::move(*(pos - 1));
        *pos = std::move(value);
      }
    }
  } // namespace
#endif

  void FragmentIndex::sortPeptides_(std::vector<Peptide>& peptides, size_t min_task_size, size_t min_parallel_partition)
  {
    const auto by_mz_then_protein = [](const Peptide& a, const Peptide& b)
    {
      return std::tie(a.precursor_mz_, a.protein_idx) < std::tie(b.precursor_mz_, b.protein_idx);
    };
#if defined(__GLIBCXX__) && defined(_OPENMP)
    // Relies on libstdc++'s std::sort algorithm (see introsortLoopLikeStdSort); FragmentIndex_test compares the two.
    // Any other standard library, and a small input, gets the plain std::sort call.
    if (peptides.size() > min_task_size)
    {
      Peptide* const first = peptides.data();
      Peptide* const last = first + peptides.size();
      const int depth_limit = 2 * (static_cast<int>(std::bit_width(peptides.size())) - 1); // std::__lg(n) * 2
      const std::ptrdiff_t min_size = static_cast<std::ptrdiff_t>(min_task_size);
      const std::ptrdiff_t min_parallel = static_cast<std::ptrdiff_t>(std::min<size_t>(min_parallel_partition, PTRDIFF_MAX));
      // The bits of a float without sign bit that is not NaN (every precursor_mz_ that generatePeptides() computes) order
      // like its value, so its bits and protein_idx in one unsigned integer compare as the pair does: the same
      // comparisons, the same swaps, with one integer comparison each.
      uint32_t max_mz_bits = 0;
      #pragma omp parallel for reduction(max : max_mz_bits)
      for (SignedSize i = 0; i < static_cast<SignedSize>(peptides.size()); ++i)
      {
        max_mz_bits = std::max(max_mz_bits, std::bit_cast<uint32_t>(peptides[i].precursor_mz_));
      }
      const auto by_key = [](const Peptide& a, const Peptide& b)
      {
        return ((uint64_t(std::bit_cast<uint32_t>(a.precursor_mz_)) << 32) | a.protein_idx)
               < ((uint64_t(std::bit_cast<uint32_t>(b.precursor_mz_)) << 32) | b.protein_idx);
      };
      constexpr uint32_t infinity_bits = 0x7F800000; // larger: NaN, or the sign bit set
      #pragma omp parallel
      #pragma omp single nowait
      {
        if (max_mz_bits <= infinity_bits) { introsortLoopLikeStdSort(first, last, depth_limit, by_key, min_size, min_parallel); }
        else { introsortLoopLikeStdSort(first, last, depth_limit, by_mz_then_protein, min_size, min_parallel); }
      }
      return;
    }
#else
    (void)min_task_size;
    (void)min_parallel_partition;
#endif
    std::sort(peptides.begin(), peptides.end(), by_mz_then_protein);
  }

  void FragmentIndex::generateMothers_(const std::vector<FASTAFile::FASTAEntry>& fasta_entries)
  {
    // Residue-mass table already initialized by the caller (generatePeptides).
    // Still need the modification tables for fixed-mod deltas.
    if (!(modifications_fixed_.empty() && modifications_variable_.empty()))
    {
      initModificationTables_();
    }

    std::atomic<size_t> skipped_peptides{0};

    OPENMS_LOG_INFO << "Generating mother peptides..." << std::endl;

#ifdef _OPENMP
    const int num_threads = omp_get_max_threads();
#else
    const int num_threads = 1;
#endif
    vector<vector<Peptide>> thread_peptides(num_threads);

    // Mother mass = water + proton + sum(residue_masses + fixed residue-mod deltas)
    //             + fixed_nterm_delta + fixed_cterm_delta
    //
    // The heaviest prefix of a mother is the mother itself: a mother lighter than peptide:min_mass even with the
    // largest sum of variable modification deltas holds no sub-peptide of the searched mass range.
    static const double water = Residue::getInternalToFull().getMonoWeight();
    const double base_sum_constants = water + Constants::PROTON_MASS_U
                                      + fixed_nterm_delta_ + fixed_cterm_delta_;
    const std::array<bool, 256>& indexable = indexableResidues();

    // The proteins in contiguous parts, one per thread, cut as the static schedule of an omp for cuts them (the first
    // num_proteins % num_threads parts get one protein more). The buffer of a part holds one mother per residue of its
    // proteins, which no protein exceeds (one mother per start position at most), so it never grows and is written in
    // order from the start. It is reserved here, before the parallel region: an allocation that fails then throws out
    // of build() as before, whereas an exception inside a parallel region ends the process. reserve() does not touch
    // the pages, so the thread that fills a buffer still first-touches it. The order of the mothers before the sort
    // below does not matter for the output: it differs between thread counts already, which give identical results.
    const SignedSize num_proteins = static_cast<SignedSize>(fasta_entries.size());
    const SignedSize quotient = num_proteins / num_threads;
    const SignedSize remainder = num_proteins % num_threads;
    std::vector<SignedSize> part_begin(num_threads + 1); // part_begin[num_threads] == num_proteins
    for (int part = 0; part <= num_threads; ++part) part_begin[part] = part * quotient + std::min<SignedSize>(part, remainder);
    for (int part = 0; part < num_threads; ++part)
    {
      size_t residues = 0;
      for (SignedSize protein_idx = part_begin[part]; protein_idx < part_begin[part + 1]; ++protein_idx) residues += fasta_entries[protein_idx].sequence.size();
      thread_peptides[part].reserve(residues);
      adviseHugePages(thread_peptides[part], thread_peptides[part].capacity()); // filled from the start by emplace_back()
    }

    // Nothing in the region allocates (every emplace_back() stays within the reserved capacity), so nothing in it throws.
    #pragma omp parallel for schedule(static, 1)
    for (int part = 0; part < num_threads; ++part)
    {
      for (SignedSize protein_idx = part_begin[part]; protein_idx < part_begin[part + 1]; ++protein_idx)
      {
        const FASTAFile::FASTAEntry& protein = fasta_entries[protein_idx];
        const std::string& seq = protein.sequence;
        const size_t L = seq.size();
        if (L < peptide_min_length_) continue;

        // Position of the first residue at or after `from` that cannot be indexed
        // (X/B/Z, a stop codon or any other symbol), or npos.
        auto findUnindexable = [&seq, &indexable](size_t from)
        {
          for (size_t i = from; i < seq.size(); ++i)
          {
            if (!indexable[static_cast<unsigned char>(seq[i])]) return i;
          }
          return std::string::npos;
        };

        // Honor peptide:max_size=0 as "no maximum" (the documented semantics of
        // the fragment-index path). Using raw peptide_max_length_ in std::min would give
        // length 0 and an empty peptide-mass index.
        const size_t effective_max_length = (peptide_max_length_ == 0) ? L : peptide_max_length_;

        // Mass-compute + filter + emit. No residue check here: the dispatch below
        // either calls sweepSpan(0, L) on a protein that can be indexed as a whole
        // or splits at X/B/Z, stop codons and other symbols, so span boundaries
        // structurally prevent any such residue from reaching this lambda.
        auto emitMother = [&](size_t start, size_t length)
        {
          if (length == 0 || length < peptide_min_length_) return;
          const char* seq_ptr = seq.c_str() + start;

          double mass = base_sum_constants;
          for (size_t k = 0; k < length; ++k)
          {
            const unsigned char aa = static_cast<unsigned char>(seq_ptr[k]);
            mass += residue_mass_table_[aa] + fixed_mod_deltas_[aa];
          }
          if (mass + max_mod_shift_ < peptide_min_mass_ - 1.0) return;

          thread_peptides[part].emplace_back(
              static_cast<UInt32>(protein_idx),
              0u,
              std::make_pair(static_cast<uint16_t>(start), static_cast<uint16_t>(length)),
              static_cast<float>(mass));
        };

        // One mother at every position i in [s, e - min_length], length capped at
        // effective_max_length and at the span end: every sub-peptide of the span is a prefix of the mother at its start.
        auto sweepSpan = [&](size_t s, size_t e)
        {
          if (e <= s || e - s < peptide_min_length_)
          {
            if (e > s) skipped_peptides.fetch_add(1);
            return;
          }
          for (size_t i = s; i + peptide_min_length_ <= e; ++i)
          {
            emitMother(i, std::min<size_t>(effective_max_length, e - i));
          }
        };

        // No X/B/Z (or stop codon, or other symbol) anywhere: sweep the whole
        // protein as a single span. Otherwise: split into contiguous unambiguous
        // spans and sweep each, so that a mother ends before such a residue (issue #9192 item 2).
        const size_t first_bad = findUnindexable(0);
        if (first_bad == std::string::npos)
        {
          sweepSpan(0, L);
        }
        else
        {
          size_t p = 0;
          size_t bad = first_bad;
          while (true)
          {
            sweepSpan(p, bad);
            p = bad + 1;
            if (p >= L) break;  // protein ended with X/B/Z — no tail span
            bad = findUnindexable(p);
            if (bad == std::string::npos) { sweepSpan(p, L); break; }  // last span — no more X/B/Z
          }
        }
      }
    } // parallel for over the parts

    // Merge the per-thread buffers in thread order, as generatePeptides() does: Peptide() writes nothing, so the resize
    // only allocates, and each thread copies (and first touches) the part that it generated, instead of one thread
    // inserting all of them (half a GB of mothers for a 30 M-residue database).
    std::vector<size_t> merge_offsets(num_threads + 1, fi_peptides_.size());
    for (int t = 0; t < num_threads; ++t) merge_offsets[t + 1] = merge_offsets[t] + thread_peptides[t].size();
    fi_peptides_.resize(merge_offsets[num_threads]);
    adviseHugePages(fi_peptides_);
    #pragma omp parallel for schedule(static, 1)
    for (int t = 0; t < num_threads; ++t)
    {
      std::copy(thread_peptides[t].begin(), thread_peptides[t].end(), fi_peptides_.begin() + merge_offsets[t]);
      vector<Peptide>().swap(thread_peptides[t]);
    }

    // By mass, which makes the order independent of the threads (and the mothers of the prefixes of one precursor
    // window lie closer together than in protein order)
    OPENMS_LOG_INFO << "Sorting mother peptides..." << std::endl;
    sortPeptides_(fi_peptides_);

    OPENMS_LOG_INFO << "Generated " << fi_peptides_.size() << " mothers ("
                    << skipped_peptides.load() << " spans skipped — shorter than peptide:min_size)." << std::endl;
  }

  namespace
  {
    // Fully specific digest of a non-empty @p seq with an EnzymaticDigestion::SimpleCleavageRule, without regex, substr
    // copy or std::set.
    // Appends to @p out exactly the (start, length) spans, in the same order, that generatePeptides() otherwise gets
    // from EnzymaticDigestion::digestUnmodified() followed by its initial-Met-loss block:
    //  - tokenize_() yields 0 and every position 0 < p < size matched by the (zero-width) regex,
    //  - digestAfterTokenize_() emits the products with 0, then 1, 2, ... missed cleavages, each from N- to C-terminus,
    //  - the Met-loss block appends the N-terminal products of seq.substr(1) not yet present as (1, length).
    // @p sites is scratch space (kept by the caller to avoid an allocation per protein).
    void digestSimpleCleavage(const EnzymaticDigestion::SimpleCleavageRule& rule, const std::string& seq, size_t missed_cleavages,
                              size_t min_length, size_t max_length, bool clip_nterm_methionine,
                              std::vector<size_t>& sites, std::vector<std::pair<size_t, size_t>>& out)
    {
      const size_t n = seq.size();
      sites.clear();
      sites.push_back(0);
      for (size_t p = 1; p < n; ++p)
      {
        if (rule.cleavesBetween(seq[p - 1], seq[p])) sites.push_back(p);
      }
      const size_t count = sites.size();
      sites.push_back(n); // sentinel: the last product of every missed-cleavage level ends at the sequence end

      // digestUnmodified(): a maximum of 0 or beyond the sequence length means "no upper limit"
      const auto upper_limit = [max_length](size_t length) { return (max_length == 0 || max_length > length) ? length : max_length; };
      if (n >= min_length)
      {
        const size_t max_len = upper_limit(n);
        for (size_t mc = 0; mc <= missed_cleavages && mc < count; ++mc)
        {
          for (size_t j = 1; j + mc <= count; ++j)
          {
            const size_t l = sites[j + mc] - sites[j - 1];
            if (l >= min_length && l <= max_len) out.emplace_back(sites[j - 1], l);
          }
        }
      }

      // Initial-Met loss. Removing the first residue moves every cleavage site p >= 2 to p - 1 (the rule only looks
      // at the residues next to a site) and turns a site at 1 into the new start, so the N-terminal products of
      // seq.substr(1) end at the sites behind position 1 (or at the sequence end).
      if (clip_nterm_methionine && n > 1 && seq[0] == 'M' && n - 1 >= min_length)
      {
        const size_t n_spans = out.size();
        const size_t first = (sites[1] == 1) ? 2 : 1;     // index of the first site (or the end) behind position 1
        const size_t clipped_count = count - (first - 1); // number of sites of seq.substr(1), including its start
        const size_t max_len = upper_limit(n - 1);
        for (size_t mc = 0; mc <= missed_cleavages && mc < clipped_count; ++mc)
        {
          const size_t l = sites[first + mc] - 1;
          if (l < min_length || l > max_len) continue;
          // spans starting at 1 exist already only if 1 is a cleavage site (enzyme cleaving after M)
          const auto spans_end = out.begin() + n_spans;
          if (first == 2 && std::find(out.begin(), spans_end, std::make_pair(size_t(1), l)) != spans_end) continue;
          out.emplace_back(1, l);
        }
      }
    }

    // Variable-modification slots of a peptide that are enumerated (bits 0..30 of mod_bitmask_); the peptide-mass query
    // enumerates the same ones.
    constexpr size_t MAX_ENUMERATED_SLOTS = 31;

    // The smallest x' >= x with at most max_set_bits bits set, or a value >= end if there is none below end
    // (end <= 2^32). Every number in [x, x + lowest set bit of x) keeps all bits of x and has at least as many set;
    // so while x has too many, the next candidate is x plus its lowest set bit.
    uint64_t nextSubsetWithin(uint64_t x, size_t max_set_bits, uint64_t end)
    {
      while (x < end && static_cast<size_t>(std::popcount(x)) > max_set_bits) x += x & (~x + 1);
      return x;
    }

    // Orders every run of peptides with equal (precursor_mz_, protein_idx) in @p peptides (sorted by that key) by
    // (start, length, mod_bitmask_), which no two peptides of one protein share. The runs are independent: the
    // @p num_chunks chunks, each moved to the start of a run, are ordered in parallel, and a thread that is done with
    // a chunk takes the next one (schedule(dynamic)), so that the threads share the work when chunks differ in cost.
    void orderRunsByPosition(std::vector<FragmentIndex::Peptide>& peptides, size_t num_chunks)
    {
      using Peptide = FragmentIndex::Peptide;
      const auto same_run = [](const Peptide& a, const Peptide& b)
      {
        return a.precursor_mz_ == b.precursor_mz_ && a.protein_idx == b.protein_idx;
      };
      const auto by_position = [](const Peptide& a, const Peptide& b)
      {
        return std::tie(a.sequence_.first, a.sequence_.second, a.mod_bitmask_)
               < std::tie(b.sequence_.first, b.sequence_.second, b.mod_bitmask_);
      };
      const size_t n = peptides.size();
      num_chunks = std::max<size_t>(1, std::min(num_chunks, n));
      // Chunk c starts at the first run that starts at or after n * c / num_chunks (a run longer than a chunk leaves
      // the chunks it covers empty), so that no run is split between two chunks
      std::vector<size_t> chunk_start(num_chunks + 1, n);
      for (size_t c = 0; c < num_chunks; ++c)
      {
        size_t s = n * c / num_chunks;
        while (s > 0 && s < n && same_run(peptides[s - 1], peptides[s])) ++s;
        chunk_start[c] = s;
      }
      #pragma omp parallel for schedule(dynamic)
      for (SignedSize c = 0; c < static_cast<SignedSize>(num_chunks); ++c)
      {
        const size_t end = chunk_start[c + 1];
        for (size_t b = chunk_start[c]; b < end;)
        {
          size_t e = b + 1;
          while (e < end && same_run(peptides[b], peptides[e])) ++e;
          if (e - b > 1) std::sort(peptides.begin() + b, peptides.begin() + e, by_position);
          b = e;
        }
      }
    }
  } // namespace

  void FragmentIndex::generatePeptides(const std::vector<FASTAFile::FASTAEntry>& fasta_entries)
  {
    enumerate_(fasta_entries, 0, fasta_entries.size(), nullptr);
  }

  void FragmentIndex::enumerate_(const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                 Size first, Size last, const DigestBatch* owners)
  {
      initResidueMassTable_();

      // Peptide-mass mode dispatch: for non-specific searches with low_memory, switch to
      // mother-peptide indexing instead of the O(L^2) sub-peptide enumeration below.
      // The peptide-mass path has its own mod-table init; everything else (fragment emission,
      // query layer, build-level bucketing) reads the populated fi_peptides_ uniformly.
      if (is_peptide_mass_mode_)
      {
        generateMothers_(fasta_entries);
        return;
      }

      const bool has_modifications = !(modifications_fixed_.empty() && modifications_variable_.empty());
      const bool has_variable_mods = !modifications_variable_.empty();

      if (has_modifications)
      {
        initModificationTables_();
      }

      size_t skipped_peptides = 0;
      size_t capped_peptides = 0; // peptides with more variable-modification slots than MAX_ENUMERATED_SLOTS

      ProteaseDigestion digestor;
      digestor.setEnzyme(digestion_enzyme_);
      digestor.setMissedCleavages(missed_cleavages_);
      digestor.setSpecificity(enzyme_specificity_);

      // Regex-free digest for fully specific searches with a simple cleavage rule (same spans, same order);
      // every other enzyme / specificity keeps using the library digest.
      const std::optional<EnzymaticDigestion::SimpleCleavageRule> cleavage_rule =
        (enzyme_specificity_ == EnzymaticDigestion::SPEC_FULL && digestor.getEnzymeName() != EnzymaticDigestion::UnspecificCleavage)
          ? EnzymaticDigestion::SimpleCleavageRule::parse(ProteaseDB::getInstance()->getEnzyme(digestion_enzyme_)->getRegEx())
          : std::nullopt;

      OPENMS_LOG_INFO << "Generating peptides..." << std::endl;

      // Per-thread peptide vectors to avoid omp critical
#ifdef _OPENMP
      const int num_threads = omp_get_max_threads();
#else
      const int num_threads = 1;
#endif
      // One cache line per thread: emplace_back() rewrites the vector's end pointer for every peptide, and adjacent
      // std::vector objects (24 bytes each) would make the threads bounce the same line back and forth.
      struct alignas(64) PaddedPeptides : vector<Peptide> {};
      vector<PaddedPeptides> thread_peptides(num_threads);
      // A tryptic digest with two missed cleavages yields about one peptide per three residues. Reserving one per two
      // spares the per-thread vectors their reallocation copies in the common case; untouched pages cost nothing.
      size_t total_residues = 0;
      for (Size i = first; i < last; ++i) total_residues += fasta_entries[i].sequence.size();
      const size_t est_per_thread = std::max((last - first) * 5, total_residues / 2) / num_threads + 1;
      for (int t = 0; t < num_threads; ++t)
      {
        thread_peptides[t].reserve(est_per_thread);
        adviseHugePages(thread_peptides[t], thread_peptides[t].capacity()); // filled from the start by emplace_back()
      }

      const std::array<bool, 256>& indexable = indexableResidues();
      const auto is_unindexable = [&indexable](char c) { return !indexable[static_cast<unsigned char>(c)]; };

      // Compute base precursor mass from lookup table (includes fixed mod deltas)
      const auto base_mass_of = [&](const char* seq_ptr, const size_t seq_len)
      {
        static const double water = Residue::getInternalToFull().getMonoWeight();
        double base_mass = water + Constants::PROTON_MASS_U + fixed_nterm_delta_ + fixed_cterm_delta_;
        for (size_t i = 0; i < seq_len; ++i)
        {
          base_mass += residue_mass_table_[static_cast<unsigned char>(seq_ptr[i])]
                     + fixed_mod_deltas_[static_cast<unsigned char>(seq_ptr[i])];
        }
        return base_mass;
      };

      // peptide:deduplicate: spans with the same residues and protein-terminal context get the same entries (their masses
      // and buildModSlots_() depend on nothing else). Collapsed, only the first of them in (protein, start) order, whose
      // entries build() would keep, gets entries; the others are recorded in span_repeats_ (getProteinOccurrences()).
      // Only the spans with at least span_collapse_min_subsets_ subsets of modification slots are collapsed: finding the
      // repeats of the other spans takes longer than generating their few entries and having build() remove the
      // repeats. build() also removes the repeats of a peptidoform among spans of different context.
      const bool dedup_spans = deduplicate_ && peptidoformRendering_().runs_hold_peptidoforms;
      struct Span
      {
        uint64_t key; // hash of the residues and the context
        UInt32 protein;
        uint16_t start, length;
      };
      vector<vector<Span>> thread_spans(dedup_spans ? num_threads : 0); // the spans to collapse
      span_repeats_.clear();
      span_repeat_entries_ = 0;
      // num_subsets[n]: the subsets of n modification slots with at most max_variable_mods_per_peptide_ slots. A span
      // with n slots has that many entries unless slots exclude each other or masses are out of range.
      std::array<uint64_t, MAX_ENUMERATED_SLOTS + 1> num_subsets;
      for (size_t n = 0; n <= MAX_ENUMERATED_SLOTS; ++n)
      {
        num_subsets[n] = 0;
        uint64_t choices = 1; // of k slots out of n
        for (size_t k = 0; k <= std::min(n, max_variable_mods_per_peptide_); ++k)
        {
          num_subsets[n] += choices;
          choices = choices * (n - k) / (k + 1);
        }
      }
      // The variable modifications shift the mass of a span by at least min_shift and at most max_shift: a span outside
      // of the peptide mass range by more has no entries. (The masses of the entries are compared as float, and summed
      // up in another order: 0.01.)
      double min_shift = 0.0, max_shift = 0.0;
      const auto widen = [&](const vector<VarModEntry>& entries)
      {
        for (const VarModEntry& entry : entries)
        {
          min_shift = std::min(min_shift, entry.delta_mass * max_variable_mods_per_peptide_);
          max_shift = std::max(max_shift, entry.delta_mass * max_variable_mods_per_peptide_);
        }
      };
      widen(variable_nterm_mods_);
      widen(variable_cterm_mods_);
      for (const vector<VarModEntry>& entries : variable_mod_table_) widen(entries);
      const auto out_of_mass_range = [&](const double base_mass)
      {
        return static_cast<float>(base_mass + max_shift + 0.01) < peptide_min_mass_ || static_cast<float>(base_mass + min_shift - 0.01) > peptide_max_mass_;
      };

      // The entries of the span [start, start + seq_len) of protein protein_idx, appended to thread_peptides[tid]. A span
      // to collapse (collapsible, with at least span_collapse_min_subsets_ subsets) is appended to thread_spans[tid] instead.
      const auto emit_entries = [&](const int tid, const SignedSize protein_idx, const size_t start, const size_t seq_len, const bool collapsible)
      {
        const FASTAFile::FASTAEntry& protein = fasta_entries[protein_idx];
        const char* seq_ptr = protein.sequence.c_str() + start;
        const double base_mass = base_mass_of(seq_ptr, seq_len);
        if (out_of_mass_range(base_mass)) return;

        const bool is_prot_nterm = isProteinNTerminal_(protein.sequence, start);
        const bool is_prot_cterm = (start + seq_len == protein.sequence.size());
        ModSlot slots[MAX_MOD_SLOTS];
        size_t n_slots = has_variable_mods ? buildModSlots_(seq_ptr, seq_len, slots, is_prot_nterm, is_prot_cterm) : 0;
        if (collapsible && num_subsets[std::min(n_slots, MAX_ENUMERATED_SLOTS)] >= span_collapse_min_subsets_)
        {
          const uint64_t key = std::hash<std::string_view>{}(std::string_view(seq_ptr, seq_len))
                               ^ ((uint64_t(is_prot_nterm) << 1 | uint64_t(is_prot_cterm)) * 0x9E3779B97F4A7C15ull);
          thread_spans[tid].push_back({key, static_cast<UInt32>(protein_idx), static_cast<uint16_t>(start), static_cast<uint16_t>(seq_len)});
          return;
        }

        if (has_variable_mods)
        {
          // Bitmask-based variable modification enumeration
          if (n_slots > MAX_ENUMERATED_SLOTS)
          {
            // buildModSlots_() stops at MAX_MOD_SLOTS; the first 31 slots keep their bits
            n_slots = MAX_ENUMERATED_SLOTS;
            #pragma omp atomic
            capped_peptides++;
          }

          if (n_slots > 0)
          {
            // Pre-compute which slots share a position (conflict groups)
            // Build position-to-slot mapping for conflict detection
            // Two slots conflict if they map to the same residue position
            // (mutually exclusive: at most one variable mod per position)
            uint32_t conflict_mask[MAX_MOD_SLOTS] = {};
            for (size_t a = 0; a < n_slots; ++a)
            {
              for (size_t b = a + 1; b < n_slots; ++b)
              {
                if (slots[a].position == slots[b].position)
                {
                  conflict_mask[a] |= (1u << b);
                  conflict_mask[b] |= (1u << a);
                }
              }
            }

            // Enumerate the slot subsets with at most max_variable_mods_per_peptide_ slots, in increasing bitmask
            // order (the emission order fixes the order of equal-mass variants in the index). nextSubsetWithin()
            // skips the subsets with more slots instead of visiting all 2^n_slots of them.
            const uint64_t end_bitmask = uint64_t{1} << n_slots;
            for (uint64_t subset = 0; subset < end_bitmask; subset = nextSubsetWithin(subset + 1, max_variable_mods_per_peptide_, end_bitmask))
            {
              const uint32_t bitmask = static_cast<uint32_t>(subset);

              // Check position conflicts: no two set bits can map to the same position
              bool conflict = false;
              for (size_t s = 0; s < n_slots && !conflict; ++s)
              {
                if ((bitmask & (1u << s)) && (bitmask & conflict_mask[s] & ~(1u << s)))
                {
                  conflict = true;
                }
              }
              if (conflict) continue;

              // Compute variant precursor mass
              double variant_mass = base_mass;
              for (size_t s = 0; s < n_slots; ++s)
              {
                if (bitmask & (1u << s))
                {
                  variant_mass += slots[s].delta_mass;
                }
              }

              float mz = static_cast<float>(variant_mass);
              if (peptide_min_mass_ <= mz && mz <= peptide_max_mass_)
              {
                thread_peptides[tid].emplace_back(static_cast<UInt32>(protein_idx), bitmask,
                  std::make_pair(static_cast<uint16_t>(start),
                                 static_cast<uint16_t>(seq_len)), mz);
              }
            }
            return;
          }
        }
        // No variable mod sites on this peptide: just the fixed-mod (or unmodified) version
        float mz = static_cast<float>(base_mass);
        if (peptide_min_mass_ <= mz && mz <= peptide_max_mass_)
        {
          thread_peptides[tid].emplace_back(static_cast<UInt32>(protein_idx), uint32_t(0),
            std::make_pair(static_cast<uint16_t>(start), static_cast<uint16_t>(seq_len)), mz);
        }
      };

      vector<pair<size_t, size_t>> digested_peptides;
      vector<size_t> cleavage_sites;
      RegionError digest_error;
      #pragma omp parallel for private(digested_peptides, cleavage_sites)
      for (SignedSize protein_idx = first; protein_idx < (SignedSize)last; ++protein_idx)
      try
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        digested_peptides.clear();
        const FASTAFile::FASTAEntry& protein = fasta_entries[protein_idx];
        if (owners) digested_peptides = (*owners)[protein_idx - first];
        else if (cleavage_rule && !protein.sequence.empty())
        {
          digestSimpleCleavage(*cleavage_rule, protein.sequence, missed_cleavages_, peptide_min_length_, peptide_max_length_,
                               clip_nterm_methionine_, cleavage_sites, digested_peptides);
        }
        else
        {
          digestor.digestUnmodified(protein.sequence, digested_peptides, peptide_min_length_, peptide_max_length_);
          if (clip_nterm_methionine_ && protein.sequence.size() > 1 && protein.sequence[0] == 'M'
              && enzyme_specificity_ != EnzymaticDigestion::SPEC_NONE)
          {
            // Digest the mature sequence separately so length and missed-cleavage limits
            // apply AFTER loss of the initial Met. Keep only its N-terminal spans:
            // internal peptides already exist in the ordinary digest.
            vector<pair<size_t, size_t>> clipped_peptides;
            digestor.digestUnmodified(protein.sequence.substr(1), clipped_peptides, peptide_min_length_, peptide_max_length_);
            std::set<size_t> existing_lengths;
            for (const auto& span : digested_peptides)
            {
              if (span.first == 1) { existing_lengths.insert(span.second); }
            }
            for (const auto& span : clipped_peptides)
            {
              if (span.first == 0 && existing_lengths.insert(span.second).second) { digested_peptides.emplace_back(1, span.second); }
            }
          }
        }

        // getProteinOccurrences() relies on this loop treating spans with equal residues alike: whether a span is
        // skipped and which entries it gets depend on its residues only (and, for protein-terminal modifications,
        // which hasProteinOccurrences() excludes, on its position in the protein).
        for (const pair<size_t, size_t>& digested_peptide : digested_peptides)
        {
          // skip peptides containing unknown or ambiguous AA codes (X, B, Z), stop codons ('*')
          // or other symbols
          {
            const std::string_view sub(protein.sequence.data() + digested_peptide.first, digested_peptide.second);
            if (std::any_of(sub.begin(), sub.end(), is_unindexable))
            {
              #pragma omp atomic
              skipped_peptides++;
              continue;
            }
            if (!matchesMotif_(sub.data(), sub.size())) continue; // peptide:motif
          }

          emit_entries(tid, protein_idx, digested_peptide.first, digested_peptide.second, dedup_spans);
        }
      }
      catch (...)
      {
        digest_error.keep();
      }
      digest_error.rethrow();
      if (dedup_spans)
      {
        vector<Span> spans;
        size_t num_spans = 0;
        for (const vector<Span>& part : thread_spans) num_spans += part.size();
        spans.reserve(num_spans);
        for (vector<Span>& part : thread_spans)
        {
          spans.insert(spans.end(), part.begin(), part.end());
          vector<Span>().swap(part);
        }
        // The spans of a key together, each key's in (protein, start) order: the first of every group of equal spans is kept
        boost::sort::block_indirect_sort(spans.begin(), spans.end(), [](const Span& a, const Span& b)
          { return std::tie(a.key, a.protein, a.start) < std::tie(b.key, b.protein, b.start); }, static_cast<uint32_t>(num_threads));
        // Chunks of whole keys, handed out one by one
        const size_t num_chunks = std::max<size_t>(1, std::min<size_t>(num_spans, 64 * static_cast<size_t>(num_threads)));
        vector<size_t> chunk_start(num_chunks + 1, num_spans);
        for (size_t c = 0; c < num_chunks; ++c)
        {
          size_t first = num_spans * c / num_chunks;
          while (first > 0 && first < num_spans && spans[first].key == spans[first - 1].key) ++first;
          chunk_start[c] = first;
        }
        vector<vector<SpanRepeat_>> chunk_repeats(num_chunks);
        RegionError span_error;
        #pragma omp parallel
        {
#ifdef _OPENMP
          const int tid = omp_get_thread_num();
#else
          const int tid = 0;
#endif
          vector<size_t> kept; // the distinct spans of the current key (positions in spans)
          vector<size_t> kept_entries; // and their numbers of entries
          size_t suppressed = 0; // entries the repeated spans would have had
          #pragma omp for schedule(dynamic)
          for (SignedSize c = 0; c < static_cast<SignedSize>(num_chunks); ++c)
          try
          {
            for (size_t i = chunk_start[c]; i < chunk_start[c + 1]; ++i)
            {
              const Span& span = spans[i];
              if (i == chunk_start[c] || span.key != spans[i - 1].key) { kept.clear(); kept_entries.clear(); }
              const std::string& protein = fasta_entries[span.protein].sequence;
              const bool nterm = isProteinNTerminal_(protein, span.start);
              const bool cterm = span.start + span.length == protein.size();
              bool repeated = false;
              for (size_t j = 0; j < kept.size(); ++j)
              {
                const Span& first = spans[kept[j]];
                const std::string& first_protein = fasta_entries[first.protein].sequence;
                if (first.length == span.length && std::memcmp(first_protein.data() + first.start, protein.data() + span.start, span.length) == 0
                    && isProteinNTerminal_(first_protein, first.start) == nterm && (first.start + first.length == first_protein.size()) == cterm)
                {
                  chunk_repeats[c].push_back({first.protein, span.protein, first.start, span.start, span.length});
                  suppressed += kept_entries[j];
                  repeated = true;
                  break;
                }
              }
              if (repeated) continue;
              kept.push_back(i);
              const size_t before = thread_peptides[tid].size();
              emit_entries(tid, span.protein, span.start, span.length, false);
              kept_entries.push_back(thread_peptides[tid].size() - before);
            }
          }
          catch (...)
          {
            span_error.keep();
          }
          #pragma omp atomic
          span_repeat_entries_ += suppressed;
        }
        span_error.rethrow();
        vector<Span>().swap(spans);
        size_t num_repeats = 0;
        for (const vector<SpanRepeat_>& part : chunk_repeats) num_repeats += part.size();
        span_repeats_.reserve(num_repeats);
        for (vector<SpanRepeat_>& part : chunk_repeats)
        {
          span_repeats_.insert(span_repeats_.end(), part.begin(), part.end());
          vector<SpanRepeat_>().swap(part);
        }
        boost::sort::block_indirect_sort(span_repeats_.begin(), span_repeats_.end(), [](const SpanRepeat_& a, const SpanRepeat_& b)
          { return std::tie(a.kept_protein, a.kept_start, a.length, a.protein, a.start) < std::tie(b.kept_protein, b.kept_start, b.length, b.protein, b.start); },
          static_cast<uint32_t>(num_threads));
        if (num_spans > 0)
        {
          OPENMS_LOG_INFO << "Collapsed " << num_repeats << " repeated spans of " << num_spans << " before their peptidoforms were generated." << std::endl;
        }
      }
      if (skipped_peptides > 0)
      {
        OPENMS_LOG_WARN << skipped_peptides << " peptides skipped due to unknown or ambiguous AA (X/B/Z), stop codons or other symbols\n";
      }
      if (capped_peptides > 0)
      {
        OPENMS_LOG_WARN << capped_peptides << " peptide(s) have more than " << MAX_ENUMERATED_SLOTS
                        << " sites for variable modifications; only the first " << MAX_ENUMERATED_SLOTS
                        << " sites are considered for them (see modifications:variable)." << std::endl;
      }

      // Merge per-thread peptide vectors, in thread order (the sort below orders equal-key peptides
      // afterwards, so their order does not depend on this concatenation). Peptide() writes nothing,
      // so the resize only allocates, and each thread copies (and first touches) the part that it generated.
      std::vector<size_t> merge_offsets(num_threads + 1, fi_peptides_.size());
      for (int t = 0; t < num_threads; ++t) merge_offsets[t + 1] = merge_offsets[t] + thread_peptides[t].size();
      fi_peptides_.resize(merge_offsets[num_threads]);
      adviseHugePages(fi_peptides_);
      #pragma omp parallel for schedule(static, 1)
      for (int t = 0; t < num_threads; ++t)
      {
        std::copy(thread_peptides[t].begin(), thread_peptides[t].end(), fi_peptides_.begin() + merge_offsets[t]);
        vector<Peptide>().swap(thread_peptides[t]);
      }

      if (!owners) sortGenerated_();
  }

  void FragmentIndex::sortGenerated_()
  {
#ifdef _OPENMP
      const int num_threads = omp_get_max_threads();
#else
      const int num_threads = 1;
#endif
      OPENMS_LOG_INFO << "Sorting peptides..." << std::endl;
#ifdef OPENMS_WITH_IPS4O
      // (precursor_mz_, protein_idx, start, length, mod_bitmask_) is a total order (see below): any sort gives the order
      // of sortPeptides_() + orderRunsByPosition(). ips4o sorts in place on all threads, in one pass. Only with finite
      // non-negative masses, whose bits order like their values (else the two steps below). On threads of its own: its
      // OpenMP pool waits forever for a team smaller than asked for (a thread limit, a nested or dynamic team).
      // The vendored pool starts behind a gate and allocates local sort data before dispatch.
      uint32_t max_mz_bits = 0;
      #pragma omp parallel for reduction(max : max_mz_bits)
      for (SignedSize i = 0; i < static_cast<SignedSize>(fi_peptides_.size()); ++i)
      {
        max_mz_bits = std::max(max_mz_bits, std::bit_cast<uint32_t>(fi_peptides_[i].precursor_mz_));
      }
      // std::thread workers inherit the calling thread's affinity mask.
#if defined(_OPENMP) && _OPENMP >= 201307
      const bool bound = omp_get_proc_bind() != omp_proc_bind_false;
#else
      const bool bound = false;
#endif
      if (!bound && max_mz_bits <= 0x7F800000 && fi_peptides_.size() > 65536 && num_threads > 1)
      {
        ips4o::parallel::sort(fi_peptides_.begin(), fi_peptides_.end(), [](const Peptide& a, const Peptide& b)
        {
          const uint64_t ka = (uint64_t(std::bit_cast<uint32_t>(a.precursor_mz_)) << 32) | a.protein_idx;
          const uint64_t kb = (uint64_t(std::bit_cast<uint32_t>(b.precursor_mz_)) << 32) | b.protein_idx;
          if (ka != kb) return ka < kb;
          return std::tie(a.sequence_.first, a.sequence_.second, a.mod_bitmask_) < std::tie(b.sequence_.first, b.sequence_.second, b.mod_bitmask_);
        }, ips4o::StdThreadPool(static_cast<int>(num_threads)));
        OPENMS_LOG_INFO << "done." << std::endl;
        return;
      }
#endif
      sortPeptides_(fi_peptides_);
      // sortPeptides_() orders by (precursor_mz_, protein_idx) only and leaves the peptides of one protein with equal
      // precursor_mz_ (site isomers of a variable modification, windows of equal composition) in the order its unstable
      // sort happens to produce. That order is the order of their peptide indices, by which trimHits() breaks ties at the
      // scoring:max_candidates_per_spectrum cut, while the peptide-mass mode (low_memory) breaks them by (precursor m/z,
      // protein, start, length, modification subset) (querySpectrumPeptideMasses_()). Ordered by start, length and
      // mod_bitmask_ (buildModSlots_() gives the peptide-mass mode the same slots), both modes keep the same candidates
      // at the cut, and the deduplication in build(), which keeps the first entry of a peptidoform, keeps the one with
      // the smallest (protein, start), as the peptide-mass mode does. Not covered: the configurations that build()
      // deduplicates by rendered strings (deduplicateByString_()), and two variable modifications that render alike
      // (see the deduplication in querySpectrumPeptideMasses_()). The mothers of generateMothers_() keep the order
      // of sortPeptides_(): the peptide-mass query does not break ties by the index of a mother.
      orderRunsByPosition(fi_peptides_, 16 * static_cast<size_t>(num_threads));
      OPENMS_LOG_INFO << "done." << std::endl;
  }

  FragmentIndex::PeptidoformRendering_ FragmentIndex::peptidoformRendering_() const
  {
    // AASequence::toString() writes the N-terminal modification, one token per residue (its one-letter code, or its
    // modification's toString()) and the C-terminal modification. Modifications are compared by that rendering:
    // different ResidueModification objects may render alike (Acetyl (N-term) and Acetyl (Protein N-term) are both
    // ".(Acetyl)"). Classes start at 256, above the residue bytes; 0 is "no terminal modification".
    PeptidoformRendering_ rendering;
    if (modifications_fixed_.empty() && modifications_variable_.empty()) return rendering;
    struct Member
    {
      const ResidueModification* mod;
      bool variable;
    };
    std::map<std::string, std::vector<Member>> members; // rendering -> modifications
    const auto add = [&](const ResidueModification* mod, const bool variable)
    {
      if (mod == nullptr) return;
      auto& list = members[mod->toString()];
      if (std::none_of(list.begin(), list.end(), [&](const Member& m) { return m.mod == mod && m.variable == variable; }))
      {
        list.push_back({mod, variable});
      }
    };
    for (const ResidueModification* mod : fixed_mod_ptrs_) add(mod, false);
    add(fixed_nterm_mod_ptr_, false);
    add(fixed_cterm_mod_ptr_, false);
    const auto add_variable = [&](const VarModEntry& entry)
    {
      add(entry.mod_ptr, true);
      rendering.slots_depend_on_context |= (entry.term_spec == ResidueModification::PROTEIN_N_TERM
                                            || entry.term_spec == ResidueModification::PROTEIN_C_TERM);
    };
    for (const auto& entries : variable_mod_table_)
    {
      for (const VarModEntry& entry : entries) add_variable(entry);
    }
    for (const VarModEntry& entry : variable_nterm_mods_) add_variable(entry);
    for (const VarModEntry& entry : variable_cterm_mods_) add_variable(entry);

    uint32_t cls = 256;
    for (const auto& [text, list] : members)
    {
      const auto& first = list.front();
      size_t variable_count = 0;
      for (const Member& m : list)
      {
        if (std::none_of(rendering.mod_class.begin(), rendering.mod_class.end(), [&](const auto& c) { return c.first == m.mod; }))
        {
          rendering.mod_class.emplace_back(m.mod, cls);
        }
        variable_count += m.variable ? 1 : 0;
        // Alike rendered modifications that differ in mass or residue, or a fixed one that a variable one renders
        // like (its mass is added on top), can give equal peptidoforms different precursor m/z or residues.
        rendering.runs_hold_peptidoforms &= (m.mod->getDiffMonoMass() == first.mod->getDiffMonoMass()
                                             && m.mod->getOrigin() == first.mod->getOrigin()
                                             && m.variable == first.variable);
      }
      rendering.unique_variable_renderings &= (variable_count <= 1);
      ++cls;
    }
    return rendering;
  }

  void FragmentIndex::renderPeptidoform_(const Peptide& peptide,
                                         const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                         const PeptidoformRendering_& rendering,
                                         std::vector<uint32_t>& tokens) const
  {
    // [N-term, residue 0, ..., residue len-1, C-term], with the modifications reconstructModifiedSequence() sets
    const std::string& protein = fasta_entries[peptide.protein_idx].sequence;
    const size_t start = peptide.sequence_.first;
    const size_t len = peptide.sequence_.second;
    const char* seq = protein.data() + start;
    tokens.assign(len + 2, 0);
    for (size_t i = 0; i < len; ++i) tokens[i + 1] = static_cast<unsigned char>(seq[i]);
    if (modifications_fixed_.empty() && modifications_variable_.empty()) return;
    tokens[0] = rendering.classOf(fixed_nterm_mod_ptr_);
    tokens[len + 1] = rendering.classOf(fixed_cterm_mod_ptr_);
    for (size_t i = 0; i < len; ++i)
    {
      const ResidueModification* fixed = fixed_mod_ptrs_[static_cast<unsigned char>(seq[i])];
      if (fixed != nullptr) tokens[i + 1] = rendering.classOf(fixed);
    }
    const uint32_t slot_bits = peptide.mod_bitmask_;
    if (slot_bits == 0) return;
    ModSlot slots[MAX_MOD_SLOTS];
    const size_t n_slots = buildModSlots_(seq, len, slots, isProteinNTerminal_(protein, start), start + len == protein.size());
    for (size_t s = 0; s < n_slots; ++s)
    {
      if (!(slot_bits & (1u << s))) continue;
      const uint32_t cls = rendering.classOf(slots[s].mod_ptr); // replaces a fixed modification at the same place
      if (slots[s].position == ModSlot::NTERM_SLOT) tokens[0] = cls;
      else if (slots[s].position == ModSlot::CTERM_SLOT) tokens[len + 1] = cls;
      else tokens[slots[s].position + 1] = cls;
    }
  }

  bool FragmentIndex::samePeptidoform_(const Peptide& a, const Peptide& b,
                                       const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                       const PeptidoformRendering_& rendering,
                                       std::vector<uint32_t>& tokens_a, std::vector<uint32_t>& tokens_b) const
  {
    // With rendering.runs_hold_peptidoforms, equal renderings imply equal residues (every rendered modification
    // names one residue).
    const size_t len = a.sequence_.second;
    if (b.sequence_.second != len) return false;
    const std::string& protein_a = fasta_entries[a.protein_idx].sequence;
    const std::string& protein_b = fasta_entries[b.protein_idx].sequence;
    const size_t start_a = a.sequence_.first;
    const size_t start_b = b.sequence_.first;
    if (std::memcmp(protein_a.data() + start_a, protein_b.data() + start_b, len) != 0) return false;
    // No variable modification: the fixed modifications depend on the residues only.
    if (a.mod_bitmask_ == 0 && b.mod_bitmask_ == 0) return true;
    // The same slots (buildModSlots_() sees the same residues and protein-terminal context): the same active slots
    // set the same modifications; different ones set differently rendered ones, unless two variable modifications
    // render alike.
    if (!rendering.slots_depend_on_context
        || (isProteinNTerminal_(protein_a, start_a) == isProteinNTerminal_(protein_b, start_b)
            && (start_a + len == protein_a.size()) == (start_b + len == protein_b.size())))
    {
      if (a.mod_bitmask_ == b.mod_bitmask_) return true;
      if (rendering.unique_variable_renderings) return false;
    }
    renderPeptidoform_(a, fasta_entries, rendering, tokens_a);
    renderPeptidoform_(b, fasta_entries, rendering, tokens_b);
    return tokens_a == tokens_b;
  }

  FragmentIndex::ChunkMerger::ChunkMerger(const FragmentIndex& index,
                                           const std::vector<FASTAFile::FASTAEntry>& database, size_t offset)
    : index_(index), database_(database), offset_(offset), rendering_(index.peptidoformRendering_())
  {
    if (index.isPeptideMassMode() || database.size() > std::numeric_limits<UInt32>::max() || offset > database.size())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid database for fragment-index merging");
    }
  }

  void FragmentIndex::ChunkMerger::merge(const SpectrumMatchesTopN& local, std::vector<RankedPeptide>& retained) const
  {
    // trimHits() breaks ties by peptide index. Expand that index into the sort key used by
    // sortPeptides_() and orderRunsByPosition() so ties are comparable across partitions.
    // This also preserves the single-index preference for earlier FASTA entries
    // (usually targets in an appended-decoy database) in otherwise exact ties.
    const auto better = [](const RankedPeptide& a, const RankedPeptide& b)
    {
      if (a.matches != b.matches) return a.matches > b.matches;
      if (std::abs(a.isotope) != std::abs(b.isotope)) return std::abs(a.isotope) < std::abs(b.isotope);
      const auto& x = a.peptide;
      const auto& y = b.peptide;
      return std::tie(a.isotope, a.charge, x.precursor_mz_, x.protein_idx, x.sequence_.first, x.sequence_.second, x.mod_bitmask_)
           < std::tie(b.isotope, b.charge, y.precursor_mz_, y.protein_idx, y.sequence_.first, y.sequence_.second, y.mod_bitmask_);
    };

    const Size limit = index_.max_processed_hits_;
    if (limit == 0) return;
    std::vector<uint32_t> lhs, rhs;
    for (const auto& hit : local.hits_)
    {
      RankedPeptide c{index_.fi_peptides_[hit.peptide_idx_], hit.num_matched_, hit.precursor_charge_, hit.isotope_error_};
      c.peptide.protein_idx += static_cast<UInt32>(offset_);
      // Local hits are ranked and the worst retained rank only improves. As in build(),
      // equivalence to one index assumes peptide renderings distinguish different masses.
      // For collisions across partitions the string fallback keeps the first retained
      // occurrence, which need not be the lowest-mass occurrence in the full index.
      if (retained.size() == limit && !better(c, retained.back())) break;
      if (index_.deduplicate_ && !index_.unique_keys_)
      {
        const auto duplicate = [&](const RankedPeptide& old)
        {
          if (c.charge != old.charge || c.isotope != old.isotope) return false;
          if (!rendering_.runs_hold_peptidoforms)
          {
            return index_.reconstructModifiedSequence(c.peptide, database_).toString()
                == index_.reconstructModifiedSequence(old.peptide, database_).toString();
          }
          return c.peptide.precursor_mz_ == old.peptide.precursor_mz_
              && index_.samePeptidoform_(c.peptide, old.peptide, database_, rendering_, lhs, rhs);
        };
        if (std::any_of(retained.begin(), retained.end(), duplicate)) continue;
      }
      if (retained.size() == limit) retained.pop_back();
      if (retained.capacity() < limit && retained.size() == retained.capacity())
      {
        retained.reserve(std::min(limit, std::max(Size(8), 2 * retained.size())));
      }
      retained.insert(std::lower_bound(retained.begin(), retained.end(), c, better), c);
    }
  }

  Size FragmentIndex::deduplicateByString_(const std::vector<FASTAFile::FASTAEntry>& fasta_entries)
  {
    // The definition of peptide:deduplicate, literally (OpenMS #10394): group by a hash of the rendered sequence,
    // compare the strings within a group, keep the first entry of every string. build() uses it only for
    // configurations in which equal renderings need not have equal precursor m/z (see PeptidoformRendering_).
    std::vector<std::pair<size_t, Size>> fingerprints(fi_peptides_.size());
    RegionError rendering_error;
#pragma omp parallel for default(none) shared(fingerprints, fasta_entries, rendering_error)
    for (SignedSize i = 0; i < static_cast<SignedSize>(fi_peptides_.size()); ++i)
    try
    {
      fingerprints[i] = {std::hash<std::string> {}(reconstructModifiedSequence(fi_peptides_[i], fasta_entries).toString()), static_cast<Size>(i)};
    }
    catch (...)
    {
      rendering_error.keep();
    }
    rendering_error.rethrow();
    // Original index breaks hash ties so the first representative is stable.
    std::sort(fingerprints.begin(), fingerprints.end());
    std::vector<uint8_t> duplicate(fi_peptides_.size(), 0);
    // Removed entries as (index of their kept entry, index of the removed entry), both before compaction
    std::vector<std::pair<Size, Size>> removed_entries;
    for (Size begin = 0; begin < fingerprints.size();)
    {
      Size end = begin + 1;
      while (end < fingerprints.size() && fingerprints[end].first == fingerprints[begin].first)
      {
        ++end;
      }
      if (end - begin > 1)
      {
        std::unordered_map<std::string, Size> first_of; // rendered peptidoform -> its first (kept) entry
        for (Size i = begin; i < end; ++i)
        {
          const Size index = fingerprints[i].second;
          const auto [it, inserted] = first_of.emplace(reconstructModifiedSequence(fi_peptides_[index], fasta_entries).toString(), index);
          duplicate[index] = ! inserted;
          if (! inserted) removed_entries.emplace_back(it->second, index);
        }
      }
      begin = end;
    }
    // Ordered by kept entry, then by the position of the removed entry: getRemovedOccurrences()
    std::sort(removed_entries.begin(), removed_entries.end());
    removed_occurrences_.clear();
    removed_occurrences_.reserve(removed_entries.size());
    auto next_removed = removed_entries.begin();
    Size retained = 0;
    for (Size i = 0; i < fi_peptides_.size(); ++i)
    {
      if (duplicate[i]) continue;
      // removed entries come after their kept entry, which is therefore still in place here
      for (; next_removed != removed_entries.end() && next_removed->first == i; ++next_removed)
      {
        const Peptide& occurrence = fi_peptides_[next_removed->second];
        removed_occurrences_.push_back({static_cast<UInt32>(retained), occurrence.protein_idx, occurrence.sequence_.first});
      }
      fi_peptides_[retained++] = fi_peptides_[i];
    }
    const Size removed = fi_peptides_.size() - retained;
    fi_peptides_.erase(fi_peptides_.begin() + retained, fi_peptides_.end());
    return removed;
  }

  namespace
  {
    // build() generates the fragments partitioned into m/z bins and sortAndBucketFragments_() finishes the
    // bins independently of each other. A bin holds the fragments whose m/z bit patterns agree
    // in all but the lowest MZ_BIN_SHIFT bits (1 Th wide at m/z 512-1024, 2 Th at 1024-2048, ...). For floats
    // that are neither negative nor NaN the IEEE-754 bit pattern orders like the value, so the bins ascend
    // in m/z and the low bits ("cell") order the m/z values inside a bin.
    constexpr int MZ_BIN_SHIFT = 14;
    constexpr uint32_t MZ_BIN_END = 0x7F800000u >> MZ_BIN_SHIFT; // first bin of infinity, NaN and negative m/z
    constexpr size_t MAX_MZ_BINS = 8192;

    template <typename FragmentT>
    inline uint32_t mzBin(const FragmentT& fragment)
    {
      return std::bit_cast<uint32_t>(fragment.fragment_mz_) >> MZ_BIN_SHIFT;
    }

    // Bin of an m/z, counted from first_bin; whatever lies outside of [first_bin, first_bin + last] goes
    // to bin last.
    inline uint32_t mzBinFrom(float mz, uint32_t first_bin, uint32_t last)
    {
      return std::min((std::bit_cast<uint32_t>(mz) >> MZ_BIN_SHIFT) - first_bin, last);
    }

    inline void prefetchForRead(const void* address, std::ptrdiff_t byte_offset); // defined below, with queryPeaks()

    // Sorts fragments that arrive partitioned into ascending m/z bins (see build()) by m/z, keeping the order of their
    // arrival among equal m/z: a counting sort of each bin by the m/z bits within it (linear time).
    // Returns false if the fragments are not partitioned like that; it may have reordered them by then.
    template <typename FragmentT>
    bool sortBinnedFragmentsByMz(std::vector<FragmentT>& fragments)
    {
      const size_t size = fragments.size();
      FragmentT* const data = fragments.data();
      std::vector<std::pair<uint32_t, size_t>> bins; // {bin id, first fragment}
      for (size_t i = 0; i < size;)
      {
        const uint32_t id = mzBin(data[i]);
        if (id >= MZ_BIN_END || (!bins.empty() && id <= bins.back().first)) return false;
        bins.emplace_back(id, i);
        i = std::partition_point(data + i + 1, data + size, [id](const FragmentT& f) { return mzBin(f) <= id; }) - data;
      }
      const SignedSize num_bins = static_cast<SignedSize>(bins.size());
      bins.emplace_back(MZ_BIN_END, size);

      constexpr size_t num_cells = size_t(1) << MZ_BIN_SHIFT; // distinct m/z values of a bin
      bool binned = true;
      RegionError error;
      #pragma omp parallel
      {
        std::vector<FragmentT> scratch;
        std::vector<uint32_t> cell_next; // (allocated in the loop, where an exception is caught)
        #pragma omp for schedule(dynamic)
        for (SignedSize b = 0; b < num_bins; ++b)
        try
        {
          const uint32_t id = bins[b].first;
          FragmentT* const bin = data + bins[b].second;
          const size_t n = bins[b + 1].second - bins[b].second;
          cell_next.assign(num_cells, 0u);
          bool in_bin = (n < std::numeric_limits<uint32_t>::max());
          for (size_t k = 0; k < n && in_bin; ++k)
          {
            const uint32_t bits = std::bit_cast<uint32_t>(bin[k].fragment_mz_);
            in_bin = ((bits >> MZ_BIN_SHIFT) == id);
            ++cell_next[bits & (num_cells - 1)];
          }
          if (!in_bin)
          {
            #pragma omp critical (FragmentIndex_sortBinnedFragmentsByMz)
            binned = false;
            continue;
          }
          uint32_t position = 0;
          for (uint32_t& next : cell_next)
          {
            const uint32_t count = next;
            next = position;
            position += count;
          }
          scratch.resize(n);
          for (size_t k = 0; k < n; ++k) scratch[cell_next[std::bit_cast<uint32_t>(bin[k].fragment_mz_) & (num_cells - 1)]++] = bin[k];
          std::copy(scratch.begin(), scratch.begin() + n, bin);
        }
        catch (...)
        {
          error.keep();
        }
      }
      error.rethrow();
      return binned;
    }
  }

  void FragmentIndex::build(const std::vector<FASTAFile::FASTAEntry>& fasta_entries)
  {
    build(fasta_entries, {});
  }

  namespace
  {
    // Peptide-mass mode: the m/z ranges in which querySpectrumPeptideMasses_() looks entries up for the spectra the index
    // is built for (every charge, isotope error and modification shift of every searched spectrum), merged. An entry in
    // none of them is never looked up, so build() leaves it out: the index returns the same entries, in the same order,
    // for these spectra. Most entries lie in no range: a bit per m/z bin, set where a range overlaps the bin, rejects them
    // without a search, and a second bit, set where the bin lies inside a range, accepts most of the others; only the
    // entries of the bins at the ends of the ranges are looked up by binary search.
    struct EntryReach_
    {
      std::vector<std::pair<float, float>> ranges; ///< {lower bound, upper bound}, ascending, disjoint
      std::vector<uint64_t> touched;  ///< a bit per m/z bin: a range overlaps the bin
      std::vector<uint64_t> covered;  ///< a bit per m/z bin: the bin lies within a range
      double first_mz{0.0};           ///< lower end of bin 0
      double bins_per_da{0.0};
      size_t num_bins{0};
      bool active{false};             ///< whether entries are filtered at all

      // (mz - first_mz) * bins_per_da; the conversion to the bin number truncates, which is the floor for x >= 0. In double:
      // monotonic in mz, and exact to far below a bin for any float mz, so that an mz in a range gets a bin of the range.
      double positionOf(float mz) const { return (static_cast<double>(mz) - first_mz) * bins_per_da; }

      /// Merges the ranges collected so far and fills the bins; no range: nothing is reached, and no entry is kept.
      /// A range with a non-finite or reversed bound has no bin position: the filter stays inactive, every entry is kept.
      void finish()
      {
        for (const std::pair<float, float>& range : ranges)
        {
          if (!std::isfinite(range.first) || !std::isfinite(range.second) || !(range.first <= range.second))
          {
            active = false;
            ranges.clear();
            return;
          }
        }
        active = true;
        std::sort(ranges.begin(), ranges.end());
        size_t merged = 0;
        for (const std::pair<float, float>& range : ranges)
        {
          if (merged > 0 && range.first <= ranges[merged - 1].second) { ranges[merged - 1].second = std::max(ranges[merged - 1].second, range.second); }
          else { ranges[merged++] = range; }
        }
        ranges.resize(merged);
        num_bins = 0;
        if (ranges.empty()) return;
        first_mz = ranges.front().first;
        const double last_mz = ranges.back().second;
        // bins of 0.1 mDa, or wider so that there are at most 2^23 of them (1 MB per bit set; ~0.5 mDa over 4,500 Da): a
        // precursor window is tens to hundreds of them wide
        bins_per_da = std::min(10000.0, static_cast<double>(size_t{1} << 23) / std::max(last_mz - first_mz, 1.0));
        num_bins = static_cast<size_t>(positionOf(ranges.back().second)) + 1;
        touched.assign((num_bins + 63) / 64, 0);
        covered.assign((num_bins + 63) / 64, 0);
        for (const std::pair<float, float>& range : ranges)
        {
          const size_t first_bin = static_cast<size_t>(positionOf(range.first));
          const size_t last_bin = static_cast<size_t>(positionOf(range.second));
          for (size_t b = first_bin; b <= last_bin; ++b) touched[b >> 6] |= uint64_t{1} << (b & 63);
          // The bins from the second after the first to the second before the last lie within the range: the first bin
          // starts at or before the lower bound, so the second starts more than a bin's width after it, which covers
          // the rounding of positionOf() (far below a bin) with a whole bin to spare; likewise at the upper bound.
          for (size_t b = first_bin + 2; b + 2 <= last_bin; ++b) covered[b >> 6] |= uint64_t{1} << (b & 63);
        }
      }

      /// Whether @p mz lies in one of the ranges
      bool reaches(float mz) const
      {
        const double x = positionOf(mz);
        if (!(x >= 0.0) || x >= static_cast<double>(num_bins)) return false; // before the first range or after the last one
        const size_t bin = static_cast<size_t>(x);
        if (!((touched[bin >> 6] >> (bin & 63)) & 1)) return false;
        if ((covered[bin >> 6] >> (bin & 63)) & 1) return true;
        // the range that contains mz, if any, is the last one that starts at or before it (they are disjoint)
        auto it = std::upper_bound(ranges.begin(), ranges.end(), mz,
                                   [](float value, const std::pair<float, float>& range) { return value < range.first; });
        if (it == ranges.begin()) return false;
        --it;
        return mz <= it->second;
      }
    };
  } // namespace

  void FragmentIndex::build(const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                            const std::function<const MSExperiment*(Size)>& searched_spectra)
  {
      buildImpl_(fasta_entries, searched_spectra, nullptr, 0);
  }

  void FragmentIndex::validatePartition(const std::vector<FASTAFile::FASTAEntry>& db, Size batch, float width)
  {
    const auto require = [](bool condition, const char* message)
    {
      if (!condition) throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
    };
    require(batch > 0, "Mass routing requires a positive database:chunk_size");
    require(width >= 1, "Mass routing requires a positive mass bin width");
    require(deduplicate_, "Mass routing requires peptide:deduplicate=true");
    require(!is_peptide_mass_mode_, "Mass routing requires a fragment index");
    require(!isOpenSearchMode_(), "Mass routing requires a closed search");
    require(enzyme_specificity_ == EnzymaticDigestion::SPEC_FULL, "Mass routing requires full enzyme specificity");
    require(peptide_max_mass_ <= 10000, "Mass routing requires peptide:max_mass <= 10000");
    require(bool(EnzymaticDigestion::SimpleCleavageRule::parse(ProteaseDB::getInstance()->getEnzyme(digestion_enzyme_)->getRegEx())),
            "Mass routing requires a simple cleavage rule");
    for (const auto& entry : db) require(entry.sequence.size() <= 65535, "Protein exceeds peptide offset range");
    initModificationTables_();
    // Protein-terminal options require context-dependent ownership. Keep that search on the conventional path.
    auto check = [](const auto& slots)
    {
      for (const auto& slot : slots)
        if (slot.term_spec == ResidueModification::PROTEIN_N_TERM || slot.term_spec == ResidueModification::PROTEIN_C_TERM)
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Protein-terminal variable modifications require conventional partitioning");
    };
    check(variable_nterm_mods_);
    check(variable_cterm_mods_);
    for (const auto& slots : variable_mod_table_) check(slots);
  }

  void FragmentIndex::partition(const std::vector<FASTAFile::FASTAEntry>& db, Size batch, MassBins& bins)
  {
    validatePartition(db, batch, bins.width);
    const auto rule = EnzymaticDigestion::SimpleCleavageRule::parse(ProteaseDB::getInstance()->getEnzyme(digestion_enzyme_)->getRegEx());
    bins.counts.assign(bins.bin(peptide_max_mass_) + 1, 0);
    std::vector<std::vector<Peptide>> buffers(bins.counts.size());
    // Hold one descriptor at a time, independent of the precursor mass range.
    const auto flush = [&](Size i)
    {
      auto& buffer = buffers[i];
      if (buffer.empty()) return;
      std::ofstream out;
      out.exceptions(std::ios::badbit | std::ios::failbit);
      out.open(bins.path(i), std::ios::binary | (bins.counts[i] ? std::ios::app : std::ios::trunc));
      out.write(reinterpret_cast<const char*>(buffer.data()), buffer.size() * sizeof(Peptide));
      out.close();
      bins.counts[i] += buffer.size();
      buffer.clear();
    };
    // FASTA storage remains immutable. Full string equality resolves hash collisions.
    std::unordered_set<std::string_view> seen;
    std::vector<Size> sites;
    for (Size first = 0; first < db.size(); first += batch)
    {
      const Size last = std::min(first + batch, db.size());
      DigestBatch owners(last - first);
      for (Size p = first; p < last; ++p)
      {
        const auto& seq = db[p].sequence;
        if (seq.empty()) continue;
        auto& spans = owners[p - first];
        sites.clear();
        digestSimpleCleavage(*rule, seq, missed_cleavages_, peptide_min_length_, peptide_max_length_,
                             clip_nterm_methionine_, sites, spans);
        std::sort(spans.begin(), spans.end());
        spans.erase(std::remove_if(spans.begin(), spans.end(), [&](const auto& span)
        {
          return !seen.emplace(seq.data() + span.first, span.second).second;
        }), spans.end());
      }
      fi_peptides_.clear();
      enumerate_(db, first, last, &owners);
      for (const auto& peptide : fi_peptides_)
      {
        const auto i = bins.bin(peptide.precursor_mz_);
        auto& buffer = buffers.at(i);
        buffer.push_back(peptide);
        if (buffer.size() == 8192) flush(i);
      }
    }
    for (Size i = 0; i < buffers.size(); ++i) flush(i);
    std::vector<Peptide>().swap(fi_peptides_);
  }

  std::vector<Size> FragmentIndex::routes(const MSSpectrum& spectrum, const MassBins& bins) const
  {
    std::vector<Size> result;
    if (spectrum.getPrecursors().size() != 1 || spectrum.empty()) return result;
    const auto& precursor = spectrum.getPrecursors().front();
    std::vector<uint16_t> charges;
    precursorCharges(precursor, min_precursor_charge_, max_precursor_charge_, charges, search_outside_charges_);
    for (auto z : charges)
    {
      const float mass = static_cast<float>(precursor.getMZ()) * z - ((z - 1) * Constants::PROTON_MASS_U);
      for (int iso = min_isotope_error_; iso <= max_isotope_error_; ++iso)
      {
        const float m = mass + static_cast<float>(iso) * static_cast<float>(Constants::C13C12_MASSDIFF_U);
        const auto bounds = computeMassWindow_(m);
        const float lo = std::max<float>(m + bounds.first - 0.002f, peptide_min_mass_);
        const float hi = std::min<float>(m + bounds.second + 0.002f, peptide_max_mass_);
        if (!(lo <= hi)) continue;
        for (Size b = bins.bin(lo); b <= bins.bin(hi); ++b) if (bins.counts.at(b)) result.push_back(b);
      }
    }
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
  }

  void FragmentIndex::buildBin(const std::vector<FASTAFile::FASTAEntry>& db, const MassBins& bins, Size bin)
  {
    buildImpl_(db, {}, &bins, bin);
    // This subset has no record of duplicate occurrences in the global FASTA.
    // Always use full PeptideIndexing for protein provenance.
    protein_lengths_.clear();
    if (bins.scheduled && !bucket_min_mz_.empty())
    {
      // Mark half-open spans of bucket minima. Queries outside the directory
      // (including electron-ion queries) retain the full-range lookup.
      Size cursor = 0;
      for (Size edge = 0; edge <= 8192; ++edge)
      {
        while (cursor < bucket_min_mz_.size() && bucket_min_mz_[cursor] < edge) ++cursor;
        bucket_directory_.push_back(cursor);
      }
    }
  }

  void FragmentIndex::buildImpl_(const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                 const std::function<const MSExperiment*(Size)>& searched_spectra,
                                 const MassBins* bins, Size bin)
  {
      // A rebuild replaces the previous database. generatePeptides() appends, so stale
      // peptides would otherwise be kept and their coordinates interpreted against the
      // new FASTA. Also leaves isBuild() false if this build throws.
      clear();
      protein_lengths_.reserve(fasta_entries.size());
      for (const auto& e : fasta_entries)
      {
        // Peptide coordinates (start offset, length) are stored as 16-bit values in
        // Peptide::sequence_, so a FASTA entry must not exceed 65535 residues. Beyond that,
        // the start-offset cast to uint16_t in generatePeptides()/generateMothers_ would
        // wrap modulo 65536 and silently index fragments from the wrong subsequence. Fail loud
        // instead: long metaproteomic contigs / six-frame-translated frames must be split first.
        if (e.sequence.size() > std::numeric_limits<uint16_t>::max())
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "FragmentIndex: FASTA entry '" + e.identifier + "' has " + std::to_string(e.sequence.size())
            + " residues, exceeding the supported maximum of 65535 (peptide offsets are stored as 16-bit). "
            "Split long contigs / six-frame-translated frames into windows of at most 65535 residues "
            "(with overlap >= peptide:max_size so no peptide is lost across a split) before building the index.");
        }
        protein_lengths_.push_back(static_cast<uint32_t>(e.sequence.size()));
      }

      if (bins)
      {
        static_assert(std::is_trivially_copyable_v<Peptide>);
        initResidueMassTable_();
        initModificationTables_();
        // Every base sequence has one global owner. Within it a mask is an exact
        // key if each site's alternatives have different renderings. No formatted
        // string comparisons are then needed at index construction or merge time.
        auto injective = [](const auto& slots, const ResidueModification* fixed)
        {
          std::set<std::string> tokens;
          if (fixed) tokens.insert(fixed->toString());
          for (const auto& slot : slots)
            if (!tokens.insert(slot.mod_ptr->toString()).second) return false;
          return true;
        };
        unique_keys_ = bins->compact && injective(variable_nterm_mods_, fixed_nterm_mod_ptr_)
          && injective(variable_cterm_mods_, fixed_cterm_mod_ptr_);
        for (Size i = 0; unique_keys_ && i < variable_mod_table_.size(); ++i)
        {
          // A residue-specific terminal slot can render like a generic terminal
          // slot. Keep exact deduplication whenever those tables can overlap.
          const auto& slots = variable_mod_table_[i];
          unique_keys_ = injective(slots, fixed_mod_ptrs_[i]) &&
            std::none_of(slots.begin(), slots.end(), [](const auto& slot)
            {
              return slot.term_spec != ResidueModification::ANYWHERE;
            });
        }
        fi_peptides_.resize(bins->counts.at(bin));
        if (!fi_peptides_.empty())
        {
          std::ifstream input;
          input.exceptions(std::ios::badbit | std::ios::failbit);
          input.open(bins->path(bin), std::ios::binary);
          input.read(reinterpret_cast<char*>(fi_peptides_.data()), fi_peptides_.size() * sizeof(Peptide));
        }
        sortGenerated_();
      }
      else generatePeptides(fasta_entries);
      // Peptide-mass mode: the entries carry the modification sites of their prefix in the bits the mother indices leave free
      entry_sites_ = is_peptide_mass_mode_ && fi_peptides_.size() <= size_t(ENTRY_MOTHER_MASK_) + 1;

      const bool has_modifications = !(modifications_fixed_.empty() && modifications_variable_.empty());

      OPENMS_LOG_INFO << "Generating fragments..." << std::endl;

      // The fragments are generated twice: the first pass counts them per m/z bin, the second writes each
      // one straight to its place in fi_fragments_ / electron_fragments_, which end up partitioned into
      // ascending m/z bins as sortAndBucketFragments_() wants them - no intermediate copy of the fragments.
      // Both passes work on the same portions of the peptides (fixed, independent of the number of
      // threads); in every bin a portion writes behind the portions before it, so that a bin is filled
      // in ascending peptide order.
      // The bins start at fragment_min_mz_, but not below 1 Th (no singly charged ion is lighter), and end
      // at fragment_max_mz_ or after MAX_MZ_BINS bins. A fragment outside of them would be put into the last
      // bin and leave the order to the general way of sortAndBucketFragments_(), as does the single bin
      // used if the limits allow for no fragment in any bin.
      // Peptide-mass mode: the entries are the (M+H)+ of the prefixes of the mothers that, shifted by a sum of variable
      // modification deltas (mod_shifts_), can lie in [peptide:min_mass, peptide:max_mass]. querySpectrumPeptideMasses_()
      // checks the mass of every peptidoform; the margin only covers float rounding.
      const float entry_min_mz = static_cast<float>(static_cast<double>(peptide_min_mass_) - max_mod_shift_ - 0.01);
      const float entry_max_mz = static_cast<float>(static_cast<double>(peptide_max_mass_) - min_mod_shift_ + 0.01);
      const float lowest_mz = std::max(is_peptide_mass_mode_ ? entry_min_mz : fragment_min_mz_, 1.0f);
      const float highest_mz = is_peptide_mass_mode_ ? entry_max_mz : fragment_max_mz_;
      const bool binnable = (lowest_mz <= highest_mz);
      const uint32_t first_bin = binnable ? mzBinFrom(lowest_mz, 0, MZ_BIN_END) : 0;
      const uint32_t last = binnable ? mzBinFrom(highest_mz, first_bin, MAX_MZ_BINS - 1) : 0; // last bin, counted from first_bin
      const size_t num_bins = size_t(last) + 1;
      const size_t portion_size = std::max<size_t>(4 * num_bins, 1024); // peptides; the tables below take 2 bytes per peptide

      // Peptide-mass mode: the prefix entries are stored packed (entry_words_ + entry_lengths_, 5 bytes per entry; see the
      // design note in FragmentIndex.h) when every prefix length fits in a byte and no bin merges several true bins (then
      // sortPackedEntries_() reproduces the order sortBinnedFragmentsByMz() gives Fragments, bin by bin, from recomputed
      // masses). Decided here, before the passes: otherwise the entries are 8-byte Fragments as before.
      const uint32_t highest_bin = binnable ? (std::bit_cast<uint32_t>(highest_mz) >> MZ_BIN_SHIFT) : 0; // not clamped to MAX_MZ_BINS
      packed_entries_ = is_peptide_mass_mode_ && binnable && peptide_max_length_ >= 1 && peptide_max_length_ <= 255
                        && highest_bin < MZ_BIN_END && highest_bin - first_bin < MAX_MZ_BINS;
      if (is_peptide_mass_mode_)
      {
        OPENMS_LOG_INFO << "[FragmentIndex] Prefix entries: " << (packed_entries_ ? "packed, 5 bytes each (mother index + prefix length)"
                                                                                  : "8 bytes each (mother index + float mass)") << std::endl;
      }

      // peptide:deduplicate - protein occurrences are not distinct peptide hypotheses: of every peptidoform
      // (reconstructModifiedSequence(...).toString()) only the first entry is kept. The protein occurrences of the others
      // are recorded (getRemovedOccurrences()), so that getProteinOccurrences() still lists every protein occurrence,
      // including target/decoy shared sequences. Peptide-mass entries are mother peptides with different anchors, not scored
      // forms.
      // The entries of a peptidoform normally have equal residues and bitwise equal precursor_mz_ (generatePeptides()
      // adds the same masses in the same order), so they lie in one run of equal precursor_mz_. The first pass meets
      // them one after the other, their sequences in the cache, and keeps the first entry of every peptidoform
      // (samePeptidoform_()): its portions start at runs, and each moves its kept entries to its front, in place
      // (fresh memory would cost more page faults than the comparisons cost time). The portions are then closed up,
      // and the second pass works on what is left of each. Otherwise (a modification configured fixed and variable,
      // or alike rendered ones of different mass or residue) the rendered strings are compared beforehand.
      const bool deduplicate_requested = deduplicate_ && !unique_keys_ && !is_peptide_mass_mode_;
      const PeptidoformRendering_ rendering = deduplicate_requested ? peptidoformRendering_() : PeptidoformRendering_{};
      const bool deduplicate_by_string = deduplicate_requested && !rendering.runs_hold_peptidoforms;
      if (deduplicate_by_string)
      {
        const Size removed = deduplicateByString_(fasta_entries);
        OPENMS_LOG_INFO << "Collapsed " << removed << " repeated peptidoform occurrences." << std::endl;
      }

      // Peptides that no spectrum can reach need no fragments (the open search windows reach nearly all peptides).
      // After the deduplication by strings: equal renderings may have different precursor m/z there, so the kept
      // entry of a peptidoform has to be chosen among all of its entries, not only among those in a window. The
      // deduplication in runs of equal precursor m/z below keeps or drops a run as a whole and may follow.
      // Peptide-mass mode: the mothers all stay (the entries refer to them by index); the entries no spectrum can reach
      // are left out instead (entry_reach below).
      const MSExperiment* spectra = nullptr;
      if (searched_spectra && !isOpenSearchMode_()) { spectra = searched_spectra(fi_peptides_.size() + span_repeat_entries_); }
      if (spectra && !is_peptide_mass_mode_) { keepPeptidesInPrecursorWindows_(*spectra); }
      // After searched_spectra(), which may change the threads of this thread (ProSE gives back the threads of a spectra
      // reader that it waited for)
#ifdef _OPENMP
      const int num_threads = omp_get_max_threads();
#else
      const int num_threads = 1;
#endif

      // Peptide-mass mode: the m/z ranges of the entries that querySpectrumPeptideMasses_() looks up for the spectra. For
      // every precursor window [lo, hi] of a spectrum (in the query's float arithmetic; a NaN or infinite bound or no searched
      // spectrum leaves every entry in) and every shift s of mod_shifts_, the query looks the entries in [lo - s - margin, hi - s + margin]
      // up; widened here by a margin of its own for a different rounding of the same expressions (an entry kept needlessly
      // costs memory only, an entry left out wrongly would change the results). The windows are merged first: the charges
      // and isotope errors of neighbouring precursors overlap, and the margin of a merged window, computed from its wider
      // bounds, is at least that of each window in it (the expressions are monotonic in their operands).
      EntryReach_ entry_reach;
      if (spectra && is_peptide_mass_mode_)
      {
        std::vector<std::pair<float, float>> windows;
        if (precursorWindows_(*spectra, false, windows))
        {
          size_t merged = 0;
          for (const std::pair<float, float>& window : windows)
          {
            if (merged > 0 && window.first <= windows[merged - 1].second) { windows[merged - 1].second = std::max(windows[merged - 1].second, window.second); }
            else { windows[merged++] = window; }
          }
          windows.resize(merged);
          entry_reach.ranges.reserve(windows.size() * mod_shifts_.size());
          for (const auto& [lo, hi] : windows)
          {
            // the look-up bounds of querySpectrumPeptideMasses_()
            const float margin = 8.0f * std::numeric_limits<float>::epsilon() * std::max(std::abs(lo), std::abs(hi)) + 1.5e-4f;
            for (const ModShift_& shift : mod_shifts_)
            {
              const float s = static_cast<float>(shift.sigma);
              const float range_lo = lo - s - margin;
              const float range_hi = hi - s + margin;
              entry_reach.ranges.emplace_back(range_lo - (1e-3f + 1e-6f * std::fabs(range_lo)), range_hi + (1e-3f + 1e-6f * std::fabs(range_hi)));
            }
          }
          entry_reach.finish();
        }
      }
      size_t unreachable_entries = 0; // left out in the counting pass
      const bool deduplicate = deduplicate_requested && !deduplicate_by_string;
      const size_t num_peptides = fi_peptides_.size();
      const SignedSize num_portions = static_cast<SignedSize>((num_peptides + portion_size - 1) / portion_size);

      // Per portion and bin: the number of fragments (first pass), then the position of the next one (second pass)
      vector<size_t> positions(num_portions * num_bins, 0);
      vector<size_t> electron_positions(electron_ions_ ? num_portions * num_bins : 0, 0); // ions:electron_ions

      // What generateFragments...() write to in the first and in the second pass
      // The 3-argument emplace_back() takes a prefix entry of the peptide-mass mode (word, mass, prefix length); only the
      // packed writer keeps the length.
      struct BinCounter
      {
        size_t* count;
        uint32_t first_bin, last;
        void emplace_back(UInt32 /*peptide_idx*/, float mz) { ++count[mzBinFrom(mz, first_bin, last)]; }
        void emplace_back(UInt32 /*word*/, float mz, size_t /*length*/) { ++count[mzBinFrom(mz, first_bin, last)]; }
        void flush() {}
      };
      struct BinWriter
      {
        Fragment* destination;
        size_t* next;
        uint32_t first_bin, last;
        // The fragments are collected here and placed a buffer at a time, in the order of their arrival
        // (the scattered writes are faster in a loop of their own than mixed into the generation)
        enum : size_t { capacity = 1024 };
        size_t size = 0;
        Fragment buffer[capacity];
        void emplace_back(UInt32 peptide_idx, float mz)
        {
          buffer[size++] = Fragment(peptide_idx, mz);
          if (size == capacity) flush();
        }
        void emplace_back(UInt32 word, float mz, size_t /*length*/) { emplace_back(word, mz); }
        void flush()
        {
          for (size_t k = 0; k < size; ++k) destination[next[mzBinFrom(buffer[k].fragment_mz_, first_bin, last)]++] = buffer[k];
          size = 0;
        }
      };
      // packed_entries_: writes the word and the length of a prefix entry to entry_words_ / entry_lengths_ at the place
      // its mass has in the bins; the mass itself is not stored (sortPackedEntries_() recomputes it)
      struct PackedBinWriter
      {
        PackedBinWriter(EntryWord* words_, EntryLength* lengths_, size_t* next_, uint32_t first_bin_, uint32_t last_) :
          words(words_), lengths(lengths_), next(next_), first_bin(first_bin_), last(last_) {}
        EntryWord* words;
        EntryLength* lengths;
        size_t* next;
        uint32_t first_bin, last;
        enum : size_t { capacity = 1024 };
        size_t size = 0;
        UInt32 buffer_word[capacity];
        float buffer_mz[capacity];
        uint8_t buffer_length[capacity];
        // Fragments of the normal path: never generated in peptide-mass mode (the sink exists there only)
        void emplace_back(UInt32 /*peptide_idx*/, float /*mz*/) {}
        void emplace_back(UInt32 word, float mz, size_t length)
        {
          buffer_word[size] = word;
          buffer_mz[size] = mz;
          buffer_length[size] = static_cast<uint8_t>(length); // <= peptide:max_size <= 255 (the condition of packed_entries_)
          if (++size == capacity) flush();
        }
        void flush()
        {
          for (size_t k = 0; k < size; ++k)
          {
            const size_t position = next[mzBinFrom(buffer_mz[k], first_bin, last)]++;
            words[position].word_ = buffer_word[k];
            lengths[position].length_ = buffer_length[k];
          }
          size = 0;
        }
      };

      // Residue masses with the fixed modifications included, for peptides without variable modifications.
      // They yield the same fragment masses as the array of per-residue deltas used otherwise: with that,
      // the generator adds the delta to the residue mass (the sum stored here) or, for a residue without
      // fixed modification, +0.0, which leaves the mass as it is (no mass in the table is -0.0).
      fixed_residue_masses_ = residue_mass_table_;
      for (size_t aa = 0; aa < fixed_residue_masses_.size(); ++aa)
      {
        if (fixed_mod_deltas_[aa] != 0.0) fixed_residue_masses_[aa] += fixed_mod_deltas_[aa];
      }

      // Unified fragment generation path for all cases.
      // For modified peptides: reconstruct per-residue deltas from bitmask + mod tables.
      // No AASequence construction, no ModifiedPeptideGenerator.
      // mod_masses: buffer for the per-residue mass deltas, kept by the caller (no allocation per peptide)
      // unreachable: counts the entries left out because no spectrum reaches them (peptide-mass mode)
      const auto generate_fragments_of = [&](const size_t peptide_idx, vector<double>& mod_masses, auto& fragment_sink, auto& electron_sink,
                                             size_t& unreachable)
      {
        const Peptide& pep = fi_peptides_[peptide_idx];
        const char* seq_ptr = fasta_entries[pep.protein_idx].sequence.c_str() + pep.sequence_.first;
        size_t seq_len = pep.sequence_.second;

        if (is_peptide_mass_mode_)
        {
          // mother: one entry per prefix that the query can realize (that passes peptide:motif) and that a searched
          // spectrum reaches (entry_reach), holding its (M+H)+ with fixed modifications (the mass generatePeptides() would
          // give the unmodified peptide) and, with entry_sites_, an upper bound of its variable modification sites
          // (buildModSlots_() makes at most one slot per terminal modification and per modification of each residue)
          uint32_t sites = static_cast<uint32_t>(variable_nterm_mods_.size() + variable_cterm_mods_.size());
          forEachPrefixMass_(seq_ptr, seq_len, [&](size_t length, double mass)
          {
            sites += static_cast<uint32_t>(variable_mod_table_[static_cast<unsigned char>(seq_ptr[length - 1])].size());
            const float mz = static_cast<float>(mass);
            if (length >= peptide_min_length_ && mz >= entry_min_mz && mz <= entry_max_mz && matchesMotif_(seq_ptr, length))
            {
              // the same test in both passes: a function of the mass alone
              if (entry_reach.active && !entry_reach.reaches(mz))
              {
                ++unreachable;
                return true;
              }
              const UInt32 entry = entry_sites_
                ? (static_cast<UInt32>(peptide_idx) | (std::min(sites, ENTRY_MAX_SITES_) << ENTRY_SITES_SHIFT_))
                : static_cast<UInt32>(peptide_idx);
              fragment_sink.emplace_back(entry, mz, length);
            }
            return true;
          });
        }
        else if (!has_modifications || pep.mod_bitmask_ == 0)
        {
          // No modifications or unmodified variant: just fixed mod deltas (if any)
          generatePeptidoformFragments_(fragment_sink, electron_sink, seq_ptr, seq_len, static_cast<UInt32>(peptide_idx),
                                        0, nullptr, 0, mod_masses);
        }
        else
        {
          // Variable modifications active: the slots of the bitmask
          const string& prot_seq = fasta_entries[pep.protein_idx].sequence;
          bool is_prot_nterm = isProteinNTerminal_(prot_seq, pep.sequence_.first);
          bool is_prot_cterm = (pep.sequence_.first + seq_len == prot_seq.size());
          ModSlot slots[MAX_MOD_SLOTS];
          size_t n_slots = buildModSlots_(seq_ptr, seq_len, slots, is_prot_nterm, is_prot_cterm);
          generatePeptidoformFragments_(fragment_sink, electron_sink, seq_ptr, seq_len, static_cast<UInt32>(peptide_idx),
                                        pep.mod_bitmask_, slots, n_slots, mod_masses);
        }
      };

      // Portion p takes the peptides [portion_start[p], portion_start[p + 1]). With deduplication, the first pass's
      // portions start at the first run of equal precursor_mz_ that begins at or after their nominal start.
      vector<size_t> portion_start(num_portions + 1, num_peptides);
      for (SignedSize portion = 0; portion < num_portions; ++portion)
      {
        size_t start = static_cast<size_t>(portion) * portion_size;
        while (deduplicate && start > 0 && start < num_peptides && fi_peptides_[start].precursor_mz_ == fi_peptides_[start - 1].precursor_mz_) ++start;
        portion_start[portion] = start;
      }
      vector<size_t> kept_count(deduplicate ? num_portions : 0); // first pass: entries kept of each portion
      // First pass: the entries each portion removed, with the position of their kept entry within the portion,
      // in the order met (getRemovedOccurrences())
      vector<vector<RemovedOccurrence>> removed_of_portion(deduplicate ? num_portions : 0);
      // Key of a peptide within its run: a hash of its length and of up to 8 residues after the first and before the
      // last one, and of its active modification slots where these name the peptidoform (the same residues give the
      // same slots, and no two variable modifications render alike). Equal peptidoforms agree in them, the peptides
      // of a run mostly differ in them (distinct ones of one composition, or the sites of a modification). 32 bits,
      // so that the comparison with all keys of a run vectorises; equal keys are only candidates.
      const bool key_has_slots = !rendering.slots_depend_on_context && rendering.unique_variable_renderings;
      const auto runKey = [&fasta_entries, key_has_slots](const Peptide& peptide)
      {
        uint64_t residues = 0;
        const size_t length = peptide.sequence_.second;
        const char* sequence = fasta_entries[peptide.protein_idx].sequence.data() + peptide.sequence_.first;
        if (length >= sizeof(residues) + 2) std::memcpy(&residues, sequence + 1, sizeof(residues));
        else if (length > 2) std::memcpy(&residues, sequence + 1, length - 2);
        const uint64_t slots = key_has_slots ? peptide.mod_bitmask_ : 0;
        const uint64_t mixed = (residues ^ (static_cast<uint64_t>(length) << 48)) * 0x9E3779B97F4A7C15ull + slots * 0xC2B2AE3D27D4EB4Full;
        return static_cast<uint32_t>(mixed >> 32);
      };

      // One pass over all peptides (first_pass: the counting one); make_sink(electron ions?, table row of the portion)
      // returns what a set of fragments is written to. The peptides are sorted by mass and heavier ones have more
      // fragments: the portions are handed out one by one so that all threads stay busy.
      const auto generate_fragments = [&](const auto make_sink, const bool first_pass)
      {
        RegionError error;
        #pragma omp parallel
        {
          vector<double> mod_masses;
          vector<uint32_t> run_keys;           // keys of the kept entries of the current run
          vector<Peptide> run_entries;         // the kept entries of the current run
          vector<UInt32> run_positions;        // their positions within the portion's kept entries
          vector<uint32_t> tokens_a, tokens_b; // samePeptidoform_()
          // the kept entries of a long run by key: a chained table sized from the run's length (head per slot, next per entry)
          vector<uint32_t> run_heads, run_next;
          int run_shift = 0;
          size_t run_length = 0;
          constexpr size_t long_run = 64;
          size_t unreachable = 0;
          const size_t size = fi_peptides_.size();
          #pragma omp for schedule(dynamic)
          for (SignedSize portion = 0; portion < num_portions; ++portion)
          try
          {
            auto fragment_sink = make_sink(false, positions.data() + portion * num_bins);
            auto electron_sink = make_sink(true, electron_positions.empty() ? nullptr : electron_positions.data() + portion * num_bins);
            const size_t begin = portion_start[portion];
            const size_t end = portion_start[portion + 1];
            const bool deduplicating = deduplicate && first_pass;
            // Deduplicating portions rewrite their entries: look ahead only within the own portion then.
            const size_t ahead_end = deduplicating ? end : size;
            size_t kept = 0;
            for (size_t peptide_idx = begin; peptide_idx < end; ++peptide_idx)
            {
              // Sorted by mass, the peptides come from the proteins in no order: fetch the sequences of the
              // next ones (first the string object, then its characters) while this one is worked on
              if (peptide_idx + 16 < ahead_end)
              {
                prefetchForRead(&fasta_entries[fi_peptides_[peptide_idx + 16].protein_idx].sequence, 0);
                const Peptide& ahead = fi_peptides_[peptide_idx + 8];
                prefetchForRead(fasta_entries[ahead.protein_idx].sequence.data(), ahead.sequence_.first);
              }
              if (!deduplicating)
              {
                generate_fragments_of(peptide_idx, mod_masses, fragment_sink, electron_sink, unreachable);
                continue;
              }
              const Peptide peptide = fi_peptides_[peptide_idx];
              if (peptide_idx == begin || peptide.precursor_mz_ != run_entries.front().precursor_mz_)
              {
                run_keys.clear();
                run_entries.clear();
                run_positions.clear();
                // the run's length (a sequential look at the masses; a run lies in one portion) sizes its table
                size_t run_end = peptide_idx + 1;
                while (run_end < end && fi_peptides_[run_end].precursor_mz_ == peptide.precursor_mz_) ++run_end;
                run_length = run_end - peptide_idx;
                if (run_length > long_run)
                {
                  run_shift = 64 - static_cast<int>(std::bit_width(2 * run_length));
                  run_heads.assign(size_t(1) << (64 - run_shift), UINT32_MAX);
                  run_next.clear();
                }
              }
              const uint32_t key = runKey(peptide);
              // Long runs are mostly distinct peptides of one composition: test all keys at once, without branches,
              // and compare entries only where a key matches.
              bool candidate = false;
              if (run_length <= long_run) { for (const uint32_t earlier : run_keys) candidate |= (earlier == key); }
              size_t repeated = run_keys.size(); // the kept entry this one repeats, if any
              for (size_t k = 0; candidate && k < run_keys.size(); ++k)
              {
                if (run_keys[k] == key && samePeptidoform_(run_entries[k], peptide, fasta_entries, rendering, tokens_a, tokens_b))
                {
                  repeated = k;
                  break;
                }
              }
              if (run_length > long_run)
              {
                // the site isomers of a phosphopeptide make runs of hundreds: the keys of a long run in a hash table
                // (all pairs would cost quadratic time; at most one kept entry can be the one this entry repeats)
                const size_t slot = static_cast<size_t>((uint64_t(key) * 0x9E3779B97F4A7C15ull) >> run_shift);
                for (uint32_t k = run_heads[slot]; k != UINT32_MAX; k = run_next[k])
                {
                  if (run_keys[k] == key && samePeptidoform_(run_entries[k], peptide, fasta_entries, rendering, tokens_a, tokens_b))
                  {
                    repeated = k;
                    break;
                  }
                }
                if (repeated == run_keys.size())
                {
                  run_next.push_back(run_heads[slot]);
                  run_heads[slot] = static_cast<uint32_t>(run_keys.size());
                }
              }
              if (repeated < run_keys.size())
              {
                removed_of_portion[portion].push_back({run_positions[repeated], peptide.protein_idx, peptide.sequence_.first});
                continue;
              }
              run_keys.push_back(key);
              run_entries.push_back(peptide);
              run_positions.push_back(static_cast<UInt32>(kept));
              fi_peptides_[begin + kept] = peptide; // at or before peptide_idx
              generate_fragments_of(begin + kept, mod_masses, fragment_sink, electron_sink, unreachable); // the counter ignores the index
              ++kept;
            }
            if (deduplicating) kept_count[portion] = kept;
            fragment_sink.flush();
            electron_sink.flush();
          }
          catch (...)
          {
            error.keep();
          }
          if (first_pass)
          {
            #pragma omp atomic
            unreachable_entries += unreachable;
          }
        }
        error.rethrow();
      };

      // First pass: count
      generate_fragments([&](bool /*electron*/, size_t* count) { return BinCounter{count, first_bin, last}; }, true);

      if (deduplicate)
      {
        // Close up the portions: the kept entries of each are numbered on from those of the portions before. Each
        // portion moves to the left, onto kept entries of earlier portions only, after these have moved: in waves, a
        // portion one wave after the latest of the portions whose entries it covers.
        const vector<size_t> source = portion_start;
        for (SignedSize portion = 0; portion < num_portions; ++portion)
        {
          portion_start[portion + 1] = portion_start[portion] + kept_count[portion];
        }
        const size_t kept_total = portion_start[num_portions];
        vector<int> wave(num_portions, -1); // -1: stays
        int num_waves = 0;
        for (SignedSize portion = 0; portion < num_portions; ++portion)
        {
          const size_t to = portion_start[portion];
          if (kept_count[portion] == 0 || to == source[portion]) continue;
          int w = 0;
          for (SignedSize q = portion - 1; q >= 0 && source[q] + kept_count[q] > to; --q)
          {
            if (wave[q] >= 0 && source[q] < to + kept_count[portion]) w = std::max(w, wave[q] + 1);
          }
          wave[portion] = w;
          num_waves = std::max(num_waves, w + 1);
        }
        // the portions of each wave (a loop over all portions per wave cost seconds: thousands of waves)
        vector<vector<SignedSize>> portions_of_wave(num_waves);
        for (SignedSize portion = 0; portion < num_portions; ++portion)
        {
          if (wave[portion] >= 0) portions_of_wave[wave[portion]].push_back(portion);
        }
        for (int w = 0; w < num_waves; ++w)
        {
          const vector<SignedSize>& in_wave = portions_of_wave[w];
          #pragma omp parallel for schedule(dynamic) if (in_wave.size() > 1)
          for (SignedSize k = 0; k < static_cast<SignedSize>(in_wave.size()); ++k)
          {
            const SignedSize portion = in_wave[k];
            const auto from = fi_peptides_.begin() + source[portion];
            std::copy(from, from + kept_count[portion], fi_peptides_.begin() + portion_start[portion]);
          }
        }
        OPENMS_LOG_INFO << "Collapsed " << (num_peptides - kept_total) << " repeated peptidoform occurrences." << std::endl;
        fi_peptides_.erase(fi_peptides_.begin() + kept_total, fi_peptides_.end());
        // The storage of the removed entries back if they were many (a redundant database: the repeated spans that
        // generatePeptides() did not collapse). The kept entries are copied as generatePeptides() merges them.
        if (num_peptides - kept_total > num_peptides / 4)
        {
          vector<Peptide> kept(kept_total); // (Peptide() writes nothing)
          adviseHugePages(kept);
          #pragma omp parallel for schedule(static, 1)
          for (int t = 0; t < num_threads; ++t)
          {
            const size_t from = kept_total * t / num_threads, to = kept_total * (t + 1) / num_threads;
            std::copy(fi_peptides_.begin() + from, fi_peptides_.begin() + to, kept.begin() + from);
          }
          releasePagesInParallel(fi_peptides_);
          fi_peptides_.swap(kept);
        }

        // The removed occurrences under the final index of their kept entry, in index order; stable, so that the
        // occurrences of an entry stay in the order met. A run, and so every kept entry with its repeats, lies in one
        // portion, and the portions hold ascending ranges of the index: they are sorted each on its own.
        vector<size_t> removed_start(num_portions + 1, 0);
        for (SignedSize portion = 0; portion < num_portions; ++portion)
        {
          removed_start[portion + 1] = removed_start[portion] + removed_of_portion[portion].size();
        }
        removed_occurrences_.clear();
        removed_occurrences_.resize(removed_start[num_portions]);
        #pragma omp parallel for schedule(dynamic)
        for (SignedSize portion = 0; portion < num_portions; ++portion)
        {
          vector<RemovedOccurrence>& removed = removed_of_portion[portion];
          for (RemovedOccurrence& occurrence : removed) occurrence.peptide_idx += static_cast<UInt32>(portion_start[portion]);
          std::stable_sort(removed.begin(), removed.end(),
                           [](const RemovedOccurrence& a, const RemovedOccurrence& b) { return a.peptide_idx < b.peptide_idx; });
          std::copy(removed.begin(), removed.end(), removed_occurrences_.begin() + removed_start[portion]);
          vector<RemovedOccurrence>().swap(removed);
        }
      }

      // Turn the counts into the position at which each portion fills each bin; returns the number of fragments
      const auto counts_to_positions = [num_bins](vector<size_t>& table)
      {
        vector<size_t> bin_position(num_bins, 0);
        for (size_t row = 0; row < table.size(); row += num_bins)
        {
          for (size_t bin = 0; bin < num_bins; ++bin) bin_position[bin] += table[row + bin];
        }
        size_t total = 0;
        for (size_t& position : bin_position)
        {
          const size_t count = position;
          position = total;
          total += count;
        }
        for (size_t row = 0; row < table.size(); row += num_bins)
        {
          for (size_t bin = 0; bin < num_bins; ++bin)
          {
            const size_t count = table[row + bin];
            table[row + bin] = bin_position[bin];
            bin_position[bin] += count;
          }
        }
        return total;
      };
      // Fragment's default constructor leaves the new elements uninitialised: the second pass writes them first
      // (so do EntryWord's and EntryLength's)
      const size_t num_entries = counts_to_positions(positions);
      // packed_entries_: where each bin starts (the positions of the first portion, before the second pass advances
      // them), for the sort by bin
      vector<size_t> bin_start;
      if (packed_entries_)
      {
        bin_start.assign(num_bins, 0); // (no table without peptides: every bin starts at 0 and is empty)
        if (!positions.empty()) std::copy(positions.begin(), positions.begin() + num_bins, bin_start.begin());
        bin_start.push_back(num_entries);
        entry_words_.resize(num_entries);
        entry_lengths_.resize(num_entries);
        adviseHugePages(entry_words_);
        adviseHugePages(entry_lengths_);
      }
      else
      {
        fi_fragments_.resize(num_entries);
        adviseHugePages(fi_fragments_);
      }
      electron_fragments_.resize(counts_to_positions(electron_positions));
      adviseHugePages(electron_fragments_);
      if (entry_reach.active)
      {
        // num_entries counts the kept prefix entries in either representation (packed or Fragment)
        OPENMS_LOG_INFO << "The precursor windows of the spectra reach " << num_entries << " of "
                        << (num_entries + unreachable_entries) << " prefix entries." << std::endl;
      }

      // Second pass: write
      if (packed_entries_)
      {
        generate_fragments([&](bool /*electron*/, size_t* next)
        {
          // the electron sink receives nothing in peptide-mass mode (it gets no table row either)
          return PackedBinWriter(entry_words_.data(), entry_lengths_.data(), next, first_bin, last);
        }, false);
      }
      else
      {
        generate_fragments([&](bool electron, size_t* next)
        {
          return BinWriter{(electron ? electron_fragments_ : fi_fragments_).data(), next, first_bin, last};
        }, false);
      }

      OPENMS_LOG_INFO << "Sorting fragments..." << std::endl;

      // Empty database (no peptide passed length / mass / motif filters): nothing to bucket.
      // Mark as built and return — guards against the OMP loop below dividing by zero
      // when bucketsize_ becomes 0. This is a real risk for immunopeptidomics FASTAs that
      // contain entries shorter than peptide:min_size.
      if (fi_fragments_.empty() && electron_fragments_.empty() && entry_words_.empty())
      {
        bucketsize_ = 1; // keep non-zero to preserve bucket-walking loop invariants
        OPENMS_LOG_INFO << "[FragmentIndex] No fragments generated — index is empty." << std::endl;
        is_build_ = true;
        return;
      }

      bucketsize_ = computeBucketSize_(fi_fragments_.size());
      OPENMS_LOG_INFO << "Creating DB with bucket_size " << bucketsize_ << endl;

      if (is_peptide_mass_mode_ && packed_entries_)
      {
        // As below, for the packed entries: sorted within their bins from recomputed masses (no bin merges several true
        // bins, see the condition of packed_entries_, so the bins are the sorted order's partition)
        sortPackedEntries_(fasta_entries, bin_start, first_bin);
        bucket_min_mz_.resize((entry_words_.size() + bucketsize_ - 1) / bucketsize_);
        const SignedSize num_buckets = static_cast<SignedSize>(bucket_min_mz_.size());
        #pragma omp parallel for schedule(static)
        for (SignedSize b = 0; b < num_buckets; ++b) bucket_min_mz_[b] = packedEntryMz_(static_cast<size_t>(b) * bucketsize_, fasta_entries);
      }
      else if (is_peptide_mass_mode_)
      {
        // querySpectrumPeptideMasses_() looks the prefix masses up by binary search in the whole index, sorted by m/z (the
        // buckets are not ordered by peptide). Only queryPeaks() reads the skip tables, which are not built.
        if (!sortBinnedFragmentsByMz(fi_fragments_))
        {
          boost::sort::block_indirect_sort(fi_fragments_.begin(), fi_fragments_.end(), [](const Fragment& a, const Fragment& b)
          {
            return std::tie(a.fragment_mz_, a.peptide_idx_) < std::tie(b.fragment_mz_, b.peptide_idx_);
          }, static_cast<uint32_t>(num_threads));
        }
        bucket_min_mz_.resize((fi_fragments_.size() + bucketsize_ - 1) / bucketsize_);
        for (size_t b = 0; b < bucket_min_mz_.size(); ++b) bucket_min_mz_[b] = fi_fragments_[b * bucketsize_].fragment_mz_;
      }
      else
      {
        sortAndBucketFragments_(fi_fragments_, bucket_min_mz_, num_threads);
        // ions:electron_ions: the c and z+1 ions get buckets of their own, walked only on request
        sortAndBucketFragments_(electron_fragments_, electron_bucket_min_mz_, num_threads);
        buildSkipTables_();
      }

      is_build_ = true;
      OPENMS_LOG_INFO << "Fragment index built!" << endl;
  }

  void FragmentIndex::sortPackedEntries_(const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                         const std::vector<size_t>& bin_start, uint32_t first_bin)
  {
    // sortBinnedFragmentsByMz() for the packed entries: a stable counting sort of each bin by the m/z bits within the bin
    // (the "cell"), with the masses recomputed into a key array of the bin. The order among equal masses stays that of
    // the arrival (ascending mother, then length), as with Fragments. The mothers of a bin's entries lie anywhere in
    // fi_peptides_ and the FASTA: fetched ahead as querySpectrumPeptideMasses_() fetches them.
    const SignedSize num_bins = static_cast<SignedSize>(bin_start.size()) - 1;
    constexpr size_t num_cells = size_t(1) << MZ_BIN_SHIFT;
    const UInt32 mother_mask = entry_sites_ ? ENTRY_MOTHER_MASK_ : ~UInt32{0};
    const EntryWord* const words = entry_words_.data();
    size_t largest_bin = 0;
    for (SignedSize b = 0; b < num_bins; ++b) largest_bin = std::max(largest_bin, bin_start[b + 1] - bin_start[b]);
    // The scratch of the sort: 9 bytes (key, word, length) per entry of the bin a thread sorts, plus the cell table
    OPENMS_LOG_INFO << "[FragmentIndex] Sorting " << entry_words_.size() << " packed prefix entries in " << num_bins
                    << " m/z bins (largest bin " << largest_bin << " entries; sort scratch 9 bytes per entry of a bin per thread)."
                    << std::endl;

    bool consistent = true;
    std::exception_ptr error; // an exception (std::bad_alloc of the scratch) must not leave the parallel region
    #pragma omp parallel
    {
      // The scratch is allocated inside the loop (lazily, and grown to the bin), under the try: a thread whose
      // allocation fails records the exception, skips its remaining bins and still takes part in the work sharing and
      // in the barrier at the end of the loop, which a thread that threw past the loop would miss.
      std::vector<float> keys;
      std::vector<EntryWord> scratch_words;
      std::vector<EntryLength> scratch_lengths;
      std::vector<uint32_t> cell_next;
      bool failed = false;
      #pragma omp for schedule(dynamic)
      for (SignedSize b = 0; b < num_bins; ++b)
      try
      {
        if (failed) continue;
        const size_t begin = bin_start[b];
        const size_t n = bin_start[b + 1] - begin;
        if (n == 0) continue;
        const uint32_t id = first_bin + static_cast<uint32_t>(b);
        if (cell_next.empty()) cell_next.resize(num_cells);
        keys.resize(n);
        std::fill(cell_next.begin(), cell_next.end(), 0u);
        bool in_bin = (n < std::numeric_limits<uint32_t>::max());
        for (size_t k = 0; k < n; ++k)
        {
          const size_t e = begin + k;
          if (k + 16 < n) prefetchForRead(&fi_peptides_[words[e + 16].word_ & mother_mask], 0);
          if (k + 8 < n) prefetchForRead(&fasta_entries[fi_peptides_[words[e + 8].word_ & mother_mask].protein_idx].sequence, 0);
          if (k + 4 < n)
          {
            const Peptide& ahead = fi_peptides_[words[e + 4].word_ & mother_mask];
            prefetchForRead(fasta_entries[ahead.protein_idx].sequence.data(), ahead.sequence_.first);
          }
          const float mz = packedEntryMz_(e, fasta_entries);
          keys[k] = mz;
          const uint32_t bits = std::bit_cast<uint32_t>(mz);
          if ((bits >> MZ_BIN_SHIFT) != id) in_bin = false;
          ++cell_next[bits & (num_cells - 1)];
        }
        if (!in_bin)
        {
          #pragma omp critical (FragmentIndex_sortPackedEntries)
          consistent = false;
          continue;
        }
        uint32_t position = 0;
        for (uint32_t& next : cell_next)
        {
          const uint32_t count = next;
          next = position;
          position += count;
        }
        scratch_words.resize(n);
        scratch_lengths.resize(n);
        EntryWord* const bin_words = entry_words_.data() + begin;
        EntryLength* const bin_lengths = entry_lengths_.data() + begin;
        for (size_t k = 0; k < n; ++k)
        {
          const uint32_t to = cell_next[std::bit_cast<uint32_t>(keys[k]) & (num_cells - 1)]++;
          scratch_words[to] = bin_words[k];
          scratch_lengths[to] = bin_lengths[k];
        }
        std::copy(scratch_words.begin(), scratch_words.begin() + n, bin_words);
        std::copy(scratch_lengths.begin(), scratch_lengths.begin() + n, bin_lengths);
      }
      catch (...)
      {
        failed = true;
        #pragma omp critical (FragmentIndex_sortPackedEntries)
        if (!error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
    if (!consistent)
    {
      // build() placed every entry into the bin of this very mass; a mismatch means the recomputation differs from the
      // generation, which would also break the binary search of the query: fail instead of searching a misordered index
      throw Exception::Postcondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                     "FragmentIndex: the recomputed mass of a packed prefix entry lies outside its m/z bin");
    }
  }

  namespace
  {
    // Does the work of sortAndBucketFragments_() for fragments that arrive partitioned into ascending m/z
    // bins (see build()): identical result, linear time, each bin handled in the cache.
    // Returns false if the fragments are not partitioned like that; it may have reordered them by then.
    //
    // The result is fixed by the fragments alone: bucket k holds those of rank [k * bucketsize,
    // (k + 1) * bucketsize) in the order (m/z, peptide index), sorted by (peptide index, m/z), and
    // bucket_min_mz[k] is the m/z of rank k * bucketsize. Fragments that agree in both are bitwise
    // identical, so it does not matter how these are computed. Here, a bin is first brought into peptide
    // order; walking it in that order, the number of fragments with a smaller m/z plus the number of those
    // with this m/z seen so far is the rank of a fragment, which names its bucket, and the fragments of a
    // bucket are met in peptide order.
    template <typename FragmentT>
    bool sortAndBucketBinnedFragments(std::vector<FragmentT>& fragments, std::vector<float>& bucket_min_mz, const size_t bucketsize)
    {
      const size_t size = fragments.size();
      FragmentT* const data = fragments.data();
      const auto by_mz_then_peptide = [](const FragmentT& a, const FragmentT& b)
      {
        return std::tie(a.fragment_mz_, a.peptide_idx_) < std::tie(b.fragment_mz_, b.peptide_idx_);
      };
      const auto by_peptide_then_mz = [](const FragmentT& a, const FragmentT& b)
      {
        return std::tie(a.peptide_idx_, a.fragment_mz_) < std::tie(b.peptide_idx_, b.fragment_mz_);
      };
      const int bucket_shift = std::has_single_bit(bucketsize) ? std::countr_zero(bucketsize) : -1;
      const auto bucket_of = [bucketsize, bucket_shift](size_t rank) { return bucket_shift >= 0 ? rank >> bucket_shift : rank / bucketsize; };

      // Locate the bins. Whether every fragment lies in its bin is checked when the bin is processed.
      struct Bin
      {
        uint32_t id;
        size_t begin;
      };
      std::vector<Bin> bins;
      for (size_t i = 0; i < size;)
      {
        const uint32_t id = mzBin(data[i]);
        if (id >= MZ_BIN_END || bins.size() == MAX_MZ_BINS || (!bins.empty() && id <= bins.back().id)) return false;
        bins.push_back({id, i});
        i = std::partition_point(data + i + 1, data + size, [id](const FragmentT& f) { return mzBin(f) <= id; }) - data;
      }
      const SignedSize num_bins = static_cast<SignedSize>(bins.size());
      bins.push_back({MZ_BIN_END, size});

      bucket_min_mz.resize((size + bucketsize - 1) / bucketsize);

      constexpr size_t num_cells = size_t(1) << MZ_BIN_SHIFT; // distinct m/z values of a bin
      constexpr int radix_bits = 12;
      constexpr size_t radix_size = size_t(1) << radix_bits;
      constexpr int radix_passes = 3; // 12 + 12 + 8 bits of the peptide index
      bool binned = true;
      RegionError error;
      #pragma omp parallel
      {
        // (allocated in the loop, where an exception is caught)
        std::vector<FragmentT> scratch;
        std::vector<uint32_t> cell_rank;
        std::vector<uint32_t> digit_count;
        std::vector<size_t> bucket_next;

        #pragma omp for schedule(dynamic)
        for (SignedSize b = 0; b < num_bins; ++b)
        try
        {
          const uint32_t id = bins[b].id;
          const size_t begin = bins[b].begin;
          const size_t n = bins[b + 1].begin - begin;
          FragmentT* const bin = data + begin;
          // The bin starts in bucket first_bucket, lead fragments after the start of that bucket. Ranks are
          // counted from the start of that bucket.
          const size_t first_bucket = bucket_of(begin);
          const size_t lead = begin - first_bucket * bucketsize;

          // (a bin too large for 32-bit ranks is treated like fragments outside their bin: the general way)
          bool in_bin = (n < std::numeric_limits<uint32_t>::max() - bucketsize);
          if (in_bin && n < num_cells / 4)
          {
            // Few fragments: not worth the tables below, sort by comparison
            for (size_t k = 0; k < n; ++k) in_bin &= (mzBin(bin[k]) == id);
            if (in_bin)
            {
              std::sort(bin, bin + n, by_mz_then_peptide);
              for (size_t piece = 0; piece < n;)
              {
                const size_t piece_end = std::min(n, (bucket_of(lead + piece) + 1) * bucketsize - lead);
                if (bucket_of(lead + piece) * bucketsize == lead + piece) bucket_min_mz[bucket_of(lead + piece) + first_bucket] = bin[piece].fragment_mz_;
                std::sort(bin + piece, bin + piece_end, by_peptide_then_mz);
                piece = piece_end;
              }
              continue;
            }
          }

          // Fragments per m/z value; is the bin in peptide order already?
          bool peptide_order = true;
          if (in_bin)
          {
            cell_rank.assign(num_cells, 0u);
            uint32_t previous = 0;
            for (size_t k = 0; k < n; ++k)
            {
              const uint32_t bits = std::bit_cast<uint32_t>(bin[k].fragment_mz_);
              in_bin &= ((bits >> MZ_BIN_SHIFT) == id);
              ++cell_rank[bits & (num_cells - 1)];
              peptide_order &= (bin[k].peptide_idx_ >= previous);
              previous = bin[k].peptide_idx_;
            }
          }
          if (!in_bin)
          {
            #pragma omp critical (FragmentIndex_sortAndBucketBinnedFragments)
            binned = false;
            continue;
          }

          if (scratch.size() < n) scratch.resize(n);
          FragmentT* from = bin;
          FragmentT* to = scratch.data();
          if (!peptide_order)
          {
            // LSD radix sort by peptide index; a digit in which all indices agree needs no pass
            digit_count.assign(radix_passes * radix_size, 0u);
            for (size_t k = 0; k < n; ++k)
            {
              const uint32_t peptide = from[k].peptide_idx_;
              for (int pass = 0; pass < radix_passes; ++pass) ++digit_count[pass * radix_size + ((peptide >> (pass * radix_bits)) & (radix_size - 1))];
            }
            for (int pass = 0; pass < radix_passes; ++pass)
            {
              uint32_t* next = &digit_count[pass * radix_size];
              const int shift = pass * radix_bits;
              if (next[(from[0].peptide_idx_ >> shift) & (radix_size - 1)] == n) continue;
              uint32_t sum = 0;
              for (size_t digit = 0; digit < radix_size; ++digit)
              {
                const uint32_t count = next[digit];
                next[digit] = sum;
                sum += count;
              }
              for (size_t k = 0; k < n; ++k) to[next[(from[k].peptide_idx_ >> shift) & (radix_size - 1)]++] = from[k];
              std::swap(from, to);
            }
          }

          // Turn the counts into the rank of the first fragment of each m/z value. The m/z value that covers
          // the first rank of a bucket is the smallest of that bucket.
          uint32_t rank = static_cast<uint32_t>(lead);
          size_t bucket = (lead == 0) ? 0 : 1; // next bucket to start, relative to first_bucket
          for (size_t cell = 0; cell < num_cells; ++cell)
          {
            const uint32_t count = cell_rank[cell];
            cell_rank[cell] = rank;
            rank += count;
            for (; bucket * bucketsize < rank; ++bucket)
            {
              bucket_min_mz[first_bucket + bucket] = std::bit_cast<float>(static_cast<uint32_t>((id << MZ_BIN_SHIFT) | cell));
            }
          }

          // Place the fragments, in peptide order, into the next free slot of their bucket
          bucket_next.resize(bucket_of(lead + n - 1) + 1);
          bucket_next[0] = 0;
          for (size_t k = 1; k < bucket_next.size(); ++k) bucket_next[k] = k * bucketsize - lead;
          for (size_t k = 0; k < n; ++k)
          {
            const uint32_t fragment_rank = cell_rank[std::bit_cast<uint32_t>(from[k].fragment_mz_) & (num_cells - 1)]++;
            to[bucket_next[bucket_of(fragment_rank)]++] = from[k];
          }
          if (to != bin) std::copy(to, to + n, bin);

          // Several fragments of one peptide in a bucket are next to each other now: order them by m/z
          for (size_t k = 1; k < n; ++k)
          {
            for (size_t i = k; i > 0 && bin[i - 1].peptide_idx_ == bin[i].peptide_idx_ && bin[i].fragment_mz_ < bin[i - 1].fragment_mz_; --i)
            {
              std::swap(bin[i - 1], bin[i]);
            }
          }
        }
        catch (...)
        {
          error.keep();
        }
      }
      error.rethrow();
      if (!binned) return false;

      // A bucket that extends over several bins consists of one sorted piece per bin: merge them
      #pragma omp parallel for schedule(dynamic)
      for (SignedSize b = 1; b < num_bins; ++b)
      {
        const size_t bucket_begin = bucket_of(bins[b].begin) * bucketsize;
        if (bins[b].begin == bucket_begin || bins[b - 1].begin > bucket_begin) continue; // not cut, or done with an earlier bin
        const size_t bucket_end = std::min(bucket_begin + bucketsize, size);
        for (SignedSize piece = b; piece < num_bins && bins[piece].begin < bucket_end; ++piece)
        {
          std::inplace_merge(data + bucket_begin, data + bins[piece].begin, data + std::min(bins[piece + 1].begin, bucket_end), by_peptide_then_mz);
        }
      }
      return true;
    }
  }

  void FragmentIndex::sortAndBucketFragments_(std::vector<Fragment>& fragments,
                                              std::vector<float>& bucket_min_mz,
                                              int num_threads)
  {
      if (fragments.empty()) return;

      // build() delivers the fragments partitioned into m/z bins, which are finished without a global sort.
      // The general way below remains for fragments in any other order and defines the result.
      if (sortAndBucketBinnedFragments(fragments, bucket_min_mz, bucketsize_)) return;

      /// 1.) First all Fragments are sorted by their own mass (parallel via Boost.Sort).
      /// Boost defaults to std::thread::hardware_concurrency() threads, which ignores both
      /// the tool's -threads option and the process CPU affinity: on a 384-core node a
      /// single-threaded run spawned 384 sort threads. Use the same budget as the OpenMP
      /// regions around it.
      boost::sort::block_indirect_sort(fragments.begin(), fragments.end(), [](const Fragment& a, const Fragment& b)
      {
        return std::tie(a.fragment_mz_, a.peptide_idx_) < std::tie(b.fragment_mz_, b.peptide_idx_);
      }, static_cast<uint32_t>(num_threads));

      /// 2.) Within each fragment-m/z bucket, re-sort the fragments by their originating peptide
      /// index so that query() can binary-search a candidate peptide range inside a bucket.
      ///
      /// bucket_min_mz[k] is the smallest fragment m/z in bucket k. Because fragments is
      /// already globally sorted by fragment_mz_, these per-bucket minima are monotonically
      /// non-decreasing, so we write them directly by bucket index — no omp critical and no
      /// trailing re-sort of bucket_min_mz is required.
      const size_t num_buckets = (fragments.size() + bucketsize_ - 1) / bucketsize_;
      bucket_min_mz.resize(num_buckets);

      // Per-thread scratch buffers reused as the LSD-radix ping-pong destination across buckets.
      vector<vector<Fragment>> radix_scratch(num_threads);
      for (auto& s : radix_scratch) s.reserve(bucketsize_);

      #pragma omp parallel for
      for (SignedSize b = 0; b < (SignedSize)num_buckets; ++b)
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        const size_t i = static_cast<size_t>(b) * bucketsize_;
        bucket_min_mz[b] = fragments[i].fragment_mz_;

        Fragment* base = fragments.data() + i;
        const size_t n = std::min<size_t>(bucketsize_, fragments.size() - i);

        // LSD radix sort of the bucket by peptide_idx_ (uint32). peptide_idx_ spans the full
        // peptide range, so a value-range counting sort is not applicable; instead we do a few
        // 8-bit passes — only as many bytes as the largest index in the bucket needs (3 for a
        // ~2M-peptide database). Stable, branch-free, and ~3-4x faster than std::sort on these
        // dense buckets. (Replaces the per-bucket std::sort.)
        vector<Fragment>& scratch = radix_scratch[tid];
        scratch.resize(n);

        uint32_t max_idx = 0;
        for (size_t k = 0; k < n; ++k) max_idx = std::max(max_idx, base[k].peptide_idx_);
        int num_passes = 1;
        for (uint32_t m = max_idx; m >>= 8; ) ++num_passes;

        Fragment* src = base;
        Fragment* dst = scratch.data();
        for (int p = 0; p < num_passes; ++p)
        {
          const int shift = p * 8;
          uint32_t count[256] = {0};
          for (size_t k = 0; k < n; ++k) ++count[(src[k].peptide_idx_ >> shift) & 0xFFu];
          uint32_t sum = 0;
          for (int c = 0; c < 256; ++c) { uint32_t t = count[c]; count[c] = sum; sum += t; }
          for (size_t k = 0; k < n; ++k)
          {
            const uint32_t radix = (src[k].peptide_idx_ >> shift) & 0xFFu;
            dst[count[radix]++] = src[k];
          }
          std::swap(src, dst);
        }
        // After an odd number of passes the sorted data lives in scratch — copy it back in place.
        if (src != base) std::copy(src, src + n, base);
      }
  }

  size_t FragmentIndex::computeBucketSize_(size_t num_fragments) const
  {
    // Larger buckets slow down searches with a wide precursor window (measured at +-20 to +-500 Da).
    // The peptide-mass mode uses the buckets only to start its binary searches.
    constexpr size_t min_size = 4096;
    if (isOpenSearchMode_() || is_peptide_mass_mode_) return min_size;

    // A peak visits every bucket its tolerance window reaches, and a visit reads the candidates' fragments
    // of all m/z in the bucket: small buckets cost visits, large ones reads. Closed searches of 37 million
    // to 17 billion fragments were fastest with about 5,000 to 33,000 buckets at 20 ppm and 2,500 at 0.5 Da.
    const double tolerance = fragment_mz_tolerance_ / (fragment_mz_tolerance_unit_ppm_ ? 20.0 : 0.012); // 20 ppm at m/z 600
    const double num_buckets = std::max(1.0, 16384 / std::sqrt(tolerance));
    const double size = std::max<double>(min_size, num_fragments / num_buckets);
    return size_t(1) << std::lround(std::log2(size)); // nearest power of two
  }

  void FragmentIndex::buildSkipTables_()
  {
    // Sample the peptide_idx_ of every SKIP_STRIDE_-th fragment of each (peptide-sorted) bucket
    // and of its last fragment: sample k is the fragment at min(k * SKIP_STRIDE_, size - 1).
    // queryPeaks() finds the start of the candidate ranges in these few entries instead of
    // binary-searching the bucket itself. Costs 4 bytes per SKIP_STRIDE_ fragments (< 1% of the
    // index).
    skip_per_bucket_ = (bucketsize_ + SKIP_STRIDE_ - 1) / SKIP_STRIDE_ + 1;
    auto sample = [this](const std::vector<Fragment>& fragments, std::vector<UInt32>& skip)
    {
      const size_t num_buckets = (fragments.size() + bucketsize_ - 1) / bucketsize_;
      skip.resize(num_buckets * skip_per_bucket_);
      #pragma omp parallel for
      for (SignedSize b = 0; b < (SignedSize)num_buckets; ++b)
      {
        const size_t begin = static_cast<size_t>(b) * bucketsize_;
        const size_t last = std::min<size_t>(bucketsize_, fragments.size() - begin) - 1;
        UInt32* samples = skip.data() + static_cast<size_t>(b) * skip_per_bucket_;
        for (size_t k = 0; k < skip_per_bucket_; ++k)
        {
          samples[k] = fragments[begin + std::min(k * SKIP_STRIDE_, last)].peptide_idx_;
        }
      }
    };
    sample(fi_fragments_, bucket_skip_);
    sample(electron_fragments_, electron_bucket_skip_);
  }

  std::pair<size_t, size_t> FragmentIndex::getPeptidesInMassWindow(float precursor_mass,
                                                                   const std::pair<float, float>& window) const
  {
    // Defensive: a reversed window (first > second) yields an empty half-open range.
    // Under normal computeMassWindow_() usage this never happens (lower is always <= 0,
    // upper is always >= 0), but if a caller builds a window by hand, we must not let
    // (second - first) underflow size_t downstream in searchDifferentPrecursorRanges.
    if (window.first > window.second)
    {
      return {0u, 0u};
    }

    auto left_it = std::lower_bound(fi_peptides_.begin(), fi_peptides_.end(),
                                    precursor_mass + window.first,
                                    [](const Peptide& a, float b) { return a.precursor_mz_ < b; });
    auto right_it = std::upper_bound(fi_peptides_.begin(), fi_peptides_.end(),
                                     precursor_mass + window.second,
                                     [](float b, const Peptide& a) { return b < a.precursor_mz_; });
    return std::make_pair(std::distance(fi_peptides_.begin(), left_it),
                          std::distance(fi_peptides_.begin(), right_it));
  }

  std::pair<float, float> FragmentIndex::computeMassWindow_(float precursor_mass) const
  {
    if (precursor_mass_tolerance_unit_ppm_)
    {
      const float lo = -Math::ppmToMass<float>(static_cast<float>(precursor_mass_tolerance_lower_),
                                               precursor_mass);
      const float hi =  Math::ppmToMass<float>(static_cast<float>(precursor_mass_tolerance_upper_),
                                               precursor_mass);
      return {lo, hi};
    }
    return {-static_cast<float>(precursor_mass_tolerance_lower_),
             static_cast<float>(precursor_mass_tolerance_upper_)};
  }

  bool FragmentIndex::precursorWindows_(const MSExperiment& spectra, const bool with_margin,
                                        std::vector<std::pair<float, float>>& windows) const
  {
    // The windows of querySpectrum(), with its charges and isotope errors and the float arithmetic of
    // searchDifferentPrecursorRanges() and getPeptidesInMassWindow() (querySpectrumPeptideMasses_() computes the same
    // expressions). The margin only covers a different rounding of the same expressions (e.g. fused multiply-adds in one
    // place only); it is far smaller than a window.
    // The windows of the spectra in parallel, each thread those of a contiguous range of the spectra, joined in spectrum
    // order, and sorted in parallel (pairs of floats without NaN: equal ones are alike but for the sign of a zero, which no
    // comparison below tells apart). On one thread the 250,000 spectra of a timsTOF run took 0.12 s, mostly in the sort.
    const SignedSize num_spectra = static_cast<SignedSize>(spectra.size());
    int num_parts = 1;
#ifdef _OPENMP
    num_parts = static_cast<int>(std::clamp<SignedSize>(num_spectra / 4096, 1, omp_get_max_threads()));
#endif
    std::vector<std::vector<std::pair<float, float>>> part_windows(num_parts);
    std::vector<char> part_nan(num_parts, 0); // the range has a NaN or infinite bound, its ranges after it were not looked at
    std::vector<std::exception_ptr> part_errors(num_parts); // an exception must not leave the parallel region
#pragma omp parallel for schedule(static, 1) num_threads(num_parts)
    for (int part = 0; part < num_parts; ++part)
    try
    {
      std::vector<std::pair<float, float>>& windows = part_windows[part];
      std::vector<uint16_t> charges;
      for (SignedSize s = num_spectra * part / num_parts; s < num_spectra * (part + 1) / num_parts; ++s)
      {
        const MSSpectrum& spectrum = spectra[s];
        if (spectrum.empty() || spectrum.getMSLevel() != 2 || spectrum.getPrecursors().size() != 1) { continue; } // not searched
        const Precursor& precursor = spectrum.getPrecursors()[0];
        precursorCharges(precursor, min_precursor_charge_, max_precursor_charge_, charges, search_outside_charges_);
        for (const uint16_t charge : charges)
        {
          const float precursor_mass = (float)precursor.getMZ() * charge - ((charge - 1) * Constants::PROTON_MASS_U);
          for (int isotope_error = min_isotope_error_; isotope_error <= max_isotope_error_; ++isotope_error)
          {
            const float shifted_mass = precursor_mass
              + static_cast<float>(isotope_error) * static_cast<float>(Constants::C13C12_MASSDIFF_U);
            const auto window = computeMassWindow_(shifted_mass);
            float lo = shifted_mass + window.first;
            float hi = shifted_mass + window.second;
            // A NaN bound gives the query an arbitrary peptide range, and an infinite one no bin position in EntryReach_:
            // keep them all. A reversed window (lo > hi, e.g. a precursor m/z of 0 with a negative isotope error) finds
            // no candidate in either query path (querySpectrumPeptideMasses_() skips it, getPeptidesInMassWindow()
            // yields an empty range): left out, before the margin, as the query leaves it out.
            if (!std::isfinite(lo) || !std::isfinite(hi)) { part_nan[part] = 1; break; }
            if (!(lo <= hi)) { continue; }
            if (with_margin)
            {
              const float margin = 1e-3f + 1e-6f * std::fabs(shifted_mass);
              lo -= margin;
              hi += margin;
            }
            windows.emplace_back(lo, hi);
          }
          if (part_nan[part]) { break; }
        }
        if (part_nan[part]) { break; }
      }
    }
    catch (...)
    {
      part_errors[part] = std::current_exception();
    }
    // what the first range in spectrum order with a NaN or infinite bound or an error had stopped at, on one thread
    Size num_windows = 0;
    for (int part = 0; part < num_parts; ++part)
    {
      if (part_errors[part]) { std::rethrow_exception(part_errors[part]); }
      if (part_nan[part]) { return false; }
      num_windows += part_windows[part].size();
    }
    if (num_windows == 0) { return false; } // nothing will be searched
    windows.clear();
    windows.reserve(num_windows);
    for (std::vector<std::pair<float, float>>& w : part_windows)
    {
      windows.insert(windows.end(), w.begin(), w.end());
      std::vector<std::pair<float, float>>().swap(w);
    }
#ifdef _OPENMP
    boost::sort::block_indirect_sort(windows.begin(), windows.end(), static_cast<uint32_t>(std::max(1, omp_get_max_threads())));
#else
    std::sort(windows.begin(), windows.end());
#endif
    return true;
  }

  void FragmentIndex::keepPeptidesInPrecursorWindows_(const MSExperiment& spectra)
  {
    std::vector<std::pair<float, float>> windows;
    if (!precursorWindows_(spectra, true, windows)) { return; } // unknown windows: keep every peptide

    // Moves the peptides of the merged windows to the front, in their order (the windows ascend).
    const size_t num_peptides = fi_peptides_.size();
    struct KeptRange { size_t begin, end, new_begin; }; // [begin, end) moved to new_begin
    std::vector<KeptRange> kept_ranges;
    auto kept_end = fi_peptides_.begin();
    auto from = fi_peptides_.begin();
    for (size_t w = 0; w < windows.size();)
    {
      const float lo = windows[w].first;
      float hi = windows[w].second;
      for (++w; w < windows.size() && windows[w].first <= hi; ++w) { hi = std::max(hi, windows[w].second); }
      const auto first = std::lower_bound(from, fi_peptides_.end(), lo, [](const Peptide& a, float b) { return a.precursor_mz_ < b; });
      from = std::upper_bound(first, fi_peptides_.end(), hi, [](float b, const Peptide& a) { return b < a.precursor_mz_; });
      if (first == from) { continue; }
      kept_ranges.push_back({static_cast<size_t>(first - fi_peptides_.begin()), static_cast<size_t>(from - fi_peptides_.begin()),
                             static_cast<size_t>(kept_end - fi_peptides_.begin())});
      kept_end = (kept_end == first) ? from : std::copy(first, from, kept_end);
    }
    fi_peptides_.erase(kept_end, fi_peptides_.end());

    // Occurrences removed by a deduplication before (ordered by their kept entry): those of the kept entries follow
    // them to their new index, the others go with them.
    if (!removed_occurrences_.empty())
    {
      size_t num_kept = 0;
      auto range = kept_ranges.cbegin();
      for (const RemovedOccurrence& occurrence : removed_occurrences_)
      {
        while (range != kept_ranges.cend() && range->end <= occurrence.peptide_idx) { ++range; }
        if (range == kept_ranges.cend()) { break; }
        if (occurrence.peptide_idx < range->begin) { continue; }
        RemovedOccurrence moved = occurrence;
        moved.peptide_idx = static_cast<UInt32>(range->new_begin + (occurrence.peptide_idx - range->begin));
        removed_occurrences_[num_kept++] = moved;
      }
      removed_occurrences_.resize(num_kept);
    }
    OPENMS_LOG_INFO << "The precursor windows of the spectra reach " << fi_peptides_.size() << " of " << num_peptides << " peptides." << std::endl;
  }

  vector<FragmentIndex::Hit> FragmentIndex::query(const OpenMS::Peak1D& peak,
                                                  const pair<size_t, size_t>& peptide_idx_range,
                                                  uint16_t peak_charge)
  {
      float adjusted_mass = peak.getMZ() * (float)peak_charge -((peak_charge-1) * Constants::PROTON_MASS_U);

      float frag_tol = fragment_mz_tolerance_unit_ppm_ ? Math::ppmToMass(fragment_mz_tolerance_, adjusted_mass) : fragment_mz_tolerance_;

      // The fragments are matched against the same bounds that select the buckets: a test written
      // differently (adjusted_mass - frag_tol <= fragment_mz_ is not the same in float arithmetic as
      // adjusted_mass >= fragment_mz_ - frag_tol) would let a fragment within an ulp of a bound count
      // only if its bucket happens to be visited, i.e. depend on the bucket layout.
      const float mz_lo = adjusted_mass - frag_tol;
      const float mz_hi = adjusted_mass + frag_tol;
      auto left_it = std::lower_bound(bucket_min_mz_.begin(), bucket_min_mz_.end(), mz_lo);
      auto right_it = std::upper_bound(bucket_min_mz_.begin(), bucket_min_mz_.end(), mz_hi);

      if (left_it != bucket_min_mz_.begin()) --left_it;

      auto in_range_buckets = make_pair(std::distance(bucket_min_mz_.begin(), left_it), std::distance(bucket_min_mz_.begin(), right_it));

      // Public API entry point; the internal search path (queryPeaks) counts matches
      // inline instead of materializing one Hit vector per (peak, fragment charge).
      // Sizing the reservation from the candidate range is not viable: the range is
      // O(index) in open search (millions of peptides) while the number of fragments
      // inside one tolerance window is at most a few thousand.
      vector<FragmentIndex::Hit> hits;


      for (UInt32 j = in_range_buckets.first; j < in_range_buckets.second; j++)
      {
        auto slice_begin = fi_fragments_.begin() + (j*bucketsize_);
        auto slice_end = ((j+1) * bucketsize_) >= fi_fragments_.size() ? fi_fragments_.end() : (fi_fragments_.begin() + ((j+1) * bucketsize_)) ;

        auto left_iter = std::lower_bound(slice_begin, slice_end, peptide_idx_range.first, [](Fragment a, UInt32 b) { return a.peptide_idx_ < b;} );

        while (left_iter != slice_end) // sequential scan
        {
          // peptide_idx_range is half-open [first, second) — stop BEFORE index second.
          if (left_iter->peptide_idx_ >= peptide_idx_range.second) break;

          if (left_iter->fragment_mz_ >= mz_lo && left_iter->fragment_mz_ <= mz_hi)
          {

            hits.emplace_back(left_iter->peptide_idx_, left_iter->fragment_mz_);
            #ifdef DEBUG_FRAGMENT_INDEX
            if (left_iter->peptide_idx_ < peptide_idx_range.first || left_iter->peptide_idx_ >= peptide_idx_range.second)
              OPENMS_LOG_WARN << "idx out of range" << endl;
            #endif
          }
          ++left_iter;
        }
      }

      return hits;
  }

  namespace
  {
    /// Hint that the cache line @p byte_offset bytes from @p address is read soon (build, queryPeaks).
    /// The line need not exist: a prefetch never faults.
    inline void prefetchForRead(const void* address, std::ptrdiff_t byte_offset)
    {
      const std::uintptr_t line = reinterpret_cast<std::uintptr_t>(address) + byte_offset;
#if defined(__GNUC__) || defined(__clang__)
      __builtin_prefetch(reinterpret_cast<const void*>(line));
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
      _mm_prefetch(reinterpret_cast<const char*>(line), _MM_HINT_T0);
#else
      (void)line;
#endif
    }
  }

  void FragmentIndex::queryPeaks(SpectrumMatchesTopN& candidates, const MSSpectrum& spectrum,
                                const std::vector<CandidateBlock_>& blocks,
                                const uint16_t precursor_charge,
                                const bool with_electron_ions)
  {
      // One call == all (isotope error) blocks of one precursor charge: count matched fragments
      // per candidate peptide and APPEND, block by block, only the candidates that clear the
      // emit threshold below. Materializing the dense [first, second) ranges instead would cost
      // one 24-byte zero entry per peptide in the precursor window (millions of them per spectrum
      // in open search) that trimHits drops again right afterwards.
      //
      // The blocks share ONE walk over the fragment buckets: which buckets a peak reaches and
      // which fragments it matches depends on the peak and the fragment charge only, not on the
      // isotope error. A block-by-block walk would visit every bucket once per block.
      if (blocks.empty()) return;

      // blocks are disjoint and ascending (see searchDifferentPrecursorRanges): their cells lie
      // back to back in the count table and [lo, hi) spans all of them.
      const UInt32 lo = static_cast<UInt32>(blocks.front().first);
      const size_t hi = blocks.back().second;
      const size_t window = blocks.back().cell_offset + (blocks.back().second - blocks.back().first);

      // Persistent thread-local buffers indexed BLOCK-RELATIVE (cell = cell_offset + peptide_idx
      // - first). Their capacity is the high-water candidate window seen on this thread and only
      // ever grows, so a closed search costs a few kB per thread no matter how large the index
      // is. Nothing here is derived from fi_peptides_.size(), so a rebuilt, cleared or chunked
      // index cannot invalidate them.
      //
      // Invariant: every nonzero cell is listed in touched_ids. The reset below
      // therefore restores the all-zero state in O(touched) rather than an O(window) memset,
      // and it does so for ANY subsequent window size.
      thread_local std::vector<uint32_t> match_counts;   // matched-peak count per cell
      thread_local std::vector<UInt32> touched_ids;      // cells written since the last reset
      thread_local std::vector<UInt32> emit_ids;         // subset of touched_ids that is emitted

      // Cells left over from a wider previous window still index within the table and
      // are still nonzero, so they must be cleared here regardless of the current window.
      for (UInt32 cell : touched_ids) match_counts[cell] = 0;
      touched_ids.clear();

      // Release the high-water table once this thread enters genuinely-small-window
      // territory (a closed search following an open search): the open-search table is
      // O(index) per thread and would otherwise stay resident for the thread's lifetime.
      // Gated on closed-search mode AND the current window being small: high-mass
      // precursors in the thin tail of the index can produce sub-threshold windows
      // MID-open-search, and releasing there would make the next ordinary spectrum
      // re-allocate the table. A fresh vector is all-zero, preserving the reset invariant.
      constexpr size_t small_window = 32768;       // closed-search windows are ~1e3-1e4
      constexpr size_t release_bytes = 1u << 20;   // keep tables below ~1 MB regardless
      if (!isOpenSearchMode_() && window < small_window
          && match_counts.size() * sizeof(uint32_t) > release_bytes)
      {
        std::vector<uint32_t>(window).swap(match_counts);
        touched_ids.shrink_to_fit();
        emit_ids.clear();
        emit_ids.shrink_to_fit();
      }
      // Grow-only otherwise: resize value-initializes just the new tail, and the reset
      // above already restored every older cell to zero.
      else if (window > match_counts.size()) match_counts.resize(window);

      // Loop-invariant: same cap as the previous per-peak std::min(). A precursor charge of
      // 0 yields an empty fragment-charge loop, hence no candidates — as before.
      const uint16_t actual_max = std::min(precursor_charge, max_fragment_charge_);

      // the thread-local buffers, resolved once for the loops below
      uint32_t* const counts = match_counts.data();
      std::vector<UInt32>& touched = touched_ids;

      // A bucket visit: the bucket, where in it the candidate ranges are expected to start,
      // and the m/z window of the peak its fragments are matched against (the bounds that
      // selected the bucket).
      struct Visit
      {
        const Fragment* begin;
        const Fragment* guess;
        const Fragment* end;
        float mz_lo;
        float mz_hi;
      };

      // Tolerance window and half-open peptide-range test are identical to
      // FragmentIndex::query(). A bucket is sorted by peptide_idx_ and the blocks are disjoint
      // and ascending, so one forward pass serves every block: each fragment whose peptide lies
      // in a block and whose m/z matches is counted once into that block — exactly the
      // (peak, fragment) pairs a walk per block counts.
      auto scan = [&](const Visit& v)
      {
          // it = std::lower_bound(v.begin, v.end, lo), reached from the guess: exact for any guess
          const Fragment* it = v.guess;
          if (it != v.end && it->peptide_idx_ < lo)
          {
            do { ++it; } while (it != v.end && it->peptide_idx_ < lo);
          }
          else
          {
            while (it != v.begin && (it - 1)->peptide_idx_ >= lo) --it;
          }
          for (const CandidateBlock_& block : blocks)
          {
            uint32_t* const block_counts = counts + block.cell_offset;
            while (it != v.end && it->peptide_idx_ < block.first) ++it;   // between two blocks

            // candidate ranges are half-open [first, second) — stop BEFORE index second.
            for (; it != v.end && it->peptide_idx_ < block.second; ++it)
            {
              if (it->fragment_mz_ >= v.mz_lo && it->fragment_mz_ <= v.mz_hi)
              {
                uint32_t& count = block_counts[it->peptide_idx_ - block.first];
                if (count == 0) touched.push_back(static_cast<UInt32>(&count - counts));
                ++count;   // uint32_t, same type as SpectrumMatch::num_matched_ — no saturation
              }
            }
            if (it == v.end) return;
          }
      };

      // The counts are integers, so the order in which the bucket visits are scanned does not
      // matter. A visit is queued (and the fragments around its guess are prefetched) and scanned
      // only after the next pipeline_depth visits were located: the cache misses of that many
      // buckets overlap instead of being taken one after the other.
      constexpr size_t pipeline_depth = 16;
      Visit pipeline[pipeline_depth];
      size_t num_queued = 0;
      size_t num_scanned = 0;

      // Bucket range of a peak as in FragmentIndex::query() — same buckets visited.
      auto count_matches = [&](const std::vector<Fragment>& fragments, const std::vector<float>& bucket_min_mz,
                               const std::vector<UInt32>& skip, float adjusted_mass, float frag_tol)
      {
          const float mz_lo = adjusted_mass - frag_tol;
          const float mz_hi = adjusted_mass + frag_tol;
          // std::lower_bound / std::upper_bound over the ascending bucket minima, as branchless binary searches: the
          // same buckets, without a mispredicted branch per halving
          const float* const minima = bucket_min_mz.data();
          size_t bucket_begin = 0;
          size_t bucket_end = 0;
          if (!bucket_directory_.empty() && &bucket_min_mz == &bucket_min_mz_ &&
              mz_lo >= 0 && mz_lo <= mz_hi && mz_hi < 8192)
          {
            const auto first = minima + bucket_directory_[static_cast<Size>(mz_lo)];
            const auto last = minima + bucket_directory_[static_cast<Size>(mz_hi) + 1];
            const auto lower = std::lower_bound(first, last, mz_lo);
            bucket_begin = lower - minima;
            bucket_end = std::upper_bound(lower, last, mz_hi) - minima;
          }
          else if (!bucket_min_mz.empty())
          {
            const float* first = minima;
            for (size_t len = bucket_min_mz.size(); len > 1; )
            {
              const size_t half = len / 2;
              first += half * static_cast<size_t>(first[half - 1] < mz_lo);
              len -= half;
            }
            bucket_begin = static_cast<size_t>(first - minima) + (*first < mz_lo);
            first = minima;
            for (size_t len = bucket_min_mz.size(); len > 1; )
            {
              const size_t half = len / 2;
              first += half * static_cast<size_t>(!(mz_hi < first[half - 1]));
              len -= half;
            }
            bucket_end = static_cast<size_t>(first - minima) + !(mz_hi < *first);
          }
          if (bucket_begin != 0) --bucket_begin;

          for (size_t j = bucket_begin; j < bucket_end; j++)
          {
            const Fragment* slice_begin = fragments.data() + (j*bucketsize_);
            const Fragment* slice_end = fragments.data() + std::min((j+1) * bucketsize_, fragments.size());

            // Where the candidate ranges start in the bucket is looked up in its skip table
            // instead of by a binary search over the bucket.
            // The samples only steer: skipped buckets hold no fragment of a candidate, and scan
            // corrects the guess to the exact lower bound.
            const UInt32* samples = skip.data() + j * skip_per_bucket_;
            const size_t num_below = std::lower_bound(samples, samples + skip_per_bucket_, lo) - samples;
            if (num_below == skip_per_bucket_) continue;   // last fragment of the bucket < lo
            const Fragment* guess = slice_begin;
            if (num_below == 0)
            {
              if (samples[0] >= hi) continue;              // first fragment of the bucket >= hi
            }
            else
            {
              // the lower bound lies between two sampled fragments: interpolate its position
              const size_t last = static_cast<size_t>(slice_end - slice_begin) - 1;
              const size_t pos_below = std::min((num_below - 1) * SKIP_STRIDE_, last);
              const size_t pos_above = std::min(num_below * SKIP_STRIDE_, last);
              const float fraction = static_cast<float>(lo - samples[num_below - 1])
                                   / static_cast<float>(samples[num_below] - samples[num_below - 1]);
              guess += pos_below + 1 + static_cast<size_t>(fraction * static_cast<float>(pos_above - pos_below - 1));
            }
            // the lower bound is a few fragments off the guess, the candidates follow it
            prefetchForRead(guess, -32);
            prefetchForRead(guess, 32);
            prefetchForRead(guess, 96);

            if (num_queued - num_scanned == pipeline_depth) scan(pipeline[num_scanned++ % pipeline_depth]);
            pipeline[num_queued++ % pipeline_depth] = Visit{slice_begin, guess, slice_end, mz_lo, mz_hi};
          }
      };

      for (const Peak1D& peak : spectrum)
      {
        for (uint16_t fragment_charge = 1; fragment_charge <= actual_max; fragment_charge++)
        {
          float adjusted_mass = peak.getMZ() * (float)fragment_charge -((fragment_charge-1) * Constants::PROTON_MASS_U);

          float frag_tol = fragment_mz_tolerance_unit_ppm_ ? Math::ppmToMass(fragment_mz_tolerance_, adjusted_mass) : fragment_mz_tolerance_;

          count_matches(fi_fragments_, bucket_min_mz_, bucket_skip_, adjusted_mass, frag_tol);
          // ions:electron_ions: the c and z+1 ions count only when the caller asks for them
          if (with_electron_ions) count_matches(electron_fragments_, electron_bucket_min_mz_, electron_bucket_skip_, adjusted_mass, frag_tol);
        }
      }
      while (num_scanned < num_queued) scan(pipeline[num_scanned++ % pipeline_depth]);

      // trimHits sorts by num_matched_ descending first and then drops everything below
      // min_matched_peaks_, so a below-threshold candidate can neither displace an
      // above-threshold one from the top-N nor survive the trim: thresholding here leaves
      // the surviving set unchanged. The threshold is clamped to 1 because a candidate that
      // matched no peak at all carries no information — with min_matched_peaks_ == 0 the
      // unclamped filter would emit the entire precursor window.
      const uint32_t emit_min = std::max<uint32_t>({min_matched_peaks_, 1u, candidates.match_floor});

      auto emit = [&](const CandidateBlock_& block, size_t cell)
      {
        SpectrumMatch& sm = candidates.hits_.emplace_back();
        sm.num_matched_ = counts[cell];
        sm.precursor_charge_ = precursor_charge;
        sm.isotope_error_ = block.isotope_error;
        sm.peptide_idx_ = block.first + (cell - block.cell_offset);
      };

      // Blocks are emitted in the order given (ascending isotope error) and ascending peptide
      // index within a block: the order the dense per-block array had. Emitting in that order
      // keeps the fi_peptides_ / fasta_entries accesses of the downstream scoring pass
      // sequential; correctness no longer rides on it, because trimHits' comparator now ends
      // in peptide_idx_ and therefore admits no equal-key candidates at all on this path — the
      // top-N cut is the same whatever order the blocks appended in. Cells ascend with the
      // block and, inside a block, with the peptide index, so ascending cells are that order.
      constexpr size_t sweep_factor = 8;
      if (window <= sweep_factor * touched.size())
      {
        // A good part of the cells was written (always so in a closed search, with its few-kB
        // table): reading the cells in order is cheaper than gathering and sorting the survivors.
        for (const CandidateBlock_& block : blocks)
        {
          const size_t cell_end = block.cell_offset + (block.second - block.first);
          for (size_t cell = block.cell_offset; cell < cell_end; ++cell)
          {
            if (counts[cell] >= emit_min) emit(block, cell);
          }
        }
      }
      else
      {
        // Threshold BEFORE ordering: touched_ids holds every candidate with at least one matched
        // fragment (up to millions in open search) while the survivors are orders of magnitude
        // fewer, and touched_ids itself must stay complete for the next call's reset.
        emit_ids.clear();
        for (UInt32 cell : touched)
        {
          if (counts[cell] >= emit_min) emit_ids.push_back(cell);
        }
        std::sort(emit_ids.begin(), emit_ids.end());

        const CandidateBlock_* block = blocks.data();
        for (UInt32 cell : emit_ids)
        {
          while (cell >= block->cell_offset + (block->second - block->first)) ++block;
          emit(*block, cell);
        }
      }
  }

  void FragmentIndex::trimHits(OpenMS::FragmentIndex::SpectrumMatchesTopN& init_hits) const
  {
      // Single ranking predicate for both branches below (they used to carry two copies of it,
      // which is exactly how they would drift apart). Keys, most significant first:
      //   1. num_matched_      descending — more matched fragments wins
      //   2. |isotope_error_|  ascending  — prefer the assignment closest to monoisotopic
      //   3. isotope_error_    ascending  — resolve -k vs +k by sign instead of by luck
      //   4. precursor_charge_ ascending
      //   5. peptide_idx_      ascending  — added so that neither std::sort nor
      //      std::partial_sort (both unstable) can let the arrangement of the input decide
      //      which of several equally scored candidates survives the top-N cut. On the
      //      fragment-index path this makes the comparator a strict total order: two hits sharing
      //      all five keys would have to be the same peptide at the same isotope error and
      //      charge, i.e. the same (charge, iso) block, and queryPeaks emits each peptide at
      //      most once per block.
      //   6. realized_length_, subset_bitmask_ ascending — peptide-mass mode only (0 otherwise): the peptidoforms of
      //      one mother, of which querySpectrumPeptideMasses_ emits each at most once per (charge, iso).
      auto by_rank = [](const SpectrumMatch& a, const SpectrumMatch& b)
      {
        if (a.num_matched_ != b.num_matched_)
        {
          return a.num_matched_ > b.num_matched_;
        }
        // Prefer isotope_error close to 0: abs(isotope_error), then isotope_error, then precursor_charge
        const auto abs_iso_a = a.isotope_error_ < 0 ? -a.isotope_error_ : a.isotope_error_;
        const auto abs_iso_b = b.isotope_error_ < 0 ? -b.isotope_error_ : b.isotope_error_;
        if (abs_iso_a != abs_iso_b) return abs_iso_a < abs_iso_b;
        if (a.isotope_error_ != b.isotope_error_) return a.isotope_error_ < b.isotope_error_;
        if (a.precursor_charge_ != b.precursor_charge_) return a.precursor_charge_ < b.precursor_charge_;
        if (a.peptide_idx_ != b.peptide_idx_) return a.peptide_idx_ < b.peptide_idx_;
        if (a.realized_length_ != b.realized_length_) return a.realized_length_ < b.realized_length_;
        return a.subset_bitmask_ < b.subset_bitmask_;
      };

      if (init_hits.hits_.size() > max_processed_hits_)
      {
        std::partial_sort(init_hits.hits_.begin(), init_hits.hits_.begin() + max_processed_hits_,
                          init_hits.hits_.end(), by_rank);

        init_hits.hits_.resize(max_processed_hits_);
      }
      else
      {
        std::sort(init_hits.hits_.begin(), init_hits.hits_.end(), by_rank);
      }
      if (init_hits.hits_.size() > 0  )
      {
        if (init_hits.hits_[0].num_matched_ < min_matched_peaks_)
          init_hits.hits_.resize(0);
      }


      for (auto hit_iter = init_hits.hits_.rbegin(); hit_iter != init_hits.hits_.rend(); ++hit_iter)
      {
        if (hit_iter->num_matched_ >= min_matched_peaks_)           // search for the first element that should be included
        {
          init_hits.hits_.resize(init_hits.hits_.size() - (distance(init_hits.hits_.rbegin(), hit_iter)));
          break;
        }
      }
      /* alternative code
       * auto it_zero = std::lower_bound(init_hits.hits_.begin(), init_hits.hits_.end(), min_matched_peaks_ , [](const SpectrumMatch& sm, uint32_t b){
return sm.num_matched_ > b;
});

if (it_zero != init_hits.hits_.end() && it_zero->num_matched_ == 0)
{
init_hits.hits_.erase(it_zero, init_hits.hits_.end());
}
       * */

  }

  void FragmentIndex::searchDifferentPrecursorRanges(const MSSpectrum& spectrum,
                                                     float precursor_mass,
                                                     SpectrumMatchesTopN& sms,
                                                     uint16_t charge,
                                                     bool with_electron_ions)
  {
    // Open mode absorbs isotope shifts into the wide window — no per-isotope iteration.
    const bool open_mode = isOpenSearchMode_();
    const int16_t iso_lo = open_mode ? 0 : min_isotope_error_;
    const int16_t iso_hi = open_mode ? 0 : max_isotope_error_;

    // The peptide-mass mode uses querySpectrumPeptideMasses_ directly (dispatched in querySpectrum);
    // this function is only reached for fragment-index searches.
    //
    // The isotope-error blocks of this charge are collected and handed to queryPeaks together,
    // which walks the fragment buckets once for all of them and appends its (already compacted
    // and threshold-filtered) matches block by block, in ascending isotope error, directly to
    // the caller's accumulator.
    thread_local std::vector<CandidateBlock_> blocks;
    blocks.clear();
    // int, not int16_t: a loop variable of the type of the bound never passes a bound of 32767
    for (int isotope_error = iso_lo; isotope_error <= iso_hi; ++isotope_error)
    {
      const float shifted_mass = precursor_mass
        + static_cast<float>(isotope_error) * static_cast<float>(Constants::C13C12_MASSDIFF_U);

      const auto window = computeMassWindow_(shifted_mass);

      // candidates_range is half-open [first, second) — the scan in queryPeaks stops
      // strictly before peptide_idx == second.
      auto candidates_range = getPeptidesInMassWindow(shifted_mass, window);
      if (candidates_range.first >= candidates_range.second) continue;   // empty block: no candidates

      // queryPeaks serves all blocks in one forward pass per bucket, which needs them disjoint
      // and ascending. The windows of consecutive isotope errors are (they are ~1 Da apart);
      // with a precursor tolerance wide enough to make them overlap, the blocks collected so
      // far are searched first — the appended blocks stay in ascending isotope error.
      if (!blocks.empty() && candidates_range.first < blocks.back().second)
      {
        queryPeaks(sms, spectrum, blocks, charge, with_electron_ions);
        blocks.clear();
      }
      const size_t cell_offset = blocks.empty() ? 0 : blocks.back().cell_offset + (blocks.back().second - blocks.back().first);
      blocks.push_back({candidates_range.first, candidates_range.second, cell_offset, static_cast<int16_t>(isotope_error)});
    }
    queryPeaks(sms, spectrum, blocks, charge, with_electron_ions);
  }

  namespace
  {
    // The m/z windows in which queryPeaks() counts a fragment for the peaks of one spectrum: [m - tol, m + tol]
    // around the singly charged mass m of each peak at each fragment charge, with the float arithmetic of
    // queryPeaks(). Sorted by their lower bound.
    struct PeakWindows_
    {
      std::vector<std::pair<float, float>> windows; ///< {lower bound, upper bound}
      float max_width{0.0f};
      // Most fragments match no window: a bit per m/z bin, set where a window overlaps the bin, rejects them
      // without a search. A window [lo, hi] sets the bins of lo to hi; a fragment in it lies in one of them, as
      // the bin of an m/z is monotonic in the m/z.
      std::vector<uint64_t> bins;
      float first_mz{0.0f};    ///< lower end of bin 0
      float bins_per_th{0.0f};
      size_t num_bins{0};

      int64_t binOf(float mz) const { return static_cast<int64_t>(std::floor((mz - first_mz) * bins_per_th)); }

      /// Sorts the windows and fills the bins
      void finish()
      {
        std::sort(windows.begin(), windows.end());
        num_bins = 0;
        if (windows.empty()) return;
        first_mz = windows.front().first;
        float last_mz = first_mz;
        for (const auto& w : windows) last_mz = std::max(last_mz, w.second);
        // bins of 0.01 Th (narrower than a window of 20 ppm at m/z 250), at most 2^22 of them (512 kB)
        const float range = last_mz - first_mz;
        bins_per_th = std::min(100.0f, static_cast<float>(1 << 22) / std::max(range, 1.0f));
        num_bins = static_cast<size_t>(binOf(last_mz)) + 1;
        bins.assign((num_bins + 63) / 64, 0);
        for (const auto& w : windows)
        {
          const int64_t last_bin = binOf(w.second);
          for (int64_t b = binOf(w.first); b <= last_bin; ++b) bins[b >> 6] |= uint64_t{1} << (b & 63);
        }
      }

      /// The number of windows that contain @p mz: the matches that queryPeaks() counts for a fragment at @p mz
      uint32_t count(float mz) const
      {
        // binOf(mz) without std::floor: the conversion truncates, which is the floor for x >= 0
        const float x = (mz - first_mz) * bins_per_th;
        if (!(x >= 0.0f) || x >= static_cast<float>(num_bins)) return 0;
        const size_t bin = static_cast<size_t>(x);
        if (bin >= num_bins || !((bins[bin >> 6] >> (bin & 63)) & 1)) return 0;
        auto it = std::upper_bound(windows.begin(), windows.end(), mz,
                                   [](float value, const std::pair<float, float>& w) { return value < w.first; });
        // a window that contains mz starts at mz - max_width or later (twice that covers its rounding)
        const float lowest_start = mz - 2.0f * max_width;
        uint32_t n = 0;
        while (it != windows.begin())
        {
          --it;
          if (it->first < lowest_start) break;
          n += (it->second >= mz);
        }
        return n;
      }
    };

    // Sink of generatePeptidoformFragments_() that counts the matches of the fragments it receives
    struct MatchCounter_
    {
      const PeakWindows_* windows;
      bool active;
      uint32_t matched = 0;
      void emplace_back(UInt32 /*peptide_idx*/, float mz) { if (active) matched += windows->count(mz); }
      void flush() {}
    };
  } // namespace

  void FragmentIndex::querySpectrumPeptideMasses_(const MSSpectrum& spectrum,
                                                  const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                                  SpectrumMatchesTopN& sms,
                                                  bool with_electron_ions)
  {
    // Preconditions checked by the public entry point querySpectrum.
    const Precursor& precursor = spectrum.getPrecursors()[0];
    std::vector<uint16_t> charges;
    // Precursor::getCharge() returns signed Int; non-positive (0 = unset, rare negative-mode encodings) is "unknown"
    precursorCharges(precursor, min_precursor_charge_, max_precursor_charge_, charges, search_outside_charges_);

    // The windows of the peaks; peak_windows[f - 1] holds those of the fragment charges 1..f, as queryPeaks()
    // matches a precursor of charge z with the fragment charges 1..min(z, fragment:max_charge). Only the levels f
    // that a charge of this spectrum uses are built (one level for a spectrum with a known charge; the levels of the
    // other spectra stay in the thread-local vector with stale contents, which the charge loop below never reads):
    // every level costs a sort of its windows and a bitset of up to 512 kB per thread.
    uint16_t max_fragment_charge = 0;
    for (uint16_t z : charges) max_fragment_charge = std::max(max_fragment_charge, std::min(z, max_fragment_charge_));
    thread_local std::vector<char> level_used; // level_used[f - 1]: a charge of this spectrum uses level f
    level_used.assign(max_fragment_charge, 0);
    for (uint16_t z : charges)
    {
      const uint16_t f = std::min(z, max_fragment_charge_);
      if (f >= 1) level_used[f - 1] = 1;
    }
    thread_local std::vector<PeakWindows_> peak_windows;
    if (peak_windows.size() < max_fragment_charge) peak_windows.resize(max_fragment_charge);
    for (uint16_t f = 1; f <= max_fragment_charge; ++f)
    {
      if (!level_used[f - 1]) continue;
      PeakWindows_& w = peak_windows[f - 1];
      w.windows.clear();
      w.max_width = 0.0f;
      for (uint16_t fragment_charge = 1; fragment_charge <= f; ++fragment_charge)
      {
        for (const Peak1D& peak : spectrum)
        {
          // the expressions of queryPeaks()
          float adjusted_mass = peak.getMZ() * (float)fragment_charge - ((fragment_charge - 1) * Constants::PROTON_MASS_U);
          float frag_tol = fragment_mz_tolerance_unit_ppm_ ? Math::ppmToMass(fragment_mz_tolerance_, adjusted_mass) : fragment_mz_tolerance_;
          const float mz_lo = adjusted_mass - frag_tol;
          const float mz_hi = adjusted_mass + frag_tol;
          if (!(mz_lo <= mz_hi)) continue; // matches nothing (e.g. NaN)
          w.windows.emplace_back(mz_lo, mz_hi);
          w.max_width = std::max(w.max_width, mz_hi - mz_lo);
        }
      }
      w.finish();
    }

    const bool open_mode = isOpenSearchMode_();
    const int16_t iso_lo = open_mode ? 0 : min_isotope_error_;
    const int16_t iso_hi = open_mode ? 0 : max_isotope_error_;
    // As in queryPeaks(): a candidate that matched no peak is never one
    const uint32_t emit_min = std::max<uint32_t>(min_matched_peaks_, 1u);

    thread_local std::vector<double> mod_masses;

    const size_t first_hit = sms.hits_.size();
    // Per emitted hit: what orders it among equally ranked candidates (see the cut at the end)
    struct TieKey
    {
      float precursor_mz;
      UInt32 protein_idx;
      uint16_t start;
    };
    thread_local std::vector<TieKey> tie_keys;
    tie_keys.clear();
    // The entries in the form build() left them: 8-byte Fragments with their mass, or packed (entry_words_ + entry_lengths_,
    // see FragmentIndex.h), whose mass is recomputed from the mother's residues where it is needed - the same float
    const bool packed = packed_entries_;
    const Fragment* const entries = fi_fragments_.data();
    const EntryWord* const words = entry_words_.data();
    const EntryLength* const lengths = entry_lengths_.data();
    const size_t num_entries = packed ? entry_words_.size() : fi_fragments_.size();
    const auto entryWord = [&](size_t e) { return packed ? words[e].word_ : entries[e].peptide_idx_; };
    const auto by_mz = [](const Fragment& entry, float mz) { return entry.fragment_mz_ < mz; };
    const auto mz_by = [](float mz, const Fragment& entry) { return mz < entry.fragment_mz_; };
    const uint32_t mother_mask = entry_sites_ ? ENTRY_MOTHER_MASK_ : ~uint32_t{0};
    const bool has_variable_mods = mod_shifts_.size() > 1 || zero_sigma_subsets_;

    // The bounds of a look-up range: std::lower_bound / std::upper_bound over the entries by mass; for the packed
    // entries over their indices, with the mass recomputed at every probe (each a mother and a protein-string load and at
    // most peptide:max_size additions - a few hundred per spectrum, against tens of thousands of realizations).
    // The entries are sorted by m/z, and bucket_min_mz_[b] is the m/z of entry b * bucketsize_ (build(), in both
    // representations): a bound is located among the bucket minima first (a few kB per million entries), then among the
    // entries of one bucket and the one before it. The first entry with m/z >= v (lower_bound) comes after the first entry
    // of the last bucket whose minimum is < v (that entry is < v, and so is every entry before it) and at or before the
    // first entry of the next bucket (>= v): the search in [(b - 1) * bucketsize_, b * bucketsize_), b the first bucket
    // with minimum >= v, finds it, as the first entry of bucket b if none in the range is >= v. Likewise the first entry
    // > v (upper_bound), with b the first bucket whose minimum is > v. The result is that of the search in the whole index,
    // with about 12 probes (of which 2 are in the entries) instead of 29 for 450 M entries.
    const auto lowerBoundIn = [&](size_t from, size_t to, float bound) // the first entry in [from, to) with mass >= bound, or to
    {
      if (!packed) return static_cast<size_t>(std::lower_bound(entries + from, entries + to, bound, by_mz) - entries);
      size_t first = from, count = to - from;
      while (count > 0)
      {
        const size_t half = count / 2;
        if (packedEntryMz_(first + half, fasta_entries) < bound) { first += half + 1; count -= half + 1; }
        else count = half;
      }
      return first;
    };
    const auto upperBoundIn = [&](size_t from, size_t to, float bound) // the first entry in [from, to) with mass > bound, or to
    {
      if (!packed) return static_cast<size_t>(std::upper_bound(entries + from, entries + to, bound, mz_by) - entries);
      size_t first = from, count = to - from;
      while (count > 0)
      {
        const size_t half = count / 2;
        if (!(bound < packedEntryMz_(first + half, fasta_entries))) { first += half + 1; count -= half + 1; }
        else count = half;
      }
      return first;
    };
    const float* const bucket_mins = bucket_min_mz_.data();
    const size_t num_buckets = bucket_min_mz_.size();
    const auto bucketRange = [&](size_t bucket) -> std::pair<size_t, size_t>
    {
      if (num_buckets == 0) return {0, num_entries}; // no bucket minima: the whole index
      return {bucket == 0 ? 0 : (bucket - 1) * bucketsize_, std::min(bucket * bucketsize_, num_entries)};
    };
    const auto lowerBoundMz = [&](float v)
    {
      const auto [from, to] = bucketRange(static_cast<size_t>(std::lower_bound(bucket_mins, bucket_mins + num_buckets, v) - bucket_mins));
      const size_t e = lowerBoundIn(from, to, v);
      OPENMS_POSTCONDITION(e == lowerBoundIn(0, num_entries, v), "the bucket-seeded lower_bound differs from the search in the whole index");
      return e;
    };
    const auto upperBoundMz = [&](float v)
    {
      const auto [from, to] = bucketRange(static_cast<size_t>(std::upper_bound(bucket_mins, bucket_mins + num_buckets, v) - bucket_mins));
      const size_t e = upperBoundIn(from, to, v);
      OPENMS_POSTCONDITION(e == upperBoundIn(0, num_entries, v), "the bucket-seeded upper_bound differs from the search in the whole index");
      return e;
    };

    // The shift a sum of modification deltas belongs to: the closest one (mod_shifts_ is ascending)
    const auto shiftOf = [this](double sigma)
    {
      const auto it = std::lower_bound(mod_shifts_.begin(), mod_shifts_.end(), sigma,
                                       [](const ModShift_& shift, double v) { return shift.sigma < v; });
      if (it == mod_shifts_.end()) return mod_shifts_.size() - 1;
      const size_t i = static_cast<size_t>(it - mod_shifts_.begin());
      return (i > 0 && sigma - mod_shifts_[i - 1].sigma <= it->sigma - sigma) ? i - 1 : i;
    };

    for (const uint16_t charge : charges)
    {
      const uint16_t fragment_charges = std::min(charge, max_fragment_charge_);
      if (fragment_charges == 0) continue; // as in queryPeaks(): no fragment charge, no matches
      const PeakWindows_& windows = peak_windows[fragment_charges - 1];

      // the precursor (M+H)+ of searchDifferentPrecursorRanges() for this charge
      const float mz = (float)precursor.getMZ() * charge - ((charge - 1) * Constants::PROTON_MASS_U);
      for (int isotope_error = iso_lo; isotope_error <= iso_hi; ++isotope_error)
      {
        // The window of the fragment index (searchDifferentPrecursorRanges(), getPeptidesInMassWindow()): a
        // peptidoform is a candidate if its precursor_mz_ lies in [lo, hi]
        const float shifted_mass = mz + static_cast<float>(isotope_error) * static_cast<float>(Constants::C13C12_MASSDIFF_U);
        const auto window = computeMassWindow_(shifted_mass);
        const float lo = shifted_mass + window.first;
        const float hi = shifted_mass + window.second;
        if (!(lo <= hi)) continue;
        // The entries are the float masses of the unmodified prefixes, the window bounds those of the
        // peptidoforms: a few float roundings and up to the Σ matching tolerance (1e-4 Da) apart from the entry
        // mass plus the shift
        const float margin = 8.0f * std::numeric_limits<float>::epsilon() * std::max(std::abs(lo), std::abs(hi)) + 1.5e-4f;

        // Realizes the entry e at shift j: the peptidoforms of its prefix that belong to the shift and lie in [lo, hi]
        // are candidates. A peptidoform lies in the range of entries of the shift it belongs to, and is emitted there
        // only, once.
        const auto realize = [&](size_t e, size_t j)
        {
          const ModShift_& shift = mod_shifts_[j];
          const UInt32 mother_idx = entryWord(e) & mother_mask;
          const Peptide& mother = fi_peptides_[mother_idx];
          const std::string& protein = fasta_entries[mother.protein_idx].sequence;
          const size_t start = mother.sequence_.first;
          const char* sequence = protein.data() + start;

          // The prefix the entry was made from, and its double mass summed as build() summed it (the base of the
          // peptidoform masses below): the packed entry names the length; a Fragment holds the mass, and the prefix is
          // the one with that mass (the masses increase with the length)
          size_t length = 0;
          double mass = 0.0;
          if (packed)
          {
            length = lengths[e].length_;
            mass = prefixMass_(sequence, length);
          }
          else
          {
            const float entry_mz = entries[e].fragment_mz_;
            forEachPrefixMass_(sequence, mother.sequence_.second, [&](size_t k, double prefix_mass)
            {
              const float prefix_mz = static_cast<float>(prefix_mass);
              if (prefix_mz < entry_mz) return true;
              if (prefix_mz == entry_mz && k >= peptide_min_length_)
              {
                length = k;
                mass = prefix_mass;
              }
              return false;
            });
            if (length == 0) return;
          }

          const bool is_prot_nterm = isProteinNTerminal_(protein, start);
          const bool is_prot_cterm = (start + length == protein.size());
          // A shift that only protein-terminal modifications sum to
          if (shift.protein_terminal && !is_prot_nterm && !is_prot_cterm) return;

          ModSlot slots[MAX_MOD_SLOTS];
          size_t n_slots = 0;
          const auto consider = [&](uint32_t subset, double peptidoform_mass)
          {
            // the precursor window and the mass range of the fragment index (generatePeptides())
            const float precursor_mz = static_cast<float>(peptidoform_mass);
            if (precursor_mz < lo || precursor_mz > hi) return;
            if (precursor_mz < peptide_min_mass_ || precursor_mz > peptide_max_mass_) return;
            MatchCounter_ counter{&windows, true};
            MatchCounter_ electron_counter{&windows, with_electron_ions};
            generatePeptidoformFragments_(counter, electron_counter, sequence, length, mother_idx, subset,
                                          slots, n_slots, mod_masses);
            const uint32_t matched = counter.matched + electron_counter.matched;
            if (matched < emit_min) return;
            SpectrumMatch& sm = sms.hits_.emplace_back();
            sm.num_matched_ = matched;
            sm.subset_bitmask_ = subset;
            sm.sigma_delta_ = static_cast<float>(peptidoform_mass - mass);
            sm.precursor_charge_ = charge;
            sm.isotope_error_ = static_cast<int16_t>(isotope_error);
            sm.realized_length_ = static_cast<uint16_t>(length);
            sm.peptide_idx_ = mother_idx;
            tie_keys.push_back({precursor_mz, mother.protein_idx, static_cast<uint16_t>(start)});
          };

          if (shift.sigma == 0.0) consider(0, mass); // the unmodified peptide belongs to shift 0
          if (!has_variable_mods || (shift.sigma == 0.0 && !zero_sigma_subsets_)) return;

          // The modified peptidoforms, enumerated as generatePeptides() does
          n_slots = std::min(buildModSlots_(sequence, length, slots, is_prot_nterm, is_prot_cterm), MAX_ENUMERATED_SLOTS);
          if (n_slots < shift.min_mods) return;
          uint32_t conflict_mask[MAX_MOD_SLOTS] = {};
          for (size_t a = 0; a < n_slots; ++a)
          {
            for (size_t b = a + 1; b < n_slots; ++b)
            {
              if (slots[a].position == slots[b].position)
              {
                conflict_mask[a] |= (1u << b);
                conflict_mask[b] |= (1u << a);
              }
            }
          }
          const uint64_t end_bitmask = uint64_t{1} << n_slots;
          for (uint64_t subset = nextSubsetWithin(1, max_variable_mods_per_peptide_, end_bitmask); subset < end_bitmask;
               subset = nextSubsetWithin(subset + 1, max_variable_mods_per_peptide_, end_bitmask))
          {
            const uint32_t bitmask = static_cast<uint32_t>(subset);
            bool conflict = false;
            for (size_t s = 0; s < n_slots && !conflict; ++s)
            {
              conflict = (bitmask & (1u << s)) && (bitmask & conflict_mask[s]);
            }
            if (conflict) continue;
            double sigma = 0.0;
            for (size_t s = 0; s < n_slots; ++s)
            {
              if (bitmask & (1u << s)) sigma += slots[s].delta_mass;
            }
            if (std::abs(sigma - shift.sigma) > 1e-4 || shiftOf(sigma) != j) continue;
            // the mass as generatePeptides() adds it up
            double peptidoform_mass = mass;
            for (size_t s = 0; s < n_slots; ++s)
            {
              if (bitmask & (1u << s)) peptidoform_mass += slots[s].delta_mass;
            }
            consider(bitmask, peptidoform_mass);
          }
        };

        for (size_t j = 0; j < mod_shifts_.size(); ++j)
        {
          const ModShift_& shift = mod_shifts_[j];
          const float s = static_cast<float>(shift.sigma);
          const size_t first = lowerBoundMz(lo - s - margin);
          const size_t last = upperBoundMz(hi - s + margin);
          // The entries whose prefix may have enough modification sites for the shift
          const uint32_t min_sites = static_cast<uint32_t>(std::min<size_t>(shift.min_mods, ENTRY_MAX_SITES_));
          const bool filter_sites = entry_sites_ && min_sites > 0;
          for (size_t e = first; e < last; ++e)
          {
            if (filter_sites && (entryWord(e) >> ENTRY_SITES_SHIFT_) < min_sites) continue;
            // the entries are sorted by mass, their mothers and proteins come in no order: fetch ahead
            if (e + 16 < last) prefetchForRead(&fi_peptides_[entryWord(e + 16) & mother_mask], 0);
            if (e + 8 < last) prefetchForRead(&fasta_entries[fi_peptides_[entryWord(e + 8) & mother_mask].protein_idx].sequence, 0);
            if (e + 4 < last)
            {
              const Peptide& ahead = fi_peptides_[entryWord(e + 4) & mother_mask];
              prefetchForRead(fasta_entries[ahead.protein_idx].sequence.data(), ahead.sequence_.first);
            }
            realize(e, j);
          }
        }
      }
    }

    // peptide:deduplicate: as the fragment index holds every peptidoform once (the first of its entries, i.e. of
    // its occurrences the one in the protein that comes first), keep one candidate per peptidoform, charge and
    // isotope error (its occurrences in other proteins or positions have the same matched fragments)
    if (deduplicate_ && sms.hits_.size() > first_hit + 1)
    {
      // The key of a hit: its residues, charge, isotope error and active modification slots by position and
      // modification (the same slot index can name a different site when the occurrences differ in their protein
      // termini). Hits with equal keys are occurrences of one peptidoform. The key compares the modification objects,
      // not their rendering: two variable modifications that render alike (Acetyl (N-term) and Acetyl (Protein N-term)
      // both render ".(Acetyl)") stay two candidates here, while build() keeps one entry of the two in the fragment
      // index (samePeptidoform_()). Instead of hashing a string per hit (an allocation per hit), the hits are sorted
      // by key in thread-local buffers, which puts equal keys side by side; the group of a key is written to the
      // position of its first hit and represented, as before, by the first of its hits with the smallest (protein,
      // start). The residues are compared in the FASTA entries, not copied.
      // The hit offsets and slot offsets are size_t: a spectrum can admit more than 2^32 hits or active slots (a
      // database of many copies of one protein with several variable modifications), which 32-bit offsets would wrap.
      struct DedupKey_
      {
        UInt32 protein_idx;
        uint32_t start;
        size_t slots_begin;    ///< first of its n_slots entries in active_slots
        uint16_t length;
        uint16_t n_slots;
        uint16_t charge;
        int16_t isotope_error;
      };
      struct ActiveSlot_
      {
        uint16_t position;
        const ResidueModification* mod;
      };
      constexpr size_t NONE = std::numeric_limits<size_t>::max();
      thread_local std::vector<DedupKey_> keys;            // per hit offset i - first_hit
      thread_local std::vector<ActiveSlot_> active_slots;  // the active slots of all hits, consecutively
      thread_local std::vector<size_t> by_key;             // the hit offsets by count (the highest first), those of a grouped count sorted by key
      thread_local std::vector<size_t> representative;     // per hit offset: the representative of its group if the hit is the group's first, else NONE
      const size_t n = sms.hits_.size() - first_hit;
      // The occurrences of a peptidoform match the same fragments (within this query): the hits of a key have one
      // num_matched_, by which the cut below ranks first. So the hits are grouped count by count, from the highest, and
      // only until the groups fill the cut: the hits of the lower counts are dropped here, as the cut would drop them.
      // (A non-specific search emits tens of thousands of hits per spectrum with min_matched_peaks 1; sorting them all
      // by their residues took as long as generating them.)
      thread_local std::vector<size_t> count_begin; // per count, from the highest: where its hits start in by_key
      uint32_t max_count = 0;
      for (size_t i = first_hit; i < sms.hits_.size(); ++i) max_count = std::max(max_count, sms.hits_[i].num_matched_);
      count_begin.assign(size_t(max_count) + 2, 0);
      for (size_t i = first_hit; i < sms.hits_.size(); ++i) ++count_begin[max_count - sms.hits_[i].num_matched_ + 1];
      for (size_t c = 1; c < count_begin.size(); ++c) count_begin[c] += count_begin[c - 1];
      by_key.resize(n);
      for (size_t o = 0; o < n; ++o) by_key[count_begin[max_count - sms.hits_[first_hit + o].num_matched_]++] = o;
      keys.resize(n);
      active_slots.clear();
      representative.assign(n, NONE);
      ModSlot slots[MAX_MOD_SLOTS];
      // Any strict weak order whose equivalence is the key equality does; the cheap fields first
      const auto key_less = [&](size_t a, size_t b)
      {
        const DedupKey_& x = keys[a];
        const DedupKey_& y = keys[b];
        if (x.length != y.length) return x.length < y.length;
        if (x.charge != y.charge) return x.charge < y.charge;
        if (x.isotope_error != y.isotope_error) return x.isotope_error < y.isotope_error;
        if (x.n_slots != y.n_slots) return x.n_slots < y.n_slots;
        const int residues = std::memcmp(fasta_entries[x.protein_idx].sequence.data() + x.start,
                                         fasta_entries[y.protein_idx].sequence.data() + y.start, x.length);
        if (residues != 0) return residues < 0;
        for (uint16_t s = 0; s < x.n_slots; ++s)
        {
          const ActiveSlot_& p = active_slots[x.slots_begin + s];
          const ActiveSlot_& q = active_slots[y.slots_begin + s];
          if (p.position != q.position) return p.position < q.position;
          if (p.mod != q.mod) return std::less<const ResidueModification*>{}(p.mod, q.mod);
        }
        return false;
      };
      // hits of earlier queries are cut together with these (trimHits() below): all counts then
      size_t num_groups = 0;
      for (size_t begin = 0, end = 0; begin < n && (first_hit > 0 || num_groups < max_processed_hits_); begin = end)
      {
        // by_key[begin, end): the hits of the next count
        const uint32_t count = sms.hits_[first_hit + by_key[begin]].num_matched_;
        for (end = begin; end < n && sms.hits_[first_hit + by_key[end]].num_matched_ == count; ++end)
        {
          const size_t o = by_key[end];
          const SpectrumMatch& hit = sms.hits_[first_hit + o];
          const Peptide& mother = fi_peptides_[hit.peptide_idx_];
          const std::string& protein = fasta_entries[mother.protein_idx].sequence;
          const size_t start = mother.sequence_.first;
          DedupKey_& key = keys[o];
          key.protein_idx = mother.protein_idx;
          key.start = static_cast<uint32_t>(start);
          key.slots_begin = active_slots.size();
          key.length = hit.realized_length_;
          key.n_slots = 0;
          key.charge = hit.precursor_charge_;
          key.isotope_error = hit.isotope_error_;
          if (hit.subset_bitmask_ != 0)
          {
            const size_t n_slots = buildModSlots_(protein.data() + start, hit.realized_length_, slots,
                                                  isProteinNTerminal_(protein, start),
                                                  start + hit.realized_length_ == protein.size());
            for (size_t s = 0; s < n_slots; ++s)
            {
              if (!(hit.subset_bitmask_ & (1u << s))) continue;
              active_slots.push_back({slots[s].position, slots[s].mod_ptr});
              ++key.n_slots;
            }
          }
        }
        std::sort(by_key.begin() + begin, by_key.begin() + end, key_less);
        for (size_t g = begin; g < end; ++num_groups)
        {
          size_t h = g + 1;
          while (h < end && !key_less(by_key[g], by_key[h])) ++h; // sorted: not less means equal
          // the group by_key[g, h): its first hit and the hit that represents it
          size_t first = by_key[g];
          size_t rep = by_key[g];
          for (size_t k = g + 1; k < h; ++k)
          {
            const size_t o = by_key[k];
            first = std::min(first, o);
            const DedupKey_& c = keys[o];
            const DedupKey_& r = keys[rep];
            // the occurrence that comes first in the fragment index represents the peptidoform; among equal ones the
            // first emitted
            if (std::tie(c.protein_idx, c.start, o) < std::tie(r.protein_idx, r.start, rep)) rep = o;
          }
          representative[first] = rep;
          g = h;
        }
      }
      size_t kept = first_hit;
      for (size_t i = first_hit; i < sms.hits_.size(); ++i)
      {
        const size_t rep = representative[i - first_hit];
        if (rep == NONE) continue;
        // rep >= i - first_hit >= kept - first_hit: the representative has not been overwritten
        sms.hits_[kept] = sms.hits_[first_hit + rep];
        tie_keys[kept - first_hit] = tie_keys[rep];
        ++kept;
      }
      sms.hits_.resize(kept);
      tie_keys.resize(kept - first_hit);
    }

    // Cap the candidate set at `max_processed_hits_`, ranked by the number of matched fragments (same policy as
    // the fragment-index path via queryPeaks→trimHits). trimHits() breaks ties by the index of the peptide, which in peptide-mass mode
    // hits is that of the mother. Order them by precursor m/z, protein, start, length and modification subset instead:
    // the order of the peptides of the fragment index (generatePeptides()), so that a cut through equally ranked
    // candidates (e.g. site isomers of one protein) keeps the same candidates as the fragment index.
    if (first_hit > 0)
    {
      trimHits(sms); // hits of earlier queries: no keys for them
      return;
    }
    thread_local std::vector<size_t> order;
    order.resize(sms.hits_.size());
    std::iota(order.begin(), order.end(), size_t(0));
    const auto by_rank = [&](size_t a, size_t b)
    {
      const SpectrumMatch& x = sms.hits_[a];
      const SpectrumMatch& y = sms.hits_[b];
      if (x.num_matched_ != y.num_matched_) return x.num_matched_ > y.num_matched_;
      const auto abs_iso_x = x.isotope_error_ < 0 ? -x.isotope_error_ : x.isotope_error_;
      const auto abs_iso_y = y.isotope_error_ < 0 ? -y.isotope_error_ : y.isotope_error_;
      if (abs_iso_x != abs_iso_y) return abs_iso_x < abs_iso_y;
      if (x.isotope_error_ != y.isotope_error_) return x.isotope_error_ < y.isotope_error_;
      if (x.precursor_charge_ != y.precursor_charge_) return x.precursor_charge_ < y.precursor_charge_;
      const TieKey& kx = tie_keys[a];
      const TieKey& ky = tie_keys[b];
      return std::tie(kx.precursor_mz, kx.protein_idx, kx.start, x.realized_length_, x.subset_bitmask_)
           < std::tie(ky.precursor_mz, ky.protein_idx, ky.start, y.realized_length_, y.subset_bitmask_);
    };
    const size_t keep = std::min<size_t>(order.size(), max_processed_hits_);
    std::partial_sort(order.begin(), order.begin() + keep, order.end(), by_rank);
    thread_local std::vector<SpectrumMatch> trimmed;
    trimmed.clear();
    for (size_t i = 0; i < keep; ++i) trimmed.push_back(sms.hits_[order[i]]);
    // into the storage the hits have (its capacity holds them all): no allocation, and a caller that keeps sms per
    // thread keeps the capacity for its next spectrum
    sms.hits_.assign(trimmed.begin(), trimmed.end());
  }

  void FragmentIndex::querySpectrum(const OpenMS::MSSpectrum& spectrum,
                                    OpenMS::FragmentIndex::SpectrumMatchesTopN& sms)
  {
    // Backward-compatible 2-arg overload. Delegates to the 3-arg overload
    // with an empty FASTA, which only the fragment-index query ignores: querySpectrumPeptideMasses_()
    // reads the residues of every candidate from the FASTA entries.
    if (is_peptide_mass_mode_)
    {
      OPENMS_LOG_ERROR << "[FragmentIndex] querySpectrum called without FASTA in peptide-mass mode; "
                          "the peptide-mass query needs the FASTA entries the index was built from. "
                          "Use querySpectrum(spectrum, fasta_entries, sms) instead.\n";
      return;
    }
    static const std::vector<FASTAFile::FASTAEntry> empty_fasta;
    querySpectrum(spectrum, empty_fasta, sms);
  }

  void FragmentIndex::querySpectrum(const OpenMS::MSSpectrum& spectrum,
                                    const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                    OpenMS::FragmentIndex::SpectrumMatchesTopN& sms)
  {
    querySpectrum(spectrum, fasta_entries, sms, false);
  }

  void FragmentIndex::querySpectrum(const OpenMS::MSSpectrum& spectrum,
                                    const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                    OpenMS::FragmentIndex::SpectrumMatchesTopN& sms,
                                    bool with_electron_ions)
  {
      if (!isBuild())
      {
        OPENMS_LOG_WARN << "FragmentIndex not yet build \n";
        return;
      }

      if (spectrum.empty() || (spectrum.getMSLevel() != 2))
      {
        return;
      }

      const auto& precursor = spectrum.getPrecursors();
      if (precursor.size() != 1)
      {
        OPENMS_LOG_WARN << "Number of precursors is not equal 1 \n";
        return;
      }

      if (is_peptide_mass_mode_)
      {
        // querySpectrumPeptideMasses_() reads the residues of the mothers from the entries build() was given
        if (fasta_entries.size() != protein_lengths_.size())
        {
          OPENMS_LOG_ERROR << "[FragmentIndex] The peptide-mass query needs the FASTA entries the index was built from ("
                           << protein_lengths_.size() << " entries, got " << fasta_entries.size() << ").\n";
          return;
        }
        querySpectrumPeptideMasses_(spectrum, fasta_entries, sms, with_electron_ions);
        return;
      }

      // Fragment-index path: fasta_entries not needed.
      // The precursor's charge if it has one (none if it lies outside of the charge range), else every charge of the range
      std::vector<uint16_t> charges;
      precursorCharges(precursor[0], min_precursor_charge_, max_precursor_charge_, charges, search_outside_charges_);

      // Charge outer, isotope error inner (inside searchDifferentPrecursorRanges); each
      // block appends to sms in ascending peptide index. A per-charge staging container
      // would only add a second full copy of every candidate before the same tail insert.
      for (uint16_t charge : charges)
      {
        float mz;
        mz = (float)precursor[0].getMZ() * charge - ((charge-1) * Constants::PROTON_MASS_U);
        searchDifferentPrecursorRanges(spectrum, mz, sms, charge, with_electron_ions);
      }
      trimHits(sms);
  }




  FragmentIndex::FragmentIndex() : DefaultParamHandler("FragmentIndex")
  {
    defaults_.setValue("ions:add_y_ions", "true", "Add peaks of y-ions to the spectrum");
    defaults_.setValidStrings("ions:add_y_ions", {"true","false"});
    
    defaults_.setValue("ions:add_b_ions", "true", "Add peaks of b-ions to the spectrum");
    defaults_.setValidStrings("ions:add_b_ions", {"true","false"});
    
    defaults_.setValue("ions:add_a_ions", "false", "Add peaks of a-ions to the spectrum");
    defaults_.setValidStrings("ions:add_a_ions", {"true","false"});
    
    defaults_.setValue("ions:add_c_ions", "false", "Add peaks of c-ions to the spectrum");
    defaults_.setValidStrings("ions:add_c_ions", {"true","false"});
    
    defaults_.setValue("ions:add_x_ions", "false", "Add peaks of  x-ions to the spectrum");
    defaults_.setValidStrings("ions:add_x_ions", {"true","false"});
    
    defaults_.setValue("ions:add_z_ions", "false", "Add peaks of z-ions (y - NH3) to the spectrum. For ETD, EThcD or ETciD spectra, use ions:add_zp1_ions instead.");
    defaults_.setValidStrings("ions:add_z_ions", {"true","false"});

    defaults_.setValue("ions:add_zp1_ions", "false", "Add peaks of z+1 ions (z-dot, y - NH2) to the spectrum, the main C-terminal fragments of ETD, EThcD and ETciD spectra.");
    defaults_.setValidStrings("ions:add_zp1_ions", {"true","false"});

    defaults_.setValue("ions:electron_ions", "false", "Also index c and z+1 ions, the main fragments of ETD, ECD, EThcD and ETciD spectra, apart from the ion series above: querySpectrum() matches a spectrum against them only when asked to, e.g. for an electron-activated spectrum. Series enabled above are not indexed twice.");
    defaults_.setValidStrings("ions:electron_ions", {"true","false"});
    defaults_.setSectionDescription("ions", "Theoretical ion series toggles");


    defaults_.setValue("precursor:mass_tolerance_lower", 20.0,
                       "Lower-side precursor-mass tolerance (positive magnitude; effective window "
                       "is [-lower, +upper] around the precursor). "
                       "When strongly asymmetric, also review precursor:isotope_error_min.");
    defaults_.setMinFloat("precursor:mass_tolerance_lower", 0.0);
    defaults_.setValue("precursor:mass_tolerance_upper", 20.0,
                       "Upper-side precursor-mass tolerance (positive magnitude).");
    defaults_.setMinFloat("precursor:mass_tolerance_upper", 0.0);
    defaults_.setValue("precursor:mass_tolerance_unit", "ppm", "Unit of precursor mass tolerance.");
    defaults_.setValidStrings("precursor:mass_tolerance_unit", {"ppm", "Da"});

    defaults_.setValue("fragment:mass_tolerance", 10.0, "Fragment mass tolerance");
    std::vector<std::string> fragment_mass_tolerance_unit_valid_strings;
    fragment_mass_tolerance_unit_valid_strings.emplace_back("ppm");
    fragment_mass_tolerance_unit_valid_strings.emplace_back("Da");
    defaults_.setValue("fragment:mass_tolerance_unit", "ppm", "Unit of fragment m");
    defaults_.setValidStrings("fragment:mass_tolerance_unit", fragment_mass_tolerance_unit_valid_strings);

    defaults_.setValue("precursor:min_charge", 2,
                       "min precursor charge. Spectra without a precursor charge are searched with every charge of the "
                       "range; spectra whose recorded charge lies outside of it are not searched.");
    defaults_.setValue("precursor:max_charge", 5, "max precursor charge (see precursor:min_charge)");
    defaults_.setValue("precursor:recorded_charge_outside_range", "skip",
                       "A spectrum whose recorded precursor charge lies outside of precursor:min_charge..max_charge: 'skip' "
                       "(default) does not search it; 'search' searches it at its recorded charge (OpenMS 3.5), up to charge 20.",
                       {"advanced"});
    defaults_.setValidStrings("precursor:recorded_charge_outside_range", {"skip", "search"});

    defaults_.setValue("fragment:min_mz", 150, "Minimal fragment mz for database");
    defaults_.setValue("fragment:max_mz", 2000, "Maximal fragment mz for database");
    defaults_.setValue("fragment:min_ion_index", 2, "Ions with index less than or equal to this value are not added to the fragment index (use 0 to include all ions; 2 skips b1/b2/y1/y2). Low-index ions are often noisy and unreliable.");
    defaults_.setMinInt("fragment:min_ion_index", 0);

    vector<std::string> all_mods;
    ModificationsDB::getInstance()->getAllSearchModifications(all_mods);
    defaults_.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"}, "Fixed modifications, specified using UniMod (www.unimod.org) terms, e.g. 'Carbamidomethyl (C)'");
    defaults_.setValidStrings("modifications:fixed", ListUtils::create<std::string>(all_mods));
    defaults_.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"}, "Variable modifications, specified using UniMod (www.unimod.org) terms, e.g. 'Oxidation (M)'. A terminus and a residue carry one modification each: a variable terminal modification (e.g. 'Acetyl (Protein N-term)', 'Gln->pyro-Glu (N-term Q)') is not searched where a fixed one sits on that terminus (e.g. 'TMT6plex (N-term)'), and a variable residue modification (e.g. 'Glutathione (C)') is not searched where a fixed one sits on that residue (e.g. 'Carbamidomethyl (C)').");
    defaults_.setValidStrings("modifications:variable", ListUtils::create<std::string>(all_mods));
    defaults_.setValue("modifications:variable_max_per_peptide", 2, "Maximum number of residues carrying a variable modification per candidate peptide");

    vector<std::string> all_enzymes;
    ProteaseDB::getInstance()->getAllNames(all_enzymes);
    defaults_.setValue("enzyme", "Trypsin", "Enzyme for digestion");
    defaults_.setValidStrings("enzyme", ListUtils::create<std::string>(all_enzymes));


    defaults_.setValue("peptide:missed_cleavages", 1, "Missed cleavages for digestion");
    defaults_.setValue(
      "peptide:clip_nterm_methionine", "false",
      "Also consider loss of the initial M of a protein. Length and missed-cleavage limits apply to the clipped peptide, "
      "which remains eligible for protein N-terminal variable modifications. Non-specific searches already include these sequences.");
    defaults_.setValidStrings("peptide:clip_nterm_methionine", {"true", "false"});
    defaults_.setValue("peptide:deduplicate", "false",
                       "Index each exact modified peptide once, retaining one representative protein coordinate. "
                       "Callers must recover complete protein mappings separately. In peptide-mass mode, the index holds mother "
                       "peptides; the repeated peptidoforms among the candidates of a spectrum are dropped instead.",
                       {"advanced"});
    defaults_.setValidStrings("peptide:deduplicate", {"true", "false"});
    defaults_.setValue("peptide:enzyme_specificity", "full",
      "Enzyme cleavage specificity required for both peptide termini.\n"
      "  'full' : both termini must be enzyme-specific (canonical, e.g. tryptic).\n"
      "  'semi' : only one terminus needs to be enzyme-specific (semi-tryptic).\n"
      "  'none' : no enzyme constraint at either terminus; every substring of length\n"
      "           [min_size, max_size] is enumerated. This is the canonical setting for\n"
      "           immunopeptidomics (e.g. HLA peptides 8..12mers). For very large search\n"
      "           spaces consider tightening 'peptide:min_size'/'peptide:max_size'.");
    defaults_.setValidStrings("peptide:enzyme_specificity", {"full", "semi", "none"});
    defaults_.setValue("peptide:min_size", 7, "Minimal peptide length for database");
    defaults_.setValue("peptide:max_size", 40, "Maximal peptide length for database (0 = unlimited)");

    defaults_.setValue("peptide:min_mass", 100, "Minimal peptide mass for database");
    defaults_.setValue("peptide:max_mass", 9000, "Maximal peptide mass for database"); //Todo: set unlimited option


    is_build_ = false; // TODO: remove this and build on construction

    //Search-related params

    defaults_.setValue("fragment:min_matched_ions", 5, "Minimal number of matched ions to report a PSM");
    // Default iso range [-2, 0]: Orbitrap/QExactive/tims monoisotopic peak picking
    // fails predominantly *upward* (picks the +1 or +2 isotope instead of the true
    // monoisotopic). The query matches observed mass + isotope_error * C13C12, so an
    // upward mispick needs a negative isotope error. Symmetric ranges like [-1, +1]
    // waste a query slot on the rare downward mispick. Matches the MetaMorpheus/MSFragger
    // defaults (0, +1, +2 there, counted as observed minus theoretical).
    defaults_.setValue("precursor:isotope_error_min", -2,
                       "Minimum precursor isotope error searched, in 13C spacings (1.00336 Da) added to the observed "
                       "precursor mass: -1 finds a peptide whose first 13C isotope peak was selected as the precursor.");
    defaults_.setValue("precursor:isotope_error_max", 0,
                       "Maximum precursor isotope error searched, with the sign of precursor:isotope_error_min: +1 finds "
                       "a peptide whose precursor was selected one 13C spacing below its monoisotopic peak.");

    defaults_.setValue("low_memory", "false",
      "Non-specific searches (peptide:enzyme_specificity=none; ignored otherwise): index the peptide masses, as the "
      "prefixes of one mother peptide per protein position, instead of the fragments of every peptidoform, and "
      "generate the fragments of the peptidoforms in the precursor window at query time. Finds the same candidates "
      "with the same numbers of matched fragments with a fraction of the memory, but takes more time per spectrum, "
      "the more the wider the precursor window.");
    defaults_.setValidStrings("low_memory", {"true", "false"});
    
    defaults_.setValue("fragment:max_charge", 2, "max fragment charge");
    defaults_.setValue("scoring:max_candidates_per_spectrum", 50, "The number of initial hits for which we calculate a score");
    defaults_.setSectionDescription("scoring", "Search/Scoring Limits");

    //defaults from the searchEngine that are not needed for this class, but otherwise we would generate a warning
    defaults_.setValue("decoys", "false", "Should decoys be generated?");
    defaults_.setValidStrings("decoys", {"true","false"} );
    defaults_.setValue("annotate:PSM",  std::vector<std::string>{"ALL"}, "Annotations added to each PSM.");
    // Kept in sync with ProSEAlgorithm's own "annotate:PSM" valid-strings list
    // (ProSEAlgorithm.cpp) — both declare this parameter since the merged Search:
    // subtree is passed down to FragmentIndex as well.
    defaults_.setValidStrings("annotate:PSM",
                              std::vector<std::string>{
                                "ALL",
                                Constants::UserParam::FRAGMENT_ERROR_MEDIAN_PPM_USERPARAM,
                                Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM,
                                Constants::UserParam::MATCHED_PREFIX_IONS_FRACTION,
                                Constants::UserParam::MATCHED_SUFFIX_IONS_FRACTION,
                                Constants::UserParam::NUM_MATCHED_PEAKS,
                                Constants::UserParam::MATCHED_PREFIX_IONS,
                                Constants::UserParam::MATCHED_SUFFIX_IONS,
                                Constants::UserParam::LONGEST_PEPTIDE_ION_SEQUENCE,
                                Constants::UserParam::MATCHED_ION_CURRENT,
                                Constants::UserParam::FRAGMENT_ANNOTATION_USERPARAM,
                                Constants::UserParam::HYPERSCORE_ZSCORE,
                                Constants::UserParam::LN_NUM_CANDIDATES,
                                Constants::UserParam::MATCHED_ION_CURRENT_FRACTION,
                                Constants::UserParam::COMPLEMENTARY_IONS_FRACTION}
    );
    defaults_.setValue("report:top_hits", 1, "Maximum number of top scoring hits per spectrum that are reported.");
    defaults_.setSectionDescription("report", "Reporting Options");
    defaults_.setValue("peptide:motif", "", ""); // description: restrictSearchParameters()
    defaults_.setSectionDescription("peptide", "Peptide Options");
    restrictSearchParameters(defaults_);

    defaultsToParam_();
}

  void FragmentIndex::updateMembers_()
  {
    // checkSearchParameters(), with the motif compiled once
    checkSearchRanges(param_);
    peptide_motif_ = compileMotif(param_.getValue("peptide:motif").toString());

    add_b_ions_ = param_.getValue("ions:add_b_ions").toBool();
    add_y_ions_ = param_.getValue("ions:add_y_ions").toBool();
    add_a_ions_ = param_.getValue("ions:add_a_ions").toBool();
    add_c_ions_ = param_.getValue("ions:add_c_ions").toBool();
    add_x_ions_ = param_.getValue("ions:add_x_ions").toBool();
    add_z_ions_ = param_.getValue("ions:add_z_ions").toBool();
    add_zp1_ions_ = param_.getValue("ions:add_zp1_ions").toBool();
    electron_ions_ = param_.getValue("ions:electron_ions").toBool();
    digestion_enzyme_ = param_.getValue("enzyme").toString();
    clip_nterm_methionine_ = param_.getValue("peptide:clip_nterm_methionine").toBool();
    enzyme_specificity_ = EnzymaticDigestion::getSpecificityByName(
      param_.getValue("peptide:enzyme_specificity").toString());
    missed_cleavages_ = param_.getValue("peptide:missed_cleavages");
    peptide_min_mass_ = param_.getValue("peptide:min_mass");
    peptide_max_mass_ = param_.getValue("peptide:max_mass");
    peptide_min_length_ = param_.getValue("peptide:min_size");
    peptide_max_length_ = param_.getValue("peptide:max_size");
    fragment_min_mz_ = param_.getValue("fragment:min_mz");
    fragment_max_mz_ = param_.getValue("fragment:max_mz");
    min_ion_index_ = param_.getValue("fragment:min_ion_index");
    
    precursor_mass_tolerance_lower_ = param_.getValue("precursor:mass_tolerance_lower");
    precursor_mass_tolerance_upper_ = param_.getValue("precursor:mass_tolerance_upper");
    precursor_mass_tolerance_unit_ppm_ = param_.getValue("precursor:mass_tolerance_unit").toString() == "ppm";
    fragment_mz_tolerance_ = param_.getValue("fragment:mass_tolerance");
    fragment_mz_tolerance_unit_ppm_ = param_.getValue("fragment:mass_tolerance_unit").toString() == "ppm";

    modifications_fixed_ = ListUtils::toStringList<std::string>(param_.getValue("modifications:fixed"));
    modifications_variable_ = ListUtils::toStringList<std::string>(param_.getValue("modifications:variable"));
    max_variable_mods_per_peptide_ = param_.getValue("modifications:variable_max_per_peptide");

    min_matched_peaks_ = param_.getValue("fragment:min_matched_ions");
    min_isotope_error_ = param_.getValue("precursor:isotope_error_min");
    max_isotope_error_ = param_.getValue("precursor:isotope_error_max");
    min_precursor_charge_ = param_.getValue("precursor:min_charge");
    search_outside_charges_ = param_.getValue("precursor:recorded_charge_outside_range").toString() == "search";
    max_precursor_charge_ = param_.getValue("precursor:max_charge");
    max_fragment_charge_ = param_.getValue("fragment:max_charge");
    max_processed_hits_ = param_.getValue("scoring:max_candidates_per_spectrum");
    deduplicate_ = param_.getValue("peptide:deduplicate").toBool();

    // low_memory applies to non-specific searches only
    is_peptide_mass_mode_ = param_.getValue("low_memory").toBool() && enzyme_specificity_ == EnzymaticDigestion::SPEC_NONE;

    if (isOpenSearchMode_())
    {
      OPENMS_LOG_WARN << "[FragmentIndex] Open-search mode auto-triggered: window [-"
                      << precursor_mass_tolerance_lower_ << ", +"
                      << precursor_mass_tolerance_upper_ << "] "
                      << (precursor_mass_tolerance_unit_ppm_ ? "ppm" : "Da")
                      << " exceeds threshold. Isotope-error iteration collapses to [0, 0]."
                      << std::endl;
    }

    // Re-initialize modification tables to reflect the current
    // modifications_fixed_ / modifications_variable_ values.
    // Reset the guard so initModificationTables_() re-runs unconditionally.
    mod_tables_initialized_ = false;
    initModificationTables_();

    // Peptide-mass mode: precompute the Σ_delta enumeration for the query path.
    //   baseline:            ANYWHERE + N_TERM + C_TERM variable mods
    //   with_prot_nterm:     baseline + PROTEIN_N_TERM variable mods
    //   with_prot_cterm:     baseline + PROTEIN_C_TERM variable mods
    // Fragment-mode queries never consult these; populated unconditionally (cheap)
    // so that switching low_memory at runtime does not require a rebuild.
    sigma_delta_set_ = computeSigmaDeltaSet_(false, false);
    sigma_delta_set_with_prot_nterm_ = computeSigmaDeltaSet_(true, false);
    sigma_delta_set_with_prot_cterm_ = computeSigmaDeltaSet_(false, true);
    zero_sigma_subsets_ = nonemptyZeroSigmaSubsetExists_();

    // The shifts at which querySpectrumPeptideMasses_() looks up prefixes: all sums of at most variable_max_per_peptide
    // deltas, protein-terminal modifications included (of either terminus or both: a peptide may span a protein)
    {
      constexpr double shift_tolerance = 2e-4; // above the Σ matching tolerance of querySpectrumPeptideMasses_() (1e-4 Da)
      const auto near = [](const std::vector<double>& values, double v)
      {
        return std::any_of(values.begin(), values.end(), [v](double x) { return std::abs(x - v) <= shift_tolerance; });
      };
      const std::vector<std::vector<double>> levels = modShiftLevels_(true, true);
      mod_shifts_.clear();
      for (double sigma : computeSigmaDeltaSet_(true, true))
      {
        ModShift_ shift{sigma, !near(sigma_delta_set_, sigma), 0};
        while (shift.min_mods < levels.size() && !near(levels[shift.min_mods], sigma)) ++shift.min_mods;
        mod_shifts_.push_back(shift);
      }
      min_mod_shift_ = mod_shifts_.front().sigma; // ascending, with 0
      max_mod_shift_ = mod_shifts_.back().sigma;
    }

    const size_t largest_set = std::max({sigma_delta_set_.size(),
                                          sigma_delta_set_with_prot_nterm_.size(),
                                          sigma_delta_set_with_prot_cterm_.size()});
    if (is_peptide_mass_mode_ && largest_set > 64)
    {
      OPENMS_LOG_WARN << "[FragmentIndex] The peptide-mass mode Σ_delta set has "
                      << largest_set << " entries — query performance will "
                      << "scale linearly with this. Consider reducing "
                      << "modifications:variable or variable_max_per_peptide.\n";
    }
    if (is_peptide_mass_mode_ && isOpenSearchMode_())
    {
      OPENMS_LOG_WARN << "[FragmentIndex] The peptide-mass mode realizes and scores every sub-peptide in the precursor window. With an "
                      << "open-search window these are a large part of the database: expect a slow search.\n";
    }
  }

  bool FragmentIndex::isBuild() const
  {
    return is_build_;
  }

  const vector<FragmentIndex::Peptide>& FragmentIndex::getPeptides() const
  {
    return fi_peptides_;
  }

  bool FragmentIndex::isBuiltFrom(const std::vector<FASTAFile::FASTAEntry>& fasta_entries) const
  {
    if (!is_build_ || is_peptide_mass_mode_ || protein_lengths_.size() != fasta_entries.size()) return false;
    for (Size i = 0; i < fasta_entries.size(); ++i)
    {
      if (protein_lengths_[i] != fasta_entries[i].sequence.size()) return false;
    }
    return true;
  }

  bool FragmentIndex::hasProteinOccurrences(const std::vector<FASTAFile::FASTAEntry>& fasta_entries) const
  {
    if (!isBuiltFrom(fasta_entries)) return false;
    // The configured modifications themselves (not the tables built from them): a protein-terminal one, fixed or
    // variable, may make the entries of a span depend on its position in the protein.
    for (const StringList* mods : {&modifications_fixed_, &modifications_variable_})
    {
      for (const auto& mod_residue : ModifiedPeptideGenerator::getModifications(*mods).val)
      {
        const ResidueModification::TermSpecificity term = mod_residue.first->getTermSpecificity();
        if (term == ResidueModification::PROTEIN_N_TERM || term == ResidueModification::PROTEIN_C_TERM) return false;
      }
    }
    return true;
  }

  void FragmentIndex::getProteinOccurrences(Size peptide_idx, const std::vector<FASTAFile::FASTAEntry>& fasta_entries,
                                            std::vector<std::pair<UInt32, UInt32>>& occurrences) const
  {
    const Size first_new = occurrences.size();
    const Peptide& peptide = fi_peptides_[peptide_idx];
    const float mz = peptide.precursor_mz_;
    const size_t length = peptide.sequence_.second;
    const char* residues = fasta_entries[peptide.protein_idx].sequence.data() + peptide.sequence_.first;
    // The entries of the spans with these residues and slots: same precursor_mz_ (bitwise), length, mod_bitmask_ and
    // residues, in the run of equal precursor_mz_ around peptide_idx (fi_peptides_ is sorted by precursor_mz_).
    // With peptide:deduplicate, that is the entry itself.
    size_t first = peptide_idx;
    while (first > 0 && fi_peptides_[first - 1].precursor_mz_ == mz) --first;
    for (size_t i = first; i < fi_peptides_.size() && fi_peptides_[i].precursor_mz_ == mz; ++i)
    {
      const Peptide& entry = fi_peptides_[i];
      if (entry.sequence_.second == length && entry.mod_bitmask_ == peptide.mod_bitmask_
          && std::memcmp(fasta_entries[entry.protein_idx].sequence.data() + entry.sequence_.first, residues, length) == 0)
      {
        occurrences.emplace_back(entry.protein_idx, entry.sequence_.first);
      }
    }
    // The occurrences of its peptidoform that peptide:deduplicate removed (removed_occurrences_ is ordered by the kept
    // entry). A span with several entries of the peptidoform (a modification configured fixed and variable renders
    // alike) is listed once.
    const UInt32 kept = static_cast<UInt32>(peptide_idx);
    const auto removed_begin = std::lower_bound(removed_occurrences_.begin(), removed_occurrences_.end(), kept,
      [](const RemovedOccurrence& occurrence, const UInt32 index) { return occurrence.peptide_idx < index; });
    const Size first_removed = occurrences.size();
    for (auto it = removed_begin; it != removed_occurrences_.end() && it->peptide_idx == kept; ++it)
    {
      occurrences.emplace_back(it->protein_idx, it->start);
    }
    // the spans that generatePeptides() gave no entries since the span of this entry or of one of its removed
    // occurrences has the same residues and context. Not those of the other entries found above: with protein-terminal
    // modifications, an equal mod_bitmask_ there can stand for another peptidoform, whose repeats build() would have
    // assigned to that entry.
    const Size end = occurrences.size();
    appendSpanRepeats_(peptide.protein_idx, peptide.sequence_.first, peptide.sequence_.second, occurrences);
    for (Size k = first_removed; k < end; ++k)
    {
      appendSpanRepeats_(occurrences[k].first, static_cast<uint16_t>(occurrences[k].second), static_cast<uint16_t>(length), occurrences);
    }
    std::sort(occurrences.begin() + first_new, occurrences.end());
    occurrences.erase(std::unique(occurrences.begin() + first_new, occurrences.end()), occurrences.end());
  }

  void FragmentIndex::appendSpanRepeats_(UInt32 protein, uint16_t start, uint16_t length, std::vector<std::pair<UInt32, UInt32>>& occurrences) const
  {
    const auto key = [](const SpanRepeat_& r) { return std::make_tuple(r.kept_protein, r.kept_start, r.length); };
    const auto wanted = std::make_tuple(protein, start, length);
    auto it = std::lower_bound(span_repeats_.begin(), span_repeats_.end(), wanted,
                               [&key](const SpanRepeat_& r, const decltype(wanted)& w) { return key(r) < w; });
    for (; it != span_repeats_.end() && key(*it) == wanted; ++it) occurrences.emplace_back(it->protein, it->start);
  }

  std::vector<FragmentIndex::RemovedOccurrence> FragmentIndex::getRemovedOccurrences() const
  {
    if (span_repeats_.empty()) return removed_occurrences_;
    // per kept entry: the removed occurrences and the repeats of its span and of theirs, in (protein, start) order,
    // the order of the entries that the deduplication in build() alone would have removed
    std::vector<RemovedOccurrence> all;
    std::vector<std::pair<UInt32, UInt32>> occurrences;
    auto removed = removed_occurrences_.cbegin();
    for (Size idx = 0; idx < fi_peptides_.size(); ++idx)
    {
      const Peptide& peptide = fi_peptides_[idx];
      occurrences.clear();
      for (; removed != removed_occurrences_.cend() && removed->peptide_idx == idx; ++removed) occurrences.emplace_back(removed->protein_idx, removed->start);
      const Size num_removed = occurrences.size();
      appendSpanRepeats_(peptide.protein_idx, peptide.sequence_.first, peptide.sequence_.second, occurrences);
      for (Size k = 0; k < num_removed; ++k)
      {
        appendSpanRepeats_(occurrences[k].first, static_cast<uint16_t>(occurrences[k].second), peptide.sequence_.second, occurrences);
      }
      std::sort(occurrences.begin(), occurrences.end());
      for (const auto& [protein, start] : occurrences)
      {
        all.push_back({static_cast<UInt32>(idx), protein, static_cast<uint16_t>(start)});
      }
    }
    return all;
  }

}
