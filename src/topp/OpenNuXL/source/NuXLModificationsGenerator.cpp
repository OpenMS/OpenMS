// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include "NuXLModificationsGenerator.h"
#include <OpenMS/CHEMISTRY/ElementDB.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <algorithm>
#include <cmath>
#include <map>

using namespace std;

namespace OpenMS
{

//static
const ResidueModification* NuXLModificationsGenerator::registerPrecursorAdduct(const std::string& nucleotide_composition,
                                                                               const EmpiricalFormula& adduct_formula,
                                                                               const Residue& residue)
{
  std::string id = "NuXL:" + nucleotide_composition;
  EmpiricalFormula diff_formula = adduct_formula;
  double diff_mono_mass = adduct_formula.getMonoWeight();
  double diff_average_mass = adduct_formula.getAverageWeight();

  if (residue.isModified())
  {
    const ResidueModification* existing = residue.getModification();
    if (existing->getId().empty() || existing->getDiffFormula().isEmpty()) { return nullptr; }
    id += "~" + existing->getId();
    diff_mono_mass += existing->getDiffMonoMass();
    diff_average_mass += existing->getDiffAverageMass();
    diff_formula += existing->getDiffFormula();
    if (std::fabs(diff_formula.getMonoWeight() - diff_mono_mass) > 1e-3)
    {
      OPENMS_LOG_WARN << "OpenNuXL: the formula of '" << existing->getFullId() << "' (" << existing->getDiffFormula().toString()
                      << ") does not match its mass (" << existing->getDiffMonoMass() << " Da); '" << id
                      << "' is defined by mass only." << std::endl;
      diff_formula = EmpiricalFormula();
    }
  }

  ResidueModification definition;
  definition.setId(id);
  definition.setOrigin(residue.getOneLetterCode()[0]);
  definition.setTermSpecificity(ResidueModification::ANYWHERE);
  definition.setFullId();
  definition.setDiffFormula(diff_formula);
  definition.setDiffMonoMass(diff_mono_mass);
  definition.setDiffAverageMass(diff_average_mass);
  return ModificationsDB::getInstance()->registerDefinition(definition);
}

//static
bool NuXLModificationsGenerator::notInSeq(const std::string& res_seq, const std::string& query)
{
  // special case: empty query is in every seq -> false
  if (query.empty()) { return false; }

  // test all k-mers with k=size of query
  for (Int l = 0; l <= (Int)res_seq.size() - (Int)query.size(); ++l)
  {
    std::string a = StringUtils::substr(res_seq, l, query.size());
    std::string b = query;

    sort(a.begin(), a.end());
    sort(b.begin(), b.end());

    if (a == b) { return false; }
  }
  return true;
}

//static
NuXLModificationMassesResult NuXLModificationsGenerator::initModificationMassesNA(const StringList& target_nucleotides,
                                                                                     const StringList& nt_groups,
                                                                                     const std::set<char>& can_xl,
                                                                                     const StringList& mappings,
                                                                                     const StringList& modifications,
                                                                                     std::string sequence_restriction,
                                                                                     bool cysteine_adduct,
                                                                                     Int max_length,
                                                                                     const std::set<char>& standalone)
{
  std::string original_sequence_restriction = sequence_restriction;

  // 152 modification
  const std::string cysteine_adduct_string("C4H8S2O2");//FIXME: why is this changed from ancestor?
  const EmpiricalFormula cysteine_adduct_formula(cysteine_adduct_string); // 152 modification

  NuXLModificationMassesResult result;

  // parse "nucleotide=empirical formula of monophosphate"
  // create map target to formula e.g., map "U" to "C10H14N5O7P"
  map<std::string, EmpiricalFormula> map_target_to_formula;
  for (auto const & s : target_nucleotides)
  {
    vector<std::string> fields;
    StringUtils::split(s, "=", fields);
    map_target_to_formula[fields[0]] = EmpiricalFormula(fields[1]);
  }

  // read mapping of source to target
  map<char, vector<char> > map_source_to_targets;
  for (auto const & s : mappings)
  {
    vector<std::string> fields;
    StringUtils::split(s, "->", fields);
    map_source_to_targets[fields[0][0]].push_back(fields[1][0]);
  }

  // extract source nucleotides based on mapping (if provided)
  vector<char> source_nucleotides; // nucleotides as expected in the restriction sequence
  for (auto const & s : mappings)
  {
    source_nucleotides.push_back(s[0]);
  }

  if (sequence_restriction.empty())
  {
    vector<std::string> all_combinations;
    vector<std::string> actual_combinations;

    // add single source nucleotides to all_combinations
    for (Size i = 0; i != source_nucleotides.size(); ++i)
    {
      all_combinations.emplace_back(StringUtils::toStr(source_nucleotides[i]));
      actual_combinations.emplace_back(StringUtils::toStr(source_nucleotides[i]));
    }

    for (Int i = 1; i <= max_length - 1; ++i)
    {
      vector<std::string> new_combinations;
      for (Size n = 0; n != source_nucleotides.size(); ++n)
      {
        // grow actual_combinations/ all_combinations by one nucleotide
        for (Size c = 0; c != actual_combinations.size(); ++c)
        {
          new_combinations.emplace_back(source_nucleotides[n] + actual_combinations[c]);
          all_combinations.emplace_back(source_nucleotides[n] + actual_combinations[c]);
        }
      }
      actual_combinations = new_combinations;
    }

    for (Size i = 0; i != all_combinations.size(); ++i)
    {
      sequence_restriction += all_combinations[i];
    }
  }

  // erase trivial cases:
  // 1. identity: only A->A provided
  // 2. rename: only A->X provided
  // but keep cominatorial cases: e.g., both A->X and A->A provided.
  for (auto sit = map_source_to_targets.begin(); sit != map_source_to_targets.end(); )
  {
    char source = sit->first;
    char first_target = sit->second[0];

    if (sit->second.size() == 1 && source == first_target) // trivial case e.g. A->A... no substitution needed
    {
      sit = map_source_to_targets.erase(sit);
    }
    else if (sit->second.size() == 1 && source != first_target) // simple rename e.g. A->X... simply substitute all in restriction sequence
    {
      StringUtils::substitute(sequence_restriction, source, first_target);
      sit = map_source_to_targets.erase(sit);
    }
    else // multiple targets
    {
      ++sit;
    }
  }

  if (!map_source_to_targets.empty() && sequence_restriction.empty())
  {
    OPENMS_LOG_WARN << "WARNING: no restriction on sequence but multiple target nucleotides specified."
                    << "May generate huge amount of sequences considered as adduct." << endl;
  }

  using NucleotideModificationSubFormula = pair<EmpiricalFormula, bool>; // e.g., "H2O", true
  using NucleotideModification = vector<NucleotideModificationSubFormula>;
  using NucleotideModifications = vector<NucleotideModification>;

  // map nucleotide to list of empirical MS1 precursor losses/gains
  // nucleotide->all loss/gain formulas (each composed of subformulae)->subformulae
  map<std::string, NucleotideModifications> map_to_nucleotide_modifications;

  for (std::string m : modifications)
  {
    // extract target nucleotide
    if (m[1] != ':') 
    { 
      throw Exception::MissingInformation(
       __FILE__, 
       __LINE__, 
       OPENMS_PRETTY_FUNCTION, 
       " Modifications parameter must specify nucleotide and forulas in format 'U:+H2O-H2O'.");
    };

    std::string target_nucleotide(1, m[0]);

    NucleotideModification nucleotide_modification;

    m = StringUtils::substr(m, 2); // remove nucleotide and ':' from front of string

    // decompose string into subformulae
    StringUtils::substitute(m, "-", "#-");
    StringUtils::substitute(m, "+", "#+");
    vector<std::string> ems;
    StringUtils::split(m, "#", ems);
    for (Size j = 0; j != ems.size(); ++j)
    {
      if (ems[j].empty()) { continue; }

      bool mod_is_subtractive(false);

      if (ems[j][0] == '-')
      {
        mod_is_subtractive = true;
        StringUtils::remove(ems[j], '-');
      }
      else if (ems[j][0] == '+')
      {
        StringUtils::remove(ems[j], '+');
      }

      EmpiricalFormula ef(ems[j]);
      ef.setCharge(0);
      NucleotideModificationSubFormula sf = make_pair(ef, mod_is_subtractive);
      nucleotide_modification.push_back(sf);
    }
    // add formula to target nucleotide
    map_to_nucleotide_modifications[target_nucleotide].push_back(nucleotide_modification);
  }

  // generate all target sequences by substituting each source nucleotide by their target nucleotide(s)
  StringList target_sequences;
  generateTargetSequences(sequence_restriction, 0, map_source_to_targets, target_sequences);

  OPENMS_LOG_INFO << "sequence(s):" << target_sequences.size() << endl;

  if (!original_sequence_restriction.empty())
  {
    for (Size i = 0; i != target_sequences.size(); ++i)
    {
      if (target_sequences[i].size() < 60)
      {
        OPENMS_LOG_INFO << target_sequences[i] << endl;
      }
      else
      {
        OPENMS_LOG_INFO << StringUtils::prefix(target_sequences[i], 60) << "..."  << endl;
      }
    }
  }

  {
    // Append precursor modifications (e.g., "-H2O") 
    // to generate modified nucleotides: e.g.: "U" -> "U", "U-H2O", ... 
    vector<EmpiricalFormula> actual_combinations;
    vector<EmpiricalFormula> standalone_combinations; // adducts of standalone nucleotides (e.g., a cross-linker without nucleotide) are not extended to oligos
    for (auto mit = map_target_to_formula.cbegin(); mit != map_target_to_formula.cend(); ++mit)
    {
      std::string target_nucleotide = mit->first;
      OPENMS_LOG_INFO << "nucleotide: " << target_nucleotide << endl;

      EmpiricalFormula target_nucleotide_formula = mit->second;

      // get all precursor modifications for current nucleotide
      NucleotideModifications nt_mods = map_to_nucleotide_modifications[target_nucleotide];

      set<std::string> formulas_of_modified_nucleotide;
      for (const NucleotideModification & nt_mod : nt_mods) // loop over list of nucleotide specific modifications
      {
        EmpiricalFormula sum_formula(target_nucleotide_formula);
        std::string nt(target_nucleotide);
        for (NucleotideModificationSubFormula const & sf : nt_mod) // loop over subformulae
        {
          // concatenate additive / subtractive substrings (e.g., "+H2O", "-H3PO")
          EmpiricalFormula mod_ef(sf.first);
          std::string mod(sf.first.toString());
          if (sf.second) 
          {  // subtractive
            nt += "-" + mod; // e.g., U-H2O
            sum_formula = sum_formula - mod_ef;  // sum formula of e.g. U-H2O
           }
          else 
          {  // additive
            nt += "+" + mod; // e.g., U+H3PO4
            sum_formula = sum_formula + mod_ef;  // sum formula
          }
        }

        if (!formulas_of_modified_nucleotide.contains(sum_formula.toString()))
        {
          if (standalone.contains(target_nucleotide[0]))
          {
            standalone_combinations.push_back(sum_formula);
          }
          else
          {
            actual_combinations.push_back(sum_formula);
          }
          result.mod_combinations[sum_formula.toString()].insert(nt);  // add sum formula -> nucleotide
          OPENMS_LOG_INFO << "\t" << "modifications: " << nt << "\t\t" << sum_formula.toString() << endl;
        }
        else
        {
          OPENMS_LOG_WARN << "WARNING:\tNucleotide + formula combination: " << nt << "\t\t" << sum_formula.toString() 
            << " occurred several times. Did you specify it multiple times in the ini file?. Will consider skip this entry." << endl;
        }        
      }
    }

    // Generate >=1 nucleotide precursor adducts (e.g., "UU-H2O-H3PO")
    // In every loop iteration, an unmodified target_nucleotide (e.g., "U", "A", ... ) is added to the chain
    // The first element of the chain is an unmodified AND modified nucleotides.
    // That way, at most one modified nucleotide is part of the chain
    vector<EmpiricalFormula> all_combinations = actual_combinations;
    all_combinations.insert(all_combinations.end(), standalone_combinations.begin(), standalone_combinations.end());
    for (Int i = 0; i < max_length - 1; ++i)
    {
      vector<EmpiricalFormula> new_combinations;
      for (auto const & target_to_formula : map_target_to_formula) // loop over nucleotides (unmodified)
      {
        const std::string & target_nucleotide = target_to_formula.first;
        const EmpiricalFormula & target_nucleotide_formula = target_to_formula.second;
        if (standalone.contains(target_nucleotide[0])) { continue; } // standalone nucleotides are never part of an oligo

        for (EmpiricalFormula const & ac : actual_combinations) // append unmodified nucleotide to yield a (i+1)-mer
        {
          new_combinations.push_back(target_nucleotide_formula + ac - EmpiricalFormula("H2O")); // -H2O because of condensation reaction
          all_combinations.push_back(target_nucleotide_formula + ac - EmpiricalFormula("H2O")); // " "
          const auto& ambiguities = result.mod_combinations[ac.toString()];
          for (auto const & s : ambiguities)
          {
            if (standalone.contains(s[0])) { continue; } // same formula as a standalone adduct: don't extend the standalone one
            result.mod_combinations[all_combinations.back().toString()].insert(target_nucleotide + s);
            OPENMS_LOG_DEBUG << target_nucleotide + s << endl;
          }
        }
      }
      actual_combinations = new_combinations;
    }

    for (Size i = 0; i != all_combinations.size(); ++i)
    {
      result.formula2mass[all_combinations[i].toString()] = all_combinations[i].getMonoWeight();
    }
  }

  OPENMS_LOG_INFO << "Filtering on restrictions... " << endl;

  // Remove precursor adducts that
  // 1) do not contain a cross-linkable nucleotide
  // 2) or contain no cross-linkable nucleotide that is part of the restricted target sequences
  // 3) exceed maximum number of nucleotides
  // 4) has multiple occurrences of lower-case nucleotides/sugars 
  //      - (e.g, "d" may only occur once to model binding to deoxyribose)

  // keep track if a sorted nucleotide composition and modification has already been added
  // e.g. we would not add both: UC-H2O-NH3 and CU-NH5O 
  std::vector<pair<std::string, double> > unique_nucleotide_and_mod_composition;

  std::vector<pair<std::string, std::string> > violates_restriction; // elemental composition, nucleotide style formula
  for (const auto& [formula, mass] : result.formula2mass)
  {
    // remove additive or subtractive modifications from string as these are not used in string comparison
    const NuXLModificationMassesResult::NucleotideFormulas& ambiguities = result.mod_combinations[formula];
    for (std::string const & s : ambiguities)
    {
      std::string nucleotide_style_formula(s);

      // get nucleotide formula without losses / gains (e.g., "U" instead of "U-H2O")
      Size p1 = nucleotide_style_formula.find('-');
      Size p2 = nucleotide_style_formula.find('+');
      Size p = min(p1, p2);
      if (p != std::string::npos)
      {
        nucleotide_style_formula = StringUtils::prefix(nucleotide_style_formula, p);
      }
      // sort nucleotides so we compare based on nucleotide composition 
      // e.g.: AC-H2O and CA-H2O are considered the same
      std::sort(nucleotide_style_formula.begin(), nucleotide_style_formula.end());

      // restrict mandatory cross-linked nts/sugars (lowercase letters) to one
      // e.g., could be a sugar that MUST be cross-linked
       size_t count_lower = count_if(nucleotide_style_formula.begin(), nucleotide_style_formula.end(), 
               [](unsigned char c) { return islower(c); });

      if (count_lower >= 2)
      {
        violates_restriction.emplace_back(formula, s);
        continue;
      }
      
      // check if nucleotide formula contains a cross-linkable amino acid
      bool has_xl_nt(false);
      for (auto const & c : nucleotide_style_formula) { if (can_xl.contains(c)) { has_xl_nt = true; break;};  }

      if (!has_xl_nt) 
      { // no cross-linked nucleotide => not valid
        violates_restriction.emplace_back(formula, s);
        continue;
      }

      // check if nucleotide sequence too long
      if ((int)nucleotide_style_formula.size() > max_length) 
      {
        violates_restriction.emplace_back(formula, s); 
        continue;
      }

      // check if nucleotides from more than one nt_group are present (e.g., from DNA and RNA)
      Size found_in_n_groups(0);
      for (const std::string & n : nt_groups)
      { 
        if (nucleotide_style_formula.find_first_of(n) != string::npos) { ++found_in_n_groups; }
      }
      // nucleotide style formula (e.g., AATU matches to more than one group (e.g., RNA and DNA))?
      if (found_in_n_groups > 1)
      {
        violates_restriction.emplace_back(formula, s); 
        continue;
      }

      // check if nucleotide is contained in at least one of the target sequences
      // (standalone nucleotides, e.g. a cross-linker without nucleotide, are not part of the nucleic acid sequence)
      const bool is_standalone = any_of(nucleotide_style_formula.begin(), nucleotide_style_formula.end(),
               [&standalone](char c) { return standalone.contains(c); });
      bool containment_violated(false);
      Size violation_count(0);
      for (const std::string & current_target_seq : target_sequences)
      {
        if (notInSeq(current_target_seq, nucleotide_style_formula)) { ++violation_count; }
      }

      if (!is_standalone && violation_count == target_sequences.size()) { containment_violated = true; }

      if (containment_violated)
      { 
        violates_restriction.emplace_back(formula, s); // chemical formula, nucleotide style formula pair violates restrictions
      }

      // last check: if the sorted nucleotide composition string and mass have already been added
      // if so, we don't need to consider that composition again
      if (
        find(unique_nucleotide_and_mod_composition.begin(), 
        unique_nucleotide_and_mod_composition.end(),
        make_pair(nucleotide_style_formula, mass)) != unique_nucleotide_and_mod_composition.end())
      {
        violates_restriction.emplace_back(formula, s); 
      }

      // record that nucleotide and mod combination has passed all filters and will be considered in further processing
      unique_nucleotide_and_mod_composition.emplace_back(nucleotide_style_formula, mass);
    }
  }

  for (size_t i = 0; i != violates_restriction.size(); ++i)
  {
    const std::string& chemical_formula = violates_restriction[i].first;
    result.mod_combinations[chemical_formula].erase(violates_restriction[i].second);
    OPENMS_LOG_DEBUG << "filtered sequence: " 
              << chemical_formula 
              << "\t" 
              << violates_restriction[i].second << endl;
  }

  // standard associative-container erase idiom
  for (auto mcit = result.mod_combinations.begin(); mcit != result.mod_combinations.end(); )
  {
    if (mcit->second.empty())
    {
      result.formula2mass.erase(mcit->first); // remove from mod masses
      mcit = result.mod_combinations.erase(mcit);
    }
    else
    {
      ++mcit;
    }
  }

  // Optional: add cystein (DTT) adduct
  if (cysteine_adduct)
  {
    result.formula2mass[cysteine_adduct_formula.toString()] = cysteine_adduct_formula.getMonoWeight();
    result.mod_combinations[cysteine_adduct_formula.toString()].insert(cysteine_adduct_string);
  }

  // output index -> empirical formula -> (ambiguous) nucleotide formulas
  // nucleotide formulas which only differ in nucleotide ordering are only printed once
  // e.g. 5 C19H24N7O12P1 573.122 ( AU-H1O3P1 )
  double index = 1;
  for (auto const & m : result.formula2mass)
  {
    if (cysteine_adduct && m.first == cysteine_adduct_formula.toString())
    {
      OPENMS_LOG_INFO << "Precursor adduct " << index++ << "\t:\t" << m.first << " " << m.second << " ( cysteine adduct )" << endl;
      continue;
    }

    OPENMS_LOG_INFO << "Precursor adduct " << index++ << "\t:\t" << m.first << " " << m.second << " ( ";

    const NuXLModificationMassesResult::NucleotideFormulas& ambiguities = result.mod_combinations[m.first];
    set<std::string> printed;

    // for all ambiguities (same empirical formula)
    for (std::string nucleotide_style_formula : ambiguities)
    {
      Size p1 = nucleotide_style_formula.find('-');
      Size p2 = nucleotide_style_formula.find('+');
      Size p = min(p1, p2);

      // sort nucleotides up to beginning of modification (first '+' or '-')
      if (p != std::string::npos)
      {
        std::sort(nucleotide_style_formula.begin(), nucleotide_style_formula.begin() + p);
      }
      else
      {
        std::sort(nucleotide_style_formula.begin(), nucleotide_style_formula.end());
      }

      // only print ambiguous sequences once
      if (!printed.contains(nucleotide_style_formula))
      {
        OPENMS_LOG_INFO << nucleotide_style_formula << " ";
        printed.insert(nucleotide_style_formula);
      }
      else
      {
        OPENMS_LOG_DEBUG << "Same nucleotide composition generated for: " << nucleotide_style_formula 
          << " will only consider it once to prevent duplicate precursor adducts." << endl;
      }
    }
    OPENMS_LOG_INFO << ")" << endl;
  }
  OPENMS_LOG_INFO << "Finished generation of modification masses." << endl;
  return result;
}

//static
void  NuXLModificationsGenerator::generateTargetSequences(const std::string& res_seq,
                                                           Size param_pos,
                                                           const map<char, vector<char> >& map_source2target,
                                                           StringList& target_sequences)
{
  while (param_pos < res_seq.size())
  {
    // check if current character is in source 2 target map
    auto target_iterator = map_source2target.find(res_seq[param_pos]);
    if (target_iterator == map_source2target.end())
    {
      ++param_pos;
    }
    else // yes?
    {
      const vector<char>& targets = target_iterator->second;
      for (Size i = 0; i != targets.size(); ++i)
      {
        // modify sequence
        std::string mod_seq = res_seq;
        if (mod_seq[param_pos] != targets[i])
        {
          mod_seq[param_pos] = targets[i];
          generateTargetSequences(mod_seq, param_pos + 1, map_source2target, target_sequences);
        }
      }
      ++param_pos;
    }
  }

  // check and add only valid sequences (containing only target nucleotides or nucleotides that are both source and target nucleotides)
  Size count = 0;
  for (Size pos = 0; pos != res_seq.size(); ++pos)
  {
    auto target_iterator = map_source2target.find(res_seq[pos]);

    // no pure source nucleotide?
    if (target_iterator == map_source2target.end())
    {
      count++;
    }
    else // check if source nucleotide is also a valid target nucleotide
    {
      const vector<char>& targets = target_iterator->second;
      for (Size i = 0; i != targets.size(); ++i)
      {
        if (res_seq[pos] == targets[i]) { count++; }
      }
    }
  }

  if (count == res_seq.size())
  {
    target_sequences.push_back(res_seq);
  }
}

}

