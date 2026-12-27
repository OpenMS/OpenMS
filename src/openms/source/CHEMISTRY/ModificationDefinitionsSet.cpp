// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------
//

#include <OpenMS/CHEMISTRY/ModificationDefinitionsSet.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

using namespace std;

namespace OpenMS
{
  ModificationDefinitionsSet::ModificationDefinitionsSet() :
    max_mods_per_peptide_(0)
  {
  }

  ModificationDefinitionsSet::ModificationDefinitionsSet(const ModificationDefinitionsSet& rhs) = default;

  ModificationDefinitionsSet::ModificationDefinitionsSet(const StringList& fixed_modifications, const StringList& variable_modifications) :
    max_mods_per_peptide_(0)
  {
    setModifications(fixed_modifications, variable_modifications);
  }

  ModificationDefinitionsSet::~ModificationDefinitionsSet() = default;

  void ModificationDefinitionsSet::setMaxModifications(Size max_mod)
  {
    max_mods_per_peptide_ = max_mod;
  }

  Size ModificationDefinitionsSet::getMaxModifications() const
  {
    return max_mods_per_peptide_;
  }

  Size ModificationDefinitionsSet::getNumberOfModifications() const
  {
    return variable_mods_.size() + fixed_mods_.size();
  }

  Size ModificationDefinitionsSet::getNumberOfFixedModifications() const
  {
    return fixed_mods_.size();
  }

  Size ModificationDefinitionsSet::getNumberOfVariableModifications() const
  {
    return variable_mods_.size();
  }

  void ModificationDefinitionsSet::addModification(const ModificationDefinition& mod_def)
  {
    (mod_def.isFixedModification() ? fixed_mods_ : variable_mods_).insert(mod_def);
  }

  void ModificationDefinitionsSet::setModifications(const set<ModificationDefinition>& mods)
  {
    fixed_mods_.clear();
    variable_mods_.clear();
    for (const ModificationDefinition& mod_def : mods)
    {
      addModification(mod_def);
    }
  }

  void ModificationDefinitionsSet::setModifications(const std::string& fixed_modifications, const std::string& variable_modifications)
  {
    setModifications(ListUtils::create<std::string>(fixed_modifications), ListUtils::create<std::string>(variable_modifications));
  }

  void ModificationDefinitionsSet::setModifications(const StringList& fixed_modifications, const StringList& variable_modifications)
  {
    fixed_mods_.clear();
    variable_mods_.clear();
    for (const std::string& name : fixed_modifications)
    {
      fixed_mods_.emplace(name, true);
    }
    for (const std::string& name : variable_modifications)
    {
      variable_mods_.emplace(name, false);
    }
  }

  set<ModificationDefinition> ModificationDefinitionsSet::getModifications() const
  {
    set<ModificationDefinition> mods = fixed_mods_;
    mods.insert(variable_mods_.begin(), variable_mods_.end());
    return mods;
  }

  namespace
  {
    set<std::string> namesOf_(const set<ModificationDefinition>& mod_defs)
    {
      set<std::string> names;
      for (const ModificationDefinition& mod_def : mod_defs)
      {
        names.insert(mod_def.getModificationName());
      }
      return names;
    }
  }

  set<std::string> ModificationDefinitionsSet::getModificationNames() const
  {
    set<std::string> mod_names = namesOf_(variable_mods_);
    mod_names.merge(namesOf_(fixed_mods_));
    return mod_names;
  }

  void ModificationDefinitionsSet::getModificationNames(StringList& fixed_modifications, StringList& variable_modifications) const
  {
    fixed_modifications.clear();
    fixed_modifications.reserve(fixed_mods_.size());
    for (const ModificationDefinition& mod_def : fixed_mods_)
    {
      fixed_modifications.push_back(mod_def.getModificationName());
    }
    variable_modifications.clear();
    variable_modifications.reserve(variable_mods_.size());
    for (const ModificationDefinition& mod_def : variable_mods_)
    {
      variable_modifications.push_back(mod_def.getModificationName());
    }
  }

  const set<ModificationDefinition>& ModificationDefinitionsSet::getFixedModifications() const
  {
    return fixed_mods_;
  }

  const set<ModificationDefinition>& ModificationDefinitionsSet::getVariableModifications() const
  {
    return variable_mods_;
  }

  set<std::string> ModificationDefinitionsSet::getFixedModificationNames() const
  {
    return namesOf_(fixed_mods_);
  }

  set<std::string> ModificationDefinitionsSet::getVariableModificationNames() const
  {
    return namesOf_(variable_mods_);
  }

  ModificationDefinitionsSet& ModificationDefinitionsSet::operator=(const ModificationDefinitionsSet& rhs) = default;

  bool ModificationDefinitionsSet::isCompatible(const AASequence& peptide) const
  {
    const set<std::string> fixed_names = getFixedModificationNames();
    // no modifications present and needed
    if (fixed_names.empty() && !peptide.isModified())
    {
      return true;
    }

    // check whether the fixed modifications are fulfilled
    for (const std::string& fixed_name : fixed_names)
    {
      const ResidueModification* fixed_mod = ModificationsDB::getInstance()->getModification(fixed_name);
      const char origin = fixed_mod->getOrigin();
      for (const Residue& residue : peptide)
      {
        const std::string& code = residue.getOneLetterCode();
        if (code.size() == 1 && code[0] == origin)
        {
          // the residue has to carry the same modification
          if (!residue.isModified() || fixed_mod->getId() != residue.getModificationName())
          {
            return false;
          }
        }
      }
    }

    // check whether other modifications than the defined ones are present
    const set<std::string> var_names = getVariableModificationNames();
    auto is_defined = [&](const ResidueModification* mod)
    {
      const std::string& full_id = mod->getFullId();
      return var_names.contains(full_id) || fixed_names.contains(full_id);
    };
    for (const Residue& residue : peptide)
    {
      if (residue.isModified() && !is_defined(residue.getModification()))
      {
        return false;
      }
    }
    if (peptide.hasNTerminalModification() && !is_defined(peptide.getNTerminalModification()))
    {
      return false;
    }
    if (peptide.hasCTerminalModification() && !is_defined(peptide.getCTerminalModification()))
    {
      return false;
    }
    return true;
  }

  bool ModificationDefinitionsSet::operator==(const ModificationDefinitionsSet& rhs) const
  {
    return variable_mods_ == rhs.variable_mods_ &&
           fixed_mods_ == rhs.fixed_mods_ &&
           max_mods_per_peptide_ == rhs.max_mods_per_peptide_;
  }

  bool ModificationDefinitionsSet::operator!=(const ModificationDefinitionsSet& rhs) const
  {
    return !(*this == rhs);
  }

  void ModificationDefinitionsSet::addMatches_(multimap<double, ModificationDefinition>& matches, double mass, const std::string& residue, ResidueModification::TermSpecificity term_spec, const set<ModificationDefinition>& source, bool is_delta, double tolerance)
  {
    for (const ModificationDefinition& mod_def : source)
    {
      const ResidueModification& mod = mod_def.getModification();
      // do the residues match?
      char origin = mod.getOrigin();
      if (!(residue.empty() || (origin == 'X') || (residue[0] == origin) ||
            (residue == ".") || (residue == "X"))) continue;
      // do the term specificities match?
      if (!((term_spec == ResidueModification::NUMBER_OF_TERM_SPECIFICITY) ||
            (term_spec == mod.getTermSpecificity()))) continue;
      // do the masses match?
      double mod_mass = mod.getDiffMonoMass();
      if (!is_delta)
      {
        mod_mass = mod.getMonoMass();
        if ((mod_mass <= 0) && !residue.empty())
        {
          // no absolute mass stored? - calculate it based on the residue
          // (see 'ModificationsDB::getBestModificationByMonoMass'):
          const Residue* res = ResidueDB::getInstance()->getResidue(residue);
          if (res == nullptr) continue;
          double weight = (res->getMonoWeight() -
                           res->getInternalToFull().getMonoWeight());
          mod_mass = mod.getDiffMonoMass() + weight;
        }
      }
      const double mass_error = fabs(mod_mass - mass);
      if (mass_error > tolerance) continue;
      matches.insert(make_pair(mass_error, mod_def));
    }
  }

  void ModificationDefinitionsSet::findMatches(multimap<double, ModificationDefinition>& matches, double mass, const std::string& residue, ResidueModification::TermSpecificity term_spec, bool consider_fixed, bool consider_variable, bool is_delta, double tolerance) const
  {
    if (!consider_variable && !consider_fixed)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No modifications to consider - set 'consider_variable' and/or 'consider_fixed' to true.");
    }

    matches.clear();
    if (consider_fixed)
    {
      addMatches_(matches, mass, residue, term_spec, fixed_mods_, is_delta, tolerance);
    }
    if (consider_variable)
    {
      addMatches_(matches, mass, residue, term_spec, variable_mods_, is_delta, tolerance);
    }
  }

  // @TODO: should this function handle "max_mods_per_peptide_" as well?
  void ModificationDefinitionsSet::inferFromPeptides(const PeptideIdentificationList& peptides)
  {
    // amino acid (or terminus) -> set of modifications (incl. no mod. = 0):
    map<std::string, set<const ResidueModification*> > mod_map;

    for (const PeptideIdentification& pep : peptides)
    {
      for (const PeptideHit& hit : pep.getHits())
      {
        const AASequence& seq = hit.getSequence();
        mod_map["N-term"].insert(seq.getNTerminalModification());
        mod_map["C-term"].insert(seq.getCTerminalModification());
        for (const Residue& residue : seq)
        {
          mod_map[residue.getOneLetterCode()].insert(residue.getModification());
        }
      }
    }

    fixed_mods_.clear();
    variable_mods_.clear();
    for (const auto& [aa, mods] : mod_map)
    {
      // if there's only one mod, it's probably a fixed one:
      if ((mods.size() == 1) && (*mods.begin() != nullptr))
      {
        fixed_mods_.emplace(**mods.begin(), true);
      }
      else // variable mod(s)
      {
        for (const ResidueModification* mod : mods)
        {
          if (mod != nullptr)
          {
            variable_mods_.emplace(*mod, false);
          }
        }
      }
    }
  }

} // namespace OpenMS
