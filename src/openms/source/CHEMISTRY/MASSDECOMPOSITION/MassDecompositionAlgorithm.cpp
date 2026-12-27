// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/MassDecompositionAlgorithm.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ModificationDefinition.h>
#include <OpenMS/CHEMISTRY/ModificationDefinitionsSet.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <iostream>
#include <map>
#include <memory>
using namespace std;

namespace OpenMS
{
  MassDecompositionAlgorithm::MassDecompositionAlgorithm() :
    DefaultParamHandler("MassDecompositionAlgorithm")
  {
    defaults_.setValue("decomp_weights_precision", 0.01, "precision used to calculate the decompositions, this only affects cache usage!", {"advanced"});
    defaults_.setValue("tolerance", 0.3, "tolerance which is allowed for the decompositions");

    vector<std::string> all_mods;
    ModificationsDB::getInstance()->getAllSearchModifications(all_mods);
    defaults_.setValue("fixed_modifications", std::vector<std::string>(), "fixed modifications, specified using UniMod (www.unimod.org) terms, e.g. 'Carbamidomethyl (C)' or 'Oxidation (M)'");
    defaults_.setValidStrings("fixed_modifications", all_mods);
    defaults_.setValue("variable_modifications", std::vector<std::string>(), "variable modifications, specified using UniMod (www.unimod.org) terms, e.g. 'Carbamidomethyl (C)' or 'Oxidation (M)'");
    defaults_.setValidStrings("variable_modifications", all_mods);
    defaults_.setValue("residue_set", "Natural19WithoutI", "The predefined amino acid set that should be used, see doc of ResidueDB for possible residue sets", {"advanced"});
    set<std::string> residue_sets = ResidueDB::getInstance()->getResidueSets();
    defaults_.setValidStrings("residue_set", vector<std::string>(residue_sets.begin(), residue_sets.end()));
    defaultsToParam_();
  }

  MassDecompositionAlgorithm::~MassDecompositionAlgorithm() = default;

  void MassDecompositionAlgorithm::getDecompositions(vector<MassDecomposition> & decomps, double mass)
  {
    double tolerance((double) param_.getValue("tolerance"));
    ims::RealMassDecomposer::decompositions_type decompositions = decomposer_->getDecompositions(mass, tolerance);

    for (const auto& decomposition : decompositions)
    {
      std::string d;
      for (ims::IMSAlphabet::size_type i = 0; i < alphabet_->size(); ++i)
      {
        if (decomposition[i] > 0)
        {
          d += alphabet_->getName(i);
          d += StringUtils::toStr(decomposition[i]);
          d += ' ';
        }
      }
      StringUtils::trim(d);
      decomps.emplace_back(d);
    }
  }

  void MassDecompositionAlgorithm::updateMembers_()
  {
    // todo add accessor to tolerance, it is called very often in CID mode

    std::map<char, double> aa_to_weight;

    set<const Residue *> residues = ResidueDB::getInstance()->getResidues(std::string(param_.getValue("residue_set").toString()));

    for (const Residue* residue : residues)
    {
      aa_to_weight[residue->getOneLetterCode()[0]] = residue->getMonoWeight(Residue::Internal);
    }

    // now handle the modifications
    ModificationDefinitionsSet mod_set(ListUtils::toStringList<std::string>(param_.getValue("fixed_modifications")), ListUtils::toStringList<std::string>(param_.getValue("variable_modifications")));
    for (const ModificationDefinition& mod_def : mod_set.getFixedModifications())
    {
      const ResidueModification& mod = mod_def.getModification();
      if (mod.getOrigin() == 'X')
      {
        cerr << "MassDecompositionAlgorithm: Warning: cannot handle modification " << mod.getName() << ", because aa is ambiguous (" << mod.getOrigin() << "), ignoring modification!" << endl;
        continue;
      }
      const char aa = mod.getOrigin();

      if (mod.getMonoMass() != 0)
      {
        aa_to_weight[aa] = mod.getMonoMass();
      }
      else if (mod.getDiffMonoMass() != 0)
      {
        aa_to_weight[aa] += mod.getDiffMonoMass();
      }
      else
      {
        cerr << "MassDecompositionAlgorithm: Warning: cannot handle modification " << mod.getName() << ", because no monoisotopic mass value was found! Ignoring modification!" << endl;
      }
    }

    // variable modifications are encoded as the lower-case letters 'a' to 'z'
    if (mod_set.getVariableModifications().size() > 26)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "MassDecompositionAlgorithm supports at most 26 variable modifications, but " + std::to_string(mod_set.getVariableModifications().size()) + " were given.");
    }
    char next_mod_name = 'a';
    for (const ModificationDefinition& mod_def : mod_set.getVariableModifications())
    {
      const ResidueModification& mod = mod_def.getModification();
      // the name is consumed even if the modification is skipped below
      const char aa = next_mod_name++;

      if (mod.getOrigin() == 'X')
      {
        cerr << "MassDecompositionAlgorithm: Warning: cannot handle modification " << mod.getName() << ", because aa is ambiguous (" << mod.getOrigin() << "), ignoring modification!" << endl;
        continue;
      }
      const char origin_aa = mod.getOrigin();

      if (mod.getMonoMass() != 0)
      {
        aa_to_weight[aa] = mod.getMonoMass();
      }
      else if (mod.getDiffMonoMass() != 0)
      {
        aa_to_weight[aa] = aa_to_weight[origin_aa] + mod.getDiffMonoMass();
      }
      else
      {
        cerr << "Warning: cannot handle modification " << mod.getName() << ", because no monoisotopic mass value was found! Ignoring modification!" << endl;
      }
    }

    // init mass decomposer
    alphabet_ = std::make_unique<ims::IMSAlphabet>();
    for (const auto& [aa, weight] : aa_to_weight)
    {
      alphabet_->push_back(StringUtils::toStr(aa), weight);
    }

    // initializes weights
    ims::Weights weights(alphabet_->getMasses(), (double) param_.getValue("decomp_weights_precision"));

    // optimize alphabet by dividing by gcd
    weights.divideByGCD();

    // decomposes real values
    decomposer_ = std::make_unique<ims::RealMassDecomposer>(weights);
  }

} // namespace OpenMS
