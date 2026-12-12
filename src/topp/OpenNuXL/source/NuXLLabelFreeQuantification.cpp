// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include "NuXLLabelFreeQuantification.h"

#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderIdentificationAlgorithm.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

#include <cmath>
#include <memory>

namespace OpenMS
{
  namespace
  {
    /// The modification of adduct formula @p formula at @p term_spec (origin @p residue for ANYWHERE), registered once
    const ResidueModification* adductModification(const EmpiricalFormula& formula, ResidueModification::TermSpecificity term_spec,
                                                  char residue)
    {
      const std::string id = std::string(NuXLLabelFreeQuantification::ADDUCT_MODIFICATION_PREFIX) + formula.toString();
      std::string site;
      switch (term_spec)
      {
        case ResidueModification::C_TERM: site = "C-term"; break;
        case ResidueModification::N_TERM: site = "N-term"; break;
        default: site = std::string(1, residue); break;
      }
      const std::string full_id = id + " (" + site + ")";

      const ModificationsDB* mod_db = ModificationsDB::getInstance();
      if (mod_db->has(full_id))
      {
        bool multiple_matches = false;
        const ResidueModification* existing = mod_db->searchModificationsFast(full_id, multiple_matches);
        if (existing != nullptr) return existing;
      }

      const double diff_mono = formula.getMonoWeight();
      auto mod = std::make_unique<ResidueModification>();
      mod->setId(id);
      mod->setFullId(full_id);
      mod->setFullName("NuXL adduct " + formula.toString());
      mod->setTermSpecificity(term_spec);
      mod->setDiffFormula(formula); // the isotope distribution of the precursor
      mod->setDiffMonoMass(diff_mono);
      mod->setDiffAverageMass(formula.getAverageWeight());
      if (term_spec == ResidueModification::ANYWHERE)
      {
        const Residue* res = ResidueDB::getInstance()->getResidue(static_cast<unsigned char>(residue));
        mod->setOrigin(residue);
        mod->setMonoMass(diff_mono + res->getMonoWeight());
        mod->setAverageMass(formula.getAverageWeight() + res->getAverageWeight());
      }
      else if (term_spec == ResidueModification::N_TERM)
      {
        mod->setMonoMass(diff_mono + Residue::getInternalToNTerm().getMonoWeight());
      }
      else
      {
        mod->setMonoMass(diff_mono + Residue::getInternalToCTerm().getMonoWeight());
      }
      return mod_db->addModification(std::move(mod));
    }
  }

  AASequence NuXLLabelFreeQuantification::precursorSequence(const PeptideHit& hit, const AdductFormulas& adduct_formulas)
  {
    AASequence seq = hit.getSequence();
    // a localized adduct is the modification "NuXL:<adduct>" of its residue ("NuXL:<adduct>~<modification>" folded with
    // the residue's own modification): taken off, so that the hits of a precursor have one sequence whatever their site
    for (Size i = 0; i < seq.size(); ++i)
    {
      if (!seq[i].isModified()) continue;
      const std::string& id = seq[i].getModification()->getId();
      if (!StringUtils::hasPrefix(id, "NuXL:")) continue;
      const std::string::size_type tilde = id.find('~');
      if (tilde == std::string::npos)
      {
        seq.setModification(i, std::string()); // removes it
      }
      else
      {
        seq.setModification(i, ModificationsDB::getInstance()->getModification(id.substr(tilde + 1), seq[i].getOneLetterCode(),
                                                                                ResidueModification::ANYWHERE));
      }
    }

    const std::string adduct = hit.getMetaValue("NuXL:NA", std::string()).toString();
    if (adduct.empty() || adduct == "none") return seq;

    const auto it = adduct_formulas.find(adduct);
    if (it == adduct_formulas.end())
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "adduct '" + adduct + "' (no sum formula)");
    }
    const EmpiricalFormula& formula = it->second;
    if (formula.isEmpty()) return seq;

    if (!seq.hasCTerminalModification())
    {
      seq.setCTerminalModification(adductModification(formula, ResidueModification::C_TERM, 'X'));
    }
    else if (!seq.hasNTerminalModification())
    {
      seq.setNTerminalModification(adductModification(formula, ResidueModification::N_TERM, 'X'));
    }
    else
    {
      Size i = 0;
      while (i < seq.size() && seq[i].isModified()) { ++i; }
      if (i == seq.size())
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "No place left for the adduct '" + adduct + "' on the modified sequence", seq.toString());
      }
      seq.setModification(i, adductModification(formula, ResidueModification::ANYWHERE, seq[i].getOneLetterCode()[0]));
    }

    // the search's precursor m/z ("CalcMass"): not met if the adduct could not be taken off (a localized adduct kept as
    // a mass delta)
    if (hit.metaValueExists("CalcMass") && hit.getCharge() != 0 &&
        std::fabs(seq.getMZ(hit.getCharge()) - static_cast<double>(hit.getMetaValue("CalcMass"))) > 1e-3)
    {
      return AASequence();
    }
    return seq;
  }

  NuXLLabelFreeQuantification::Quantifications NuXLLabelFreeQuantification::quantify(
    const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& proteins, MSExperiment&& ms1,
    const AdductFormulas& adduct_formulas, const Settings& settings, FeatureMap* features)
  {
    // the precursors: the top hit of each identification (targets only), its adduct a modification of its sequence
    PeptideIdentificationList seeds;
    for (const PeptideIdentification& pid : peptide_ids)
    {
      if (pid.getHits().empty() || !pid.metaValueExists("spectrum_reference")) continue;
      const PeptideHit& top = pid.getHits()[0];
      if (top.isDecoy() || top.getSequence().empty()) continue;
      PeptideIdentification seed;
      seed.setIdentifier(pid.getIdentifier());
      seed.setRT(pid.getRT());
      seed.setMZ(pid.getMZ());
      seed.setScoreType(pid.getScoreType());
      seed.setHigherScoreBetter(pid.isHigherScoreBetter());
      seed.setMetaValue("spectrum_reference", pid.getMetaValue("spectrum_reference"));
      AASequence precursor = precursorSequence(top, adduct_formulas);
      if (precursor.empty()) continue;
      PeptideHit hit(top.getScore(), 1, top.getCharge(), std::move(precursor));
      hit.setPeptideEvidences(top.getPeptideEvidences());
      seed.getHits().push_back(std::move(hit));
      seeds.push_back(std::move(seed));
    }
    Quantifications quantified;
    if (seeds.empty()) return quantified;

    FeatureFinderIdentificationAlgorithm ffid;
    Param params = ffid.getDefaults();
    params.setValue("extract:mz_window", settings.mz_window);
    params.setValue("extract:n_isotopes", static_cast<int>(settings.n_isotopes));
    params.setValue("detect:peak_width", settings.peak_width);
    params.setValue("detect:mapping_tolerance", settings.mapping_tolerance);
    ffid.setParameters(params);
    ffid.setFromMS1Data(std::move(ms1));

    FeatureMap found;
    ffid.run(seeds, proteins, found);

    for (const Feature& feature : found)
    {
      for (const PeptideIdentification& pid : feature.getPeptideIdentifications())
      {
        if (!pid.metaValueExists("spectrum_reference")) continue;
        quantified[pid.getMetaValue("spectrum_reference").toString()] = feature.getIntensity();
      }
    }
    OPENMS_LOG_INFO << "Label-free quantification: " << found.size() << " features of the precursors of " << seeds.size()
                    << " identified spectra, " << quantified.size() << " of them mapped to a feature." << std::endl;
    if (features != nullptr) *features = std::move(found);
    return quantified;
  }

  Size NuXLLabelFreeQuantification::annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications)
  {
    Size annotated = 0;
    for (PeptideIdentification& pid : peptide_ids)
    {
      if (!pid.metaValueExists("spectrum_reference")) continue;
      const auto it = quantifications.find(pid.getMetaValue("spectrum_reference").toString());
      if (it == quantifications.end()) continue;
      for (PeptideHit& hit : pid.getHits())
      {
        hit.setMetaValue(INTENSITY, it->second);
      }
      ++annotated;
    }
    return annotated;
  }
} // namespace OpenMS
