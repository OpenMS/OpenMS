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
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderIdentificationAlgorithm.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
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
      if (i == seq.size()) return AASequence(); // no place left for the adduct: not modelled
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

  std::string NuXLLabelFreeQuantification::precursorKey(const PeptideHit& hit, const AdductFormulas& adduct_formulas)
  {
    try
    {
      const AASequence seq = precursorSequence(hit, adduct_formulas);
      if (seq.empty()) return std::string();
      return seq.toString() + "/" + std::to_string(hit.getCharge());
    }
    catch (const Exception::ElementNotFound&)
    {
      return std::string();
    }
  }

  NuXLLabelFreeQuantification::Quantifications NuXLLabelFreeQuantification::quantify(
    const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& proteins, MSExperiment&& ms1,
    const AdductFormulas& adduct_formulas, const Settings& settings, FeatureMap* features)
  {
    // the precursors: the top hit of each identification (targets only), its adduct a modification of its sequence
    PeptideIdentificationList seeds;
    Size not_modelled = 0;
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
      // FAIMS: the compensation voltage of the spectrum, so that the seed is quantified in that CV group only
      if (pid.metaValueExists(Constants::UserParam::FAIMS_CV))
      {
        seed.setMetaValue(Constants::UserParam::FAIMS_CV, pid.getMetaValue(Constants::UserParam::FAIMS_CV));
      }
      AASequence precursor;
      try
      {
        precursor = precursorSequence(top, adduct_formulas);
      }
      catch (const Exception::ElementNotFound&) {} // stays empty
      if (precursor.empty())
      {
        ++not_modelled;
        continue;
      }
      PeptideHit hit(top.getScore(), 1, top.getCharge(), std::move(precursor));
      hit.setPeptideEvidences(top.getPeptideEvidences());
      seed.getHits().push_back(std::move(hit));
      seeds.push_back(std::move(seed));
    }
    if (not_modelled > 0)
    {
      OPENMS_LOG_WARN << "Label-free quantification: the precursors of " << not_modelled
                      << " identified spectra cannot be modelled (no place for the adduct on the modified sequence, an adduct"
                         " without sum formula, or a mass that differs from the search's) and are not quantified." << std::endl;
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

    // the seeds that each feature quantifies, as peptide identifications (the map holds them as identification data)
    const MapPeptideIdentifications identifications = IdentificationDataConverter::exportMapIdentifications(found);
    for (Size f = 0; f < found.size(); ++f)
    {
      const Feature& feature = found[f];
      for (const PeptideIdentification& pid : identifications.at({f}))
      {
        if (!pid.metaValueExists("spectrum_reference") || pid.getHits().empty()) continue;
        const PeptideHit& seed_hit = pid.getHits()[0]; // the seed's: its sequence is the precursor's
        Quantification q{seed_hit.getSequence().toString() + "/" + std::to_string(seed_hit.getCharge()), feature.getIntensity(), f};
        // (one feature per identification; should one be in several, e.g. overlapping regions: the largest)
        auto [it, inserted] = quantified.emplace(pid.getMetaValue("spectrum_reference").toString(), q);
        if (!inserted && q.intensity > it->second.intensity) it->second = std::move(q);
      }
    }
    OPENMS_LOG_INFO << "Label-free quantification: " << found.size() << " features of the precursors of " << seeds.size()
                    << " identified spectra, " << quantified.size() << " of them mapped to a feature." << std::endl;
    if (features != nullptr) *features = std::move(found);
    return quantified;
  }

  Size NuXLLabelFreeQuantification::annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications,
                                             const AdductFormulas& adduct_formulas)
  {
    Size annotated = 0;
    for (PeptideIdentification& pid : peptide_ids)
    {
      const auto it = pid.metaValueExists("spectrum_reference") ? quantifications.find(pid.getMetaValue("spectrum_reference").toString())
                                                                 : quantifications.end();
      bool any = false;
      for (PeptideHit& hit : pid.getHits())
      {
        // only the hits of the quantified precursor (another hit, e.g. one ranked first after rescoring, is another one)
        if (it != quantifications.end() && precursorKey(hit, adduct_formulas) == it->second.precursor)
        {
          hit.setMetaValue(INTENSITY, it->second.intensity);
          hit.setMetaValue(PRECURSOR, it->second.precursor);
          hit.setMetaValue(FEATURE, static_cast<int>(it->second.feature));
          any = true;
        }
        else
        {
          for (const char* name : {INTENSITY, PRECURSOR, FEATURE})
          {
            if (hit.metaValueExists(name)) { hit.removeMetaValue(name); }
          }
        }
      }
      if (any) ++annotated;
    }
    return annotated;
  }
} // namespace OpenMS
