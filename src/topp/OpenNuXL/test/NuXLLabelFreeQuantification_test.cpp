// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>

///////////////////////////
#include "NuXLLabelFreeQuantification.h"
///////////////////////////

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopeDistribution.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

#include <cmath>
#include <set>

using namespace OpenMS;
using namespace std;

namespace
{
  // U-H2O and C-NH3: the same sum formula
  const NuXLLabelFreeQuantification::AdductFormulas FORMULAS{
    {"U-H2O", EmpiricalFormula("C9H11N2O8P")}, {"C-NH3", EmpiricalFormula("C9H11N2O8P")}, {"U", EmpiricalFormula("C9H13N2O9P")}, {"none", EmpiricalFormula()}};

  PeptideHit hit(const string& sequence, const string& adduct, int charge = 2, bool decoy = false)
  {
    PeptideHit h(10.0, 1, charge, AASequence::fromString(sequence));
    h.setMetaValue("NuXL:NA", adduct);
    h.setMetaValue("target_decoy", decoy ? "decoy" : "target");
    PeptideEvidence evidence;
    evidence.setProteinAccession("P1");
    h.addPeptideEvidence(evidence);
    return h;
  }

  PeptideIdentification psm(const PeptideHit& h, double rt, const string& native_id)
  {
    PeptideIdentification pid;
    pid.setIdentifier("run");
    pid.setRT(rt);
    pid.setMZ(NuXLLabelFreeQuantification::precursorSequence(h, FORMULAS).getMZ(h.getCharge()));
    pid.setScoreType("NuXL:score");
    pid.setHigherScoreBetter(true);
    pid.setMetaValue("spectrum_reference", native_id);
    pid.getHits().push_back(h);
    return pid;
  }

  // MS1 spectra every second from 0 to 300 s: the isotopes of @p seq at charge 2, eluting at 150.3 s (sigma 5 s), and a
  // constant peak elsewhere. With @p faims: two compensation voltage groups, -40 V (every even second, that elution)
  // and -60 V (every odd second, eluting at @p apex_60 with @p scale_60 of the intensity)
  MSExperiment ms1(const AASequence& seq, bool faims = false, double apex_60 = 150.3, double scale_60 = 0.1)
  {
    const int charge = 2;
    const double mz = seq.getMZ(charge);
    const IsotopeDistribution iso = seq.getFormula(Residue::Full, 0).getIsotopeDistribution(CoarseIsotopePatternGenerator(4));
    MSExperiment run;
    for (int i = 0; i <= 300; ++i)
    {
      MSSpectrum s;
      s.setMSLevel(1);
      s.setRT(i);
      s.setNativeID("scan=" + to_string(1000 + i));
      // (the apex off the grid: a sampled peak with two equal tops is not picked)
      double elution = 1e7 * exp(-0.5 * pow((i - 150.3) / 5.0, 2));
      if (faims)
      {
        s.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
        s.setDriftTime(i % 2 == 0 ? -40.0 : -60.0);
        if (i % 2 == 1) elution = scale_60 * 1e7 * exp(-0.5 * pow((i - apex_60) / 5.0, 2));
      }
      s.push_back(Peak1D(300.0, 1000.0));
      for (Size k = 0; k < iso.size(); ++k)
      {
        if (elution * iso[k].getIntensity() > 1.0) s.push_back(Peak1D(mz + k * Constants::C13C12_MASSDIFF_U / charge, elution * iso[k].getIntensity()));
      }
      s.push_back(Peak1D(1500.0, 1000.0));
      s.sortByPosition();
      run.addSpectrum(s);
    }
    return run;
  }
}

START_TEST(NuXLLabelFreeQuantification, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(static AASequence precursorSequence(const PeptideHit& hit, const AdductFormulas& adduct_formulas))
{
  // the adduct on the C-terminus, with the mass and the formula of the precursor
  const AASequence xl = NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "U-H2O"), FORMULAS);
  TEST_EQUAL(xl.hasCTerminalModification(), true)
  TEST_REAL_SIMILAR(xl.getMonoWeight(), AASequence::fromString("PEPTIDEK").getMonoWeight() + EmpiricalFormula("C9H11N2O8P").getMonoWeight())
  TEST_EQUAL(xl.getFormula() == AASequence::fromString("PEPTIDEK").getFormula() + EmpiricalFormula("C9H11N2O8P"), true)
  // the same formula: the same precursor; another one: another
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "C-NH3"), FORMULAS) == xl, true)
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "U"), FORMULAS) == xl, false)
  // no adduct: the sequence
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", ""), FORMULAS), AASequence::fromString("PEPTIDEK"))
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "none"), FORMULAS), AASequence::fromString("PEPTIDEK"))
  // a modified C-terminus: on the N-terminus; both termini modified: on the first unmodified residue
  const AASequence n_term = NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK.(Amidated)", "U-H2O"), FORMULAS);
  TEST_EQUAL(n_term.hasNTerminalModification(), true)
  TEST_REAL_SIMILAR(n_term.getMonoWeight(), AASequence::fromString("PEPTIDEK.(Amidated)").getMonoWeight() + EmpiricalFormula("C9H11N2O8P").getMonoWeight())
  const AASequence residue = NuXLLabelFreeQuantification::precursorSequence(hit(".(Acetyl)PEPTIDEK.(Amidated)", "U-H2O"), FORMULAS);
  TEST_EQUAL(residue[0].isModified(), true)
  TEST_REAL_SIMILAR(residue.getMonoWeight(), AASequence::fromString(".(Acetyl)PEPTIDEK.(Amidated)").getMonoWeight() + EmpiricalFormula("C9H11N2O8P").getMonoWeight())
  // no place left for the adduct (both termini and every residue modified): not modelled
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit(".(Acetyl)M(Oxidation)M(Oxidation).(Amidated)", "U-H2O"), FORMULAS).empty(), true)
  // an adduct without a formula
  TEST_EXCEPTION(Exception::ElementNotFound, NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "UU"), FORMULAS))

  // a localized cross-link: its adduct, a modification of the residue, is taken off (a modification it was folded with
  // stays), so that it is the same precursor as the unlocalized one
  const auto localized = [](const string& sequence, Size position, const string& id, const string& formula)
  {
    PeptideHit h = hit(sequence, "U-H2O");
    AASequence seq = h.getSequence();
    ResidueModification definition;
    definition.setId(id);
    definition.setOrigin(seq[position].getOneLetterCode()[0]);
    definition.setTermSpecificity(ResidueModification::ANYWHERE);
    definition.setFullId();
    definition.setDiffFormula(EmpiricalFormula(formula));
    definition.setDiffMonoMass(EmpiricalFormula(formula).getMonoWeight());
    definition.setDiffAverageMass(EmpiricalFormula(formula).getAverageWeight());
    seq.setModification(position, ModificationsDB::getInstance()->registerDefinition(definition));
    h.setSequence(seq);
    h.setMetaValue("CalcMass", NuXLLabelFreeQuantification::precursorSequence(hit(sequence, "U-H2O"), FORMULAS).getMZ(2));
    return h;
  };
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(localized("PEPTIDEK", 7, "NuXL:U-H2O", "C9H11N2O8P"), FORMULAS) == xl, true)
  const PeptideHit folded = localized("PEPTM(Oxidation)IDEK", 4, "NuXL:U-H2O~Oxidation", "C9H11N2O9P");
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(folded, FORMULAS) ==
             NuXLLabelFreeQuantification::precursorSequence(hit("PEPTM(Oxidation)IDEK", "U-H2O"), FORMULAS), true)
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(folded, FORMULAS)[4].getModificationName(), "Oxidation")
  // an adduct kept as a mass delta is not taken off: not the search's precursor m/z (on E: "NuXL:U-H2O" above is on K,
  // which the mass would find)
  PeptideHit mass_delta = hit("PEPTIDEK", "U-H2O");
  AASequence with_delta = mass_delta.getSequence();
  with_delta.setModificationByDiffMonoMass(1, EmpiricalFormula("C9H11N2O8P").getMonoWeight());
  TEST_EQUAL(with_delta[1].isModified(), true)
  mass_delta.setSequence(with_delta);
  mass_delta.setMetaValue("CalcMass", xl.getMZ(2));
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(mass_delta, FORMULAS).empty(), true)
}
END_SECTION

START_SECTION(static std::string precursorKey(const PeptideHit& hit, const AdductFormulas& adduct_formulas))
{
  const string key = NuXLLabelFreeQuantification::precursorKey(hit("PEPTIDEK", "U-H2O"), FORMULAS);
  TEST_EQUAL(key, NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "U-H2O"), FORMULAS).toString() + "/2")
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorKey(hit("PEPTIDEK", "C-NH3"), FORMULAS), key) // the same formula
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorKey(hit("PEPTIDEK", "U-H2O", 3), FORMULAS) == key, false) // another charge
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorKey(hit("PEPTIDEK", "UU"), FORMULAS), "") // not modelled
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorKey(hit(".(Acetyl)M(Oxidation)M(Oxidation).(Amidated)", "U-H2O"), FORMULAS), "")
}
END_SECTION

START_SECTION(static Quantifications quantify(const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& proteins, MSExperiment&& ms1, const AdductFormulas& adduct_formulas, const Settings& settings, FeatureMap* features = nullptr))
{
  vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("run");
  proteins[0].getHits().push_back(ProteinHit(0.0, 1, "P1", "PEPTIDEKPEPTIDEK"));

  const PeptideHit xl = hit("PEPTIDEK", "U-H2O");
  PeptideIdentificationList ids;
  ids.push_back(psm(xl, 148.0, "scan=1"));
  ids.push_back(psm(hit("PEPTIDEK", "C-NH3"), 152.0, "scan=2")); // the same precursor
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O", 2, true), 150.0, "scan=3")); // a decoy: not quantified
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O", 3), 151.0, "scan=4")); // charge 3: no signal
  ids.push_back(psm(hit(".(Acetyl)M(Oxidation)M(Oxidation).(Amidated)", "U-H2O"), 150.0, "scan=5")); // not modelled: skipped

  FeatureMap features;
  const auto quant = NuXLLabelFreeQuantification::quantify(ids, proteins, ms1(NuXLLabelFreeQuantification::precursorSequence(xl, FORMULAS)), FORMULAS,
                                                           NuXLLabelFreeQuantification::Settings(), &features);
  TEST_EQUAL(quant.size(), 2)
  TEST_EQUAL(quant.count("scan=1"), 1)
  TEST_EQUAL(quant.count("scan=2"), 1)
  TEST_EQUAL(quant.count("scan=3"), 0)
  TEST_EQUAL(quant.count("scan=4"), 0)
  TEST_EQUAL(quant.count("scan=5"), 0)
  if (quant.size() == 2)
  {
    TEST_REAL_SIMILAR(quant.at("scan=1").intensity, quant.at("scan=2").intensity)
    TEST_EQUAL(quant.at("scan=1").intensity > 1e7, true) // the area of the eluting isotopes
    TEST_EQUAL(quant.at("scan=1").precursor, NuXLLabelFreeQuantification::precursorKey(xl, FORMULAS))
    TEST_EQUAL(quant.at("scan=2").precursor, quant.at("scan=1").precursor)
    TEST_EQUAL(quant.at("scan=1").feature, 0) // one feature, shared
    TEST_EQUAL(quant.at("scan=2").feature, 0)
  }
  ABORT_IF(features.empty())
  TOLERANCE_ABSOLUTE(0.5)
  TEST_REAL_SIMILAR(features[0].getRT(), 150.3)

  // FAIMS: each identification is quantified in the compensation voltage group of its spectrum (its seed has the CV);
  // FeatureFinderIdentification merges the features of a precursor at several CVs (faims:merge_features), summing them
  PeptideIdentificationList faims_ids;
  faims_ids.push_back(psm(xl, 148.0, "scan=1"));
  faims_ids.back().setMetaValue(Constants::UserParam::FAIMS_CV, -40.0);
  faims_ids.push_back(psm(xl, 152.0, "scan=2"));
  faims_ids.back().setMetaValue(Constants::UserParam::FAIMS_CV, -60.0);
  FeatureMap faims_features;
  const auto faims_quant = NuXLLabelFreeQuantification::quantify(faims_ids, proteins, ms1(NuXLLabelFreeQuantification::precursorSequence(xl, FORMULAS), true),
                                                                 FORMULAS, NuXLLabelFreeQuantification::Settings(), &faims_features);
  TEST_EQUAL(faims_quant.size(), 2)
  TEST_EQUAL(faims_features.size(), 1)
  ABORT_IF(faims_features.size() != 1 || faims_quant.size() != 2)
  std::set<double> seed_cvs;
  const MapPeptideIdentifications faims_ids_out = IdentificationDataConverter::exportMapIdentifications(faims_features);
  for (const PeptideIdentification& pid : faims_ids_out.at({0}))
  {
    if (pid.metaValueExists(Constants::UserParam::FAIMS_CV)) seed_cvs.insert(pid.getMetaValue(Constants::UserParam::FAIMS_CV));
  }
  TEST_EQUAL(seed_cvs.size(), 2) // -40 and -60: each seed in its own group
  TEST_REAL_SIMILAR(faims_quant.at("scan=1").intensity, faims_quant.at("scan=2").intensity)
  TEST_EQUAL(faims_quant.at("scan=1").intensity > quant.at("scan=1").intensity, true) // both groups' signal
  TEST_EQUAL(faims_quant.at("scan=1").feature, faims_quant.at("scan=2").feature)

  // FAIMS, the precursor eluting apart in the two groups (e.g. isomers; too far to merge): two features of one
  // precursor ion, each identification with its own (a summary counts both, each once)
  PeptideIdentificationList apart_ids;
  apart_ids.push_back(psm(xl, 148.0, "scan=1"));
  apart_ids.back().setMetaValue(Constants::UserParam::FAIMS_CV, -40.0);
  apart_ids.push_back(psm(xl, 202.0, "scan=2"));
  apart_ids.back().setMetaValue(Constants::UserParam::FAIMS_CV, -60.0);
  FeatureMap apart_features;
  const auto apart = NuXLLabelFreeQuantification::quantify(apart_ids, proteins, ms1(NuXLLabelFreeQuantification::precursorSequence(xl, FORMULAS), true, 200.3, 0.5),
                                                           FORMULAS, NuXLLabelFreeQuantification::Settings(), &apart_features);
  TEST_EQUAL(apart_features.size(), 2)
  TEST_EQUAL(apart.size(), 2)
  ABORT_IF(apart.size() != 2 || apart_features.size() != 2)
  TEST_EQUAL(apart.at("scan=1").precursor, apart.at("scan=2").precursor) // one precursor ion ...
  TEST_NOT_EQUAL(apart.at("scan=1").feature, apart.at("scan=2").feature) // ... two features
  TEST_REAL_SIMILAR(apart.at("scan=1").intensity, apart_features[apart.at("scan=1").feature].getIntensity())
  TEST_REAL_SIMILAR(apart.at("scan=2").intensity, apart_features[apart.at("scan=2").feature].getIntensity())
  TEST_EQUAL(apart.at("scan=2").intensity < apart.at("scan=1").intensity, true) // half the signal
  TEST_REAL_SIMILAR(apart_features[apart.at("scan=1").feature].getRT(), 150.3)
  TEST_REAL_SIMILAR(apart_features[apart.at("scan=2").feature].getRT(), 200.3)

  // nothing to quantify
  TEST_EQUAL(NuXLLabelFreeQuantification::quantify(PeptideIdentificationList(), proteins, MSExperiment(), FORMULAS,
                                                   NuXLLabelFreeQuantification::Settings()).empty(), true)
}
END_SECTION

START_SECTION(static Size annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications, const AdductFormulas& adduct_formulas))
{
  const string key = NuXLLabelFreeQuantification::precursorKey(hit("PEPTIDEK", "U-H2O"), FORMULAS);
  PeptideIdentificationList ids;
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O"), 148.0, "scan=1"));
  ids.back().getHits().push_back(hit("PEPTIDEK", "C-NH3")); // the same precursor
  ids.back().getHits().push_back(hit("PEPTIDER", "")); // another precursor
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O"), 260.0, "scan=2"));
  NuXLLabelFreeQuantification::Quantifications quant{{"scan=1", {key, 1234.5, 3}}};
  TEST_EQUAL(NuXLLabelFreeQuantification::annotate(ids, quant, FORMULAS), 1)
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getMetaValue(NuXLLabelFreeQuantification::INTENSITY), 1234.5)
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getMetaValue(NuXLLabelFreeQuantification::INTENSITY), 1234.5)
  TEST_EQUAL(ids[0].getHits()[2].metaValueExists(NuXLLabelFreeQuantification::INTENSITY), false)
  TEST_EQUAL(ids[1].getHits()[0].metaValueExists(NuXLLabelFreeQuantification::INTENSITY), false)
  // the precursor: the same for both adducts of one sum formula (one feature, to be counted once)
  TEST_EQUAL(ids[0].getHits()[0].getMetaValue(NuXLLabelFreeQuantification::PRECURSOR), key)
  TEST_EQUAL(ids[0].getHits()[1].getMetaValue(NuXLLabelFreeQuantification::PRECURSOR), key)
  TEST_EQUAL(int(ids[0].getHits()[0].getMetaValue(NuXLLabelFreeQuantification::FEATURE)), 3)
  TEST_EQUAL(int(ids[0].getHits()[1].getMetaValue(NuXLLabelFreeQuantification::FEATURE)), 3)
  TEST_EQUAL(ids[0].getHits()[2].metaValueExists(NuXLLabelFreeQuantification::FEATURE), false)
  TEST_EQUAL(ids[0].getHits()[2].metaValueExists(NuXLLabelFreeQuantification::PRECURSOR), false)
  TEST_EQUAL(ids[1].getHits()[0].metaValueExists(NuXLLabelFreeQuantification::PRECURSOR), false)

  // re-ranked (e.g. after rescoring): another precursor first gets none, and loses one it had
  std::swap(ids[0].getHits()[0], ids[0].getHits()[2]);
  ids[0].getHits()[0].setMetaValue(NuXLLabelFreeQuantification::INTENSITY, 1234.5);
  ids[0].getHits()[0].setMetaValue(NuXLLabelFreeQuantification::PRECURSOR, key);
  ids[0].getHits()[0].setMetaValue(NuXLLabelFreeQuantification::FEATURE, 3);
  TEST_EQUAL(NuXLLabelFreeQuantification::annotate(ids, quant, FORMULAS), 1)
  TEST_EQUAL(ids[0].getHits()[0].metaValueExists(NuXLLabelFreeQuantification::INTENSITY), false)
  TEST_EQUAL(ids[0].getHits()[0].metaValueExists(NuXLLabelFreeQuantification::PRECURSOR), false)
  TEST_EQUAL(ids[0].getHits()[0].metaValueExists(NuXLLabelFreeQuantification::FEATURE), false)
  TEST_REAL_SIMILAR(ids[0].getHits()[2].getMetaValue(NuXLLabelFreeQuantification::INTENSITY), 1234.5)
  TEST_EQUAL(ids[0].getHits()[2].getMetaValue(NuXLLabelFreeQuantification::PRECURSOR), key)
  TEST_EQUAL(int(ids[0].getHits()[2].getMetaValue(NuXLLabelFreeQuantification::FEATURE)), 3)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
