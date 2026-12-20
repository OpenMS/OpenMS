// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------
//

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <unordered_set>
#include <unordered_map>

using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(Residue, "$Id$")

/////////////////////////////////////////////////////////////

Residue* e_ptr = nullptr;
Residue* e_nullPointer = nullptr;
START_SECTION((Residue()))
{
  e_ptr = new Residue();
  TEST_NOT_EQUAL(e_ptr, e_nullPointer)
}
END_SECTION

START_SECTION((virtual ~Residue()))
{
  delete e_ptr;
}
END_SECTION

const ResidueDB* db = ResidueDB::getInstance();
e_ptr = new Residue(*db->getResidue("Lys"));

EmpiricalFormula h2o("H2O");

START_SECTION((static const EmpiricalFormula& getInternalToFull()))
{
  TEST_EQUAL(e_ptr->getInternalToFull(), h2o)
}
END_SECTION

TOLERANCE_ABSOLUTE(0.001)

START_SECTION((static const EmpiricalFormula& getInternalToNTerm()))
  TEST_EQUAL(e_ptr->getInternalToNTerm(), EmpiricalFormula("H"))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToCTerm()))
  TEST_EQUAL(e_ptr->getInternalToCTerm(), EmpiricalFormula("OH"))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToAIon()))
  TEST_EQUAL(e_ptr->getInternalToAIon(), EmpiricalFormula("")-EmpiricalFormula("CO"))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToBIon()))
  TEST_EQUAL(e_ptr->getInternalToBIon(), EmpiricalFormula(""))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToCIon()))
  TEST_EQUAL(e_ptr->getInternalToCIon(), EmpiricalFormula("NH3"))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToXIon()))
  TEST_EQUAL(e_ptr->getInternalToXIon(), EmpiricalFormula("CO2"))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToYIon()))
  TEST_EQUAL(e_ptr->getInternalToYIon(), EmpiricalFormula("H2O"))
END_SECTION

START_SECTION((static const EmpiricalFormula& getInternalToZIon()))
  TEST_EQUAL(e_ptr->getInternalToZIon(), EmpiricalFormula("OH") - EmpiricalFormula("NH2"))
END_SECTION

START_SECTION(Residue(const Residue &residue))
  Residue copy(*e_ptr);
  TEST_EQUAL(copy, *e_ptr)
END_SECTION

START_SECTION(Residue(const std::string &name, const std::string &three_letter_code, const std::string &one_letter_code, const EmpiricalFormula &formula))
{
  Residue copy(e_ptr->getName(), e_ptr->getThreeLetterCode(), e_ptr->getOneLetterCode(), e_ptr->getFormula());
  TEST_EQUAL(copy.getName(), e_ptr->getName())
  TEST_EQUAL(copy.getThreeLetterCode(), e_ptr->getThreeLetterCode())
  TEST_EQUAL(copy.getOneLetterCode(), e_ptr->getOneLetterCode())
  TEST_EQUAL(copy.getFormula(), e_ptr->getFormula())
}
END_SECTION

START_SECTION(Residue& operator=(const Residue &residue))
{
  Residue copy;
  copy = *e_ptr;
  TEST_EQUAL(copy, *e_ptr)
}
END_SECTION

START_SECTION(void setName(const std::string &name))
{
  Residue copy(*e_ptr);
  e_ptr->setName("BLUBB");
  TEST_NOT_EQUAL(copy, *e_ptr)
}
END_SECTION

START_SECTION(const std::string& getName() const)
{
  TEST_EQUAL(e_ptr->getName(), "BLUBB")
}
END_SECTION

START_SECTION(void setSynonyms(const std::set<std::string> &synonyms))
{
  Residue copy(*e_ptr);
  set<std::string> syn;
  syn.insert("BLI");
  syn.insert("BLA");
  e_ptr->setSynonyms(syn);
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(void addSynonym(const std::string &synonym))
{
  Residue copy(*e_ptr);
  e_ptr->addSynonym("BLUFF");
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(const std::set<std::string>& getSynonyms() const)
{
  TEST_EQUAL(e_ptr->getSynonyms().size(), 3)
}
END_SECTION

START_SECTION(void setThreeLetterCode(const std::string &three_letter_code))
{
  Residue copy(*e_ptr);
  e_ptr->setThreeLetterCode("BLA");
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(const std::string& getThreeLetterCode() const)
{
  TEST_EQUAL(e_ptr->getThreeLetterCode(), "BLA")
}
END_SECTION

START_SECTION(void setOneLetterCode(const std::string &one_letter_code))
{
  Residue copy(*e_ptr);
  e_ptr->setOneLetterCode("B");
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(const std::string& getOneLetterCode() const)
{
  TEST_EQUAL(e_ptr->getOneLetterCode(), "B")
}
END_SECTION

START_SECTION(void addLossFormula(const EmpiricalFormula&))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy)
  e_ptr->addLossFormula(EmpiricalFormula("H2O"));
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(void setLossFormulas(const std::vector<EmpiricalFormula> &))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy)
  std::vector<EmpiricalFormula> losses;
  losses.push_back(EmpiricalFormula("H2O"));
  e_ptr->setLossFormulas(losses);
  TEST_NOT_EQUAL(*e_ptr == copy, true)
}
END_SECTION

START_SECTION(const std::vector<EmpiricalFormula>& getLossFormulas() const)
{
  std::vector<EmpiricalFormula> losses;
  losses.push_back(EmpiricalFormula("H2O"));
  TEST_EQUAL(e_ptr->getLossFormulas() == losses, true)
}
END_SECTION

START_SECTION(void setLossNames(const std::vector<std::string> &name))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy)
  vector<std::string> names;
  names.push_back("Waesserchen");
  e_ptr->setLossNames(names);
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(const std::vector<std::string>& getLossNames() const)
{
  vector<std::string> names;
  names.push_back("Waesserchen");
  TEST_EQUAL(e_ptr->getLossNames() == names, true)

  // a modification with a neutral loss names it by its formula, one name per loss formula (#11157)
  const Residue* met_ox = ResidueDB::getInstance()->getModifiedResidue(ResidueDB::getInstance()->getResidue('M'), "Oxidation");
  TEST_EQUAL(met_ox->getLossFormulas().size(), 1)
  TEST_EQUAL(met_ox->getLossNames().size(), 1)
  ABORT_IF(met_ox->getLossNames().size() != 1 || met_ox->getLossFormulas().size() != 1)
  TEST_EQUAL(met_ox->getLossNames()[0], met_ox->getLossFormulas()[0].toString())
}
END_SECTION

START_SECTION(void addLossName(const std::string& name))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy)
  copy.addLossName("Waesserchen2");
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(void setNTermLossFormulas(const std::vector< EmpiricalFormula > &))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy)
  vector<EmpiricalFormula> losses;
  losses.push_back(EmpiricalFormula("H3O"));
  e_ptr->setNTermLossFormulas(losses);
  TEST_NOT_EQUAL(*e_ptr == copy, true)
}
END_SECTION

START_SECTION(const std::vector<EmpiricalFormula>& getNTermLossFormulas() const)
{
  vector<EmpiricalFormula> losses;
  losses.push_back(EmpiricalFormula("H3O"));
  TEST_EQUAL(e_ptr->getNTermLossFormulas() == losses, true)
}
END_SECTION

START_SECTION(void addNTermLossFormula(const EmpiricalFormula&))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy)
  e_ptr->addNTermLossFormula(EmpiricalFormula("H4O"));
  TEST_NOT_EQUAL(*e_ptr == copy, true)
}
END_SECTION

START_SECTION(void setNTermLossNames(const std::vector<std::string> &name))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy);
  vector<std::string> names;
  names.push_back("Nwaesserchen");
  e_ptr->setNTermLossNames(names);
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(const std::vector<std::string>& getNTermLossNames() const)
{
  vector<std::string> names;
  names.push_back("Nwaesserchen");
  TEST_EQUAL(e_ptr->getNTermLossNames() == names, true)
}
END_SECTION

START_SECTION(void addNTermLossName(const std::string &name))
{
  Residue copy(*e_ptr);
  TEST_EQUAL(*e_ptr, copy);
  e_ptr->addNTermLossName("Nwaesserchen2");
  TEST_NOT_EQUAL(*e_ptr == copy, true);
}
END_SECTION

START_SECTION(bool hasNTermNeutralLosses() const)
{
  Residue copy(*e_ptr);
  TEST_EQUAL(copy.hasNTermNeutralLosses(), true)
  copy.setNTermLossFormulas(vector<EmpiricalFormula>());
  copy.setNTermLossNames(vector<std::string>());
  TEST_EQUAL(copy.hasNTermNeutralLosses(), false)
}
END_SECTION

START_SECTION(void setFormula(const EmpiricalFormula &formula))
{
  Residue copy(*e_ptr);
  e_ptr->setFormula(EmpiricalFormula("C2H6O"));
  TEST_NOT_EQUAL(*e_ptr, copy)
  TEST_REAL_SIMILAR(e_ptr->getAverageWeight(), 46.06852164251619);
  TEST_REAL_SIMILAR(e_ptr->getMonoWeight(), 46.0418651914);
}
END_SECTION

START_SECTION(EmpiricalFormula getFormula(ResidueType res_type=Full) const)
  TEST_EQUAL(e_ptr->getFormula(), EmpiricalFormula("C2H6O"))
END_SECTION

START_SECTION(void setAverageWeight(double weight))
{
  Residue copy(*e_ptr);
  e_ptr->setAverageWeight(123.4);
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(double getAverageWeight(ResidueType res_type=Full) const)
  TEST_REAL_SIMILAR(e_ptr->getAverageWeight(), 123.4)

  // every ion type agrees with the formula, incl. z+1 and z+2 (#11156)
  const Residue* ala = ResidueDB::getInstance()->getResidue('A');
  for (Residue::ResidueType t : {Residue::Full, Residue::Internal, Residue::NTerminal, Residue::CTerminal,
                                 Residue::AIon, Residue::BIon, Residue::CIon, Residue::XIon, Residue::YIon,
                                 Residue::ZIon, Residue::Zp1Ion, Residue::Zp2Ion})
  {
    TEST_REAL_SIMILAR(ala->getAverageWeight(t), ala->getFormula(t).getAverageWeight())
  }
END_SECTION

START_SECTION(void setMonoWeight(double weight))
  Residue copy(*e_ptr);
  e_ptr->setMonoWeight(1234.5);
  TEST_NOT_EQUAL(*e_ptr, copy)
END_SECTION

START_SECTION(double getMonoWeight(ResidueType res_type=Full) const)
  TEST_REAL_SIMILAR(e_ptr->getMonoWeight(), 1234.5)
END_SECTION


START_SECTION(void setModification(const std::string& name))
{
  e_ptr->setOneLetterCode("M"); // we need M for this mod
  TEST_EQUAL(e_ptr->getModificationName(), "")
  TEST_EQUAL(e_ptr->getModification() == nullptr, true)
  e_ptr->setModification("Oxidation");
  TEST_EQUAL(e_ptr->getModificationName(), "Oxidation")
  TEST_EQUAL(e_ptr->getModification()->getFullId(), "Oxidation (M)")
  e_ptr->setOneLetterCode("C"); // TODO Why do we allow setting of the OneLetterCode?? This should be const after construction!
  // TODO Shouldn't the modification be re-checked or deleted if the OneLetterCode changes???
}
END_SECTION

START_SECTION(void setModificationByDiffMonoMass(double diffMonoMass))
{
  e_ptr->setModificationByDiffMonoMass(-1000000);
  TEST_EQUAL(e_ptr->getModificationName(), "")
  TEST_EQUAL(e_ptr->getModification()->getFullId(), "C[-1.0e06]")
  e_ptr->setOneLetterCode("M"); // we need M for the next mod to be findable
  e_ptr->setModificationByDiffMonoMass(15.9949);
  TEST_EQUAL(e_ptr->getModificationName(), "Oxidation")
  TEST_EQUAL(e_ptr->getModification()->getFullId(), "Oxidation (M)")
  e_ptr->setOneLetterCode("B");
}
END_SECTION

START_SECTION([EXTRA] setModification with a modification that has no mass difference)
{
  // Issue #10029: PSI-MOD stores the mass and formula of the residue as it occurs inside a
  // peptide chain, i.e. without the water that Residue's (free amino acid) mass and formula
  // include. Adopting those absolute values for a term that describes no difference at all -
  // e.g. 'MOD:00026 L-threonine residue' - stripped a water from the residue.
  Residue thr(*db->getResidue("Thr"));
  const double mono_weight = thr.getMonoWeight();
  const double average_weight = thr.getAverageWeight();
  const EmpiricalFormula formula = thr.getFormula();

  thr.setModification("MOD:00026");
  TEST_EQUAL(thr.isModified(), true)
  TEST_REAL_SIMILAR(thr.getMonoWeight(), mono_weight)
  TEST_REAL_SIMILAR(thr.getAverageWeight(), average_weight)
  TEST_EQUAL(thr.getFormula() == formula, true)
}
END_SECTION

START_SECTION(std::string Residue::toString() const)
{
  auto rr(*db->getResidue("Met"));
  TEST_EQUAL(rr.toString(), "M");
  TEST_EQUAL(rr.getModification() == nullptr, true)
  rr.setModification("Oxidation");
  TEST_EQUAL(rr.getModificationName(), "Oxidation")
  TEST_EQUAL(rr.toString(), "M(Oxidation)");
  const ResidueModification* mod = ResidueModification::createUnknownFromMassString("123", 123.0, false, ResidueModification::ANYWHERE, &rr);
  rr.setModification(mod);
  TEST_EQUAL(rr.toString(), "M[123]");
}
END_SECTION

START_SECTION(const std::string& getModificationName() const)
  NOT_TESTABLE // tested above
END_SECTION

START_SECTION(const ResidueModification* getModification() const)
  NOT_TESTABLE // tested above
END_SECTION

START_SECTION(void setLowMassIons(const std::vector< EmpiricalFormula > &low_mass_ions))
{
  Residue copy(*e_ptr);
  vector<EmpiricalFormula> ions;
  ions.push_back(EmpiricalFormula("NH3"));
  ions.push_back(EmpiricalFormula("PO4"));
  e_ptr->setLowMassIons(ions);
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(const std::vector<EmpiricalFormula>& getLowMassIons() const)
  TEST_EQUAL(e_ptr->getLowMassIons()[0], EmpiricalFormula("NH3"))
END_SECTION

START_SECTION(bool hasNeutralLoss() const)
{
  Residue res;
  TEST_EQUAL(res.hasNeutralLoss(), false)
  res.addLossFormula(EmpiricalFormula("H2O"));
  TEST_EQUAL(res.hasNeutralLoss(), true)
}
END_SECTION

START_SECTION(bool operator==(const Residue &residue) const)
{
  Residue r;
  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setName("other_name");
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)

  set<std::string> syns;
  syns.insert("new_syn");
  r.setSynonyms(syns);
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setThreeLetterCode("3lc");
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setOneLetterCode("1");
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.addLossFormula(EmpiricalFormula("C1H3"));
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.addLossName("new_loss_name");
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setFormula(EmpiricalFormula("C16H18N3O5"));
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setAverageWeight(12345.678);
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setMonoWeight(12345.6789);
  TEST_EQUAL(r == *e_ptr, false)

    e_ptr->setOneLetterCode("M");
  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setModification("Oxidation");
  TEST_EQUAL(r == *e_ptr, false)
  e_ptr->setOneLetterCode("B");

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true);
  vector<EmpiricalFormula> low_mass_ions;
  low_mass_ions.push_back(EmpiricalFormula("H"));
  r.setLowMassIons(low_mass_ions);
  TEST_EQUAL(r == *e_ptr, false);

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setPka(123456.789);
  TEST_EQUAL(r == *e_ptr, false);

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true);
  r.setPkb(1234567.89);
  TEST_EQUAL(r == *e_ptr, false);

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true);
  r.setPkc(12345678.9);
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setSideChainBasicity(111.2345);
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setBackboneBasicityLeft(1112.345);
  TEST_EQUAL(r == *e_ptr, false)

  r = *e_ptr;
  TEST_EQUAL(r == *e_ptr, true)
  r.setBackboneBasicityRight(11123.45);
  TEST_EQUAL(r == *e_ptr, false)
}
END_SECTION

START_SECTION(bool operator!=(const Residue &residue) const)
{
  Residue r;
  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setName("other_name");
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)

  set<std::string> syns;
  syns.insert("new_syn");
  r.setSynonyms(syns);
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setThreeLetterCode("3lc");
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setOneLetterCode("1");
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.addLossFormula(EmpiricalFormula("C1H3"));
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.addLossName("new_loss_name");
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setFormula(EmpiricalFormula("C16H18N3O5"));
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setAverageWeight(12345.678);
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setMonoWeight(12345.6789);
  TEST_EQUAL(r != *e_ptr, true)


  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false);
  vector<EmpiricalFormula> low_mass_ions;
  low_mass_ions.push_back(EmpiricalFormula("H"));
  r.setLowMassIons(low_mass_ions);
  TEST_EQUAL(r != *e_ptr, true);

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setPka(123456.789);
  TEST_EQUAL(r != *e_ptr, true);

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false);
  r.setPkb(1234567.89);
  TEST_EQUAL(r != *e_ptr, true);

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false);
  r.setPkc(12345678.9);
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setSideChainBasicity(111.2345);
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setBackboneBasicityLeft(1112.345);
  TEST_EQUAL(r != *e_ptr, true)

  r = *e_ptr;
  TEST_EQUAL(r != *e_ptr, false)
  r.setBackboneBasicityRight(11123.45);
  TEST_EQUAL(r != *e_ptr, true)
}
END_SECTION

START_SECTION(bool operator==(char one_letter_code) const)
  TEST_EQUAL(*e_ptr == 'B', true)
END_SECTION

START_SECTION(bool operator!=(char one_letter_code) const)
  TEST_EQUAL(*e_ptr != 'C', true)
END_SECTION

START_SECTION(void setPka(double value))
  Residue copy(*e_ptr);
  e_ptr->setPka(345.5);
  TEST_NOT_EQUAL(*e_ptr, copy)
END_SECTION

START_SECTION(double getPka() const)
  TEST_REAL_SIMILAR(e_ptr->getPka(), 345.5)
END_SECTION

START_SECTION(void setPkb(double value))
{
  Residue copy(*e_ptr);
  e_ptr->setPkb(675.8);
  TEST_NOT_EQUAL(*e_ptr, copy)
}
END_SECTION

START_SECTION(double getPkb() const)
  TEST_REAL_SIMILAR(e_ptr->getPkb(), 675.8)
END_SECTION

START_SECTION(void setPkc(double value))
  Residue copy(*e_ptr);
  e_ptr->setPkc(9329.0);
  TEST_NOT_EQUAL(*e_ptr, copy)
END_SECTION

START_SECTION(double getPkc() const)
  TEST_REAL_SIMILAR(e_ptr->getPkc(), 9329.0)
END_SECTION

START_SECTION(double getPiValue() const)
  TEST_REAL_SIMILAR(db->getResidue("A")->getPiValue(), 6.11)
END_SECTION

START_SECTION(void setSideChainBasicity(double gb_sc))
  Residue copy(*e_ptr);
  e_ptr->setSideChainBasicity(654.3);
  TEST_NOT_EQUAL(*e_ptr, copy)
END_SECTION

START_SECTION(double getSideChainBasicity() const)
  TEST_REAL_SIMILAR(e_ptr->getSideChainBasicity(), 654.3)
END_SECTION


START_SECTION(void setBackboneBasicityLeft(double gb_bb_l))
  Residue copy(*e_ptr);
  e_ptr->setBackboneBasicityLeft(123.6);
  TEST_NOT_EQUAL(*e_ptr, copy)
END_SECTION

START_SECTION(double getBackboneBasicityLeft() const)
  TEST_REAL_SIMILAR(e_ptr->getBackboneBasicityLeft(), 123.6)
END_SECTION


START_SECTION(void setBackboneBasicityRight(double gb_bb_r))
  Residue copy(*e_ptr);
  e_ptr->setBackboneBasicityRight(12345.6);
  TEST_NOT_EQUAL(*e_ptr, copy)
END_SECTION


START_SECTION(double getBackboneBasicityRight() const)
  TEST_REAL_SIMILAR(e_ptr->getBackboneBasicityRight(), 12345.6)
END_SECTION

START_SECTION(bool isModified() const)
{
  Residue res;
  res.setOneLetterCode("M"); // we need M for this mod
  TEST_EQUAL(res.isModified(), false)
  res.setModification("Oxidation");
  TEST_EQUAL(res.isModified(), true)
}
END_SECTION

START_SECTION((void setResidueSets(const std::set<std::string> &residues_sets)))
{
  set<std::string> res_sets;
  res_sets.insert("rs1");
  res_sets.insert("rs2");
  e_ptr->setResidueSets(res_sets);
  TEST_EQUAL(res_sets == e_ptr->getResidueSets(), true)
}
END_SECTION

START_SECTION((void addResidueSet(const std::string &residue_sets)))
  e_ptr->addResidueSet("rs3");
  TEST_EQUAL(e_ptr->getResidueSets().size(), 3)
END_SECTION

START_SECTION((const std::set<std::string>& getResidueSets() const))
{
  set<std::string> res_sets;
  res_sets.insert("rs1");
  res_sets.insert("rs2");
  res_sets.insert("rs3");
  TEST_EQUAL(e_ptr->getResidueSets() == res_sets, true)
}
END_SECTION

START_SECTION((bool isInResidueSet(const std::string &residue_set)))
{
  TEST_EQUAL(e_ptr->isInResidueSet("rs1"), true)
  TEST_EQUAL(e_ptr->isInResidueSet("rs3"), true)
  TEST_EQUAL(e_ptr->isInResidueSet("rs4"), false)
}
END_SECTION

START_SECTION((static std::string getResidueTypeName(const ResidueType res_type)))
{
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::Full), "full")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::Internal), "internal")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::NTerminal), "N-terminal")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::CTerminal), "C-terminal")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::AIon), "a-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::BIon), "b-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::CIon), "c-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::XIon), "x-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::YIon), "y-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::ZIon), "z-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::Zp1Ion), "z+1-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::Zp2Ion), "z+2-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::Precursor), "precursor-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::BIonMinusH20), "b-H2O-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::YIonMinusH20), "y-H2O-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::BIonMinusNH3), "b-NH3-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::YIonMinusNH3), "y-NH3-ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::NonIdentified), "Non-identified ion")
  TEST_STRING_EQUAL(Residue::getResidueTypeName(Residue::Unannotated), "unannotated")


  TEST_EQUAL(Residue::SizeOfResidueType, Residue::names_of_residuetype.size());
  // test that no entries in array are empty (the initializer of std::array<> can have less values than the std::array<>)
  for (size_t i = 0; i < Residue::names_of_residuetype.size(); ++i)
  {
    TEST_FALSE(Residue::getResidueTypeName(static_cast<Residue::ResidueType>(i)).empty());
  }
}
END_SECTION

START_SECTION((double getHydrophobicity(const HydrophobicityScaleMethod scale) const))
{
  Residue res;
  res.setOneLetterCode("A");
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::KYTE_DOOLITTLE),1.800);
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::EISENBERG),0.620);
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::HOPP_WOODS),-0.5);
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::BULL_BREESE),0.610);
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::BLACK_MOULD),0.616);
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::GUY),0.1);
  TEST_REAL_SIMILAR(res.getHydrophobicity(HydrophobicityScaleMethod::EISENBERG_CONSENSUS),0.25);
  res.setOneLetterCode("X");
  TEST_EXCEPTION(Exception::InvalidValue,res.getHydrophobicity(HydrophobicityScaleMethod::KYTE_DOOLITTLE));
  res.setOneLetterCode("");
  TEST_EXCEPTION(Exception::InvalidValue,res.getHydrophobicity(HydrophobicityScaleMethod::KYTE_DOOLITTLE));
}
END_SECTION

delete e_ptr;

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
// Hash tests
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] std::hash<Residue>))
{
  // Test 1: Equal objects have equal hashes
  Residue r1;
  r1.setName("TestResidue");
  r1.setThreeLetterCode("TST");
  r1.setOneLetterCode("T");
  r1.setFormula(EmpiricalFormula("C4H10N2O3"));
  r1.setAverageWeight(132.0);
  r1.setMonoWeight(132.05);
  r1.setPka(2.1);
  r1.setPkb(9.0);
  r1.setPkc(4.5);
  r1.setSideChainBasicity(200.0);
  r1.setBackboneBasicityLeft(100.0);
  r1.setBackboneBasicityRight(110.0);

  Residue r2;
  r2.setName("TestResidue");
  r2.setThreeLetterCode("TST");
  r2.setOneLetterCode("T");
  r2.setFormula(EmpiricalFormula("C4H10N2O3"));
  r2.setAverageWeight(132.0);
  r2.setMonoWeight(132.05);
  r2.setPka(2.1);
  r2.setPkb(9.0);
  r2.setPkc(4.5);
  r2.setSideChainBasicity(200.0);
  r2.setBackboneBasicityLeft(100.0);
  r2.setBackboneBasicityRight(110.0);

  TEST_EQUAL(r1 == r2, true)
  TEST_EQUAL(std::hash<Residue>{}(r1), std::hash<Residue>{}(r2))

  // Test 2: Different objects may have different hashes (not guaranteed, but highly likely)
  Residue r3;
  r3.setName("DifferentResidue");
  r3.setThreeLetterCode("DIF");
  r3.setOneLetterCode("D");
  r3.setFormula(EmpiricalFormula("C5H9N1O4"));

  TEST_EQUAL(r1 == r3, false)
  // Different residues should likely have different hashes (not guaranteed by hash contract)
  TEST_NOT_EQUAL(std::hash<Residue>{}(r1), std::hash<Residue>{}(r3))

  // Test 3: Use in unordered_set
  std::unordered_set<Residue> residue_set;
  residue_set.insert(r1);
  residue_set.insert(r2); // Should not increase size (equal to r1)
  residue_set.insert(r3);

  TEST_EQUAL(residue_set.size(), 2)
  TEST_EQUAL(residue_set.count(r1), 1)
  TEST_EQUAL(residue_set.count(r2), 1)
  TEST_EQUAL(residue_set.count(r3), 1)

  // Test 4: Use in unordered_map
  std::unordered_map<Residue, int> residue_map;
  residue_map[r1] = 1;
  residue_map[r2] = 2; // Should overwrite r1's value
  residue_map[r3] = 3;

  TEST_EQUAL(residue_map.size(), 2)
  TEST_EQUAL(residue_map[r1], 2)
  TEST_EQUAL(residue_map[r2], 2)
  TEST_EQUAL(residue_map[r3], 3)

  // Test 5: Residues from ResidueDB
  const ResidueDB* rdb = ResidueDB::getInstance();
  const Residue* ala = rdb->getResidue("Ala");
  const Residue* gly = rdb->getResidue("Gly");
  const Residue* ala2 = rdb->getResidue("Alanine"); // Same as Ala

  // Same residue retrieved differently should have equal hash
  TEST_EQUAL(*ala == *ala2, true)
  TEST_EQUAL(std::hash<Residue>{}(*ala), std::hash<Residue>{}(*ala2))

  // Different residues should likely have different hashes
  TEST_EQUAL(*ala == *gly, false)
  TEST_NOT_EQUAL(std::hash<Residue>{}(*ala), std::hash<Residue>{}(*gly))

  // Test 6: Copy has same hash
  Residue r1_copy(r1);
  TEST_EQUAL(r1 == r1_copy, true)
  TEST_EQUAL(std::hash<Residue>{}(r1), std::hash<Residue>{}(r1_copy))

  // Test 7: Hash changes when fields change
  std::size_t original_hash = std::hash<Residue>{}(r1_copy);
  r1_copy.setName("ChangedName");
  TEST_NOT_EQUAL(std::hash<Residue>{}(r1_copy), original_hash)
}
END_SECTION

START_SECTION((Satellite ion methods and types))
{
  TEST_EQUAL(Residue::getResidueTypeName(Residue::DIon), "d-ion")
  TEST_EQUAL(Residue::getResidueTypeName(Residue::VIon), "v-ion")
  TEST_EQUAL(Residue::getResidueTypeName(Residue::WIon), "w-ion")

  TEST_EQUAL(Residue::residueTypeToIonLetter(Residue::DIon), "d")
  TEST_EQUAL(Residue::residueTypeToIonLetter(Residue::VIon), "v")
  TEST_EQUAL(Residue::residueTypeToIonLetter(Residue::WIon), "w")

  const ResidueDB* rdb = ResidueDB::getInstance();
  const Residue* gly = rdb->getResidue("Gly");
  const Residue* ala = rdb->getResidue("Ala");
  const Residue* val = rdb->getResidue("Val");
  const Residue* leu = rdb->getResidue("Leu");
  const Residue* ile = rdb->getResidue("Ile");
  const Residue* thr = rdb->getResidue("Thr");

  // v-loss tests
  TEST_EQUAL(gly->hasVLoss(), false)
  TEST_EQUAL(gly->getVLossFormula(), EmpiricalFormula(""))
  TEST_EQUAL(ala->hasVLoss(), true)
  TEST_EQUAL(ala->getVLossFormula(), EmpiricalFormula("CH4"))
  TEST_EQUAL(leu->hasVLoss(), true)
  TEST_EQUAL(leu->getVLossFormula(), EmpiricalFormula("C4H10"))

  // satellite loss tests
  TEST_EQUAL(gly->hasSatelliteLoss(), false)
  TEST_EQUAL(ala->hasSatelliteLoss(), false)
  TEST_EQUAL(val->hasSatelliteLoss(), true)
  TEST_EQUAL(val->getSatelliteLossFormula(), EmpiricalFormula("CH3"))

  TEST_EQUAL(leu->hasSatelliteLoss(), true)
  TEST_EQUAL(leu->getSatelliteLossFormula(), EmpiricalFormula("C3H7"))

  // Ile subtype a (-CH3, 15 Da) vs subtype b (-C2H5, 29 Da)
  TEST_EQUAL(ile->hasSatelliteLoss('a'), true)
  TEST_EQUAL(ile->hasSatelliteLoss('b'), true)
  TEST_EQUAL(ile->getSatelliteLossFormula('a'), EmpiricalFormula("CH3"))
  TEST_EQUAL(ile->getSatelliteLossFormula('b'), EmpiricalFormula("C2H5"))
  TEST_EQUAL(ile->getSatelliteLossFormula(), ile->getSatelliteLossFormula('a'))

  // mzPAF 1.0.1 assigns the heavier Thr product (retains OH) to subtype a.
  TEST_EQUAL(thr->hasSatelliteLoss('a'), true)
  TEST_EQUAL(thr->hasSatelliteLoss('b'), true)
  TEST_EQUAL(thr->getSatelliteLossFormula('a'), EmpiricalFormula("CH3"))
  TEST_EQUAL(thr->getSatelliteLossFormula('b'), EmpiricalFormula("OH"))
  TEST_EQUAL(thr->getSatelliteLossFormula(), thr->getSatelliteLossFormula('a'))

  // 'a' is the heavier ion, i.e. the smaller loss
  TEST_TRUE(ile->getSatelliteLossFormula('a').getMonoWeight() < ile->getSatelliteLossFormula('b').getMonoWeight())
  TEST_TRUE(thr->getSatelliteLossFormula('a').getMonoWeight() < thr->getSatelliteLossFormula('b').getMonoWeight())

  const Residue* arg = rdb->getResidue("Arg");
  TEST_EQUAL(arg->hasSatelliteLoss(), true)
  TEST_EQUAL(arg->getSatelliteLossFormula(), EmpiricalFormula("C3H8N3"))

  // Invalid subtype 'c' must be rejected
  TEST_EQUAL(leu->hasSatelliteLoss('c'), false)
  TEST_EQUAL(leu->getSatelliteLossFormula('c'), EmpiricalFormula(""))
  TEST_EQUAL(ile->hasSatelliteLoss('c'), false)
  TEST_EQUAL(ile->getSatelliteLossFormula('c'), EmpiricalFormula(""))

  // Modified residues must reject satellite and v losses
  Residue mod_met(*rdb->getResidue("Met"));
  mod_met.setModification("Oxidation");
  TEST_EQUAL(mod_met.hasSatelliteLoss(), false)
  TEST_EQUAL(mod_met.getSatelliteLossFormula(), EmpiricalFormula(""))
  TEST_EQUAL(mod_met.hasVLoss(), false)
  TEST_EQUAL(mod_met.getVLossFormula(), EmpiricalFormula(""))

  // Residue weights and formulas for DIon, VIon, WIon
  TOLERANCE_ABSOLUTE(0.001)
  TEST_REAL_SIMILAR(leu->getMonoWeight(Residue::DIon), leu->getMonoWeight(Residue::AIon) - EmpiricalFormula("C3H6").getMonoWeight())
  TEST_REAL_SIMILAR(leu->getMonoWeight(Residue::VIon), leu->getMonoWeight(Residue::YIon) - EmpiricalFormula("C4H10").getMonoWeight())
  TEST_REAL_SIMILAR(leu->getMonoWeight(Residue::WIon), leu->getMonoWeight(Residue::Zp1Ion) - EmpiricalFormula("C3H7").getMonoWeight())

  TEST_EQUAL(leu->getFormula(Residue::DIon), leu->getFormula(Residue::AIon) - EmpiricalFormula("C3H6"))
  TEST_EQUAL(leu->getFormula(Residue::VIon), leu->getFormula(Residue::YIon) - EmpiricalFormula("C4H10"))
  TEST_EQUAL(leu->getFormula(Residue::WIon), leu->getFormula(Residue::Zp1Ion) - EmpiricalFormula("C3H7"))

  // Independently specified formulas exercise all three Residue APIs.
  const vector<pair<Residue::ResidueType, EmpiricalFormula>> expected = {
    {Residue::DIon, EmpiricalFormula("C2H5N")},
    {Residue::VIon, EmpiricalFormula("C2H3NO2")},
    {Residue::WIon, EmpiricalFormula("C3H4O2")}
  };
  for (const auto& [type, formula] : expected)
  {
    TEST_EQUAL(leu->getFormula(type), formula)
    TEST_REAL_SIMILAR(leu->getMonoWeight(type), formula.getMonoWeight())
    TEST_REAL_SIMILAR(leu->getAverageWeight(type), formula.getAverageWeight())
    TEST_EXCEPTION(Exception::InvalidValue, gly->getFormula(type))
    TEST_EXCEPTION(Exception::InvalidValue, gly->getMonoWeight(type))
    TEST_EXCEPTION(Exception::InvalidValue, gly->getAverageWeight(type))
    TEST_EXCEPTION(Exception::InvalidValue, mod_met.getFormula(type))
    TEST_EXCEPTION(Exception::InvalidValue, mod_met.getMonoWeight(type))
    TEST_EXCEPTION(Exception::InvalidValue, mod_met.getAverageWeight(type))
  }
  for (const auto type : {Residue::DIon, Residue::WIon})
  {
    for (const auto* residue : {ala, rdb->getResidue("Pro")})
    {
      TEST_EXCEPTION(Exception::InvalidValue, residue->getFormula(type))
      TEST_EXCEPTION(Exception::InvalidValue, residue->getMonoWeight(type))
      TEST_EXCEPTION(Exception::InvalidValue, residue->getAverageWeight(type))
    }
  }

  // Absolute-mass regression: w-ion is a radical z+1 fragment minus the satellite
  // side-chain loss, not a plain z-ion minus the loss (that would be missing one H).
  // Cys satellite loss is HS; the radical z-ion (Zp1Ion) already carries the extra H
  // relative to the even-electron z-ion (ZIon), so w = Zp1Ion - HS, not ZIon - HS.
  const Residue* cys = rdb->getResidue("Cys");
  TEST_EQUAL(cys->hasSatelliteLoss(), true)
  TEST_EQUAL(cys->getSatelliteLossFormula(), EmpiricalFormula("HS"))
  TEST_EQUAL(cys->getFormula(Residue::WIon), cys->getFormula(Residue::Zp1Ion) - EmpiricalFormula("HS"))
  TEST_NOT_EQUAL(cys->getFormula(Residue::WIon), cys->getFormula(Residue::ZIon) - EmpiricalFormula("HS"))
}
END_SECTION

END_TEST

