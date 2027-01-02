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

#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <limits>
#include <unordered_set>
#include <unordered_map>


using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(Residue, "$Id$")

/////////////////////////////////////////////////////////////

// Modification tests
ResidueModification* ptr = nullptr;
ResidueModification* nullPointer = nullptr;
START_SECTION(ResidueModification())
  ptr = new ResidueModification();
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION(~ResidueModification())
	delete ptr;
END_SECTION

const ModificationsDB* mod_DB = ModificationsDB::getInstance();
const ResidueDB* res_DB = ResidueDB::getInstance();

ptr = new ResidueModification();

START_SECTION(ResidueModification(const ResidueModification& modification))
  ResidueModification m(*ptr);
	TEST_EQUAL(m == *ptr, true)
END_SECTION

START_SECTION(ResidueModification& operator=(const ResidueModification& modification))
	ResidueModification m;
	m = *ptr;
	TEST_EQUAL(m == *ptr, true)
END_SECTION

START_SECTION(bool ResidueModification::operator<(const ResidueModification& rhs) const)
  const ModificationsDB* ptr = ModificationsDB::getInstance();
  const ResidueModification* cm = ptr->getModification("Carboxymethyl (C)");
  const ResidueModification* pm = ptr->getModification("Phospho (S)");
  TEST_EQUAL(*cm < *pm, true);
END_SECTION

START_SECTION(void setId(const std::string& id))
	ptr->setId("blubb_new_id");
	TEST_STRING_EQUAL(ptr->getId(), "blubb_new_id")
END_SECTION

START_SECTION(const std::string& getId() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setFullName(const std::string& full_name))
	ptr->setFullName("blubb_new_full_name");
	TEST_STRING_EQUAL(ptr->getFullName(), "blubb_new_full_name")
END_SECTION

START_SECTION(const std::string& getFullName() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setName(const std::string& name))
	ptr->setName("blubb_new_name");
	TEST_STRING_EQUAL(ptr->getName(), "blubb_new_name")
END_SECTION

START_SECTION(const std::string& getName() const)
	NOT_TESTABLE
END_SECTION

START_SECTION((void setNeutralLossDiffFormula(const EmpiricalFormula& loss)))
  vector<EmpiricalFormula> loss_formulas;
  loss_formulas.push_back(EmpiricalFormula("H2O2"));
	ptr->setNeutralLossDiffFormulas(loss_formulas);
	TEST_EQUAL(ptr->getNeutralLossDiffFormulas()[0] == EmpiricalFormula("H2O2"), true)
END_SECTION

START_SECTION(const EmpiricalFormula& getNeutralLossDiffFormula() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setNeutralLossMonoMass(double mono_mass))
  vector<double> neutral_loss_mono_masses;
  neutral_loss_mono_masses.push_back(123.345678);
	ptr->setNeutralLossMonoMasses(neutral_loss_mono_masses);
	TEST_REAL_SIMILAR(ptr->getNeutralLossMonoMasses()[0], 123.345678);
END_SECTION

START_SECTION((double getNeutralLossMonoMass() const))
	NOT_TESTABLE
END_SECTION

START_SECTION((void setNeutralLossAverageMass(double average_mass)))
  vector<double> neutral_loss_avg_masses;
  neutral_loss_avg_masses.push_back(23.345678);
	ptr->setNeutralLossAverageMasses(neutral_loss_avg_masses);
	TEST_REAL_SIMILAR(ptr->getNeutralLossAverageMasses()[0], 23.345678)
END_SECTION

START_SECTION(double getNeutralLossAverageMass() const)
	NOT_TESTABLE
END_SECTION

START_SECTION((bool hasNeutralLoss() const))
	TEST_EQUAL(ptr->hasNeutralLoss(), true)
	ResidueModification mod;
	TEST_EQUAL(mod.hasNeutralLoss(), false)
  vector<EmpiricalFormula> loss_formulas;
  loss_formulas.push_back(EmpiricalFormula("H2O"));
	mod.setNeutralLossDiffFormulas(loss_formulas);
	TEST_EQUAL(mod.hasNeutralLoss(), true)
END_SECTION

START_SECTION((void setFullId(const std::string& full_id)))
	ptr->setFullId("blubb_new_fullid");
	TEST_STRING_EQUAL(ptr->getFullId(), "blubb_new_fullid")
END_SECTION

START_SECTION((const std::string& getFullId() const))
	NOT_TESTABLE
END_SECTION

START_SECTION((void setUniModRecordId(const Int& id)))
	ptr->setUniModRecordId(42);
	TEST_EQUAL(ptr->getUniModRecordId(), 42)
END_SECTION

START_SECTION((const std::string& getUniModRecordId() const))
	NOT_TESTABLE
END_SECTION

START_SECTION((const std::string& getUniModAccession() const))
	ptr->setUniModRecordId(42);
	TEST_STRING_EQUAL(ptr->getUniModAccession(), "UniMod:42")
END_SECTION

START_SECTION((void setPSIMODAccession(const std::string& id)))
	ptr->setPSIMODAccession("blubb_new_PSIMODAccession");
	TEST_STRING_EQUAL(ptr->getPSIMODAccession(), "blubb_new_PSIMODAccession")
END_SECTION

START_SECTION((const std::string& getPSIMODAccession() const))
	NOT_TESTABLE
END_SECTION


START_SECTION(void setTermSpecificity(TermSpecificity term_spec))
	ptr->setTermSpecificity(ResidueModification::ANYWHERE);
	TEST_EQUAL(ptr->getTermSpecificity(), ResidueModification::ANYWHERE)
	ptr->setTermSpecificity(ResidueModification::C_TERM);
	TEST_EQUAL(ptr->getTermSpecificity(), ResidueModification::C_TERM)
	ptr->setTermSpecificity(ResidueModification::N_TERM);
	TEST_EQUAL(ptr->getTermSpecificity(), ResidueModification::N_TERM)
END_SECTION

START_SECTION(void setTermSpecificity(const std::string& name))
	ptr->setTermSpecificity("C-term");
	TEST_EQUAL(ptr->getTermSpecificity(), ResidueModification::C_TERM)
	ptr->setTermSpecificity("N-term");
	TEST_EQUAL(ptr->getTermSpecificity(), ResidueModification::N_TERM)
	ptr->setTermSpecificity("none");
	TEST_EQUAL(ptr->getTermSpecificity(), ResidueModification::ANYWHERE)
END_SECTION

START_SECTION(TermSpecificity getTermSpecificity() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(std::string getTermSpecificityName(TermSpecificity=NUMBER_OF_TERM_SPECIFICITY) const)
	ptr->setTermSpecificity(ResidueModification::C_TERM);
	TEST_STRING_EQUAL(ptr->getTermSpecificityName(), "C-term")
	ptr->setTermSpecificity(ResidueModification::N_TERM);
	TEST_STRING_EQUAL(ptr->getTermSpecificityName(), "N-term")
	ptr->setTermSpecificity(ResidueModification::ANYWHERE);
	TEST_STRING_EQUAL(ptr->getTermSpecificityName(), "none")
	TEST_STRING_EQUAL(ptr->getTermSpecificityName(ResidueModification::C_TERM), "C-term")
	TEST_STRING_EQUAL(ptr->getTermSpecificityName(ResidueModification::N_TERM), "N-term")
	TEST_STRING_EQUAL(ptr->getTermSpecificityName(ResidueModification::ANYWHERE), "none")
END_SECTION

START_SECTION(void setOrigin(char origin))
	ptr->setOrigin('A');
	TEST_EQUAL(ptr->getOrigin(), 'A')
END_SECTION

START_SECTION(char getOrigin() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setSourceClassification(SourceClassification classification))
	ptr->setSourceClassification(ResidueModification::ARTIFACT);
	TEST_EQUAL(ptr->getSourceClassification(), ResidueModification::ARTIFACT)
	ptr->setSourceClassification(ResidueModification::NATURAL);
	TEST_EQUAL(ptr->getSourceClassification(), ResidueModification::NATURAL)
	ptr->setSourceClassification(ResidueModification::HYPOTHETICAL);
	TEST_EQUAL(ptr->getSourceClassification(), ResidueModification::HYPOTHETICAL)
END_SECTION

START_SECTION(void setSourceClassification(const std::string& classification))
	ptr->setSourceClassification("Artifact");
	TEST_EQUAL(ptr->getSourceClassification(), ResidueModification::ARTIFACT)
	ptr->setSourceClassification("Natural");
	TEST_EQUAL(ptr->getSourceClassification(), ResidueModification::NATURAL)
	ptr->setSourceClassification("Hypothetical");
	TEST_EQUAL(ptr->getSourceClassification(), ResidueModification::HYPOTHETICAL)
END_SECTION

START_SECTION(SourceClassification getSourceClassification() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(std::string getSourceClassificationName(SourceClassification classification=NUMBER_OF_SOURCE_CLASSIFICATIONS) const)
	ptr->setSourceClassification(ResidueModification::ARTIFACT);
	TEST_STRING_EQUAL(ptr->getSourceClassificationName(), "Artefact")
	ptr->setSourceClassification(ResidueModification::NATURAL);
	TEST_STRING_EQUAL(ptr->getSourceClassificationName(), "Natural")
	ptr->setSourceClassification(ResidueModification::HYPOTHETICAL);
	TEST_STRING_EQUAL(ptr->getSourceClassificationName(), "Hypothetical")
	TEST_STRING_EQUAL(ptr->getSourceClassificationName(ResidueModification::ARTIFACT), "Artefact")
	TEST_STRING_EQUAL(ptr->getSourceClassificationName(ResidueModification::NATURAL), "Natural")
	TEST_STRING_EQUAL(ptr->getSourceClassificationName(ResidueModification::HYPOTHETICAL), "Hypothetical")
END_SECTION

START_SECTION(void setAverageMass(double mass))
	ptr->setAverageMass(2.0);
	TEST_REAL_SIMILAR(ptr->getAverageMass(), 2.0)
END_SECTION

START_SECTION(double getAverageMass() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setMonoMass(double mass))
	ptr->setMonoMass(3.0);
	TEST_REAL_SIMILAR(ptr->getMonoMass(), 3.0)
END_SECTION

START_SECTION(double getMonoMass() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setDiffAverageMass(double mass))
	ptr->setDiffAverageMass(4.0);
	TEST_REAL_SIMILAR(ptr->getDiffAverageMass(), 4.0)
END_SECTION

START_SECTION(double getDiffAverageMass() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setDiffMonoMass(double mass))
	ptr->setDiffMonoMass(5.0);
	TEST_REAL_SIMILAR(ptr->getDiffMonoMass(), 5.0)
END_SECTION

START_SECTION(double getDiffMonoMass() const)
	NOT_TESTABLE
END_SECTION

START_SECTION([EXTRA] the masses are finite numbers)
{
  // A NaN is not equal to itself and not ordered: it breaks operator== and operator<, and with them sets and maps of
  // modifications and peptides
  ResidueModification mod;
  mod.setAverageMass(1.0);
  mod.setMonoMass(2.0);
  mod.setDiffAverageMass(3.0);
  mod.setDiffMonoMass(4.0);
  mod.setNeutralLossMonoMasses({5.0});
  mod.setNeutralLossAverageMasses({6.0});
  const ResidueModification before = mod;
  const double inf = std::numeric_limits<double>::infinity();
  for (const double bad : {std::numeric_limits<double>::quiet_NaN(), inf, -inf})
  {
    TEST_EXCEPTION(Exception::InvalidValue, mod.setAverageMass(bad))
    TEST_EXCEPTION(Exception::InvalidValue, mod.setMonoMass(bad))
    TEST_EXCEPTION(Exception::InvalidValue, mod.setDiffAverageMass(bad))
    TEST_EXCEPTION(Exception::InvalidValue, mod.setDiffMonoMass(bad))
    TEST_EXCEPTION(Exception::InvalidValue, mod.setNeutralLossMonoMasses({1.0, bad}))
    TEST_EXCEPTION(Exception::InvalidValue, mod.setNeutralLossAverageMasses({1.0, bad}))
  }
  TEST_TRUE(mod == before) // a rejected mass changes nothing
}
END_SECTION

START_SECTION(void setFormula(const std::string& composition))
	ptr->setFormula("blubb_new_formula");
	TEST_STRING_EQUAL(ptr->getFormula(), "blubb_new_formula")
END_SECTION

START_SECTION(const std::string& getFormula() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setDiffFormula(const EmpiricalFormula& diff_formula))
	EmpiricalFormula ef("C3H4S-3");
	ptr->setDiffFormula(ef);
	TEST_EQUAL(ptr->getDiffFormula() == ef, true)
END_SECTION

START_SECTION(const EmpiricalFormula& getDiffFormula() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(void setSynonyms(const std::set<std::string>& synonyms))
	set<std::string> synonyms;
	synonyms.insert("blubb_syn1");
	synonyms.insert("blubb_syn2");
	ptr->setSynonyms(synonyms);
	TEST_EQUAL(ptr->getSynonyms() == synonyms, true)
END_SECTION

START_SECTION(void addSynonym(const std::string& synonym))
	ptr->addSynonym("blubb_syn3");
	TEST_EQUAL(ptr->getSynonyms().size(), 3)
END_SECTION

START_SECTION(const std::set<std::string>& getSynonyms() const)
	NOT_TESTABLE
END_SECTION

START_SECTION(bool operator==(const ResidueModification& modification) const)
	ResidueModification mod1, mod2;
	mod1.setId("Id");
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setId("Id");
	TEST_TRUE(mod1 == mod2)

	mod1.setFullName("FullName");
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setFullName("FullName");
	TEST_TRUE(mod1 == mod2)

	mod1.setName("Name");
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setName("Name");
	TEST_TRUE(mod1 == mod2)

	mod1.setTermSpecificity(ResidueModification::N_TERM);
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setTermSpecificity(ResidueModification::N_TERM);
	TEST_TRUE(mod1 == mod2)

	mod1.setOrigin('C');
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setOrigin('C');
	TEST_TRUE(mod1 == mod2)

	mod1.setSourceClassification(ResidueModification::NATURAL);
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setSourceClassification(ResidueModification::NATURAL);
	TEST_TRUE(mod1 == mod2)

	mod1.setAverageMass(0.123);
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setAverageMass(0.123);
	TEST_TRUE(mod1 == mod2)

	mod1.setMonoMass(1.23);
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setMonoMass(1.23);
	TEST_TRUE(mod1 == mod2)

	mod1.setDiffAverageMass(2.34);
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setDiffAverageMass(2.34);
	TEST_TRUE(mod1 == mod2)

	mod1.setDiffMonoMass(3.45);
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setDiffMonoMass(3.45);
	TEST_TRUE(mod1 == mod2)

	mod1.setFormula("C 3 H 4");
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setFormula("C 3 H 4");
	TEST_TRUE(mod1 == mod2)

	mod1.setDiffFormula(EmpiricalFormula("C0H-2N0O0"));
	TEST_EQUAL(mod1 == mod2, false)
	mod2.setDiffFormula(EmpiricalFormula("C0H-2N0O0"));
	TEST_TRUE(mod1 == mod2)

	mod1.addSynonym("new_syn");
	TEST_EQUAL(mod1 == mod2, false)
	mod2.addSynonym("new_syn");
	TEST_TRUE(mod1 == mod2)
END_SECTION

START_SECTION(bool operator!=(const ResidueModification& modification) const)
	ResidueModification mod1, mod2;
  mod1.setId("Id");
  TEST_FALSE(mod1 == mod2)
  mod2.setId("Id");
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setFullName("FullName");
  TEST_FALSE(mod1 == mod2)
  mod2.setFullName("FullName");
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setName("Name");
  TEST_FALSE(mod1 == mod2)
  mod2.setName("Name");
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setTermSpecificity(ResidueModification::N_TERM);
  TEST_FALSE(mod1 == mod2)
  mod2.setTermSpecificity(ResidueModification::N_TERM);
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setOrigin('C');
  TEST_FALSE(mod1 == mod2)
  mod2.setOrigin('C');
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setSourceClassification(ResidueModification::NATURAL);
  TEST_FALSE(mod1 == mod2)
  mod2.setSourceClassification(ResidueModification::NATURAL);
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setAverageMass(0.123);
  TEST_FALSE(mod1 == mod2)
  mod2.setAverageMass(0.123);
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setMonoMass(1.23);
  TEST_FALSE(mod1 == mod2)
  mod2.setMonoMass(1.23);
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setDiffAverageMass(2.34);
  TEST_FALSE(mod1 == mod2)
  mod2.setDiffAverageMass(2.34);
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setDiffMonoMass(3.45);
  TEST_FALSE(mod1 == mod2)
  mod2.setDiffMonoMass(3.45);
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setFormula("C 3 H 4");
  TEST_FALSE(mod1 == mod2)
  mod2.setFormula("C 3 H 4");
  TEST_EQUAL(mod1 != mod2, false)

  mod1.setDiffFormula(EmpiricalFormula("C0H-2N0O0"));
  TEST_FALSE(mod1 == mod2)
  mod2.setDiffFormula(EmpiricalFormula("C0H-2N0O0"));
  TEST_EQUAL(mod1 != mod2, false)

  mod1.addSynonym("new_syn");
  TEST_FALSE(mod1 == mod2)
  mod2.addSynonym("new_syn");
  TEST_EQUAL(mod1 != mod2, false)
END_SECTION

const ResidueModification* combined_mod;

START_SECTION(static const ResidueModification* combineMods(const ResidueModification* base,
	const std::set<const ResidueModification*>& addons,
	bool allow_unknown_masses = false,
	const Residue* residue = nullptr))


  const ResidueModification* base = mod_DB->getModification("Phospho (S)");
	std::set<const ResidueModification*> addons;
	addons.insert(mod_DB->getModification("Label:15N(1) (S)"));
	// boring case: 1 base + 1 addon
	auto res = ResidueModification::combineMods(base, addons, false, res_DB->getResidue('S'));
	TEST_EQUAL(res == nullptr, false);
	TEST_EQUAL(res->getOrigin(), 'S');
	TEST_EQUAL(res->getTermSpecificity(), ResidueModification::ANYWHERE);
	TEST_REAL_SIMILAR(res->getDiffMonoMass(), base->getDiffMonoMass() + (*addons.begin())->getDiffMonoMass());
	combined_mod = res; // useful for downstream tests

	// test empty addons
	TEST_EQUAL(base, ResidueModification::combineMods(base, {}, false, res_DB->getResidue('S')));

	// test empty base + 1 addon
	res = ResidueModification::combineMods(nullptr, addons, false, res_DB->getResidue('S'));
	TEST_EQUAL(res, *addons.begin());

	// 1 base, 2 addons (1 is invalid)
	addons.insert(mod_DB->getModification("Label:15N(1) (T)"));
	TEST_EXCEPTION(Exception::Precondition, ResidueModification::combineMods(base, addons, false, res_DB->getResidue('S'));)

	// empty base + 2 addons: each addon is counted once (#11153)
	const ResidueModification* label = mod_DB->getModification("Label:15N(1) (S)");
	res = ResidueModification::combineMods(nullptr, {base, label}, false, res_DB->getResidue('S'));
	TEST_REAL_SIMILAR(res->getDiffMonoMass(), base->getDiffMonoMass() + label->getDiffMonoMass())

	// base contained in addons: it is not added again
	res = ResidueModification::combineMods(base, {base, label}, false, res_DB->getResidue('S'));
	TEST_REAL_SIMILAR(res->getDiffMonoMass(), base->getDiffMonoMass() + label->getDiffMonoMass())
	TEST_EQUAL(ResidueModification::combineMods(base, {base}, false, res_DB->getResidue('S')), base)

	// both empty
	TEST_EQUAL(ResidueModification::combineMods(nullptr, {}, true) == nullptr, true)
END_SECTION

START_SECTION(std::string toString() const)
	const ResidueModification* base = mod_DB->getModification("Phospho (S)");
	TEST_EQUAL(base->toString(), "S(Phospho)")
  TEST_EQUAL(combined_mod->toString(), "S[+80.963365999999994]")

END_SECTION

START_SECTION(static std::string getDiffMonoMassString(const double diff_mono_mass))
	TEST_EQUAL(ResidueModification::getDiffMonoMassString(16), "+16.0");
	TEST_EQUAL(ResidueModification::getDiffMonoMassString(-16), "-16.0");
END_SECTION

/// return a string of the form '[+&gt;mass&lt;] (the '+' might be a '-', if mass is negative).
START_SECTION(static std::string getDiffMonoMassWithBracket(const double diff_mono_mass))
	TEST_EQUAL(ResidueModification::getDiffMonoMassWithBracket(16), "[+16.0]");
	TEST_EQUAL(ResidueModification::getDiffMonoMassWithBracket(-16), "[-16.0]");
END_SECTION

/// return a string of the form '[&gt;mass&lt;]
START_SECTION(static std::string getMonoMassWithBracket(const double mono_mass))
	TEST_EQUAL(ResidueModification::getDiffMonoMassWithBracket(16), "[+16.0]");
	TEST_EXCEPTION(Exception::InvalidValue, ResidueModification::getMonoMassWithBracket(-16));
END_SECTION

delete ptr;

/////////////////////////////////////////////////////////////
// Hash function tests
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] std::hash<ResidueModification>))
{
  // Test that equal objects have equal hashes
  ResidueModification mod1, mod2;
  std::hash<ResidueModification> hasher;

  // Default-constructed objects should have equal hashes
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  // Set various fields and verify equal objects still have equal hashes
  mod1.setId("TestId");
  mod2.setId("TestId");
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setFullName("TestFullName");
  mod2.setFullName("TestFullName");
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setName("TestName");
  mod2.setName("TestName");
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setTermSpecificity(ResidueModification::N_TERM);
  mod2.setTermSpecificity(ResidueModification::N_TERM);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setOrigin('M');
  mod2.setOrigin('M');
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setSourceClassification(ResidueModification::NATURAL);
  mod2.setSourceClassification(ResidueModification::NATURAL);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setAverageMass(15.9994);
  mod2.setAverageMass(15.9994);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setMonoMass(15.994915);
  mod2.setMonoMass(15.994915);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setDiffAverageMass(15.9994);
  mod2.setDiffAverageMass(15.9994);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setDiffMonoMass(15.994915);
  mod2.setDiffMonoMass(15.994915);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setFormula("O");
  mod2.setFormula("O");
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.setDiffFormula(EmpiricalFormula("O"));
  mod2.setDiffFormula(EmpiricalFormula("O"));
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  mod1.addSynonym("Syn1");
  mod2.addSynonym("Syn1");
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  vector<EmpiricalFormula> nl_formulas;
  nl_formulas.push_back(EmpiricalFormula("H2O"));
  mod1.setNeutralLossDiffFormulas(nl_formulas);
  mod2.setNeutralLossDiffFormulas(nl_formulas);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  vector<double> nl_mono_masses;
  nl_mono_masses.push_back(18.01056);
  mod1.setNeutralLossMonoMasses(nl_mono_masses);
  mod2.setNeutralLossMonoMasses(nl_mono_masses);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  vector<double> nl_avg_masses;
  nl_avg_masses.push_back(18.0153);
  mod1.setNeutralLossAverageMasses(nl_avg_masses);
  mod2.setNeutralLossAverageMasses(nl_avg_masses);
  TEST_EQUAL(hasher(mod1), hasher(mod2))

  // Verify that different objects have different hashes
  ResidueModification mod3;
  mod3.setId("DifferentId");
  TEST_NOT_EQUAL(hasher(mod1), hasher(mod3))

  // Test use in unordered_set
  std::unordered_set<ResidueModification> mod_set;
  mod_set.insert(mod1);
  mod_set.insert(mod2); // Should not add duplicate
  TEST_EQUAL(mod_set.size(), 1)

  mod_set.insert(mod3);
  TEST_EQUAL(mod_set.size(), 2)

  TEST_EQUAL(mod_set.count(mod1), 1)
  TEST_EQUAL(mod_set.count(mod3), 1)

  // Test use in unordered_map
  std::unordered_map<ResidueModification, int> mod_map;
  mod_map[mod1] = 1;
  mod_map[mod3] = 3;
  TEST_EQUAL(mod_map.size(), 2)
  TEST_EQUAL(mod_map[mod1], 1)
  TEST_EQUAL(mod_map[mod2], 1) // mod2 equals mod1
  TEST_EQUAL(mod_map[mod3], 3)

  // Test with modifications from database
  const ResidueModification* phospho = mod_DB->getModification("Phospho (S)");
  const ResidueModification* oxidation = mod_DB->getModification("Oxidation (M)");
  TEST_NOT_EQUAL(phospho, nullPointer)
  TEST_NOT_EQUAL(oxidation, nullPointer)

  // Same modification should have same hash
  ResidueModification phospho_copy(*phospho);
  TEST_EQUAL(hasher(phospho_copy), hasher(*phospho))

  // Different modifications should have different hashes
  TEST_NOT_EQUAL(hasher(*phospho), hasher(*oxidation))
}
END_SECTION

START_SECTION([EXTRA] Provenance - default and the values set by the creation paths)
{
  ResidueModification fresh;
  TEST_EQUAL(fresh.getProvenance(), ResidueModification::DEFINED)

  // mass-string modifications
  const Residue* lysine = ResidueDB::getInstance()->getResidue("K");
  const ResidueModification* unknown =
    ResidueModification::createUnknownFromMassString("+306.0253048409", 306.0253048409, true,
                                                     ResidueModification::ANYWHERE, lysine);
  TEST_TRUE(unknown != nullptr)
  if (unknown != nullptr)
  {
    TEST_EQUAL(unknown->getProvenance(), ResidueModification::MASS_ONLY)
  }

  // shipped vocabularies
  const ResidueModification* oxidation = ModificationsDB::getInstance()->getModification("Oxidation (M)");
  TEST_TRUE(oxidation != nullptr)
  if (oxidation != nullptr)
  {
    TEST_EQUAL(oxidation->getProvenance(), ResidueModification::CV)
  }

  // orthogonal to isUserDefined()
  if (unknown != nullptr && oxidation != nullptr)
  {
    TEST_TRUE(unknown->isUserDefined())
    TEST_FALSE(oxidation->isUserDefined())
  }
}
END_SECTION

START_SECTION([EXTRA] Provenance - deliberately excluded from equality ordering and hash)
{
  // searchModification() gates the no-dedup inserter on operator==; comparing the mark would duplicate entries
  ResidueModification a;
  a.setId("TestProvenanceMod");
  a.setFullId("TestProvenanceMod (K)");
  a.setOrigin('K');
  a.setDiffMonoMass(42.0);

  ResidueModification b(a);
  a.setProvenance(ResidueModification::CV);
  b.setProvenance(ResidueModification::MASS_ONLY);

  TEST_TRUE(a == b)
  TEST_FALSE(a != b)
  TEST_FALSE(a < b)
  TEST_FALSE(b < a)

  std::hash<ResidueModification> hasher;
  TEST_EQUAL(hasher(a), hasher(b))

  // the mark itself is still carried and copied
  TEST_EQUAL(a.getProvenance(), ResidueModification::CV)
  ResidueModification c(a);
  TEST_EQUAL(c.getProvenance(), ResidueModification::CV)
}
END_SECTION

START_SECTION([EXTRA] definition record - round trip preserves every carried field)
{
  ResidueModification m;
  m.setId("TestDef:RoundTrip");
  m.setFullName("a|b;c\\d"); // every structural character, to exercise the escaping
  m.setOrigin('K');
  m.setTermSpecificity(ResidueModification::ANYWHERE);
  m.setFullId();
  m.setDiffFormula(EmpiricalFormula("C9H11N2O8P"));
  m.setDiffMonoMass(306.025304840900048);
  m.setDiffAverageMass(306.16);
  std::vector<EmpiricalFormula> losses;
  losses.emplace_back("H3PO4");
  losses.emplace_back("H2O");
  m.setNeutralLossDiffFormulas(losses);

  const std::string rec = m.toDefinitionString();
  ResidueModification back = ResidueModification::fromDefinitionString(rec);

  TEST_EQUAL(back.getId(), m.getId())
  TEST_EQUAL(back.getFullId(), m.getFullId())
  TEST_EQUAL(back.getFullName(), m.getFullName())
  TEST_EQUAL(back.getOrigin(), 'K')
  TEST_EQUAL(back.getTermSpecificity(), ResidueModification::ANYWHERE)
  TEST_EQUAL(back.getDiffFormula().toString(), m.getDiffFormula().toString())
  TEST_TRUE(back.getDiffMonoMass() == m.getDiffMonoMass())       // bit-exact, not TEST_REAL_SIMILAR
  TEST_TRUE(back.getDiffAverageMass() == m.getDiffAverageMass())
  TEST_EQUAL(back.getNeutralLossDiffFormulas().size(), 2)
  TEST_TRUE(back.hasNeutralLoss())
  // the record carries loss formulas only; the loss masses are derived from them on read
  TEST_EQUAL(back.getNeutralLossMonoMasses().size(), 2)
  TEST_EQUAL(back.getNeutralLossAverageMasses().size(), 2)
  if (back.getNeutralLossMonoMasses().size() == 2 && back.getNeutralLossAverageMasses().size() == 2)
  {
    TEST_REAL_SIMILAR(back.getNeutralLossMonoMasses()[0], EmpiricalFormula("H3PO4").getMonoWeight())
    TEST_REAL_SIMILAR(back.getNeutralLossMonoMasses()[1], EmpiricalFormula("H2O").getMonoWeight())
    TEST_REAL_SIMILAR(back.getNeutralLossAverageMasses()[1], EmpiricalFormula("H2O").getAverageWeight())
  }
  TEST_EQUAL(back.getProvenance(), ResidueModification::DEFINED)
  TEST_EQUAL(back.toDefinitionString(), rec) // stable under re-serialisation

  // records containing escaped ';' survive the record splitter intact
  std::vector<std::string> recs = ResidueModification::splitDefinitionRecords(rec + ";" + rec);
  TEST_EQUAL(recs.size(), 2)
  TEST_EQUAL(recs[0], rec)
  TEST_EQUAL(ResidueModification::splitDefinitionRecords("").size(), 0)

  // a terminal modification keeps its specificity and site
  ResidueModification t;
  t.setId("TestDef:NTerm");
  t.setTermSpecificity(ResidueModification::N_TERM);
  t.setFullId();
  t.setDiffMonoMass(42.010565);
  ResidueModification tback = ResidueModification::fromDefinitionString(t.toDefinitionString());
  TEST_EQUAL(tback.getTermSpecificity(), ResidueModification::N_TERM)
  TEST_EQUAL(tback.getFullId(), "TestDef:NTerm (N-term)")
  TEST_EQUAL(tback.getOrigin(), 'X')
}
END_SECTION

START_SECTION([EXTRA] definition record - malformed input is rejected loudly)
{
  ResidueModification nameless;
  TEST_EXCEPTION(Exception::MissingInformation, nameless.toDefinitionString())

  // unsupported version, too few fields, empty Id, malformed number
  TEST_EXCEPTION(Exception::ParseError, ResidueModification::fromDefinitionString("2|X|X (K)||K|none|O|15.99|15.99|"))
  TEST_EXCEPTION(Exception::ParseError, ResidueModification::fromDefinitionString("1|X|X (K)||K"))
  TEST_EXCEPTION(Exception::ParseError, ResidueModification::fromDefinitionString("1||X (K)||K|none|O|15.99|15.99|"))
  TEST_EXCEPTION(Exception::ParseError, ResidueModification::fromDefinitionString("1|X|X (K)||K|none|O|abc|15.99|"))
  TEST_EXCEPTION(Exception::ParseError, ResidueModification::fromDefinitionString("1|X|X (K)||K|none|O|nan|15.99|"))
  TEST_EXCEPTION(Exception::ParseError, ResidueModification::fromDefinitionString("1|X|X (K)||K|none|O|15.99|inf|"))

  // forward compatibility: an extra trailing field is ignored, not an error
  ResidueModification ok = ResidueModification::fromDefinitionString("1|TestDef:Fwd|TestDef:Fwd (K)||K|none|O|15.994915|15.9994||future");
  TEST_EQUAL(ok.getId(), "TestDef:Fwd")
  TEST_EQUAL(ok.getDiffFormula().toString(), EmpiricalFormula("O").toString())

  // a FullId omitted from the record is derived from Id and site
  ResidueModification derived = ResidueModification::fromDefinitionString("1|TestDef:Der|||K|none|O|15.994915|15.9994|");
  TEST_EQUAL(derived.getFullId(), "TestDef:Der (K)")
}
END_SECTION

START_SECTION([EXTRA] setTermSpecificity / setSourceClassification - every name round-trips)
{
  ResidueModification m;
  for (int i = 0; i < ResidueModification::NUMBER_OF_TERM_SPECIFICITY; ++i)
  {
    const auto ts = static_cast<ResidueModification::TermSpecificity>(i);
    m.setTermSpecificity(m.getTermSpecificityName(ts));
    TEST_EQUAL(m.getTermSpecificity(), ts)
  }
  m.setTermSpecificity("Protein N-term");
  TEST_EQUAL(m.getTermSpecificity(), ResidueModification::PROTEIN_N_TERM)
  m.setTermSpecificity("Protein C-term");
  TEST_EQUAL(m.getTermSpecificity(), ResidueModification::PROTEIN_C_TERM)
  // matching is case-sensitive; unknown and empty names throw and leave the value unchanged
  TEST_EXCEPTION(Exception::InvalidValue, m.setTermSpecificity("c-term"))
  TEST_EXCEPTION(Exception::InvalidValue, m.setTermSpecificity(""))
  TEST_EQUAL(m.getTermSpecificity(), ResidueModification::PROTEIN_C_TERM)

  for (int i = 0; i < ResidueModification::UNKNOWN; ++i)
  {
    const auto sc = static_cast<ResidueModification::SourceClassification>(i);
    m.setSourceClassification(ResidueModification::UNKNOWN);
    m.setSourceClassification(m.getSourceClassificationName(sc));
    TEST_EQUAL(m.getSourceClassification(), sc)
  }
  // case-insensitive, with both spellings of artefact
  m.setSourceClassification("POST-TRANSLATIONAL");
  TEST_EQUAL(m.getSourceClassification(), ResidueModification::POSTTRANSLATIONAL)
  m.setSourceClassification("artifact");
  TEST_EQUAL(m.getSourceClassification(), ResidueModification::ARTIFACT)
  m.setSourceClassification("ARTEFACT");
  TEST_EQUAL(m.getSourceClassification(), ResidueModification::ARTIFACT)
  // anything else (including empty and the "Unknown" fallback name) becomes UNKNOWN
  m.setSourceClassification("no such class");
  TEST_EQUAL(m.getSourceClassification(), ResidueModification::UNKNOWN)
  m.setSourceClassification(ResidueModification::NATURAL);
  m.setSourceClassification("");
  TEST_EQUAL(m.getSourceClassification(), ResidueModification::UNKNOWN)
}
END_SECTION

START_SECTION([EXTRA] createUnknownFromMassString - terminal and internal variants)
{
  const Residue* lys = ResidueDB::getInstance()->getResidue('K');
  const double nterm_w = Residue::getInternalToNTerm().getMonoWeight();
  const double cterm_w = Residue::getInternalToCTerm().getMonoWeight();

  // N-term, delta mass
  const ResidueModification* n = ResidueModification::createUnknownFromMassString("+123.4561", 123.4561, true, ResidueModification::N_TERM);
  TEST_EQUAL(n->getFullId(), ".n[+123.4561]")
  TEST_EQUAL(n->getFullName(), "[+123.4561]")
  TEST_EQUAL(n->getTermSpecificity(), ResidueModification::N_TERM)
  TEST_EQUAL(n->getOrigin(), 'X')
  TEST_REAL_SIMILAR(n->getDiffMonoMass(), 123.4561)
  TEST_REAL_SIMILAR(n->getMonoMass(), 123.4561 + nterm_w)
  TEST_EQUAL(n->getAverageMass(), 0.0)
  TEST_EQUAL(n->getProvenance(), ResidueModification::MASS_ONLY)
  // a second request returns the registered instance
  TEST_EQUAL(ResidueModification::createUnknownFromMassString("+123.4561", 1.0, false, ResidueModification::PROTEIN_N_TERM), n)

  // C-term (protein), absolute mass
  const ResidueModification* c = ResidueModification::createUnknownFromMassString("234.5672", 234.5672, false, ResidueModification::PROTEIN_C_TERM);
  TEST_EQUAL(c->getFullId(), ".c[234.5672]")
  TEST_EQUAL(c->getTermSpecificity(), ResidueModification::PROTEIN_C_TERM)
  TEST_REAL_SIMILAR(c->getMonoMass(), 234.5672)
  TEST_REAL_SIMILAR(c->getDiffMonoMass(), 234.5672 - cterm_w)

  // internal, absolute and delta mass
  const ResidueModification* i_abs = ResidueModification::createUnknownFromMassString("345.6783", 345.6783, false, ResidueModification::ANYWHERE, lys);
  TEST_EQUAL(i_abs->getFullId(), "K[345.6783]")
  TEST_EQUAL(i_abs->getOrigin(), 'K')
  TEST_EQUAL(i_abs->getTermSpecificity(), ResidueModification::ANYWHERE)
  TEST_REAL_SIMILAR(i_abs->getMonoMass(), 345.6783)
  TEST_REAL_SIMILAR(i_abs->getAverageMass(), 345.6783)
  TEST_REAL_SIMILAR(i_abs->getDiffMonoMass(), 345.6783 - lys->getMonoWeight())
  const ResidueModification* i_delta = ResidueModification::createUnknownFromMassString("+45.6784", 45.6784, true, ResidueModification::ANYWHERE, lys);
  TEST_REAL_SIMILAR(i_delta->getMonoMass(), 45.6784 + lys->getMonoWeight())
  TEST_REAL_SIMILAR(i_delta->getAverageMass(), 45.6784 + lys->getAverageWeight())
  TEST_REAL_SIMILAR(i_delta->getDiffMonoMass(), 45.6784)

  // internal without residue throws, even if a terminal mod with the same string exists
  TEST_EXCEPTION(Exception::InvalidValue, ResidueModification::createUnknownFromMassString("+123.4561", 123.4561, true, ResidueModification::ANYWHERE))
}
END_SECTION

END_TEST
