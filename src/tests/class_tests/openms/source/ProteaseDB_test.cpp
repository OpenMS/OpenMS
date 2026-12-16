// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Xiao Liang $
// $Authors: Xiao Liang, Chris Bielow $
// --------------------------------------------------------------------------
//

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/DigestionEnzymeProtein.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>

using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(ProteaseDB, "$Id$")

/////////////////////////////////////////////////////////////

const ProteaseDB* ptr = nullptr;
const ProteaseDB* nullPointer = nullptr;
std::string RKP("(?<=[RX])(?!P)");
START_SECTION(const ProteaseDB* getInstance())
    ptr = ProteaseDB::getInstance();
    TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION(virtual ~ProteaseDB())
    NOT_TESTABLE
END_SECTION

START_SECTION((bool hasEnzyme(const std::string &name) const))
    TEST_EQUAL(ptr->hasEnzyme("Try"), false)
    TEST_EQUAL(ptr->hasEnzyme("Trypsin"), true)
    // names and synonyms are also found ignoring case, whitespace, '-' and '_' (#10571)
    TEST_EQUAL(ptr->hasEnzyme("trypsin"), true)
    TEST_EQUAL(ptr->hasEnzyme("Glu-C"), true)
    TEST_EQUAL(ptr->hasEnzyme("glu-c"), true)
    TEST_EQUAL(ptr->hasEnzyme("GLU-C"), true)
    TEST_EQUAL(ptr->hasEnzyme("GluC"), true)
    TEST_EQUAL(ptr->hasEnzyme("Clostripain"), true)
    TEST_EQUAL(ptr->hasEnzyme("clostripain"), true)
    // ... but other characters are significant
    TEST_EQUAL(ptr->hasEnzyme("TrypsinP"), false)
END_SECTION

START_SECTION((const DigestionEnzymeProtein* getEnzyme(const std::string &name) const))
    TEST_EQUAL(ptr->getEnzyme("Trypsin")->getName(), "Trypsin")
    // test the synonyms
    TEST_EQUAL(ptr->getEnzyme("Clostripain")->getName(), "Arg-C")
    TEST_EQUAL(ptr->getEnzyme("clostripain")->getName(), "Arg-C")
    TEST_EQUAL(ptr->getEnzyme("Glu-C")->getName(), "glutamyl endopeptidase")
    TEST_EQUAL(ptr->getEnzyme("glu-c")->getName(), "glutamyl endopeptidase")
    // ignoring case, whitespace, '-' and '_' (spellings used by other search engines, e.g. Sequest's "GluC")
    TEST_EQUAL(ptr->getEnzyme("GluC")->getName(), "glutamyl endopeptidase")
    TEST_EQUAL(ptr->getEnzyme("Glu_C")->getName(), "glutamyl endopeptidase")
    TEST_EQUAL(ptr->getEnzyme("LysC")->getName(), "Lys-C")
    TEST_EQUAL(ptr->getEnzyme("LysC/P")->getName(), "Lys-C/P")
    TEST_EQUAL(ptr->getEnzyme("No_cut")->getName(), "no cleavage")
    TEST_EQUAL(ptr->getEnzyme("Unspecific Cleavage")->getName(), "unspecific cleavage")
    // '/' and '+' change the specificity and are kept
    TEST_EQUAL(ptr->getEnzyme("Glu-C+P")->getName(), "Glu-C+P")
    TEST_EQUAL(ptr->getEnzyme("glu-c+p")->getName(), "Glu-C+P")
    TEST_EQUAL(ptr->getEnzyme("trypsin/p")->getName(), "Trypsin/P")
    TEST_EQUAL(ptr->getEnzyme("Arg-C")->getName(), "Arg-C")
    TEST_EQUAL(ptr->getEnzyme("arg-c")->getName(), "Arg-C")
    TEST_EXCEPTION(Exception::ElementNotFound, ptr->getEnzyme("TrypsinP"))
    TEST_EXCEPTION(Exception::ElementNotFound, ptr->getEnzyme("DOESNOTEXIST"))
END_SECTION

START_SECTION((bool hasRegEx(const std::string& cleavage_regex) const))
    TEST_EQUAL(ptr->hasRegEx("(?<=[P])(?!P)"), false)
    TEST_EQUAL(ptr->hasRegEx(RKP), true)
END_SECTION

START_SECTION((const DigestionEnzymeProtein* getEnzymeByRegEx(const std::string& cleavage_regex) const))
    TEST_EQUAL(ptr->getEnzymeByRegEx(RKP)->getName(), "Arg-C")
END_SECTION

START_SECTION(bool hasEnzyme(const DigestionEnzymeProtein* enzyme) const)
  TEST_EQUAL(ptr->hasEnzyme(ptr->getEnzyme("Trypsin")), true)
  DigestionEnzymeProtein myNewEnzyme("bla", "blubb");
  TEST_EQUAL(ptr->hasEnzyme(&myNewEnzyme), false);
END_SECTION

START_SECTION(ConstEnzymeIterator beginEnzyme() const)
    ProteaseDB::EnzymeIterator it = ptr->beginEnzyme();
    Size count(0);
    while (it != ptr->endEnzyme())
    {
      ++it;
      ++count;
    }
    TEST_EQUAL(count >= 10, true)
END_SECTION

START_SECTION(ConstEnzymeIterator endEnzyme() const)
    NOT_TESTABLE // tested above
END_SECTION

START_SECTION((void getAllNames(std::vector<std::string>& all_names) const))
    vector<std::string> names;
    ptr->getAllNames(names);
    TEST_EQUAL(find(names.begin(), names.end(), "Trypsin") != names.end(), true)
    TEST_EQUAL(find(names.begin(), names.end(), "Tryptryp") != names.end(), false)
    Size old_size=names.size();
    ptr->getAllNames(names);
    TEST_EQUAL(names.size(), old_size)
END_SECTION

START_SECTION((void getAllXTandemNames(std::vector<std::string>& all_names) const))
    vector<std::string> names;
    ptr->getAllXTandemNames(names);
    TEST_EQUAL(find(names.begin(), names.end(), "Trypsin") != names.end(), true)
    TEST_EQUAL(find(names.begin(), names.end(), "no cleavage") != names.end(), true)
    Size old_size=names.size();
    ptr->getAllXTandemNames(names);
    TEST_EQUAL(names.size(), old_size)
END_SECTION

START_SECTION([EXTRA] getAllCometNames / getAllMSGFNames select exactly the enzymes with an ID)
{
    vector<std::string> all, comet, msgf;
    ptr->getAllNames(all);
    comet.push_back("stale entry is cleared");
    ptr->getAllCometNames(comet);
    ptr->getAllMSGFNames(msgf);
    TEST_EQUAL(find(comet.begin(), comet.end(), "Trypsin") != comet.end(), true)
    TEST_EQUAL(msgf.empty(), false)
    Size n_comet = 0, n_msgf = 0;
    for (const auto& name : all)
    {
      const DigestionEnzymeProtein* e = ptr->getEnzyme(name);
      n_comet += (e->getCometID() != -1);
      n_msgf += (e->getMSGFID() != -1);
    }
    TEST_EQUAL(comet.size(), n_comet)
    TEST_EQUAL(msgf.size(), n_msgf)
}
END_SECTION

START_SECTION((void getAllOMSSANames(std::vector<std::string>& all_names) const))
    vector<std::string> names;
    ptr->getAllOMSSANames(names);
    TEST_EQUAL(find(names.begin(), names.end(), "Trypsin") != names.end(), true)
    TEST_EQUAL(find(names.begin(), names.end(), "leukocyte elastase") != names.end(), false)
    Size old_size=names.size();
    ptr->getAllOMSSANames(names);
    TEST_EQUAL(names.size(), old_size)
END_SECTION

START_SECTION([EXTRA] multithreaded example)
{

   int nr_iterations (1e2), test (0);
#pragma omp parallel for reduction (+: test)
  for (int k = 1; k < nr_iterations + 1; k++)
  {
    auto p = ProteaseDB::getInstance();
    int tmp (0);
    if (p->hasEnzyme("Trypsin"), true)
    {
      tmp++;
    }
    test += tmp;
  }
  TEST_EQUAL(test, nr_iterations)
}
END_SECTION

END_TEST
