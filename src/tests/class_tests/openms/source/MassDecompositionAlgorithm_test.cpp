// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/MassDecompositionAlgorithm.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>

#include <set>
///////////////////////////

using namespace OpenMS;
using namespace std;

START_TEST(MassDecompositionAlgorithm, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MassDecompositionAlgorithm* ptr = nullptr;
MassDecompositionAlgorithm* nullPointer = nullptr;
START_SECTION(MassDecompositionAlgorithm())
{
  ptr = new MassDecompositionAlgorithm();
  TEST_NOT_EQUAL(ptr, nullPointer)
}
END_SECTION

START_SECTION(virtual ~MassDecompositionAlgorithm())
{
  delete ptr;
}
END_SECTION

START_SECTION((void getDecompositions(std::vector<MassDecomposition>& decomps, double weight)))
{
  vector<MassDecomposition> decomps;
  double mass = AASequence::fromString("DFPIANGER").getMonoWeight(Residue::Internal);
  cerr << mass << endl;

  MassDecompositionAlgorithm mda;
  Param p(mda.getParameters());
  p.setValue("tolerance", 0.0001);
  mda.setParameters(p);

  mda.getDecompositions(decomps, mass);
  TEST_EQUAL(decomps.size(), 842)

  p.setValue("tolerance", 0.001);
  mda.setParameters(p);
  decomps.clear();
  mda.getDecompositions(decomps, mass);
  TEST_EQUAL(decomps.size(), 911);

  // fixed and variable modifications (variable ones are encoded as 'a', 'b', ...)
  MassDecompositionAlgorithm mda_mods;
  Param pm(mda_mods.getParameters());
  pm.setValue("tolerance", 0.0001);
  pm.setValue("fixed_modifications", std::vector<std::string>{"Carbamidomethyl (C)"});
  pm.setValue("variable_modifications", std::vector<std::string>{"Oxidation (M)"});
  mda_mods.setParameters(pm);
  double mod_mass = AASequence::fromString("PEPTM(Oxidation)C(Carbamidomethyl)K").getMonoWeight(Residue::Internal);
  decomps.clear();
  mda_mods.getDecompositions(decomps, mod_mass);
  std::set<std::string> decomp_strings;
  for (const MassDecomposition& d : decomps)
  {
    decomp_strings.insert(d.toString());
  }
  TEST_EQUAL(decomps.size(), 108)
  TEST_EQUAL(decomp_strings.count("C1 E1 K1 P2 T1 a1"), 1)
  TEST_EQUAL(decomp_strings.count("C1 E1 K1 M1 P2 T1"), 0)
}
END_SECTION

START_SECTION(([EXTRA] more than 26 variable modifications are rejected))
{
  std::vector<std::string> all_mods;
  ModificationsDB::getInstance()->getAllSearchModifications(all_mods);
  TEST_EQUAL(all_mods.size() > 27, true)

  MassDecompositionAlgorithm mda;
  Param p(mda.getParameters());
  p.setValue("variable_modifications", std::vector<std::string>(all_mods.begin(), all_mods.begin() + 26));
  mda.setParameters(p); // 26 is fine
  NOT_TESTABLE

  p.setValue("variable_modifications", std::vector<std::string>(all_mods.begin(), all_mods.begin() + 27));
  TEST_EXCEPTION(Exception::InvalidParameter, mda.setParameters(p))
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST



