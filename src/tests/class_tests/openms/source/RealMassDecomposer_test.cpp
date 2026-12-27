// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <cmath>
#include <map>

///////////////////////////
#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/RealMassDecomposer.h>
///////////////////////////

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/IMSAlphabet.h>

#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/Residue.h>

using namespace OpenMS;
using namespace ims;
using namespace std;

Weights createWeights()
{
  std::map<char, double> aa_to_weight;

  set<const Residue*> residues = ResidueDB::getInstance()->getResidues("Natural19WithoutI");

  for (set<const Residue*>::const_iterator it = residues.begin(); it != residues.end(); ++it)
  {
    aa_to_weight[(*it)->getOneLetterCode()[0]] = (*it)->getMonoWeight(Residue::Internal);
  }

  // init mass decomposer
  IMSAlphabet alphabet;
  for (std::map<char, double>::const_iterator it = aa_to_weight.begin(); it != aa_to_weight.end(); ++it)
  {
    alphabet.push_back(StringUtils::toStr(it->first), it->second);
  }

  // initializes weights
  Weights weights(alphabet.getMasses(), 0.01);

  // optimize alphabet by dividing by gcd
  weights.divideByGCD();

  return weights;
}

START_TEST(RealMassDecomposer, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

RealMassDecomposer* ptr = nullptr;
RealMassDecomposer* null_ptr = nullptr;

START_SECTION((RealMassDecomposer(const Weights &weights)))
{
  ptr = new RealMassDecomposer(createWeights());
  TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION


START_SECTION(~RealMassDecomposer())
{
	delete ptr;
}
END_SECTION


START_SECTION((decompositions_type getDecompositions(double mass, double error)))
{
  const Weights weights = createWeights();
  RealMassDecomposer decomposer(weights);
  // a mass that is guaranteed to be decomposable: 2 x alphabet[0] + alphabet[5] + alphabet[7] + alphabet[11]
  const double mass = 2 * weights.getAlphabetMass(0) + weights.getAlphabetMass(5) + weights.getAlphabetMass(7) + weights.getAlphabetMass(11);
  const double error = 0.05;
  RealMassDecomposer::decompositions_type decompositions = decomposer.getDecompositions(mass, error);
  TEST_EQUAL(decompositions.size(), 20)
  for (const auto& d : decompositions)
  {
    TEST_EQUAL(std::fabs(weights.getParentMass(d) - mass) <= error, true)
  }
  // no decomposition for a mass far below the smallest alphabet mass
  TEST_EQUAL(decomposer.getDecompositions(10.0, 0.05).size(), 0)
}
END_SECTION

START_SECTION((decompositions_type getDecompositions(double mass, double error, const constraints_type &constraints)))
{
  const Weights weights = createWeights();
  RealMassDecomposer decomposer(weights);
  // a mass that is guaranteed to be decomposable: 2 x alphabet[0] + alphabet[5] + alphabet[7] + alphabet[11]
  const double mass = 2 * weights.getAlphabetMass(0) + weights.getAlphabetMass(5) + weights.getAlphabetMass(7) + weights.getAlphabetMass(11);
  const double error = 0.05;
  const RealMassDecomposer::decompositions_type all = decomposer.getDecompositions(mass, error);

  // empty constraints: identical to the unconstrained overload (same elements, same order)
  TEST_EQUAL(decomposer.getDecompositions(mass, error, RealMassDecomposer::constraints_type()) == all, true)

  // bounds are inclusive on both ends; result keeps the unconstrained order
  RealMassDecomposer::constraints_type constraints;
  constraints[0] = std::make_pair(1u, 2u);
  constraints[3] = std::make_pair(0u, 0u);
  RealMassDecomposer::decompositions_type expected;
  for (const auto& d : all)
  {
    if (d[0] >= 1 && d[0] <= 2 && d[3] == 0) expected.push_back(d);
  }
  const RealMassDecomposer::decompositions_type constrained = decomposer.getDecompositions(mass, error, constraints);
  TEST_EQUAL(constrained.size(), 5)
  TEST_EQUAL(constrained == expected, true)

  // a constraint on an alphabet index beyond the alphabet size is skipped
  RealMassDecomposer::constraints_type out_of_range;
  out_of_range[static_cast<unsigned int>(weights.size()) + 10] = std::make_pair(1u, 1u);
  TEST_EQUAL(decomposer.getDecompositions(mass, error, out_of_range) == all, true)
  constraints[static_cast<unsigned int>(weights.size())] = std::make_pair(5u, 5u);
  TEST_EQUAL(decomposer.getDecompositions(mass, error, constraints) == expected, true)
}
END_SECTION

START_SECTION((number_of_decompositions_type getNumberOfDecompositions(double mass, double error)))
{
  const Weights weights = createWeights();
  RealMassDecomposer decomposer(weights);
  const double mass = 2 * weights.getAlphabetMass(0) + weights.getAlphabetMass(5) + weights.getAlphabetMass(7) + weights.getAlphabetMass(11);
  TEST_EQUAL(decomposer.getNumberOfDecompositions(mass, 0.05), decomposer.getDecompositions(mass, 0.05).size())
  TEST_EQUAL(decomposer.getNumberOfDecompositions(mass, 0.05), 20)
  // mass - error <= 0: the integer window starts at 1
  TEST_EQUAL(decomposer.getNumberOfDecompositions(0.01, 0.05), 0)
  TEST_EQUAL(decomposer.getNumberOfDecompositions(57.02, 57.1), 10)
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST



