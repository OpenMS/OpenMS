// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/IMSIsotopeDistribution.h>
///////////////////////////

using namespace OpenMS;
using namespace ims;
using namespace std;

START_TEST(IMSIsotopeDistribution, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

IMSIsotopeDistribution* ptr = nullptr;
IMSIsotopeDistribution* null_ptr = nullptr;
START_SECTION(IMSIsotopeDistribution())
{
	ptr = new IMSIsotopeDistribution();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~IMSIsotopeDistribution())
{
	delete ptr;
}
END_SECTION

START_SECTION((IMSIsotopeDistribution(nominal_mass_type nominalMass=0)))
{
  // TODO
}
END_SECTION

START_SECTION((IMSIsotopeDistribution(mass_type mass)))
{
  // TODO
}
END_SECTION

START_SECTION((IMSIsotopeDistribution(const peaks_container &peaks, nominal_mass_type nominalMass=0)))
{
  // TODO
}
END_SECTION

START_SECTION((IMSIsotopeDistribution(const IMSIsotopeDistribution &distribution)))
{
  // TODO
}
END_SECTION

START_SECTION((size_type size() const ))
{
  // TODO
}
END_SECTION

START_SECTION((IMSIsotopeDistribution& operator=(const IMSIsotopeDistribution &distribution)))
{
  // TODO
}
END_SECTION

START_SECTION((bool operator==(const IMSIsotopeDistribution &distribution) const ))
{
  // TODO
}
END_SECTION

START_SECTION((bool operator!=(const IMSIsotopeDistribution &distribution) const ))
{
  // TODO
}
END_SECTION

START_SECTION((IMSIsotopeDistribution& operator*=(const IMSIsotopeDistribution &distribution)))
{
  // TODO
}
END_SECTION

START_SECTION((IMSIsotopeDistribution& operator*=(unsigned int pow)))
{
  const IMSIsotopeDistribution::size_type old_size = IMSIsotopeDistribution::SIZE;
  IMSIsotopeDistribution::SIZE = 10;
  IMSIsotopeDistribution::peaks_container peaks;
  peaks.push_back(IMSIsotopeDistribution::peaks_container::value_type(0.0078, 0.9998));
  peaks.push_back(IMSIsotopeDistribution::peaks_container::value_type(0.0141, 0.0002));
  const IMSIsotopeDistribution base(peaks, 1);

  // pow 0 and 1 leave the distribution unchanged
  IMSIsotopeDistribution d0(base);
  d0 *= 0u;
  TEST_EQUAL(d0 == base, true)
  IMSIsotopeDistribution d1(base);
  d1 *= 1u;
  TEST_EQUAL(d1 == base, true)

  // pow 6 (binary 110) must fold exactly like the Russian multiplication scheme:
  // square -> base^2, square -> base^4, result = base^2 * base^4
  IMSIsotopeDistribution d6(base);
  d6 *= 6u;
  IMSIsotopeDistribution sq(base);
  sq *= sq;                     // base^2
  IMSIsotopeDistribution expected(sq);
  sq *= sq;                     // base^4
  expected *= sq;               // base^6
  TEST_EQUAL(d6.getNominalMass(), 6u)
  TEST_EQUAL(d6 == expected, true)

  // pow 5 (binary 101): result = base * base^4
  IMSIsotopeDistribution d5(base);
  d5 *= 5u;
  IMSIsotopeDistribution b2(base);
  b2 *= b2;
  IMSIsotopeDistribution b4(b2);
  b4 *= b4;
  IMSIsotopeDistribution expected5(base);
  expected5 *= b4;
  TEST_EQUAL(d5.getNominalMass(), 5u)
  TEST_EQUAL(d5 == expected5, true)

  IMSIsotopeDistribution::SIZE = old_size;
}
END_SECTION

START_SECTION((mass_type getMass(size_type i) const ))
{
  // TODO
}
END_SECTION

START_SECTION((abundance_type getAbundance(size_type i) const ))
{
  // TODO
}
END_SECTION

START_SECTION((mass_type getAverageMass() const ))
{
  // TODO
}
END_SECTION

START_SECTION((nominal_mass_type getNominalMass() const ))
{
  // TODO
}
END_SECTION

START_SECTION((void setNominalMass(nominal_mass_type nominalMass)))
{
  // TODO
}
END_SECTION

START_SECTION((masses_container getMasses() const ))
{
  // TODO
}
END_SECTION

START_SECTION((abundances_container getAbundances() const ))
{
  // TODO
}
END_SECTION

START_SECTION((void normalize()))
{
  // TODO
}
END_SECTION

START_SECTION((bool empty() const ))
{
  // TODO
}
END_SECTION

START_SECTION(([ims::IMSIsotopeDistribution::Peak] Peak(mass_type mass=0.0, abundance_type abundance=0.0)))
{
  // TODO
}
END_SECTION

START_SECTION(([ims::IMSIsotopeDistribution::Peak] bool operator==(const Peak &peak) const ))
{
  // TODO
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST



