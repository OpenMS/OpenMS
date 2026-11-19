// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/MzQC.h>

#include <limits>
///////////////////////////

using namespace OpenMS;
using namespace std;

START_TEST(MzQC, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MzQC* ptr = nullptr;
START_SECTION(MzQC())
{
  ptr = new MzQC();
  TEST_NOT_EQUAL(ptr, nullptr)
  TEST_EQUAL(ptr->version, "1.0.0")
  TEST_TRUE(ptr->run_qualities.empty())
  TEST_TRUE(ptr->set_qualities.empty())
}
END_SECTION

START_SECTION(~MzQC())
{
  delete ptr;
}
END_SECTION

START_SECTION(void CVParameter::setValue(const DataValue& v))
{
  MzQC::CVParameter p;
  TEST_TRUE(p.value_type == MzQC::ValueType::NONE)

  p.setValue(DataValue(139));
  TEST_TRUE(p.value_type == MzQC::ValueType::SINGLE_VALUE)
  TEST_EQUAL(static_cast<int>(p.value), 139)

  p.setValue(DataValue("LTQ Orbitrap XL"));
  TEST_TRUE(p.value_type == MzQC::ValueType::SINGLE_VALUE)
  TEST_EQUAL(p.value.toString(), "LTQ Orbitrap XL")

  p.setValue(DataValue(DoubleList{1.5, 2.5}));
  TEST_TRUE(p.value_type == MzQC::ValueType::N_TUPLE)
  TEST_EQUAL(p.value.toDoubleList().size(), 2)

  // setting a value clears a table, a matrix and JSON text
  p.value_type = MzQC::ValueType::TABLE;
  p.table.emplace_back("MS:1000041", DataValue(IntList{1, 2}));
  p.matrix.push_back(DataValue(IntList{1}));
  p.json = "true";
  p.setValue(DataValue(IntList{1, 2, 3}));
  TEST_TRUE(p.value_type == MzQC::ValueType::N_TUPLE)
  TEST_TRUE(p.table.empty())
  TEST_TRUE(p.matrix.empty())
  TEST_TRUE(p.json.empty())

  p.setValue(DataValue());
  TEST_TRUE(p.value_type == MzQC::ValueType::NONE)
  TEST_TRUE(p.value.isEmpty())

  // the argument may be an element of the members that setValue() clears
  p.value_type = MzQC::ValueType::MATRIX;
  p.matrix = {DataValue(IntList{7, 8, 9})};
  p.setValue(p.matrix.front());
  TEST_TRUE(p.value_type == MzQC::ValueType::N_TUPLE)
  TEST_EQUAL(p.value.toIntList().size(), 3)
  TEST_EQUAL(p.value.toIntList()[2], 9)
  p.value_type = MzQC::ValueType::TABLE;
  p.table = {{"MS:1000041", DataValue(StringList{"a", "b"})}};
  p.setValue(p.getColumn("MS:1000041"));
  TEST_EQUAL(p.value.toStringList()[1], "b")
}
END_SECTION

START_SECTION(const DataValue& CVParameter::getColumn(const std::string& key) const)
{
  MzQC::CVParameter p;
  p.accession = "MS:4000063";
  TEST_EXCEPTION(Exception::ElementNotFound, p.getColumn("MS:1000041"))
  p.value_type = MzQC::ValueType::TABLE;
  p.table.emplace_back("MS:1000041", DataValue(IntList{1, 2, 3}));
  p.table.emplace_back("UO:0000191", DataValue(DoubleList{0.25, 0.5, 0.25}));
  TEST_EQUAL(p.getColumn("MS:1000041").toIntList().size(), 3)
  TEST_REAL_SIMILAR(p.getColumn("UO:0000191").toDoubleList()[1], 0.5)
  TEST_EXCEPTION(Exception::ElementNotFound, p.getColumn("MS:1000040"))
}
END_SECTION

START_SECTION(bool Quality::hasMetric(const std::string& accession) const)
{
  MzQC::Quality q;
  TEST_FALSE(q.hasMetric("MS:4000059"))
  MzQC::QualityMetric m;
  m.accession = "MS:4000059";
  q.quality_metrics.push_back(m);
  TEST_TRUE(q.hasMetric("MS:4000059"))
  TEST_FALSE(q.hasMetric("QC:4000059")) // legacy and PSI-MS accessions are different terms
}
END_SECTION

START_SECTION(const QualityMetric& Quality::getMetric(const std::string& accession) const)
{
  MzQC::Quality q;
  q.metadata.label = "run_1";
  MzQC::QualityMetric m;
  m.accession = "MS:4000060";
  m.setValue(DataValue(139));
  q.quality_metrics.push_back(m);
  m.setValue(DataValue(140)); // a second metric with the same accession: the first one is returned
  q.quality_metrics.push_back(m);
  TEST_EQUAL(static_cast<int>(q.getMetric("MS:4000060").value), 139)
  TEST_EXCEPTION(Exception::ElementNotFound, q.getMetric("MS:4000059"))
}
END_SECTION

START_SECTION(bool operator==(const MzQC& rhs) const)
{
  MzQC a;
  MzQC b;
  TEST_TRUE(a == b)
  MzQC::Quality q;
  q.metadata.label = "run_1";
  MzQC::QualityMetric m;
  m.accession = "MS:4000059";
  m.name = "number of MS1 spectra";
  m.setValue(DataValue(5074));
  q.quality_metrics.push_back(m);
  a.run_qualities.push_back(q);
  TEST_FALSE(a == b)
  b.run_qualities.push_back(q);
  TEST_TRUE(a == b)
  b.run_qualities[0].quality_metrics[0].setValue(DataValue(5075));
  TEST_FALSE(a == b)
  b = a;
  MzQC::CVParameter unit;
  unit.accession = "UO:0000189";
  b.run_qualities[0].quality_metrics[0].units.push_back(unit);
  TEST_FALSE(a == b)

  // doubles compare exactly, NaN equals NaN
  MzQC::CVParameter x;
  x.setValue(DataValue(std::numeric_limits<double>::quiet_NaN()));
  TEST_TRUE(x == x)
  MzQC::CVParameter y;
  y.setValue(DataValue(DoubleList{1.0, std::numeric_limits<double>::quiet_NaN()}));
  TEST_TRUE(y == y)
  MzQC::CVParameter z = y;
  z.setValue(DataValue(DoubleList{1.0000001, std::numeric_limits<double>::quiet_NaN()}));
  TEST_FALSE(y == z)
  z.setValue(DataValue(IntList{1, 2}));
  TEST_FALSE(y == z)

  // DataValue units are compared, also for doubles
  MzQC::CVParameter u;
  u.setValue(DataValue(1.0));
  MzQC::CVParameter w = u;
  w.value.setUnit(1);
  w.value.setUnitType(DataValue::UNIT_ONTOLOGY);
  TEST_FALSE(u == w)
  w = u;
  TEST_TRUE(u == w)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
