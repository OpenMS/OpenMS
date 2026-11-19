// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/METADATA/MetaInfoInterface.h>
///////////////////////////

START_TEST(Example, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace std;
using namespace OpenMS;

MetaInfoInterface* test = nullptr;
MetaInfoInterface* nullPointer = nullptr;
START_SECTION((MetaInfoInterface()))
	test = new MetaInfoInterface;
  TEST_NOT_EQUAL(test, nullPointer)
END_SECTION


START_SECTION((~MetaInfoInterface()))
	delete test;
END_SECTION

MetaInfoInterface mi;

START_SECTION((static MetaInfoRegistry& metaRegistry()))
	MetaInfoInterface mi2;
	mi2.metaRegistry().registerName("testname","testdesc","testunit");
	TEST_EQUAL(mi2.metaRegistry().getIndex("testname"),1024);
	TEST_EQUAL(mi.metaRegistry().getIndex("testname"),1024);
END_SECTION

START_SECTION((void setMetaValue(const std::string& name, const DataValue& value)))
{
  // setting and getting a value is tested in the get method
  // names have to be ASCII (see MetaInfoRegistry::registerName())
  MetaInfoInterface ascii_only;
  TEST_EXCEPTION(Exception::InvalidValue, ascii_only.setMetaValue("gr\xC3\xB6\xC3\x9F" "e", 1))
  TEST_EQUAL(ascii_only.isMetaEmpty(), true)
}
END_SECTION

START_SECTION((void setMetaValue(UInt index, const DataValue& value)))
	NOT_TESTABLE //tested in the get method
END_SECTION

START_SECTION((const DataValue& getMetaValue(UInt index, const DataValue& default_value = DataValue::EMPTY) const))
{
	mi.setMetaValue(1024,std::string("testtesttest"));
	TEST_STRING_EQUAL(mi.getMetaValue(1024), "testtesttest");
	TEST_EQUAL(mi.getMetaValue(1025) == DataValue::EMPTY, true);
	TEST_EQUAL(mi.getMetaValue(1025, 10) == DataValue(10), true);
}
END_SECTION

START_SECTION((const DataValue& getMetaValue(const std::string& name, const DataValue& default_value = DataValue::EMPTY) const))
{
	mi.setMetaValue("testname",std::string("testtesttest2"));
	TEST_STRING_EQUAL(mi.getMetaValue("testname"), "testtesttest2");
	TEST_EQUAL(mi.getMetaValue("notdefined") == DataValue::EMPTY, true);
	TEST_EQUAL(mi.getMetaValue("notdefined", 10) == DataValue(10), true);
}
END_SECTION

mi.setMetaValue("cluster_id", 4711.12f);
mi.setMetaValue(2, 4712.12f);

START_SECTION((bool isMetaEmpty() const))
	MetaInfoInterface tmp;
	TEST_EQUAL(tmp.isMetaEmpty(),true)
	tmp.setMetaValue(1024,std::string("testtesttest"));
	TEST_EQUAL(tmp.isMetaEmpty(),false)
END_SECTION

TOLERANCE_ABSOLUTE(0.001)

// Copy Constructor
START_SECTION((MetaInfoInterface(const MetaInfoInterface& rhs)))
{
	//test if copy worked
	MetaInfoInterface mi3(mi);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")),double(mi3.getMetaValue("cluster_id")))
	//test if a deep copy was done
	mi3.setMetaValue("cluster_id",11.9);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")),4712.12)
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")),11.9)
}
END_SECTION

/// Move constructor
START_SECTION(( MetaInfoInterface(MetaInfoInterface&&) noexcept ))
{
  // Ensure that MetaInfoInterface has a no-except move constructor (otherwise
  // std::vector is inefficient and will copy instead of move).
  TEST_EQUAL(noexcept(MetaInfoInterface(std::declval<MetaInfoInterface&&>())), true)

	MetaInfoInterface example(mi);
	MetaInfoInterface mi3(std::move(example));

	// test if move worked
	TEST_EQUAL(mi3.metaValueExists("cluster_id"), true);
	TEST_EQUAL(example.metaValueExists("cluster_id"), false);
	TEST_EQUAL(example.isMetaEmpty(), true);

	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")), double(mi3.getMetaValue("cluster_id")))
	// test if a deep copy was done
	mi3.setMetaValue("cluster_id", 11.9);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")), 4712.12)
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), 11.9)

}
END_SECTION

START_SECTION((MetaInfoInterface& operator=(const MetaInfoInterface& rhs)))
{
	//test if copy worked
	MetaInfoInterface mi3,mi4;
	mi3 = mi;
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")),double(mi.getMetaValue("cluster_id")))
	//test if a deep copy was done
	mi3.setMetaValue("cluster_id",11.9);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")),4712.12)
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")),11.9)
	//test what happens when left side is not empty
	mi3 = mi;
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")),double(mi.getMetaValue("cluster_id")))
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), 4712.12)
	//test if a deep copy was done
	mi3.setMetaValue("cluster_id",11.9);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")),double(mi.getMetaValue("cluster_id")))
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")),4712.12)
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")),11.9)
	//test what happens when source is empty
	mi3 = mi4;
	TEST_EQUAL(mi3.isMetaEmpty(),true)
}
END_SECTION

START_SECTION((MetaInfoInterface& operator=(MetaInfoInterface&& rhs)))
{
  // Ensure that MetaInfoInterface has a no-except move assignment operator.
  TEST_EQUAL(noexcept(declval<MetaInfoInterface&>() = declval<MetaInfoInterface &&>()), true)

	MetaInfoInterface mi3, mi4;
	MetaInfoInterface example(mi);

	mi3 = std::move(example);

	// test if move worked
	TEST_EQUAL(mi3.metaValueExists("cluster_id"), true);
	TEST_EQUAL(example.metaValueExists("cluster_id"), false);
	TEST_EQUAL(example.isMetaEmpty(), true);

	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), double(mi.getMetaValue("cluster_id")))
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), 4712.12)
	// test if a deep copy was done
	mi3.setMetaValue("cluster_id", 11.9);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")), 4712.12)
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), 11.9)

	// test what happens when left side is not empty
	example = mi;
	mi3 = std::move(example);
	TEST_EQUAL(mi3.metaValueExists("cluster_id"), true);
	TEST_EQUAL(example.metaValueExists("cluster_id"), false);
	TEST_EQUAL(example.isMetaEmpty(), true);

	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), double(mi.getMetaValue("cluster_id")))
	// test if a deep copy was done
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), 4712.12)
	mi3.setMetaValue("cluster_id", 11.9);
	TEST_REAL_SIMILAR(double(mi.getMetaValue("cluster_id")), double(mi.getMetaValue("cluster_id")))
	TEST_REAL_SIMILAR(double(mi3.getMetaValue("cluster_id")), 11.9)

	// test what happens when source is empty
	mi3 = std::move(example);
	TEST_EQUAL(mi3.isMetaEmpty(), true)
	TEST_EQUAL(example.isMetaEmpty(), true)
}
END_SECTION

START_SECTION((void getKeys(std::vector<std::string>& keys) const))
	vector<std::string> tmp,tmp2;
	tmp.push_back("cluster_id");
	tmp.push_back("testname");
	mi.getKeys(tmp2);
	TEST_EQUAL(tmp2.size(),tmp.size())
	TEST_EQUAL(tmp2[0],tmp[0])
	TEST_EQUAL(tmp2[1],tmp[1])

	MetaInfoInterface mi2(mi);
	mi2.getKeys(tmp2);
	TEST_EQUAL(tmp2.size(),tmp.size())
	TEST_EQUAL(tmp2[0],tmp[0])
	TEST_EQUAL(tmp2[1],tmp[1])

	mi2.metaRegistry().registerName("a","test");
	mi2.metaRegistry().registerName("d","test");
	mi2.metaRegistry().registerName("x","test");
	mi2.setMetaValue("a",1);
	mi2.setMetaValue("d",1);
	mi2.setMetaValue("x",1);
	mi2.getKeys(tmp2);
	tmp.clear();
	tmp.push_back("cluster_id");
	tmp.push_back("testname");
	tmp.push_back("a");
	tmp.push_back("d");
	tmp.push_back("x");

	TEST_EQUAL(tmp2.size(),tmp.size())
	TEST_EQUAL(tmp2[0],tmp[0])
	TEST_EQUAL(tmp2[1],tmp[1])
	TEST_EQUAL(tmp2[2],tmp[2])
	TEST_EQUAL(tmp2[3],tmp[3])
	TEST_EQUAL(tmp2[4],tmp[4])
END_SECTION

START_SECTION((void getKeys(std::vector< UInt > &keys) const))
	MetaInfoInterface mi;
	mi.setMetaValue("label",std::string("tag"));
	mi.setMetaValue("icon",std::string("kreis"));
	vector<UInt> vec;
	mi.getKeys(vec);
	TEST_EQUAL(vec.size(),2)
	TEST_EQUAL(vec[0],3)
	TEST_EQUAL(vec[1],4)

	mi.metaRegistry().registerName("a","test");
	mi.metaRegistry().registerName("d","test");
	mi.metaRegistry().registerName("x","test");
	mi.setMetaValue("a",1);
	mi.setMetaValue("d",1);
	mi.setMetaValue("x",1);
	mi.getKeys(vec);

	TEST_EQUAL(vec.size(),5)
	TEST_EQUAL(vec[0],3)
	TEST_EQUAL(vec[1],4)
	TEST_EQUAL(vec[2],1025)
	TEST_EQUAL(vec[3],1026)
	TEST_EQUAL(vec[4],1027)
END_SECTION

START_SECTION((bool metaValueExists(const std::string& name) const))
	MetaInfoInterface mi4;
	TEST_EQUAL(mi4.metaValueExists("cluster_id"),false)
	mi4.setMetaValue("cluster_id",4712.1234);
	TEST_EQUAL(mi4.metaValueExists("cluster_id"),true)
END_SECTION

START_SECTION((bool metaValueExists(UInt index) const))
	MetaInfoInterface mi4;
	TEST_EQUAL(mi4.metaValueExists(2),false)
	mi4.setMetaValue("cluster_id",4712.1234);
	TEST_EQUAL(mi4.metaValueExists(2),true)
END_SECTION

START_SECTION(([EXTRA] void getKeys(std::vector<std::string>& keys) const))
	std::vector<std::string> keys;
	mi.getKeys(keys);
	TEST_EQUAL(keys.size(),2)
	TEST_EQUAL(keys[0],"cluster_id")
	TEST_EQUAL(keys[1],"testname")
END_SECTION

START_SECTION((void clearMetaInfo()))
	MetaInfoInterface i;
	TEST_EQUAL(i.isMetaEmpty(),true)
	i.setMetaValue("label",std::string("test"));
	TEST_EQUAL(i.isMetaEmpty(),false)
	i.clearMetaInfo();
	TEST_EQUAL(i.isMetaEmpty(),true)
END_SECTION

START_SECTION((bool operator== (const MetaInfoInterface& rhs) const))
	MetaInfoInterface i,i2;
	TEST_EQUAL(i==i2,true)
	TEST_EQUAL(i2==i,true)
	i.setMetaValue("label",std::string("test"));
	TEST_EQUAL(i==i2,false)
	TEST_EQUAL(i2==i,false)
	i2.setMetaValue("label",std::string("test"));
	TEST_EQUAL(i==i2,true)
	TEST_EQUAL(i2==i,true)
END_SECTION

START_SECTION((bool operator!= (const MetaInfoInterface& rhs) const))
	MetaInfoInterface i,i2;
	TEST_EQUAL(i!=i2,false)
	TEST_EQUAL(i2!=i,false)
	i.setMetaValue("label",std::string("test"));
	TEST_EQUAL(i!=i2,true)
	TEST_EQUAL(i2!=i,true)
	i2.setMetaValue("label",std::string("test"));
	TEST_EQUAL(i!=i2,false)
	TEST_EQUAL(i2!=i,false)
END_SECTION

START_SECTION((void removeMetaValue(UInt index)))
	MetaInfoInterface i,i2;

	i.setMetaValue(1,std::string("bla"));
	TEST_EQUAL(i==i2,false)
	i.removeMetaValue(1);
	TEST_EQUAL(i==i2,true)

	//try if removing a non-existing value works as well
	i.removeMetaValue(1234);
END_SECTION

START_SECTION((void removeMetaValue(const std::string& name)))
	MetaInfoInterface i,i2;

	i.setMetaValue("label",std::string("bla"));
	TEST_EQUAL(i==i2,false)
	i.removeMetaValue("label");
	TEST_EQUAL(i==i2,true)

	//try if removing a non-existing value works as well
	i.removeMetaValue("icon");
END_SECTION

START_SECTION((void addMetaValues(const MetaInfoInterface& from)))
  MetaInfoInterface m_new, m_base;

  m_base.setMetaValue("label",std::string("old"));
  m_base.setMetaValue("exists_no_overwrite", 5.2);
  
  m_new.setMetaValue("label",std::string("new")); // will be overwritten
  m_new.setMetaValue("icon", 4.3);            // will be added
  
  m_base.addMetaValues(m_new);

  TEST_EQUAL(m_base.getMetaValue("label"),std::string("new"));
  TEST_EQUAL(m_base.getMetaValue("icon"), 4.3);
  TEST_EQUAL(m_base.getMetaValue("exists_no_overwrite"), 5.2);

END_SECTION

START_SECTION((void swap(MetaInfoInterface&& rhs)))
{
  MetaInfoInterface mi1, mi2;
  mi1.setMetaValue("a", 1);
  mi2.setMetaValue("b", 2);
  mi1.swap(mi2);
  TEST_EQUAL(mi1.metaValueExists("a"), false);
  TEST_EQUAL(mi2.metaValueExists("b"), false);
  TEST_EQUAL(mi1.getMetaValue("b"), 2);
  TEST_EQUAL(mi2.getMetaValue("a"), 1);
}
END_SECTION

START_SECTION((MetaInfoConstIterator metaBegin() const))
{
	// Test with empty meta info (null meta_)
	MetaInfoInterface mi_empty;
	TEST_EQUAL(mi_empty.metaBegin() == mi_empty.metaEnd(), true)

	// Test with non-empty meta info
	MetaInfoInterface mi_filled;
	mi_filled.setMetaValue("test_key", 42);
	TEST_EQUAL(mi_filled.metaBegin() != mi_filled.metaEnd(), true)
	TEST_EQUAL(mi_filled.metaBegin()->second, DataValue(42))
}
END_SECTION

START_SECTION((MetaInfoConstIterator metaEnd() const))
	NOT_TESTABLE // tested with metaBegin()
END_SECTION

START_SECTION((Size metaSize() const))
{
	// Test with null meta_
	MetaInfoInterface mi_empty;
	TEST_EQUAL(mi_empty.metaSize(), 0)

	// Test with non-null meta_
	MetaInfoInterface mi_filled;
	mi_filled.setMetaValue("key1", 1);
	TEST_EQUAL(mi_filled.metaSize(), 1)
	mi_filled.setMetaValue("key2", 2);
	TEST_EQUAL(mi_filled.metaSize(), 2)
	mi_filled.removeMetaValue("key1");
	TEST_EQUAL(mi_filled.metaSize(), 1)
	mi_filled.clearMetaInfo();
	TEST_EQUAL(mi_filled.metaSize(), 0)
}
END_SECTION

START_SECTION([EXTRA] Range-based for loop iteration via iterators)
{
	MetaInfoInterface mi_iter;
	mi_iter.setMetaValue("a", 1);
	mi_iter.setMetaValue("b", 2);
	mi_iter.setMetaValue("c", 3);

	int count = 0;
	for (auto it = mi_iter.metaBegin(); it != mi_iter.metaEnd(); ++it)
	{
		++count;
		TEST_EQUAL(it->second.valueType() == DataValue::INT_VALUE, true)
	}
	TEST_EQUAL(count, 3)
}
END_SECTION

START_SECTION([EXTRA] addMetaValues with empty source)
{
	MetaInfoInterface m_base, m_empty;
	m_base.setMetaValue("key", 1);

	// Adding empty to non-empty should not change anything
	m_base.addMetaValues(m_empty);
	TEST_EQUAL(m_base.metaSize(), 1)
	TEST_EQUAL(m_base.getMetaValue("key"), DataValue(1))

	// Adding non-empty to empty
	MetaInfoInterface m_new;
	m_new.addMetaValues(m_base);
	TEST_EQUAL(m_new.metaSize(), 1)
	TEST_EQUAL(m_new.getMetaValue("key"), DataValue(1))
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
