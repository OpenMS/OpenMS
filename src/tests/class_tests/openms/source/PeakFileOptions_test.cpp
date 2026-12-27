// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
///////////////////////////

using namespace OpenMS;
using namespace std;

template<class T>
ostream& operator<<(ostream& os, const vector<T>& vec)
{
	if (vec.empty())
	{
		os << "()";
		return os;
	}

	os << "(";
	typename vector<T>::const_iterator i = vec.begin();
	while (true)
	{
		os << *i++;
		if (i == vec.end())
			break;
		os << ",";
	}
	os << ")";
	return os;
}

DRange<1> makeRange(double a, double b)
{
	DPosition<1> pa(a), pb(b);
	return DRange<1>(pa, pb);
}

START_TEST(PeakFileOptions, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

PeakFileOptions* ptr = nullptr;
PeakFileOptions* nullPointer = nullptr;
START_SECTION((PeakFileOptions()))
	ptr = new PeakFileOptions();
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((~PeakFileOptions()))
	delete ptr;
END_SECTION

START_SECTION((void setCompression(bool compress)))
	PeakFileOptions tmp;
	tmp.setCompression(true);
	TEST_EQUAL(tmp.getCompression(), true);
END_SECTION

START_SECTION((bool getCompression() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getCompression(), false);
END_SECTION

START_SECTION((void setZstdCompression(bool zstd)))
	PeakFileOptions tmp;
	tmp.setZstdCompression(true);
	TEST_TRUE(tmp.getZstdCompression());
	tmp.setZstdCompression(false);
	TEST_FALSE(tmp.getZstdCompression());
END_SECTION

START_SECTION((bool getZstdCompression() const))
	PeakFileOptions tmp;
	TEST_FALSE(tmp.getZstdCompression());
END_SECTION

START_SECTION((void setMetadataOnly(bool only)))
	PeakFileOptions tmp;
	tmp.setMetadataOnly(true);
	TEST_EQUAL(tmp.getMetadataOnly(), true);
END_SECTION

START_SECTION((bool getMetadataOnly() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getMetadataOnly(), false);
END_SECTION

START_SECTION((void setWriteSupplementalData(bool write)))
	PeakFileOptions tmp;
	tmp.setWriteSupplementalData(false);
	TEST_EQUAL(tmp.getWriteSupplementalData(), false);
END_SECTION

START_SECTION((bool getWriteSupplementalData() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getWriteSupplementalData(), true);
END_SECTION

START_SECTION((void setRTRange(const DRange<1>& range)))
	PeakFileOptions tmp;
	tmp.setRTRange(makeRange(2, 4));
	TEST_EQUAL(tmp.hasRTRange(), true);
	TEST_EQUAL(tmp.getRTRange(), makeRange(2, 4));
END_SECTION

START_SECTION((bool hasRTRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasRTRange(), false);
END_SECTION

START_SECTION((const DRange<1>& getRTRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getRTRange(), DRange<1>());
END_SECTION

START_SECTION((void setMZRange(const DRange<1>& range)))
	PeakFileOptions tmp;
	tmp.setMZRange(makeRange(3, 5));
	TEST_EQUAL(tmp.hasMZRange(), true);
	TEST_EQUAL(tmp.getMZRange(), makeRange(3, 5));
END_SECTION

START_SECTION((bool hasMZRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasMZRange(), false);
END_SECTION

START_SECTION((const DRange<1>& getMZRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getMZRange(), DRange<1>());
END_SECTION

START_SECTION((void setIntensityRange(const DRange<1>& range)))
	PeakFileOptions tmp;
	tmp.setIntensityRange(makeRange(3, 5));
	TEST_EQUAL(tmp.hasIntensityRange(), true);
	TEST_EQUAL(tmp.getIntensityRange(), makeRange(3, 5));
END_SECTION

START_SECTION((bool hasIntensityRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasIntensityRange(), false);
END_SECTION

START_SECTION((const DRange<1>& getIntensityRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getIntensityRange(), DRange<1>());
END_SECTION

START_SECTION((void setPrecursorMZRange(const DRange<1>& range)))
	PeakFileOptions tmp;
	tmp.setPrecursorMZRange(makeRange(400, 1200));
	TEST_EQUAL(tmp.hasPrecursorMZRange(), true);
	TEST_EQUAL(tmp.getPrecursorMZRange(), makeRange(400, 1200));
END_SECTION

START_SECTION((void clearPrecursorMZRange()))
	PeakFileOptions tmp;
	tmp.setPrecursorMZRange(makeRange(400, 1200));
	TEST_EQUAL(tmp.hasPrecursorMZRange(), true);
	tmp.clearPrecursorMZRange();
	TEST_EQUAL(tmp.hasPrecursorMZRange(), false);
	TEST_EQUAL(tmp.getPrecursorMZRange(), DRange<1>());
	TEST_FALSE(tmp.hasFilters())
END_SECTION

START_SECTION((bool hasPrecursorMZRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasPrecursorMZRange(), false);
END_SECTION

START_SECTION((const DRange<1>& getPrecursorMZRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getPrecursorMZRange(), DRange<1>());
END_SECTION

START_SECTION((void setIMRange(const DRange<1>& range)))
	PeakFileOptions tmp;
	tmp.setIMRange(makeRange(0.8, 1.2));
	TEST_EQUAL(tmp.hasIMRange(), true);
	TEST_EQUAL(tmp.getIMRange(), makeRange(0.8, 1.2));
END_SECTION

START_SECTION((bool hasIMRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasIMRange(), false);
END_SECTION

START_SECTION((const DRange<1>& getIMRange() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getIMRange(), DRange<1>());
END_SECTION

START_SECTION((void setMSLevels(const vector<Int>& levels)))
	PeakFileOptions tmp;
	vector<Int> levels;
	levels.push_back(1);
	levels.push_back(3);
	levels.push_back(5);
	tmp.setMSLevels(levels);
	TEST_EQUAL(tmp.hasMSLevels(), true);
	TEST_EQUAL(tmp.getMSLevels()==levels,true);
END_SECTION

START_SECTION((void setSkipPeaksMSLevels(const std::vector<Int>& levels)))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasSkipPeaksMSLevels(), false)
	TEST_EQUAL(tmp.getSkipPeaksMSLevels().empty(), true)
	TEST_EQUAL(tmp.containsSkipPeaksMSLevel(1), false)
	tmp.setSkipPeaksMSLevels({1, 3});
	TEST_EQUAL(tmp.hasSkipPeaksMSLevels(), true)
	TEST_EQUAL(tmp.getSkipPeaksMSLevels() == std::vector<Int>({1, 3}), true)
	TEST_EQUAL(tmp.containsSkipPeaksMSLevel(1), true)
	TEST_EQUAL(tmp.containsSkipPeaksMSLevel(2), false)
	TEST_EQUAL(tmp.containsSkipPeaksMSLevel(3), true)
	// independent of the spectra selected by MS level, and not a filter of spectra
	TEST_EQUAL(tmp.hasMSLevels(), false)
	TEST_EQUAL(tmp.hasFilters(), false)
	PeakFileOptions copy(tmp);
	TEST_EQUAL(copy.getSkipPeaksMSLevels() == tmp.getSkipPeaksMSLevels(), true)
	tmp.setSkipPeaksMSLevels({});
	TEST_EQUAL(tmp.hasSkipPeaksMSLevels(), false)
END_SECTION

START_SECTION((bool hasSkipPeaksMSLevels() const))
	NOT_TESTABLE // tested above
END_SECTION

START_SECTION((bool containsSkipPeaksMSLevel(int level) const))
	NOT_TESTABLE // tested above
END_SECTION

START_SECTION((const std::vector<Int>& getSkipPeaksMSLevels() const))
	NOT_TESTABLE // tested above
END_SECTION

START_SECTION((void addMSLevel(int level)))
	PeakFileOptions tmp;
	tmp.addMSLevel(1);
	tmp.addMSLevel(3);
	tmp.addMSLevel(5);
	TEST_EQUAL(tmp.hasMSLevels(), true);
	TEST_EQUAL(tmp.getMSLevels().size(), 3);
	vector<Int> levels;
	levels.push_back(1);
	levels.push_back(3);
	levels.push_back(5);
	TEST_EQUAL(tmp.getMSLevels()==levels,true);
END_SECTION

START_SECTION((void clearMSLevels()))
	PeakFileOptions tmp;
	vector<Int> levels;
	levels.push_back(1);
	levels.push_back(3);
	levels.push_back(5);
	tmp.setMSLevels(levels);
	TEST_EQUAL(tmp.getMSLevels()==levels,true);

	// now clear the ms levels
	tmp.clearMSLevels();
	TEST_EQUAL(tmp.hasMSLevels(), false);
	TEST_EQUAL(tmp.getMSLevels().empty(),true);
END_SECTION

START_SECTION((bool hasMSLevels() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.hasMSLevels(), false);
END_SECTION

START_SECTION((bool containsMSLevel(int level) const))
	PeakFileOptions tmp;
	vector<Int> levels;
	levels.push_back(1);
	levels.push_back(3);
	levels.push_back(5);
	tmp.setMSLevels(levels);
	TEST_EQUAL(tmp.containsMSLevel(3), true);
	TEST_EQUAL(tmp.containsMSLevel(2), false);
END_SECTION

START_SECTION((const vector<Int>& getMSLevels() const))
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getMSLevels().empty(),true);
END_SECTION

START_SECTION(Size getMaxDataPoolSize() const)
{
	PeakFileOptions tmp;
	TEST_EQUAL(tmp.getMaxDataPoolSize()!=0,true);
}
END_SECTION

START_SECTION(void setMaxDataPoolSize(Size size))
{
	PeakFileOptions tmp;
	tmp.setMaxDataPoolSize(250);
	TEST_EQUAL(tmp.getMaxDataPoolSize()==250,true);
}
END_SECTION

START_SECTION((skipChromatograms))
{
  PeakFileOptions opts;
  TEST_FALSE(opts.getSkipChromatograms())
  opts.setSkipChromatograms(true);
  TEST_TRUE(opts.getSkipChromatograms())
}
END_SECTION

START_SECTION((void setSampledNoise(SampledNoise sampled_noise)))
{
  PeakFileOptions opts;
  TEST_EQUAL(opts.getSampledNoise() == PeakFileOptions::SampledNoise::FORMAT_DEFAULT, true)
  opts.setSampledNoise(PeakFileOptions::SampledNoise::SKIP);
  TEST_EQUAL(opts.getSampledNoise() == PeakFileOptions::SampledNoise::SKIP, true)
  PeakFileOptions copy(opts);
  TEST_EQUAL(copy.getSampledNoise() == PeakFileOptions::SampledNoise::SKIP, true)
  opts.setSampledNoise(PeakFileOptions::SampledNoise::LOAD);
  TEST_EQUAL(opts.getSampledNoise() == PeakFileOptions::SampledNoise::LOAD, true)
  TEST_FALSE(opts.hasFilters())
}
END_SECTION

START_SECTION((SampledNoise getSampledNoise() const))
{
  NOT_TESTABLE // tested above
}
END_SECTION

START_SECTION((hasFilters))
{
  PeakFileOptions opts;
  TEST_FALSE(opts.hasFilters())
  
  // test RT range
  opts.setRTRange(makeRange(10, 100));
  TEST_TRUE(opts.hasFilters())
  
  // reset and test MS levels
  PeakFileOptions opts2;
  opts2.addMSLevel(2);
  TEST_TRUE(opts2.hasFilters())
  
  // reset and test precursor m/z range
  PeakFileOptions opts3;
  opts3.setPrecursorMZRange(makeRange(400, 1200));
  TEST_TRUE(opts3.hasFilters())

  // the ion mobility range is applied by FileHandler, not by the readers that hasFilters() is for
  PeakFileOptions opts4;
  opts4.setIMRange(makeRange(0.8, 1.2));
  TEST_FALSE(opts4.hasFilters())
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
