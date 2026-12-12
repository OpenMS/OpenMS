// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Marc Sturm, Tom Waschischeck $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/test_config.h>

#include <limits>

///////////////////////////

#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/Peak2D.h>
#include <OpenMS/METADATA/DataProcessing.h>

///////////////////////////

using namespace OpenMS;
using namespace std;


MSExperiment createPeakMapWithRTs(std::vector<double> RTs)
{
  MSExperiment map;
  MSSpectrum s;
  for (auto rt : RTs)
  {
    s.setRT(rt);
    map.addSpectrum(s);
  }
  return map;
}

MSExperiment setMSLevel(MSExperiment exp, std::vector<int> ms_levels)
{
  for (size_t i = 0; i < ms_levels.size(); ++i)
  {
    exp[i].setMSLevel(ms_levels[i]);
  }
  return exp;
}

START_TEST(MSExperiment, "$Id$");

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////



PeakMap* ptr = nullptr;
PeakMap* nullPointer = nullptr;
START_SECTION((MSExperiment()))
{
  ptr = new PeakMap;
  TEST_NOT_EQUAL(ptr, nullPointer);
}
END_SECTION

START_SECTION(([EXTRA]~MSExperiment()))
{
  delete ptr;
}
END_SECTION

/////////////////////////////////////////////////////////////
// Copy constructor, move constructor, assignment operator, move assignment operator, equality

START_SECTION((MSExperiment(const MSExperiment& source)))
{
  PeakMap tmp;
  tmp.getContacts().resize(1);
  tmp.getContacts()[0].setFirstName("Name");
  tmp.resize(1);

  PeakMap tmp2(tmp);
  TEST_EQUAL(tmp2.getContacts().size(),1);
  TEST_EQUAL(tmp2.getContacts()[0].getFirstName(),"Name");
  TEST_EQUAL(tmp2.size(),1);
}
END_SECTION

START_SECTION((MSExperiment(const MSExperiment&& source)))
{
  // Ensure that MSExperiment has a no-except move constructor (otherwise
  // std::vector is inefficient and will copy instead of move).
  // TODO: wont work for MSVS (yet)
#ifndef OPENMS_COMPILER_MSVC
  TEST_EQUAL(noexcept(MSExperiment(std::declval<MSExperiment&&>())), true)
#endif
  PeakMap tmp;
  tmp.getContacts().resize(1);
  tmp.getContacts()[0].setFirstName("Name");
  tmp.resize(1);

  //copy tmp so we can move one of them
  PeakMap orig = tmp;
  PeakMap tmp2(std::move(tmp));

  TEST_EQUAL(tmp2.getContacts().size(),1);
  TEST_EQUAL(tmp2.getContacts()[0].getFirstName(),"Name");
  TEST_EQUAL(tmp2.size(),1);

  // test move
  TEST_EQUAL(tmp.size(),0);
}
END_SECTION

START_SECTION((MSExperiment& operator= (const MSExperiment& source)))
{
  PeakMap tmp;
  tmp.getContacts().resize(1);
  tmp.getContacts()[0].setFirstName("Name");
  tmp.resize(1);
  Peak1D p;
  p.setMZ(5.0);
  tmp[0].push_back(p);
  p.setMZ(10.0);
  tmp[0].push_back(p);
  tmp.updateRanges();

  PeakMap tmp2;
  tmp2 = tmp;
  TEST_EQUAL(tmp2.getContacts().size(),1);
  TEST_EQUAL(tmp2.getContacts()[0].getFirstName(),"Name");
  TEST_EQUAL(tmp2.size(),1);
  TEST_REAL_SIMILAR(tmp2.getMinMZ(),5.0);
  TEST_REAL_SIMILAR(tmp2.getMaxMZ(),10.0);

  tmp2 = PeakMap();
  TEST_EQUAL(tmp2.getContacts().size(),0);
  TEST_EQUAL(tmp2.size(),0);
}
END_SECTION

START_SECTION((MSExperiment& operator= (const MSExperiment&& source)))
{
  PeakMap tmp;
  tmp.getContacts().resize(1);
  tmp.getContacts()[0].setFirstName("Name");
  tmp.resize(1);
  Peak1D p;
  p.setMZ(5.0);
  tmp[0].push_back(p);
  p.setMZ(10.0);
  tmp[0].push_back(p);
  tmp.updateRanges();

  //copy tmp so we can move one of them
  PeakMap orig = tmp;
  PeakMap tmp2 = std::move(tmp);

  TEST_EQUAL(tmp2, orig); // should be equal to the original

  TEST_EQUAL(tmp2.getContacts().size(),1);
  TEST_EQUAL(tmp2.getContacts()[0].getFirstName(),"Name");
  TEST_EQUAL(tmp2.size(),1);
  TEST_REAL_SIMILAR(tmp2.getMinMZ(),5.0);
  TEST_REAL_SIMILAR(tmp2.getMaxMZ(),10.0);

  // test move
  TEST_EQUAL(tmp.size(),0);

  tmp2 = PeakMap(); // use rvalue assignment
  TEST_EQUAL(tmp2.getContacts().size(),0);
  TEST_EQUAL(tmp2.size(),0);
}
END_SECTION

START_SECTION((bool operator== (const MSExperiment& rhs) const))
{
  PeakMap edit,empty;

  TEST_TRUE(edit == empty);

  edit.getContacts().resize(1);
  TEST_EQUAL(edit==empty, false);

  edit = empty;
  edit.resize(1);
  TEST_EQUAL(edit==empty, false);
}
END_SECTION

START_SECTION((bool operator!= (const MSExperiment& rhs) const))
{
  PeakMap edit,empty;

  TEST_EQUAL(edit!=empty, false);

  edit.getContacts().resize(1);
  TEST_FALSE(edit == empty);

  edit = empty;
  edit.resize(1);
  TEST_FALSE(edit == empty);
}
END_SECTION

START_SECTION((template<class Container> void get2DData(Container& cont) const))
{
  PeakMap exp;
  PeakMap::SpectrumType spec;
  PeakMap::PeakType peak;

  // first spectrum (MS)
  spec.setRT(11.1);
  spec.setMSLevel(1);
  peak.getPosition()[0] = 5;
  peak.setIntensity(47.11f);
  spec.push_back(peak);
  peak.getPosition()[0] = 10;
  peak.setIntensity(48.11f);
  spec.push_back(peak);
  peak.getPosition()[0] = 15;
  spec.push_back(peak);
  exp.addSpectrum(spec);

  // second spectrum (MS/MS)
  spec.clear(true);
  spec.setRT(11.5);
  spec.setMSLevel(2);
  peak.getPosition()[0] = 6;
  spec.push_back(peak);
  peak.getPosition()[0] = 11;
  spec.push_back(peak);
  exp.addSpectrum(spec);

  // third spectrum (MS)
  spec.clear(true);
  spec.setRT(12.2);
  spec.setMSLevel(1);
  peak.getPosition()[0] = 20;
  spec.push_back(peak);
  peak.getPosition()[0] = 25;
  spec.push_back(peak);
  exp.addSpectrum(spec);

  // forth spectrum (MS/MS)
  spec.clear(true);
  spec.setRT(12.5);
  spec.setMSLevel(2);
  peak.getPosition()[0] = 21;
  spec.push_back(peak);
  peak.getPosition()[0] = 26;
  spec.push_back(peak);
  peak.getPosition()[0] = 31;
  spec.push_back(peak);
  exp.addSpectrum(spec);

  //Convert
  std::vector<Peak2D> a;
  exp.get2DData(a);

  //Tests
  TEST_EQUAL(a.size(),5);
  TEST_REAL_SIMILAR(a[0].getRT(),11.1);
  TEST_REAL_SIMILAR(a[0].getMZ(),5);
  TEST_REAL_SIMILAR(a[0].getIntensity(),47.11);
  TEST_REAL_SIMILAR(a[1].getRT(),11.1);
  TEST_REAL_SIMILAR(a[1].getMZ(),10);
  TEST_REAL_SIMILAR(a[1].getIntensity(),48.11);
  TEST_REAL_SIMILAR(a[2].getRT(),11.1);
  TEST_REAL_SIMILAR(a[2].getMZ(),15);
  TEST_REAL_SIMILAR(a[3].getRT(),12.2);
  TEST_REAL_SIMILAR(a[3].getMZ(),20);
  TEST_REAL_SIMILAR(a[4].getRT(),12.2);
  TEST_REAL_SIMILAR(a[4].getMZ(),25);

  //Convert
  std::vector<Peak2D> list;
  exp.get2DData(list);

  //Tests
  TEST_EQUAL(list.size(),5);
  std::vector<Peak2D>::const_iterator it = list.begin();
  TEST_REAL_SIMILAR(it->getRT(),11.1);
  TEST_REAL_SIMILAR(it->getMZ(),5);
  TEST_REAL_SIMILAR(it->getIntensity(),47.11);
  ++it;
  TEST_REAL_SIMILAR(it->getRT(),11.1);
  TEST_REAL_SIMILAR(it->getMZ(),10);
  TEST_REAL_SIMILAR(it->getIntensity(),48.11);
  ++it;
  TEST_REAL_SIMILAR(it->getRT(),11.1);
  TEST_REAL_SIMILAR(it->getMZ(),15);
  ++it;
  TEST_REAL_SIMILAR(it->getRT(),12.2);
  TEST_REAL_SIMILAR(it->getMZ(),20);
  ++it;
  TEST_REAL_SIMILAR(it->getRT(),12.2);
  TEST_REAL_SIMILAR(it->getMZ(),25);
}
END_SECTION

START_SECTION((template <class Container> void set2DData(const Container& cont, const StringList& store_metadata_names = StringList())))
{
  NOT_TESTABLE // tested below
}
END_SECTION

START_SECTION((template <bool add_mass_traces, class Container> void set2DData(const Container& cont, const StringList& store_metadata_names = StringList())))
{
  PeakMap exp;

  // create sample data
  std::vector<Peak2D> input;

  Peak2D p1(Peak2D::PositionType(2.0, 3.0), 1.0);
  input.push_back(p1);

  Peak2D p2(Peak2D::PositionType(5.0, 6.0), 4.0);
  input.push_back(p2);

  Peak2D p3(Peak2D::PositionType(8.5, 9.5), 7.5);
  input.push_back(p3);

  exp.set2DData(input);

  // retrieve data again and check for changes
  std::vector<Peak2D> output;

  exp.get2DData(output);
  TEST_EQUAL(output==input,true);

  //////////////////////////////////////////////////////////////////////////
  // test if meta values are added as floatDataArrays in MSSpectra
  std::vector<RichPeak2D> inputr;

  RichPeak2D pr1(RichPeak2D::PositionType(2.0, 3.0), 1.0);
  pr1.setMetaValue("meta1", 111.1);
  inputr.push_back(pr1);
  RichPeak2D pr2(RichPeak2D::PositionType(5.0, 6.0), 4.0);
  inputr.push_back(pr2);
  RichPeak2D pr3(RichPeak2D::PositionType(8.5, 9.5), 7.5);
  pr3.setMetaValue("meta3", 333.3);
  inputr.push_back(pr3);

  // create float data arrays for these two meta values (missing values in data will be set to NaN)
  exp.set2DData(inputr, ListUtils::create<std::string>("meta1,meta3"));
  TEST_EQUAL(exp.getNrSpectra(), 3);
  // retrieve data again and check for changes
  std::vector<Peak2D> outputr;
  exp.get2DData(outputr);
  TEST_TRUE(outputr == input); // we compare to non-meta output, since floatdata is not converted back to metavalues
  // check for meta data
  TEST_EQUAL(exp[0].getFloatDataArrays().size(), 2);
  TEST_EQUAL(exp[0].getFloatDataArrays()[0][0], 111.1);
  TEST_EQUAL(exp[1].getFloatDataArrays().size(), 2); // present but all NaN
  TEST_EQUAL(exp[2].getFloatDataArrays().size(), 2);
  TEST_EQUAL(exp[2].getFloatDataArrays()[1][0], 333.3);

  ///////////////////////////////////////
  // test adding of mass traces
  FeatureMap fm, fm2, fm_out;
  Feature f1;
  f1.setIntensity(7.5f);
  f1.setRT(8.5);
  f1.setMZ(9.5);
  Feature f2;
  f2.setIntensity(17.5f);
  f2.setRT(18.5);
  f2.setMZ(19.5);
  fm.push_back(f1);
  fm.push_back(f2);  
  fm2 = fm; // copy without meta values (get2DData will not have them)
  fm.back().setMetaValue(Constants::UserParam::NUM_OF_MASSTRACES, 2);
  fm.back().setMetaValue("masstrace_intensity_0", 11.0f);
  fm.back().setMetaValue("masstrace_intensity_1", 12.0f);
  fm.back().setCharge(2);
  exp.set2DData<true>(fm);
  exp.get2DData(fm_out);
  Feature f2_x = f2;
  f2_x.setIntensity(11.0f);
  f2_x.setMZ(f2_x.getMZ() + Constants::C13C12_MASSDIFF_U/2*0);
  fm2.back() = (f2_x);   // replace
  f2_x.setIntensity(12.0f);
  f2_x.setMZ(f2_x.getMZ() + Constants::C13C12_MASSDIFF_U/2*1);
  fm2.push_back(f2_x);  // add +1Th trace
  TEST_EQUAL(fm_out.size(), fm2.size());
  //std::cout << fm_out[1] << "\n\n" << fm2[1] << std::endl;
  //std::cout << fm_out.back() << "\n\n" << fm2.back() << std::endl;
  TEST_EQUAL(fm_out==fm2,true);

  // test precondition (input sorted by RT)
  input.push_back(p1);
  TEST_PRECONDITION_VIOLATED(exp.set2DData(input));

}
END_SECTION

START_SECTION(([EXTRA] PeakMap()))
{
  PeakMap tmp;
  tmp.resize(1);
  tmp[0].resize(1);
  tmp[0][0].getPosition()[0] = 47.11;
  TEST_REAL_SIMILAR(tmp[0][0].getPosition()[0],47.11)
}
END_SECTION

START_SECTION((const std::vector<UInt>& getMSLevels() const))
{
  PeakMap tmp;
  TEST_EQUAL(tmp.getMSLevels().size(),0)
}
END_SECTION

START_SECTION((UInt64 getSize() const ))
{
  PeakMap tmp;
  TEST_EQUAL(tmp.getSize(),0)
}
END_SECTION

START_SECTION((const MSExperiment::RangeManagerType& MSExperiment::getRange() const))
{
  PeakMap tmp;
  TEST_EQUAL(tmp.combinedRanges().hasRange() == HasRangeType::NONE, true)
}
END_SECTION

START_SECTION((virtual void updateRanges()))
{
  PeakMap tmp;
  MSSpectrum s;
  Peak1D p;

  s.setMSLevel(1);
  s.setRT(30.0);
  p.getPosition()[0] = 5.0;
  p.setIntensity(-5.0f);
  s.push_back(p);
  s.setDriftTime(99);
  tmp.addSpectrum(s);

  s.clear(true);
  s.setMSLevel(1);
  s.setRT(40.0);
  p.getPosition()[0] = 7.0;
  p.setIntensity(-7.0f);
  s.push_back(p);
  s.setDriftTime(99);
  tmp.addSpectrum(s);

  s.clear(true);
  s.setMSLevel(3);
  s.setRT(45.0);
  p.getPosition()[0] = 9.0;
  p.setIntensity(-10.0f);
  s.push_back(p);
  s.setDriftTime(199);
  tmp.addSpectrum(s);

  s.clear(true);
  s.setMSLevel(3);
  s.setRT(50.0);
  p.getPosition()[0] = 10.0;
  p.setIntensity(-9.0f);
  s.push_back(p);
  s.setDriftTime(66);
  tmp.addSpectrum(s);

  tmp.updateRanges();
  tmp.updateRanges(); //second time to check the initialization

  TEST_REAL_SIMILAR(tmp.getMinMZ(),5.0)
  TEST_REAL_SIMILAR(tmp.getMaxMZ(),10.0)
  TEST_REAL_SIMILAR(tmp.getMinIntensity(), -10.0)
  TEST_REAL_SIMILAR(tmp.getMaxIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp.getMinRT(),30.0)
  TEST_REAL_SIMILAR(tmp.getMaxRT(),50.0)
  TEST_EQUAL(tmp.getMSLevels().size(),2)
  TEST_EQUAL(tmp.getMSLevels()[0],1)
  TEST_EQUAL(tmp.getMSLevels()[1],3)
  TEST_EQUAL(tmp.getSize(),4)
  tmp.updateRanges();
  TEST_REAL_SIMILAR(tmp.getMinMZ(),5.0)
  TEST_REAL_SIMILAR(tmp.getMaxMZ(),10.0)
  TEST_REAL_SIMILAR(tmp.getMinIntensity(), -10.0)
  TEST_REAL_SIMILAR(tmp.getMaxIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp.getMinRT(),30.0)
  TEST_REAL_SIMILAR(tmp.getMaxRT(),50.0)

  TEST_REAL_SIMILAR(tmp.combinedRanges().getMinMZ(), 5.0)
  TEST_REAL_SIMILAR(tmp.combinedRanges().getMaxMZ(), 10.0)
  TEST_REAL_SIMILAR(tmp.combinedRanges().getMinRT(), 30.0)
  TEST_REAL_SIMILAR(tmp.combinedRanges().getMaxRT(), 50.0)
  TEST_REAL_SIMILAR(tmp.combinedRanges().getMinMobility(), 66)
  TEST_REAL_SIMILAR(tmp.combinedRanges().getMaxMobility(), 199)

  TEST_EQUAL(tmp.getMSLevels().size(),2)
  TEST_EQUAL(tmp.getMSLevels()[0],1)
  TEST_EQUAL(tmp.getMSLevels()[1],3)

  TEST_EQUAL(tmp.getSize(),4)

  // Store initial MS levels
  std::vector<UInt> initial_ms_levels = tmp.getMSLevels();

  // MS1 
  for (int l = 0; l < 2; ++l)
  {
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMinMZ(),5.0)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMaxMZ(),7.0)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMinIntensity(), -7.0)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMaxIntensity(), -5.0)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMinRT(),30.0)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMaxRT(),40.0)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMinMobility(), 99)
    TEST_REAL_SIMILAR(tmp.spectrumRanges().byMSLevel(1).getMaxMobility(), 99)

    // Verify MS levels remain unchanged
    TEST_EQUAL(tmp.getMSLevels() == initial_ms_levels, true)
    TEST_EQUAL(tmp.getSize(),4)    
  }

  // test with only one peak
  PeakMap tmp2;
  MSSpectrum s2;
  Peak1D p2;

  s2.setRT(30.0);
  p2.getPosition()[0] = 5.0;
  p2.setIntensity(-5.0f);
  s2.push_back(p2);
  s2.setDriftTime(99);
  tmp2.addSpectrum(s2);
  tmp2.updateRanges();

  // check the overall ranges
  TEST_REAL_SIMILAR(tmp2.getMinMZ(),5.0)
  TEST_REAL_SIMILAR(tmp2.getMaxMZ(),5.0)
  TEST_REAL_SIMILAR(tmp2.getMinIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp2.getMaxIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp2.getMinRT(),30.0)
  TEST_REAL_SIMILAR(tmp2.getMaxRT(),30.0)
  TEST_REAL_SIMILAR(tmp2.getMinMobility(), 99)
  TEST_REAL_SIMILAR(tmp2.getMaxMobility(), 99)

  // check the spectra specific ranges
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMinMZ(),5.0)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMaxMZ(),5.0)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMinIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMaxIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMinRT(),30.0)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMaxRT(),30.0)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMinMobility(), 99)
  TEST_REAL_SIMILAR(tmp2.spectrumRanges().getMaxMobility(), 99)

  // test ranges with a chromatogram
  MSChromatogram chrom1, chrom2;
  ChromatogramPeak cp1, cp2, cp3;
  cp1.setRT(0.3);
  cp1.setIntensity(10.0f);
  cp2.setRT(0.2);
  cp2.setIntensity(10.2f);
  cp3.setRT(0.1);
  cp3.setIntensity(10.4f);

  Product prod1;
  prod1.setMZ(100.0);
  chrom1.setProduct(prod1);
  chrom1.push_back(cp1);
  chrom1.push_back(cp2);

  Product prod2;
  prod2.setMZ(80.0);
  chrom2.setProduct(prod2);
  chrom2.push_back(cp2);
  chrom2.push_back(cp3);

  vector<MSChromatogram> chroms;
  chroms.push_back(chrom1);
  chroms.push_back(chrom2);
  tmp2.setChromatograms(chroms);
  
  tmp2.updateRanges();

  // test the overall ranges
  TEST_REAL_SIMILAR(tmp2.getMinMZ(), 5.0)
  TEST_REAL_SIMILAR(tmp2.getMaxMZ(), 100.0)
  TEST_REAL_SIMILAR(tmp2.getMinIntensity(), -5.0)
  TEST_REAL_SIMILAR(tmp2.getMaxIntensity(), 10.4)
  TEST_REAL_SIMILAR(tmp2.getMinRT(), 0.1)
  TEST_REAL_SIMILAR(tmp2.getMaxRT(), 30.0) // overall range still 30

  // test the chromatogram ranges
  TEST_REAL_SIMILAR(tmp2.chromatogramRanges().getMinMZ(), 80.0)
  TEST_REAL_SIMILAR(tmp2.chromatogramRanges().getMaxMZ(), 100.0)
  TEST_REAL_SIMILAR(tmp2.chromatogramRanges().getMinIntensity(), 10.0)
  TEST_REAL_SIMILAR(tmp2.chromatogramRanges().getMaxIntensity(), 10.4)
  TEST_REAL_SIMILAR(tmp2.chromatogramRanges().getMinRT(), 0.1)
  TEST_REAL_SIMILAR(tmp2.chromatogramRanges().getMaxRT(), 0.3) // chromatogram range 0.1-0.3

}
END_SECTION

START_SECTION((void updateRanges(Int ms_level)))
{
  NOT_TESTABLE // tested above
}
END_SECTION

START_SECTION((ConstAreaIterator areaEndConst() const))
{
  NOT_TESTABLE
}
END_SECTION

PeakMap exp_area;
{ // create some data for testing area iterator
  std::vector< Peak2D> plist;
  plist.push_back(Peak2D({-1.0, 2.0}, 0));
  plist.push_back(Peak2D({1.0, 2.0}, 0));
  plist.push_back(Peak2D({1.0, 3.0}, 0));
  plist.push_back(Peak2D({2.0, 10.0}, 0));
  plist.push_back(Peak2D({2.0, 11.0}, 0));
  plist.push_back(Peak2D({2.0, 12.0}, 0));
  exp_area.set2DData(plist);
  int dt{0};
  for (auto& spec : exp_area.getSpectra())
  {
    spec.setDriftTime(dt++);
  }
}

START_SECTION((ConstAreaIterator areaBeginConst(CoordinateType min_rt, CoordinateType max_rt, CoordinateType min_mz, CoordinateType max_mz) const))
{
  const auto& exp = exp_area;
  PeakMap::ConstAreaIterator it = exp.areaBeginConst(0,15,0,11);

  TEST_EQUAL(it->getPosition()[0],2.0)
  it++;
  TEST_EQUAL(it->getPosition()[0],3.0)
  it++;
  TEST_EQUAL(it->getPosition()[0],10.0)
  it++;
  TEST_EQUAL(it->getPosition()[0],11.0)
  it++;
  TEST_EQUAL(it==exp.areaEndConst(),true)

  TEST_PRECONDITION_VIOLATED(exp.areaBeginConst(15,0,0,15))
  TEST_PRECONDITION_VIOLATED(exp.areaBeginConst(0,15,15,0))
  TEST_PRECONDITION_VIOLATED(exp.areaBeginConst(15,0,15,0))
}
END_SECTION

START_SECTION(MSExperiment::ConstAreaIterator MSExperiment::areaBeginConst(const RangeManagerType& range) const)
{
  MSExperiment::RangeManagerType rm;
  (RangeRT&)rm = RangeBase(0, 2);
  (RangeMZ&)rm = RangeBase(3, 11);

  const auto& exp = exp_area;
  PeakMap::ConstAreaIterator it = exp.areaBeginConst(rm);
  TEST_EQUAL(it->getPosition()[0], 3.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0], 10.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0], 11.0)
  ++it;
  TEST_EQUAL(it == exp.areaEndConst(), true)

  // add mobility as constraint
  (RangeMobility&)rm = RangeBase(2, 2);
  it = exp.areaBeginConst(rm);
  TEST_EQUAL(it->getPosition()[0], 10.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0], 11.0)
  ++it;
  TEST_EQUAL(it == exp.areaEndConst(), true)
}
END_SECTION

START_SECTION((AreaIterator areaEnd()))
{
  NOT_TESTABLE
}
END_SECTION

START_SECTION((AreaIterator areaBegin(CoordinateType min_rt, CoordinateType max_rt, CoordinateType min_mz, CoordinateType max_mz)))
{
  auto exp = exp_area;
  PeakMap::AreaIterator it = exp.areaBegin(0,15,0,11);

  TEST_EQUAL(it->getPosition()[0],2.0)
  it->getPosition()[0] = 4711.0;
  TEST_EQUAL(it->getPosition()[0],4711.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0],3.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0],10.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0],11.0)
  ++it;
  TEST_EQUAL(it==exp.areaEnd(),true)

  TEST_PRECONDITION_VIOLATED(exp.areaBegin(15,0,0,15))
  TEST_PRECONDITION_VIOLATED(exp.areaBegin(0,15,15,0))
  TEST_PRECONDITION_VIOLATED(exp.areaBegin(15,0,15,0))
}
END_SECTION

START_SECTION(MSExperiment::AreaIterator MSExperiment::areaBegin(const RangeManagerType& range))
{
  MSExperiment::RangeManagerType rm;
  (RangeRT&)rm = RangeBase(0, 2);
  (RangeMZ&)rm = RangeBase(3, 11);

  auto exp = exp_area;
  PeakMap::AreaIterator it = exp.areaBegin(rm);
  TEST_EQUAL(it->getPosition()[0], 3.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0], 10.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0], 11.0)
  ++it;
  TEST_EQUAL(it == exp.areaEnd(), true)

  // add mobility as constraint
  (RangeMobility&)rm = RangeBase(2, 2);
  it = exp.areaBegin(rm);
  TEST_EQUAL(it->getPosition()[0], 10.0)
  ++it;
  TEST_EQUAL(it->getPosition()[0], 11.0)
  ++it;
  TEST_EQUAL(it == exp.areaEnd(), true)
}
END_SECTION

START_SECTION((Iterator RTBegin(CoordinateType rt)))
{
  PeakMap tmp = createPeakMapWithRTs({30, 40, 45, 50});
  PeakMap::Iterator it;

  it = tmp.RTBegin(20.0);
  TEST_REAL_SIMILAR(it->getRT(),30.0)
  it = tmp.RTBegin(30.0);
  TEST_REAL_SIMILAR(it->getRT(),30.0)
  it = tmp.RTBegin(31.0);
  TEST_REAL_SIMILAR(it->getRT(),40.0)
  TEST_TRUE(tmp.RTBegin(55.0) == tmp.end())
}
END_SECTION

START_SECTION((Iterator RTEnd(CoordinateType rt)))
{
  PeakMap tmp = createPeakMapWithRTs({30, 40, 45, 50});
  PeakMap::Iterator it;

  it = tmp.RTEnd(20.0);
  TEST_REAL_SIMILAR(it->getRT(),30.0)
  it = tmp.RTEnd(30.0);
  TEST_REAL_SIMILAR(it->getRT(),40.0)
  it = tmp.RTEnd(31.0);
  TEST_REAL_SIMILAR(it->getRT(),40.0)
  TEST_TRUE(tmp.RTEnd(55.0) == tmp.end())
}
END_SECTION

START_SECTION(ConstIterator getClosestSpectrumInRT(const double RT) const)
{
  const PeakMap tmp = createPeakMapWithRTs({30, 40, 45, 50});
  PeakMap::ConstIterator it;

  it = tmp.getClosestSpectrumInRT(-200.0);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(20.0);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(31.0);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(34.9);
  TEST_TRUE(it == tmp.cbegin());

  it = tmp.getClosestSpectrumInRT(39);
  TEST_TRUE(it == tmp.cbegin() + 1);
  it = tmp.getClosestSpectrumInRT(41);
  TEST_TRUE(it == tmp.cbegin() + 1);
  it = tmp.getClosestSpectrumInRT(42.4);
  TEST_TRUE(it == tmp.cbegin() + 1);

  it = tmp.getClosestSpectrumInRT(44);
  TEST_TRUE(it == tmp.cbegin() + 2);
  it = tmp.getClosestSpectrumInRT(47);
  TEST_TRUE(it == tmp.cbegin() + 2);

  it = tmp.getClosestSpectrumInRT(47.6);
  TEST_TRUE(it == tmp.cbegin() + 3);
  it = tmp.getClosestSpectrumInRT(51);
  TEST_TRUE(it == tmp.cbegin() + 3);
  it = tmp.getClosestSpectrumInRT(5100000);
  TEST_TRUE(it == tmp.cbegin() + 3);


  const PeakMap tmp_empty;
  it = tmp_empty.getClosestSpectrumInRT(47.6);
  TEST_TRUE(it == tmp_empty.cend());
}
END_SECTION

START_SECTION(Iterator getClosestSpectrumInRT(const double RT))
{
  // minimal version of the above, just to see if iterator types are correct
  PeakMap tmp = createPeakMapWithRTs({30, 40, 45, 50});
  PeakMap::Iterator it;

  it = tmp.getClosestSpectrumInRT(-200.0);
  TEST_TRUE(it == tmp.begin());

  PeakMap tmp_empty;
  it = tmp_empty.getClosestSpectrumInRT(47.6);
  TEST_TRUE(it == tmp_empty.end());
}
END_SECTION


START_SECTION(ConstIterator getClosestSpectrumInRT(const double RT, UInt ms_level) const)
{
  const PeakMap tmp = setMSLevel(createPeakMapWithRTs({30, 31, 32,       40, 41,       50,       60, 61}), {1, 2, 2,     1, 2,     1,      1, 2});
  PeakMap::ConstIterator it;

  it = tmp.getClosestSpectrumInRT(-200.0, 0); // MS-level 0 does not exist --> cend()
  TEST_TRUE(it == tmp.cend());
  it = tmp.getClosestSpectrumInRT(-200.0, 1);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(-200.0, 2);
  TEST_TRUE(it == tmp.cbegin() + 1);

  it = tmp.getClosestSpectrumInRT(20.0, 1);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(31.0, 1);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(34.9, 1);
  TEST_TRUE(it == tmp.cbegin());

  it = tmp.getClosestSpectrumInRT(20.0, 2);
  TEST_TRUE(it == tmp.cbegin() + 1);
  it = tmp.getClosestSpectrumInRT(31.0, 2);
  TEST_TRUE(it == tmp.cbegin() + 1);
  it = tmp.getClosestSpectrumInRT(31.4, 2);
  TEST_TRUE(it == tmp.cbegin() + 1);


  it = tmp.getClosestSpectrumInRT(39, 1);
  TEST_TRUE(it == tmp.cbegin() + 3);
  it = tmp.getClosestSpectrumInRT(41, 1);
  TEST_TRUE(it == tmp.cbegin() + 3);
  it = tmp.getClosestSpectrumInRT(42.4, 1);
  TEST_TRUE(it == tmp.cbegin() + 3);

  it = tmp.getClosestSpectrumInRT(45.5, 1);
  TEST_TRUE(it == tmp.cbegin() + 5);
  it = tmp.getClosestSpectrumInRT(49, 1);
  TEST_TRUE(it == tmp.cbegin() + 5);
  it = tmp.getClosestSpectrumInRT(54.5, 1);
  TEST_TRUE(it == tmp.cbegin() + 5);

  it = tmp.getClosestSpectrumInRT(55.1, 1);
  TEST_TRUE(it == tmp.cbegin() + 6);
  it = tmp.getClosestSpectrumInRT(59.1, 1);
  TEST_TRUE(it == tmp.cbegin() + 6);
  it = tmp.getClosestSpectrumInRT(5100000, 1);
  TEST_TRUE(it == tmp.cbegin() + 6);

  it = tmp.getClosestSpectrumInRT(58, 2);
  TEST_TRUE(it == tmp.cbegin() + 7);
  it = tmp.getClosestSpectrumInRT(63, 2);
  TEST_TRUE(it == tmp.cbegin() + 7);
  it = tmp.getClosestSpectrumInRT(5100000, 2);
  TEST_TRUE(it == tmp.cbegin() + 7);


  const PeakMap tmp_empty;
  it = tmp_empty.getClosestSpectrumInRT(47.6, 1);
  TEST_TRUE(it == tmp_empty.cend());
}
END_SECTION

START_SECTION(Iterator getClosestSpectrumInRT(const double RT, UInt ms_level))
{
  // minimal version of the above, just to see if iterator types are correct
  PeakMap tmp = setMSLevel(createPeakMapWithRTs({30, 31, 32, 40, 41, 50, 60, 61}), {1, 2, 2, 1, 2, 1, 1, 2});
  PeakMap::Iterator it;

  it = tmp.getClosestSpectrumInRT(-200.0, 0); // MS-level 0 does not exist --> cend()
  TEST_TRUE(it == tmp.cend());
  it = tmp.getClosestSpectrumInRT(-200.0, 1);
  TEST_TRUE(it == tmp.cbegin());
  it = tmp.getClosestSpectrumInRT(-200.0, 2);
  TEST_TRUE(it == tmp.cbegin() + 1);
  
  PeakMap tmp_empty;
  it = tmp_empty.getClosestSpectrumInRT(47.6, 1);
  TEST_TRUE(it == tmp_empty.cend());
}
END_SECTION

START_SECTION((Iterator IMBegin(CoordinateType im)))
{
  PeakMap tmp;
  MSSpectrum s;

  s.setDriftTime(30.0);
  tmp.addSpectrum(s);
  s.setDriftTime(40.0);
  tmp.addSpectrum(s);
  s.setDriftTime(45.0);
  tmp.addSpectrum(s);
  s.setDriftTime(50.0);
  tmp.addSpectrum(s);

  PeakMap::ConstIterator it;

  it = tmp.IMBegin(20.0);
  TEST_REAL_SIMILAR(it->getDriftTime(), 30.0)
  it = tmp.IMBegin(30.0);
  TEST_REAL_SIMILAR(it->getDriftTime(), 30.0)
  it = tmp.IMBegin(31.0);
  TEST_REAL_SIMILAR(it->getDriftTime(), 40.0)
  TEST_EQUAL(tmp.IMBegin(55.0) == tmp.end(), true)
}
END_SECTION

START_SECTION((Iterator IMEnd(CoordinateType rt)))
{
  PeakMap tmp;
  MSSpectrum s;

  s.setDriftTime(30.0);
  tmp.addSpectrum(s);
  s.setDriftTime(40.0);
  tmp.addSpectrum(s);
  s.setDriftTime(45.0);
  tmp.addSpectrum(s);
  s.setDriftTime(50.0);
  tmp.addSpectrum(s);

  PeakMap::ConstIterator it;

  it = tmp.IMEnd(20.0);
  TEST_REAL_SIMILAR(it->getDriftTime(), 30.0)
  it = tmp.IMEnd(30.0);
  TEST_REAL_SIMILAR(it->getDriftTime(), 40.0)
  it = tmp.IMEnd(31.0);
  TEST_REAL_SIMILAR(it->getDriftTime(), 40.0)
  TEST_EQUAL(tmp.IMEnd(55.0) == tmp.end(), true)
}
END_SECTION


START_SECTION((ConstIterator RTBegin(CoordinateType rt) const))
{
  PeakMap tmp;
  MSSpectrum s;

  s.setRT(30.0);
  tmp.addSpectrum(s);
  s.setRT(40.0);
  tmp.addSpectrum(s);
  s.setRT(45.0);
  tmp.addSpectrum(s);
  s.setRT(50.0);
  tmp.addSpectrum(s);

  PeakMap::Iterator it;

  it = tmp.RTBegin(20.0);
  TEST_REAL_SIMILAR(it->getRT(),30.0)
  it = tmp.RTBegin(30.0);
  TEST_REAL_SIMILAR(it->getRT(),30.0)
  it = tmp.RTBegin(31.0);
  TEST_REAL_SIMILAR(it->getRT(),40.0)
  TEST_EQUAL(tmp.RTBegin(55.0) == tmp.end(), true)
}
END_SECTION

START_SECTION((ConstIterator RTEnd(CoordinateType rt) const))
{
  PeakMap tmp;
  MSSpectrum s;

  s.setRT(30.0);
  tmp.addSpectrum(s);
  s.setRT(40.0);
  tmp.addSpectrum(s);
  s.setRT(45.0);
  tmp.addSpectrum(s);
  s.setRT(50.0);
  tmp.addSpectrum(s);

  PeakMap::Iterator it;

  it = tmp.RTEnd(20.0);
  TEST_REAL_SIMILAR(it->getRT(),30.0)
  it = tmp.RTEnd(30.0);
  TEST_REAL_SIMILAR(it->getRT(),40.0)
  it = tmp.RTEnd(31.0);
  TEST_REAL_SIMILAR(it->getRT(),40.0)
  TEST_EQUAL(tmp.RTBegin(55.0) == tmp.end(), true)
}
END_SECTION

START_SECTION((void sortSpectra(bool sort_mz = true)))
{
  std::vector< Peak2D> plist;

  Peak2D p1;
  p1.getPosition()[0] = 1.0;
  p1.getPosition()[1] = 5.0;
  plist.push_back(p1);

  Peak2D p2;
  p2.getPosition()[0] = 1.0;
  p2.getPosition()[1] = 3.0;
  plist.push_back(p2);

  Peak2D p3;
  p3.getPosition()[0] = 2.0;
  p3.getPosition()[1] = 14.0;
  plist.push_back(p3);

  Peak2D p4;
  p4.getPosition()[0] = 2.0;
  p4.getPosition()[1] = 11.0;
  plist.push_back(p4);

  PeakMap exp;
  exp.set2DData(plist);

  exp.sortSpectra(true);

  TEST_REAL_SIMILAR(exp[0][0].getMZ(),3.0);
  TEST_REAL_SIMILAR(exp[0][1].getMZ(),5.0);
  TEST_REAL_SIMILAR(exp[1][0].getMZ(),11.0);
  TEST_REAL_SIMILAR(exp[1][1].getMZ(),14.0);
}
END_SECTION

START_SECTION([EXTRA] void sortSpectra() keeps spectra of equal retention time in their input order)
{
  // An ion mobility frame, a FAIMS split and Bruker TIMS data all produce many spectra with the
  // same retention time. std::sort gives no guarantee for those, so they came out in an order that
  // depends on the standard library, and consumers that walk the spectra in order saw them
  // shuffled (#10054). Enough spectra to get past the insertion sort std::sort uses for short
  // ranges, which is stable by accident.
  PeakMap exp;
  const Size frames = 4;
  const Size per_frame = 250;
  for (Size i = 0; i < frames * per_frame; ++i)
  {
    MSSpectrum s;
    s.setRT(double(frames - 1 - (i % frames))); // frames arrive in reverse order
    s.setNativeID("scan=" + std::to_string(i));
    s.setMSLevel(1);
    exp.addSpectrum(s);
  }

  exp.sortSpectra(false);

  TEST_EQUAL(exp.size(), frames * per_frame)
  TEST_EQUAL(exp.isSorted(false), true)
  // inside each retention time the spectra must still be in the order they were added, i.e. their
  // native IDs ascend
  bool order_kept = true;
  for (Size i = 1; i < exp.size(); ++i)
  {
    if (exp[i - 1].getRT() != exp[i].getRT()) continue;
    const std::string id_before = exp[i - 1].getNativeID();
    const std::string id_now = exp[i].getNativeID();
    const Size before = std::stoul(id_before.substr(id_before.find('=') + 1));
    const Size now = std::stoul(id_now.substr(id_now.find('=') + 1));
    if (before > now) order_kept = false;
  }
  TEST_EQUAL(order_kept, true)
}
END_SECTION

START_SECTION(bool isSorted(bool check_mz = true ) const)
{
  //make test dataset
  PeakMap exp;
  exp.resize(2);
  exp[0].setRT(1.0);
  exp[1].setRT(2.0);

  Peak1D p;
  p.setIntensity(1.0);
  p.setMZ(1000.0);
  exp[0].push_back(p);
  exp[1].push_back(p);

  p.setIntensity(1.0);
  p.setMZ(1001.0);
  exp[0].push_back(p);
  exp[1].push_back(p);

  p.setIntensity(1.0);
  p.setMZ(1002.0);
  exp[0].push_back(p);
  exp[1].push_back(p);

  //test with identical RTs
  TEST_EQUAL(exp.isSorted(false),true)
    TEST_EQUAL(exp.isSorted(),true)

    //test with acending RTs
    exp[0].setRT(1.0);
  exp[1].setRT(2.0);
  TEST_EQUAL(exp.isSorted(false),true)
    TEST_EQUAL(exp.isSorted(),true)

    //test with a reversed spectrum
    reverse(exp[0].begin(),exp[0].end());
  TEST_EQUAL(exp.isSorted(false),true)
    TEST_EQUAL(exp.isSorted(),false)

    //test with reversed RTs
    reverse(exp.begin(),exp.end());
  TEST_EQUAL(exp.isSorted(false),false)
    TEST_EQUAL(exp.isSorted(),false)
}
END_SECTION

START_SECTION((void reset()))
{
  std::vector< Peak2D> plist;

  Peak2D p;
  p.getPosition()[0] = 1.0;
  p.getPosition()[1] = 5.0;
  plist.push_back(p);
  p.getPosition()[0] = 2.0;
  p.getPosition()[1] = 3.0;
  plist.push_back(p);

  PeakMap exp;
  exp.set2DData(plist);
  exp.updateRanges();

  // Add a chromatogram to verify it gets cleared too
  MSChromatogram chrom;
  ChromatogramPeak cp;
  cp.setRT(1.0);
  cp.setIntensity(100.0);
  chrom.push_back(cp);
  exp.addChromatogram(chrom);
  TEST_EQUAL(exp.getChromatograms().size(), 1);

  exp.reset();

  TEST_EQUAL(exp.empty(),true);
  TEST_EQUAL(exp.getChromatograms().empty(), true);
}
END_SECTION

START_SECTION((const ExperimentalSettings& getExperimentalSettings() const))
{
  PeakMap exp;
  exp.setComment("test");
  TEST_EQUAL(exp.getExperimentalSettings().getComment(),"test");
}
END_SECTION

START_SECTION((ExperimentalSettings& getExperimentalSettings()))
{
  PeakMap exp;
  exp.getExperimentalSettings().setComment("test");
  TEST_EQUAL(exp.getExperimentalSettings().getComment(),"test");
}
END_SECTION

START_SECTION((MSExperiment& operator=(const ExperimentalSettings &source)))
{
  PeakMap exp,exp2;
  exp.getExperimentalSettings().setComment("test");
  exp2 = exp.getExperimentalSettings();
  TEST_EQUAL(exp2.getExperimentalSettings().getComment(),"test");
}
END_SECTION

START_SECTION((ConstIterator getPrecursorSpectrum(ConstIterator iterator) const))
{
  PeakMap exp;
  exp.resize(10);
  exp[0].setMSLevel(1);
  exp[1].setMSLevel(2);
  exp[2].setMSLevel(1);
  exp[3].setMSLevel(2);
  exp[4].setMSLevel(2);

  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin())==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+1)==exp.begin(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+2)==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+3)==exp.begin()+2,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+4)==exp.begin()+2,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.end())==exp.end(),true)

  exp[0].setMSLevel(2);
  exp[1].setMSLevel(1);
  exp[2].setMSLevel(1);
  exp[3].setMSLevel(1);
  exp[4].setMSLevel(1);

  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin())==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+1)==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+2)==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+3)==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin()+4)==exp.end(),true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.end())==exp.end(),true)
}
END_SECTION

START_SECTION(([EXTRA] ConstIterator getPrecursorSpectrum(ConstIterator iterator) const with FAIMS))
{
  // without a spectrum reference: the closest preceding MS1 of the same compensation voltage
  auto faims = [](MSSpectrum& s, double cv) { s.setDriftTime(cv); s.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE); };
  PeakMap exp;
  exp.resize(5);
  exp[0].setMSLevel(1); faims(exp[0], -40.0);
  exp[1].setMSLevel(1); faims(exp[1], -60.0);
  exp[2].setMSLevel(2); faims(exp[2], -40.0);
  exp[3].setMSLevel(2); faims(exp[3], -59.995); // within the tolerance of -60
  exp[4].setMSLevel(2); faims(exp[4], -80.0);  // no MS1 at this CV
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin() + 2) == exp.begin(), true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin() + 3) == exp.begin() + 1, true)
  TEST_EQUAL(exp.getPrecursorSpectrum(exp.begin() + 4) == exp.end(), true)

  // CV annotated on the MS2 spectra only: the preceding MS1 without a CV is taken
  PeakMap ms2_cv_only;
  ms2_cv_only.resize(3);
  ms2_cv_only[0].setMSLevel(1);
  ms2_cv_only[1].setMSLevel(1);
  ms2_cv_only[2].setMSLevel(2); faims(ms2_cv_only[2], -40.0);
  TEST_EQUAL(ms2_cv_only.getPrecursorSpectrum(ms2_cv_only.begin() + 2) == ms2_cv_only.begin() + 1, true)
}
END_SECTION

START_SECTION((int getPrecursorSpectrum(int zero_based_index) const))
{
  PeakMap exp;
  exp.resize(10);
  exp[0].setMSLevel(1);
  exp[1].setMSLevel(2);
  exp[2].setMSLevel(1);
  exp[3].setMSLevel(2);
  exp[4].setMSLevel(2);

  TEST_EQUAL(exp.getPrecursorSpectrum(0) == -1,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(1) == 0,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(2) == -1,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(3) == 2,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(4) == 2,true)

  exp[0].setMSLevel(2);
  exp[1].setMSLevel(1);
  exp[2].setMSLevel(1);
  exp[3].setMSLevel(1);
  exp[4].setMSLevel(1);

  TEST_EQUAL(exp.getPrecursorSpectrum(0) == -1,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(1) == -1,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(2) == -1,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(3) == -1,true)
  TEST_EQUAL(exp.getPrecursorSpectrum(4) == -1,true)
}
END_SECTION

START_SECTION((ConstIterator getFirstProductSpectrum(ConstIterator iterator) const))
{
  PeakMap exp;
  exp.resize(5);

  // Set MS levels
  exp[0].setMSLevel(1);
  exp[1].setMSLevel(2);
  exp[2].setMSLevel(1);
  exp[3].setMSLevel(2);
  exp[4].setMSLevel(2);

  // Set NativeIDs
  exp[0].setNativeID("scan=1");
  exp[1].setNativeID("scan=2");
  exp[2].setNativeID("scan=3");
  exp[3].setNativeID("scan=4");
  exp[4].setNativeID("scan=5");

  // Set up the 'spectrum_ref' in the precursors of the product spectra
  Precursor precursor1;
  precursor1.setMetaValue("spectrum_ref", "scan=1"); // Reference to exp[0]
  exp[1].getPrecursors().push_back(precursor1);

  Precursor precursor2;
  precursor2.setMetaValue("spectrum_ref", "scan=3"); // Reference to exp[2]
  exp[3].getPrecursors().push_back(precursor2);

  Precursor precursor3;
  precursor3.setMetaValue("spectrum_ref", "scan=3"); // Another reference to exp[2]
  exp[4].getPrecursors().push_back(precursor3);

  // Test getFirstProductSpectrum

  // From exp[0], expect to get exp[1] as the first product spectrum
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin()) == exp.begin() + 1, true)

  // From exp[1], expect to get spectra_.end() since there is no higher MS level
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 1) == exp.end(), true)

  // From exp[2], expect to get exp[3] as the first product spectrum
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 2) == exp.begin() + 3, true)

  // From exp[3], expect to get spectra_.end() since there is no higher MS level
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 3) == exp.end(), true)

  // From exp[4], expect to get spectra_.end()
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 4) == exp.end(), true)

  // Test when iterator is spectra_.end()
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.end()) == exp.end(), true)

  // Now change the MS levels to only MS1 spectra
  for (Size i = 0; i < exp.size(); ++i)
  {
    exp[i].setMSLevel(1);
  }

  // Test again with only MS1 spectra
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin()) == exp.end(), true)
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 1) == exp.end(), true)
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 2) == exp.end(), true)
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 3) == exp.end(), true)
  TEST_EQUAL(exp.getFirstProductSpectrum(exp.begin() + 4) == exp.end(), true)
}
END_SECTION

START_SECTION((int getFirstProductSpectrum(int zero_based_index) const))
{
  PeakMap exp;
  exp.resize(5);

  // Set MS levels
  exp[0].setMSLevel(1);
  exp[1].setMSLevel(2);
  exp[2].setMSLevel(1);
  exp[3].setMSLevel(2);
  exp[4].setMSLevel(2);

  // Set NativeIDs
  exp[0].setNativeID("scan=1");
  exp[1].setNativeID("scan=2");
  exp[2].setNativeID("scan=3");
  exp[3].setNativeID("scan=4");
  exp[4].setNativeID("scan=5");

  // Set up the 'spectrum_ref' in the precursors of the product spectra
  Precursor precursor1;
  precursor1.setMetaValue("spectrum_ref", "scan=1"); // Reference to exp[0]
  exp[1].getPrecursors().push_back(precursor1);

  Precursor precursor2;
  precursor2.setMetaValue("spectrum_ref", "scan=3"); // Reference to exp[2]
  exp[3].getPrecursors().push_back(precursor2);

  Precursor precursor3;
  precursor3.setMetaValue("spectrum_ref", "scan=3"); // Another reference to exp[2]
  exp[4].getPrecursors().push_back(precursor3);

  // Test getFirstProductSpectrum

  // From index 0, expect to get index 1
  TEST_EQUAL(exp.getFirstProductSpectrum(0) == 1, true)

  // From index 1, expect to get -1 (no higher MS level with reference)
  TEST_EQUAL(exp.getFirstProductSpectrum(1) == -1, true)

  // From index 2, expect to get index 3
  TEST_EQUAL(exp.getFirstProductSpectrum(2) == 3, true)

  // From index 3, expect to get -1
  TEST_EQUAL(exp.getFirstProductSpectrum(3) == -1, true)

  // From index 4, expect to get -1
  TEST_EQUAL(exp.getFirstProductSpectrum(4) == -1, true)

  // Now change the MS levels to only MS1 spectra
  for (Size i = 0; i < exp.size(); ++i)
  {
    exp[i].setMSLevel(1);
  }

  // Test again with only MS1 spectra
  TEST_EQUAL(exp.getFirstProductSpectrum(0) == -1, true)
  TEST_EQUAL(exp.getFirstProductSpectrum(1) == -1, true)
  TEST_EQUAL(exp.getFirstProductSpectrum(2) == -1, true)
  TEST_EQUAL(exp.getFirstProductSpectrum(3) == -1, true)
  TEST_EQUAL(exp.getFirstProductSpectrum(4) == -1, true)
}
END_SECTION

START_SECTION((bool clearMetaDataArrays()))
{
  PeakMap exp;
  exp.resize(5);
  exp[0].getFloatDataArrays().resize(5);
  exp[0].getIntegerDataArrays().resize(5);
  exp[0].getStringDataArrays().resize(5);
  exp.clearMetaDataArrays();
  TEST_EQUAL(exp[0].getFloatDataArrays().size(),0)
    TEST_EQUAL(exp[0].getIntegerDataArrays().size(),0)
    TEST_EQUAL(exp[0].getStringDataArrays().size(),0)
}
END_SECTION

START_SECTION((void swap(MSExperiment &from)))
{
  PeakMap exp1, exp2;
  exp1.setComment("stupid comment");
  exp1.resize(1);
  exp1[0].setMSLevel(2);
  exp1[0].resize(2);
  exp1[0][0].setIntensity(0.5f);
  exp1[0][1].setIntensity(1.7f);
  exp1.updateRanges();

  exp1.swap(exp2);

  TEST_EQUAL(exp1.getComment(),"")
  TEST_EQUAL(exp1.size(),0)
  TEST_EQUAL(exp1.combinedRanges().hasRange() == HasRangeType::NONE, true)
  TEST_EQUAL(exp1.getMSLevels().size(),0)
  TEST_EQUAL(exp1.getSize(),0);

  TEST_EQUAL(exp2.getComment(),"stupid comment")
  TEST_EQUAL(exp2.size(),1)
  TEST_REAL_SIMILAR(exp2.getMinIntensity(), 0.5)
  TEST_EQUAL(exp2.getMSLevels().size(),1)
  TEST_EQUAL(exp2.getSize(),2);
}
END_SECTION

START_SECTION(void clear(bool clear_meta_data))
{
  PeakMap edit;
  edit.getSample().setName("bla");
  edit.resize(5);
  edit.updateRanges();
  edit.setMetaValue("label",std::string("bla"));
  vector<MSChromatogram > tmp;
  tmp.resize(5);
  edit.setChromatograms(tmp);

  edit.clear(false);
  TEST_EQUAL(edit.size(),0)
  TEST_EQUAL(edit == MSExperiment(),false)

  edit.clear(true);
  TEST_EQUAL(edit.empty(),true)
  TEST_EQUAL(edit == MSExperiment(),true)
}
END_SECTION

START_SECTION(bool MSExperiment::isIMFrame() const)
{
  PeakMap tmp;
  MSSpectrum s;
  constexpr double rt_all = 1;
  s.setRT(rt_all);
  s.setDriftTime(30.0);
  tmp.addSpectrum(s);
  s.setDriftTime(40.0);
  tmp.addSpectrum(s);
  s.setDriftTime(45.0);
  tmp.addSpectrum(s);
  s.setDriftTime(50.0);
  tmp.addSpectrum(s);
  TEST_TRUE(tmp.isIMFrame())

  tmp[3].setRT(2);  // changing RT ...
  TEST_FALSE(tmp.isIMFrame());
  tmp[3].setRT(rt_all); // undo

  tmp[2].setDriftTime(tmp[1].getDriftTime()); // duplicate drift time
  TEST_FALSE(tmp.isIMFrame());

  tmp[3].setRT(2); // changing RT ...
  tmp[2].setDriftTime(tmp[1].getDriftTime()); // duplicate drift time
  TEST_FALSE(tmp.isIMFrame());
}
END_SECTION

START_SECTION((void sortChromatograms(bool sort_rt=true)))
{
  PeakMap exp;
  MSChromatogram chrom1, chrom2;
  ChromatogramPeak p1, p2, p3;
  p1.setRT(0.3);
  p1.setIntensity(10.0f);
  p2.setRT(0.2);
  p2.setIntensity(10.2f);
  p3.setRT(0.1);
  p3.setIntensity(10.4f);

  Product prod1;
  prod1.setMZ(100.0);
  chrom1.setProduct(prod1);
  chrom1.push_back(p1);
  chrom1.push_back(p2);

  Product prod2;
  prod2.setMZ(80.0);
  chrom2.setProduct(prod2);
  chrom2.push_back(p2);
  chrom2.push_back(p3);

  vector<MSChromatogram > chroms;
  chroms.push_back(chrom1);
  chroms.push_back(chrom2);
  exp.setChromatograms(chroms);
  TEST_EQUAL(exp.getChromatograms().size(), 2)
    TEST_REAL_SIMILAR(exp.getChromatograms()[0].getMZ(), 100.0)
    TEST_REAL_SIMILAR(exp.getChromatograms()[1].getMZ(), 80.0)

    // first sort without rt
    exp.sortChromatograms(false);
  TEST_REAL_SIMILAR(exp.getChromatograms()[0].getMZ(), 80.0)
    TEST_REAL_SIMILAR(exp.getChromatograms()[1].getMZ(), 100.0)

    TEST_REAL_SIMILAR(exp.getChromatograms()[1][0].getRT(), 0.3)
    TEST_REAL_SIMILAR(exp.getChromatograms()[1][1].getRT(), 0.2)

    // now also sort rt
    exp.sortChromatograms();

  TEST_REAL_SIMILAR(exp.getChromatograms()[0].getMZ(), 80.0)
    TEST_REAL_SIMILAR(exp.getChromatograms()[1].getMZ(), 100.0)

    TEST_REAL_SIMILAR(exp.getChromatograms()[1][0].getRT(), 0.2)
    TEST_REAL_SIMILAR(exp.getChromatograms()[1][1].getRT(), 0.3)

}
END_SECTION

START_SECTION((void setChromatograms(const std::vector< MSChromatogram > &chromatograms)))
{
  PeakMap exp;
  MSChromatogram chrom1, chrom2;
  ChromatogramPeak p1, p2, p3;
  p1.setRT(0.1);
  p1.setIntensity(10.0f);
  p2.setRT(0.2);
  p2.setIntensity(10.2f);
  p3.setRT(0.3);
  p3.setIntensity(10.4f);
  chrom1.push_back(p1);
  chrom1.push_back(p2);
  chrom2.push_back(p2);
  chrom2.push_back(p3);
  vector<MSChromatogram > chroms;
  chroms.push_back(chrom1);
  chroms.push_back(chrom2);
  exp.setChromatograms(chroms);
  TEST_EQUAL(exp.getChromatograms().size(), 2)
    TEST_EQUAL(exp.getChromatograms()[0] == chrom1, true)
    TEST_EQUAL(exp.getChromatograms()[1] == chrom2, true)
}
END_SECTION

START_SECTION((void addChromatogram(const MSChromatogram &chromatogram)))
{
  PeakMap exp;
  MSChromatogram chrom1, chrom2;
  ChromatogramPeak p1, p2, p3;
  p1.setRT(0.1);
  p1.setIntensity(10.0f);
  p2.setRT(0.2);
  p2.setIntensity(10.2f);
  p3.setRT(0.3);
  p3.setIntensity(10.4f);
  chrom1.push_back(p1);
  chrom1.push_back(p2);
  chrom2.push_back(p2);
  chrom2.push_back(p3);

  TEST_EQUAL(exp.getChromatograms().size(), 0)
    exp.addChromatogram(chrom1);
  TEST_EQUAL(exp.getChromatograms().size(), 1)
    TEST_EQUAL(exp.getChromatograms()[0] == chrom1, true)
    exp.addChromatogram(chrom2);
  TEST_EQUAL(exp.getChromatograms().size(), 2)
    TEST_EQUAL(exp.getChromatograms()[0] == chrom1, true)  
    TEST_EQUAL(exp.getChromatograms()[1] == chrom2, true)  
}
END_SECTION

START_SECTION((const std::vector<MSChromatogram >& getChromatograms() const))
{
  NOT_TESTABLE // tested above
}
END_SECTION

START_SECTION((std::vector<MSChromatogram >& getChromatograms()))
{
  PeakMap exp;
  vector<MSChromatogram > chromatograms(2);
  exp.getChromatograms().swap(chromatograms);
  TEST_EQUAL(exp.getChromatograms().size(), 2);
  TEST_EQUAL(chromatograms.size(), 0);
  exp.getChromatograms().swap(chromatograms);
  TEST_EQUAL(exp.getChromatograms().size(), 0);
  TEST_EQUAL(chromatograms.size(), 2);
}
END_SECTION

START_SECTION((const MSChromatogram calculateTIC(float rt_bin_size=0) const))
{
	MSChromatogram chrom;
  // Dummy peakmap
	PeakMap exp;
	exp.resize(4);
	Peak1D p;

	// MS spectrum at RT = 0
	p.setMZ(5.0);
	p.setIntensity(3);
	exp[0].push_back(p);
	p.setMZ(10.0);
	p.setIntensity(5);
	exp[0].push_back(p);
	exp[0].setMSLevel(1);
	exp[0].setRT(0);

	// MS spectrum at RT = 2
	p.setMZ(5.0);
	p.setIntensity(2);
	exp[1].push_back(p);
	exp[1].setMSLevel(1);
	exp[1].setRT(2);

	// MSMS spectrum at RT = 2
	p.setMZ(5.0);
	p.setIntensity(0.5);
	exp[2].push_back(p);
	exp[2].setMSLevel(2);
	exp[2].setRT(2);

	// MS spectrum at RT = 5
	p.setMZ(5.0);
	p.setIntensity(2.0);
	exp[3].push_back(p);
	p.setMZ(10.0);
	p.setIntensity(3.0);
	exp[3].push_back(p);
	p.setMZ(15.0);
	p.setIntensity(4.0);
	exp[3].push_back(p);
	exp[3].setMSLevel(1);
	exp[3].setRT(5);

	exp.updateRanges();

	// empty MSExperiment
	MSExperiment exp2;
	chrom = exp2.calculateTIC();
	TEST_EQUAL(chrom.empty(),true);

	// no binning
	chrom = exp.calculateTIC();
	ABORT_IF(chrom.size() != 3);
	TEST_EQUAL(chrom[0].getIntensity(),8);
	TEST_EQUAL(chrom[1].getIntensity(),2);
	TEST_EQUAL(chrom[2].getIntensity(),9);

	// bin size smaller than highest RT
	chrom = exp.calculateTIC(2.0);
	ABORT_IF(chrom.size() != 4);
	TEST_EQUAL(chrom[0].getIntensity(),8);
	TEST_EQUAL(chrom[1].getIntensity(),2);
	// Intensity at RT = 5 in between new data points at 4.0 and 6.0
	TEST_EQUAL(chrom[2].getIntensity(),4.5);
	TEST_EQUAL(chrom[3].getIntensity(),4.5);

	// bin size bigger than highest RT
	chrom = exp.calculateTIC(6.0);
	ABORT_IF(chrom.size() != 2);
	// Intensities at RT = 2 and RT = 5 in between new data points at 0.0 and 6.0
	TEST_REAL_SIMILAR(chrom[0].getIntensity(),8.0 + 2.0* 4.0/6.0 + 9 * 1.0/6.0);
	TEST_REAL_SIMILAR(chrom[1].getIntensity(),2.0* 2.0/6.0 + 9 * 5.0/6.0);

	// negative bin size
	chrom = exp.calculateTIC(-1.0);
	// should be like no bin size was given
	ABORT_IF(chrom.size() != 3);
	TEST_EQUAL(chrom[0].getIntensity(),8);
	TEST_EQUAL(chrom[1].getIntensity(),2);
	TEST_EQUAL(chrom[2].getIntensity(),9);
}
END_SECTION

START_SECTION([EXTRA] binned TIC preserves duplicate RTs and MS level selection)
{
  MSExperiment exp;
  const std::vector<double> rts {10.0, 10.0, 11.0, 13.0};
  const std::vector<UInt> levels {1, 1, 2, 1};
  const std::vector<float> intensities {1.0f, 2.0f, 4.0f, 8.0f};
  for (Size i = 0; i < rts.size(); ++i)
  {
    MSSpectrum spectrum;
    spectrum.setRT(rts[i]);
    spectrum.setMSLevel(levels[i]);
    Peak1D peak;
    peak.setMZ(100.0);
    peak.setIntensity(intensities[i]);
    spectrum.push_back(peak);
    exp.addSpectrum(spectrum);
  }

  const auto ms1 = exp.calculateTIC(2.0f, 1);
  TEST_EQUAL(ms1.size(), 3)
  ABORT_IF(ms1.size() != 3)
  TEST_EQUAL(ms1[0].getRT(), 10.0)
  TEST_EQUAL(ms1[1].getRT(), 12.0)
  TEST_EQUAL(ms1[2].getRT(), 14.0)
  TEST_EQUAL(ms1[0].getIntensity(), 3.0f)
  TEST_EQUAL(ms1[1].getIntensity(), 4.0f)
  TEST_EQUAL(ms1[2].getIntensity(), 4.0f)

  const auto all = exp.calculateTIC(2.0f, 0);
  TEST_EQUAL(all.size(), 3)
  ABORT_IF(all.size() != 3)
  TEST_EQUAL(all[0].getIntensity(), 5.0f)
  TEST_EQUAL(all[1].getIntensity(), 6.0f)
  TEST_EQUAL(all[2].getIntensity(), 4.0f)

  const auto ms2 = exp.calculateTIC(2.0f, 2);
  TEST_EQUAL(ms2.size(), 1)
  ABORT_IF(ms2.size() != 1)
  TEST_EQUAL(ms2[0].getRT(), 11.0)
  TEST_EQUAL(ms2[0].getIntensity(), 4.0f)
  TEST_TRUE(exp.calculateTIC(2.0f, 3).empty())
  TEST_TRUE(MSExperiment().calculateTIC(2.0f).empty())
}
END_SECTION

START_SECTION( std::ostream& operator<<(std::ostream& os, const MSExperiment& chrom)) 
{
  PeakMap tmp;
  tmp.getContacts().resize(1);
  tmp.getContacts()[0].setFirstName("Name");
  tmp.resize(1);
  Peak1D p;
  p.setMZ(5.0);
  tmp[0].push_back(p);
  p.setMZ(10.77);
  tmp[0].push_back(p);

  MSChromatogram a;
  MSChromatogram::PeakType peak;
  peak.getPosition()[0] = 47.11;
  a.push_back(peak);
  tmp.addChromatogram(a);

  std::ostringstream os;
  os << tmp;

  TEST_EQUAL(StringUtils::hasSubstring(os.str(), "MSEXPERIMENT BEGIN"), true);
  TEST_EQUAL(StringUtils::hasSubstring(os.str(), "MSSPECTRUM BEGIN"), true);
  TEST_EQUAL(StringUtils::hasSubstring(os.str(), "MSCHROMATOGRAM BEGIN"), true);
  TEST_EQUAL(StringUtils::hasSubstring(os.str(), "47.11"), true);
  TEST_EQUAL(StringUtils::hasSubstring(os.str(), "10.77"), true);
}
END_SECTION

START_SECTION((template<class MzReductionFunctionType> std::vector<std::vector<MSExperiment::CoordinateType>> aggregate(const std::vector<std::pair<RangeMZ, RangeRT>>& mz_rt_ranges, unsigned int ms_level, MzReductionFunctionType func_mz_reduction) const))
{
    // Create test experiment with known data
    PeakMap exp;
    exp.resize(4);

    // First spectrum (MS1) at RT=1.0
    exp[0] = MSSpectrum{
        {100.0, 1000.0},
        {200.0, 2000.0},
        {300.0, 3000.0}
    };    
    exp[0].setRT(1.0);
    exp[0].setMSLevel(1);

    // Second spectrum (MS2) at RT=2.0
    exp[1] = MSSpectrum{
      {150.0, 1500.0},
      {250.0, 2500.0}
    };
    exp[1].setRT(2.0);
    exp[1].setMSLevel(2);

    // Third spectrum (MS1) at RT=3.0
    exp[2] = MSSpectrum{
        {100.0, 1100.0},
        {200.0, 2100.0},
        {300.0, 3100.0}
    };
    exp[2].setRT(3.0);
    exp[2].setMSLevel(1);

    // Fourth spectrum (MS1) at RT=4.0
    exp[3] = MSSpectrum{
        {100.0, 1200.0},
        {200.0, 2200.0},
        {300.0, 3200.0}
    };
    exp[3].setRT(4.0);
    exp[3].setMSLevel(1);

    exp.updateRanges();

    // Test: Normal case - MS1 spectra
    {
        std::vector<std::pair<RangeMZ, RangeRT>> ranges;
        // Range 1: covers first peak of first and third spectrum
        ranges.push_back(std::make_pair(
            RangeMZ(90.0, 110.0),
            RangeRT(0.0, 3.5)
        ));
        // Range 2: covers second peak of all MS1 spectra
        ranges.push_back(std::make_pair(
            RangeMZ(190.0, 210.0),
            RangeRT(0.0, 5.0)
        ));

        // Simple intensity reduction function
        auto result = exp.aggregate(ranges, 1, 
          [](MSSpectrum::ConstIterator begin_it, MSSpectrum::ConstIterator /*end_it*/)->double // return first intensity of peaks in m/z range 
          { 
            return begin_it->getIntensity();
          });

        // Check results
        TEST_EQUAL(result.size(), 2);
        
        // Check Range 1 results
        TEST_EQUAL(result[0].size(), 2);  // Should cover 2 spectra
        TEST_EQUAL(result[0][0], 1000.0); // First spectrum intensity
        TEST_EQUAL(result[0][1], 1100.0); // Third spectrum intensity
        
        // Check Range 2 results
        TEST_EQUAL(result[1].size(), 3);   // Should cover 3 spectra
        TEST_EQUAL(result[1][0], 2000.0);  // First spectrum intensity
        TEST_EQUAL(result[1][1], 2100.0);  // Third spectrum intensity
        TEST_EQUAL(result[1][2], 2200.0);  // Fourth spectrum intensity
    }

    // Test 4: MS2 spectra
    {
        std::vector<std::pair<RangeMZ, RangeRT>> ranges;
        ranges.push_back(std::make_pair(
            RangeMZ(140.0, 160.0),
            RangeRT(1.5, 2.5)
        ));

        auto result = exp.aggregate(ranges, 2, 
          [](const MSSpectrum::ConstIterator begin_it, const MSSpectrum::ConstIterator /*end_it*/)->double // return first intensity of peaks in m/z range 
          { 
            return begin_it->getIntensity();
          });

        TEST_EQUAL(result.size(), 1);
        TEST_EQUAL(result[0].size(), 1);
        TEST_EQUAL(result[0][0], 1500.0);
    }

    // Test 5: Complex reduction function (average intensity)
    {
        std::vector<std::pair<RangeMZ, RangeRT>> ranges;
        ranges.push_back(std::make_pair(
            RangeMZ(90.0, 310.0),  // Covers all peaks
            RangeRT(0.0, 5.0)      // Covers all spectra
        ));

        // mean intensity in m/z range
        auto result = exp.aggregate(ranges, 1, 
            [](const MSSpectrum::ConstIterator begin_it, const MSSpectrum::ConstIterator end_it) 
            { 
                if (begin_it == end_it) return 0.0; // Check for empty range before accumulation

                double acc = std::accumulate(begin_it, end_it, 0.0, 
                    [](double a, const Peak1D& b) { return a + b.getIntensity(); });

                return acc / static_cast<double>(std::distance(begin_it, end_it));
            });
        TEST_EQUAL(result.size(), 1);
        TEST_EQUAL(result[0].size(), 3);
        TEST_REAL_SIMILAR(result[0][0], 2000.0);  // Average of first spectrum
        TEST_REAL_SIMILAR(result[0][1], 2100.0);  // Average of third spectrum
        TEST_REAL_SIMILAR(result[0][2], 2200.0);  // Average of fourth spectrum
    }
}
END_SECTION

START_SECTION((void get2DPeakDataPerSpectrum(CoordinateType min_rt, CoordinateType max_rt, CoordinateType min_mz, CoordinateType max_mz, Size ms_level, std::vector<float>& rt, std::vector<std::vector<float>>& mz, std::vector<std::vector<float>>& intensity) const))
{
  MSExperiment exp;
  
  // Create test spectra using initializer lists
  MSSpectrum s1{
    {100.0, 1000.0},
    {200.0, 2000.0}
  };
  s1.setRT(1.0);
  s1.setMSLevel(1);
  
  MSSpectrum s2{
    {150.0, 1500.0},
    {250.0, 2500.0}
  };
  s2.setRT(2.0);
  s2.setMSLevel(1);
  
  MSSpectrum s3{
    {175.0, 1750.0}
  };
  s3.setRT(3.0);
  s3.setMSLevel(2);
  
  exp.addSpectrum(s1);
  exp.addSpectrum(s2);
  exp.addSpectrum(s3);
  
  // Test 1: Full range, MS level 1
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity;
    exp.get2DPeakDataPerSpectrum(0.0, 4.0, 0.0, 300.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 2)
    TEST_EQUAL(mz.size(), 2)
    TEST_EQUAL(intensity.size(), 2)
    
    // Check first spectrum
    TEST_REAL_SIMILAR(rt[0], 1.0)
    TEST_EQUAL(mz[0].size(), 2)
    TEST_REAL_SIMILAR(mz[0][0], 100.0)
    TEST_REAL_SIMILAR(mz[0][1], 200.0)
    TEST_REAL_SIMILAR(intensity[0][0], 1000.0)
    TEST_REAL_SIMILAR(intensity[0][1], 2000.0)
    
    // Check second spectrum
    TEST_REAL_SIMILAR(rt[1], 2.0)
    TEST_EQUAL(mz[1].size(), 2)
    TEST_REAL_SIMILAR(mz[1][0], 150.0)
    TEST_REAL_SIMILAR(mz[1][1], 250.0)
    TEST_REAL_SIMILAR(intensity[1][0], 1500.0)
    TEST_REAL_SIMILAR(intensity[1][1], 2500.0)
  }
  
  // Test 2: Limited RT range
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity;
    exp.get2DPeakDataPerSpectrum(1.5, 2.5, 0.0, 300.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_REAL_SIMILAR(rt[0], 2.0)
  }
  
  // Test 3: Limited MZ range
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity;
    exp.get2DPeakDataPerSpectrum(0.0, 4.0, 120.0, 180.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_REAL_SIMILAR(rt[0], 2.0)
    TEST_EQUAL(mz[0].size(), 1)
    TEST_REAL_SIMILAR(mz[0][0], 150.0)
  }
  
  // Test 4: MS level 2
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity;
    exp.get2DPeakDataPerSpectrum(0.0, 4.0, 0.0, 300.0, 2, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_REAL_SIMILAR(rt[0], 3.0)
    TEST_EQUAL(mz[0].size(), 1)
    TEST_REAL_SIMILAR(mz[0][0], 175.0)
    TEST_REAL_SIMILAR(intensity[0][0], 1750.0)
  }
  
  // Test 5: Empty range
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity;
    exp.get2DPeakDataPerSpectrum(5.0, 6.0, 0.0, 300.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.empty(), true)
    TEST_EQUAL(mz.empty(), true)
    TEST_EQUAL(intensity.empty(), true)
  }
}
END_SECTION

START_SECTION((void get2DPeakDataIMPerSpectrum(CoordinateType min_rt, CoordinateType max_rt, CoordinateType min_mz, CoordinateType max_mz, Size ms_level, std::vector<float>& rt, std::vector<std::vector<float>>& mz, std::vector<std::vector<float>>& intensity, std::vector<std::vector<float>>& ion_mobility) const))
{
  MSExperiment exp;
  
  // Create test spectra with ion mobility data
  MSSpectrum s1{
    {100.0, 1000.0},
    {200.0, 2000.0}
  };
  s1.setRT(1.0);
  s1.setMSLevel(1);
  DataArrays::FloatDataArray im1;
  im1.setName(Constants::UserParam::ION_MOBILITY);
  im1.push_back(0.8f);  // IM value for first peak
  im1.push_back(1.2f);  // IM value for second peak
  im1.setMetaValue("unit", "millisecond");
  s1.getFloatDataArrays().push_back(im1);

  MSSpectrum s2{
    {150.0, 1500.0},
    {250.0, 2500.0}
  };
  s2.setRT(2.0);
  s2.setMSLevel(1);
  DataArrays::FloatDataArray im2;
  im2.setName(Constants::UserParam::ION_MOBILITY);
  im2.push_back(1.5f);  // IM value for first peak
  im2.push_back(2.0f);  // IM value for second peak
  im2.setMetaValue("unit", "millisecond");
  s2.getFloatDataArrays().push_back(im2);

  MSSpectrum s3{
    {175.0, 1750.0}
  };
  s3.setRT(3.0);
  s3.setMSLevel(2);
  DataArrays::FloatDataArray im3;
  im3.setName(Constants::UserParam::ION_MOBILITY);
  im3.push_back(1.8f);  // IM value for single peak
  im3.setMetaValue("unit", "millisecond");
  s3.getFloatDataArrays().push_back(im3);
  
  exp.addSpectrum(s1);
  exp.addSpectrum(s2);
  exp.addSpectrum(s3);
  
  // Test 1: Full range, MS level 1
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity, ion_mobility;
    exp.get2DPeakDataIMPerSpectrum(0.0, 4.0, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 2)
    TEST_EQUAL(mz.size(), 2)
    TEST_EQUAL(intensity.size(), 2)
    TEST_EQUAL(ion_mobility.size(), 2)
    
    // Check first spectrum
    TEST_REAL_SIMILAR(rt[0], 1.0)
    TEST_EQUAL(mz[0].size(), 2)
    TEST_REAL_SIMILAR(mz[0][0], 100.0)
    TEST_REAL_SIMILAR(mz[0][1], 200.0)
    TEST_REAL_SIMILAR(intensity[0][0], 1000.0)
    TEST_REAL_SIMILAR(intensity[0][1], 2000.0)
    TEST_REAL_SIMILAR(ion_mobility[0][0], 0.8)
    TEST_REAL_SIMILAR(ion_mobility[0][1], 1.2)
    
    // Check second spectrum
    TEST_REAL_SIMILAR(rt[1], 2.0)
    TEST_EQUAL(mz[1].size(), 2)
    TEST_REAL_SIMILAR(mz[1][0], 150.0)
    TEST_REAL_SIMILAR(mz[1][1], 250.0)
    TEST_REAL_SIMILAR(intensity[1][0], 1500.0)
    TEST_REAL_SIMILAR(intensity[1][1], 2500.0)
    TEST_REAL_SIMILAR(ion_mobility[1][0], 1.5)
    TEST_REAL_SIMILAR(ion_mobility[1][1], 2.0)
  }
  
  // Test 2: Limited RT range
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity, ion_mobility;
    exp.get2DPeakDataIMPerSpectrum(1.5, 2.5, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_EQUAL(ion_mobility.size(), 1)
    TEST_REAL_SIMILAR(rt[0], 2.0)
    TEST_EQUAL(ion_mobility[0].size(), 2)
    TEST_REAL_SIMILAR(ion_mobility[0][0], 1.5)
    TEST_REAL_SIMILAR(ion_mobility[0][1], 2.0)
  }
  
  // Test 3: Limited MZ range
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity, ion_mobility;
    exp.get2DPeakDataIMPerSpectrum(0.0, 4.0, 120.0, 180.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_EQUAL(ion_mobility.size(), 1)
    TEST_REAL_SIMILAR(rt[0], 2.0)
    TEST_EQUAL(mz[0].size(), 1)
    TEST_REAL_SIMILAR(mz[0][0], 150.0)
    TEST_REAL_SIMILAR(ion_mobility[0][0], 1.5)
  }
  
  // Test 4: MS level 2
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity, ion_mobility;
    exp.get2DPeakDataIMPerSpectrum(0.0, 4.0, 0.0, 300.0, 2, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_EQUAL(ion_mobility.size(), 1)
    TEST_REAL_SIMILAR(rt[0], 3.0)
    TEST_EQUAL(mz[0].size(), 1)
    TEST_REAL_SIMILAR(mz[0][0], 175.0)
    TEST_REAL_SIMILAR(intensity[0][0], 1750.0)
    TEST_REAL_SIMILAR(ion_mobility[0][0], 1.8)
  }
  
  // Test 5: Empty range
  {
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity, ion_mobility;
    exp.get2DPeakDataIMPerSpectrum(5.0, 6.0, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.empty(), true)
    TEST_EQUAL(mz.empty(), true)
    TEST_EQUAL(intensity.empty(), true)
    TEST_EQUAL(ion_mobility.empty(), true)
  }

  // Test 6: Spectrum without ion mobility data
  {
    MSExperiment exp_no_im;
    MSSpectrum s_no_im{
      {100.0, 1000.0},
      {200.0, 2000.0}
    };
    s_no_im.setRT(1.0);
    s_no_im.setMSLevel(1);
    exp_no_im.addSpectrum(s_no_im);
    
    std::vector<float> rt;
    std::vector<std::vector<float>> mz, intensity, ion_mobility;
    exp_no_im.get2DPeakDataIMPerSpectrum(0.0, 4.0, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    TEST_EQUAL(ion_mobility.size(), 1)
    TEST_EQUAL(ion_mobility[0].size(), 2)
    TEST_REAL_SIMILAR(ion_mobility[0][0], -1.0)  // Should return -1.0 for missing IM data
    TEST_REAL_SIMILAR(ion_mobility[0][1], -1.0)
  }
}
END_SECTION

START_SECTION((void get2DPeakData(CoordinateType min_rt, CoordinateType max_rt, CoordinateType min_mz, CoordinateType max_mz, std::vector<float>& rt, std::vector<float>& mz, std::vector<float>& intensity) const))
{
  MSExperiment exp;
  
  // Create test spectra
  MSSpectrum s1{
    {100.0, 1000.0},
    {200.0, 2000.0}
  };
  s1.setRT(1.0);
  s1.setMSLevel(1);
  
  MSSpectrum s2{
    {150.0, 1500.0},
    {250.0, 2500.0}
  };
  s2.setRT(2.0);
  s2.setMSLevel(1);
  
  exp.addSpectrum(s1);
  exp.addSpectrum(s2);
  
  // Test 1: Full range
  {
    std::vector<float> rt, mz, intensity;
    exp.get2DPeakData(0.0, 4.0, 0.0, 300.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 4)
    TEST_EQUAL(mz.size(), 4)
    TEST_EQUAL(intensity.size(), 4)
    
    // Check all peaks in order
    TEST_REAL_SIMILAR(rt[0], 1.0)
    TEST_REAL_SIMILAR(mz[0], 100.0)
    TEST_REAL_SIMILAR(intensity[0], 1000.0)
    
    TEST_REAL_SIMILAR(rt[1], 1.0)
    TEST_REAL_SIMILAR(mz[1], 200.0)
    TEST_REAL_SIMILAR(intensity[1], 2000.0)
    
    TEST_REAL_SIMILAR(rt[2], 2.0)
    TEST_REAL_SIMILAR(mz[2], 150.0)
    TEST_REAL_SIMILAR(intensity[2], 1500.0)
    
    TEST_REAL_SIMILAR(rt[3], 2.0)
    TEST_REAL_SIMILAR(mz[3], 250.0)
    TEST_REAL_SIMILAR(intensity[3], 2500.0)
  }
  
  // Test 2: Limited RT range
  {
    std::vector<float> rt, mz, intensity;
    exp.get2DPeakData(1.5, 2.5, 0.0, 300.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 2)
    TEST_EQUAL(mz.size(), 2)
    TEST_EQUAL(intensity.size(), 2)
    
    TEST_REAL_SIMILAR(rt[0], 2.0)
    TEST_REAL_SIMILAR(mz[0], 150.0)
    TEST_REAL_SIMILAR(intensity[0], 1500.0)
  }
  
  // Test 3: Limited MZ range
  {
    std::vector<float> rt, mz, intensity;
    exp.get2DPeakData(0.0, 4.0, 120.0, 180.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.size(), 1)
    TEST_EQUAL(mz.size(), 1)
    TEST_EQUAL(intensity.size(), 1)
    
    TEST_REAL_SIMILAR(rt[0], 2.0)
    TEST_REAL_SIMILAR(mz[0], 150.0)
    TEST_REAL_SIMILAR(intensity[0], 1500.0)
  }
  
  // Test 4: Empty range
  {
    std::vector<float> rt, mz, intensity;
    exp.get2DPeakData(5.0, 6.0, 0.0, 300.0, 1, rt, mz, intensity);
    
    TEST_EQUAL(rt.empty(), true)
    TEST_EQUAL(mz.empty(), true)
    TEST_EQUAL(intensity.empty(), true)
  }
}
END_SECTION

START_SECTION((std::vector<std::vector<MSExperiment::CoordinateType>> aggregateFromMatrix(const Matrix<double>& ranges, unsigned int ms_level, const std::string& mz_agg) const))
{
    // Create test experiment with known data
    MSExperiment exp;
    exp.resize(4);

    // First spectrum (MS1) at RT=1.0
    exp[0] = MSSpectrum{
        {100.0, 1000.0},
        {200.0, 2000.0},
        {300.0, 3000.0}
    };    
    exp[0].setRT(1.0);
    exp[0].setMSLevel(1);

    // Second spectrum (MS2) at RT=2.0
    exp[1] = MSSpectrum{
      {150.0, 1500.0},
      {250.0, 2500.0}
    };
    exp[1].setRT(2.0);
    exp[1].setMSLevel(2);

    // Third spectrum (MS1) at RT=3.0
    exp[2] = MSSpectrum{
        {100.0, 1100.0},
        {200.0, 2100.0},
        {300.0, 3100.0}
    };
    exp[2].setRT(3.0);
    exp[2].setMSLevel(1);

    // Fourth spectrum (MS1) at RT=4.0
    exp[3] = MSSpectrum{
        {100.0, 1200.0},
        {200.0, 2200.0},
        {300.0, 3200.0}
    };
    exp[3].setRT(4.0);
    exp[3].setMSLevel(1);

    exp.updateRanges();

    // Test 1: Sum aggregation for MS1 spectra
    {
        Matrix<double> ranges(2, 4); // two rt-mz ranges, four columns with min_mz, max_mz, min_rt, max_rt
        // Range 1: m/z 90-110, RT 0-3.5 (covers first and third spectra)
        ranges(0, 0) = 90.0;  ranges(0, 1) = 110.0;
        ranges(0, 2) = 0.0;   ranges(0, 3) = 3.5;

        // Range 2: m/z 190-210, RT 0-5.0 (covers first, third, and fourth spectra)
        ranges(1, 0) = 190.0; ranges(1, 1) = 210.0;
        ranges(1, 2) = 0.0;   ranges(1, 3) = 5.0;

        auto result = exp.aggregateFromMatrix(ranges, 1, "sum");

        // Check results
        TEST_EQUAL(result.size(), 2);

        // Check Range 1 results
        TEST_EQUAL(result[0].size(), 2);  // Should cover 2 spectra (1 and 3)
        TEST_EQUAL(result[0][0], 1000.0); // First spectrum intensity RT = 1.0
        TEST_EQUAL(result[0][1], 1100.0); // Third spectrum intensity RT = 3.0

        // Check Range 2 results
        TEST_EQUAL(result[1].size(), 3);   // Should cover 3 spectra (1, 3, and 4)
        TEST_EQUAL(result[1][0], 2000.0);  // First spectrum intensity
        TEST_EQUAL(result[1][1], 2100.0);  // Third spectrum intensity
        TEST_EQUAL(result[1][2], 2200.0);  // Fourth spectrum intensity
    }

    // Test 2: Max aggregation for MS1 spectra
    {
        Matrix<double> ranges(1, 4);
        // Range: m/z 100-300, RT 1-4 (covers first, third, and fourth spectra)
        ranges(0,0) = 100.0; ranges(0,1) = 300.0;
        ranges(0,2) = 1.0;   ranges(0,3) = 4.0;

        auto result = exp.aggregateFromMatrix(ranges, 1, "max");

        // Check results
        TEST_EQUAL(result.size(), 1);
        TEST_EQUAL(result[0].size(), 3);
        TEST_EQUAL(result[0][0], 3000.0); // First spectrum max intensity in range
        TEST_EQUAL(result[0][1], 3100.0); // Third spectrum max intensity in range
        TEST_EQUAL(result[0][2], 3200.0); // Fourth spectrum max intensity in range
    }

    // Test 3: Min aggregation for MS1 spectra
    {
        Matrix<double> ranges(1, 4);
        // Range: m/z 100-300, RT 1-4 (covers first, third, and fourth spectra)
        ranges(0,0) = 100.0; ranges(0,1) = 300.0;
        ranges(0,2) = 1.0;   ranges(0,3) = 4.0;
        auto result = exp.aggregateFromMatrix(ranges, 1, "min");

        // Check results
        TEST_EQUAL(result.size(), 1);
        TEST_EQUAL(result[0].size(), 3);
        TEST_EQUAL(result[0][0], 1000.0); // First spectrum min intensity in range
        TEST_EQUAL(result[0][1], 1100.0); // Third spectrum min intensity in range
        TEST_EQUAL(result[0][2], 1200.0); // Fourth spectrum min intensity in range
    }

    // Test 4: Mean aggregation for MS1 spectra
    {
        Matrix<double> ranges(1, 4);
        // Range: m/z 100-300, RT 0-5 (covers all MS1 spectra)
        ranges(0,0) = 100.0; ranges(0,1) = 300.0;
        ranges(0,2) = 0.0;   ranges(0,3) = 5.0;
        auto result = exp.aggregateFromMatrix(ranges, 1, "mean");

        // Check results
        TEST_EQUAL(result.size(), 1);
        TEST_EQUAL(result[0].size(), 3);
        TEST_REAL_SIMILAR(result[0][0], 2000.0); // First spectrum mean intensity
        TEST_REAL_SIMILAR(result[0][1], 2100.0); // Third spectrum mean intensity
        TEST_REAL_SIMILAR(result[0][2], 2200.0); // Fourth spectrum mean intensity
    }

    // Test 5: Invalid aggregation function
    {
        Matrix<double> ranges(1, 4);
        ranges(0,0) = 100.0; ranges(0,1) = 200.0;
        ranges(0,2) = 1.0;   ranges(0,3) = 2.0;
        TEST_EXCEPTION(Exception::InvalidValue, exp.aggregateFromMatrix(ranges, 1, "invalid_agg"));
    }

    // Test 6: Invalid matrix dimensions (not 4 columns)
    {
        Matrix<double> ranges(1, 3);
        ranges(0,0) = 100.0; ranges(0,1) = 200.0; ranges(0,2) = 1.0;
        TEST_EXCEPTION(Exception::InvalidParameter, exp.aggregateFromMatrix(ranges, 1, "sum"));
    }

    // Test 7: Empty ranges matrix
    {
        Matrix<double> ranges(0, 4); // 0 rows, 4 columns
        auto result = exp.aggregateFromMatrix(ranges, 1, "sum");
        TEST_EQUAL(result.size(), 0);         // Expect an empty result
    }

    // Test 8: No matching spectra for given ms_level
    {
        Matrix<double> ranges(1, 4);
        ranges(0,0) = 100.0; ranges(0,1) = 300.0;
        ranges(0,2) = 0.0;   ranges(0,3) = 5.0;
        auto result = exp.aggregateFromMatrix(ranges, 3, "sum"); // No spectra with MS level 3

        // Failed to extract anything -> empty vector
        TEST_EQUAL(result.size(), 0);
    }

    // Test 9: a NaN upper m/z bound selects no peaks (regression: must not select all peaks after the lower bound)
    {
        MSExperiment nan_exp;
        nan_exp.resize(1);
        nan_exp[0] = MSSpectrum{{100.0, 10.0}, {200.0, 20.0}};
        nan_exp[0].setRT(5.0);
        nan_exp[0].setMSLevel(1);
        Matrix<double> nan_ranges(1, 4);
        nan_ranges(0, 0) = 100.0; nan_ranges(0, 1) = std::numeric_limits<double>::quiet_NaN();
        nan_ranges(0, 2) = 0.0;   nan_ranges(0, 3) = 10.0;
        auto result = nan_exp.aggregateFromMatrix(nan_ranges, 1, "sum");
        TEST_EQUAL(result.size(), 1);
        TEST_EQUAL(result[0].size(), 1);
        TEST_REAL_SIMILAR(result[0][0], 0.0);
    }

}
END_SECTION

START_SECTION((std::vector<MSChromatogram> extractXICsFromMatrix(const Matrix<double>& ranges, unsigned int ms_level, const std::string& mz_agg) const))
{
    // a NaN upper m/z bound selects no peaks (regression: must not select all peaks after the lower bound)
    {
        MSExperiment nan_exp;
        nan_exp.resize(1);
        nan_exp[0] = MSSpectrum{{100.0, 10.0}, {200.0, 20.0}};
        nan_exp[0].setRT(5.0);
        nan_exp[0].setMSLevel(1);
        Matrix<double> nan_ranges(1, 4);
        nan_ranges(0, 0) = 100.0; nan_ranges(0, 1) = std::numeric_limits<double>::quiet_NaN();
        nan_ranges(0, 2) = 0.0;   nan_ranges(0, 3) = 10.0;
        auto xics = nan_exp.extractXICsFromMatrix(nan_ranges, 1, "sum");
        TEST_EQUAL(xics.size(), 1);
        TEST_EQUAL(xics[0].size(), 1);
        TEST_REAL_SIMILAR(xics[0][0].getIntensity(), 0.0);
    }
    // Create test experiment with known data
    MSExperiment exp;
    exp.resize(4);

     // First spectrum (MS1) at RT=1.0
    exp[0] = MSSpectrum{
        {100.0, 1000.0},
        {200.0, 2000.0},
        {300.0, 3000.0}
    };    
    exp[0].setRT(1.0);
    exp[0].setMSLevel(1);

    // Second spectrum (MS2) at RT=2.0
    exp[1] = MSSpectrum{
      {150.0, 1500.0},
      {250.0, 2500.0}
    };
    exp[1].setRT(2.0);
    exp[1].setMSLevel(2);

    // Third spectrum (MS1) at RT=3.0
    exp[2] = MSSpectrum{
        {100.0, 1100.0},
        {200.0, 2100.0},
        {300.0, 3100.0}
    };
    exp[2].setRT(3.0);
    exp[2].setMSLevel(1);

    // Fourth spectrum (MS1) at RT=4.0
    exp[3] = MSSpectrum{
        {100.0, 1200.0},
        {200.0, 2200.0},
        {300.0, 3200.0}
    };
    exp[3].setRT(4.0);
    exp[3].setMSLevel(1);

    exp.updateRanges();

    // Test 1: Sum aggregation for MS1 spectra
    {
        Matrix<double> ranges(2, 4);
        // Range 1: m/z 90-110, RT 0-3.5 (covers first and third spectra)
        ranges(0,0) = 90.0;  ranges(0,1) = 110.0;
        ranges(0,2) = 0.0;   ranges(0,3) = 3.5;
        // Range 2: m/z 190-210, RT 0-5.0 (covers first, third, and fourth spectra)
        ranges(1,0) = 190.0; ranges(1,1) = 210.0;
        ranges(1,2) = 0.0;   ranges(1,3) = 5.0;

        unsigned int ms_level = 1;
        std::string mz_agg = "sum";

        auto result = exp.extractXICsFromMatrix(ranges, ms_level, mz_agg);

        // Check results
        TEST_EQUAL(result.size(), 2);

        // Check Range 1 results
        TEST_EQUAL(result[0].size(), 2);  // Should cover 2 spectra
        TEST_REAL_SIMILAR(result[0][0].getIntensity(), 1000.0); // First spectrum intensity
        TEST_REAL_SIMILAR(result[0][1].getIntensity(), 1100.0); // Third spectrum intensity

        // Check Range 2 results
        TEST_EQUAL(result[1].size(), 3);   // Should cover 3 spectra
        TEST_REAL_SIMILAR(result[1][0].getIntensity(), 2000.0);  // First spectrum intensity
        TEST_REAL_SIMILAR(result[1][1].getIntensity(), 2100.0);  // Third spectrum intensity
        TEST_REAL_SIMILAR(result[1][2].getIntensity(), 2200.0);  // Fourth spectrum intensity
    }

}
END_SECTION

START_SECTION((void get2DPeakDataIM(CoordinateType min_rt, CoordinateType max_rt, CoordinateType min_mz, CoordinateType max_mz, Size ms_level, std::vector<float>& rt, std::vector<float>& mz, std::vector<float>& intensity, std::vector<float>& ion_mobility) const))
{
  MSExperiment exp;
  
  // Create test spectra with ion mobility data
  MSSpectrum s1{
    {100.0, 1000.0},
    {200.0, 2000.0}
  };
  s1.setRT(1.0);
  s1.setMSLevel(1);
  DataArrays::FloatDataArray im1;
  im1.setName(Constants::UserParam::ION_MOBILITY);
  im1.push_back(0.8f);
  im1.push_back(1.2f);
  im1.setMetaValue("unit", "millisecond");
  s1.getFloatDataArrays().push_back(im1);

  MSSpectrum s2{
    {150.0, 1500.0},
    {250.0, 2500.0}
  };
  s2.setRT(2.0);
  s2.setMSLevel(1);
  DataArrays::FloatDataArray im2;
  im2.setName(Constants::UserParam::ION_MOBILITY);
  im2.push_back(1.5f);
  im2.push_back(2.0f);
  im2.setMetaValue("unit", "millisecond");
  s2.getFloatDataArrays().push_back(im2);

  exp.addSpectrum(s1);
  exp.addSpectrum(s2);

  // Test 1: Full range, MS level 1
  {
    std::vector<float> rt, mz, intensity, ion_mobility;
    exp.get2DPeakDataIM(0.0, 4.0, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 4)
    TEST_EQUAL(mz.size(), 4)
    TEST_EQUAL(intensity.size(), 4)
    TEST_EQUAL(ion_mobility.size(), 4)
    
    // Check all peaks in order
    TEST_REAL_SIMILAR(rt[0], 1.0)
    TEST_REAL_SIMILAR(mz[0], 100.0)
    TEST_REAL_SIMILAR(intensity[0], 1000.0)
    TEST_REAL_SIMILAR(ion_mobility[0], 0.8)
    
    TEST_REAL_SIMILAR(rt[1], 1.0)
    TEST_REAL_SIMILAR(mz[1], 200.0)
    TEST_REAL_SIMILAR(intensity[1], 2000.0)
    TEST_REAL_SIMILAR(ion_mobility[1], 1.2)
    
    TEST_REAL_SIMILAR(rt[2], 2.0)
    TEST_REAL_SIMILAR(mz[2], 150.0)
    TEST_REAL_SIMILAR(intensity[2], 1500.0)
    TEST_REAL_SIMILAR(ion_mobility[2], 1.5)
    
    TEST_REAL_SIMILAR(rt[3], 2.0)
    TEST_REAL_SIMILAR(mz[3], 250.0)
    TEST_REAL_SIMILAR(intensity[3], 2500.0)
    TEST_REAL_SIMILAR(ion_mobility[3], 2.0)
  }
  
  // Test 2: Limited RT range
  {
    std::vector<float> rt, mz, intensity, ion_mobility;
    exp.get2DPeakDataIM(1.5, 2.5, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 2)
    TEST_EQUAL(mz.size(), 2)
    TEST_EQUAL(intensity.size(), 2)
    TEST_EQUAL(ion_mobility.size(), 2)
    
    TEST_REAL_SIMILAR(rt[0], 2.0)
    TEST_REAL_SIMILAR(mz[0], 150.0)
    TEST_REAL_SIMILAR(intensity[0], 1500.0)
    TEST_REAL_SIMILAR(ion_mobility[0], 1.5)
  }
  
  // Test 3: Spectrum without ion mobility data
  {
    MSExperiment exp_no_im;
    MSSpectrum s_no_im{
      {100.0, 1000.0},
      {200.0, 2000.0}
    };
    s_no_im.setRT(1.0);
    s_no_im.setMSLevel(1);
    exp_no_im.addSpectrum(s_no_im);
    
    std::vector<float> rt, mz, intensity, ion_mobility;
    exp_no_im.get2DPeakDataIM(0.0, 4.0, 0.0, 300.0, 1, rt, mz, intensity, ion_mobility);
    
    TEST_EQUAL(rt.size(), 2)
    TEST_EQUAL(mz.size(), 2)
    TEST_EQUAL(intensity.size(), 2)
    TEST_EQUAL(ion_mobility.size(), 2)
    TEST_REAL_SIMILAR(ion_mobility[0], -1.0)  // Should return -1.0 for missing IM data
    TEST_REAL_SIMILAR(ion_mobility[1], -1.0)
  }
}
END_SECTION

START_SECTION((template<class MzReductionFunctionType> std::vector<MSChromatogram> extractXICs(const std::vector<std::pair<RangeMZ, RangeRT>>& mz_rt_ranges, unsigned int ms_level, MzReductionFunctionType func_mz_reduction = SumIntensityReduction()) const))
{
    // Create test experiment with known data
    PeakMap exp;
    exp.resize(4);

    // First spectrum (MS1) at RT=1.0
    exp[0] = MSSpectrum{
        {100.0, 1000.0},
        {200.0, 2000.0},
        {300.0, 3000.0}
    };
    exp[0].setRT(1.0);
    exp[0].setMSLevel(1);

    // Second spectrum (MS2) at RT=2.0
    exp[1] = MSSpectrum{
        {150.0, 1500.0},
        {250.0, 2500.0}
    };
    exp[1].setRT(2.0);
    exp[1].setMSLevel(2);

    // Third spectrum (MS1) at RT=3.0
    exp[2] = MSSpectrum{
        {100.0, 1100.0},
        {200.0, 2100.0},
        {300.0, 3100.0}
    };
    exp[2].setRT(3.0);
    exp[2].setMSLevel(1);

    // Fourth spectrum (MS1) at RT=4.0
    exp[3] = MSSpectrum{
        {100.0, 1200.0},
        {200.0, 2200.0},
        {300.0, 3200.0}
    };
    exp[3].setRT(4.0);
    exp[3].setMSLevel(1);

    // Update the ranges of the experiment
    exp.updateRanges();

    // Test 1: Normal case - MS1 spectra using default reduction function
    {
        std::vector<std::pair<RangeMZ, RangeRT>> ranges;
        // Range 1: covers first peak of all MS1 spectra
        ranges.push_back(std::make_pair(
            RangeMZ(90.0, 110.0),
            RangeRT(0.0, 5.0)
        ));
        // Range 2: covers second peak of all MS1 spectra
        ranges.push_back(std::make_pair(
            RangeMZ(190.0, 210.0),
            RangeRT(0.0, 5.0)
        ));

        // Use default reduction function (SumIntensityReduction)
        auto chromatograms = exp.extractXICs(ranges, 1);

        // Check results
        TEST_EQUAL(chromatograms.size(), 2);

        // Check Range 1 chromatogram
        TEST_EQUAL(chromatograms[0].size(), 3); // Should cover 3 spectra
        TEST_REAL_SIMILAR(chromatograms[0][0].getRT(), 1.0);
        TEST_REAL_SIMILAR(chromatograms[0][0].getIntensity(), 1000.0);

        TEST_REAL_SIMILAR(chromatograms[0][1].getRT(), 3.0);
        TEST_REAL_SIMILAR(chromatograms[0][1].getIntensity(), 1100.0);

        TEST_REAL_SIMILAR(chromatograms[0][2].getRT(), 4.0);
        TEST_REAL_SIMILAR(chromatograms[0][2].getIntensity(), 1200.0);

        // Check m/z value of the chromatogram
        TEST_REAL_SIMILAR(chromatograms[0].getProduct().getMZ(), (90.0 + 110.0) / 2.0);

        // Check Range 2 chromatogram
        TEST_EQUAL(chromatograms[1].size(), 3); // Should cover 3 spectra
        TEST_REAL_SIMILAR(chromatograms[1][0].getRT(), 1.0);
        TEST_REAL_SIMILAR(chromatograms[1][0].getIntensity(), 2000.0);

        TEST_REAL_SIMILAR(chromatograms[1][1].getRT(), 3.0);
        TEST_REAL_SIMILAR(chromatograms[1][1].getIntensity(), 2100.0);

        TEST_REAL_SIMILAR(chromatograms[1][2].getRT(), 4.0);
        TEST_REAL_SIMILAR(chromatograms[1][2].getIntensity(), 2200.0);

        // Check m/z value of the chromatogram
        TEST_REAL_SIMILAR(chromatograms[1].getProduct().getMZ(), (190.0 + 210.0) / 2.0);
    }

    // Test 2: MS2 spectra
    {
        std::vector<std::pair<RangeMZ, RangeRT>> ranges;
        ranges.push_back(std::make_pair(
            RangeMZ(140.0, 160.0),
            RangeRT(1.5, 2.5)
        ));

        auto chromatograms = exp.extractXICs(ranges, 2);

        TEST_EQUAL(chromatograms.size(), 1);
        TEST_EQUAL(chromatograms[0].size(), 1);
        TEST_REAL_SIMILAR(chromatograms[0][0].getRT(), 2.0);
        TEST_REAL_SIMILAR(chromatograms[0][0].getIntensity(), 1500.0);

        // Check m/z value of the chromatogram
        TEST_REAL_SIMILAR(chromatograms[0].getProduct().getMZ(), (140.0 + 160.0) / 2.0);
    }

    // Test 3: Custom reduction function (average intensity)
    {
        std::vector<std::pair<RangeMZ, RangeRT>> ranges;
        ranges.push_back(std::make_pair(
            RangeMZ(90.0, 310.0),  // Covers all peaks
            RangeRT(0.0, 5.0)      // Covers all spectra
        ));

        // Mean intensity in m/z range
        auto chromatograms = exp.extractXICs(ranges, 1,
            [](MSSpectrum::ConstIterator begin_it, MSSpectrum::ConstIterator end_it) -> double
            {
                if (begin_it == end_it) return 0.0;

                double acc = std::accumulate(begin_it, end_it, 0.0,
                    [](double a, const Peak1D& b) { return a + b.getIntensity(); });
                return acc / static_cast<double>(std::distance(begin_it, end_it));
            });

        TEST_EQUAL(chromatograms.size(), 1);
        TEST_EQUAL(chromatograms[0].size(), 3);

        TEST_REAL_SIMILAR(chromatograms[0][0].getRT(), 1.0);
        TEST_REAL_SIMILAR(chromatograms[0][0].getIntensity(), 2000.0); // Average of [1000, 2000, 3000]

        TEST_REAL_SIMILAR(chromatograms[0][1].getRT(), 3.0);
        TEST_REAL_SIMILAR(chromatograms[0][1].getIntensity(), 2100.0); // Average of [1100, 2100, 3100]

        TEST_REAL_SIMILAR(chromatograms[0][2].getRT(), 4.0);
        TEST_REAL_SIMILAR(chromatograms[0][2].getIntensity(), 2200.0); // Average of [1200, 2200, 3200]

        // Check m/z value of the chromatogram
        TEST_REAL_SIMILAR(chromatograms[0].getProduct().getMZ(), (90.0 + 310.0) / 2.0);
    }
}
END_SECTION
/////////////////////////////////////////////////////////////
// Tests for dual-range system
/////////////////////////////////////////////////////////////

START_SECTION((const SpectrumRangeManagerType& spectrumRanges() const))
{
  // Create experiment with spectra only
  MSExperiment exp;
  MSSpectrum s;
  Peak1D p;
  
  // Add MS1 spectrum
  s.setMSLevel(1);
  s.setRT(30.0);
  p.getPosition()[0] = 100.0;
  p.setIntensity(1000.0f);
  s.push_back(p);
  exp.addSpectrum(s);
  
  // Add MS2 spectrum
  s.clear(true);
  s.setMSLevel(2);
  s.setRT(35.0);
  p.getPosition()[0] = 200.0;
  p.setIntensity(2000.0f);
  s.push_back(p);
  exp.addSpectrum(s);
  
  // Update ranges
  exp.updateRanges();
  
  // Test general access to spectrum ranges
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMinMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxMZ(), 200.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMinIntensity(), 1000.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxIntensity(), 2000.0);
  
  // Test MS level-specific ranges
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(1).getMinMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(1).getMaxMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(1).getMinIntensity(), 1000.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(1).getMaxIntensity(), 1000.0);

  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(2).getMinMZ(), 200.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(2).getMaxMZ(), 200.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(2).getMinIntensity(), 2000.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(2).getMaxIntensity(), 2000.0);
}
END_SECTION

START_SECTION((const ChromatogramRangeManagerType& chromatogramRanges() const))
{
  // Create experiment with chromatograms only
  MSExperiment exp;
  MSChromatogram chrom;
  ChromatogramPeak cp;
  
  // Add first chromatogram
  cp.setRT(10.0);
  cp.setIntensity(500.0f);
  chrom.push_back(cp);
  cp.setRT(20.0);
  cp.setIntensity(1500.0f);
  chrom.push_back(cp);
  chrom.setMetaValue("product_mz", 305.0);
  exp.addChromatogram(chrom);
  
  // Add second chromatogram
  chrom.clear(true);
  cp.setRT(15.0);
  cp.setIntensity(800.0f);
  chrom.push_back(cp);
  cp.setRT(25.0);
  cp.setIntensity(1800.0f);
  chrom.push_back(cp);
  chrom.setMetaValue("product_mz", 405.0);
  exp.addChromatogram(chrom);
  
  // Update ranges
  exp.updateRanges();
  
  // Test chromatogram ranges
  TEST_REAL_SIMILAR(exp.chromatogramRanges().getMinRT(), 10.0);
  TEST_REAL_SIMILAR(exp.chromatogramRanges().getMaxRT(), 25.0);
  TEST_REAL_SIMILAR(exp.chromatogramRanges().getMinIntensity(), 500.0);
  TEST_REAL_SIMILAR(exp.chromatogramRanges().getMaxIntensity(), 1800.0);
}
END_SECTION

START_SECTION((void updateRanges()))
{
  // Test case 1: Empty experiment
  {
    MSExperiment exp;
    exp.updateRanges();
    
    // Check that all ranges are empty
    TEST_TRUE(exp.spectrumRanges().hasRange() == HasRangeType::NONE);
    TEST_TRUE(exp.chromatogramRanges().hasRange() == HasRangeType::NONE);
    TEST_TRUE(exp.combinedRanges().hasRange() == HasRangeType::NONE);
  }
  
  // Test case 2: Experiment with only spectra
  {
    MSExperiment exp;
    MSSpectrum s;
    Peak1D p;
    
    // Add MS1 spectrum
    s.setMSLevel(1);
    s.setRT(30.0);
    p.getPosition()[0] = 100.0;
    p.setIntensity(1000.0f);
    s.push_back(p);
    exp.addSpectrum(s);
    
    exp.updateRanges();
    
    // Check spectrum ranges are correct
    TEST_EQUAL(exp.spectrumRanges().hasRange(), HasRangeType::SOME);
    TEST_REAL_SIMILAR(exp.spectrumRanges().getMinMZ(), 100.0);
    TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxMZ(), 100.0);
    
    // Check chromatogram ranges are empty
    TEST_EQUAL(exp.chromatogramRanges().hasRange(), HasRangeType::NONE);
    
    // Check combined ranges match spectrum ranges
    TEST_EQUAL(exp.combinedRanges().hasRange(), HasRangeType::SOME);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinMZ(), 100.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxMZ(), 100.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinRT(), 30.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxRT(), 30.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinIntensity(), 1000.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxIntensity(), 1000.0);
  }
  
  // Test case 3: Experiment with only chromatograms
  {
    MSExperiment exp;
    MSChromatogram chrom;
    ChromatogramPeak cp;
    
    cp.setRT(10.0);
    cp.setIntensity(500.0f);
    chrom.push_back(cp);
    cp.setRT(20.0);
    cp.setIntensity(1500.0f);
    chrom.push_back(cp);
    chrom.setMetaValue("product_mz", 305.0);
    exp.addChromatogram(chrom);
    
    exp.updateRanges();
    
    // Check spectrum ranges are empty
    TEST_EQUAL(exp.spectrumRanges().hasRange(), HasRangeType::NONE);
    
    // Check chromatogram ranges are correct
    TEST_EQUAL(exp.chromatogramRanges().hasRange(), HasRangeType::ALL);
    TEST_REAL_SIMILAR(exp.chromatogramRanges().getMinRT(), 10.0);
    TEST_REAL_SIMILAR(exp.chromatogramRanges().getMaxRT(), 20.0);
    
    // Check combined ranges match chromatogram ranges
    TEST_EQUAL(exp.combinedRanges().hasRange(), HasRangeType::SOME);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinRT(), 10.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxRT(), 20.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinIntensity(), 500.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxIntensity(), 1500.0);
  }
  
  // Test case 4: Experiment with both spectra and chromatograms
  {
    MSExperiment exp;
    
    // Add spectrum
    MSSpectrum s;
    Peak1D p;
    s.setMSLevel(1);
    s.setRT(30.0);
    p.getPosition()[0] = 100.0;
    p.setIntensity(1000.0f);
    s.push_back(p);
    exp.addSpectrum(s);
    
    // Add chromatogram
    MSChromatogram chrom;
    ChromatogramPeak cp;
    cp.setRT(10.0);
    cp.setIntensity(500.0f);
    chrom.push_back(cp);
    cp.setRT(20.0);
    cp.setIntensity(1500.0f);
    chrom.push_back(cp);
    chrom.setMetaValue("product_mz", 305.0);
    exp.addChromatogram(chrom);
    
    exp.updateRanges();
    
    // Check spectrum ranges are correct
    TEST_EQUAL(exp.spectrumRanges().hasRange(), HasRangeType::SOME);
    TEST_REAL_SIMILAR(exp.spectrumRanges().getMinMZ(), 100.0);
    TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxMZ(), 100.0);
    TEST_REAL_SIMILAR(exp.spectrumRanges().getMinIntensity(), 1000.0);
    TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxIntensity(), 1000.0);
    
    // Check chromatogram ranges are correct
    TEST_EQUAL(exp.chromatogramRanges().hasRange(), HasRangeType::ALL);
    TEST_REAL_SIMILAR(exp.chromatogramRanges().getMinRT(), 10.0);
    TEST_REAL_SIMILAR(exp.chromatogramRanges().getMaxRT(), 20.0);
    TEST_REAL_SIMILAR(exp.chromatogramRanges().getMinIntensity(), 500.0);
    TEST_REAL_SIMILAR(exp.chromatogramRanges().getMaxIntensity(), 1500.0);
    
    // Check combined ranges encompass both spectrum and chromatogram ranges
    TEST_EQUAL(exp.combinedRanges().hasRange(), HasRangeType::SOME);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinMZ(), 0.0); // TODO: Why 0? precursor m/z not set?
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxMZ(), 100.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinRT(), 10.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxRT(), 30.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMinIntensity(), 500.0);
    TEST_REAL_SIMILAR(exp.combinedRanges().getMaxIntensity(), 1500.0);
  }

  // Create experiment with multiple MS levels
  MSExperiment exp;
  MSSpectrum s;
  Peak1D p;
  
  // Add MS1 spectrum
  s.setMSLevel(1);
  s.setRT(30.0);
  p.getPosition()[0] = 100.0;
  p.setIntensity(1000.0f);
  s.push_back(p);
  exp.addSpectrum(s);
  
  // Add MS2 spectrum
  s.clear(true);
  s.setMSLevel(2);
  s.setRT(35.0);
  p.getPosition()[0] = 200.0;
  p.setIntensity(2000.0f);
  s.push_back(p);
  exp.addSpectrum(s);
  
  // Add MS3 spectrum
  s.clear(true);
  s.setMSLevel(3);
  s.setRT(40.0);
  p.getPosition()[0] = 300.0;
  p.setIntensity(3000.0f);
  s.push_back(p);
  exp.addSpectrum(s);
  
  // Now update all ranges
  exp.updateRanges();
  
  // Check all MS levels have correct ranges
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(1).getMinMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(1).getMaxMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(2).getMinMZ(), 200.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(2).getMaxMZ(), 200.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(3).getMinMZ(), 300.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().byMSLevel(3).getMaxMZ(), 300.0);

  // Check general ranges reflect all spectra
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMinMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxMZ(), 300.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMinIntensity(), 1000.0);
  TEST_REAL_SIMILAR(exp.spectrumRanges().getMaxIntensity(), 3000.0);
}
END_SECTION

START_SECTION((Backward compatibility tests))
{
  // Create experiment with both spectra and chromatograms
  MSExperiment exp;
  
  // Add spectrum
  MSSpectrum s;
  Peak1D p;
  s.setMSLevel(1);
  s.setRT(30.0);
  p.getPosition()[0] = 100.0;
  p.setIntensity(1000.0f);
  s.push_back(p);
  s.setDriftTime(50.0);
  exp.addSpectrum(s);
  
  // Add chromatogram
  MSChromatogram chrom;
  ChromatogramPeak cp;
  cp.setRT(10.0);
  cp.setIntensity(500.0f);
  chrom.push_back(cp);
  cp.setRT(20.0);
  cp.setIntensity(1500.0f);
  chrom.push_back(cp);
  chrom.setMetaValue("product_mz", 305.0);
  exp.addChromatogram(chrom);
  
  exp.updateRanges();
  
  // Test backward compatibility methods
  TEST_REAL_SIMILAR(exp.getMinRT(), 10.0);
  TEST_REAL_SIMILAR(exp.getMaxRT(), 30.0);
  TEST_REAL_SIMILAR(exp.getMinMZ(), 0.0); // TODO: Why 0? precursor m/z not set?
  TEST_REAL_SIMILAR(exp.getMaxMZ(), 100.0);
  TEST_REAL_SIMILAR(exp.getMinIntensity(), 500.0);
  TEST_REAL_SIMILAR(exp.getMaxIntensity(), 1500.0);
  TEST_REAL_SIMILAR(exp.getMinMobility(), 50.0);
  TEST_REAL_SIMILAR(exp.getMaxMobility(), 50.0);
  
  // Verify that backward compatibility methods access combined ranges
  TEST_REAL_SIMILAR(exp.getMinRT(), exp.combinedRanges().getMinRT());
  TEST_REAL_SIMILAR(exp.getMaxRT(), exp.combinedRanges().getMaxRT());
  TEST_REAL_SIMILAR(exp.getMinMZ(), exp.combinedRanges().getMinMZ());
  TEST_REAL_SIMILAR(exp.getMaxMZ(), exp.combinedRanges().getMaxMZ());
  TEST_REAL_SIMILAR(exp.getMinIntensity(), exp.combinedRanges().getMinIntensity());
  TEST_REAL_SIMILAR(exp.getMaxIntensity(), exp.combinedRanges().getMaxIntensity());
  TEST_REAL_SIMILAR(exp.getMinMobility(), exp.combinedRanges().getMinMobility());
  TEST_REAL_SIMILAR(exp.getMaxMobility(), exp.combinedRanges().getMaxMobility());
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST


