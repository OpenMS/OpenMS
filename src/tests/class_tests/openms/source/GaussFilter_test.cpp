// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Eva Lange $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/PROCESSING/SMOOTHING/GaussFilter.h>
///////////////////////////

#include <OpenMS/KERNEL/Peak2D.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSChromatogram.h>
#include <OpenMS/KERNEL/Mobilogram.h>

START_TEST(GaussFilter<D>, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;

GaussFilter* dgauss_ptr = nullptr;
GaussFilter* dgauss_nullPointer = nullptr;

START_SECTION((GaussFilter()))
  dgauss_ptr = new GaussFilter;
  TEST_NOT_EQUAL(dgauss_ptr, dgauss_nullPointer)
END_SECTION

START_SECTION((virtual ~GaussFilter()))
    delete dgauss_ptr;
END_SECTION

START_SECTION((template <typename PeakType> void filter(MSSpectrum& spectrum)))
  MSSpectrum spectrum;
  spectrum.resize(5);

  MSSpectrum::Iterator it = spectrum.begin();
  for (Size i=0; i<5; ++i, ++it)
  {
    it->setIntensity(1.0f);
    it->setMZ(500.0+0.2*i);
  }

  GaussFilter gauss;
  Param param;
  param.setValue( "gaussian_width", 1.0);
  gauss.setParameters(param);
  gauss.filter(spectrum);
  it=spectrum.begin();
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  
  // We don't throw exceptions anymore... just issue warnings 
  //test exception when the width is too small
  //param.setValue( "gaussian_width", 0.1);
  //gauss.setParameters(param);
  //TEST_EXCEPTION(Exception::IllegalArgument,gauss.filter(spectrum))
END_SECTION 

START_SECTION((template <typename PeakType> void filter(MSChromatogram<PeakType>& chromatogram)))
  MSChromatogram chromatogram;
  chromatogram.resize(5);

  MSChromatogram::Iterator it = chromatogram.begin();
  for (Size i = 0; i < 5; ++i, ++it)
  {
    it->setIntensity(1.0f);
    it->setRT(500.0 + 0.2*i);
  }

  GaussFilter gauss;
  Param param;
  param.setValue( "gaussian_width", 1.0);
  gauss.setParameters(param);
  gauss.filter(chromatogram);
  it=chromatogram.begin();
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  ++it;
  TEST_REAL_SIMILAR(it->getIntensity(),1.0)
  
END_SECTION 

START_SECTION((template <typename PeakType> void filterExperiment(MSExperiment<PeakType>& map)))
  PeakMap exp;
  exp.resize(4);
  
  Peak1D p;
  for (Size i=0; i<9; ++i)
  {
    p.setIntensity(0.0f);
    p.setMZ(500.0+0.03*i);
    if (i==3)
    {
      p.setIntensity(1.0f);
    }
    if (i==4)
    {
      p.setIntensity(0.8f);
    }
    if (i==5)
    {
      p.setIntensity(1.2f);
    }
    exp[0].push_back(p);
    exp[1].push_back(p);
  }
  exp[2].push_back(p);
  
  //test exception
  GaussFilter gauss;
  Param param;
  
  //real test
  TOLERANCE_ABSOLUTE(0.01)
  param.setValue("gaussian_width", 0.2);
  gauss.setParameters(param);
  gauss.filterExperiment(exp);
  
  TEST_EQUAL(exp.size(),4)
  TEST_EQUAL(exp[0].size(),9)
  TEST_EQUAL(exp[1].size(),9)
  TEST_EQUAL(exp[2].size(),1)
  TEST_EQUAL(exp[3].size(),0)

  TEST_REAL_SIMILAR(exp[0][0].getIntensity(),0.000734827)  
  TEST_REAL_SIMILAR(exp[0][1].getIntensity(),0.0317556423004)
  TEST_REAL_SIMILAR(exp[0][2].getIntensity(),0.258725865272)
  TEST_REAL_SIMILAR(exp[0][3].getIntensity(),0.697915034362)
  TEST_REAL_SIMILAR(exp[0][4].getIntensity(),0.8963)
  TEST_REAL_SIMILAR(exp[0][5].getIntensity(),0.78835358304)
  TEST_REAL_SIMILAR(exp[0][6].getIntensity(),0.305943908347)
  TEST_REAL_SIMILAR(exp[0][7].getIntensity(),0.0380381081326)
  TEST_REAL_SIMILAR(exp[0][8].getIntensity(),0.000881793)

  TEST_REAL_SIMILAR(exp[1][0].getIntensity(),0.000734827)  
  TEST_REAL_SIMILAR(exp[1][1].getIntensity(),0.0317556423004)
  TEST_REAL_SIMILAR(exp[1][2].getIntensity(),0.258725865272)
  TEST_REAL_SIMILAR(exp[1][3].getIntensity(),0.697915034362)
  TEST_REAL_SIMILAR(exp[1][4].getIntensity(),0.8963)
  TEST_REAL_SIMILAR(exp[1][5].getIntensity(),0.78835358304)
  TEST_REAL_SIMILAR(exp[1][6].getIntensity(),0.305943908347)
  TEST_REAL_SIMILAR(exp[1][7].getIntensity(),0.0380381081326)
  TEST_REAL_SIMILAR(exp[1][8].getIntensity(),0.000881793)

  TEST_REAL_SIMILAR(exp[2][0].getIntensity(),0.0)


  // We don't throw exceptions anymore... just issue warnings 
  //test exception for too low gaussian width
  //param.setValue("gaussian_width", 0.01);
  //gauss.setParameters(param);
  //TEST_EXCEPTION(Exception::IllegalArgument,gauss.filterExperiment(exp))

END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] void filter(Mobilogram& mobilogram)))
{
  // same positions and intensities as spectrum, chromatogram and mobilogram: all three overloads smooth them the same way
  MSSpectrum spectrum;
  MSChromatogram chromatogram;
  Mobilogram mobilogram;
  for (Size i = 0; i < 21; ++i)
  {
    const double pos = 1.0 + 0.01 * i;
    const float intensity = float(100.0 * std::exp(-0.5 * std::pow((pos - 1.1) / 0.03, 2)) + (i % 4));
    spectrum.push_back(Peak1D(pos, intensity));
    chromatogram.push_back(ChromatogramPeak(pos, intensity));
    mobilogram.push_back(MobilityPeak1D(pos, intensity));
  }
  GaussFilter gauss;
  Param param = gauss.getParameters();
  param.setValue("gaussian_width", 0.05);
  gauss.setParameters(param);
  gauss.filter(spectrum);
  gauss.filter(chromatogram);
  gauss.filter(mobilogram);
  TEST_EQUAL(mobilogram.size(), 21)
  TEST_EQUAL(chromatogram.size(), 21)
  for (Size i = 0; i < mobilogram.size(); ++i)
  {
    TEST_REAL_SIMILAR(mobilogram[i].getMobility(), chromatogram[i].getRT())
    TEST_REAL_SIMILAR(mobilogram[i].getIntensity(), chromatogram[i].getIntensity())
    TEST_REAL_SIMILAR(mobilogram[i].getIntensity(), spectrum[i].getIntensity())
  }
  TEST_NOT_EQUAL(mobilogram[10].getIntensity(), 100.0f + 2.0f) // smoothed

  // a ppm width is rejected for mobilograms, as for chromatograms
  param.setValue("use_ppm_tolerance", "true");
  gauss.setParameters(param);
  TEST_EXCEPTION(Exception::IllegalArgument, gauss.filter(mobilogram))
}
END_SECTION


START_SECTION([EXTRA] constant profiles retain intensities at the acquisition ends)
  GaussFilter filter;
  for (const Size size : {2, 3})
  {
    MSSpectrum spectrum;
    MSChromatogram chromatogram;
    const double positions[] = {500.0, 500.003, 500.008};
    for (Size i = 0; i < size; ++i)
    {
      spectrum.push_back(Peak1D(positions[i], 8.0f));
      chromatogram.push_back(ChromatogramPeak(positions[i], 8.0f));
    }
    filter.filter(spectrum);
    filter.filter(chromatogram);
    for (Size i = 0; i < size; ++i)
    {
      TEST_EQUAL(spectrum[i].getMZ(), positions[i])
      TEST_EQUAL(chromatogram[i].getRT(), positions[i])
      TEST_EQUAL(spectrum[i].getIntensity(), 8.0f)
      TEST_EQUAL(chromatogram[i].getIntensity(), 8.0f)
    }
  }
END_SECTION

END_TEST
