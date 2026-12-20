// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Stephan Aiche, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricChannelExtractor.h>
///////////////////////////

#include <OpenMS/ANALYSIS/ID/PrecursorPurity.h>
#include <OpenMS/ANALYSIS/QUANTITATION/ItraqFourPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTThirtyTwoPlexQuantitationMethod.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/MzDataFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>

#include <limits>

using namespace OpenMS;
using namespace std;

START_TEST(IsobaricChannelExtractor, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

IsobaricChannelExtractor * ptr = nullptr;
IsobaricChannelExtractor* null_ptr = nullptr;
IsobaricQuantitationMethod* q_method = new ItraqFourPlexQuantitationMethod();

START_SECTION((IsobaricChannelExtractor(const IsobaricQuantitationMethod * const quant_method)))
{
  ptr = new IsobaricChannelExtractor(q_method);
  TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~IsobaricChannelExtractor())
{
  delete ptr;
}

END_SECTION

START_SECTION((IsobaricChannelExtractor(const IsobaricChannelExtractor &other)))
{
  IsobaricChannelExtractor ice(q_method);
  Param p = ice.getParameters();
  p.setValue("select_activation", "any");

  ice.setParameters(p);

  IsobaricChannelExtractor ice2(ice);
  TEST_EQUAL(ice2.getParameters(), p)
}

END_SECTION

START_SECTION((IsobaricChannelExtractor& operator=(const IsobaricChannelExtractor& rhs)))
{
  IsobaricChannelExtractor ice(q_method);
  Param p = ice.getParameters();
  p.setValue("reporter_mass_shift", 0.3);
  ice.setParameters(p);

  IsobaricChannelExtractor ice2(q_method);
  ice2 = ice;
  TEST_EQUAL(ice2.getParameters(), p)
}

END_SECTION

// IsobaricChannelExtractor_6.mzML is used by several sections below; parse it
// only once here (read-only) instead of re-parsing the file in each section.
PeakMap ic6_shared;
MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricChannelExtractor_6.mzML"), ic6_shared);

START_SECTION((void extractChannels(const PeakMap&ms_exp_data, ConsensusMap & consensus_map)))
{
  {
    // load test data
    // IsobaricChannelExtractor_6.mzML is loaded once at file scope (read-only)
    const PeakMap& exp = ic6_shared;

    // add some more information to the quant method
    Param pItraq = q_method->getParameters();
    pItraq.setValue("channel_114_description", "ref");
    pItraq.setValue("channel_115_description", "something");
    pItraq.setValue("channel_116_description", "else");
    q_method->setParameters(pItraq);

    IsobaricChannelExtractor ice(q_method);

    // disable activation filtering
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    ice.setParameters(p);

    // extract channels
    ConsensusMap cm_out;
    ice.extractChannels(exp, cm_out);

    // check channel meta information
    TEST_EQUAL(cm_out.getColumnHeaders().size(), 4)
    ABORT_IF(cm_out.getColumnHeaders().size() != 4)

    TEST_EQUAL(cm_out.getColumnHeaders()[0].label, "itraq4plex_114")
    TEST_EQUAL(cm_out.getColumnHeaders()[0].getMetaValue("channel_name"), "114")
    TEST_EQUAL(cm_out.getColumnHeaders()[0].getMetaValue("channel_id"), 0)
    TEST_EQUAL(cm_out.getColumnHeaders()[0].getMetaValue("channel_description"), "ref")
    TEST_EQUAL(cm_out.getColumnHeaders()[0].getMetaValue("channel_center"), 114.1112)

    TEST_EQUAL(cm_out.getColumnHeaders()[1].label, "itraq4plex_115")
    TEST_EQUAL(cm_out.getColumnHeaders()[1].getMetaValue("channel_name"), "115")
    TEST_EQUAL(cm_out.getColumnHeaders()[1].getMetaValue("channel_id"), 1)
    TEST_EQUAL(cm_out.getColumnHeaders()[1].getMetaValue("channel_description"), "something")
    TEST_EQUAL(cm_out.getColumnHeaders()[1].getMetaValue("channel_center"), 115.1082)

    TEST_EQUAL(cm_out.getColumnHeaders()[2].label, "itraq4plex_116")
    TEST_EQUAL(cm_out.getColumnHeaders()[2].getMetaValue("channel_name"), "116")
    TEST_EQUAL(cm_out.getColumnHeaders()[2].getMetaValue("channel_id"), 2)
    TEST_EQUAL(cm_out.getColumnHeaders()[2].getMetaValue("channel_description"), "else")
    TEST_EQUAL(cm_out.getColumnHeaders()[2].getMetaValue("channel_center"), 116.1116)

    TEST_EQUAL(cm_out.getColumnHeaders()[3].label, "itraq4plex_117")
    TEST_EQUAL(cm_out.getColumnHeaders()[3].getMetaValue("channel_name"), "117")
    TEST_EQUAL(cm_out.getColumnHeaders()[3].getMetaValue("channel_id"), 3)
    TEST_EQUAL(cm_out.getColumnHeaders()[3].getMetaValue("channel_description"), "")
    TEST_EQUAL(cm_out.getColumnHeaders()[3].getMetaValue("channel_center"), 117.1149)

    // compare results
    TEST_EQUAL(cm_out.size(), 5)
    ABORT_IF(cm_out.size() != 5)
    ConsensusFeature::iterator cf_it;

    TEST_EQUAL(cm_out[0].size(), 4)
    TEST_EQUAL(cm_out[0].getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=2")
    TEST_REAL_SIMILAR(cm_out[0].getMetaValue("precursor_intensity"), 5251952.5)
    TEST_EQUAL(cm_out[0].getCharge(), 2)
    TEST_REAL_SIMILAR(cm_out[0].getIntensity(), 1490501.21)
    cf_it = cm_out[0].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 643005.56)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 458708.97)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 182238.38)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 206543.3)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[0].end())


    TEST_EQUAL(cm_out[1].size(), 4)
    TEST_EQUAL(cm_out[1].getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=4")
    TEST_REAL_SIMILAR(cm_out[1].getMetaValue("precursor_intensity"), 7365030)
    TEST_EQUAL(cm_out[1].getCharge(), 3)
    TEST_REAL_SIMILAR(cm_out[1].getIntensity(), 2329603)
    cf_it = cm_out[1].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 847251)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 861806)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 311899)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 308647)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[1].end())

    TEST_EQUAL(cm_out[2].size(), 4)
    TEST_EQUAL(cm_out[2].getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=6")
    TEST_REAL_SIMILAR(cm_out[2].getMetaValue("precursor_intensity"), 6835636)
    TEST_EQUAL(cm_out[2].getCharge(), 3)
    TEST_REAL_SIMILAR(cm_out[2].getIntensity(), 2520967)
    cf_it = cm_out[2].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 894414)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 958965)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 326443)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 341145)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[2].end())

    TEST_EQUAL(cm_out[3].size(), 4)
    TEST_EQUAL(cm_out[3].getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=8")
    TEST_REAL_SIMILAR(cm_out[3].getMetaValue("precursor_intensity"), 6762358)
    TEST_EQUAL(cm_out[3].getCharge(), 3)
    TEST_REAL_SIMILAR(cm_out[3].getIntensity(), 1585286)
    cf_it = cm_out[3].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 581601)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 623851)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 191352)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 188482)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[3].end())

    TEST_EQUAL(cm_out[4].size(), 4)
    TEST_EQUAL(cm_out[4].getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=10")
    TEST_REAL_SIMILAR(cm_out[4].getMetaValue("precursor_intensity"), 5464634.5)
    TEST_EQUAL(cm_out[4].getCharge(), 2)
    TEST_REAL_SIMILAR(cm_out[4].getIntensity(), 1746368)
    cf_it = cm_out[4].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 648863)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 632090)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 229391)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 236024)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[4].end())
  }
  { // test -> keep_unannotated_precursor
    // load test data
    PeakMap exp;
    MzMLFile mzmlfile;
    mzmlfile.load(OPENMS_GET_TEST_DATA_PATH("IsobaricChannelExtractor_7.mzML"), exp);

    // add some more information to the quant method
    Param pItraq = q_method->getParameters();
    pItraq.setValue("channel_114_description", "ref");
    pItraq.setValue("channel_115_description", "something");
    pItraq.setValue("channel_116_description", "else");
    q_method->setParameters(pItraq);

    IsobaricChannelExtractor ice(q_method);

    // disable activation filtering
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    p.setValue("keep_unannotated_precursor", "false");
    ice.setParameters(p);

    // extract channels
    ConsensusMap cm_out;
    ice.extractChannels(exp, cm_out);

    TEST_EQUAL(cm_out.size(), 4)
    ABORT_IF(cm_out.size() != 4)
    TEST_EQUAL(((double)cm_out[0].getMetaValue("precursor_intensity")) != 0.0, true)

    p.setValue("keep_unannotated_precursor", "true");
    ice.setParameters(p);

    ConsensusMap cm_out_w_unannotated;
    ice.extractChannels(exp, cm_out_w_unannotated);

    TEST_EQUAL(cm_out_w_unannotated.size(), 5)
    ABORT_IF(cm_out_w_unannotated.size() != 5)
    TEST_REAL_SIMILAR(cm_out_w_unannotated[0].getMetaValue("precursor_intensity"), 0.0)
  }
  {
    // load test data
    // IsobaricChannelExtractor_6.mzML is loaded once at file scope (read-only)
    const PeakMap& exp = ic6_shared;

    // add some more information to the quant method
    Param pItraq = q_method->getParameters();
    pItraq.setValue("channel_114_description", "ref");
    pItraq.setValue("channel_115_description", "something");
    pItraq.setValue("channel_116_description", "else");
    q_method->setParameters(pItraq);

    IsobaricChannelExtractor ice(q_method);

    // disable activation filtering
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    p.setValue("min_precursor_intensity", 5300000.0);
    ice.setParameters(p);

    // extract channels
    ConsensusMap cm_out;
    ice.extractChannels(exp, cm_out);

    // compare results
    TEST_EQUAL(cm_out.size(), 4)
    ABORT_IF(cm_out.size() != 4)
    for(ConsensusMap::Iterator cf = cm_out.begin(); cf != cm_out.end(); ++cf)
    {
      double prec_intensity = cf->getMetaValue("precursor_intensity");
      TEST_EQUAL(prec_intensity > 5300000.0, true)
    }
  }
  {
    // load test data
    // IsobaricChannelExtractor_6.mzML is loaded once at file scope (read-only)
    const PeakMap& exp = ic6_shared;

    // add some more information to the quant method
    Param pItraq = q_method->getParameters();
    pItraq.setValue("channel_114_description", "ref");
    pItraq.setValue("channel_115_description", "something");
    pItraq.setValue("channel_116_description", "else");
    q_method->setParameters(pItraq);

    IsobaricChannelExtractor ice(q_method);

    // disable activation filtering
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    p.setValue("min_reporter_intensity", 200000.0);
    ice.setParameters(p);

    // extract channels
    ConsensusMap cm_out;
    ConsensusFeature::iterator cf_it;
    ice.extractChannels(exp, cm_out);

    TEST_EQUAL(cm_out.size(), 5)
    ABORT_IF(cm_out.size() != 5)

    TEST_EQUAL(cm_out[0].size(), 4)
    cf_it = cm_out[0].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 643005.56)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 458708.97)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0) // is 182238.38 < 200.000
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 206543.3)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[0].end())

    cf_it = cm_out[1].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 847251)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 861806)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 311899)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 308647)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[1].end())

    cf_it = cm_out[2].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 894414)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 958965)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 326443)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 341145)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[2].end())

    cf_it = cm_out[3].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 581601)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 623851)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0) // is 191352 < 200.000
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0) // is 188482 < 200.000
    ++cf_it;
    ABORT_IF(cf_it != cm_out[3].end())

    cf_it = cm_out[4].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 648863)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 632090)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 229391)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 236024)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[4].end())
  }
  {
    // load test data
    // IsobaricChannelExtractor_6.mzML is loaded once at file scope (read-only)
    const PeakMap& exp = ic6_shared;

    // add some more information to the quant method
    Param pItraq = q_method->getParameters();
    pItraq.setValue("channel_114_description", "ref");
    pItraq.setValue("channel_115_description", "something");
    pItraq.setValue("channel_116_description", "else");
    q_method->setParameters(pItraq);

    IsobaricChannelExtractor ice(q_method);

    // disable activation filtering
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    p.setValue("min_reporter_intensity", 200000.0);
    p.setValue("discard_low_intensity_quantifications", "true");
    ice.setParameters(p);

    // extract channels
    ConsensusMap cm_out;
    ConsensusFeature::iterator cf_it;
    ice.extractChannels(exp, cm_out);

    TEST_EQUAL(cm_out.size(), 3)
    ABORT_IF(cm_out.size() != 3)

    cf_it = cm_out[0].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 847251)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 861806)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 311899)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 308647)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[0].end())

    cf_it = cm_out[1].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 894414)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 958965)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 326443)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 341145)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[1].end())

    cf_it = cm_out[2].begin();
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 648863)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 632090)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 229391)
    ++cf_it;
    TEST_REAL_SIMILAR(cf_it->getIntensity(), 236024)
    ++cf_it;
    ABORT_IF(cf_it != cm_out[2].end())
  }
  {
    // check precursor purity computation
    // - tested purities were validated manually
    // - dataset contains 2 ms1 and 5 ms2 spectra
    //   with the purity values listed below

    // IsobaricChannelExtractor_6.mzML is loaded once at file scope (read-only)
    const PeakMap& exp_purity = ic6_shared;

    Param pItraq = q_method->getParameters();
    pItraq.setValue("channel_114_description", "ref");
    pItraq.setValue("channel_115_description", "something");
    pItraq.setValue("channel_116_description", "else");
    q_method->setParameters(pItraq);

    IsobaricChannelExtractor ice(q_method);

    // disable activation filtering
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    ice.setParameters(p);

    // extract channels
    ConsensusMap cm_out;
    ice.extractChannels(exp_purity, cm_out);

    TEST_EQUAL(cm_out.size(), 5)
    ABORT_IF(cm_out.size() != 5)

    // check results
    TEST_REAL_SIMILAR(cm_out[0].getMetaValue("precursor_purity"), 1.0)
    TEST_REAL_SIMILAR(cm_out[1].getMetaValue("precursor_purity"), 0.692434)
    TEST_REAL_SIMILAR(cm_out[2].getMetaValue("precursor_purity"), 0.824561)
    TEST_REAL_SIMILAR(cm_out[3].getMetaValue("precursor_purity"), 0.731295)
    TEST_REAL_SIMILAR(cm_out[4].getMetaValue("precursor_purity"), 1.0)

    // now filter by purity
    p.setValue("min_precursor_purity", 0.75);
    ice.setParameters(p);

    ConsensusMap cm_filtered;
    ice.extractChannels(exp_purity, cm_filtered);

    TEST_EQUAL(cm_filtered.size(), 3)
    ABORT_IF(cm_filtered.size() != 3)

    // check results
    TEST_REAL_SIMILAR(cm_filtered[0].getMetaValue("precursor_purity"), 1.0)
    TEST_REAL_SIMILAR(cm_filtered[1].getMetaValue("precursor_purity"), 0.824561)
    TEST_REAL_SIMILAR(cm_filtered[2].getMetaValue("precursor_purity"), 1.0)
  }
}
END_SECTION

START_SECTION(([EXTRA] purity computation without interpolation))
{
  // check precursor purity computation
  // - tested purities were validated manually
  // - dataset contains 2 ms1 and 5 ms2 spectra
  //   with the purity values listed below

  // IsobaricChannelExtractor_6.mzML is loaded once at file scope (read-only)
  const PeakMap& exp_purity = ic6_shared;

  Param pItraq = q_method->getParameters();
  pItraq.setValue("channel_114_description", "ref");
  pItraq.setValue("channel_115_description", "something");
  pItraq.setValue("channel_116_description", "else");
  q_method->setParameters(pItraq);

  IsobaricChannelExtractor ice(q_method);

  // disable activation filtering
  Param p = ice.getParameters();
  p.setValue("select_activation", "any");
  p.setValue("purity_interpolation", "false");

  ice.setParameters(p);

  // extract channels
  ConsensusMap cm_out;
  ice.extractChannels(exp_purity, cm_out);

  TEST_EQUAL(cm_out.size(), 5)
  ABORT_IF(cm_out.size() != 5)

  // check results
  TEST_REAL_SIMILAR(cm_out[0].getMetaValue("precursor_purity"), 1.0)
  TEST_REAL_SIMILAR(cm_out[1].getMetaValue("precursor_purity"), 0.65472)
  TEST_REAL_SIMILAR(cm_out[2].getMetaValue("precursor_purity"), 0.775739)
  TEST_REAL_SIMILAR(cm_out[3].getMetaValue("precursor_purity"), 0.72009)
  TEST_REAL_SIMILAR(cm_out[4].getMetaValue("precursor_purity"), 1.0)

  // now filter by purity
  p.setValue("min_precursor_purity", 0.75);
  ice.setParameters(p);

  ConsensusMap cm_filtered;
  ice.extractChannels(exp_purity, cm_filtered);

  TEST_EQUAL(cm_filtered.size(), 3)
  ABORT_IF(cm_filtered.size() != 3)

  // check results
  TEST_REAL_SIMILAR(cm_filtered[0].getMetaValue("precursor_purity"), 1.0)
  TEST_REAL_SIMILAR(cm_filtered[1].getMetaValue("precursor_purity"), 0.775739)
  TEST_REAL_SIMILAR(cm_filtered[2].getMetaValue("precursor_purity"), 1.0)
}
END_SECTION

START_SECTION(([EXTRA] precursor isotope matching and isolation window boundaries (regression for 10467)))
{
  IsobaricChannelExtractor ice(q_method);
  Param parameters = ice.getParameters();
  parameters.setValue("select_activation", "any");
  parameters.setValue("purity_interpolation", "false");
  parameters.setValue("min_precursor_purity", 0.0);
  ice.setParameters(parameters);

  auto check_purity = [&](const std::vector<Peak1D>& peaks, double expected_purity, double window_offset = 1.0) {
    MSSpectrum ms1;
    ms1.setMSLevel(1);
    ms1.setRT(100.0);
    for (const auto& peak : peaks)
    {
      ms1.push_back(peak);
    }

    Precursor precursor;
    precursor.setMZ(500.25);
    precursor.setCharge(2);
    precursor.setIsolationWindowLowerOffset(window_offset);
    precursor.setIsolationWindowUpperOffset(window_offset);
    MSSpectrum ms2;
    ms2.setMSLevel(2);
    ms2.setRT(100.5);
    ms2.setNativeID("scan=2");
    ms2.setPrecursors({precursor});
    for (const auto& channel : q_method->getChannelInformation())
    {
      ms2.emplace_back(channel.center, 10000.0f);
    }

    PeakMap exp;
    exp.addSpectrum(ms1);
    exp.addSpectrum(ms2);
    ConsensusMap result;
    ice.extractChannels(exp, result);
    TEST_EQUAL(result.size(), 1)
    if (result.size() != 1) { return; }
    TEST_REAL_SIMILAR(result[0].getMetaValue("precursor_purity"), expected_purity)

    // IsobaricWorkflow uses this separate implementation: check the same expectations.
    const auto purities = PrecursorPurity::computeSingleScanPrecursorPurities(1, 0, exp, 10.0);
    TEST_EQUAL(purities.size(), 1)
    if (purities.size() != 1) { return; }
    TEST_REAL_SIMILAR(purities[0], expected_purity)

    // The original bug discarded even clean envelopes at the usual purity threshold.
    Param filtered_parameters = parameters;
    filtered_parameters.setValue("min_precursor_purity", 0.75);
    ice.setParameters(filtered_parameters);
    ice.extractChannels(exp, result);
    TEST_EQUAL(result.size(), expected_purity >= 0.75 ? 1 : 0)
    ice.setParameters(parameters);
  };

  // Reproduction from the issue: M+2 is in the fuzzy border and contributes half intensity.
  check_purity({{500.25, 1.0e6f}, {500.7516774189, 6.0e5f}, {501.2533548378, 2.0e5f}}, 1.0);
  // Also count the lower ladder, including the fuzzy border, when M+2 was selected.
  check_purity({{499.2466451622, 2.0e5f}, {499.7483225811, 6.0e5f}, {500.25, 1.0e6f}}, 1.0);

  // Choose the nearer peak on either side of the expected M+1 or M-1 position.
  // Only the 600-intensity peak belongs to the target: (1000 + 600) / 1800.
  check_purity({{500.25, 1000.0f}, {500.7514, 600.0f}, {500.7520, 200.0f}}, 8.0 / 9.0);
  check_purity({{500.25, 1000.0f}, {500.7514, 200.0f}, {500.7518, 600.0f}}, 8.0 / 9.0);
  check_purity({{499.7482, 600.0f}, {499.7486, 200.0f}, {500.25, 1000.0f}}, 8.0 / 9.0);
  check_purity({{499.7480, 200.0f}, {499.7485, 600.0f}, {500.25, 1000.0f}}, 8.0 / 9.0);
  check_purity({{500.25, 1000.0f}, {500.77, 1000.0f}}, 0.5);

  // Missing isotopes can place MZBegin at end(), or leave either search range empty
  // if the measured precursor is slightly above/below its reported m/z.
  check_purity({{500.25, 1000.0f}}, 1.0);
  check_purity({{500.2502, 1000.0f}}, 1.0);
  check_purity({{500.2498, 1000.0f}}, 1.0);

  // Peaks outside the fuzzy window must not contribute even if within isotope tolerance.
  check_purity({{500.25, 1000.0f}, {500.74, 1000.0f}, {500.7551, 500.0f}}, 0.5, 0.5);
  check_purity({{499.7449, 500.0f}, {499.76, 1000.0f}, {500.25, 1000.0f}}, 0.5, 0.5);

  // At 1 ppm even a two-sided search with neutron spacing misses these carbon isotopes.
  parameters.setValue("precursor_isotope_deviation", 1.0);
  ice.setParameters(parameters);
  check_purity({{500.25, 1000.0f}, {500.7516774189, 600.0f}, {501.2533548378, 200.0f}}, 1.0, 1.1);
}
END_SECTION

START_SECTION(([EXTRA] FAIMS: precursor purity from the MS1 spectra of the same compensation voltage))
{
  // CVs alternate: the MS1 of -45 V is clean, the MS1 of -65 V has an interfering peak in the isolation window.
  // The MS2 at -45 V must use the -45 V MS1 spectra, not the last MS1 spectrum of any CV.
  auto ms1 = [](double rt, double cv, bool interference)
  {
    MSSpectrum s;
    s.setMSLevel(1);
    s.setRT(rt);
    s.setDriftTime(cv);
    s.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
    s.emplace_back(500.25, 1000.0f);
    if (interference) s.emplace_back(500.77, 1000.0f);
    return s;
  };
  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(100.5);
  ms2.setNativeID("scan=3");
  ms2.setDriftTime(-45.0);
  ms2.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  Precursor precursor;
  precursor.setMZ(500.25);
  precursor.setCharge(2);
  precursor.setIsolationWindowLowerOffset(1.0);
  precursor.setIsolationWindowUpperOffset(1.0);
  ms2.setPrecursors({precursor});
  for (const auto& channel : q_method->getChannelInformation())
  {
    ms2.emplace_back(channel.center, 10000.0f);
  }

  PeakMap exp;
  exp.addSpectrum(ms1(100.0, -45.0, false));
  exp.addSpectrum(ms1(100.2, -65.0, true));
  exp.addSpectrum(ms2);
  exp.addSpectrum(ms1(101.0, -65.0, true));
  exp.addSpectrum(ms1(101.2, -45.0, false));

  for (const char* interpolation : {"false", "true"})
  {
    IsobaricChannelExtractor ice(q_method);
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    p.setValue("purity_interpolation", interpolation);
    p.setValue("min_precursor_purity", 0.0);
    ice.setParameters(p);
    ConsensusMap cm_out;
    ice.extractChannels(exp, cm_out);
    TEST_EQUAL(cm_out.size(), 1)
    ABORT_IF(cm_out.size() != 1)
    TEST_REAL_SIMILAR(cm_out[0].getMetaValue("precursor_purity"), 1.0)
  }
}
END_SECTION

START_SECTION(([EXTRA] TMT 6plex with resolved reporter ions: reporter_mass_shift <= 0.003))
{
  // a wider window takes the unmeasured C/N partner (127C is 6.3 mTh from 127N) for an empty channel
  TMTSixPlexQuantitationMethod nominal;
  IsobaricChannelExtractor nominal_ice(&nominal);
  Param p = nominal_ice.getParameters();
  p.setValue("reporter_mass_shift", 0.01);
  nominal_ice.setParameters(p); // nominal reporter ions: no limit

  TMTSixPlexQuantitationMethod resolved;
  Param mp = resolved.getParameters();
  mp.setValue("reporter_resolution", "resolved");
  resolved.setParameters(mp);
  IsobaricChannelExtractor resolved_ice(&resolved);
  p.setValue("reporter_mass_shift", 0.003);
  resolved_ice.setParameters(p);
  p.setValue("reporter_mass_shift", 0.01);
  TEST_EXCEPTION(Exception::InvalidParameter, resolved_ice.setParameters(p))

  // the method set to resolved after the extractor's parameters: checked again when extracting (by the
  // IsobaricSpectrumQuantifier that extractChannels() sets up with the method as it is then)
  Param nmp = nominal.getParameters();
  nmp.setValue("reporter_resolution", "resolved");
  nominal.setParameters(nmp);
  PeakMap exp;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricChannelExtractor_8.mzML"), exp);
  ConsensusMap cm_out;
  TEST_EXCEPTION(Exception::InvalidParameter, nominal_ice.extractChannels(exp, cm_out))

  TEST_EXCEPTION(Exception::InvalidParameter, IsobaricChannelExtractor::checkReporterMassShift(resolved, 0.0031))
  IsobaricChannelExtractor::checkReporterMassShift(resolved, 0.003);
}
END_SECTION

// extra test for tmt10plex to ensure high-res extraction works

START_SECTION(([EXTRA] TMT 10plex support))
{
  PeakMap tmt10plex_exp;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricChannelExtractor_8.mzML"), tmt10plex_exp);

  TMTTenPlexQuantitationMethod tmt10plex;
  IsobaricChannelExtractor ice(&tmt10plex);

  // disable activation filtering
  Param p = ice.getParameters();
  p.setValue("reporter_mass_shift", 0.003);
  ice.setParameters(p);

  // extract channels
  ConsensusMap cm_out;
  ice.extractChannels(tmt10plex_exp, cm_out);

  TEST_EQUAL(cm_out.size(), 5)
  ABORT_IF(cm_out.size() != 5)

  ConsensusMap::iterator cm_it = cm_out.begin();
  ConsensusFeature::iterator cf_it;

  TEST_EQUAL(cm_it->size(), 10)
  ABORT_IF(cm_it->size() != 10)
  TEST_EQUAL(cm_it->getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=7811")

  // test the extracted intensities
  cf_it = cm_it->begin();

  TEST_REAL_SIMILAR(cf_it->getIntensity(), 7759.65)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 6637.34)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 9147.74)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 8026)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 9454.86)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 21048.8)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 27783.1)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 27442.5)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 15765.4)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 17543.5)
  ++cf_it;
  ABORT_IF(cf_it != cm_it->end())

  // next scan
  ++cm_it;
  TEST_EQUAL(cm_it->size(), 10)
  ABORT_IF(cm_it->size() != 10)
  TEST_EQUAL(cm_it->getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=7812")

  // test the extracted intensities .. acutally no reporter in this scan
  cf_it = cm_it->begin();

  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  ABORT_IF(cf_it != cm_it->end())

  // next scan
  ++cm_it;
  TEST_EQUAL(cm_it->size(), 10)
  ABORT_IF(cm_it->size() != 10)
  TEST_EQUAL(cm_it->getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=7813")

  // test the extracted intensities
  cf_it = cm_it->begin();

  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 1888.23)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 1692.61)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 1902.28)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 1234.26)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 1961.36)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 1560.74)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 0.0)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 2308.15)
  ++cf_it;
  ABORT_IF(cf_it != cm_it->end())

  // next scan
  ++cm_it;
  TEST_EQUAL(cm_it->size(), 10)
  ABORT_IF(cm_it->size() != 10)
  TEST_EQUAL(cm_it->getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=7814")

  // test the extracted intensities
  cf_it = cm_it->begin();

  TEST_REAL_SIMILAR(cf_it->getIntensity(), 26266.6)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 20802.2)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 36053.4)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 30815.4)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 34762.3)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 27767.8)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 45284.8)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 51015.2)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 29435.1)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 40080.7)
  ++cf_it;
  ABORT_IF(cf_it != cm_it->end())

  // next scan
  ++cm_it;
  TEST_EQUAL(cm_it->size(), 10)
  ABORT_IF(cm_it->size() != 10)
  TEST_EQUAL(cm_it->getMetaValue("scan_id"), "controllerType=0 controllerNumber=1 scan=7815")

  // test the extracted intensities
  cf_it = cm_it->begin();

  TEST_REAL_SIMILAR(cf_it->getIntensity(), 30760.9)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 17172)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 19647.1)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 24401.9)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 32279.3)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 19115.6)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 35027.3)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 34874.2)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 24060.4)
  ++cf_it;
  TEST_REAL_SIMILAR(cf_it->getIntensity(), 30866.5)
  ++cf_it;
  ABORT_IF(cf_it != cm_it->end())
}
END_SECTION

// 32plex channel extraction test with synthetic spectrum (identity correction matrix)
// Build an MS2 spectrum from scratch with known intensities at each TMT32 channel m/z.
// With the default all-NA correction matrix (identity), extracted intensities must
// match the input exactly.

START_SECTION(([EXTRA] TMT 32plex support)){
  // TMT32 channel m/z positions
  double channel_mz[32] = {
    126.127726, 127.124761, 127.131081, 127.134003, 128.128116, 128.134436,
    128.131038, 128.137358, 129.131471, 129.137790, 129.134393, 129.140713,
    130.134825, 130.141145, 130.137748, 130.144068, 131.138180, 131.144500,
    131.141103, 131.147423, 132.141535, 132.147855, 132.144458, 132.150778,
    133.144890, 133.151210, 133.147813, 133.154133, 134.148245, 134.151171,
    134.157491, 135.154526
  };

  // Known intensities for each channel
  double intensities[32];
  for (int i = 0; i < 32; ++i)
  {
    intensities[i] = 1000.0 * (i + 1);
  }

  // Build synthetic MS2 spectrum with peaks at channel positions
  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(100.0);
  ms2.setNativeID("scan=1");

  Precursor precursor;
  precursor.setMZ(500.0);
  ms2.setPrecursors({precursor});

  for (int i = 0; i < 32; ++i)
  {
    Peak1D peak;
    peak.setMZ(channel_mz[i]);
    peak.setIntensity(intensities[i]);
    ms2.push_back(peak);
  }
  ms2.sortByPosition();

  PeakMap tmt32plex_exp;
  tmt32plex_exp.addSpectrum(ms2);
  tmt32plex_exp.sortSpectra(true);

  TMTThirtyTwoPlexQuantitationMethod tmt32plex;
  IsobaricChannelExtractor ice(&tmt32plex);

  Param p = ice.getParameters();
  p.setValue("select_activation", "any");
  p.setValue("reporter_mass_shift", 0.003);
  ice.setParameters(p);

  // channel extraction
  ConsensusMap cm_out;
  ice.extractChannels(tmt32plex_exp, cm_out);

  TEST_EQUAL(cm_out.size(), 1)
  ABORT_IF(cm_out.size() != 1)

  ConsensusMap::iterator cm_it = cm_out.begin();
  ConsensusFeature::iterator cf_it;

  TEST_EQUAL(cm_it->size(), 32)
  ABORT_IF(cm_it->size() != 32)
  TEST_EQUAL(cm_it->getMetaValue("scan_id"), "scan=1")

  cf_it = cm_it->begin();

  for (int i = 0; i < 32; ++i)
  {
    TEST_REAL_SIMILAR(cf_it->getIntensity(), intensities[i])
    ++cf_it;
  }
  ABORT_IF(cf_it != cm_it->end())
}
END_SECTION

// TMT 32plex: neighbouring channels (e.g. 127C/127D) are only 0.0029 Th apart, so the default reporter_mass_shift of
// 0.002 Th lets a peak lie within the window of two channels. It is the reporter ion of the channel it is closest to
// only: before, it was also counted for the other channel if that had no closer peak.
START_SECTION(([EXTRA] TMT 32plex: a peak counts only for the channel it is closest to))
{
  TMTThirtyTwoPlexQuantitationMethod tmt32plex;
  const auto& channels = tmt32plex.getChannelInformation();
  ABORT_IF(channels.size() != 32)
  // 127C (index 2) and 127D (index 3), 128N (index 4) and 128C (index 6): 0.002922 Th apart
  TEST_REAL_SIMILAR(channels[3].center - channels[2].center, 0.002922)
  TEST_REAL_SIMILAR(channels[6].center - channels[4].center, 0.002922)

  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(100.0);
  ms2.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(500.0);
  ms2.setPrecursors({precursor});
  std::vector<double> expected(channels.size());
  for (Size i = 0; i < channels.size(); ++i)
  {
    expected[i] = 1000.0 * (i + 1);
    if (i == 3 || i == 4) { expected[i] = 0.0; continue; } // 127D and 128N: no peak of their own
    double mz = channels[i].center;
    if (i == 2) mz += 0.0013; // 127C, shifted towards 127D: 0.0013 Th from 127C, 0.0016 Th from 127D
    if (i == 6) mz -= 0.0016; // 128C, shifted towards 128N: 0.0016 Th from 128C, 0.0013 Th from 128N
    ms2.push_back(Peak1D(mz, static_cast<float>(1000.0 * (i + 1))));
  }
  ms2.sortByPosition();
  // the 128C peak is closer to 128N: it is 128N's reporter ion, and 128C has none
  expected[4] = expected[6];
  expected[6] = 0.0;
  PeakMap exp;
  exp.addSpectrum(ms2);

  IsobaricChannelExtractor ice(&tmt32plex);
  Param p = ice.getParameters();
  p.setValue("select_activation", "any");
  ice.setParameters(p);
  TEST_REAL_SIMILAR(ice.getParameters().getValue("reporter_mass_shift"), 0.002) // the default

  ConsensusMap cm_out;
  ice.extractChannels(exp, cm_out);
  TEST_EQUAL(cm_out.size(), 1)
  ABORT_IF(cm_out.size() != 1)
  TEST_EQUAL(cm_out[0].size(), 32)
  ABORT_IF(cm_out[0].size() != 32)
  Size i = 0;
  for (const auto& handle : cm_out[0]) // in channel order
  {
    TEST_REAL_SIMILAR(handle.getIntensity(), expected[i])
    ++i;
  }

  std::vector<std::pair<double, unsigned>> channel_qc(channels.size(), {std::numeric_limits<double>::quiet_NaN(), 0});
  const std::vector<double> single = ice.extractSingleSpec(0, exp, channel_qc);
  TEST_EQUAL(single.size(), 32)
  ABORT_IF(single.size() != 32)
  for (Size k = 0; k < single.size(); ++k)
  {
    TEST_REAL_SIMILAR(single[k], expected[k])
  }
  // the QC statistics still see the nearest peak, whichever channel it belongs to
  TEST_REAL_SIMILAR(channel_qc[3].first, 0.001622) // 127D: the 127C peak (expected minus observed m/z)
  TEST_EQUAL(channel_qc[3].second, 1)
}
END_SECTION

START_SECTION(([EXTRA] spectra without reporter ions))
{
  // not a single reporter ion: the channels have no statistics (regression: printing them must not fail)
  TMTTenPlexQuantitationMethod tmt10plex;
  PeakMap exp;
  MSSpectrum survey;
  survey.setMSLevel(1);
  survey.setRT(1.0);
  survey.push_back(Peak1D(500.0, 100.0));
  exp.addSpectrum(survey);
  for (double rt : {2.0, 3.0})
  {
    MSSpectrum fragments;
    fragments.setMSLevel(2);
    fragments.setRT(rt);
    Precursor prec;
    prec.setMZ(500.0);
    prec.setCharge(2);
    prec.setActivationMethods({Precursor::ActivationMethod::HCD});
    fragments.setPrecursors({prec});
    fragments.push_back(Peak1D(300.0, 50.0));
    exp.addSpectrum(fragments);
  }
  IsobaricChannelExtractor extractor(&tmt10plex);
  ConsensusMap cm;
  extractor.extractChannels(exp, cm);
  TEST_EQUAL(cm.size(), 2)
  for (const auto& cf : cm)
  {
    TEST_EQUAL(cf.getMetaValue("all_empty"), "true")
    TEST_REAL_SIMILAR(cf.getIntensity(), 0.0)
  }
  TEST_EQUAL(extractor.getStats().empty(), true)
}
END_SECTION

// SPS-MS3 MS-level / activation handling (see OpenMS issue #7165):
// Build a synthetic SPS-MS3 TMT10 experiment where the reporter ions reside in the MS3 scan.
//   MS1 -> MS2 (CID, no reporter ions) -> MS3 (HCD/beam-type CID, with TMT10 reporter ions)
// The highest MS level present (MS3) must always be used for quantification. If the user selects an
// activation method that only matches the MS2 scans (e.g. CID), the tool must fail loudly instead of
// silently quantifying the MS2 scan (which would yield nonsense for SPS-MS3).
START_SECTION(([EXTRA] SPS-MS3 activation/MS-level handling (issue #7165)))
{
  TMTTenPlexQuantitationMethod tmt10plex;

  // MS1 precursor scan
  MSSpectrum ms1;
  ms1.setMSLevel(1);
  ms1.setRT(100.0);
  ms1.setNativeID("scan=1");
  { Peak1D p; p.setMZ(500.0); p.setIntensity(1.0e6); ms1.push_back(p); }

  // MS2 scan: trap-type CID, used only for identification, no reporter ions
  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(100.1);
  ms2.setNativeID("scan=2");
  {
    Precursor prec;
    prec.setMZ(500.0);
    prec.setCharge(2);
    prec.setActivationMethods({Precursor::ActivationMethod::CID});
    ms2.setPrecursors({prec});
  }
  { Peak1D p; p.setMZ(650.0); p.setIntensity(5000.0); ms2.push_back(p); }

  // MS3 scan: beam-type CID (HCD), carries the TMT10 reporter ions
  MSSpectrum ms3;
  ms3.setMSLevel(3);
  ms3.setRT(100.2);
  ms3.setNativeID("scan=3");
  {
    Precursor prec;
    prec.setMZ(650.0);
    prec.setCharge(0); // skip purity computation
    prec.setActivationMethods({Precursor::ActivationMethod::HCD});
    ms3.setPrecursors({prec});
  }
  std::vector<double> ms3_intensities;
  for (const auto& ch : tmt10plex.getChannelInformation())
  {
    Peak1D p;
    p.setMZ(ch.center);
    p.setIntensity(1000.0 * (ms3_intensities.size() + 1));
    ms3.push_back(p);
    ms3_intensities.push_back(p.getIntensity());
  }
  ms3.sortByPosition();

  PeakMap exp;
  exp.addSpectrum(ms1);
  exp.addSpectrum(ms2);
  exp.addSpectrum(ms3);
  exp.sortSpectra(true);

  // (1) Selecting CID matches only the MS2 scans, while the quantification level (MS3) has none ->
  //     must throw instead of silently quantifying MS2.
  {
    IsobaricChannelExtractor ice(&tmt10plex);
    Param p = ice.getParameters();
    p.setValue("select_activation", "Collision-induced dissociation");
    p.setValue("reporter_mass_shift", 0.003);
    ice.setParameters(p);

    ConsensusMap cm_out;
    TEST_EXCEPTION(Exception::InvalidParameter, ice.extractChannels(exp, cm_out))
  }

  // (2) Selecting the matching activation (HCD) quantifies the MS3 scan correctly.
  {
    IsobaricChannelExtractor ice(&tmt10plex);
    Param p = ice.getParameters();
    p.setValue("select_activation", "beam-type collision-induced dissociation");
    p.setValue("reporter_mass_shift", 0.003);
    ice.setParameters(p);

    ConsensusMap cm_out;
    ice.extractChannels(exp, cm_out);

    TEST_EQUAL(cm_out.size(), 1)
    ABORT_IF(cm_out.size() != 1)
    TEST_EQUAL(cm_out[0].getMetaValue("scan_id"), "scan=3")    // quantified on MS3
    TEST_EQUAL(cm_out[0].getMetaValue("id_scan_id"), "scan=2") // identification from MS2
    TEST_EQUAL(cm_out[0].size(), tmt10plex.getNumberOfChannels())
    ABORT_IF(cm_out[0].size() != tmt10plex.getNumberOfChannels())
    ConsensusFeature::iterator cf_it = cm_out[0].begin();
    for (Size i = 0; i < ms3_intensities.size(); ++i)
    {
      TEST_REAL_SIMILAR(cf_it->getIntensity(), ms3_intensities[i])
      ++cf_it;
    }
  }

  // (3) Disabling activation filtering ('any') also quantifies on the highest level present (MS3).
  {
    IsobaricChannelExtractor ice(&tmt10plex);
    Param p = ice.getParameters();
    p.setValue("select_activation", "any");
    p.setValue("reporter_mass_shift", 0.003);
    ice.setParameters(p);

    ConsensusMap cm_out;
    ice.extractChannels(exp, cm_out);

    TEST_EQUAL(cm_out.size(), 1)
    ABORT_IF(cm_out.size() != 1)
    TEST_EQUAL(cm_out[0].getMetaValue("scan_id"), "scan=3")
  }
}
END_SECTION

START_SECTION(([EXTRA] SPS-MS3: an MS2 scan whose first MS3 scan does not pass the activation filter))
{
  // MS1 -> MS2 -> MS3 (CID) -> MS3 (HCD), both MS3 scans of the same MS2 scan: the HCD scan is quantified
  // (regression: only the first MS3 scan of an MS2 scan was considered, so nothing was quantified)
  TMTSixPlexQuantitationMethod tmt6;
  PeakMap exp;
  MSSpectrum survey;
  survey.setMSLevel(1);
  survey.setRT(1.0);
  survey.setNativeID("scan=1");
  survey.push_back(Peak1D(500.0, 1.0e6));
  exp.addSpectrum(survey);

  MSSpectrum fragments;
  fragments.setMSLevel(2);
  fragments.setRT(2.0);
  fragments.setNativeID("scan=2");
  Precursor ms2_prec;
  ms2_prec.setMZ(500.0);
  ms2_prec.setCharge(2);
  ms2_prec.setActivationMethods({Precursor::ActivationMethod::CID});
  fragments.setPrecursors({ms2_prec});
  fragments.push_back(Peak1D(650.0, 5000.0));
  exp.addSpectrum(fragments);

  const auto ms3 = [&tmt6](const std::string& native_id, double rt, Precursor::ActivationMethod activation, double factor)
  {
    MSSpectrum s;
    s.setMSLevel(3);
    s.setRT(rt);
    s.setNativeID(native_id);
    Precursor prec;
    prec.setMZ(650.0);
    prec.setMetaValue("spectrum_ref", "scan=2");
    prec.setActivationMethods({activation});
    s.setPrecursors({prec});
    double intensity = 0.0;
    for (const auto& channel : tmt6.getChannelInformation())
    {
      intensity += factor;
      s.push_back(Peak1D(channel.center, intensity));
    }
    return s;
  };
  exp.addSpectrum(ms3("scan=3", 2.1, Precursor::ActivationMethod::CID, 100.0));
  exp.addSpectrum(ms3("scan=4", 2.2, Precursor::ActivationMethod::HCD, 1000.0));

  IsobaricChannelExtractor extractor(&tmt6); // select_activation: auto (HCD)
  ConsensusMap cm;
  extractor.extractChannels(exp, cm);
  TEST_EQUAL(cm.size(), 1)
  ABORT_IF(cm.size() != 1)
  TEST_EQUAL(cm[0].getMetaValue("scan_id"), "scan=4")
  TEST_EQUAL(cm[0].getMetaValue("id_scan_id"), "scan=2")
  TEST_REAL_SIMILAR(cm[0].getRT(), 2.0)
  Size channel = 0;
  for (const auto& handle : cm[0].getFeatures())
  {
    TEST_EQUAL(handle.getMapIndex(), channel)
    TEST_REAL_SIMILAR(handle.getIntensity(), 1000.0 * (channel + 1))
    TEST_REAL_SIMILAR(handle.getRT(), 2.2)
    ++channel;
  }
  TEST_EQUAL(channel, 6)

  // with any activation, each MS3 scan is quantified
  Param p = extractor.getParameters();
  p.setValue("select_activation", "any");
  extractor.setParameters(p);
  ConsensusMap cm_any;
  extractor.extractChannels(exp, cm_any);
  TEST_EQUAL(cm_any.size(), 2)
  ABORT_IF(cm_any.size() != 2)
  TEST_EQUAL(cm_any[0].getMetaValue("scan_id"), "scan=3")
  TEST_EQUAL(cm_any[1].getMetaValue("scan_id"), "scan=4")
  TEST_REAL_SIMILAR(cm_any[0].getFeatures().begin()->getIntensity(), 100.0)
}
END_SECTION

START_SECTION(([EXTRA] FAIMS: an MS2 scan without a compensation voltage))
{
  // the survey scans carry the CV, the MS2 scan does not: the next survey scan for the interpolation is the next one of
  // the CV of its survey scan (-45 V, clean), not the -65 V one in between (purity 0.5: interpolated, 0.75)
  auto ms1 = [](double rt, double cv, bool interference)
  {
    MSSpectrum s;
    s.setMSLevel(1);
    s.setRT(rt);
    s.setDriftTime(cv);
    s.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
    s.emplace_back(500.25, 1000.0f);
    if (interference) s.emplace_back(500.77, 1000.0f);
    return s;
  };
  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(2.0);
  ms2.setNativeID("scan=2");
  Precursor precursor;
  precursor.setMZ(500.25);
  precursor.setCharge(2);
  precursor.setIsolationWindowLowerOffset(1.0);
  precursor.setIsolationWindowUpperOffset(1.0);
  ms2.setPrecursors({precursor});
  for (const auto& channel : q_method->getChannelInformation())
  {
    ms2.emplace_back(channel.center, 10000.0f);
  }
  PeakMap exp;
  exp.addSpectrum(ms1(1.0, -45.0, false));
  exp.addSpectrum(ms2);
  exp.addSpectrum(ms1(3.0, -65.0, true));
  exp.addSpectrum(ms1(4.0, -45.0, false));

  IsobaricChannelExtractor ice(q_method);
  Param p = ice.getParameters();
  p.setValue("select_activation", "any");
  p.setValue("purity_interpolation", "true");
  p.setValue("min_precursor_purity", 0.9);
  ice.setParameters(p);
  ConsensusMap cm_out;
  ice.extractChannels(exp, cm_out);
  TEST_EQUAL(cm_out.size(), 1)
  ABORT_IF(cm_out.size() != 1)
  TEST_REAL_SIMILAR(cm_out[0].getMetaValue("precursor_purity"), 1.0)
}
END_SECTION

START_SECTION(([EXTRA] precursor without charge, reporter ion statistics of the scans that pass the purity filter))
{
  // Two MS2 scans of the same survey scan: one of a precursor without charge (its purity cannot be measured: it passes,
  // with purity 1), one of a doubly charged precursor with an interfering ion of the same intensity in the window
  // (purity 0.5: below the threshold). The second one has two peaks within the reporter_mass_shift of each channel;
  // only the scans that pass count in the reporter ion statistics.
  TMTSixPlexQuantitationMethod tmt6;
  PeakMap exp;
  MSSpectrum survey;
  survey.setMSLevel(1);
  survey.setRT(1.0);
  survey.setNativeID("scan=1");
  survey.push_back(Peak1D(500.0, 1000.0));
  survey.push_back(Peak1D(500.7, 1000.0));
  survey.push_back(Peak1D(600.0, 1000.0));
  survey.push_back(Peak1D(600.7, 1000.0));
  exp.addSpectrum(survey);
  const auto ms2 = [&tmt6](const std::string& native_id, double rt, double mz, int charge, bool doublets)
  {
    MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(rt);
    s.setNativeID(native_id);
    Precursor prec;
    prec.setMZ(mz);
    prec.setCharge(charge);
    prec.setIsolationWindowLowerOffset(1.0);
    prec.setIsolationWindowUpperOffset(1.0);
    s.setPrecursors({prec});
    for (const auto& channel : tmt6.getChannelInformation())
    {
      s.push_back(Peak1D(channel.center, 1000.0));
      if (doublets) s.push_back(Peak1D(channel.center + 0.001, 500.0));
    }
    return s;
  };
  exp.addSpectrum(ms2("scan=2", 2.0, 500.0, 0, false));
  exp.addSpectrum(ms2("scan=3", 3.0, 600.0, 2, true));

  IsobaricChannelExtractor extractor(&tmt6);
  Param p = extractor.getParameters();
  p.setValue("select_activation", "any");
  p.setValue("min_precursor_purity", 0.75);
  extractor.setParameters(p);
  ConsensusMap cm;
  extractor.extractChannels(exp, cm);
  TEST_EQUAL(cm.size(), 1)
  ABORT_IF(cm.size() != 1)
  TEST_EQUAL(cm[0].getMetaValue("scan_id"), "scan=2")
  TEST_REAL_SIMILAR(cm[0].getMetaValue("precursor_purity"), 1.0)
  const auto& stats = extractor.getStats();
  TEST_EQUAL(stats.size(), 6)
  for (const auto& channel : stats)
  {
    TEST_EQUAL(channel.second.mz_deltas.size(), 1)
    TEST_EQUAL(channel.second.signal_not_unique, 0)
  }

  // an explicit charge 1 is measured: the precursor at m/z 500 has an interfering ion as well (purity 0.5)
  exp[1].getPrecursors()[0].setCharge(1);
  IsobaricChannelExtractor extractor_charge_1(&tmt6);
  extractor_charge_1.setParameters(p);
  ConsensusMap cm_charge_1;
  extractor_charge_1.extractChannels(exp, cm_charge_1);
  TEST_EQUAL(cm_charge_1.size(), 0)
}
END_SECTION

START_SECTION(([EXTRA] SPS-MS3: a scan with an incomplete scan window is skipped before its precursor is looked up))
{
  // an MS3 scan without a preceding MS2 scan (e.g. the acquisition starts mid-cycle) whose scan window misses the
  // reporter ions is skipped; with a complete scan window, its missing MS2 scan is an error
  TMTSixPlexQuantitationMethod tmt6;
  const auto ms3 = [&tmt6](const std::string& native_id, double rt, const std::string& parent, double window_begin)
  {
    MSSpectrum s;
    s.setMSLevel(3);
    s.setRT(rt);
    s.setNativeID(native_id);
    Precursor prec;
    prec.setMZ(650.0);
    if (!parent.empty()) prec.setMetaValue("spectrum_ref", parent);
    s.setPrecursors({prec});
    ScanWindow window;
    window.begin = window_begin;
    window.end = 2000.0;
    s.getInstrumentSettings().setScanWindows({window});
    for (const auto& channel : tmt6.getChannelInformation())
    {
      s.push_back(Peak1D(channel.center, 1000.0));
    }
    s.push_back(Peak1D(700.0, 100.0));
    return s;
  };
  PeakMap exp;
  exp.addSpectrum(ms3("scan=1", 0.5, "", 400.0)); // the scan window starts above the reporter ions
  MSSpectrum survey;
  survey.setMSLevel(1);
  survey.setRT(1.0);
  survey.setNativeID("scan=2");
  survey.push_back(Peak1D(500.0, 1000.0));
  exp.addSpectrum(survey);
  MSSpectrum fragments;
  fragments.setMSLevel(2);
  fragments.setRT(2.0);
  fragments.setNativeID("scan=3");
  Precursor prec;
  prec.setMZ(500.0);
  prec.setCharge(2);
  fragments.setPrecursors({prec});
  fragments.push_back(Peak1D(650.0, 5000.0));
  exp.addSpectrum(fragments);
  exp.addSpectrum(ms3("scan=4", 2.1, "scan=3", 100.0));

  IsobaricChannelExtractor extractor(&tmt6);
  Param p = extractor.getParameters();
  p.setValue("select_activation", "any");
  extractor.setParameters(p);
  ConsensusMap cm;
  extractor.extractChannels(exp, cm);
  TEST_EQUAL(cm.size(), 1)
  ABORT_IF(cm.size() != 1)
  TEST_EQUAL(cm[0].getMetaValue("scan_id"), "scan=4")

  exp[0].getInstrumentSettings().getScanWindows()[0].begin = 100.0;
  ConsensusMap cm_error;
  TEST_EXCEPTION(Exception::MissingInformation, extractor.extractChannels(exp, cm_error))
}
END_SECTION

delete q_method;

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION((static bool scanWindowCoversChannels(const MSSpectrum& spec, const IsobaricQuantitationMethod& method, double tolerance = 0.0)))
{
  TMTTenPlexQuantitationMethod tmt10;
  MSSpectrum spec;
  // no scan window: assume it covers the channels
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10), true)
  ScanWindow w;
  w.begin = 100.0;
  w.end = 2000.0;
  spec.getInstrumentSettings().setScanWindows({w});
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10), true)
  // TMT10 reporters are at m/z 126.1-131.1: a scan from m/z 120 covers them, a scan from m/z 127 misses 126
  w.begin = 120.0;
  spec.getInstrumentSettings().setScanWindows({w});
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10), true)
  w.begin = 127.0;
  spec.getInstrumentSettings().setScanWindows({w});
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10), false)
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10, 1.0), true)
  // disjoint windows: m/z 100-127 and 130-2000 together span the reporters but miss those at m/z 127-130
  ScanWindow w2;
  w.begin = 100.0;
  w.end = 127.0;
  w2.begin = 130.0;
  w2.end = 2000.0;
  spec.getInstrumentSettings().setScanWindows({w, w2});
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10), false)
  w.end = 129.0;
  w2.begin = 129.0;
  spec.getInstrumentSettings().setScanWindows({w, w2});
  TEST_EQUAL(IsobaricChannelExtractor::scanWindowCoversChannels(spec, tmt10), true)
}
END_SECTION

START_SECTION(([EXTRA] PrecursorPurity::isolationWindowCenter))
{
  Precursor p;
  p.setMZ(627.646);
  TEST_REAL_SIMILAR(PrecursorPurity::isolationWindowCenter(p), 627.646)
  p.setMetaValue("isolation window target m/z", 627.980);
  TEST_REAL_SIMILAR(PrecursorPurity::isolationWindowCenter(p), 627.980)

  // the selected ion is the third isotope (charge 2), above the window's target m/z: the isotopes below it, down to
  // the monoisotopic peak, are inside the window [499, 502] and count as precursor signal
  PeakSpectrum ms1;
  const double d = Constants::C13C12_MASSDIFF_U / 2.0;
  for (int k = 0; k < 4; ++k) ms1.push_back(Peak1D(500.0 + k * d, 100.0f));
  Precursor pre;
  pre.setMZ(500.0 + 3 * d);
  pre.setCharge(2);
  pre.setMetaValue("isolation window target m/z", 500.0);
  pre.setIsolationWindowLowerOffset(1.0);
  pre.setIsolationWindowUpperOffset(2.0);
  const auto scores = PrecursorPurity::computePrecursorPurity(ms1, pre, 10.0, true);
  TEST_EQUAL(scores.target_peak_count, 4)
  TEST_REAL_SIMILAR(scores.signal_proportion, 1.0)
}
END_SECTION

END_TEST
