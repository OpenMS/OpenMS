// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Stephan Aiche$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantifier.h>
///////////////////////////

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricNormalizer.h>
#include <OpenMS/ANALYSIS/QUANTITATION/ItraqFourPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTThirtyTwoPlexQuantitationMethod.h>

#include <OpenMS/DATASTRUCTURES/Matrix.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>

#include <algorithm>
#include <cmath>

using namespace OpenMS;
using namespace std;

START_TEST(IsobaricQuantifier, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

IsobaricQuantifier* ptr = nullptr;
IsobaricQuantifier* null_ptr = nullptr;

ItraqFourPlexQuantitationMethod quant_meth;

START_SECTION((IsobaricQuantifier(const IsobaricQuantitationMethod *const quant_method)))
{
	ptr = new IsobaricQuantifier(&quant_meth);
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~IsobaricQuantifier())
{
	delete ptr;
}
END_SECTION

START_SECTION((IsobaricQuantifier(const IsobaricQuantifier &other)))
{
  IsobaricQuantifier quantifier(&quant_meth);
  IsobaricQuantifier * quantifier2 = new IsobaricQuantifier(quantifier);

	TEST_NOT_EQUAL(quantifier2, null_ptr)
  delete quantifier2;

  // equality cannot be checked
  NOT_TESTABLE
}
END_SECTION

START_SECTION((IsobaricQuantifier& operator=(const IsobaricQuantifier &rhs)))
{
  IsobaricQuantifier quantifier(&quant_meth);
  IsobaricQuantifier quantifier2(&quant_meth);

  quantifier2 = quantifier;

  // equality cannot be checked
  NOT_TESTABLE
}
END_SECTION

START_SECTION((void quantify(const ConsensusMap &consensus_map_in, ConsensusMap &consensus_map_out)))
{
	ConsensusXMLFile cm_file;
	ConsensusMap cm_in, cm_out;
	cm_file.load(OPENMS_GET_TEST_DATA_PATH("IsobaricQuantifier.consensusXML"),cm_in);

	IsobaricQuantifier iq(&quant_meth);
	Param p;
	p.setValue("normalization", "true");
  p.setValue("isotope_correction", "true");
	iq.setParameters(p);
	iq.quantify(cm_in,cm_out);

	std::string cm_file_out;
	NEW_TMP_FILE(cm_file_out);
	cm_file.store(cm_file_out,cm_out);

	WHITELIST("<?xml-stylesheet");
	// WHITELIST("<?xml-stylesheet,consensusElement id=");
	TEST_FILE_SIMILAR(cm_file_out,OPENMS_GET_TEST_DATA_PATH("IsobaricQuantifier_out.consensusXML"));
}
END_SECTION

// normalization_reference: 'virtual' normalizes like IsobaricNormalizer with the virtual reference, which differs from
// the reference channel; copies and assignments of the quantifier keep the setting.
START_SECTION(([EXTRA] quantify with normalization_reference virtual))
{
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricQuantifier.consensusXML"), cm_in);

  // expected: corrected, then normalized by IsobaricNormalizer itself
  ConsensusMap cm_virtual, cm_channel;
  {
    IsobaricQuantifier iq(&quant_meth);
    Param p;
    p.setValue("normalization", "false");
    p.setValue("isotope_correction", "true");
    iq.setParameters(p);
    iq.quantify(cm_in, cm_virtual);
    cm_channel = cm_virtual;
    IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm_virtual);
    IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::CHANNEL).normalize(cm_channel);
  }

  IsobaricQuantifier iq(&quant_meth);
  TEST_EQUAL(iq.getParameters().getValue("normalization_reference").toString(), "reference_channel")
  Param p;
  p.setValue("normalization", "true");
  p.setValue("isotope_correction", "true");
  p.setValue("normalization_reference", "virtual");
  iq.setParameters(p);
  IsobaricQuantifier iq_copy(iq);
  IsobaricQuantifier iq_assigned(&quant_meth);
  iq_assigned = iq;

  ConsensusMap cm_out, cm_copy, cm_assigned;
  iq.quantify(cm_in, cm_out);
  iq_copy.quantify(cm_in, cm_copy);
  iq_assigned.quantify(cm_in, cm_assigned);

  TEST_EQUAL(cm_out.size(), cm_virtual.size())
  Size differs_from_channel = 0;
  for (Size i = 0; i < cm_virtual.size(); ++i)
  {
    auto it_out = cm_out[i].begin();
    auto it_copy = cm_copy[i].begin();
    auto it_assigned = cm_assigned[i].begin();
    auto it_channel = cm_channel[i].begin();
    for (auto it = cm_virtual[i].begin(); it != cm_virtual[i].end(); ++it, ++it_out, ++it_copy, ++it_assigned, ++it_channel)
    {
      TEST_REAL_SIMILAR(it_out->getIntensity(), it->getIntensity())
      TEST_REAL_SIMILAR(it_copy->getIntensity(), it->getIntensity())
      TEST_REAL_SIMILAR(it_assigned->getIntensity(), it->getIntensity())
      if (std::abs(it_channel->getIntensity() - it->getIntensity()) > 1e-6 * std::max(1.0, std::abs(double(it->getIntensity())))) { ++differs_from_channel; }
    }
  }
  TEST_NOT_EQUAL(differs_from_channel, 0)
}
END_SECTION

// TMT 32-plex: verify that the Thermo CoA-derived correction matrix is exposed and that
// user-supplied correction_matrix values are honored, and that quantify() preserves
// intensities when isotope correction is disabled.
START_SECTION(([EXTRA] TMT 32plex isotope correction matrix in quantify))
{
  TMTThirtyTwoPlexQuantitationMethod tmt32;

  // Verify getIsotopeCorrectionMatrix() reflects the correction_matrix parameter
  {
    // the default is the Thermo CoA matrix: channel "126" (impurities 9.74 % relative to its main peak) keeps 100 of its
    // 109.74 ions (not identity)
    Matrix<double> def = tmt32.getIsotopeCorrectionMatrix();
    TEST_REAL_SIMILAR(def(0, 0), 100.0 / 109.74)

    Param p = tmt32.getParameters();
    // a user-supplied all-NA correction matrix must be honored and yield the identity
    // (16 non-deuterated rows with 8 columns + 16 deuterated rows with 14 columns)
    p.setValue("correction_matrix", std::vector<std::string>(16, "NA/NA/NA/NA/NA/NA/NA/NA"));
    p.setValue("correction_matrix_deuterated", std::vector<std::string>(16, "NA/NA/NA/NA/NA/NA/NA/NA/NA/NA/NA/NA/NA/NA"));
    tmt32.setParameters(p);

    Matrix<double> m = tmt32.getIsotopeCorrectionMatrix();
    // all-NA correction => identity
    for (Size r = 0; r < m.rows(); ++r)
    {
      for (Size c = 0; c < m.cols(); ++c)
      {
        if (r == c)
        {
          TEST_REAL_SIMILAR(m(r, c), 1.0)
        }
        else
        {
          TEST_REAL_SIMILAR(m(r, c), 0.0)
        }
      }
    }
  }

  // Build synthetic ConsensusMap with known intensities and run quantify()
  {
    const Size n_channels = 32;
    TMTThirtyTwoPlexQuantitationMethod tmt32_q;
    auto channels = tmt32_q.getChannelInformation();

    ConsensusMap cm_in;
    // Set up column headers (one per channel)
    for (Size i = 0; i < n_channels; ++i)
    {
      ConsensusMap::ColumnHeader header;
      header.setMetaValue("channel_name", channels[i].name);
      cm_in.getColumnHeaders()[i] = header;
    }

    // Create one consensus feature with known intensities per channel
    ConsensusFeature cf;
    cf.setRT(100.0);
    cf.setMZ(500.0);
    double total_intensity = 0.0;
    for (Size i = 0; i < n_channels; ++i)
    {
      FeatureHandle fh;
      fh.setMapIndex(i);
      fh.setIntensity(1000.0 * (i + 1));
      fh.setRT(100.0);
      fh.setMZ(channels[i].center);
      fh.setUniqueId(i + 1);
      cf.insert(fh);
      total_intensity += 1000.0 * (i + 1);
    }
    cf.setIntensity(total_intensity);
    cm_in.push_back(cf);

    // Run quantify with isotope_correction disabled, so the correction matrix is not applied
    IsobaricQuantifier iq(&tmt32_q);
    Param p;
    p.setValue("isotope_correction", "false");
    p.setValue("normalization", "false");
    iq.setParameters(p);

    ConsensusMap cm_out;
    iq.quantify(cm_in, cm_out);

    TEST_EQUAL(cm_out.size(), 1)
    ABORT_IF(cm_out.size() != 1)

    // Intensities must be preserved (no correction applied)
    auto cf_it = cm_out[0].begin();
    for (Size i = 0; i < n_channels; ++i)
    {
      TEST_REAL_SIMILAR(cf_it->getIntensity(), 1000.0 * (i + 1))
      ++cf_it;
    }
  }
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST
