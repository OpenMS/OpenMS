// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Stephan Aiche$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
///////////////////////////

#include <OpenMS/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.h>

#include <OpenMS/DATASTRUCTURES/Matrix.h>

using namespace OpenMS;
using namespace std;

START_TEST(TMTSixPlexQuantitationMethod, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

TMTSixPlexQuantitationMethod* ptr = nullptr;
TMTSixPlexQuantitationMethod* null_ptr = nullptr;
START_SECTION(TMTSixPlexQuantitationMethod())
{
	ptr = new TMTSixPlexQuantitationMethod();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~TMTSixPlexQuantitationMethod())
{
	delete ptr;
}
END_SECTION

START_SECTION((const std::string& getMethodName() const ))
{
  TMTSixPlexQuantitationMethod quant_meth;
  TEST_EQUAL(quant_meth.getMethodName(), "tmt6plex")
}
END_SECTION

START_SECTION((const IsobaricChannelList& getChannelInformation() const ))
{
  TMTSixPlexQuantitationMethod quant_meth;
  IsobaricQuantitationMethod::IsobaricChannelList channel_list = quant_meth.getChannelInformation();
  
  TEST_EQUAL(channel_list.size(), 6)
  ABORT_IF(channel_list.size() != 6)
  
  // descriptions are empty by default
  TEST_STRING_EQUAL(channel_list[0].description, "")
  TEST_STRING_EQUAL(channel_list[1].description, "")
  TEST_STRING_EQUAL(channel_list[2].description, "")
  TEST_STRING_EQUAL(channel_list[3].description, "")
  TEST_STRING_EQUAL(channel_list[4].description, "")
  TEST_STRING_EQUAL(channel_list[5].description, "")
    
  // check masses&co
  TEST_EQUAL(channel_list[0].name, 126)
  TEST_EQUAL(channel_list[0].id, 0)
  TEST_EQUAL(channel_list[0].center, 126.127725)
        
  TEST_EQUAL(channel_list[1].name, 127)
  TEST_EQUAL(channel_list[1].id, 1)
  TEST_EQUAL(channel_list[1].center, 127.124760)

  TEST_EQUAL(channel_list[2].name, 128)
  TEST_EQUAL(channel_list[2].id, 2)
  TEST_EQUAL(channel_list[2].center, 128.134433)

  TEST_EQUAL(channel_list[3].name, 129)
  TEST_EQUAL(channel_list[3].id, 3)
  TEST_EQUAL(channel_list[3].center, 129.131468)

  TEST_EQUAL(channel_list[4].name, 130)
  TEST_EQUAL(channel_list[4].id, 4)
  TEST_EQUAL(channel_list[4].center, 130.141141)

  TEST_EQUAL(channel_list[5].name, 131)
  TEST_EQUAL(channel_list[5].id, 5)
  TEST_EQUAL(channel_list[5].center, 131.138176)

}
END_SECTION

START_SECTION((Size getNumberOfChannels() const ))
{
  TMTSixPlexQuantitationMethod quant_meth;
  TEST_EQUAL(quant_meth.getNumberOfChannels(), 6)
}
END_SECTION

START_SECTION((virtual Matrix<double> getIsotopeCorrectionMatrix() const ))
{
  TMTSixPlexQuantitationMethod quant_meth;

  Matrix<double> m = quant_meth.getIsotopeCorrectionMatrix();
  TEST_EQUAL(m.rows(), 6)
  TEST_EQUAL(m.cols(), 6)
    
  ABORT_IF(m.rows() != 6)
  ABORT_IF(m.cols() != 6)

  /**
0.9390    0.0050         0         0         0         0
   0.0610    0.9280    0.0110         0         0         0
        0    0.0670    0.9470    0.0170         0         0
        0         0    0.0420    0.9420    0.0160    0.0020
        0         0         0    0.0410    0.9630    0.0320
        0         0         0         0    0.0210    0.9380
  */

  double real_m[6][6] = {{0.939, 0.0050, 0, 0,0 ,0},
                         {0.0610, 0.928, 0.0110, 0, 0 ,0},
                         {0, 0.0670, 0.947, 0.0170,0,0},
                         {0, 0, 0.0420, 0.942, 0.0160, 0.0020},
                         {0, 0, 0, 0.0410,0.963,0.0320},
                         {0, 0, 0, 0, 0.0210, 0.938}
  };

  for (Size i = 0; i < m.rows(); ++i)
  {
    for (Size j = 0; j < m.cols(); ++j)
    {
      if (i == j) { TEST_TRUE(m(i,j) > 0.5) } // diagonal entries should be largest
      else { TEST_TRUE(m(i,j) < 0.5) }
    }
  }
}
END_SECTION

START_SECTION([EXTRA] getIsotopeCorrectionMatrix() with reporter_resolution)
{
  // lot XH351170: 126, 127N, 128C, 129N, 130C, 131
  const std::vector<std::string> lot{"0.0/0.0/8.3/0.3", "0.0/0.1/7.8/0.1", "0.0/1.3/5.7/0.1",
                                     "0.0/1.5/5.7/0.1", "0.0/3.1/3.6/0.0", "0.1/2.9/3.8/0.0"};
  TMTSixPlexQuantitationMethod nominal;
  TEST_STRING_EQUAL(nominal.getParameters().getValue("reporter_resolution").toString(), "nominal")
  Param p = nominal.getParameters();
  p.setValue("correction_matrix", lot);
  nominal.setParameters(p);
  p.setValue("reporter_resolution", "resolved");
  TMTSixPlexQuantitationMethod resolved;
  resolved.setParameters(p);

  const Matrix<double> n = nominal.getIsotopeCorrectionMatrix();
  const Matrix<double> r = resolved.getIsotopeCorrectionMatrix();
  ABORT_IF(n.rows() != 6 || r.rows() != 6)

  // the data sheet gives the impurities relative to the main peak (100 %): of 100 + 8.6 ions of 126, 100 are in its own
  // channel; nominal: 126 sends its +1 (8.3 %) to 127N and its +2 (0.3 %) to 128C
  TEST_REAL_SIMILAR(n(1, 0), 8.3 / 108.6)
  TEST_REAL_SIMILAR(n(2, 0), 0.3 / 108.6)
  // resolved: the +1 is on the unmeasured 127C, the +2 still on 128C
  TEST_REAL_SIMILAR(r(1, 0), 0.0)
  TEST_REAL_SIMILAR(r(2, 0), 0.3 / 108.6)
  // 128C (impurities 7.1 %): -1 (1.3 %) and +1 (5.7 %) gone, the +2 on 130C kept
  TEST_REAL_SIMILAR(n(1, 2), 1.3 / 107.1)
  TEST_REAL_SIMILAR(r(1, 2), 0.0)
  TEST_REAL_SIMILAR(r(3, 2), 0.0)
  TEST_REAL_SIMILAR(r(4, 2), 0.1 / 107.1)
  // the diagonal is the same: every impurity leaves the channel in both modes
  for (Size c = 0; c < 6; ++c)
  {
    TEST_REAL_SIMILAR(r(c, c), n(c, c))
  }
  TEST_REAL_SIMILAR(r(0, 0), 100.0 / 108.6) // 0.921, not 100 % - 8.6 % = 0.914
  TEST_REAL_SIMILAR(r(2, 2), 100.0 / 107.1)
  // a column of the label's ions sums to 1 when all its impurities land on 6-plex channels (nominal 128C)
  TEST_REAL_SIMILAR(n(0, 2) + n(1, 2) + n(2, 2) + n(3, 2) + n(4, 2) + n(5, 2), 1.0)

  // the same as tmt10plex with the rows on 126, 127N, 128C, 129N, 130C, 131
  const Size ten_index[6] = {0, 1, 4, 5, 8, 9};
  std::vector<std::string> ten_rows(10, "0.0/0.0/0.0/0.0");
  for (Size c = 0; c < 6; ++c) ten_rows[ten_index[c]] = lot[c];
  TMTTenPlexQuantitationMethod ten;
  Param tp = ten.getParameters();
  tp.setValue("correction_matrix", ten_rows);
  ten.setParameters(tp);
  const Matrix<double> t = ten.getIsotopeCorrectionMatrix();
  for (Size i = 0; i < 6; ++i)
  {
    for (Size j = 0; j < 6; ++j)
    {
      TEST_REAL_SIMILAR(r(i, j), t(ten_index[i], ten_index[j]))
    }
  }

  // invalid values are refused
  p.setValue("reporter_resolution", "high");
  TMTSixPlexQuantitationMethod invalid;
  TEST_EXCEPTION(Exception::InvalidParameter, invalid.setParameters(p))
}
END_SECTION

START_SECTION((Size getReferenceChannel() const ))
{
  TMTSixPlexQuantitationMethod quant_meth;
  TEST_EQUAL(quant_meth.getReferenceChannel(), 0)
    
  Param p;
  p.setValue("reference_channel",128);
  quant_meth.setParameters(p);
  
  TEST_EQUAL(quant_meth.getReferenceChannel(), 2)
}
END_SECTION

START_SECTION((TMTSixPlexQuantitationMethod(const TMTSixPlexQuantitationMethod &other)))
{
  TMTSixPlexQuantitationMethod qm;
  Param p = qm.getParameters();
  p.setValue("channel_127_description", "new_description");
  p.setValue("reference_channel", 129);
  qm.setParameters(p);
  
  TMTSixPlexQuantitationMethod qm2(qm);
  IsobaricQuantitationMethod::IsobaricChannelList channel_list = qm2.getChannelInformation();
  TEST_STRING_EQUAL(channel_list[1].description, "new_description")
  TEST_EQUAL(qm2.getReferenceChannel(), 3)

}
END_SECTION

START_SECTION((TMTSixPlexQuantitationMethod& operator=(const TMTSixPlexQuantitationMethod &rhs)))
{
  TMTSixPlexQuantitationMethod qm;
  Param p = qm.getParameters();
  p.setValue("channel_127_description", "new_description");
  p.setValue("reference_channel", 129);
  qm.setParameters(p);
  
  TMTSixPlexQuantitationMethod qm2 = qm;
  IsobaricQuantitationMethod::IsobaricChannelList channel_list = qm2.getChannelInformation();
  TEST_STRING_EQUAL(channel_list[1].description, "new_description")
  TEST_EQUAL(qm2.getReferenceChannel(), 3)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
