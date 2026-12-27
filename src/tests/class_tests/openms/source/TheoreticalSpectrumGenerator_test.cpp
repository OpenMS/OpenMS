// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg, Eugen Netz $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <iostream>

#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CHEMISTRY/MzPAF.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <map>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>
#include <optional>

///////////////////////////

START_TEST(TheoreticalSpectrumGenerator, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

TheoreticalSpectrumGenerator* ptr = nullptr;
TheoreticalSpectrumGenerator* nullPointer = nullptr;

START_SECTION(TheoreticalSpectrumGenerator())
  ptr = new TheoreticalSpectrumGenerator();
  TEST_NOT_EQUAL(ptr, nullPointer)
  delete ptr;
END_SECTION

START_SECTION(TheoreticalSpectrumGenerator(const TheoreticalSpectrumGenerator& source))
  ptr = new TheoreticalSpectrumGenerator();
  TheoreticalSpectrumGenerator copy(*ptr);
  TEST_EQUAL(copy.getParameters(), ptr->getParameters())

  // getParameters() cannot see the members updateMembers_() caches, so also check
  // that a copy of a configured generator produces the same spectrum
  TheoreticalSpectrumGenerator configured;
  Param p(configured.getParameters());
  p.setValue("add_a_ions", "true");
  p.setValue("a_intensity", 0.5);
  configured.setParameters(p);
  TheoreticalSpectrumGenerator configured_copy(configured);

  AASequence seq = AASequence::fromString("IFSQVGK");
  PeakSpectrum from_source, from_copy;
  configured.getSpectrum(from_source, seq, 1, 1);
  configured_copy.getSpectrum(from_copy, seq, 1, 1);
  TEST_EQUAL(from_copy == from_source, true)
END_SECTION

START_SECTION(~TheoreticalSpectrumGenerator())
  delete ptr;
END_SECTION

ptr = new TheoreticalSpectrumGenerator();
AASequence peptide = AASequence::fromString("IFSQVGK");

START_SECTION(TheoreticalSpectrumGenerator& operator = (const TheoreticalSpectrumGenerator& tsg))
  TheoreticalSpectrumGenerator copy;
  copy = *ptr;
  TEST_EQUAL(copy.getParameters(), ptr->getParameters())

  // same for assignment
  TheoreticalSpectrumGenerator configured;
  Param p(configured.getParameters());
  p.setValue("add_a_ions", "true");
  p.setValue("a_intensity", 0.5);
  configured.setParameters(p);
  TheoreticalSpectrumGenerator assigned;
  assigned = configured;

  PeakSpectrum from_source, from_assigned;
  configured.getSpectrum(from_source, peptide, 1, 1);
  assigned.getSpectrum(from_assigned, peptide, 1, 1);
  TEST_EQUAL(from_assigned == from_source, true)
END_SECTION

START_SECTION(void getSpectrum(PeakSpectrum& spec, const AASequence& peptide, Int min_charge = 1, Int max_charge = 1))
  PeakSpectrum spec;
  ptr->getSpectrum(spec, peptide, 1, 1);
  TEST_EQUAL(spec.size(), 11)

  TOLERANCE_ABSOLUTE(0.001)

  /**  From http://db.systemsbiology.net:8080/proteomicsToolkit/FragIonServlet.html
     Fragment Ion Table, monoisotopic masses

     Seq    #       A            B            C            X            Y            Z         # (+1)

     I     1     86.09647    114.09139    131.11793       -         778.44581    761.42036    7
     F     2    233.16488    261.15980    278.18635    691.34101    665.36174    648.33629    6
     S     3    320.19691    348.19183    365.21838    544.27260    518.29333    501.26788    5
     Q     4    448.25549    476.25040    493.27695    457.24057    431.26130    414.23585    4
     V     5    547.32390    575.31882    592.34537    329.18199    303.20273    286.17727    3
     G     6    604.34537    632.34028    649.36683    230.11358    204.13431    187.10886    2
     K     7    732.44033    760.43524       -         173.09211    147.11285    130.08740    1

  **/
  double result[] = {/*114.091,*/ 147.113, 204.135, 261.16, 303.203, 348.192, 431.262, 476.251, 518.294, 575.319, 632.341, 665.362};
  std::vector<double> result_x = { 691.34101, 544.27260, 457.24057, 329.18199, 230.11358, 173.09211 };
  std::vector<double> result_x_losses = {
      691.34101 - 17.026549095700005,
      691.34101 - 18.01056506379996,
      691.34101,
      544.27260 - 17.026549095700005,
      544.27260 - 18.01056506379996,
      544.27260,
      457.24057 - 17.026549095700005,
      457.24057,
      329.18199 - 17.026549095700005,
      329.18199,
      230.11358 - 17.026549095700005,
      230.11358,
      173.09211 - 17.026549095700005,
      173.09211 };
  std::sort(result_x.begin(), result_x.end());
  std::sort(result_x_losses.begin(), result_x_losses.end());

  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result[i])
  }

  TEST_EQUAL(spec.getMSLevel(), 2);
  TEST_EQUAL(spec.getType(), MSSpectrum::SpectrumSettings::SpectrumType::CENTROID);
  TEST_REAL_SIMILAR(peptide.getMZ(2, Residue::Full), spec.getPrecursors()[0].getMZ());

  spec.clear(true);
  ptr->getSpectrum(spec, peptide, 1, 2);
  TEST_EQUAL(spec.size(), 22)

  TEST_REAL_SIMILAR(peptide.getMZ(3, Residue::Full), spec.getPrecursors()[0].getMZ());

  spec.clear(true);
  Param param(ptr->getParameters());
  param.setValue("add_first_prefix_ion", "true");
  ptr->setParameters(param);
  ptr->getSpectrum(spec, peptide, 1, 1);
  TEST_EQUAL(spec.size(), 12)

  double result2[] = {114.091, 147.113, 204.135, 261.16, 303.203, 348.192, 431.262, 476.251, 518.294, 575.319, 632.341, 665.362};
  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result2[i])
  }


  AASequence new_peptide = AASequence::fromString("DFPLANGER");
  /**  From http://db.systemsbiology.net:8080/proteomicsToolkit/FragIonServlet.html
   Seq    #       A            B            C            X            Y            Z         # (+1)
    D     1     88.03990    116.03481    133.06136       -        1018.49583   1001.46928    9
    F     2    235.10831    263.10323    280.12978    929.44815    903.46888    886.44233    8
    P     3    332.16108    360.15599    377.18254    782.37973    756.40047    739.37392    7
    I     4    445.24514    473.24005    490.26660    685.32697    659.34771    642.32116    6
    A     5    516.28225    544.27717    561.30372    572.24291    546.26364    529.23709    5
    N     6    630.32518    658.32009    675.34664    501.20579    475.22653    458.19998    4
    G     7    687.34664    715.34156    732.36811    387.16287    361.18360    344.15705    3
    E     8    816.38924    844.38415    861.41070    330.14140    304.16214    287.13559    2
    R     9    972.49035   1000.48526       -         201.09881    175.11955    158.09300    1
  **/
  double result_all[52-1] = {
   88.03990, 235.10831, 332.16108, 445.24514, 516.28225, 630.32518, 687.34664, 816.38924, /*972.49035, because TSG does not do A-ions of the full peptide*/
   116.03481,  263.10323,  360.15599,  473.24005,  544.27717,  658.32009,  715.34156,  844.38415, 1000.48526,
   133.06136, 280.12978, 377.18254, 490.26660, 561.30372, 675.34664, 732.36811, 861.41070,
   929.44815, 782.37973, 685.32697, 572.24291, 501.20579, 387.16287, 330.14140, 201.09881,
   1018.49583,  903.46888,  756.40047,  659.34771,  546.26364,  475.22653,  361.18360,  304.16214,  175.11955,
   1001.46928,  886.44233,  739.37392,  642.32116,  529.23709,  458.19998,  344.15705,  287.13559,  158.09300
  };
  std::sort(result_all,result_all+52-1);
  spec.clear(true);

  std::vector<double> result_bx = {
   116.03481,  263.10323,  360.15599,  473.24005,  544.27717,  658.32009,  715.34156,  844.38415, 1000.48526,
   929.44815, 782.37973, 685.32697, 572.24291, 501.20579, 387.16287, 330.14140, 201.09881,
  };
  std::sort(result_bx.begin(),result_bx.end());

  param.setValue("add_first_prefix_ion", "true");
  param.setValue("add_a_ions", "true");
  param.setValue("add_b_ions", "true");
  param.setValue("add_c_ions", "true");
  param.setValue("add_x_ions", "true");
  param.setValue("add_y_ions", "true");
  param.setValue("add_z_ions", "true");
  param.setValue("add_precursor_peaks", "true");
  ptr->setParameters(param);
  ptr->getSpectrum(spec, new_peptide, 1, 1);
  TEST_EQUAL(spec.size(), 52-1)

  TEST_REAL_SIMILAR(new_peptide.getMZ(2, Residue::Full), spec.getPrecursors()[0].getMZ());

  vector<double> generated;
  for (Size i = 0; i != spec.size(); ++i)
  {
    generated.push_back(spec[i].getPosition()[0]);
  }

  std::sort(generated.begin(),generated.end());
  for (Size i = 0; i != generated.size(); ++i)
  {
    TEST_REAL_SIMILAR(generated[i], result_all[i])
  }

  // test loss creation and annotation
  spec.clear(true);
  param = ptr->getParameters();
  param.setValue("add_first_prefix_ion", "true");
  param.setValue("add_a_ions", "false");
  param.setValue("add_b_ions", "false");
  param.setValue("add_c_ions", "false");
  param.setValue("add_x_ions", "true");
  param.setValue("add_y_ions", "false");
  param.setValue("add_z_ions", "false");
  param.setValue("add_precursor_peaks", "false");
  param.setValue("add_metainfo", "false");
  param.setValue("add_losses", "true");
  ptr->setParameters(param);
  ptr->getSpectrum(spec, peptide, 1, 1);
  TEST_EQUAL(spec.size(), 14)

  generated.clear();
  for (Size i = 0; i != spec.size(); ++i)
  {
    generated.push_back(spec[i].getPosition()[0]);
  }
  for (Size i = 0; i != generated.size(); ++i)
  {
    TEST_REAL_SIMILAR(generated[i], result_x_losses[i])
  }

  // test loss creation and annotation
  spec.clear(true);
  param = ptr->getParameters();
  param.setValue("add_first_prefix_ion", "true");
  param.setValue("add_a_ions", "false");
  param.setValue("add_b_ions", "false");
  param.setValue("add_c_ions", "false");
  param.setValue("add_x_ions", "true");
  param.setValue("add_y_ions", "false");
  param.setValue("add_z_ions", "false");
  param.setValue("add_precursor_peaks", "false");
  param.setValue("add_metainfo", "true");
  param.setValue("add_losses", "true");
  ptr->setParameters(param);
  ptr->getSpectrum(spec, peptide, 1, 1);
  TEST_EQUAL(spec.size(), 14)

  generated.clear();
  for (Size i = 0; i != spec.size(); ++i)
  {
    generated.push_back(spec[i].getPosition()[0]);
  }
  for (Size i = 0; i != generated.size(); ++i)
  {
    TEST_REAL_SIMILAR(generated[i], result_x_losses[i])
  }

  std::sort(generated.begin(),generated.end());

  // test loss creation and annotation
  spec.clear(true);
  param = ptr->getParameters();
  param.setValue("add_first_prefix_ion", "true");
  param.setValue("add_a_ions", "false");
  param.setValue("add_b_ions", "true");
  param.setValue("add_c_ions", "false");
  param.setValue("add_x_ions", "true");
  param.setValue("add_y_ions", "false");
  param.setValue("add_z_ions", "false");
  param.setValue("add_precursor_peaks", "true");
  param.setValue("add_metainfo", "true");
  param.setValue("add_losses", "true");
  ptr->setParameters(param);
  ptr->getSpectrum(spec, peptide, 1, 1);
  TEST_EQUAL(spec.size(), 30)
  set<std::string> ion_names;
  // ions without losses
  ion_names.insert("b1+");
  ion_names.insert("x1+");
  ion_names.insert("b2+");
  ion_names.insert("x2+");
  ion_names.insert("b3+");
  ion_names.insert("x3+");
  ion_names.insert("b4+");
  ion_names.insert("x4+");
  ion_names.insert("b5+");
  ion_names.insert("x5+");
  ion_names.insert("b6+");
  ion_names.insert("x6+");

  // currently losses are generated independent of ion ladder type (b,y,...)
  // if an amino acid with potential loss is present in the prefix/suffix, then the loss is applied
  // if multiple amino acids with the same e.g. water loss are present in the prefix/suffix ion then the loss is only applied once
  ion_names.insert("x1-H3N1+");
  ion_names.insert("x2-H3N1+");
  ion_names.insert("x3-H3N1+");
  ion_names.insert("b3-H2O1+");
  ion_names.insert("x4-H3N1+");
  ion_names.insert("b4-H2O1+");
  ion_names.insert("b4-H3N1+");
  ion_names.insert("x5-H2O1+");
  ion_names.insert("x5-H3N1+");
  ion_names.insert("b5-H2O1+");
  ion_names.insert("b5-H3N1+");
  ion_names.insert("b6-H2O1+");
  ion_names.insert("b6-H3N1+");
  ion_names.insert("x6-H2O1+");
  ion_names.insert("x6-H3N1+");

  // precursors
  ion_names.insert("[M+H-H2O]+");
  ion_names.insert("[M+H-NH3]+");
  ion_names.insert("[M+H]+");

  PeakSpectrum::StringDataArray string_array = spec.getStringDataArrays().at(0);

  // check if all losses have been annotated
  for (Size i = 0; i != spec.size(); ++i)
  {
    std::string name = string_array[i];
    if (ion_names.find(name) == ion_names.end())
    {
      std::cout << "Ion name generated by TSG: " << name << " not found in list of exected ion names." << std::endl;
      std::cout << "Expected ion names:" << std::endl;
      for (const auto& ion : ion_names)
      {
        std::cout << ion << std::endl;
      }
    }
    TEST_EQUAL(ion_names.find(name) != ion_names.end(), true);
  }

  // test for charges stored in IntegerDataArray
  PeakSpectrum charge3_spec;
  ptr->getSpectrum(charge3_spec, peptide, 1, 3);
  PeakSpectrum::IntegerDataArray charge_array = charge3_spec.getIntegerDataArrays().at(0);

  int charge_counts[3] = {0, 0, 0};
  for (Size i = 0; i != charge3_spec.size(); ++i)
  {
    charge_counts[charge_array[i]-1]++;
  }
  TEST_EQUAL(charge_counts[0], 27)
  TEST_EQUAL(charge_counts[1], 27)
  TEST_EQUAL(charge_counts[2], 30) // 3 more for [M+H], [M+H]-H20, [M+H]-NH3

  // test getSpectrum with one specific charge != 1
  spec.clear(true);
  ptr->getSpectrum(spec, peptide, 3, 3);
  TEST_EQUAL(spec.size(), 30)

  TEST_REAL_SIMILAR(peptide.getMZ(4, Residue::Full), spec.getPrecursors()[0].getMZ());

  ion_names.clear();
  // ions without losses
  ion_names.insert("b1+++");
  ion_names.insert("x1+++");
  ion_names.insert("b2+++");
  ion_names.insert("x2+++");
  ion_names.insert("b3+++");
  ion_names.insert("x3+++");
  ion_names.insert("b4+++");
  ion_names.insert("x4+++");
  ion_names.insert("b5+++");
  ion_names.insert("x5+++");
  ion_names.insert("b6+++");
  ion_names.insert("x6+++");

  // currently losses are generated independent of ion ladder type (b,y,...)
  // if an amino acid with potential loss is present in the prefix/suffix, then the loss is applied
  // if multiple amino acids with the same e.g. water loss are present in the prefix/suffix ion then the loss is only applied once
  ion_names.insert("x1-H3N1+++");
  ion_names.insert("x2-H3N1+++");
  ion_names.insert("x3-H3N1+++");
  ion_names.insert("b3-H2O1+++");
  ion_names.insert("x4-H3N1+++");
  ion_names.insert("b4-H2O1+++");
  ion_names.insert("b4-H3N1+++");
  ion_names.insert("x5-H2O1+++");
  ion_names.insert("x5-H3N1+++");
  ion_names.insert("b5-H2O1+++");
  ion_names.insert("b5-H3N1+++");
  ion_names.insert("b6-H2O1+++");
  ion_names.insert("b6-H3N1+++");
  ion_names.insert("x6-H2O1+++");
  ion_names.insert("x6-H3N1+++");

  // precursors
  ion_names.insert("[M+3H-H2O]+++");
  ion_names.insert("[M+3H-NH3]+++");
  ion_names.insert("[M+3H]+++");

  string_array = spec.getStringDataArrays().at(0);

  // check if all losses have been annotated
  for (Size i = 0; i != spec.size(); ++i)
  {
    std::string name = string_array[i];
    if (ion_names.find(name) == ion_names.end())
    {
      std::cout << "Test Error: " << name << " not found." << std::endl;
    }
    TEST_EQUAL(ion_names.find(name) != ion_names.end(), true)
  }

  charge_array = spec.getIntegerDataArrays().at(0);

  charge_counts[0] = 0;
  charge_counts[1] = 0;
  charge_counts[2] = 0;
  for (Size i = 0; i != spec.size(); ++i)
  {
    charge_counts[charge_array[i]-1]++;
  }
  TEST_EQUAL(charge_counts[0], 0)
  TEST_EQUAL(charge_counts[1], 0)
  TEST_EQUAL(charge_counts[2], 30)

  // AbundantImmoniumIons test
  param = ptr->getParameters();
  param.setValue("add_b_ions", "false");
  param.setValue("add_x_ions", "false");
  param.setValue("add_precursor_peaks", "false");
  param.setValue("add_metainfo", "false");
  param.setValue("add_losses", "false");
  param.setValue("add_abundant_immonium_ions", "true");
  ptr->setParameters(param);
  spec.clear(true);
  ptr->getSpectrum(spec, AASequence::fromString("HFYLWCP"), 1, 1);
  TEST_EQUAL(spec.size(), 7)
  TEST_REAL_SIMILAR(spec[0].getPosition()[0], 70.0656)
  TEST_REAL_SIMILAR(spec[1].getPosition()[0], 76.0221)
  TEST_REAL_SIMILAR(spec[2].getPosition()[0], 86.09698)
  TEST_REAL_SIMILAR(spec[3].getPosition()[0], 110.0718)
  TEST_REAL_SIMILAR(spec[4].getPosition()[0], 120.0813)
  TEST_REAL_SIMILAR(spec[5].getPosition()[0], 136.0762)
  TEST_REAL_SIMILAR(spec[6].getPosition()[0], 159.0922)

  spec.clear(true);
  ptr->getSpectrum(spec, AASequence::fromString("H"), 1, 1);
  TEST_EQUAL(spec.size(), 1)

  spec.clear(true);
  ptr->getSpectrum(spec, AASequence::fromString("A"), 1, 1);
  TEST_EQUAL(spec.size(), 0)

  spec.clear(true);
  ptr->getSpectrum(spec, peptide, 1, 1, 4);
  ptr->getSpectrum(spec, new_peptide, 1, 3);
  ABORT_IF(spec.getPrecursors().size() != 2);
  TEST_REAL_SIMILAR(spec.getPrecursors()[0].getMZ(), peptide.getMZ(4));
  TEST_EQUAL(spec.getPrecursors()[0].getCharge(), 4);
  TEST_REAL_SIMILAR(spec.getPrecursors()[1].getMZ(), new_peptide.getMZ(4));
  TEST_EQUAL(spec.getPrecursors()[1].getCharge(), 4);

  spec.clear(true);

  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, ptr->getSpectrum(spec, peptide, 1, 2, 1), "'precursor_charge' has to be higher than or equal to 'max_charge'.");

//  // for quick benchmarking of implementation chances
//  param = ptr->getParameters();
//  param.setValue("add_first_prefix_ion", "true");
//  param.setValue("add_a_ions", "true");
//  param.setValue("add_b_ions", "true");
//  param.setValue("add_c_ions", "true");
//  param.setValue("add_x_ions", "true");
//  param.setValue("add_y_ions", "true");
//  param.setValue("add_z_ions", "true");
//  param.setValue("add_precursor_peaks", "true");
//  param.setValue("add_metainfo", "true");
//  param.setValue("add_losses", "true");
//  ptr->setParameters(param);
//  peptide = AASequence::fromString("PEPTIDEPEPTIDEPEPTIDE");
//  for (Size i = 0; i != 1e4; ++i)
//  {
//    PeakSpectrum spec;
//    ptr->getSpectrum(spec, peptide, 1, 3);
//  }

END_SECTION

START_SECTION(static MSSpectrum generateSpectrum(const Precursor::ActivationMethod& fm, const AASequence& seq, int precursor_charge))
  MSSpectrum spec;
  Precursor prec;

  // Test CID/HCID
  spec = TheoreticalSpectrumGenerator::generateSpectrum(Precursor::ActivationMethod::CID, AASequence::fromString("HFYLWCP"), 1);
  ABORT_IF(spec.size() != 11);
  TEST_REAL_SIMILAR(spec[0].getPosition()[0], 116.0706);
  TEST_REAL_SIMILAR(spec[1].getPosition()[0], 219.0797);
  TEST_REAL_SIMILAR(spec[2].getPosition()[0], 285.1346);
  TEST_REAL_SIMILAR(spec[3].getPosition()[0], 405.1591);
  TEST_REAL_SIMILAR(spec[4].getPosition()[0], 448.1979);
  TEST_REAL_SIMILAR(spec[5].getPosition()[0], 518.2431);
  TEST_REAL_SIMILAR(spec[6].getPosition()[0], 561.2819);
  TEST_REAL_SIMILAR(spec[7].getPosition()[0], 681.3064);
  TEST_REAL_SIMILAR(spec[8].getPosition()[0], 747.3613);
  TEST_REAL_SIMILAR(spec[9].getPosition()[0], 828.3749);
  TEST_REAL_SIMILAR(spec[10].getPosition()[0], 850.3704);

  spec.clear(true);

  // Test ECD/ETD
  spec = TheoreticalSpectrumGenerator::generateSpectrum(Precursor::ActivationMethod::ECD, AASequence::fromString("HFYLWCP"), 1);
  TEST_EQUAL(spec.size(), 17);

  TEST_REAL_SIMILAR(spec[0].getPosition()[0], 100.0518816);
  TEST_REAL_SIMILAR(spec[1].getPosition()[0], 101.0597067);
  TEST_REAL_SIMILAR(spec[2].getPosition()[0], 203.0610665);
  TEST_REAL_SIMILAR(spec[3].getPosition()[0], 204.0688916);
  TEST_REAL_SIMILAR(spec[4].getPosition()[0], 302.1611520);
  TEST_REAL_SIMILAR(spec[5].getPosition()[0], 389.1403798);
  TEST_REAL_SIMILAR(spec[6].getPosition()[0], 390.1482049);
  TEST_REAL_SIMILAR(spec[7].getPosition()[0], 465.2244813);
  TEST_REAL_SIMILAR(spec[8].getPosition()[0], 502.2244442);
  TEST_REAL_SIMILAR(spec[9].getPosition()[0], 503.2322692);
  TEST_REAL_SIMILAR(spec[10].getPosition()[0], 578.3085457);
  // ...

  spec.clear(true);

  // No activation method adds satellite ions (they are opt-in via add_d_ions/add_v_ions/add_w_ions). GLITAK at
  // precursor charge 2 (fragment charge 1) has d and w ions at Leu, Ile and Thr; see "[EXTRA] satellite ions d, v and w".
  {
    const AASequence glitak = AASequence::fromString("GLITAK");
    const std::vector<double> satellite_ions = {101.070939, 228.170653, 242.186303, 341.254717, 343.233982, // d
                                                73.028406, 286.176133, 288.155397, 387.223811, 401.239461, 486.292225}; // w
    auto contains = [](const MSSpectrum& s, double mz)
    {
      return std::any_of(s.begin(), s.end(), [mz](const Peak1D& peak) { return std::fabs(peak.getMZ() - mz) < 1e-4; });
    };
    // ETD: 4 c, 5 z+1 and 5 z+2 ions; EThcD and ETciD: 4 each of a, b, c and 5 each of x, y, z, z+1, z+2; HCD: 4 a, 4 b, 5 y
    const std::vector<std::pair<Precursor::ActivationMethod, Size>> methods = {
      {Precursor::ActivationMethod::ETD, 14}, {Precursor::ActivationMethod::EThcD, 37},
      {Precursor::ActivationMethod::ETciD, 37}, {Precursor::ActivationMethod::HCD, 13}};
    for (const auto& [method, size] : methods)
    {
      spec = TheoreticalSpectrumGenerator::generateSpectrum(method, glitak, 2);
      TEST_EQUAL(spec.size(), size)
      for (double mz : satellite_ions)
      {
        TEST_FALSE(contains(spec, mz))
      }
    }
    spec.clear(true);
  }

  // Test precursor_charge > 2
  spec = TheoreticalSpectrumGenerator::generateSpectrum(Precursor::ActivationMethod::HCID, AASequence::fromString("PEP"), 3);
  TEST_EQUAL(spec.size(), 8);
  TEST_REAL_SIMILAR(spec[0].getPosition()[0], 58.5389);
  TEST_REAL_SIMILAR(spec[1].getPosition()[0], 100.0574);
  TEST_REAL_SIMILAR(spec[2].getPosition()[0], 114.0549);
  TEST_REAL_SIMILAR(spec[3].getPosition()[0], 116.0706);
  TEST_REAL_SIMILAR(spec[4].getPosition()[0], 123.0602);
  TEST_REAL_SIMILAR(spec[5].getPosition()[0], 199.1077);
  TEST_REAL_SIMILAR(spec[6].getPosition()[0], 227.1026);
  TEST_REAL_SIMILAR(spec[7].getPosition()[0], 245.1131);

  // Test not supported activation method
  TEST_EXCEPTION(Exception::InvalidParameter, TheoreticalSpectrumGenerator::generateSpectrum(Precursor::ActivationMethod::SORI, AASequence::fromString("PEP"), 1));

END_SECTION

START_SECTION(([EXTRA] bugfix test where losses lead to formulae with negative element frequencies))
{
  // this tests for the loss of CONH2 on Arginine, however it is not clear how
  // this loss would occur in the first place.
  AASequence tmp_aa = AASequence::fromString("RDAGGPALKK");
  PeakSpectrum tmp;
  TheoreticalSpectrumGenerator t_gen;
  Param params;

  params.setValue("isotope_model", "coarse");
  params.setValue("add_losses", "true");
  params.setValue("add_first_prefix_ion", "true");
  params.setValue("add_a_ions", "true");
  t_gen.setParameters(params);

  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp.size(), 212)

  tmp.clear(true);
  params.setValue("isotope_model", "coarse");
  params.setValue("add_losses", "true");
  params.setValue("add_first_prefix_ion", "false");
  params.setValue("add_a_ions", "true");
  t_gen.setParameters(params);
  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp_aa[0].hasNeutralLoss(), true)
  TEST_EQUAL(tmp.size(), 198)

  tmp_aa = AASequence::fromString("RDK");
  tmp.clear(true);
  params.setValue("isotope_model", "none");
  params.setValue("add_losses", "true");
  params.setValue("add_first_prefix_ion", "true");
  params.setValue("add_a_ions", "true");
  params.setValue("add_b_ions", "false");
  params.setValue("add_y_ions", "false");
  params.setValue("add_metainfo", "true");
  t_gen.setParameters(params);

  TEST_EQUAL(tmp.size(), 0)
  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  // TEST_EQUAL(tmp.size(), 8)

  tmp.clear(true);
  params.setValue("add_losses", "true");
  params.setValue("add_first_prefix_ion", "true");
  params.setValue("add_a_ions", "true");
  params.setValue("add_b_ions", "false");
  params.setValue("add_y_ions", "false");
  params.setValue("add_metainfo", "false");
  t_gen.setParameters(params);

  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  // TEST_EQUAL(tmp.size(), 8)
}
END_SECTION

START_SECTION(([EXTRA] test monomer extreme case))
{
  AASequence tmp_aa = AASequence::fromString("R");
  PeakSpectrum tmp;
  TheoreticalSpectrumGenerator t_gen;
  Param params;

  params.setValue("add_first_prefix_ion", "true");
  params.setValue("add_x_ions", "true");
  t_gen.setParameters(params);
  TEST_EXCEPTION(Exception::InvalidSize, t_gen.getSpectrum(tmp, tmp_aa, 1, 1));

  params.setValue("add_first_prefix_ion", "true");
  params.setValue("add_x_ions", "false");
  params.setValue("add_c_ions", "true");
  t_gen.setParameters(params);
  TEST_EXCEPTION(Exception::InvalidSize, t_gen.getSpectrum(tmp, tmp_aa, 1, 1));

  params.setValue("add_x_ions", "false");
  params.setValue("add_c_ions", "false");
  params.setValue("add_precursor_peaks", "true");
  t_gen.setParameters(params);
  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp.size(), 3)
}
END_SECTION

START_SECTION(([EXTRA] test isotope clusters for all peak types))
{
  AASequence tmp_aa = AASequence::fromString("ARRGH");
  PeakSpectrum spec;
  TheoreticalSpectrumGenerator t_gen;
  Param params;
  params.setValue("isotope_model", "coarse");
  params.setValue("max_isotope", 2);
  params.setValue("add_b_ions", "false");
  t_gen.setParameters(params);

  // isotope cluster for y-ions
  t_gen.getSpectrum(spec, tmp_aa, 2, 2);
  TEST_EQUAL(spec.size(), 8)

  TOLERANCE_ABSOLUTE(0.001)
  double neutron_shift = Constants::C13C12_MASSDIFF_U;

  // 4 monoisotopic masses, 4 second peaks with added neutron mass / 2
  std::vector<double> result = {
    78.54206,
    107.05279,
    185.10335,
    263.15390,

    78.54206+(neutron_shift/2),
    107.05279+(neutron_shift/2),
    185.10335+(neutron_shift/2),
    263.15390+(neutron_shift/2)
  };

  std::sort(result.begin(), result.end());
  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result[i])
  }

  spec.clear(true);
  params.setValue("isotope_model", "fine");
  params.setValue("max_isotope", 2);
  params.setValue("add_b_ions", "false");
  t_gen.setParameters(params);

  // isotope cluster for y-ions
  t_gen.getSpectrum(spec, tmp_aa, 2, 2);
  TEST_EQUAL(spec.size(), 10)

  result = {
    78.54206,
    107.05279,
    185.10335,
    263.15390,

    // 405: POS: 78.54256367545 INT: 0.921514272689819
    79.04424117545,
    // 405: POS: 107.0532957233 INT: 0.89608770608902
    107.5549732233,
    // 405: POS: 185.1038514147 INT: 0.824628114700317
    185.6023689147,
    185.6055289147,
    // 405: POS: 263.1544071061 INT: 0.758867204189301
    263.6529246061,
    263.6560846061,
  };
  std::sort(result.begin(), result.end());
  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result[i])
  }

  spec.clear(true);
  params.setValue("isotope_model", "fine");
  params.setValue("max_isotope", 2);
  params.setValue("max_isotope_probability", 0.20);
  params.setValue("add_b_ions", "false");
  t_gen.setParameters(params);

  // isotope cluster for y-ions
  t_gen.getSpectrum(spec, tmp_aa, 2, 2);
  TEST_EQUAL(spec.size(), 5)

  result = {
    78.54206,
    107.05279,
    185.10335,
    263.15390,

    // 405: POS: 78.54256367545 INT: 0.921514272689819
    // 405: POS: 107.0532957233 INT: 0.89608770608902
    // 405: POS: 185.1038514147 INT: 0.824628114700317
    // 405: POS: 263.1544071061 INT: 0.758867204189301
    263.6560846061,
  };
  std::sort(result.begin(), result.end());
  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result[i])
  }

  spec.clear(true);
  params.setValue("isotope_model", "fine");
  params.setValue("max_isotope", 2);
  params.setValue("max_isotope_probability", 0.01);
  params.setValue("add_b_ions", "false");
  t_gen.setParameters(params);

  // isotope cluster for y-ions
  t_gen.getSpectrum(spec, tmp_aa, 2, 2);
  // TEST_EQUAL(spec.size(), 34)

  // isotope cluster for losses
  spec.clear(true);
  params.setValue("isotope_model", "coarse");
  params.setValue("add_losses", "true");
  params.setValue("add_b_ions", "false");
  t_gen.setParameters(params);
  t_gen.getSpectrum(spec, tmp_aa, 1, 2);
  TEST_EQUAL(spec.size(), 40)

  double proton_shift = Constants::PROTON_MASS_U;
  // 10 monoisotopic peaks with charge=1, 10 second peaks, 20 with charge=2
  std::vector<double> result_losses = { 156.07675, 213.09821, 325.18569, 327.17753, 352.17278, 369.19932, 481.28680, 483.27864, 508.27389, 525.30044,
	   156.07675+neutron_shift, 213.09821+neutron_shift, 325.18569+neutron_shift, 327.17753+neutron_shift, 352.17278+neutron_shift, 369.19932+neutron_shift, 481.28680+neutron_shift, 483.27864+neutron_shift, 508.27389+neutron_shift, 525.30044+neutron_shift,
	  (156.07675+proton_shift)/2, (213.09821+proton_shift)/2, (325.18569+proton_shift)/2, (327.17753+proton_shift)/2, (352.17278+proton_shift)/2, (369.19932+proton_shift)/2, (481.28680+proton_shift)/2, (483.27864+proton_shift)/2, (508.27389+proton_shift)/2, (525.30044+proton_shift)/2,
	  (156.07675+proton_shift)/2+(neutron_shift/2), (213.09821+proton_shift)/2+(neutron_shift/2), (325.18569+proton_shift)/2+(neutron_shift/2), (327.17753+proton_shift)/2+(neutron_shift/2), (352.17278+proton_shift)/2+(neutron_shift/2),
	  (369.19932+proton_shift)/2+(neutron_shift/2), (481.28680+proton_shift)/2+(neutron_shift/2), (483.27864+proton_shift)/2+(neutron_shift/2), (508.27389+proton_shift)/2+(neutron_shift/2), (525.30044+proton_shift)/2+(neutron_shift/2)};

  std::sort(result_losses.begin(), result_losses.end());
  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result_losses[i])
  }
  result_losses = { 0.927642, 0.0723581}; // check intensity
  for (Size i = 0; i != 2; ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getIntensity(), result_losses[i])
  }

  // last two entries:
  TEST_REAL_SIMILAR( spec[ spec.size() -2 ].getMZ(), 525.30044)
  TEST_REAL_SIMILAR( spec[ spec.size() -1 ].getMZ(), 526.304)

  spec.clear(true);
  params.setValue("isotope_model", "fine");
  params.setValue("max_isotope_probability", 0.05);
  params.setValue("add_losses", "true");
  params.setValue("add_b_ions", "false");
  t_gen.setParameters(params);
  t_gen.getSpectrum(spec, tmp_aa, 1, 2);
  TEST_EQUAL(spec.size(), 50)

  result_losses = { 78.5426, 79.0442, 107.0532, 107.5549};
  for (Size i = 0; i != 4; ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getMZ(), result_losses[i])
  }
  result_losses = { 0.921514, 0.0598011, 0.896088, 0.0775347}; // check intensity
  for (Size i = 0; i != 4; ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getIntensity(), result_losses[i])
  }

  // last entries
  TEST_REAL_SIMILAR( spec[ spec.size() -5 ].getMZ(), 509.271)
  TEST_REAL_SIMILAR( spec[ spec.size() -4 ].getMZ(), 509.277)
  TEST_REAL_SIMILAR( spec[ spec.size() -3 ].getMZ(), 525.301)
  TEST_REAL_SIMILAR( spec[ spec.size() -2 ].getMZ(), 526.298)
  TEST_REAL_SIMILAR( spec[ spec.size() -1 ].getMZ(), 526.304)

  // isotope cluster for precursor peaks with losses
  spec.clear(true);
  params.setValue("add_precursor_peaks", "true");
  params.setValue("isotope_model", "coarse");
  params.setValue("add_b_ions", "false");
  params.setValue("add_y_ions", "false");

  t_gen.setParameters(params);
  t_gen.getSpectrum(spec, tmp_aa, 2, 2);
  TEST_EQUAL(spec.size(), 6)

  // 3 monoisotopic peaks, 3 second peaks
  double result_precursors[] = {
    (578.32698+proton_shift)/2,
      (579.31100+proton_shift)/2,
        (596.33755+proton_shift)/2,

    (578.32698+proton_shift)/2+(neutron_shift/2),
      (579.31100+proton_shift)/2+(neutron_shift/2),
        (596.33755+proton_shift)/2+(neutron_shift/2)};

  std::sort(result_precursors, result_precursors+6);
  for (Size i = 0; i != spec.size(); ++i)
  {
    TEST_REAL_SIMILAR(spec[i].getPosition()[0], result_precursors[i])
  }

  spec.clear(true);
  params.setValue("add_precursor_peaks", "true");
  params.setValue("isotope_model", "fine");
  params.setValue("add_b_ions", "false");
  params.setValue("add_y_ions", "false");

  t_gen.setParameters(params);
  t_gen.getSpectrum(spec, tmp_aa, 2, 2);
  TEST_EQUAL(spec.size(), 12)

  TEST_REAL_SIMILAR(spec[0].getMZ(), (578.32698+proton_shift)/2 )
  TEST_REAL_SIMILAR(spec[1].getMZ(), (579.31100+proton_shift)/2 )
  TEST_REAL_SIMILAR(spec[11].getMZ(), (598.34481333943+proton_shift)/2 )
}
END_SECTION

START_SECTION(([EXTRA] test SpectrumAnnotator ))
{
  // use same params as SpectrumAnnotator
  AASequence tmp_aa = AASequence::fromString("IALSRPNVEVVALNDPFITNDYAAYM(Oxidation)FK");
  PeakSpectrum tmp;
  TheoreticalSpectrumGenerator t_gen;
  Param tgp;
  tgp.setValue("add_metainfo", "true");
  tgp.setValue("add_losses", "true");
  tgp.setValue("add_precursor_peaks", "true");
  tgp.setValue("add_abundant_immonium_ions", "true");
  tgp.setValue("add_first_prefix_ion", "true");
  tgp.setValue("add_y_ions", "true");
  tgp.setValue("add_b_ions", "true");
  tgp.setValue("add_a_ions", "true");
  tgp.setValue("add_x_ions", "true");
  t_gen.setParameters(tgp);
  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp.size(), 465)

  tmp.clear(true);
  tgp.setValue("add_metainfo", "true");
  tgp.setValue("add_losses", "true");
  tgp.setValue("add_precursor_peaks", "false");
  tgp.setValue("add_abundant_immonium_ions", "false");
  tgp.setValue("add_first_prefix_ion", "false");
  tgp.setValue("add_y_ions", "false");
  tgp.setValue("add_b_ions", "false");
  tgp.setValue("add_a_ions", "true");
  tgp.setValue("add_x_ions", "false");
  t_gen.setParameters(tgp);
  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp.size(), 121)

  // for (Size k = 0; k < tmp.size(); k++)
  // {
  //   std::cout << tmp[k] << " -- " << tmp.getStringDataArrays()[0][k] << std::endl;
  // }

}
END_SECTION

START_SECTION(([EXTRA] test first prefix loss))
{
  AASequence tmp_aa = AASequence::fromString("RDAGGPALKK");
  PeakSpectrum tmp;
  TheoreticalSpectrumGenerator t_gen;
  Param params;

  params.setValue("isotope_model", "none");
  params.setValue("add_losses", "true");
  params.setValue("add_first_prefix_ion", "true");
  params.setValue("add_a_ions", "true");
  params.setValue("add_metainfo", "true");
  t_gen.setParameters(params);

  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp.size(), 107)

  auto anno = tmp.getStringDataArrays()[0];
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1+") != anno.end(), true)
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1-H3N1+") != anno.end(), true)
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1-C1H2N2+") != anno.end(), true)
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1-C1H2N1O1+") != anno.end(), true)

  // test without prefix ion (but still requires correct losses elsewhere)
  tmp.clear(true);
  params.setValue("add_first_prefix_ion", "false");
  t_gen.setParameters(params);
  t_gen.getSpectrum(tmp, tmp_aa, 1, 1);
  TEST_EQUAL(tmp_aa[0].hasNeutralLoss(), true)
  TEST_EQUAL(tmp.size(), 99) // missing a1 and b1 ions as well as their losses -H3N1+ C1H2N2+ -C1H2N1O1+

  anno = tmp.getStringDataArrays()[0];
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1+") == anno.end(), true)
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1-H3N1+") == anno.end(), true)
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1-C1H2N2+") == anno.end(), true)
  TEST_EQUAL(std::find(anno.begin(), anno.end(), "b1-C1H2N1O1+") == anno.end(), true)
}
END_SECTION

START_SECTION([EXTRA] b-ion and a-ion neutral-loss m/z values)
{
  // #9078: a b/a neutral-loss ion's m/z must equal its base ion m/z minus the
  // neutral-loss mass. The loss sections above pin x-ion loss m/z and b-loss ion
  // *names*, but never the m/z of the b-/a-ion losses (and never a-ion losses at
  // all). Here we assert directly that m/z(<ion>-H2O1) == m/z(<ion>) - mass(H2O)
  // for both the b- and a-ion ladders.
  AASequence pep = AASequence::fromString("IFSQVGK"); // contains S -> water loss
  const double water = EmpiricalFormula("H2O").getMonoWeight();

  TheoreticalSpectrumGenerator tsg;
  Param p = tsg.getParameters();
  p.setValue("add_a_ions", "true");
  p.setValue("add_b_ions", "true");
  p.setValue("add_c_ions", "false");
  p.setValue("add_x_ions", "false");
  p.setValue("add_y_ions", "false");
  p.setValue("add_z_ions", "false");
  p.setValue("add_precursor_peaks", "false");
  p.setValue("add_losses", "true");
  p.setValue("add_metainfo", "true");
  tsg.setParameters(p);

  PeakSpectrum spec;
  tsg.getSpectrum(spec, pep, 1, 1);

  std::map<std::string, double> mz;
  const PeakSpectrum::StringDataArray& names = spec.getStringDataArrays().at(0);
  for (Size i = 0; i < spec.size(); ++i) { mz[std::string(names[i])] = spec[i].getPosition()[0]; }

  Size b_checked = 0, a_checked = 0;
  for (const auto& kv : mz)
  {
    const std::string& name = kv.first;
    const std::string::size_type loss_pos = name.find("-H2O1+");
    if (loss_pos != std::string::npos && (name[0] == 'b' || name[0] == 'a'))
    {
      const std::string base = name.substr(0, loss_pos) + "+"; // "b3-H2O1+" -> "b3+"
      if (mz.count(base))
      {
        TEST_REAL_SIMILAR(kv.second, mz[base] - water)
        if (name[0] == 'b') { ++b_checked; } else { ++a_checked; }
      }
    }
  }
  // non-vacuous: both ladders must actually contribute water-loss ions
  TEST_EQUAL(b_checked > 0, true)
  TEST_EQUAL(a_checked > 0, true)
}
END_SECTION

START_SECTION([EXTRA] internal fragments include the one next to the C-terminal residue)
{
  // Only internal fragments: no ion series, precursor or immonium peaks
  TheoreticalSpectrumGenerator gen;
  Param p = gen.getParameters();
  p.setValue("add_a_ions", "false");
  p.setValue("add_b_ions", "false");
  p.setValue("add_c_ions", "false");
  p.setValue("add_x_ions", "false");
  p.setValue("add_y_ions", "false");
  p.setValue("add_z_ions", "false");
  p.setValue("add_precursor_peaks", "false");
  p.setValue("add_abundant_immonium_ions", "false");
  p.setValue("add_losses", "false");
  p.setValue("add_internal_fragments", "true");
  p.setValue("add_metainfo", "true");
  gen.setParameters(p);

  // GASP: the only internal fragment is AS (and its a-type AS-CO)
  {
    PeakSpectrum spec;
    gen.getSpectrum(spec, AASequence::fromString("GASP"), 1, 1);
    const PeakSpectrum::StringDataArray& anno = spec.getStringDataArrays()[0];
    TEST_EQUAL(std::find(anno.begin(), anno.end(), "AS") != anno.end(), true)
  }
  // GASPK: AS, ASP and SP
  {
    PeakSpectrum spec;
    gen.getSpectrum(spec, AASequence::fromString("GASPK"), 1, 1);
    const PeakSpectrum::StringDataArray& anno = spec.getStringDataArrays()[0];
    TEST_EQUAL(std::find(anno.begin(), anno.end(), "AS") != anno.end(), true)
    TEST_EQUAL(std::find(anno.begin(), anno.end(), "ASP") != anno.end(), true)
    TEST_EQUAL(std::find(anno.begin(), anno.end(), "SP") != anno.end(), true)
  }
  // GAS has no internal fragment of 2 or more residues
  {
    PeakSpectrum spec;
    gen.getSpectrum(spec, AASequence::fromString("GAS"), 1, 1);
    TEST_EQUAL(spec.empty(), true)
  }
}
END_SECTION

START_SECTION([EXTRA] add_internal_fragments on very short peptides does not hang (unsigned underflow regression))
{
  // Regression for the unsigned underflow in addInternalFragmentPeaks_():
  // the old loop bound 'l < peptide.size() - 1 - 2' underflows to a huge value
  // for peptides shorter than length 4, causing an effectively infinite loop.
  // With the additive bound 'l + 3 < peptide.size()' these calls simply return.
  // Reaching the end of this section (i.e. NOT hanging) is the regression assertion.
  TheoreticalSpectrumGenerator t_gen;
  Param params = t_gen.getParameters();
  params.setValue("add_internal_fragments", "true");
  t_gen.setParameters(params);

  PeakSpectrum spec;
  t_gen.getSpectrum(spec, AASequence::fromString("AC"), 1, 1); // length 2
  t_gen.getSpectrum(spec, AASequence::fromString("A"), 1, 1);  // length 1
  // if we get here the loop terminated for short peptides
  TEST_TRUE(true)

  // a normal-length peptide must still produce internal fragments:
  // turning add_internal_fragments on must add peaks compared to off.
  Param params_off = t_gen.getParameters();
  params_off.setValue("add_internal_fragments", "false");
  t_gen.setParameters(params_off);
  PeakSpectrum spec_off;
  t_gen.getSpectrum(spec_off, AASequence::fromString("PEPTIDEK"), 1, 1);

  t_gen.setParameters(params); // internal fragments on
  PeakSpectrum spec_on;
  t_gen.getSpectrum(spec_on, AASequence::fromString("PEPTIDEK"), 1, 1);

  TEST_TRUE(spec_on.size() > spec_off.size())
}
END_SECTION

START_SECTION(([EXTRA] satellite ions d, v and w))
{
  // The expected m/z values are computed independently from the elemental formulas: d = a + H - loss,
  // v = y - complete side chain, w = z+1 - loss, with the losses of Residue::getSatelliteLossFormula() and
  // Residue::getVLossFormula(). In GLITAK, Gly and Ala have no d/w ion, Leu has one (-C3H7) and Ile (a: -CH3,
  // b: -C2H5) and Thr (a: -CH3, b: -OH) have two each; every residue but Gly has a v ion.
  TOLERANCE_ABSOLUTE(1e-5)
  TOLERANCE_RELATIVE(1.0 + 1e-7)
  const AASequence peptide = AASequence::fromString("GLITAK");
  struct SeriesCase
  {
    std::string series;                                // d, v or w
    std::vector<std::pair<std::string, double>> ions;  // name and m/z at charge 1, ascending
  };
  const std::vector<SeriesCase> cases = {
    {"d", {{"d2", 101.070939}, {"db3", 228.170653}, {"da3", 242.186303}, {"db4", 341.254717}, {"da4", 343.233982}}},
    {"v", {{"v1", 74.023655}, {"v2", 202.118618}, {"v3", 273.155732}, {"v4", 374.203410}, {"v5", 487.287474}}},
    {"w", {{"w1", 73.028406}, {"wb3", 286.176133}, {"wa3", 288.155397}, {"wb4", 387.223811}, {"wa4", 401.239461}, {"w5", 486.292225}}}};
  std::map<std::string, double> mz_of; // over all series, by ion name with charge
  for (const auto& c : cases)
  {
    TheoreticalSpectrumGenerator generator;
    Param p(generator.getParameters());
    p.setValue("add_b_ions", "false");
    p.setValue("add_y_ions", "false");
    p.setValue("add_" + c.series + "_ions", "true");
    p.setValue(c.series + "_intensity", 0.25);
    p.setValue("add_metainfo", "true");
    generator.setParameters(p);
    PeakSpectrum spec;
    generator.getSpectrum(spec, peptide, 1, 2);

    TEST_EQUAL(spec.size(), 2 * c.ions.size())
    TEST_TRUE(spec.isSorted())
    TEST_EQUAL(spec.getStringDataArrays().size(), 1)
    TEST_EQUAL(spec.getIntegerDataArrays().size(), 1)
    if (spec.getStringDataArrays().size() != 1 || spec.getIntegerDataArrays().size() != 1) continue;
    for (Size i = 0; i < spec.size(); ++i)
    {
      const std::string& name = spec.getStringDataArrays()[0][i];
      TEST_EQUAL(name.substr(0, 1), c.series)
      TEST_EQUAL(spec.getIntegerDataArrays()[0][i], Int(std::count(name.begin(), name.end(), '+')))
      TEST_REAL_SIMILAR(spec[i].getIntensity(), 0.25)
      mz_of[name] = spec[i].getMZ();
    }
    for (const auto& [name, mz] : c.ions)
    {
      TEST_EQUAL(mz_of.count(name + "+"), 1)
      TEST_EQUAL(mz_of.count(name + "++"), 1)
      TEST_REAL_SIMILAR(mz_of[name + "+"], mz)
      TEST_REAL_SIMILAR(mz_of[name + "++"], (mz + Constants::PROTON_MASS_U) / 2)
    }
  }

  // Leu and Ile: the same w ions from AASequence (the default subtype is 'a')
  TEST_REAL_SIMILAR(mz_of["w5+"], AASequence::fromString("LITAK").getMZ(1, Residue::WIon))
  TEST_REAL_SIMILAR(mz_of["w5+"], AASequence::fromString("LITAK").getMZ(1, Residue::Zp1Ion) - EmpiricalFormula("C3H7").getMonoWeight())
  TEST_REAL_SIMILAR(mz_of["wa4+"], AASequence::fromString("ITAK").getMZ(1, Residue::WIon))
  TEST_REAL_SIMILAR(mz_of["wb4+"], AASequence::fromString("ITAK").getMZ(1, Residue::Zp1Ion) - EmpiricalFormula("C2H5").getMonoWeight())
  TEST_REAL_SIMILAR(mz_of["da3+"], AASequence::fromString("GLI").getMZ(1, Residue::DIon))
  TEST_REAL_SIMILAR(mz_of["v4++"], AASequence::fromString("ITAK").getMZ(2, Residue::VIon))

  // collects the ion names of a spectrum
  auto namesOf = [](const PeakSpectrum& spec)
  {
    std::vector<std::string> names;
    if (!spec.getStringDataArrays().empty())
    {
      names.assign(spec.getStringDataArrays()[0].begin(), spec.getStringDataArrays()[0].end());
    }
    std::sort(names.begin(), names.end());
    return names;
  };
  TheoreticalSpectrumGenerator generator;
  Param p(generator.getParameters());
  p.setValue("add_metainfo", "true");

  // off by default
  generator.setParameters(p);
  PeakSpectrum spec;
  generator.getSpectrum(spec, peptide, 1, 2);
  for (const std::string& name : namesOf(spec))
  {
    TEST_TRUE(name[0] == 'b' || name[0] == 'y')
  }

  p.setValue("add_b_ions", "false");
  p.setValue("add_y_ions", "false");
  p.setValue("add_d_ions", "true");
  p.setValue("add_w_ions", "true");
  generator.setParameters(p);

  // d1 ions only with add_first_prefix_ion, like a1 ions
  spec.clear(true);
  generator.getSpectrum(spec, AASequence::fromString("LIK"), 1, 1);
  TEST_EQUAL(ListUtils::concatenate(namesOf(spec), ","), "da2+,db2+,w1+,wa2+,wb2+")
  p.setValue("add_first_prefix_ion", "true");
  generator.setParameters(p);
  spec.clear(true);
  generator.getSpectrum(spec, AASequence::fromString("LIK"), 1, 1);
  TEST_EQUAL(ListUtils::concatenate(namesOf(spec), ","), "d1+,da2+,db2+,w1+,wa2+,wb2+")
  TEST_REAL_SIMILAR(spec[0].getMZ(), 44.049476) // d1: a1 of Leu + H - C3H7
  p.setValue("add_first_prefix_ion", "false");

  // a modified residue at the cleavage site gives no satellite ion; terminal modifications shift the masses
  generator.setParameters(p);
  spec.clear(true);
  generator.getSpectrum(spec, AASequence::fromString("GLM(Oxidation)AK"), 1, 1);
  TEST_EQUAL(ListUtils::concatenate(namesOf(spec), ","), "d2+,w1+,w4+")
  PeakSpectrum acetylated;
  generator.getSpectrum(acetylated, AASequence::fromString(".(Acetyl)GLITAK"), 1, 1);
  TEST_EQUAL(acetylated.size(), 11)
  ABORT_IF(acetylated.getStringDataArrays().empty())
  for (Size i = 0; i < acetylated.size(); ++i)
  {
    const std::string& name = acetylated.getStringDataArrays()[0][i];
    const double shift = name[0] == 'd' ? EmpiricalFormula("C2H2O").getMonoWeight() : 0.0;
    TEST_EQUAL(mz_of.count(name), 1)
    TEST_REAL_SIMILAR(acetylated[i].getMZ(), mz_of[name] + shift)
  }

  // Isotope clusters are computed from the formulas: their first peaks are the ions above. As for the other ion
  // types, addIsotopeCluster_() removes the electrons of the H atoms that carry the charge (#11183).
  p.setValue("add_v_ions", "true");
  p.setValue("isotope_model", "coarse");
  p.setValue("max_isotope", 2);
  generator.setParameters(p);
  spec.clear(true);
  generator.getSpectrum(spec, peptide, 1, 2);
  TEST_EQUAL(spec.size(), 64) // (5 d + 5 v + 6 w) * two isotope peaks * two charges
  TEST_TRUE(spec.isSorted())
  ABORT_IF(spec.getStringDataArrays().empty() || spec.getIntegerDataArrays().empty())
  ABORT_IF(spec.getStringDataArrays()[0].size() != spec.size() || spec.getIntegerDataArrays()[0].size() != spec.size())
  for (const auto& c : cases)
  {
    for (const auto& [name, mz] : c.ions)
    {
      for (Int charge : {1, 2})
      {
        double first = std::numeric_limits<double>::max();
        Size count = 0;
        for (Size i = 0; i < spec.size(); ++i)
        {
          if (spec.getStringDataArrays()[0][i] != name || spec.getIntegerDataArrays()[0][i] != charge) continue;
          first = std::min(first, spec[i].getMZ());
          ++count;
        }
        TEST_EQUAL(count, 2)
        TEST_REAL_SIMILAR(first, (mz + (charge - 1) * Constants::PROTON_MASS_U) / charge)
      }
    }
  }
  TOLERANCE_ABSOLUTE(1e-5)
  TOLERANCE_RELATIVE(1.0 + 1e-5)
}
END_SECTION

START_SECTION(([EXTRA] satellite ions at modified termini))
{
  TheoreticalSpectrumGenerator generator;
  Param p(generator.getParameters());
  p.setValue("add_b_ions", "false");
  p.setValue("add_y_ions", "false");
  p.setValue("add_first_prefix_ion", "true");
  p.setValue("add_metainfo", "true");
  p.setValue("max_isotope", 2);

  for (const std::string model : {"none", "coarse"})
  {
    p.setValue("isotope_model", model);
    const Size peaks_per_ion = model == "none" ? 1 : 2;
    const std::string suffix = model == "none" ? "+" : "";
    p.setValue("add_d_ions", "true");
    p.setValue("add_v_ions", "false");
    p.setValue("add_w_ions", "false");
    generator.setParameters(p);

    // Both routes to pyro-Glu must suppress d1, even though subtracting the
    // unmodified Gln loss would leave a formula with no negative atom counts.
    for (const auto* peptide : {".(Glu->pyro-Glu)ELK", ".(Gln->pyro-Glu)QLK"})
    {
      PeakSpectrum spec;
      generator.getSpectrum(spec, AASequence::fromString(peptide), 1, 1);
      ABORT_IF(spec.size() != peaks_per_ion || spec.getStringDataArrays().empty())
      TEST_EQUAL(spec.getStringDataArrays()[0][0], "d2" + suffix)
      TEST_REAL_SIMILAR(spec[0].getMZ(), 155.081505)
    }

    // A generic terminal water loss leaves enough oxygen for da1 of Thr, but
    // subtracting OH for db1 would require one more oxygen than is present.
    ResidueModification dehydration;
    dehydration.setTermSpecificity(ResidueModification::N_TERM);
    dehydration.setDiffFormula(EmpiricalFormula("H-2O-1"));
    dehydration.setDiffMonoMass(dehydration.getDiffFormula().getMonoWeight());
    auto thr = AASequence::fromString("TA");
    thr.setNTerminalModification(&dehydration);
    TEST_TRUE(MzPAF::calculateTheoreticalMZ(MzPAF::parse("da1"), thr).has_value())
    TEST_FALSE(MzPAF::calculateTheoreticalMZ(MzPAF::parse("db1"), thr).has_value())
    PeakSpectrum dehydrated;
    generator.getSpectrum(dehydrated, thr, 1, 1);
    ABORT_IF(dehydrated.size() != peaks_per_ion || dehydrated.getStringDataArrays().empty())
    TEST_EQUAL(dehydrated.getStringDataArrays()[0][0], "da1" + suffix)

    p.setValue("add_d_ions", "false");
    p.setValue("add_v_ions", "true");
    p.setValue("add_w_ions", "true");
    generator.setParameters(p);
    for (const auto* peptide : {"ALM.(UniMod:10)", "ALR.(Arg-loss)"})
    {
      PeakSpectrum spec;
      generator.getSpectrum(spec, AASequence::fromString(peptide), 1, 1);
      ABORT_IF(spec.size() != 2 * peaks_per_ion || spec.getStringDataArrays().empty())
      const auto& names = spec.getStringDataArrays()[0];
      TEST_EQUAL(std::count(names.begin(), names.end(), "v2" + suffix), peaks_per_ion)
      TEST_EQUAL(std::count(names.begin(), names.end(), "w2" + suffix), peaks_per_ion)
      TEST_TRUE(spec[0].getMZ() > 0.0)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] satellite ions agree with MzPAF::calculateTheoreticalMZ))
{
  // Every d, v and w peak equals the m/z MzPAF computes for its name, here with both terminal modifications, modified
  // residues (no satellite ion), first prefix ions and charges up to 3.
  TOLERANCE_ABSOLUTE(1e-6)
  TheoreticalSpectrumGenerator generator;
  Param p(generator.getParameters());
  p.setValue("add_b_ions", "false");
  p.setValue("add_y_ions", "false");
  for (const std::string option : {"add_d_ions", "add_v_ions", "add_w_ions", "add_first_prefix_ion", "add_metainfo"})
  {
    p.setValue(option, "true");
  }
  generator.setParameters(p);
  const AASequence peptide = AASequence::fromString(".(Acetyl)TIVLM(Oxidation)C(Carbamidomethyl)DEK.(Amidated)");
  PeakSpectrum spec;
  generator.getSpectrum(spec, peptide, 1, 3);
  TEST_EQUAL(spec.size(), 63) // per charge: 8 d (two each for Thr and Ile), 6 v and 7 w (two for Ile); none at M, C
  ABORT_IF(spec.getStringDataArrays().empty())
  for (Size i = 0; i < spec.size(); ++i)
  {
    std::string name = spec.getStringDataArrays()[0][i]; // e.g. "da1++" -> mzPAF "da1^2"
    const Size charge = std::count(name.begin(), name.end(), '+');
    name.erase(name.find('+'));
    if (charge > 1) name += "^" + std::to_string(charge);
    const std::optional<double> mz = MzPAF::calculateTheoreticalMZ(MzPAF::parse(name), peptide);
    TEST_TRUE(mz.has_value())
    if (mz.has_value())
    {
      TEST_REAL_SIMILAR(spec[i].getMZ(), *mz)
    }
  }
  TOLERANCE_ABSOLUTE(1e-5)
}
END_SECTION

START_SECTION(bool getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, const AASequence& peptide, Int min_charge, Int max_charge) const)
{
  // the peaks of getSpectrum() bit for bit, in its order, with the terminal series of the ion names
  const std::vector<std::string> peptides = {"PEPTIDEK", "AC", "GG", "IFSQVGK", "C(Carbamidomethyl)PEPM(Oxidation)TIDEK",
    ".(Acetyl)SAMPLER", "PEPTIDE.(Amidated)", "M(Oxidation)M(Oxidation)GGGGGGGGGGGGGK", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAK",
    "Q(Gln->pyro-Glu)VNPSTWDKSNSTK", "LGLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLR", "N(Deamidated)EQ(Deamidated)AK", "WWWWWWWWWWWWWWWWWWWW"};
  const std::vector<std::vector<std::string>> configurations = {{"add_b_ions", "add_y_ions"}, {"add_b_ions", "add_y_ions", "add_c_ions", "add_zp1_ions"},
    {"add_a_ions", "add_b_ions", "add_c_ions", "add_x_ions", "add_y_ions", "add_z_ions", "add_zp1_ions", "add_zp2_ions"}, {"add_y_ions"}};
  for (const auto& on : configurations)
  {
    for (const bool first_prefix_ion : {true, false})
    {
      TheoreticalSpectrumGenerator generator;
      Param p(generator.getParameters());
      for (const std::string ion : {"a", "b", "c", "x", "y", "z", "zp1", "zp2"})
      {
        const std::string name = "add_" + ion + "_ions";
        p.setValue(name, std::find(on.begin(), on.end(), name) != on.end() ? "true" : "false");
      }
      p.setValue("add_first_prefix_ion", first_prefix_ion ? "true" : "false");
      p.setValue("add_metainfo", "true");
      p.setValue("b_intensity", 0.75);
      p.setValue("z_intensity", 0.5);
      generator.setParameters(p);
      for (const std::string& sequence : peptides)
      {
        const AASequence peptide = AASequence::fromString(sequence);
        for (Int max_charge = 1; max_charge <= 4; ++max_charge)
        {
          PeakSpectrum expected;
          generator.getSpectrum(expected, peptide, 1, max_charge);
          PeakSpectrum spectrum;
          std::vector<uint8_t> series;
          TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum, series, peptide, 1, max_charge), true)
          TEST_EQUAL(spectrum.size(), expected.size())
          TEST_EQUAL(series.size(), expected.size())
          bool same = spectrum.size() == expected.size() && series.size() == expected.size();
          for (Size i = 0; same && i < expected.size(); ++i)
          {
            const char letter = expected.getStringDataArrays()[0][i][0];
            const uint8_t expected_series = (letter == 'a' || letter == 'b' || letter == 'c') ? 0 : 1;
            const double mz = spectrum[i].getMZ(), expected_mz = expected[i].getMZ();
            const float intensity = spectrum[i].getIntensity(), expected_intensity = expected[i].getIntensity();
            same = std::memcmp(&mz, &expected_mz, sizeof(double)) == 0 && std::memcmp(&intensity, &expected_intensity, sizeof(float)) == 0
                   && series[i] == expected_series;
          }
          TEST_EQUAL(same, true)
          TEST_EQUAL(spectrum.getStringDataArrays().empty() && spectrum.getIntegerDataArrays().empty(), true)

          // the ordinals and charges of the ion names and the charge array
          PeakSpectrum spectrum2;
          std::vector<uint8_t> series2;
          std::vector<UInt> ordinals;
          std::vector<Int> charges;
          TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum2, series2, ordinals, charges, peptide, 1, max_charge), true)
          bool same2 = spectrum2.size() == expected.size() && series2 == series && ordinals.size() == expected.size()
                       && charges.size() == expected.size();
          for (Size i = 0; same2 && i < expected.size(); ++i)
          {
            const std::string& name = expected.getStringDataArrays()[0][i];
            Size pos = 1;
            while (pos < name.size() && (name[pos] == '.' || name[pos] == '\'')) ++pos;
            UInt ordinal = 0;
            for (; pos < name.size() && name[pos] >= '0' && name[pos] <= '9'; ++pos) ordinal = ordinal * 10 + UInt(name[pos] - '0');
            const std::string charge_str(Size(charges[i] > 0 ? charges[i] : 0), '+');
            const double mz = spectrum2[i].getMZ(), expected_mz = expected[i].getMZ();
            same2 = ordinals[i] == ordinal && charges[i] == expected.getIntegerDataArrays()[0][i]
                    && name.substr(pos) == charge_str && std::memcmp(&mz, &expected_mz, sizeof(double)) == 0;
          }
          TEST_EQUAL(same2, true)

          // the ion types of the ion names ("z." is Zp1Ion, "z'" Zp2Ion); the other outputs as without them
          PeakSpectrum spectrum3;
          std::vector<uint8_t> series3;
          std::vector<UInt> ordinals3;
          std::vector<Int> charges3;
          std::vector<Residue::ResidueType> types;
          TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum3, series3, ordinals3, charges3, types, peptide, 1, max_charge), true)
          bool same3 = spectrum3 == spectrum2 && series3 == series && ordinals3 == ordinals && charges3 == charges
                       && types.size() == expected.size();
          for (Size i = 0; same3 && i < expected.size(); ++i)
          {
            const std::string& name = expected.getStringDataArrays()[0][i];
            same3 = name.substr(0, name.find_first_of("0123456789")) == Residue::residueTypeToIonLetter(types[i]);
          }
          TEST_EQUAL(same3, true)
        }
      }
    }
  }

  // unsupported: the caller falls back to getSpectrum()
  TheoreticalSpectrumGenerator generator;
  PeakSpectrum spectrum;
  std::vector<uint8_t> series;
  TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum, series, AASequence::fromString("K"), 1, 2), false)
  Param p(generator.getParameters());
  p.setValue("add_losses", "true");
  generator.setParameters(p);
  TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum, series, AASequence::fromString("PEPTIDEK"), 1, 2), false)
  for (const std::string satellite : {"add_d_ions", "add_v_ions", "add_w_ions"})
  {
    Param p_satellite(TheoreticalSpectrumGenerator().getParameters());
    p_satellite.setValue(satellite, "true");
    generator.setParameters(p_satellite);
    TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum, series, AASequence::fromString("PEPTIDEK"), 1, 2), false)
  }
}
END_SECTION

START_SECTION(bool getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, std::vector<UInt>& ion_ordinals, std::vector<Int>& ion_charges, const AASequence& peptide, Int min_charge, Int max_charge) const)
{
  // tested with the overload above; unsupported configurations
  TheoreticalSpectrumGenerator generator;
  PeakSpectrum spectrum;
  std::vector<uint8_t> series;
  std::vector<UInt> ordinals;
  std::vector<Int> charges;
  TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum, series, ordinals, charges, AASequence::fromString("K"), 1, 2), false)
}
END_SECTION

START_SECTION(bool getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, std::vector<UInt>& ion_ordinals, std::vector<Int>& ion_charges, std::vector<Residue::ResidueType>& ion_types, const AASequence& peptide, Int min_charge, Int max_charge) const)
{
  // tested with the first overload; unsupported configurations
  TheoreticalSpectrumGenerator generator;
  PeakSpectrum spectrum;
  std::vector<uint8_t> series;
  std::vector<UInt> ordinals;
  std::vector<Int> charges;
  std::vector<Residue::ResidueType> types;
  TEST_EQUAL(generator.getIonSeriesSpectrum(spectrum, series, ordinals, charges, types, AASequence::fromString("K"), 1, 2), false)
}
END_SECTION

START_SECTION([EXTRA] precursor isotope peaks are annotated and appended to existing data arrays)
{
  TheoreticalSpectrumGenerator gen;
  Param p = gen.getParameters();
  p.setValue("isotope_model", "coarse");
  p.setValue("add_metainfo", "true");
  p.setValue("add_b_ions", "false");
  p.setValue("add_y_ions", "false");
  p.setValue("add_precursor_peaks", "true");
  p.setValue("add_all_precursor_charges", "true");
  gen.setParameters(p);
  PeakSpectrum spec;
  spec.getIntegerDataArrays().resize(1);
  spec.getStringDataArrays().resize(1);
  spec.getStringDataArrays()[0].push_back("existing");
  spec.getIntegerDataArrays()[0].push_back(7);
  spec.emplace_back(1000.0, 1.0f);
  gen.getSpectrum(spec, AASequence::fromString("AK"), 1, 2);
  // 3 precursor ions (intact, -H2O, -NH3) x 2 isotopes x 2 charges, plus the pre-existing peak
  TEST_EQUAL(spec.size(), 13)
  TEST_EQUAL(spec.getIntegerDataArrays().size(), 1)
  TEST_EQUAL(spec.getStringDataArrays().size(), 1)
  TEST_EQUAL(spec.getStringDataArrays()[0].size(), 13)
  TEST_EQUAL(spec.getIntegerDataArrays()[0].size(), 13)
  std::map<std::string, Size> names;
  for (const auto& n : spec.getStringDataArrays()[0]) ++names[n];
  TEST_EQUAL(names["existing"], 1)
  for (const std::string n : {"[M+H]+", "[M+H-H2O]+", "[M+H-NH3]+", "[M+2H]++", "[M+2H-H2O]++", "[M+2H-NH3]++"})
  {
    TEST_EQUAL(names[n], 2)
  }
  // monoisotopic peaks at the m/z of the protonated ion: formula + 2 H atoms minus 2 electrons (#11165), / 2
  auto has_mono_peak = [&](EmpiricalFormula f) {
    f += EmpiricalFormula("H2");
    f.setCharge(0);
    const double mz = (f.getMonoWeight() - 2 * Constants::ELECTRON_MASS_U) / 2.0;
    return std::any_of(spec.begin(), spec.end(), [&](const Peak1D& pk) { return std::fabs(pk.getMZ() - mz) < 1e-6; });
  };
  const EmpiricalFormula precursor = AASequence::fromString("AK").getFormula(Residue::Full, 2);
  TEST_EQUAL(has_mono_peak(precursor), true)
  TEST_EQUAL(has_mono_peak(precursor - EmpiricalFormula("H2O")), true)
  TEST_EQUAL(has_mono_peak(precursor - EmpiricalFormula("NH3")), true)
  // the intact precursor coincides with the non-isotope precursor m/z
  const double mh2 = AASequence::fromString("AK").getMZ(2, Residue::Full);
  TEST_EQUAL(std::any_of(spec.begin(), spec.end(), [&](const Peak1D& pk) { return std::fabs(pk.getMZ() - mh2) < 1e-6; }), true)
}
END_SECTION

delete ptr;

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] isotope_model peaks start at the same m/z as the non-isotope peaks))
{
  // #11165: isotope peaks were computed from the formula + charge * H atoms, i.e. they included the
  // electron masses, and were shifted by +1 electron mass in m/z
  AASequence pep = AASequence::fromString("PEPTIDE");
  TheoreticalSpectrumGenerator tsg_none, tsg_iso;
  Param p = tsg_none.getParameters();
  p.setValue("add_b_ions", "true");
  p.setValue("add_y_ions", "false");
  p.setValue("add_losses", "true");
  p.setValue("add_precursor_peaks", "true");
  p.setValue("add_all_precursor_charges", "true");
  p.setValue("isotope_model", "none");
  tsg_none.setParameters(p);
  for (const std::string model : {"coarse", "fine"})
  {
    p.setValue("isotope_model", model);
    p.setValue("max_isotope", 1); // coarse: monoisotopic peak only
    p.setValue("max_isotope_probability", 0.5); // fine: (mostly) monoisotopic peak only
    tsg_iso.setParameters(p);
    PeakSpectrum spec_none, spec_iso;
    tsg_none.getSpectrum(spec_none, pep, 1, 2);
    tsg_iso.getSpectrum(spec_iso, pep, 1, 2);
    // every peak of the non-isotope spectrum (fragments, losses, precursor + losses) is matched exactly
    Size matched = 0;
    for (const auto& peak : spec_none)
    {
      Int idx = spec_iso.findNearest(peak.getMZ());
      if (std::fabs(spec_iso[idx].getMZ() - peak.getMZ()) < 1e-6) ++matched;
    }
    TEST_EQUAL(matched, spec_none.size())
  }
}
END_SECTION

END_TEST
