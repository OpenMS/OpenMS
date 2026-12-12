// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/METADATA/SpectrumMetaDataLookup.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
///////////////////////////

using namespace OpenMS;
using namespace std;

START_TEST(SpectrumMetaDataLookup, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

SpectrumMetaDataLookup* ptr = nullptr;
SpectrumMetaDataLookup* null_ptr = nullptr;

START_SECTION((SpectrumMetaDataLookup()))
{
	ptr = new SpectrumMetaDataLookup();
	TEST_NOT_EQUAL(ptr, null_ptr);
  TEST_EQUAL(ptr->empty(), true);
}
END_SECTION

START_SECTION((~SpectrumMetaDataLookup()))
{
	delete ptr;
}
END_SECTION

vector<MSSpectrum> spectra;
MSSpectrum spectrum;
spectrum.setNativeID("spectrum=0");
spectrum.setRT(1.0);
spectrum.setMSLevel(1);
spectra.push_back(spectrum);
spectrum.setNativeID("spectrum=1");
spectrum.setRT(2.0);
spectrum.setMSLevel(2);
Precursor prec;
prec.setMZ(1000.0);
prec.setCharge(2);
spectrum.getPrecursors().push_back(prec);
spectra.push_back(spectrum);
spectrum.setNativeID("spectrum=2");
spectrum.setRT(3.0);
spectrum.setMSLevel(2);
prec.setMZ(500.0);
prec.setCharge(3);
spectrum.getPrecursors()[0] = prec;
spectra.push_back(spectrum);

SpectrumMetaDataLookup lookup;

START_SECTION((template <typename SpectrumContainer> void readSpectra(const SpectrumContainer&, const std::string&, bool)))
{
  lookup.readSpectra(spectra, SpectrumLookup::default_scan_regexp, true);
  TEST_EQUAL(lookup.empty(), false);
}
END_SECTION

START_SECTION((void getSpectrumMetaData(Size, SpectrumMetaData&) const))
{
  SpectrumMetaDataLookup::SpectrumMetaData meta;
  lookup.getSpectrumMetaData(0, meta);
  TEST_EQUAL(meta.rt, 1.0);
  TEST_EQUAL(meta.ms_level, 1);
  TEST_EQUAL(meta.native_id, "spectrum=0");
  TEST_EQUAL(meta.scan_number, 0);

  lookup.getSpectrumMetaData(1, meta);
  TEST_EQUAL(meta.rt, 2.0);
  TEST_EQUAL(meta.precursor_rt, 1.0);
  TEST_EQUAL(meta.precursor_mz, 1000.0);
  TEST_EQUAL(meta.precursor_charge, 2);
  TEST_EQUAL(meta.ms_level, 2);
  TEST_EQUAL(meta.native_id, "spectrum=1");
  TEST_EQUAL(meta.scan_number, 1);
}
END_SECTION

START_SECTION((static void getSpectrumMetaData(const MSSpectrum&, SpectrumMetaData&, const RegularExpression&, const map<Size, double>&)))
{
  SpectrumMetaDataLookup::SpectrumMetaData meta;
  SpectrumMetaDataLookup::getSpectrumMetaData(spectrum, meta);
  TEST_EQUAL(meta.rt, 3.0);
  TEST_EQUAL(meta.precursor_mz, 500.0);
  TEST_EQUAL(meta.precursor_charge, 3);
  TEST_EQUAL(meta.ms_level, 2);
  TEST_EQUAL(meta.native_id, "spectrum=2");
  TEST_EQUAL(meta.scan_number, -1); // not extracted

  map<Size, double> precursor_rts;
  precursor_rts[1] = 1.0;
  RegularExpression scan_regexp("=(?<SCAN>\\d+)$");
  SpectrumMetaDataLookup::getSpectrumMetaData(spectrum, meta, scan_regexp,
                                              precursor_rts);
  TEST_EQUAL(meta.precursor_rt, 1.0);
  TEST_EQUAL(meta.scan_number, 2);
}
END_SECTION

START_SECTION((void getSpectrumMetaData(const std::string&, SpectrumMetaData&, MetaDataFlags) const))
{
  SpectrumMetaDataLookup::SpectrumMetaData meta;
  lookup.addReferenceFormat(SpectrumLookup::default_scan_regexp);
  lookup.getSpectrumMetaData("scan_number=1", meta);
  TEST_EQUAL(meta.rt, 2.0);
  TEST_EQUAL(meta.native_id, "spectrum=1");

  lookup.addReferenceFormat(R"(rt=(?<RT>\d+(\.\d+)?),mz=(?<MZ>\d+(\.\d+)?))");
  SpectrumMetaDataLookup::SpectrumMetaData meta2;
  SpectrumMetaDataLookup::MetaDataFlags flags =
    (SpectrumMetaDataLookup::MDF_RT | SpectrumMetaDataLookup::MDF_PRECURSORMZ);
  // no actual look-up of the spectrum necessary:
  lookup.getSpectrumMetaData("rt=5.0,mz=1000.0", meta2, flags);
  TEST_EQUAL(meta2.rt, 5.0);
  TEST_EQUAL(meta2.precursor_mz, 1000.0);
  TEST_EQUAL(meta2.precursor_charge, 0);
  TEST_EQUAL(meta2.native_id, "");

  // look-up of the spectrum necessary:
  SpectrumMetaDataLookup::SpectrumMetaData meta3;
  lookup.getSpectrumMetaData("rt=2.0,mz=1000.0", meta3);
  TEST_EQUAL(meta3.rt, 2.0);
  TEST_EQUAL(meta3.precursor_mz, 1000.0);
  TEST_EQUAL(meta3.precursor_charge, 2);
  TEST_EQUAL(meta3.native_id, "spectrum=1");

  TEST_EXCEPTION(Exception::ElementNotFound, lookup.getSpectrumMetaData("rt=5.0,mz=1000.0", meta3));
}
END_SECTION


START_SECTION((bool addMissingRTsToPeptideIDs(PeptideIdentificationList& peptides, const MSExperiment& exp)))
{
    // Test 1: No spectra in MSExperiment
    PeptideIdentificationList peptides(1);
    peptides[0].setRT(1.0); // RT already set
    MSExperiment exp_empty; // Empty experiment
    TEST_EQUAL(SpectrumMetaDataLookup::addMissingRTsToPeptideIDs(peptides, exp_empty), false);
    TEST_EQUAL(peptides[0].getRT(), 1.0); // RT should remain unchanged

    // Test 2: Valid MSExperiment with missing RTs
    MSExperiment exp_valid;
    MSSpectrum spectrum1, spectrum2;
    spectrum1.setNativeID("index=0");
    spectrum1.setRT(2.5);
    spectrum2.setNativeID("index=2");
    spectrum2.setRT(5.3);
    exp_valid.addSpectrum(spectrum1);
    exp_valid.addSpectrum(spectrum2);

    peptides.resize(2);
    peptides[0].setSpectrumReference("index=0");
    peptides[0].setRT(std::numeric_limits<double>::quiet_NaN()); // Missing RT
    peptides[1].setSpectrumReference("index=2");
    peptides[1].setRT(std::numeric_limits<double>::quiet_NaN()); // Missing RT

    TEST_EQUAL(SpectrumMetaDataLookup::addMissingRTsToPeptideIDs(peptides, exp_valid), true);

    // Verify RT annotations
    TEST_REAL_SIMILAR(peptides[0].getRT(), 2.5);
    TEST_REAL_SIMILAR(peptides[1].getRT(), 5.3);

    // Test 3: Missing spectrum reference in experiment
    peptides.resize(1);
    peptides[0].setSpectrumReference("index=nonexistent");
    peptides[0].setRT(std::numeric_limits<double>::quiet_NaN()); // Missing RT
    TEST_EQUAL(SpectrumMetaDataLookup::addMissingRTsToPeptideIDs(peptides, exp_valid), false);
    TEST_EQUAL(std::isnan(peptides[0].getRT()), true); // RT should remain NaN

    // Test 4: No missing RTs in peptides
    peptides.resize(1);
    peptides[0].setSpectrumReference("index=0");
    peptides[0].setRT(2.0); // Already has RT
    TEST_EQUAL(SpectrumMetaDataLookup::addMissingRTsToPeptideIDs(peptides, exp_valid), true);
    TEST_EQUAL(peptides[0].getRT(), 2.0); // RT should remain unchanged
}
END_SECTION


START_SECTION((bool addMissingIMToPeptideIDs(PeptideIdentificationList& peptides, const MSExperiment& exp)))
{
  // Test 1: Empty MSExperiment
  PeptideIdentificationList peptides(1);
  peptides[0].setSpectrumReference("index=0");
  MSExperiment exp_empty;
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingIMToPeptideIDs(peptides, exp_empty), false);

  // Test 2: MSExperiment with no IM format (not IM_SPECTRUM)
  MSExperiment exp_no_im;
  MSSpectrum spectrum_no_im;
  spectrum_no_im.setNativeID("index=0");
  exp_no_im.addSpectrum(spectrum_no_im);
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingIMToPeptideIDs(peptides, exp_no_im), false);

  // Test 3: MSExperiment with valid IM values
  MSExperiment exp_valid;
  MSSpectrum spectrum1, spectrum2;
  spectrum1.setNativeID("index=0");
  spectrum1.setDriftTime(2.5);
  spectrum2.setNativeID("index=2");
  spectrum2.setDriftTime(5.3);
  exp_valid.addSpectrum(spectrum1);
  exp_valid.addSpectrum(spectrum2);

  peptides.resize(2);
  peptides[0].setSpectrumReference("index=0");
  peptides[1].setSpectrumReference("index=2");

  TEST_EQUAL(SpectrumMetaDataLookup::addMissingIMToPeptideIDs(peptides, exp_valid), true);

  // Verify peptide annotations
  TEST_REAL_SIMILAR(peptides[0].getMetaValue(Constants::UserParam::IM), 2.5);
  TEST_REAL_SIMILAR(peptides[1].getMetaValue(Constants::UserParam::IM), 5.3);

  // Test 4: a FAIMS compensation voltage is no ion mobility value
  MSExperiment exp_faims;
  MSSpectrum spectrum_faims;
  spectrum_faims.setNativeID("index=0");
  spectrum_faims.setDriftTime(-45.0);
  spectrum_faims.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  exp_faims.addSpectrum(spectrum_faims);
  PeptideIdentificationList faims_peptides(1);
  faims_peptides[0].setSpectrumReference("index=0");
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingIMToPeptideIDs(faims_peptides, exp_faims), false);
  TEST_EQUAL(faims_peptides[0].metaValueExists(Constants::UserParam::IM), false);
}
END_SECTION


START_SECTION((static bool addMissingFAIMSToPeptideIDs(PeptideIdentificationList& peptides, const MSExperiment& exp)))
{
  // no FAIMS data: nothing to annotate
  PeptideIdentificationList peptides(1);
  peptides[0].setSpectrumReference("scan=2");
  MSExperiment exp_no_faims;
  MSSpectrum plain;
  plain.setNativeID("scan=2");
  plain.setMSLevel(2);
  exp_no_faims.addSpectrum(plain);
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingFAIMSToPeptideIDs(peptides, exp_no_faims), false);
  TEST_EQUAL(peptides[0].metaValueExists(Constants::UserParam::FAIMS_CV), false);

  // two CVs on the MS1 spectra only: each MS2 spectrum takes the CV of the MS1 spectrum before it
  MSExperiment run;
  auto add = [&run](const std::string& id, UInt level, double cv)
  {
    MSSpectrum spec;
    spec.setNativeID(id);
    spec.setMSLevel(level);
    if (level == 1)
    {
      spec.setDriftTime(cv);
      spec.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
    }
    run.addSpectrum(spec);
  };
  add("scan=1", 1, -40.0);
  add("scan=2", 2, 0.0);
  add("scan=3", 1, -60.0);
  add("scan=4", 2, 0.0);
  add("scan=5", 2, 0.0);
  peptides.resize(3);
  peptides[0].setSpectrumReference("scan=2");
  peptides[1].setSpectrumReference("scan=4");
  peptides[2].setSpectrumReference("scan=5");
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingFAIMSToPeptideIDs(peptides, run), true);
  TEST_REAL_SIMILAR(peptides[0].getMetaValue(Constants::UserParam::FAIMS_CV), -40.0);
  TEST_REAL_SIMILAR(peptides[1].getMetaValue(Constants::UserParam::FAIMS_CV), -60.0);
  TEST_REAL_SIMILAR(peptides[2].getMetaValue(Constants::UserParam::FAIMS_CV), -60.0);

  // without the MS1 spectra there is no CV to take
  MSExperiment ms2_only;
  for (const MSSpectrum& spec : run)
  {
    if (spec.getMSLevel() == 2) { ms2_only.addSpectrum(spec); }
  }
  PeptideIdentificationList unannotated(1);
  unannotated[0].setSpectrumReference("scan=4");
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingFAIMSToPeptideIDs(unannotated, ms2_only), false);
  TEST_EQUAL(unannotated[0].metaValueExists(Constants::UserParam::FAIMS_CV), false);

  // a CV of its own wins; an existing annotation is kept
  run[4].setDriftTime(-80.0);
  run[4].setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  PeptideIdentificationList own(2);
  own[0].setSpectrumReference("scan=5");
  own[1].setSpectrumReference("scan=2");
  own[1].setMetaValue(Constants::UserParam::FAIMS_CV, -20.0);
  TEST_EQUAL(SpectrumMetaDataLookup::addMissingFAIMSToPeptideIDs(own, run), true);
  TEST_REAL_SIMILAR(own[0].getMetaValue(Constants::UserParam::FAIMS_CV), -80.0);
  TEST_REAL_SIMILAR(own[1].getMetaValue(Constants::UserParam::FAIMS_CV), -20.0);
}
END_SECTION


START_SECTION((bool addMissingSpectrumReferences(PeptideIdentificationList& peptides, 
  const std::string& filename, 
  bool stop_on_error, 
  bool override_spectra_data, 
  bool override_spectra_references, 
  vector<ProteinIdentification>& proteins)))
{
  PeptideIdentificationList peptides(1);
  peptides[0].setRT(5.1);
  peptides[0].setSpectrumReference( "index=666");
  std::string filename = "this_file_does_not_exist.mzML";
  SpectrumMetaDataLookup lookup;
  // missing file -> exception, no non-effective executions
  TEST_EXCEPTION(Exception::FileNotFound, SpectrumMetaDataLookup::addMissingSpectrumReferences(
    peptides, filename, false, false));
  // no lookup, no spectrum_references
  TEST_EQUAL(peptides[0].getSpectrumReference(), "index=666");

  peptides.resize(2);
  peptides[1].setRT(5.3);
  filename = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");

  SpectrumMetaDataLookup::addMissingSpectrumReferences(peptides, filename, false, false, false);

  TEST_EQUAL(peptides[0].getSpectrumReference(), "index=666"); // no overwrite
  TEST_EQUAL(peptides[1].getSpectrumReference(), "index=2");

  SpectrumMetaDataLookup::addMissingSpectrumReferences(peptides, filename, false, true, true);

  TEST_EQUAL(peptides[0].getSpectrumReference(), "index=0"); // gets updated
  TEST_EQUAL(peptides[1].getSpectrumReference(), "index=2");

  // The caller's protein runs get the new "spectra_data" (they were passed by value before).
  vector<ProteinIdentification> proteins(1);
  proteins[0].setPrimaryMSRunPath(StringList{"other.mzML"});
  SpectrumMetaDataLookup::addMissingSpectrumReferences(peptides, filename, false, true, false, proteins);
  StringList spectra_data;
  proteins[0].getPrimaryMSRunPath(spectra_data);
  TEST_EQUAL(spectra_data.size(), 1)
  TEST_EQUAL(spectra_data[0], "file://" + filename)
  proteins[0].setPrimaryMSRunPath(StringList{"other.mzML"});
  SpectrumMetaDataLookup::addMissingSpectrumReferences(peptides, filename, false, false, false, proteins);
  proteins[0].getPrimaryMSRunPath(spectra_data);
  TEST_EQUAL(spectra_data[0], "other.mzML") // no override requested
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
