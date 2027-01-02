// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------
//

#include <OpenMS/CONCEPT/ClassTest.h>
#include <map>
#include <OpenMS/test_config.h>

///////////////////////////

#ifdef _OPENMP
#include <omp.h>
#endif

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <unordered_set>
#include <functional>
#include <OpenMS/SYSTEM/StopWatch.h>

using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(AASequence, "$Id$")

/////////////////////////////////////////////////////////////

// AASequence seq = AASequence::fromString("PEPTM(Met->Hse)IDE");
// cout << seq.size() << endl;
// cout << ModificationsDB::getInstance()->getModification("Acetyl", "", ResidueModification::N_TERM).getOrigin() << endl;

AASequence* ptr = nullptr;
AASequence* nullPointer = nullptr;
START_SECTION(AASequence())
  ptr = new AASequence();
  TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION(~AASequence())
  delete ptr;
END_SECTION

START_SECTION(AASequence(const AASequence& rhs))
  AASequence seq;
  seq = AASequence::fromString("AAA");
  AASequence seq2(seq);
  TEST_EQUAL(seq, seq2)
END_SECTION

START_SECTION(AASequence fromString(const std::string& s, bool permissive = true))
{
  AASequence seq = AASequence::fromString("CNARCKNCNCNARCDRE");
  TEST_EQUAL(seq.isModified(), false)
  TEST_EQUAL(seq.hasNTerminalModification(), false);
  TEST_EQUAL(seq.hasCTerminalModification(), false);
  TEST_EQUAL(seq.getResidue(4).getModification(), 0);

  AASequence seq2;
  seq2 = AASequence::fromString("CNARCKNCNCNARCDRE");
  TEST_EQUAL(seq, seq2);

  // test complex term-mods
  {
  AASequence seq3 = AASequence::fromString("VPQVSTPTLVEVSRSLGK(Label:18O(2))");
  TEST_EQUAL(seq3.isModified(), true)
  TEST_EQUAL(seq3.hasNTerminalModification(), false);
  TEST_EQUAL(seq3.hasCTerminalModification(), true);
  TEST_EQUAL(seq3.getResidue(4).getModification(), 0);
  TEST_EQUAL(seq3.getCTerminalModificationName(), "Label:18O(2)");
  AASequence seq4 = AASequence::fromString("VPQVSTPTLVEVSRSLGK(Label:18O(2))");
  TEST_EQUAL(seq3, seq4);

  AASequence seq5 = AASequence::fromString("(ICPL:2H(4))CNARCNCNCN");
  TEST_EQUAL(seq5.hasNTerminalModification(), true);
  TEST_EQUAL(seq5.isModified(), true);
  TEST_EQUAL(seq5.getNTerminalModificationName(), "ICPL:2H(4)");

  AASequence seq6 = AASequence::fromString("CNARCK(Label:13C(6)15N(2))NCNCN");
  TEST_EQUAL(seq6.hasNTerminalModification(), false);
  TEST_EQUAL(seq6.hasCTerminalModification(), false);
  TEST_EQUAL(seq6.isModified(), true);
  TEST_EQUAL(seq6.getResidue(5).getModificationName(), "Label:13C(6)15N(2)");
  TEST_EQUAL(seq6.getResidue(4).getModificationName(), "");

  AASequence seq7 = AASequence::fromString("CNARCKNCNCNARCDRE(Amidated)");
  TEST_EQUAL(seq7.hasNTerminalModification(), false);
  TEST_EQUAL(seq7.hasCTerminalModification(), true);
  TEST_EQUAL(seq7.isModified(), true);
  TEST_EQUAL(seq7.getCTerminalModificationName(), "Amidated");
  }

  // Test UniMod
  {
    AASequence seq3 = AASequence::fromString("PEPTIDEM(UniMod:10)");
    TEST_EQUAL(seq3.hasNTerminalModification(), false);
    TEST_EQUAL(seq3.hasCTerminalModification(), true);
    TEST_EQUAL(seq3.isModified(), true);
    TEST_STRING_EQUAL(seq3.getCTerminalModification()->getFullId(), "Met->Hse (C-term M)");

    // Also test lower-case unimod and equivalence
    //
    AASequence seq4 = AASequence::fromString("PEPTIDEM(unimod:10)");
    TEST_EQUAL(seq4.hasNTerminalModification(), false);
    TEST_EQUAL(seq4.hasCTerminalModification(), true);
    TEST_EQUAL(seq4.isModified(), true);
    TEST_STRING_EQUAL(seq4.getCTerminalModification()->getFullId(), "Met->Hse (C-term M)");

    TEST_EQUAL(
        AASequence::fromString(".(UniMod:1)PEPC(UniMod:4)PEPM(UniMod:35)PEPR.(UniMod:2)"),
        AASequence::fromString(".(unimod:1)PEPC(unimod:4)PEPM(unimod:35)PEPR.(unimod:2)") )
  }

  // test square bracket modifications
  {
    AASequence seq8 = AASequence::fromString("PEPTIDEK[136]");
    TEST_EQUAL(seq8.hasNTerminalModification(), false);
    TEST_EQUAL(seq8.hasCTerminalModification(), false);
    TEST_EQUAL(seq8.isModified(), true);
    TEST_STRING_EQUAL(seq8[7].getModificationName(), "Label:13C(6)15N(2)");

    AASequence seq9 = AASequence::fromString("PEPS[167]TIDEK");
    TEST_EQUAL(seq9.isModified(), true);
    TEST_STRING_EQUAL(seq9[3].getModificationName(), "Phospho");

    AASequence seq10 = AASequence::fromString("PEPC[160]TIDEK");
    TEST_EQUAL(seq10.isModified(), true);
    TEST_STRING_EQUAL(seq10[3].getModificationName(), "Carbamidomethyl");

    AASequence seq11 = AASequence::fromString("PEPM[147]TIDEK");
    TEST_EQUAL(seq11.isModified(), true);
    TEST_STRING_EQUAL(seq11[3].getModificationName(), "Oxidation");

    AASequence seq12 = AASequence::fromString("PEPT[181]TIDEK");
    TEST_EQUAL(seq12.isModified(), true);
    TEST_STRING_EQUAL(seq12[3].getModificationName(), "Phospho");

    AASequence seq13 = AASequence::fromString("PEPY[243]TIDEK");
    TEST_EQUAL(seq13.isModified(), true);
    TEST_STRING_EQUAL(seq13[3].getModificationName(), "Phospho");

    AASequence seq14 = AASequence::fromString("PEPR[166]TIDEK");
    TEST_EQUAL(seq14.isModified(), true);
    TEST_STRING_EQUAL(seq14[3].getModificationName(), "Label:13C(6)15N(4)");

    // Test modifications of amino acids that can *only occur* N terminally

    // test case: "Pyro-carbamidomethyl" is only defined as N-terminal
    AASequence seq15 = AASequence::fromString("C[143]PEPTIDEK");
    TEST_EQUAL(seq15.isModified(), true);
    TEST_EQUAL(seq15.hasNTerminalModification(), true)
    TEST_EQUAL(seq15.hasCTerminalModification(), false)
    TEST_EQUAL(seq15.getNTerminalModification() == nullptr, false);
    TEST_STRING_EQUAL(seq15.getNTerminalModification()->getId(), "Pyro-carbamidomethyl");
    TEST_STRING_EQUAL(seq15.getNTerminalModification()->getFullId(), "Pyro-carbamidomethyl (N-term C)");
    TEST_STRING_EQUAL(seq15.getNTerminalModificationName(), "Pyro-carbamidomethyl");

    // test case: "Gln->pyro-Glu" is only defined as N-terminal
    AASequence seq16 = AASequence::fromString("Q[111]PEPTIDEK");
    TEST_EQUAL(seq16.isModified(), true);
    TEST_EQUAL(seq16.hasNTerminalModification(), true)
    TEST_EQUAL(seq16.hasCTerminalModification(), false)
    TEST_EQUAL(seq16.getNTerminalModification() == nullptr, false);
    TEST_STRING_EQUAL(seq16.getNTerminalModification()->getId(), "Gln->pyro-Glu");
    TEST_STRING_EQUAL(seq16.getNTerminalModification()->getFullId(), "Gln->pyro-Glu (N-term Q)");
    TEST_STRING_EQUAL(seq16.getNTerminalModificationName(), "Gln->pyro-Glu");


    AASequence seq17 = AASequence::fromString("[+42].MVLVQDLLHPTAASEAR");
    TEST_EQUAL(seq17.hasNTerminalModification(), true)
    TEST_STRING_EQUAL(seq17.getNTerminalModification()->getId(), "Acetyl");
    TEST_STRING_EQUAL(seq17.getNTerminalModification()->getFullId(), "Acetyl (N-term)");
    TEST_STRING_EQUAL(seq17.getNTerminalModificationName(), "Acetyl");

    AASequence seq18 = AASequence::fromString("[+304.207].ETC[+57.0215]RQLGLGTNIYNAER");
    TEST_EQUAL(seq18.hasNTerminalModification(), true)
    TEST_STRING_EQUAL(seq18.getNTerminalModification()->getId(), "TMTpro");
    TEST_STRING_EQUAL(seq18.getNTerminalModification()->getFullId(), "TMTpro (N-term)");
    TEST_STRING_EQUAL(seq18.getNTerminalModificationName(), "TMTpro");    
  }

  // invalid test case: "Pyro-carbamidomethyl" is only defined as N-terminal
  // AASequence seq15 = AASequence::fromString("PEPC[143]TIDEK");
  // TEST_EQUAL(seq15.isModified(), true);
  // TEST_STRING_EQUAL(seq15[3].getModificationName(), "Pyro-carbamidomethyl");

  // invalid test case: "Gln->pyro-Glu" is only defined as N-terminal
  // AASequence seq16 = AASequence::fromString("PEPQ[111]TIDEK");
  // TEST_EQUAL(seq16.isModified(), true);
  // TEST_STRING_EQUAL(seq16[3].getModificationName(), "Gln->pyro-Glu");

  // invalid test case: "Glu->pyro-Glu" is only defined as N-terminal
  // AASequence seq17 = AASequence::fromString("PEPE[111]TIDEK");
  // TEST_EQUAL(seq17.isModified(), true);
  // TEST_STRING_EQUAL(seq17[3].getModificationName(), "Glu->pyro-Glu");

  TEST_EXCEPTION(Exception::ParseError, AASequence::fromString("blDABCDEF"));
  TEST_EXCEPTION(Exception::ParseError, AASequence::fromString("a"));

  // test "permissive" option:
  AASequence seq18 = AASequence::fromString("PEP T*I#D+E", true);
  TEST_EQUAL(seq18.size(), 10);
  TEST_EQUAL(seq18.toString(), "PEPTXIXDXE");

  TEST_EXCEPTION(Exception::ParseError,
                 AASequence::fromString("PEP T*I#D+E", false));

  // invalid test case: N/C terminal mods need to be at the termini
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("PEPTIDEM(UniMod:10)K"));
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("PQ(UniMod:28)EPTIDEK"));
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("PC(UniMod:26)EPTIDEK"));

  // prefer residue mod. over C-term mod.:
  AASequence seq19 = AASequence::fromString("PEPM(Oxidation)");
  TEST_EQUAL(seq19.hasCTerminalModification(), false);
  TEST_EQUAL(seq19[3].isModified(), true);
  TEST_STRING_EQUAL(seq19[3].getModificationName(), "Oxidation");

  // test peptide N-terminal and peptide C-terminal modifications
  {
    // peptide N-terminal
    AASequence seq1 = AASequence::fromString("(UniMod:28)QPEPTIDEK");
    TEST_EQUAL(seq1.isModified(), true);
    TEST_EQUAL(seq1.hasNTerminalModification(), true)
    TEST_EQUAL(seq1.hasCTerminalModification(), false)
    TEST_EQUAL(seq1.getNTerminalModification() == nullptr, false);
    TEST_STRING_EQUAL(seq1.getNTerminalModification()->getFullId(), "Gln->pyro-Glu (N-term Q)");

    // peptide C-terminal
    AASequence seq2 = AASequence::fromString("PEPTIDEM.(UniMod:10)");
    TEST_EQUAL(seq2.hasNTerminalModification(), false);
    TEST_EQUAL(seq2.hasCTerminalModification(), true);
    TEST_EQUAL(seq2.getCTerminalModification() == nullptr, false);
    TEST_EQUAL(seq2.isModified(), true);
    TEST_STRING_EQUAL(seq2.getCTerminalModification()->getFullId(), "Met->Hse (C-term M)");
    // no terminal dot
    seq2 = AASequence::fromString("PEPTIDEM(UniMod:10)");
    TEST_STRING_EQUAL(seq2.getCTerminalModification()->getFullId(), "Met->Hse (C-term M)");

    // test protein N-term modification
    AASequence seq3 = AASequence::fromString("(UniMod:51)CPEPTIDE"); // <umod:mod title="Tripalmitate" full_name="N-acyl diglyceride cysteine"
    TEST_REAL_SIMILAR(seq3.getMonoWeight(), double(902.3691545801998 + 788.725777));
    TEST_EQUAL(seq3.getNTerminalModification() == nullptr, false);
    TEST_EQUAL(seq3.hasNTerminalModification(), true);
    TEST_EQUAL(seq3.hasCTerminalModification(), false);
    TEST_EQUAL(seq3.isModified(), true);
    TEST_STRING_EQUAL(seq3.getNTerminalModification()->getFullId(), "Tripalmitate (Protein N-term C)");

    // test Skyline protein N-terminal modification
    AASequence seq_skyline = AASequence::fromString("M(unimod:1)FENITAAPADPILGLADLFR");
    TEST_EQUAL(seq_skyline.getNTerminalModification() == nullptr, false);
    TEST_EQUAL(seq_skyline.hasNTerminalModification(), true);
    TEST_EQUAL(seq_skyline.hasCTerminalModification(), false);
    TEST_EQUAL(seq_skyline.isModified(), true);
    TEST_STRING_EQUAL(seq_skyline.getNTerminalModification()->getFullId(), "Acetyl (N-term)");

    // test protein C-term modification
    AASequence seq4 = AASequence::fromString("PEPTIDEK.(UniMod:313)"); // <umod:mod title="Lys-loss" full_name="Loss of C-terminal K from Heavy Chain of MAb"
    TEST_REAL_SIMILAR(seq4.getMonoWeight(), double(927.4549330734999 - 128.094963));
    TEST_EQUAL(seq4.getCTerminalModification() == nullptr, false);
    TEST_EQUAL(seq4.hasCTerminalModification(), true);
    TEST_EQUAL(seq4.hasNTerminalModification(), false);
    TEST_EQUAL(seq4.isModified(), true);
    TEST_STRING_EQUAL(seq4.getCTerminalModification()->getFullId(), "Lys-loss (Protein C-term K)");
    // no terminal dot
    seq4 = AASequence::fromString("PEPTIDEK(UniMod:313)");
    TEST_EQUAL(seq4[7].isModified(), true);
    TEST_STRING_EQUAL(seq4[7].getModificationName(), "Lys-loss");
    TEST_STRING_EQUAL(seq4.getResidue(7).getModification()->getFullId(), "Lys-loss (K)");
  }

  // test with Selenocysteine
  {
    AASequence seq = AASequence::fromString("PEPTIDESEKUEM(Oxidation)CER");
    TEST_EQUAL(seq.toUniModString(), "PEPTIDESEKUEM(UniMod:35)CER")
    TEST_EQUAL(seq.getFormula(), EmpiricalFormula("C75H122N20O32S2Se1"))
    TEST_REAL_SIMILAR(EmpiricalFormula("C75H122N20O32S2").getMonoWeight(), 1878.7975553518002)

    // note that the monoisotopic weight of Selenium is 80 and not 74
    TEST_REAL_SIMILAR(EmpiricalFormula("C75H122N20O32S2Se1").getAverageWeight(), 1958.981404189803)
    TEST_REAL_SIMILAR(EmpiricalFormula("C75H122N20O32S2Se1").getMonoWeight(), 1958.7140766518)
    TEST_REAL_SIMILAR(seq.getMonoWeight(), 1958.7140766518)
    TEST_REAL_SIMILAR(seq.getAverageWeight(), 1958.981404189803)
  }

}
END_SECTION

START_SECTION(AASequence& operator=(const AASequence& rhs))
  AASequence seq = AASequence::fromString("AAA");
  AASequence seq2 = AASequence::fromString("AAA");
  TEST_EQUAL(seq, seq2)
END_SECTION

START_SECTION(([EXTRA]Test modifications with brackets))
  AASequence seq1 = AASequence::fromString("ANLVFK(Label:13C(6)15N(2))EIEK(Label:2H(4))");
  TEST_EQUAL(seq1.hasNTerminalModification(), false)
  TEST_EQUAL(seq1.hasCTerminalModification(), false)
  TEST_EQUAL(seq1.isModified(), true)
  AASequence seq2 = AASequence::fromString("ANLVFK(Label:13C(6)15N(2))EIEK(Label:2H(4))(Amidated)");
  TEST_EQUAL(seq2.hasNTerminalModification(), false)
  TEST_EQUAL(seq2.hasCTerminalModification(), true)
  TEST_EQUAL(seq2.isModified(), true)
END_SECTION

START_SECTION(bool operator==(const AASequence& rhs) const)
  AASequence seq1 = AASequence::fromString("(Acetyl)DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq2 == AASequence::fromString("DFPIANGER"), true)
  TEST_EQUAL(seq1 == AASequence::fromString("(Acetyl)DFPIANGER"), true)

  AASequence seq3 = AASequence::fromString("DFPIANGER(ADP-Ribosyl)");
  AASequence seq4 = AASequence::fromString("DFPIANGER(Amidated)");
  TEST_EQUAL(seq3 == AASequence::fromString("DFPIANGER"), false)
  TEST_EQUAL(seq3 == AASequence::fromString("DFPIANGER(ADP-Ribosyl)"), true)
  TEST_EQUAL(seq4 == AASequence::fromString("DFPIANGER(Amidated)"), true)
  TEST_EQUAL(seq4 == AASequence::fromString("DFPIANGER"), false)

  AASequence seq5 = AASequence::fromString("DFBIANGER");
  TEST_EQUAL(seq5 == AASequence::fromString("DFPIANGER"), false)
  TEST_EQUAL(seq5 == AASequence::fromString("DFBIANGER"), true)
END_SECTION

START_SECTION(const Residue& getResidue(Size index) const)
  AASequence seq = AASequence::fromString("ACDEF");
  Size unsignedint(2);
  TEST_EQUAL(seq.getResidue(unsignedint).getOneLetterCode(), "D")
  TEST_EXCEPTION(Exception::IndexOverflow, seq.getResidue((Size)1000))
END_SECTION

START_SECTION((EmpiricalFormula getFormula(Residue::ResidueType type = Residue::Full, Int charge=0) const))
  AASequence seq = AASequence::fromString("ACDEF");
  TEST_EQUAL(seq.getFormula(), EmpiricalFormula("O10SH33N5C24"))
  TEST_EQUAL(seq.getFormula(Residue::Full, 1), EmpiricalFormula("O10SH33N5C24+"))
  TEST_EQUAL(seq.getFormula(Residue::BIon, 0), EmpiricalFormula("O9SH31N5C24"))
  // z+1 ("z-dot", the main electron-transfer fragment) and z+2 carry one and two extra hydrogens
  TEST_EQUAL(seq.getFormula(Residue::Zp1Ion, 0), seq.getFormula(Residue::ZIon, 0) + EmpiricalFormula("H"))
  TEST_EQUAL(seq.getFormula(Residue::Zp2Ion, 0), seq.getFormula(Residue::ZIon, 0) + EmpiricalFormula("H2"))
  // ... and, being C-terminal fragments, they carry a C-terminal modification like the z ion does
  AASequence seq_c_term = AASequence::fromString("ACDEF");
  seq_c_term.setCTerminalModification("Amidated (C-term)");
  TEST_EQUAL(seq_c_term.getFormula(Residue::Zp1Ion, 0), seq_c_term.getFormula(Residue::ZIon, 0) + EmpiricalFormula("H"))
  TEST_EQUAL(seq_c_term.getFormula(Residue::Zp1Ion, 0) - seq.getFormula(Residue::Zp1Ion, 0),
             seq_c_term.getFormula(Residue::ZIon, 0) - seq.getFormula(Residue::ZIon, 0))

  // Absolute-mass regression: the w ion is formed by satellite side-chain loss from the
  // radical z+1 (z-dot) ion, not from the even-electron z ion, which is one H short.
  // AAAACAK / w3 (suffix "CAK", satellite loss HS from Cys) from Kempkes et al. 2018
  // (DOI: 10.1002/jms.4298), where w3 is observed at nominal m/z 272.
  AASequence w3_suffix = AASequence::fromString("AAAACAK").getSuffix(3);
  TEST_EQUAL(w3_suffix.toString(), "CAK")
  TEST_EQUAL(w3_suffix.getFormula(Residue::WIon, 0), EmpiricalFormula("C12H21N3O4"))
  TEST_NOT_EQUAL(w3_suffix.getFormula(Residue::WIon, 0), EmpiricalFormula("C12H20N3O4"))
END_SECTION

START_SECTION((double getAverageWeight(Residue::ResidueType type = Residue::Full, Int charge=0) const))
  AASequence seq = AASequence::fromString("DFPIANGER");
  TOLERANCE_ABSOLUTE(0.01)
  TEST_REAL_SIMILAR(seq.getAverageWeight(), double(1018.08088))
  TEST_REAL_SIMILAR(seq.getAverageWeight(Residue::YIon, 1), double(1019.09))
END_SECTION

START_SECTION((double getMonoWeight(Residue::ResidueType type = Residue::Full, Int charge=0) const))
{
  TOLERANCE_ABSOLUTE(1e-6)
  TOLERANCE_RELATIVE(1.0 + 1e-6)

  // test if fragments of charged single amino acid sequences match the charged residue weight of the fragment ions
  EmpiricalFormula ala_res = EmpiricalFormula("C3H5NO");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::Internal, 0), ala_res.getMonoWeight());

  EmpiricalFormula ala_full = ala_res + EmpiricalFormula("H2O");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::Full, 0), ala_full.getMonoWeight());

  EmpiricalFormula ala_a_neutral = EmpiricalFormula("H")+ala_res-EmpiricalFormula("CHO");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::AIon, 1), ala_a_neutral.getMonoWeight()+Constants::PROTON_MASS_U);
  //44.04947

  EmpiricalFormula ala_b_neutral = EmpiricalFormula("H")+ala_res-EmpiricalFormula("H");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::BIon, 1), ala_b_neutral.getMonoWeight()+Constants::PROTON_MASS_U);
  //72.04439

  EmpiricalFormula ala_y_neutral = EmpiricalFormula("OH")+ala_res+EmpiricalFormula("H");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::YIon, 1), ala_y_neutral.getMonoWeight()+Constants::PROTON_MASS_U);
  //90.05496

  EmpiricalFormula ala_z_neutral = EmpiricalFormula("OH")+ala_res-EmpiricalFormula("NH2");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::ZIon, 1), ala_z_neutral.getMonoWeight()+Constants::PROTON_MASS_U);
  //73.02900

  EmpiricalFormula ala_zp1_neutral = ala_z_neutral+EmpiricalFormula("H");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::Zp1Ion, 1), ala_zp1_neutral.getMonoWeight()+Constants::PROTON_MASS_U);
  //74.03623

  EmpiricalFormula ala_zp2_neutral = ala_z_neutral+EmpiricalFormula("H2");
  TEST_REAL_SIMILAR(AASequence::fromString("A").getMonoWeight(Residue::Zp2Ion, 1), ala_zp2_neutral.getMonoWeight()+Constants::PROTON_MASS_U);
  //75.04406

  // direct calculation and calculation via the empirical formula must agree for the z+1/z+2 types too
  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMonoWeight(Residue::Zp1Ion, 1),
                    AASequence::fromString("DFPIANGER").getFormula(Residue::Zp1Ion, 1).getMonoWeight())
  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMonoWeight(Residue::Zp2Ion, 1),
                    AASequence::fromString("DFPIANGER").getFormula(Residue::Zp2Ion, 1).getMonoWeight())

  // a C-terminal modification shifts the z+1/z+2 ions by the same amount as the z ion
  AASequence amidated = AASequence::fromString("DFPIANGER");
  amidated.setCTerminalModification("Amidated (C-term)");
  const double c_term_shift = amidated.getMonoWeight(Residue::ZIon) - AASequence::fromString("DFPIANGER").getMonoWeight(Residue::ZIon);
  TEST_REAL_SIMILAR(amidated.getMonoWeight(Residue::Zp1Ion) - AASequence::fromString("DFPIANGER").getMonoWeight(Residue::Zp1Ion), c_term_shift)
  TEST_REAL_SIMILAR(amidated.getMonoWeight(Residue::Zp2Ion) - AASequence::fromString("DFPIANGER").getMonoWeight(Residue::Zp2Ion), c_term_shift)
  TEST_REAL_SIMILAR(amidated.getMonoWeight(Residue::Zp1Ion), amidated.getMonoWeight(Residue::ZIon) + EmpiricalFormula("H").getMonoWeight())

  // Absolute-mass regression for the w ion: AAAACAK / w3 (suffix "CAK") from
  // Kempkes et al. 2018 (DOI: 10.1002/jms.4298); the published w3 peak is at
  // nominal m/z 272, i.e. one H heavier than a (wrongly) z-ion-based calculation.
  AASequence w3_suffix = AASequence::fromString("AAAACAK").getSuffix(3);
  TEST_REAL_SIMILAR(w3_suffix.getMonoWeight(Residue::WIon, 1),
                    EmpiricalFormula("C12H21N3O4").getMonoWeight() + Constants::PROTON_MASS_U)
  TEST_REAL_SIMILAR(w3_suffix.getMonoWeight(Residue::WIon, 0), w3_suffix.getFormula(Residue::WIon, 0).getMonoWeight())

  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMonoWeight(), double(1017.48796))

  // test if direct calculation and calculation via empirical formula yield the same result
  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMonoWeight(Residue::YIon, 1), AASequence::fromString("DFPIANGER").getFormula(Residue::YIon, 1).getMonoWeight())

  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMonoWeight(Residue::YIon, 1), double(1018.4952))

  // test N-term modification
  AASequence seq2 = AASequence::fromString("(NIC)DFPIANGER");
  TEST_REAL_SIMILAR(seq2.getMonoWeight(), double(1122.51));

  // test protein N-term modification
  AASequence seq2b = AASequence::fromString("(UniMod:51)CPEPTIDE"); // <umod:mod title="Tripalmitate" full_name="N-acyl diglyceride cysteine"
  TEST_REAL_SIMILAR(seq2b.getMonoWeight(), double(902.3691545801998 + 788.725777));

  // test old OpenMS NIC definition
  AASequence seq2a = AASequence::fromString("(MOD:09998)DFPIANGER");
  TEST_TRUE(seq2 == seq2a)

  // test heavy modification
  AASequence seq3 = AASequence::fromString("(dNIC)DFPIANGER");
  TEST_REAL_SIMILAR(seq3.getMonoWeight(), double(1017.48796) + double(109.048119));

  // test old OpenMS dNIC definition
  AASequence seq3a = AASequence::fromString("(MOD:09999)DFPIANGER");
  TEST_TRUE(seq3 == seq3a)

  TEST_REAL_SIMILAR(AASequence::fromString("TYQYS(Phospho)").getFormula().getMonoWeight(), AASequence::fromString("TYQYS(Phospho)").getMonoWeight());

  TEST_REAL_SIMILAR(AASequence::fromString("TYQYS(Phospho)").getFormula().getMonoWeight(), AASequence::fromString("TYQYS(Phospho)").getMonoWeight());
}
END_SECTION

START_SECTION((double getMZ(Int charge, Residue::ResidueType type = Residue::Full) const))
{
  TOLERANCE_ABSOLUTE(1e-6)
  TOLERANCE_RELATIVE(1.0 + 1e-6)
  
  // uses getMonoWeight and is thus thoroughly tested
  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMZ(1, Residue::YIon), double(1018.4952))
  TEST_REAL_SIMILAR(AASequence::fromString("DFPIANGER").getMZ(2, Residue::YIon), double((1018.4952 + Constants::PROTON_MASS_U) / 2.0))
  TEST_EXCEPTION(OpenMS::Exception::InvalidValue, AASequence::fromString("DFPIANGER").getMZ(0));
}
END_SECTION

START_SECTION(const Residue& operator[](Size index) const)
  AASequence seq = AASequence::fromString("DFPIANGER");
  Size index = 0;
  TEST_EQUAL(seq[index].getOneLetterCode(), "D")
  index = 20;
  TEST_EXCEPTION(Exception::IndexOverflow, seq[index])
END_SECTION

START_SECTION(AASequence operator+(const AASequence& peptide) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFP");
  AASequence seq3 = AASequence::fromString("IANGER");
  TEST_EQUAL(seq1, seq2 + seq3);
END_SECTION

START_SECTION(AASequence operator+(const Residue* residue) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFPIANGE");
  TEST_EQUAL(seq1, seq2 + ResidueDB::getInstance()->getResidue("R"))
END_SECTION

START_SECTION(AASequence& operator+=(const AASequence&))
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFP");
  AASequence seq3 = AASequence::fromString("IANGER");
  seq2 += seq3;
  TEST_EQUAL(seq1, seq2)
END_SECTION

START_SECTION(AASequence& operator+=(const Residue* residue))
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFPIANGE");
  seq2 += ResidueDB::getInstance()->getResidue("R");
  TEST_EQUAL(seq1, seq2)
END_SECTION

START_SECTION(Size size() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq1.size(), 9)
END_SECTION

START_SECTION(AASequence getPrefix(Size index) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFP");
  AASequence seq3 = AASequence::fromString("DFPIANGER");
  AASequence seq4 = AASequence::fromString("(TMT6plex)DFPIANGER");
  AASequence seq5 = AASequence::fromString("DFPIANGER(Label:18O(2))");
  AASequence seq6 = AASequence::fromString("DFPIANGERR(Label:18O(2))");
  TEST_EQUAL(seq2, seq1.getPrefix(3));
  TEST_EQUAL(seq3, seq1.getPrefix(9));
  TEST_NOT_EQUAL(seq4.getPrefix(3), seq1.getPrefix(3))
  TEST_NOT_EQUAL(seq5.getPrefix(9), seq1.getPrefix(9))
  TEST_EQUAL(seq6.getPrefix(9), seq1.getPrefix(9))
  TEST_EXCEPTION(Exception::IndexOverflow, seq1.getPrefix(10))
END_SECTION

START_SECTION(AASequence getSuffix(Size index) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("GER");
  AASequence seq3 = AASequence::fromString("DFPIANGER");
  AASequence seq4 = AASequence::fromString("DFPIANGER(Label:18O(2))");
  AASequence seq5 = AASequence::fromString("(TMT6plex)DFPIANGER");
  AASequence seq6 = AASequence::fromString("(TMT6plex)DDFPIANGER");
  TEST_EQUAL(seq2, seq1.getSuffix(3));
  TEST_EQUAL(seq3, seq1.getSuffix(9));
  TEST_NOT_EQUAL(seq4.getSuffix(3), seq1.getSuffix(3))
  TEST_NOT_EQUAL(seq5.getSuffix(9), seq1.getSuffix(9))
  TEST_EQUAL(seq6.getSuffix(9), seq1.getSuffix(9))
  TEST_EXCEPTION(Exception::IndexOverflow, seq1.getSuffix(10))
END_SECTION

START_SECTION(AASequence getSubsequence(Size index, UInt number) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("IAN");
  AASequence seq3 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq2, seq1.getSubsequence(3, 3))
  TEST_EQUAL(seq3, seq1.getSubsequence(0, 9))
  TEST_EXCEPTION(Exception::IndexOverflow, seq1.getSubsequence(0, 10))
END_SECTION

START_SECTION(bool has(const Residue& residue) const)
  AASequence seq = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq.has(seq[(Size)0]), true)
  Residue res;
  TEST_NOT_EQUAL(seq.has(res), true)
END_SECTION

START_SECTION(bool hasSubsequence(const AASequence& peptide) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("IANG");
  AASequence seq3 = AASequence::fromString("DFPP");
  TEST_EQUAL(seq1.hasSubsequence(seq2), true)
  TEST_EQUAL(seq1.hasSubsequence(seq3), false)
END_SECTION

START_SECTION(bool hasPrefix(const AASequence& peptide) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFP");
  AASequence seq3 = AASequence::fromString("AIN");
  AASequence seq4 = AASequence::fromString("(TMT6plex)DFP");
  AASequence seq5 = AASequence::fromString("DFPIANGER(Label:18O(2))");
  AASequence seq6 = AASequence::fromString("DFP(Label:18O(2))");
  TEST_EQUAL(seq1.hasPrefix(seq2), true)
  TEST_EQUAL(seq1.hasPrefix(seq3), false)
  TEST_EQUAL(seq1.hasPrefix(seq4), false)
  TEST_EQUAL(seq1.hasPrefix(seq5), false)
  TEST_EQUAL(seq1.hasPrefix(seq6), true)
END_SECTION

START_SECTION(bool hasSuffix(const AASequence& peptide) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("GER");
  AASequence seq3 = AASequence::fromString("AIN");
  AASequence seq4 = AASequence::fromString("GER(Label:18O(2))");
  AASequence seq5 = AASequence::fromString("(TMT6plex)DFPIANGER");
  AASequence seq6 = AASequence::fromString("(TMT6plex)GER");
  TEST_EQUAL(seq1.hasSuffix(seq2), true)
  TEST_EQUAL(seq1.hasSuffix(seq3), false)
  TEST_EQUAL(seq1.hasSuffix(seq4), false)
  TEST_EQUAL(seq1.hasSuffix(seq5), false)
  TEST_EQUAL(seq1.hasSuffix(seq6), true)
END_SECTION

START_SECTION(ConstIterator begin() const)
  std::string result[] = { "D", "F", "P", "I", "A", "N", "G", "E", "R" };
  AASequence seq = AASequence::fromString("DFPIANGER");
  Size i = 0;
  for (AASequence::ConstIterator it = seq.begin(); it != seq.end(); ++it, ++i)
  {
    TEST_EQUAL((*it).getOneLetterCode(), result[i])
  }
END_SECTION

START_SECTION(ConstIterator end() const)
  NOT_TESTABLE
END_SECTION

START_SECTION(Iterator begin())
  std::string result[] = { "D", "F", "P", "I", "A", "N", "G", "E", "R" };
  AASequence seq = AASequence::fromString("DFPIANGER");
  Size i = 0;
  for (AASequence::ConstIterator it = seq.begin(); it != seq.end(); ++it, ++i)
  {
    TEST_EQUAL((*it).getOneLetterCode(), result[i])
  }
END_SECTION

START_SECTION(Iterator end())
  NOT_TESTABLE
END_SECTION

START_SECTION(friend std::ostream& operator << (std::ostream& os, const AASequence& peptide))
  // the same as toString()
  for (const std::string sequence : {"", "DFPIANGER", ".(Acetyl)DFPIAN(Deamidated)GER.(Amidated)"})
  {
    const AASequence seq = AASequence::fromString(sequence);
    std::ostringstream os;
    os << seq;
    TEST_STRING_EQUAL(os.str(), sequence)
    TEST_STRING_EQUAL(seq.toString(), sequence)
  }
END_SECTION

//START_SECTION(friend std::istream& operator > (std::istream& is, const AASequence& peptide))
//  // TODO
//END_SECTION

START_SECTION(std::string toString() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("(MOD:00051)DFPIANGER");
  AASequence seq3 = AASequence::fromString("DFPIAN(Deamidated)GER");

  TEST_STRING_EQUAL(seq1.toString(), "DFPIANGER")
  TEST_STRING_EQUAL(seq2.toString(), ".(MOD:00051)DFPIANGER")
  TEST_STRING_EQUAL(seq3.toString(), "DFPIAN(Deamidated)GER")
END_SECTION

START_SECTION(std::string toUnmodifiedString() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("(MOD:00051)DFPIANGER");
  AASequence seq3 = AASequence::fromString("DFPIAN(Deamidated)GER");

  TEST_STRING_EQUAL(seq1.toUnmodifiedString(), "DFPIANGER")
  TEST_STRING_EQUAL(seq2.toUnmodifiedString(), "DFPIANGER")
  TEST_STRING_EQUAL(seq3.toUnmodifiedString(), "DFPIANGER")
END_SECTION

START_SECTION(std::string toUniModString() const)
  AASequence s = AASequence::fromString("PEPC(Carbamidomethyl)PEPM(Oxidation)PEPR");
  TEST_STRING_EQUAL(s.toUniModString(), "PEPC(UniMod:4)PEPM(UniMod:35)PEPR");
  s.setNTerminalModification("Acetyl (N-term)");
  s.setCTerminalModification("Amidated (C-term)");
  TEST_STRING_EQUAL(s.toUniModString(), ".(UniMod:1)PEPC(UniMod:4)PEPM(UniMod:35)PEPR.(UniMod:2)");
END_SECTION

START_SECTION(std::string toBracketString(const std::vector<std::string> & fixed_modifications = std::vector<std::string>()) const)
  AASequence s = AASequence::fromString("PEPC(Carbamidomethyl)PEPM(Oxidation)PEPR");
  TEST_STRING_EQUAL(s.toBracketString(), "PEPC[160]PEPM[147]PEPR");
  vector<std::string> fixed_mods;
  fixed_mods.push_back("Carbamidomethyl (C)");
  TEST_STRING_EQUAL(s.toBracketString(true, false, fixed_mods), "PEPCPEPM[147]PEPR");
  TEST_STRING_SIMILAR(s.toBracketString(false, false, fixed_mods), "PEPCPEPM[147.0354000171]PEPR");
  TEST_STRING_EQUAL(s.toBracketString(true, true, fixed_mods), "PEPCPEPM[+16]PEPR");
  s.setNTerminalModification("Acetyl (N-term)");
  s.setCTerminalModification("Amidated (C-term)");
  TEST_STRING_EQUAL(s.toBracketString(true, false, fixed_mods), "n[43]PEPCPEPM[147]PEPRc[16]");
  TEST_STRING_SIMILAR(s.toBracketString(false, false, fixed_mods), "n[43.0183900319]PEPCPEPM[147.0354000171]PEPRc[16.0187240319]");
  TEST_STRING_EQUAL(s.toBracketString(true, true, fixed_mods), "n[+42]PEPCPEPM[+16]PEPRc[-1]");
  fixed_mods.push_back("Acetyl (N-term)");
  fixed_mods.push_back("Amidated (C-term)");
  TEST_STRING_EQUAL(s.toBracketString(true, false, fixed_mods), "PEPCPEPM[147]PEPR");
  TEST_STRING_SIMILAR(s.toBracketString(false, false, fixed_mods), "PEPCPEPM[147.0354000171]PEPR");
  TEST_STRING_EQUAL(s.toBracketString(true, true, fixed_mods), "PEPCPEPM[+16]PEPR");
END_SECTION

START_SECTION(void setModification(Size index, const std::string &modification))
  AASequence seq1 = AASequence::fromString("ACDEFNEK");
  seq1.setModification(5, "Deamidated");
  TEST_STRING_EQUAL(seq1[5].getModificationName(), "Deamidated");
  // remove modification
  seq1.setModification(5, "");
  TEST_STRING_EQUAL(seq1.toString(), "ACDEFNEK")

  seq1.setModificationByDiffMonoMass(5, 0.984);
  TEST_STRING_EQUAL(seq1.toString(), "ACDEFN(Deamidated)EK")

  seq1.setModificationByDiffMonoMass(3, -1.234);
  TEST_STRING_EQUAL(seq1.toString(), "ACDE[-1.234]FN(Deamidated)EK")

  TEST_PRECONDITION_VIOLATED(seq1.setModification(1, seq1[3].getModification()))

  seq1.setModificationByDiffMonoMass(1, seq1[3].getModification()->getDiffMonoMass());
  TEST_STRING_EQUAL(seq1.toString(), "AC[-1.234]DE[-1.234]FN(Deamidated)EK")

  seq1.setModification(6, seq1[3].getModification()); // now the AA origin fits
  TEST_STRING_EQUAL(seq1.toString(), "AC[-1.234]DE[-1.234]FN(Deamidated)E[-1.234]K")
END_SECTION

START_SECTION(void setModificationByDiffMonoMass(Size index, double diffMonoMass))
  const double mass_shift = 306.025304840900048;
  AASequence modified = AASequence::fromString("AEADNLDDKK");
  modified.setModificationByDiffMonoMass(8, mass_shift);

  const std::string serialized = modified.toString();
  TEST_TRUE(serialized.find("K[+") != std::string::npos)

  const AASequence round_tripped = AASequence::fromString(serialized);
  TEST_REAL_SIMILAR(round_tripped.getMonoWeight(), modified.getMonoWeight())

  // Use distinct unknown-modification IDs so both cache insertion orders can
  // be tested independently in the process-global ModificationsDB.
  const double reverse_order_mass_shift = mass_shift + 1.0;
  AASequence oxidized_first = AASequence::fromString("M(Oxidation)PEPTIDE");
  AASequence plain_second = AASequence::fromString("MPEPTIDE");
  const double oxidized_weight = oxidized_first.getMonoWeight();
  const double plain_weight = plain_second.getMonoWeight();
  oxidized_first.setModificationByDiffMonoMass(0, mass_shift);
  plain_second.setModificationByDiffMonoMass(0, mass_shift);

  AASequence plain_first = AASequence::fromString("MPEPTIDE");
  AASequence oxidized_second = AASequence::fromString("M(Oxidation)PEPTIDE");
  plain_first.setModificationByDiffMonoMass(0, reverse_order_mass_shift);
  oxidized_second.setModificationByDiffMonoMass(0, reverse_order_mass_shift);

  TEST_REAL_SIMILAR(oxidized_first.getMonoWeight() - mass_shift, oxidized_weight)
  TEST_REAL_SIMILAR(plain_second.getMonoWeight() - mass_shift, plain_weight)
  TEST_REAL_SIMILAR(plain_first.getMonoWeight() - reverse_order_mass_shift, plain_weight)
  TEST_REAL_SIMILAR(oxidized_second.getMonoWeight() - reverse_order_mass_shift, oxidized_weight)
  TEST_REAL_SIMILAR(oxidized_first.getMonoWeight() - mass_shift, oxidized_second.getMonoWeight() - reverse_order_mass_shift)
  TEST_REAL_SIMILAR(plain_second.getMonoWeight() - mass_shift, plain_first.getMonoWeight() - reverse_order_mass_shift)
  TEST_FALSE(oxidized_first.toString() == plain_second.toString())
  TEST_FALSE(oxidized_second.toString() == plain_first.toString())

  TEST_EXCEPTION(Exception::InvalidValue, modified.setModificationByDiffMonoMass(0, std::numeric_limits<double>::quiet_NaN()))
  TEST_STRING_EQUAL(modified.toString(), serialized)
END_SECTION

START_SECTION(void setNTerminalModificationByDiffMonoMass(double diffMonoMass, bool protein_term))
  const double shift = 306.025304840900048;
  AASequence seq = AASequence::fromString("AEADNLDDKK");
  const double unmodified = seq.getMonoWeight();
  seq.setNTerminalModificationByDiffMonoMass(shift, false);

  // the modification must actually be applied, not assigned to a shadowing local
  TEST_TRUE(seq.hasNTerminalModification())
  TEST_FALSE(seq.hasCTerminalModification())
  TEST_REAL_SIMILAR(seq.getMonoWeight() - unmodified, shift)
  TEST_REAL_SIMILAR(AASequence::fromString(seq.toString()).getMonoWeight(), seq.getMonoWeight())
END_SECTION

START_SECTION(void setCTerminalModificationByDiffMonoMass(double diffMonoMass, bool protein_term))
  const double shift = 306.025304840900048;
  AASequence seq = AASequence::fromString("AEADNLDDKK");
  const double unmodified = seq.getMonoWeight();
  seq.setCTerminalModificationByDiffMonoMass(shift, false);

  // must land on the C-terminus - the C-terminal overload used to write the
  // N-terminal member name, so a naive de-shadowing would modify the wrong end
  TEST_TRUE(seq.hasCTerminalModification())
  TEST_FALSE(seq.hasNTerminalModification())
  TEST_REAL_SIMILAR(seq.getMonoWeight() - unmodified, shift)
  TEST_REAL_SIMILAR(AASequence::fromString(seq.toString()).getMonoWeight(), seq.getMonoWeight())
END_SECTION

START_SECTION(void setNTerminalModification(const std::string &modification))
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("(MOD:00051)DFPIANGER");
  TEST_EQUAL(seq1 == seq2, false)
  seq1.setNTerminalModification("MOD:00051");
  TEST_TRUE(seq1 == seq2)

  AASequence seq3 = AASequence::fromString("DABCDEF");
  AASequence seq4 = AASequence::fromString("(MOD:00051)DABCDEF");
  TEST_EQUAL(seq3 == seq4, false)
  seq3.setNTerminalModification("MOD:00051");
  TEST_EQUAL(seq3.isModified(), true)
  TEST_EQUAL(seq4.isModified(), true)
  TEST_TRUE(seq3 == seq4)

  AASequence seq5 = AASequence::fromString("DABCDEF");
  AASequence seq6 = seq5;
  AASequence seq7 = seq5;
  AASequence seq8 = seq5;

  seq5.setNTerminalModification("Met-loss (Protein N-term M)");
  TEST_EQUAL(seq5.isModified(), true)

  seq6.setNTerminalModification("Acetyl (N-term)");
  TEST_EQUAL(seq6.isModified(), true)

  seq7.setCTerminalModification("Amidated (C-term)");
  TEST_EQUAL(seq7.isModified(), true)

  TEST_EXCEPTION(OpenMS::Exception::InvalidValue, seq8.setCTerminalModification("T"));
  TEST_EXCEPTION(OpenMS::Exception::InvalidValue, seq8.setCTerminalModification("T)"));
  TEST_EXCEPTION(OpenMS::Exception::InvalidValue, seq8.setCTerminalModification("(T)"));
  TEST_EXCEPTION(OpenMS::Exception::InvalidValue, seq8.setCTerminalModification("foobar"));

END_SECTION

START_SECTION(const std::string& getNTerminalModificationName() const)
  AASequence seq1 = AASequence::fromString("(MOD:00051)DFPIANGER");
  TEST_EQUAL(seq1.getNTerminalModificationName(), "MOD:00051");

  AASequence seq2 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq2.getNTerminalModificationName(), "");
END_SECTION



START_SECTION(const ResidueModification* getNTerminalModification() const)
  AASequence seq1 = AASequence::fromString("(Formyl)DFPIANGER");
  TEST_EQUAL(seq1.getNTerminalModification()->getId(), "Formyl");
  TEST_EQUAL(seq1.getNTerminalModification()->getFullId(), "Formyl (N-term)");

  AASequence seq2 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq2.getNTerminalModification(),  0);
END_SECTION

START_SECTION(const ResidueModification* getCTerminalModification() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFPIANGER(Amidated)");

  TEST_EQUAL(seq2.getCTerminalModification()->getId(), "Amidated");
  TEST_EQUAL(seq2.getCTerminalModification()->getFullId(), "Amidated (C-term)");
  TEST_EQUAL(seq1.getCTerminalModification(),  0);
END_SECTION

START_SECTION(void setCTerminalModification(const std::string& modification))
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFPIANGER(Amidated)");

  TEST_EQUAL(seq1 == seq2, false)
  seq1.setCTerminalModification("Amidated");
  TEST_TRUE(seq1 == seq2)

  AASequence seq3 = AASequence::fromString("DABCDER");
  AASequence seq4 = AASequence::fromString("DABCDER(Amidated)");
  TEST_EQUAL(seq3 == seq4, false)
  seq3.setCTerminalModification("Amidated");
  TEST_EQUAL(seq3.isModified(), true)
  TEST_EQUAL(seq4.isModified(), true)
  TEST_TRUE(seq3 == seq4)

  AASequence seq5 = AASequence::fromString("DABCDER(MOD:00177)");
  AASequence seq6 = AASequence::fromString("DABCDER(MOD:00177)(Amidated)");
  TEST_EQUAL(seq5.isModified(), true)
  TEST_EQUAL(seq6.isModified(), true)
  seq5.setCTerminalModification("Amidated");
  TEST_TRUE(seq5 == seq6)

  AASequence seq7 = AASequence::fromString("DFPIANGER(MOD:00177)");
  AASequence seq8 = AASequence::fromString("DFPIANGER(MOD:00177)(Amidated)");
  TEST_EQUAL(seq7.isModified(), true)
  TEST_EQUAL(seq8.isModified(), true)
  seq7.setCTerminalModification("Amidated");
  TEST_TRUE(seq5 == seq6)
END_SECTION

START_SECTION(const std::string& getCTerminalModificationName() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER(Amidated)");
  TEST_EQUAL(seq1.getCTerminalModificationName(), "Amidated");

  AASequence seq2 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq2.getCTerminalModificationName(), "");
END_SECTION

START_SECTION(bool hasNTerminalModification() const)
  AASequence seq1 = AASequence::fromString("(MOD:00051)DABCDEF");
  AASequence seq2 = AASequence::fromString("DABCDEF");

  TEST_EQUAL(seq1.hasNTerminalModification(), true)
  TEST_EQUAL(seq2.hasNTerminalModification(), false)

  AASequence seq3 = AASequence::fromString("(MOD:00051)DFPIANGER");
  AASequence seq4 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq3.hasNTerminalModification(), true)
  TEST_EQUAL(seq4.hasNTerminalModification(), false)
END_SECTION

START_SECTION(bool hasCTerminalModification() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER(Amidated)");
  AASequence seq2 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq1.hasCTerminalModification(), true)
  TEST_EQUAL(seq2.hasCTerminalModification(), false)
  seq1.setCTerminalModification("");
  TEST_EQUAL(seq1.hasCTerminalModification(), false)
END_SECTION

START_SECTION(bool isModified() const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq1.isModified(), false);
  AASequence seq2(seq1);
  seq2.setNTerminalModification("MOD:09999");
  TEST_EQUAL(seq2.isModified(), true)

  AASequence seq3(seq1);
  seq3.setCTerminalModification("Amidated");
  TEST_EQUAL(seq3.isModified(), true);

  AASequence seq4 = AASequence::fromString("DFPIANGER(MOD:00177)");
  TEST_EQUAL(seq4.isModified(), true);
END_SECTION

START_SECTION(bool operator<(const AASequence &rhs) const)
  AASequence seq1 = AASequence::fromString("DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFBIANGER");
  TEST_EQUAL(seq2 < seq1, true)
  TEST_EQUAL(seq1 < seq2, false)
  AASequence seq3 = AASequence::fromString("DFPIANGFR");
  TEST_EQUAL(seq3 < seq1, false)

  // shorter residue sequence is smaller than longer one
  TEST_EQUAL(AASequence::fromString("PPP") < AASequence::fromString("AAAA"), true)
  TEST_EQUAL(AASequence::fromString("PM(Oxidation)P") < AASequence::fromString("AAAA"), true)

  // modified is larger than unmodified
  TEST_EQUAL(AASequence::fromString("MMM") < AASequence::fromString("MM(Oxidation)M"), true)
  TEST_EQUAL(AASequence::fromString("ARRR") < AASequence::fromString("ARRR(Label:13C(6))"), true)
  TEST_EQUAL(AASequence::fromString("CNR") < AASequence::fromString("(ICPL:2H(4))CNR"), true)
  TEST_EQUAL(AASequence::fromString("(ICPL:2H(4))CNAR") < AASequence::fromString("(ICPL:13C(6))YCYCY"), true)

  // residues with different modifications: in the order of the ids, not of the addresses, which change from run to run
  const std::vector<std::string> by_id{"K(Acetyl)", "K(Biotin)", "K(Carbamyl)", "K(Dimethyl)", "K(Formyl)", "K(GG)",
                                       "K(Label:13C(6))", "K(Methyl)", "K(Propionyl)", "K(Succinyl)", "K(TMT6plex)", "K(Trimethyl)"};
  std::set<AASequence> sorted;
  for (const std::string& modified : by_id) sorted.insert(AASequence::fromString(modified));
  std::vector<std::string> order;
  for (const AASequence& modified : sorted) order.push_back(modified.toString());
  TEST_TRUE(order == by_id)

  // different terminal modifications with the same id, or without one (unknown mass shifts): the sequences still differ
  for (const auto& [a, b] : std::vector<std::pair<std::string, std::string>>{
         {".(Ammonia-loss)SLLLK", ".(Ammonia-loss)TAAAK"}, {".[+42.5]AAAK", ".[+57.7]CCCK"}, {"AAAK.[+42.5]", "AAAK.[+57.7]"}})
  {
    STATUS(a << " and " << b)
    const AASequence seq_a = AASequence::fromString(a), seq_b = AASequence::fromString(b);
    TEST_TRUE((seq_a < seq_b) != (seq_b < seq_a))
  }

  // the same modification at two addresses (e.g. registered by two threads at once) does not hide different residues
  {
    AASequence seq_a = AASequence::fromString(".(Acetyl)SLLLK"), seq_b = AASequence::fromString("TAAAK"), seq_c = AASequence::fromString("SLLLK");
    const ResidueModification copy(*seq_a.getNTerminalModification());
    seq_b.setNTerminalModification(&copy);
    seq_c.setNTerminalModification(&copy);
    TEST_TRUE(seq_a < seq_b)
    TEST_FALSE(seq_b < seq_a)
    TEST_FALSE(seq_a < seq_c)
    TEST_FALSE(seq_c < seq_a)
  }

  // alphabetic order
  TEST_EQUAL(AASequence::fromString("AAA") < AASequence::fromString("AAM"), true)
  TEST_EQUAL(AASequence::fromString("AAM") < AASequence::fromString("AMA"), true)
  TEST_EQUAL(AASequence::fromString("AMA") < AASequence::fromString("MAA"), true)

  // if N-terminal mods. are the same, check the sequence
  TEST_EQUAL(AASequence::fromString("(ICPL:2H(4))AMA") < AASequence::fromString("(ICPL:2H(4))MAA"), true)
  TEST_EQUAL(AASequence::fromString("(ICPL:2H(4))MAA") < AASequence::fromString("(ICPL:2H(4))AMA"), false)
  // if everything else is the same, check the C-terminal mods.
  TEST_EQUAL(AASequence::fromString("(ICPL:2H(4))AMA(Amidated)") < AASequence::fromString("(ICPL:2H(4))AMA(Label:18O(2))"), true)
  TEST_EQUAL(AASequence::fromString("(ICPL:2H(4))AMA(Label:18O(2))") < AASequence::fromString("(ICPL:2H(4))AMA(Amidated)"), false)

END_SECTION

START_SECTION(bool operator!=(const AASequence& rhs) const)
  AASequence seq1 = AASequence::fromString("(MOD:00051)DFPIANGER");
  AASequence seq2 = AASequence::fromString("DFPIANGER");
  TEST_EQUAL(seq2 != AASequence::fromString("DFPIANGER"), false)
  TEST_EQUAL(seq1 != AASequence::fromString("(MOD:00051)DFPIANGER"), false)

  // test C-terminal mods
  AASequence seq3 = AASequence::fromString("DFPIANGER(MOD:00177)");
  AASequence seq4 = AASequence::fromString("DFPIANGER(Amidated)");
  TEST_EQUAL(seq3 != AASequence::fromString("DFPIANGER"), true)
  TEST_EQUAL(seq3 != AASequence::fromString("DFPIANGER(MOD:00177)"), false)
  TEST_EQUAL(seq4 != AASequence::fromString("DFPIANGER(Amidated)"), false)
  TEST_EQUAL(seq4 != AASequence::fromString("DFPIANGER"), true)

  // test inner mods
  TEST_EQUAL(AASequence::fromString("DFPMIANGER") != AASequence::fromString("DFPM(Oxidation)IANGER"), true)
  TEST_EQUAL(AASequence::fromString("DFPM(Oxidation)IANGER") == AASequence::fromString("DFPM(Oxidation)IANGER"), true)

  AASequence seq5 = AASequence::fromString("DFBIANGER");
  TEST_EQUAL(seq5 != AASequence::fromString("DFPIANGER"), true)
  TEST_EQUAL(seq5 != AASequence::fromString("DFBIANGER"), false)
END_SECTION

START_SECTION(void getAAFrequencies(Map<String, Size>& frequency_table) const)
  AASequence a = AASequence::fromString("THREEAAAWITHYYY");
  std::map<std::string, Size> table;
  a.getAAFrequencies(table);

  TEST_EQUAL(table["T"]==2, true);
  TEST_EQUAL(table["H"]==2, true);
  TEST_EQUAL(table["R"]==1, true);
  TEST_EQUAL(table["E"]==2, true);
  TEST_EQUAL(table["A"]==3, true);
  TEST_EQUAL(table["W"]==1, true);
  TEST_EQUAL(table["I"]==1, true);
  TEST_EQUAL(table["Y"]==3, true);

  TEST_EQUAL(table.size()==8, true);

END_SECTION

START_SECTION([EXTRA] Tag in peptides)
{
  AASequence aa1 = AASequence::fromString("PEPTC[+57.02]IDE"); // 57.021464
  AASequence aa2 = AASequence::fromString("PEPTC(Carbamidomethyl)IDE");
  AASequence aa3 = AASequence::fromString("PEPTC(UniMod:4)IDE");
  AASequence aa4 = AASequence::fromString("PEPTC(Iodoacetamide derivative)IDE");
  AASequence aa5 = AASequence::fromString("PEPTC[160.030654]IDE");
  AASequence aa6 = AASequence::fromString("PEPTX[160.030654]IDE");

  TEST_REAL_SIMILAR(aa1.getMonoWeight(), 959.39066)
  TEST_REAL_SIMILAR(aa2.getMonoWeight(), 959.39066)
  TEST_REAL_SIMILAR(aa3.getMonoWeight(), 959.39066)
  TEST_REAL_SIMILAR(aa4.getMonoWeight(), 959.39066)
  TEST_REAL_SIMILAR(aa5.getMonoWeight(), 959.39066)
  TEST_REAL_SIMILAR(aa6.getMonoWeight(), 959.39066)

  TEST_EQUAL(aa1.size(), 8)
  TEST_EQUAL(aa2.size(), 8)
  TEST_EQUAL(aa3.size(), 8)
  TEST_EQUAL(aa4.size(), 8)
  TEST_EQUAL(aa5.size(), 8)
  TEST_EQUAL(aa6.size(), 8)

  TEST_EQUAL(aa1.isModified(), true)
  TEST_EQUAL(aa2.isModified(), true)
  TEST_EQUAL(aa3.isModified(), true)
  TEST_EQUAL(aa4.isModified(), true)
  TEST_EQUAL(aa5.isModified(), true)
  TEST_EQUAL(aa6.isModified(), true)

  // Test negative mods / losses
  // test without loss
  TEST_REAL_SIMILAR(AASequence::fromString("PEPTMIDE").getMonoWeight(), 930.4004)
  // test with losses
  // known loss from unimod: Homoserine (should actually only happen at c-term but we allow it)
  TEST_REAL_SIMILAR(AASequence::fromString("PEPTM[-30]IDE").getMonoWeight(), 930.4004 - 29.992806)
  // new loss from unimod: Homoserine (should actually only happen at c-term but we allow it)
  TEST_REAL_SIMILAR(AASequence::fromString("PEPTM[-30.4004]IDE").getMonoWeight(), 900.0)
  TEST_EQUAL(AASequence::fromString("PEPTM[-30]IDE").size(), 8)
  TEST_EQUAL(AASequence::fromString("PEPTM[-30]IDE").isModified(), true)
}
END_SECTION

START_SECTION([EXTRA] Arbitrary tag in peptides using square brackets)
{
  // test arbitrary modification
  AASequence aa_original = AASequence::fromString("PEPTIDE");
  TEST_REAL_SIMILAR(aa_original.getMonoWeight(), 799.36001)

  AASequence aa_half = AASequence::fromString("IDE");
  TEST_REAL_SIMILAR(aa_half.getMonoWeight(), 375.1641677975)

  AASequence aa = AASequence::fromString("PEPTX[999]IDE");
  TEST_REAL_SIMILAR(aa.getMonoWeight(), 799.36001 + 999.0)
  TEST_REAL_SIMILAR(aa.getMonoWeight(), aa_original.getMonoWeight() + 999.0)

  {
    AASequence aa = AASequence::fromString("PEPTX[999.0]IDE");
    TEST_REAL_SIMILAR(aa.getMonoWeight(), 799.36001 + 999.0)
    TEST_REAL_SIMILAR(aa.getMonoWeight(), aa_original.getMonoWeight() + 999.0)
  }

  // test arbitrary differences (e.g. it should be possible to encode arbitrary masses and still get the correct weight)
  {
    AASequence test1 = AASequence::fromString("PEPTX[160.030654]IDE");
    TEST_REAL_SIMILAR(test1.getMonoWeight(), aa_original.getMonoWeight() + 160.030654)
    AASequence test2 = AASequence::fromString("PEPTX[160.040654]IDE");
    TEST_REAL_SIMILAR(test2.getMonoWeight(), aa_original.getMonoWeight() + 160.040654)
    AASequence test3 = AASequence::fromString("PEPTX[160.050654]IDE");
    TEST_REAL_SIMILAR(test3.getMonoWeight(), aa_original.getMonoWeight() + 160.050654)
    AASequence test4 = AASequence::fromString("PEPTX[160.130654]IDE");
    TEST_REAL_SIMILAR(test4.getMonoWeight(), aa_original.getMonoWeight() + 160.130654)
    AASequence test5 = AASequence::fromString("PEPTX[160.230654]IDE");
    TEST_REAL_SIMILAR(test5.getMonoWeight(), aa_original.getMonoWeight() + 160.230654)
  }

  // test arbitrary differences (e.g. it should be possible to encode arbitrary masses and still get the correct weight)
  {
    AASequence test1 = AASequence::fromString("PEPTN[160.030654]IDE");
    TEST_REAL_SIMILAR(test1.getMonoWeight(), aa_original.getMonoWeight() + 160.030654)
    AASequence test2 = AASequence::fromString("PEPTN[160.040654]IDE");
    TEST_REAL_SIMILAR(test2.getMonoWeight(), aa_original.getMonoWeight() + 160.040654)
    AASequence test3 = AASequence::fromString("PEPTN[160.050654]IDE");
    TEST_REAL_SIMILAR(test3.getMonoWeight(), aa_original.getMonoWeight() + 160.050654)
    AASequence test4 = AASequence::fromString("PEPTN[160.130654]IDE");
    TEST_REAL_SIMILAR(test4.getMonoWeight(), aa_original.getMonoWeight() + 160.130654)
    AASequence test5 = AASequence::fromString("PEPTN[160.230654]IDE");
    TEST_REAL_SIMILAR(test5.getMonoWeight(), aa_original.getMonoWeight() + 160.230654)
  }

  // test arbitrary differences (e.g. it should be possible to encode arbitrary masses and still get the correct weight)
  {
    AASequence test1 = AASequence::fromString("PEPT[+160.030654]IDE");
    TEST_REAL_SIMILAR(test1.getMonoWeight(), aa_original.getMonoWeight() + 160.030654)

    TEST_REAL_SIMILAR(test1[0].getMonoWeight(), 115.0633292871)
    TEST_EQUAL(test1[3].isModified(), true)
    TEST_REAL_SIMILAR(test1[3].getMonoWeight(), 160.030654 + 119.0582442871) // the weight at this position is the mod + residue itself

    AASequence test2 = AASequence::fromString("PEPT[+160.040654]IDE");
    TEST_REAL_SIMILAR(test2.getMonoWeight(), aa_original.getMonoWeight() + 160.040654)
    AASequence test3 = AASequence::fromString("PEPT[+160.050654]IDE");
    TEST_REAL_SIMILAR(test3.getMonoWeight(), aa_original.getMonoWeight() + 160.050654)
    AASequence test4 = AASequence::fromString("PEPT[+160.130654]IDE");
    TEST_REAL_SIMILAR(test4.getMonoWeight(), aa_original.getMonoWeight() + 160.130654)
    AASequence test5 = AASequence::fromString("PEPT[+160.230654]IDE");
    TEST_REAL_SIMILAR(test5.getMonoWeight(), aa_original.getMonoWeight() + 160.230654)
  }

  // test arbitrary differences when writing them out
  AASequence test6 = AASequence::fromString("PEPTX[1600.230654]IDE");
  TEST_EQUAL(test6.size(), 8)
  TEST_EQUAL(test6.toString(), "PEPTX[1600.230654]IDE")
  TEST_STRING_SIMILAR(test6.toUniModString(), "PEPTX[1600.230654]IDE")
  TEST_EQUAL(test6.toBracketString(), "PEPTX[1600]IDE")
  TEST_STRING_SIMILAR(test6.toBracketString(false), "PEPTX[1600.230654]IDE")
  TEST_EQUAL(test6.toUnmodifiedString(), "PEPTXIDE")

  TEST_EQUAL(test6[4].isModified(), true)
  TEST_REAL_SIMILAR(test6[4].getModification()->getMonoMass(), 1600.230654 + 18.0105650638) // because of the H2O loss
  TEST_REAL_SIMILAR(test6[4].getMonoWeight(), 1600.230654 + 18.0105650638) // computed as full (not internal) -> H2O loss
  TEST_REAL_SIMILAR(test6[4].getMonoWeight(Residue::Internal), 1600.230654) // this is the actual computed mass of the AA in the peptide bond: as expected 1600.23
  TEST_REAL_SIMILAR(test6.getMonoWeight(), aa_original.getMonoWeight() + 1600.230654) // most importantly, the total mass is correct

  AASequence test7 = AASequence::fromString(test6.toString());
  TEST_EQUAL(test7.size(), 8)
  TEST_EQUAL(test7.toString(), "PEPTX[1600.230654]IDE")
  TEST_STRING_SIMILAR(test7.toUniModString(), "PEPTX[1600.230654]IDE")
  TEST_EQUAL(test7.toBracketString(), "PEPTX[1600]IDE")
  TEST_STRING_SIMILAR(test7.toBracketString(false), "PEPTX[1600.230654]IDE")
  TEST_EQUAL(test7.toUnmodifiedString(), "PEPTXIDE")
  TEST_EQUAL(test6, test7) // the peptides should be equal

  // test arbitrary modification on N
  {
    AASequence aa_withn = AASequence::fromString("PEPTNIDE");
    AASequence test_seq = AASequence::fromString("PEPTN[1600.230654]IDE");
    TEST_EQUAL(test_seq.size(), 8)
    TEST_EQUAL(test_seq.toString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_seq.toUniModString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, true), "PEPTN[+1486.1877258086]IDE")
    TEST_EQUAL(test_seq.toUnmodifiedString(), "PEPTNIDE")
    TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_original.getMonoWeight() + 1600.230654)
    TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_withn.getMonoWeight() + 1486.1877258086)

    // test that we can re-read the string
    AASequence test_other = AASequence::fromString(test_seq.toString());
    TEST_EQUAL(test_other.size(), 8)
    TEST_EQUAL(test_other.toString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toUniModString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toBracketString(false, false), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toBracketString(false, true), "PEPTN[+1486.1877258086]IDE")
    TEST_EQUAL(test_other.toUnmodifiedString(), "PEPTNIDE")
    TEST_REAL_SIMILAR(test_other.getMonoWeight(), aa_original.getMonoWeight() + 1600.230654)
    TEST_REAL_SIMILAR(test_other.getMonoWeight(), aa_withn.getMonoWeight() + 1486.1877258086)

    TEST_EQUAL(test_other, test_seq) // the peptides should be equal

    // test that we can re-read the string from BracketString
    test_other = AASequence::fromString(test_seq.toBracketString(false));
    TEST_EQUAL(test_other.size(), 8)
    TEST_STRING_SIMILAR(test_other.toString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toUniModString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toBracketString(false, false), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toBracketString(false, true), "PEPTN[+1486.1877258086]IDE")
    TEST_EQUAL(test_other.toUnmodifiedString(), "PEPTNIDE")
    TEST_REAL_SIMILAR(test_other.getMonoWeight(), aa_original.getMonoWeight() + 1600.230654)
    TEST_REAL_SIMILAR(test_other.getMonoWeight(), aa_withn.getMonoWeight() + 1486.1877258086)

    TEST_EQUAL(test_other, test_seq) // the peptides should be equal

    // test that we can re-read the string from BracketString
    test_other = AASequence::fromString(test_seq.toBracketString(false, true));
    TEST_EQUAL(test_other.size(), 8)
    // TEST_STRING_SIMILAR(test_other.toString(), "PEPTN[+1486.1877258086]IDE")
    TEST_STRING_SIMILAR(test_other.toUniModString(), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toBracketString(false, false), "PEPTN[1600.230654]IDE")
    TEST_STRING_SIMILAR(test_other.toBracketString(false, true), "PEPTN[+1486.1877258086]IDE")
    TEST_EQUAL(test_other.toUnmodifiedString(), "PEPTNIDE")
    TEST_REAL_SIMILAR(test_other.getMonoWeight(), aa_original.getMonoWeight() + 1600.230654)
    TEST_REAL_SIMILAR(test_other.getMonoWeight(), aa_withn.getMonoWeight() + 1486.1877258086)

    // TEST_STRING_SIMILAR(test_other.toString(), test_seq.toString()) // the peptides should be equal
  }

  // test N-terminal modification
  {
    AASequence test_seq = AASequence::fromString(".[1601.2384790319]IDE");
    TEST_EQUAL(test_seq.size(), 3)
    TEST_STRING_SIMILAR(test_seq.toString(), ".[1601.2384790319]IDE")
    TEST_STRING_SIMILAR(test_seq.toUniModString(), ".[1601.2384790319]IDE")
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "n[1601.2384790319]IDE") // an extra H for the N-terminus
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, true), "n[+1600.230654]IDE")
    TEST_EQUAL(test_seq.toUnmodifiedString(), "IDE")
    TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_half.getMonoWeight() + 1600.230654)

    // test that we can re-read the string
    AASequence test_other = AASequence::fromString(test_seq.toString());
    TEST_EQUAL(test_other.size(), 3)
    TEST_STRING_SIMILAR(test_other.toString(), ".[1601.2384790319]IDE")

    TEST_EQUAL(test_seq, test_other) // the peptides should be equal

    // test that we can re-read the string from UniModString
    test_other = AASequence::fromString(test_seq.toUniModString());
    TEST_EQUAL(test_other.size(), 3)
    TEST_STRING_SIMILAR(test_other.toString(), ".[1601.2384790319]IDE")

    TEST_STRING_SIMILAR(test_seq.toString(), test_other.toString()) // the peptides should be equal

    // test that we can re-read the string from BracketString
    test_other = AASequence::fromString(test_seq.toBracketString(false, true));
    TEST_EQUAL(test_other.size(), 3)
    TEST_STRING_SIMILAR(test_other.toString(), ".[1600.230654]IDE")

    test_other = AASequence::fromString(test_seq.toBracketString(false, false));
    TEST_EQUAL(test_other.size(), 3)
    // TEST_EQUAL(test_seq, test_other) // the peptides should be equal
    TEST_STRING_SIMILAR(test_seq.toString(), test_other.toString()) // the peptides should be equal

    // read from delta string
    {
      AASequence test_seq = AASequence::fromString("n[+1600.230654]IDE");
      TEST_EQUAL(test_seq.size(), 3)
      TEST_STRING_SIMILAR(test_seq.toString(), ".[+1600.230654]IDE")
      TEST_STRING_SIMILAR(test_seq.toUniModString(), ".[1601.2384790319]IDE")
      TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "n[1601.2384790319]IDE") // an extra H for the N-terminus
      TEST_STRING_SIMILAR(test_seq.toBracketString(false, true), "n[+1600.230654]IDE")
      TEST_EQUAL(test_seq.toUnmodifiedString(), "IDE")
      TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_half.getMonoWeight() + 1600.230654)
    }
  }

  // test C-terminal modification
  {
    const AASequence test_seq = AASequence::fromString("IDE.[1617.2333940319]");
    TEST_EQUAL(test_seq.size(), 3)
    TEST_STRING_SIMILAR(test_seq.toString(), "IDE.[1617.2333940319]")
    TEST_STRING_SIMILAR(test_seq.toUniModString(), "IDE.[1617.2333940319]")
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "IDEc[1617.2333940319]") // an extra OH for C-terminus
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, true), "IDEc[+1600.230654]")
    TEST_EQUAL(test_seq.toUnmodifiedString(), "IDE")
    TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_half.getMonoWeight() + 1600.230654)

    // test that we can re-read the string
    AASequence test_other = AASequence::fromString(test_seq.toString());
    TEST_EQUAL(test_other.size(), 3)
    TEST_EQUAL(test_other.toString(), "IDE.[1617.2333940319]")

    TEST_EQUAL(test_seq, test_other) // the peptides should be equal

    // test that we can re-read the UniModString
    test_other = AASequence::fromString(test_seq.toUniModString());
    TEST_EQUAL(test_other.size(), 3)
    TEST_EQUAL(StringUtils::hasPrefix(test_other.toString(), "IDE.[1617.23339"), true) // TEST_STRING_SIMILAR is dangerous, because it skips over '+' etc

    TEST_STRING_SIMILAR(test_seq.toString(), test_other.toString()) // the peptides should be equal

    // test that we can re-read the string from BracketString
    auto bs = test_seq.toBracketString(false, true);
    test_other = AASequence::fromString(bs);
    TEST_EQUAL(test_other.size(), 3)
    TEST_EQUAL(StringUtils::hasPrefix(test_other.toString(), "IDE.[+1600.2306539"), true) // TEST_STRING_SIMILAR is dangerous, because it skips over '+' etc

    test_other = AASequence::fromString(test_seq.toBracketString(false, false));
    TEST_EQUAL(test_other.size(), 3)
    // TEST_EQUAL(test_seq, test_other) // the peptides should be equal
    TEST_STRING_SIMILAR(test_seq.toString(), test_other.toString()) // the peptides should be equal

    // read from delta string
    {
      AASequence test_seq = AASequence::fromString("IDEc[+1600.230654]");
      TEST_EQUAL(test_seq.size(), 3)
      TEST_STRING_SIMILAR(test_seq.toString(), "IDE.[+1600.230654]")
      TEST_STRING_SIMILAR(test_seq.toUniModString(), "IDE.[1617.2333940319]")
      TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "IDEc[1617.2333940319]") // an extra OH for C-terminus
      TEST_STRING_SIMILAR(test_seq.toBracketString(false, true), "IDEc[+1600.230654]")
      TEST_EQUAL(test_seq.toUnmodifiedString(), "IDE")
      TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_half.getMonoWeight() + 1600.230654)
    }
  }

  // test from #2320
  {
    AASequence aa_original = AASequence::fromString("DFPANGER");
    TEST_REAL_SIMILAR(aa_original.getMonoWeight(), 904.4038997864)

    AASequence aa_withX_original = AASequence::fromString("DFPANGERX");
    // TEST_REAL_SIMILAR(aa_withX_original.getMonoWeight(), 904.4038997864) // cannot call weight on AASequence with X

    AASequence test_seq = AASequence::fromString("DFPANGERX[113.0840643509]");
    TEST_EQUAL(test_seq.size(), 9)
    TEST_EQUAL(test_seq.toString(), "DFPANGERX[113.0840643509]")
    TEST_STRING_SIMILAR(test_seq.toUniModString(), "DFPANGERX[113.0840643509]")
    TEST_STRING_EQUAL(test_seq.toBracketString(true, false), "DFPANGERX[113]")
    TEST_STRING_EQUAL(test_seq.toBracketString(true, true), "DFPANGERX[113]") // even when specifying delta masses, X cannot produce a delta mass
    TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "DFPANGERX[113.0840643509]")
    TEST_EQUAL(test_seq.toUnmodifiedString(), "DFPANGERX")
    TEST_EQUAL(test_seq.hasNTerminalModification(), false)
    TEST_EQUAL(test_seq.hasCTerminalModification(), false)
    TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_original.getMonoWeight() + 113.0840643509)

    AASequence test_internal_seq = AASequence::fromString("DFPANGEX[113.0840643509]R");
    TEST_REAL_SIMILAR(test_internal_seq.getMonoWeight(), aa_original.getMonoWeight() + 113.0840643509)

    TEST_EQUAL(test_seq[8].isModified(), true)
    TEST_REAL_SIMILAR(test_seq[8].getMonoWeight(), 113.0840643509 + 18.0105650638) // computed as full (not internal) -> H2O loss
    TEST_REAL_SIMILAR(test_seq[8].getMonoWeight(Residue::Internal), 113.0840643509)

    // test that we can re-read the string
    AASequence test_other = AASequence::fromString(test_seq.toString());
    TEST_EQUAL(test_seq.size(), 9)
    TEST_EQUAL(test_seq.toString(), "DFPANGERX[113.0840643509]")

    TEST_EQUAL(test_seq, test_other) // the peptides should be equal
  }

  // Faulty / nonsense calculations ...
  AASequence test;
  TEST_EXCEPTION(Exception::ParseError, test = AASequence::fromString("PEPTX[+160.230654]IDE"));

  // ... and masses that are not a finite number
  for (const std::string sequence : {"PEPM[nan]IDE", "PEPM[+NaN]IDE", "PEPM[inf]IDE", ".[+nan]PEPMIDE", ".[-inf]PEPMIDE", "PEPMIDE.[+nan]"})
  {
    TEST_EXCEPTION(Exception::ParseError, AASequence::fromString(sequence))
  }

  AASequence seq11 = AASequence::fromString("PEPM[147.0354]TIDEK");
  TEST_EQUAL(seq11.isModified(), true);
  TEST_STRING_EQUAL(seq11[3].getModificationName(), "Oxidation");
}
END_SECTION

START_SECTION([EXTRA] Small mass tags are not replaced by a zero-mass modification)
{
  // Issue #10029: a small (signed) mass tag - a calibration offset, an isotope error or a
  // placeholder written by an open search - used to be replaced by the PSI-MOD "residue" term
  // 'MOD:00026 L-threonine residue' (mass difference 0), which additionally stripped a water
  // from the peptide. Such a tag must be kept as an unknown modification of exactly that mass.
  const double base = AASequence::fromString("PEPTIDE").getMonoWeight();
  const std::vector<std::pair<std::string, double>> tags =
    {{"PEPT[-0.5]IDE", -0.5},
     {"PEPT[+0.001]IDE", 0.001},
     {"PEPT[-0.001]IDE", -0.001},
     {"PEPT[+0.000000001]IDE", 0.000000001},
     {"PEPT[+0.00335]IDE", 0.00335}};
  for (const auto& [seq_string, delta] : tags)
  {
    AASequence aa = AASequence::fromString(seq_string);
    TEST_STRING_EQUAL(aa.toString(), seq_string)
    TEST_EQUAL(aa[3].isModified(), true)
    TEST_STRING_EQUAL(aa[3].getModificationName(), "") // user-defined, i.e. no database entry
    TEST_REAL_SIMILAR(aa.getMonoWeight() - base, delta)
  }

  // The same term applied explicitly describes an (unmodified) threonine, so it must not change
  // the mass of the peptide either
  AASequence thr_term = AASequence::fromString("PEPT(MOD:00026)IDE");
  TEST_EQUAL(thr_term[3].isModified(), true)
  TEST_REAL_SIMILAR(thr_term.getMonoWeight(), base)
  TEST_EQUAL(thr_term.getFormula() == AASequence::fromString("PEPTIDE").getFormula(), true)
}
END_SECTION

START_SECTION([EXTRA] Test integer vs float tags)
{
  /// Test absolute masses

  // Test a few modifications with the "correct" accurate mass
  {
  AASequence seq11 = AASequence::fromString("PEPM[147.0354]TIDEK"); // UniMod oxMet is 147.035405
  TEST_EQUAL(seq11.isModified(), true);
  TEST_STRING_EQUAL(seq11[3].getModificationName(), "Oxidation");
  TEST_EQUAL(seq11[3].getModification()->getUniModRecordId(), 35)
  TEST_EQUAL(seq11[3].getModification()->getUniModAccession(), "UniMod:35")

  // A mass is only matched with the precision it was written with. The absolute masses
  // tabulated by UniMod are built from residue masses that are rounded to five decimals, so
  // "147.035405" differs from OpenMS' Met + Oxidation by ~5e-6 Da - more than the 1e-6 Da
  // implied by six decimals - and is therefore kept as an (exact) unknown mass:
  AASequence seq11b = AASequence::fromString("PEPM[147.035405]TIDEK");
  TEST_EQUAL(seq11b.isModified(), true);
  TEST_STRING_EQUAL(seq11b[3].getModificationName(), "");
  TEST_REAL_SIMILAR(seq11b.getMonoWeight(), seq11.getMonoWeight())

  AASequence seq12 = AASequence::fromString("PEPT[181.014]TIDEK");
  TEST_EQUAL(seq12.isModified(), true);
  TEST_STRING_EQUAL(seq12[3].getModificationName(), "Phospho");
  TEST_EQUAL(seq12[3].getModification()->getUniModRecordId(), 21)
  TEST_EQUAL(seq12[3].getModification()->getUniModAccession(), "UniMod:21")

  AASequence seq13 = AASequence::fromString("PEPY[243.03]TIDEK");
  TEST_EQUAL(seq13.isModified(), true);
  TEST_STRING_EQUAL(seq13[3].getModificationName(), "Phospho");
  TEST_EQUAL(seq13[3].getModification()->getUniModRecordId(), 21)
  TEST_EQUAL(seq13[3].getModification()->getUniModAccession(), "UniMod:21")

  AASequence seq15 = AASequence::fromString("PEPC[160.0306]TIDE");
  TEST_EQUAL(seq15.isModified(), true);
  TEST_STRING_EQUAL(seq15[3].getModificationName(), "Carbamidomethyl");
  TEST_EQUAL(seq15[3].getModification()->getUniModRecordId(), 4)
  TEST_EQUAL(seq15[3].getModification()->getUniModAccession(), "UniMod:4")
  }

  // Test a few modifications with the accurate mass slightly off to match some other modification
  {
  AASequence seq11 = AASequence::fromString("PEPM[147.03]TIDEK");
  TEST_EQUAL(seq11.isModified(), true);
  TEST_STRING_EQUAL(seq11[3].getModificationName(), "Oxidation")
  TEST_EQUAL(seq11[3].getModification()->getUniModRecordId(), 35)

  // ... but only as far as the written precision allows: 147.01 is 25 mDa away from oxidized
  // methionine, which is more than the 0.01 Da implied by two decimals
  AASequence seq11b = AASequence::fromString("PEPM[147.01]TIDEK");
  TEST_EQUAL(seq11b.isModified(), true);
  TEST_STRING_EQUAL(seq11b[3].getModificationName(), "")

  AASequence seq12 = AASequence::fromString("PEPT[181.004]TIDEK");
  TEST_EQUAL(seq12.isModified(), true);
  TEST_STRING_EQUAL(seq12[3].getModificationName(), "Sulfo");
  TEST_EQUAL(seq12[3].getModification()->getUniModRecordId(), 40)

  AASequence seq13 = AASequence::fromString("PEPY[243.02]TIDEK");
  TEST_EQUAL(seq13.isModified(), true);
  TEST_STRING_EQUAL(seq13[3].getModificationName(), "Sulfo");
  TEST_EQUAL(seq13[3].getModification()->getUniModRecordId(), 40)

  AASequence seq14 = AASequence::fromString("PEPTC[159.0354]IDE");
  TEST_EQUAL(seq14.isModified(), true);
  TEST_STRING_EQUAL(seq14[4].getModificationName(), "Delta:H(4)C(3)O(1)");
  TEST_EQUAL(seq14[4].getModification()->getUniModRecordId(), 206)
  }


  /// Test delta masses

  // Test a few modifications with the "correct" accurate mass
  {
  AASequence seq11 = AASequence::fromString("PEPM[+15.994915]TIDEK"); // UniMod oxMet is 15.994915
  TEST_EQUAL(seq11.isModified(), true);
  TEST_STRING_EQUAL(seq11[3].getModificationName(), "Oxidation");

  AASequence seq12 = AASequence::fromString("PEPT[+79.96633]TIDEK");
  TEST_EQUAL(seq12.isModified(), true);
  TEST_STRING_EQUAL(seq12[3].getModificationName(), "Phospho");

  AASequence seq13 = AASequence::fromString("PEPY[+79.966331]TIDEK");
  TEST_EQUAL(seq13.isModified(), true);
  TEST_STRING_EQUAL(seq13[3].getModificationName(), "Phospho");

  AASequence seq14 = AASequence::fromString("PEPC[+57.02]TIDE");
  TEST_EQUAL(seq14.isModified(), true);
  TEST_STRING_EQUAL(seq14[3].getModificationName(), "Carbamidomethyl");
  }

  // Test a few modifications with the accurate mass slightly off to match some other modification
  {
  // this does not work any more since there is no difference in the oxygen atom
  // AASequence seq11("PEPM[+15.994909]TIDEK"); // PSI-MOD oxMet is 15.994909
  // TEST_EQUAL(seq11.isModified(),true);
  // TEST_STRING_EQUAL(seq11[3].getModification(), "MOD:00719")

  AASequence seq12 = AASequence::fromString("PEPT[+79.957]TIDEK");
  TEST_EQUAL(seq12.isModified(), true);
  TEST_STRING_EQUAL(seq12[3].getModificationName(), "Sulfo")

  AASequence seqUnk = AASequence::fromString("PEPTTIDEK[+79957.0]");
  TEST_EQUAL(seqUnk.isModified(), true);
  TEST_STRING_EQUAL(seqUnk[8].getModificationName(), "");  //this is how "user-defined" mods are defined
  TEST_EQUAL(seqUnk[8].getModification()->isUserDefined(), true);
  TEST_STRING_EQUAL(seqUnk[8].getModification()->getFullName(), "[+79957.0]");
  TEST_STRING_EQUAL(seqUnk[8].getModification()->getFullId(), "K[+79957.0]");

  AASequence seq13 = AASequence::fromString("PEPY[+79.9568]TIDEK");
  TEST_EQUAL(seq13.isModified(), true);
  TEST_STRING_EQUAL(seq13[3].getModificationName(), "Sulfo")

  AASequence seq14 = AASequence::fromString("PEPTC[+56.026215]IDE");
  TEST_EQUAL(seq14.isModified(), true);
  TEST_STRING_EQUAL(seq14[4].getModificationName(), "Delta:H(4)C(3)O(1)");
  }

}
END_SECTION

START_SECTION([EXTRA] Peptide equivalence)
{

  // Test float mass tag leading to internal Acetylation
  TEST_EQUAL(AASequence::fromString("PEPTC(Acetyl)IDE"), AASequence::fromString("PEPTC[+42.011]IDE"))

  // Test mass tag leading to a "Dimethyl:2H(4)13C(2)" at the N-term (pepXML format)
  TEST_EQUAL(AASequence::fromString("(Dimethyl:2H(4)13C(2))TGSESSQTGTSTTSSR"), AASequence::fromString("n[+34]TGSESSQTGTSTTSSR"))

  // Test absolute mass (34 + 1H) leading to a "Dimethyl:2H(4)13C(2)" at the N-term (pepXML format)
  TEST_EQUAL(AASequence::fromString("(Dimethyl:2H(4)13C(2))TGSESSQTGTSTTSSR"), AASequence::fromString("n[35]TGSESSQTGTSTTSSR"))

  // Test absolute integer mass at the N-term, internal residue and C-terminus (mixing pepXML bracket format and OpenMS round brackets)
  TEST_EQUAL(AASequence::fromString("n(Acetyl)PEPC(Carbamidomethyl)PEPM(Oxidation)PEPRc(Amidated)"), AASequence::fromString("n[43]PEPC(Carbamidomethyl)PEPM[147]PEPRc[16]"));

  // Test float mass tag leading to N-terminal Acetylation
  TEST_EQUAL(AASequence::fromString("(Acetyl)PEPTCIDE"), AASequence::fromString("[+42.011]PEPTCIDE"))

  // Test integer mass tag leading to N-terminal Acetylation
  TEST_EQUAL(AASequence::fromString("(Acetyl)PEPTCIDE"), AASequence::fromString("[+42]PEPTCIDE"))

  // Test Carbamidomethyl
  TEST_EQUAL(AASequence::fromString("PEPTC(UniMod:4)IDE"), AASequence::fromString("PEPTC(Carbamidomethyl)IDE"))
  TEST_EQUAL(AASequence::fromString("PEPTC(UniMod:4)IDE"), AASequence::fromString("PEPTC(Iodoacetamide derivative)IDE"))
  TEST_EQUAL(AASequence::fromString("PEPTC(UniMod:4)IDE"), AASequence::fromString("PEPTC[160.0306]IDE")) // 103.00919 + 57.02
  TEST_EQUAL(AASequence::fromString("PEPTC(UniMod:4)IDE"), AASequence::fromString("PEPTC[+57.02]IDE"))
  TEST_EQUAL(AASequence::fromString("PEPTC(UniMod:4)IDE"), AASequence::fromString("PEPTC[160]IDE")) // 103.00919 + 57.02
  TEST_EQUAL(AASequence::fromString("PEPTC(UniMod:4)IDE"), AASequence::fromString("PEPTC[+57]IDE"))

  // Test Oxidation
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString("DFPIAM[+16]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString("DFPIAM[147]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString("DFPIAM[+15.99]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString("DFPIAM[147.0354]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString("DFPIAM(Oxidation)GER"))

  // Test Oxidation
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[+16]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[147]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[+15.99]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[147.0354]GER"))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM(Oxidation)GER"))

  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[+16]GER."))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[147]GER."))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[+15.99]GER."))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM[147.0354]GER."))
  TEST_EQUAL(AASequence::fromString("DFPIAM(UniMod:35)GER"), AASequence::fromString(".DFPIAM(Oxidation)GER."))

  // Test Phosphorylation
  TEST_EQUAL(AASequence::fromString("PEPT(UniMod:21)TIDEK"), AASequence::fromString("PEPT(Phospho)TIDEK"))
  TEST_EQUAL(AASequence::fromString("PEPT(UniMod:21)TIDEK"), AASequence::fromString("PEPT[181]TIDEK"))
  TEST_EQUAL(AASequence::fromString("PEPT(UniMod:21)TIDEK"), AASequence::fromString("PEPT[+80]TIDEK"))

  TEST_EQUAL(AASequence::fromString("PEPY(UniMod:21)TIDEK"), AASequence::fromString("PEPY(Phospho)TIDEK"))
  TEST_EQUAL(AASequence::fromString("PEPY(UniMod:21)TIDEK"), AASequence::fromString("PEPY[243]TIDEK"))
  TEST_EQUAL(AASequence::fromString("PEPY(UniMod:21)TIDEK"), AASequence::fromString("PEPY[+80]TIDEK"))

  TEST_EQUAL(AASequence::fromString("PEPS(UniMod:21)TIDEK"), AASequence::fromString("PEPS(Phospho)TIDEK"))
  TEST_EQUAL(AASequence::fromString("PEPS(UniMod:21)TIDEK"), AASequence::fromString("PEPS[167]TIDEK"))
  TEST_EQUAL(AASequence::fromString("PEPS(UniMod:21)TIDEK"), AASequence::fromString("PEPS[+80]TIDEK"))

  // Test N-terminal modification
  TEST_EQUAL(AASequence::fromString("C[143]PEPTIDEK"), AASequence::fromString("(UniMod:26)CPEPTIDEK"))
  TEST_EQUAL(AASequence::fromString("C[+40]PEPTIDEK"), AASequence::fromString("(UniMod:26)CPEPTIDEK"))
  TEST_EQUAL(AASequence::fromString("Q[111]PEPTIDEK"), AASequence::fromString("(UniMod:28)QPEPTIDEK"))
  TEST_EQUAL(AASequence::fromString("Q[-17]PEPTIDEK"), AASequence::fromString("(UniMod:28)QPEPTIDEK"))
  TEST_EQUAL(AASequence::fromString("Q[-17.0265]PEPTIDEK"), AASequence::fromString("(UniMod:28)QPEPTIDEK"))
  TEST_EQUAL(AASequence::fromString("C[+39.994915]PEPTIDEK"), AASequence::fromString("(UniMod:26)CPEPTIDEK"))

  // Test C-terminal modification
  TEST_EQUAL(AASequence::fromString("PEPTIDEM[-29.992806]"), AASequence::fromString("PEPTIDEM(UniMod:610)"));
  TEST_EQUAL(AASequence::fromString("PEPTIDEM[-30]"), AASequence::fromString("PEPTIDEM(UniMod:610)"));
  TEST_EQUAL(AASequence::fromString("PEPTIDEM[101]"), AASequence::fromString("PEPTIDEM(UniMod:610)"));

  // UniMod entries with a terminal site at position "Anywhere" are terminal modifications (the C-terminal site of
  // 'Methyl:2H(3)' used to be read as a modification of any residue, so this threw):
  TEST_STRING_EQUAL(AASequence::fromString("PEPTIDE.(Methyl:2H(3))").getCTerminalModificationName(), "Methyl:2H(3)")
  // the legacy custom name 'Methyl:2H(2)13C' still parses, e.g. in files written with it:
  TEST_STRING_EQUAL(AASequence::fromString(".(Methyl:2H(2)13C)PAGGDRRR").getNTerminalModificationName(), "Methyl:2H(2)13C")
  TEST_STRING_EQUAL(AASequence::fromString("PEPTIDEK(Methyl:2H(2)13C)")[7].getModificationName(), "Methyl:2H(2)13C")
  TEST_STRING_EQUAL(AASequence::fromString("PEPD(Methyl:2H(2)13C)IDE")[3].getModificationName(), "Methyl:2H(2)13C")

  //
  // TEST_EQUAL(AASequence::fromString("[143]CPEPTIDEK"), AASequence::fromString("(UniMod:26)CPEPTIDEK"))
  // TEST_EQUAL(AASequence::fromString("n[143]CPEPTIDEK"), AASequence::fromString("(UniMod:26)CPEPTIDEK"))

  // Test loss
  TEST_EQUAL(AASequence::fromString("PEPTIDEM(UniMod:10)"), AASequence::fromString("PEPTIDEM(Met->Hse)"))

  TEST_EQUAL(AASequence::fromString("PEPTM(Met->Thr)IDE"), AASequence::fromString("PEPTM[-30]IDE"))
  TEST_EQUAL(AASequence::fromString("PEPTM(Met->Thr)IDE"), AASequence::fromString("PEPTM[101]IDE"))
}
END_SECTION

START_SECTION([EXTRA] Tag in peptides)
{
  std::string I_weight =StringUtils::toStr(ResidueDB::getInstance()->getResidue("I")->getMonoWeight(Residue::Internal));
  AASequence aa1 = AASequence::fromString("DFPIANGER");
  AASequence aa2 = AASequence::fromString("DPFX[" + I_weight + "]ANGER");
  AASequence aa3 = AASequence::fromString("X[" + I_weight + "]DFPANGER");
  AASequence aa4 = AASequence::fromString("DFPANGERX[" + I_weight + "]");
  TEST_REAL_SIMILAR(aa1.getMonoWeight(), 1017.487958568)
  TEST_EQUAL(aa2.isModified(), true)
  TEST_EQUAL(aa3.hasNTerminalModification(), false)
  TEST_EQUAL(aa4.hasCTerminalModification(), false)
  TEST_REAL_SIMILAR(aa2.getMonoWeight(), 1017.487958568)
  TEST_REAL_SIMILAR(aa3.getMonoWeight(), 1017.487958568)
  TEST_REAL_SIMILAR(aa4.getMonoWeight(), 1017.487958568)
}
END_SECTION

START_SECTION([EXTRA] testing terminal modifications)
{
  AASequence aaNoMod = AASequence::fromString(".DFPIANGER.");
  AASequence aaNtermMod = AASequence::fromString(".(Dimethyl)DFPIANGER");
  AASequence aaCtermMod = AASequence::fromString("DFPIANGER.(Label:18O(2))");
  TEST_EQUAL(aaNoMod.isModified(), false)
  TEST_EQUAL(aaNtermMod.isModified(), true)
  TEST_EQUAL(aaCtermMod.isModified(), true)
  TEST_EQUAL(aaNoMod.getNTerminalModificationName(), "")
  TEST_EQUAL(aaNtermMod.getNTerminalModificationName(), "Dimethyl")
  TEST_EQUAL(aaCtermMod.getNTerminalModificationName(), "")
  TEST_EQUAL(aaNoMod.getCTerminalModificationName(), "")
  TEST_EQUAL(aaNtermMod.getCTerminalModificationName(), "")
  TEST_EQUAL(aaCtermMod.getCTerminalModificationName(), "Label:18O(2)")

  // Carbamylation
  vector<std::string> fixed_mods;
  TEST_STRING_EQUAL(aaNoMod.toBracketString(true, false, fixed_mods), "DFPIANGER");
  TEST_STRING_EQUAL(aaNoMod.toBracketString(false, false, fixed_mods), "DFPIANGER");
  TEST_STRING_EQUAL(aaNtermMod.toBracketString(true, false, fixed_mods), "n[29]DFPIANGER");
  TEST_STRING_SIMILAR(aaNtermMod.toBracketString(false, false, fixed_mods), "n[29.0391250319]DFPIANGER");
  TEST_STRING_EQUAL(aaCtermMod.toBracketString(true, false, fixed_mods), "DFPIANGERc[21]");
  TEST_STRING_SIMILAR(aaCtermMod.toBracketString(false, false, fixed_mods), "DFPIANGERc[21.0112310319]");

  TEST_STRING_EQUAL(aaNoMod.toUniModString(), "DFPIANGER");
  TEST_STRING_EQUAL(aaNtermMod.toUniModString(), ".(UniMod:36)DFPIANGER");
  TEST_STRING_EQUAL(aaCtermMod.toUniModString(), "DFPIANGER.(UniMod:193)");

  // Test equivalence
  TEST_EQUAL(AASequence::fromString(".(UniMod:36)DFPIANGER"), AASequence::fromString(".(UniMod:36)DFPIANGER."))
  TEST_EQUAL(AASequence::fromString(".(UniMod:36)DFPIANGER"), AASequence::fromString(".(Dimethyl)DFPIANGER."))
  TEST_EQUAL(AASequence::fromString(".(UniMod:36)DFPIANGER"), AASequence::fromString("n[29]DFPIANGER"))
  TEST_EQUAL(AASequence::fromString(".(UniMod:36)DFPIANGER"), AASequence::fromString("n[29.0391250319]DFPIANGER"))
  TEST_EQUAL(AASequence::fromString(".(UniMod:36)DFPIANGER"), AASequence::fromString(".[29]DFPIANGER."))
  TEST_EQUAL(AASequence::fromString(".(UniMod:36)DFPIANGER"), AASequence::fromString(".[29.0391250319]DFPIANGER."))

  TEST_EQUAL(AASequence::fromString("DFPIANGER.(UniMod:193)"), AASequence::fromString(".DFPIANGER.(UniMod:193)"))
  TEST_EQUAL(AASequence::fromString("DFPIANGER.(UniMod:193)"), AASequence::fromString(".DFPIANGER.(Label:18O(2))"))
  TEST_EQUAL(AASequence::fromString("DFPIANGER.(UniMod:193)"), AASequence::fromString(".DFPIANGERc[21]"))
  TEST_EQUAL(AASequence::fromString("DFPIANGER.(UniMod:193)"), AASequence::fromString(".DFPIANGERc[21.0112310319]"))
  TEST_EQUAL(AASequence::fromString("DFPIANGER.(UniMod:193)"), AASequence::fromString(".DFPIANGER.[21]"))
  TEST_EQUAL(AASequence::fromString("DFPIANGER.(UniMod:193)"), AASequence::fromString(".DFPIANGER.[21.0112310319]"))

  // Test "forbidden combinations" on the N/C terminal end

  // UniMod 10 can only occur on C-terminal peptide on an M
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("DFPIANGER.(UniMod:10)")) // not just any C-term is allowed
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("DFPIANGEM(UniMod:10)R.")) // not just any M is allowed
  TEST_EQUAL( AASequence::fromString(".DFPIANGEM.(UniMod:10)"), AASequence::fromString(".DFPIANGEM.(UniMod:10)") )
  TEST_EQUAL( AASequence::fromString(".DFPIANGEM(UniMod:10)"), AASequence::fromString(".DFPIANGEM.(UniMod:10)") )
  TEST_EQUAL( AASequence::fromString(".DFPIANGEM.c[-30]"), AASequence::fromString(".DFPIANGEM.(UniMod:10)") )
  TEST_EQUAL( AASequence::fromString(".DFPIANGEM.c[-29.99]"), AASequence::fromString(".DFPIANGEM.(UniMod:10)") )

  // TO FIX: this is an ambiguous case, toBracketString produces the "absolute"
  // mass of the n terminal "AA" but its mass is negative, therefore when
  // parsing it would be interpreted as a delta mass and its off by one!
  TEST_EQUAL( AASequence::fromString(".DFPIANGEM(UniMod:10)").toBracketString(true), "DFPIANGEMc[-13]") // absolute
  TEST_STRING_SIMILAR( AASequence::fromString(".DFPIANGEM(UniMod:10)").toBracketString(false), "DFPIANGEMc[-12.9900659681]") // absolute
  TEST_EQUAL( AASequence::fromString(".DFPIANGEM(UniMod:10)").toBracketString(true, true), "DFPIANGEMc[-30]") // relative

  // UniMod 385 can only occur on N-terminal peptide on an C
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("(UniMod:385).DFPIANGER.")) // not just any N-term is allowed
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("(UniMod:385)DFPIANGER.")) // not just any N-term is allowed
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString(".DC(UniMod:385)CFPIANGER.")) // not just any C is allowed
  TEST_EQUAL(AASequence::fromString(".DN(UniMod:385)CFPIANGER."), AASequence::fromString(".DN(UniMod:385)CFPIANGER.")) // any N is allowed
  TEST_EQUAL(AASequence::fromString("(UniMod:385).CFPIANGER."), AASequence::fromString("(UniMod:385).CFPIANGER."))
  TEST_EQUAL(AASequence::fromString("(UniMod:385)CFPIANGER."), AASequence::fromString("(UniMod:385).CFPIANGER."))
  TEST_EQUAL(AASequence::fromString("n[-17].CFPIANGER."), AASequence::fromString("(UniMod:385).CFPIANGER."))
  TEST_EQUAL(AASequence::fromString("n[-17.026].CFPIANGER."), AASequence::fromString("(UniMod:385).CFPIANGER."))

  // TO FIX: this is an ambiguous case, toBracketString produces the "absolute"
  // mass of the n terminal "AA" but its mass is negative, therefore when
  // parsing it would be interpreted as a delta mass and its off by one!
  TEST_EQUAL(AASequence::fromString("(UniMod:385)CFPIANGER.").toBracketString(true), "n[-16]CFPIANGER") // absolute
  TEST_EQUAL(AASequence::fromString("(UniMod:385)CFPIANGER.").toBracketString(true, true), "n[-17]CFPIANGER") // relative

  // UniMod 26 can only occur on N-terminal peptide on an C
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("(UniMod:26).DFPIANGER.")) // not just any N-term is allowed
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString("(UniMod:26)DFPIANGER.")) // not just any N-term is allowed
  TEST_EXCEPTION(Exception::InvalidValue, AASequence::fromString(".DC(UniMod:1419)CFPIANGER.")) // not just any C is allowed
  TEST_EQUAL(AASequence::fromString("(UniMod:26).CFPIANGER."), AASequence::fromString("(UniMod:26).CFPIANGER."))
  TEST_EQUAL(AASequence::fromString("(UniMod:26)CFPIANGER."), AASequence::fromString("(UniMod:26).CFPIANGER."))

  // This case is non-ambiguous since we have absolute mass (41.0027400319) and relative mass (+39.994915)
  TEST_EQUAL(AASequence::fromString("n[41].CFPIANGER."), AASequence::fromString("(UniMod:26).CFPIANGER."))
  TEST_EQUAL(AASequence::fromString("n[41.0027400319].CFPIANGER."), AASequence::fromString("(UniMod:26).CFPIANGER."))
  TEST_EQUAL(AASequence::fromString("n[+39.994915].CFPIANGER."), AASequence::fromString("(UniMod:26).CFPIANGER."))

  TEST_EQUAL(AASequence::fromString("(UniMod:1009)CFPIANGER.").toBracketString(true), "n[13]CFPIANGER") // absolute
  TEST_EQUAL(AASequence::fromString("(UniMod:1009)CFPIANGER.").toBracketString(true, true), "n[+12]CFPIANGER") // relative

  // The example given in the documentation
  AASequence test = AASequence::fromString(".[43]PEPC(UniMod:4)PEPM[147]PEPR.[16]");
  TEST_EQUAL(test.toString(), ".(Acetyl)PEPC(Carbamidomethyl)PEPM(Oxidation)PEPR.(Amidated)")
  TEST_EQUAL(test.toUniModString(), ".(UniMod:1)PEPC(UniMod:4)PEPM(UniMod:35)PEPR.(UniMod:2)")
  TEST_EQUAL(test.toBracketString(), "n[43]PEPC[160]PEPM[147]PEPRc[16]")
  TEST_STRING_SIMILAR(test.toBracketString(false, false), "n[43.0183900319]PEPC[160.0306489852]PEPM[147.0354000171]PEPRc[16.0187240319]")
  TEST_EQUAL(test.toBracketString(true, false), "n[43]PEPC[160]PEPM[147]PEPRc[16]")
  TEST_STRING_SIMILAR(test.toBracketString(false, true), "n[+42.010565]PEPC[+57.021464]PEPM[+15.994915]PEPRc[-0.984016]")
  TEST_EQUAL(test.toBracketString(true, true), "n[+42]PEPC[+57]PEPM[+16]PEPRc[-1]")

  AASequence aa_original = AASequence::fromString("DFPANGER");
  TEST_REAL_SIMILAR(aa_original.getMonoWeight(), 904.4038997864)

  AASequence test_seq = AASequence::fromString("DFPANGERX[113.0840643509]");
  TEST_EQUAL(test_seq.size(), 9)
  TEST_STRING_SIMILAR(test_seq.toString(), "DFPANGERX[113.0840643509]")
  TEST_STRING_SIMILAR(test_seq.toUniModString(), "DFPANGERX[113.0840643509]")
  TEST_EQUAL(test_seq.toBracketString(true, false), "DFPANGERX[113]")
  TEST_EQUAL(test_seq.toBracketString(true, true), "DFPANGERX[113]") // difference of 18 (H2O)
  TEST_STRING_SIMILAR(test_seq.toBracketString(false, false), "DFPANGERX[113.0840643509]")
  TEST_EQUAL(test_seq.toUnmodifiedString(), "DFPANGERX")
  TEST_EQUAL(test_seq.hasNTerminalModification(), false)
  TEST_EQUAL(test_seq.hasCTerminalModification(), false)
  TEST_REAL_SIMILAR(test_seq.getMonoWeight(), aa_original.getMonoWeight() + 113.0840643509)
}
END_SECTION

START_SECTION([EXTRA] testing uniqueness of modifications)
{

    // Ensuring that we are not mixing and matching modifications
    {
      auto tmp1 = AASequence::fromString("PEPTN[1300.230654]IDE");
      auto tmp2 = AASequence::fromString("PEPTX[1300.230654]IDE");

      AASequence tmp3 = AASequence::fromString("PEPTN[+1318.2412190638]IDE");
      AASequence tmp4 = AASequence::fromString("PEPTN[+1186.1877258086]IDE");
      // TEST_REAL_SIMILAR(tmp3.getMonoWeight(), tmp4.getMonoWeight() ) // this *needs* to fail!!!
      TEST_REAL_SIMILAR( fabs(tmp3.getMonoWeight() - tmp4.getMonoWeight()), 132.0534932552 ) // this *needs* to be different!
      TEST_REAL_SIMILAR( fabs(tmp3.getMonoWeight() - tmp1.getMonoWeight()), 132.0534932552 ) // this *needs* to be different!
    }

}
END_SECTION

START_SECTION([EXTRA] testing new type of modification with brackets in their name)
{
  AASequence tmp1 = AASequence::fromString("PEPTK(Xlink:DSS[156])IDE");
  AASequence tmp2 = AASequence::fromString("PEPTK(Xlink:DSS[155])IDE");

  TEST_EQUAL(tmp1[4].getModification()->getDiffMonoMass(), 156.078644)
  TEST_EQUAL(tmp1.toString(), "PEPTK(Xlink:DSS[156])IDE")
  TEST_EQUAL(tmp2[4].getModification()->getDiffMonoMass(), 155.094629)
  TEST_EQUAL(tmp2.toString(), "PEPTK(Xlink:DSS[155])IDE")
}
END_SECTION

START_SECTION([EXTRA] multithreaded example)
{
  OPENMS_LOG_WARN.remove(std::cout);
  // All measurements are best of three (wall time, Linux, 8 threads)
  //
  // Serial execution of code:
  // 5e4 iterations -> 5.42 seconds
  //
  // Parallel execution of code:
  // original code:
  // 5e4 iterations -> 4.01 seconds with boost::shared_mutex
  // 5e4 iterations -> 8.05 seconds with std::mutex
  //
  // refactored code that throws exception outside block:
  // 5e4 iterations -> 8.55 seconds with omp critical
  // 5e4 iterations -> 8.59 seconds with std::mutex
  // 5e4 iterations -> 3.94 seconds with boost::shared_mutex
  int nr_iterations(1000);
  int test = 0;
#pragma omp parallel for reduction (+: test)
  for (int k = 1; k < nr_iterations + 1; k++)
  {
    auto aa = AASequence::fromString("TEST[" +  StringUtils::toStr(0.14*k) + "]PEPTIDE");
    test += aa.size();
  }
  TEST_EQUAL(test, nr_iterations*11)
}
END_SECTION

START_SECTION(([EXTRA] std::hash<AASequence>))
{
  // Test that equal sequences have equal hashes
  AASequence seq1 = AASequence::fromString("PEPTIDE");
  AASequence seq2 = AASequence::fromString("PEPTIDE");

  std::hash<AASequence> hasher;
  TEST_EQUAL(hasher(seq1), hasher(seq2))

  // Test that different sequences have different hashes
  AASequence seq3 = AASequence::fromString("PEPTIDER");
  TEST_NOT_EQUAL(hasher(seq1), hasher(seq3))

  // Test sequences with modifications
  AASequence seq4 = AASequence::fromString("PEPTM(Oxidation)IDE");
  AASequence seq5 = AASequence::fromString("PEPTM(Oxidation)IDE");
  AASequence seq6 = AASequence::fromString("PEPTMIDE");  // Same sequence, no modification
  TEST_EQUAL(hasher(seq4), hasher(seq5))
  TEST_NOT_EQUAL(hasher(seq4), hasher(seq6))  // Modification matters

  // Test terminal modifications
  AASequence seq7 = AASequence::fromString(".(Acetyl)PEPTIDE");
  AASequence seq8 = AASequence::fromString(".(Acetyl)PEPTIDE");
  AASequence seq9 = AASequence::fromString("PEPTIDE");  // No N-term mod
  TEST_EQUAL(hasher(seq7), hasher(seq8))
  TEST_NOT_EQUAL(hasher(seq7), hasher(seq9))  // N-term mod matters

  AASequence seq10 = AASequence::fromString("PEPTIDE.(Amidated)");
  AASequence seq11 = AASequence::fromString("PEPTIDE");  // No C-term mod
  TEST_NOT_EQUAL(hasher(seq10), hasher(seq11))  // C-term mod matters

  // Test empty sequence
  AASequence seq_empty1;
  AASequence seq_empty2;
  TEST_EQUAL(hasher(seq_empty1), hasher(seq_empty2))

  // Test that sequences work in unordered_set
  std::unordered_set<AASequence> seq_set;
  seq_set.insert(seq1);
  seq_set.insert(seq2);  // Duplicate, should not increase size
  seq_set.insert(seq3);  // Different sequence
  seq_set.insert(seq4);  // With modification
  TEST_EQUAL(seq_set.size(), 3)
  TEST_EQUAL(seq_set.count(seq1), 1)
  TEST_EQUAL(seq_set.count(AASequence::fromString("PEPTIDE")), 1)
  TEST_EQUAL(seq_set.count(seq3), 1)
  TEST_EQUAL(seq_set.count(seq4), 1)
}
END_SECTION

START_SECTION(static AASequence fromResidues(std::vector<const Residue*>&& residues))
{
  // the sequence of fromString() for plain residue letters
  const ResidueDB* rdb = ResidueDB::getInstance();
  for (const std::string s : {"PEPTIDEK", "ACDEFGHIKLMNPQRSTVWY", "XU", "G"})
  {
    std::vector<const Residue*> residues;
    for (const char c : s) residues.push_back(rdb->getResidue(c));
    const AASequence seq = AASequence::fromResidues(std::move(residues));
    TEST_EQUAL(seq == AASequence::fromString(s), true)
    TEST_EQUAL(seq.toString(), AASequence::fromString(s).toString())
    TEST_EQUAL(seq.hasNTerminalModification() || seq.hasCTerminalModification(), false)
  }
  TEST_EQUAL(AASequence::fromResidues({}).empty(), true)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION((Satellite ion absolute formulas and unsupported cleavage residues))
{
  struct SatelliteCase
  {
    const char* sequence;
    Residue::ResidueType type;
    const char* formula;
    double mz;
  };
  const vector<SatelliteCase> cases = {
    {"AL", Residue::DIon, "C5H10N2O", 115.086589785771},
    {"LA", Residue::VIon, "C5H8N2O3", 145.060769721971},
    {"CAK", Residue::WIon, "C12H21N3O4", 272.160484136671}
  };
  TOLERANCE_ABSOLUTE(0.000001)
  for (const auto& c : cases)
  {
    const AASequence seq = AASequence::fromString(c.sequence);
    for (Int charge : {0, 1, 2, 3})
    {
      EmpiricalFormula expected(c.formula);
      expected.setCharge(charge);
      TEST_EQUAL(seq.getFormula(c.type, charge), expected)
      TEST_REAL_SIMILAR(seq.getMonoWeight(c.type, charge), expected.getMonoWeight())
      TEST_REAL_SIMILAR(seq.getAverageWeight(c.type, charge), expected.getAverageWeight())
      if (charge > 0)
      {
        TEST_REAL_SIMILAR(seq.getMZ(charge, c.type), (c.mz + (charge - 1) * Constants::PROTON_MASS_U) / charge)
      }
    }
  }
  for (const auto type : {Residue::DIon, Residue::VIon, Residue::WIon})
  {
    for (const auto* residue : {"G", "M(Oxidation)"})
    {
      const AASequence seq = AASequence::fromString(type == Residue::DIon ? std::string("A") + residue : std::string(residue) + "A");
      TEST_EXCEPTION(Exception::InvalidValue, seq.getFormula(type))
      TEST_EXCEPTION(Exception::InvalidValue, seq.getMonoWeight(type))
      TEST_EXCEPTION(Exception::InvalidValue, seq.getAverageWeight(type))
      TEST_EXCEPTION(Exception::InvalidValue, seq.getMZ(2, type))
    }
  }
  for (const auto type : {Residue::DIon, Residue::WIon})
  {
    for (const auto* residue : {"A", "P"})
    {
      const AASequence seq = AASequence::fromString(type == Residue::DIon ? std::string("L") + residue : std::string(residue) + "L");
      TEST_EXCEPTION(Exception::InvalidValue, seq.getFormula(type))
      TEST_EXCEPTION(Exception::InvalidValue, seq.getMonoWeight(type))
      TEST_EXCEPTION(Exception::InvalidValue, seq.getAverageWeight(type))
    }
  }
  // A terminal modification has its own pointer. The terminal residue itself
  // still looks unmodified, even when its side chain has cyclized or changed.
  for (const auto* peptide : {".(Glu->pyro-Glu)ELK", ".(Gln->pyro-Glu)QLK"})
  {
    const auto pyro = AASequence::fromString(peptide);
    const auto first = pyro.getPrefix(1);
    TEST_EXCEPTION(Exception::InvalidValue, first.getFormula(Residue::DIon))
    TEST_EXCEPTION(Exception::InvalidValue, first.getMZ(1, Residue::DIon))
    TEST_REAL_SIMILAR(pyro.getPrefix(2).getMZ(1, Residue::DIon), 155.081505)
  }
  const auto hse = AASequence::fromString("ALM.(UniMod:10)");
  for (const auto type : {Residue::VIon, Residue::WIon})
  {
    const auto last = hse.getSuffix(1);
    TEST_EXCEPTION(Exception::InvalidValue, last.getFormula(type))
    TEST_EXCEPTION(Exception::InvalidValue, last.getMonoWeight(type))
    TEST_EXCEPTION(Exception::InvalidValue, last.getAverageWeight(type))
    TEST_REAL_SIMILAR(hse.getSuffix(2).getMonoWeight(type), hse.getSuffix(2).getFormula(type).getMonoWeight())
  }
  // Modifications away from the cleavage residue remain supported.
  const auto oxidized = AASequence::fromString("M(Oxidation)L");
  TEST_REAL_SIMILAR(oxidized.getMonoWeight(Residue::DIon), oxidized.getFormula(Residue::DIon).getMonoWeight())
  const auto acetylated = AASequence::fromString("(Acetyl)AL");
  TEST_REAL_SIMILAR(acetylated.getMonoWeight(Residue::DIon) - AASequence::fromString("AL").getMonoWeight(Residue::DIon), EmpiricalFormula("C2H2O").getMonoWeight())
  const auto amidated = AASequence::fromString("LA.(Amidated)");
  for (const auto type : {Residue::VIon, Residue::WIon})
  {
    TEST_REAL_SIMILAR(amidated.getMonoWeight(type), amidated.getFormula(type).getMonoWeight())
    TEST_REAL_SIMILAR(amidated.getMonoWeight(type) - AASequence::fromString("LA").getMonoWeight(type), EmpiricalFormula("HNO-1").getMonoWeight())
  }
}
END_SECTION

END_TEST
