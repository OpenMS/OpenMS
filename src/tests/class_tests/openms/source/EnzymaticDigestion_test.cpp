// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Chris Bielow, Jeremi Maciejewski $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <string_view>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/DigestionEnzymeProtein.h>
#include <random>
#include <set>
#include <vector>
using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(EnzymaticDigestion, "$Id$")

/////////////////////////////////////////////////////////////
EnzymaticDigestion* ed_ptr = nullptr;
EnzymaticDigestion* ed_null = nullptr;

START_SECTION((EnzymaticDigestion()))
    ed_ptr = new EnzymaticDigestion;
    TEST_NOT_EQUAL(ed_ptr, ed_null)
END_SECTION

START_SECTION([EXTRA] virtual ~EnzymaticDigestion())
  delete ed_ptr;
  NOT_TESTABLE
END_SECTION

START_SECTION(([EXTRA] EnzymaticDigestion(const EnzymaticDigestion& rhs)))
    EnzymaticDigestion ed;
    ed.setMissedCleavages(1234);
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("no cleavage"));
    ed.setSpecificity(EnzymaticDigestion::SPEC_SEMI);

    EnzymaticDigestion ed2(ed);

    TEST_EQUAL(ed.getMissedCleavages(), ed2.getMissedCleavages());
    TEST_EQUAL(ed.getEnzymeName(), ed2.getEnzymeName());
    TEST_EQUAL(ed.getSpecificity(), ed2.getSpecificity());
END_SECTION

START_SECTION(([EXTRA] EnzymaticDigestion(const EnzymaticDigestion& rhs)))
    EnzymaticDigestion ed;
    ed.setMissedCleavages(1234);
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("no cleavage"));
    ed.setSpecificity(EnzymaticDigestion::SPEC_SEMI);

    EnzymaticDigestion ed2(ed);

    TEST_EQUAL(ed.getMissedCleavages(), ed2.getMissedCleavages());
    TEST_EQUAL(ed.getEnzymeName(), ed2.getEnzymeName());
    TEST_EQUAL(ed.getSpecificity(), ed2.getSpecificity());
END_SECTION

START_SECTION((Size getMissedCleavages() const))
    TEST_EQUAL(EnzymaticDigestion().getMissedCleavages(), 0)
END_SECTION

START_SECTION((std::string getEnzymeName() const))
    TEST_EQUAL(EnzymaticDigestion().getEnzymeName(), "Trypsin")
END_SECTION

START_SECTION((void setMissedCleavages(Size missed_cleavages)))
    EnzymaticDigestion ed;
    ed.setMissedCleavages(5);
    TEST_EQUAL(ed.getMissedCleavages(), 5)
END_SECTION

START_SECTION((void setEnzyme(const DigestionEnzyme* enzyme)))
    EnzymaticDigestion ed;
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin/P"));
    TEST_EQUAL(ed.getEnzymeName(), "Trypsin/P");
END_SECTION

START_SECTION((Specificity getSpecificity() const))
    EnzymaticDigestion ed;
    TEST_EQUAL(ed.getSpecificity(), EnzymaticDigestion::SPEC_FULL);
    ed.setSpecificity(EnzymaticDigestion::SPEC_NONE);
    TEST_EQUAL(ed.getSpecificity(), EnzymaticDigestion::SPEC_NONE);
    ed.setSpecificity(EnzymaticDigestion::SPEC_SEMI);
    TEST_EQUAL(ed.getSpecificity(), EnzymaticDigestion::SPEC_SEMI);
END_SECTION

START_SECTION((void setSpecificity(Specificity spec)))
    NOT_TESTABLE // tested above
END_SECTION

START_SECTION((static Specificity getSpecificityByName(const std::string& name)))
    TEST_EQUAL(EnzymaticDigestion::getSpecificityByName(EnzymaticDigestion::NamesOfSpecificity[2]), EnzymaticDigestion::SPEC_FULL);
    TEST_EQUAL(EnzymaticDigestion::getSpecificityByName(EnzymaticDigestion::NamesOfSpecificity[1]), EnzymaticDigestion::SPEC_SEMI);
    TEST_EQUAL(EnzymaticDigestion::getSpecificityByName(EnzymaticDigestion::NamesOfSpecificity[0]), EnzymaticDigestion::SPEC_NONE);
    TEST_EQUAL(EnzymaticDigestion::getSpecificityByName("DoesNotExist"), EnzymaticDigestion::SPEC_UNKNOWN);
END_SECTION

START_SECTION((Size digestUnmodified(const std::string_view sequence, std::vector<std::string_view>& output, Size min_length, Size max_length)))
{
    EnzymaticDigestion ed;
    vector<std::string_view> out;

    // end without cutting site
    std::string s = "ACDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 1)
    TEST_EQUAL(std::string(out[0]), s)

    // end with cutting site
    s = "ACDEK";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 1)
    TEST_EQUAL(std::string(out[0]), "ACDEK")

    s = "ACKDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 2)
    TEST_EQUAL(std::string(out[0]), "ACK")
    TEST_EQUAL(std::string(out[1]), "DE")

    s = "ACRDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 2)
    TEST_EQUAL(std::string(out[0]), "ACR")
    TEST_EQUAL(std::string(out[1]), "DE")

    s = "ACKPDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 1)
    TEST_EQUAL(std::string(out[0]), "ACKPDE")

    s = "ACRPDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 1)
    TEST_EQUAL(std::string(out[0]), "ACRPDE")

    s = "ARCRDRE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 4)
    TEST_EQUAL(std::string(out[0]), "AR")
    TEST_EQUAL(std::string(out[1]), "CR")
    TEST_EQUAL(std::string(out[2]), "DR")
    TEST_EQUAL(std::string(out[3]), "E")

    s = "RKR";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 3)
    TEST_EQUAL(std::string(out[0]), "R")
    TEST_EQUAL(std::string(out[1]), "K")
    TEST_EQUAL(std::string(out[2]), "R")

    ed.setMissedCleavages(1);

    s = "ACDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 1)
    TEST_EQUAL(std::string(out[0]), "ACDE")

    s = "ACRDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 3)
    TEST_EQUAL(std::string(out[0]), "ACR")
    TEST_EQUAL(std::string(out[1]), "DE")
    TEST_EQUAL(std::string(out[2]), "ACRDE")

    s = "ARCDRE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 5)
    TEST_EQUAL(std::string(out[0]), "AR")
    TEST_EQUAL(std::string(out[1]), "CDR")
    TEST_EQUAL(std::string(out[2]), "E")
    TEST_EQUAL(std::string(out[3]), "ARCDR")
    TEST_EQUAL(std::string(out[4]), "CDRE")

    s = "ARCDRER";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 5)
    TEST_EQUAL(std::string(out[0]), "AR")
    TEST_EQUAL(std::string(out[1]), "CDR")
    TEST_EQUAL(std::string(out[2]), "ER")
    TEST_EQUAL(std::string(out[3]), "ARCDR")
    TEST_EQUAL(std::string(out[4]), "CDRER")

    s = "RKR";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 5)
    TEST_EQUAL(std::string(out[0]), "R")
    TEST_EQUAL(std::string(out[1]), "K")
    TEST_EQUAL(std::string(out[2]), "R")
    TEST_EQUAL(std::string(out[3]), "RK")
    TEST_EQUAL(std::string(out[4]), "KR")

    s = "(ICPL:2H(4))ARCDRE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 5)
    TEST_EQUAL(std::string(out[0]), "(ICPL:2H(4))AR")
    TEST_EQUAL(std::string(out[1]), "CDR")
    TEST_EQUAL(std::string(out[2]), "E")
    TEST_EQUAL(std::string(out[3]), "(ICPL:2H(4))ARCDR")
    TEST_EQUAL(std::string(out[4]), "CDRE")

    s = "ARCDRE(Amidated)";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 5)
    TEST_EQUAL(std::string(out[0]), "AR")
    TEST_EQUAL(std::string(out[1]), "CDR")
    TEST_EQUAL(std::string(out[2]), "E(Amidated)")
    TEST_EQUAL(std::string(out[3]), "ARCDR")
    TEST_EQUAL(std::string(out[4]), "CDRE(Amidated)")

    ed.setMissedCleavages(2);
    s = "RKR";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 6)
    TEST_EQUAL(std::string(out[0]), "R")
    TEST_EQUAL(std::string(out[1]), "K")
    TEST_EQUAL(std::string(out[2]), "R")
    TEST_EQUAL(std::string(out[3]), "RK")
    TEST_EQUAL(std::string(out[4]), "KR")
    TEST_EQUAL(std::string(out[5]), "RKR")

    // min size
    ed.digestUnmodified(s, out, 2);
    TEST_EQUAL(out.size(), 3)
    TEST_EQUAL(std::string(out[0]), "RK")
    TEST_EQUAL(std::string(out[1]), "KR")
    TEST_EQUAL(std::string(out[2]), "RKR")

    ed.digestUnmodified(s, out, 3);
    TEST_EQUAL(out.size(), 1)
    TEST_EQUAL(std::string(out[0]), "RKR")

    // max size
    ed.digestUnmodified(s, out, 2,2);
    TEST_EQUAL(out.size(), 2)
    TEST_EQUAL(std::string(out[0]), "RK")
    TEST_EQUAL(std::string(out[1]), "KR")

    // ------------------------
    // Trypsin/P
    // ------------------------
    ed.setMissedCleavages(0);
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin/P"));
    s = "ACKPDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 2)
    TEST_EQUAL(std::string(out[0]), "ACK")
    TEST_EQUAL(std::string(out[1]), "PDE")

    s = "ACRPDE";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 2)
    TEST_EQUAL(std::string(out[0]), "ACR")
    TEST_EQUAL(std::string(out[1]), "PDE")

    // ------------------------
    // unspecific cleavage
    // ------------------------
    s = "ABCDEFGHIJ";
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("unspecific cleavage"));
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 11 * 10 / 2)

    // digest with min/max length
    ed.digestUnmodified(s, out, 5, 6);
    for (auto & a : out)
    {
      TEST_EQUAL(a.size() == 5 
      || a.size() == 6, true)    
    }

    s = "ABC";
    ed.digestUnmodified(s, out);
    TEST_EQUAL(out.size(), 4 * 3 / 2);
}
END_SECTION

START_SECTION([EXTRA] digestUnmodified honors SPEC_NONE / SPEC_SEMI (pair output))
{
  // SPEC_NONE: any enzyme + specificity=none should enumerate all substrings of length [min,max]
  // (canonical immunopeptidomics path: no enzyme constraint).
  EnzymaticDigestion ed_none;
  ed_none.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
  ed_none.setSpecificity(EnzymaticDigestion::SPEC_NONE);

  std::string s = "ABCDEFGHIJ"; // 10 aa, no internal K/R
  std::vector<std::pair<size_t, size_t>> out_pairs;

  // 8..10mers: 8mers=3, 9mers=2, 10mers=1 → 6 total
  ed_none.digestUnmodified(s, out_pairs, 8, 10);
  TEST_EQUAL(out_pairs.size(), 6)
  for (const auto& p : out_pairs)
  {
    TEST_EQUAL(p.second >= 8 && p.second <= 10, true);
  }

  // Sequence shorter than min_length: must not crash, must return zero peptides
  // (this used to underflow when sequence.size() < min_length).
  std::string short_s = "ACD";
  ed_none.digestUnmodified(short_s, out_pairs, 8, 12);
  TEST_EQUAL(out_pairs.size(), 0)

  // Empty sequence: defensive check.
  std::string empty_s;
  ed_none.digestUnmodified(empty_s, out_pairs, 1, 10);
  TEST_EQUAL(out_pairs.size(), 0)

  // SPEC_SEMI: in addition to fully-specific products, semi-specific (one terminus free) variants.
  EnzymaticDigestion ed_semi;
  ed_semi.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
  ed_semi.setSpecificity(EnzymaticDigestion::SPEC_SEMI);

  // "AKBCDEFG": Trypsin cuts after K (pos 2). Fully-specific products: "AK", "BCDEFG".
  // Semi-specific adds: every prefix of "BCDEFG" of length >= min, plus every suffix of "AK"
  // of length >= min, plus every prefix/suffix straddling the K cut, etc.
  std::string s2 = "AKBCDEFG"; // length 8, single cleavage after K (pos 2)
  ed_semi.digestUnmodified(s2, out_pairs, 1, 100);
  // We don't pin an exact count (semiSpecificDigestion_ enumeration is well-tested elsewhere),
  // but assert: (a) more peptides than fully-specific (which would yield 2), (b) the two
  // fully-specific products are still present.
  TEST_EQUAL(out_pairs.size() > 2, true)
  bool found_AK = false;
  bool found_BCDEFG = false;
  for (const auto& p : out_pairs)
  {
    if (p.first == 0 && p.second == 2) found_AK = true;
    if (p.first == 2 && p.second == 6) found_BCDEFG = true;
  }
  TEST_EQUAL(found_AK, true)
  TEST_EQUAL(found_BCDEFG, true)

  // SPEC_FULL (default) on the same input must NOT generate semi-specific variants —
  // protect against accidental behaviour change.
  EnzymaticDigestion ed_full;
  ed_full.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
  ed_full.setSpecificity(EnzymaticDigestion::SPEC_FULL); // default, but explicit
  ed_full.digestUnmodified(s2, out_pairs, 1, 100);
  TEST_EQUAL(out_pairs.size(), 2)
}
END_SECTION

START_SECTION([EXTRA] digestUnmodified on a fully empty sequence must not crash or throw (SPEC_FULL / SPEC_SEMI, pair and string_view output))
{
  // Regression test: an empty protein sequence (e.g. a malformed FASTA entry with a header but no
  // residues) combined with min_length == 0 must yield zero peptides, not undefined behaviour.
  // (min_length == 0 is a valid, user-settable value, e.g. FragmentIndex's 'peptide:min_size' only
  // enforces >= 0; it is also exactly the case the existing "sequence.size() < min_length" guard
  // does NOT catch, since 0 < 0 is false.)
  //
  // Two distinct bugs used to live in this corner (both only reachable via an *empty* sequence with
  // min_length == 0, since tokenize_() returns at least one position for any non-empty sequence, and
  // any min_length >= 1 is already caught by the pre-existing "too short" guard):
  //  1) digestAfterTokenize_()'s "no cleavage site" branch computed `sequence.size() - 1` as the
  //     *length* of the one reported span. For an empty sequence (size() == 0), that underflowed to
  //     SIZE_MAX. Real caller impact: OpenMS::FragmentIndex (used by the ProSE TOPP tool) takes the
  //     reported (start, length) span and constructs
  //     std::string_view(protein.sequence.data() + start, length) directly from it (FragmentIndex.cpp,
  //     the digestUnmodified() call in its "else" branch for proteins with an empty sequence) - an
  //     out-of-bounds read of ~2^64 bytes, i.e. a crash.
  //  2) For SPEC_SEMI, digestUnmodified() always appends sequence.size() as an extra "cleavage
  //     position" and hands the result to semiSpecificDigestion_(), which throws
  //     Exception::InvalidValue if fewer than two positions are given. For an empty sequence this is
  //     exactly one position, so once min_length == 0 lets execution reach that call, the exception
  //     fires. FragmentIndex calls digestUnmodified() from inside an '#pragma omp parallel for' loop
  //     over all FASTA entries, where an escaping exception is undefined behaviour (typically
  //     std::terminate()).
  // Neither bug is visible in operator== or any existing assertion above: both earlier SPEC_NONE /
  // SPEC_SEMI tests in this section use either a non-empty sequence or min_length >= 1 on an empty
  // one, and the only existing empty-sequence test (above) uses SPEC_NONE with min_length == 1, which
  // takes a different, unaffected code path.
  std::string empty_s;

  // Bug (1): SPEC_FULL, min_length == 0, pair output.
  EnzymaticDigestion ed_full_empty;
  ed_full_empty.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
  ed_full_empty.setSpecificity(EnzymaticDigestion::SPEC_FULL);
  std::vector<std::pair<size_t, size_t>> out_pairs_empty;
  ed_full_empty.digestUnmodified(empty_s, out_pairs_empty, 0, 10);
  TEST_EQUAL(out_pairs_empty.size(), 0)
  // defensive: if a span were (incorrectly) reported, its length must never exceed the input.
  for (const auto& p : out_pairs_empty)
  {
    TEST_EQUAL(p.second <= empty_s.size(), true)
  }

  // Bug (2): SPEC_SEMI must not throw for an empty sequence when min_length == 0.
  EnzymaticDigestion ed_semi_empty;
  ed_semi_empty.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
  ed_semi_empty.setSpecificity(EnzymaticDigestion::SPEC_SEMI);

  std::vector<std::pair<size_t, size_t>> out_pairs_semi;
  ed_semi_empty.digestUnmodified(empty_s, out_pairs_semi, 0, 10); // must not throw
  TEST_EQUAL(out_pairs_semi.size(), 0)

  // Same scenario through the std::string_view-output overload, used directly by most production
  // call sites (SimpleSearchEngineAlgorithm, OpenSwathLibraryPreparation, FragmentIndex's
  // 'clip_nterm_methionine_' branch, ...).
  std::vector<std::string_view> out_views;
  ed_semi_empty.digestUnmodified(empty_s, out_views, 0, 10); // must not throw
  TEST_EQUAL(out_views.size(), 0)

  // SPEC_FULL on the string_view overload never underflowed (its "no cleavage site" branch already
  // pushed 'sequence' itself rather than computing size() - 1), but it used to report one spurious
  // zero-length "peptide" for an empty sequence with min_length == 0; the fix (treating an empty
  // sequence as "too short" up front, for every specificity) removes that too.
  EnzymaticDigestion ed_full_empty_sv;
  ed_full_empty_sv.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
  ed_full_empty_sv.setSpecificity(EnzymaticDigestion::SPEC_FULL);
  out_views.clear();
  ed_full_empty_sv.digestUnmodified(empty_s, out_views, 0, 10);
  TEST_EQUAL(out_views.size(), 0)
}
END_SECTION

START_SECTION((Size semiSpecificDigestion_(const std::vector<int>& cleavage_positions, std::vector<std::pair<Size, Size>>& output, Size min_length, Size max_length) const))
{
    class TempChild : public EnzymaticDigestion
    {
        public:
            Size tmpSemiSpecificDigestion_(const std::vector<int>& cleavage_positions, std::vector<std::pair<Size, Size>>& output, Size min_length = 1, Size max_length = 100) const
            {
                return this->semiSpecificDigestion_(cleavage_positions, output, min_length, max_length);
            }
    };
    TempChild tmp;
    tmp.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));

    std::vector<std::pair<size_t,size_t>> output = {};

    // Test normal behaviour
    std::vector<int> cleavage_positions = {0, 3, 5};
    tmp.tmpSemiSpecificDigestion_(cleavage_positions, output);
    TEST_EQUAL(output.size(), 6) // {1,3},{3,4},{2,3},{0,2},{4,5},{0,1}

    // Test too few cleavage sites exception
    cleavage_positions = {};
    TEST_EXCEPTION(Exception::InvalidValue,
        tmp.tmpSemiSpecificDigestion_(cleavage_positions, output));

    // Test cleavage positions vector not sorted exception
    cleavage_positions = {0, 12, 7};
    TEST_EXCEPTION(Exception::Precondition,
        tmp.tmpSemiSpecificDigestion_(cleavage_positions, output));
}
END_SECTION

START_SECTION((bool isValidProduct(const std::string& sequence, int pos, int length, bool ignore_missed_cleavages)))
{
    EnzymaticDigestion ed;
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin"));
    ed.setSpecificity(EnzymaticDigestion::SPEC_FULL); // require both sides

    std::string prot = "ABCDEFGKABCRAAAKAARPBBBB";
    TEST_EQUAL(ed.isValidProduct(prot, 100, 3), false); // invalid position
    TEST_EQUAL(ed.isValidProduct(prot, 10, 300), false); // invalid length
    TEST_EQUAL(ed.isValidProduct(prot, 10, 0), false); // invalid size
    TEST_EQUAL(ed.isValidProduct("", 10, 0), false); // invalid size

    TEST_EQUAL(ed.isValidProduct(prot, 0, 3), false); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, 8), true); // valid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19), false); // invalid C-term - followed by proline
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3), false); // invalid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 3, 6), false); // invalid C+N-term
    TEST_EQUAL(ed.isValidProduct(prot, 1, 7), false); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, prot.size()), true); // the whole thing

    //################################################
    // same as above, just with other specificity

    ed.setSpecificity(EnzymaticDigestion::SPEC_SEMI); // require one special cleavage site
    TEST_EQUAL(ed.isValidProduct(prot, 100, 3), false); // invalid position
    TEST_EQUAL(ed.isValidProduct(prot, 10, 300), false); // invalid length
    TEST_EQUAL(ed.isValidProduct(prot, 10, 0), false); // invalid size
    TEST_EQUAL(ed.isValidProduct("", 10, 0), false); // invalid size

    TEST_EQUAL(ed.isValidProduct(prot, 0, 3), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, 8), true); // valid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19), true); // invalid C-term - followed by proline
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3), true); // invalid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 3, 6), false); // invalid C+N-term
    TEST_EQUAL(ed.isValidProduct(prot, 1, 7), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, prot.size()), true); // the whole thing

    //################################################
    // same as above, just with other specificity

    ed.setSpecificity(EnzymaticDigestion::SPEC_NONE); // require no special cleavage site
    TEST_EQUAL(ed.isValidProduct(prot, 100, 3), false); // invalid position
    TEST_EQUAL(ed.isValidProduct(prot, 10, 300), false); // invalid length
    TEST_EQUAL(ed.isValidProduct(prot, 10, 0), false); // invalid size
    TEST_EQUAL(ed.isValidProduct("", 10, 0), false); // invalid size

    TEST_EQUAL(ed.isValidProduct(prot, 0, 3), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, 8), true); // valid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19), true); // invalid C-term - followed by proline
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3), true); // invalid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 3, 6), true); // invalid C+N-term
    TEST_EQUAL(ed.isValidProduct(prot, 1, 7), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, prot.size()), true); // the whole thing

    // ------------------------
    // Trypsin/P
    // ------------------------
    ed.setEnzyme(ProteaseDB::getInstance()->getEnzyme("Trypsin/P"));
    ed.setSpecificity(EnzymaticDigestion::SPEC_FULL); // require both sides

    TEST_EQUAL(ed.isValidProduct(prot, 100, 3), false); // invalid position
    TEST_EQUAL(ed.isValidProduct(prot, 10, 300), false); // invalid length
    TEST_EQUAL(ed.isValidProduct(prot, 10, 0), false); // invalid size
    TEST_EQUAL(ed.isValidProduct("", 10, 0), false); // invalid size

    TEST_EQUAL(ed.isValidProduct(prot, 0, 3), false); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, 8), true); // valid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19), true); // valid C-term - followed by proline
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3), false); // invalid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 3, 6), false); // invalid C+N-term
    TEST_EQUAL(ed.isValidProduct(prot, 1, 7), false); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, prot.size()), true); // the whole thing

    // test with different missed cleavages when this is not ignored (ignore_missed_cleavages = false)
    //             |8  |12 |16|19
    prot = "ABCDEFGKABCRAAAKAARPBBBB"; // 4 cleavages at {(0),8,12,16,19}
    ed.setMissedCleavages(0); // redundant, by default zero, should be zero
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4, false), true);  //  valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8, false), false); //  invalid, fully-tryptic but with a missing cleavage
    ed.setMissedCleavages(1);
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8, false), true);  //  valid, fully-tryptic with 1 missing cleavage (allow)
    TEST_EQUAL(ed.isValidProduct(prot, 8, 11, false), false);//  invalid, fully-tryptic but with 2 missing cleavages
    ed.setMissedCleavages(2);
    TEST_EQUAL(ed.isValidProduct(prot, 8, 11, false), true); //  valid, fully-tryptic with 2 missing cleavages
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, true), true);  //  boundary case, length of protein (no checking of MCs)
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), false);//  boundary case, this exceeds missing cleavages
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19, false), false);//  start-boundary case, 2 allowed, 3 required
    ed.setMissedCleavages(3);
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), false);//  boundary case, invalid: 3 allowed, 4 required
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19, false), true); //  start-boundary case, 3 allowed, 3 required
    ed.setMissedCleavages(4); // maximum cleavages for this peptide
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), true); //  boundary case, accepted: 4 allowed, 4 required
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19, false), true); //  start-boundary case, 4 allowed, 3 required
    ed.setMissedCleavages(5); // allow even more ...
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), true); //  boundary case, accepted: 5 allowed, 4 required
    ed.setMissedCleavages(0); // set back to default

    //################################################
    // same as above, just with other specificity

    ed.setSpecificity(EnzymaticDigestion::SPEC_SEMI); // require one special cleavage site
    TEST_EQUAL(ed.isValidProduct(prot, 100, 3), false); // invalid position
    TEST_EQUAL(ed.isValidProduct(prot, 10, 300), false); // invalid length
    TEST_EQUAL(ed.isValidProduct(prot, 10, 0), false); // invalid size
    TEST_EQUAL(ed.isValidProduct("", 10, 0), false); // invalid size

    TEST_EQUAL(ed.isValidProduct(prot, 0, 3), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, 8), true); // valid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19), true); // valid C-term - followed by proline
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3), true); // invalid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 3, 6), false); // invalid C+N-term
    TEST_EQUAL(ed.isValidProduct(prot, 1, 7), true); // invalid N-term valid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, prot.size()), true); // the whole thing

    // test with different missed cleavages when this is not ignored (ignore_missed_cleavages = false)
    //             |8  |12 |16|19
    prot = "ABCDEFGKABCRAAAKAARPBBBB"; // 4 cleavages at {(0),8,12,16,19}
    ed.setMissedCleavages(0); // redundant, by default zero, should be zero
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3, false), true);  //  valid semi-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 5, false), false); //  invalid, semi-tryptic but with a missing cleavage
    ed.setMissedCleavages(1);
    TEST_EQUAL(ed.isValidProduct(prot, 8, 5, false), true);  //  valid, semi-tryptic with 1 missing cleavage (allow)
    TEST_EQUAL(ed.isValidProduct(prot, 8, 10, false), false);//  invalid, semi-tryptic but with 2 missing cleavages
    ed.setMissedCleavages(2);
    TEST_EQUAL(ed.isValidProduct(prot, 8, 10, false), true); //  valid, semi-tryptic with 2 missing cleavages
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, true), true);  //  boundary case, length of protein (no checking of MCs)
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), false);//  boundary case, this exceeds missing cleavages
    TEST_EQUAL(ed.isValidProduct(prot, 0, 18, false), false);//  start-boundary case, 2 allowed, 3 required
    ed.setMissedCleavages(3);
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), false);//  boundary case, invalid: 3 allowed, 4 required
    TEST_EQUAL(ed.isValidProduct(prot, 0, 18, false), true); //  start-boundary case, 3 allowed, 3 required
    ed.setMissedCleavages(4); // maximum cleavages for this peptide
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), true); //  boundary case, accepted: 4 allowed, 4 required
    TEST_EQUAL(ed.isValidProduct(prot, 0, 18, false), true); //  start-boundary case, 4 allowed, 3 required
    ed.setMissedCleavages(5); // allow even more ...
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), true); //  boundary case, accepted: 5 allowed, 4 required
    ed.setMissedCleavages(0); // set back to default

    //################################################
    // same as above, just with other specificity

    ed.setSpecificity(EnzymaticDigestion::SPEC_NONE); // require no special cleavage site
    TEST_EQUAL(ed.isValidProduct(prot, 100, 3), false); // invalid position
    TEST_EQUAL(ed.isValidProduct(prot, 10, 300), false); // invalid length
    TEST_EQUAL(ed.isValidProduct(prot, 10, 0), false); // invalid size
    TEST_EQUAL(ed.isValidProduct("", 10, 0), false); // invalid size

    TEST_EQUAL(ed.isValidProduct(prot, 0, 3), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, 8), true); // valid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 8, 4), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 8, 8), true); // valid fully-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 0, 19), true); // valid C-term - followed by proline
    TEST_EQUAL(ed.isValidProduct(prot, 8, 3), true); // invalid C-term
    TEST_EQUAL(ed.isValidProduct(prot, 3, 6), true); // invalid C+N-term
    TEST_EQUAL(ed.isValidProduct(prot, 1, 7), true); // invalid N-term
    TEST_EQUAL(ed.isValidProduct(prot, 0, prot.size()), true); // the whole thing

    // test with different missed cleavages when this is not ignored (ignore_missed_cleavages = false)
    //             |8  |12 |16|19
    prot = "ABCDEFGKABCRAAAKAARPBBBB"; // 4 cleavages at {(0),8,12,16,19}
    ed.setMissedCleavages(0); // redundant, by default zero, should be zero
    TEST_EQUAL(ed.isValidProduct(prot, 9, 2, false), true);  //  valid not-tryptic
    TEST_EQUAL(ed.isValidProduct(prot, 9, 5, false), false); //  invalid, not-tryptic but with a missing cleavage
    ed.setMissedCleavages(1);
    TEST_EQUAL(ed.isValidProduct(prot, 9, 5, false), true);  //  valid, not-tryptic with 1 missing cleavage (allow)
    TEST_EQUAL(ed.isValidProduct(prot, 9, 9, false), false); //  invalid, semi-tryptic but with 2 missing cleavages
    ed.setMissedCleavages(2);
    TEST_EQUAL(ed.isValidProduct(prot, 9, 9, false), true);  //  valid, semi-tryptic with 2 missing cleavages
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, true), true);  //  boundary case, length of protein (no checking of MCs)
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), false);//  boundary case, this exceeds missing cleavages
    ed.setMissedCleavages(3);
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), false);//  boundary case, invalid: 3 allowed, 4 required
    ed.setMissedCleavages(4); // maximum cleavages for this peptide
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), true); //  boundary case, accepted: 4 allowed, 4 required
    ed.setMissedCleavages(5); // allow even more ...
    TEST_EQUAL(ed.isValidProduct(prot, 0, 24, false), true); //  boundary case, accepted: 5 allowed, 4 required
    ed.setMissedCleavages(0); // set back to default
}
END_SECTION

START_SECTION([EXTRA] Size countMissedCleavages_(const std::vector<int>& cleavage_positions, Size pep_start, Size pep_end) const)
  EnzymaticDigestion ed;
  ed.setMissedCleavages(2);
  TEST_EQUAL(ed.isValidProduct("KKKK", 0, 4, false), false); // has 3 MC's, should not be valid
  ed.setMissedCleavages(3);
  TEST_EQUAL(ed.isValidProduct("KKKK", 0, 4, false), true);  // has 3 MC's, should be valid
END_SECTION

START_SECTION(Size countInternalCleavageSites(const std::string& sequence) )
  EnzymaticDigestion ed;
  ed.setMissedCleavages(0); // setting max missed cleavages should not have any impact
  TEST_EQUAL(ed.countInternalCleavageSites("PEEKEEKEEPKEEPK"), 3); // has 3 internal cleavage sites
  ed.setMissedCleavages(2);
  TEST_EQUAL(ed.countInternalCleavageSites("PEEKEEKEEPKEEPK"), 3); // has 3 internal cleavage sites
  TEST_EQUAL(ed.countInternalCleavageSites("EEEEEEEEEEEEEEE"), 0); // has 0 internal cleavage sites
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION(([EXTRA] static std::optional<SimpleCleavageRule> SimpleCleavageRule::parse(const std::string& regex)))
{
  using Rule = EnzymaticDigestion::SimpleCleavageRule;
  const std::optional<Rule> trypsin = Rule::parse("(?<=[KRX])(?!P)");
  TEST_TRUE(trypsin.has_value())
  TEST_TRUE(trypsin->cleavesBetween('K', 'A'))
  TEST_TRUE(trypsin->cleavesBetween('R', 'K'))
  TEST_TRUE(trypsin->cleavesBetween('X', 'R'))
  TEST_TRUE(!trypsin->cleavesBetween('K', 'P'))
  TEST_TRUE(!trypsin->cleavesBetween('A', 'A'))
  TEST_TRUE(!trypsin->cleavesBetween('P', 'K'))
  const std::optional<Rule> trypsin_p = Rule::parse("(?<=[KRX])");
  TEST_TRUE(trypsin_p.has_value())
  TEST_TRUE(trypsin_p->cleavesBetween('K', 'P'))
  TEST_TRUE(!trypsin_p->cleavesBetween('P', 'K'))
  const std::optional<Rule> lys_c = Rule::parse("(?<=[KX])(?!P)");
  TEST_TRUE(lys_c.has_value())
  TEST_TRUE(lys_c->cleavesBetween('K', 'R'))
  TEST_TRUE(!lys_c->cleavesBetween('R', 'K'))
  // every other pattern is left to the regular expression
  for (const char* regex : {"", "()", "(?<=W)", "(?<=[])", "(?<=[A-Z])", "(?<=[kr])", "(?<=[KR]", "(?<=[KR]))", "(?<=[KR])(?!P",
                            "(?<=[KR])(?![P])", "(?<=[KR])(?!PQ)", "(?<=[KR])(?!p)", "(?<=[KR])(?!P) ", "(?=[DBX])",
                            "(?<=[DBX])(?=[DBX])", "(?<=[HKRX][PX])(?!P)"})
  {
    TEST_TRUE(!Rule::parse(regex).has_value())
  }
}
END_SECTION

START_SECTION(([EXTRA] every enzyme with a simple cleavage rule: the hand-counted cleavage positions of tokenize_() equal those of the regular expression))
{
  // the regular-expression path of tokenize_() for the same enzyme: the cached simple rule is cleared after setEnzyme()
  struct RegexDigestion : EnzymaticDigestion
  {
    void setEnzyme(const DigestionEnzyme* enzyme) { EnzymaticDigestion::setEnzyme(enzyme); simple_rule_.reset(); }
  };
  std::mt19937 rng(42);
  std::set<std::string> simple, regex_only;
  const ProteaseDB* db = ProteaseDB::getInstance();
  for (auto it = db->beginEnzyme(); it != db->endEnzyme(); ++it)
  {
    const DigestionEnzymeProtein* enzyme = *it;
    const std::optional<EnzymaticDigestion::SimpleCleavageRule> rule = EnzymaticDigestion::SimpleCleavageRule::parse(enzyme->getRegEx());
    if (!rule)
    {
      regex_only.insert(enzyme->getName());
      continue;
    }
    simple.insert(enzyme->getName());
    // sequences rich in the residues of the rule: the cleaving ones, the blocking one (three times) and a few others
    std::string alphabet = "AGL";
    for (int c = 'A'; c <= 'Z'; ++c)
    {
      if (rule->after[static_cast<size_t>(c)]) alphabet += static_cast<char>(c);
      if (rule->not_before[static_cast<size_t>(c)]) alphabet += std::string(3, static_cast<char>(c));
    }
    EnzymaticDigestion fast;
    RegexDigestion slow;
    fast.setEnzyme(enzyme);
    slow.setEnzyme(enzyme);
    fast.setMissedCleavages(1);
    slow.setMissedCleavages(1);
    for (auto spec : {EnzymaticDigestion::SPEC_FULL, EnzymaticDigestion::SPEC_SEMI, EnzymaticDigestion::SPEC_NONE})
    {
      fast.setSpecificity(spec);
      slow.setSpecificity(spec);
      for (int k = 0; k < 100; ++k)
      {
        std::string s(std::uniform_int_distribution<int>(1, 16)(rng), 'A');
        for (char& c : s) c = alphabet[std::uniform_int_distribution<size_t>(0, alphabet.size() - 1)(rng)];
        TEST_EQUAL(fast.countInternalCleavageSites(s), slow.countInternalCleavageSites(s))
        std::vector<std::pair<Size, Size>> a, b;
        fast.digestUnmodified(s, a);
        slow.digestUnmodified(s, b);
        TEST_TRUE(a == b)
        // SPEC_NONE: tokenize_(s, pos, end); SPEC_FULL and SPEC_SEMI: tokenize_(s, pos - 2, end + 2)
        for (int pos = 0; pos < static_cast<int>(s.size()); ++pos)
        {
          for (int len = 1; pos + len <= static_cast<int>(s.size()); ++len)
          {
            TEST_EQUAL(fast.isValidProduct(s, pos, len, false), slow.isValidProduct(s, pos, len, false))
          }
        }
      }
    }
  }
  for (const char* name : {"Trypsin", "Trypsin/P", "Lys-C", "Arg-C", "Chymotrypsin", "glutamyl endopeptidase"})
  {
    TEST_TRUE(simple.count(name) == 1)
  }
  for (const char* name : {"Asp-N", "no cleavage", "unspecific cleavage", "Formic_acid", "proline endopeptidase"})
  {
    TEST_TRUE(regex_only.count(name) == 1)
  }
}
END_SECTION

START_SECTION(([EXTRA] protected API: tokenize_() with a std::string, a string literal or a const char*, and both digestAfterTokenize_() overloads give the same products))
{
  struct Access : EnzymaticDigestion
  {
    using EnzymaticDigestion::tokenize_;
    using EnzymaticDigestion::digestAfterTokenize_;
  };
  Access digest;
  digest.setMissedCleavages(2);
  const std::string seq = "MKPEPTIDERAAKCDEFRGHIKLLK";
  const std::vector<int> positions = digest.tokenize_(seq);
  // a derived class calls tokenize_() with a literal or a const char* as well (a second tokenize_() overload taking a
  // std::string_view would make these calls ambiguous)
  const char* c_seq = seq.c_str();
  TEST_TRUE(positions == digest.tokenize_(c_seq))
  TEST_TRUE(positions == digest.tokenize_("MKPEPTIDERAAKCDEFRGHIKLLK"))
  TEST_TRUE(digest.tokenize_(seq, 3, 20) == digest.tokenize_(c_seq, 3, 20))
  TEST_TRUE((positions == std::vector<int>{0, 10, 13, 18, 22})) // Trypsin: not after the K of "KP"
  for (Size min_length : {0, 1, 4})
  {
    for (Size max_length : {Size(3), Size(8), seq.size()})
    {
      std::vector<std::pair<Size, Size>> spans;
      std::vector<std::string_view> views;
      const Size wrong_spans = digest.digestAfterTokenize_(positions, seq, spans, min_length, max_length);
      const Size wrong_views = digest.digestAfterTokenize_(positions, seq, views, min_length, max_length);
      TEST_EQUAL(wrong_spans, wrong_views)
      TEST_EQUAL(spans.size(), views.size())
      for (Size i = 0; i < std::min(spans.size(), views.size()); ++i)
      {
        TEST_TRUE(views[i] == std::string_view(seq).substr(spans[i].first, spans[i].second))
      }
    }
  }
}
END_SECTION

END_TEST
