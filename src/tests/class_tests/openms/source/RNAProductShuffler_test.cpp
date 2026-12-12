// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Samuel Wein $
// $Authors: Samuel Wein $
// --------------------------------------------------------------------------
#include <OpenMS/CHEMISTRY/RNAProductShuffler.h>

#include <OpenMS/CHEMISTRY/RNaseDB.h>
#include <OpenMS/CONCEPT/ClassTest.h>

#include <algorithm>
#include <set>

using namespace OpenMS;

namespace
{
const DigestionEnzymeRNA& t1()
{
  return *RNaseDB::getInstance()->getEnzyme("RNase_T1");
}

std::multiset<char> composition(const std::string& s)
{
  return std::multiset<char>(s.begin(), s.end());
}

const auto nothing = [](const std::string&) { return false; };
} // namespace

START_TEST(RNAProductShuffler, "$Id$")

START_SECTION(RNAProductShuffler(const DigestionEnzymeRNA& enzyme, Size min_length, std::uint64_t seed))
{
  // the products of unspecific cleavage overlap
  TEST_EXCEPTION(Exception::IllegalArgument, RNAProductShuffler(*RNaseDB::getInstance()->getEnzyme("unspecific cleavage"), 5, 1))
  // cleavage patterns with look-behinds (mazF) are fine
  RNAProductShuffler mazf(*RNaseDB::getInstance()->getEnzyme("mazF"), 5, 1);
  TEST_EQUAL(mazf.productKeys("GGUACAUUCAGCUAG").size(), 1) // products GGU, ACAUUCAGCUAG
}
END_SECTION

START_SECTION(productKeys: products without missed cleavages and at least min_length residues)
{
  RNAProductShuffler db(t1(), 5, 1);
  std::vector<std::string> keys = db.productKeys("pGCAUCCAUGAGUUCCACCUGCCA");
  // products: G, CAUCCAUG, AG, UUCCACCUG, CCA
  TEST_EQUAL(keys.size(), 2)
  TEST_STRING_EQUAL(keys[0], "CAUCCAUG")
  TEST_STRING_EQUAL(keys[1], "UUCCACCUG")
}
END_SECTION

START_SECTION(shuffleProduct: same composition with cleavage residues and the last residue in place)
{
  RNAProductShuffler db(t1(), 5, 7);
  NASequence product = NASequence::fromString("UUCCAGCACCUG");
  auto shuffled = db.shuffleProduct(product, nothing);
  TEST_TRUE(bool(shuffled))
  const std::string s = RNAProductShuffler::key(*shuffled);
  TEST_EQUAL(s.size(), 12)
  TEST_TRUE(s != "UUCCAGCACCUG")
  TEST_TRUE(composition(s) == composition("UUCCAGCACCUG"))
  TEST_EQUAL(s[5], 'G')
  TEST_EQUAL(s[11], 'G')
  // deterministic per seed and product
  RNAProductShuffler same(t1(), 5, 7);
  TEST_STRING_EQUAL(RNAProductShuffler::key(*same.shuffleProduct(product, nothing)), s)
  // forbidden shuffles are avoided
  auto other = db.shuffleProduct(product, [&](const std::string& k) { return k == s; });
  TEST_TRUE(bool(other))
  TEST_TRUE(RNAProductShuffler::key(*other) != s)
  // no shuffle if fewer than two movable residues differ in position
  TEST_FALSE(bool(db.shuffleProduct(NASequence::fromString("AAAAG"), nothing)))
  // ... or if every shuffle is forbidden
  TEST_FALSE(bool(db.shuffleProduct(NASequence::fromString("ACAAG"), [](const std::string&) { return true; })))
}
END_SECTION

START_SECTION(shuffleProduct: enzymes whose cleavage reads several residues)
{
  // mazF cuts before ACA: the first three residues stay (they make the cleavage site at the 5' end), and so do the last
  // two (an ACA that starts there would cut before the next product); shuffles that make a new ACA are rejected
  RNAProductShuffler mazf(*RNaseDB::getInstance()->getEnzyme("mazF"), 5, 1);
  const NASequence product = NASequence::fromString("ACAUCAGCUAG");
  std::set<std::string> seen;
  for (Size skip = 0; skip < 5; ++skip)
  {
    auto shuffled = mazf.shuffleProduct(product, nothing, 200, skip);
    TEST_TRUE(bool(shuffled))
    if (!shuffled) continue;
    const std::string s = RNAProductShuffler::key(*shuffled);
    TEST_STRING_EQUAL(s.substr(0, 3), "ACA")
    TEST_STRING_EQUAL(s.substr(9), "AG")
    TEST_EQUAL(s.find("ACA", 1), std::string::npos)
    TEST_TRUE(composition(s) == composition("ACAUCAGCUAG"))
    seen.insert(s);
  }
  TEST_EQUAL(seen.size(), 5)
  // cusativin cuts between C and a following non-C: in UAGUACC the first and the last residue stay, and the C before
  // the last one must stay as well (elsewhere it would be followed by a non-C)
  RNAProductShuffler cusativin(*RNaseDB::getInstance()->getEnzyme("cusativin"), 5, 1);
  auto shuffled = cusativin.shuffleProduct(NASequence::fromString("UAGUACC"), nothing);
  TEST_TRUE(bool(shuffled))
  if (shuffled)
  {
    const std::string s = RNAProductShuffler::key(*shuffled);
    TEST_EQUAL(s.front(), 'U')
    TEST_STRING_EQUAL(s.substr(5), "CC")
    TEST_TRUE(s != "UAGUACC")
  }
  // rewritten sequences keep their cleavage sites and composition
  const std::string trna = "GCCCGGAUAGCUCAGUCGGUAGAGCAUCAGACUUUUAAUCUGAGGGUCCAGGGUUCAAGUCCCUGUUCGGGCGCCA";
  for (const std::string name : {"RNase_T1", "RNase_A", "RNase_U2", "RNase_MC1", "RNase_4", "cusativin", "mazF", "colicin_E5"})
  {
    RNaseDigestion digestion;
    digestion.setEnzyme(name);
    RNAProductShuffler db(*RNaseDB::getInstance()->getEnzyme(name), 5, 1);
    const std::string rewritten = db.rewrite(trna, [](const std::string&) { return true; }, nothing, true, 1);
    TEST_TRUE(rewritten != trna)
    TEST_TRUE(composition(rewritten) == composition(trna))
    TEST_TRUE(digestion.getFragmentPositions(NASequence::fromString(rewritten)) == digestion.getFragmentPositions(NASequence::fromString(trna)))
  }
}
END_SECTION

START_SECTION(rewrite: selected products are replaced consistently across sequences)
{
  RNAProductShuffler db(t1(), 5, 3);
  auto select = [](const std::string& k) { return k == "UUCCACCUG"; };
  const std::string a = db.rewrite("pGCAUCCAUGAGUUCCACCUGCCA", select, nothing);
  const std::string b = db.rewrite("pGUUCCACCUGCCA", select, nothing);
  TEST_EQUAL(a.substr(0, 12), "pGCAUCCAUGAG") // unselected products unchanged, 5' phosphate kept
  TEST_EQUAL(a.size(), std::string("pGCAUCCAUGAGUUCCACCUGCCA").size())
  const std::string replaced = a.substr(12, 9);
  TEST_TRUE(replaced != "UUCCACCUG")
  TEST_EQUAL(replaced.back(), 'G')
  TEST_STRING_EQUAL(b, "pG" + replaced + "CCA") // the same product gets the same replacement
  TEST_EQUAL(db.rewritten(), 1)
  TEST_EQUAL(db.failed(), 0)
  // a later replacement never repeats an earlier one
  auto all = [](const std::string&) { return true; };
  RNAProductShuffler db2(t1(), 5, 3);
  const std::string c = db2.rewrite("UUCCACCUG", all, nothing);
  const std::string d = db2.rewrite("CUUCACCUG", all, [&](const std::string& k) { return k == "CUUCACCUG"; });
  TEST_TRUE(c != d)
  // short products are never selected
  TEST_STRING_EQUAL(db2.rewrite("pGCAG", all, nothing), "pGCAG")
  // ... unless 'shuffle_short' is set: then they are shuffled too (here 'pAUCG')
  const std::string short_shuffled = db2.rewrite("pAUCGCUCCG", all, nothing, true);
  TEST_TRUE(short_shuffled != "pAUCGCUCCG")
  TEST_EQUAL(short_shuffled.size(), 10)
  TEST_EQUAL(short_shuffled[4], 'G')
  TEST_TRUE(composition(short_shuffled) == composition("pAUCGCUCCG"))
}
END_SECTION

START_SECTION(failedProducts / setMaxTries)
{
  auto all = [](const std::string&) { return true; };
  RNAProductShuffler db(t1(), 5, 11);
  // 'AAAAAG' has no shuffle (one distinct movable residue); 'CAUCCAUG' is forbidden in every shuffle
  db.rewrite("AAAAAGCAUCCAUG", all, [](const std::string& k) { return k != "AAAAAG" && k != "CAUCCAUG"; });
  std::vector<std::string> failed = db.failedProducts();
  TEST_EQUAL(failed.size(), 2)
  TEST_STRING_EQUAL(failed[0], "AAAAAG")
  TEST_STRING_EQUAL(failed[1], "CAUCCAUG")
  TEST_EQUAL(db.failed(), 2)
  // with a single try, a product whose first shuffle is forbidden fails; with the default it does not
  RNAProductShuffler probe(t1(), 5, 11);
  const std::string first = RNAProductShuffler::key(*probe.shuffleProduct(NASequence::fromString("UUCCACCUG"), nothing));
  auto not_first = [&](const std::string& k) { return k == first; };
  RNAProductShuffler one_try(t1(), 5, 11);
  one_try.setMaxTries(1);
  TEST_STRING_EQUAL(one_try.rewrite("UUCCACCUG", all, not_first), "UUCCACCUG")
  TEST_EQUAL(one_try.failed(), 1)
  RNAProductShuffler many_tries(t1(), 5, 11);
  TEST_TRUE(many_tries.rewrite("UUCCACCUG", all, not_first) != first)
  TEST_EQUAL(many_tries.failed(), 0)
}
END_SECTION

START_SECTION(platform-independent shuffles)
{
  // fixed expectation: the shuffle must not depend on the platform's standard library
  RNAProductShuffler db(t1(), 5, 1);
  TEST_STRING_EQUAL(RNAProductShuffler::key(*db.shuffleProduct(NASequence::fromString("UUCCAGCACCUG"), nothing)), "ACUCAGUCUCCG")
}
END_SECTION

START_SECTION(rewrite: missed-cleavage combinations of short products are checked)
{
  // all products of these targets are shorter than 5, but with one missed cleavage each target is a searchable 6-mer;
  // a naive shuffle maps each target to the other one
  const std::vector<std::string> targets = {"ACGUAG", "CAGAUG"};
  RNAProductShuffler db(t1(), 5, 1);
  std::set<std::string> target_keys;
  for (const auto& target : targets)
  {
    for (const auto& k : db.productKeys(target, 1)) target_keys.insert(k);
  }
  TEST_EQUAL(target_keys.size(), 2) // ACGUAG, CAGAUG
  auto is_target = [&](const std::string& k) { return target_keys.count(k) > 0; };
  auto all = [](const std::string&) { return true; };
  const std::vector<std::string> decoys = db.rewrite(targets, all, is_target, true, 1);
  TEST_EQUAL(decoys.size(), 2)
  for (const auto& decoy : decoys)
  {
    for (const auto& k : db.productKeys(decoy, 1)) TEST_FALSE(is_target(k))
    TEST_EQUAL(decoy[2], 'G') // cleavage residues stay
    TEST_EQUAL(decoy[5], 'G')
  }
  std::set<std::string> decoy_keys;
  for (const auto& decoy : decoys)
  {
    for (const auto& k : db.productKeys(decoy, 1))
      decoy_keys.insert(k);
  }
  TEST_EQUAL(decoy_keys.size(), target_keys.size())
  TEST_EQUAL(db.failedCombinations(), 0)
  // deterministic
  RNAProductShuffler same(t1(), 5, 1);
  const std::vector<std::string> again = same.rewrite(targets, all, is_target, true, 1);
  TEST_TRUE(again == decoys)
}
END_SECTION

START_SECTION(rewrite : distinct assembled products stay distinct while repeated originals share a decoy)
{
  const std::vector<std::string> targets {"ACUGAG", "AUCGAG", "CAUGAG", "CUAGAG", "UACGAG", "UCAGAG", "ACUGAG"};
  auto all = [](const std::string&) { return true; };
  for (Size seed = 1; seed <= 8; ++seed)
  {
    RNAProductShuffler db(t1(), 5, seed);
    const auto decoys = db.rewrite(targets, all, nothing, true, 1);
    std::set<std::string> decoy_keys;
    for (const auto& decoy : decoys)
    {
      for (const auto& k : db.productKeys(decoy, 1))
        decoy_keys.insert(k);
    }
    TEST_EQUAL(decoy_keys.size(), 6)
    TEST_STRING_EQUAL(decoys.front(), decoys.back())
    TEST_EQUAL(db.failedCombinations(), 0)
  }
}
END_SECTION

START_SECTION(rewrite : unresolved duplicate windows are counted when the shuffle budget is small)
{
  const std::vector<std::string> targets {"ACUGAG", "AUCGAG", "CAUGAG", "CUAGAG", "UACGAG", "UCAGAG"};
  bool unresolved = false;
  for (Size seed = 1; seed <= 16; ++seed)
  {
    RNAProductShuffler db(t1(), 5, seed);
    db.setMaxTries(1);
    const auto decoys = db.rewrite(targets, [](const std::string&) { return true; }, nothing, true, 1);
    std::set<std::string> keys;
    for (const auto& decoy : decoys)
    {
      for (const auto& k : db.productKeys(decoy, 1))
      {
        keys.insert(k);
      }
    }
    if (keys.size() < targets.size())
    {
      unresolved = true;
      TEST_TRUE(db.failedCombinations() > 0)
    }
    else
    {
      TEST_EQUAL(db.failedCombinations(), 0)
    }
  }
  TEST_TRUE(unresolved)
}
END_SECTION

START_SECTION(productKeys: missed-cleavage combinations)
{
  RNAProductShuffler db(t1(), 5, 1);
  // products: ACG, UAG, CCCCCG, A
  std::vector<std::string> keys = db.productKeys("ACGUAGCCCCCGA", 1);
  std::set<std::string> expected = {"ACGUAG", "UAGCCCCCG", "CCCCCG", "CCCCCGA"};
  TEST_TRUE(std::set<std::string>(keys.begin(), keys.end()) == expected)
}
END_SECTION

END_TEST
