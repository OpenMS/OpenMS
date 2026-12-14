// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Sam Wein $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CHEMISTRY/DecoyGenerator.h>
#include <OpenMS/CONCEPT/Macros.h>
#include <OpenMS/CHEMISTRY/NASequence.h>
#include <OpenMS/CHEMISTRY/RNaseDB.h>
#include <OpenMS/CHEMISTRY/RNaseDigestion.h>
#include <OpenMS/DATASTRUCTURES/RegularExpression.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/HashUtils.h>

#include <chrono>
#include <algorithm>
#include <cmath>
#include <iterator>

using namespace OpenMS;

namespace
{
  NASequence transformRNA(const NASequence& rna, const std::string& rnase,
                         bool shuffle, UInt64 seed, int max_attempts,
                         double identity_threshold, bool keep_five, bool keep_three)
  {
    if (max_attempts < 0 || !std::isfinite(identity_threshold) || identity_threshold < 0 || identity_threshold > 1)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "RNA decoy generation requires a non-negative budget and an identity target in [0,1].");
    }
    if (rnase == EnzymaticDigestion::UnspecificCleavage)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Unspecific RNase products overlap and cannot define a parent-preserving decoy.");
    }
    RNaseDigestion digestor;
    digestor.setEnzyme(rnase);
    digestor.setMissedCleavages(0);
    const auto positions = digestor.getFragmentPositions(rna);
    Size covered = 0;
    for (const auto& [start, length] : positions)
    {
      if (start != covered || start > rna.size() || length == 0 || length > rna.size() - start)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "RNase products must form a contiguous, non-overlapping partition of the RNA parent.");
      }
      covered += length;
    }
    if (covered != rna.size())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "RNase products do not cover the RNA parent.");
    }
    std::vector<bool> fixed(rna.size(), false);
    if (!rna.empty())
    {
      fixed.front() = keep_five;
      fixed.back() = keep_three;
    }
    if (rnase != EnzymaticDigestion::NoCleavage && !rna.empty())
    {
      const auto* enzyme = RNaseDB::getInstance()->getEnzyme(rnase);
      StringList after, before;
      StringUtils::split(enzyme->getCutsAfterRegEx(), ',', after);
      StringUtils::split(enzyme->getCutsBeforeRegEx(), ',', before);
      for (const auto& [start, length] : positions)
      {
        if (start == 0) continue;
        // Preserve the complete sequence context responsible for each actual cut.
        for (Size i = 0; i < after.size(); ++i)
        {
          if (i + start >= after.size() && !after[i].empty() && after[i] != ".*") fixed[start - after.size() + i] = true;
        }
        for (Size i = 0; i < before.size() && start + i < rna.size(); ++i)
        {
          if (!before[i].empty() && before[i] != ".*") fixed[start + i] = true;
        }
      }
      const auto preserve_terminal_context = [&](const StringList& patterns, bool at_five)
      {
        if (patterns.empty() || patterns.size() > rna.size() ||
            std::all_of(patterns.begin(), patterns.end(), [](const auto& pattern) { return pattern.empty() || pattern == ".*"; })) return;
        const Size start = at_five ? 0 : rna.size() - patterns.size();
        for (Size i = 0; i < patterns.size(); ++i)
        {
          if (!RegularExpression(patterns[i]).search(rna[start + i]->getCode())) return;
        }
        for (Size i = 0; i < patterns.size(); ++i)
        {
          if (!patterns[i].empty() && patterns[i] != ".*") fixed[start + i] = true;
        }
      };
      // A product used independently may end at an enzyme cut in its original parent.
      preserve_terminal_context(before, true);
      preserve_terminal_context(after, false);
    }
    NASequence result = rna;
    Size above_identity_target = 0;
    for (const auto& [start, length] : positions)
    {
      const auto fragment = rna.getSubsequence(start, length);
      std::vector<Size> movable;
      std::vector<const Ribonucleotide*> residues;
      for (Size i = 0; i < length; ++i)
      {
        if (!fixed[start + i] && fragment[i]->getTermSpecificity() == Ribonucleotide::ANYWHERE)
        {
          movable.push_back(i);
          residues.push_back(fragment[i]);
        }
      }
      NASequence best = fragment;
      // A thiophosphate linkage ('*') only counts before another residue, so moving one onto or off the
      // product's last position would change the product's (and parent's) formula.
      const EmpiricalFormula fragment_formula = fragment.getFormula();
      double best_identity = 1.0;
      const int budget = shuffle ? max_attempts : 1;
      // Identical products take the same shuffle, with independent seeds for different sequences.
      Math::RandomShuffler product_shuffler(seed ^ fnv1a_hash_string(fragment.toString()));
      for (int attempt = 0; attempt < budget && movable.size() > 1; ++attempt)
      {
        auto permutation = residues;
        if (shuffle) product_shuffler.portable_random_shuffle(permutation.begin(), permutation.end());
        else std::reverse(permutation.begin(), permutation.end());
        NASequence candidate = fragment;
        for (Size i = 0; i < movable.size(); ++i) candidate[movable[i]] = permutation[i];
        // Context motifs can otherwise create new cuts inside a product.
        const auto cuts = digestor.getFragmentPositions(candidate);
        if (cuts.size() != 1 || cuts[0] != std::make_pair(Size(0), length)) continue;
        if (candidate.getFormula() != fragment_formula) continue;
        const double identity = fragment.getSequenceIdentity(candidate);
        if (!shuffle || identity < best_identity)
        {
          best = candidate;
          best_identity = identity;
        }
        if (!shuffle || best_identity <= identity_threshold) break;
      }
      if (shuffle && max_attempts > 0 && best_identity > identity_threshold)
      {
        ++above_identity_target;
      }
      for (Size i = 0; i < length; ++i) result[start + i] = best[i];
    }
    if (above_identity_target > 0)
    {
      OPENMS_LOG_WARN << above_identity_target << " of " << positions.size()
                      << " RNA decoy products stayed above the best-effort identity target "
                      << identity_threshold << " after up to " << max_attempts
                      << " attempts; composition and modifications are retained.\n";
    }
    if (digestor.getFragmentPositions(result) != positions)
    {
      OPENMS_LOG_WARN << "RNA decoy transformation would change RNase cleavage positions; retaining the original parent.\n";
      return rna;
    }
    return result;
  }
}

NASequence DecoyGenerator::reversePeptides(const NASequence& rna, const std::string& rnase, bool keep_five, bool keep_three) const
{
  return transformRNA(rna, rnase, false, 0, 1, 0.0, keep_five, keep_three);
}

NASequence DecoyGenerator::shufflePeptides(const NASequence& rna, const std::string& rnase, int max_attempts,
                                         double identity_threshold, bool keep_five, bool keep_three)
{
  return transformRNA(rna, rnase, true, seed_, max_attempts, identity_threshold, keep_five, keep_three);
}

DecoyGenerator::DecoyGenerator()
{
  const UInt64 seed = std::chrono::high_resolution_clock::now().time_since_epoch().count();
  setSeed(seed);
}

void DecoyGenerator::setSeed(UInt64 seed)
{
  seed_ = seed;
  // Seeding the engine is about as costly as shuffling a short peptide, and callers often create a generator per
  // peptide and set its seed right away: so the engine is seeded with seed_ only when it is first used.
  shuffler_seeded_ = false;
}

AASequence DecoyGenerator::reverseProtein(const AASequence& protein) const
{
  OPENMS_PRECONDITION(!protein.isModified(), "Decoy generation only supports unmodified proteins.")
  std::string s = protein.toUnmodifiedString();
  std::reverse(s.begin(), s.end());
  return AASequence::fromString(s);
}

AASequence DecoyGenerator::reversePeptides(const AASequence& protein, const std::string& protease) const
{
  OPENMS_PRECONDITION(!protein.isModified(), "Decoy generation only supports unmodified proteins.")
  // 'unspecific cleavage' cuts after every residue: there are no enzymatic termini to keep, and its digest is every
  // subsequence of the protein, not a partition of it. So the whole protein is reversed, as for a non-specific search.
  if (protease == EnzymaticDigestion::UnspecificCleavage) return reverseProtein(protein);
  const std::vector<AASequence> peptides = digestForDecoy_(protein, protease);
  if (peptides.empty()) return protein; // empty protein
  std::string pseudo_reversed;
  for (Size i = 0; i < peptides.size(); ++i)
  {
    std::string s = peptides[i].toUnmodifiedString();
    // don't reverse the enzymatic cutting site; the last peptide of a protein has none, so it is fully reversed
    const bool is_last = (i + 1 == peptides.size());
    std::reverse(s.begin(), is_last ? s.end() : std::prev(s.end()));
    pseudo_reversed += s;
  }
  return AASequence::fromString(pseudo_reversed);
}

// generate decoy protein sequences
std::vector<AASequence> DecoyGenerator::shuffle(const AASequence& protein, const std::string& protease, int decoy_factor)
{
  OPENMS_PRECONDITION(!protein.isModified(), "Decoy generation only supports unmodified proteins.");

  const std::vector<AASequence> peptides = digestForDecoy_(protein, protease);

  // each peptide is shuffled as shufflePeptides(peptide, protease) does it, so digest it once for all variants
  std::vector<std::vector<AASequence>> peptide_digests(peptides.size());
  for (Size i = 0; i < peptides.size(); ++i)
  {
    if (peptides[i].size() > 2) peptide_digests[i] = digestForDecoy_(peptides[i], protease);
  }

  // generate decoy_factor number of complete decoy proteins
  std::vector<AASequence> decoy_proteins;
  for (int variant = 0; variant < decoy_factor; ++variant)
  {
    std::string decoy_sequence;
    for (Size i = 0; i < peptides.size(); ++i)
    {
      if (peptides[i].size() <= 2)
      {
        decoy_sequence += peptides[i].toUnmodifiedString();
        continue;
      }

      // Important: a fresh shuffler with the same seed (and an empty cache) per peptide.
      // Otherwise same peptides end up creating different decoys -> much more decoys than targets
      // But: we add variant to seed to get different decoys in multiple decoy generation
      Math::RandomShuffler shuffler(4711 + variant);
      std::unordered_map<std::string, std::string> cache;
      decoy_sequence += shuffleDigest_(peptide_digests[i], shuffler, cache, 100); // shufflePeptides' default attempts
    }
    decoy_proteins.push_back(AASequence::fromString(decoy_sequence));
  }

  return decoy_proteins;
}

AASequence DecoyGenerator::shufflePeptides(
        const AASequence& protein,
        const std::string& protease,
        const int max_attempts)
{
  OPENMS_PRECONDITION(!protein.isModified(), "Decoy generation only supports unmodified proteins.");
  if (protein.empty()) return protein;

  if (!shuffler_seeded_)
  {
    shuffler_.seed(seed_);
    shuffler_seeded_ = true;
  }
  return AASequence::fromString(shuffleDigest_(digestForDecoy_(protein, protease), shuffler_, td_cache_, max_attempts));
}

// static
std::string DecoyGenerator::shuffleDigest_(const std::vector<AASequence>& peptides, Math::RandomShuffler& shuffler,
                                           std::unordered_map<std::string, std::string>& cache, const int max_attempts)
{
  std::string protein_shuffled;
  for (Size i = 0; i < peptides.size(); ++i)
  {
    const std::string peptide_string = peptides[i].toUnmodifiedString();

    // add from cache if available
    bool cached(false);
    #pragma omp critical (td_cache_)
    {
      auto it = cache.find(peptide_string);
      if (it != cache.end())
      {
        protein_shuffled += it->second; // add if cached
        cached = true;
      }
    }
    if (cached) continue;

    // The enzymatic cutting site (last AA) of a peptide stays in place; a perfect shuffle then only matches there.
    // The last peptide of a protein has no cutting site, so it is fully shuffled and a perfect shuffle has no match.
    const bool is_last = (i + 1 == peptides.size());
    const Size n = peptide_string.size();
    std::string peptide_string_shuffled = peptide_string;
    const auto shuffle_end = is_last ? peptide_string_shuffled.end() : std::prev(peptide_string_shuffled.end());
    const double perfect_identity = is_last ? 0.0 : 1.0 / n + 1e-6;
    // Sequence identity is the larger fraction of matching AAs, compared forward and against the reversed decoy.
    // As all candidates have length n, a lower identity means a lower match count, so count matches only until
    // they reach the best (lowest) count so far: such a candidate cannot be better.
    Size lowest_matches = n; // identity 1.0
    std::string lowest_identity_string(peptide_string_shuffled);
    for (int attempt = 0; attempt < max_attempts; ++attempt) // try to find sequence with low identity
    {
      shuffler.portable_random_shuffle(peptide_string_shuffled.begin(), shuffle_end);
      Size match = 0, rev_match = 0;
      Size k = 0;
      for (; k < n && match < lowest_matches && rev_match < lowest_matches; ++k)
      {
        match += (peptide_string[k] == peptide_string_shuffled[k]);
        rev_match += (peptide_string[k] == peptide_string_shuffled[n - 1 - k]);
      }
      if (k < n || match >= lowest_matches || rev_match >= lowest_matches) continue; // not better
      lowest_matches = std::max(match, rev_match);
      lowest_identity_string = peptide_string_shuffled;
      if ((double) lowest_matches / n <= perfect_identity)
      {
        break; // found perfect shuffle
      }
    }
    protein_shuffled += lowest_identity_string;
    #pragma omp critical (td_cache_)
    {
      cache[peptide_string] = lowest_identity_string;
    }
  }
  return protein_shuffled;
}

// static
std::vector<AASequence> DecoyGenerator::digestForDecoy_(const AASequence& protein, const std::string& protease)
{
  // 'unspecific cleavage': no enzymatic termini to keep, and its digest is every subsequence of the protein, not a
  // partition of it. So the whole protein is used as one sequence, as for a non-specific search.
  if (protease == EnzymaticDigestion::UnspecificCleavage) return {protein};
  // The digestion is set up once per protease (and thread): setEnzyme compiles the cleavage regex, which cost more
  // than the digest itself when decoys are made peptide by peptide.
  thread_local std::unordered_map<std::string, ProteaseDigestion> digestions;
  auto it = digestions.find(protease);
  if (it == digestions.end())
  {
    ProteaseDigestion ed;
    ed.setMissedCleavages(0); // decoys are generated between all cutting sites
    ed.setEnzyme(protease); // throws for an unknown protease (nothing is cached then)
    ed.setSpecificity(EnzymaticDigestion::SPEC_FULL);
    it = digestions.emplace(protease, std::move(ed)).first;
  }
  std::vector<AASequence> peptides;
  it->second.digest(protein, peptides);
  return peptides;
}
