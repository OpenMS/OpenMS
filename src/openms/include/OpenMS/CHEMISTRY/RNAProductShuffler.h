// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Samuel Wein $
// $Authors: Samuel Wein $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/CHEMISTRY/DigestionEnzymeRNA.h>
#include <OpenMS/CHEMISTRY/NASequence.h>
#include <OpenMS/CHEMISTRY/RNaseDigestion.h>

#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace OpenMS
{
/**
  @brief Per-product shuffling of RNA sequences, for RNA decoys (DecoyDatabase, method 'shuffle_products') and for
  NucleicAcidSearchEngine's background search ('background:enable').

  Unlike a shuffle of the whole sequence, a per-product shuffle keeps shared oligos shared: target sequences that
  share a digestion product (e.g. tRNA isodecoders) get decoys that share its shuffle, so the numbers of distinct target
  and decoy oligos stay balanced. Shuffles that equal a target oligo or another known RNA oligo can be avoided via the
  'forbidden' callbacks.

  Sequences are handled one digestion product at a time (the products of a digestion without missed cleavages, which
  tile the sequence). A shuffle permutes the movable residues of a product. Fixed are the last residue, residues with a
  terminal-only specificity, and the residues at both ends of the product that the enzyme's cleavage patterns read (for
  RNase T1 the 3' G; for mazF, which cuts before ACA, the first three residues): with m 'cuts after' and k 'cuts before'
  patterns that are not '.*', the first m - 1 + k and the last m + k - 1 residues, so that no cleavage site that reads
  residues of a neighboring product can arise either. Shuffles that create a cleavage site inside the product are
  rejected. A shuffled product therefore digests like the original, and a sequence rewritten product by product digests
  into the rewritten products (and their missed-cleavage combinations).

  Shuffles are deterministic: they depend only on the seed and the product. rewrite() gives the same product the same
  replacement in every sequence, so that sequences sharing products (e.g. tRNA isodecoders) share their rewritten
  products, as the originals do, and the numbers of distinct original and rewritten products stay balanced.
  Replacements of products of at least min_length residues never repeat.

  rewrite() also checks the products that a search with missed cleavages makes from the rewritten sequences
  (combinations of consecutive products, including ones assembled from products shorter than min_length) and
  changes the shuffles of their components to remove forbidden ones and collisions between distinct original oligos
  (see rewrite()). Repairs are bounded; unresolved collisions are reported by failedCombinations().

  Products are compared by key(): the residues (with modifications) without terminal modifications.
*/
class OPENMS_DLLAPI RNAProductShuffler
{
public:
  /**
    @param enzyme The RNase; not 'unspecific cleavage', whose products overlap
    @param min_length Products shorter than this are not searched on their own: rewrite() replaces them only with
    'shuffle_short', and never checks them against 'forbidden' on their own
    @param seed Seed of the shuffles

    @throws Exception::IllegalArgument for 'unspecific cleavage'
  */
  RNAProductShuffler(const DigestionEnzymeRNA& enzyme, Size min_length, std::uint64_t seed);

  /// The residues of @p oligo without terminal modifications, as a string
  static std::string key(const NASequence& oligo);

  /// Keys of the searchable products of @p sequence: products and combinations of up to @p missed_cleavages + 1
  /// consecutive products, with at least min_length residues
  std::vector<std::string> productKeys(const std::string& sequence, Size missed_cleavages = 0) const;

  /**
    @brief A shuffle of @p product whose key is not forbidden (by @p forbidden or by an earlier replacement of rewrite())

    @p product is a digestion product; if it contains cleavage sites, they stay where they are.

    Draws up to @p max_tries permutations of the movable residues, in an order that depends only on the seed and the
    product, and returns the (@p skip + 1)-th that qualifies (differs from @p product and has the same cleavage sites).
    Returns std::nullopt if there is none (e.g. fewer than two different movable residues).
  */
  std::optional<NASequence> shuffleProduct(const NASequence& product, const std::function<bool(const std::string&)>& forbidden,
                                           Size max_tries = 200, Size skip = 0) const;

  /**
    @brief @p sequences with products replaced by shuffles (shuffleProduct() with up to setMaxTries() tries)

    - Products of at least min_length residues for which @p select is true are replaced by a shuffle that is not
      @p forbidden (shuffleProduct()). A product without a qualifying shuffle stays as it is (counted in failed()).
    - With @p shuffle_short, products shorter than min_length are shuffled as well (they are searched only as part of
      missed-cleavage products, e.g. across a modified G that RNase T1 does not cut).
    - Then the combinations of up to @p missed_cleavages + 1 consecutive products of every rewritten sequence with at
      least min_length residues are checked against @p forbidden. The component products of forbidden ones (also
      products that were not selected) then try other shuffles (up to 20 further qualifying ones; a product shorter
      than min_length may also stay as it is), and keep the one that leaves the fewest forbidden combinations around
      its occurrences, provided it removes some and makes no new one. Distinct original searchable products must not
      share a rewritten key; identical originals may share it. The same repair checks both constraints, including
      products assembled from short components. Each product keeps one replacement in all sequences. This repeats
      until nothing improves or the repair budget is exhausted. Remaining forbidden or non-unique searchable windows
      are counted in failedCombinations(); bounded repair cannot guarantee that every collision is resolved.

    A product keeps its replacement across calls. Terminal modifications of the sequences are kept.
  */
  std::vector<std::string> rewrite(const std::vector<std::string>& sequences, const std::function<bool(const std::string&)>& select,
                                   const std::function<bool(const std::string&)>& forbidden, bool shuffle_short = false,
                                   Size missed_cleavages = 0);

  /// rewrite() of a single sequence
  std::string rewrite(const std::string& sequence, const std::function<bool(const std::string&)>& select,
                      const std::function<bool(const std::string&)>& forbidden, bool shuffle_short = false, Size missed_cleavages = 0)
  {
    return rewrite(std::vector<std::string>{sequence}, select, forbidden, shuffle_short, missed_cleavages).front();
  }

  /// Number of distinct products of at least min_length residues that rewrite() replaced
  Size rewritten() const { return rewritten_; }

  /// Number of distinct products of at least min_length residues that rewrite() had to replace but could not
  Size failed() const { return failed_; }

  /// Number of searchable windows still forbidden or shared by distinct originals after the last rewrite()
  Size failedCombinations() const { return failed_combinations_; }

  /// Keys of the distinct products that rewrite() selected but could not replace (sorted)
  std::vector<std::string> failedProducts() const;

  /// Maximum number of shuffles that rewrite() tries per product (default: 200)
  void setMaxTries(Size max_tries) { max_tries_ = max_tries; }

private:
  std::vector<NASequence> products_(const NASequence& sequence) const;

  /// Positions of the residues of @p product that a shuffle may move
  std::vector<Size> movable_(const NASequence& product) const;

  /// The state of one distinct product in rewrite()
  struct Choice_
  {
    NASequence product;
    bool movable = false;      ///< at least two movable residues
    bool decided = false;      ///< select/shuffle_short evaluated
    bool active = false;       ///< to be replaced
    std::optional<NASequence> replacement;
  };

  RNaseDigestion digestor_;
  Size fixed_head_ = 0; ///< residues at the 5' end of a product that stay in place
  Size fixed_tail_ = 1; ///< residues at the 3' end of a product that stay in place
  Size min_length_;
  std::uint64_t seed_;
  std::map<std::string, Choice_> choices_;
  std::set<std::string> used_;
  Size rewritten_ = 0;
  Size failed_ = 0;
  Size failed_combinations_ = 0;
  Size max_tries_ = 200;
};
} // namespace OpenMS
