// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow, Xiao Liang $
// $Authors: Marc Sturm, Chris Bielow, Jeremi Maciejewski $
// --------------------------------------------------------------------------

#include "../DATASTRUCTURES/RegularExpressionInternal.h"
#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <algorithm>
#include <boost/regex.hpp>

using namespace std;

namespace OpenMS
{
  using Internal::RegularExpressionAccess;
  const std::string EnzymaticDigestion::NamesOfSpecificity[] = {"none", "semi", "full", "unknown", "unknown", "unknown", "unknown", "unknown", "no-cterm", "no-nterm"};
  const std::string EnzymaticDigestion::NoCleavage = "no cleavage";
  const std::string EnzymaticDigestion::UnspecificCleavage = "unspecific cleavage";

  EnzymaticDigestion::EnzymaticDigestion() :
      missed_cleavages_(0),
      enzyme_(ProteaseDB::getInstance()->getEnzyme("Trypsin")), // @TODO: keep trypsin as default?
      re_(enzyme_->getRegEx()),
      simple_rule_(SimpleCleavageRule::parse(enzyme_->getRegEx())),
      specificity_(SPEC_FULL)
  {
  }

  EnzymaticDigestion::EnzymaticDigestion(const EnzymaticDigestion& rhs) = default;

  EnzymaticDigestion& EnzymaticDigestion::operator=(const EnzymaticDigestion& rhs) = default;

  EnzymaticDigestion::~EnzymaticDigestion() = default;

  Size EnzymaticDigestion::getMissedCleavages() const
  {
    return missed_cleavages_;
  }

  void EnzymaticDigestion::setMissedCleavages(Size missed_cleavages)
  {
    missed_cleavages_ = missed_cleavages;
  }

  void EnzymaticDigestion::setEnzyme(const DigestionEnzyme* enzyme)
  {
    enzyme_ = enzyme;
    re_.assign(enzyme_->getRegEx());
    simple_rule_ = SimpleCleavageRule::parse(enzyme_->getRegEx());
  }

  std::optional<EnzymaticDigestion::SimpleCleavageRule> EnzymaticDigestion::SimpleCleavageRule::parse(const std::string& regex)
  {
    const auto is_letter = [](char c) { return c >= 'A' && c <= 'Z'; };
    SimpleCleavageRule rule;
    if (regex.compare(0, 5, "(?<=[") != 0) return std::nullopt;
    size_t i = 5;
    for (; i < regex.size() && is_letter(regex[i]); ++i) rule.after[static_cast<unsigned char>(regex[i])] = true;
    if (i == 5 || regex.compare(i, 2, "])") != 0) return std::nullopt;
    i += 2;
    if (i == regex.size()) return rule;
    if (regex.size() != i + 5 || regex.compare(i, 3, "(?!") != 0 || !is_letter(regex[i + 3]) || regex[i + 4] != ')') return std::nullopt;
    rule.not_before[static_cast<unsigned char>(regex[i + 3])] = true;
    return rule;
  }

  std::string EnzymaticDigestion::getEnzymeName() const
  {
    return enzyme_->getName();
  }

  EnzymaticDigestion::Specificity EnzymaticDigestion::getSpecificityByName(const std::string& name)
  {
    const auto it = std::find(std::begin(NamesOfSpecificity), std::end(NamesOfSpecificity), name);
    return it == std::end(NamesOfSpecificity) ? SPEC_UNKNOWN : Specificity(it - std::begin(NamesOfSpecificity));
  }

  EnzymaticDigestion::Specificity EnzymaticDigestion::getSpecificity() const
  {
    return specificity_;
  }

  void EnzymaticDigestion::setSpecificity(Specificity spec)
  {
    specificity_ = spec;
  }

  std::vector<int> EnzymaticDigestion::tokenize_(const std::string& sequence, int start, int end) const
  {
    std::vector<int> positions;
    // set proper boundaries
    start = std::max(0, start);
    if (end < 0 || end > (int)sequence.size())
      end = (int)sequence.size();

    if (simple_rule_) // Trypsin, Lys-C, Chymotrypsin, ...: the rule by hand
    {
      // Exactly the tokens the regular expression gives: a token starts after every residue of the rule's set inside
      // the range unless the next residue blocks it; the lookbehind cannot see before 'start', and a boundary at 'end'
      // starts no token (EnzymaticDigestion_test pins this against the regex path for every enzyme with such a rule).
      if (start < end) positions.push_back(start);
      for (int i = start + 1; i < end; ++i)
      {
        if (simple_rule_->cleavesBetween(sequence[i - 1], sequence[i])) positions.push_back(i);
      }
      return positions;
    }
    // test the pattern the regex path below compiles, i.e. re_, not enzyme_->getRegEx() (#10807)
    if (re_.str() == "()") // "no cleavage"
    {
      positions.push_back(start);
      return positions;
    }
    // first push 'start' (usually 0), then all the real cleavage sites
    // std::string iterators, not const char*: the const char* instantiation of the boost matcher measured ~5% slower
    // here (Asp-N digestion, see #11128)
    for (boost::sregex_token_iterator i(sequence.begin() + start, sequence.begin() + end, RegularExpressionAccess::get(re_), -1), j; i != j; ++i)
    {
      positions.push_back(start);
      start += (int)i->length();
    }
    return positions;
  }

  Size EnzymaticDigestion::semiSpecificDigestion_(const std::vector<int>& cleavage_positions, std::vector<std::pair<Size, Size>>& output, Size min_length, Size max_length) const
  {
    // Too few cleavage sites - should be at least sequence start and end
    if (cleavage_positions.size() < 2)
    {
      std::string value(cleavage_positions.begin(), cleavage_positions.end());
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        std::string("Too few cleavage positions - at least sequence start and end positions are required."), value);
    }

    // cleavage_positions has to be sorted
    if (! is_sorted(cleavage_positions.begin(), cleavage_positions.end()))
    {
      throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        std::string("Vector of cleavage positions (cleavage_positions) is not sorted, but it should be."));
    }

    const int mc = missed_cleavages_;
    Size wrong = 0;

    // For every position, add an "extension" of it until next cleavage, in both directions.
    // This is done by iterating through sequence from both ends at the same time.
    // Warning: cleavage_positions array has to be sorted.
    // Warning: this assumes first and last cleavages to be sequence termini.

    const int first_c = cleavage_positions.front(); // First cleavage
    const int last_c = cleavage_positions.back(); // Last cleavage
    const int lgth = last_c - first_c;

    // Lambda checking min & max conditions and adding to output as (start, end) pairs.
    // NOTE: ProteaseDigestion::digest also calls semiSpecificDigestion_ and uses (start, end).
    // EnzymaticDigestion::digestUnmodified callers convert to their own convention at the call site.
    auto variant = [&output, &wrong, min_length, max_length](Size x, Size y)
    {
      if (min_length <= y - x &&
          max_length >= y - x)
      {
        output.emplace_back(x, y);
      } else ++wrong;
    };

    auto fwd = cleavage_positions.cbegin();
    auto bwd = cleavage_positions.crbegin(); // Reverse iterator!
    ++fwd; ++bwd;
    // Iterate from both sides of sequence (by calculating shift from start/end)
    for (int shift = 1;shift < lgth;++shift)
    {
      // Forward position is not a cleavage site
      if (first_c+shift != *fwd)
      {
        // For every cleavage site ahead try to add variant extented until it.
        for (int i = 0; i <= mc; ++i) // 1 cleavage is always included
        {
          variant(first_c + shift, *(fwd+i)); // Extend until current cleavage
          if (*(fwd+i) == last_c) break; // This was the last cleavage
        }
      } else ++fwd; // Prepare for encountering next cleavage site

      // Backwards position
      if (last_c - shift != *bwd)
      {
        for (int i = 0; i <= mc; ++i)
        {
          variant(*(bwd+i), last_c - shift); // Reverse iterator!
          if (*(bwd+i) == first_c) break;
        }
      } else ++bwd;
    }

    return wrong;
  }

  Size EnzymaticDigestion::countInternalCleavageSites(const std::string& sequence) const
  {
    return tokenize_(sequence).size() - 1;
  }

  bool EnzymaticDigestion::isValidProduct(const std::string& sequence, int pos, int length, bool ignore_missed_cleavages) const
  {
    return isValidProduct_(sequence, pos, length, ignore_missed_cleavages, false, false);
  }

  bool EnzymaticDigestion::filterByMissedCleavages(const std::string& sequence, const std::function<bool(Int)>& filter) const
  {
    return filter(countInternalCleavageSites(sequence));
  }

  bool EnzymaticDigestion::isValidProduct_(const std::string& sequence, int pos, int length, bool ignore_missed_cleavages, bool allow_nterm_protein_cleavage, bool allow_random_asp_pro_cleavage) const
  {
    // for XTandem specific rules (see https://github.com/OpenMS/OpenMS/issues/2497)
    // M or MX at the N-terminus might have been cleaved off
    if (allow_nterm_protein_cleavage && (pos <= 2) && (sequence[0] == 'M'))
    { // reset the peptide to full length on N-terminus
      length += pos;
      pos = 0;
    }
    const int seq_size = (int)sequence.size();
    if (pos >= seq_size)
    {
      OPENMS_LOG_WARN << "Warning: start of fragment (" << pos << ") is beyond end of sequence '" << sequence << "'!" << endl;
      return false;
    }
    if (pos + length > seq_size)
    {
      OPENMS_LOG_WARN << "Warning: end of fragment (" << (pos + length) << ") is beyond end of sequence '" << sequence << "'!" << endl;
      return false;
    }
    if (length == 0 || sequence.empty())
    {
      OPENMS_LOG_WARN << "Warning: fragment and sequence must not be empty!" << endl;
      return false;
    }

    // ignore specificity and missed cleavage settings for unspecific cleavage
    if (enzyme_->getName() == UnspecificCleavage)
    {
      return true;
    }

    const int end = pos + length; // past-the-end index into sequence of last fragment position

    if (specificity_ == SPEC_NONE)
    { // we don't care about terminal ends
      if (ignore_missed_cleavages)
        return true;
      // tokenize_ is really slow, so reduce work by working on substring:
      const std::vector<int> cleavage_positions = tokenize_(sequence, pos, end); // has 'pos' as first site
      return (cleavage_positions.size() - 1) <= missed_cleavages_;
    }

    if (specificity_ == SPEC_FULL && enzyme_->getName() == NoCleavage && allow_random_asp_pro_cleavage == false)
    { // we want them to be exactly match
      return pos == 0 && (int)sequence.size() == end;
    }

    // either SPEC_SEMI or SPEC_FULL
    // tokenize_ is really slow, so reduce work by working on substring with +-2 chars margin:
    const std::vector<int> cleavage_positions = tokenize_(sequence, pos - 2, end + 2); // has max(0,pos-2) as first site

    // left end (N-term for peptides): '0' is included in cleavage_positions, so starting fragments will be found as well;
    // otherwise pos > 0, so [pos-1] is valid
    const bool spec_n = std::find(cleavage_positions.begin(), cleavage_positions.end(), pos) != cleavage_positions.end()
                        || (allow_random_asp_pro_cleavage && sequence[pos - 1] == 'D' && sequence[pos] == 'P');
    // right end (C-term for peptides): a full length match (end of sequence is not in cleavage_positions), or a
    // cleavage site (search from rbegin() since we expect this to be the correct hit)
    const bool spec_c = end == seq_size
                        || std::find(cleavage_positions.rbegin(), cleavage_positions.rend(), end) != cleavage_positions.rend()
                        || (allow_random_asp_pro_cleavage && sequence[end - 1] == 'D' && sequence[end] == 'P');

    if ((spec_n && spec_c) ||                                // full spec
        ((specificity_ == SPEC_SEMI) && (spec_n || spec_c))) // semi spec
    {
      if (ignore_missed_cleavages)
      {
        return true;
      }
      return countMissedCleavages_(cleavage_positions, pos, end) <= missed_cleavages_;
    }

    return false;
  }

  Size EnzymaticDigestion::countMissedCleavages_(const std::vector<int>& cleavage_positions, Size seq_start, Size seq_end) const
  {
    // count MCs within fragment borders
    return std::count_if(cleavage_positions.begin(), cleavage_positions.end(),
                         [seq_start, seq_end](int pos) { return (int)seq_start < pos && pos < (int)seq_end; });
  }

  namespace
  {
    /// The products of digestAfterTokenize_(): calls emit(start, length) for every product within the length
    /// restrictions, with 0, 1, ... @p missed_cleavages missed cleavages, and returns the number of the others
    template <typename Emit>
    Size digestPositions(const std::vector<int>& fragment_positions, Size sequence_size, Size missed_cleavages, Size min_length, Size max_length, Emit emit)
    {
      const Size count = fragment_positions.size();
      Size wrong_size(0);
      // adds the product (start, length) if it matches the length restrictions
      auto add = [&](Size start, Size length)
      {
        if (length >= min_length && length <= max_length)
        {
          emit(start, length);
        }
        else
        {
          ++wrong_size;
        }
      };

      // no cleavage sites? return full string
      if (count == 0)
      {
        if (sequence_size >= min_length && sequence_size <= max_length)
        {
          emit(0, sequence_size);
        }
        return wrong_size;
      }

      for (Size i = 0; i <= missed_cleavages && i < count; ++i)
      {
        for (Size j = 1; j < count - i; ++j)
        {
          add(fragment_positions[j - 1], fragment_positions[j + i] - fragment_positions[j - 1]);
        }
        // add last cleavage product (need to add because end is not a cleavage site)
        add(fragment_positions[count - i - 1], sequence_size - fragment_positions[count - i - 1]);
      }
      return wrong_size;
    }
  } // namespace

  Size EnzymaticDigestion::digestAfterTokenize_(const std::vector<int>& fragment_positions, const std::string_view& sequence, std::vector<std::pair<Size, Size>>& output, Size min_length,
                                                Size max_length) const
  {
    return digestPositions(fragment_positions, sequence.size(), missed_cleavages_, min_length, max_length,
                           [&output](Size start, Size length) { output.emplace_back(start, length); });
  }

  Size EnzymaticDigestion::digestAfterTokenize_(const std::vector<int>& fragment_positions, const std::string_view& sequence, std::vector<std::string_view>& output, Size min_length, Size max_length) const
  {
    return digestPositions(fragment_positions, sequence.size(), missed_cleavages_, min_length, max_length,
                           [&output, &sequence](Size start, Size length) { output.push_back(sequence.substr(start, length)); });
  }

  template <typename T, typename Make>
  Size EnzymaticDigestion::digestUnmodified_(std::string_view sequence, std::vector<T>& output, Size min_length, Size max_length, Make make) const
  {
    // initialization
    output.clear();

    // disable max length filter by setting to maximum length
    if (max_length == 0 || max_length > sequence.size())
    {
      max_length = sequence.size();
    }

    // Sequence too short to yield any peptides — also guards against unsigned underflow below.
    // Important for immunopeptidomics-style non-specific digestion of FASTA files that contain
    // very short entries (signal peptides, fragments, ORF stubs).
    // An empty sequence needs an explicit check of its own: for min_length == 0 (a valid value, e.g. FragmentIndex's
    // 'peptide:min_size'), "sequence.size() < min_length" does not fire, the SPEC_NONE loop below would emit empty
    // products, and SPEC_SEMI's call into semiSpecificDigestion_() would throw "Too few cleavage positions", which is
    // UB inside an OpenMP parallel region.
    if (sequence.empty() || sequence.size() < min_length)
    {
      return 0;
    }

    // Non-specific / unspecific cleavage:
    // Every site is a cutting position. All substrings of length min_length..max_length are generated.
    // This is the canonical immunopeptidomics path (e.g. HLA-I 8..12mers).
    // Two equivalent ways to enable it:
    //   - enzyme set to "unspecific cleavage" (any specificity), or
    //   - any enzyme with specificity_ == SPEC_NONE.
    if (enzyme_->getName() == UnspecificCleavage || specificity_ == SPEC_NONE)
    {
      output.reserve(sequence.size() * (max_length - min_length + 1));
      for (Size i = 0; i <= sequence.size() - min_length; ++i)
      {
        const Size right = std::min(i + max_length, sequence.size());
        for (Size j = i + min_length; j <= right; ++j)
        {
          output.push_back(make(i, j - i));
        }
      }
      return 0;
    }

    // naive cleavage sites — fully-specific products + missed cleavages
    std::vector<int> fragment_positions = tokenize_(std::string(sequence));
    Size wrong_size = digestPositions(fragment_positions, sequence.size(), missed_cleavages_, min_length, max_length,
                                      [&](Size start, Size length) { output.push_back(make(start, length)); });

    // Semi-specific: in addition to the fully-specific products above, generate variants
    // where one terminus is a non-cleavage site. semiSpecificDigestion_() returns (start, end)
    // pairs (matching ProteaseDigestion convention), converted here to (start, length).
    if (specificity_ == SPEC_SEMI)
    {
      fragment_positions.push_back(static_cast<int>(sequence.size()));
      std::vector<std::pair<Size, Size>> semi_pairs;
      wrong_size += semiSpecificDigestion_(fragment_positions, semi_pairs, min_length, max_length);
      for (const auto& p : semi_pairs)
      {
        output.push_back(make(p.first, p.second - p.first));
      }
    }

    return wrong_size;
  }

  Size EnzymaticDigestion::digestUnmodified(const std::string_view& sequence, std::vector<std::string_view>& output, Size min_length, Size max_length) const
  {
    return digestUnmodified_(sequence, output, min_length, max_length,
                             [sequence](Size start, Size length) { return sequence.substr(start, length); });
  }

  Size EnzymaticDigestion::digestUnmodified(const std::string_view& sequence, std::vector<std::pair<Size, Size>>& output, Size min_length, Size max_length) const
  {
    return digestUnmodified_(sequence, output, min_length, max_length,
                             [](Size start, Size length) { return std::pair<Size, Size>(start, length); });
  }

} // namespace OpenMS
