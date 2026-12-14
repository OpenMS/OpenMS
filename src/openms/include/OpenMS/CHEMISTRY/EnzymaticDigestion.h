// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow, Xiao Liang $
// $Authors: Marc Sturm, Chris Bielow, Jeremi Maciejewski $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CHEMISTRY/DigestionEnzyme.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/DATASTRUCTURES/RegularExpression.h>
#include <array>
#include <functional>          // for std::function
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace OpenMS
{

  /**
     @brief Class for the enzymatic digestion of sequences

     Digestion can be performed using simple regular expressions,
     e.g. [KR] | [^P]
     for trypsin. Also missed cleavages can be modeled, i.e. adjacent peptides are not cleaved
     due to enzyme malfunction/access restrictions. If @em n missed cleavages are given, all possible resulting
     peptides (cleaved and uncleaved) with up to @em n missed cleavages are returned.
     Thus @b no random selection of just @em n specific missed cleavage sites is performed.

     @see ProteaseDigestion for functionality specific to protein digestion.

     @ingroup Chemistry
  */
  class OPENMS_DLLAPI EnzymaticDigestion
  {
  public:
    /// when querying for valid digestion products, this determines if the specificity of the two peptide ends is considered important
    enum Specificity
    { // note: the value of the first three items is important, since some engines just report the number of required termini (0, 1, 2)
      SPEC_NONE = 0, ///< no requirements on start / end
      SPEC_SEMI = 1, ///< semi specific, i.e., one of the two cleavage sites must fulfill requirements
      SPEC_FULL = 2, ///< fully enzyme specific, e.g., tryptic (ends with KR, AA-before is KR), or peptide is at protein terminal ends
      SPEC_UNKNOWN = 3,
      SPEC_NOCTERM = 8, ///< no requirements on CTerm (currently not supported in the class)
      SPEC_NONTERM = 9, ///< no requirements on NTerm (currently not supported in the class)
      SIZE_OF_SPECIFICITY = 10
    };
    /// Names of the Specificity
    static const std::string NamesOfSpecificity[SIZE_OF_SPECIFICITY];

    /// Name for no cleavage
    static const std::string NoCleavage;

    /// Name for unspecific cleavage
    static const std::string UnspecificCleavage;

    /**
      @brief A cleavage rule of the form "(?<=[KRX])" or "(?<=[KRX])(?!P)", as most enzymes of Enzymes.xml spell theirs

      Cleaves after a residue of @p after unless the next residue is in @p not_before. tokenize_() (and the digest of
      FragmentIndex) apply such a rule by hand instead of running the regular expression: faster, and a regex search
      takes a block from boost's process-wide memory cache, which the threads of a parallel caller contend for.
    */
    struct OPENMS_DLLAPI SimpleCleavageRule
    {
      std::array<bool, 256> after{};      ///< residues N-terminal of a cleavage site
      std::array<bool, 256> not_before{}; ///< residues C-terminal of a site that prevent the cleavage

      /// Whether the rule cleaves between @p nterm and @p cterm, the residues before and after the site
      bool cleavesBetween(char nterm, char cterm) const
      {
        return after[static_cast<unsigned char>(nterm)] && !not_before[static_cast<unsigned char>(cterm)];
      }

      /**
        @brief The rule of @p regex if it is exactly "(?<=[" + A-Z letters + "])", optionally followed by "(?!" + one A-Z letter + ")"

        Every other pattern (e.g. "()", "(?<=[A-Z])", the lookahead rules of Asp-N, "(?<=[HKRX][PX])(?!P)") yields
        std::nullopt and is left to the regular expression.
      */
      static std::optional<SimpleCleavageRule> parse(const std::string& regex);
    };

    /// Default constructor
    EnzymaticDigestion();

    /// Copy constructor
    EnzymaticDigestion(const EnzymaticDigestion& rhs);

    /// Assignment operator
    EnzymaticDigestion& operator=(const EnzymaticDigestion& rhs);

    /// Destructor
    virtual ~EnzymaticDigestion();

    /// Returns the number of missed cleavages for the digestion
    Size getMissedCleavages() const;

    /// Sets the number of missed cleavages for the digestion (default is 0). This setting is ignored when log model is used.
    void setMissedCleavages(Size missed_cleavages);

    /// Returns the enzyme for the digestion
    std::string getEnzymeName() const;

    /// Sets the enzyme for the digestion
    virtual void setEnzyme(const DigestionEnzyme* enzyme);

    /// Returns the specificity for the digestion
    Specificity getSpecificity() const;

    /// Sets the specificity for the digestion (default is SPEC_FULL).
    void setSpecificity(Specificity spec);

    /// convert spec string name to enum
    /// returns SPEC_UNKNOWN if @p name is not valid
    static Specificity getSpecificityByName(const std::string& name);

    /**
       @brief Performs the enzymatic digestion of an unmodified sequence.

       By returning only references into the original string this is very fast.

       @param[in] sequence Sequence to digest
       @param[out] output Digestion products
       @param[in] min_length Minimal length of reported products
       @param[in] max_length Maximal length of reported products (0 = no restriction)
       @return Number of discarded digestion products (which are not matching length restrictions)
       */
    Size digestUnmodified(const std::string_view& sequence, std::vector<std::string_view>& output, Size min_length = 1, Size max_length = 0) const;

    /**
     @brief Performs the enzymatic digestion of an unmodified sequence.

     By returning only positions into the original string this is very fast and compared to the std::string_view output
     version of this function it is independent of the original sequence. Can be used for matching products to
     determine e.g. missing ones. @todo could be set of pairs.

     @param[in] sequence Sequence to digest
     @param[out] output Digestion products as vector of pairs of start and end positions
     @param[in] min_length Minimal length of reported products
     @param[in] max_length Maximal length of reported products (0 = no restriction)
     @return Number of discarded digestion products (which are not matching length restrictions)
     */
    Size digestUnmodified(const std::string_view& sequence, std::vector<std::pair<Size, Size>>& output, Size min_length = 1, Size max_length = 0) const;

    /**
    @brief Is the peptide fragment starting at position @p pep_pos with length @p pep_length within the sequence @p protein generated by the current enzyme?

    Checks if peptide is a valid digestion product of the enzyme, taking into account specificity and the MC flag provided here.

    @param[in] protein Protein sequence
    @param[in] pep_pos Starting index of potential peptide
    @param[in] pep_length Length of potential peptide
    @param[in] ignore_missed_cleavages Do not compare MC's of potential peptide to the maximum allowed MC's
    @return True if peptide has correct n/c terminals (according to enzyme, specificity and missed cleavages)
    */
    bool isValidProduct(const std::string& protein, int pep_pos, int pep_length, bool ignore_missed_cleavages = true) const;

    /**
       @brief Counts the number of internal cleavage sites (missed cleavages) in a protein sequence.
       @param[in] sequence Sequence
       @return Number of internal cleavage sites (= missed cleavages in the sequence)
    */
    Size countInternalCleavageSites(const std::string& sequence) const;

    /**
       @brief Filter based on the number of missed cleavages.

       @param[in] sequence Unmodified (!) amino acid sequence to check.
       @param[in] filter A predicate that takes as parameter the number of missed cleavages in the sequence and returns true if the sequence should be filtered out.
       @return Whether the sequence should be filtered out.
     */
    bool filterByMissedCleavages(const std::string& sequence, const std::function<bool(const Int)>& filter) const;


  protected:
    /**
      @brief supports functionality for ProteaseDigestion as well (which is deeply weaved into the function)
             To avoid code duplication, this is stored here and called by wrappers.
             Do not duplicate the code, just for the sake of semantics (unless we can come up with a clean separation)
             Note: the overhead of allow_nterm_protein_cleavage and allow_random_asp_pro_cleavage is marginal; the main runtime is spend during tokenize_()
    */
    bool isValidProduct_(const std::string& sequence,
                         int pos,
                         int length,
                         bool ignore_missed_cleavages,
                         bool allow_nterm_protein_cleavage,
                         bool allow_random_asp_pro_cleavage) const;
    /**
      @brief Digests the sequence using the enzyme's regular expression

      The resulting split positions include @p start as first position, but not end.
      If start is negative, it is reset to zero.
      If end is negative or beyond @p sequence's size(), it is set to size().
      All returned positions are relative to the full @p sequence.

      Returned positions include @p start and any positions between start and end matching the regex.

      @param[in] sequence ...
      @param[in] start Start digestion after this point
      @param[in] end Past-the-end index into @p sequence
      @return Cleavage positions (this includes @p start, but not @p end)
     */
    std::vector<int> tokenize_(const std::string& sequence, int start = 0, int end = -1) const;

    /**
      @brief Generates semi-specific digestion products

      Function handling semi-specific digestion (specificity_ == Specificity::SPEC_SEMI).
      It is intended for calling after tokenizing and missed cleavages variants generation.
      Fully-specific variants are skipped.
      Also generates semi-specific variants with missed cleavages.

      @param[in] cleavage_positions A (sorted!) vector of cleavage positions, as returned by tokenize_(). First and last cleavage should be sequence termini.
      @param[out] output A vector into which produced variants are emplaced.
      @param[in] min_length Minimal length of reported products
      @param[in] max_length Maximal length of reported products

      @return number of digestion products NOT matching the length restrictions.
      @throw Exception::InvalidValue if number of cleavage_positions is smaller than 2 (at least sequence termini are required).
      @throw Exception::Precondition if vector cleavage_positions is not sorted.
    */
    Size semiSpecificDigestion_(const std::vector<int>& cleavage_positions, std::vector<std::pair<Size, Size>>& output, Size min_length = 0, Size max_length = -1) const;

    /**
       @brief Helper function for digestUnmodified()

       This function implements digestUnmodified() starting from the result of tokenize_().
       The separation enables derived classes to modify the result of tokenize_() during the in-silico digestion.

       @return number of digestion products NOT matching the length restrictions
    */
    Size digestAfterTokenize_(const std::vector<int>& fragment_positions, const std::string_view& sequence, std::vector<std::string_view>& output, Size min_length = 0, Size max_length = -1) const;
    /// As above, with the products as (start, length) pairs
    Size digestAfterTokenize_(const std::vector<int>& fragment_positions, const std::string_view& sequence, std::vector<std::pair<Size, Size>>& output, Size min_length = 0, Size max_length = -1) const;

    /**
       @brief Counts the number of missed cleavages in a sequence fragment

       @param[in] cleavage_positions Positions of cleavage in protein as obtained from tokenize_()
       @param[in] seq_start Index into sequence
       @param[in] seq_end Past-the-end index into sequence
       @return number of missed cleavages of peptide
    */
    Size countMissedCleavages_(const std::vector<int>& cleavage_positions, Size seq_start, Size seq_end) const;

    /// Number of missed cleavages
    Size missed_cleavages_;

    /// Used enzyme
    const DigestionEnzyme* enzyme_;
    /// Regex for tokenizing (huge speedup by making this a member instead of stack object in tokenize_())
    RegularExpression re_; ///< cleavage pattern of enzyme_ (RegularExpression is itself a pimpl)
    /// The pattern of re_ as a SimpleCleavageRule where it is one (tokenize_() then does without the regex); set with re_ in setEnzyme()
    std::optional<SimpleCleavageRule> simple_rule_;

    /// specificity of enzyme
    Specificity specificity_;

  private:
    /// tokenize_() on a view, without copying the sequence; tokenize_() forwards to it (a distinct name, so that
    /// tokenize_() stays callable with a string literal or a const char*)
    std::vector<int> tokenizeView_(std::string_view sequence, int start, int end) const;

    /// The body of both digestUnmodified() overloads: clears @p output, then appends make(start, length) for every product
    template <typename T, typename Make>
    Size digestUnmodified_(std::string_view sequence, std::vector<T>& output, Size min_length, Size max_length, Make make) const;
  };

} // namespace OpenMS
