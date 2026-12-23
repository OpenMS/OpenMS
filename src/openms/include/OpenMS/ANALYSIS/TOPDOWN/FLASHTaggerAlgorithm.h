// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHDeconvAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHGappedTaggerAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/MassLadderAlgorithm.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/METADATA/ProteinHit.h>
#include <cstdint>
#include <iomanip>
#include <iostream>

namespace OpenMS
{
/**
@brief FLASHTagger: candidate generation for Top Down proteomics, the one entry point for every candidate source of FLASHTnT.
 Sequence tags are generated on a deconvolved spectrum (DeconvolvedSpectrum instance) quickly in the descending order of
 scores. The typical length of a tag ranges from 3 to 5 (user specified) and the tags are used to
 filter out protein candidates from the input fasta entries.
 The other candidate sources are owned here as well: mass ladders (terminal, precursor-anchored and sliding ladders,
 MassLadderAlgorithm; getMassLadders, and getReverseMassLadders for the reversed-sequence decoys of the sliding ladders) and gapped
 tags (FLASHGappedTaggerAlgorithm; getGappedTagger). They are database indexes, built once per search and searched per spectrum; they
 are created on first use, so an instance that only tags spectra (run, fillTags) carries none of them, and a copy carries none.
@ingroup Topdown
*/

class OPENMS_DLLAPI FLASHTaggerAlgorithm : public DefaultParamHandler, public ProgressLogger
{
public:
  /// constructor
  FLASHTaggerAlgorithm();

  /// destructor
  ~FLASHTaggerAlgorithm() override = default;

  /// copy constructor: the parameters only; the candidate-source indexes (mass ladders, gapped tags) are not copied
  FLASHTaggerAlgorithm(const FLASHTaggerAlgorithm&);

  /// move constructor
  FLASHTaggerAlgorithm(FLASHTaggerAlgorithm&& other) = default;

  /// assignment operator: the parameters only (as the copy constructor); the candidate-source indexes are left as they are
  FLASHTaggerAlgorithm& operator=(const FLASHTaggerAlgorithm& other);

  /// the mass ladders (terminal, precursor-anchored and sliding ladders) of this search; created empty on first use, indexed by its
  /// buildIndex and searched with its search functions
  MassLadderAlgorithm& getMassLadders();

  /// the sliding ladders of the reversed target sequences, the decoys of the sliding-ladder source of native mode (native_ladder_decoys
  /// reverse); nullptr until createReverseMassLadders
  MassLadderAlgorithm* getReverseMassLadders();

  /// create (or recreate, empty) the sliding ladders of the reversed target sequences; returned for their buildIndex
  MassLadderAlgorithm& createReverseMassLadders();

  /// the gapped tags of this search; created with its default parameters on first use, set up by its setParameters and buildIndex
  FLASHGappedTaggerAlgorithm& getGappedTagger();

  /**
    @brief Generate the tags from the input deconvolved spectrum with given ppm tolerance
    @param[in] deconvolved_spectrum deconvolved spectrum from FLASHDeconv
    @param[in] ppm The acceptable ppm tolerance for mass

  */
  void run(const DeconvolvedSpectrum& deconvolved_spectrum, double ppm);

  /**
   *@brief Match the tags against protein sequences.
   * The maximum modification mass is used to skip protein sequences that do not match with
   * tag flanking masses.
   * @param[in,out] hits protein hits to search against
   * @param[in] deconvolved_spectrum deconvolved spectrum from FLASHDeconv
   * @param[in] spec_vec
   * @param[in] vec_pro vector of protein prefix masses
   * @param[in] rev_vec_pro vector of protein suffix masses
   * @param[in] max_mod_mass maximum modification mass (a positive number)
   */
  static void runMatching(std::vector<ProteinHit>& hits,
                          const DeconvolvedSpectrum& deconvolved_spectrum,
                          const std::vector<int>& spec_vec,
                          const std::vector<std::unordered_set<int>>& vec_pro,
                          const std::vector<std::unordered_set<int>>& rev_vec_pro,
                          const double max_mod_mass = 0);

  /// tag-derived shifts of one candidate protein: protein residue sum up to the tag minus the tag flanking mass, with that flanking mass
  struct OPENMS_DLLAPI ProteinShifts
  {
    std::vector<double> n_shifts, n_flanks, c_shifts, c_flanks;
    /// index of the protein in the database (the residue sums passed to runMatchingExact)
    Size fasta_index = 0;
  };

  /**
   * @brief Score protein hits with exact masses: a deconvolved mass, moved by a tag-derived shift, matches a protein residue sum within
   * @p tol_ppm (of the mass plus the tag flanking mass the shift was computed from). The score is -log10 of the chance of the match
   * count: P(Poisson(lambda) >= count) at the best shift times the number of shifts, where lambda is the expected number of chance
   * matches on this protein (masses that fall on it times 2 * margin * residues per Da). The larger of the N- and C-terminal sides.
   * Unlike a summed node score it does not grow with the protein length.
   * @param[in,out] hits protein hits to score (meta value FastaIndex)
   * @param[in] shifts the shifts of each hit, in the order of @p hits
   * @param[in] deconvolved_spectrum deconvolved spectrum
   * @param[in] prefix_masses per protein (FastaIndex), the sorted residue sums from the N-terminus, 0 included
   * @param[in] suffix_masses per protein, the sorted residue sums from the C-terminus, 0 included
   * @param[in] tol_ppm mass tolerance in ppm
   */
  static void runMatchingExact(std::vector<ProteinHit>& hits,
                               const std::vector<ProteinShifts>& shifts,
                               const DeconvolvedSpectrum& deconvolved_spectrum,
                               const std::vector<std::vector<double>>& prefix_masses,
                               const std::vector<std::vector<double>>& suffix_masses,
                               double tol_ppm);

  /**
   * @brief The score of one side of a protein in runMatchingExact: -log10 of the chance of the match count at the best of the @p count
   * shifts @p shifts (with the tag flanking masses @p flanks they were computed from), times @p count.
   * @param[in] masses mass 0 (the terminus), then the deconvolved masses, ascending
   * @param[in] residue_sums the sorted residue sums of the side, 0 included
   * @param[in] shifts the shifts to try (@p count values): a mass moved by a shift is compared with the residue sums
   * @param[in] flanks per shift, the flanking mass of the tag the shift was computed from (@p count values)
   * @param[in] count the number of shifts
   * @param[in] tol_ppm mass tolerance in ppm
   * @param[in] density_mass the mass over which the residue sums are spread for the chance of a match (residues / mass); 0: the last
   * residue sum. A database entry with fixed modifications (ProteoformDatabase) passes the mass of its residues without them, so that
   * fixed masses no match touches do not raise its score over the same entry without them.
   * @param[out] best_count if not nullptr: the match count of the best shift (0 if none)
   * @param[in] window the tolerance window of a mass m at a shift from a tag of flanking mass f (x = m + shift): 0, tol x (max(m, x) + f),
   * the errors of m and f added; 1, tol x max(m, x); 2, tol x max(|m - f|, 1000 Da), the error of a mass difference under a common
   * calibration error. The chance of a match (lambda) uses the same window.
   */
  static double scoreShifts(const std::vector<double>& masses, const std::vector<double>& residue_sums, const double* shifts,
                            const double* flanks, Size count, double tol_ppm, double density_mass = 0, int* best_count = nullptr, int window = 0);

  /**
   * @brief The score of one side as the mass ladders score an anchor (candidate_score unified): for each shift and each ion type of the
   * side taken as the series of the tag, the ladder positions (residue sums) matched by a mass of any ion type of the side are counted,
   * each position once, and compared with Poisson(lambda), lambda = positions in reach of the masses / their residue-sum span x the
   * tolerance widths of the masses of the side's ion types in reach. The best -log10 P minus log10 of the shifts times the ion types.
   * @param[in] masses mass 0 (the terminus), then the deconvolved masses, ascending
   * @param[in] residue_sums the sorted residue sums of the side, 0 included
   * @param[in] shifts the shifts to try (@p count values)
   * @param[in] flanks per shift, the flanking mass of the tag the shift was computed from (@p count values)
   * @param[in] count the number of shifts
   * @param[in] tol_ppm mass tolerance in ppm
   * @param[in] side_offsets per ion type of the side: fragment mass minus residue sum
   * @param[in] density_mass the mass over which the residue sums are spread, as in scoreShifts; 0: the last residue sum
   * @param[out] best_count if not nullptr: the number of matched ladder positions of the best score (0 if none)
   */
  static double scoreShiftsUnified(const std::vector<double>& masses, const std::vector<double>& residue_sums, const double* shifts,
                                   const double* flanks, Size count, double tol_ppm, const std::vector<double>& side_offsets,
                                   double density_mass = 0, int* best_count = nullptr);

  /**
   * @brief scoreShifts with the residue sum at or above a mass looked up in @p sum_index (indexResidueSums of @p residue_sums) instead of
   * walked to; the same result. An empty index: scoreShifts without it.
   */
  static double scoreShifts(const std::vector<double>& masses, const std::vector<double>& residue_sums, const std::vector<std::uint32_t>& sum_index,
                            const double* shifts, const double* flanks, Size count, double tol_ppm, double density_mass = 0,
                            int* best_count = nullptr, int window = 0);

  /// the index of scoreShifts: per 64 Da from 0, the number of residue sums below; empty unless the sums are sorted, from 0 or above
  static void indexResidueSums(const std::vector<double>& residue_sums, std::vector<std::uint32_t>& sum_index);

  /**
   * @brief fill tags with the length of @p tag_length in @p tags
   * @param[in,out] tags matching tags are appended; existing contents are not cleared
   * @param[in] tag_length
   */
  void fillTags(std::vector<TopDownHelperClasses::Tag>& tags, int tag_length = 0) const;

  /// get the node score from peakgroup
  static int getNodeScore(const PeakGroup& peak_group);

  /**
  * Fill matched protein sequence positions and corresponding flankiing masses
  * for the input protein sequence (matched by tags)
  * @param[in,out] positions positions of the protein sequence matches; appended, not cleared
  * @param[in,out] masses flanking masses of the protein sequence matches; appended, not cleared
  * @param[in] flanking_mass_tol up to how large mass flanking mass is allowed?
  * @param[in] seq the input protein sequence
  * @param[in] tag the tags to be matched against sequence
  * @param[in] fixed fixed modifications of @p seq (position in @p seq, mass; ProteoformDatabase), added to the flanking residue sums; nullptr: none
  */
  static void fillMatchedPositionsAndFlankingMassDiffs(std::vector<int>& positions,
                                                      std::vector<double>& masses,
                                                      double flanking_mass_tol,
                                                      const std::string& seq,
                                                      const TopDownHelperClasses::Tag& tag,
                                                      const std::vector<std::pair<int, double>>* fixed = nullptr);

  /// maximum node score for tag generation and extension
  const static int max_node_score = 8;

protected:
  void updateMembers_() override;
  /// implemented for DefaultParamHandler
  void setDefaultParams_();

private:
  /**
    @brief generate sequence tags on the deconvolved spectrum.
    the generated tags are stored internally.
    @param[in] dspec deconvolved spectrum
    @param[in] ppm The acceptable ppm tolerance for mass.
    @param[in] mode process mode : 0 - process common n c ion shift. 1 - n 2 - c term exclusive ion shift
  */

  void generateTags_(const DeconvolvedSpectrum& dspec, double ppm, int mode);
  /**
    @brief makes three vectors containing monoisotopic mass and score and scan numbers of each peakgroups.
    @param[in] mzs mass
    @param[in] scores score of each mass
    @param[in] scan scan number
    @param[in] ppm The acceptable ppm tolerance for mass.
    @param[in] mode process mode : 0 - process common n c ion shift. 1 - n 2 - c term exclusive ion shift
  */
  void getTags_(const std::vector<double>& mzs, const std::vector<int>& scores, int scan, double ppm, int mode);
  void constructDAG_(TopDownHelperClasses::DAG& dag, const std::vector<double>& mzs, const std::vector<int>& scores, int length, double tol, int mode);
  std::vector<Residue> getAA_(double l, double r, double tol, int consider_ion_diff, int mode) const;
  std::vector<std::vector<Residue>> getGap_(double l, double r, double tol, int iso_offset) const;
  void updateEdgeMasses_();
  Size getVertex_(int index, int path_score, int level, int iso_level, int gap_level) const;
  int getIndex_(Size vertex) const;
  /// tag length (level) of a vertex; a residue or gap edge goes from level l + 1 to level l, a sink edge stays at one level
  int getLevel_(Size vertex) const;

  static void getScoreAndMatchCount_(const std::vector<int>& spec_vec,
                              const std::unordered_set<int>& pro_vec,
                              const std::vector<int>& spec_pro_diffs,
                              const std::vector<int>& spec_scores,
                              int& max_score);


  void updateTagSet_(std::set<TopDownHelperClasses::Tag>& tag_set,
                     std::map<std::string, std::vector<TopDownHelperClasses::Tag>>& seq_tag,
                     const std::vector<Size>& path,
                     const std::vector<double>& mzs,
                     const std::vector<int>& scores,
                     int scan,
                     double ppm, int mode);

  static Size find_with_X_(const std::string_view& A, const std::string& B, Size pos = 0);

  std::set<const Residue*> aas_ = ResidueDB::getInstance()->getResidues("Natural19WithoutI");
  std::map<double, std::vector<Residue>> aa_mass_map_;
  std::map<double, std::vector<std::vector<Residue>>> gap_mass_map_;
  std::map<int, std::map<int, std::vector<std::string>>> edge_aa_map_;

  std::vector<TopDownHelperClasses::Tag> tags_; // from scan to tags

  std::set<double> common_shifts_;
  std::set<double> n_term_shifts_;
  std::set<double> c_term_shifts_;

  std::map<std::string, std::set<Size>> indexed_fasta_;
  bool consider_diff_ion_jumps_ = false;
  std::vector<Size> max_tag_counts_ {0, 0, 0, 50, 100, 200}; // tag count for length 0, 1, 2, 3, 4, 5

  int min_tag_length_ = 0;
  int max_tag_length_ = 0;
  //int max_iso_in_tag_ = 0;
  int max_path_score_ = 0;
  int min_path_score_ = 0;
  int max_gap_count_ = 0;
  int max_aa_in_gap_ = 2;
  double max_edge_mass_ = 0;

  /// candidate sources beside the sequence tags (database indexes), created on first use
  std::unique_ptr<MassLadderAlgorithm> mass_ladders_;
  std::unique_ptr<MassLadderAlgorithm> reverse_mass_ladders_;
  std::unique_ptr<FLASHGappedTaggerAlgorithm> gapped_tagger_;
};
} // namespace OpenMS