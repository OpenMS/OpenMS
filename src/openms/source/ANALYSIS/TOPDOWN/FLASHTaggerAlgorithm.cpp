// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHTaggerAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#ifdef _OPENMP
  #include <omp.h>
#else
  #define omp_in_parallel() 0
#endif
#include <utility>
#include <boost/dynamic_bitset.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <OpenMS/ANALYSIS/ID/PeptideIndexing.h>
#include <cmath>
#include <algorithm>
#include <limits>

namespace OpenMS
{
std::vector<Residue> FLASHTaggerAlgorithm::getAA_(double l, double r, double tol, int consider_ion_diff, int mode) const
{
  std::vector<Residue> ret;
  if (l == r) return ret;

  const auto& shifts = mode == 0 ? common_shifts_ : (mode == 1 ? n_term_shifts_ : c_term_shifts_);

  bool connected = false;
  for (const auto shift : shifts)
  {
    if (consider_ion_diff == 0 && shift != 0) continue;
    if (consider_ion_diff != 0 && shift == 0) continue;
    double diff1 = std::abs(std::abs(r - l) - shift);
    double diff2 = std::abs(std::abs(r - l) + shift);
    double abs_tol = std::max(l, r) * tol / 1e6 * 2;
    auto iter = aa_mass_map_.lower_bound(diff1 - abs_tol);

    while (iter != aa_mass_map_.end())
    {
      if (std::abs(diff1 - iter->first) < abs_tol || std::abs(diff2 - iter->first) < abs_tol)
      {
        for (const auto& aa : iter->second)
        {
          ret.push_back(aa);
          connected = true;
        }
      }
      else if (iter->first - diff2 > abs_tol) { break; }
      iter++;
    }
    if (connected) break;
  }
  return ret;
}

std::vector<std::vector<Residue>> FLASHTaggerAlgorithm::getGap_(double l, double r, double tol, int iso_offset) const
{
  std::vector<std::vector<Residue>> ret;
  if (l == r) return ret;
  double iso_mass = std::abs(iso_offset * Constants::C13C12_MASSDIFF_U);

  double diff1 = std::abs(std::abs(r - l) - iso_mass);
  double diff2 = std::abs(std::abs(r - l) + iso_mass);
  double abs_tol = 2 * std::abs(std::max(l, r) * tol / 1e6);
  auto iter = gap_mass_map_.lower_bound(diff1 - abs_tol);

  while (iter != gap_mass_map_.end())
  {
    if (std::abs(diff1 - iter->first) < abs_tol || std::abs(diff2 - iter->first) < abs_tol)
    {
      for (const auto& aa : iter->second)
        ret.push_back(aa);
    }
    else if (iter->first - diff2 > abs_tol) { break; }
    iter++;
  }
  return ret;
}

void FLASHTaggerAlgorithm::updateEdgeMasses_()
{
  aa_mass_map_.clear();
  gap_mass_map_.clear();

  for (const auto& aa : aas_)
  {
    double aa_mass = aa->getMonoWeight(Residue::Internal);
    //if (aa_mass_map_.find(aa_mass) == aa_mass_map_.end()) aa_mass_map_[aa_mass] = std::vector<Residue>();
    aa_mass_map_[aa_mass].push_back(*aa);
  }

  if (max_gap_count_ > 0)
  {
    std::map<double, std::vector<std::vector<Residue>>> prev_gap_mass_map_;
    prev_gap_mass_map_[.0] = std::vector<std::vector<Residue>>(1, std::vector<Residue>());
    for (int i = 0; i < max_aa_in_gap_; i++)
    {
      for (const auto& prev : prev_gap_mass_map_)
      {
        for (const auto& current : aa_mass_map_)
        {
          //if (gap_mass_map_.find(prev.first + current.first) == gap_mass_map_.end())
          //  gap_mass_map_[prev.first + current.first] = std::vector<std::vector<Residue>>();

          for (const auto& aa_vec : prev.second)
          {
            for (const auto& aa : current.second)
            {
              auto new_aa_vec(aa_vec);
              new_aa_vec.push_back(aa);
              gap_mass_map_[prev.first + current.first].push_back(new_aa_vec);
            }
          }
        }
      }
      prev_gap_mass_map_ = gap_mass_map_;
    }

    std::map<double, std::vector<std::vector<Residue>>> tmp_gap_mass_map;
    for (const auto& e : gap_mass_map_)
    {
      std::vector<std::vector<Residue>> tmp_e;
      for (const auto& f : e.second)
      {
        if (f.size() <= 1) continue;
        tmp_e.push_back(f);
      }
      if (tmp_e.empty()) continue;
      tmp_gap_mass_map[e.first] = tmp_e;
    }
    gap_mass_map_ = tmp_gap_mass_map;
  }
}

inline Size FLASHTaggerAlgorithm::getVertex_(int index, int path_score, int level, int diff_ion_jump, int gap_level) const
{
  return (((index * (max_tag_length_ + 1) + level) * ((consider_diff_ion_jumps_ ? 1 : 0) + 1) + diff_ion_jump) * (max_gap_count_ + 1) + gap_level)
           * (max_path_score_ - min_path_score_ + 1)
         + (path_score - min_path_score_);
}

inline int FLASHTaggerAlgorithm::getIndex_(Size vertex) const
{
  return (((int)vertex / (max_path_score_ - min_path_score_ + 1)) / (max_gap_count_ + 1)) / ((consider_diff_ion_jumps_ ? 1 : 0) + 1)
         / (max_tag_length_ + 1);
}

inline int FLASHTaggerAlgorithm::getLevel_(Size vertex) const
{
  return ((((int)vertex / (max_path_score_ - min_path_score_ + 1)) / (max_gap_count_ + 1)) / ((consider_diff_ion_jumps_ ? 1 : 0) + 1))
         % (max_tag_length_ + 1);
}

void FLASHTaggerAlgorithm::constructDAG_(TopDownHelperClasses::DAG& dag,
                                         const std::vector<double>& mzs,
                                         const std::vector<int>& scores,
                                         int length,
                                         double tol,
                                         int mode)
{
  // from source to sink, connect but the edge direction is from sink to source.
  edge_aa_map_.clear();

  int start_index = 1; // zeroth = source.
  int end_index = 1;
  boost::dynamic_bitset<> visited(dag.size());
  visited[getVertex_(0, 0, 0, 0, 0)] = true;

  while (end_index < (int)mzs.size())
  {
    auto r = mzs[end_index];

    // first, make edge from r to source.
    Size vertex1 = getVertex_(end_index, scores[end_index], 0, 0, 0);
    Size vertex2 = getVertex_(0, 0, 0, 0, 0);

    bool connected = dag.addEdge(vertex1, vertex2, visited); // move to DAG?
    if (! connected)
    {
      end_index++;
      continue;
    }
    // from an edge i, j to class edge.  for each i, j make a unique key. key to an edge.

    while (start_index < end_index && r - mzs[start_index] > max_edge_mass_)
      start_index++;

    for (int g = 0; g < (max_gap_count_ > 0 ? 2 : 1); g++) // 0 for only a.a 1 for with gap.
    {
      for (int n = 0; n < (consider_diff_ion_jumps_ ? 2 : 1); n++) // 0 for all a.a 1 for diff ion type jumps. Allow only one isotope errors.
      {
        for (int current_index = start_index; current_index < end_index; current_index++)
        {
          auto l = mzs[current_index];
          int edge_score = scores[end_index];

          // make edge from r to l if they make an a.a. mass.
          std::vector<Residue> aas;
          std::vector<std::vector<Residue>> gaps;
          if (g == 0)
          {
            aas = getAA_(l, r, tol, n, mode);
            if (aas.empty()) continue;
          }
          else
          {
            gaps = getGap_(l, r, tol, 0);
            if (gaps.empty()) continue;
          }
          // end_index, current_index to amino acid strings.
          //if (edge_aa_map_.find(end_index) == edge_aa_map_.end()) { edge_aa_map_[end_index] = std::map<int, std::vector<String>>(); }
          auto& e = edge_aa_map_[end_index];

          if (e.find(current_index) == e.end()) { e[current_index] = std::vector<std::string>(); }

          if (g == 0)
          {
            for (const auto& aa : aas)
            {
              auto aaStr = n == 0 ? aa.toString() : StringUtils::toLowered(aa.toString());
              e[current_index].push_back(aaStr);
            }
          }
          else
          {
            for (const auto& gap : gaps)
            {
              std::stringstream ss;
              for (const auto& aa : gap)
                ss << StringUtils::toLowered(aa.toString());
              e[current_index].emplace_back(ss.str());
            }
          }

          int gap_diff = g == 0 ? 0 : 1;

          for (int d = 0; d + gap_diff <= max_gap_count_; d++)
          {
            for (int iso = 0; iso + n <= (consider_diff_ion_jumps_ ? 1 : 0); iso++)
            {
              int t_edge_score = edge_score -  (iso == 0 ? 0 : 1); // if different ion types, subtract 1
              for (int lvl = 0; lvl < length; lvl++)
              {
                for (int score = min_path_score_; score <= max_path_score_; score++)
                {
                  if (score - t_edge_score < min_path_score_) continue;
                  if (score - t_edge_score > max_path_score_) break;

                  vertex1 = getVertex_(end_index, score, lvl + 1, iso + n, d + gap_diff);
                  vertex2 = getVertex_(current_index, score - t_edge_score, lvl, iso, d);
                  dag.addEdge(vertex1, vertex2, visited);
                }
              }
            }
          }
        }
      }
    }
    //  make edge from sink to r
    if (end_index < (int)mzs.size() - 1)
    {
      for (int d = 0; d <= max_gap_count_; d++)
      {
        for (int iso = 0; iso <= (consider_diff_ion_jumps_ ? 1 : 0); iso++)
        {
          for (int score = min_path_score_; score <= max_path_score_; score++)
          {
            vertex1 = getVertex_((int)mzs.size() - 1, score, length, iso, d);
            vertex2 = getVertex_(end_index, score, length, iso, d);
            dag.addEdge(vertex1, vertex2, visited);
          }
        }
      }
    }
    end_index++;
  }
}

FLASHTaggerAlgorithm::FLASHTaggerAlgorithm(): DefaultParamHandler("FLASHTaggerAlgorithm"), ProgressLogger()
{
  setDefaultParams_();
}

FLASHTaggerAlgorithm::FLASHTaggerAlgorithm(const FLASHTaggerAlgorithm& other): DefaultParamHandler(other), ProgressLogger(other)
{
  updateMembers_(); // the members set from the parameters
}

FLASHTaggerAlgorithm& FLASHTaggerAlgorithm::operator=(const FLASHTaggerAlgorithm& rhs)
{
  if (this == &rhs) return *this;

  DefaultParamHandler::operator=(rhs);
  updateMembers_(); // the members set from the parameters
  return *this;
}

MassLadderAlgorithm& FLASHTaggerAlgorithm::getMassLadders()
{
  if (mass_ladders_ == nullptr) mass_ladders_ = std::make_unique<MassLadderAlgorithm>();
  return *mass_ladders_;
}

MassLadderAlgorithm* FLASHTaggerAlgorithm::getReverseMassLadders()
{
  return reverse_mass_ladders_.get();
}

MassLadderAlgorithm& FLASHTaggerAlgorithm::createReverseMassLadders()
{
  reverse_mass_ladders_ = std::make_unique<MassLadderAlgorithm>();
  return *reverse_mass_ladders_;
}

FLASHGappedTaggerAlgorithm& FLASHTaggerAlgorithm::getGappedTagger()
{
  if (gapped_tagger_ == nullptr) gapped_tagger_ = std::make_unique<FLASHGappedTaggerAlgorithm>();
  return *gapped_tagger_;
}

void FLASHTaggerAlgorithm::setDefaultParams_()
{
//  defaults_.setValue("max_count", 400,
//                     "Maximum number of tags per length, defined by the -min_length and -max_length options. Tags with different amino acid combinations but identical masses are counted once (e.g., TII, TIL, TLI, and TLL are distinct but counted as one).");
//  defaults_.setMinInt("max_count", 0);
  defaults_.setValue("fixed_mod", std::vector<std::string> {""}, "Specifies the fixed modifications.");

  defaults_.setValue(
    "min_length", 3,
    "Minimum tag length, where each mass gap contributes one unit of length (even if represented by multiple amino acids). For instance, the length of TA[255]G is 4.");
  defaults_.setMaxInt("min_length", 9);
  defaults_.setMinInt("min_length", 3);

  defaults_.setValue(
    "max_length", 8,
    "Maximum tag length, where each mass gap contributes one unit of length (even if represented by multiple amino acids). For instance, the length of TA[255]G is 4.");
  defaults_.setMaxInt("max_length", 30);
  defaults_.setMinInt("max_length", 3);

//  defaults_.setValue("flanking_mass_tol", -1,
//                     "Flanking mass tolerance (the flanking mass minus protein mass up to the matching amino acid) in Da. This limits the possible "
//                     "terminal modification mass. Set to a positive value to activate.");
//  defaults_.addTag("flanking_mass_tol", "advanced");

  //defaults_.setValue("max_iso_error_count", 0, "Maximum isotope error count allowed per tag.");

  // defaults_.setValue("allow_iso_error", "false", "Allow up to one isotope error in each tag.");
  // defaults_.setValidStrings("allow_iso_error", {"true", "false"});
  // defaults_.addTag("allow_iso_error", "advanced");

//  defaults_.setValue("min_matched_aa", 3, "Minimum number of amino acids in matched proteins covered by tags.");
//  defaults_.addTag("min_matched_aa", "advanced");

  defaults_.setValue("allow_gap", "false", "Allows mass gaps (representing multiple consecutive amino acids) in tags.");
  defaults_.setValidStrings("allow_gap", {"true", "false"});
  defaults_.addTag("allow_gap", "advanced");

  defaults_.setValue("max_aa_in_gap", 2, "Maximum number of amino acids in a mass gap.");
  defaults_.setMaxInt("max_aa_in_gap", 3);
  defaults_.setMinInt("max_aa_in_gap", 2);
  defaults_.addTag("max_aa_in_gap", "advanced");

  defaults_.setValue("ion_type", std::vector<std::string> {"b", "y"}, "Specifies ion types to consider.");
  defaults_.setValidStrings("ion_type", {"b", "c", "a", "y", "z", "x", "zp1", "zp2"});

  defaultsToParam_();
}

bool areSetsEqualWithinTolerance(const std::set<double>& set1, const std::set<double>& set2, double tolerance) {
  if (set1.size() != set2.size()) {
    return false;  // Early exit if sizes are different
  }

  auto it1 = set1.begin();
  auto it2 = set2.begin();

  while (it1 != set1.end() && it2 != set2.end()) {
    if (std::fabs(*it1 - *it2) > tolerance) {
      return false;  // Elements are not within tolerance
    }
    ++it1;
    ++it2;
  }

  return true;  // All elements matched within tolerance
}

void FLASHTaggerAlgorithm::updateMembers_()
{
  min_tag_length_ = param_.getValue("min_length");
  max_tag_length_ = param_.getValue("max_length");

  std::vector<double> prefix_shifts, suffix_shifts;
  common_shifts_.clear();
  n_term_shifts_.clear();
  c_term_shifts_.clear();
  for (const auto& ion_str : param_.getValue("ion_type").toStringVector())
  {
    if (ion_str == "a") { prefix_shifts.push_back(Residue::getInternalToAIon().getMonoWeight()); }
    else if (ion_str == "b") { prefix_shifts.push_back(Residue::getInternalToBIon().getMonoWeight()); }
    else if (ion_str == "c") { prefix_shifts.push_back(Residue::getInternalToCIon().getMonoWeight()); }
    else if (ion_str == "x") { suffix_shifts.push_back(Residue::getInternalToXIon().getMonoWeight()); }
    else if (ion_str == "y") { suffix_shifts.push_back(Residue::getInternalToYIon().getMonoWeight()); }
    else if (ion_str == "z") { suffix_shifts.push_back(Residue::getInternalToZIon().getMonoWeight()); }
    else if (ion_str == "zp1") { suffix_shifts.push_back(Residue::getInternalToZp1Ion().getMonoWeight()); }
    else if (ion_str == "zp2") { suffix_shifts.push_back(Residue::getInternalToZp2Ion().getMonoWeight()); }
    else { continue; }
  }
  for (const auto& m1 : prefix_shifts)
  {
    for (const auto& m2 : prefix_shifts)
    {
      if (m1 < m2) continue;
      n_term_shifts_.insert(m1 - m2);
    }
  }

  for (const auto& m1 : suffix_shifts)
  {
    for (const auto& m2 : suffix_shifts)
    {
      if (m1 < m2) continue;
      c_term_shifts_.insert(m1 - m2);
    }
  }

  if (areSetsEqualWithinTolerance(n_term_shifts_, c_term_shifts_, .0001)) common_shifts_ = c_term_shifts_;

  consider_diff_ion_jumps_ = common_shifts_.size() > 1 || n_term_shifts_.size() > 1 || c_term_shifts_.size() > 1;
  max_aa_in_gap_ = param_.getValue("max_aa_in_gap");
  max_gap_count_ = param_.getValue("allow_gap").toString() == "true" ? 1 : 0;
  // prsm_fdr_ = param_.getValue("fdr");
  //flanking_mass_tol_ = param_.getValue("flanking_mass_tol");
  updateEdgeMasses_();
  max_edge_mass_ = consider_diff_ion_jumps_ ? (EmpiricalFormula("H4O2").getMonoWeight()) : 0;
  max_edge_mass_ += gap_mass_map_.empty() ? aa_mass_map_.rbegin()->first : std::max(aa_mass_map_.rbegin()->first, gap_mass_map_.rbegin()->first);
}

void FLASHTaggerAlgorithm::run(const DeconvolvedSpectrum& deconvolved_spectrum, double ppm)
{
  // setLogType(CMD);
  tags_.clear(); // the tags of an earlier run are those of another spectrum
  if (deconvolved_spectrum.empty() || deconvolved_spectrum.isDecoy()) return;

  for (int mode = 0; mode < (common_shifts_.empty() ? 3 : 1); mode++)
    generateTags_(deconvolved_spectrum, ppm, mode);

  std::sort(tags_.rbegin(), tags_.rend());

  int index = 0;
  for (auto& tag : tags_)
  {
    tag.setIndex(index++);
    tag.setRetentionTime(deconvolved_spectrum.getOriginalSpectrum().getRT());
  }
}

int FLASHTaggerAlgorithm::getNodeScore(const PeakGroup& peak_group)
{
  return std::max(1, (int)round(max_node_score * peak_group.getQscore()));
}

void FLASHTaggerAlgorithm::generateTags_(const DeconvolvedSpectrum& dspec, double ppm, int mode) // mode 0 : common 1 : n 2 : c term
{
  if (mode == 0 && common_shifts_.empty()) return;
  if (mode == 1 && n_term_shifts_.empty()) return;
  if (mode == 2 && c_term_shifts_.empty()) return;

  std::vector<double> mzs;
  std::vector<int> scores;
  mzs.reserve(dspec.size());
  scores.reserve(dspec.size());

  for (const auto& pg : dspec)
  {
    int score = getNodeScore(pg);
    // if (score <= -5) continue;
    scores.push_back(score);
    mzs.push_back(pg.getMonoMass());
  }
  getTags_(mzs, scores, dspec.getScanNumber(), ppm, mode);
}

void FLASHTaggerAlgorithm::updateTagSet_(std::set<TopDownHelperClasses::Tag>& tag_set,
                                         std::map<std::string, std::vector<TopDownHelperClasses::Tag>>& seq_tag,
                                         const std::vector<Size>& path,
                                         const std::vector<double>& mzs,
                                         const std::vector<int>& scores,
                                         int scan,
                                         double ppm,
                                         int mode)
{
  double flanking_mass = -1;
  std::vector<std::string> seqs {""};
  std::vector<double> tag_mzs;
  std::vector<int> tag_scores;
  tag_mzs.reserve(path.size() - 1);
  tag_scores.reserve(path.size() - 1);

  for (int j = 1; j < (int)path.size(); j++)
  {
    int i1 = getIndex_(path[j - 1]); // c term side
    int i2 = getIndex_(path[j]);     // n term side

    // a residue (or gap) edge lowers the level by one. The sink edge from the largest mass to a tag end keeps the level, so it is
    // not decoded even if the two masses happen to differ by a residue mass.
    if (getLevel_(path[j - 1]) == getLevel_(path[j]) + 1 && edge_aa_map_.find(i1) != edge_aa_map_.end()
        && edge_aa_map_[i1].find(i2) != edge_aa_map_[i1].end())
    {
      auto& edge_aa = edge_aa_map_[i1];
      std::vector<std::string> tmp_seqs;
      tmp_seqs.reserve(seqs.size() * edge_aa[i2].size());
      for (const auto& tmp_seq : seqs)
      {
        for (const auto& seq : edge_aa[i2])
        {
          tmp_seqs.emplace_back(seq + tmp_seq);
        }
      }
      seqs = tmp_seqs;
      tag_mzs.push_back(mzs[i1]);
      tag_scores.push_back(scores[i1]);
    }
    else if (i2 == 0) // nterm
    {
      tag_mzs.push_back(mzs[i1]);
      tag_scores.push_back(scores[i1]);
      flanking_mass = mzs[i1];
    }
  }

  std::vector<double> rev_tag_mzs;
  rev_tag_mzs.reserve(tag_mzs.size());
  std::vector<int> rev_tag_scores;
  rev_tag_scores.reserve(tag_scores.size());

  for (int i = (int)tag_mzs.size() - 1; i >= 0; i--)
  {
    rev_tag_mzs.push_back(tag_mzs[i]);
    rev_tag_scores.push_back(tag_scores[i]);
  }

  for (const auto& seq : seqs)
  {
    std::string rev_seq(seq.rbegin(), seq.rend());
    if (rev_seq == seq) continue; // exclude palindromic tags.
    auto iter = seq_tag.find(seq);
    bool pass = (mode != 2);
    if (pass && iter != seq_tag.end()) // remove overlapping tags.
    {
      for (const auto& pt : iter->second)
      {
        if (pt.getNtermMass() < 0) continue;
        if (std::abs(pt.getNtermMass() - flanking_mass) / std::max(pt.getNtermMass(), flanking_mass) * 1e6 > ppm) continue;
        pass = false;
        break;
      }
    }
    if (pass)
    {
      const auto direct_tag = TopDownHelperClasses::Tag(seq, flanking_mass, -1, tag_mzs, tag_scores, scan);
      tag_set.insert(direct_tag);
      seq_tag[seq].push_back(direct_tag);
    }

    pass = (mode != 1);

    iter = seq_tag.find(rev_seq);
    if (pass && iter != seq_tag.end()) // remove overlapping tags.
    {
      for (const auto& pt : iter->second)
      {
        if (pt.getCtermMass() < 0) continue;
        if (std::abs(pt.getCtermMass() - flanking_mass) / std::max(pt.getCtermMass(), flanking_mass) * 1e6 > ppm) continue;
        pass = false;
        break;
      }
    }
    if (pass)
    {
      const auto reverse_tag = TopDownHelperClasses::Tag(rev_seq, -1, flanking_mass, rev_tag_mzs, rev_tag_scores, scan);
      tag_set.insert(reverse_tag);
      seq_tag[rev_seq].push_back(reverse_tag);
    }
  }
}

void FLASHTaggerAlgorithm::getScoreAndMatchCount_(const std::vector<int>& spec_vec,
                                                  const std::unordered_set<int>& pro_vec,
                                                  const std::vector<int>& spec_pro_diffs,
                                                  const std::vector<int>& spec_scores,
                                                  int& max_score)
{
  max_score = 0;
  int match_cntr = 0;

  for (int d : spec_pro_diffs)
  {
    int score = 0;
    int cntr = 0;
    for (Size i = 0; i < spec_vec.size(); i++)
    {
      int index = d + spec_vec[i];
      if (pro_vec.find(index) == pro_vec.end()) continue;
      score += spec_scores[i];
      cntr++;
    }
    if (cntr > match_cntr)
    {
      match_cntr = cntr;
      max_score = std::max(max_score, score);
    }
  }
}


void FLASHTaggerAlgorithm::getTags_(const std::vector<double>& mzs, const std::vector<int>& scores, int scan, double ppm, int mode)
{
  std::vector<int> _scores;
  std::vector<double> _mzs;

  _mzs.push_back(.0);
  _scores.push_back(0);

  for (int i = 0; i < (int)mzs.size(); i++)
  {
    _mzs.push_back(mzs[i]);
    _scores.push_back(scores[i]);
  }

  int max_vertex_score = *std::max_element(_scores.begin(), _scores.end());
  int min_vertex_score = *std::min_element(_scores.begin(), _scores.end());

  max_path_score_ = max_vertex_score * (max_tag_length_ + 2);
  min_path_score_ = min_vertex_score * (max_tag_length_ + 2);

  max_path_score_ = std::max(max_path_score_, max_vertex_score * (min_tag_length_ - 2));
  min_path_score_ = std::min(min_path_score_, min_vertex_score * (min_tag_length_ - 2));
  min_path_score_ = std::max(0, min_path_score_);

  std::set<TopDownHelperClasses::Tag> tagSet;
  std::map<std::string, std::vector<TopDownHelperClasses::Tag>> seq_tag;

  for (int length = min_tag_length_; length <= max_tag_length_; length++)
  {
    auto tag_count = max_tag_counts_[std::min((int)max_tag_counts_.size() - 1, length)];
    TopDownHelperClasses::DAG dag(_mzs.size() * (1 + max_tag_length_) * (1 + max_gap_count_) * (1 + (consider_diff_ion_jumps_ ? 1 : 0))
                                * (1 + max_path_score_ - min_path_score_));
    constructDAG_(dag, _mzs, _scores, length, ppm, mode);

    std::set<TopDownHelperClasses::Tag> _tagSet;
    for (int score = max_path_score_; score >= min_path_score_ && (int)_tagSet.size() < tag_count; score--)
    {
      std::vector<std::vector<Size>> all_paths;
      all_paths.reserve(tag_count);
      for (int d = 0; d <= max_gap_count_; d++)
      {
        for (int diff_ion_index = 0; diff_ion_index <= (consider_diff_ion_jumps_ ? 1 : 0); diff_ion_index++)
        {
          dag.findAllPaths(getVertex_((int)_mzs.size() - 1, score, length, diff_ion_index, d), getVertex_(0, 0, 0, 0, 0), all_paths, tag_count);
        }
      }

      for (const auto& path : all_paths)
      {
        updateTagSet_(_tagSet, seq_tag, path, _mzs, _scores, scan, ppm, mode);
      }
    }
    tagSet.insert(_tagSet.begin(), _tagSet.end());
  }

  for (int length = min_tag_length_; length <= max_tag_length_; length++)
  {
    // int count = 0;
    for (const auto& tag : tagSet)
    {
      if ((int)tag.getLength() != length) continue;
      tags_.push_back(tag);
    }
  }

  std::sort(tags_.begin(), tags_.end(), [](const TopDownHelperClasses::Tag& a, const TopDownHelperClasses::Tag& b) {
    return a.getLength() == b.getLength()
             ? (a.getScore() == b.getScore()
                  ? (a.getUppercaseSequence() == b.getUppercaseSequence()
                       ? (a.getNtermMass() == b.getNtermMass() ? a.getCtermMass() > b.getCtermMass() : a.getNtermMass() > b.getNtermMass())
                       : a.getUppercaseSequence() > b.getUppercaseSequence())
                  : a.getScore() > b.getScore())
             : a.getLength() > b.getLength();
  });
}

Size FLASHTaggerAlgorithm::find_with_X_(const std::string_view& A, const std::string& B, Size pos) // allow a single X. pos is in A
{
  if (A.length() < B.length()) return std::string::npos;
  for (size_t i = pos; i <= A.length() - B.length(); ++i)
  {
    bool match = true;
    int x_cntr = 0;
    for (size_t j = 0; j < B.length(); ++j)
    {
      if (A[i + j] == 'X') x_cntr++;
      if ((A[i + j] != B[j] && A[i + j] != 'X') || x_cntr > 1)
      {
        match = false;
        break;
      }
    }
    if (match) { return i; }
  }
  return std::string::npos;
}



// Make output struct containing all information about matched entries and tags, coverage, score etc.
void FLASHTaggerAlgorithm::runMatching(std::vector<ProteinHit>& hits,
                                       const DeconvolvedSpectrum& deconvolved_spectrum,
                                       const std::vector<int>& spec_vec,
                                       const std::vector<std::unordered_set<int>>& vec_pro,
                                       const std::vector<std::unordered_set<int>>& rev_vec_pro,
                                       const double max_mod_mass)
{
  int scan = deconvolved_spectrum.getScanNumber();

  std::vector<int> spec_scores;

  spec_scores.reserve(deconvolved_spectrum.size() + 1);
  spec_scores.push_back(1);
  for (const auto& pg : deconvolved_spectrum)
  {
    spec_scores.push_back(FLASHTaggerAlgorithm::getNodeScore(pg));
  }

#pragma omp parallel for default(none)                                                                                                     \
  shared(spec_vec, spec_scores, deconvolved_spectrum, hits, vec_pro, \
           rev_vec_pro, scan, max_mod_mass, std::cout)
  for (int i = 0; i < (int)hits.size(); i++)
  {
    auto& hit = hits[i];
    std::vector<int> n_spec_pro_diffs = hit.getMetaValue("NtermFlankingMasses").toIntList(),
                     c_spec_pro_diffs = hit.getMetaValue("CtermFlankingMasses").toIntList();
    int index = hit.getMetaValue("FastaIndex");

    int match_score1 = 0, match_score2 = 0;

    if (! n_spec_pro_diffs.empty()) { getScoreAndMatchCount_(spec_vec, vec_pro[index], n_spec_pro_diffs, spec_scores, match_score1); }
    if (! c_spec_pro_diffs.empty()) { getScoreAndMatchCount_(spec_vec, rev_vec_pro[index], c_spec_pro_diffs, spec_scores, match_score2); }
    hit.setScore(std::max(match_score1, match_score2));
  }
}

namespace
{
// the match count and lambda of one shift (j: its index), and a bound of its score: -log10 P(Poisson(lam) = cntr) >= -log10 P(Poisson(lam) >= cntr)
struct ShiftCount
{
  double bound;
  double lam;
  int cntr;
  Size j;
};

// log(k!) for the bound (std::lgamma would write the global signgam from every thread)
const std::vector<double>& logFactorials()
{
  static const std::vector<double> log_factorial = [] {
    std::vector<double> t(4096, 0.0);
    for (Size k = 2; k < t.size(); k++) t[k] = t[k - 1] + std::log((double)k);
    return t;
  }();
  return log_factorial;
}

ShiftCount shiftCount(const int cntr, const double lambda, const Size j)
{
  const auto& log_factorial = logFactorials();
  const double lam = std::max(lambda, 1e-12);
  const double bound = cntr < (int)log_factorial.size() ? (lam - cntr * std::log(lam) + log_factorial[cntr]) / std::log(10.0)
                                                        : std::numeric_limits<double>::infinity();
  return {bound, lam, cntr, j};
}

// The best score (-log10 P) of the counted shifts and the match count of the first shift (in shift order) that has it, as when the tail
// probabilities are evaluated in shift order with a strict ">" update. They (long double, the costly part) are evaluated in descending order of
// their bound: the best shift tends to come first, and a shift whose bound is below the best (with a margin far above the rounding of either)
// cannot reach it, nor can the shifts after it.
double bestShiftScore(std::vector<ShiftCount>& counted, int* best_count)
{
  std::sort(counted.begin(), counted.end(), [](const ShiftCount& l, const ShiftCount& r) { return l.bound > r.bound; });
  double best = 0;
  Size best_j = 0;
  for (const auto& c : counted)
  {
    if (best > 0 && c.bound + 1e-6 < best) break;
    const double p = boost::math::gamma_p((double)c.cntr, c.lam); // P(Poisson(lambda) >= cntr)
    const double log_p = -std::log10(std::max(p, 1e-300));
    if (log_p > best || (log_p == best && best > 0 && c.j < best_j))
    {
      best = log_p;
      best_j = c.j;
      if (best_count != nullptr) *best_count = c.cntr;
    }
  }
  return best;
}
} // namespace

// The score of one side is the chance probability of its best shift, as -log10. For a shift, a mass whose shifted value lies on the
// protein (0 .. the last residue sum) lands within its margin of one of the L residue sums by chance with probability
// 2 * margin * L / (protein mass); lambda sums these over the masses. The match count k is compared with Poisson(lambda), and the
// smallest P(X >= k) over the shifts is multiplied by the number of shifts tried. A summed node score instead grows with the protein
// length (more residue sums to land on, more tag positions to try): in a native spectrum with ~240 masses, decoys of 1000-1500
// residues scored 77 on average vs 52 for those under 700, so long noise proteins outranked real ones.
double FLASHTaggerAlgorithm::scoreShifts(const std::vector<double>& masses, const std::vector<double>& residue_sums, const double* shifts,
                                         const double* flanks, Size count, double tol_ppm, double density_mass, int* best_count, int window)
{
  if (best_count != nullptr) *best_count = 0;
  if (count == 0 || residue_sums.size() < 2) return 0.0;
  const double protein_mass = residue_sums.back();
  const double density = (double)(residue_sums.size() - 1) / (density_mass > 0 ? density_mass : protein_mass);
  static thread_local std::vector<ShiftCount> counted; // per-worker scratch
  counted.clear();
  for (Size j = 0; j < count; j++)
  {
    int cntr = 0;
    double lambda = 0;
    // masses ascend, and so does target - margin (the margin grows by a ppm fraction of the mass): the first residue sum at or above it
    // is found by a pointer that only moves forward, as std::lower_bound would find it
    auto it = residue_sums.begin();
    for (Size k = 0; k < masses.size(); k++)
    {
      const double target = masses[k] + shifts[j];
      const double margin = tol_ppm * 1e-6 * (window == 2 ? std::max(std::abs(masses[k] - flanks[j]), 1000.0) : std::max(masses[k], target) + (window == 1 ? 0.0 : flanks[j]));
      if (target < -margin || target > protein_mass + margin) continue;
      lambda += std::min(1.0, 2.0 * margin * density);
      const double low = target - margin;
      if (it != residue_sums.begin() && *(it - 1) >= low) it = std::lower_bound(residue_sums.begin(), it, low); // never moves back in practice
      while (it != residue_sums.end() && *it < low) ++it;
      if (it == residue_sums.end() || *it > target + margin) continue;
      cntr++;
    }
    if (cntr == 0) continue;
    counted.push_back(shiftCount(cntr, lambda, j));
  }
  const double best = bestShiftScore(counted, best_count); // -log10 P
  return std::max(0.0, best - std::log10((double)count));
}

double FLASHTaggerAlgorithm::scoreShiftsUnified(const std::vector<double>& masses, const std::vector<double>& residue_sums, const double* shifts,
                                                const double* flanks, Size count, double tol_ppm, const std::vector<double>& side_offsets,
                                                double density_mass, int* best_count)
{
  if (best_count != nullptr) *best_count = 0;
  if (count == 0 || residue_sums.size() < 2 || masses.empty() || side_offsets.empty()) return 0.0;
  const double protein_mass = residue_sums.back();
  const double spread = density_mass > 0 ? density_mass / protein_mass : 1.0; // fixed masses do not spread the positions
  const double max_mass = masses.back();
  double best = 0;
  std::vector<Size> matched;
  for (Size j = 0; j < count; j++)
  {
    for (Size r = 0; r < side_offsets.size(); r++) // the ion type of the tag's series
    {
      // positions in reach: residue sums that a mass of the series between 0 and the largest mass can equal
      const double shift = shifts[j];
      const auto first = std::lower_bound(residue_sums.begin(), residue_sums.end(), shift > 0 ? shift : 0.0);
      const auto last = std::upper_bound(first, residue_sums.end(), max_mass + shift);
      const long positions = last - first;
      if (positions < 1) continue;
      const double far = *(last - 1);
      const double span = (far - std::max(shift, 0.0)) * spread;
      if (! (span > 0)) continue;
      matched.clear();
      double weight = 0;
      for (Size t = 0; t < side_offsets.size(); t++)
      {
        const double type_shift = shift - (side_offsets[t] - side_offsets[r]); // a mass of type t + type_shift is a residue sum
        for (Size k = 0; k < masses.size(); k++)
        {
          if (k == 0 && t != r) continue; // mass 0, the terminus, belongs to the series
          const double target = masses[k] + type_shift;
          const double margin = tol_ppm * 1e-6 * (std::max(masses[k], target) + flanks[j]);
          if (target < -margin || target > far + margin) continue;
          weight += 2.0 * margin;
          const auto it = std::lower_bound(residue_sums.begin(), residue_sums.end(), target - margin);
          if (it == residue_sums.end() || *it > target + margin) continue;
          matched.push_back((Size)(it - residue_sums.begin()));
        }
      }
      if (matched.empty()) continue;
      std::sort(matched.begin(), matched.end());
      const int k_matched = (int)(std::unique(matched.begin(), matched.end()) - matched.begin());
      const double lambda = (double)positions / span * weight;
      const double log_p = -std::log10(std::max(boost::math::gamma_p((double)k_matched, std::max(lambda, 1e-12)), 1e-300));
      if (log_p > best)
      {
        best = log_p;
        if (best_count != nullptr) *best_count = k_matched;
      }
    }
  }
  return std::max(0.0, best - std::log10((double)(count * side_offsets.size())));
}

namespace
{
// the buckets of indexResidueSums: a power of two, so that a mass times its inverse is exact and the bucket of a mass starts at or below it
constexpr double sum_bucket_width = 64.0;
constexpr double sum_bucket_inverse = 1.0 / sum_bucket_width;
} // namespace

void FLASHTaggerAlgorithm::indexResidueSums(const std::vector<double>& residue_sums, std::vector<std::uint32_t>& sum_index)
{
  sum_index.clear();
  if (residue_sums.size() < 2 || residue_sums.size() >= (Size)UINT32_MAX || ! (residue_sums[0] >= 0)
      || ! (residue_sums.back() < 1e12))
  {
    return;
  }
  for (Size i = 1; i < residue_sums.size(); i++)
  {
    if (! (residue_sums[i - 1] <= residue_sums[i])) return; // not sorted
  }
  const Size buckets = (Size)(residue_sums.back() * sum_bucket_inverse) + 1;
  sum_index.resize(buckets);
  Size i = 0;
  for (Size b = 0; b < buckets; b++)
  {
    const double start = (double)b * sum_bucket_width;
    while (residue_sums[i] < start) i++; // the last sum is at or above the start of the last bucket
    sum_index[b] = (std::uint32_t)i;
  }
}

// scoreShifts, the same operations in the same order, but the first residue sum at or above low (the position of the walk there, which
// for sorted sums is that whatever the earlier masses were, and stays put for a NaN) is looked up: from the first sum of the bucket of low,
// past at most two sums (no residue is lighter than 32 Da), without a branch that depends on the masses.
double FLASHTaggerAlgorithm::scoreShifts(const std::vector<double>& masses, const std::vector<double>& residue_sums,
                                         const std::vector<std::uint32_t>& sum_index, const double* shifts, const double* flanks, Size count,
                                         double tol_ppm, double density_mass, int* best_count, int window)
{
  // the index of other sums (not of the same size and maximum) is not used
  if (sum_index.empty() || residue_sums.size() < 2 || ! (residue_sums.back() >= 0 && residue_sums.back() < 1e12)
      || sum_index.size() != (Size)(residue_sums.back() * sum_bucket_inverse) + 1 || sum_index.back() >= residue_sums.size())
  {
    return scoreShifts(masses, residue_sums, shifts, flanks, count, tol_ppm, density_mass, best_count, window);
  }
  if (best_count != nullptr) *best_count = 0;
  if (count == 0) return 0.0;
  const double protein_mass = residue_sums.back();
  const double density = (double)(residue_sums.size() - 1) / (density_mass > 0 ? density_mass : protein_mass);
  const double* const sums = residue_sums.data();
  const std::uint32_t* const first = sum_index.data();
  const Size end = residue_sums.size();
  static thread_local std::vector<ShiftCount> counted; // per-worker scratch
  counted.clear();
  for (Size j = 0; j < count; j++)
  {
    int cntr = 0;
    double lambda = 0;
    Size it = 0;
    for (Size k = 0; k < masses.size(); k++)
    {
      const double target = masses[k] + shifts[j];
      const double margin = tol_ppm * 1e-6 * (window == 2 ? std::max(std::abs(masses[k] - flanks[j]), 1000.0) : std::max(masses[k], target) + (window == 1 ? 0.0 : flanks[j]));
      if (target < -margin || target > protein_mass + margin) continue;
      lambda += std::min(1.0, 2.0 * margin * density);
      const double low = target - margin;
      if (low > sums[0])
      {
        if (low > protein_mass) { it = end; }
        else
        {
          it = first[(Size)(low * sum_bucket_inverse)];
          it += (Size)(sums[it] < low);
          it += (Size)(sums[it] < low);
          while (sums[it] < low) ++it;
        }
      }
      else if (low <= sums[0]) { it = 0; }
      if (it == end || sums[it] > target + margin) continue;
      cntr++;
    }
    if (cntr == 0) continue;
    counted.push_back(shiftCount(cntr, lambda, j));
  }
  const double best = bestShiftScore(counted, best_count); // -log10 P
  return std::max(0.0, best - std::log10((double)count));
}

void FLASHTaggerAlgorithm::runMatchingExact(std::vector<ProteinHit>& hits,
                                            const std::vector<ProteinShifts>& shifts,
                                            const DeconvolvedSpectrum& deconvolved_spectrum,
                                            const std::vector<std::vector<double>>& prefix_masses,
                                            const std::vector<std::vector<double>>& suffix_masses,
                                            double tol_ppm)
{
  // the masses; mass 0 stands for the terminus, as in runMatching
  std::vector<double> masses {0.0};
  masses.reserve(deconvolved_spectrum.size() + 1);
  for (const auto& pg : deconvolved_spectrum)
  {
    masses.push_back(pg.getMonoMass());
  }

  // FLASHTnT calls this from a loop that is already parallel over spectra; nesting would oversubscribe the threads
#pragma omp parallel for schedule(dynamic) if (! omp_in_parallel())
  for (int i = 0; i < (int)hits.size(); i++)
  {
    auto& hit = hits[i];
    const auto& sh = shifts[i];
    const Size index = sh.fasta_index;
    hit.setScore(std::max(scoreShifts(masses, prefix_masses[index], sh.n_shifts.data(), sh.n_flanks.data(), sh.n_shifts.size(), tol_ppm),
                          scoreShifts(masses, suffix_masses[index], sh.c_shifts.data(), sh.c_flanks.data(), sh.c_shifts.size(), tol_ppm)));
  }
}

void FLASHTaggerAlgorithm::fillTags(std::vector<TopDownHelperClasses::Tag>& tags, int tag_length) const
{
  for (const auto& tag : tags_)
  {
    if (tag_length > 0 && tag.getLength() != tag_length) continue;
    tags.push_back(tag);
  }
}

namespace
{
// The internal mass of the residues [begin, end) of @p seq without its X, as AASequence::fromString() of them gives it with
// getMonoWeight(Residue::Internal) when all are one-letter codes A-Z of residues (each ResidueDB::getResidue(char), their masses added to 0
// in sequence order): the same additions in the same order, without parsing. False if another character is among them (AASequence then).
bool sumInternalMasses(const std::string& seq, Size begin, Size end, double& sum, Size& count)
{
  static const ResidueDB* rdb = ResidueDB::getInstance();
  static const Residue* unknown = rdb->getResidue(std::string("X"));
  sum = 0;
  count = 0;
  for (Size i = begin; i < end; i++)
  {
    const char c = seq[i];
    if (c == 'X') continue;
    if (c < 'A' || c > 'Z') return false;
    const Residue* r = rdb->getResidue((unsigned char)c);
    if (r == nullptr || r == unknown) return false;
    sum += r->getMonoWeight(Residue::Internal);
    count++;
  }
  return true;
}
} // namespace

void FLASHTaggerAlgorithm::fillMatchedPositionsAndFlankingMassDiffs(std::vector<int>& positions,
                                                                   std::vector<double>& masses,
                                                                   double flanking_mass_tol,
                                                                   const std::string& seq, //
                                                                   const TopDownHelperClasses::Tag& tag,
                                                                   const std::vector<std::pair<int, double>>* fixed)
{
  // the summed fixed modification masses of the residues [begin, end) of seq
  auto fixedSum = [fixed](Size begin, Size end) {
    double sum = 0;
    if (fixed == nullptr) return sum;
    for (const auto& [p, mass] : *fixed)
    {
      if (p >= 0 && (Size)p >= begin && (Size)p < end) sum += mass;
    }
    return sum;
  };
  std::vector<int> indices;
  const auto& tagseq = tag.getUppercaseSequence();
  // without X in the protein, find_with_X_ finds exact matches only
  const bool with_x = seq.find('X') != std::string::npos;
  auto findTag = [&](Size from) { return with_x ? find_with_X_(seq, tagseq, from) : seq.find(tagseq, from); };
  Size pos = findTag(0);
  while (pos != std::string::npos)
  {
    double delta_mass = - flanking_mass_tol - 1;

    double sum = 0;
    Size count = 0;
    if (tag.getNtermMass() > 0)
    {
      if (pos == 0) {}
      else if (sumInternalMasses(seq, 0, pos, sum, count)) { delta_mass = tag.getNtermMass() - (count == 0 ? 0 : sum); }
      else
      {
        auto nterm = seq.substr(0, pos);
        if (with_x) { nterm.erase(remove(nterm.begin(), nterm.end(), 'X'), nterm.end()); }
        delta_mass = tag.getNtermMass() - (nterm.empty() ? 0 : AASequence::fromString(nterm).getMonoWeight(Residue::Internal));
      }
      if (fixed != nullptr && pos > 0) delta_mass -= fixedSum(0, pos);
    }
    else
    {
      const Size cterm_start = pos + tag.getSequence().length();
      if (cterm_start >= seq.length()) {}
      else if (sumInternalMasses(seq, cterm_start, seq.length(), sum, count)) { delta_mass = tag.getCtermMass() - (count == 0 ? 0 : sum); }
      else
      {
        auto cterm = seq.substr(cterm_start);
        if (with_x) cterm.erase(remove(cterm.begin(), cterm.end(), 'X'), cterm.end());
        delta_mass = tag.getCtermMass() - (cterm.empty() ? 0 : AASequence::fromString(cterm).getMonoWeight(Residue::Internal));
      }
      if (fixed != nullptr && cterm_start < seq.length()) delta_mass -= fixedSum(cterm_start, seq.length());
    }

    if (delta_mass != - flanking_mass_tol - 1 && (flanking_mass_tol < 0 || std::abs(delta_mass) <= flanking_mass_tol))
    {
      masses.push_back(delta_mass);
      positions.push_back((int)pos);
    }
    pos = findTag(pos + 1);
  }
}
} // namespace OpenMS
