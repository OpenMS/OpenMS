// Copyright (c) 2002-2023, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Jihyung Kim $
// $Authors: Jihyung Kim $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/FORMAT/TextFile.h>
#include <OpenMS/MATH/STATISTICS/StatisticFunctions.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <cmath>
#include <limits>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
  @page TOPP_ConsensusFeatureGroupDetector ConsensusFeatureGroupDetector
  @brief Detecting ConsensusFeatureGroups from FLASHQuant outputs

  By default, groups must occur in every input file. Set @p min_required_replicates
  to retain groups observed in fewer files. Groups are formed in decreasing
  order of coverage, starting with complete groups. Each pass uses the existing
  abundance-based greedy matching on unassigned features. Lowering the minimum
  coverage adds groups without changing groups formed at higher coverage.
  Missing abundances are written as NA
  and missing feature indices as -1. Mass, retention time and coefficient of
  variation use observed values only. CV is written as NA when fewer than two
  abundances are observed or their mean is zero.
  With consensus input, each input file counts once and its observed abundances
  are averaged.
**/

// We do not want this class to show up in the docu:

class ConsensusFeatureGroupDetector :
    public TOPPBase,
    public ProgressLogger
{
public:
  ConsensusFeatureGroupDetector():
      TOPPBase("ConsensusFeatureGroupDetector", "Detecting ConsensusFeatureGroups from FLASHQuant outputs", false, {}, false),
      ProgressLogger()
  {
  }

private:
  String QUANT_METHOD_;
  double MASS_TOL_;
  String MASS_TOL_UNIT_;
  int RT_TOL_;
  Size REP_COUNT_;
  Size min_required_replicates_;
  bool MAX_ABUNDANCE_WHEN_DUPLICATE;
  String INDEX_COL_NAME_;
  String MASS_COL_NAME_;
  String RT_COL_NAME_;

protected:
  void registerOptionsAndFlags_() override
  {
    registerInputFileList_("in", "<files>", StringList(), "Input tsv files to align containing feature groups (output files of FLASHQuant)", true);
    setValidFormats_("in", ListUtils::create<String>("tsv"));
    registerOutputFile_("out", "<file>", "", "Output tsv file of consensus feature groups", true);
    setValidFormats_("out", ListUtils::create<String>("tsv"));

    registerDoubleOption_("mass_tol", "<value>", 100, "Mass tolerance (Da)", false);
    setMinFloat_("mass_tol", 0.0);
    registerStringOption_("mass_tol_unit", "<choice>", "ppm", "Mass tolerance unit", false);
    setValidStrings_("mass_tol_unit", {"ppm", "dalton"});
    registerIntOption_("rt_tol", "<integer>", 180, "Retention time tolerance for MedianApexRetentionTime in second", false);
    setMinInt_("rt_tol", 0);
    registerStringOption_("quant_method", "<choice>", "FeatureGroupQuantity", "Quantity value to use from FLASHQuant result", false);
    setValidStrings_("quant_method", {"FeatureGroupQuantity", "AllAreaUnderTheCurve", "SumIntensity"});

    registerIntOption_("min_required_replicates", "<integer>", 0, "Minimum number of input files with an observed feature group (0 requires all input files). Groups with higher coverage are formed first.", false);
    setMinInt_("min_required_replicates", 0);

    // advanced parameters
    registerStringOption_("consensus_as_input", "<choice>", "false", "Set it true when input files are consensus files", false, true);
    setValidStrings_("consensus_as_input", {"false", "true"});
    registerStringOption_("when_duplicate", "<choice>", "max_abundance", "Method to pick a mass when multiple candidates were found in the same replicate", false, true);
    setValidStrings_("when_duplicate", {"max_abundance", "nearest_mass"});
    registerStringOption_("index_column_name", "<value>", "FeatureGroupIndex", "The column name for feature group index in the input file", false, true);
    registerStringOption_("mass_column_name", "<value>", "MonoisotopicMass", "The column name for monoisotopic mass in the input file", false, true);
    registerStringOption_("rt_column_name", "<value>", "MedianApexRetentionTime", "The column name for apex retention time in the input file", false, true);
    registerStringOption_("intensity_column_name", "<value>", "FeatureGroupQuantity", "The column name for intensity value in the input file. "
                                                                                      "If this parameter is given, quant_method parameter value will be overwritten by this ", false, true);

  }

  struct FeatureGroup
  {
    Size rep_index; /// replicate index
    Size fgroup_index; /// FeatureGroupIndex in FLASHQuant
    double mass; /// MonoisotopicMass from FLASHQuant
    double apex_rt; /// MedianApexRetentionTime from FLASHQuant
    double abundance; /// Abundance from quant_option

    bool operator<(const FeatureGroup& fg) const
    {
      return this->mass < fg.mass;
    }
  };

  struct ConsensusFeatureGroup
  {
    double avg_mass; /// mean of observed MonoisotopicMass values from FLASHQuant
    double avg_apex_rt; /// mean of observed apex retention times
    double cv;
    std::vector<Int64> fgroup_indices; /// FeatureGroupIndex in FLASHQuant. Sorted by rep_index
    std::vector<double> abundances; /// values of QUANT_METHOD in FLASHQuant. Sorted by rep_index

    void calculate_cv()
    {
      cv = std::numeric_limits<double>::quiet_NaN();
      std::vector<double> observed;
      observed.reserve(abundances.size());
      for (double abundance : abundances)
      {
        if (std::isfinite(abundance))
        {
          observed.push_back(abundance);
        }
      }
      if (observed.size() < 2)
      {
        return;
      }
      const double mean = Math::mean(observed.begin(), observed.end());
      if (mean != 0.0)
      {
        cv = Math::sd(observed.begin(), observed.end(), mean) / mean;
      }
    }
  };

  void writeConsensusFeatureGroupInTsv(std::vector<ConsensusFeatureGroup> &consensus, String& out_path, Size input_file_count)
  {
    String header = "ConsensusFeatureGroupIndex\tAvgMonoisotopicMass\tAvgApexRetentionTime\tCoefficientOfVariation\t";
    String abundance_col_tag = "AbundanceInFile";
    String fg_index_col_tag = "FeatureGroupIndexInFile";
    String header_abundance = "";
    String header_fg_index = "";
    for (Size i = 0; i < input_file_count; ++i)
    {
      header_abundance += abundance_col_tag + i + "\t";
      header_fg_index += fg_index_col_tag + i + "\t";
    }
    header_fg_index.pop_back();
    header += header_abundance + header_fg_index + "\n";

    // start writing
    std::ofstream os(out_path);
    os << header;
    for (Size i = 0; i < consensus.size(); i++)
    {
      auto &tmp = consensus[i];
      String line = to_string(i) + "\t" + to_string(tmp.avg_mass) + "\t" + to_string(tmp.avg_apex_rt) + "\t" + (std::isfinite(tmp.cv) ? to_string(tmp.cv) : "NA") + "\t";

      for (auto &a : tmp.abundances)
      {
        line += (std::isfinite(a) ? to_string(a) : "NA") + "\t";
      }
      for (auto &f : tmp.fgroup_indices)
      {
        line += to_string(f) + "\t";
      }
      line.pop_back();
      os << line << std::endl;
    }
    os.close();
  }

  void readFLASHQuantResultFile(String &filepath, std::vector<FeatureGroup> &out_fgroups, Size rep_index)
  {
    std::vector<FeatureGroup> fgroups;

    std::ifstream data(filepath);
    std::string line;
    std::string tmp;

    // read header
    std::map<std::string, Size> header_dict;
    TextFile::getLine(data, line);
    std::stringstream tmp_lstream(line);
    Size i = 0;
    while (std::getline(tmp_lstream, tmp, '\t'))
    {
      header_dict[tmp] = i++;
    }

    // check if header_dict has column names
    if (!header_dict.count(INDEX_COL_NAME_) || !header_dict.count(MASS_COL_NAME_) || !header_dict.count(RT_COL_NAME_) || !header_dict.count(QUANT_METHOD_))
    {
      // error message parameter
      throw OpenMS::Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Given column name(s) is not found in the input file!");
    }

    // read data
    while(TextFile::getLine(data, line)) // iterate over lines
    {
      std::stringstream lstream(line);
      std::vector<String> tmp_line;
      while (std::getline(lstream, tmp, '\t')) // iterate over column
      {
        tmp_line.push_back(tmp);
      }
      FeatureGroup fg;
      fg.rep_index = rep_index;
      fg.fgroup_index = (Size) tmp_line[header_dict.at(INDEX_COL_NAME_)].toInt();
      fg.mass = tmp_line[header_dict.at(MASS_COL_NAME_)].toDouble();
      fg.apex_rt = tmp_line[header_dict.at(RT_COL_NAME_)].toDouble();
      fg.abundance = tmp_line[header_dict.at(QUANT_METHOD_)].toDouble();
      fgroups.push_back(fg);
    }
    OPENMS_LOG_INFO << ", #FeatureGroup " << fgroups.size() << std::endl;

    // update out_fgroups with result
    out_fgroups.reserve(out_fgroups.size() + distance(fgroups.begin(), fgroups.end()));
    out_fgroups.insert(out_fgroups.end(),fgroups.begin(),fgroups.end());
  }

  void readFLASHQuantConsensusFile(String &filepath, std::vector<FeatureGroup> &out_fgroups, Size rep_index)
  {
    std::vector<FeatureGroup> fgroups;

    std::ifstream data(filepath);
    std::string line;
    std::string tmp;

    // read header
    std::map<std::string, Size> header_dict;
    TextFile::getLine(data, line);
    std::stringstream tmp_lstream(line);
    Size i = 0;
    while (std::getline(tmp_lstream, tmp, '\t'))
    {
      header_dict[tmp] = i++;
    }
    Size fg_index = header_dict.at("ConsensusFeatureGroupIndex");
    Size mass_index = header_dict.at("AvgMonoisotopicMass");
    Size rt_index = header_dict.at("AvgApexRetentionTime");
    std::set<Size> abundance_index_set;
    for (auto const& [key, index] : header_dict)
    {
      if (key.find("Abundance") != std::string::npos) {
        abundance_index_set.insert(index);
      }
    }

    // read data
    while(TextFile::getLine(data, line)) // iterate over lines
    {
      std::stringstream lstream(line);
      std::vector<String> tmp_line;
      while (std::getline(lstream, tmp, '\t')) // iterate over column
      {
        tmp_line.push_back(tmp);
      }
      FeatureGroup fg;
      fg.rep_index = rep_index;
      fg.fgroup_index = (Size) tmp_line[fg_index].toInt();
      fg.mass = tmp_line[mass_index].toDouble();
      fg.apex_rt = tmp_line[rt_index].toDouble();
      std::vector<double> observed_abundances;
      for (auto const &index : abundance_index_set)
      {
        if (tmp_line.at(index) == "NA")
        {
          continue;
        }
        const double abundance = tmp_line.at(index).toDouble();
        if (std::isfinite(abundance))
        {
          observed_abundances.push_back(abundance);
        }
      }
      // Average observed abundances; an entirely missing group is invalid.
      if (observed_abundances.empty())
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Consensus group has no observed abundances.");
      }
      fg.abundance = std::accumulate(observed_abundances.begin(), observed_abundances.end(), 0.0) / observed_abundances.size();
      fgroups.push_back(fg);
    }
    OPENMS_LOG_INFO << ", #FeatureGroup " << fgroups.size() << std::endl;

    // update out_fgroups with result
    out_fgroups.reserve(out_fgroups.size() + distance(fgroups.begin(), fgroups.end()));
    out_fgroups.insert(out_fgroups.end(),fgroups.begin(),fgroups.end());
  }

  void computeConsensusFeatureGroup(std::vector<FeatureGroup> &fgroups, std::vector<ConsensusFeatureGroup> &consensus)
  {
    // sort by masses
    std::sort(fgroups.begin(), fgroups.end());

    consensus.clear();
    consensus.reserve(fgroups.size()/REP_COUNT_);

    // vector of pointer for fgroups. To link the leftover fgroups for computing consensus.
    vector<FeatureGroup*> fgroup_pointers;
    fgroup_pointers.reserve(fgroups.size());
    for (auto &f: fgroups)
    {
      fgroup_pointers.push_back(&f);
    }

    for (Size coverage = REP_COUNT_; coverage >= min_required_replicates_ && !fgroup_pointers.empty(); --coverage)
    {
      computeConsensusPass_(fgroup_pointers, consensus, coverage);
    }
    consensus.shrink_to_fit();
  }

  void computeConsensusPass_(vector<FeatureGroup*>& fgroup_pointers, std::vector<ConsensusFeatureGroup>& consensus, Size coverage)
  {
    vector<FeatureGroup*> rejected;
    while(!fgroup_pointers.empty())
    {
      /// find the FeatureGroup with the maximum abundance
      auto iter = std::max_element(fgroup_pointers.begin(), fgroup_pointers.end(),
                                   [](const FeatureGroup* a, const FeatureGroup* b){return a->abundance < b->abundance;});
      Size reference_index = iter - fgroup_pointers.begin();
      FeatureGroup* reference_fg = *iter;
      double reference_mass = reference_fg->mass;
      double mass_tolerance = MASS_TOL_;
      if (MASS_TOL_UNIT_ == "ppm")
      {
        mass_tolerance *= reference_mass;
      }

      /// collect FeatureGroup within mass and rt tolerance
      std::vector<FeatureGroup*> candidate_fgs;
      std::vector<Size> candidate_indices; // index from fgroup_pointers
      // iter to right side (larger masses than reference FeatureGroup)
      ++iter; // move forward to reference+1 point
      for(; (iter<fgroup_pointers.end()) && ((*iter)->mass - reference_mass <= mass_tolerance) ; ++iter)
      {
        // check if RT tolerance matches
        if (std::abs((*iter)->apex_rt - reference_fg->apex_rt) > RT_TOL_)
        {
          continue;
        }
        // ignore the FeatureGroup from the same RepIndex to the reference
        if ((*iter)->rep_index == reference_fg->rep_index)
        {
          continue;
        }
        candidate_fgs.push_back(*iter);
        candidate_indices.push_back(iter - fgroup_pointers.begin());
      }
      // iter to left side (smaller masses than reference FeatureGroup)
      iter = fgroup_pointers.begin() + reference_index;
      while (iter != fgroup_pointers.begin())
      {
        --iter;
        if (reference_mass - (*iter)->mass > mass_tolerance)
        {
          break;
        }
        if (std::abs((*iter)->apex_rt - reference_fg->apex_rt) > RT_TOL_)
        {
          continue;
        }
        // ignore the FeatureGroup from the same RepIndex to the reference
        if ((*iter)->rep_index == reference_fg->rep_index)
        {
          continue;
        }
        candidate_fgs.push_back(*iter);
        candidate_indices.push_back(iter - fgroup_pointers.begin());
      }

      /// check if the collected masses are from multiple replicates (Except for the reference)
      std::set<Size> rep_set;
      for (auto& tmp : candidate_fgs)
      {
        rep_set.insert(tmp->rep_index);
      }
      // Defer rejected references until the next coverage pass.
      if (rep_set.size() + 1 < coverage)
      {
        rejected.push_back(reference_fg);
        fgroup_pointers.erase(fgroup_pointers.begin() + reference_index);
        continue;
      }

      /// Among the candidates from the same replicate, the one with the highest abundance wins.
      std::vector<FeatureGroup*> collected_fgs(REP_COUNT_);
      std::vector<Size> collected_indices; // index from fgroups (for erase, later)
      for (Size rep_index : rep_set)
      {
        Size chosen_index = MAX_ABUNDANCE_WHEN_DUPLICATE? getIndexOfMaxAdundanceFromFGs(candidate_fgs, rep_index) :
                                                           getIndexOfNearestMassFromFGs(candidate_fgs, rep_index, reference_mass);
        collected_fgs[rep_index] = candidate_fgs[chosen_index];
        collected_indices.push_back(candidate_indices[chosen_index]);
      }
      // add reference to the consensus fg list
      collected_fgs[reference_fg->rep_index] = reference_fg;
      collected_indices.push_back(reference_index);

      /// save the collected FeatureGroups to output
      ConsensusFeatureGroup cfg;
      std::sort(collected_indices.begin(), collected_indices.end(), greater<Size>()); // to remove indices from the largest number
      double accum_mass = .0;
      double accum_rt = .0;
      for (Size i = 0; i < collected_fgs.size(); ++i)
      {
        // save data
        if (collected_fgs[i] == nullptr)
        {
          cfg.fgroup_indices.push_back(-1);
          cfg.abundances.push_back(std::numeric_limits<double>::quiet_NaN());
          continue;
        }
        cfg.fgroup_indices.push_back(static_cast<Int64>(collected_fgs[i]->fgroup_index));
        cfg.abundances.push_back(collected_fgs[i]->abundance);
        accum_mass += collected_fgs[i]->mass;
        accum_rt += collected_fgs[i]->apex_rt;
      }
      for (Size index : collected_indices)
      {
        fgroup_pointers.erase(fgroup_pointers.begin() + index);
      }
      cfg.avg_mass = accum_mass / collected_indices.size();
      cfg.avg_apex_rt = accum_rt / collected_indices.size();
      cfg.calculate_cv();
      consensus.push_back(cfg);
    }
    // Pointers refer to the same mass-sorted vector. Restore its original
    // order, including equal-mass features, for deterministic matching.
    std::sort(rejected.begin(), rejected.end());
    fgroup_pointers.swap(rejected);
  }

  Size getIndexOfMaxAdundanceFromFGs(std::vector<FeatureGroup*> &candidate_fgs, Size current_rep_index)
  {
    double max_abundance = .0;
    Size chosen_index = 0; // index of candidate_fgs
    for (Size i = 0; i < candidate_fgs.size(); ++i)
    {
      if (candidate_fgs[i]->rep_index != current_rep_index) // ignore the candidate from different replicate
      {
        continue;
      }
      if (max_abundance > candidate_fgs[i]->abundance)
      {
        continue;
      }
      max_abundance = candidate_fgs[i]->abundance;
      chosen_index = i;
    }
    return chosen_index;
  }

  Size getIndexOfNearestMassFromFGs(std::vector<FeatureGroup*> &candidate_fgs, Size &current_rep_index, double reference_mass)
  {
    double mass_difference = INFINITY;
    Size chosen_index = 0; // index of candidate_fgs
    for (Size i = 0; i < candidate_fgs.size(); ++i)
    {
      if (candidate_fgs[i]->rep_index != current_rep_index) // ignore the candidate from different replicate
      {
        continue;
      }
      double tmp_diff = abs(candidate_fgs[i]->mass - reference_mass);
      if (mass_difference < tmp_diff)
      {
        continue;
      }
      mass_difference = tmp_diff;
      chosen_index = i;
    }
    return chosen_index;
  }

  ExitCodes main_(int, const char**) override
  {
    //-------------------------------------------------------------
    // Parameter handling
    //-------------------------------------------------------------
    StringList ins = getStringList_("in");
    String out = getStringOption_("out");

    MASS_TOL_ = getDoubleOption_("mass_tol");
    MASS_TOL_UNIT_ = getStringOption_("mass_tol_unit");
    RT_TOL_ = getIntOption_("rt_tol");
    QUANT_METHOD_ = getStringOption_("quant_method");
    REP_COUNT_ = ins.size();
    min_required_replicates_ = getIntOption_("min_required_replicates");
    if (min_required_replicates_ == 0)
    {
      min_required_replicates_ = REP_COUNT_;
    }
    if (REP_COUNT_ == 0 || min_required_replicates_ > REP_COUNT_)
    {
      OPENMS_LOG_ERROR << "Minimum coverage exceeds the number of input files." << std::endl;
      return ILLEGAL_PARAMETERS;
    }
    String consensus_input = getStringOption_("consensus_as_input");
    if (getStringOption_("when_duplicate") == "max_abundance")
      MAX_ABUNDANCE_WHEN_DUPLICATE = true;
    else
      MAX_ABUNDANCE_WHEN_DUPLICATE = false;
    if (MASS_TOL_UNIT_ == "ppm")
    {
      MASS_TOL_ *= 1e-6;
    }

    INDEX_COL_NAME_ = getStringOption_("index_column_name");
    MASS_COL_NAME_ = getStringOption_("mass_column_name");
    RT_COL_NAME_ = getStringOption_("rt_column_name");
    String intensity_column = getStringOption_("intensity_column_name");
    if (intensity_column != "FeatureGroupQuantity")
    {
      QUANT_METHOD_ = intensity_column;
    }

    //-------------------------------------------------------------
    // loading input
    //-------------------------------------------------------------
    std::vector<FeatureGroup> feat_groups;
    if (consensus_input == "false")
    {
      for (Size i = 0; i < ins.size(); ++i)
      {
        OPENMS_LOG_INFO << ins[i] << " as File" << i ;
        readFLASHQuantResultFile(ins[i], feat_groups, i);
      }
    }
    else
    {
      for (Size i = 0; i < ins.size(); ++i)
      {
        OPENMS_LOG_INFO << ins[i] << " as File" << i ;
        readFLASHQuantConsensusFile(ins[i], feat_groups, i);
      }
    }

    //-------------------------------------------------------------
    // calculate consensus feature groups
    //-------------------------------------------------------------
    std::vector<ConsensusFeatureGroup> consensus;
    computeConsensusFeatureGroup(feat_groups, consensus);
    cout << "#consensus=" << consensus.size() << endl;

    //-------------------------------------------------------------
    // writing output
    //-------------------------------------------------------------
    writeConsensusFeatureGroupInTsv(consensus, out, ins.size());

    return EXECUTION_OK;
  }
};

int main(int argc, const char ** argv)
{
  ConsensusFeatureGroupDetector tool;
  return tool.main(argc, argv);
}
