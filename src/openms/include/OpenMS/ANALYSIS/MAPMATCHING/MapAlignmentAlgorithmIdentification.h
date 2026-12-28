// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Eva Lange, Clemens Groepl, Hendrik Weisser $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/MAPMATCHING/TransformationDescription.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/DATASTRUCTURES/TypeAliases.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <cmath>  // for "abs"
#include <limits> // for "max"
#include <map>

namespace OpenMS
{
  /* Concept for FeatureMap or ConsensusMap*/
  template <typename MapType>
  concept IsFCMap = std::same_as<MapType, OpenMS::FeatureMap> || std::same_as<MapType, OpenMS::ConsensusMap>; 

  class AnnotatedMSRun;

  /**
    @brief A map alignment algorithm based on peptide identifications from MS2 spectra.

    PeptideIdentification instances are grouped by sequence of the respective best-scoring PeptideHit and retention time data is collected (PeptideIdentification::getRT()).
    ID groups with the same sequence in different maps represent points of correspondence between the maps and form the basis of the alignment.
    Only the best PSM per spectrum is considered as the correct identification.

    Each map is aligned to a reference retention time scale.
    This time scale can come from a separate reference (setReference()) or from one of the input maps (@p reference_index in align()).
    If neither is given, parameter @p auto_reference decides: by default ("best_run"), the input map that shares the most identified sequences with every other map becomes the reference,
    i.e. the map whose smallest number of shared sequences with any other map is largest (on ties, the map with the most identified sequences), so that every map can be aligned to it.
    With "consensus", the time scale is computed as a consensus of the input maps (median retention times over all maps of the ID groups).
    A consensus is also used if no map shares at least two sequences with every other map.
    If the chosen map leaves other maps with fewer than @p auto_reference_min_points alignment points (after removing outliers, see @p max_rt_shift), and one of them shares at least that many sequences with other maps,
    every map and a consensus are tried as the reference, and the choice that gives the most maps at least that many points is used (on ties, the first choice is kept, and a map is preferred over a consensus).
    A consensus favors none of the maps, but every map contributes to the consensus it is aligned to, so larger shifts between maps are only partly corrected.
    The maps are then aligned to this scale as follows:\n
    The median retention time of each ID group in a map is mapped to the reference retention time of this group.
    Cubic spline smoothing is used to convert this mapping to a smooth function.
    Retention times in the map are transformed to the consensus scale by applying this function.

    @htmlinclude OpenMS_MapAlignmentAlgorithmIdentification.parameters

    @ingroup MapAlignment
  */
  class OPENMS_DLLAPI MapAlignmentAlgorithmIdentification :
    public DefaultParamHandler,
    public ProgressLogger
  {
public:
    /// Default constructor
    MapAlignmentAlgorithmIdentification();

    /// Destructor
    ~MapAlignmentAlgorithmIdentification() override;

    // Set a reference for the alignment
    template <typename DataType> void setReference(const DataType& data)
    {
      reference_.clear();
      if (data.empty()) return; // empty input resets the reference
      SeqToList rt_data;
      // set these here because "checkParameters_" may not have been called yet:
      use_feature_rt_ = param_.getValue("use_feature_rt").toBool();
      score_cutoff_ = param_.getValue("score_cutoff").toBool();
      score_type_ = StringUtils::toStr(param_.getValue("score_type"));
      score_definition_.reset();
      min_score_ = param_.getValue("min_score");
      use_adducts_ = param_.getValue("use_adducts").toBool();
      bool sorted = getRetentionTimes_(data, rt_data);
      computeMedians_(rt_data, reference_, sorted);

      if (reference_.empty())
      {
        throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not extract retention time information from the reference file");
      }
    }

    /**
      @brief Align feature maps, consensus maps, or peptide identifications.

      @param[in] data Vector of input data (FeatureMap, ConsensusMap, or @p PeptideIdentificationList) that should be aligned.
      @param[out] transformations Vector of RT transformations that will be computed.
      @param[in] reference_index Index in @p data of the reference to align to, if any. If -1 and no reference was set with setReference(), parameter @p auto_reference determines the reference.

      @throw Exception::MissingInformation Not enough suitable RT data to perform alignment
    */
    template <typename DataType>
    void align(const std::vector<DataType>& data,
               std::vector<TransformationDescription>& transformations,
               Int reference_index = -1)
    {
      // is reference one of the input files?
      bool use_internal_reference = (reference_index >= 0);
      // Drop any reference_ left over from a previous align() call before
      // checkParameters_ counts it as an extra run; setReference() further
      // down repopulates reference_ for this invocation. External references
      // set explicitly via setReference() are preserved (reference_index < 0).
      if (use_internal_reference) reference_.clear();

      checkParameters_(data.size());
      startProgress(0, 3, "aligning maps");

      reference_index_ = reference_index;
      if (use_internal_reference)
      {
        if (reference_index >= Int(data.size()))
        {
          throw Exception::IndexOverflow(__FILE__, __LINE__,
                                         OPENMS_PRETTY_FUNCTION,
                                         reference_index, data.size());
        }
        setReference(data[reference_index]);
      }

      // one set of RT data for each input map, except reference (if any):
      std::vector<SeqToList> rt_data(data.size() - use_internal_reference);
      bool all_sorted = true;
      for (Size i = 0, j = 0; i < data.size(); ++i)
      {
        if ((reference_index >= 0) && (i == Size(reference_index)))
        {
          continue; // skip reference map, if any
        }
        all_sorted &= getRetentionTimes_(data[i], rt_data[j++]);
      }
      setProgress(1);

      if (!use_internal_reference && reference_.empty())
      {
        alignToAutoReference_(rt_data, transformations, all_sorted);
      }
      else
      {
        computeTransformations_(rt_data, transformations, all_sorted);
      }
      // a reference taken from the input maps must not carry over into the next call:
      if (reference_index_ >= 0) reference_.clear();
      setProgress(2);

      setProgress(3);
      endProgress();
    }

protected:

    /// Type to store retention times given for individual peptide sequences
    typedef std::map<std::string, DoubleList> SeqToList;

    /// Type to store one representative retention time per peptide sequence
    typedef std::map<std::string, double> SeqToValue;

    /// Index of input file to use as reference (if any)
    Int reference_index_;

    /// Reference retention times (per peptide sequence)
    SeqToValue reference_;

    /// Minimum number of runs a peptide must occur in
    Size min_run_occur_;

    /// Use feature RT instead of RT from best peptide ID in the feature?
    bool use_feature_rt_{};

    /// Consider differently adducted IDs as different?
    bool use_adducts_{};

    /// Without a given reference, align to a consensus of all maps (instead of the map that shares the most IDs with the others)?
    bool consensus_reference_{};

    /// Number of alignment points that the automatically chosen reference map should provide for every other map (else a consensus is tried)
    Size auto_reference_min_points_{};

    /// Minimum score to reach for a peptide to be considered
    double min_score_;

    /// Actually use the above defined score_cutoff? Needed since it is hard to define a non-cutting score for a user.
    bool score_cutoff_{};

    /// Score type to use for filtering
    std::string score_type_;

    /// Score that identification data are ranked by: the first input (or the reference) selects it, the other inputs use it
    std::optional<IdentificationData::ScoreDefinition> score_definition_;

    /**
      @brief Does @p hit of @p peptide pass the score cut-off ('score_cutoff', 'min_score')?

      The score direction is that of @p peptide, so identifications with different score directions are each filtered correctly.
    */
    bool passesScoreCutoff_(const PeptideIdentification& peptide, const PeptideHit& hit) const
    {
      if (!score_cutoff_) return true;
      return peptide.isHigherScoreBetter() ? hit.getScore() >= min_score_ : hit.getScore() <= min_score_;
    }

    /**
      @brief Compute the median retention time for each peptide sequence

      @param[in,out] rt_data Lists of RT values for diff. peptide sequences (input, will be sorted)
      @param[out] medians Median RT values for the peptide sequences (output)
      @param[in] sorted Are RT lists already sorted?

      @throw Exception::IllegalArgument if the input list is empty
    */
    void computeMedians_(SeqToList& rt_data, SeqToValue& medians,
                         bool sorted = false);

    /**
      @brief Collect retention time data from peptide IDs

      @param[in] peptides Input peptide IDs (lists of peptide hits will be sorted)
      @param[out] rt_data Lists of RT values for diff. peptide sequences (output)

      @return Are the RTs already sorted? (Here: false)
    */
    bool getRetentionTimes_(const PeptideIdentificationList& peptides,
                            SeqToList& rt_data);

    /**
      @brief Collect retention time data from spectrum matches

      @param[in] id_data Input identification data
      @param[out] rt_data Lists of RT values for diff. spectrum matches (output)

      @return Are the RTs already sorted? (Here: false)
    */
    // "id_data" can't be "const" here or template resolution will fail
    bool getRetentionTimes_(const IdentificationData& id_data, SeqToList& rt_data);

    /**
      @brief Collect retention time data from peptide IDs contained in feature maps or consensus maps

      The following global flags (mutually exclusive) influence the processing:\n
      Depending on @p use_unassigned_peptides, unassigned peptide IDs are used in addition to IDs annotated to features.\n
      Depending on @p use_feature_rt, feature retention times are used instead of peptide retention times.
      Depending on @p score_cutoff and min_score, only peptide IDs whose best hit reaches the minimum score are used (in the
      score direction of each peptide ID).

      @param[in] features Input features for RT data
      @param[out] rt_data Lists of RT values for diff. peptide sequences (output)

      @return Are the RTs already sorted? (Here: true)
    */

    bool getRetentionTimes_(const IsFCMap auto& features, SeqToList& rt_data)
    {
      for (auto feat_it = features.cbegin(); feat_it != features.cend(); ++feat_it)
      {
        if (use_feature_rt_)
        {
          // find the peptide ID closest in RT to the feature centroid (among those that pass the score cut-off):
          std::string sequence;
          double rt_distance = std::numeric_limits<double>::max();
          bool any_passing = false;
          for (PeptideIdentificationList::const_iterator pep_it =
                 feat_it->getPeptideIdentifications().begin(); pep_it !=
                 feat_it->getPeptideIdentifications().end(); ++pep_it)
          {
            if (!pep_it->getHits().empty())
            {
              double current_distance = fabs(pep_it->getRT() -
                                             feat_it->getRT());
              if (current_distance < rt_distance)
              {
                const PeptideHit* best_hit = getBestScoringHit(pep_it->getHits(), pep_it->isHigherScoreBetter());
                if (best_hit && passesScoreCutoff_(*pep_it, *best_hit))
                {
                  sequence = best_hit->getSequence().toString();
                  rt_distance = current_distance;
                  any_passing = true;
                }
              }
            }
          }

          // a feature without a passing identification has no sequence (and is no alignment point)
          if (any_passing) rt_data[sequence].push_back(feat_it->getRT());
        }
        else
        {
          getRetentionTimes_(feat_it->getPeptideIdentifications(), rt_data);
        }
      }

      if (!use_feature_rt_ &&
          param_.getValue("use_unassigned_peptides").toBool())
      {
        getRetentionTimes_(features.getUnassignedPeptideIdentifications(),
                           rt_data);
      }

      // remove duplicates (can occur if a peptide ID was assigned to several
      // features due to overlap or annotation tolerance):
      for (SeqToList::iterator rt_it = rt_data.begin(); rt_it != rt_data.end();
           ++rt_it)
      {
        DoubleList& rt_values = rt_it->second;
        sort(rt_values.begin(), rt_values.end());
        DoubleList::iterator it = unique(rt_values.begin(), rt_values.end());
        rt_values.resize(it - rt_values.begin());
      }
      return true; // RTs were already sorted for duplicate detection
    }

    /**
      @brief Compute retention time transformations from RT data grouped by peptide sequence

      @param[in,out] rt_data Lists of RT values for diff. peptide sequences, per dataset (input, will be sorted)
      @param[out] transforms Resulting transformations, per dataset (output)
      @param[in] sorted Are RT lists already sorted?
      @param[in] verbose Log the number of alignment points per dataset?
    */
    void computeTransformations_(std::vector<SeqToList>& rt_data,
                                 std::vector<TransformationDescription>&
                                 transforms, bool sorted = false, bool verbose = true);

    /**
      @brief Choose the input map that shares the most identified sequences with every other map as the reference

      Only sequences that occur in at least @p min_run_occur maps count. The reference is the map whose smallest number of shared sequences with any other map is largest;
      on ties, the map with the most identified sequences (then the first of those) is used.

      @param[in] rt_data Lists of RT values for diff. peptide sequences, per input map
      @return Index of the reference map in @p rt_data, or -1 if no map shares at least two sequences with every other map (so that a consensus should be used)
    */
    Int selectReference_(const std::vector<SeqToList>& rt_data) const;

    /**
      @brief Compute RT transformations without a given reference, as parameter @p auto_reference asks

      With "best_run", aligns to the map chosen by selectReference_() and sets #reference_index_ accordingly. If that leaves maps with fewer than @p auto_reference_min_points
      alignment points, and one of them shares at least that many sequences with other maps, every map and a consensus of all maps are tried as the reference.
      The choice that gives the most maps at least that many points (the reference counts) is used; on ties, the first choice is kept, then the map with
      the largest smallest number of points among those maps is preferred, and a map is preferred over a consensus.

      @param[in,out] rt_data Lists of RT values for diff. peptide sequences, per input map (input, will be sorted)
      @param[out] transforms Resulting transformations, per input map (output)
      @param[in] sorted Are RT lists already sorted?
    */
    void alignToAutoReference_(std::vector<SeqToList>& rt_data,
                               std::vector<TransformationDescription>& transforms,
                               bool sorted);

    /**
      @brief Compute RT transformations with one of the input maps as the reference

      Sets #reference_index_ to @p index. @p rt_data is unchanged afterwards, except that its RT lists are sorted.

      @param[in,out] rt_data Lists of RT values for diff. peptide sequences, per input map (input, will be sorted)
      @param[in] index Index of the reference map in @p rt_data
      @param[out] transforms Resulting transformations, per input map (output)
      @param[in] sorted Are RT lists already sorted?
      @param[in] verbose Log the number of alignment points per map?
    */
    void alignToInput_(std::vector<SeqToList>& rt_data, Size index,
                       std::vector<TransformationDescription>& transforms,
                       bool sorted, bool verbose);

    /**
      @brief Check that parameter values are valid

      Currently only 'min_run_occur' is checked.

      @param[in] runs Number of runs (input files) to be aligned
    */
    void checkParameters_(const Size runs);

    /**
      @brief Get reference retention times

      If a reference file is supplied via the @p reference parameter, extract retention time information and store it in #reference_.
    */
    void getReference_();

    /**
      @brief Helper function to find/define the score type for processing IdentificationData

      The first input (or the reference) selects the score: the one named by parameter "score_type", or else its primary
      score. The other inputs use the same score definition, or else the only one with its name and score direction
      (e.g. from another version of its software).

      @return The score definition to rank the matches of @p id_data by

      @throw Exception::InvalidParameter if "score_type" names several score definitions of @p id_data
      @throw Exception::IllegalArgument if several score definitions of @p id_data could be the selected one
      @throw Exception::MissingInformation if @p id_data has no such score
     */
    IdentificationData::ScoreDefinition handleIdDataScoreType_(const IdentificationData& id_data);

    /**
      @brief Get the best-scoring PeptideHit from a list of hits

      @param[in] hits List of peptide hits
      @param[in] is_higher_score_better Decides if higher score is better in deciding best scoring hit

      @return Pointer to the best-scoring hit, or nullptr if the list is empty
    */
    const PeptideHit* getBestScoringHit(const std::vector<PeptideHit>& hits, const bool is_higher_score_better);

private:

    /// Copy constructor intentionally not implemented -> private
    MapAlignmentAlgorithmIdentification(const MapAlignmentAlgorithmIdentification&);

    ///Assignment operator intentionally not implemented -> private
    MapAlignmentAlgorithmIdentification& operator=(const MapAlignmentAlgorithmIdentification&);

  };

} // namespace OpenMS
