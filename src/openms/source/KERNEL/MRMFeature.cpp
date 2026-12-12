// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/MRMFeature.h>

#include <stdexcept>

namespace OpenMS
{
  namespace
  {
    /// thrown for an unknown feature key; kept out of line so the lookups stay small
    [[noreturn]] void throwUnknownKey_(const std::string& key)
    {
      throw std::out_of_range("MRMFeature: unknown feature key '" + key + "'");
    }

    /// append @p feature to @p features and register its index under @p key
    template <typename FeatureT>
    void addIndexedFeature(MRMFeature::FeatureListType& features, std::map<std::string, int>& index_map,
                           FeatureT&& feature, const std::string& key)
    {
      features.push_back(std::forward<FeatureT>(feature));
      index_map[key] = static_cast<int>(features.size()) - 1;
    }

    /// append the keys of @p index_map to @p result
    void appendKeys(const std::map<std::string, int>& index_map, std::vector<std::string>& result)
    {
      for (const auto& [id, index] : index_map)
      {
        result.push_back(id);
      }
    }
  }

  MRMFeature::MRMFeature() = default;

  MRMFeature::MRMFeature(const MRMFeature & rhs) = default;

  MRMFeature & MRMFeature::operator=(const MRMFeature & rhs) = default;

  MRMFeature::~MRMFeature() = default;

  const OpenSwath_Scores & MRMFeature::getScores() const
  {
    return pg_scores_;
  }

  OpenSwath_Scores & MRMFeature::getScores()
  {
    return pg_scores_;
  }

  void MRMFeature::setScores(const OpenSwath_Scores & scores)
  {
    pg_scores_ = scores;
  }

  void MRMFeature::addScore(const std::string & score_name, double score)
  {
    setMetaValue(score_name, score);
  }

  void MRMFeature::addFeature(const Feature & feature, const std::string& key)
  {
    addIndexedFeature(features_, feature_map_, feature, key);
  }

  void MRMFeature::addFeature(Feature && feature, const std::string& key)
  {
    addIndexedFeature(features_, feature_map_, std::move(feature), key);
  }

  Feature & MRMFeature::getFeature(const std::string& key) 
  {
    const auto it = feature_map_.find(key);
    if (it == feature_map_.end()) [[unlikely]]
    {
      throwUnknownKey_(key);
    }
    return features_[it->second];
  }

  const Feature & MRMFeature::getFeature(const std::string& key) const 
  {
    const auto it = feature_map_.find(key);
    if (it == feature_map_.end()) [[unlikely]]
    {
      throwUnknownKey_(key);
    }
    return features_[it->second];
  }

  const std::vector<Feature> & MRMFeature::getFeatures() const
  {
    return features_;
  }

  void MRMFeature::getFeatureIDs(std::vector<std::string> & result) const
  {
    appendKeys(feature_map_, result);
  }

  void MRMFeature::addPrecursorFeature(const Feature & feature, const std::string& key)
  {
    addIndexedFeature(precursor_features_, precursor_feature_map_, feature, key);
  }

  void MRMFeature::addPrecursorFeature(Feature && feature, const std::string& key)
  {
    addIndexedFeature(precursor_features_, precursor_feature_map_, std::move(feature), key);
  }

  void MRMFeature::getPrecursorFeatureIDs(std::vector<std::string> & result) const
  {
    appendKeys(precursor_feature_map_, result);
  }

  Feature & MRMFeature::getPrecursorFeature(const std::string& key)
  {
    const auto it = precursor_feature_map_.find(key);
    if (it == precursor_feature_map_.end()) [[unlikely]]
    {
      throwUnknownKey_(key);
    }
    return precursor_features_[it->second];
  }

  const Feature & MRMFeature::getPrecursorFeature(const std::string& key) const
  {
    const auto it = precursor_feature_map_.find(key);
    if (it == precursor_feature_map_.end()) [[unlikely]]
    {
      throwUnknownKey_(key);
    }
    return precursor_features_[it->second];
  }

  void MRMFeature::IDScoresAsMetaValue(bool decoy, const OpenSwath_Ind_Scores& idscores)
  {
    const std::string id = decoy ? "id_decoy_" : "id_target_";
    setMetaValue(id + "transition_names", idscores.ind_transition_names);
    setMetaValue(id + "num_transitions", idscores.ind_num_transitions);
    setMetaValue(id + "area_intensity", idscores.ind_area_intensity);
    setMetaValue(id + "total_area_intensity", idscores.ind_total_area_intensity);
    setMetaValue(id + "intensity_score", idscores.ind_intensity_score);
    setMetaValue(id + "intensity_ratio_score", idscores.ind_intensity_ratio);
    setMetaValue(id + "apex_intensity", idscores.ind_apex_intensity);
    setMetaValue(id + "peak_apex_position", idscores.ind_apex_position);
    setMetaValue(id + "width_at_50", idscores.ind_fwhm);
    setMetaValue(id + "total_mi", idscores.ind_total_mi);
    setMetaValue(id + "ind_log_intensity", idscores.ind_log_intensity);
    setMetaValue(id + "ind_xcorr_coelution", idscores.ind_xcorr_coelution_score);
    setMetaValue(id + "ind_xcorr_shape", idscores.ind_xcorr_shape_score);
    setMetaValue(id + "ind_log_sn_score", idscores.ind_log_sn_score);
    setMetaValue(id + "ind_isotope_correlation", idscores.ind_isotope_correlation);
    setMetaValue(id + "ind_isotope_overlap", idscores.ind_isotope_overlap);
    setMetaValue(id + "ind_massdev_score", idscores.ind_massdev_score);
    setMetaValue(id + "ind_mi_score", idscores.ind_mi_score);
    setMetaValue(id + "ind_mi_ratio_score", idscores.ind_mi_ratio);

    // Ion mobility scores
    setMetaValue(id + "ind_im_drift", idscores.ind_im_drift);
    setMetaValue(id + "ind_im_drift_left", idscores.ind_im_drift_left);
    setMetaValue(id + "ind_im_drift_right", idscores.ind_im_drift_right);
    setMetaValue(id + "ind_im_delta", idscores.ind_im_delta);
    setMetaValue(id + "ind_im_delta_score", idscores.ind_im_delta_score);
    setMetaValue(id + "ind_im_log_intensity", idscores.ind_im_log_intensity);
    setMetaValue(id + "ind_im_contrast_coelution", idscores.ind_im_contrast_coelution);
    setMetaValue(id + "ind_im_contrast_shape", idscores.ind_im_contrast_shape);
    setMetaValue(id + "ind_im_sum_contrast_coelution", idscores.ind_im_sum_contrast_coelution);
    setMetaValue(id + "ind_im_sum_contrast_shape", idscores.ind_im_sum_contrast_shape);

    // peak shape metrics
    setMetaValue(id + "ind_start_position_at_5", idscores.ind_start_position_at_5);
    setMetaValue(id + "ind_end_position_at_5", idscores.ind_end_position_at_5);
    setMetaValue(id + "ind_start_position_at_10", idscores.ind_start_position_at_10);
    setMetaValue(id + "ind_end_position_at_10", idscores.ind_end_position_at_10);
    setMetaValue(id + "ind_start_position_at_50", idscores.ind_start_position_at_50);
    setMetaValue(id + "ind_end_position_at_50", idscores.ind_end_position_at_50);
    setMetaValue(id + "ind_total_width", idscores.ind_total_width);
    setMetaValue(id + "ind_tailing_factor", idscores.ind_tailing_factor);
    setMetaValue(id + "ind_asymmetry_factor", idscores.ind_asymmetry_factor);
    setMetaValue(id + "ind_slope_of_baseline", idscores.ind_slope_of_baseline);
    setMetaValue(id + "ind_baseline_delta_2_height", idscores.ind_baseline_delta_2_height);
    setMetaValue(id + "ind_points_across_baseline", idscores.ind_points_across_baseline);
    setMetaValue(id + "ind_points_across_half_height", idscores.ind_points_across_half_height);
  }
}

