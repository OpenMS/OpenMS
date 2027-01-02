// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/CONCEPT/Constants.h>

namespace OpenMS
{
  /// Enum to specify the overlap detection mode
  enum class FeatureOverlapMode
  {
    CONVEX_HULL,     ///< Use convex hull bounding boxes (default)
    TRACE_LEVEL,     ///< Check overlap at trace level (like CONVEX_HULL, if one of the features has no mass traces with signal)
    CENTROID_BASED   ///< Check overlap based on centroid distances
  };

  /// Enum to specify how intensities are combined when merging features
  enum class MergeIntensityMode
  {
    SUM,  ///< Sum intensities of merged features (default)
    MAX   ///< Keep maximum intensity
  };

  /// Structure to hold centroid-based overlap tolerances
  struct CentroidTolerances
  {
    double rt_tolerance = 5.0;        ///< Maximum RT difference in seconds
    double mz_tolerance = 0.05;       ///< Maximum m/z difference in Da
    bool require_same_charge = true;  ///< Whether to require identical charge states
    bool require_same_im = false;     ///< Whether to require identical FAIMS CV (or both missing)
  };

  class OPENMS_DLLAPI FeatureOverlapFilter
  {
    public:
    
    /// Enum to specify the overlap detection mode (alias for backward compatibility)
    using OverlapMode = FeatureOverlapMode;
    
    /*
        @brief Filter overlapping features using a spatial datastructure (quadtree).
               Retains only the best feature in each cluster of overlapping features.

        @param[in] FeatureComparator must implement the concept of a less comparator.
               If several features overlap, the feature that evaluates as "smallest" is considered the best (according to the passed comparator) and is kept.
               The other overlapping features are removed and FeatureOverlapCallback evaluated on them.
               Default: overall feature quality.

        @param[in] FeatureOverlapCallback(best_in_cluster, f) is called if a feature f overlaps with a feature best_in_cluster.
               FeatureOverlapCallback provides a customization point to e.g.:
              - transfer information from the soon-to-be-removed feature f over to the best_in_cluster feature
              - gather overlap statistics
              - help in debugging
              - etc.
              in form of a callable.
              If the FeatureOverlapCallback returns false, the overlapping feature will be treated as not overlapping with best_in_cluster (and not removed).
              Default: function that just returns true.

        @param[in] check_overlap_at_trace_level If true, features whose convex hull bounding boxes overlap are only considered overlapping
               if at least one pair of their mass traces (subordinates) overlaps as well.
               If one of the two features has no subordinates, or none with signal, the overlap of the convex hull bounding boxes is sufficient.
               The m/z range of a mass trace is taken from the convex hull of the feature with the same index; mass traces without one are ignored.
               If false, only the convex hull bounding boxes are compared.
               In both cases, the position (RT, m/z) of a feature without convex hulls is used instead of its bounding box.
               Default: true.

        @ingroup Datareduction
    */
    static void filter(FeatureMap& fmap, 
      std::function<bool(const Feature&, const Feature&)> FeatureComparator = [](const Feature& left, const Feature& right){ return left.getOverallQuality() > right.getOverallQuality(); },
      std::function<bool(Feature&, Feature&)> FeatureOverlapCallback = [](Feature&, Feature&){ return true; },
      bool check_overlap_at_trace_level = true);
      
    /*
        @brief Filter overlapping features with configurable overlap detection mode.
               Extended version that allows choosing between different overlap detection strategies.

        @param[in,out] fmap The feature map to filter
        @param[in] FeatureComparator Comparator to determine the best feature in overlapping clusters
        @param[in] FeatureOverlapCallback Callback function called when features overlap
        @param[in] mode The overlap detection mode to use
        @param[in] tolerances Tolerances for centroid-based overlap detection (only used when mode == CENTROID_BASED)

        @ingroup Datareduction
    */
    static void filter(FeatureMap& fmap,
      std::function<bool(const Feature&, const Feature&)> FeatureComparator,
      std::function<bool(Feature&, Feature&)> FeatureOverlapCallback,
      FeatureOverlapMode mode,
      const CentroidTolerances& tolerances = CentroidTolerances());

    /**
        @brief Create a callback function for merging overlapping features.

        Creates a callback suitable for use with filter() that merges feature information
        when features overlap. The callback:
        - Combines intensities according to intensity_mode (SUM or MAX)
        - Optionally stores merge tracking information as meta values:
          - "merged_centroid_rts": vector of RT positions from all merged features
          - "merged_centroid_mzs": vector of m/z positions from all merged features
          - "merged_centroid_IMs": vector of FAIMS CV values (only if FAIMS_CV present on features)
          - "FAIMS_merge_count": count of merged FAIMS CV values

        This callback is designed to work with features that may or may not have FAIMS CV
        annotations. Features without FAIMS_CV will simply not contribute to merged_centroid_IMs.

        @param[in] intensity_mode How to combine intensities: SUM adds all intensities,
                              MAX keeps the highest intensity (default: SUM)
        @param[in] write_meta_values If true, write merge tracking meta values to the surviving
                                 feature for debugging/analysis (default: true)
        @return A callback function suitable for use with filter()
    */
    static std::function<bool(Feature&, Feature&)> createFAIMSMergeCallback(
      MergeIntensityMode intensity_mode = MergeIntensityMode::SUM,
      bool write_meta_values = true);

    /**
        @brief Merge overlapping features based on centroid distances.

        Identifies features whose centroids are within the specified RT and m/z tolerances
        and merges them into a single representative feature. This is primarily designed for
        FAIMS data where the same analyte is detected at multiple compensation voltages.

        The feature with the highest intensity is kept as the representative. Depending on
        intensity_mode, intensities are either summed or the maximum is kept.

        When write_meta_values is true, the following meta values are stored on merged features:
        - "merged_centroid_rts": RT positions of all features that were merged
        - "merged_centroid_mzs": m/z positions of all features that were merged
        - "merged_centroid_IMs": FAIMS CV values (if present on the original features)
        - "FAIMS_merge_count": number of FAIMS CV values that were merged

        @param[in,out] feature_map The feature map to process (modified in place)
        @param[in] max_rt_diff Maximum RT difference in seconds for considering features as
                          overlapping (default: 5.0)
        @param[in] max_mz_diff Maximum m/z difference in Da for considering features as
                          overlapping (default: 0.05)
        @param[in] require_same_charge If true, only merge features with identical charge states.
                                   If false, features with different charges can be merged
                                   (default: true)
        @param[in] require_same_im If true, only merge features with identical FAIMS CV values.
                               Features without FAIMS_CV are treated as a separate group and
                               can only merge with other features lacking FAIMS_CV (default: false)
        @param[in] intensity_mode How to combine intensities: SUM adds all intensities,
                              MAX keeps the highest intensity (default: SUM)
        @param[in] write_meta_values If true, write merge tracking meta values to merged features
                                 (default: true)
    */
    static void mergeOverlappingFeatures(FeatureMap& feature_map,
                                         double max_rt_diff = 5.0,
                                         double max_mz_diff = 0.05,
                                         bool require_same_charge = true,
                                         bool require_same_im = false,
                                         MergeIntensityMode intensity_mode = MergeIntensityMode::SUM,
                                         bool write_meta_values = true);

    /**
        @brief Merge FAIMS features that represent the same analyte detected at different CV values.

        This is a convenience function specifically designed for FAIMS data. It only merges
        features that have the FAIMS_CV meta value annotation AND have DIFFERENT CV values.
        Features without FAIMS_CV are left unchanged, and features with the same CV are
        never merged (they are considered different analytes).

        This makes it safe to call on any data:
        - Non-FAIMS data: no merging occurs
        - Single-CV FAIMS data: no merging occurs (all features have same CV)
        - Multi-CV FAIMS data: only features at different CVs are merged

        Features are considered the same analyte if they:
        - Have DIFFERENT FAIMS_CV values (same CV = different analytes)
        - Are within max_rt_diff seconds in RT
        - Are within max_mz_diff Da in m/z
        - Have the same charge state

        The feature with highest intensity is kept, and intensities are summed.

        @param[in,out] feature_map The feature map to process (modified in place)
        @param[in] max_rt_diff Maximum RT difference in seconds (default: 5.0)
        @param[in] max_mz_diff Maximum m/z difference in Da (default: 0.05)
    */
    static void mergeFAIMSFeatures(FeatureMap& feature_map,
                                   double max_rt_diff = 5.0,
                                   double max_mz_diff = 0.05);

    /**
        @brief Merge features that report the very same signal: same charge, RT and m/z.

        Targeted feature detection (FeatureFinderIdentification) builds one target per peptidoform.
        Peptidoforms that differ only in the position of a modification (e.g. phosphosite or
        deamidation isomers) have the same m/z and, when identified from spectra of one precursor
        (e.g. its HCD and EThcD scans), the same RT region. Their targets are extracted from the same
        data, so the same signal is reported once per peptidoform, at the same position.
        Each copy would be quantified, linked and exported as its own feature: the signal is counted
        several times, and copies that lose their identifications downstream (e.g. by FDR filtering)
        become indistinguishable from each other.

        Features with equal charge whose RT and m/z agree within a relative tolerance of 1e-8
        (0.01 ppm; only floating-point noise, e.g. from rounded modification mass deltas, and far below
        any instrument resolution) are therefore collapsed into one. Tolerances are measured from the
        feature with the lowest RT (then m/z) of a group, so they do not chain. The one with
        the highest intensity is kept (the first one on ties); the peptide identifications of all
        others are appended to it, so no identification is lost and the ambiguity can be resolved
        afterwards, e.g. by IDConflictResolverAlgorithm. All other properties of the removed features
        are discarded. Features with a non-finite RT or m/z are never merged. The relative order of
        the remaining features is preserved.

        @param[in,out] feature_map The feature map to process (modified in place)
        @return The number of features removed by merging
    */
    static Size mergeCoincidentFeatures(FeatureMap& feature_map);
  };

}


