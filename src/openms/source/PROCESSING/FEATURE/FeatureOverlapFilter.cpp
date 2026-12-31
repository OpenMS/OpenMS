// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/PROCESSING/FEATURE/FeatureOverlapFilter.h>
#include <OpenMS/CONCEPT/Constants.h>

#include <Quadtree.h>
#include <Box.h>
#include <set>
#include <unordered_set>

#include <cmath>
#include <algorithm>
#include <tuple>

namespace OpenMS
{
  /// Boundaries for a mass trace in a feature
  struct MassTraceBounds
  {
    Size sub_index;
    double rt_min, rt_max, mz_min, mz_max;
  };

  /// Boundaries for all mass traces per feature
  using FeatureBoundsMap = std::map<UInt64, std::vector<MassTraceBounds>>;

  /// Get bounding boxes for all mass traces in all features of a feature map
  FeatureBoundsMap getFeatureBounds(const FeatureMap& features)
  {
    FeatureBoundsMap feature_bounds;
    for (const auto& feat : features)
    {
      for (Size i = 0; i < feat.getSubordinates().size(); ++i)
      {
        MassTraceBounds mtb;
        mtb.sub_index = i;
        const ConvexHull2D::PointArrayType& points =
        feat.getConvexHulls()[i].getHullPoints();
        mtb.mz_min = points.front().getY();
        mtb.mz_max = points.back().getY();
        const Feature& sub = feat.getSubordinates()[i];
        // convex hulls should be written out by "MRMFeatureFinderScoring" (see
        // parameter "write_convex_hull"):
        if (sub.getConvexHulls().empty())
        {
          std::string error = "convex hulls for mass traces missing";
          throw Exception::MissingInformation(__FILE__, __LINE__,
                                            OPENMS_PRETTY_FUNCTION, error);
        }
        const ConvexHull2D& hull = sub.getConvexHulls()[0];
        // find beginning of mass trace (non-zero intensity):
        if (hull.getHullPoints().empty())
        {
          continue;
        }
        double rt_min = hull.getHullPoints().back().getX();
        for (auto p_it = hull.getHullPoints().begin(); p_it != hull.getHullPoints().end(); ++p_it)
        {
          if (p_it->getY() > 0)
          {
            rt_min = p_it->getX();
            break;
          }
        }
        // find end of mass trace (non-zero intensity):
        double rt_max = hull.getHullPoints().front().getX();
        for (auto p_it =
             hull.getHullPoints().rbegin(); p_it !=
             hull.getHullPoints().rend(); ++p_it)
        {
          if (p_it->getX() < rt_min)
          {
            break;
          }
          if (p_it->getY() > 0)
          {
            rt_max = p_it->getX();
            break;
          }
        }
        if (rt_min > rt_max)
        {
          continue; // no peak -> skip
        }
        mtb.rt_min = rt_min;
        mtb.rt_max = rt_max;
        feature_bounds[feat.getUniqueId()].push_back(std::move(mtb));
      }
    }
    return feature_bounds;
  }

  /// Check if two sets of mass trace boundaries overlap
  bool hasOverlappingBounds(const std::vector<MassTraceBounds>& mtb1, const std::vector<MassTraceBounds>& mtb2)
  {
    for (const MassTraceBounds& mt1 : mtb1)
    {
      for (const MassTraceBounds& mt2 : mtb2)
      {
        if (!((mt1.rt_max < mt2.rt_min) ||
              (mt1.rt_min > mt2.rt_max) ||
              (mt1.mz_max < mt2.mz_min) ||
              (mt1.mz_min > mt2.mz_max)))
        {
          return true;
        }
      }
    }
    return false;
  }

  /// Sequences (with modifications) of the first matches of the identifications that @p f links in @p data
  std::set<std::string> identifiedSequences(const Feature& f, const IdentificationData& data)
  {
    std::set<std::string> sequences;
    for (const auto& id : f.getLinkedIdentifications(data))
    {
      if (!id.matches.empty()) sequences.insert(id.matches[0]->representation);
    }
    return sequences;
  }

  bool tracesOverlap(const Feature& a, const Feature& b, const FeatureBoundsMap& feature_bounds)
  {
    auto fbm_it1 = feature_bounds.find(a.getUniqueId());
    auto fbm_it2 = feature_bounds.find(b.getUniqueId());
    return hasOverlappingBounds(fbm_it1->second, fbm_it2->second);
  }

  void FeatureOverlapFilter::filter(FeatureMap& fmap, 
    std::function<bool(const Feature&, const Feature&)> FeatureComparator, 
    std::function<bool(Feature&, Feature&)> FeatureOverlapCallback,
    bool check_overlap_at_trace_level)
  {
    // Delegate to the new overload with appropriate mode
    FeatureOverlapMode mode = check_overlap_at_trace_level ? FeatureOverlapMode::TRACE_LEVEL : FeatureOverlapMode::CONVEX_HULL;
    CentroidTolerances tolerances; // Use default values
    filter(fmap, FeatureComparator, FeatureOverlapCallback, mode, tolerances);
  }
  
  void FeatureOverlapFilter::filter(FeatureMap& fmap,
    std::function<bool(const Feature&, const Feature&)> FeatureComparator,
    std::function<bool(Feature&, Feature&)> FeatureOverlapCallback,
    FeatureOverlapMode mode,
    const CentroidTolerances& tolerances)
  {
    // nothing to filter (and an empty map has no m/z and RT range to build the search tree from)
    if (fmap.empty()) return;

    fmap.updateRanges();
    // Sort all features according to the comparator. After the sort, the "smallest" == best feature will be the first entry we will start processing with...
    std::stable_sort(fmap.begin(), fmap.end(), FeatureComparator);

    // Define getBox function based on mode
    std::function<quadtree::Box<float>(const Feature*)> getBox;
    
    if (mode == FeatureOverlapMode::CENTROID_BASED)
    {
      // For centroid-based mode, create tolerance boxes around centroids
      getBox = [&tolerances](const Feature* f)
      {
        float rt = f->getRT();
        float mz = f->getMZ();
        return quadtree::Box<float>(
          mz - tolerances.mz_tolerance, 
          rt - tolerances.rt_tolerance, 
          2 * tolerances.mz_tolerance, 
          2 * tolerances.rt_tolerance
        );
      };
    }
    else
    {
      // For convex hull/trace modes, use full convex hull bounding boxes
      getBox = [](const Feature* f)
      {
        const auto& bb = f->getConvexHull().getBoundingBox();
        return quadtree::Box<float>(bb.minY(), bb.minX(), bb.maxY()-bb.minY(), bb.maxX()-bb.minX());
      };
    }

    float minMZ = fmap.getMinMZ();
    float maxMZ = fmap.getMaxMZ();
    float minRT = fmap.getMinRT();
    float maxRT = fmap.getMaxRT();

    // Expand boundaries for centroid mode to accommodate tolerance boxes
    if (mode == FeatureOverlapMode::CENTROID_BASED)
    {
      minMZ -= tolerances.mz_tolerance;
      maxMZ += tolerances.mz_tolerance;
      minRT -= tolerances.rt_tolerance;
      maxRT += tolerances.rt_tolerance;
    }

    // Build quadtree with all features
    quadtree::Box<float> fullExp(minMZ-1, minRT-1, maxMZ-minMZ+2, maxRT-minRT+2);
    auto quadtree = quadtree::Quadtree<Feature*, decltype(getBox)>(fullExp, getBox);
    for (auto& f : fmap)
    {
      quadtree.add(&f);
    }        

    // If we check for overlapping traces we need a faster lookup structure
    FeatureBoundsMap fbm;
    if (mode == FeatureOverlapMode::TRACE_LEVEL)
    {
      fbm = getFeatureBounds(fmap);
    }

    // mark removals by address, not by unique id: ids may be unset (0) or shared
    std::unordered_set<const Feature*> removed;
    for (auto& f : fmap)
    {
      if (!removed.contains(&f))
      {
        for (auto& overlap : quadtree.query(getBox(&f)))
        {
          // a feature removed by an earlier representative must not be passed to the callback again
          // (e.g. its intensity would be added to a second representative)
          if (overlap != &f && !removed.contains(overlap))
          {
            bool is_true_overlap = true;
            
            if (mode == FeatureOverlapMode::CENTROID_BASED)
            {
              // Check charge requirement
              if (tolerances.require_same_charge && f.getCharge() != overlap->getCharge())
              {
                is_true_overlap = false;
              }
              // Check FAIMS CV requirement
              else if (tolerances.require_same_im)
              {
                bool f_has_im = f.metaValueExists(Constants::UserParam::FAIMS_CV);
                bool overlap_has_im = overlap->metaValueExists(Constants::UserParam::FAIMS_CV);

                if (f_has_im != overlap_has_im)
                {
                  // One has FAIMS CV, the other doesn't - not same group
                  is_true_overlap = false;
                }
                else if (f_has_im && overlap_has_im)
                {
                  // Both have FAIMS CV - must match
                  double f_cv = (double)f.getMetaValue(Constants::UserParam::FAIMS_CV);
                  double overlap_cv = overlap->getMetaValue(Constants::UserParam::FAIMS_CV);
                  if (f_cv != overlap_cv)
                  {
                    is_true_overlap = false;
                  }
                }
                // else: both don't have FAIMS CV - same group, continue to distance check

                if (is_true_overlap)
                {
                  // Check exact centroid distances within tolerance
                  double rt_diff = std::abs(f.getRT() - overlap->getRT());
                  double mz_diff = std::abs(f.getMZ() - overlap->getMZ());
                  is_true_overlap = (rt_diff <= tolerances.rt_tolerance && mz_diff <= tolerances.mz_tolerance);
                }
              }
              else
              {
                // Check exact centroid distances within tolerance
                double rt_diff = std::abs(f.getRT() - overlap->getRT());
                double mz_diff = std::abs(f.getMZ() - overlap->getMZ());
                is_true_overlap = (rt_diff <= tolerances.rt_tolerance && mz_diff <= tolerances.mz_tolerance);
              }
            }
            else if (mode == FeatureOverlapMode::TRACE_LEVEL)
            {            
              is_true_overlap = tracesOverlap(f, *overlap, fbm);
            }
            // For CONVEX_HULL mode, is_true_overlap remains true (quadtree query already handles overlap)

            if (is_true_overlap)
            {
              // callback allows to e.g., transfer information from the to-be-removed feature to the representative feature
              // if the callback returns false, overlap will not be removed (at least not because of an overlap with f)
              if (FeatureOverlapCallback(f, *overlap)) 
              {
                removed.insert(overlap);
              }                            
            }
          }
        }
      }
    }

    Size kept = 0;
    for (Size i = 0; i < fmap.size(); ++i)
    {
      if (removed.contains(&fmap[i])) continue;
      if (kept != i) fmap[kept] = std::move(fmap[i]);
      ++kept;
    }
    fmap.erase(fmap.begin() + kept, fmap.end());
  }

  std::function<bool(Feature&, Feature&)> FeatureOverlapFilter::createFAIMSMergeCallback(
    MergeIntensityMode intensity_mode,
    bool write_meta_values)
  {
    return [intensity_mode, write_meta_values](Feature& best_in_cluster, Feature& f) -> bool
    {
      double best_intensity = best_in_cluster.getIntensity();
      double f_intensity = f.getIntensity();

      if (write_meta_values)
      {
        // Collect centroid RT positions
        std::vector<double> merged_rts;
        if (best_in_cluster.metaValueExists("merged_centroid_rts"))
        {
          merged_rts = best_in_cluster.getMetaValue("merged_centroid_rts").toDoubleList();
        }
        else
        {
          merged_rts.push_back(best_in_cluster.getRT());
        }
        merged_rts.push_back(f.getRT());
        best_in_cluster.setMetaValue("merged_centroid_rts", merged_rts);

        // Collect centroid m/z positions
        std::vector<double> merged_mzs;
        if (best_in_cluster.metaValueExists("merged_centroid_mzs"))
        {
          merged_mzs = best_in_cluster.getMetaValue("merged_centroid_mzs").toDoubleList();
        }
        else
        {
          merged_mzs.push_back(best_in_cluster.getMZ());
        }
        merged_mzs.push_back(f.getMZ());
        best_in_cluster.setMetaValue("merged_centroid_mzs", merged_mzs);

        // Collect FAIMS CV values (only if present on features)
        std::vector<double> merged_ims;
        if (best_in_cluster.metaValueExists("merged_centroid_IMs"))
        {
          merged_ims = best_in_cluster.getMetaValue("merged_centroid_IMs").toDoubleList();
        }
        else if (best_in_cluster.metaValueExists(Constants::UserParam::FAIMS_CV))
        {
          merged_ims.push_back(best_in_cluster.getMetaValue(Constants::UserParam::FAIMS_CV));
          best_in_cluster.removeMetaValue(Constants::UserParam::FAIMS_CV);
        }

        if (f.metaValueExists(Constants::UserParam::FAIMS_CV))
        {
          merged_ims.push_back(f.getMetaValue(Constants::UserParam::FAIMS_CV));
        }

        if (!merged_ims.empty())
        {
          best_in_cluster.setMetaValue("merged_centroid_IMs", merged_ims);
          best_in_cluster.setMetaValue("FAIMS_merge_count", static_cast<int>(merged_ims.size()));
        }
      }

      // Combine intensities according to mode
      double new_intensity = best_intensity + f_intensity; // default: SUM
      if (intensity_mode == MergeIntensityMode::MAX)
      {
        new_intensity = std::max(best_intensity, f_intensity);
      }
      best_in_cluster.setIntensity(new_intensity);

      return true; // Remove the overlapping feature
    };
  }

  void FeatureOverlapFilter::mergeOverlappingFeatures(FeatureMap& feature_map,
                                                      double max_rt_diff,
                                                      double max_mz_diff,
                                                      bool require_same_charge,
                                                      bool require_same_im,
                                                      MergeIntensityMode intensity_mode,
                                                      bool write_meta_values)
  {
    CentroidTolerances tolerances;
    tolerances.rt_tolerance = max_rt_diff;
    tolerances.mz_tolerance = max_mz_diff;
    tolerances.require_same_charge = require_same_charge;
    tolerances.require_same_im = require_same_im;

    // Use intensity-based comparator (higher intensity = better = "smaller" in sort order)
    auto intensity_comparator = [](const Feature& left, const Feature& right)
    {
      return left.getIntensity() > right.getIntensity();
    };

    filter(feature_map,
           intensity_comparator,
           createFAIMSMergeCallback(intensity_mode, write_meta_values),
           FeatureOverlapMode::CENTROID_BASED,
           tolerances);
  }

  void FeatureOverlapFilter::mergeFAIMSFeatures(FeatureMap& feature_map,
                                                double max_rt_diff,
                                                double max_mz_diff)
  {
    // Check if any features have FAIMS_CV - if not, nothing to do
    bool has_faims_features = false;
    for (const auto& f : feature_map)
    {
      if (f.metaValueExists(Constants::UserParam::FAIMS_CV))
      {
        has_faims_features = true;
        break;
      }
    }

    if (!has_faims_features)
    {
      return; // No FAIMS features, nothing to merge
    }

    // Separate features into FAIMS and non-FAIMS groups
    FeatureMap faims_features;
    FeatureMap non_faims_features;

    for (auto& f : feature_map)
    {
      if (f.metaValueExists(Constants::UserParam::FAIMS_CV))
      {
        faims_features.push_back(std::move(f));
      }
      else
      {
        non_faims_features.push_back(std::move(f));
      }
    }

    // Copies of identifications that a merged feature linked, while the feature it was merged into links another copy
    std::set<IdentificationData::QueryReference> duplicates;

    // Only merge the FAIMS features if we have more than one
    if (faims_features.size() > 1)
    {
      CentroidTolerances tolerances;
      tolerances.rt_tolerance = max_rt_diff;
      tolerances.mz_tolerance = max_mz_diff;
      tolerances.require_same_charge = true;
      tolerances.require_same_im = false; // We handle IM check in callback

      // Custom callback that only merges features with DIFFERENT FAIMS CV values
      // the features link the identification data of the map, which stays there
      const IdentificationData& data = feature_map.getIdentificationData();
      auto merge_callback = [&data, &duplicates](Feature& best_in_cluster, Feature& f) -> bool
      {
        // f must be an unmerged feature (merged features carry merged_centroid_IMs instead of FAIMS_CV)
        if (!f.metaValueExists(Constants::UserParam::FAIMS_CV))
        {
          return false;
        }

        // CVs the cluster covers so far: the representative's own CV, or all CVs merged into it
        // (after the first merge, FAIMS_CV is replaced by merged_centroid_IMs)
        std::vector<double> merged_ims;
        if (best_in_cluster.metaValueExists("merged_centroid_IMs"))
        {
          merged_ims = best_in_cluster.getMetaValue("merged_centroid_IMs").toDoubleList();
        }
        else if (best_in_cluster.metaValueExists(Constants::UserParam::FAIMS_CV))
        {
          merged_ims.push_back(best_in_cluster.getMetaValue(Constants::UserParam::FAIMS_CV));
        }
        else
        {
          return false;
        }

        // Only merge features of a CV the cluster does not cover yet
        // (same CV features should not be merged - they are different analytes)
        double f_cv = (double)f.getMetaValue(Constants::UserParam::FAIMS_CV);
        if (std::find(merged_ims.begin(), merged_ims.end(), f_cv) != merged_ims.end())
        {
          return false;
        }

        // Features identified as different peptides are different analytes, even within the tolerances
        // (features without identifications, e.g. from untargeted feature finders, are merged by position alone)
        const std::set<std::string> best_sequences = identifiedSequences(best_in_cluster, data);
        const std::set<std::string> f_sequences = identifiedSequences(f, data);
        if (!best_sequences.empty() && !f_sequences.empty() &&
            std::none_of(f_sequences.begin(), f_sequences.end(), [&](const std::string& seq) { return best_sequences.count(seq) > 0; }))
        {
          return false;
        }

        // Merge features with different CVs - sum intensities
        double best_intensity = best_in_cluster.getIntensity();
        double f_intensity = f.getIntensity();

        // keep the links of the merged feature to its identifications, once: an identification without a FAIMS CV is given to
        // the features of every CV (FAIMSHelper::filterIdentificationsByFAIMSCV), so the features of a cluster can link copies
        // (the same spectrum and run)
        const auto best_ids = best_in_cluster.getLinkedIdentifications(data);
        for (const auto& id : f.getLinkedIdentifications(data))
        {
          const bool known = std::any_of(best_ids.begin(), best_ids.end(), [&id](const IdentificationData::QueryMatches& other)
          {
            return other.query->data_id == id.query->data_id && other.run->getIdentifier() == id.run->getIdentifier()
                   && other.query->rt == id.query->rt && other.query->mz == id.query->mz;
          });
          const IdentificationData::QueryReference query {id.run->getUuid(), id.query->getId()};
          if (known)
          {
            if (!best_in_cluster.getIDQueries().contains(query)) duplicates.insert(query);
            continue;
          }
          if (f.getIDQueries().contains(query)) best_in_cluster.addIDQuery(query);
          for (const auto* match : id.matches)
          {
            const IdentificationData::MatchReference reference {id.run->getUuid(), match->getId()};
            if (f.getIDMatches().contains(reference)) best_in_cluster.addIDMatch(reference);
          }
        }

        // Collect centroid RT positions
        std::vector<double> merged_rts;
        if (best_in_cluster.metaValueExists("merged_centroid_rts"))
        {
          merged_rts = best_in_cluster.getMetaValue("merged_centroid_rts").toDoubleList();
        }
        else
        {
          merged_rts.push_back(best_in_cluster.getRT());
        }
        merged_rts.push_back(f.getRT());
        best_in_cluster.setMetaValue("merged_centroid_rts", merged_rts);

        // Collect centroid m/z positions
        std::vector<double> merged_mzs;
        if (best_in_cluster.metaValueExists("merged_centroid_mzs"))
        {
          merged_mzs = best_in_cluster.getMetaValue("merged_centroid_mzs").toDoubleList();
        }
        else
        {
          merged_mzs.push_back(best_in_cluster.getMZ());
        }
        merged_mzs.push_back(f.getMZ());
        best_in_cluster.setMetaValue("merged_centroid_mzs", merged_mzs);

        // Collect FAIMS CV values
        best_in_cluster.removeMetaValue(Constants::UserParam::FAIMS_CV);
        merged_ims.push_back(f_cv);
        best_in_cluster.setMetaValue("merged_centroid_IMs", merged_ims);
        best_in_cluster.setMetaValue("FAIMS_merge_count", static_cast<int>(merged_ims.size()));

        // Sum intensities
        best_in_cluster.setIntensity(best_intensity + f_intensity);

        return true; // Remove the merged feature
      };

      // Use intensity-based comparator
      auto intensity_comparator = [](const Feature& left, const Feature& right)
      {
        return left.getIntensity() > right.getIntensity();
      };

      filter(faims_features,
             intensity_comparator,
             merge_callback,
             FeatureOverlapMode::CENTROID_BASED,
             tolerances);
    }

    // Combine back: merged FAIMS features + untouched non-FAIMS features.
    // clear(false): only the feature container is refilled here -- the default
    // clear(true) would also wipe protein/peptide identifications, data processing
    // and the unique id that the caller set before calling us.
    feature_map.clear(false);
    for (auto& f : faims_features)
    {
      feature_map.push_back(std::move(f));
    }
    for (auto& f : non_faims_features)
    {
      feature_map.push_back(std::move(f));
    }

    // The copies go with the merged features, unless another feature links them
    if (duplicates.empty()) return;
    const auto keep_linked = [&](const auto& self, const Feature& feature) -> void {
      for (const auto& query : feature.getLinkedIDQueries(feature_map.getIdentificationData())) duplicates.erase(query);
      for (const auto& subordinate : feature.getSubordinates()) self(self, subordinate);
    };
    for (const auto& feature : feature_map) keep_linked(keep_linked, feature);
    feature_map.eraseIdentifications([&](const IdentificationData::Run& run, const IdentificationData::Identification& query) {
      return duplicates.contains({run.getUuid(), query.getId()});
    });
  }

  Size FeatureOverlapFilter::mergeCoincidentFeatures(FeatureMap& feature_map)
  {
    // Copies of one extracted signal agree up to floating-point noise only: the theoretical m/z of
    // isomers may be summed in a different order or from rounded modification mass deltas.
    // 1e-8 (0.01 ppm) covers that and is far below any instrument resolution.
    constexpr double rel_tol = 1e-8;
    auto close = [](double a, double b) { return std::fabs(a - b) <= rel_tol * std::max(std::fabs(a), std::fabs(b)); };

    std::vector<Size> order;
    order.reserve(feature_map.size());
    for (Size i = 0; i < feature_map.size(); ++i)
    {
      if (std::isfinite(feature_map[i].getRT()) && std::isfinite(feature_map[i].getMZ())) { order.push_back(i); }
    }
    std::sort(order.begin(), order.end(), [&feature_map](Size a, Size b) {
      const Feature& fa = feature_map[a];
      const Feature& fb = feature_map[b];
      return std::make_tuple(fa.getCharge(), fa.getRT(), fa.getMZ(), a) < std::make_tuple(fb.getCharge(), fb.getRT(), fb.getMZ(), b);
    });

    std::vector<bool> grouped(feature_map.size(), false);
    std::vector<bool> remove(feature_map.size(), false);
    Size n_removed = 0;
    for (Size p = 0; p < order.size(); ++p)
    {
      const Size anchor = order[p];
      if (grouped[anchor]) { continue; }
      const Feature& fa = feature_map[anchor];

      // features within the RT window of the anchor follow it in the sort order; their m/z is unsorted
      std::vector<Size> group{anchor};
      for (Size q = p + 1; q < order.size(); ++q)
      {
        const Feature& fb = feature_map[order[q]];
        if (fb.getCharge() != fa.getCharge() || !close(fb.getRT(), fa.getRT())) { break; }
        if (!grouped[order[q]] && close(fb.getMZ(), fa.getMZ())) { group.push_back(order[q]); }
      }
      if (group.size() < 2) { continue; }

      std::sort(group.begin(), group.end()); // original order: ties keep the first feature
      Size keep = group.front();
      for (Size i : group)
      {
        grouped[i] = true;
        if (feature_map[i].getIntensity() > feature_map[keep].getIntensity()) { keep = i; }
      }
      Feature& kept = feature_map[keep];
      for (Size i : group)
      {
        if (i == keep) { continue; }
        Feature& merged = feature_map[i];
        // the kept feature links the identifications of the merged ones
        for (const auto& query : merged.getIDQueries()) { kept.addIDQuery(query); }
        for (const auto& match : merged.getIDMatches()) { kept.addIDMatch(match); }
        merged.getIDQueries().clear();
        merged.getIDMatches().clear();
        remove[i] = true;
        ++n_removed;
      }
    }

    if (n_removed == 0) { return 0; }

    // keeping the survivors in their original order; identifications that only the subordinates of removed features
    // link go with them, as their peptide identifications do (eraseFeatures() asks for every feature in order)
    Size index = 0;
    feature_map.eraseFeatures([&](const Feature&) { return remove[index++]; });
    return n_removed;
  }

}
