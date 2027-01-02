// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/MAPMATCHING/StablePairFinder.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureDistance.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/PeptideIdentification.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

#ifdef Debug_StablePairFinder
#define V_(bla) std::cout << __FILE__ ":" << __LINE__ << ": " << bla << std::endl;
#else
#define V_(bla) {};
#endif
// #define VV_(bla) V_("" # bla ": " << bla);

using namespace std;

namespace OpenMS
{
  namespace
  {
    /// Nearest neighbor of a feature, and distances to the nearest and second-nearest neighbors
    struct Neighbors
    {
      UInt index = UInt(-1);
      double nearest = FeatureDistance::infinity;
      double second = FeatureDistance::infinity;

      // we only care if distance constraints are satisfied for "best
      // matches", not for second-best; this means that second-best distances
      // can become smaller than best distances
      // (e.g. the RT is larger than allowed (->invalid pair), but m/z is perfect and has the most weight --> better score!)
      // Note that the result depends on the order of the updates.
      void update(const UInt neighbor, const double distance, const bool valid)
      {
        if (distance < second)
        {
          if (valid && (distance < nearest))
          {
            second = nearest;
            nearest = distance;
            index = neighbor;
          }
          else
          {
            second = distance;
          }
        }
      }
    };

    /**
      @brief Computes the m/z window outside of which all features are further away (see FeatureDistance) than a threshold

      The m/z difference is one of several non-negative components of the distance. It thus gives a lower bound.
    */
    class DistanceWindow
    {
    public:
      /// @param[in] params Parameters of FeatureDistance
      /// @param[in] valid_mz Are all m/z values valid (not negative or NaN)? Otherwise, the window contains everything.
      /// @param[in] intensities_in_range Are all intensities between zero and the maximum intensity given to FeatureDistance?
      DistanceWindow(const Param& params, const bool valid_mz, const bool intensities_in_range)
      {
        // a component with exponent zero is not used (see FeatureDistance)
        auto get_weight = [&params](const std::string& component)
        {
          return double(params.getValue(component + ":exponent")) == 0.0 ? 0.0 : double(params.getValue(component + ":weight"));
        };
        const double weight_rt = get_weight("distance_RT");
        const double weight_mz = get_weight("distance_MZ");
        const double weight_intensity = get_weight("distance_intensity");
        const double total_weight = weight_rt + weight_mz + weight_intensity;

        exponent_ = params.getValue("distance_MZ:exponent");
        max_difference_ = params.getValue("distance_MZ:max_difference");
        ppm_ = params.getValue("distance_MZ:unit") == "ppm";
        relative_weight_ = weight_mz / total_weight;
        // for tiny exponents, the distance hardly depends on m/z
        usable_ = valid_mz && (weight_mz > 0.0) && (exponent_ >= 0.01) && std::isfinite(total_weight);

        // in a valid pair, no component can be larger than its weight
        max_valid_distance_ = 1.0 + 1e-6;
        if (weight_intensity > 0.0 && !intensities_in_range) // the component for the intensity can be negative or larger than its weight
        {
          usable_ = false;
          max_valid_distance_ = FeatureDistance::infinity;
        }
      }

      /// Upper limit for the distance of all pairs that fulfill the distance constraints
      double getMaxValidDistance() const
      {
        return max_valid_distance_;
      }

      /**
        @brief Get the m/z window that contains all features closer than @p threshold

        @param[in] mz Position of the feature
        @param[in] threshold Distance threshold
        @param[in] is_left Is the feature the first ("left") argument of FeatureDistance? (Its m/z defines the ppm tolerance.)
      */
      std::pair<double, double> get(const double mz, const double threshold, const bool is_left) const
      {
        const std::pair<double, double> everything(-FeatureDistance::infinity, FeatureDistance::infinity);
        if (!usable_) return everything;

        // maximum m/z difference, widened by more than the possible rounding error
        const double max_diff = max_difference_ * std::pow(threshold / relative_weight_, 1.0 / exponent_) * (1.0 + 1e-9);
        double low = mz - max_diff;
        double high = mz + max_diff;
        if (ppm_)
        {
          const double factor = max_diff * 1e-6;
          if (!(mz > 0.0) || !(factor < 1.0)) return everything;
          low = is_left ? mz * (1.0 - factor) : mz / (1.0 + factor);
          high = is_left ? mz * (1.0 + factor) : mz / (1.0 - factor);
        }
        const double padding = 1e-12 * std::fabs(mz);
        low -= padding;
        high += padding;
        if (std::isnan(low) || std::isnan(high)) return everything;
        return {low, high};
      }

    private:
      double exponent_;
      double max_difference_;
      double relative_weight_;
      double max_valid_distance_;
      bool ppm_;
      bool usable_;
    };
  } // namespace

  StablePairFinder::StablePairFinder() :
    Base()
  {
    //set the name for DefaultParamHandler error messages
    Base::setName("StablePairFinder");

    defaults_.setValue("second_nearest_gap", 2.0, "Only link features whose distance to the second nearest neighbors (for both sides) is larger by 'second_nearest_gap' than the distance between the matched pair itself.");
    defaults_.setMinFloat("second_nearest_gap", 1.0);

    defaults_.setValue("use_identifications", "false", "Never link features that are annotated with different peptides (features without ID's always match; only the best hit per peptide identification is considered).");
    defaults_.setValidStrings("use_identifications", {"true","false"});

    defaults_.insert("", FeatureDistance().getDefaults());

    Base::defaultsToParam_();
  }

  void StablePairFinder::updateMembers_()
  {
    V_("@@@ StablePairFinder::updateMembers_()");

    second_nearest_gap_ = param_.getValue("second_nearest_gap");
    use_IDs_ = param_.getValue("use_identifications").toBool();
  }

  void StablePairFinder::run(const std::vector<ConsensusMap>& input_maps,
                             ConsensusMap& result_map)
  {
    // empty output destination:
    result_map.clear(false);
    
    // sanity checks:
    if (input_maps.size() != 2)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "exactly two input maps required");
    }

    checkIds_(input_maps);

    // set up the distance functor:
    double max_intensity = std::numeric_limits<double>::lowest();;
    
    if (!input_maps[0].RangeIntensity::isEmpty())
    {
      max_intensity = input_maps[0].getMaxIntensity();
    }

    if (!input_maps[1].RangeIntensity::isEmpty())
    {
      max_intensity = max(max_intensity, input_maps[1].getMaxIntensity());
    }

    Param distance_params = param_.copy("");
    distance_params.remove("use_identifications");
    distance_params.remove("second_nearest_gap");
    FeatureDistance feature_distance(max_intensity, false);
    feature_distance.setParameters(distance_params);

    // keep track of pairing:
    std::vector<bool> is_singleton[2];
    is_singleton[0].resize(input_maps[0].size(), true);
    is_singleton[1].resize(input_maps[1].size(), true);

    // for every element in both maps: label of its peptide IDs (if needed)
    vector<Int> id_labels[2];
    if (use_IDs_)
    {
      std::map<std::set<std::string>, Int> known_labels;
      for (UInt input = 0; input <= 1; ++input)
      {
        id_labels[input].reserve(input_maps[input].size());
        for (const ConsensusFeature& feature : input_maps[input])
        {
          id_labels[input].push_back(getIDLabel_(feature, known_labels));
        }
      }
    }

    // The m/z window requires valid m/z values. Compare all elements if there are others (negative or NaN).
    bool valid_mz = true;
    for (const ConsensusMap& input_map : input_maps)
    {
      for (const ConsensusFeature& feature : input_map) valid_mz &= (feature.getMZ() >= 0.0);
    }

    // for both maps: m/z and index of the elements, sorted by m/z
    vector<pair<double, UInt>> sorted_by_mz[2];
    bool intensities_in_range = true;
    for (UInt input = 0; input <= 1; ++input)
    {
      sorted_by_mz[input].reserve(input_maps[input].size());
      for (UInt index = 0; index < input_maps[input].size(); ++index)
      {
        const ConsensusFeature& feature = input_maps[input][index];
        sorted_by_mz[input].emplace_back(valid_mz ? feature.getMZ() : 0.0, index); // (NaN can't be sorted)
        intensities_in_range &= (feature.getIntensity() >= 0.0) && (feature.getIntensity() <= max_intensity);
      }
      std::sort(sorted_by_mz[input].begin(), sorted_by_mz[input].end());
    }
    const DistanceWindow distance_window(distance_params, valid_mz, intensities_in_range);

    // Find the nearest neighbors (in the other map) of element "index" in map "input".
    // The result is the same as for updating the neighbors with all elements of the other map (in order):
    // Elements at or above a distance threshold can only replace values that are not below the threshold themselves.
    // So, once both distances are below the threshold, they don't depend on the elements that were left out.
    vector<UInt> candidates;
    auto find_neighbors = [&](const UInt input, const UInt index)
    {
      const UInt other = 1 - input;
      const ConsensusFeature& feature = input_maps[input][index];
      const double max_valid_distance = distance_window.getMaxValidDistance();

      for (double threshold = 1.0 + 1e-6; ; threshold *= 4)
      {
        const auto [low, high] = distance_window.get(feature.getMZ(), threshold, input == 0);
        const auto begin = std::lower_bound(sorted_by_mz[other].begin(), sorted_by_mz[other].end(), make_pair(low, UInt(0)));
        const auto end = std::upper_bound(begin, sorted_by_mz[other].end(), make_pair(high, UInt(-1)));
        const bool is_complete = (Size(end - begin) == sorted_by_mz[other].size());

        candidates.clear();
        for (auto it = begin; it != end; ++it)
        {
          if (use_IDs_) // check peptide IDs (features without IDs always match)
          {
            const Int label = id_labels[input][index], label_other = id_labels[other][it->second];
            if (label >= 0 && label_other >= 0 && label != label_other) continue; // mismatch
          }
          candidates.push_back(it->second);
        }
        std::sort(candidates.begin(), candidates.end()); // the order of updates matters

        Neighbors neighbors;
        for (const UInt candidate : candidates)
        {
          const ConsensusFeature& feature_other = input_maps[other][candidate];
          const pair<bool, double> result = (input == 0) ? feature_distance(feature, feature_other) : feature_distance(feature_other, feature);
          neighbors.update(candidate, result.second, result.first);
        }

        if (is_complete ||
            (neighbors.nearest < threshold && neighbors.second < threshold) ||
            (neighbors.nearest == FeatureDistance::infinity && threshold >= max_valid_distance)) // no valid neighbor at all
        {
          return neighbors;
        }
      }
    };

    // neighbors of elements in map 1, computed on demand:
    std::map<UInt, Neighbors> neighbors_1;

    // if features from the two maps are nearest neighbors of each other, they
    // can become a pair:
    for (UInt fi0 = 0; fi0 < input_maps[0].size(); ++fi0)
    {
      const Neighbors nn_0 = find_neighbors(0, fi0);

      // criteria set by the parameters must be fulfilled:
      if ((nn_0.nearest < FeatureDistance::infinity) &&
          (nn_0.nearest * second_nearest_gap_ <= nn_0.second))
      {
        // "fi0" satisfies constraints...
        const UInt fi1 = nn_0.index; // nearest neighbor of "fi0" in map 1
        auto nn_1_it = neighbors_1.find(fi1);
        if (nn_1_it == neighbors_1.end())
        {
          nn_1_it = neighbors_1.emplace(fi1, find_neighbors(1, fi1)).first;
        }
        const Neighbors& nn_1 = nn_1_it->second;
        if ((nn_1.index == fi0) &&
            (nn_1.nearest * second_nearest_gap_ <= nn_1.second))
        {
          // ...nearest neighbor of "fi0" also satisfies constraints (yay!)
          // cout << "match!" << endl;
          result_map.push_back(ConsensusFeature());
          ConsensusFeature& f = result_map.back();

          f.insert(input_maps[0][fi0]);
          f.insert(input_maps[1][fi1]);

          f.computeConsensus();
          double quality = 1.0 - nn_0.nearest;
          double quality0 = 1.0 - nn_0.nearest * second_nearest_gap_ / nn_0.second;
          double quality1 = 1.0 - nn_1.nearest * second_nearest_gap_ / nn_1.second;
          quality = quality * quality0 * quality1; // TODO other formula?

          // incorporate existing quality values:
          Size size0 = max(input_maps[0][fi0].size(), size_t(1));
          Size size1 = max(input_maps[1][fi1].size(), size_t(1));
          // quality contribution from first map:
          quality0 = input_maps[0][fi0].getQuality() * (size0 - 1);
          // quality contribution from second map:
          quality1 = input_maps[1][fi1].getQuality() * (size1 - 1);
          f.setQuality((quality + quality0 + quality1) / (size0 + size1 - 1));

          is_singleton[0][fi0] = false;
          is_singleton[1][fi1] = false;
        }
      }
    }

    // write out unmatched consensus features
    for (UInt input = 0; input <= 1; ++input)
    {
      for (UInt index = 0; index < input_maps[input].size(); ++index)
      {
        if (is_singleton[input][index])
        {
          result_map.push_back(input_maps[input][index]);
          if (result_map.back().size() < 2) // singleton consensus feature
          {
            result_map.back().setQuality(0.0);
          }
        }
      }
    }

    // canonical ordering for checking the results, and the ids have no real meaning anyway
    result_map.sortByMZ();

    // protein IDs and unassigned peptide IDs are added to the result by the
    // FeatureGroupingAlgorithm!
  }

  Int StablePairFinder::getIDLabel_(const ConsensusFeature& feature, std::map<std::set<std::string>, Int>& known_labels) const
  {
    // a feature without identifications always matches:
    if (feature.getPeptideIdentifications().empty()) return -1;

    set<std::string> best;
    for (const PeptideIdentification& pep : feature.getPeptideIdentifications())
    {
      if (pep.getHits().empty())
        continue; // shouldn't be the case

      best.insert(getBestHitSequence_(pep).toString());
    }
    return known_labels.try_emplace(best, Int(known_labels.size())).first->second;
  }

  const AASequence& StablePairFinder::getBestHitSequence_(const PeptideIdentification& peptideIdentification) const
  {

    if (peptideIdentification.isHigherScoreBetter())
    {
      return std::min_element(peptideIdentification.getHits().begin(),
                              peptideIdentification.getHits().end(),
                              PeptideHit::ScoreMore()
                              )->getSequence();
    }
    else
    {
      return std::min_element(peptideIdentification.getHits().begin(),
                              peptideIdentification.getHits().end(),
                              PeptideHit::ScoreLess()
                              )->getSequence();
    }
  }

}
