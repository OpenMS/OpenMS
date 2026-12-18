// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Nico Pfeifer, Mathias Walzer, Hendrik Weisser $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/ID/IDScoreSwitcherAlgorithm.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/config.h>
#include <algorithm>
#include <climits>
#include <functional>
#include <map>
#include <set>
#include <unordered_set>
#include <utility>
#include <vector>

namespace OpenMS
{
  template<typename T>
  concept IsPeptideOrProteinIdentification = 
    std::is_same_v<T, PeptideIdentification> || std::is_same_v<T, ProteinIdentification>;

  template<typename T>
  concept IsFeatureOrConsensusMap =
    std::is_same_v<T, FeatureMap> || std::is_same_v<T, ConsensusMap>;

  /// Concept to exclude std::vector of identification types (used to disambiguate template overloads)
  template<typename T>
  concept IsNotIdentificationVector =
    !std::is_same_v<T, std::vector<PeptideIdentification>> &&
    !std::is_same_v<T, std::vector<ProteinIdentification>> &&
    !std::is_same_v<T, PeptideIdentificationList>;

  /**
    @brief Collection of functions for filtering peptide and protein identifications.

    This class provides functions for filtering collections of peptide or protein identifications according to various criteria.
    It also contains helper functions and classes (functors that implement predicates) that are used in this context.

    The filter functions modify their inputs, rather than creating filtered copies.

    Most filters work on the hit level, i.e. they remove peptide or protein hits from peptide or protein identifications (IDs).
    A few filters work on the ID level instead, i.e. they remove peptide or protein IDs from vectors thereof.
    Independent of this, the inputs for all filter functions are vectors of IDs, because the data most often comes in this form.
    This design also allows many helper objects to be set up only once per vector, rather than once per ID.

    The filter functions for vectors of peptide/protein IDs do not include clean-up steps (e.g. removal of IDs without hits, reassignment of hit ranks, ...).
    They only carry out their specific filtering operations.
    This is so filters can be chained without having to repeat clean-up operations.
    The group of clean-up functions provides helpers that are useful to ensure data integrity after filters have been applied, but it is up to the individual developer to use them when necessary.

    The filter functions for MS/MS experiments do include clean-up steps, because they filter peptide and protein IDs in conjunction and potential contradictions between the two must be eliminated.
  */
  class OPENMS_DLLAPI IDFilter
  {
  public:
    /// Constructor
    IDFilter() = default;

    /// Destructor
    virtual ~IDFilter() = default;

    /// Typedefs
    typedef std::map<Int, PeptideHit*> ChargeToPepHitP;
    typedef std::unordered_map<std::string, ChargeToPepHitP> SequenceToChargeToPepHitP;
    typedef std::map<std::string, SequenceToChargeToPepHitP> RunToSequenceToChargeToPepHitP;

    /**
       @name Predicates for peptide or protein hits

       These functors test for some property of a peptide or protein hit
    */
    ///@{

    /// Is the score of this hit at least as good as the given value?
    template<class HitType>
    struct HasGoodScore {
      typedef HitType argument_type; // for use as a predicate

      double score;
      bool higher_score_better;

      HasGoodScore(double score_, bool higher_score_better_) : score(score_), higher_score_better(higher_score_better_)
      {
      }

      bool operator()(const HitType& hit) const
      {
        if (higher_score_better)
        {
          return hit.getScore() >= score;
        }
        return hit.getScore() <= score;
      }
    };

    /**
       @brief Is a meta value with given key and value set on this hit?

       If the value is empty (DataValue::EMPTY), only the existence of a meta value with the given key is checked.
    */
    template<class HitType>
    struct HasMetaValue {
      typedef HitType argument_type; // for use as a predicate

      std::string key;
      DataValue value;

      HasMetaValue(const std::string& key_, const DataValue& value_) : key(key_), value(value_)
      {
      }

      bool operator()(const HitType& hit) const
      {
        DataValue found = hit.getMetaValue(key);
        if (found.isEmpty())
          return false; // meta value "key" not set
        if (value.isEmpty())
          return true; // "key" is set, value doesn't matter
        return found == value;
      }
    };

    /// Does a meta value of this hit have at most the given value?
    template<class HitType>
    struct HasMaxMetaValue {
      typedef HitType argument_type; // for use as a predicate

      std::string key;
      double value;

      HasMaxMetaValue(const std::string& key_, const double& value_) : key(key_), value(value_)
      {
      }

      bool operator()(const HitType& hit) const
      {
        DataValue found = hit.getMetaValue(key);
        if (found.isEmpty())
          return false; // meta value "key" not set
        return double(found) <= value;
      }
    };

    /**
         * @brief Predicate to check if a HitType object has a minimum meta value.
         * 
         * This struct is used as a predicate in filtering operations to check if a HitType object
         * has a meta value with a value greater than or equal to a specified threshold.
         * Can be used with any HitType object that has a meta value with a double value.
         */
        template<class HitType>
        struct HasMinMetaValue 
        {
          typedef HitType argument_type; // for use as a predicate

          std::string key;
          double value;

          /**
           * @brief Constructor for HasMinMetaValue.
           * 
           * @param[in] key_ The key of the meta value to check.
           * @param[in] value_ The minimum value threshold.
           */
          HasMinMetaValue(const std::string& key_, const double& value_) : 
            key(key_), 
            value(value_)
          {
          }

          /**
           * @brief Operator() function to check if a HitType object has a minimum meta value.
           * 
           * @param[in] hit The HitType object to check.
           * @return True if the HitType object has a meta value with a value greater than or equal to the threshold, false otherwise.
           */
          bool operator()(const HitType& hit) const
          {
            DataValue found = hit.getMetaValue(key);
            if (found.isEmpty())
            {
              return false; // meta value "key" not set
            }          
            return static_cast<double>(found) >= value;
          }
        };

    /// Is this a decoy hit?
    /**
     * @brief A predicate to check if a HitType has decoy annotation.
     * 
     * This struct is used as a predicate to check if a HitType object has decoy annotation.
     * It checks for the presence of "target_decoy" or "isDecoy" meta values in the HitType object.
     * 
     * Example usage:
     * @code
     *   PeptideHit hit;
     *   HasDecoyAnnotation<PeptideHit> hasDecoy;
     *   bool hasDecoyAnnotation = hasDecoy(hit);
     * @endcode
     * 
     * @tparam HitType The type of the Hit object to be checked.
     */
    template<class HitType>
    struct HasDecoyAnnotation 
    {
      typedef HitType argument_type; // for use as a predicate

      struct HasMetaValue<HitType> target_decoy, is_decoy;

      /**
       * @brief Default constructor.
       * 
       * Initializes the "target_decoy" and "is_decoy" meta value objects.
       */
      HasDecoyAnnotation() : 
        target_decoy("target_decoy", "decoy"),
        is_decoy("isDecoy", "true")
      {
      }

      /**
       * @brief Operator to check if a HitType object has decoy annotation.
       * 
       * This operator checks if the given HitType object has either "target_decoy" or "isDecoy" meta values.
       * 
       * @param[in] hit The HitType object to be checked.
       * @return True if the HitType object has decoy annotation, false otherwise.
       */
      bool operator()(const HitType& hit) const
      {
        // @TODO: this could be done slightly more efficiently by returning
        // false if the "target_decoy" meta value is "target" or "target+decoy",
        // without checking for an "isDecoy" meta value in that case
        return target_decoy(hit) || is_decoy(hit);
      }
    };

    /**
       @brief Given a list of protein accessions, do any occur in the annotation(s) of this hit?

       Template implementation that works with any set-like container (std::set, std::unordered_set, etc.)
       that provides a count() method.

       @note This predicate also works for peptide evidence (class PeptideEvidence).
    */
    template<class HitType, class SetType>
    struct HasMatchingAccessionImpl {
      typedef HitType argument_type; // for use as a predicate

      const SetType& accessions;

      explicit HasMatchingAccessionImpl(const SetType& accessions_) : accessions(accessions_)
      {
      }

      bool operator()(const PeptideHit& hit) const
      {
        for (const auto& acc : hit.extractProteinAccessionsSet())
        {
          if (accessions.contains(acc))
            return true;
        }
        return false;
      }

      bool operator()(const ProteinHit& hit) const
      {
        return accessions.contains(hit.getAccession());
      }

      bool operator()(const PeptideEvidence& evidence) const
      {
        return accessions.contains(evidence.getProteinAccession());
      }
    };

    /// Convenience alias for HasMatchingAccessionImpl with std::unordered_set (O(1) lookup)
    template<class HitType>
    using HasMatchingAccessionUnordered = HasMatchingAccessionImpl<HitType, std::unordered_set<std::string>>;

    /// Convenience alias for HasMatchingAccessionImpl with std::set (O(log n) lookup)
    template<class HitType>
    using HasMatchingAccession = HasMatchingAccessionImpl<HitType, std::set<std::string>>;

    /**
       @brief Builds a map index of data that have a std::string index to find matches and return the objects

       @note Currently implemented for Fasta Entries and Peptide Evidences
    */
    template<class HitType, class Entry>
    struct GetMatchingItems {
      typedef HitType argument_type;            // for use as a predicate
      typedef std::map<std::string, Entry*> ItemMap; // Store pointers to avoid copying data
      ItemMap items;

      GetMatchingItems(std::vector<Entry>& records)
      {
        for (typename std::vector<Entry>::iterator rec_it = records.begin(); rec_it != records.end(); ++rec_it)
        {
          items[getKey(*rec_it)] = &(*rec_it);
        }
      }

      GetMatchingItems()
      {
      }

      const std::string& getKey(const FASTAFile::FASTAEntry& entry) const
      {
        return entry.identifier;
      }

      bool exists(const HitType& hit) const
      {
        return items.contains(getHitKey(hit));
      }

      const std::string& getHitKey(const PeptideEvidence& p) const
      {
        return p.getProteinAccession();
      }

      const Entry& getValue(const PeptideEvidence& evidence) const
      {
        if (!exists(evidence))
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Accession: '" + getHitKey(evidence) + "'. peptide evidence accession not in data");
        }
        return *(items.find(getHitKey(evidence))->second);
      }
    };

    ///@}


    /**
       @name Predicates for peptide hits only

       These functors test for some property of peptide hits
    */
    ///@{

    /// Does the sequence of this peptide hit have at least the given length?
    struct HasMinPeptideLength;

    /// Does the charge of this peptide hit have at least the given value?
    struct HasMinCharge;

    /// Is the m/z error of this peptide hit below the given value?
    struct HasLowMZError;

    /**
       @brief Given a list of modifications, do any occur in the sequence of this peptide hit?

       If the list of modifications is empty, return true if the sequence is modified at all.
    */
    struct HasMatchingModification;

    /**
       @brief Is the sequence of this peptide hit among a list of given sequences?

       With @p ignore_mods, the sequence without modifications is compared.
    */
    struct HasMatchingSequence;

    /// Is the list of peptide evidences of this peptide hit empty?
    struct HasNoEvidence;


    /**
       @brief Filter Peptide Hit by its digestion product

    */

    class OPENMS_DLLAPI PeptideDigestionFilter
    {
    private:
      EnzymaticDigestion& digestion_;
      Int min_cleavages_;
      Int max_cleavages_;

    public:
      typedef PeptideHit argument_type;
      PeptideDigestionFilter(EnzymaticDigestion& digestion, Int min, Int max) : digestion_(digestion), min_cleavages_(min), max_cleavages_(max)
      {
      }

      static inline Int disabledValue()
      {
        return -1;
      }

      /// Filter function on min max cutoff values to be used with remove_if
      /// returns true if peptide should be removed (does not pass filter)
      bool operator()(PeptideHit& p) const
      {
        return (*this)(p.getSequence());
      }

      /// Whether a peptide of @p sequence should be removed (does not pass the filter)
      bool operator()(const AASequence& sequence) const
      {
        const auto& fun = [&](const Int missed_cleavages) {
          bool max_filter = max_cleavages_ != disabledValue() ? missed_cleavages > max_cleavages_ : false;
          bool min_filter = min_cleavages_ != disabledValue() ? missed_cleavages < min_cleavages_ : false;
          return max_filter || min_filter;
        };
        return digestion_.filterByMissedCleavages(sequence.toUnmodifiedString(), fun);
      }

      void filterPeptideSequences(std::vector<PeptideHit>& hits)
      {
        hits.erase(std::remove_if(hits.begin(), hits.end(), (*this)), hits.end());
      }

      /// Remove the peptide matches that do not pass the filter (the map overloads keep the links of the features)
      void filterPeptideSequences(IdentificationData& data);
      void filterPeptideSequences(FeatureMap& map);
      void filterPeptideSequences(ConsensusMap& map);
    };


    /**
       @brief Is peptide evidence digestion product of some protein

       Keeps all valid products
     */
    struct OPENMS_DLLAPI DigestionFilter {
      typedef PeptideEvidence argument_type;

      // Build an accession index to avoid the linear search cost
      GetMatchingItems<PeptideEvidence, FASTAFile::FASTAEntry> accession_resolver_;
      ProteaseDigestion& digestion_;
      bool ignore_missed_cleavages_;
      bool methionine_cleavage_;

      DigestionFilter(std::vector<FASTAFile::FASTAEntry>& entries, ProteaseDigestion& digestion, bool ignore_missed_cleavages, bool methionine_cleavage) :
          accession_resolver_(entries), digestion_(digestion), ignore_missed_cleavages_(ignore_missed_cleavages), methionine_cleavage_(methionine_cleavage)
      {
      }

      bool operator()(const PeptideEvidence& evidence) const
      {
        if (!evidence.hasValidLimits())
        {
          OPENMS_LOG_WARN << "Invalid limits! Peptide '" << evidence.getProteinAccession() << "' not filtered" << std::endl;
          return true;
        }

        if (accession_resolver_.exists(evidence))
        {
          return digestion_.isValidProduct(AASequence::fromString(accession_resolver_.getValue(evidence).sequence), evidence.getStart(), evidence.getEnd() - evidence.getStart() + 1, // end is inclusive
                                           ignore_missed_cleavages_, methionine_cleavage_);
        }
        else
        {
          if (evidence.getProteinAccession().empty())
          {
            OPENMS_LOG_WARN << "Peptide accession not available! Skipping Evidence." << std::endl;
          }
          else
          {
            OPENMS_LOG_WARN << "Peptide accession '" << evidence.getProteinAccession() << "' not found in fasta file!" << std::endl;
          }
          return true;
        }
      }

      void filterPeptideEvidences(PeptideIdentificationList& peptides)
      {
        IDFilter::FilterPeptideEvidences<IDFilter::DigestionFilter>(*this, peptides);
      }

      /// Remove the sequence evidence of peptide matches that does not pass the filter (matches stay, also without evidence)
      void filterPeptideEvidences(IdentificationData& data);
    };

    ///@}


    /// @name Predicates for peptide or protein identifications
    ///@{

    /// Is the list of hits of this peptide/protein ID empty?
    template<class IdentificationType>
    struct HasNoHits {
      typedef IdentificationType argument_type; // for use as a predicate

      bool operator()(const IdentificationType& id) const
      {
        return id.getHits().empty();
      }
    };

    ///@}


    /// @name Predicates for peptide identifications only
    ///@{

    /// Is the retention time of this peptide ID in the given range?
    struct HasRTInRange;

    /// Is the precursor m/z value of this peptide ID in the given range?
    struct HasMZInRange;

    ///@}


    /**
       @name Higher-order filter functions

       Functions for filtering a container based on a predicate
    */
    ///@{

    /// Remove items that satisfy a condition from a container (e.g. vector)
    template<class Container, class Predicate>
    static void removeMatchingItems(Container& items, const Predicate& pred)
    {
      items.erase(std::remove_if(items.begin(), items.end(), pred), items.end());
    }

    /// Keep items that satisfy a condition in a container (e.g. vector), removing all others
    template<class Container, class Predicate>
    static void keepMatchingItems(Container& items, const Predicate& pred)
    {
      items.erase(std::remove_if(items.begin(), items.end(), std::not_fn(pred)), items.end());
    }

    /// Move items that satisfy a condition to a container (e.g. vector)
    template<class Container, class Predicate>
    static void moveMatchingItems(Container& items, const Predicate& pred, Container& target)
    {
      auto part = std::partition(items.begin(), items.end(), std::not_fn(pred));
      std::move(part, items.end(), std::back_inserter(target));
      items.erase(part, items.end());
    }

    /// Remove Hit items that satisfy a condition in one of our ID containers (e.g. vector of Peptide or ProteinIDs)
    template<class IDContainer, class Predicate>
    static void removeMatchingItemsUnroll(IDContainer& items, const Predicate& pred)
    {
      for (auto& item : items)
      {
        removeMatchingItems(item.getHits(), pred);
      }
    }

    /// Keep Hit items that satisfy a condition in one of our ID containers (e.g. vector of Peptide or ProteinIDs)
    template<class IDContainer, class Predicate>
    static void keepMatchingItemsUnroll(IDContainer& items, const Predicate& pred)
    {
      for (auto& item : items)
      {
        keepMatchingItems(item.getHits(), pred);
      }
    }

    // Specialization for PeptideIdentificationList
    template<class Predicate>
    static void removeMatchingPeptideIdentifications(PeptideIdentificationList& pep_ids, Predicate& pred)
    {
      removeMatchingItems(pep_ids, pred);
    }

    ///@}


    /// @name Helper functions
    ///@{

    /// Returns the total number of peptide/protein hits in a vector of peptide/protein identifications
    template<class IdentificationType>
    static Size countHits(const std::vector<IdentificationType>& ids)
    {
      Size counter = 0;
      for (typename std::vector<IdentificationType>::const_iterator id_it = ids.begin(); id_it != ids.end(); ++id_it)
      {
        counter += id_it->getHits().size();
      }
      return counter;
    }

    /// @overload
    static Size countHits(const PeptideIdentificationList& ids)
    {
      Size counter = 0;
      for (const auto& id : ids)
      {
        counter += id.getHits().size();
      }
      return counter;
    }

    /// @overload
    static void filterHitsByRank(PeptideIdentificationList& ids, Size min_rank, Size max_rank)
    {
      std::vector<PeptideIdentification>& vec = ids.getData();
      filterHitsByRank(vec, min_rank, max_rank);
    }

    /// @overload
    static void removeHitsMatchingProteins(PeptideIdentificationList& ids, const std::set<std::string>& accessions)
    {
      std::vector<PeptideIdentification>& vec = ids.getData();
      removeHitsMatchingProteins(vec, accessions);
    }

    /// @overload
    static void keepHitsMatchingProteins(PeptideIdentificationList& ids, const std::set<std::string>& accessions)
    {
      std::vector<PeptideIdentification>& vec = ids.getData();
      keepHitsMatchingProteins(vec, accessions);
    }

    /// @overload
    static bool getBestHit(PeptideIdentificationList& ids, bool assume_sorted, PeptideHit& best_hit)
    {
      std::vector<PeptideIdentification>& vec = ids.getData();
      return getBestHit(vec, assume_sorted, best_hit);
    }

    /// @overload
    static void removeEmptyIdentifications(PeptideIdentificationList& ids)
    {
      std::vector<PeptideIdentification>& vec = ids.getData();
      removeEmptyIdentifications(vec);
    }

    /**
       @brief Finds the best-scoring hit in a vector of peptide or protein identifications.

       If there are several hits with the best score, the first one is taken.

       @param[in] identifications Vector of peptide or protein IDs, each containing one or more (peptide/protein) hits
       @param[in] assume_sorted Are hits sorted by score (best score first) already? This allows for faster query, since only the first hit needs to be looked at
       @param[in] best_hit Contains the best hit if successful

       @throws Exception::InvalidValue if the IDs have different score types (i.e. scores cannot be compared)

       @return true if a hit was present, false otherwise
    */
    template<class IdentificationType>
    static bool getBestHit(const std::vector<IdentificationType>& identifications, bool assume_sorted, typename IdentificationType::HitType& best_hit)
    {
      if (identifications.empty())
        return false;

      typename std::vector<IdentificationType>::const_iterator best_id_it = identifications.end();
      typename std::vector<typename IdentificationType::HitType>::const_iterator best_hit_it;

      for (typename std::vector<IdentificationType>::const_iterator id_it = identifications.begin(); id_it != identifications.end(); ++id_it)
      {
        if (id_it->getHits().empty())
          continue;

        if (best_id_it == identifications.end()) // no previous "best" hit
        {
          best_id_it = id_it;
          best_hit_it = id_it->getHits().begin();
        }
        else if (best_id_it->getScoreType() != id_it->getScoreType())
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Can't compare scores of different types", best_id_it->getScoreType() + "/" + id_it->getScoreType());
        }

        bool higher_better = best_id_it->isHigherScoreBetter();
        for (typename std::vector<typename IdentificationType::HitType>::const_iterator hit_it = id_it->getHits().begin(); hit_it != id_it->getHits().end(); ++hit_it)
        {
          if ((higher_better && (hit_it->getScore() > best_hit_it->getScore())) || (!higher_better && (hit_it->getScore() < best_hit_it->getScore())))
          {
            best_hit_it = hit_it;
          }
          if (assume_sorted)
            break; // only consider the first hit
        }
      }

      if (best_id_it == identifications.end())
      {
        return false; // no hits in any IDs
      }

      best_hit = *best_hit_it;
      return true;
    }

    /**
       @brief Extracts all unique peptide sequences from a list of peptide IDs

       @param[in,out] peptides Input
       @param[out] sequences Output
       @param[in] ignore_mods Extract sequences without modifications?
    */
    static void extractPeptideSequences(const PeptideIdentificationList& peptides, std::set<std::string>& sequences, bool ignore_mods = false);

    /**
     * @brief Extracts all proteins not matched by PSMs in features
     *
     * The proteins come from the identification data of @p cmap: those of the inference result that covers a run
     * (as its legacy protein run), else the database sequences of the run.
     *
     * @param[in] cmap the Input ConsensusMap
     * @return extracted ProteinHits for every IDRun (by the identifier of its legacy protein run)
     */
    static std::map<std::string, std::vector<ProteinHit>> extractUnassignedProteins(ConsensusMap& cmap);

    /**
       @brief remove peptide evidences based on a filter
       @param[in] filter filter function that overloads ()(PeptideEvidence&) operator
       @param[in] peptides a collection of peptide evidences
     */
    template<class EvidenceFilter>
    static void FilterPeptideEvidences(EvidenceFilter& filter, PeptideIdentificationList& peptides)
    {
      for (PeptideIdentificationList::iterator pep_it = peptides.begin(); pep_it != peptides.end(); ++pep_it)
      {
        for (std::vector<PeptideHit>::iterator hit_it = pep_it->getHits().begin(); hit_it != pep_it->getHits().end(); ++hit_it)
        {
          std::vector<PeptideEvidence> evidences;
          remove_copy_if(hit_it->getPeptideEvidences().begin(), hit_it->getPeptideEvidences().end(), back_inserter(evidences), std::not_fn(filter));
          hit_it->setPeptideEvidences(evidences);
        }
      }
    }

    ///@}


    /// @name Clean-up functions
    ///@{
    /**
       @brief Removes protein hits from the protein IDs in a @p cmap that are not referenced by a peptide in the features
       or if requested in the unassigned peptide list

       The proteins of a run are those of the inference result that covers it (as its legacy protein run), else its
       database sequences; the peptides of the features are the matches they link.
    */
    static void removeUnreferencedProteins(ConsensusMap& cmap, bool include_unassigned);

    /// Removes protein hits from @p proteins that are not referenced by a peptide in @p peptides
    static void removeUnreferencedProteins(std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides);
    /// Removes protein hits from @p proteins that are not referenced by a peptide in @p peptides
    static void removeUnreferencedProteins(ProteinIdentification& proteins, const PeptideIdentificationList& peptides);

    /**
       @brief Removes dangling protein references from peptide hits

       Cleans up PeptideEvidence entries by removing references to proteins that no longer exist
       in the provided protein identifications. This is typically called after filtering protein hits
       to maintain consistency between peptide-to-protein mappings.

       @param[in,out] peptides The peptide identifications to process
       @param[in] proteins The protein identifications containing valid protein hits
       @param[in] remove_peptides_without_reference If true, peptide hits that have no remaining
              protein references after cleanup are also removed (default: false)

       @note Only PeptideEvidence entries referencing protein hits in @p proteins are kept.
             The matching is done per identification run using the run identifier.
    */
    static void removeDanglingProteinReferences(PeptideIdentificationList& peptides, const std::vector<ProteinIdentification>& proteins, bool remove_peptides_without_reference = false);

    /**
       @brief Removes dangling protein references from peptide hits in a ConsensusMap

       Cleans up PeptideEvidence entries by removing references to proteins that no longer exist
       in the ConsensusMap's protein identifications. This is typically called after filtering
       protein hits to maintain consistency between peptide-to-protein mappings.

       @param[in,out] cmap The ConsensusMap containing peptide and protein identifications
       @param[in] remove_peptides_without_reference If true, peptide hits that have no remaining
              protein references after cleanup are also removed (default: false)

       @note Only PeptideEvidence entries referencing protein hits in the corresponding
             protein run of @p cmap are kept. The matching is done per identification run.

       In identification data, the proteins of a run are those of the inference result that covers it, else its
       database sequences, and peptide hits are matches; removing a match keeps its identification.
    */
    static void removeDanglingProteinReferences(ConsensusMap& cmap, bool remove_peptides_without_reference = false);

    /**
       @brief Removes dangling protein references from peptide hits using a reference protein run

       Cleans up PeptideEvidence entries by removing references to proteins that do not exist
       in the specified reference protein run. This is typically called after filtering protein
       hits to maintain consistency between peptide-to-protein mappings.

       @param[in,out] cmap The ConsensusMap containing peptide identifications to process
       @param[in] ref_run The reference ProteinIdentification containing valid protein hits
       @param[in] remove_peptides_without_reference If true, peptide hits that have no remaining
              protein references after cleanup are also removed (default: false)

       @note Only PeptideEvidence entries referencing protein hits in @p ref_run are kept.

       Works on identification data like removeDanglingProteinReferences(ConsensusMap&, bool).
    */
    static void removeDanglingProteinReferences(ConsensusMap& cmap, const ProteinIdentification& ref_run, bool remove_peptides_without_reference = false);

    /**
       @brief Update protein groups after protein hits were filtered

       @param[in] groups Input/output protein groups
       @param[in,out] hits Available protein hits (all others are removed from the groups)

       @return Returns whether the groups are still valid (which is the case if only whole groups, if any, were removed).
    */
    static bool updateProteinGroups(std::vector<ProteinIdentification::ProteinGroup>& groups, const std::vector<ProteinHit>& hits);

    /**
       @brief Update protein hits after protein groups were filtered

       @param[in,out] groups Available protein groups with protein accessions to keep
       @param[in] hits Input/output hits (all others are removed from the groups)
    */
    static void removeUngroupedProteins(const std::vector<ProteinIdentification::ProteinGroup>& groups, std::vector<ProteinHit>& hits);
    ///@}


    /// @name Filter functions for peptide or protein IDs
    ///@{

    /// Removes peptide or protein identifications that have no hits in them
    template<IsPeptideOrProteinIdentification IdentificationType>
    static void removeEmptyIdentifications(std::vector<IdentificationType>& ids)
    {
      struct HasNoHits<IdentificationType> empty_filter;
      removeMatchingItems(ids, empty_filter);
    }

    /**
      @brief Filters peptide or protein identifications according to the score of the hits.

      Only peptide/protein hits with a (main) score at least as good as @p threshold_score are kept. Score orientation (are higher scores better?) is taken into account.
    */
    template<class IdentificationType>
    static void filterHitsByScore(std::vector<IdentificationType>& ids, double threshold_score)
    {
      for (typename std::vector<IdentificationType>::iterator id_it = ids.begin(); id_it != ids.end(); ++id_it)
      {
        struct HasGoodScore<typename IdentificationType::HitType> score_filter(threshold_score, id_it->isHigherScoreBetter());
        keepMatchingItems(id_it->getHits(), score_filter);
      }
    }

    /**
     * @brief Filters peptide or protein identifications according to the score of the hits. 
     * 
     * Only peptide/protein hits with a score at least as good as @p threshold_score are kept. Score orientation is taken into account.
     * This will look for a given @p score_type as the main score or in the secondary scores. 
     * 
     * Note: Removes a hit if the @p score_type is not found at all.
     * 
     * @tparam IdentificationType The type of identification.
     * @param[in] ids The vector of identifications to filter.
     * @param[in] threshold_score The threshold score to filter the hits.
     * @param[in] score_type The score type to consider for filtering.
     */
    template<class IdentificationType>
    static void filterHitsByScore(std::vector<IdentificationType>& ids, double threshold_score, IDScoreSwitcherAlgorithm::ScoreType score_type)
    {
      IDScoreSwitcherAlgorithm switcher;
      bool any_id_missing_score_type = false;
      for (IdentificationType& id : ids)
      {
        if (switcher.isScoreType(id.getScoreType(), score_type))
        {
          struct HasGoodScore<typename IdentificationType::HitType> score_filter(threshold_score, id.isHigherScoreBetter());
          keepMatchingItems(id.getHits(), score_filter);
        }
        else
        {
          // If one assumes they are all the same in the vector, this could be done in the beginning.
          auto result = switcher.findScoreType<IdentificationType>(id, score_type);
          if (!result.score_name.empty())
          {
            std::string metaval = result.score_name;
            if (switcher.isScoreTypeHigherBetter(score_type))
            {
              struct HasMinMetaValue<typename IdentificationType::HitType> score_filter(metaval, threshold_score);
              keepMatchingItems(id.getHits(), score_filter);
            }
            else
            {
              struct HasMaxMetaValue<typename IdentificationType::HitType> score_filter(metaval, threshold_score);
              keepMatchingItems(id.getHits(), score_filter);
            }
          }
          else
          {
            // Remove all hits when the requested score type is absent, as documented above.
            id.getHits().clear();
            any_id_missing_score_type = true;
          }
        }
      }
      if (any_id_missing_score_type)
      {
        OPENMS_LOG_WARN << "Warning: At least one identification did not contain the given score_type; all hits of those identifications were removed." << std::endl;
      }
    }

    /**
      @brief Filters protein groups according to the score of the groups.

      Only protein groups with a score at least as good as @p threshold_score are kept.
      Score orientation (@p higher_better) should be taken from the protein hits and assumed equal.
    */
    static void filterGroupsByScore(std::vector<ProteinIdentification::ProteinGroup>& grps, double threshold_score, bool higher_better);

    /**
      @brief Records the score cutoff that the protein groups of @p protein_id were filtered with (e.g. by filterGroupsByScore()).

      Stores @p threshold_score and the protein score type of @p protein_id in the meta values
      Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD and Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE,
      so that writers can report it (e.g. as protein detection threshold in mzIdentML).

      @param[in,out] protein_id The protein identification run whose groups were filtered
      @param[in] threshold_score The cutoff
      @param[in] keep_stricter If a cutoff on the same score type was recorded before, keep the stricter of the two
                 (for repeated filtering of the same scores). Pass false if the group scores were recalculated since
                 (e.g. by FalseDiscoveryRate), so that an earlier cutoff no longer applies.
    */
    static void recordGroupScoreThreshold(ProteinIdentification& protein_id, double threshold_score, bool keep_stricter = true);

    /**
      @brief Removes a protein group score cutoff recorded by recordGroupScoreThreshold() from @p protein_id.

      Call this when the protein groups are rebuilt or their scores recalculated (e.g. by protein inference or FDR
      calculation): a cutoff on the old scores does not apply to the new ones. Also removes the group score type
      (Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE), which described the old scores.
    */
    static void removeGroupScoreThreshold(ProteinIdentification& protein_id);

    /**
      @brief Filters peptide or protein identifications according to the score of the hits.

      Only peptide/protein hits with a score at least as good as @p threshold_score are kept. Score orientation (are higher scores better?) is taken into account.
    */
    template<class IdentificationType>
    static void filterHitsByScore(IdentificationType& id, double threshold_score)
    {
      struct HasGoodScore<typename IdentificationType::HitType> score_filter(threshold_score, id.isHigherScoreBetter());
      keepMatchingItems(id.getHits(), score_filter);
    }

    /**
      @brief Filters peptide or protein identifications according to the score of the hits, keeping the @p n best hits per ID.

      The score orientation (are higher scores better?) is taken into account.
    */
    template<class IdentificationType>
    static void keepNBestHits(std::vector<IdentificationType>& ids, Size n)
    {
      for (typename std::vector<IdentificationType>::iterator id_it = ids.begin(); id_it != ids.end(); ++id_it)
      {
        id_it->sort();
        if (n < id_it->getHits().size())
          id_it->getHits().resize(n);
      }
    }

    /**
       @brief Filters peptide identifications according to the ranking of the hits.

       Overload for PeptideIdentificationList to avoid template deduction issues.

       @param[in] pep_ids The PeptideIdentificationList to filter.
       @param[in] n Maximum number of hits to keep.
    */
    static void keepNBestHits(PeptideIdentificationList& pep_ids, Size n)
    {
      std::vector<PeptideIdentification>& vec = pep_ids.getData();
      keepNBestHits(vec, n);
    }

    /**
       @brief Filters peptide or protein identifications according to the ranking of the hits.

       The hits between @p min_rank and @p max_rank (both inclusive) in each ID are kept.
       Counting starts at 1, i.e. the best (highest/lowest scoring) hit has rank 1.
       The ranks are (re-)computed before filtering.
       @p max_rank is ignored if it is smaller than @p min_rank.

       Note that there may be several hits with the same rank in a peptide or protein ID (if the scores are the same).

       This method is useful if a range of higher hits is needed for decoy fairness analysis.

       @note The ranks of the hits may be invalidated.
    */
    template<class IdentificationType>
    static void filterHitsByRank(std::vector<IdentificationType>& ids, Size min_rank, Size max_rank)
    {
      for (auto& id : ids)
      {
        auto& hits = id.getHits();
        if (hits.empty()) continue;

        id.sort(); // Ensure hits are properly sorted

        // ignore max_rank?
        if (max_rank < min_rank) max_rank = hits.size();

        Size rank = 1;
        double last_score = hits.front().getScore();

        // Remove hits not within [min_rank, max_rank], while computing rank on the fly
        hits.erase(
          std::remove_if(hits.begin(), hits.end(),
            [&](const auto& hit) {
              if (hit.getScore() != last_score)
              {
                ++rank;
                last_score = hit.getScore();
              }
              return rank < min_rank || rank > max_rank;
            }),
          hits.end()
        );
      }
    }
    
    /**
       @brief Removes hits annotated as decoys from peptide or protein identifications.

       Checks for meta values named "target_decoy" and "isDecoy", and removes protein/peptide hits if the values are "decoy" and "true", respectively.

       @note The ranks of the hits may be invalidated.
    */
    template<class IdentificationType>
    static void removeDecoyHits(std::vector<IdentificationType>& ids)
    {
      struct HasDecoyAnnotation<typename IdentificationType::HitType> decoy_filter;
      for (typename std::vector<IdentificationType>::iterator id_it = ids.begin(); id_it != ids.end(); ++id_it)
      {
        removeMatchingItems(id_it->getHits(), decoy_filter);
      }
    }

    /**
       @brief Filters peptide or protein identifications according to the given proteins (negative).

       Hits with a matching protein accession in @p accessions are removed.

       @note The ranks of the hits may be invalidated.
    */
    template<class IdentificationType>
    static void removeHitsMatchingProteins(std::vector<IdentificationType>& ids, const std::set<std::string> accessions)
    {
      HasMatchingAccession<typename IdentificationType::HitType> acc_filter(accessions);
      for (auto& id_it : ids)
      {
        removeMatchingItems(id_it.getHits(), acc_filter);
      }
    }

    /**
       @brief Filters peptide or protein identifications according to the given proteins (positive).

       Hits with a matching protein accession in @p accessions are kept.

       @note The ranks of the hits may be invalidated.
    */
    template<IsPeptideOrProteinIdentification IdentificationType>
    static void keepHitsMatchingProteins(IdentificationType& id, const std::set<std::string>& accessions)
    {
      HasMatchingAccession<typename IdentificationType::HitType> acc_filter(accessions);
      keepMatchingItems(id.getHits(), acc_filter);      
    }

    /**
       @brief Filters peptide or protein identifications according to the given proteins (positive).

       Hits with no matching protein accession in @p accessions are removed.

       @note The ranks of the hits may be invalidated.
    */
    template<class IdentificationType>
    static void keepHitsMatchingProteins(std::vector<IdentificationType>& ids, const std::set<std::string>& accessions)
    {
      for (auto& id_it : ids) keepHitsMatchingProteins(id_it, accessions);
    }

    ///@}


    /// @name Filter functions for peptide IDs only
    ///@{

    /**
       @brief Filters peptide identifications keeping only the single best-scoring hit per ID.

       @param[in,out] peptides Input/output
       @param[in] strict If set, keep the best hit only if its score is unique - i.e. ties are not allowed. (Otherwise all hits with the best score is kept.)
    */
    static void keepBestPeptideHits(PeptideIdentificationList& peptides, bool strict = false);

    /**
       @brief Filters peptide identifications according to peptide sequence length.

       Only peptide hits with a sequence length between @p min_length and @p max_length (both inclusive) are kept.
       @p max_length is ignored if it is smaller than @p min_length.

       @note The ranks of the hits may be invalidated.
    */
    static void filterPeptidesByLength(PeptideIdentificationList& peptides, Size min_length, Size max_length = UINT_MAX);

    /**
       @brief Filters peptide identifications according to charge state.

       Only peptide hits with a charge state between @p min_charge and @p max_charge (both inclusive) are kept.
       @p max_charge is ignored if it is smaller than @p min_charge.

       @note The ranks of the hits may be invalidated.
    */
    static void filterPeptidesByCharge(PeptideIdentificationList& peptides, Int min_charge, Int max_charge);

    /// Filters peptide identifications by precursor RT, keeping only IDs in the given range
    static void filterPeptidesByRT(PeptideIdentificationList& peptides, double min_rt, double max_rt);

    /// Filters peptide identifications by precursor m/z, keeping only IDs in the given range
    static void filterPeptidesByMZ(PeptideIdentificationList& peptides, double min_mz, double max_mz);

    /**
       @brief Filter peptide identifications according to mass deviation.

       Only peptide hits with a low mass deviation (between theoretical peptide mass and precursor mass) are kept.

       @param[in,out] peptides Input/output
       @param[in] mass_error Threshold for the mass deviation
       @param[in] unit_ppm Is @p mass_error given in PPM?

       @note The ranks of the hits may be invalidated.
    */
    static void filterPeptidesByMZError(PeptideIdentificationList& peptides, double mass_error, bool unit_ppm);


    /**
       @brief Digest a collection of proteins and filter PeptideEvidences based on specificity
       PeptideEvidences of peptides are removed if the digest of a protein did not produce the peptide sequence
       @param[in] filter filter function on PeptideEvidence level
       @param[in] peptides PeptideIdentification that will be scanned and filtered
     */
    template<class Filter>
    static void filterPeptideEvidences(Filter& filter, PeptideIdentificationList& peptides);

    /**
       @brief Filters peptide identifications according to p-values from RTPredict.

       Filters the peptide hits by the probability (p-value) of a correct peptide identification having a deviation between observed and predicted RT equal to or greater than allowed.

       @param[in] peptides Input/output
       @param[in] metavalue_key Name of the meta value that holds the p-value: "predicted_RT_p_value" or "predicted_RT_p_value_first_dim"
       @param[in] threshold P-value threshold

       @note The ranks of the hits may be invalidated.
    */
    static void filterPeptidesByRTPredictPValue(PeptideIdentificationList& peptides, const std::string& metavalue_key, double threshold = 0.05);

    /**
       @brief Does @p seq carry at least one of the given modifications, on a residue or on a terminus?

       Modifications are compared by their full name (ResidueModification::getFullId(), e.g.
       "Oxidation (M)"). An empty set matches nothing.
    */
    static bool hasMatchingModification(const AASequence& seq, const std::set<std::string>& modifications);

    /// Removes all peptide hits that have at least one of the given modifications
    static void removePeptidesWithMatchingModifications(PeptideIdentificationList& peptides, const std::set<std::string>& modifications);

    static void removePeptidesWithMatchingRegEx(PeptideIdentificationList& peptides, const std::string& regex);

    /// Keeps only peptide hits that have at least one of the given modifications
    static void keepPeptidesWithMatchingModifications(PeptideIdentificationList& peptides, const std::set<std::string>& modifications);

    /**
       @brief Removes all peptide hits with a sequence that matches one in @p bad_peptides.

       If @p ignore_mods is set, unmodified sequences are generated and compared to the given ones.

       @note The ranks of the hits may be invalidated.
    */
    static void removePeptidesWithMatchingSequences(PeptideIdentificationList& peptides, const PeptideIdentificationList& bad_peptides, bool ignore_mods = false);

    /**
       @brief Removes all peptide hits with a sequence that does not match one in @p good_peptides.

       If @p ignore_mods is set, unmodified sequences are generated and compared to the given ones.

       @note The ranks of the hits may be invalidated.
    */
    static void keepPeptidesWithMatchingSequences(PeptideIdentificationList& peptides, const PeptideIdentificationList& good_peptides, bool ignore_mods = false);

    /// Removes all peptides that are not annotated as unique for a protein (by PeptideIndexer)
    static void keepUniquePeptidesPerProtein(PeptideIdentificationList& peptides);

    /**
       @brief Removes duplicate peptide hits from each peptide identification, keeping only unique hits (per ID).

       By default, hits are considered duplicated if they compare as equal using PeptideHit::operator==. However, if @p seq_only is set, only the sequences (incl. modifications) are compared. In both
       cases, the first occurrence of each hit in a peptide ID is kept, later ones are removed.
    */
    static void removeDuplicatePeptideHits(PeptideIdentificationList& peptides, bool seq_only = false);

    ///@}


    /// @name Filter functions for AnnotatedMSRun
    ///@{

    /**
       @brief Filters the identifications of an AnnotatedMSRun according to score thresholds

       Works on its identification data: matches whose primary score is not at least as good as
       @p peptide_threshold_score (or that have none) are erased, as are the proteins of inference results whose score is
       not at least as good as @p protein_threshold_score (score orientations are taken into account). Identifications
       and runs stay, also without matches or proteins (they contain search meta data). Sequence evidence of proteins
       that are gone is removed.
    */
    static void filterHitsByScore(AnnotatedMSRun& annotated_data,
                                  double peptide_threshold_score,
                                  double protein_threshold_score);

    /**
       @brief Filters the identifications of an AnnotatedMSRun by keeping the N best matches of every identification

       Works on its identification data, as keepNBestPeptideHits() for maps (an identification of several spectra keeps
       its @p n best matches). Sequence evidence of proteins that are not among the proteins of its run is removed (the
       matches stay, also without any), as by filterHitsByScore(). Proteins that no match refers to any more are removed.
    */
    static void keepNBestHits(AnnotatedMSRun& annotated_data, Size n);

    /// Filter identifications by "N best" PeptideIdentification objects (better PeptideIdentification means better [best] PeptideHit than other).
    /// The vector is sorted and reduced to @p n elements. If the vector's size 's' is less than @p n, only 's' best spectra are kept.
    static void keepNBestSpectra(PeptideIdentificationList& peptides, Size n);

    /**
       @brief Filters a Consensus/FeatureMap by keeping the N best peptide hits for every spectrum

       Works on identification data: each identification keeps its @p n best matches by primary score (the first
       ones of equal scores, matches without a score last).
    */
    static void keepNBestPeptideHits(FeatureMap& map, Size n);
    static void keepNBestPeptideHits(ConsensusMap& map, Size n);

    /**
       @brief Keeps the peptide hits of a Consensus/FeatureMap with a score at least as good as @p threshold_score

       As filterHitsByScore() for peptide identifications, for the identifications that features link and the
       unassigned ones. Works on identification data: matches whose primary score is not at least as good as
       @p threshold_score (score orientation is taken into account) or that have no primary score value are erased;
       identifications stay, also without matches.
    */
    static void filterHitsByScore(FeatureMap& map, double threshold_score);
    static void filterHitsByScore(ConsensusMap& map, double threshold_score);

    /**
       @brief Keeps the peptide hits of a Consensus/FeatureMap that match exactly one protein

       As keepUniquePeptidesPerProtein() for peptide identifications, for the identifications that features link and
       the unassigned ones: matches without the meta value 'protein_references' (added by PeptideIndexer) or whose
       value is not 'unique' are erased. Works on identification data.
    */
    static void keepUniquePeptidesPerProtein(FeatureMap& map);
    static void keepUniquePeptidesPerProtein(ConsensusMap& map);

    /**
       @brief Removes the peptide identifications without hits of a Consensus/FeatureMap

       Works on identification data: identifications without matches are erased, and features no longer link an
       identification without any of its matches (whose legacy peptide identification has no hits).
    */
    static void removeEmptyIdentifications(FeatureMap& map);
    static void removeEmptyIdentifications(ConsensusMap& map);

    /// Filters PeptideHits from PeptideIdentification by keeping only the best peptide hits for every peptide sequence
    static void keepBestPerPeptide(PeptideIdentificationList& pep_ids, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)
    {
      annotateBestPerPeptide(pep_ids, ignore_mods, ignore_charges, nr_best_spectrum);
      HasMetaValue<PeptideHit> best_per_peptide {"best_per_peptide", 1};
      keepMatchingItemsUnroll(pep_ids, best_per_peptide);
    }

    static void keepBestPerPeptidePerRun(std::vector<ProteinIdentification>& prot_ids, PeptideIdentificationList& pep_ids, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)
    {
      annotateBestPerPeptidePerRun(prot_ids, pep_ids, ignore_mods, ignore_charges, nr_best_spectrum);
      HasMetaValue<PeptideHit> best_per_peptide {"best_per_peptide", 1};
      keepMatchingItemsUnroll(pep_ids, best_per_peptide);
    }

    /**
       @brief Annotates the best peptide hits for every peptide sequence of a protein run in a Consensus/FeatureMap
       (meta value "best_per_peptide"; see annotateBestPerPeptideWithData())

       Works on identification data: the matches that features link count once per feature, the unassigned ones
       once; the protein run of a run is the inference result that covers it, else the run itself.
    */
    static void annotateBestPerPeptidePerRun(FeatureMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);
    static void annotateBestPerPeptidePerRun(ConsensusMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);

    /// Keeps only the best peptide hits for every peptide sequence of a protein run in a Consensus/FeatureMap (see
    /// annotateBestPerPeptidePerRun())
    static void keepBestPerPeptidePerRun(FeatureMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);
    static void keepBestPerPeptidePerRun(ConsensusMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);

    /// Annotates PeptideHits from PeptideIdentification if it is the best peptide hit for its peptide sequence
    /// Adds metavalue "bestForItsPeps" which can be used for additional filtering.
    static void annotateBestPerPeptidePerRun(const std::vector<ProteinIdentification>& prot_ids, PeptideIdentificationList& pep_ids, bool ignore_mods, bool ignore_charges,
                                             Size nr_best_spectrum)
    {
      RunToSequenceToChargeToPepHitP best_peps_per_run;
      for (const auto& id : prot_ids)
      {
        best_peps_per_run[id.getIdentifier()] = SequenceToChargeToPepHitP();
      }
      annotateBestPerPeptidePerRunWithData(best_peps_per_run, pep_ids, ignore_mods, ignore_charges, nr_best_spectrum);
    }

    /// Annotates PeptideHits from PeptideIdentification if it is the best peptide hit for its peptide sequence
    /// Adds metavalue "bestForItsPeps" which can be used for additional filtering.
    /// To be used when a RunToSequenceToChargeToPepHitP map is already available
    static void annotateBestPerPeptidePerRunWithData(RunToSequenceToChargeToPepHitP& best_peps_per_run, PeptideIdentificationList& pep_ids, bool ignore_mods, bool ignore_charges,
                                                     Size nr_best_spectrum)
    {
      for (auto& pep : pep_ids)
      {
        SequenceToChargeToPepHitP& best_pep = best_peps_per_run[pep.getIdentifier()];
        annotateBestPerPeptideWithData(best_pep, pep, ignore_mods, ignore_charges, nr_best_spectrum);
      }
    }

    /// Annotates PeptideHits from PeptideIdentification if it is the best peptide hit for its peptide sequence
    /// Adds metavalue "bestForItsPeps" which can be used for additional filtering.
    /// Does not check Run information and just goes over all Peptide IDs
    static void annotateBestPerPeptide(PeptideIdentificationList& pep_ids, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)
    {
      SequenceToChargeToPepHitP best_pep;
      for (auto& pep : pep_ids)
      {
        annotateBestPerPeptideWithData(best_pep, pep, ignore_mods, ignore_charges, nr_best_spectrum);
      }
    }

    /// Annotates PeptideHits from PeptideIdentification if it is the best peptide hit for its peptide sequence
    /// Adds metavalue "bestForItsPeps" which can be used for additional filtering.
    /// Does not check Run information and just goes over all Peptide IDs
    /// To be used when a SequenceToChargeToPepHitP map is already available
    static void annotateBestPerPeptideWithData(SequenceToChargeToPepHitP& best_pep, PeptideIdentification& pep, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)
    {
      bool higher_score_better = pep.isHigherScoreBetter();
      // make sure that first = best hit
      pep.sort();

      auto pepIt = pep.getHits().begin();
      auto pepItEnd = nr_best_spectrum == 0 || pep.getHits().size() <= nr_best_spectrum ? pep.getHits().end() : pep.getHits().begin() + nr_best_spectrum;
      for (; pepIt != pepItEnd; ++pepIt)
      {
        PeptideHit& hit = *pepIt;

        std::string lookup_seq;
        if (ignore_mods)
        {
          lookup_seq = hit.getSequence().toUnmodifiedString();
        }
        else
        {
          lookup_seq = hit.getSequence().toString();
        }

        int lookup_charge = 0;
        if (!ignore_charges)
        {
          lookup_charge = hit.getCharge();
        }

        // try to insert
        auto it_inserted = best_pep.emplace(std::move(lookup_seq), ChargeToPepHitP());
        auto it_inserted_chg = it_inserted.first->second.emplace(lookup_charge, &hit);

        PeptideHit*& p = it_inserted_chg.first->second; // now this gets either the old one if already present, or this
        if (!it_inserted_chg.second)                    // was already present -> possibly update
        {
          if ((higher_score_better && (hit.getScore() > p->getScore())) || (!higher_score_better && (hit.getScore() < p->getScore())))
          {
            p->setMetaValue("best_per_peptide", 0);
            hit.setMetaValue("best_per_peptide", 1);
            p = &hit;
          }
          else // note that this was def. not the best
          {
            // TODO if it is only about filtering, we can omit writing this metavalue (absence = false)
            hit.setMetaValue("best_per_peptide", 0);
          }
        }
        else // newly inserted -> first for that sequence (and optionally charge)
        {
          hit.setMetaValue("best_per_peptide", 1);
        }
      }
    }

    /**
       @brief Filters the identifications of an AnnotatedMSRun according to the given proteins

       Works on its identification data: proteins that are not in @p proteins are removed, and so are the matches of
       identifications of MS2 spectra that refer to none of them. Identifications left without matches are removed,
       with the links of the spectra to them.
    */
    static void keepHitsMatchingProteins(
      AnnotatedMSRun& experiment,
      const std::vector<FASTAFile::FASTAEntry>& proteins);

    ///@}


    /// Retain one best candidate per observation; inference is explicitly preserved.
    static void keepBestMatchPerObservation(IdentificationData& data, const IdentificationData::ScoreDefinition& score);
    /**
      @brief Remove matches without a value of @p score or with a value worse than the inclusive @p cutoff

      Stored values must be finite, and PSM-level and distinct peptide-level q-values (accessions MS:1002354 and
      MS:1001868) must lie in [0, 1]; other scores may be negative. All values are checked before anything is removed.

      @throws Exception::InvalidValue A stored value is not finite or a q-value lies outside [0, 1] (the data is unchanged)
    */
    static void filterObservationMatchesByScore(IdentificationData& data, const IdentificationData::ScoreDefinition& score, double cutoff);
    /// Remove decoy-only matches, decoy database sequences and the evidence that refers to them; preserve inference.
    static void removeDecoys(IdentificationData& data);

    /**
      @name Filters of identification data and of the identifications of feature and consensus maps

      The filters of peptide identifications for identification data (e.g. of an identification file) and for the
      identifications of maps, with the semantics of their counterparts for peptide identifications: a match stands for
      a peptide hit, an identification for a peptide identification, and the protein runs are those that export writes
      (see IdentificationDataAdapter::toLegacy()). The map overloads keep the links of the features consistent (see
      FeatureMap::eraseMatches()). Identifications stay, also without matches, unless a filter removes identifications
      (see removeEmptyIdentifications()). The filters keep the order of the matches; sortMatchesByScore() orders them
      best first, as the counterparts that sort the hits do (e.g. keepNBestHits()).
    */
    ///@{
    /// Decides on a match of an identification of a run
    using MatchPredicate = std::function<bool(const IdentificationData::Run&, const IdentificationData::Identification&,
                                              const IdentificationData::Match&)>;
    /// Decides on an identification of a run
    using IdentificationPredicate = std::function<bool(const IdentificationData::Run&, const IdentificationData::Identification&)>;

    /// Remove the matches for which @p remove returns true (evaluated for every match first); returns the number removed
    static Size removeMatches(IdentificationData& data, const MatchPredicate& remove);
    static Size removeMatches(FeatureMap& map, const MatchPredicate& remove);
    static Size removeMatches(ConsensusMap& map, const MatchPredicate& remove);
    /// Remove the identifications (with their matches) for which @p remove returns true; returns the number removed
    static Size removeIdentifications(IdentificationData& data, const IdentificationPredicate& remove);
    static Size removeIdentifications(FeatureMap& map, const IdentificationPredicate& remove);
    static Size removeIdentifications(ConsensusMap& map, const IdentificationPredicate& remove);

    /**
      @brief The value that the peptide hit of @p match has as meta value @p key in export: the metadata of the match,
      else a supplementary score of that name, else (for "target_decoy") its target/decoy state; empty if none
    */
    static DataValue legacyMetaValue(const IdentificationData::Run& run, const IdentificationData::Match& match, const std::string& key);

    /// Order the matches of every identification best first by the primary score of the run, as PeptideIdentification::sort()
    static void sortMatchesByScore(IdentificationData& data);

    /**
      @brief Edit the protein runs of @p data as export writes them, with complete protein hits

      @p edit gets the protein run of every inference result and of every run without one (its database sequences as
      protein hits). The identification data takes removed and reordered protein hits and edited protein groups: of an
      inference result its hits, groups and meta values (e.g. a cutoff recorded by recordGroupScoreThreshold()), of a
      run its database sequences.

      @throw Exception::InvalidParameter if @p edit added protein runs or hits (the data is unchanged)
    */
    static void editProteinRuns(IdentificationData& data, const std::function<void(std::vector<ProteinIdentification>&)>& edit);

    /// See filterPeptidesByRT(PeptideIdentificationList&, double, double): removes identifications without RT
    static void filterPeptidesByRT(IdentificationData& data, double min_rt, double max_rt);
    static void filterPeptidesByRT(FeatureMap& map, double min_rt, double max_rt);
    static void filterPeptidesByRT(ConsensusMap& map, double min_rt, double max_rt);
    /// See filterPeptidesByMZ(PeptideIdentificationList&, double, double): removes identifications without m/z
    static void filterPeptidesByMZ(IdentificationData& data, double min_mz, double max_mz);
    static void filterPeptidesByMZ(FeatureMap& map, double min_mz, double max_mz);
    static void filterPeptidesByMZ(ConsensusMap& map, double min_mz, double max_mz);
    /// See removeDuplicatePeptideHits(PeptideIdentificationList&): of equal matches (data and scores) of an identification, the first stays
    static void removeDuplicatePeptideHits(IdentificationData& data);
    static void removeDuplicatePeptideHits(FeatureMap& map);
    static void removeDuplicatePeptideHits(ConsensusMap& map);
    /// See filterPeptidesByRTPredictPValue(PeptideIdentificationList&, const std::string&, double)
    static void filterPeptidesByRTPredictPValue(IdentificationData& data, const std::string& metavalue_key, double threshold = 0.05);
    static void filterPeptidesByRTPredictPValue(FeatureMap& map, const std::string& metavalue_key, double threshold = 0.05);
    static void filterPeptidesByRTPredictPValue(ConsensusMap& map, const std::string& metavalue_key, double threshold = 0.05);
    /// Keep the peptide matches and the proteins that refer to (or are) one of @p accessions (see keepHitsMatchingProteins())
    static void keepHitsMatchingProteins(IdentificationData& data, const std::set<std::string>& accessions);
    static void keepHitsMatchingProteins(FeatureMap& map, const std::set<std::string>& accessions);
    static void keepHitsMatchingProteins(ConsensusMap& map, const std::set<std::string>& accessions);
    /// Remove the peptide matches and the proteins that refer to (or are) one of @p accessions (see removeHitsMatchingProteins())
    static void removeHitsMatchingProteins(IdentificationData& data, const std::set<std::string>& accessions);
    static void removeHitsMatchingProteins(FeatureMap& map, const std::set<std::string>& accessions);
    static void removeHitsMatchingProteins(ConsensusMap& map, const std::set<std::string>& accessions);
    /// The sequences of the peptide matches of @p data (see extractPeptideSequences())
    static void extractPeptideSequences(const IdentificationData& data, std::set<std::string>& sequences, bool ignore_mods = false);
    /// Keep the peptide matches whose sequence is one of @p sequences (see extractPeptideSequences(), keepPeptidesWithMatchingSequences())
    static void keepPeptidesWithMatchingSequences(IdentificationData& data, const std::set<std::string>& sequences, bool ignore_mods = false);
    static void keepPeptidesWithMatchingSequences(FeatureMap& map, const std::set<std::string>& sequences, bool ignore_mods = false);
    static void keepPeptidesWithMatchingSequences(ConsensusMap& map, const std::set<std::string>& sequences, bool ignore_mods = false);
    /// Remove the peptide matches whose sequence is one of @p sequences (see removePeptidesWithMatchingSequences())
    static void removePeptidesWithMatchingSequences(IdentificationData& data, const std::set<std::string>& sequences, bool ignore_mods = false);
    static void removePeptidesWithMatchingSequences(FeatureMap& map, const std::set<std::string>& sequences, bool ignore_mods = false);
    static void removePeptidesWithMatchingSequences(ConsensusMap& map, const std::set<std::string>& sequences, bool ignore_mods = false);
    /// See keepPeptidesWithMatchingModifications(PeptideIdentificationList&, const std::set<std::string>&)
    static void keepPeptidesWithMatchingModifications(IdentificationData& data, const std::set<std::string>& modifications);
    static void keepPeptidesWithMatchingModifications(FeatureMap& map, const std::set<std::string>& modifications);
    static void keepPeptidesWithMatchingModifications(ConsensusMap& map, const std::set<std::string>& modifications);
    /// See removePeptidesWithMatchingModifications(PeptideIdentificationList&, const std::set<std::string>&)
    static void removePeptidesWithMatchingModifications(IdentificationData& data, const std::set<std::string>& modifications);
    static void removePeptidesWithMatchingModifications(FeatureMap& map, const std::set<std::string>& modifications);
    static void removePeptidesWithMatchingModifications(ConsensusMap& map, const std::set<std::string>& modifications);
    /// See removePeptidesWithMatchingRegEx(PeptideIdentificationList&, const std::string&)
    static void removePeptidesWithMatchingRegEx(IdentificationData& data, const std::string& regex);
    static void removePeptidesWithMatchingRegEx(FeatureMap& map, const std::string& regex);
    static void removePeptidesWithMatchingRegEx(ConsensusMap& map, const std::string& regex);
    /// See keepBestPeptideHits(PeptideIdentificationList&, bool): the best match of each identification (by the primary score)
    static void keepBestPeptideHits(IdentificationData& data, bool strict = false);
    static void keepBestPeptideHits(FeatureMap& map, bool strict = false);
    static void keepBestPeptideHits(ConsensusMap& map, bool strict = false);
    /// See filterPeptidesByLength(PeptideIdentificationList&, Size, Size)
    static void filterPeptidesByLength(IdentificationData& data, Size min_length, Size max_length = UINT_MAX);
    static void filterPeptidesByLength(FeatureMap& map, Size min_length, Size max_length = UINT_MAX);
    static void filterPeptidesByLength(ConsensusMap& map, Size min_length, Size max_length = UINT_MAX);
    /// See filterPeptidesByCharge(PeptideIdentificationList&, Int, Int)
    static void filterPeptidesByCharge(IdentificationData& data, Int min_charge, Int max_charge);
    static void filterPeptidesByCharge(FeatureMap& map, Int min_charge, Int max_charge);
    static void filterPeptidesByCharge(ConsensusMap& map, Int min_charge, Int max_charge);
    /// See filterHitsByScore(PeptideIdentificationList&, double): the primary score of the run
    static void filterHitsByScore(IdentificationData& data, double threshold_score);
    /// See filterHitsByScore(std::vector<IdentificationType>&, double, IDScoreSwitcherAlgorithm::ScoreType)
    static void filterHitsByScore(IdentificationData& data, double threshold_score, IDScoreSwitcherAlgorithm::ScoreType score_type);
    static void filterHitsByScore(FeatureMap& map, double threshold_score, IDScoreSwitcherAlgorithm::ScoreType score_type);
    static void filterHitsByScore(ConsensusMap& map, double threshold_score, IDScoreSwitcherAlgorithm::ScoreType score_type);
    /// See keepNBestSpectra(PeptideIdentificationList&, Size): the identifications with the best matches (by the primary
    /// score) stay, in their order (of equally good ones, the first; identifications without matches last)
    static void keepNBestSpectra(IdentificationData& data, Size n);
    static void keepNBestSpectra(FeatureMap& map, Size n);
    static void keepNBestSpectra(ConsensusMap& map, Size n);
    /**
      @brief Keep @p n identifications with matches, drawn at random; the others go, as do identifications without matches

      The draw is reproducible: the same @p seed and data give the same selection on every platform (see
      Math::RandomShuffler::portable_random_shuffle()). The candidates are in the order of the peptide identifications
      that export writes (see IdentificationDataAdapter::toLegacy()), each identification once.
    */
    static void keepNRandomSpectra(IdentificationData& data, Size n, int seed);
    static void keepNRandomSpectra(FeatureMap& map, Size n, int seed);
    static void keepNRandomSpectra(ConsensusMap& map, Size n, int seed);
    /// See keepNBestHits(PeptideIdentificationList&, Size) and keepNBestPeptideHits() of maps
    static void keepNBestPeptideHits(IdentificationData& data, Size n);
    /// See keepBestPerPeptide(PeptideIdentificationList&, bool, bool, Size): over all runs
    static void keepBestPerPeptide(IdentificationData& data, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);
    static void keepBestPerPeptide(FeatureMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);
    static void keepBestPerPeptide(ConsensusMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum);
    /// See filterHitsByRank(PeptideIdentificationList&, Size, Size)
    static void filterHitsByRank(IdentificationData& data, Size min_rank, Size max_rank);
    static void filterHitsByRank(FeatureMap& map, Size min_rank, Size max_rank);
    static void filterHitsByRank(ConsensusMap& map, Size min_rank, Size max_rank);
    /// See filterPeptidesByMZError(PeptideIdentificationList&, double, bool)
    static void filterPeptidesByMZError(IdentificationData& data, double mass_error, bool unit_ppm);
    static void filterPeptidesByMZError(FeatureMap& map, double mass_error, bool unit_ppm);
    static void filterPeptidesByMZError(ConsensusMap& map, double mass_error, bool unit_ppm);
    /// See removeDecoyHits(): the decoy peptide matches and proteins
    static void removeDecoyHits(IdentificationData& data);
    static void removeDecoyHits(FeatureMap& map);
    static void removeDecoyHits(ConsensusMap& map);
    /// See keepUniquePeptidesPerProtein(PeptideIdentificationList&)
    static void keepUniquePeptidesPerProtein(IdentificationData& data);
    /// Remove the proteins that no peptide match refers to (see removeUnreferencedProteins())
    static void removeUnreferencedProteins(IdentificationData& data);
    /// Remove the sequence evidence of peptide matches that refers to no protein of their protein run, and optionally the matches left without any
    static void removeDanglingProteinReferences(IdentificationData& data, bool remove_peptides_without_reference = false);
    /// Remove the identifications without matches
    static void removeEmptyIdentifications(IdentificationData& data);
    ///@}

    // Specific overloads for PeptideIdentificationList to ensure correct template resolution
    static void removeDecoyHits(PeptideIdentificationList& ids)
    {
      removeDecoyHits(ids.getData());
    }

    static void filterHitsByScore(PeptideIdentificationList& ids, double threshold_score)
    {
      filterHitsByScore(ids.getData(), threshold_score);
    }

    static void removeUnreferencedProteins(std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& ids)
    {
      removeUnreferencedProteins(proteins, ids.getData());
    }
  };

} // namespace OpenMS
