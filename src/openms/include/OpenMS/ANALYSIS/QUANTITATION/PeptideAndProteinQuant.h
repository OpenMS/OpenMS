// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>

#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace OpenMS
{
  /**
      @brief Helper class for peptide and protein quantification based on feature data annotated with IDs.

      This class is used by @ref TOPP_ProteinQuantifier. See there for further documentation.

      @htmlinclude OpenMS_PeptideAndProteinQuant.parameters
  */
  class OPENMS_DLLAPI PeptideAndProteinQuant :
    public DefaultParamHandler
  {
public:

    /// Mapping: sample ID -> abundance
    typedef std::map<UInt64, double> SampleAbundances;

    /// Mapping: experimental-design fraction group -> label/channel -> abundance
    typedef std::map<UInt, std::map<UInt, double>> FractionGroupAbundances;

    /// Quantitative and associated data for a peptide
    struct PeptideData
    {
      /// mapping: fraction -> filename -> charge -> channel/label -> abundance
      std::map<Int, std::map<std::string, std::map<Int, std::map<UInt, double>>>> abundances;

      /// mapping: fraction -> filename -> charge -> abundance
      std::map<Int, std::map<std::string, std::map<Int, UInt64>>> psm_counts;

      /// mapping: fraction group -> label/channel -> abundance
      FractionGroupAbundances fraction_group_abundances;

      /// spectral counting-based abundances
      SampleAbundances total_psm_counts;

      /// protein accessions for this peptide
      std::set<std::string> accessions;

      /// total number of identifications
      Size psm_count = 0;

      /// constructor
      PeptideData() = default;
    };

    /// Mapping: peptide sequence (modified) -> peptide data
    typedef std::map<AASequence, PeptideData> PeptideQuant;

    /// Quantitative and associated data for a protein
    struct ProteinData
    {
      /// mapping: peptide (unmodified) -> fraction group -> label/channel -> abundance
      std::map<std::string, FractionGroupAbundances> peptide_fraction_group_abundances;

      std::map<std::string, SampleAbundances> peptide_psm_counts;

      /// mapping: filename -> channel/label -> abundance
      std::map<std::string, std::map<UInt, double>> channel_level_abundances;

      /// mapping: filename -> PSM counts
      std::map<std::string, UInt64> file_level_psm_counts;

      /// mapping: fraction group -> label/channel -> total abundance
      FractionGroupAbundances fraction_group_abundances;

      /// spectral counting-based abundances
      SampleAbundances total_psm_counts;

      /// number of distinct peptide sequences
      SampleAbundances total_distinct_peptides;

      /// total number of PSMs mapping to this protein
      Size psm_count = 0;

      /// constructor
      ProteinData() = default;
    };

    /// Mapping: protein accession -> protein data
    typedef std::map<std::string, ProteinData> ProteinQuant;

    /// Statistics for processing summary
    struct Statistics
    {
      /// number of SampleSection entries (used by sample-indexed spectral-count metadata)
      Size n_samples;

      /// number of fractions
      Size n_fractions;

      /// number of MS files
      Size n_ms_files;

      /// protein statistics
      Size quant_proteins, too_few_peptides;

      /// peptide statistics
      Size quant_peptides, total_peptides;

      /// feature statistics
      Size quant_features, total_features, blank_features, ambig_features;

      /// constructor
      Statistics() :
        n_samples(0), quant_proteins(0), too_few_peptides(0),
        quant_peptides(0), total_peptides(0), quant_features(0),
        total_features(0), blank_features(0), ambig_features(0) {}
    };

    /// Constructor
    PeptideAndProteinQuant();

    /// Destructor
    ~PeptideAndProteinQuant() override {}

    /**
         @brief Read quantitative data from a feature map.

         Parameters should be set before using this method, as setting parameters will clear all results.
    */
    void readQuantData(FeatureMap& features, const ExperimentalDesign& ed);

    /**
         @brief Read quantitative data from a consensus map.

         Parameters should be set before using this method, as setting parameters will clear all results.
    */
    void readQuantData(ConsensusMap& consensus, const ExperimentalDesign& ed);

    /**
         @brief Read quantitative data from identification results (for quantification via spectral counting).

         Parameters should be set before using this method, as setting parameters will clear all results.
    */
    void readQuantData(std::vector<ProteinIdentification>& proteins,
                       PeptideIdentificationList& peptides,
                       const ExperimentalDesign& ed);

    /**
         @brief Read quantitative data from identification data (for quantification via spectral counting).

         As the overload for peptide identifications: every identification counts its best match (by primary score),
         unless that is a decoy, for the MS file of the identification (the file of its source, or the first file of
         its run if that is not known).

         Parameters should be set before using this method, as setting parameters will clear all results.

         @throw Exception::MissingInformation if a run names no MS file, or an MS file is not in @p ed
    */
    void readQuantData(const IdentificationData& identifications, const ExperimentalDesign& ed);

    /**
         @brief Compute peptide abundances.

         Based on quantitative data for individual charge states (in member @p pep_quant_), overall abundances for peptides are computed (and stored again in @p pep_quant_).

         Quantitative data must first be read via readQuantData().

         Optional (peptide-level) protein inference information (e.g. from Fido or ProteinProphet) can be supplied via @p peptides. In that case, peptide-to-protein associations - the basis for protein-level quantification - will also be read from @p peptides!
    */
    void quantifyPeptides(const PeptideIdentificationList& peptides =
                          PeptideIdentificationList());


    /**
         @brief Compute protein abundances.

         Peptide abundances must be computed first with quantifyPeptides(). Optional protein inference information (e.g. BasicProteinInference or Epifany) can be supplied via @p proteins.
         
         @param[in] proteins Optional protein inference information
    */
    void quantifyProteins(const ProteinIdentification& proteins = ProteinIdentification());


    std::map<std::string, std::string> mapAccessionToLeader(const OpenMS::ProteinIdentification& proteins) const;

    /// Get summary statistics
    const Statistics& getStatistics();

    /// Get peptide abundance data
    const PeptideQuant& getPeptideResults();

    /// Get protein abundance data
    const ProteinQuant& getProteinResults();

    /**
         @brief Annotate protein quant results as meta data to protein ids

         The quantities are written as named data arrays on the protein groups of @p proteins. The
         arrays of an earlier annotation (e.g. on groups read from a consensusXML that already held
         quantities) are removed from every group first, so that no group is reported with outdated
         values. With @p remove_unquantified, the groups that carry no float data array afterwards
         are removed altogether.
    */
    void annotateQuantificationsToProteins(
      const ProteinQuant& protein_quants, 
      ProteinIdentification& proteins,
      bool remove_unquantified = true);

private:

    /// Hash functor for (basename without extension, channel/label) keys, so that the
    /// pure-lookup maps keyed on such pairs can use std::unordered_map. Iteration order of
    /// those maps is never observed, so hashing does not affect output.
    struct FileLabelHash
    {
      std::size_t operator()(const std::pair<std::string, UInt>& p) const noexcept
      {
        std::size_t seed = std::hash<std::string>{}(p.first);
        OpenMS::hash_combine(seed, std::hash<UInt>{}(p.second));
        return seed;
      }
    };

    /// Experimental-design coordinates of one (basename, label) cell.
    struct DesignCell
    {
      Size sample = 0;
      UInt fraction_group = 0;
    };

    /// Index: unmodified peptide sequence -> all @p pep_quant_ entries (modified
    /// peptidoforms) sharing that unmodified sequence. Built once per quantifyProteins()
    /// call so that channel-level aggregation does not rescan @p pep_quant_ (calling
    /// AASequence::toUnmodifiedString() on every entry) for every (protein, peptide) pair.
    /// Looked up by key, and range-iterated only where the order cannot reach the output; the
    /// per-bucket vector preserves @p pep_quant_ (AASequence-sorted) order, so an unordered map
    /// keeps output identical.
    typedef std::unordered_map<std::string, std::vector<const PeptideQuant::value_type*>> UnmodifiedToEntriesIndex;

    /// The @p pep_quant_ entries (peptidoforms) that 'modifications:exclude' keeps out of the
    /// protein quantification, see findPeptidoformsExcludedFromProteins_(). Pure membership test
    /// (never iterated), so hashing the entry addresses does not affect output.
    typedef std::unordered_set<const PeptideQuant::value_type*> ExcludedPeptidoforms;

    /// Processing statistics for output in the end
    Statistics stats_;

    /// Peptide quantification data
    PeptideQuant pep_quant_;

    /// Charge selected per modified peptide when @p best_charge is enabled.
    /// Kept separately so detailed peptide output can retain all observed charge states.
    std::map<AASequence, Int> best_charge_by_peptidoform_;

    /// Protein quantification data
    ProteinQuant prot_quant_;

    /// Experimental design for filename/channel to sample mapping
    ExperimentalDesign experimental_design_;

    /// Precomputed lookup (basename without extension, channel/label) -> design coordinates,
    /// built once from @p experimental_design_ to avoid linear scans of the MS file
    /// section for every peptide/channel during aggregation. Pure lookup (never iterated),
    /// so an unordered map is used for O(1) access without affecting output.
    std::unordered_map<std::pair<std::string, UInt>, DesignCell, FileLabelHash> design_cell_lookup_;

    /// Fraction-group/label cells represented by the current quantification input. For a
    /// ConsensusMap this is the intersection of its column headers with the design, so design
    /// files that were not part of the map do not create invented zero-valued QPX quantities.
    std::set<std::pair<UInt, UInt>> quantification_fraction_group_labels_;


    /**
         @brief Get the "canonical" annotation (a single peptide hit) of a feature/consensus feature from the associated list of peptide identifications.

         Only the best-scoring peptide hit of each ID in @p peptides is taken into account. The hits of each ID must already be sorted! If there's more than one ID and the best hits are not identical by sequence, or if there's no peptide ID, an empty peptide hit (for "ambiguous/no annotation") is returned.
         Protein accessions from identical peptide hits are accumulated.
    */
    PeptideHit getAnnotation_(PeptideIdentificationList& peptides);

    /**
         @brief The annotation of a feature/consensus feature from the identifications it links (see the other overload)

         Only the best match of each identification is taken into account (identifications without matches are
         skipped). The returned hit has the sequence and charge of the annotation.
    */
    PeptideHit getAnnotation_(const std::vector<IdentificationData::QueryMatches>& identifications);

    /**
         @brief Gather quantitative information from a feature.

         Store quantitative information from @p feature in member @p pep_quant_, based on the peptide annotation in @p hit.
         @p fraction, use 0 for first fraction (or if no fractionation was performed)
         @p filename, the base filename (without path/extension) from which the feature originates
         @p channel_or_label, the channel/label identifier (e.g., TMT channel, typically 1 for LFQ)
         Channel identifiers originate from consensus map headers/experimental designs and are therefore non-negative.
         If @p hit is empty ("ambiguous/no annotation"), nothing is stored.
    */
    void quantifyFeature_(const FeatureHandle& feature,
      size_t fraction,
      const std::string& filename,
      const PeptideHit& hit,
      UInt channel_or_label);

    /**
         @brief Select one charge state globally for a modified peptide.

         Positive observations are collapsed to (fraction group, label) assays through the
         experimental design. The charge quantified in the most distinct assays wins; ties are
         resolved by its summed abundance across all assays. If both criteria tie, the lower charge
         wins deterministically.

         @param[in] peptide_abundances Mapping fraction -> filename -> charge -> channel -> abundance
         @param[out] best_charge Selected charge state
         @return True if at least one positive abundance was found, false otherwise
    */
    bool getBestCharge_(
      const std::map<Int, std::map<std::string, std::map<Int, std::map<UInt, double>>>>& peptide_abundances,
      Int& best_charge) const;

    /// Mapping: fraction group -> fraction -> label/channel -> abundance
    typedef std::map<UInt, std::map<Int, std::map<UInt, double>>> FractionGroupFractionAbundances;

    /**
         @brief Select the fraction to keep for one fraction group, see 'fractions:aggregate' 'best'.

         Ranked by the number of labels with a positive abundance, then by the total of those
         abundances. An exact tie keeps the lowest fraction number. The choice is made for the
         fraction group as a whole and never per label: taking one channel from one fraction and
         another channel from a different fraction would mix physical aliquots and destroy the
         reporter-ion ratios that isobaric quantification consists of.

         @param[in] fraction_abundances Mapping fraction -> label -> abundance of one fraction group
         @return Key of the winning fraction
         @exception Exception::InvalidValue if @p fraction_abundances is empty
    */
    static Int selectBestFraction_(const std::map<Int, std::map<UInt, double>>& fraction_abundances);

    /**
         @brief Combine the fractions of every fraction group into assay abundances.

         Applies 'fractions:aggregate': 'sum' adds all fractions up, 'best' keeps the single
         fraction chosen by selectBestFraction_() and discards the others. Either way every label
         observed in @em any fraction of a group becomes a cell of that group's assays, so that the
         two settings produce the same set of keys and a label seen only in a discarded fraction
         reports "not detected" rather than disappearing.

         @param[in] fraction_abundances Mapping fraction group -> fraction -> label -> abundance
         @param[out] assay_abundances Mapping fraction group -> label -> abundance
    */
    void collapseFractions_(const FractionGroupFractionAbundances& fraction_abundances,
                            FractionGroupAbundances& assay_abundances) const;

    /**
         @brief Number of assays in which @p abundances is actually quantified

         Counts the entries with a positive abundance, not the entries. A zero is not a
         measurement of "no protein": IsobaricChannelExtractor stores a reporter it could not
         find - or one below 'min_reporter_intensity' - as 0.0, and quantifyFeature_ records
         that handle like any other, so the assay key exists with value 0. Counting those keys
         would report a peptide with signal in 2 of 10 TMT channels as quantified in all 10.

         This is the rule normalizePeptides_() already applies to its medians and getBestCharge_()
         to its charge prevalence; it belongs to every count of "in how many assays".
    */
    static Size countQuantifiedAssays_(const FractionGroupAbundances& abundances);

    /**
         @brief Order keys according to how many assays they quantify, breaking ties by total abundance.

         The keys of @p abundances are stored ordered in @p result, best first.
    */
    template <typename T>
    void orderBest_(const std::map<T, FractionGroupAbundances>& abundances,
                    std::vector<T>& result)
    {
      typedef std::pair<Size, double> PairType;
      std::multimap<PairType, T, std::greater<PairType> > order;
      for (const auto& abundance : abundances)
      {
        double total = 0.0;
        for (const auto& [fraction_group, label_abundances] : abundance.second)
        {
          (void)fraction_group;
          for (const auto& label_abundance : label_abundances)
          {
            total += label_abundance.second;
          }
        }
        if (total <= 0.0) continue;         // not quantified
        PairType key = std::make_pair(countQuantifiedAssays_(abundance.second), total);
        order.insert(std::make_pair(key, abundance.first));
      }
      result.clear();
      for (typename std::multimap<PairType, T, std::greater<PairType> >::
           iterator ord_it = order.begin(); ord_it != order.end(); ++ord_it)
      {
        result.push_back(ord_it->second);
      }
    }



    /**
         @brief Normalize peptide abundances across assays by multiplicative scaling to equal medians.
    */
    void normalizePeptides_();

    /**
         @brief Transfer peptide-level quantitative data to protein-level data structures.
         
         This method populates prot_quant_ with peptide abundance and PSM count data.
         
         @param[in] proteins Protein identification information
         @param[in] excluded Peptidoforms whose abundances must not reach the proteins ('modifications:exclude'). Their identification evidence (PSM counts) is transferred all the same.
    */
    void transferPeptideDataToProteins_(const ProteinIdentification& proteins,
                                        const ExcludedPeptidoforms& excluded);

    /**
         @brief Determine the peptidoforms that 'modifications:exclude' keeps out of the protein quantification.

         A peptidoform is excluded if it carries at least one of the listed modifications. With
         'modifications:exclude_counterparts' (the default), every other peptidoform of the same
         unmodified sequence is excluded as well - the unmodified form and the forms carrying other
         modifications - because their abundance depends on how much of the peptide is modified.
         The whole of @p pep_quant_ is taken as evidence that a peptide occurs in a modified form,
         including peptidoforms that were identified but not quantified.

         Both protein granularities (assay and file/channel) have to skip exactly these entries; they
         are therefore determined once per quantifyProteins() call and handed to both.

         @param[in] unmod_to_entries Precomputed index from unmodified peptide sequence to the @p pep_quant_ entries sharing it
         @return The excluded @p pep_quant_ entries; empty if 'modifications:exclude' is empty (the default)
    */
    ExcludedPeptidoforms findPeptidoformsExcludedFromProteins_(const UnmodifiedToEntriesIndex& unmod_to_entries) const;

    /**
         @brief Select peptides for protein quantification based on filtering criteria.
         
         @param[in] protein_accession The protein accession to select peptides for
         @param[in] top_n Maximum number of peptides to select (0 = no limit)
         @param[in] fix_peptides Whether to use consistent peptides across assays
         @return Vector of selected peptide sequences
    */
    std::vector<std::string> selectPeptidesForQuantification_(const std::string& protein_accession,
                                                        Size top_n,
                                                        bool fix_peptides);

    /**
         @brief Aggregate abundances using the specified mathematical method.
         
         @param[in] abundances Vector of abundance values to aggregate
         @param[in] method Aggregation method ("median", "mean", "weighted_mean", "sum")
         @return Aggregated abundance value
    */
    double aggregateAbundances_(const std::vector<double>& abundances,
                               const std::string& method) const;

    /**
         @brief Calculate protein abundances at experimental-design fraction-group/label grain.

         @param[in] protein_accession The protein accession
         @param[in] selected_peptides Vector of peptide sequences to use for quantification
         @param[in] aggregate_method Method to aggregate peptide abundances
         @param[in] top_n Maximum number of peptides to use per quantification unit
         @param[in] include_all Whether to include proteins with insufficient peptides
    */
    void calculateFractionGroupLevelProteinAbundances_(const std::string& protein_accession,
                                                       const std::vector<std::string>& selected_peptides,
                                                       const std::string& aggregate_method,
                                                       Size top_n,
                                                       bool include_all);

    /**
         @brief Calculate detailed protein abundances at channel level using selected peptides.
         
         @param[in] protein_accession The protein accession
         @param[in] selected_peptides Vector of peptide sequences to use for quantification
         @param[in] aggregate_method Method to aggregate peptide abundances
         @param[in] top_n Maximum number of peptides to use per file/channel cell
         @param[in] include_all Whether to include proteins with insufficient peptides
         @param[in] accession_to_leader Map for resolving protein group leaders
         @param[in] unmod_to_entries Precomputed index from unmodified peptide sequence to the @p pep_quant_ entries sharing it (avoids rescanning @p pep_quant_)
         @param[in] excluded Peptidoforms that do not contribute ('modifications:exclude')
    */
    void calculateFileAndChannelLevelProteinAbundances_(const std::string& protein_accession,
                                           const std::vector<std::string>& selected_peptides,
                                           const std::string& aggregate_method,
                                           Size top_n,
                                           bool include_all,
                                           const std::map<std::string, std::string>& accession_to_leader,
                                           const UnmodifiedToEntriesIndex& unmod_to_entries,
                                           const ExcludedPeptidoforms& excluded);

    /**
         @brief Perform iBAQ normalization on protein abundances.
         
         The divisor is the number of theoretically observable peptides of the protein sequence: its
         fully tryptic peptides without missed cleavages whose length is within 'ibaq:min_length'
         and 'ibaq:max_length' (by default 6 to 30, as in the original definition of iBAQ). It
         does not depend on the data: a peptide that 'modifications:exclude' leaves out counts like
         a peptide that was not detected. A protein without a sequence (no hit in @p proteins, or a
         hit without a sequence), or without any theoretically observable peptide, is removed from the
         results (with a warning) and no longer counts as quantified in the statistics. (An empty
         length range is rejected when the parameters are set.)

         @param[in] proteins Protein identification information containing sequences: the hits
                    whose accessions name the quantified proteins (or group leaders)
    */
    void performIbaqNormalization_(const ProteinIdentification& proteins);

    /**
         @brief Get the "canonical" protein accession from the list of protein accessions of a peptide.

         @param[in] pep_accessions Protein accessions of a peptide
         @param[in] accession_to_leader Captures information about indistinguishable proteins (maps accession to accession of group leader)

         If there is no information about indistinguishable proteins (from protXML) available, a canonical accession exists only for proteotypic peptides - it's the single accession for the respective peptide.

         Otherwise, a peptide has a canonical accession if it maps only to proteins of one indistinguishable group. In this case, the canonical accession is that of the group leader.

         If there is no canonical accession, the empty string is returned.
    */
    std::string getAccession_(const std::set<std::string>& pep_accessions,
                         const std::map<std::string, std::string>& accession_to_leader) const;

    /**
         @brief Count the number of identifications (best hits only) of each peptide sequence.

         The peptide hits in @p peptides are sorted by score in the process.
    */
    void countPeptides_(PeptideIdentificationList& peptides);

    /// Count the number of identifications (best matches only) of each peptide sequence
    void countPeptides_(const std::vector<IdentificationData::QueryMatches>& identifications);

    /**
         @brief (Re)build design-cell lookups from @p experimental_design_.

         Maps each (basename without extension, channel/label) of the MS file section to its
         sample and fraction group. Conflicting duplicate cells and fraction-group labels that
         resolve to different samples are rejected. Called whenever the experimental design is
         (re)set.

         @throws Exception::MissingInformation if a cell refers outside the sample section,
                 duplicate cells conflict, one run belongs to several fraction groups, or one
                 fraction-group label resolves to several samples
    */
    void buildSampleIDLookup_();

    /**
         @brief Map (filename, channel) to its experimental-design cell.

         @param[in] filename The base filename (without path/extension)
         @param[in] channel_or_label The channel/label identifier
         @return The design coordinates corresponding to the filename and channel
         @throws Exception::MissingInformation if the (filename, channel) pair is not in the experimental design
    */
    const DesignCell& getDesignCellFromFilenameAndChannel_(const std::string& filename,
                                                           UInt channel_or_label) const;

    /**
         @brief Map (filename, channel) to a sample using the precomputed design-cell lookup.

         @param[in] filename The base filename without path or extension
         @param[in] channel_or_label The channel or label identifier
         @return The sample corresponding to the filename and channel
         @throws Exception::MissingInformation if the (filename, channel) pair is not in the
                 experimental design
    */
    Size getSampleIDFromFilenameAndChannel_(const std::string& filename,
                                            UInt channel_or_label) const;

    /// Clear all data when parameters are set
    void updateMembers_() override;

  };   // class

} // namespace
