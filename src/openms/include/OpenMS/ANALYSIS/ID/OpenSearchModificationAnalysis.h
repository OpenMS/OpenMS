// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <cmath>
#include <map>
#include <vector>
#include <unordered_map>
#include <unordered_set>

namespace OpenMS
{
  /**
   * @brief Utility class for analyzing modification patterns in open search results
   *
   * This class provides functionality to analyze delta mass patterns from open search
   * peptide identifications, identify common modifications, and map them to known
   * modifications from the ModificationsDB. Originally extracted from SageAdapter.
   *
   * The class can generate two types of statistics tables:
   * 1. PTM Statistics Table - Shows known modifications mapped to delta masses
   * 2. Delta Mass Statistics Table - Shows raw delta mass distribution analysis
   *
   * These tables can be used for modification discovery in open search workflows.
   */
  class OPENMS_DLLAPI OpenSearchModificationAnalysis
  {
  public:

    /// Stores details of a modification pattern found in the data
    struct ModificationPattern
    {
      double count = 0.0;           ///< Number of peptides with this modification
      std::vector<double> masses;   ///< Masses associated with the modification
      int num_charge_states = 0;    ///< Number of different charge states observed
    };

    /// Data structure for modification summary output
    struct ModificationSummary
    {
      int count;                    ///< Modification rate (number of occurrences)
      std::string name;                  ///< Modification name
      int num_charge_states;        ///< Number of charge states
      std::vector<double> masses;   ///< Masses associated with the modification
    };

    /// Statistics for a single delta mass bin in the histogram
    struct DeltaMassEntry
    {
      double delta_mass = 0.0;            ///< Central delta mass value
      int count = 0;                      ///< Number of PSMs with this delta mass
      int unique_peptides = 0;            ///< Number of unique peptide sequences
      int num_charge_states = 0;          ///< Number of different charge states observed
      double percentage = 0.0;            ///< Percentage of total PSMs
      std::string mapped_modification;    ///< Name of mapped modification (if any)
      bool is_known_modification = false; ///< Whether this maps to a known modification
    };

    /// Statistics for a mapped PTM
    struct PTMEntry
    {
      std::string name;                        ///< Modification name (e.g., "Oxidation (M)")
      double theoretical_mass = 0.0;      ///< Theoretical mass shift from ModificationsDB
      double observed_mass = 0.0;         ///< Mean observed delta mass
      double mass_deviation = 0.0;        ///< Deviation between theoretical and observed
      int count = 0;                      ///< Number of PSMs with this modification
      int unique_peptides = 0;            ///< Number of unique peptide sequences
      int num_charge_states = 0;          ///< Number of different charge states observed
      double percentage = 0.0;            ///< Percentage of total modified PSMs
      std::map<char, int> residue_counts; ///< Count per amino acid residue
      std::string target_residues;             ///< Target residues for this modification
    };

    /// Container for delta mass statistics table
    struct DeltaMassStatistics
    {
      std::vector<DeltaMassEntry> entries;  ///< All delta mass entries
      int total_psms = 0;                   ///< Total number of PSMs analyzed
      int modified_psms = 0;                ///< PSMs with non-zero delta mass
      int unmodified_psms = 0;              ///< PSMs with ~zero delta mass
      int decoy_psms = 0;                   ///< Decoy PSMs (target_decoy "decoy"), left out of all other counts
      double mean_delta_mass = 0.0;         ///< Mean delta mass (excluding unmodified)
      double median_delta_mass = 0.0;       ///< Median delta mass (excluding unmodified)
    };

    /// Container for PTM statistics table
    struct PTMStatistics
    {
      std::vector<PTMEntry> entries;        ///< All PTM entries
      int total_modified_psms = 0;          ///< Total PSMs with mapped modifications
      int unknown_modification_psms = 0;    ///< PSMs with unknown modifications
      int num_unique_modifications = 0;     ///< Number of distinct modifications found
    };

    /// Combined result of open search modification analysis
    struct OpenSearchAnalysisResult
    {
      DeltaMassStatistics delta_mass_stats; ///< Delta mass histogram statistics
      PTMStatistics ptm_stats;              ///< Mapped PTM statistics
      std::vector<ModificationSummary> summaries; ///< Legacy modification summaries
    };

    /// Comparator for approximate comparison of double values
    struct FuzzyDoubleComparator
    {
      double epsilon;
      FuzzyDoubleComparator(double eps = 1e-9) : epsilon(eps) {}
      bool operator()(const double& a, const double& b) const 
      {
        return std::fabs(a - b) >= epsilon && a < b;
      }
    };

    /// Type definitions for delta mass analysis
    using DeltaMassHistogram = std::map<double, double, FuzzyDoubleComparator>;
    using DeltaMassToChargeCount = std::map<double, int, FuzzyDoubleComparator>;

    /// Default constructor
    OpenSearchModificationAnalysis() = default;

    /// Destructor
    ~OpenSearchModificationAnalysis() = default;

    /**
     * @brief Analyze delta mass patterns from peptide identifications
     *
     * The histogram of the delta masses of the target hits, in bins of 0.0005 Da (decoy hits, with target_decoy
     * "decoy", are left out: their delta masses are those of wrong matches; hits without the annotation count as
     * targets). Delta masses within 0.05 Da of zero are left out (unmodified).
     * 
     * @param[in] peptide_ids List of peptide identifications containing delta mass information
     * @param[in] use_smoothing Whether to apply smoothing to the delta mass histogram
     * @param[in] debug Enable debug output
     * @return Pair containing delta mass histogram and charge state counts
     */
    std::pair<DeltaMassHistogram, DeltaMassToChargeCount> 
    analyzeDeltaMassPatterns(const PeptideIdentificationList& peptide_ids, 
                            bool use_smoothing = false, 
                            bool debug = false) const;

    /**
     * @brief Map delta masses to known modifications and annotate peptides
     *
     * A cluster of the histogram is named after the Unimod modification whose mass is nearest to the
     * cluster mass, provided that it is within the mass tolerance (capped at 0.02 Da, see MAX_MOD_MAPPING_TOL_).
     * Where candidates are about equally close, the cluster cannot be told apart and is named after all of them,
     * joined with "//" in order of mass ("A//B"). Candidates are about equally close if their distances to the
     * cluster mass differ by at most 0.0005 Da, the width of a delta mass histogram bin (MOD_MAPPING_AMBIGUITY_TOL_).
     * Modifications of identical mass are joined as well, in order of their Unimod record id: a cluster at -17.0265 Da
     * is "Pyro-glu from Q//Loss of ammonia". Those of custom_mods.xml only name a mass that Unimod does not have:
     * +79.9663 Da is "Phosphorylation", without the "Phosphorylation Decoy".
     * A modification of the same mass further away is not named, even if it is within the tolerance:
     * a cluster at +15.9949 Da is "Oxidation or Hydroxylation", and not "thiocarboxylic acid" (+15.9772 Da).
     *
     * Clusters without such a modification are explained by a modification that was found at a lower mass
     * (the nearest one is used, also for the +1 Da isotope variant, "<name>+1Da"), by the nearest combination of two
     * modifications ("A++B"), or are "Unknown". Each peptide hit is annotated (meta value "PTM") with the
     * found modification that is nearest to its delta mass.
     *
     * @param[in] delta_mass_histogram Histogram of delta masses
     * @param[in] charge_histogram Charge state counts for each delta mass
     * @param[in,out] peptide_ids List of peptide identifications to annotate (modified in-place)
     * @param[in] precursor_mass_tolerance Mass tolerance for mapping
     * @param[in] precursor_mass_tolerance_unit_ppm Whether tolerance is in ppm (true) or Da (false)
     * @param[in] output_file Optional file path for writing modification summary table
     * @return List of modification summaries found
     */
    std::vector<ModificationSummary>
    mapDeltaMassesToModifications(const DeltaMassHistogram& delta_mass_histogram,
                                 const DeltaMassToChargeCount& charge_histogram,
                                 PeptideIdentificationList& peptide_ids,
                                 double precursor_mass_tolerance = 5.0,
                                 bool precursor_mass_tolerance_unit_ppm = true,
                                 const std::string& output_file = "") const;

    /**
     * @brief Complete analysis workflow: analyze patterns and map to modifications
     *
     * @param[in,out] peptide_ids List of peptide identifications (modified in-place)
     * @param[in] precursor_mass_tolerance Mass tolerance for mapping
     * @param[in] precursor_mass_tolerance_unit_ppm Whether tolerance is in ppm (true) or Da (false)
     * @param[in] use_smoothing Whether to apply smoothing to delta mass histogram
     * @param[in] output_file Optional file path for writing modification summary table
     * @return List of modification summaries found
     */
    std::vector<ModificationSummary>
    analyzeModifications(PeptideIdentificationList& peptide_ids,
                        double precursor_mass_tolerance = 5.0,
                        bool precursor_mass_tolerance_unit_ppm = true,
                        bool use_smoothing = false,
                        const std::string& output_file = "") const;

    /**
     * @brief Complete analysis returning structured statistics tables
     *
     * This is the main entry point for fragment index open search modification discovery.
     * It performs a complete analysis workflow and returns structured tables containing:
     * - Delta mass statistics (histogram of mass shifts)
     * - PTM statistics (mapped modifications with residue localization)
     *
     * @param[in,out] peptide_ids List of peptide identifications (modified in-place with PTM annotations)
     * @param[in] precursor_mass_tolerance Mass tolerance for mapping delta masses to known modifications
     * @param[in] precursor_mass_tolerance_unit_ppm Whether tolerance is in ppm (true) or Da (false)
     * @param[in] use_smoothing Whether to apply Gaussian smoothing to delta mass histogram
     * @param[in] output_file Optional file path for writing CSV/TSV output tables
     * @return OpenSearchAnalysisResult containing delta mass and PTM statistics tables
     */
    OpenSearchAnalysisResult
    analyzeModificationsWithStatistics(PeptideIdentificationList& peptide_ids,
                                       double precursor_mass_tolerance = 5.0,
                                       bool precursor_mass_tolerance_unit_ppm = true,
                                       bool use_smoothing = false,
                                       const std::string& output_file = "") const;

    /**
     * @brief Generate delta mass statistics table from histogram data
     *
     * Converts the raw delta mass histogram into a structured statistics table
     * with additional computed metrics like percentages and unique peptide counts.
     * A delta mass is mapped to a known modification in the same way as in
     * mapDeltaMassesToModifications(): to the nearest one within the tolerance, "A//B" if candidates are about equally close.
     *
     * The counts are of the target hits of @p peptide_ids (as the histogram's; the decoy hits are only counted, in
     * DeltaMassStatistics::decoy_psms). The unique peptides of an entry are the distinct sequences of the hits whose
     * delta mass falls into its histogram bin, i.e. of the hits counted in its count.
     *
     * @param[in] histogram Delta mass histogram from analyzeDeltaMassPatterns()
     * @param[in] charge_histogram Charge state counts per delta mass
     * @param[in] peptide_ids Peptide identifications for computing the counts and unique peptide counts
     * @param[in] precursor_mass_tolerance Mass tolerance for mapping to known modifications (capped at 0.02 Da)
     * @param[in] precursor_mass_tolerance_unit_ppm Whether tolerance is in ppm
     * @return DeltaMassStatistics table with all entries and summary statistics
     */
    DeltaMassStatistics
    generateDeltaMassStatistics(const DeltaMassHistogram& histogram,
                                const DeltaMassToChargeCount& charge_histogram,
                                const PeptideIdentificationList& peptide_ids,
                                double precursor_mass_tolerance = 5.0,
                                bool precursor_mass_tolerance_unit_ppm = true) const;

    /**
     * @brief Generate PTM statistics table with residue localization
     *
     * Analyzes peptide identifications to generate a table of mapped PTMs
     * including residue-specific localization analysis.
     *
     * @param[in] peptide_ids Peptide identifications with PTM annotations
     * @param[in] precursor_mass_tolerance Mass tolerance for mapping
     * @param[in] precursor_mass_tolerance_unit_ppm Whether tolerance is in ppm
     * @return PTMStatistics table with all mapped modifications
     */
    PTMStatistics
    generatePTMStatistics(const PeptideIdentificationList& peptide_ids,
                          double precursor_mass_tolerance = 5.0,
                          bool precursor_mass_tolerance_unit_ppm = true) const;

    /**
     * @brief Analyze which amino acid residues are associated with a delta mass
     *
     * For each delta mass, examines the peptide sequences to determine which
     * amino acids are most frequently present, helping to localize modifications.
     *
     * @param[in] peptide_ids Peptide identifications with DeltaMass meta values
     * @param[in] delta_mass Target delta mass to analyze
     * @param[in] tolerance Mass tolerance for matching
     * @return Map from amino acid character to occurrence count
     */
    std::map<char, int>
    analyzeResidueFrequency(const PeptideIdentificationList& peptide_ids,
                            double delta_mass,
                            double tolerance = 0.01) const;

    /**
     * @brief Write delta mass statistics to a TSV file
     *
     * @param[in] stats Delta mass statistics to write
     * @param[in] output_file Output file path
     */
    void writeDeltaMassStatistics(const DeltaMassStatistics& stats,
                                  const std::string& output_file) const;

    /**
     * @brief Write PTM statistics to a TSV file
     *
     * @param[in] stats PTM statistics to write
     * @param[in] output_file Output file path
     */
    void writePTMStatistics(const PTMStatistics& stats,
                            const std::string& output_file) const;

    /// Delta masses within this threshold of zero are considered unmodified.
    static constexpr double DELTA_MASS_ZERO_THRESHOLD_ = 0.05; // Da

    /// Whether a PSM of delta mass @p delta_mass counts as unmodified: within DELTA_MASS_ZERO_THRESHOLD_ of zero
    static bool isUnmodified(double delta_mass)
    {
      return std::abs(delta_mass) <= DELTA_MASS_ZERO_THRESHOLD_;
    }

  private:

    /// Maximum tolerance (Da) for matching delta masses to known modification masses.
    /// Prevents overly broad matching when the precursor tolerance is large (e.g. open search).
    static constexpr double MAX_MOD_MAPPING_TOL_ = 0.02; // Da

    /// Candidate modifications whose distances to a delta mass differ by at most this are not told apart and are reported
    /// together ("A//B"). It is the width of a delta mass histogram bin (see analyzeDeltaMassPatterns()), the resolution
    /// to which a cluster mass is known.
    static constexpr double MOD_MAPPING_AMBIGUITY_TOL_ = 0.0005; // Da

    /// The width of a bin of the delta mass histogram (analyzeDeltaMassPatterns())
    static constexpr double DELTA_MASS_BIN_WIDTH_ = 0.0005; // Da

    /// The index of the bin of the delta mass histogram of @p delta_mass (its mass: index * DELTA_MASS_BIN_WIDTH_)
    static Int64 deltaMassBin_(double delta_mass)
    {
      return static_cast<Int64>(std::llround(delta_mass / DELTA_MASS_BIN_WIDTH_));
    }

    /// Gaussian function for smoothing
    static double gaussian_(double x, double sigma);

    /// Smooth delta mass histogram using Gaussian kernel density estimation
    static DeltaMassHistogram smoothDeltaMassHistogram_(const DeltaMassHistogram& histogram,
                                                       double sigma = 0.001);

    /// Find peaks in delta mass histogram based on count threshold and signal-to-noise ratio
    static DeltaMassHistogram findPeaksInHistogram_(const DeltaMassHistogram& histogram,
                                                   double count_threshold = 0.0,
                                                   double snr = 2.0);

    /// Write modification summary table to file
    void writeModificationSummary_(const std::vector<ModificationSummary>& modifications,
                                  const std::string& output_file) const;

    /// Build lookup table mapping mass differences to known modifications (see mapDeltaMassesToModifications() for
    /// the names of modifications of identical mass)
    std::map<double, std::string, FuzzyDoubleComparator>
    buildModificationMassLookup_() const;

    /// Get target residues for a modification name
    std::string getTargetResidues_(const std::string& mod_name) const;

    /// Count unique peptide sequences matching a delta mass
    int countUniquePeptides_(const PeptideIdentificationList& peptide_ids,
                            double delta_mass,
                            double tolerance) const;
  };

} // namespace OpenMS
