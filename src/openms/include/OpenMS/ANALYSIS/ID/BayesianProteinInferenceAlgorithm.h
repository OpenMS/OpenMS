// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/ML/GRIDSEARCH/GridSearch.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <vector>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>

namespace OpenMS
{
  class ConsensusMap;
  namespace Internal
  {
    class IDBoostGraph;
  }
  class PeptideIdentification;
  class ProteinIdentification;

  /**
   * @brief Performs a Bayesian protein inference on Protein/Peptide identifications or ConsensusMap (experimental).
   * - Filters for best n PSMs per spectrum.
   * - Calculates and filters for best peptide per spectrum.
   * - Builds a k-partite graph from the structures.
   * - Finds and splits into connected components by DFS
   * - Extends the graph by adding layers from indist. protein groups, peptides with the same parents and optionally
   *   some additional layers (peptide sequence, charge, replicate -> extended model = experimental)
   * - Builds a factor graph representation of a Bayesian network using the Evergreen library
   *   See model param section. It is based on the Fido noisy-OR model with an option for
   *   regularizing the number of proteins per peptide.
   * - Performs loopy belief propagation on the graph and queries protein, protein group and/or peptide posteriors
   *   See loopy_belief_propagation param section.
   * - Learns best parameters via grid search if the parameters were not given in the param section.
   * - Writes posteriors to peptides and/or proteins and adds indistinguishable protein groups to the underlying
   *   data structures.
   * - Can make use of OpenMP to parallelize over connected components.
   */
  class OPENMS_DLLAPI BayesianProteinInferenceAlgorithm :
      public DefaultParamHandler,
      public ProgressLogger
  {
  public:
    /// Constructor @todo is there a better way to pass the debug level from TOPPBase?
    explicit BayesianProteinInferenceAlgorithm(unsigned int debug_lvl = 0);

    /// Destructor
    ~BayesianProteinInferenceAlgorithm() override = default;

    void updateMembers_() override;

    /// A function object to pass into the IDBoostGraph class to perform algorithms on
    /// connected components
    class GraphInferenceFunctor;

    /// A function object to pass into the IDBoostGraph class to perform algorithms on
    /// connected components. This can make use of additional layers. @todo use static type checking
    /// by using two different Graph types
    class ExtendedGraphInferenceFunctor;

    /// A function object to pass into the GridSearch class
    struct GridSearchEvaluator;


    /**
     * @brief Perform inference. Filter, build graph, run the private inferPosteriorProbabilities_ function.
     *  Writes its results into protein and (optionally also) peptide hits (as new score).
     *  Optionally adds indistinguishable protein groups with separate scores, too.
     *  Output scores are always posterior probabilities. Input can be posterior or error probabilities.
     *  See Param object defaults_ within the BayesianProteinInferenceAlgorithm for more settings.
     *  Currently only takes first proteinID run and all peptides (irrespective of getIdentifier()).
     * @param[in,out] proteinIDs Input/output proteins
     * @param[in,out] peptideIDs Input/output peptides
     * @param[in] greedy_group_resolution Do greedy group resolution? Remove all but best association for "razor" peptides.
     * @param[in] exp_des Experimental design can be used to create an extended graph with replicate information. (experimental)
     *
     * @todo loop over all runs
     *
     */
    void inferPosteriorProbabilities(
        std::vector<ProteinIdentification>& proteinIDs,
        PeptideIdentificationList& peptideIDs,
        bool greedy_group_resolution,
        std::optional<const ExperimentalDesign> exp_des = std::optional<const ExperimentalDesign>());

    /**
     * @brief Perform inference. Filter, build graph, run the private inferPosteriorProbabilities_ function.
     *  Writes its results into protein and (optionally also) peptide hits (as new score).
     *  Optionally adds indistinguishable protein groups with separate scores, too.
     *  Output scores are always posterior probabilities. Input can be posterior or error probabilities.
     *  See Param object defaults_ within the BayesianProteinInferenceAlgorithm for more settings.
     *  Requires the identifications of @p cmap in one protein run: one run, or the runs that an inference result pools.
     *  For study-wide inference across multiple runs/files, merge runs first (ConsensusMapMergerAlgorithm::mergeAllIDRuns).
     *
     *  Works on identification data. The proteins of the protein run (of the inference
     *  result that pools the runs, else the database sequences of the run) are inferred, and the result (an inference
     *  result whose inputs are the runs) replaces that inference result. PSM scores become posterior probabilities of
     *  the matches, filtered by the cutoff, and updated by inference (parameter update_PSM_probabilities); group
     *  resolution removes proteins from the sequence evidence of the matches.
     * @param[in,out] cmap Features with input/output identifications
     * @param[in] greedy_group_resolution Do greedy group resolution? Remove all but best association for "razor" peptides.
     * @param[in] exp_des Experimental design can be used to create an extended graph with replicate information. (experimental)
     * @throw Exception::MissingInformation if the identifications are not in one protein run, or have no (error) probabilities
     */
    void inferPosteriorProbabilities(
        ConsensusMap& cmap,
        bool greedy_group_resolution,
        std::optional<const ExperimentalDesign> exp_des = std::optional<const ExperimentalDesign>());

    /// Theoretical peptides of a protein (with I replaced by L) and their detectabilities
    using TheoreticalPeptides = std::vector<std::pair<std::string, double>>;

    /**
     * @brief Sets the theoretical peptides of proteins (by accession) for modelling unobserved peptides.
     *
     * A theoretical peptide of a protein that is not part (I/L-insensitive substring) of the sequence of one of the
     * protein's PSMs used in the inference is unobserved. The absence of a peptide with detectability d, given its
     * present parent proteins, has the probability (1 - beta) * (1 - alpha * d)^(nr. of present parents) in the
     * noisy-OR model (alpha: pep_emission, beta: pep_spurious_emission), which factorizes over the parents: each
     * unobserved peptide multiplies a protein's weight of being present by (1 - alpha * d).
     * Observed peptides (PSMs) whose sequence is a theoretical peptide get the emission probability alpha * d, too
     * (with the largest d of the proteins of a shared peptide); others keep alpha.
     * Proteins without an entry get no such term, so give all proteins (including decoys) theoretical peptides.
     * An empty map (the default) turns the model off.
     */
    void setTheoreticalPeptides(std::unordered_map<std::string, TheoreticalPeptides> peptides_by_accession);

    /**
     * @brief Computes the theoretical peptides of @p proteins for setTheoreticalPeptides().
     *
     * Digests each protein with @p enzyme without missed cleavages (then replaces I by L), keeping peptides with a length
     * in [@p min_length, @p max_length]. Their detectability is @p detectability, or it is learned from
     * @p reference_runs (the observed peptide sequences of other runs or samples): with the number m of reference runs
     * in which another theoretical peptide of the protein was observed (a peptide unique to it among
     * @p accessions_and_sequences, if it has another one) and the number n of those in which the peptide was observed,
     * too, e = (n + @p pseudo_count * f) / (m + @p pseudo_count) estimates the probability that the
     * peptide is observed when its protein is present, shrunk towards the pooled fraction f = sum(n) / sum(m). As the
     * model multiplies detectabilities with pep_emission, they are relative: d = min(1, e * @p detectability / f), so
     * that @p detectability is their typical value. A peptide is observed if it is a cleavage product (by @p enzyme)
     * of an observed sequence.
     */
    static std::unordered_map<std::string, TheoreticalPeptides> computeTheoreticalPeptides(
        const std::vector<std::pair<std::string, std::string>>& accessions_and_sequences,
        const std::string& enzyme,
        Size min_length,
        Size max_length,
        double detectability,
        const std::vector<std::vector<std::string>>& reference_runs = {},
        double pseudo_count = 3.0);

    /// Meta value of a PeptideIdentification (of an identification of the identification data, for a ConsensusMap) with
    /// the MS1 (precursor) intensity of its spectrum, read by the intensity calibration (see setIntensityCalibration())
    inline static const std::string PRECURSOR_INTENSITY = "precursor_intensity";

    /**
     * @brief Scales the detectabilities of each protein by its abundance, estimated from the MS1 intensities of its PSMs.
     *
     * A protein at low abundance shows few of its peptides, so the detectabilities of setTheoreticalPeptides() (one
     * value per peptide, whatever the abundance) penalize it too much for its unobserved peptides; an abundant one too
     * little. This learns from @p reference_runs how the fraction of observed theoretical peptides of a present protein
     * depends on the log10 of the highest precursor intensity A among its other observed peptides:
     * in each run, a protein of the theoretical peptides (which must be set first) is present if at least two of its
     * unique theoretical peptides are observed (as cleavage products, by @p enzyme, of a PSM's sequence); each of its
     * theoretical peptides then gives a pair (A of the other observed ones, observed or not). The pairs are split
     * into (at most) @p nr_bins bins of about equal size by A, never splitting pairs with the same A (they all go
     * to the bin of the first of them, so bins can stay empty); the observed fraction per bin, made non-decreasing in A by isotonic
     * regression (weighted by bin size), gives f(A) (linearly interpolated between the bins' mean A, constant beyond
     * them), with the pooled fraction f.
     *
     * In the inference, A of a protein is the highest log10 intensity (meta value PRECURSOR_INTENSITY of the
     * PeptideIdentification, or of the identification for a ConsensusMap, if positive) of its PSMs with a posterior
     * probability of at least 0.5. A protein without
     * one gets the 10% quantile of the A of the calibration. Its detectabilities d become min(1, d * f(A) / f).
     *
     * @param[in] reference_runs Per reference run, its PSMs: peptide sequence and precursor intensity (0 if unknown)
     * @param[in] enzyme Enzyme of the theoretical peptides
     * @param[in] nr_bins Maximal number of bins of the calibration
     * @throws Exception::MissingInformation if @p reference_runs is not empty but no theoretical peptides are set
     * An empty @p reference_runs, or one without a present protein, turns the scaling off.
     */
    void setIntensityCalibration(const std::vector<std::vector<std::pair<std::string, double>>>& reference_runs,
                                 const std::string& enzyme,
                                 Size nr_bins = 10);

  private:

    /// inferPosteriorProbabilities() of a map with its identifications as identification data
    void inferPosteriorProbabilitiesNative_(
        ConsensusMap& cmap,
        bool greedy_group_resolution,
        const std::optional<const ExperimentalDesign>& exp_des);

    /// after a graph was built, use this method to perform inference and write results to the structures
    /// with which the graph was built
    void inferPosteriorProbabilities_(Internal::IDBoostGraph& ibg);

    /// see setTheoreticalPeptides()
    std::unordered_map<std::string, TheoreticalPeptides> theoretical_peptides_;

    /// see setIntensityCalibration(): f(A) at increasing A (empty: no scaling), the pooled fraction f, and the A of
    /// proteins without intensity
    std::vector<std::pair<double, double>> intensity_curve_;
    double intensity_pooled_fraction_ = 0.0;
    double intensity_low_ = 0.0;

    /// per protein accession, its A in the current inference (see setIntensityCalibration())
    std::unordered_map<std::string, double> protein_log_intensity_;

    /// Sets protein_log_intensity_ from the PSMs if an intensity calibration is set; @p for_each_peptide_id as for
    /// estimatePepPrior_ (after the scores were converted to posterior probabilities)
    template <typename ForEachPeptideID>
    void collectProteinIntensities_(ForEachPeptideID&& for_each_peptide_id);

    /// The detectability scale f(A) / f of a protein with @p log_intensity (see setIntensityCalibration())
    double intensityScale_(double log_intensity) const;

    /// read Param object and set the grid
    GridSearch<double,double,double> initGridSearchFromParams_(
        std::vector<double>& alpha_search,
        std::vector<double>& beta_search,
        std::vector<double>& gamma_search
        );

    /// Sets model_parameters:pep_prior from the input PSMs if model_parameters:pep_prior_from_data is set.
    /// @p for_each_peptide_id calls its argument (a generic functor) on every input ID: a const PeptideIdentification&, or
    /// for a ConsensusMap an identification of its identification data with the primary score of its run (each once).
    template <typename ForEachPeptideID>
    void estimatePepPrior_(ForEachPeptideID&& for_each_peptide_id);

    /// set score type and settings for every ProteinID run processed
    void setScoreTypeAndSettings_(ProteinIdentification& proteinIDs);

    /// reset all protein scores to 0.0, save old ones as Prior MetaValue if requested
    // TODO double-check if -1 is maybe the better option
    //  to distinguish between "untouched/unused/unreferenced" (e.g. if somehow
    //  not removed/filtered) and an inferred probability of 0.0. But it might give
    //  problems in FDR algorithms if not ignored/removed correctly
    void resetProteinScores_(ProteinIdentification& protein_id, bool keep_old_as_prior);

    /// function initialized based on the algorithm parameters that is used to filter PeptideHits
    /// @todo extend to allow filtering only for the current run
    std::function<void(PeptideIdentification&)> checkConvertAndFilterPepHits_;

    unsigned int debug_lvl_;


  };
}
