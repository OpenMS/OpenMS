// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/BayesianProteinInferenceAlgorithm.h>

#include <OpenMS/ANALYSIS/ID/MessagePasserFactory.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/ANALYSIS/ID/IDScoreGetterSetter.h>
#include <OpenMS/ANALYSIS/ID/IDBoostGraph.h>
#include <OpenMS/ANALYSIS/ID/IDScoreSwitcherAlgorithm.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/VersionInfo.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

using namespace std;
using namespace OpenMS::Internal;

namespace OpenMS
{
  namespace
  {
    /// The p used for marginalization: 1 = sum product, inf (any value <= 0) = max product
    double pNormFromParam(const Param& param)
    {
      double pnorm = param.getValue("loopy_belief_propagation:p_norm_inference");
      return pnorm <= 0 ? std::numeric_limits<double>::infinity() : pnorm;
    }

    /// Limits the PSM probabilities that enter the network as evidence to
    /// [min_psms_extreme_probability, max_psms_extreme_probability].
    /// Applied to the evidence factors only, so the stored PSM scores (and thus any
    /// selection of best PSMs based on them) are not affected.
    struct EvidenceProbabilityClamp
    {
      explicit EvidenceProbabilityClamp(const Param& param)
      {
        min_ = param.getValue("min_psms_extreme_probability");
        max_ = param.getValue("max_psms_extreme_probability");
        active_ = min_ > 0.0 || max_ < 1.0;
      }

      double operator()(double probability) const
      {
        return active_ ? std::clamp(probability, min_, max_) : probability;
      }

    private:
      double min_;
      double max_;
      bool active_;
    };

    MessagePasserFactory<IDBoostGraph::vertex_t> createFactoryFromParam(const Param& param)
    {
      return MessagePasserFactory<IDBoostGraph::vertex_t>(param.getValue("model_parameters:pep_emission"),
                                                          param.getValue("model_parameters:pep_spurious_emission"),
                                                          param.getValue("model_parameters:prot_prior"),
                                                          pNormFromParam(param),
                                                          param.getValue("model_parameters:pep_prior"));
    }
  }

  namespace
  {
    /// Sum of the log marginal likelihoods (evidence) of the connected components solved by enumeration
    struct LogEvidence
    {
      double sum = 0.0;
      Size components = 0; ///< components that contributed to sum
      Size skipped = 0; ///< components that could not be enumerated
      Size decoys = 0; ///< components of only decoy proteins (left out)
      /// the distinct unobserved theoretical peptides of the proteins of the components in sum: each is absent with
      /// the factor (1 - beta) once, however many components have proteins it belongs to
      std::unordered_set<std::string> unobserved;
    };

    /// The detectabilities of the theoretical peptides of the proteins in the graph (see setTheoreticalPeptides())
    struct DetectabilityModel
    {
      /// per protein, its unobserved theoretical peptides
      std::unordered_map<const ProteinHit*, BayesianProteinInferenceAlgorithm::TheoreticalPeptides> unobserved;
      /// by (normalized) sequence, the detectability of the theoretical peptides (for observed ones; the largest over
      /// the proteins of a shared peptide)
      std::unordered_map<std::string, double> by_sequence;
      /// detectabilities of the theoretical peptides of the target proteins outside the graph (without PSMs): for the
      /// marginal likelihood, all their peptides are unobserved
      std::vector<std::vector<double>> outside;
      /// number of distinct theoretical peptides of those that are not theoretical peptides of proteins in the graph
      Size nr_outside_peptides = 0;
    };

    /// Sequence without modifications, with I replaced by L
    std::string normalizedSequence(const std::string& sequence)
    {
      std::string result = sequence;
      std::replace(result.begin(), result.end(), 'I', 'L');
      return result;
    }

    /// Whether @p score_type is a posterior error probability (true) or a posterior probability (false); none if neither
    std::optional<bool> isPosteriorErrorProbability(std::string score_type)
    {
      StringUtils::toLower(score_type);
      if (score_type == "pep" || score_type == "posterior error probability" || score_type == "ms:1001493") return true;
      if (score_type == "posterior probability") return false;
      return std::nullopt;
    }

    /// An identification of the identification data of a map with the primary score of its run (nullptr if the run has
    /// none): what estimatePepPrior_() and collectProteinIntensities_() read instead of a peptide identification
    struct ScoredIdentification
    {
      const IdentificationData::Identification& query;
      const IdentificationData::ScoreView* score;
    };

    /// Calls @p add with a ScoredIdentification for every identification of @p data, once each (whether features link
    /// it or not), as the steps on peptide identifications read every peptide identification of a map
    template <typename Add>
    void forEachIdentification(const IdentificationData& data, Add&& add)
    {
      for (const auto& run : data.getRuns())
      {
        std::optional<IdentificationData::ScoreView> score;
        if (run.getPrimaryScore()) score = run.bindScore(*run.getPrimaryScore());
        for (const auto& source : run.getSources())
        {
          for (const auto& query : source.identifications) add(ScoredIdentification {query, score ? &*score : nullptr});
        }
      }
    }

    /// The meta values of the spectrum of an identification (e.g. its precursor intensity)
    const MetaInfoInterface& spectrumOf(const PeptideIdentification& pep_id)
    {
      return pep_id;
    }
    const MetaInfoInterface& spectrumOf(const ScoredIdentification& id)
    {
      return id.query;
    }

    /// Calls @p f(score, protein accessions) for every PSM of an identification
    template <typename F>
    void forEachPSM(const PeptideIdentification& pep_id, F&& f)
    {
      for (const auto& hit : pep_id.getHits()) f(hit.getScore(), hit.extractProteinAccessionsSet());
    }
    template <typename F>
    void forEachPSM(const ScoredIdentification& id, F&& f)
    {
      if (id.score == nullptr) return;
      for (const auto& match : id.query.getMatches())
      {
        const auto value = (*id.score)(match);
        if (value) f(*value, match.extractProteinAccessionsSet());
      }
    }

    /// Mean probability of the best PSM per spectrum over the spectra whose best PSM is a target (for
    /// model_parameters:pep_prior_from_data). Spectra with other score types than (error) probabilities are skipped:
    /// the inference rejects them anyway.
    struct BestTargetProbabilities
    {
      double sum = 0.0;
      Size nr_psms = 0;

      void add(const PeptideIdentification& pep_id)
      {
        const auto& hits = pep_id.getHits();
        if (hits.empty()) return;
        const std::optional<bool> is_pep = isPosteriorErrorProbability(pep_id.getScoreType());
        if (!is_pep) return;
        const auto best = std::max_element(hits.begin(), hits.end(), [is_pep](const PeptideHit& a, const PeptideHit& b)
          { return *is_pep ? a.getScore() > b.getScore() : a.getScore() < b.getScore(); });
        addBest_(*is_pep, best->getScore(), best->getMetaValue("target_decoy", "target").toString() == "decoy");
      }

      void add(const ScoredIdentification& id)
      {
        if (id.score == nullptr) return;
        const std::optional<bool> is_pep = isPosteriorErrorProbability(id.score->getDefinition().name);
        if (!is_pep) return;
        // the best match: of equal ones the first, as for peptide hits (matches without a score are skipped)
        const IdentificationData::Match* best = nullptr;
        double best_score = 0.0;
        for (const auto& match : id.query.getMatches())
        {
          const auto value = (*id.score)(match);
          if (!value) continue;
          if (best == nullptr || (*is_pep ? *value < best_score : *value > best_score))
          {
            best = &match;
            best_score = *value;
          }
        }
        if (best == nullptr) return;
        addBest_(*is_pep, best_score, best->target_decoy == IdentificationData::TargetDecoy::DECOY);
      }

    private:
      void addBest_(bool is_pep, double score, bool decoy)
      {
        if (decoy) return;
        sum += is_pep ? 1.0 - score : score;
        ++nr_psms;
      }
    };
  }

  /// A functor that specifies what to do on a connected component.
  /// All settings are read from the Param once on construction; operator() only reads them,
  /// so a single instance can be shared by all OpenMP threads.
  class BayesianProteinInferenceAlgorithm::GraphInferenceFunctor
  {
  public:
    const Param& param_;
    unsigned int debug_lvl_;

    /// If @p log_evidence is given, only the components that can be enumerated are solved (see inferExactly_), and
    /// their log marginal likelihoods are added to it; the others are skipped and counted.
    /// With @p unobserved, every unobserved peptide of a protein multiplies its weight of being present by
    /// (1 - pep_emission * detectability), see setTheoreticalPeptides().
    explicit GraphInferenceFunctor(const Param& param, unsigned int debug_lvl, LogEvidence* log_evidence = nullptr,
                                   const DetectabilityModel* unobserved = nullptr):
        param_(param),
        debug_lvl_(debug_lvl),
        log_evidence_(log_evidence),
        unobserved_(unobserved),
        mpf_(createFactoryFromParam(param)),
        clamp_(param),
        update_PSM_probabilities_(param.getValue("update_PSM_probabilities").toBool()),
        annotate_group_posterior_(param.getValue("annotate_group_probabilities").toBool()),
        user_defined_priors_(param.getValue("user_defined_priors").toBool()),
        prior_per_group_(param.getValue("model_parameters:prot_prior_per_group").toBool()),
        regularize_(param.getValue("model_parameters:regularize").toBool()),
        prior_(param.getValue("model_parameters:prot_prior")),
        alpha_(param.getValue("model_parameters:pep_emission")),
        exact_max_proteins_(static_cast<int>(param.getValue("exact_inference:max_proteins"))),
        undamped_trees_(param.getValue("exact_inference:undamped_trees").toBool())
    {
      max_messages_ = param.getValue("loopy_belief_propagation:max_nr_iterations");
      dampening_lambda_ = param.getValue("loopy_belief_propagation:dampening_lambda");
      convergence_threshold_ = param.getValue("loopy_belief_propagation:convergence_threshold");
      scheduler_type_ = param.getValue("loopy_belief_propagation:scheduling_type").toString();
    }

    unsigned long operator() (IDBoostGraph::Graph& fg, unsigned int idx) const {
      // this skips CCs with just peps or prots. We only add edges between different types.
      // and if there were no edges, it would not be a CC.
      if (boost::num_vertices(fg) >= 2)
      {
        unsigned long nrEdges = boost::num_edges(fg);

        double log_z = 0.0;
        // the marginal likelihood is computed on target proteins only: decoys are never present
        const bool only_decoys = log_evidence_ != nullptr && onlyDecoys_(fg);
        const bool enumerated = !only_decoys && inferExactly_(fg, log_z);
        if (log_evidence_ != nullptr)
        {
          #pragma omp critical (BPIA_log_evidence)
          {
            if (only_decoys)
            {
              ++log_evidence_->decoys;
            }
            else if (enumerated)
            {
              log_evidence_->sum += log_z;
              ++log_evidence_->components;
              addUnobserved_(fg, log_evidence_->unobserved);
            }
            else
            {
              ++log_evidence_->skipped;
            }
          }
          return 0;
        }
        if (enumerated)
        {
          return 0;
        }
        // Belief propagation is exact on trees (the factor graph of a tree-shaped component is a tree, too):
        // there, dampening only slows down convergence and leaves a small bias.
        const bool is_tree = nrEdges + 1 == boost::num_vertices(fg);
        const double dampening_lambda = (undamped_trees_ && is_tree) ? 0.0 : dampening_lambda_;

        // avoid critical sections if not needed
        if (debug_lvl_ > 1)
        {
          // we do not need information about file and line so use LOG_INFO instead
          OPENMS_LOG_INFO << "Running cc " << StringUtils::toStr(idx) << "...\n";
          OPENMS_LOG_INFO << "CC " << StringUtils::toStr(idx) << " has " << StringUtils::toStr(nrEdges) << " edges.\n";
        }

        bool graph_mp_ownership_acquired = false;
        evergreen::BetheInferenceGraphBuilder<IDBoostGraph::vertex_t> bigb;

        IDBoostGraph::Graph::vertex_iterator ui, ui_end;
        boost::tie(ui,ui_end) = boost::vertices(fg);

        // Store the IDs of the nodes for which you want the posteriors in the end
        vector<vector<IDBoostGraph::vertex_t>> posteriorVars;

        // direct neighbors are proteins on the "left" side and peptides on the "right" side
        // TODO Can be sped up using directed graph. Needs some restructuring in IDBoostGraph class first tho.
        vector<IDBoostGraph::vertex_t> in{};

        //TODO the try section could in theory be slimmed down a little bit. Start at first use of insertDependency maybe.
        // check performance impact.
        try
        {
          for (; ui != ui_end; ++ui)
          {
            IDBoostGraph::Graph::adjacency_iterator nbIt, nbIt_end;
            boost::tie(nbIt, nbIt_end) = boost::adjacent_vertices(*ui, fg);

            in.clear();
            for (; nbIt != nbIt_end; ++nbIt)
            {
              if (fg[*nbIt].which() < fg[*ui].which())
              {
                in.push_back(*nbIt);
              }
            }

            //TODO introduce an enum for the types to make it more clear.
            //Or use the static_visitor pattern: You have to pass the vertex with its neighbors as a second arg though.

            if (fg[*ui].which() == 6) // pep hit = psm
            {
              const IDBoostGraph::PSM* psm = boost::get<IDBoostGraph::PSM*>(fg[*ui]);
              const size_t nr_parents = psm->accessions.size();
              const double detectability = psmDetectability_(psm);
              bigb.insert_dependency(regularize_ ?
                                     mpf_.createRegularizingSumEvidenceFactor(nr_parents, in[0], *ui, detectability) :
                                     mpf_.createSumEvidenceFactor(nr_parents, in[0], *ui, detectability));
              bigb.insert_dependency(mpf_.createPeptideEvidenceFactor(*ui, clamp_(psm->score)));
              if (update_PSM_probabilities_)
              {
                posteriorVars.push_back({*ui});
              }
            }
            else if (fg[*ui].which() == 2 || fg[*ui].which() == 1) // pep group or prot group
            {
              bigb.insert_dependency(mpf_.createPeptideProbabilisticAdderFactor(in, *ui));
              if (fg[*ui].which() == 1 && annotate_group_posterior_)
              {
                posteriorVars.push_back({*ui});
              }
            }
            else if (fg[*ui].which() == 0) // prot
            {
              const ProteinHit* protein = boost::get<ProteinHit*>(fg[*ui]);
              bigb.insert_dependency(mpf_.createProteinFactor(*ui, proteinPrior_(fg, *ui), missingWeight_(protein)));
              posteriorVars.push_back({*ui});
            }
          }

          // create factor graph for Bayesian network
          evergreen::InferenceGraph <IDBoostGraph::vertex_t> ig = bigb.to_graph();
          graph_mp_ownership_acquired = true;

          std::unique_ptr<evergreen::Scheduler<IDBoostGraph::vertex_t>> scheduler;
          if (scheduler_type_ == "subtree")
          {
            scheduler = std::make_unique<evergreen::RandomSubtreeScheduler<IDBoostGraph::vertex_t>>(
                dampening_lambda, convergence_threshold_, max_messages_);
          }
          else if (scheduler_type_ == "fifo")
          {
            scheduler = std::make_unique<evergreen::FIFOScheduler<IDBoostGraph::vertex_t>>(
                dampening_lambda, convergence_threshold_, max_messages_);
          }
          else // "priority" (default)
          {
            scheduler = std::make_unique<evergreen::PriorityScheduler<IDBoostGraph::vertex_t>>(
                dampening_lambda, convergence_threshold_, max_messages_);
          }
          scheduler->add_ab_initio_edges(ig);

          evergreen::BeliefPropagationInferenceEngine<IDBoostGraph::vertex_t> bpie(*scheduler, ig);

          vector<evergreen::LabeledPMF<IDBoostGraph::vertex_t>> posteriorFactors;
          unsigned long nrEdgesSq = nrEdges*nrEdges;
          if (max_messages_ < nrEdgesSq * 3ul)
          {
            posteriorFactors = bpie.estimate_posteriors_in_steps(posteriorVars,
            {
                std::make_tuple(max_messages_, dampening_lambda, convergence_threshold_)});
          }
          else
          {
            posteriorFactors = bpie.estimate_posteriors_in_steps(posteriorVars,
            {
                std::make_tuple(std::max<unsigned long>(10000ul, nrEdgesSq*2ul), dampening_lambda, convergence_threshold_),
                std::make_tuple(nrEdgesSq, std::min(0.49,dampening_lambda*10), std::min(0.01,convergence_threshold_*10)),
                std::make_tuple(nrEdgesSq/2ul, std::min(0.49,dampening_lambda*100), std::min(0.01,convergence_threshold_*100))
            });
          }

          // TODO move the writing of statistics from IDBoostGraph here and write more stats
          //  like nr messages and failure/success
          unsigned long nrMessagesNeeded = bpie.getNrMessagesPassed();

          for (auto const &posteriorFactor : posteriorFactors)
          {
            double posterior = 1.0;
            IDBoostGraph::SetPosteriorVisitor pv;
            IDBoostGraph::vertex_t nodeId = posteriorFactor.ordered_variables()[0];
            const evergreen::PMF &pmf = posteriorFactor.pmf();
            // If Index 0 is in the range of this result PMFFactor its probability is non-zero
            // and the prob of presence is 1-P(p=0). Important in multi-value factors like protein groups.
            if (0 >= pmf.first_support()[0] && 0 <= pmf.last_support()[0])
            {
              posterior = 1. - pmf.table()[0ul];
            }
            auto bound_visitor = std::bind(pv, std::placeholders::_1, posterior);
            boost::apply_visitor(bound_visitor, fg[nodeId]);
          }

          // avoid critical sections if not needed
          if (debug_lvl_ > 1)
          {
            // we do not need information about file and line so use LOG_INFO instead
            OPENMS_LOG_INFO << "Finished cc " << StringUtils::toStr(idx) << "after " << StringUtils::toStr(nrMessagesNeeded) << " messages\n";
          }

          //TODO we could write out/save the posteriors here,
          // so we can easily read them later for the best params of the grid search
          return nrMessagesNeeded;
        }
        catch (const std::runtime_error& /*e*/)
        {
          //TODO print failing component and implement the following options
          // 1) Leave posteriors (e.g. if Percolator was ran before. Make sure they are PPs not PEPs)
          // 2) set posteriors to priors (implicitly done right now)
          // 3) try another type of inference on that connected component. Different scheduler,
          //    different extreme probabilities or maybe best: trivial aggregation-based inference.
          // 4) Cancelling this and all other threads/ the loop and call this set of parameters invalid

          //For now we just warn and continue with the rest of the iterations. Might still be a valid run.

          // Graph builder needs to build otherwise it leaks memory.
          if (!graph_mp_ownership_acquired) bigb.to_graph();

          if (debug_lvl_ > 2)
          {
            std::ofstream ofs;
            ofs.open (std::string("failed_cc_a") +
                param_.getValue("model_parameters:pep_emission").toString() + "_b" +
                param_.getValue("model_parameters:pep_spurious_emission").toString() + "_g" +
                param_.getValue("model_parameters:prot_prior").toString() + "_c" +
                param_.getValue("model_parameters:pep_prior").toString() + "_p" + StringUtils::toStr(pNormFromParam(param_)) + "_"
                + StringUtils::toStr(idx) + ".dot"
                , std::ofstream::out);
            IDBoostGraph::printGraph(ofs, fg);
            //TODO print graph with peptide probabilities to see which evidences cause problems with which params
          }
          OPENMS_LOG_WARN << "Warning: Loopy belief propagation encountered a problem in a connected component. Skipping"
                      " inference there.\n";
          return 0;
        }
      }
      else
      {
        OPENMS_LOG_WARN << "Skipped cc with only one type (proteins or peptides)\n";
        return 0;
      }
    }

  private:
    /// The prior of the protein at vertex @p v (the "Prior" meta value with user_defined_priors, else prot_prior).
    /// With prot_prior_per_group, that is the prior of its indistinguishable group, shared by the n members as
    /// 1 - (1 - prior)^(1/n) each: then at least one member is present with the prior probability, whatever n.
    double proteinPrior_(const IDBoostGraph::Graph& fg, IDBoostGraph::vertex_t v) const
    {
      const ProteinHit* protein = boost::get<ProteinHit*>(fg[v]);
      const double prior = user_defined_priors_ ? static_cast<double>(protein->getMetaValue("Prior")) : prior_;
      if (!prior_per_group_ || prior <= 0.0 || prior >= 1.0) return prior;
      const Size n = groupSize_(fg, v);
      return n <= 1 ? prior : 1.0 - std::pow(1.0 - prior, 1.0 / static_cast<double>(n));
    }

    /// Number of proteins in the indistinguishable group of the protein at vertex @p v (1 without a group node)
    static Size groupSize_(const IDBoostGraph::Graph& fg, IDBoostGraph::vertex_t v)
    {
      IDBoostGraph::Graph::adjacency_iterator nb, nb_end;
      for (boost::tie(nb, nb_end) = boost::adjacent_vertices(v, fg); nb != nb_end; ++nb)
      {
        if (fg[*nb].which() != 1) continue;
        Size n = 0;
        IDBoostGraph::Graph::adjacency_iterator member, member_end;
        for (boost::tie(member, member_end) = boost::adjacent_vertices(*nb, fg); member != member_end; ++member)
        {
          if (fg[*member].which() == 0) ++n;
        }
        return n;
      }
      return 1;
    }

    /// Are all proteins of the component decoys?
    static bool onlyDecoys_(const IDBoostGraph::Graph& fg)
    {
      IDBoostGraph::Graph::vertex_iterator ui, ui_end;
      for (boost::tie(ui, ui_end) = boost::vertices(fg); ui != ui_end; ++ui)
      {
        if (fg[*ui].which() == 0 &&
            boost::get<ProteinHit*>(fg[*ui])->getTargetDecoyType() != ProteinHit::TargetDecoyType::DECOY)
        {
          return false;
        }
      }
      return true;
    }

    /// Detectability of the peptide of a PSM: of the theoretical peptide with its sequence, else 1
    double psmDetectability_(const IDBoostGraph::PSM* psm) const
    {
      if (unobserved_ == nullptr) return 1.0;
      auto it = unobserved_->by_sequence.find(normalizedSequence(psm->unmodified_sequence));
      return it == unobserved_->by_sequence.end() ? 1.0 : it->second;
    }

    /// Probability of not observing the unobserved peptides of a protein if it is present: prod (1 - alpha * d)
    double missingWeight_(const ProteinHit* protein) const
    {
      if (unobserved_ == nullptr) return 1.0;
      auto it = unobserved_->unobserved.find(protein);
      if (it == unobserved_->unobserved.end()) return 1.0;
      double weight = 1.0;
      for (const auto& peptide : it->second) weight *= 1.0 - alpha_ * peptide.second;
      return weight;
    }

    /// Computes the posteriors of the component @p fg exactly, by enumerating all presence states of its proteins,
    /// and annotates them like belief propagation would (proteins; groups and PSMs if requested).
    /// Only done for sum-product inference (p-norm 1) on components of the standard model (proteins, protein groups,
    /// peptide clusters and PSMs) with at most exact_inference:max_proteins proteins. Returns false (and changes
    /// nothing) if the component is not eligible. @p log_z is set to the log of the marginal likelihood of the
    /// evidence of the component (the normalization constant of the joint distribution), without the factor
    /// (1 - beta) of each unobserved peptide: a peptide may belong to proteins of several components, so the caller
    /// adds it once per distinct peptide (see addUnobserved_()).
    bool inferExactly_(IDBoostGraph::Graph& fg, double& log_z) const
    {
      if (exact_max_proteins_ <= 0 || mpf_.pNorm() != 1.0)
      {
        return false;
      }
      using vertex_t = IDBoostGraph::vertex_t;
      const size_t nr_vertices = boost::num_vertices(fg);

      // Parents have a lower type than their children: visit them first
      std::vector<vertex_t> order(nr_vertices);
      for (size_t v = 0; v < nr_vertices; ++v) order[v] = v;
      std::stable_sort(order.begin(), order.end(), [&fg](vertex_t a, vertex_t b) { return fg[a].which() < fg[b].which(); });

      // The value of a group or cluster node is the number of present proteins it sums up (the bits of its mask);
      // a PSM depends on the value of its single parent.
      std::vector<std::uint64_t> mask(nr_vertices, 0);
      std::vector<vertex_t> proteins;
      std::vector<vertex_t> groups;
      std::vector<vertex_t> psms;
      for (vertex_t v : order)
      {
        const int type = fg[v].which();
        if (type == 0)
        {
          if (static_cast<int>(proteins.size()) >= exact_max_proteins_) return false;
          mask[v] = std::uint64_t(1) << proteins.size();
          proteins.push_back(v);
          continue;
        }
        if (type != 1 && type != 2 && type != 6) return false; // only the standard model is enumerated
        Size nr_parents = 0;
        IDBoostGraph::Graph::adjacency_iterator nb, nb_end;
        for (boost::tie(nb, nb_end) = boost::adjacent_vertices(v, fg); nb != nb_end; ++nb)
        {
          if (fg[*nb].which() >= type) continue;
          if (mask[*nb] & mask[v]) return false; // a protein that is counted twice (not expected)
          mask[v] |= mask[*nb];
          ++nr_parents;
        }
        if (type == 6)
        {
          // the sum evidence factor only supports up to the number of peptide evidences
          const IDBoostGraph::PSM* psm = boost::get<IDBoostGraph::PSM*>(fg[v]);
          if (nr_parents != 1 || Size(std::popcount(mask[v])) > psm->accessions.size()) return false;
          psms.push_back(v);
        }
        else if (type == 1)
        {
          groups.push_back(v);
        }
      }
      if (proteins.empty()) return false;

      // Combine the factors of PSMs with the same parent proteins: log of sum_y P(y | k present) * E(y), per k.
      std::map<std::uint64_t, Size> mask_index;
      std::vector<std::uint64_t> masks;
      std::vector<std::vector<double>> log_factor; // per mask, per number of present parents
      std::vector<std::vector<double>> psm_present; // per PSM, per k: P(PSM present | k present parents, evidence)
      std::vector<Size> psm_mask(psms.size());
      for (Size j = 0; j < psms.size(); ++j)
      {
        const std::uint64_t m = mask[psms[j]];
        auto it = mask_index.emplace(m, masks.size()).first;
        if (it->second == masks.size())
        {
          masks.push_back(m);
          log_factor.emplace_back(std::popcount(m) + 1, 0.0);
        }
        psm_mask[j] = it->second;
        const IDBoostGraph::PSM* psm = boost::get<IDBoostGraph::PSM*>(fg[psms[j]]);
        const double prob = clamp_(psm->score);
        const double detectability = psmDetectability_(psm);
        std::vector<double>& lf = log_factor[it->second];
        std::vector<double> present(lf.size(), 0.0);
        for (unsigned long k = 0; k < lf.size(); ++k)
        {
          const double yes = mpf_.peptideGivenSum(k, true, regularize_, detectability) * mpf_.peptideEvidence(prob, true);
          const double no = mpf_.peptideGivenSum(k, false, regularize_, detectability) * mpf_.peptideEvidence(prob, false);
          lf[k] += std::log(yes + no);
          present[k] = (yes + no > 0.0) ? yes / (yes + no) : 0.0;
        }
        psm_present.push_back(std::move(present));
      }

      const Size n = proteins.size();
      std::vector<std::array<double, 2>> log_prior(n);
      for (Size i = 0; i < n; ++i)
      {
        const ProteinHit* protein = boost::get<ProteinHit*>(fg[proteins[i]]);
        const std::array<double, 2> w = mpf_.proteinWeights(proteinPrior_(fg, proteins[i]), missingWeight_(protein));
        log_prior[i] = {std::log(w[0]), std::log(w[1])};
      }
      // each unobserved peptide is absent with probability (1 - beta) * prod over present parents (1 - alpha * d): the
      // second part is in the protein weights, the first a constant (for the evidence only, added by the caller)
      auto logWeight = [&](std::uint64_t state)
      {
        double lw = 0.0;
        for (Size i = 0; i < n; ++i) lw += log_prior[i][(state >> i) & 1u];
        for (Size m = 0; m < masks.size(); ++m) lw += log_factor[m][std::popcount(state & masks[m])];
        return lw;
      };

      // two passes: the maximum log weight first, to sum up without overflow
      const std::uint64_t nr_states = std::uint64_t(1) << n;
      double max_lw = -std::numeric_limits<double>::infinity();
      for (std::uint64_t state = 0; state < nr_states; ++state) max_lw = std::max(max_lw, logWeight(state));
      if (!std::isfinite(max_lw)) return false;

      double z = 0.0;
      std::vector<double> protein_mass(n, 0.0);
      std::vector<double> group_absent_mass(groups.size(), 0.0);
      std::vector<std::vector<double>> count_mass(masks.size()); // per mask, per number of present parents
      for (Size m = 0; m < masks.size(); ++m) count_mass[m].assign(log_factor[m].size(), 0.0);
      for (std::uint64_t state = 0; state < nr_states; ++state)
      {
        const double w = std::exp(logWeight(state) - max_lw);
        z += w;
        for (Size i = 0; i < n; ++i) if ((state >> i) & 1u) protein_mass[i] += w;
        for (Size g = 0; g < groups.size(); ++g) if ((state & mask[groups[g]]) == 0) group_absent_mass[g] += w;
        for (Size m = 0; m < masks.size(); ++m) count_mass[m][std::popcount(state & masks[m])] += w;
      }
      log_z = max_lw + std::log(z);

      IDBoostGraph::SetPosteriorVisitor pv;
      auto setPosterior = [&](vertex_t v, double posterior)
      {
        auto bound_visitor = std::bind(pv, std::placeholders::_1, posterior);
        boost::apply_visitor(bound_visitor, fg[v]);
      };
      for (Size i = 0; i < n; ++i) setPosterior(proteins[i], protein_mass[i] / z);
      if (annotate_group_posterior_)
      {
        for (Size g = 0; g < groups.size(); ++g) setPosterior(groups[g], 1.0 - group_absent_mass[g] / z);
      }
      if (update_PSM_probabilities_)
      {
        for (Size j = 0; j < psms.size(); ++j)
        {
          double posterior = 0.0;
          const std::vector<double>& counts = count_mass[psm_mask[j]];
          for (Size k = 0; k < counts.size(); ++k) posterior += counts[k] / z * psm_present[j][k];
          setPosterior(psms[j], posterior);
        }
      }
      return true;
    }

    /// Adds the unobserved theoretical peptides of the proteins of @p fg to @p sequences
    void addUnobserved_(const IDBoostGraph::Graph& fg, std::unordered_set<std::string>& sequences) const
    {
      if (unobserved_ == nullptr) return;
      IDBoostGraph::Graph::vertex_iterator ui, ui_end;
      for (boost::tie(ui, ui_end) = boost::vertices(fg); ui != ui_end; ++ui)
      {
        if (fg[*ui].which() != 0) continue;
        auto it = unobserved_->unobserved.find(boost::get<ProteinHit*>(fg[*ui]));
        if (it == unobserved_->unobserved.end()) continue;
        for (const auto& peptide : it->second) sequences.insert(peptide.first);
      }
    }

    LogEvidence* log_evidence_;
    const DetectabilityModel* unobserved_;
    MessagePasserFactory<IDBoostGraph::vertex_t> mpf_;
    EvidenceProbabilityClamp clamp_;
    bool update_PSM_probabilities_;
    bool annotate_group_posterior_;
    bool user_defined_priors_;
    bool prior_per_group_;
    bool regularize_;
    double prior_;
    double alpha_;
    int exact_max_proteins_;
    bool undamped_trees_;
    unsigned long max_messages_;
    double dampening_lambda_;
    double convergence_threshold_;
    std::string scheduler_type_;
  };

  /// A functor that specifies what to do on a connected component with additional layers (i.e. implicitly extended
  /// graph. @TODO static type checking
  class BayesianProteinInferenceAlgorithm::ExtendedGraphInferenceFunctor
  {
  public:
    explicit ExtendedGraphInferenceFunctor(const Param& param):
        mpf_(createFactoryFromParam(param)),
        clamp_(param)
    {
      max_messages_ = param.getValue("loopy_belief_propagation:max_nr_iterations");
      dampening_lambda_ = param.getValue("loopy_belief_propagation:dampening_lambda");
      convergence_threshold_ = param.getValue("loopy_belief_propagation:convergence_threshold");
    }

    unsigned long operator() (IDBoostGraph::Graph& fg, unsigned int /*idx*/) const {
      //TODO do quick brute-force calculation if the cc is really small
      //TODO make use of idx

      // this skips CCs with just peps or prots. We only add edges between different types.
      // and if there were no edges, it would not be a CC.
      if (boost::num_vertices(fg) >= 2)
      {
        evergreen::BetheInferenceGraphBuilder<IDBoostGraph::vertex_t> bigb;

        IDBoostGraph::Graph::vertex_iterator ui, ui_end;
        boost::tie(ui,ui_end) = boost::vertices(fg);

        // Store the IDs of the nodes for which you want the posteriors in the end (usually at least proteins)
        // Maybe later peptides (e.g. for an iterative procedure)
        vector<vector<IDBoostGraph::vertex_t>> posteriorVars;

        // direct neighbors are proteins on the "left" side and peptides on the "right" side
        // TODO can be sped up using directed graph. Requires some restructuring first.
        std::vector<IDBoostGraph::vertex_t> in{};

        //TODO the try section could in theory be slimmed down a little bit. First use of insertDependency maybe.
        // check performance impact.
        try
        {
          for (; ui != ui_end; ++ui)
          {
            IDBoostGraph::Graph::adjacency_iterator nbIt, nbIt_end;
            boost::tie(nbIt, nbIt_end) = boost::adjacent_vertices(*ui, fg);

            in.clear();
            for (; nbIt != nbIt_end; ++nbIt)
            {
              if (fg[*nbIt].which() < fg[*ui].which())
              {
                in.push_back(*nbIt);
              }
            }

            //TODO introduce an enum for the types to make it more clear.
            //Or use the static_visitor pattern: You have to pass the vertex with its neighbors as a second arg though.

            if (fg[*ui].which() == 6) // pep hit = psm
            {
              bigb.insert_dependency(mpf_.createSumEvidenceFactor(boost::get<IDBoostGraph::PSM*>(fg[*ui])->accessions.size(), in[0], *ui));
              bigb.insert_dependency(mpf_.createPeptideEvidenceFactor(*ui, clamp_(boost::get<IDBoostGraph::PSM*>(fg[*ui])->score)));
            }
            else if (fg[*ui].which() == 2 || fg[*ui].which() == 1) // pep group or prot group
            {
              bigb.insert_dependency(mpf_.createPeptideProbabilisticAdderFactor(in, *ui));
            }
            else if (fg[*ui].which() == 0) // prot
            {
              //TODO allow an already present prior probability here
              //TODO modify createProteinFactor to start with a modified prior based on the number of missing
              // peptides (later tweak to include conditional prob. for that peptide
              bigb.insert_dependency(mpf_.createProteinFactor(*ui));
              posteriorVars.push_back({*ui});
            }
          }

          // create factor graph for Bayesian network
          evergreen::InferenceGraph<IDBoostGraph::vertex_t> ig = bigb.to_graph();

          //TODO parametrize the type of scheduler.
          evergreen::PriorityScheduler<IDBoostGraph::vertex_t> scheduler(dampening_lambda_, convergence_threshold_, max_messages_);
          scheduler.add_ab_initio_edges(ig);

          evergreen::BeliefPropagationInferenceEngine<IDBoostGraph::vertex_t> bpie(scheduler, ig);

          auto posteriorFactors = bpie.estimate_posteriors(posteriorVars);

          //TODO you could also save the indices of the peptides here and request + update their posteriors, too.
          for (auto const &posteriorFactor : posteriorFactors)
          {
            double posterior = 0.0;
            IDBoostGraph::SetPosteriorVisitor pv;
            unsigned long nodeId = posteriorFactor.ordered_variables()[0];
            const evergreen::PMF &pmf = posteriorFactor.pmf();
            // If Index 1 is in the range of this result PMFFactor it is non-zero
            if (1 >= pmf.first_support()[0] && 1 <= pmf.last_support()[0])
            {
              posterior = pmf.table()[1 - pmf.first_support()[0]];
            }
            auto bound_visitor = std::bind(pv, std::placeholders::_1, posterior);
            boost::apply_visitor(bound_visitor, fg[nodeId]);
          }
          //TODO update to use actual nr of messages
          return 1;
        }
        catch (const std::runtime_error& /*e*/)
        {
          //TODO print failing component
          // set posteriors to priors or try another type of inference?
          // Think about cancelling all other threads/ the loop
          //For now we just warn and continue with the rest of the iterations. Might still be a valid run.

          // Graph builder needs to build otherwise it leaks memory.
          bigb.to_graph();
          OPENMS_LOG_WARN << "Warning: Loopy belief propagation encountered a problem in a connected component. Skipping inference there.\n";
          return 0;
        }
        //TODO we could write out the posteriors here, so we can easily read them for the best params of the grid search
      }
      else
      {
        OPENMS_LOG_WARN << "Skipped cc with only one type (proteins or peptides)\n";
        return 0;
      }
    }

  private:
    MessagePasserFactory<IDBoostGraph::vertex_t> mpf_;
    EvidenceProbabilityClamp clamp_;
    unsigned long max_messages_;
    double dampening_lambda_;
    double convergence_threshold_;
  };

  struct BayesianProteinInferenceAlgorithm::GridSearchEvaluator
  {
    Param& param_;
    IDBoostGraph& ibg_;
    const unsigned int debug_lvl_;
    const DetectabilityModel* unobserved_;

    explicit GridSearchEvaluator(Param& param, IDBoostGraph& ibg, unsigned int debug_lvl,
                                 const DetectabilityModel* unobserved = nullptr):
        param_(param),
        ibg_(ibg),
        debug_lvl_(debug_lvl),
        unobserved_(unobserved)
    {}

    double operator() (double alpha, double beta, double gamma)
    {
      OPENMS_LOG_INFO << "Evaluating: " << alpha << " " << beta << " " << gamma << '\n';
      const bool marginal_likelihood = param_.getValue("param_optimize:objective").toString() == "marginal_likelihood";
      if (beta - alpha >= 0.3 && alpha + beta <= 1.0)
      {
        OPENMS_LOG_INFO << "Skipping improbable parameter combination.. \n";
        return marginal_likelihood ? -std::numeric_limits<double>::infinity() : 0.;
      }
      param_.setValue("model_parameters:prot_prior", gamma);
      param_.setValue("model_parameters:pep_emission", alpha);
      param_.setValue("model_parameters:pep_spurious_emission", beta);
      if (marginal_likelihood)
      {
        LogEvidence log_evidence;
        GraphInferenceFunctor gif {param_, debug_lvl_, &log_evidence, unobserved_};
        ibg_.applyFunctorOnCCs(gif);
        if (unobserved_ != nullptr)
        {
          // target proteins without PSMs: all their peptides are unobserved (the factors of unobserved peptides
          // factorize over their parents, so this is exact)
          for (const auto& detectabilities : unobserved_->outside)
          {
            double not_observed = 1.0;
            for (double d : detectabilities) not_observed *= 1.0 - alpha * d;
            log_evidence.sum += std::log(1.0 - gamma + gamma * not_observed);
          }
          // each distinct unobserved peptide once: of the proteins in the enumerated components (collected there) and
          // of the proteins outside the graph (disjoint: those exclude the theoretical peptides of graph proteins)
          log_evidence.sum += static_cast<double>(log_evidence.unobserved.size() + unobserved_->nr_outside_peptides)
                              * std::log(1.0 - beta);
        }
        OPENMS_LOG_INFO << "Log marginal likelihood: " << log_evidence.sum << " (from " << log_evidence.components
                        << " connected components; " << log_evidence.skipped << " too large to enumerate, "
                        << log_evidence.decoys << " of only decoys left out)\n";
        if (log_evidence.components == 0) return -std::numeric_limits<double>::infinity();
        return log_evidence.sum;
      }
      GraphInferenceFunctor gif {param_, debug_lvl_, nullptr, unobserved_};
      ibg_.applyFunctorOnCCs(gif);

      FalseDiscoveryRate fdr;
      Param fdrparam = fdr.getParameters();
      fdrparam.setValue("conservative",param_.getValue("param_optimize:conservative_fdr"));
      fdrparam.setValue("add_decoy_proteins","true");
      fdr.setParameters(fdrparam);

      if (param_.getValue("annotate_group_probabilities").toBool())
      {
        ScoreToTgtDecLabelPairs scores_and_tgt_fraction{};
        ibg_.getProteinGroupScoresAndTgtFraction(scores_and_tgt_fraction);
        return fdr.applyEvaluateProteinIDs(scores_and_tgt_fraction, 1.0, 100, static_cast<double>(param_.getValue("param_optimize:aucweight")));
      }
      // The following line assumes that ALL proteins in the ID structure are used in the graph
      return fdr.applyEvaluateProteinIDs(ibg_.getProteinIDs(), 1.0, 100, static_cast<double>(param_.getValue("param_optimize:aucweight")));
    }
  };


  BayesianProteinInferenceAlgorithm::BayesianProteinInferenceAlgorithm(unsigned int debug_lvl) :
      DefaultParamHandler("BayesianProteinInferenceAlgorithm"),
      ProgressLogger(),
      debug_lvl_(debug_lvl)
  {
    // set default parameter values

    /* More parameter TODOs:
     * - grid search settings: e.g. fine, coarse, prob. threshold, lower convergence crit., own lists
     * - use own groups (and regularize)
     * - multiple runs
     * - what to do about multiple charge states or modded peptides
     * - use add. pep. infos (rt, ms1dev)
     * - add dependencies on peptides in same feature and psms to same peptide (so that there is competition)
     * - option to write graphfile?
     */
    defaults_.setValue("psm_probability_cutoff",
                          0.001,
                          "Remove PSMs with probabilities less than this cutoff");
    defaults_.setMinFloat("psm_probability_cutoff", 0.0);
    defaults_.setMaxFloat("psm_probability_cutoff", 1.0);

    defaults_.setValue("min_psms_extreme_probability",
                       0.0,
                       "PSM probabilities lower than this enter the inference as this minimum probability."
                       " Only the evidence used in the network is limited; PSM scores and the selection of best PSMs are unchanged."
                       " Moving probabilities away from exactly 0 can help numerical stability of the inference.",
                       {"advanced"});
    defaults_.setMinFloat("min_psms_extreme_probability", 0.0);
    defaults_.setMaxFloat("min_psms_extreme_probability", 1.0);

    defaults_.setValue("max_psms_extreme_probability",
                       1.0,
                       "PSM probabilities higher than this enter the inference as this maximum probability."
                       " Only the evidence used in the network is limited; PSM scores and the selection of best PSMs are unchanged."
                       " Moving probabilities away from exactly 1 can help numerical stability of the inference.",
                       {"advanced"});
    defaults_.setMinFloat("max_psms_extreme_probability", 0.0);
    defaults_.setMaxFloat("max_psms_extreme_probability", 1.0);

    defaults_.setValue("top_PSMs",
                       1,
                       "Consider only top X PSMs per spectrum. 0 considers all.");
    defaults_.setMinInt("top_PSMs", 0);

    defaults_.setValue("keep_best_PSM_only",
                       "true",
                       "Epifany uses the best PSM per peptide for inference. Discard the rest (true) or keep"
                       "e.g. for quantification/reporting?");
    defaults_.setValidStrings("keep_best_PSM_only", {"true","false"});

    defaults_.setValue("update_PSM_probabilities",
                       "true",
                       "(Experimental:) Update PSM probabilities with their posteriors under consideration of the protein probabilities.");
    defaults_.setValidStrings("update_PSM_probabilities", {"true","false"});

    defaults_.setValue("user_defined_priors",
                       "false",
                       "(Experimental:) Uses the current protein scores as user-defined priors.");
    defaults_.setValidStrings("user_defined_priors", {"true","false"});

    defaults_.setValue("annotate_group_probabilities",
                       "true",
                       "Annotates group probabilities for indistinguishable protein groups (indistinguishable by "
                       "experimentally observed PSMs).");
    defaults_.setValidStrings("annotate_group_probabilities", {"true","false"});

    defaults_.setValue("use_ids_outside_features",
                       "false",
                       "(Only consensusXML) Also use IDs without associated features for inference?");
    defaults_.setValidStrings("use_ids_outside_features", {"true","false"});

    defaults_.addSection("model_parameters","Model parameters for the Bayesian network");

    defaults_.setValue("model_parameters:prot_prior",
                       -1.,
                       "Protein prior probability ('gamma' parameter). Negative values enable grid search for this param.");
    defaults_.setMinFloat("model_parameters:prot_prior", -1.0);
    defaults_.setMaxFloat("model_parameters:prot_prior", 1.0);

    defaults_.setValue("model_parameters:prot_prior_per_group",
                       "false",
                       "Make prot_prior (or the user defined priors) the prior of an indistinguishable protein group"
                       " instead of each of its proteins: each of the n proteins of a group gets 1 - (1 - prior)^(1/n),"
                       " so that the group (at least one of its proteins present) has the prior probability. Without it,"
                       " a group starts from 1 - (1 - prior)^n, e.g. 0.98 for 6 proteins and a prior of 0.5, and large"
                       " groups of homologues whose peptides are all explained by other proteins keep high group"
                       " posteriors from the prior alone.");
    defaults_.setValidStrings("model_parameters:prot_prior_per_group", {"true","false"});

    defaults_.setValue("model_parameters:pep_emission",
                       -1.,
                       "Peptide emission probability ('alpha' parameter). Negative values enable grid search for this param.");
    defaults_.setMinFloat("model_parameters:pep_emission", -1.0);
    defaults_.setMaxFloat("model_parameters:pep_emission", 1.0);

    defaults_.setValue("model_parameters:pep_spurious_emission",
                       -1.,
                       "Spurious peptide identification probability ('beta' parameter)."
                       " Usually much smaller than emission from proteins. "
                       "Negative values enable grid search for this param.");
    defaults_.setMinFloat("model_parameters:pep_spurious_emission", -1.0);
    defaults_.setMaxFloat("model_parameters:pep_spurious_emission", 1.0);

    defaults_.setValue("model_parameters:pep_prior",
                       0.1,
                       "Peptide prior probability (experimental, should be covered by combinations of the other params).");
    defaults_.setMinFloat("model_parameters:pep_prior", 0.0);
    defaults_.setMaxFloat("model_parameters:pep_prior", 1.0);

    defaults_.setValue("model_parameters:pep_prior_from_data",
                       "false",
                       "Estimate pep_prior from the PSMs (overrides model_parameters:pep_prior): one minus the mean"
                       " probability of the best PSM per spectrum over the spectra whose best PSM is a target, taken from the"
                       " input before psm_probability_cutoff, i.e. one minus the estimated fraction of correct PSMs among"
                       " those the probabilities were computed on. Give all of them (not filtered by score or FDR)."
                       " The PSM evidence factor weighs a PSM's probability p against pep_prior c as"
                       " p*c : (1-p)*(1-c), so a PSM supports its peptide only if p > 1-c. For calibrated probabilities"
                       " (e.g. Percolator PEPs over all PSMs, where often only a minority is correct), the default 0.1"
                       " counts PSMs with a PEP between 0.1 and 1 minus the fraction of correct PSMs as evidence against"
                       " their peptide; the estimate makes the factor match them. Limited to [0.01, 0.99].");
    defaults_.setValidStrings("model_parameters:pep_prior_from_data", {"true","false"});

    defaults_.setValue("model_parameters:regularize",
                       "false",
                       "Regularize the number of proteins that produce a peptide together (experimental, should be activated when using higher p-norms).");
    defaults_.setValidStrings("model_parameters:regularize",{"true","false"});

    defaults_.setValue("model_parameters:extended_model",
                       "false",
                       "Uses information from different peptidoforms also across runs"
                       " (automatically activated if an experimental design is given!)");
    defaults_.setValidStrings("model_parameters:extended_model", {"true","false"});

    defaults_.addSection("loopy_belief_propagation","Settings for the loopy belief propagation algorithm.");

    defaults_.setValue("loopy_belief_propagation:scheduling_type",
                       "priority",
                       "How to pick the next message:"
                           " priority = based on difference to last message (higher = more important)."
                           " fifo = first in first out."
                           " subtree = message passing follows a random spanning tree in each iteration");
    defaults_.setValidStrings("loopy_belief_propagation:scheduling_type", {"priority","fifo","subtree"});

    defaults_.setValue("loopy_belief_propagation:convergence_threshold",
                       1e-5,
                       "Initial threshold under which MSE difference a message is considered to be converged.");
    defaults_.setMinFloat("loopy_belief_propagation:convergence_threshold", 1e-9);
    defaults_.setMaxFloat("loopy_belief_propagation:convergence_threshold", 1.0);

    defaults_.setValue("loopy_belief_propagation:dampening_lambda",
                       1e-3,
                       "Initial value for how strongly should messages be updated in each step. "
                           "0 = new message overwrites old completely (no dampening; only recommended for trees),"
                           "0.5 = equal contribution of old and new message (stay below that),"
                           "In-between it will be a convex combination of both. Prevents oscillations but hinders convergence.");
    defaults_.setMinFloat("loopy_belief_propagation:dampening_lambda", 0.0);
    defaults_.setMaxFloat("loopy_belief_propagation:dampening_lambda", 0.49999);

    defaults_.setValue("loopy_belief_propagation:max_nr_iterations",
                       (1ul<<31)-1,
                       "(Usually auto-determined by estimated but you can set a hard limit here)."
                       " If not all messages converge, how many iterations should be done at max per connected component?");
    // no setMinInt here: it only works for type Int (= int), not unsigned long

    defaults_.setValue("loopy_belief_propagation:p_norm_inference",
                       1.0,
                       "P-norm used for marginalization of multidimensional factors. "
                       "1 == sum-product inference (all configurations vote equally) (default),"
                       "<= 0 == infinity = max-product inference (only best configurations propagate)"
                       "The higher the value the more important high probability configurations get."
                       );

    defaults_.addSection("exact_inference","Exact alternatives to loopy belief propagation (all off by default).");
    defaults_.setValue("exact_inference:max_proteins",
                       0,
                       "Connected components with at most this many proteins are solved exactly, by enumerating all"
                       " presence states of their proteins (2^n), instead of with loopy belief propagation."
                       " Only with p_norm_inference 1 (sum-product). 0 = off. Values up to about 16 are cheap.");
    defaults_.setMinInt("exact_inference:max_proteins", 0);
    defaults_.setMaxInt("exact_inference:max_proteins", 20);
    defaults_.setValue("exact_inference:undamped_trees",
                       "false",
                       "Run belief propagation without dampening on tree-shaped connected components, where it is"
                       " exact (dampening only slows down convergence there and leaves a small bias).");
    defaults_.setValidStrings("exact_inference:undamped_trees", {"true","false"});

    defaults_.addSection("param_optimize","Settings for the parameter optimization.");
    defaults_.setValue("param_optimize:objective",
                       "target_decoy",
                       "What the grid search maximizes."
                       " target_decoy = agreement of the estimated FDR with the target-decoy FDR (and the partial ROC AUC, see aucweight)."
                       " marginal_likelihood = the probability of the observed PSM evidence under the model (decoys are"
                       " not needed; components of only decoy proteins are left out). It is computed exactly on the connected"
                       " components with at most exact_inference:max_proteins proteins (16 if that is 0); larger components"
                       " are not used for it. With theoretical peptides (unobserved peptides), it includes the target proteins"
                       " without any PSM. Needs p_norm_inference 1. With model_parameters:regularize, the factors are"
                       " not probabilities and it is only a heuristic.");
    defaults_.setValidStrings("param_optimize:objective", {"target_decoy","marginal_likelihood"});

    defaults_.setValue("param_optimize:aucweight",
                       0.3,
                       "How important is target decoy AUC vs calibration of the posteriors?"
                       " 0 = maximize calibration only,"
                       " 1 = maximize AUC only,"
                       " between = convex combination.");
    defaults_.setMinFloat("param_optimize:aucweight", 0.0);
    defaults_.setMaxFloat("param_optimize:aucweight", 1.0);

    defaults_.setValue("param_optimize:conservative_fdr",
                          "true",
                          "Use D/T instead of D/(T+D) as the target-decoy FDR for parameter estimation.");
    defaults_.setValidStrings("param_optimize:conservative_fdr", {"true","false"});

    defaults_.setValue("param_optimize:regularized_fdr",
                       "true",
                       "Use a regularized FDR for proteins without unique peptides.");
    defaults_.setValidStrings("param_optimize:regularized_fdr", {"true","false"});


    // write defaults into Param object param_
    defaultsToParam_();
    updateMembers_();
   }

  void BayesianProteinInferenceAlgorithm::updateMembers_()
  {
    //TODO also convert potential PEPs to PPs in ProteinHits? In case you want to use them as priors or
    // emergency posteriors?
    double probability_cutoff = param_.getValue("psm_probability_cutoff");
    double min_probability = param_.getValue("min_psms_extreme_probability");
    double max_probability = param_.getValue("max_psms_extreme_probability");
    if (min_probability > max_probability)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "min_psms_extreme_probability (" + StringUtils::toStr(min_probability) +
          ") must not be larger than max_psms_extreme_probability (" + StringUtils::toStr(max_probability) + ").");
    }

    checkConvertAndFilterPepHits_ = [probability_cutoff](PeptideIdentification &pep_id)
    {
      std::string score_l = pep_id.getScoreType();
      StringUtils::toLower(score_l);
      if (score_l == "pep" || score_l == "posterior error probability" || score_l == "ms:1001493")
      {
        for (auto &pep_hit : pep_id.getHits())
        {
          double newScore = 1. - pep_hit.getScore();
          pep_hit.setScore(newScore);
        }
        pep_id.setScoreType("Posterior Probability");
        pep_id.setHigherScoreBetter(true);
      }
      else
      {
        if (score_l != "posterior probability")
        {
          throw OpenMS::Exception::InvalidParameter(
              __FILE__,
              __LINE__,
              OPENMS_PRETTY_FUNCTION,
              "Epifany needs Posterior (Error) Probabilities in the Peptide Hits. Use Percolator with PEP score"
              " or run IDPosteriorErrorProbability first.");
        }
      }
      //TODO remove hits "on-the-go"?
      IDFilter::removeMatchingItems(pep_id.getHits(),
                                    [&probability_cutoff](PeptideHit &hit)
                                    { return hit.getScore() < probability_cutoff; });
    };
  }

  void BayesianProteinInferenceAlgorithm::setScoreTypeAndSettings_(ProteinIdentification& proteinIDs)
  {
    proteinIDs.setScoreType("Posterior Probability");
    proteinIDs.setInferenceEngine("Epifany");
    proteinIDs.setInferenceEngineVersion(VersionInfo::getVersion());
    proteinIDs.setHigherScoreBetter(true);
    IDFilter::removeGroupScoreThreshold(proteinIDs); // a cutoff on the old group scores does not apply to the new groups
  }

  namespace
  {
    using ID = IdentificationData;

    const std::string MERGE_FIRST = "ConsensusMap-based inference requires a single merged ProteinIdentification run. "
                                    "Merge runs first (ConsensusMapMergerAlgorithm::mergeAllIDRuns).";

    /**
      Turn the posterior error probabilities of the matches of @p cmap (their primary score) into posterior
      probabilities and erase the matches below @p cutoff, as checkConvertAndFilterPepHits_ does for peptide hits
    */
    void toPosteriorProbabilities(ConsensusMap& cmap, double cutoff)
    {
      auto& data = cmap.getIdentificationData();
      const auto primary = data.getPrimaryScoreDefinition();
      if (!primary) return;
      const std::optional<bool> is_pep = isPosteriorErrorProbability(primary->name);
      if (!is_pep)
      {
        throw OpenMS::Exception::InvalidParameter(
            __FILE__,
            __LINE__,
            OPENMS_PRETTY_FUNCTION,
            "Epifany needs Posterior (Error) Probabilities in the Peptide Hits. Use Percolator with PEP score"
            " or run IDPosteriorErrorProbability first.");
      }
      if (*is_pep)
      {
        ID::ScoreDefinition probability;
        probability.name = "Posterior Probability";
        probability.higher_better = true;
        IdentificationDataAdapter::replacePrimaryScore(data, probability, [](const ID::Run&, const ID::Match&, double pep) { return 1. - pep; });
      }
      std::set<ID::MatchReference> below;
      for (const auto& run : data.getRuns())
      {
        if (!run.getPrimaryScore()) continue;
        const auto score = run.bindScore(*run.getPrimaryScore());
        for (const auto& source : run.getSources())
          for (const auto& query : source.identifications)
            for (const auto& match : query.getMatches())
            {
              const auto value = score(match);
              if (value && *value < cutoff) below.insert({run.getUuid(), match.getId()});
            }
      }
      if (below.empty()) return;
      cmap.eraseMatches([&](const ID::Run& run, const ID::Identification&, const ID::Match& match) {
        return below.contains({run.getUuid(), match.getId()});
      });
    }
  } // namespace
  template <typename ForEachPeptideID>
  void BayesianProteinInferenceAlgorithm::estimatePepPrior_(ForEachPeptideID&& for_each_peptide_id)
  {
    if (!param_.getValue("model_parameters:pep_prior_from_data").toBool()) return;
    BestTargetProbabilities mean;
    // (a peptide identification, or a ScoredIdentification of identification data)
    for_each_peptide_id([&mean](const auto& id) { mean.add(id); });
    if (mean.nr_psms == 0)
    {
      OPENMS_LOG_WARN << "Warning: no target PSMs to estimate pep_prior from; keeping "
                      << param_.getValue("model_parameters:pep_prior").toString() << ".\n";
      return;
    }
    const double probability = mean.sum / static_cast<double>(mean.nr_psms);
    const double pep_prior = std::clamp(1.0 - probability, 0.01, 0.99);
    param_.setValue("model_parameters:pep_prior", pep_prior);
    OPENMS_LOG_INFO << "Estimated pep_prior: " << pep_prior << " (mean probability of the best PSM of "
                    << mean.nr_psms << " spectra with a target as best PSM: " << probability << ").\n";
  }

  template <typename ForEachPeptideID>
  void BayesianProteinInferenceAlgorithm::collectProteinIntensities_(ForEachPeptideID&& for_each_peptide_id)
  {
    protein_log_intensity_.clear();
    if (intensity_curve_.empty()) return;
    Size nr_ids = 0, nr_with_intensity = 0;
    // (a peptide identification, or a ScoredIdentification of identification data)
    for_each_peptide_id([this, &nr_ids, &nr_with_intensity](const auto& id)
    {
      ++nr_ids;
      const MetaInfoInterface& spectrum = spectrumOf(id);
      if (!spectrum.metaValueExists(PRECURSOR_INTENSITY)) return;
      const double intensity = spectrum.getMetaValue(PRECURSOR_INTENSITY);
      if (!std::isfinite(intensity) || intensity <= 0.0) return;
      ++nr_with_intensity;
      const double log_intensity = std::log10(intensity);
      forEachPSM(id, [this, log_intensity](double probability, const std::set<std::string>& accessions)
      {
        if (probability < 0.5) return; // posterior probabilities at this point
        for (const auto& accession : accessions)
        {
          auto [it, inserted] = protein_log_intensity_.emplace(accession, log_intensity);
          if (!inserted) it->second = std::max(it->second, log_intensity);
        }
      });
    });
    OPENMS_LOG_INFO << "Precursor intensities: " << nr_with_intensity << " of " << nr_ids << " spectra; "
                    << protein_log_intensity_.size() << " proteins with an intensity (of a PSM with a posterior"
                    " probability of at least 0.5).\n";
    if (nr_with_intensity == 0)
    {
      OPENMS_LOG_WARN << "Warning: no spectrum has a precursor intensity (meta value '" << PRECURSOR_INTENSITY
                      << "'): all proteins get the detectability scale of a low intensity.\n";
    }
  }

  double BayesianProteinInferenceAlgorithm::intensityScale_(double log_intensity) const
  {
    const auto& curve = intensity_curve_;
    double fraction;
    if (log_intensity <= curve.front().first)
    {
      fraction = curve.front().second;
    }
    else if (log_intensity >= curve.back().first)
    {
      fraction = curve.back().second;
    }
    else
    {
      // the first point beyond log_intensity, and the one before (with a smaller A, so no division by 0)
      const auto hi = std::upper_bound(curve.begin(), curve.end(), log_intensity,
                                       [](double a, const std::pair<double, double>& point) { return a < point.first; });
      const auto lo = hi - 1;
      fraction = lo->second + (log_intensity - lo->first) / (hi->first - lo->first) * (hi->second - lo->second);
    }
    return fraction / intensity_pooled_fraction_;
  }

  void BayesianProteinInferenceAlgorithm::inferPosteriorProbabilities(
      ConsensusMap& cmap,
      bool greedy_group_resolution, // TODO probably better to add it as a Param
      std::optional<const ExperimentalDesign> exp_des)
  {
    // For study-wide inference on ConsensusMap data, require a single merged protein run (see
    // inferPosteriorProbabilitiesNative_()); multiple runs should be merged using
    // ConsensusMapMergerAlgorithm::mergeAllIDRuns() beforehand.
    inferPosteriorProbabilitiesNative_(cmap, greedy_group_resolution, exp_des);
  }

  void BayesianProteinInferenceAlgorithm::inferPosteriorProbabilitiesNative_(
      ConsensusMap& cmap,
      bool greedy_group_resolution,
      const std::optional<const ExperimentalDesign>& exp_des)
  {
    // The proteins of the protein run of the identifications (as export writes it) are inferred: those of the
    // inference result that pools the runs, else of the run's database sequences, and the result replaces it.
    auto& data = cmap.getIdentificationData();
    const auto pooled = [&data]() {
      try
      {
        return IdentificationDataAdapter::pooledInferenceResult(data);
      }
      catch (const Exception::InvalidParameter&)
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, MERGE_FIRST);
      }
    };
    if (!pooled())
    {
      throw OpenMS::Exception::MissingInformation(
          __FILE__,
          __LINE__,
          OPENMS_PRETTY_FUNCTION,
          "No protein identification runs provided for inference.");
    }

    IDScoreSwitcherAlgorithm switcher;
    Size counter(0);
    try
    {
      switcher.switchToGeneralScoreType(cmap, IDScoreSwitcherAlgorithm::ScoreType::PEP, counter);
    }
    catch (OpenMS::Exception::MissingInformation& /*e*/)
    {
      throw OpenMS::Exception::MissingInformation(
          __FILE__,
          __LINE__,
          OPENMS_PRETTY_FUNCTION,
          "Epifany needs Posterior Error Probabilities in the Peptide Hits. Use Percolator with PEP score"
          " or run IDPosteriorErrorProbability first.");
    }

    // before the PSMs are filtered: the PEPs were computed on all of them (all identifications, also the unassigned ones)
    estimatePepPrior_([&data](const auto& add) { forEachIdentification(data, add); });

    //TODO filtering needs to account for run info if we allow running on a subset.
    toPosteriorProbabilities(cmap, param_.getValue("psm_probability_cutoff"));
    //TODO BIG filter empty PeptideIDs afterwards
    collectProteinIntensities_([&data](const auto& add) { forEachIdentification(data, add); });

    bool keep_all_psms = param_.getValue("keep_best_PSM_only").toString() == "false";
    bool user_defined_priors = param_.getValue("user_defined_priors").toBool();
    bool use_unannotated_ids = param_.getValue("use_ids_outside_features").toBool();
    bool use_run_info = param_.getValue("model_parameters:extended_model").toBool();
    Size nr_top_psms = static_cast<Size>(param_.getValue("top_PSMs"));

    FalseDiscoveryRate pepFDR;
    Param p = pepFDR.getParameters();

    // I think it is best to always use the best PSM only for comparing PSM FDR before-after
    // since inference might change the ranking.
    p.setValue("use_all_hits", "false");
    pepFDR.setParameters(p);

    //TODO allow use unassigned everywhere
    //TODO actually if we just want to use replicate information, we can still filter for best per run,
    // but the extended model is currently coupled to multiple charge and mod states (which would be removed)
    if (!use_run_info)
    {
      if (!keep_all_psms)
      {
        IDFilter::keepBestPerPeptidePerRun(cmap, true,
                                           true, static_cast<unsigned int>(nr_top_psms));
        IDFilter::removeEmptyIdentifications(cmap);
      }
      else
      {
        IDFilter::annotateBestPerPeptidePerRun(cmap, true,
                                               true, static_cast<unsigned int>(nr_top_psms));
      }
    }
    // filter in both cases since the PSM filtering by score is always active
    IDFilter::removeUnreferencedProteins(cmap, true);

    // extract proteins that are "theoretically" unreferenced, since
    // unassigned PSMs might not be considered in inference (depending on param).
    // NOTE: this would in theory not be necessary if we calculate the FDR based on
    // the graph only (because then only the used proteins are in the graph).
    // But FDR on the ProteinID data structure should be faster.
    std::map<std::string, vector<ProteinHit>> unassigned{};
    if (!use_unannotated_ids)
    {
      unassigned = IDFilter::extractUnassignedProteins(cmap);
    }

    ID::InferenceResult result = *pooled();
    ProteinIdentification& proteins = result.proteins;
    resetProteinScores_(proteins, user_defined_priors);

    // TODO try to calc AUC partial only (e.g. up to 5% FDR)
    if (!keep_all_psms)
      OPENMS_LOG_INFO << "Peptide FDR AUC before protein inference: " << pepFDR.rocN(cmap, 0) << '\n';

    // The graph is built on the identifications; the posteriors of the PSMs and the evidence that group resolution
    // keeps go back to the matches.
    setScoreTypeAndSettings_(proteins);
    {
      IDBoostGraph ibg(proteins, cmap, nr_top_psms, use_run_info, use_unannotated_ids, keep_all_psms, exp_des);
      inferPosteriorProbabilities_(ibg);
      if (greedy_group_resolution) ibg.resolveGraphPeptideCentric(true);
      ibg.applyToIdentificationData(data, param_.getValue("update_PSM_probabilities").toBool());
    }

    if (!keep_all_psms)
      OPENMS_LOG_INFO << "Peptide FDR AUC after protein inference: " << pepFDR.rocN(cmap, 0) << '\n';

    if (!use_unannotated_ids)
    {
      const auto found = unassigned.find(proteins.getIdentifier());
      if (found != unassigned.end())
      {
        auto& unassigned_for_run = found->second;
        for (auto& h : unassigned_for_run) h.setScore(0.);
        proteins.getHits().reserve(proteins.getHits().size() + unassigned_for_run.size());
        std::move(std::begin(unassigned_for_run), std::end(unassigned_for_run), std::back_inserter(proteins.getHits()));
        unassigned_for_run.clear();
      }
    }

    proteins.fillIndistinguishableGroupsWithSingletons();
    IdentificationDataAdapter::storeInferenceResult(data, result);
  }

  void BayesianProteinInferenceAlgorithm::setTheoreticalPeptides(
      std::unordered_map<std::string, TheoreticalPeptides> peptides_by_accession)
  {
    for (auto& entry : peptides_by_accession)
    {
      for (auto& peptide : entry.second) peptide.first = normalizedSequence(peptide.first);
    }
    theoretical_peptides_ = std::move(peptides_by_accession);
  }

  std::unordered_map<std::string, BayesianProteinInferenceAlgorithm::TheoreticalPeptides>
  BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(
      const std::vector<std::pair<std::string, std::string>>& accessions_and_sequences,
      const std::string& enzyme,
      Size min_length,
      Size max_length,
      double detectability,
      const std::vector<std::vector<std::string>>& reference_runs,
      double pseudo_count)
  {
    ProteaseDigestion digestion;
    digestion.setEnzyme(enzyme);
    digestion.setMissedCleavages(0);

    // the cleavage products observed in each reference run. Sequences are digested as they are and normalized (I/L)
    // afterwards, as an enzyme may cleave after only one of I and L.
    std::vector<std::unordered_set<std::string>> observed(reference_runs.size());
    std::vector<std::string_view> pieces;
    for (Size r = 0; r < reference_runs.size(); ++r)
    {
      for (const auto& sequence : reference_runs[r])
      {
        const std::string unmodified = AASequence::fromString(sequence).toUnmodifiedString();
        digestion.digestUnmodified(unmodified, pieces);
        for (const auto& piece : pieces) observed[r].insert(normalizedSequence(std::string(piece)));
      }
    }

    // the theoretical peptides of each protein, and of how many proteins each peptide is
    struct Counts { std::vector<std::string> peptides; std::vector<Size> trials, successes; };
    std::vector<Counts> counts;
    counts.reserve(accessions_and_sequences.size());
    std::unordered_map<std::string, Size> nr_proteins;
    for (const auto& entry : accessions_and_sequences)
    {
      digestion.digestUnmodified(entry.second, pieces, min_length, max_length);
      std::set<std::string> distinct;
      for (const auto& piece : pieces) distinct.insert(normalizedSequence(std::string(piece)));
      Counts& c = counts.emplace_back();
      c.peptides.assign(distinct.begin(), distinct.end());
      for (const auto& peptide : c.peptides) ++nr_proteins[peptide];
    }

    // per protein and peptide: in how many runs was the protein observed through another of its peptides (trials),
    // and in how many of those was the peptide observed, too (successes). The protein counts as observed through its
    // unique peptides (as a shared one may come from another protein), or through any if it has no other unique one.
    Size total_trials = 0, total_successes = 0;
    std::vector<bool> seen;
    for (Counts& c : counts)
    {
      const Size n = c.peptides.size();
      c.trials.assign(n, 0);
      c.successes.assign(n, 0);
      std::vector<bool> unique(n);
      Size nr_unique = 0;
      for (Size k = 0; k < n; ++k)
      {
        unique[k] = nr_proteins[c.peptides[k]] == 1;
        nr_unique += unique[k];
      }
      for (const auto& products : observed)
      {
        seen.assign(n, false);
        Size nr_seen = 0, nr_seen_unique = 0;
        for (Size k = 0; k < n; ++k)
        {
          seen[k] = products.count(c.peptides[k]) > 0;
          nr_seen += seen[k];
          nr_seen_unique += seen[k] && unique[k];
        }
        for (Size k = 0; k < n; ++k)
        {
          const bool other_unique = nr_unique - unique[k] > 0;
          const Size others_seen = other_unique ? nr_seen_unique - (seen[k] && unique[k]) : nr_seen - seen[k];
          if (others_seen == 0) continue; // the protein was not observed through another peptide in this run
          ++c.trials[k];
          c.successes[k] += seen[k];
        }
      }
      total_trials += std::accumulate(c.trials.begin(), c.trials.end(), Size(0));
      total_successes += std::accumulate(c.successes.begin(), c.successes.end(), Size(0));
    }

    // The observed fraction estimates the emission probability (alpha * d) of a peptide. Shrunk towards the pooled
    // fraction and rescaled to have the mean 'detectability', it gives a detectability relative to alpha.
    const double pooled = total_trials > 0 ? static_cast<double>(total_successes) / static_cast<double>(total_trials) : 0.0;
    std::unordered_map<std::string, TheoreticalPeptides> result;
    for (Size p = 0; p < accessions_and_sequences.size(); ++p)
    {
      const Counts& c = counts[p];
      TheoreticalPeptides& result_peptides = result[accessions_and_sequences[p].first];
      for (Size k = 0; k < c.peptides.size(); ++k)
      {
        double d = detectability;
        const double denominator = static_cast<double>(c.trials[k]) + pseudo_count;
        if (pooled > 0.0 && denominator > 0.0)
        {
          const double emission = (static_cast<double>(c.successes[k]) + pseudo_count * pooled) / denominator;
          d = std::min(1.0, emission * detectability / pooled);
        }
        result_peptides.emplace_back(c.peptides[k], d);
      }
    }
    return result;
  }

  void BayesianProteinInferenceAlgorithm::setIntensityCalibration(
      const std::vector<std::vector<std::pair<std::string, double>>>& reference_runs,
      const std::string& enzyme,
      Size nr_bins)
  {
    intensity_curve_.clear();
    intensity_pooled_fraction_ = 0.0;
    intensity_low_ = 0.0;
    if (reference_runs.empty()) return;
    if (theoretical_peptides_.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "The intensity calibration needs the theoretical peptides: call setTheoreticalPeptides() first.");
    }
    if (nr_bins == 0)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "The intensity calibration needs at least one bin.", "0");
    }
    ProteaseDigestion digestion;
    digestion.setEnzyme(enzyme);
    digestion.setMissedCleavages(0);

    // of how many proteins each theoretical peptide is
    std::unordered_map<std::string, Size> nr_proteins;
    for (const auto& entry : theoretical_peptides_)
    {
      for (const auto& peptide : entry.second) ++nr_proteins[peptide.first];
    }

    // per theoretical peptide of a present protein and run: (A of the protein's other observed peptides, observed)
    std::vector<std::pair<double, double>> points;
    std::vector<std::string_view> pieces;
    std::vector<double> intensity; // per theoretical peptide of a protein: its intensity if observed (0 if unknown), else -1
    for (const auto& run : reference_runs)
    {
      // the highest intensity of each observed cleavage product. Sequences are digested as they are and normalized
      // (I/L) afterwards, as in computeTheoreticalPeptides().
      std::unordered_map<std::string, double> observed;
      for (const auto& [sequence, psm_intensity] : run)
      {
        const double value = std::isfinite(psm_intensity) && psm_intensity > 0.0 ? psm_intensity : 0.0;
        const std::string unmodified = AASequence::fromString(sequence).toUnmodifiedString(); // the pieces point into it
        digestion.digestUnmodified(unmodified, pieces);
        for (const auto& piece : pieces)
        {
          auto [it, inserted] = observed.emplace(normalizedSequence(std::string(piece)), value);
          if (!inserted) it->second = std::max(it->second, value);
        }
      }
      for (const auto& [accession, peptides] : theoretical_peptides_)
      {
        intensity.assign(peptides.size(), -1.0);
        Size nr_unique_observed = 0;
        // the highest intensity (and the peptide it belongs to) and the second highest, to leave a peptide out
        double highest = 0.0, second = 0.0;
        Size highest_index = peptides.size();
        for (Size k = 0; k < peptides.size(); ++k)
        {
          auto it = observed.find(peptides[k].first);
          if (it == observed.end()) continue;
          intensity[k] = it->second;
          nr_unique_observed += nr_proteins[peptides[k].first] == 1;
          if (it->second > highest)
          {
            second = highest;
            highest = it->second;
            highest_index = k;
          }
          else if (it->second > second)
          {
            second = it->second;
          }
        }
        if (nr_unique_observed < 2) continue; // not present in this run
        for (Size k = 0; k < peptides.size(); ++k)
        {
          const double others = k == highest_index ? second : highest;
          if (others <= 0.0) continue; // no intensity of another observed peptide
          points.emplace_back(std::log10(others), intensity[k] >= 0.0 ? 1.0 : 0.0);
        }
      }
    }
    if (points.empty())
    {
      OPENMS_LOG_WARN << "Warning: no protein with at least two observed unique peptides and precursor intensities in"
                         " the reference runs: the detectabilities are not scaled by intensity.\n";
      return;
    }

    // bins of (about) equal size by A, with their mean A and observed fraction. Points with the same A always share a
    // bin: all go to the bin of the first of them (in the order of A alone), so that equal A get one observed fraction
    // and the bins' A strictly increase. Some bins can stay empty and are left out.
    std::sort(points.begin(), points.end());
    const Size n = points.size();
    nr_bins = std::min(nr_bins, n);
    double nr_observed = 0.0;
    for (const auto& point : points) nr_observed += point.second;
    intensity_pooled_fraction_ = nr_observed / static_cast<double>(n);
    std::vector<double> bin_size;
    Size first_of_tie = 0;
    Size current_bin = nr_bins; // none yet
    double sum_a = 0.0, sum_observed = 0.0, size = 0.0;
    for (Size i = 0; i < n; ++i)
    {
      if (i > 0 && points[i].first != points[i - 1].first) first_of_tie = i;
      const Size bin = first_of_tie * nr_bins / n;
      if (bin != current_bin && size > 0.0)
      {
        intensity_curve_.emplace_back(sum_a / size, sum_observed / size);
        bin_size.push_back(size);
        sum_a = sum_observed = size = 0.0;
      }
      current_bin = bin;
      sum_a += points[i].first;
      sum_observed += points[i].second;
      size += 1.0;
    }
    intensity_curve_.emplace_back(sum_a / size, sum_observed / size);
    bin_size.push_back(size);
    nr_bins = intensity_curve_.size();
    // the fractions made non-decreasing in A by isotonic regression (pool adjacent violators, weighted by bin size):
    // the closest non-decreasing fit, with the same mean (unlike a running maximum, which a noisy first bin can lift)
    struct Pool { double sum, weight; Size nr_bins; };
    std::vector<Pool> pools;
    for (Size b = 0; b < nr_bins; ++b)
    {
      pools.push_back({intensity_curve_[b].second * bin_size[b], bin_size[b], 1});
      while (pools.size() > 1 &&
             pools[pools.size() - 2].sum / pools[pools.size() - 2].weight > pools.back().sum / pools.back().weight)
      {
        const Pool last = pools.back();
        pools.pop_back();
        pools.back().sum += last.sum;
        pools.back().weight += last.weight;
        pools.back().nr_bins += last.nr_bins;
      }
    }
    Size b = 0;
    for (const Pool& pool : pools)
    {
      for (Size k = 0; k < pool.nr_bins; ++k) intensity_curve_[b++].second = pool.sum / pool.weight;
    }
    // the 10% quantile of A (linear interpolation)
    const double position = 0.1 * static_cast<double>(n - 1);
    const Size below = static_cast<Size>(position);
    intensity_low_ = points[below].first +
                     (position - static_cast<double>(below)) * (points[std::min(below + 1, n - 1)].first - points[below].first);

    OPENMS_LOG_INFO << "Intensity calibration from " << reference_runs.size() << " reference runs (" << n
                    << " theoretical peptides of present proteins): observed fraction " << intensity_pooled_fraction_
                    << "; log10 intensity -> observed fraction:";
    for (Size b = 0; b < intensity_curve_.size(); ++b)
    {
      OPENMS_LOG_INFO << (b == 0 ? " " : ", ") << intensity_curve_[b].first << " -> " << intensity_curve_[b].second;
    }
    OPENMS_LOG_INFO << "; log10 intensity of proteins without one: " << intensity_low_ << ".\n";
  }

  void BayesianProteinInferenceAlgorithm::inferPosteriorProbabilities_(
      IDBoostGraph& ibg)
  {
    bool use_run_info = param_.getValue("model_parameters:extended_model").toBool();

    ibg.computeConnectedComponents();
    ibg.clusterIndistProteinsAndPeptides();

    // the theoretical peptides, with the detectabilities scaled by the proteins' abundance with an intensity calibration
    std::unordered_map<std::string, TheoreticalPeptides> scaled_peptides;
    if (!intensity_curve_.empty() && !theoretical_peptides_.empty())
    {
      scaled_peptides = theoretical_peptides_;
      double smallest = std::numeric_limits<double>::infinity(), largest = 0.0;
      for (auto& [accession, peptides] : scaled_peptides)
      {
        auto it = protein_log_intensity_.find(accession);
        const double scale = intensityScale_(it == protein_log_intensity_.end() ? intensity_low_ : it->second);
        smallest = std::min(smallest, scale);
        largest = std::max(largest, scale);
        for (auto& peptide : peptides) peptide.second = std::min(1.0, peptide.second * scale);
      }
      OPENMS_LOG_INFO << "Detectabilities scaled by intensity: factors " << smallest << " to " << largest
                      << " (without intensity: " << intensityScale_(intensity_low_) << ").\n";
    }
    const std::unordered_map<std::string, TheoreticalPeptides>& theoretical_peptides =
        scaled_peptides.empty() ? theoretical_peptides_ : scaled_peptides;

    // the unobserved theoretical peptides of each protein: not part of the sequence of one of its PSMs in the graph
    DetectabilityModel unobserved;
    if (!theoretical_peptides.empty())
    {
      if (use_run_info)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Unobserved peptides are not supported with model_parameters:extended_model.");
      }
      Size nr_without = 0, nr_proteins = 0, nr_unobserved = 0, nr_theoretical = 0;
      std::unordered_set<std::string> graph_accessions;
      ibg.applyFunctorOnCCsST([&](IDBoostGraph::Graph& fg)
      {
        IDBoostGraph::Graph::vertex_iterator ui, ui_end;
        for (boost::tie(ui, ui_end) = boost::vertices(fg); ui != ui_end; ++ui)
        {
          if (fg[*ui].which() != 0) continue;
          const ProteinHit* protein = boost::get<ProteinHit*>(fg[*ui]);
          ++nr_proteins;
          graph_accessions.insert(protein->getAccession());
          auto it = theoretical_peptides.find(protein->getAccession());
          if (it == theoretical_peptides.end())
          {
            ++nr_without;
            continue;
          }
          // the sequences of the PSMs below the protein (types only increase from proteins to PSMs)
          std::vector<std::string> observed;
          std::vector<IDBoostGraph::vertex_t> stack{*ui};
          std::set<IDBoostGraph::vertex_t> visited{*ui};
          while (!stack.empty())
          {
            const IDBoostGraph::vertex_t v = stack.back();
            stack.pop_back();
            if (fg[v].which() == 6)
            {
              observed.push_back(normalizedSequence(boost::get<IDBoostGraph::PSM*>(fg[v])->unmodified_sequence));
              continue;
            }
            IDBoostGraph::Graph::adjacency_iterator nb, nb_end;
            for (boost::tie(nb, nb_end) = boost::adjacent_vertices(v, fg); nb != nb_end; ++nb)
            {
              if (fg[*nb].which() > fg[v].which() && visited.insert(*nb).second) stack.push_back(*nb);
            }
          }
          TheoreticalPeptides& missing = unobserved.unobserved[protein];
          for (const auto& peptide : it->second)
          {
            ++nr_theoretical;
            const bool seen = std::any_of(observed.begin(), observed.end(),
              [&peptide](const std::string& seq) { return seq.find(peptide.first) != std::string::npos; });
            if (!seen) missing.push_back(peptide);
          }
          nr_unobserved += missing.size();
        }
      });
      OPENMS_LOG_INFO << "Unobserved peptides: " << nr_unobserved << " of " << nr_theoretical
                      << " theoretical peptides of the proteins.\n";

      // target proteins with theoretical peptides but without PSMs in the graph (decoys recognized by their accession)
      const FalseDiscoveryRate::DecoyStringHelper::Result decoy_string =
          FalseDiscoveryRate::DecoyStringHelper::findDecoyString(ibg.getProteinIDs());
      auto isDecoy = [&decoy_string](const std::string& accession)
      {
        if (!decoy_string.success) return false;
        return decoy_string.is_prefix ? accession.starts_with(decoy_string.name) : accession.ends_with(decoy_string.name);
      };
      std::unordered_set<std::string> graph_peptides;
      for (const auto& accession : graph_accessions)
      {
        auto it = theoretical_peptides.find(accession);
        if (it == theoretical_peptides.end()) continue;
        for (const auto& peptide : it->second) graph_peptides.insert(peptide.first);
      }
      std::unordered_set<std::string> outside_peptides;
      for (const auto& [accession, peptides] : theoretical_peptides)
      {
        if (graph_accessions.count(accession) > 0 || isDecoy(accession)) continue;
        std::vector<double>& d = unobserved.outside.emplace_back();
        for (const auto& peptide : peptides)
        {
          d.push_back(peptide.second);
          if (graph_peptides.count(peptide.first) == 0) outside_peptides.insert(peptide.first);
        }
      }
      unobserved.nr_outside_peptides = outside_peptides.size();
      if (nr_without > 0)
      {
        OPENMS_LOG_WARN << "Warning: " << nr_without << " of " << nr_proteins << " proteins have no theoretical"
                           " peptides; their unobserved peptides are not modelled (which favours them).\n";
      }
    }
    for (const auto& entry : theoretical_peptides)
    {
      for (const auto& peptide : entry.second)
      {
        // a shared peptide may have different detectabilities in its proteins: take the largest (order-independent)
        auto [it, inserted] = unobserved.by_sequence.emplace(peptide.first, peptide.second);
        if (!inserted) it->second = std::max(it->second, peptide.second);
      }
    }
    const DetectabilityModel* unobserved_ptr = theoretical_peptides.empty() ? nullptr : &unobserved;

    vector<double> gamma_search;
    vector<double> beta_search;
    vector<double> alpha_search;
    GridSearch<double,double,double> gs = initGridSearchFromParams_(alpha_search, beta_search, gamma_search);

    std::array<size_t, 3> bestParams{{0, 0, 0}};

    //Save initial settings and deactivate certain features to save time during grid search and to not
    // interfere with later runs.
    // TODO We could think about optimizing PSM FDR as another goal though.
    bool update_PSM_probabilities = param_.getValue("update_PSM_probabilities").toBool();
    param_.setValue("update_PSM_probabilities","false");

    bool annotate_group_posteriors = param_.getValue("annotate_group_probabilities").toBool();
    // during grid search we evaluate on single protein-level
    param_.setValue("annotate_group_probabilities","false");

    //TODO run grid search on reduced graph? Then make sure, untouched protein/peps do not affect evaluation results.
    //TODO if not, think about storing results temporary (file? mem?) and only keep the best in the end
    //TODO think about running grid search on the small CCs only (maybe it's enough)
    if (gs.getNrCombos() > 1)
    {
      OPENMS_LOG_INFO << "Testing " << gs.getNrCombos() << " param combinations.\n";
      if (param_.getValue("param_optimize:objective").toString() == "marginal_likelihood")
      {
        if (pNormFromParam(param_) != 1.0)
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "param_optimize:objective 'marginal_likelihood' needs sum-product inference (loopy_belief_propagation:p_norm_inference 1).");
        }
        // the evidence is computed by enumeration: on the components that are small enough
        const int max_proteins = param_.getValue("exact_inference:max_proteins");
        if (max_proteins == 0)
        {
          param_.setValue("exact_inference:max_proteins", 16);
        }
        double best = gs.evaluate(GridSearchEvaluator(param_, ibg, debug_lvl_, unobserved_ptr), -std::numeric_limits<double>::infinity(), bestParams);
        param_.setValue("exact_inference:max_proteins", max_proteins);
        if (!std::isfinite(best))
        {
          OPENMS_LOG_WARN << "Warning: no connected component was small enough to compute the marginal likelihood."
                             " Using the first parameter combination.\n";
        }
      }
      else
      {
        gs.evaluate(GridSearchEvaluator(param_, ibg, debug_lvl_, unobserved_ptr), -1.0, bestParams);
      }
    }
    else
    {
      OPENMS_LOG_INFO << "Only one combination specified: Skipping grid search.\n";
    }

    double bestGamma = gamma_search[bestParams[2]];
    double bestBeta = beta_search[bestParams[1]];
    double bestAlpha = alpha_search[bestParams[0]];
    OPENMS_LOG_INFO << "Best params found at a=" << bestAlpha << ", b=" << bestBeta << ", g=" << bestGamma << '\n';
    OPENMS_LOG_INFO << "Running with best parameters:\n";
    param_.setValue("model_parameters:prot_prior", bestGamma);
    param_.setValue("model_parameters:pep_emission", bestAlpha);
    param_.setValue("model_parameters:pep_spurious_emission", bestBeta);
    // Reset original values for those two options
    param_.setValue("update_PSM_probabilities", update_PSM_probabilities ? "true" : "false");
    param_.setValue("annotate_group_probabilities", annotate_group_posteriors ? "true" : "false");

    if (!use_run_info)
    {
      GraphInferenceFunctor gif {param_, debug_lvl_, nullptr, unobserved_ptr};
      ibg.applyFunctorOnCCs(gif);
    }
    else
    {
      //TODO under construction
      ExtendedGraphInferenceFunctor gif {param_};
      ibg.applyFunctorOnCCs(gif);
    }

    //uses the existing protein group nodes in the graph
    ibg.annotateIndistProteins(true);
  }

  GridSearch<double,double,double> BayesianProteinInferenceAlgorithm::initGridSearchFromParams_(
      vector<double>& alpha_search,
      vector<double>& beta_search,
      vector<double>& gamma_search
      )
  {
    // Do not expand gamma_search when user_defined_priors is on. Would be unused.
    double alpha = param_.getValue("model_parameters:pep_emission");
    double beta = param_.getValue("model_parameters:pep_spurious_emission");
    double gamma = param_.getValue("model_parameters:prot_prior");

    // values outside [0,1] (e.g. the default -1) request a search over the given defaults
    auto searchValues = [](double value, std::vector<double> defaults)
    {
      return (value > 1.0 || value < 0.0) ? defaults : std::vector<double>{value};
    };
    gamma_search = searchValues(gamma, {0.2, 0.5, 0.7});
    beta_search = searchValues(beta, {0.01, 0.2, 0.4});
    alpha_search = searchValues(alpha, {0.1, 0.25, 0.5, 0.65, 0.8});

    return GridSearch<double,double,double>{alpha_search, beta_search, gamma_search};
  }

  void BayesianProteinInferenceAlgorithm::inferPosteriorProbabilities(
      std::vector<ProteinIdentification>& proteinIDs,
      PeptideIdentificationList& peptideIDs,
      bool greedy_group_resolution,
      std::optional<const ExperimentalDesign> exp_des)
  {
    //TODO actually loop over all proteinID runs.
    if (proteinIDs.size() > 1)
    {
      OPENMS_LOG_WARN << "Warning: more than one protein identification run provided for inference. Only "
                         "the first will be processed for now.\n";
    }

    // groups will be reannotated
    proteinIDs[0].getIndistinguishableProteins().clear();

    bool use_run_info = param_.getValue("model_parameters:extended_model").toBool();

    // before the PSMs are filtered: the PEPs were computed on all of them
    estimatePepPrior_([&peptideIDs](const auto& add) { for (const auto& id : peptideIDs) add(id); });

    //TODO BIG filtering needs to account for run info if only a subset is to be processed!
    std::for_each(peptideIDs.begin(), peptideIDs.end(), checkConvertAndFilterPepHits_);
    IDFilter::removeEmptyIdentifications(peptideIDs);
    collectProteinIntensities_([&peptideIDs](const auto& add) { for (const auto& id : peptideIDs) add(id); });

    Size nr_top_psms = static_cast<Size>(param_.getValue("top_PSMs"));
    bool keep_all_psms = param_.getValue("keep_best_PSM_only").toString() == "false";

    //TODO actually if we just want to use replicate information, we can still filter for best per run,
    // but the extended model is currently coupled to multiple charge and mod states (which would be removed)
    if (!use_run_info)
    {
      if (!keep_all_psms)
      {
        IDFilter::keepBestPerPeptidePerRun(proteinIDs, peptideIDs, true,
                                           true, static_cast<unsigned int>(nr_top_psms));
        IDFilter::removeEmptyIdentifications(peptideIDs);
      }
      else
      {
        IDFilter::annotateBestPerPeptidePerRun(proteinIDs, peptideIDs, true,
                                           true, static_cast<unsigned int>(nr_top_psms));
      }
    }

    IDFilter::removeUnreferencedProteins(proteinIDs, peptideIDs);

    FalseDiscoveryRate pepFDR;
    Param p = pepFDR.getParameters();

    // I think it is best to always use the best PSM only for comparing PSM FDR before-after
    // since inference might change the ranking.
    p.setValue("use_all_hits", "false");
    pepFDR.setParameters(p);

    bool user_defined_priors = param_.getValue("user_defined_priors").toBool();
    resetProteinScores_(proteinIDs[0], user_defined_priors);

    if (!keep_all_psms)
      OPENMS_LOG_INFO << "Peptide FDR AUC before protein inference: " << pepFDR.rocN(peptideIDs, 0, proteinIDs[0].getIdentifier()) << '\n';

    setScoreTypeAndSettings_(proteinIDs[0]);
    IDBoostGraph ibg(proteinIDs[0], peptideIDs, nr_top_psms, use_run_info, keep_all_psms, exp_des);
    inferPosteriorProbabilities_(ibg);
    if (greedy_group_resolution) ibg.resolveGraphPeptideCentric(true);
    proteinIDs[0].fillIndistinguishableGroupsWithSingletons();

    if (!keep_all_psms)
      OPENMS_LOG_INFO << "Peptide FDR AUC after protein inference: " << pepFDR.rocN(peptideIDs, 0, proteinIDs[0].getIdentifier()) << '\n';
  }

  void BayesianProteinInferenceAlgorithm::resetProteinScores_(ProteinIdentification& protein_id, bool keep_old_as_prior)
  {
    for (auto& prot_hit : protein_id.getHits())
    {
      // Save current scores as priors if requested
      if (keep_old_as_prior) prot_hit.setMetaValue("Prior", prot_hit.getScore());
      prot_hit.setScore(0.);
    }
  }

}
