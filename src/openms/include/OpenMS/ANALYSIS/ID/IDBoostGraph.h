// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <deque>
#include <functional>
#include <limits>
#include <queue>
#include <set>
#include <unordered_map>
#include <vector>

#include <boost/blank.hpp>
#include <boost/serialization/strong_typedef.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/depth_first_search.hpp>
#include <boost/graph/properties.hpp>
#include <boost/variant.hpp>
#include <boost/variant/detail/hash_variant.hpp>
#include <boost/variant/static_visitor.hpp>

namespace OpenMS
{
  class ConsensusMap;
  struct ScoreToTgtDecLabelPairs;

  namespace Internal
  {

  /**
   @brief Creates and maintains a boost graph based on the OpenMS ID datastructures

   For finding connected components and applying functions to them.
   Currently assumes that all PeptideIdentifications are from the ProteinID run that is given.
   Please make sure this is right.
   VERY IMPORTANT NOTE: If you add Visitors here, make sure they do not touch members of the
   underlying ID objects that are responsible for the graph structure. E.g. the (protein/peptide)_hits vectors
   or the lists in ProteinGroups. You can set information like scores or metavalues, though.

   @ingroup Analysis_ID
   */
   //TODO Add OPENMS_DLLAPI everywhere
  class OPENMS_DLLAPI IDBoostGraph
  {

  public:

    // boost has a weird extra semicolon in their strong typedef
    #ifdef __clang__
    #pragma clang diagnostic push
    #pragma clang diagnostic ignored "-Wextra-semi"
    #endif

    /// placeholder for peptides with the same parent proteins or protein groups
    BOOST_STRONG_TYPEDEF(boost::blank, PeptideCluster);

    /// indistinguishable protein groups (size, nr targets, score)
    struct ProteinGroup
    {
      int size = 0;
      int tgts = 0;
      double score = 0.;
    };

    /// an (currently unmodified) peptide sequence
    BOOST_STRONG_TYPEDEF(std::string, Peptide);

    /// in which run a PSM was observed
    BOOST_STRONG_TYPEDEF(Size, RunIndex);

    /// in which charge state a PSM was observed
    BOOST_STRONG_TYPEDEF(int, Charge);

    #ifdef __clang__
    #pragma clang diagnostic pop
    #endif

    /**
      @brief A PSM of the graph: the values that inference reads and changes, and the hit or match it stands for

      Inference changes the score (to a posterior) and, during group resolution, the protein accessions. The peptide hit
      of a graph on peptide identifications gets these changes right away; the match of a graph on identification data
      gets them with applyToIdentificationData().
    */
    struct PSM
    {
      double score = 0.0;              ///< the main score, e.g. a posterior (error) probability
      std::optional<bool> target;      ///< whether it counts as target (also target+decoy); none if not annotated
      std::string sequence;            ///< the (modified) peptide sequence
      std::string unmodified_sequence; ///< the peptide sequence without modifications
      int charge = 0;
      std::vector<std::string> accessions; ///< the protein accession of each of its sequence evidences
      PeptideHit* hit = nullptr;       ///< the peptide hit it stands for, if any
      std::optional<IdentificationData::MatchReference> match; ///< the match it stands for, if any
    };

    //typedefs
    //TODO rename ProteinGroup type since it collides with the actual OpenMS ProteinGroup
    typedef boost::variant<ProteinHit*, ProteinGroup, PeptideCluster, Peptide, RunIndex, Charge, PSM*> IDPointer;
    //TODO check the impact of different data structures to store nodes/edges
    // Directed graphs would make the internal computations much easier (less in/out edge checking) but boost
    // does not allow computation of "non-strongly" connected components for directed graphs, which is what we would
    // need. We can think about after/while copying to CCs, to insert it into a directed graph!
    typedef boost::adjacency_list <boost::setS, boost::vecS, boost::undirectedS, IDPointer> Graph;
    typedef std::vector<Graph> Graphs;

    typedef boost::graph_traits<Graph>::vertex_descriptor vertex_t;


    /// A boost dfs visitor that copies connected components into a vector of graphs
    class dfs_ccsplit_visitor:
        public boost::default_dfs_visitor
    {
    public:
      /// @param[in] vgs the vector to append the connected components to
      /// @param[in] nr_vertices number of vertices of the graph to be split
      dfs_ccsplit_visitor(Graphs& vgs, std::size_t nr_vertices)
          :  gs(vgs), m(nr_vertices, unmapped())
      {}

      template < typename Vertex, typename Graph >
      void start_vertex(Vertex u, const Graph & tg)
      {
        gs.emplace_back();
        m[u] = boost::add_vertex(tg[u], gs.back());
      }

      template < typename Edge, typename Graph >
      void examine_edge(Edge e, const Graph & tg)
      {
        vertex_t& target = m[e.m_target];
        if (target == unmapped())
        {
          target = boost::add_vertex(tg[e.m_target], gs.back());
        }

        boost::add_edge(m[e.m_source], target, gs.back());
      }

      Graphs& gs;
      /// A mapping from old node id (dense, since vertices are stored in a vecS) to new node id
      /// to not duplicate existing ones in the new graph
      std::vector<vertex_t> m;

    private:
      static constexpr vertex_t unmapped() { return std::numeric_limits<vertex_t>::max(); }
    };

    /// @brief Visits nodes in the boost graph (either ptrs to an ID Object or some lightweight surrogates)
    /// and depending on their type gets the score (usually the posterior) plus if it is a decoy or a target.
    /// @throw Exception::MissingInformation if a hit's target/decoy status is unknown (the
    ///        "target_decoy" meta value is not set; run PeptideIndexer first). Previously a
    ///        missing value was silently misclassified as a decoy.
    class GetScoreTgTVisitor:
    public boost::static_visitor<std::pair<double,bool>>
        {
        public:

          std::pair<double,bool> operator()(PSM* pep) const
          {
            if (! pep->target)
            {
              throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                "PeptideHit lacks the 'target_decoy' meta value (run PeptideIndexer first); cannot compute FDR.");
            }
            // TARGET_DECOY counts as target, consistent with FalseDiscoveryRate
            return {pep->score, *pep->target};
          }

          std::pair<double,bool> operator()(ProteinHit* prot) const
          {
            return {prot->getScore(), isTargetOrThrow(prot)};
          }

          /// Returns true for a target ProteinHit, false for a decoy (or target+decoy).
          /// @throw Exception::MissingInformation if the target/decoy status is unknown
          static bool isTargetOrThrow(const ProteinHit* prot)
          {
            const ProteinHit::TargetDecoyType td = prot->getTargetDecoyType();
            if (td == ProteinHit::TargetDecoyType::UNKNOWN)
            {
              throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                "ProteinHit lacks the 'target_decoy' meta value (run PeptideIndexer first); cannot compute FDR.");
            }
            return td == ProteinHit::TargetDecoyType::TARGET;
          }

          std::pair<double,bool> operator()(ProteinGroup& pg) const
          {
            return {pg.score, pg.tgts > 0};
          }

          // Everything else, do nothing for now
          template <class T>
          std::pair<double,bool> operator()(T& /*any node type*/) const
          {
            return {-1.0, false};
          }
    };

    /// Constructors
    IDBoostGraph(ProteinIdentification& proteins,
                PeptideIdentificationList& idedSpectra,
                Size use_top_psms,
                bool best_psms_annotated);

    /**
      @brief Graph of @p proteins and the identifications of @p cmap: those that its consensus features link (once per
      feature, in the order of the features) and, with @p use_unassigned_ids, the unassigned ones

      The identifications of @p cmap must be in one protein run (see IdentificationDataAdapter::pooledInferenceResult()),
      whose proteins @p proteins are. A PSM stands for a match of an identification: of each, its first @p use_top_psms
      matches (0: all), with @p best_psms_annotated only those whose meta value "best_per_peptide" is set. The scores
      are those of the primary score of the runs. applyToIdentificationData() takes what inference changed back to the
      matches.
    */
    IDBoostGraph(ProteinIdentification& proteins,
                const ConsensusMap& cmap,
                Size use_top_psms,
                bool use_unassigned_ids,
                bool best_psms_annotated);

    /// The PSMs refer to the graph's own records, so a graph is not copied
    IDBoostGraph(const IDBoostGraph&) = delete;
    IDBoostGraph& operator=(const IDBoostGraph&) = delete;

    /**
      @brief Take what inference changed in the PSMs of a graph on identification data back to their matches in @p data

      A match keeps the sequence evidence of the proteins that one of its PSMs still refers to (see
      resolveGraphPeptideCentric()). PSMs that stand for peptide hits are skipped: those already have the changes.
    */
    void applyToIdentificationData(IdentificationData& data) const;

    /// Do sth on connected components single threaded (your functor object has to inherit from std::function or be a lambda)
    void applyFunctorOnCCsST(const std::function<void(Graph&)>& functor);

    /// Add intermediate nodes to the graph that represent indist. protein groups and peptides with the same parents
    /// this will save computation time and oscillations later on.
    void clusterIndistProteinsAndPeptides();

    /// Annotate indistinguishable proteins by adding the groups to the underlying
    /// ProteinIdentification::ProteinGroups object.
    /// This has no effect on the graph itself.
    /// @pre Graph must contain ProteinGroup nodes (e.g. with clusterIndistProteinsAndPeptides).
    /// Otherwise it does nothing and you should use calculateAndAnnotateIndistProteins instead.
    /// @param[in] addSingletons if you want to annotate groups with just one protein entry
    void annotateIndistProteins(bool addSingletons = true);

    /// Annotate indistinguishable proteins by adding the groups to the underlying
    /// ProteinIdentification::ProteinGroups object. This has no effect on the graph itself.
    /// @param[in] addSingletons if you want to annotate groups with just one protein entry
    void calculateAndAnnotateIndistProteins(bool addSingletons = true);

    /// Splits the initialized graph into connected components and clears it.
    void computeConnectedComponents();

    /// @todo untested
    /// Removes all edges from a peptide (and its PSMs) to its parent protein groups (and its proteins)
    /// except for the best protein group.
    /// @pre Graph must contain PeptideCluster nodes (e.g. with clusterIndistProteinsAndPeptides).
    /// @param[in] removeAssociationsInData Also removes the corresponding PeptideEvidences in the underlying
    ///     ID data structure. Only deactivate if you know what you are doing.
    /// @throws Exception::MissingInformation if a protein hit has no target/decoy annotation.
    /// @throws Exception::InvalidValue if a protein hit has an unsupported target/decoy annotation.
    void resolveGraphPeptideCentric(bool removeAssociationsInData = true);



    /// Zero means the graph was not split yet
    Size getNrConnectedComponents();

    /// @brief Returns a specific connected component of the graph as a graph itself
    /// @param[in] cc the index of the component
    /// @return the component as graph
    const Graph& getComponent(Size cc);

    /// @brief Searches for all upstream nodes from a (set of) start nodes that are lower
    ///    or equal than a given level. The ordering is the same as in the IDPointer variant typedef.
    /// @param[in] q a queue of start nodes
    /// @param[in] graph the graph to look in (q has to be part of it)
    /// @param[in] lvl the level to start reporting from
    /// @param[in] stop_at_first do you want to stop at the first node <= lvl or also report its
    ///    upstream "predecessors"
    /// @param[in] result vector of reported nodes
    void getUpstreamNodesNonRecursive(std::queue<vertex_t>& q, const Graph& graph, int lvl,
                                      bool stop_at_first, std::vector<vertex_t>& result);

    /// @brief Searches for all downstream nodes from a (set of) start nodes that are higher
    ///    or equal than a given level. The ordering is the same as in the IDPointer variant typedef.
    /// @param[in] q a queue of start nodes
    /// @param[in] graph the graph to look in (q has to be part of it)
    /// @param[in] lvl the level to start reporting from
    /// @param[in] stop_at_first do you want to stop at the first node >= lvl or also report its
    ///    upstream "predecessors"
    /// @param[in] result vector of reported nodes
    void getDownstreamNodesNonRecursive(std::queue<vertex_t>& q, const Graph& graph, int lvl,
                                        bool stop_at_first, std::vector<vertex_t>& result);

    /// Gets the scores from the proteins included in the graph.
    /// The difference to querying the underlying ProteinIdentification structure is that not all
    /// proteins might be included in the graph due to using only the best psm per peptide
    void getProteinScores_(ScoreToTgtDecLabelPairs& scores_and_tgt);

  private:

    ProteinIdentification& protIDs_;

    /// the PSMs that the vertices refer to (a deque, so that they stay in place)
    std::deque<PSM> psms_;

    /* ----------------  Either of them is used, preferably second  --------------- */
    /// the initial boost Graph (will be cleared when split into CCs)
    Graph g;

    /// the Graph split into connected components
    Graphs ccs_;
    /* ---------------------------------------------------------------------------- */


    /// helper function to add a vertex if it is not present yet, otherwise return the present one
    /// needs a temporary filled vertex_map that is modifiable
    vertex_t addVertexWithLookup_(const IDPointer& ptr, std::unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>>& vertex_map);

    /// Applies @p functor on the full graph (if not split yet) or on every connected component (in parallel),
    /// with progress logging under @p progress_label.
    /// @throw Exception::MissingInformation if the graph is empty
    void applyOnGraphOrCCs_(const std::function<void(Graph&)>& functor, const std::string& progress_label);


    /// internal function to annotate the underlying ID structures based on the given Graph
    void annotateIndistProteins_(const Graph& fg, bool addSingletons);
    void calculateAndAnnotateIndistProteins_(const Graph& fg, bool addSingletons);

    /// Initialize and store the graph
    /// IMPORTANT: Once the graph is built, editing members like (protein/peptide)_hits_ will invalidate it!
    /// @param[in] proteins ProteinIdentification object storing IDs and groups
    /// @param[in] idedSpectra vector of ProteinIdentifications with links to the proteins and PSMs in its PeptideHits
    /// @param[in] use_top_psms Nr of top PSMs used per spectrum (<= 0 means all)
    /// @param[in] best_psms_annotated Are the PSMs annotated with the "best_per_peptide" meta value. Otherwise all are
    ///  taken into account.
    /// @todo we could include building the graph in important "main" functions like inferPosteriors
    /// to make the methods safer, but it is also nice to be able to reuse the graph
    void buildGraph_(ProteinIdentification& proteins,
                    PeptideIdentificationList& idedSpectra,
                    Size use_top_psms,
                    bool best_psms_annotated = false);

    /// The graph on the identifications of @p cmap (see the constructor)
    void buildGraph_(ProteinIdentification& proteins,
                    const ConsensusMap& cmap,
                    Size use_top_psms,
                    bool use_unassigned_ids,
                    bool best_psms_annotated);

    /// Used during building
    void addPeptideIDWithAssociatedProteins_(
        PeptideIdentification& spectrum,
        std::unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>>& vertex_map,
        const std::unordered_map<std::string, ProteinHit*>& accession_map,
        Size use_top_psms,
        bool best_psms_annotated);

    /// Add @p psm as a vertex with edges to the proteins of its accessions
    void addPSMWithAssociatedProteins_(
        PSM&& psm,
        std::unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>>& vertex_map,
        const std::unordered_map<std::string, ProteinHit*>& accession_map);


    /// see equivalent public method
    void resolveGraphPeptideCentric_(Graph& fg, bool removeAssociationsInData);
  };

    bool operator==(const IDBoostGraph::ProteinGroup& lhs, const IDBoostGraph::ProteinGroup& rhs);
  } //namespace Internal
} //namespace OpenMS
