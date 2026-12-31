// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/IDBoostGraph.h>

#include <OpenMS/ANALYSIS/ID/IDScoreGetterSetter.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/KERNEL/ConsensusMap.h>

#include <ostream>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS;
using namespace std;
using Internal::IDBoostGraph;

//TODO go through the vectors and see if we can preallocate some.
namespace OpenMS
{

  namespace
  {
    bool isTargetProteinOrThrow_(const ProteinHit* ph)
    {
      return IDBoostGraph::GetScoreTgTVisitor::isTargetOrThrow(ph);
    }

    /// The PSM of a peptide hit
    IDBoostGraph::PSM psmOfHit(PeptideHit& hit)
    {
      IDBoostGraph::PSM psm;
      psm.score = hit.getScore();
      // unknown without the meta value and if it is empty, as in files of older versions (getTargetDecoyType() would throw)
      if (! hit.getMetaValue("target_decoy", "").toString().empty()) psm.target = hit.getTargetDecoyType() != PeptideHit::TargetDecoyType::DECOY;
      psm.sequence = hit.getSequence().toString();
      psm.unmodified_sequence = hit.getSequence().toUnmodifiedString();
      psm.charge = hit.getCharge();
      for (const auto& evidence : hit.getPeptideEvidences()) psm.accessions.push_back(evidence.getProteinAccession());
      psm.hit = &hit;
      return psm;
    }

    /// The PSM of a match, with the value of the primary score of its run
    IDBoostGraph::PSM psmOfMatch(const IdentificationData::Run& run, const IdentificationData::Match& match)
    {
      IDBoostGraph::PSM psm;
      psm.score = *run.getScore(match.getId(), *run.getPrimaryScore());
      if (match.target_decoy != IdentificationData::TargetDecoy::UNKNOWN) psm.target = match.target_decoy != IdentificationData::TargetDecoy::DECOY;
      const AASequence sequence = AASequence::fromString(match.representation);
      psm.sequence = sequence.toString();
      psm.unmodified_sequence = sequence.toUnmodifiedString();
      psm.charge = match.charge;
      for (const auto& evidence : match.sequence_evidence) psm.accessions.push_back(evidence.accession);
      psm.match = IdentificationData::MatchReference {run.getUuid(), match.getId()};
      return psm;
    }

    /// Validate target/decoy annotations before entering code that may run in an OpenMP region,
    /// where exceptions cannot safely propagate back to the caller.
    void validateTargetDecoyAnnotations_(const IDBoostGraph::Graph& graph)
    {
      IDBoostGraph::Graph::vertex_iterator vertex_it, vertex_end;
      boost::tie(vertex_it, vertex_end) = boost::vertices(graph);
      for (; vertex_it != vertex_end; ++vertex_it)
      {
        if (graph[*vertex_it].which() == 0) // protein
        {
          isTargetProteinOrThrow_(boost::get<ProteinHit*>(graph[*vertex_it]));
        }
      }
    }
  }

  /// Hasher for sets of uints using boost::hash_range
  struct MyUIntSetHasher
  {
  public:
    size_t operator()(const set<IDBoostGraph::vertex_t>& s) const
        {
          return boost::hash_range(s.begin(), s.end());
        }
  };

  namespace
  {
    using Graph = IDBoostGraph::Graph;
    using vertex_t = IDBoostGraph::vertex_t;
    /// maps a set of nodes to the set of nodes that share it as neighbors
    using NodeSetClusters = unordered_map<set<vertex_t>, set<vertex_t>, MyUIntSetHasher>;

    /// Clusters the nodes of @p fg with a level in [@p min_level, @p max_level] by their set of neighbors
    /// with a level in [@p min_nb_level, @p max_nb_level].
    /// Levels are the indices of the IDBoostGraph::IDPointer variant (0 = protein, ..., 6 = PSM).
    NodeSetClusters clusterNodesByNeighbors(const Graph& fg, int min_level, int max_level, int min_nb_level, int max_nb_level)
    {
      NodeSetClusters clusters;
      Graph::vertex_iterator ui, ui_end;
      boost::tie(ui, ui_end) = boost::vertices(fg);
      for (; ui != ui_end; ++ui)
      {
        const int level = fg[*ui].which();
        if (level < min_level || level > max_level) continue;

        //TODO assert that there is at least one neighbor! Eg. Require IDFilter removeUnmatched before.
        set<vertex_t> neighbors;
        Graph::adjacency_iterator adjIt, adjIt_end;
        boost::tie(adjIt, adjIt_end) = boost::adjacent_vertices(*ui, fg);
        for (; adjIt != adjIt_end; ++adjIt)
        {
          const int nb_level = fg[*adjIt].which();
          if (nb_level >= min_nb_level && nb_level <= max_nb_level)
          {
            neighbors.insert(*adjIt);
          }
        }
        clusters.try_emplace(std::move(neighbors)).first->second.insert(*ui);
      }
      return clusters;
    }

    /// Indistinguishable proteins: proteins (level 0) clustered by their child peptides (level >= 3).
    /// Must be called before protein group nodes are added.
    NodeSetClusters clusterProteinsByChildPeptides(const Graph& fg)
    {
      return clusterNodesByNeighbors(fg, 0, 0, 3, 6);
    }

    /// Adds a ProteinGroup node for each cluster of more than one indistinguishable protein
    /// and routes the protein->peptide edges through it. Also fills size, number of targets and score of the group
    /// node (throws if a protein lacks target/decoy info).
    void addProteinGroupNodes(Graph& fg, const NodeSetClusters& indistProteins)
    {
      for (auto const& pepsToGrps : indistProteins)
      {
        if (pepsToGrps.second.size() <= 1)
          continue;

        //We can't point to protein groups while we fill them. Pointers invalidate in growing vectors.
        auto grpVID = boost::add_vertex(IDBoostGraph::ProteinGroup{}, fg);
        int nr_targets = 0;
        for (auto const &proteinVID : pepsToGrps.second)
        {
          //check if decoy to count the decoys
          if (isTargetProteinOrThrow_(boost::get<ProteinHit*>(fg[proteinVID]))) nr_targets++;
          boost::add_edge(proteinVID, grpVID, fg);
          for (auto const &pepVID : pepsToGrps.first)
          {
            boost::remove_edge(proteinVID, pepVID, fg);
          }
        }
        for (auto const &pepVID : pepsToGrps.first)
        {
          boost::add_edge(grpVID, pepVID, fg);
        }
        IDBoostGraph::ProteinGroup& pgnode = boost::get<IDBoostGraph::ProteinGroup&>(fg[grpVID]);
        pgnode.size = pepsToGrps.second.size();
        pgnode.tgts = nr_targets;
        // take score of any protein. They should be the same.
        pgnode.score = boost::get<ProteinHit*>(fg[*pepsToGrps.second.begin()])->getScore();
      }
    }

    /// Clusters the PSM nodes (level 6) by their parents (proteins or protein groups, level <= 1),
    /// adds a PeptideCluster node for each cluster with more than one parent and routes the
    /// parent->peptide edges through it.
    void addPeptideClusterNodes(Graph& fg)
    {
      // maps the parent (protein) set to peptides that have the same
      const NodeSetClusters pepClusters = clusterNodesByNeighbors(fg, 6, 6, 0, 1);

      // we add an edge from protein to pepCluster and from pepCluster to peptides
      // peptides can use the same info from there.
      for (auto const& protsToPepClusters : pepClusters)
      {
        if (protsToPepClusters.first.size() <= 1)
          continue;
        auto pcVID = boost::add_vertex(IDBoostGraph::PeptideCluster{}, fg);
        for (auto const& pgVID : protsToPepClusters.first)
        {
          boost::add_edge(pgVID, pcVID, fg);
          for (auto const& peptideVID : protsToPepClusters.second)
          {
            boost::remove_edge(pgVID, peptideVID, fg);
          }
        }
        for (auto const& peptideVID : protsToPepClusters.second)
        {
          boost::add_edge(pcVID, peptideVID, fg);
        }
      }
    }

    unordered_map<string, ProteinHit*> buildAccessionMap(ProteinIdentification& proteins)
    {
      unordered_map<string, ProteinHit*> accession_map;
      accession_map.reserve(proteins.getHits().size());
      for (auto& prot : proteins.getHits())
      {
        accession_map[prot.getAccession()] = &prot;
      }
      return accession_map;
    }

    /// Calls @p f on every PeptideIdentification of run @p run_id in @p ids, with progress logging
    template <typename F>
    void forEachPeptideIDOfRun(PeptideIdentificationList& ids, const string& run_id, const string& progress_label, F&& f)
    {
      ProgressLogger pl;
      pl.setLogType(ProgressLogger::CMD);
      pl.startProgress(0, ids.size(), progress_label);
      for (auto& id : ids)
      {
        if (id.getIdentifier() == run_id) f(id);
        pl.nextProgress();
      }
      pl.endProgress();
    }

    /// Calls @p f on every identification that the features of @p cmap link (once per feature, in the order of the
    /// features) and (if @p use_unassigned_ids) on its unassigned ones, with progress logging
    template <typename F>
    void forEachIdentification(const ConsensusMap& cmap, bool use_unassigned_ids, const string& progress_label, F&& f)
    {
      const IdentificationData& data = cmap.getIdentificationData();
      std::vector<IdentificationData::QueryMatches> unassigned;
      if (use_unassigned_ids) unassigned = cmap.getUnassignedIdentifications();
      ProgressLogger pl;
      pl.setLogType(ProgressLogger::CMD);
      pl.startProgress(0, cmap.size() + unassigned.size(), progress_label);
      for (const auto& feature : cmap)
      {
        for (const auto& identification : feature.getLinkedIdentifications(data))
        {
          f(identification);
        }
        pl.nextProgress();
      }
      for (const auto& identification : unassigned)
      {
        f(identification);
        pl.nextProgress();
      }
      pl.endProgress();
    }
  }

  IDBoostGraph::IDBoostGraph(ProteinIdentification& proteins,
                             PeptideIdentificationList& idedSpectra,
                             Size use_top_psms,
                             bool best_psms_annotated):
      protIDs_(proteins)
  {
    OPENMS_LOG_INFO << "Building graph on " << idedSpectra.size() << " spectra and " << proteins.getHits().size() << " proteins." << std::endl;
    buildGraph_(proteins, idedSpectra, use_top_psms, best_psms_annotated);
  }

  IDBoostGraph::IDBoostGraph(ProteinIdentification& proteins,
                             const ConsensusMap& cmap,
                             Size use_top_psms,
                             bool use_unassigned_ids,
                             bool best_psms_annotated):
      protIDs_(proteins)
  {
    OPENMS_LOG_INFO << "Building graph on " << cmap.size() << " features, " << cmap.getUnassignedIdentifications().size() <<
    " unassigned spectra (if chosen) and " << proteins.getHits().size() << " proteins." << std::endl;
    buildGraph_(proteins, cmap, use_top_psms, use_unassigned_ids, best_psms_annotated);
  }

  void IDBoostGraph::applyToIdentificationData(IdentificationData& data) const
  {
    std::map<IdentificationData::MatchReference, std::set<std::string>> accessions; // of all PSMs of a match
    for (const auto& psm : psms_)
    {
      if (psm.match) accessions[*psm.match].insert(psm.accessions.begin(), psm.accessions.end());
    }
    if (accessions.empty()) return;
    for (const auto& current : data.getRuns())
    {
      std::vector<std::pair<IdentificationData::MatchId, IdentificationData::MatchData>> edits;
      for (const auto& source : current.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches())
          {
            const auto found = accessions.find({current.getUuid(), match.getId()});
            if (found == accessions.end()) continue;
            IdentificationData::MatchData edited = match.getData();
            std::erase_if(edited.sequence_evidence, [&](const IdentificationData::SequenceEvidence& evidence) { return !found->second.contains(evidence.accession); });
            if (edited.sequence_evidence.size() != match.sequence_evidence.size()) edits.emplace_back(match.getId(), std::move(edited));
          }
      if (edits.empty()) continue;
      auto& run = data.getRun(current.getIdentifier());
      for (const auto& [id, edited] : edits) run.replaceMatch(id, edited);
    }
  }

  void IDBoostGraph::addPeptideIDWithAssociatedProteins_(
      PeptideIdentification& spectrum,
      unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>>& vertex_map,
      const unordered_map<string, ProteinHit*>& accession_map,
      Size use_top_psms,
      bool best_psms_annotated)
  {
    //TODO add psm regularizer nodes here optionally if using multiple psms (i.e. forcing them, so that only 1 or maybe 2 are present per spectrum)
    auto pepIt = spectrum.getHits().begin();
    //TODO sort or assume sorted
    auto pepItEnd = (use_top_psms == 0 || (spectrum.getHits().size() <= use_top_psms)) ? spectrum.getHits().end() : spectrum.getHits().begin() + use_top_psms;
    for (; pepIt != pepItEnd; ++pepIt)
    {
      if (!best_psms_annotated || static_cast<int>(pepIt->getMetaValue("best_per_peptide")))
      {
        addPSMWithAssociatedProteins_(psmOfHit(*pepIt), vertex_map, accession_map);
      }
    }
  }

  void IDBoostGraph::addPSMWithAssociatedProteins_(
      PSM&& psm,
      unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>>& vertex_map,
      const unordered_map<string, ProteinHit*>& accession_map)
  {
    PSM& added = psms_.emplace_back(std::move(psm));
    IDPointer pepPtr(&added);
    vertex_t pepV = addVertexWithLookup_(pepPtr, vertex_map);

    for (auto const &proteinAcc : std::set<std::string>(added.accessions.begin(), added.accessions.end()))
    {
      // assumes protein is present
      auto accToPHit = accession_map.find(proteinAcc);
      if (accToPHit == accession_map.end())
      {
        OPENMS_LOG_WARN << "Warning: Building graph: skipping pep that maps to a non existent protein accession.\n";
        continue;
      }
      //TODO consider/calculate missing digests. Probably not here though!

      IDPointer prot(accToPHit->second);
      vertex_t protV = addVertexWithLookup_(prot, vertex_map);
      boost::add_edge(protV, pepV, g);
    }
  }

  void IDBoostGraph::buildGraph_(ProteinIdentification& proteins,
                                PeptideIdentificationList& idedSpectra,
                                Size use_top_psms,
                                bool best_psms_annotated)
  {
    unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>> vertex_map{};
    const unordered_map<string, ProteinHit*> accession_map = buildAccessionMap(proteins);

    forEachPeptideIDOfRun(idedSpectra, proteins.getIdentifier(), "Building graph...",
      [&](PeptideIdentification& id)
      {
        addPeptideIDWithAssociatedProteins_(id, vertex_map, accession_map, use_top_psms, best_psms_annotated);
      });
  }

  void IDBoostGraph::buildGraph_(ProteinIdentification& proteins,
                                 const ConsensusMap& cmap,
                                 Size use_top_psms,
                                 bool use_unassigned_ids,
                                 bool best_psms_annotated)
  {
    unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>> vertex_map{};
    const unordered_map<string, ProteinHit*> accession_map = buildAccessionMap(proteins);

    // the PSMs of an identification: its first use_top_psms matches (the best ones, if annotated)
    forEachIdentification(cmap, use_unassigned_ids, "Building graph...",
      [&](const IdentificationData::QueryMatches& identification)
      {
        const IdentificationData::Run& run = *identification.run;
        if (run.getMoleculeKind() != IdentificationData::MoleculeKind::PEPTIDE) return;
        Size n = 0;
        for (const auto* match : identification.matches)
        {
          if (use_top_psms != 0 && n++ >= use_top_psms) break;
          if (best_psms_annotated && !static_cast<int>(match->getMetaValue("best_per_peptide"))) continue;
          addPSMWithAssociatedProteins_(psmOfMatch(run, *match), vertex_map, accession_map);
        }
      });
  }


  /// Do sth on ccs single-threaded
  void IDBoostGraph::applyFunctorOnCCsST(const std::function<void(Graph&)>& functor)
  {
    if (ccs_.empty()) {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No connected components annotated. Run computeConnectedComponents first!");
    }

    for (Graph& curr_cc : ccs_)
    {
      functor(curr_cc);
    }
  }

  void IDBoostGraph::applyOnGraphOrCCs_(const std::function<void(Graph&)>& functor, const std::string& progress_label)
  {
    if (ccs_.empty() && boost::num_vertices(g) == 0)
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Graph empty. Build it first.");
    }

    ProgressLogger pl;
    pl.setLogType(ProgressLogger::CMD);

    if (ccs_.empty())
    {
      pl.startProgress(0, 1, progress_label);
      functor(g);
      pl.nextProgress();
      pl.endProgress();
    }
    else
    {
      pl.startProgress(0, ccs_.size(), progress_label);
      Size cnt(0);
      #pragma omp parallel for schedule(dynamic) default(none) shared(functor, cnt, pl)
      for (int i = 0; i < static_cast<int>(ccs_.size()); i += 1)
      {
        functor(ccs_.at(i));

        #pragma omp atomic
        ++cnt;

        IF_MASTERTHREAD pl.setProgress(cnt);
      }
      pl.endProgress();
    }
  }

  void IDBoostGraph::annotateIndistProteins(bool addSingletons)
  {
    applyOnGraphOrCCs_([this, addSingletons](Graph& fg) { annotateIndistProteins_(fg, addSingletons); },
                       "Annotating indistinguishable proteins...");
    OPENMS_LOG_INFO << "Annotated " << StringUtils::toStr(protIDs_.getIndistinguishableProteins().size()) << " indist. protein groups.\n";
  }

  void IDBoostGraph::calculateAndAnnotateIndistProteins(bool addSingletons)
  {
    applyOnGraphOrCCs_([this, addSingletons](Graph& fg) { calculateAndAnnotateIndistProteins_(fg, addSingletons); },
                       "Annotating indistinguishable proteins...");
  }

  void IDBoostGraph::calculateAndAnnotateIndistProteins_(const Graph& fg, bool addSingletons)
  {
    //TODO evaluate hashing performance on sets
    const NodeSetClusters indistProteins = clusterProteinsByChildPeptides(fg);

    // add the protein groups to the underlying ProteinGroup data structure only
    for (auto const &pepsToGrps : indistProteins)
    {
      if (pepsToGrps.second.size() <= 1 && !addSingletons)
      {
        continue;
      }

      ProteinIdentification::ProteinGroup pg{};

      pg.probability = -1.0;
      for (auto const &proteinVID : pepsToGrps.second)
      {
        ProteinHit *proteinPtr = boost::get<ProteinHit*>(fg[proteinVID]);
        pg.accessions.push_back(proteinPtr->getAccession());

        // the following sets the score of the group to the max
        // this might make not much sense if there was no inference yet -> score = 0
        // And one might also want to use other scoring systems
        // Anyway, without prior or add. info, all indist. proteins should have the same
        // score
        double oldscore = proteinPtr->getScore();
        if (oldscore > pg.probability)
        {
          pg.probability = oldscore;
        }
      }

      // TODO you could allocate as many groups as proteins in the beginning
      //  then you do not need a critical section. Resize afterwards.
      //  Or make a local vector of Groups and merge in a single threaded section
      #pragma omp critical (ProteinGroups)
      {protIDs_.getIndistinguishableProteins().push_back(std::move(pg));}
    }
  }

  void IDBoostGraph::annotateIndistProteins_(const Graph& fg, bool addSingletons)
  {
    Graph::vertex_iterator ui, ui_end;
    boost::tie(ui,ui_end) = boost::vertices(fg);

    for (; ui != ui_end; ++ui)
    {
      if (fg[*ui].which() == 1) //prot group
      {
        ProteinIdentification::ProteinGroup pg{};
        pg.probability = boost::get<IDBoostGraph::ProteinGroup>(fg[*ui]).score; //init
        Graph::adjacency_iterator nbIt, nbIt_end;
        boost::tie(nbIt, nbIt_end) = boost::adjacent_vertices(*ui, fg);

        for (; nbIt != nbIt_end; ++nbIt)
        {
          if (fg[*nbIt].which() == 0) //neighboring proteins
          {
            ProteinHit *proteinPtr = boost::get<ProteinHit*>(fg[*nbIt]);
            pg.accessions.push_back(proteinPtr->getAccession());
          }
        }
        if (addSingletons || pg.accessions.size() > 1)
        {
          // TODO you could allocate as many groups as proteins in the beginning
          //  then you do not need a critical section. Resize afterwards.
          //  Or make a local vector of Groups and merge in a single threaded section
          #pragma omp critical (ProteinGroups)
          {protIDs_.getIndistinguishableProteins().push_back(std::move(pg));}
        }
      }
    }
  }

  void IDBoostGraph::getUpstreamNodesNonRecursive(std::queue<vertex_t>& q, const Graph& graph, int lvl, bool stop_at_first, std::vector<vertex_t>& result)
  {
    if (lvl >= graph[q.front()].which()) return;

    while (!q.empty())
    {
      vertex_t curr_node = q.front();
      q.pop();
      Graph::adjacency_iterator adjIt, adjIt_end;
      boost::tie(adjIt, adjIt_end) = boost::adjacent_vertices(curr_node, graph);
      for (;adjIt != adjIt_end; ++adjIt)
      {
        if (graph[*adjIt].which() <= lvl)
        {
          result.emplace_back(*adjIt);
          if (!stop_at_first && graph[*adjIt].which() < graph[curr_node].which())
          {
            q.emplace(*adjIt);
          }
        }
        else if (graph[*adjIt].which() < graph[curr_node].which())
        {
          q.emplace(*adjIt);
        }
      }
    }
  }

  void IDBoostGraph::getDownstreamNodesNonRecursive(std::queue<vertex_t>& q, const Graph& graph, int lvl, bool stop_at_first, std::vector<vertex_t>& result)
  {
    if (lvl <= graph[q.front()].which()) return;

    while (!q.empty())
    {
      vertex_t curr_node = q.front();
      q.pop();
      Graph::adjacency_iterator adjIt, adjIt_end;
      boost::tie(adjIt, adjIt_end) = boost::adjacent_vertices(curr_node, graph);
      for (;adjIt != adjIt_end; ++adjIt)
      {
        if (graph[*adjIt].which() >= lvl)
        {
          result.emplace_back(*adjIt);
          if (!stop_at_first && graph[*adjIt].which() > graph[curr_node].which())
          {
            q.emplace(*adjIt);
          }
        }
        else if (graph[*adjIt].which() > graph[curr_node].which())
        {
          q.emplace(*adjIt);
        }
      }
    }
  }

  void IDBoostGraph::resolveGraphPeptideCentric(bool removeAssociationsInData/*, bool resolveTies*/)
  {
    // Fail on the caller thread before the component loop enters an OpenMP region. Exceptions
    // thrown by a worker are not allowed to escape an OpenMP worksharing-loop iteration.
    if (ccs_.empty())
    {
      validateTargetDecoyAnnotations_(g);
    }
    else
    {
      for (const Graph& component : ccs_)
      {
        validateTargetDecoyAnnotations_(component);
      }
    }

    applyOnGraphOrCCs_([this, removeAssociationsInData](Graph& fg) { resolveGraphPeptideCentric_(fg, removeAssociationsInData); },
                       "Resolving graph...");
  }

  // TODO allow for higher_score_worse
  void IDBoostGraph::resolveGraphPeptideCentric_(Graph& fg, bool removeAssociationsInData = true/*, bool resolveTies*/)
  {
    GetScoreTgTVisitor gpv;
    //TODO allow any score type!
    auto score_tgt_compare = [&fg,&gpv](vertex_t& n, vertex_t& m) -> bool
        {return boost::apply_visitor(gpv, fg[n]) < boost::apply_visitor(gpv, fg[m]);};
    Graph::vertex_iterator ui, ui_end;
    boost::tie(ui,ui_end) = boost::vertices(fg);

    set<std::string> accs_to_remove;
    queue<vertex_t> q;
    vector<vertex_t> groups_or_singles;
    vector<vertex_t> singles;
    vector<PeptideEvidence> newev;

    for (; ui != ui_end; ++ui)
    {
      if (fg[*ui].which() == 2)
        // It should suffice to resolve at the pep cluster level
        // if a pep does not belong to a cluster it didn't have multiple parents and
        // therefore does not need to be resolved
      {
        accs_to_remove.clear();
        q.push(*ui);
        getUpstreamNodesNonRecursive(q, fg, 1, true, groups_or_singles); //get either single prots or groups

        //TODO maybe apply visitor once to all and get normal vector of values
        auto best_prot_it = std::max_element(groups_or_singles.begin(), groups_or_singles.end(), score_tgt_compare); //returns an iterator
        const auto best_prot_val = boost::apply_visitor(gpv, fg[*best_prot_it]);
        std::vector<size_t> best_indexes;
        for (; best_prot_it != groups_or_singles.end();
               best_prot_it = std::find_if(best_prot_it+1, groups_or_singles.end(),
                                 [&best_prot_val,&gpv,&fg](const vertex_t& node) {return best_prot_val == boost::apply_visitor(gpv, fg[node]);}))
        {
          auto index = std::distance(groups_or_singles.begin(), best_prot_it);
          best_indexes.push_back(index);
        }

        vertex_t best_prot = groups_or_singles[best_indexes[0]]; //cannot be empty
        // if multiple equally good protein/groups exist, take the one with most identified (unmodified) peptide sequences
        if (best_indexes.size() > 1)
        {
          std::vector<vertex_t> prots_to_resolve(best_indexes.size());
          //select
          std::transform(best_indexes.begin(), best_indexes.end(), prots_to_resolve.begin(), [&groups_or_singles](size_t pos) {return groups_or_singles[pos];});
          //resolve ties based on nr peptides
          Size most_peps = 0; //start with 0. every protein should have at least one peptide
          std::vector<vertex_t> peps;
          for (const auto& prot_node : prots_to_resolve)
          {
            q.push(prot_node);
            // lvl6 would be PSMs while lvl3 would be Peptides. Let's do peptides.
            getDownstreamNodesNonRecursive(q, fg, 3, true, peps);
            if (peps.size() > most_peps)
            {
              most_peps = peps.size();
              best_prot = prot_node;
            }
            peps.clear();
          }
        }
        //TODO what if there are still ties left? Currently it just takes the first occurrence (due to ">")

        for (const auto& prot : groups_or_singles)
        {
          if (prot != best_prot)
          {
            if (fg[prot].which() == 1) // if the node is a group, find their members first.
            {
              q.push(prot);
              getUpstreamNodesNonRecursive(q,fg,0,true,singles);

              for (const auto& single_prot : singles)
              {
                ProteinHit *proteinPtr = boost::get<ProteinHit*>(fg[single_prot]);
                accs_to_remove.insert(proteinPtr->getAccession());
                //TODO we probably cannot set it to 0 here since we dont know if it has a unique pep yet
                //proteinPtr->setScore(0.);
              }
              singles.clear();
            }
            else
            {
              ProteinHit *proteinPtr = boost::get<ProteinHit*>(fg[prot]);
              accs_to_remove.insert(proteinPtr->getAccession());
              //TODO we probably cannot set it to 0 here since we dont know if it has a unique pep yet
              //proteinPtr->setScore(0.);
            }
            boost::remove_edge(prot, *ui, fg);
          }
        }
        if (removeAssociationsInData)
        {
          q.push(*ui);
          getDownstreamNodesNonRecursive(q, fg, 6, true, singles);

          for (const auto& pep : singles)
          {
            PSM *psm = boost::get<PSM*>(fg[pep]);
            std::erase_if(psm->accessions, [&accs_to_remove](const std::string& acc) { return accs_to_remove.contains(acc); });
            if (psm->accessions.empty())
            {
              OPENMS_LOG_ERROR << "No evidences left for peptide " <<
              psm->sequence << " This should not happen. Please report an issue on GitHub."
              << std::endl;
            }
            if (psm->hit)
            {
              for (const auto& e : psm->hit->getPeptideEvidences())
              {
                if (!accs_to_remove.contains(e.getProteinAccession()))
                {
                  newev.emplace_back(e);
                }
              }
              psm->hit->setPeptideEvidences(std::move(newev));
              newev.clear();
            }
          }
          singles.clear();
        }
        groups_or_singles.clear();
      }
    }
  }

  void IDBoostGraph::clusterIndistProteinsAndPeptides()
  {
    if (ccs_.empty()) {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No connected components annotated. Run computeConnectedComponents first!");
    }

    // add_vertex and add_edge not threadsafe
    for (Graph& curr_cc : ccs_)
    {
      // Skip cc without peptide or protein
      //TODO better to do quick brute-force calculation if the cc is really small
      if (boost::num_edges(curr_cc) >= 1)
      {
        // add the protein groups to the graph and edges from the groups to the proteins for quick access
        addProteinGroupNodes(curr_cc, clusterProteinsByChildPeptides(curr_cc));
        // cluster PSMs with same parents
        addPeptideClusterNodes(curr_cc);
      }
      else
      {
       OPENMS_LOG_INFO << "Skipped cc with only one type (proteins or peptides)\n";
      }
    }
  }


  //TODO we should probably rename it to splitCC now. Add logging and timing?
  void IDBoostGraph::computeConnectedComponents()
  {
    auto vis = dfs_ccsplit_visitor(ccs_, boost::num_vertices(g));
    boost::depth_first_search(g, visitor(vis));
    OPENMS_LOG_INFO << "Found " << ccs_.size() << " connected components.\n";
    g.clear();
  }

  const IDBoostGraph::Graph& IDBoostGraph::getComponent(Size cc)
  {
    if (cc == 0 && boost::num_vertices(g) != 0)
    {
      return g;
    }
    else
    {
      return ccs_.at(cc);
    }
  }

  IDBoostGraph::vertex_t IDBoostGraph::addVertexWithLookup_(const IDPointer& ptr, unordered_map<IDPointer, vertex_t, boost::hash<IDPointer>>& vertex_map)
  {
    auto [vertex_iter, inserted] = vertex_map.try_emplace(ptr);
    if (inserted)
    {
      vertex_iter->second = boost::add_vertex(ptr, g);
    }
    return vertex_iter->second;
  }


  void IDBoostGraph::getProteinScores_(ScoreToTgtDecLabelPairs& scores_and_tgt)
  {
    applyFunctorOnCCsST(
        [&scores_and_tgt]
            (const Graph& graph)
        {
          Graph::vertex_iterator ui, ui_end;
          boost::tie(ui,ui_end) = boost::vertices(graph);

          for (; ui != ui_end; ++ui)
          {
            //TODO introduce an enum for the types to make it more clear.
            //Or use the static_visitor pattern: You have to pass the vertex with its neighbors as a second arg though.
            if (graph[*ui].which() == 0) // protein
            {
                const ProteinHit* ph = boost::get<ProteinHit*>(graph[*ui]);
                scores_and_tgt.emplace_back(
                    ph->getScore(),
                    static_cast<double>(isTargetProteinOrThrow_(ph))); // target = 1; decoy = 0;
            }
          }
        });
  }

  Size IDBoostGraph::getNrConnectedComponents()
  {
    return ccs_.size();
  }

  namespace Internal
  {
    /// Hashers for the strong typedefs
    //TODO switch everything to pointers so we compare memory addresses

    // then we don't need those. They are just here to fulfill the "interface".

    std::size_t hash_value(const IDBoostGraph::Peptide& x)
    {
      boost::hash<std::string> hasher;
      return hasher(static_cast<std::string>(x));
    }
    std::size_t hash_value(const IDBoostGraph::RunIndex& x)
    {
      boost::hash<Size> hasher;
      return hasher(static_cast<Size>(x));
    }
    std::size_t hash_value(const IDBoostGraph::Charge& x)
    {
      boost::hash<int> hasher;
      return hasher(static_cast<int>(x));
    }
    std::size_t hash_value(const IDBoostGraph::ProteinGroup&)
    {
      return 0;
    }
    bool operator==(const IDBoostGraph::ProteinGroup& lhs, const IDBoostGraph::ProteinGroup& rhs)
    {
      return std::tie(lhs.score, lhs.size, lhs.tgts) ==
          std::tie(rhs.score, rhs.size, rhs.tgts);
    }

    std::size_t hash_value(const IDBoostGraph::PeptideCluster&)
    {
      return 1;
    }
  }
}
