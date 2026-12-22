// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/IDMergerAlgorithm.h>
#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/SysInfo.h>
#include <OpenMS/METADATA/ProteinRunReferences.h>

#include <algorithm>
#include <exception>
#include <map>
#include <string>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_IDMerger IDMerger

@brief Merges several idXML files into one idXML file.

<center>
<table>
<tr>
<th ALIGN = "center"> potential predecessor tools </td>
<td VALIGN="middle" ROWSPAN=3> &rarr; IDMerger &rarr;</td>
<th ALIGN = "center"> potential successor tools </td>
</tr>
<tr>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_CometAdapter (or other ID engines) </td>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_ProteinInference </td>
</tr>
<tr>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDFileConverter </td>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDMapper </td>
</tr>
</table>
</center>

The peptide hits and protein hits of the input files will be written into the single output file. In general, the number of idXML files that can be merged into one file is not limited.

Identification bundles (.idparquet) have the same scores for all their identifications, so only bundles with the same scores can be merged into a bundle. Convert files with different scores to idXML (@ref TOPP_IDFileConverter) to merge them.

If an additional file is given through the @p add_to parameter, identifications from the main inputs (@p in) are added to that file, but only for those peptide sequences that were not already present. Only the best peptide hit per identification (MS2 spectrum) is taken into account; peptide identifications and their corresponding protein identifications are transferred.

Alternatively, with the @p pepxml_protxml option, results from corresponding PeptideProphet and ProteinProphet runs can be combined. In this case, exactly two idXML files are expected as input: one containing data from a pepXML file, and the other containing data from a protXML file that was created based on the pepXML (meaningful results can only be obtained for matching files!). pepXML or protXML can be converted to idXML with the @ref TOPP_IDFileConverter tool.

@note Currently mzIdentML (mzid) is not directly supported as an input/output format of this tool. Convert mzid files to/from idXML using @ref TOPP_IDFileConverter if necessary.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_IDMerger.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_IDMerger.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class TOPPIDMerger :
  public TOPPBase
{
public:
  TOPPIDMerger() :
    TOPPBase("IDMerger", "Merges several protein/peptide identification files into one file.")
  {
  }

protected:
  void mergePepXMLProtXML_(StringList filenames, vector<ProteinIdentification>&
                           proteins, PeptideIdentificationList& peptides)
  {
    FileHandler idxml;
    idxml.loadIdentifications(filenames[0], proteins, peptides, {FileTypes::IDXML, FileTypes::IDPARQUET});
    vector<ProteinIdentification> pepxml_proteins, protxml_proteins;
    PeptideIdentificationList pepxml_peptides, protxml_peptides;

    if (proteins[0].getProteinGroups().empty()) // first idXML contains data from the pepXML
    {
      proteins.swap(pepxml_proteins);
      peptides.swap(pepxml_peptides);
      idxml.loadIdentifications(filenames[1], protxml_proteins, protxml_peptides, {FileTypes::IDXML, FileTypes::IDPARQUET});
      if (protxml_proteins[0].getProteinGroups().empty())
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "None of the input files seems to be derived from a protXML file (information about protein groups is missing).");
      }
    }
    else // first idXML contains data from the protXML
    {
      proteins.swap(protxml_proteins);
      peptides.swap(protxml_peptides);
      idxml.loadIdentifications(filenames[1], pepxml_proteins, pepxml_peptides, {FileTypes::IDXML, FileTypes::IDPARQUET});
    }

    if ((protxml_peptides.size() > 1) || (protxml_proteins.size() > 1))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The idXML derived from a protXML file should contain only one 'ProteinIdentification' and one 'PeptideIdentification' instance.");
    }

    // peptide information comes from the pepXML (additional information in
    // the protXML - adapted peptide hit score, "is_unique", "is_contributing"
    // - is not transferred):
    peptides.swap(pepxml_peptides);

    // prepare scores and coverage values of protein hits from the protXML:
    map<std::string, pair<double, double> > hit_values;
    ProteinIdentification& protein = protxml_proteins[0];
    for (ProteinHit & hit : protein.getHits())
    {
      hit_values[hit.getAccession()] = make_pair(hit.getScore(), hit.getCoverage());
    }

    // merge protein information:
    proteins.swap(pepxml_proteins);
    for (ProteinIdentification & prot : proteins)
    {
      prot.getProteinGroups() = protein.getProteinGroups();
      prot.getIndistinguishableProteins() =
        protein.getIndistinguishableProteins();
      // TODO: since a protXML file can integrate data from several protein
      // identification runs, the protein groups/indistinguishable proteins
      // that we write to one identification run could contain references to
      // proteins that are not observed in this run, but in others; also, some
      // protein hits without enough evidence may not occur in the protXML
      // (thus also not in the protein groups) - clean this up?

      prot.setScoreType(protein.getScoreType());
      prot.setHigherScoreBetter(protein.isHigherScoreBetter());
      prot.setSignificanceThreshold(protein.getSignificanceThreshold());

      for (ProteinHit & prot_hit : prot.getHits())
      {
        if (const auto pos = hit_values.find(prot_hit.getAccession()); pos == hit_values.end())
        {
          prot_hit.setScore(-1);
        }
        else
        {
          prot_hit.setScore(pos->second.first);
          prot_hit.setCoverage(pos->second.second);
        }
      }
    }
  }

  void annotateFileOrigin_(vector<ProteinIdentification>& proteins,
                           PeptideIdentificationList& peptides,
                           std::string filename)
  {
    if (test_mode_) { filename = File::basename(filename); }

    for (ProteinIdentification& protein : proteins)
    {
      protein.setMetaValue("file_origin", DataValue(filename));
    }

    for (PeptideIdentification& pep : peptides)
    {
      pep.setMetaValue("file_origin", DataValue(filename));
    }
  }

  /// The same for the runs of identification bundles, their identifications and proteins (@p file_of_run: files by run UUID)
  static void annotateFileOrigin_(IdentificationData& data, const std::map<std::string, std::string>& file_of_run)
  {
    std::vector<std::string> run_names;
    for (const auto& run : data.getRuns()) { run_names.push_back(run.getIdentifier()); }
    for (const std::string& name : run_names)
    {
      auto& run = data.getRun(name);
      const std::string& filename = file_of_run.at(run.getUuid());
      auto settings = run.getSettings();
      settings.setMetaValue("file_origin", filename);
      run.setSettings(settings);
      for (const auto& source : run.getSources())
      {
        for (const auto& identification : source.identifications)
        {
          IdentificationData::Observation observation = identification;
          observation.setMetaValue("file_origin", filename);
          run.replaceObservation(identification.getId(), observation);
        }
      }
    }
    // the proteins of a run are in its inference result
    auto results = data.getInferenceResults();
    data.clearInferenceResults();
    for (auto& result : results)
    {
      for (const auto& input : result.inputs)
      {
        if (const auto file = file_of_run.find(input.run_uuid); file != file_of_run.end())
        {
          result.proteins.setMetaValue("file_origin", file->second);
          break;
        }
      }
      data.addInferenceResult(std::move(result));
    }
  }

  static void loadFiles_(const StringList& file_names, vector<vector<ProteinIdentification>>& proteins, vector<PeptideIdentificationList>& peptides)
  {
    proteins.resize(file_names.size());
    peptides.resize(file_names.size());
    vector<std::exception_ptr> errors(file_names.size());
    // fewer files than threads: load one after the other, each file in parallel (see IdXMLFile::load)
#pragma omp parallel for schedule(dynamic, 1) if (SignedSize(file_names.size()) >= SysInfo::ompThreadsOfThisThread())
    for (SignedSize i = 0; i < SignedSize(file_names.size()); ++i)
    {
      try { FileHandler().loadIdentifications(file_names[i], proteins[i], peptides[i], {FileTypes::IDXML, FileTypes::IDPARQUET}); }
      catch (...) { errors[i] = std::current_exception(); }
    }
    for (const std::exception_ptr& error : errors) { if (error) { std::rethrow_exception(error); } }
  }

  void registerOptionsAndFlags_() override
  {
    vector<std::string> formats = {"idXML", "idparquet"};
    registerInputFileList_("in", "<files>", StringList(), "Input files separated by blanks (all must have the same type)");
    setValidFormats_("in", formats);
    registerOutputFile_("out", "<file>", "", "Output file (must have the same type as the input files)");
    setValidFormats_("out", formats);
    registerStringOption_("out_type", "<type>", "", "Output file type (default: determined from file extension)", false);
    setValidStrings_("out_type", formats);
    registerInputFile_("add_to", "<file>", "", "Optional input file. IDs from 'in' are added to this file, but only if the (modified) peptide sequences are not present yet (considering only best hits per spectrum).", false);
    setValidFormats_("add_to", {"idXML"}); // native identification bundles are not supported here
    registerStringOption_("annotate_file_origin", "<annotate>", "true", "Store the original filename in each protein/peptide identification (meta value: 'file_origin')", false);
    setValidStrings_("annotate_file_origin", {"true","false"});
    registerFlag_("pepxml_protxml", "Merge idXML files derived from a pepXML and corresponding protXML file.\nExactly two input files are expected in this case. Not compatible with 'add_to'.");
    registerFlag_("merge_proteins_add_PSMs", "Merge all identified proteins by accession into one protein identification run but keep all the PSMs with updated links to potential new protein ID#s. Not compatible with 'add_to'.");
  }

  ExitCodes main_(int, const char**) override
  {
    //-------------------------------------------------------------
    // parameter handling
    //-------------------------------------------------------------
    StringList file_names = getStringList_("in");
    std::string out = getStringOption_("out");
    std::string add_to = getStringOption_("add_to");
    bool annotate_file_origin = getStringOption_("annotate_file_origin") == "true" ? true : false;

    if (file_names.empty())
    {
      // this also allows exactly 1 file, because it might be useful for
      // a TOPPAS pipeline containing an IDMerger, to run only with one file
      writeLogError_("No input filename given. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    bool pepxml_protxml = getFlag_("pepxml_protxml");
    if (pepxml_protxml && (file_names.size() != 2))
    {
      writeLogError_("Exactly two input filenames expected for option 'pepxml_protxml'. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }
    if (pepxml_protxml && !add_to.empty())
    {
      // currently not allowed to keep the code simpler and because it doesn't
      // seem useful, but should be possible in principle:
      writeLogError_("The options 'add_to' and 'pepxml_protxml' cannot be used together. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    bool merge_proteins_add_PSMs = getFlag_("merge_proteins_add_PSMs");
    if (merge_proteins_add_PSMs && (pepxml_protxml || !add_to.empty()))
    {
      // currently not allowed to keep the code simpler and because it doesn't
      // seem useful, but should be possible in principle:
      writeLogError_("The options 'merge_proteins_add_PSMs', 'add_to' and 'pepxml_protxml' cannot be used together. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    // check file types:
    FileTypes::Type type;
    std::string out_type = getStringOption_("out_type");
    if (!out_type.empty())
    {
      type = FileTypes::nameToType(out_type);
    }
    else
    {
      type = FileHandler::getTypeByFileName(out);
    }
    for (const std::string& file_name : file_names)
    {
      FileTypes::Type current_type = FileHandler::getType(file_name);
      if ((type == FileTypes::UNKNOWN) && (current_type != FileTypes::UNKNOWN))
      {
        type = current_type; // determine output file type from input
        continue;
      }
      if (current_type != type)
      {
        writeLogError_("Mixing different file types is not supported. Aborting!");
        printUsage_();
        return ILLEGAL_PARAMETERS;
      }
    }
    if (type == FileTypes::UNKNOWN)
    {
      writeLogError_("Could not determine input/output file type. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    //-------------------------------------------------------------
    // calculations
    //-------------------------------------------------------------

    // Identification bundles are merged as identification data, which keeps the identities of the runs and everything
    // that peptide identifications cannot hold. The options that select or combine identifications work on those.
    if (type == FileTypes::IDPARQUET && add_to.empty() && !pepxml_protxml && !merge_proteins_add_PSMs)
    {
      IdentificationData data;
      std::map<std::string, std::string> file_of_run; // by UUID; a run that several files have is kept once, from the first
      for (const std::string& file_name : file_names)
      {
        IdentificationData file_data;
        FileHandler().loadIdentifications(file_name, file_data, {FileTypes::IDPARQUET}, log_type_);
        for (const auto& run : file_data.getRuns())
        {
          file_of_run.try_emplace(run.getUuid(), test_mode_ ? File::basename(file_name) : file_name);
        }
        // before merging, so that a run is the same in all files that have it, also in one that was merged before
        if (annotate_file_origin) { annotateFileOrigin_(file_data, file_of_run); }
        const auto& scores = data.getScoreDefinitions();
        const auto& file_scores = file_data.getScoreDefinitions();
        if (!scores.empty() && !file_scores.empty() && scores != file_scores)
        {
          writeLogError_("Error: '" + file_name + "' has other scores than the files before it, but an .idparquet file has the same scores "
                         "for all identifications. To merge the files with their different scores, convert them to idXML with "
                         "IDFileConverter first. Otherwise, select a common score with IDScoreSwitcher, or rescore each file (e.g. with "
                         "PercolatorAdapter or IDPosteriorErrorProbability). Aborting!");
          return INCOMPATIBLE_INPUT_DATA;
        }
        data.merge(file_data);
      }
      FileHandler().storeIdentifications(out, data, {FileTypes::IDPARQUET}, log_type_);
      return EXECUTION_OK;
    }

    // peptide identifications
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;

    if (pepxml_protxml)
    {
      mergePepXMLProtXML_(file_names, proteins, peptides);
    }
    else if (merge_proteins_add_PSMs)
    {
      proteins.resize(1);
      IDMergerAlgorithm merger{};
      Param p = merger.getParameters();
      p.setValue("annotate_origin", annotate_file_origin ? "true" : "false");
      merger.setParameters(p);
      vector<vector<ProteinIdentification>> prots;
      vector<PeptideIdentificationList> peps;
      loadFiles_(file_names, prots, peps);
      for (Size i = 0; i < file_names.size(); ++i)
      {
        merger.insertRuns(std::move(prots[i]), std::move(peps[i]));
      }
      merger.returnResultsAndClear(proteins[0], peptides);
    }
    else
    {
      mergeIds_(file_names, annotate_file_origin, add_to, proteins, peptides);
    }

    //-------------------------------------------------------------
    // writing output
    //-------------------------------------------------------------
    OPENMS_LOG_DEBUG << "protein IDs: " << proteins.size() << endl
              << "peptide IDs: " << peptides.size() << endl;
    FileHandler().storeIdentifications(out, proteins, peptides, {FileTypes::IDXML, FileTypes::IDPARQUET});

    // free the merged data in parallel: freed serially at exit, large merges take seconds longer
#pragma omp parallel for schedule(static)
    for (SignedSize i = 0; i < SignedSize(peptides.size()); ++i) { peptides[i] = PeptideIdentification(); }
    return EXECUTION_OK;
  }

  void mergeIds_(StringList file_names,
                 bool annotate_file_origin,
                 const std::string& add_to,
                 vector<ProteinIdentification>& proteins,
                 PeptideIdentificationList& peptides)
  {
    // Keep both an insertion-ordered key list and a hash map for O(1) lookup so
    // the merged output preserves the order in which IdentificationRuns were
    // first seen (which mirrors input-file order). Using a plain std::map here
    // would silently re-sort runs alphabetically by identifier and break tools
    // like IDRipper that rely on stable run ordering.
    vector<std::string> proteins_order;
    std::unordered_map<std::string, ProteinIdentification> proteins_by_id;
    vector<PeptideIdentificationList> peptides_by_file;
    StringList add_to_ids; // IDs from the "add_to" file (if any)

    if (!add_to.empty())
    { // make 'add_to' filename the first in the list
      std::erase(file_names, add_to);
      file_names.insert(file_names.begin(), add_to);
    }

    vector<vector<ProteinIdentification>> proteins_by_file;
    loadFiles_(file_names, proteins_by_file, peptides_by_file);
    for (Size i = 0; i < file_names.size(); ++i)
    {
      const std::string& file_name = file_names[i];

      if (annotate_file_origin) // set MetaValue "file_origin" if flag is set
      {
        annotateFileOrigin_(proteins_by_file[i], peptides_by_file[i],
                            file_name);
      }

      for (const ProteinIdentification& prot : proteins_by_file[i])
      {
        const std::string& id = prot.getIdentifier();
        auto [it, inserted] = proteins_by_id.try_emplace(id, prot);
        if (inserted) { proteins_order.push_back(id); }
        else          { it->second = prot; }
        if (i == 0) { add_to_ids.push_back(id); }
      }
    }

    if (add_to.empty()) // copy proteins from map into vector for writing
    {
      // append peptides in same vector
      for (PeptideIdentificationList & peps : peptides_by_file)
      {
        peptides.insert(peptides.end(), std::make_move_iterator(peps.begin()), std::make_move_iterator(peps.end()));
      }
      // only append the runs (no merging of proteins) — in first-seen order
      for (const std::string& id : proteins_order)
      {
        proteins.push_back(proteins_by_id[id]);
      }
    }
    else // add only new IDs to an existing file
    {
      // copy over data from reference file ("add_to") in insertion order
      vector<std::string> selected_proteins_order;
      std::unordered_map<std::string, ProteinIdentification> selected_proteins;
      for (auto ids_it = add_to_ids.begin();
            ids_it != add_to_ids.end(); ++ids_it)
      {
        auto [it, inserted] = selected_proteins.try_emplace(*ids_it, proteins_by_id[*ids_it]);
        if (inserted) { selected_proteins_order.push_back(*ids_it); }
        else          { it->second = proteins_by_id[*ids_it]; }
      }
      // keep track of peptides that shouldn't be duplicated:
      set<AASequence> sequences;
      PeptideIdentificationList& base_peptides = peptides_by_file[0];
      for (PeptideIdentification & pep : base_peptides)
      {
        if (pep.getHits().empty()) continue;
        pep.sort();
        sequences.insert(pep.getHits()[0].getSequence());
      }
      peptides.insert(peptides.end(), base_peptides.begin(),
                      base_peptides.end());

      // merge in data from other files:
      for (auto file_it = ++peptides_by_file.begin(); file_it != peptides_by_file.end();
            ++file_it)
      {
        set<pair<std::string, std::string>> accessions; // (run, accession): keep track to avoid duplicates in a run
        for (auto pep_it = file_it->begin(); pep_it != file_it->end(); ++pep_it)
        {
          if (pep_it->getHits().empty()) continue;
          pep_it->sort();
          const PeptideHit& hit = pep_it->getHits()[0];
          OPENMS_LOG_DEBUG << "peptide: " << hit.getSequence().toString() << endl;
          // skip ahead if peptide is not new:
          if (sequences.contains(hit.getSequence())) continue;
          OPENMS_LOG_DEBUG << "new peptide!" << endl;
          pep_it->getHits().resize(1); // restrict to best hit for simplicity

          // the peptide identification needs its protein identification run (search run), whether or not one of
          // its proteins is found there; copy the run's meta data if we haven't yet:
          const std::string& id = pep_it->getIdentifier();
          OPENMS_LOG_DEBUG << "identifier: " << id << endl;
          if (!proteins_by_id.contains(id))
          {
            throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ProteinRunReferences::missingRunMessage(id));
          }
          ProteinIdentification& protein = proteins_by_id[id];
          if (!selected_proteins.contains(id))
          {
            OPENMS_LOG_DEBUG << "adding protein identification" << endl;
            selected_proteins_order.push_back(id);
            selected_proteins[id] = protein;
            selected_proteins[id].getHits().clear();
            // remove potentially invalid information:
            selected_proteins[id].getProteinGroups().clear();
            selected_proteins[id].getIndistinguishableProteins().clear();
          }
          peptides.push_back(*pep_it);

          set<std::string> protein_accessions = hit.extractProteinAccessionsSet();

          // copy over proteins:
          for (std::string const & acc : protein_accessions)
          {
            OPENMS_LOG_DEBUG << "accession: " << acc << endl;
            // skip ahead if accession is not new (in this run):
            if (accessions.contains({id, acc}))
            {
              continue;
            }
            OPENMS_LOG_DEBUG << "new accession!" << endl;
            // now find the protein hit:
            auto hit_it = protein.findHit(acc);
            if (hit_it == protein.getHits().end())
            {
              // the peptide could not be written without its protein in its run (loaded files always have it)
              throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                "No accession " + acc + " found in run '" + id + "' for PSM " + hit.getSequence().toString() + "_" +
                StringUtils::toStr(hit.getCharge()) + ". Every protein of a peptide evidence needs to be a protein hit of the peptide identification's run.");
            }
            selected_proteins[id].insertHit(*hit_it);
            accessions.insert({id, acc});
            // NOTE: we're only adding the first protein hit for each
            // accession, not taking into account scores or any meta data
          }
        }
      }
      // emit selected runs in first-seen order (was rbegin/rend on a sorted map,
      // which produced reverse-alphabetical-by-identifier order — an artifact, not
      // a contract).
      for (const std::string& id : selected_proteins_order)
      {
        proteins.push_back(selected_proteins[id]);
      }
    }
  }

};


int main(int argc, const char** argv)
{
  TOPPIDMerger tool;
  return tool.main(argc, argv);
}

/// @endcond
