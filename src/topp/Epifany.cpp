// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/FORMAT/ExperimentalDesignFile.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/SpectrumLookup.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/StopWatch.h>
#include <OpenMS/ANALYSIS/ID/BayesianProteinInferenceAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/ConsensusMapMergerAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/ANALYSIS/ID/IDMergerAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/IDScoreSwitcherAlgorithm.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <unordered_set>
#include <vector>

using namespace OpenMS;
using namespace std;


//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_Epifany Epifany

@brief EPIFANY - Efficient protein inference for any peptide-protein network is a Bayesian
protein inference engine. It uses PSM (posterior) probabilities from Percolator, OpenMS' IDPosteriorErrorProbability
or similar tools to calculate posterior probabilities for proteins and protein groups.

@experimental This tool is work in progress and usage and input requirements might change.

<center>
  <table>
      <tr>
          <th ALIGN = "center"> pot. predecessor tools </td>
          <td VALIGN="middle" ROWSPAN=2> &rarr; Epifany &rarr;</td>
          <th ALIGN = "center"> pot. successor tools </td>
      </tr>
      <tr>
          <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_PercolatorAdapter </td>
          <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDFilter </td>
      </tr>
      <tr>
          <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDPosteriorErrorProbability </td>
      </tr>
  </table>
</center>
<p>It is a protein inference engine based on a Bayesian network. Currently the same model like
Fido is used with the main parameters alpha (pep_emission), beta (pep_spurious_emission) and gamma (prot_prior).
If not specified,
these parameters are trained based on their classification performance and calibration via a grid search
by simply running with several possible combinations and evaluating. Unless you see very extreme output
probabilities (e.g. many close to 1.0) or you know good parameters (e.g. from an earlier run),
grid search is recommended although slower. The tool will merge multiple idXML files (union of proteins
and concatenation of PSMs) when given more than one. It assumes one search engine run per input file but
might work on more. Proteins need to be indexed by OpenMS's PeptideIndexer but this is usually done before
Percolator/IDPEP since target/decoy associations are needed there already. Make sure that the input PSM
probabilities are not too extreme already (garbage in - garbage out). After merging the input probabilities
are preprocessed with a low posterior probability cutoff to neglect very unreliable matches. Then
the probabilities are aggregated with the maximum per peptide and the graph is built and split into
connected components. When compiled with the OpenMP
flag (default enabled in the release binaries) the tool is multi-threaded which can
be activated at runtime by the threads parameter. Note that peak memory requirements
may rise significantly when processing multiple components of the graph at the same time.
</p>

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_Epifany.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_Epifany.html

*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES
class Epifany :
public TOPPBase
{
public:
  Epifany() :
  TOPPBase("Epifany", "Runs a Bayesian protein inference.")
  {
  }

protected:

  void registerOptionsAndFlags_() override
  {
    //TODO support separate runs
    registerInputFileList_("in", "<file>", StringList(), "Input: identification results");
    setValidFormats_("in", {"idXML","consensusXML"});
    registerInputFile_("exp_design", "<file>", "", "Input: experimental design. Only read when the input is consensusXML, where it merges protein identifications across the fractions and replicates of each sample; without it every ID run is merged into one. Ignored for idXML input.", false);
    setValidFormats_("exp_design", ListUtils::create<std::string>("tsv"));
    registerOutputFile_("out", "<file>", "", "Output: identification results with scored/grouped proteins");
    setValidFormats_("out", {"idXML","consensusXML"});
    registerStringOption_("out_type", "<file>", "", "Output type: auto detected by file extension but can be overwritten here.", false);
    setValidStrings_("out_type", {"idXML","consensusXML"});

    registerStringOption_("protein_fdr",
                          "<option>",
                          "false",
                          "Additionally calculate the target-decoy FDR on protein-level based on the posteriors", false, false);
    setValidStrings_("protein_fdr", {"true","false"});

    registerStringOption_("protein_fdr_method",
                          "<method>",
                          "target_decoy",
                          "How to calculate the protein FDR (with 'protein_fdr'): 'target_decoy' from the decoy proteins "
                          "(see 'picked_fdr', 'conservative_fdr'), or 'posterior' as the mean posterior error probability of the "
                          "accepted target proteins (groups). The posterior estimate needs no decoys and also counts false "
                          "proteins that only share peptides with present ones, which decoys cannot imitate; it is as good as the "
                          "calibration of the posteriors.", false, false);
    setValidStrings_("protein_fdr_method", {"target_decoy","posterior"});

    registerStringOption_("conservative_fdr",
                          "<option>",
                          "true",
                          "Use (D+1)/(T) instead of (D+1)/(T+D) for reporting protein FDRs.", false, true);
    setValidStrings_("conservative_fdr", {"true","false"});

    registerStringOption_("picked_fdr",
                          "<option>",
                          "true",
                          "Use picked protein FDRs.", false, true);
    setValidStrings_("picked_fdr", {"true","false"});
    registerStringOption_("picked_decoy_string",
                          "<decoy_string>",
                          "",
                          "If using picked protein FDRs, which decoy string was used? Leave blank for auto-detection.", false, true);
    registerStringOption_("picked_decoy_prefix",
                          "<option>",
                          "prefix",
                          "If using picked protein FDRs, was the decoy string a prefix or suffix? Ignored during auto-detection.", false, true);
    setValidStrings_("picked_decoy_prefix", {"prefix","suffix"});

    registerStringOption_("greedy_group_resolution",
                       "<option>",
                       "none",
                       "Post-process inference output with greedy resolution of shared peptides based on the parent protein probabilities."
                       " Also adds the resolved ambiguity groups to output.", false, false);
    setValidStrings_("greedy_group_resolution", {"none","remove_associations_only","remove_proteins_wo_evidence"});

    registerTOPPSubsection_("missing_peptides", "Model the detectability of the theoretical peptides of the proteins"
                            " (off unless a FASTA is given). Each unobserved one lowers the protein's weight of being present"
                            " by the factor (1 - pep_emission * detectability); observed ones are emitted with probability"
                            " pep_emission * detectability.");
    registerInputFile_("missing_peptides:fasta", "<file>", "", "Protein database (with the decoys) to digest into theoretical peptides."
                       " Proteins missing from it get no such term, which favours them.", false);
    setValidFormats_("missing_peptides:fasta", {"fasta"});
    registerDoubleOption_("missing_peptides:detectability", "<value>", 0.5,
                          "Probability that a theoretical peptide of a present protein is identified, relative to pep_emission"
                          " (the typical value if reference runs are given).", false);
    setMinFloat_("missing_peptides:detectability", 0.0);
    setMaxFloat_("missing_peptides:detectability", 1.0);
    registerInputFileList_("missing_peptides:reference", "<files>", StringList(),
                           "Identifications of other runs or samples (idXML, filtered to the desired FDR: every peptide hit"
                           " counts as observed) to learn the detectability of each peptide: the fraction of the runs observing"
                           " another peptide of its protein (a unique one, if there is) that observe it, too, shrunk towards the pooled fraction and"
                           " scaled so that 'detectability' is the typical value.", false);
    setValidFormats_("missing_peptides:reference", {"idXML"});
    registerInputFileList_("missing_peptides:reference_spectra", "<files>", StringList(),
                           "Spectra of the reference runs (mzML, in the order of 'reference'), for their precursor intensities"
                           " (by the spectrum references of the PSMs). Turns on scaling the detectabilities by abundance: from"
                           " the reference runs, how the fraction of observed peptides of a present protein depends on the"
                           " highest precursor intensity of its other peptides is learned, and each protein's detectabilities"
                           " are scaled by the value at the highest precursor intensity of its PSMs (posterior probability"
                           " >= 0.5) relative to the pooled fraction. Its PSMs need intensities: see 'spectra'.", false);
    setValidFormats_("missing_peptides:reference_spectra", {"mzML"});
    registerIntOption_("missing_peptides:intensity_bins", "<number>", 10,
                       "Maximal number of intensity bins (of about equal size; equal intensities share a bin) of the calibration from 'reference_spectra'.", false, true);
    setMinInt_("missing_peptides:intensity_bins", 1);
    registerInputFileList_("missing_peptides:spectra", "<files>", StringList(),
                           "Spectra of the input (mzML, in the order of 'in'; idXML input only), for the precursor intensities"
                           " of the PSMs (see 'reference_spectra'). Without it, the PSMs need the meta value '"
                           + BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY + "' already.", false);
    setValidFormats_("missing_peptides:spectra", {"mzML"});
    registerDoubleOption_("missing_peptides:pseudo_count", "<value>", 3.0,
                          "Weight of the pooled fraction in the estimate from reference runs, in runs.", false, true);
    setMinFloat_("missing_peptides:pseudo_count", 0.0);
    registerStringOption_("missing_peptides:enzyme", "<name>", "",
                          "Enzyme for the digestion (without missed cleavages). Default: from the search parameters of the input (else Trypsin).", false, true);
    registerIntOption_("missing_peptides:min_length", "<number>", 7, "Minimal length of theoretical peptides (as searched).", false, true);
    setMinInt_("missing_peptides:min_length", 1);
    registerIntOption_("missing_peptides:max_length", "<number>", 40, "Maximal length of theoretical peptides (as searched).", false, true);
    setMinInt_("missing_peptides:max_length", 1);

    addEmptyLine_();

    registerSubsection_("algorithm", "Parameters for the Algorithm section");
  }

  Param getSubsectionDefaults_(const std::string& /*section*/) const override
  {
    return BayesianProteinInferenceAlgorithm().getParameters();
  }

  /// Protein (group) q-values for @p run, by the method chosen with 'protein_fdr_method'
  void calculateProteinFDR_(ProteinIdentification& run)
  {
    FalseDiscoveryRate fdr;
    Param fdrparam = fdr.getParameters();
    fdrparam.setValue("conservative", getStringOption_("conservative_fdr"));
    fdrparam.setValue("add_decoy_proteins","true");
    fdr.setParameters(fdrparam);
    if (getStringOption_("protein_fdr_method") == "posterior")
    {
      OPENMS_LOG_INFO << "Calculating q-values from the posteriors..." << std::endl;
      fdr.applyEstimated(run, true);
      return;
    }
    OPENMS_LOG_INFO << "Calculating target-decoy q-values..." << std::endl;
    if (getStringOption_("picked_fdr") == "true")
    {
      fdr.applyPickedProteinFDR(run, getStringOption_("picked_decoy_string"), getStringOption_("picked_decoy_prefix") == "prefix");
    }
    else
    {
      fdr.applyBasic(run, true);
    }
  }

  /// Annotates each of @p peps with the precursor intensity of its spectrum in @p mzml (meta value
  /// BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY), found by its spectrum reference (native ID)
  static void annotatePrecursorIntensities_(PeptideIdentificationList& peps, const std::string& mzml)
  {
    PeakMap exp;
    FileHandler fh;
    fh.getOptions().setFillData(false); // only the metadata (precursors)
    fh.loadExperiment(mzml, exp, {FileTypes::MZML}, ProgressLogger::NONE, false, false);
    SpectrumLookup lookup;
    lookup.readSpectra(exp.getSpectra(), ""); // by native ID only
    Size nr_annotated = 0, nr_not_found = 0;
    for (auto& pep : peps)
    {
      try
      {
        const MSSpectrum& spectrum = exp[lookup.findByNativeID(pep.getSpectrumReference())];
        if (spectrum.getPrecursors().empty()) continue;
        pep.setMetaValue(BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY, spectrum.getPrecursors()[0].getIntensity());
        ++nr_annotated;
      }
      catch (Exception::ElementNotFound&)
      {
        ++nr_not_found;
      }
    }
    OPENMS_LOG_INFO << "Precursor intensities from " << mzml << ": " << nr_annotated << " of " << peps.size()
                    << " spectra." << std::endl;
    if (nr_not_found > 0)
    {
      OPENMS_LOG_WARN << "Warning: " << nr_not_found << " spectrum references not found in " << mzml << "." << std::endl;
    }
  }

  /// Sets up the model of unobserved peptides (option section 'missing_peptides') for the proteins of @p run
  void setUpMissingPeptides_(BayesianProteinInferenceAlgorithm& bpi, const ProteinIdentification& run)
  {
    const std::string fasta = getStringOption_("missing_peptides:fasta");
    if (fasta.empty()) return;

    std::string enzyme = getStringOption_("missing_peptides:enzyme");
    if (enzyme.empty())
    {
      enzyme = run.getSearchParameters().digestion_enzyme.getName();
      if (enzyme.empty() || enzyme == "unknown_enzyme") enzyme = "Trypsin";
    }

    // all proteins of the database: those without PSMs enter the marginal likelihood (param_optimize:objective)
    std::unordered_set<std::string> accessions;
    for (const auto& hit : run.getHits()) accessions.insert(hit.getAccession());
    std::vector<FASTAFile::FASTAEntry> entries;
    FASTAFile().load(fasta, entries);
    std::vector<std::pair<std::string, std::string>> proteins;
    Size nr_found = 0;
    for (const auto& entry : entries)
    {
      nr_found += accessions.count(entry.identifier);
      proteins.emplace_back(entry.identifier, entry.sequence);
    }

    const StringList reference_files = getStringList_("missing_peptides:reference");
    const StringList reference_spectra = getStringList_("missing_peptides:reference_spectra");
    std::vector<std::vector<std::string>> reference_runs;
    std::vector<std::vector<std::pair<std::string, double>>> reference_intensities; // for the intensity calibration
    for (Size r = 0; r < reference_files.size(); ++r)
    {
      std::vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      FileHandler().loadIdentifications(reference_files[r], prots, peps, {FileTypes::IDXML});
      std::vector<std::string>& sequences = reference_runs.emplace_back();
      for (const auto& pep : peps)
      {
        for (const auto& hit : pep.getHits()) sequences.push_back(hit.getSequence().toUnmodifiedString());
      }
      if (reference_spectra.empty()) continue;
      annotatePrecursorIntensities_(peps, reference_spectra[r]);
      auto& intensities = reference_intensities.emplace_back();
      for (const auto& pep : peps)
      {
        const double intensity = pep.getMetaValue(BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY, 0.0);
        for (const auto& hit : pep.getHits()) intensities.emplace_back(hit.getSequence().toUnmodifiedString(), intensity);
      }
    }

    OPENMS_LOG_INFO << "Modelling unobserved peptides: " << nr_found << " of " << accessions.size()
                    << " proteins found in the FASTA (" << proteins.size() << " entries), digested with " << enzyme << "; "
                    << reference_runs.size() << " reference runs." << std::endl;
    bpi.setTheoreticalPeptides(BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(
        proteins, enzyme, getIntOption_("missing_peptides:min_length"), getIntOption_("missing_peptides:max_length"),
        getDoubleOption_("missing_peptides:detectability"), reference_runs, getDoubleOption_("missing_peptides:pseudo_count")));
    if (!reference_spectra.empty())
    {
      bpi.setIntensityCalibration(reference_intensities, enzyme, getIntOption_("missing_peptides:intensity_bins"));
    }
  }

  /// Checks the options of the intensity calibration (see 'missing_peptides:reference_spectra')
  bool checkIntensityOptions_(Size nr_inputs, bool consensus_input)
  {
    const StringList spectra = getStringList_("missing_peptides:spectra");
    const StringList reference_spectra = getStringList_("missing_peptides:reference_spectra");
    if (!reference_spectra.empty() &&
        (getStringOption_("missing_peptides:fasta").empty() ||
         reference_spectra.size() != getStringList_("missing_peptides:reference").size()))
    {
      OPENMS_LOG_FATAL_ERROR << "Error: 'missing_peptides:reference_spectra' needs 'missing_peptides:fasta' and one mzML"
                                " file per file of 'missing_peptides:reference'.\n";
      return false;
    }
    if (!spectra.empty() && (consensus_input || spectra.size() != nr_inputs))
    {
      OPENMS_LOG_FATAL_ERROR << "Error: 'missing_peptides:spectra' needs idXML input and one mzML file per input file.\n";
      return false;
    }
    if (!spectra.empty() && reference_spectra.empty())
    {
      OPENMS_LOG_WARN << "Warning: 'missing_peptides:spectra' is only used with 'missing_peptides:reference_spectra'.\n";
    }
    return true;
  }

  ExitCodes main_(int, const char**) override
  {
    // get parameters specific for the algorithm underneath
    Param epifany_param = getParam_().copy("algorithm:", true);
    bool greedy_group_resolution = getStringOption_("greedy_group_resolution") != "none";
    bool remove_prots_wo_evidence = getStringOption_("greedy_group_resolution") == "remove_proteins_wo_evidence";

    //writeDebug_("Parameters passed to Epifany", epifany_param, 3);
    StringList files = getStringList_("in");
    if (files.empty())
    {
      OPENMS_LOG_ERROR << "No files given.\n";
    }

    FileTypes::Type in_type = FileHandler::getType(files[0]);
    std::string exp_des = getStringOption_("exp_design");
    if (!checkIntensityOptions_(files.size(), in_type == FileTypes::CONSENSUSXML)) return ExitCodes::ILLEGAL_PARAMETERS;
    const StringList spectra = getStringList_("missing_peptides:spectra");

    StopWatch sw;
    sw.start();

    std::string out_file = getStringOption_("out");
    std::string out_type = getStringOption_("out_type");

    if (!files.empty() && (in_type == FileTypes::CONSENSUSXML))
    {
      if (FileHandler::getTypeByFileName(out_file) != FileTypes::CONSENSUSXML &&
          FileTypes::nameToType(out_type) != FileTypes::CONSENSUSXML)
      {
        OPENMS_LOG_FATAL_ERROR << "Error: Running on consensusXML requires output as consensusXML. Please change the "
                                  "output type.\n";
      }
      OPENMS_LOG_INFO << "Loading input..." << std::endl;

      if (files.size() > 1)
      {
        OPENMS_LOG_FATAL_ERROR << "Error: Multiple inputs only supported for idXML\n";
      }
      ConsensusMapMergerAlgorithm cmerge;
      ConsensusMap cmap;
      FileHandler().loadConsensusFeatures(files[0], cmap, {FileTypes::CONSENSUSXML});
      std::optional<const ExperimentalDesign> edopt = maybeGetExpDesign_(exp_des);
      if (!exp_des.empty())
      {
        cmerge.mergeProteinsAcrossFractionsAndReplicates(cmap, edopt.value());
      }
      else
      {
        cmerge.mergeAllIDRuns(cmap);
      }

      OPENMS_LOG_INFO << "Loading took " << sw.toString() << std::endl;
      sw.reset();

      BayesianProteinInferenceAlgorithm bpi1(getIntOption_("debug"));
      bpi1.setParameters(epifany_param);
      if (!getStringOption_("missing_peptides:fasta").empty())
      {
        // the first protein run of the map, as export writes it (its search parameters and proteins)
        const std::vector<ProteinIdentification> protein_runs = IdentificationDataConverter::proteinIdentifications(cmap);
        if (!protein_runs.empty()) setUpMissingPeptides_(bpi1, protein_runs[0]);
      }
      bpi1.inferPosteriorProbabilities(cmap, greedy_group_resolution, edopt);
      OPENMS_LOG_INFO << "Inference total took " << sw.toString() << std::endl;
      sw.stop();

      if (remove_prots_wo_evidence)
      {
        OPENMS_LOG_INFO << "Postprocessing: Removing proteins without associated evidence..." << std::endl;
        IDFilter::removeUnreferencedProteins(cmap, true);
        IdentificationDataAdapter::editInferenceResults(cmap.getIdentificationData(), [](ProteinIdentification& run) {
          IDFilter::updateProteinGroups(run.getIndistinguishableProteins(), run.getHits());
        });
      }

      // the protein runs are those of the inference results of the identification data of the map
      IdentificationDataAdapter::editInferenceResults(cmap.getIdentificationData(), [](ProteinIdentification& run)
      {
        std::sort(run.getHits().begin(), run.getHits().end(),
                  [](const ProteinHit& f,
                     const ProteinHit& g)
                  {return f.getAccession() < g.getAccession();});
        //sort for output because they might have been added in a different order
        std::sort(
            run.getIndistinguishableProteins().begin(),
            run.getIndistinguishableProteins().end(),
            [](const ProteinIdentification::ProteinGroup& f,
               const ProteinIdentification::ProteinGroup& g)
            {return f.accessions < g.accessions;});
      });

      bool calc_protFDR = getStringOption_("protein_fdr") == "true";
      if (calc_protFDR)
      {
        // the protein runs are those of the inference results of the identification data of the map
        IdentificationDataAdapter::editInferenceResults(cmap.getIdentificationData(), [this](ProteinIdentification& run) {
          calculateProteinFDR_(run);
        });
      }

      FileHandler().storeConsensusFeatures(out_file, cmap, {FileTypes::CONSENSUSXML});
    }
    else // ----------------------------   IdXML   -------------------------------------
    {
      IDMergerAlgorithm merger{};
      OPENMS_LOG_INFO << "Loading input..." << std::endl;
      vector<ProteinIdentification> mergedprots{1};
      PeptideIdentificationList mergedpeps;
      if (files.size() > 1)
      {
        for (Size f = 0; f < files.size(); ++f)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          FileHandler().loadIdentifications(files[f], prots, peps, {FileTypes::IDXML});
          if (!spectra.empty()) annotatePrecursorIntensities_(peps, spectra[f]);
          //TODO merger does not support groups yet, so clear them here right away.
          // Not so easy to implement at first sight. Merge groups whenever one protein overlaps?
          prots[0].getIndistinguishableProteins().clear();
          prots[0].getProteinGroups().clear();
          merger.insertRuns(prots, peps);
        }
        merger.returnResultsAndClear(mergedprots[0], mergedpeps);
      }
      else
      {
        FileHandler().loadIdentifications(files[0], mergedprots, mergedpeps, {FileTypes::IDXML});
        if (!spectra.empty()) annotatePrecursorIntensities_(mergedpeps, spectra[0]);
        //TODO For now we delete because we want to add new groups here.
        // Think about:
        // 1) keeping the groups and allow them to be used as a prior grouping (e.g. gene based)
        // 2) keeping the groups and store them in a separate group object to output both and compare.
        mergedprots[0].getIndistinguishableProteins().clear();
        mergedprots[0].getProteinGroups().clear();
      }

      // Currently this is needed because otherwise there might be proteins with a previous score
      // that get evaluated during FDR without a new posterior being set. (since components of size 1 are skipped)
      // Alternative would be to reset scores but this does not work well if you wanna work with i.e. user priors
      // However, this is done additionally in the Inference class after filtering, so maybe not necessary.

      IDFilter::removeUnreferencedProteins(mergedprots, mergedpeps);

      OPENMS_LOG_INFO << "Loading took " << sw.toString() << std::endl;
      sw.reset();

      //Check if score types are valid.
      try
      {
        IDScoreSwitcherAlgorithm switcher;
        Size c = 0;
        switcher.switchToGeneralScoreType(mergedpeps, IDScoreSwitcherAlgorithm::ScoreType::PEP, c);
      }
      catch(Exception::MissingInformation&)
      {
        OPENMS_LOG_FATAL_ERROR <<
              "Epifany expects a Posterior Error Probability score in all Peptide IDs." << endl;
             return ExitCodes::INCOMPATIBLE_INPUT_DATA;
      }

      BayesianProteinInferenceAlgorithm bpi1(getIntOption_("debug"));
      bpi1.setParameters(epifany_param);
      setUpMissingPeptides_(bpi1, mergedprots[0]);
      bpi1.inferPosteriorProbabilities(mergedprots, mergedpeps, greedy_group_resolution);
      OPENMS_LOG_INFO << "Inference total took " << sw.toString() << std::endl;
      sw.stop();

      if (remove_prots_wo_evidence)
      {
        OPENMS_LOG_INFO << "Postprocessing: Removing proteins without associated evidence..." << std::endl;
        IDFilter::removeUnreferencedProteins(mergedprots, mergedpeps);
        IDFilter::updateProteinGroups(mergedprots[0].getIndistinguishableProteins(), mergedprots[0].getHits());
        IDFilter::updateProteinGroups(mergedprots[0].getProteinGroups(), mergedprots[0].getHits());
      }

      bool calc_protFDR = getStringOption_("protein_fdr") == "true";
      if (calc_protFDR)
      {
        calculateProteinFDR_(mergedprots[0]);
      }

      OPENMS_LOG_INFO << "Writing inference run as first ProteinIDRun with " <<
                      mergedprots[0].getHits().size() << " proteins in " <<
                      mergedprots[0].getIndistinguishableProteins().size() <<
                      " indist. groups." << std::endl;

      //sort for output because they might have been added in a different order
      std::sort(
          mergedprots[0].getIndistinguishableProteins().begin(),
          mergedprots[0].getIndistinguishableProteins().end(),
          [](const ProteinIdentification::ProteinGroup& f,
             const ProteinIdentification::ProteinGroup& g)
          {return f.accessions < g.accessions;});

      FileHandler().storeIdentifications(out_file, mergedprots, mergedpeps, {FileTypes::IDXML});
    }
    return ExitCodes::EXECUTION_OK;
  }

  // Some thoughts about how to leverage info from different runs.
  //Fractions: Always merge (not much to leverage, maybe agreement at borders)
  // - Think about only allowing one/the best PSM per peptidoform across fractions
  //Replicates: Use matching ID and quant, also a always merge
  //Samples: In theory they could yield different proteins/pep-protein-associations
  // 3 options:
  // - don't merge: -> don't leverage peptide quant profiles (or use them repeatedly -> same as second opt.?)
  // - merge and assume same proteins: -> You can use the current graph and weigh the associations
  //   based on deviation in profiles
  // - merge and don't assume same proteins: -> We need an extended graph, that has multiple versions
  //   of the proteins for every sample

  static std::optional<const ExperimentalDesign> maybeGetExpDesign_(const std::string& filename)
  {
    if (filename.empty()) return std::nullopt;
    return std::optional<const ExperimentalDesign>(ExperimentalDesignFile::load(filename, false));
  }
};



int main(int argc, const char** argv)
{
  Epifany tool;

  return tool.main(argc, argv);
}

/// @endcond
