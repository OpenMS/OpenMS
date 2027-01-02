// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Leon Bichmann, Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/SearchEngineBase.h>

#include <OpenMS/ANALYSIS/ID/PercolatorFeatureSetHelper.h>
#include <OpenMS/ANALYSIS/ID/PeptideIndexing.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
// TODO remove this once we have handler transform support
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/PepXMLFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/FORMAT/HANDLERS/IndexedMzMLDecoder.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataChainingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataWritingConsumer.h>
#include <OpenMS/METADATA/SpectrumMetaDataLookup.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include "CometNativeIDRemapper.h"
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include "CometModification.h"
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <unordered_map>

#ifdef WITH_OPENTIMS
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#endif

#include <fstream>
#include <iomanip>
#include <regex>
#include <algorithm>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_CometAdapter CometAdapter

@brief Identifies peptides in MS/MS spectra via Comet.

<CENTER>
    <table>
        <tr>
            <th ALIGN = "center"> pot. predecessor tools </td>
            <td VALIGN="middle" ROWSPAN=2> &rarr; CometAdapter &rarr;</td>
            <th ALIGN = "center"> pot. successor tools </td>
        </tr>
        <tr>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> any signal-/preprocessing tool @n (in mzML format)</td>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDFilter or @n any protein/peptide processing tool</td>
        </tr>
    </table>
</CENTER>

@em Comet must be installed/downloaded before this wrapper can be used. OpenMS installers ship with Comet.

@warning We recommend to use Comet 2019.01 rev. 5 or later, due to a serious "empty result" bug in earlier versions (which occurs frequently on Windows; Linux seems not/less affected).

@warning Skip over 'Comet v2024.01.0', since it contains several bugs (see https://github.com/UWPR/Comet/issues/63).

Comet settings not exposed by this adapter can be directly adjusted using a param file, which can be generated using comet -p.
By default, All (!) parameters available explicitly via this param file will take precedence over the wrapper parameters.

Parameter names have been changed to match names found in other search engine adapters, however some are Comet specific.
For a detailed description of all available parameters check the Comet documentation at https://uwpr.github.io/Comet/parameters/
The default parameters are set for a high resolution instrument.

@note This adapter supports 15N labeling by specifying the 20 AA modifications 'Label:15N(x)' as fixed modifications.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_CometAdapter.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_CometAdapter.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES


class TOPPCometAdapter :
  public SearchEngineBase
{
public:
  TOPPCometAdapter() :
    SearchEngineBase("CometAdapter", "Annotates MS/MS spectra using Comet.",
             {
                 {"Eng, Jimmy K. and Jahan, Tahmina A. and Hoopmann, Michael R.",
                 "Comet: An open-source MS/MS sequence database search tool",
                 "PROTEOMICS 2013; 13-1: 22--24",
                 "10.1002/pmic.201200439"}
             })
  {
  }

protected:

  map<string,int> num_enzyme_termini {{"semi",1},{"fully",2},{"C-term unspecific", 8},{"N-term unspecific",9}};

#ifdef WITH_OPENTIMS
  BrukerTimsFile::Config getBrukerConfig_()
  {
    BrukerTimsFile::Config c;
    c.calibration_tolerance = getDoubleOption_("bruker:calibration_tolerance");
    c.calibrate = (getStringOption_("bruker:calibrate") == "true");
    c.calibration_state = getIntOption_("bruker:calibration_state");
    std::string mode = getStringOption_("bruker:export_mode");
    if (mode == "spectrum") c.export_mode = BrukerTimsFile::Config::SPECTRUM;
    else c.export_mode = BrukerTimsFile::Config::AUTO;
    return c;
  }
#endif

  void registerOptionsAndFlags_() override
  {

    registerInputFile_("in", "<file>", "", "Input file");
    setValidFormats_("in", { "mzML",
#ifdef WITH_OPENTIMS
      "d",
#endif
#ifdef WITH_THERMO_RAW
      "raw",
#endif
    });
    registerOutputFile_("out", "<file>", "", "Output file (.idXML) or directory bundle (.idparquet) containing the search results.");
    setValidFormats_("out", { "idXML", "idparquet"} );
    registerInputFile_("database", "<file>", "", "FASTA file", true, false, {"skipexists"});
    setValidFormats_("database", { "FASTA" } );
    registerInputFile_("comet_executable", "<executable>",
      // choose the default value according to the platform where it will be executed
      "comet.exe", // this is the name on ALL platforms currently...
      "The Comet executable. Provide a full or relative path, or make sure it can be found in your PATH environment.", true, false, {"is_executable"});

    //
    // Optional parameters
    //

    //Files
    registerOutputFile_("pin_out", "<file>", "", "Output file - for Percolator input", false);
    setValidFormats_("pin_out", ListUtils::create<std::string>("tsv"));
    registerInputFile_("default_params_file", "<file>", "", "Default Comet params file. All parameters of this take precedence. A template file can be generated using 'comet.exe -p'", false, false, ListUtils::create<std::string>("skipexists"));
    setValidFormats_("default_params_file", ListUtils::create<std::string>("txt"));

    //Masses
    registerDoubleOption_("precursor_mass_tolerance", "<tolerance>", 10.0, "Precursor monoisotopic mass tolerance (Comet parameter: peptide_mass_tolerance).  See also precursor_error_units to set the unit.",false);
    registerStringOption_("precursor_error_units", "<choice>", "ppm", "Unit of precursor monoisotopic mass tolerance for parameter precursor_mass_tolerance (Comet parameter: peptide_mass_units)", false);
    setValidStrings_("precursor_error_units", ListUtils::create<std::string>("amu,ppm,Da"));
    //registerIntOption_("mass_type_parent", "<num>", 1, "0=average masses, 1=monoisotopic masses", false, true);
    //registerIntOption_("mass_type_fragment", "<num>", 1, "0=average masses, 1=monoisotopic masses", false, true);
    //registerIntOption_("precursor_tolerance_type", "<num>", 0, "0=average masses, 1=monoisotopic masses", false, false);
    registerStringOption_(Constants::UserParam::ISOTOPE_ERROR, "<choice>", "off", "This parameter controls whether the peptide_mass_tolerance takes into account possible isotope errors in the precursor mass measurement. Use -8/-4/0/4/8 only for SILAC.", false, false);
    setValidStrings_(Constants::UserParam::ISOTOPE_ERROR, ListUtils::create<std::string>("off,0/1,0/1/2,0/1/2/3,-8/-4/0/4/8,-1/0/1/2/3"));

    //Fragment Ions
    registerDoubleOption_("fragment_mass_tolerance", "<tolerance>", 0.01,
                          "This is half the bin size, which is used to segment the MS/MS spectrum. Thus, the value should be a bit higher than for other search engines, since the bin might not be centered around the peak apex (see 'fragment_bin_offset')."
                          "CAUTION: Low tolerances have heavy impact on RAM usage (since Comet uses a lot of bins in this case). Consider using use_sparse_matrix and/or spectrum_batch_size.", false);
    setMinFloat_("fragment_mass_tolerance", 0.0001);
    
    registerStringOption_("fragment_error_units", "<unit>", "Da", "Fragment monoisotopic mass error units", false);
    setValidStrings_("fragment_error_units", { "Da" }); // only Da allowed
    
    registerDoubleOption_("fragment_bin_offset", "<fraction>", 0.0, "Offset of fragment bins. Recommended by Comet: low-res: 0.4, high-res: 0.0", false);
    setMinFloat_("fragment_bin_offset", 0.0);
    setMaxFloat_("fragment_bin_offset", 1.0);

    registerStringOption_("instrument", "<choice>", "high_res", "Comets theoretical_fragment_ions parameter: theoretical fragment ion peak representation, high-res: sum of intensities plus flanking bins, ion trap (low-res) ms/ms: sum of intensities of central M bin only", false);
    setValidStrings_("instrument", ListUtils::create<std::string>("low_res,high_res"));
    registerStringOption_("use_A_ions", "<num>", "false", "use A ions for PSM", false, true);
    setValidStrings_("use_A_ions", ListUtils::create<std::string>("true,false"));
    registerStringOption_("use_B_ions", "<num>", "true", "use B ions for PSM", false, true);
    setValidStrings_("use_B_ions", ListUtils::create<std::string>("true,false"));
    registerStringOption_("use_C_ions", "<num>", "false", "use C ions for PSM", false, true);
    setValidStrings_("use_C_ions", ListUtils::create<std::string>("true,false"));
    registerStringOption_("use_X_ions", "<num>", "false", "use X ions for PSM", false, true);
    setValidStrings_("use_X_ions", ListUtils::create<std::string>("true,false"));
    registerStringOption_("use_Y_ions", "<num>", "true", "use Y ions for PSM", false, true);
    setValidStrings_("use_Y_ions", ListUtils::create<std::string>("true,false"));
    registerStringOption_("use_Z_ions", "<num>", "false", "use Z ions for PSM", false, true);
    setValidStrings_("use_Z_ions", ListUtils::create<std::string>("true,false"));
    registerStringOption_("use_NL_ions", "<num>", "false", "use neutral loss (NH3, H2O) ions from b/y for PSM", false, true);
    setValidStrings_("use_NL_ions", ListUtils::create<std::string>("true,false"));

    //Search Enzyme
    vector<std::string> all_enzymes;
    ProteaseDB::getInstance()->getAllCometNames(all_enzymes);
    registerStringOption_("enzyme", "<cleavage site>", "Trypsin", "The enzyme used for peptide digestion.", false, false);
    setValidStrings_("enzyme", all_enzymes);
    registerStringOption_("second_enzyme", "<cleavage site>", "", "Additional enzyme used for peptide digestion.", false, true);
    setValidStrings_("second_enzyme", all_enzymes);

    registerStringOption_("num_enzyme_termini", "<choice>", "fully", "Specify the termini where the cleavage rule has to match", false, false);
    setValidStrings_("num_enzyme_termini", { "semi", "fully", "C-term unspecific", "N-term unspecific" } );
    registerIntOption_("missed_cleavages", "<num>", 1, "Number of possible cleavage sites missed by the enzyme. It has no effect if enzyme is unspecific cleavage.", false, false);
    setMinInt_("missed_cleavages", 0);
    setMaxInt_("missed_cleavages", 5);

    registerIntOption_("min_peptide_length", "<num>", 5, "Minimum peptide length to consider.", false);
    setMinInt_("min_peptide_length", 5);
    setMaxInt_("min_peptide_length", 63);
    registerIntOption_("max_peptide_length", "<num>", 63, "Maximum peptide length to consider.", false);
    setMinInt_("max_peptide_length", 5);
    setMaxInt_("max_peptide_length", 63);

    //Output
    registerIntOption_("num_hits", "<num>", 1, "Number of peptide hits (PSMs) per spectrum in output file", false, false);

    //mzXML/mzML parameters
    registerStringOption_("precursor_charge", "[min]:[max]", "0:0", "Precursor charge range to search (if spectrum is not annotated with a charge or if override_charge!=keep any known): 0:[num] == search all charges, 2:6 == from +2 to +6, 3:3 == +3", false, false);
    registerStringOption_("override_charge", "<choice>", "keep known search unknown", "_keep any known_: keep any precursor charge state (from input), _ignore known_: ignore known precursor charge state and use precursor_charge parameter, _ignore outside range_: ignore precursor charges outside precursor_charge range, _keep known search unknown_: keep any known precursor charge state. For unknown charge states, search as singly charged if there is no signal above the precursor m/z or use the precursor_charge range", false, false);
    setValidStrings_("override_charge", ListUtils::create<std::string>("keep any known,ignore known,ignore outside range,keep known search unknown"));
    registerIntOption_("ms_level", "<num>", 2, "MS level to analyze, valid are levels 2 (default) or 3", false, false);
    setMinInt_("ms_level", 2);
    setMaxInt_("ms_level", 3);
    registerStringOption_("activation_method", "<method>", "ALL", "If not ALL, only searches spectra of the given method", false, false);
    setValidStrings_("activation_method", ListUtils::create<std::string>("ALL,CID,ECD,ETD,PQD,HCD,IRMPD"));

    //Misc. parameters
    //scan range
    registerStringOption_("digest_mass_range", "[min]:[max]", "600:5000", "MH+ peptide mass range to analyze", false, true);
    registerIntOption_("max_fragment_charge", "<posnum>", 3, "Set maximum fragment charge state to analyze as long as still lower than precursor charge - 1. (Allowed max 5)", false, false);
    setMinInt_("max_fragment_charge", 1);
    setMaxInt_("max_fragment_charge", 5);
    registerIntOption_("max_precursor_charge", "<posnum>", 5, "set maximum precursor charge state to analyze (allowed max 9)", false, true);
    setMinInt_("max_precursor_charge", 1);
    setMaxInt_("max_precursor_charge", 9);
    registerStringOption_("clip_nterm_methionine", "<bool>", "false", "If set to true, also considers the peptide sequence w/o N-term methionine separately and applies appropriate N-term mods to it", false, false);
    setValidStrings_("clip_nterm_methionine", ListUtils::create<std::string>("true,false"));
    registerIntOption_("spectrum_batch_size", "<posnum>", 20000, "max. number of spectra to search at a time; use 0 to search the entire scan range in one batch", false, true);
    setMinInt_("spectrum_batch_size", 0);
    registerDoubleList_("mass_offsets", "<doubleoffset1, doubleoffset2,...>", {0.0}, "One or more mass offsets to search (values subtracted from deconvoluted precursor mass). Has to include 0.0 if you want the default mass to be searched.", false, true);

    // spectral processing
    registerIntOption_("minimum_peaks", "<posnum>", 10, "Required minimum number of peaks in spectrum to search (default 10)", false, true);
    registerDoubleOption_("minimum_intensity", "<posfloat>", 0.0, "Minimum intensity value to read in", false, true);
    setMinFloat_("minimum_intensity", 0.0);
    registerStringOption_("remove_precursor_peak", "<choice>", "no", "no = no removal, yes = remove all peaks around precursor m/z, charge_reduced = remove all charge reduced precursor peaks (for ETD/ECD). phosphate_loss = remove the HPO3 (-80) and H3PO4 (-98) precursor phosphate neutral loss peaks. See also remove_precursor_tolerance", false, true);
    setValidStrings_("remove_precursor_peak", ListUtils::create<std::string>("no,yes,charge_reduced,phosphate_loss"));
    registerDoubleOption_("remove_precursor_tolerance", "<posfloat>", 1.5, "one-sided tolerance for precursor removal in Thompson", false, true);
    registerStringOption_("clear_mz_range", "[minfloatmz]:[maxfloatmz]", "0:0", "for iTRAQ/TMT type data; will clear out all peaks in the specified m/z range, if not 0:0", false, true);

    //Modifications
    vector<std::string> all_mods;
    ModificationsDB::getInstance()->getAllSearchModifications(all_mods);
    registerStringList_("fixed_modifications", "<mods>", ListUtils::create<std::string>("Carbamidomethyl (C)", ','), "Fixed modifications, specified using Unimod (www.unimod.org) terms, e.g. 'Carbamidomethyl (C)' or 'Oxidation (M)'", false);
    setValidStrings_("fixed_modifications", all_mods);
    registerStringList_("variable_modifications", "<mods>", ListUtils::create<std::string>("Oxidation (M)", ','), "Variable modifications, specified using Unimod (www.unimod.org) terms, e.g. 'Carbamidomethyl (C)' or 'Oxidation (M)'", false);
    setValidStrings_("variable_modifications", all_mods);

    registerIntList_("binary_modifications", "<mods>", {}, 
        "List of modification group indices. Indices correspond to the binary modification index used by comet to group individually searched lists of variable modifications.\n" 
        "Note: if set, both variable_modifications and binary_modifications need to have the same number of entries as the N-th entry corresponds to the N-th variable_modification.\n"
        "      if left empty (default), all entries are internally set to 0 generating all permutations of modified and unmodified residues.\n"
        "      For a detailed explanation please see the parameter description in the Comet help.",
        false);

    registerIntOption_("max_variable_mods_in_peptide", "<num>", 5, "Set a maximum number of variable modifications per peptide", false, true);
    registerStringOption_("require_variable_mod", "<bool>", "false", "If true, requires at least one variable modification per peptide", false, true);
    setValidStrings_("require_variable_mod", ListUtils::create<std::string>("true,false"));

#ifdef WITH_OPENTIMS
    registerTOPPSubsection_("bruker", "Options for reading Bruker TimsTOF .d files (requires WITH_OPENTIMS)");
    registerStringOption_("bruker:export_mode", "<mode>", "auto", "Export mode: 'auto' detects DDA/DIA acquisition type, "
      "'spectrum' forces per-precursor spectra (DDA style).", false, true);
    setValidStrings_("bruker:export_mode", {"auto", "spectrum"});
    registerDoubleOption_("bruker:calibration_tolerance", "<float>", 0.0, "m/z recalibration tolerance (0 = library default)", false, true);
    setMinFloat_("bruker:calibration_tolerance", 0.0);
    registerStringOption_("bruker:calibrate", "<toggle>", "false", "Enable m/z recalibration (may fail on some datasets)", false, true);
    setValidStrings_("bruker:calibrate", {"true", "false"});
    registerIntOption_("bruker:calibration_state", "<id>", -1,
      "Calibration state of calibration.sqlite in the .d directory, a recalibration by timsControl (online lock mass) "
      "or later by DataAnalysis, MetaboScape or TASQ, to apply instead of the acquisition calibration: -1 = the latest "
      "(as the Bruker SDK), 0 = the acquisition calibration, N > 0 = the state with CalibrationState Id N (the log lists "
      "the states of a run). Applies to the m/z and 1/K0 of the peaks, also of TSF data; the m/z of DDA-PASEF "
      "precursors follow it, except for an online lock mass state (their isolation windows and TSF precursors keep "
      "their stored values).", false, true);
    setMinInt_("bruker:calibration_state", -1);
#endif

    // register peptide indexing parameter (with defaults for this search engine) TODO: check if search engine defaults are needed
    registerPeptideIndexingParameter_(PeptideIndexing().getParameters());
  }

  const vector<const ResidueModification*> getModifications_(const StringList& modNames)
  {
    vector<const ResidueModification*> modifications;

    // iterate over modification names and add to vector
    for (const auto& modification : modNames)
    {
      if (modNames.empty())
      {
        continue;
      }
      modifications.push_back(ModificationsDB::getInstance()->getModification(modification));
    }

    return modifications;
  }

  ExitCodes createParamFile_(ostream& os, const std::string& comet_version)
  {
    os << comet_version << "\n";              // required as first line in the param file
    os << "# Comet MS/MS search engine parameters file.\n";
    os << "# Everything following the '#' symbol is treated as a comment.\n";
    // Comet reads the file name in the code page of the system
    os << "database_name = " << PathUtils::forExternalProgram(getStringOption_("database")) << "\n";
    os << "decoy_search = " << 0 << "\n";                                               // 0=no (default), 1=concatenated search, 2=separate search
    os << "peff_format = 0\n";                                                          // 0=no (normal fasta, default), 1=PEFF PSI-MOD, 2=PEFF Unimod
    os << "peff_obo =\n";                                                               // path to PSI Mod or Unimod OBO file

    os << "num_threads = " << getIntOption_("threads") << "\n";                         // 0=poll CPU to set num threads; else specify num threads directly (max 64)

    // masses
    map<std::string,int> precursor_error_units;
    precursor_error_units["amu"] = 0;
    precursor_error_units["mmu"] = 1;
    precursor_error_units["ppm"] = 2;

    map<string,int> isotope_error;
    isotope_error["off"] = 0;
    isotope_error["0/1"] = 1;
    isotope_error["0/1/2"] = 2;
    isotope_error["0/1/2/3"] = 3;
    isotope_error["-8/-4/0/4/8"] = 4;
    isotope_error["-1/0/1/2/3"] = 5;

    // comet_version is something like "# comet_version 2017.01 rev. 1"
    // Remove spaces for matching
    std::string version_no_spaces = comet_version;
    version_no_spaces.erase(std::remove(version_no_spaces.begin(), version_no_spaces.end(), ' '), version_no_spaces.end());
    std::regex comet_version_regex("(\\d{4})\\.(\\d*)rev");
    std::smatch match;
    if (std::regex_search(version_no_spaces, match, comet_version_regex))
    {
      const int comet_year = std::stoi(match[1].str());
      if (StringUtils::hasSubstring(comet_version, "2024.01 rev. 0"))
      {
        OPENMS_LOG_WARN << "Comet v2024.01.0 is known to have several bugs (see https://github.com/UWPR/Comet/issues/63). Please use a different version if possible." << std::endl;
      }
      // Comet v2024.01.0 introduces "peptide_mass_tolerance_lower" and "peptide_mass_tolerance_upper" parameters
      // and deprecates "peptide_mass_tolerance" (which is buggy in this version, see https://github.com/UWPR/Comet/issues/59)
      // We need to use the new parameters from this version onwards
      double precursor_mass_tolerance = getDoubleOption_("precursor_mass_tolerance");
      if (comet_year >= 2024)
      {
        os << "peptide_mass_tolerance_lower = " << -precursor_mass_tolerance << "\n";
        os << "peptide_mass_tolerance_upper = " << precursor_mass_tolerance << "\n";
      }
      else
      { // for Comet versions before 2024, we use the old parameter
        os << "peptide_mass_tolerance = " << precursor_mass_tolerance << "\n";
      }
    }
    else
    { 
      throw OpenMS::Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                               "Error: Could not extract year from Comet version string: " + comet_version + ". Please report this to the OpenMS team.");
    }

    os << "peptide_mass_units = " << precursor_error_units[getStringOption_("precursor_error_units")] << "\n";                  // 0=amu, 1=mmu, 2=ppm
    os << "mass_type_parent = " << 1 << "\n";                    // 0=average masses, 1=monoisotopic masses
    os << "mass_type_fragment = " << 1 << "\n";                  // 0=average masses, 1=monoisotopic masses
    os << "precursor_tolerance_type = " << 1 << "\n";            // 0=MH+ (default), 1=precursor m/z; only valid for amu/mmu tolerances
    os << "isotope_error = " << isotope_error[getStringOption_(Constants::UserParam::ISOTOPE_ERROR)] << "\n";                   // 0=off, 1=0/1 (C13 error), 2=0/1/2, 3=0/1/2/3, 4=-8/-4/0/4/8 (for +4/+8 labeling)

    // search enzyme

    std::string enzyme_name = getStringOption_("enzyme");
    std::string enzyme_number =StringUtils::toStr(ProteaseDB::getInstance()->getEnzyme(enzyme_name)->getCometID());
    std::string second_enzyme_name = getStringOption_("second_enzyme");
    std::string enzyme2_number = "0";
    if (!second_enzyme_name.empty())
    {
      enzyme2_number =StringUtils::toStr(ProteaseDB::getInstance()->getEnzyme(second_enzyme_name)->getCometID());
    }

    os << "search_enzyme_number = " << enzyme_number << "\n";                // choose from list at end of this params file
    os << "search_enzyme2_number = " << enzyme2_number << "\n";              // second enzyme; set to 0 if no second enzyme
    os << "num_enzyme_termini = " << num_enzyme_termini[getStringOption_("num_enzyme_termini")] << "\n"; // 1 (semi-digested), 2 (fully digested, default), 8 C-term unspecific , 9 N-term unspecific
    os << "allowed_missed_cleavage = " << getIntOption_("missed_cleavages") << "\n";             // maximum value is 5; for enzyme search

    // Up to 9 variable modifications are supported
    // # format:  <mass> <residues> <0=variable/else binary> <max_mods_per_peptide> <term_distance> <n/c-term> <required> <neutral_loss>
    //     e.g. 79.966331 STY 0 3 -1 0 0 97.976896
    vector<std::string> variable_modifications_names = getStringList_("variable_modifications");
    const vector<const ResidueModification*> variable_modifications = getModifications_(variable_modifications_names);

    IntList binary_modifications = getIntList_("binary_modifications");
    if (!binary_modifications.empty() && binary_modifications.size() != variable_modifications.size())
    {
      throw OpenMS::Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Error: List of binary modifications needs to have same size as variable modifications.");
    }

    int max_variable_mods_in_peptide = getIntOption_("max_variable_mods_in_peptide");

    // Convert all modifications to CometModification objects
    vector<CometModification> all_mods;
    all_mods.reserve(variable_modifications.size());
    for (Size i = 0; i < variable_modifications.size(); ++i)
    {
      int binary_group = binary_modifications.empty() ? 0 : binary_modifications[i];
      all_mods.emplace_back(variable_modifications[i], binary_group, max_variable_mods_in_peptide);
    }

    // Merge compatible modifications (same mass, compatible terminal specificity)
    vector<CometModification> merged_mods = CometModification::mergeModifications(all_mods);

    if (merged_mods.size() < all_mods.size())
    {
      OPENMS_LOG_INFO << "Merged " << all_mods.size() << " variable modifications into "
                      << merged_mods.size() << " Comet entries." << std::endl;
    }

    // Check if we have too many modifications after merging
    if (merged_mods.size() > 9)
    {
      throw OpenMS::Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Error: Comet supports at most 9 variable modification entries. After merging compatible modifications, "
        + StringUtils::toStr(merged_mods.size()) + " entries remain. Consider using fewer distinct modification types.");
    }

    // Write out merged modifications
    Size var_mod_index = 0;
    for (; var_mod_index < merged_mods.size(); ++var_mod_index)
    {
      os << merged_mods[var_mod_index].toCometString(var_mod_index + 1) << "\n";
    }

    // fill remaining modification slots (if any) in Comet with "no modification"
    for (; var_mod_index < 9; ++var_mod_index)
    {
      os << "variable_mod" << std::setw(2) << std::setfill('0') << var_mod_index + 1
         << " = " << "0.0 X 0 3 -1 0 0 0.0" << "\n";
    }

    os << "max_variable_mods_in_peptide = " << getIntOption_("max_variable_mods_in_peptide") << "\n";
    os << "require_variable_mod = " << (int) (getStringOption_("require_variable_mod") == "true") << "\n";

    // fragment ion defaults
    // ion trap ms/ms:  1.0005 tolerance, 0.4 offset (mono masses), theoretical_fragment_ions = 1
    // high res ms/ms:    0.02 tolerance, 0.0 offset (mono masses), theoretical_fragment_ions = 0

    std::string instrument = getStringOption_("instrument");
    double bin_tol = getDoubleOption_("fragment_mass_tolerance") * 2; // convert 1-sided tolerance to bin size
    double bin_offset = getDoubleOption_("fragment_bin_offset");
    if (instrument == "low_res" && (bin_tol < 0.8 || bin_offset <= 0.2))
    {
      OPENMS_LOG_ERROR << "Fragment bin size (== 2x 'fragment_mass_tolerance') or offset is quite low for low-res instruments (Comet recommends 1.005 Da bin size & 0.4 Da offset). "
                       << "Current value: fragment bin size = " << bin_tol << "(=2x" << bin_tol/2 << ") and offset = " << bin_offset << ". Use the '-force' flag to continue anyway." << std::endl;
      if (!getFlag_("force"))
      {
        return ExitCodes::ILLEGAL_PARAMETERS;
      }
      OPENMS_LOG_ERROR << "You used the '-force'!" << std::endl;
    }
    else if (instrument == "high_res" && (bin_tol > 0.1 || bin_offset > 0.1))
    {
      OPENMS_LOG_ERROR << "Fragment bin size (== 2x 'fragment_mass_tolerance') or offset is quite high for high-res instruments (Comet recommends 0.02 Da bin size & 0.0 Da offset). "
                       << "Current value: fragment bin size = " << bin_tol << "(=2x" << bin_tol / 2 << ") and offset = " << bin_offset << ". Use the '-force' flag to continue anyway." << std::endl;
      if (!getFlag_("force"))
      {
        return ExitCodes::ILLEGAL_PARAMETERS;
      }
      OPENMS_LOG_ERROR << "You used the '-force'!" << std::endl;
    }

    os << "fragment_bin_tol = " << bin_tol << "\n";               // binning to use on fragment ions
    os << "fragment_bin_offset = " << bin_offset  << "\n";              // offset position to start the binning (0.0 to 1.0)
    os << "theoretical_fragment_ions = " << (int)(instrument == "low_res") << "\n";           // 0=use flanking bins as well; 1=use M bin only
    os << "use_A_ions = " << (int)(getStringOption_("use_A_ions")=="true") << "\n";
    os << "use_B_ions = " << (int)(getStringOption_("use_B_ions")=="true") << "\n";
    os << "use_C_ions = " << (int)(getStringOption_("use_C_ions")=="true") << "\n";
    os << "use_X_ions = " << (int)(getStringOption_("use_X_ions")=="true") << "\n";
    os << "use_Y_ions = " << (int)(getStringOption_("use_Y_ions")=="true") << "\n";
    os << "use_Z_ions = " << (int)(getStringOption_("use_Z_ions")=="true") << "\n";
    os << "use_NL_ions = " << (int)(getStringOption_("use_NL_ions")=="true") << "\n";                         // 0=no, 1=yes to consider NH3/H2O neutral loss peaks

    // output
    os << "output_sqtstream = " << 0 << "\n";                    // 0=no, 1=yes  write sqt to standard output
    os << "output_sqtfile = " << 0 << "\n";                      // 0=no, 1=yes  write sqt file
    os << "output_txtfile = " << 0 << "\n";                     // 0=no, 1=yes  write tab-delimited txt file
    os << "output_pepxmlfile = " << 1 << "\n";                   // 0=no, 1=yes  write pep.xml file
    os << "export_additional_pepxml_scores = " << 1 << "\n";     // Hidden parameter of comet that adds additional comet scores to the pep.xml

    os << "output_percolatorfile = " << !getStringOption_("pin_out").empty() << "\n";              // 0=no, 1=yes  write Percolator tab-delimited input file
    os << "print_expect_score = " << 1 << "\n";                  // 0=no, 1=yes to replace Sp with expect in out & sqt
    os << "num_output_lines = " << getIntOption_("num_hits") << "\n";                    // num peptide results to show
    os << "show_fragment_ions = " << 0 << "\n";                  // 0=no, 1=yes for out files only
    os << "sample_enzyme_number = " << enzyme_number << "\n";                // Sample enzyme which is possibly different than the one applied to the search.

    // mzXML parameters
    map<string,int> override_charge;
    override_charge["keep any known"] = 0;
    override_charge["ignore known"] = 1;
    override_charge["ignore outside range"] = 2;
    override_charge["keep known search unknown"] = 3;

    int precursor_charge_min(0), precursor_charge_max(0);
    if (!parseRange_(getStringOption_("precursor_charge"), precursor_charge_min, precursor_charge_max))
    {
      OPENMS_LOG_INFO << "precursor_charge range not set. Defaulting to 0:0 (disable charge filtering)." << endl;
    }

    os << "scan_range = " << "0 0" << "\n";                        // start and scan scan range to search; 0 as 1st entry ignores parameter
    os << "precursor_charge = " << precursor_charge_min << " " << precursor_charge_max << "\n";                  // precursor charge range to analyze; does not override any existing charge; 0 as 1st entry ignores parameter
    os << "override_charge = " << override_charge[getStringOption_("override_charge")] << "\n";                     // 0=no, 1=override precursor charge states, 2=ignore precursor charges outside precursor_charge range, 3=see online
    os << "ms_level = " << getIntOption_("ms_level") << "\n";                            // MS level to analyze, valid are levels 2 (default) or 3
    os << "activation_method = " << getStringOption_("activation_method") << "\n";                 // activation method; used if activation method set; allowed ALL, CID, ECD, ETD, PQD, HCD, IRMPD

    // misc parameters
    double digest_mass_range_min(600.0), digest_mass_range_max(5000.0);
    if (!parseRange_(getStringOption_("digest_mass_range"), digest_mass_range_min, digest_mass_range_max))
    {
      OPENMS_LOG_INFO << "digest_mass_range not set. Defaulting to 600.0 5000.0." << endl;
    }

    os << "digest_mass_range = " << digest_mass_range_min << " " << digest_mass_range_max << "\n";        // MH+ peptide mass range to analyze
    os << "num_results = " << 100 << "\n";                       // number of search hits to store internally
    os << "skip_researching = " << 1 << "\n";                    // for '.out' file output only, 0=search everything again (default), 1=don't search if .out exists
    os << "max_fragment_charge = " << getIntOption_("max_fragment_charge") << "\n";                 // set maximum fragment charge state to analyze (allowed max 5)
    os << "max_precursor_charge = " << getIntOption_("max_precursor_charge") << "\n";                // set maximum precursor charge state to analyze (allowed max 9)
    os << "nucleotide_reading_frame = " << 0 << "\n";            // 0=proteinDB, 1-6, 7=forward three, 8=reverse three, 9=all six
    os << "clip_nterm_methionine = " << (int)(getStringOption_("clip_nterm_methionine")=="true") << "\n";              // 0=leave sequences as-is; 1=also consider sequence w/o N-term methionine
    os << "peptide_length_range = " << getIntOption_("min_peptide_length") << " " << getIntOption_("max_peptide_length") << "\n";                       // minimum and maximum peptide length to analyze (default 5 63; max length 63)
    os << "spectrum_batch_size = " << getIntOption_("spectrum_batch_size") << "\n";                 // max. // of spectra to search at a time; 0 to search the entire scan range in one loop
    os << "max_duplicate_proteins = 20\n";                       // maximum number of protein names to report for each peptide identification; -1 reports all duplicates
    os << "equal_I_and_L = 1\n";
    os << "output_suffix =\n";                                   // add a suffix to output base names i.e. suffix "-C" generates base-C.pep.xml from base.mzXML input
    os << "mass_offsets = " << ListUtils::concatenate(getDoubleList_("mass_offsets"), " ") << "\n"; // one or more mass offsets to search (values subtracted from deconvoluted precursor mass)
    os << "precursor_NL_ions =\n"; //  one or more precursor neutral loss masses, will be added to xcorr analysis 

    // spectral processing
    map<string,int> remove_precursor_peak;
    remove_precursor_peak["no"] = 0;
    remove_precursor_peak["yes"] = 1;
    remove_precursor_peak["charge_reduced"] = 2;
    remove_precursor_peak["phosphate_loss"] = 3;

    double clear_mz_range_min(0.0), clear_mz_range_max(0.0);
    if (!parseRange_(getStringOption_("clear_mz_range"), clear_mz_range_min, clear_mz_range_max))
    {
      OPENMS_LOG_INFO << "clear_mz_range not set. Defaulting to 0:0 (disable m/z filter)." << endl;
    }

    os << "minimum_peaks = " << getIntOption_("minimum_peaks") << "\n";                      // required minimum number of peaks in spectrum to search (default 10)
    os << "minimum_intensity = " << getDoubleOption_("minimum_intensity") << "\n";                   // minimum intensity value to read in
    os << "remove_precursor_peak = " << remove_precursor_peak[getStringOption_("remove_precursor_peak")] << "\n";               // 0=no, 1=yes, 2=all charge reduced precursor peaks (for ETD), 3=phosphate neutral loss peaks
    os << "remove_precursor_tolerance = " << getDoubleOption_("remove_precursor_tolerance") << "\n";        // +- Da tolerance for precursor removal
    os << "clear_mz_range = " << clear_mz_range_min << " " << clear_mz_range_max << "\n";                // for iTRAQ/TMT type data; will clear out all peaks in the specified m/z range


    // write fixed modifications - if not specified residue parameter is zero
    // Aminoacid:
    //      add_AA.OneletterCode_AA.ThreeLetterCode = xxx
    // Terminus:
    //      add_N/Cterm_peptide = xxx       protein not available yet
    vector<std::string> fixed_modifications_names = getStringList_("fixed_modifications");
    const vector<const ResidueModification*> fixed_modifications = getModifications_(fixed_modifications_names);

    // merge duplicates, targeting the same AA
    std::map<std::string, double> mods;
    // Comet sets Carbamidometyl (C) as modification as default even if not specified.
    // Therefore there is the need to set it to 0, unless its set as flag (see loop below)
    mods["add_C_cysteine"] = 0;

    for (const auto& fm : fixed_modifications)
    {
      // check modification (amino acid or terminal)
      std::string AA(1, fm->getOrigin()); // X (constructor) or amino acid (e.g. K)
      std::string term_specificity = fm->getTermSpecificityName(); // N-term, C-term, none
      if ((AA != "X") && (term_specificity == "none"))
      {
        const Residue* r = ResidueDB::getInstance()->getResidue(AA);
        std::string name = r->getName();
        mods["add_" + r->getOneLetterCode() + "_" + StringUtils::toLower(name)] += fm->getDiffMonoMass();
      }
      else if (term_specificity == "N-term" || term_specificity == "C-term")
      {
        mods["add_" + term_specificity.erase(1,1) + "_peptide"] += fm->getDiffMonoMass();
      }
      else if (term_specificity == "Protein N-term" || term_specificity == "Protein C-term")
      {
        term_specificity.erase(0,8); // remove "Protein "
        mods["add_" + term_specificity.erase(1,1) + "_protein"] += fm->getDiffMonoMass();
      }
    }
    for (const auto& mod : mods)
    {
      os << mod.first << " = " << mod.second << "\n";
    }

    // COMET_ENZYME_INFO _must_ be at the end of this parameters file
    os << "[COMET_ENZYME_INFO]" << "\n";
    os << "0.  No_enzyme              0      -           -" << "\n";
    os << "1.  Trypsin                1      KR          P" << "\n";
    os << "2.  Trypsin/P              1      KR          -" << "\n";
    os << "3.  Lys_C                  1      K           P" << "\n";
    os << "4.  Lys_N                  0      K           -" << "\n";
    os << "5.  Arg_C                  1      R           P" << "\n";
    os << "6.  Asp_N                  0      D           -" << "\n";
    os << "7.  CNBr                   1      M           -" << "\n";
    os << "8.  Glu_C                  1      DE          P" << "\n";
    os << "9.  PepsinA                1      FL          P" << "\n";
    os << "10. Chymotrypsin           1      FWYL        P" << "\n";
    os << "11. No_cut                 1      @           @" << "\n";
    os << "12. Arg-C/P                1.     R           _" << "\n";
    os << "13. Lys-C/P                1      K           -" << "\n";
    os << "14. Leukocyte_elastase     1      ALIV        -" << "\n";
    os << "15. Chymotrypsin/P         1      FWYL        -" << "\n";
    os << "16. Asp-N/B                0      D           -" << "\n";
    os << "17. Asp-N_ambic            0      DE          -" << "\n";
    os << "18. Formic_acid            1      D           -" << "\n";
    os << "19. TrypChymo              1      FYWLKR      P" << "\n";
    os << "20. V8-DE                  1      DE          P" << "\n";
    os << "21. V8-E                   1      E           P" << "\n";
    os << "22. proline_endopeptidase  1      P           -" << "\n";
    os << "23. Alpha-lytic_protease   1      TASV        -" << "\n";
    os << "24. 2-iodobenzoate         1      W           -" << "\n";
    os << "25. iodosobenzoate         1      W           -" << "\n";
    os << "26. staphylococcal_protease/D 1   E           -" << "\n";
    os << "27. proline-endopeptidase/HKR 1   P           -" << "\n";
    os << "28. Glu-CP                 1      DE          P" << "\n";
    os << "29. PepsinA__P             1      FL          P" << "\n";
    os << "30. cyanogen-bromide       1      M           -" << "\n";
    os << "31. Clostripain/P          1      R           -" << "\n";
    os << "32. elastase-trypsin-chymotrypsin 1 ALIVKRWFY P" << "\n";

    return ExitCodes::EXECUTION_OK;
  }

  ExitCodes main_(int, const char**) override
  {
    //-------------------------------------------------------------
    // parsing parameters
    //-------------------------------------------------------------

    // do this early, to see if comet is installed
    std::string comet_executable = getStringOption_("comet_executable");
    TempDir tmp_dir(debug_level_ >= 2);

    writeDebug_("Comet is writing the default parameter file...", 1);
    
    TOPPBase::ExitCodes exit_code = runExternalProcess_(comet_executable, {"-p"}, tmp_dir.getPath());
    if (exit_code != EXECUTION_OK)
    {
      return exit_code; // will do the right thing, since it's correctly mapping TOPPBase exit codes
    }
    // the first line of 'comet.params.new' contains a string like: "# comet_version 2017.01 rev. 1"
    std::string comet_version; 
    {
      std::ifstream ifs(to_path(tmp_dir.getPath() + "/comet.params.new"));
      getline(ifs, comet_version);
    }
    writeDebug_("Comet Version extracted is: '" + comet_version + "\n", 2);

    //-------------------------------------------------------------
    // reading input
    //-------------------------------------------------------------


    int ms_level = getIntOption_("ms_level");
    std::string inputfile_name = getRawfileName(ms_level);
    std::string out = getStringOption_("out");
    std::string db_name = getDBFilename();

    // tmp_dir
    std::string tmp_pepxml = tmp_dir.getPath() + "result.pep.xml";
    std::string tmp_pin = tmp_dir.getPath() + "result.pin";
    std::string default_params = getStringOption_("default_params_file");
    std::string tmp_file;

    // default params given or to be written
    if (default_params.empty())
    {
        tmp_file = tmp_dir.getPath() + "param.txt";
        ofstream os(to_path(tmp_file));
        auto ret = createParamFile_(os, comet_version);
        os.close();
        if (ret != EXECUTION_OK)
        {
          return ret;
        }
    }
    else
    {
        tmp_file = default_params;
    }

    // Load input data — branch on file type
    MSExperiment exp;
    std::string input_file_with_index = inputfile_name;

#ifdef WITH_THERMO_RAW
    const bool is_thermo_raw = (FileHandler::getType(inputfile_name) == FileTypes::RAW);
#endif
#ifdef WITH_OPENTIMS
    const bool is_bruker_d = (FileHandler::getType(inputfile_name) == FileTypes::BRUKER_TDF);
#endif

#ifdef WITH_THERMO_RAW
    if (is_thermo_raw)
    {
      // Stream .raw via FileHandler (dispatches to ThermoRawFile) into a temporary
      // mzML, scan by scan. Only the target MS level is read. The spectrum metadata
      // (without peaks) is kept in exp for post-processing.
      // Thermo native IDs are "scan=N" with monotonic N — mzParser handles
      // them correctly, so no native ID rewriting is needed (unlike the
      // Bruker path below where "frame=F scan=S" triggers a sort UB).
      FileHandler fh;
      fh.getOptions().clearMSLevels();
      fh.getOptions().addMSLevel(ms_level);
      auto tmp_mzml = TempFiles::getTemporaryFile() + ".mzML";
      {
        PlainMSDataWritingConsumer writer(tmp_mzml);
        MSDataTransformingConsumer metadata;
        metadata.setExperimentalSettingsFunc([&exp](const ExperimentalSettings& s) { exp.getExperimentalSettings() = s; });
        metadata.setSpectraProcessingFunc([&exp](MSSpectrum& s)
        {
          MSSpectrum meta;
          meta.copyMetaDataFrom(s);
          exp.addSpectrum(std::move(meta));
        });
        std::vector<Interfaces::IMSDataConsumer*> consumers{&writer, &metadata};
        MSDataChainingConsumer chain(consumers);
        fh.transformExperiment(inputfile_name, &chain, {FileTypes::RAW}, log_type_);
        writer.finalize(); // a truncated temporary file must not be searched
      }
      input_file_with_index = tmp_mzml;

      OPENMS_LOG_INFO << "Converted " << exp.size() << " MS" << ms_level
                      << " spectra from Thermo .raw file." << std::endl;
    }
    else
#endif
#ifdef WITH_OPENTIMS
    if (is_bruker_d)
    {
      // Load .d via BrukerTimsFile. Skip MS1 loading for MS2 searches since
      // Comet only searches MS2 — cuts load time substantially.
      auto bruker_config = getBrukerConfig_();
      if (ms_level == 2)
        bruker_config.load_ms1 = false;
      BrukerTimsFile tims_file;
      tims_file.setLogType(log_type_);
      tims_file.load(inputfile_name, exp, bruker_config);

      // Filter to target MS level only (Comet only needs MS2). Redundant when
      // load_ms1=false for MS2 searches but kept for safety / MS1 searches.
      std::erase_if(exp.getSpectra(), [&](const MSSpectrum& s) { return s.getMSLevel() != static_cast<UInt>(ms_level); });

      OPENMS_LOG_INFO << "Loaded " << exp.size() << " MS" << ms_level << " spectra from Bruker .d directory." << std::endl;

      if (!exp.empty())
      {
        writeDebug_("First native ID from .d: " + exp[0].getNativeID(), 2);
        writeDebug_("Last native ID from .d: " + exp[exp.size() - 1].getNativeID(), 2);
      }

      // Rewrite native IDs to "index=N" (monotonic) before the temp-mzML write.
      //
      // Bruker .d DDA native IDs are of the form "frame=F scan=S precursor=P".
      // Comet's bundled mzParser (MSToolkit/saxmzmlhandler.cpp) greps for "scan="
      // anywhere in the id and uses atoi of the following digits as its sort
      // key. Because `scan=S` here is the TIMS isolation-window start (not a
      // monotonic counter), mzParser detects "unsorted" scans and falls into
      // a std::sort with a strict-weak-ordering-violating comparator
      // (cindex::compare returns true for equal values) → undefined behavior
      // → segfault in std::string shuffling.
      //
      // Workaround: rewrite native IDs to `index=N` (counter path, no atoi
      // on scan=) before handing the mzML to Comet. Preserve the original
      // native ID on each spectrum so post-Comet PSMs can be translated back.
      CometNativeIDRemapper::rewriteToIndex(exp);

      // Write to temporary indexed mzML for Comet
      auto tmp_mzml = TempFiles::getTemporaryFile() + ".mzML";
      MzMLFile().store(tmp_mzml, exp);
      input_file_with_index = tmp_mzml;

      // Free peak data but keep spectrum metadata (native IDs, drift times)
      // needed for IM annotation in post-processing.
      for (auto& spec : exp.getSpectra()) { spec.clear(false); }
    }
    else
#endif
    {
      // Existing mzML path.
      //
      // Load spectrum metadata (no peak data) unconditionally — needed for
      // post-Comet annotation in all cases AND to detect Bruker-originated
      // mzML (.d → FileConverter → .mzML) that triggers mzParser's sort-UB.
      MzMLFile mzml_file{};
      mzml_file.getOptions().setFillData(false);
      mzml_file.getOptions().clearMSLevels();
      mzml_file.getOptions().addMSLevel(ms_level);
      mzml_file.load(inputfile_name, exp);

      const bool is_bruker_mzml = !exp.empty()
        && StringUtils::hasSubstring(exp[0].getNativeID(), "frame=");

      if (is_bruker_mzml)
      {
        // Bruker-originated mzML contains "frame=F scan=S" native IDs that
        // trigger Comet's mzParser sort-UB (same root cause as the direct .d
        // path above). Reload with peak data, rewrite IDs, write temp mzML.
        OPENMS_LOG_WARN << "Warning: Bruker-originated mzML detected (native IDs contain 'frame='). "
                        << "Writing a temporary mzML with rewritten native IDs for Comet compatibility "
                        << "(works around a sorting bug in Comet's mzParser). "
                        << "To avoid this overhead, use .d input directly." << std::endl;

        exp.clear(true);
        MzMLFile mzml_full;
        mzml_full.getOptions().clearMSLevels();
        mzml_full.getOptions().addMSLevel(ms_level);
        mzml_full.load(inputfile_name, exp);

        CometNativeIDRemapper::rewriteToIndex(exp);

        auto tmp_mzml = TempFiles::getTemporaryFile() + ".mzML";
        MzMLFile().store(tmp_mzml, exp);
        input_file_with_index = tmp_mzml;

        for (auto& spec : exp.getSpectra()) { spec.clear(false); }
      }
      else
      {
        // Non-Bruker mzML: exp already has metadata from the load above.
        // Only need to ensure Comet gets an indexed file. Use a fresh
        // MzMLFile instance — mzml_file was already used for the metadata
        // load and reusing it for hasIndex/transform could carry stale state.
        MzMLFile mzml_index_check;
        if (!mzml_index_check.hasIndex(inputfile_name))
        {
          OPENMS_LOG_WARN << "The mzML file provided to CometAdapter is not indexed, but comet requires one. "
                          << "We will add an index by writing a temporary file. If you run this analysis more often, consider indexing your mzML in advance!" << std::endl;
          auto tmp_file_mzml = TempFiles::getTemporaryFile() + ".mzML";
          PlainMSDataWritingConsumer consumer(tmp_file_mzml);
          consumer.getOptions().addMSLevel(ms_level);
          bool skip_full_count = true;
          mzml_index_check.transform(inputfile_name, &consumer, skip_full_count);
          consumer.finalize(); // a truncated temporary file must not be searched
          input_file_with_index = tmp_file_mzml;
        }
      }
    }

    //-------------------------------------------------------------
    // calculations
    //-------------------------------------------------------------
    std::string paramP = "-P" + tmp_file;
    // comet appends '.pep.xml' to -N itself, so hand it the stem (stripExtension removes the whole '.pep.xml')
    std::string paramN = "-N" + FileHandler::stripExtension(tmp_pepxml);
    std::vector<std::string> arguments = {paramP, paramN, input_file_with_index};

    //-------------------------------------------------------------
    // run comet
    //-------------------------------------------------------------
    // Comet execution with the executable and the arguments StringList
    exit_code = runExternalProcess_(comet_executable, arguments);
    if (exit_code != EXECUTION_OK)
    {
      return exit_code;
    }
    //-------------------------------------------------------------
    // writing IdXML output
    //-------------------------------------------------------------

    // read the pep.xml put of Comet and write it to idXML

    vector<std::string> fixed_modifications_names = getStringList_("fixed_modifications");
    vector<std::string> variable_modifications_names = getStringList_("variable_modifications");

    PeptideIdentificationList peptide_identifications;
    vector<ProteinIdentification> protein_identifications;

    writeDebug_("load PepXMLFile", 1);
    PepXMLFile pepfile{};
    pepfile.setPreferredFixedModifications(getModifications_(fixed_modifications_names));
    pepfile.setPreferredVariableModifications(getModifications_(variable_modifications_names));
    pepfile.load(tmp_pepxml, protein_identifications, peptide_identifications);
    writeDebug_("write idXMLFile", 1);
    writeDebug_(out, 1);

    //Whatever the pepXML says, overwrite origin as the input mzML
    protein_identifications[0].setPrimaryMSRunPath({inputfile_name}, exp);
    // seems like version is not correctly parsed from pepXML. Overwrite it here.
    protein_identifications[0].setSearchEngineVersion(comet_version);
    // TODO let this be parsed by the pepXML parser if this info is present there.
    protein_identifications[0].getSearchParameters().enzyme_term_specificity =
    static_cast<EnzymaticDigestion::Specificity>(num_enzyme_termini[getStringOption_("num_enzyme_termini")]);
    protein_identifications[0].getSearchParameters().charges = getStringOption_("precursor_charge");
    protein_identifications[0].getSearchParameters().db = getStringOption_("database");

    // write all (!) parameters as metavalues to the search parameters
    if (!protein_identifications.empty())
    {
      DefaultParamHandler::writeParametersToMetaValues(this->getParam_(), protein_identifications[0].getSearchParameters(), this->getToolPrefix());
    }

    // if "reindex" parameter is set to true will perform reindexing
    if (auto ret = reindex_(protein_identifications, peptide_identifications); ret != EXECUTION_OK) return ret;

    // Parse ion mobility information if present
    bool all_ids_have_im = SpectrumMetaDataLookup::addMissingIMToPeptideIDs(peptide_identifications, exp);
    if (all_ids_have_im)
    {
      protein_identifications[0].setMetaValue(Constants::UserParam::IM, exp.getSpectrum(0).getDriftTimeUnitAsString());
    }
#ifdef WITH_OPENTIMS
    else if (is_bruker_d)
    {
      OPENMS_LOG_WARN << "Warning: Bruker .d input but not all peptide IDs could be annotated with ion mobility values. "
                      << "This may indicate a native ID mismatch between the .d data and Comet results." << std::endl;
    }
#endif

    // Parse FAIMS compensation voltage if present
    SpectrumMetaDataLookup::addMissingFAIMSToPeptideIDs(peptide_identifications, exp);

    // Translate PSM spectrum references back from "index=N" (the rewritten form
    // we handed to Comet to work around the mzParser sort bug) to the original
    // Bruker native ID. Fires for both direct .d input AND Bruker-originated
    // mzML (.d → FileConverter → .mzML → CometAdapter). Detection is via the
    // original_native_id MetaValue set during the rewrite — no is_bruker_d
    // guard needed.
    CometNativeIDRemapper::translateReferencesBack(exp, peptide_identifications);

    // add percolator features
    StringList feature_set;
    PercolatorFeatureSetHelper::addCOMETFeatures(peptide_identifications, feature_set);
    protein_identifications.front().getSearchParameters().setMetaValue("extra_features", ListUtils::concatenate(feature_set, ","));

    FileHandler().storeIdentifications(out, protein_identifications, peptide_identifications, {FileTypes::IDXML, FileTypes::IDPARQUET});

    //-------------------------------------------------------------
    // create (move) optional pin output
    //-------------------------------------------------------------

    std::string pin_out = getStringOption_("pin_out");
    if (!pin_out.empty())
    { // move the temporary file to the actual destination:
      if (!File::rename(tmp_pin, pin_out))
      {
        return CANNOT_WRITE_OUTPUT_FILE;
      }
    }

    return EXECUTION_OK;
  }

};


int main(int argc, const char** argv)
{
  TOPPCometAdapter tool;

  return tool.main(argc, argv);
}

/// @endcond
