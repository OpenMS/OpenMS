// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/ANALYSIS/OPENSWATH/ChromatogramExtractor.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMFeatureFinderScoring.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SimpleOpenMSSpectraAccessFactory.h>
#include <OpenMS/ANALYSIS/TARGETED/TargetedExperiment.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/FEATUREFINDER/ElutionModelFitter.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderAlgorithmPickedHelperStructs.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderAlgorithmMetaboIdent.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <cmath>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_FeatureFinderMetaboIdent FeatureFinderMetaboIdent

@brief Detects features in MS1 data corresponding to small molecule identifications.

<CENTER>
 <table>
   <tr>
     <td ALIGN="center" BGCOLOR="#EBEBEB"> pot. predecessor tools </td>
     <td VALIGN="middle" ROWSPAN=2> &rarr; FeatureFinderMetaboIdent &rarr;</td>
     <td ALIGN="center" BGCOLOR="#EBEBEB"> pot. successor tools </td>
   </tr>
   <tr>
     <td VALIGN="middle" ALIGN="center" ROWSPAN=1> @ref TOPP_PeakPickerHiRes (optional) </td>
     <td VALIGN="middle" ALIGN="center" ROWSPAN=1> @ref TOPP_TextExporter</td>
   </tr>
 </table>
</CENTER>

This tool detects quantitative features in MS1 data for a list of targets, typically small molecule/metabolite identifications.
It uses algorithms for targeted data analysis from the OpenSWATH pipeline.

@note This tool is still experimental!

@see @ref TOPP_FeatureFinderIdentification - targeted feature detection based on peptide identifications.

<B>Input format</B>

Spectra are expected in centroided or profile mode. Only MS1 level spectra are considered for feature detection.

The targets to quantify have to be specified in a tab-separated text file that is passed via the @p id parameter.
This file has to start with the following header line, defining its columns:
<pre>
<TT>CompoundName    SumFormula    Mass    Charge    RetentionTime    RetentionTimeRange    IsoDistribution    [IonMobility]    [Adduct]</TT>
</pre>

Every subsequent line defines a target.
(Except lines starting with "#", which are considered as comments and skipped.)
The following requirements apply:
- @p CompoundName: unique name for the target compound
- @p SumFormula [optional]: chemical sum formula (see @ref OpenMS::EmpiricalFormula) to compute mass; if no @p Adduct column is provided, protonation ([M+H]+) is assumed in positive mode and deprotonation ([M-H]-) in negative mode
- @p Mass: neutral mass; if zero calculated from @p Formula 
- @p Charge: charge state, or comma-separated list of multiple charges. Use negative values (-1, -2, etc.) for negative ionization mode.
- @p RetentionTime: retention time (RT), or comma-separated list of multiple RTs
- @p RetentionTimeRange: RT window around @p RetentionTime for chromatogram extraction, either one value or one per @p RT entry; if zero parameter @p extract:rt_window is used
- @p IsoDistribution: comma-separated list of relative abundances of isotopologues (see @ref OpenMS::IsotopeDistribution); if zero calculated from @p Formula
- @p IonMobility [optional]: ion mobility value, or comma-separated list of multiple values (one per RT entry); if not provided or zero, no IM
filtering is performed. The extraction window is controlled by parameter @p extract:im_window.
- @p Adduct [optional]: adduct string in standard notation (e.g. @c [M+H]+, @c [M+Na]+, @c [M-H]-, @c [2M+H]+); used to compute the target m/z via AdductInfo; if omitted, defaults to @c [M+H]+ for positive charges and @c [M-H]- for negative charges.
When an @p Adduct column is present it takes precedence over the legacy workaround of encoding adducts in @p SumFormula (e.g. @c Na1H-1).

In the simplest case, only @p CompoundName, @p SumFormula, @p Charge and @p RetentionTime need to be given, all other values may be zero.
Every combination of compound (mass), RT and charge defines one target for feature detection.
For ion mobility data, an optional @p IonMobility column can be added to filter extraction by ion mobility.

<B>Choosing the extraction and detection parameters</B>

The defaults do not fit every LC-MS setup, and unsuitable values are the most common reason for features that are missing, cut off or
quantified differently than by an untargeted feature finder (e.g. @ref TOPP_FeatureFinderMetabo):

- @p extract:mz_window is the @em full width of the m/z window: a value of 10 extracts the signal within +/- 5 ppm of the target m/z.
(The @p mass_error_ppm of @ref TOPP_FeatureFinderMetabo is a +/- tolerance instead.)
The target m/z is calculated from the formula or mass, or - when re-quantifying features - comes from another run or a consensus feature, so the window has to cover the mass error of the run.
A window that is too narrow leaves gaps in the extracted chromatograms; the features are then missed, or only part of the elution peak is found.
- @p detect:peak_width is the expected width of the elution peaks: the chromatograms are smoothed with a Gaussian of this width before peaks are picked.
About twice the width (FWHM) of the elution peaks in the data is a suitable value.
The default (20 seconds) suits elution peaks of about 5 to 10 seconds (FWHM); for narrower peaks the warning below suggests a smaller value. A value that is much wider than the elution peaks (e.g. the former default of 60 seconds with the peaks of a few seconds that are typical for (U)HPLC metabolomics data) merges
neighboring peaks at the m/z of a target (e.g. isomers) into one feature, so that targets go missing or get the intensity of a neighbor, and the features extend beyond the signal.
With many targets close to each other (e.g. when the features of an untargeted feature finder are re-quantified), the wider features are also more often removed as overlapping (see below).
A much smaller value than the width of the peaks picks up noise and gives less reproducible intensities; there is no warning for a value that is too small (e.g. the default for peaks wider than about 10 seconds).
@p detect:min_peak_width (the minimum width of a feature) is relative to @p detect:peak_width if it is below 1: with the defaults it is 4 seconds (12 seconds with the former default of 60 seconds).
A warning is given if the value is much larger than the elution peaks that were found, together with their median width (FWHM) and a suggested value: twice that width, but at least eight times the time between two MS1 spectra (a smaller value hardly smooths, and peaks with few data points are lost).
The warning appears when @p detect:peak_width is more than twice the suggested value.
This check uses the widths of the elution models, so there is no such warning without them (@p model:type @c none, or no valid model).
The widths of the elution models depend somewhat on @p detect:peak_width (the models are fitted between the feature borders), so on noisy data, or with few targets (whose models may be those of noise), the warning can come back with a still smaller value after the suggested value was set.
- @p extract:rt_window (or the @p RetentionTimeRange of a target) is the width of the RT window around the target RT in which a feature is searched.
Among the feature candidates in that window, the one closest to the target RT is kept.
It has to cover the elution peak and the expected RT deviation of the target.
The default is 240 seconds, i.e. +/- 120 seconds around the target RT, whatever the value of @p detect:peak_width (it was four times @p detect:peak_width before, which is 240 seconds for the former default of 60 seconds; a value of 0 still gives four times @p detect:peak_width).
Targets whose RT may be further off than that (e.g. RTs from a library, another LC setup or runs that were not aligned) need a larger @p extract:rt_window; they are not found otherwise. A smaller window saves run time and avoids picking a neighboring peak of the same m/z if the target RTs are accurate, but targets that elute outside of it are missed.
A warning is given if at least three features, and more than a quarter of all, are near the edge of the RT window of their target (more than three quarters of half the window away from the target RT), which indicates a window that is too narrow; it names @p extract:rt_window or the @p RetentionTimeRange of the targets, depending on which window these features use. Targets that are entirely outside of their window cannot be noticed.
- Features of different targets that claim the same signal (overlapping mass traces) are resolved: only the one closest to its target RT is kept.
The number of removed features is reported on the command line, and the remaining feature lists them in its @p overlap_removed meta value.

To find out why a target has no (or an unexpected) feature, look at the extracted chromatograms (@p chrom_out) and at the feature candidates before filtering (@p candidates_out).

<B>Ion Mobility Support (experimental)</B>

This tool supports two types of ion mobility data:

@b FAIMS (Field Asymmetric Ion Mobility Spectrometry):
FAIMS data is automatically detected based on compensation voltage (CV) annotations in the mzML file.
The data is split by CV and processed separately for each voltage group.
Features representing the same analyte detected at different CV values are merged by default (controlled by @p faims:merge_features).
No special preparation of the input mzML file is required.

@b Bruker @b TimsTOF (trapped ion mobility):
The .d directory (or a zipped .d.zip) can be given as input directly: its MS1 data is read as one spectrum per
frame, with the ion mobility of every peak. An mzML file with the same layout can be created with msconvert and
its @p --combineIonMobilitySpectra option:
@code
msconvert input.d --mzML --combineIonMobilitySpectra -o output_dir
@endcode
Ion mobility values for targets can be specified in the @p IonMobility column of the input TSV file.
The extraction window is controlled by @p extract:im_window.

<B>Output format</B>

The main output (parameter @p out) is a featureXML file containing the detected features, with annotations in meta data entries.
This file can be visualized in TOPPView - perhaps most usefully as a layer on top of the LC-MS data that gave rise to it.
Compound annotations of features (@p Name entries from the @p id input) can be shown by clicking the "Show feature annotation" button in the tool bar and selecting "Label meta data".
Positions of targets for which no feature was detected can be shown by clicking the "Show unassigned peptide identifications" button and selecting "Show label meta data".

To export the data from the featureXML file to a tabular text file (CSV), use @ref TOPP_TextExporter with the options @p no_ids and <TT>feature:add_metavalues 0</TT> (to include all meta data annotations).
In the result, the information from the @p CompoundName, @p SumFormula, @p Charge and @p RetentionTime columns from the input will be in the @p label, @p sum_formula, @p charge and @p expected_rt columns, respectively.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_FeatureFinderMetaboIdent.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_FeatureFinderMetaboIdent.html

*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES


class TOPPFeatureFinderMetaboIdent :
  public TOPPBase
{
public:
  TOPPFeatureFinderMetaboIdent() :
    TOPPBase("FeatureFinderMetaboIdent", "Detects features in MS1 data based on metabolite identifications.")
  {
  }

protected:

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input file: LC-MS raw data");
    setValidFormats_("in", {"mzML",
#ifdef WITH_OPENTIMS
      "d",
#endif
#ifdef WITH_THERMO_RAW
      "raw",
#endif
    });
    registerInputFile_("id", "<file>", "", "Input file: Metabolite identifications");
    setValidFormats_("id", ListUtils::create<std::string>("tsv"));
    registerOutputFile_("out", "<file>", "", "Output file: Features");
    setValidFormats_("out", ListUtils::create<std::string>("featureXML"));
    registerOutputFile_("lib_out", "<file>", "", "Output file: Assay library", false);
    setValidFormats_("lib_out", ListUtils::create<std::string>("traML"));
    registerOutputFile_("chrom_out", "<file>", "", "Output file: Chromatograms", false);
    setValidFormats_("chrom_out", ListUtils::create<std::string>("mzML"));
    registerOutputFile_("trafo_out", "<file>", "", "Output file: Retention times (expected vs. observed)", false);
    setValidFormats_("trafo_out", ListUtils::create<std::string>("trafoXML"));
    registerFlag_("force", "Force processing of files with no MS1 spectra", true);

    Param ffmetaboident_params;
    ffmetaboident_params.insert("", FeatureFinderAlgorithmMetaboIdent().getParameters());
    registerFullParam_(ffmetaboident_params); // register algorithm parameters as command line parameters
  }

  ProgressLogger prog_log_; ///< progress logger

  /// Read input file with information about targets
  vector<FeatureFinderAlgorithmMetaboIdent::FeatureFinderMetaboIdentCompound> readTargets_(const std::string& in_path)
  {
    vector<FeatureFinderAlgorithmMetaboIdent::FeatureFinderMetaboIdentCompound> metaboIdentTable;

    // Base required header (optional column IonMobility may follow)
    const string header =
      "CompoundName\tSumFormula\tMass\tCharge\tRetentionTime\tRetentionTimeRange\tIsoDistribution";
    ifstream source(to_path(in_path));
    if (!source.is_open())
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__,
                                       OPENMS_PRETTY_FUNCTION, in_path);
    }
    string line;
    getline(source, line);
    if (!StringUtils::hasPrefix(std::string(line), header))
    {
      std::string msg = "expected header line starting with: '" + header + "'";
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                  line, msg);
    }

    // Check for optional IM columns in header
    bool has_im_columns = StringUtils::hasSubstring(std::string(line), "IonMobility");
    // Check for optional Adduct column in header
    bool has_adduct_column = StringUtils::hasSubstring(std::string(line), "Adduct");

    Size line_count = 1;
    set<std::string> names;
    while (getline(source, line))
    {
      line_count++;
      if (line[0] == '#') continue; // skip comments
      vector<std::string> parts = ListUtils::create<std::string>(line, '\t'); // split
      if (parts.size() < 7)
      {
        OPENMS_LOG_ERROR
          << "Error: Expected at least 7 tab-separated fields, found only "
          << parts.size() << " in line " << line_count
          << " - skipping this line." << endl;
        continue;
      }
      std::string name = parts[0];
      if (name.empty())
      {
        OPENMS_LOG_ERROR << "Error: Empty name field in input line "
                         << line_count << " - skipping this line." << endl;
        continue;
      }
      if (!names.insert(name).second) // @TODO: is this check necessary?
      {
        OPENMS_LOG_ERROR << "Error: Duplicate name '" << name
                         << "' in input line " << line_count
                         << " - skipping this line." << endl;
        continue;
      }

      // Parse optional IM column (column 8, 0-indexed 7)
      vector<double> ion_mobilities;
      if (has_im_columns && parts.size() > 7)
      {
        ion_mobilities = ListUtils::create<double>(parts[7]);
      }

      // Parse optional Adduct column
      std::string adduct;
      Size adduct_col = has_im_columns ? 8 : 7; // Adduct column position depends on IM column presence
      if (has_adduct_column && parts.size() > adduct_col)
      {
        adduct = StringUtils::trim(parts[adduct_col]);
      }

      metaboIdentTable.push_back(FeatureFinderAlgorithmMetaboIdent::FeatureFinderMetaboIdentCompound(name,
                                 parts[1],
                                 StringUtils::toDouble(parts[2]),
                                 ListUtils::create<Int>(parts[3]),
                                 ListUtils::create<double>(parts[4]),
                                 ListUtils::create<double>(parts[5]),
                                 ListUtils::create<double>(parts[6]),
                                 ion_mobilities,
                                 adduct));
    }
    return metaboIdentTable;
  }

  /// Main function
  ExitCodes main_(int, const char**) override
  {
    //-------------------------------------------------------------
    // parameter handling
    //-------------------------------------------------------------
    std::string in = getStringOption_("in");
    std::string id = getStringOption_("id");
    std::string out = getStringOption_("out");
    std::string lib_out = getStringOption_("lib_out");
    std::string chrom_out = getStringOption_("chrom_out");
    std::string trafo_out = getStringOption_("trafo_out");
    bool force = getFlag_("force");

    prog_log_.setLogType(log_type_);

    //-------------------------------------------------------------
    // load input
    //-------------------------------------------------------------
    OPENMS_LOG_INFO << "Loading targets and creating assay library..." << endl;
    auto table = readTargets_(id);

    // Prepare algorithm parameters
    auto tool_parameter = getParam_().copySubset(FeatureFinderAlgorithmMetaboIdent().getDefaults());
    tool_parameter.setValue("debug", debug_level_); // pass down debug level

    OPENMS_LOG_INFO << "Loading input LC-MS data..." << endl;
    PeakMap exp;
    FileHandler mzml;
    mzml.getOptions().addMSLevel(1);
    mzml.loadExperiment(in, exp, {FileTypes::MZML, FileTypes::BRUKER_TDF, FileTypes::RAW});
    if (exp.empty() && !force)
    {
      OPENMS_LOG_ERROR << "Error: No MS1 scans in '"
                       << in << "' - aborting." << endl;
      return INCOMPATIBLE_INPUT_DATA;
    }

    //-------------------------------------------------------------
    // Run feature detection (FAIMS handling is done internally)
    //-------------------------------------------------------------
    FeatureFinderAlgorithmMetaboIdent ff_mident;
    ff_mident.setParameters(tool_parameter);
    ff_mident.setFromMS1Data(std::move(exp));

    FeatureMap features;
    ff_mident.run(table, features, in);

    // annotate "spectra_data" metavalue and ensure unique IDs
    if (getFlag_("test"))
    {
      // if test mode set, add file without path so we can compare it
      features.setPrimaryMSRunPath({"file://" + File::basename(in)});
    }
    features.ensureUniqueId();

    addDataProcessing_(features, getProcessingInfo_(DataProcessing::QUANTITATION));

    if (!chrom_out.empty())
    {
      PeakMap chrom_data = ff_mident.getChromatograms();
      addDataProcessing_(chrom_data, getProcessingInfo_(DataProcessing::FILTERING));
      FileHandler().storeExperiment(chrom_out, chrom_data, {FileTypes::MZML});
    }

    //-------------------------------------------------------------
    // write output
    //-------------------------------------------------------------

    OPENMS_LOG_INFO << "Writing final results..." << endl;
    FileHandler().storeFeatures(out, features, {FileTypes::FEATUREXML});

    // write transition library in TraML format (empty for multi-FAIMS data)
    if (!lib_out.empty())
    {
      FileHandler().storeTransitions(lib_out, ff_mident.getLibrary(), {FileTypes::TRAML});
    }

    // write expected vs. observed retention times
    if (!trafo_out.empty())
    {
      FileHandler().storeTransformations(trafo_out, ff_mident.getTransformations(), {FileTypes::TRANSFORMATIONXML});
    }

    //-------------------------------------------------------------
    // statistics
    //-------------------------------------------------------------

    // the targets without features (see FeatureFinderAlgorithmMetaboIdent)
    const std::vector<IdentificationData::QueryMatches> missing = features.getUnassignedIdentifications();
    Size n_missing = missing.size();
    OPENMS_LOG_INFO << "\nSummary statistics:\n"
             << table.size() << " targets specified\n"
             << features.size() << " features found\n"
             << ff_mident.getNShared() << " features with multiple target annotations\n"
             << n_missing << " targets without features";
    const Size n_examples = 5;
    const TargetedExperiment& library = ff_mident.getLibrary();
    if (n_missing && !library.getCompounds().empty())
    {
      OPENMS_LOG_INFO << ":";
      for (Size i = 0; ((i < missing.size()) && (i < n_examples)); ++i)
      {
        const IdentificationData::Identification& target = *missing[i].query;
        if (target.metaValueExists("PeptideRef"))
        {
          const TargetedExperiment::Compound& compound =
            library.getCompoundByRef(target.getMetaValue("PeptideRef"));
          OPENMS_LOG_INFO << "\n- " << FeatureFinderAlgorithmMetaboIdent::prettyPrintCompound(compound);
        }
      }
      if (n_missing > n_examples)
      {
        OPENMS_LOG_INFO << "\n- ... (" << n_missing - n_examples << " more)";
      }
    }
    OPENMS_LOG_INFO << "\n" << endl;

    return EXECUTION_OK;
  }

};


int main(int argc, const char** argv)
{
  TOPPFeatureFinderMetaboIdent tool;
  return tool.main(argc, argv);
}

/// @endcond
