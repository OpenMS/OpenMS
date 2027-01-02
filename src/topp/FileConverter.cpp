// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Andreas Bertsch, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPExternalToolBase.h>

#include <OpenMS/FORMAT/DATAACCESS/MSDataCachedConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataChainingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataWritingConsumer.h>
// TODO add handler support for other accss
#include <OpenMS/FORMAT/DTA2DFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/DATAACCESS/MSChromatogramParquetConsumer.h>
#include <OpenMS/FORMAT/SqMassFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionPQPFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionTSVFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/DataAccessHelper.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/IBSpectraFile.h>
// TODO add handler support for other access
#include <OpenMS/FORMAT/MascotGenericFile.h>
// TODO: remove MZML header after we get cached and Transform working
#include <OpenMS/FORMAT/MzMLFile.h>
// TODO: remove MZXML header after we get cached and Transform working
#include <OpenMS/FORMAT/MzXMLFile.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/KERNEL/ChromatogramTools.h>
#include <OpenMS/KERNEL/ConversionHelper.h>
#include <OpenMS/FORMAT/FileNameUtils.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>

#ifdef WITH_OPENTIMS
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/FORMAT/BrukerTimsImagingFile.h>
#endif

#ifdef WITH_THERMO_RAW
#include <OpenMS/FORMAT/ThermoRawFile.h>
#endif


using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_FileConverter FileConverter

@brief Converts between different MS file formats.

<CENTER>
<table>
<tr>
<th ALIGN = "center"> pot. predecessor tools </td>
<td VALIGN="middle" ROWSPAN=2> &rarr; FileConverter &rarr;</td>
<th ALIGN = "center"> pot. successor tools </td>
</tr>
<tr>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> any vendor software exporting supported formats (e.g. mzML) </td>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> any tool operating on the output format</td>
</tr>
</table>
</CENTER>

The main use of this tool is to convert data from external sources to the formats used by OpenMS/TOPP.
Maybe most importantly, data from MS experiments in a number of different formats can be converted to mzML,
the canonical file format used by OpenMS/TOPP for experimental data. (mzML is the PSI approved format and
supports traceability of analysis steps.)

Thermo raw files are read by one of two readers, chosen with -RawToMzML:reader.
The built-in reader (inprocess; the default on linux and mac when OpenMS is built with WITH_THERMO_RAW)
needs a .NET 8 (or newer) runtime and supports every output format. Like ThermoRawFileParser, it applies
vendor peak picking unless -RawToMzML:no_peak_picking is given.
The external reader (external; the default on windows) converts to mzML using the ThermoRawFileParser
provided in the THIRDPARTY folder. On windows, a recent .NET framework needs to be installed. On linux and
mac, the mono runtime, which the OpenMS packages there do not include, needs to be present and accessible via
the -RawToMzML:NET_executable parameter. The path to the ThermoRawFileParser can be set via the
-RawToMzML:ThermoRaw_executable option.
Both readers also read a ZIP archive that holds one .raw file (e.g. run.raw.zip): the .raw file is extracted
into the temporary directory first. gzip- or bzip2-compressed raw files (.raw.gz, .raw.bz2) cannot be read.
The other tools that accept raw files, except OpenNuXL, which uses ThermoRawFileParser, read them with the
built-in reader, but without vendor peak picking; see
<a href="https://openms.readthedocs.io/en/latest/getting-started/vendor-formats.html">Vendor formats</a>.

Bruker timsTOF .d directories, and zipped ones (.d.zip), are read with the built-in reader when OpenMS is
built with WITH_OPENTIMS (the default). DDA-PASEF data gives one MS1 spectrum per frame, with the ion
mobility of every peak, and one MS2 spectrum per precursor; DIA-PASEF data gives MS2 spectra per frame and
isolation window. The advanced bruker:* options select the export mode and control m/z recalibration,
frame aggregation and centroiding along the ion mobility axis. By default m/z and 1/K0 come from the latest
calibration state of the run's calibration.sqlite (a recalibration by Bruker software), if it has one, as with
the Bruker SDK; bruker:calibration_state selects another one, or the acquisition calibration. CometAdapter and
PeakPickerIM have this option as well; the other tools that read .d input apply the latest state. To process a run
with the acquisition calibration in them, convert it first with FileConverter -bruker:calibration_state 0. TSF data (timsTOF without ion mobility: MALDI
spot runs, LC-MS with TIMS off) gives one centroided spectrum per frame, MS2 spectra with their precursor; the
bruker:* options for ion mobility, aggregation and recalibration do not apply to it.

SCIEX .wiff files from TripleTOF instruments (SWATH-MS/DIA runs with MS1 and SWATH MS2 spectra) are read with the
built-in reader when OpenMS is built with WITH_SCIEX_WIFF (the default). The spectra are stored in the companion
.wiff.scan file, which must lie next to the .wiff file under the same name (run.wiff + run.wiff.scan). The TOF
profile data are always centroided, with the centroider of the andes project; the intensity of a centroid is the
(trapezoid) area of its profile peak, so it differs from the intensities SCIEX software (e.g. via msconvert)
reports, and isolated single-bin samples (mostly single ions) give no centroid. Only single-sample,
single-period .wiff files are read: a file with several samples or periods is refused with an error (not
converted with only its first sample); convert it with msconvert, which writes each sample to its own mzML file. DDA (IDA) runs, triple quadrupole/QTRAP data, ZenoTOF/.wiff2 files and compressed .wiff files are
not supported; convert those with msconvert.

For MaxQuant-flavoured mzXML the use of the advanced option '-force_MaxQuant_compatibility' is recommended.

Many different format conversions are supported, and some may be more useful than others. Depending on the
file formats involved, information can be lost during conversion, e.g. when converting featureXML to mzData.
In such cases a warning is shown. Spectra cannot be converted to consensusXML or consensusparquet; detect features
first (e.g. with a FeatureFinder tool).

The input and output file types are determined from	the file extensions or from the first few lines of the
files. If file type determination is not possible, the input or output file type has to be given explicitly.

Conversion with the same output as input format is supported. In some cases, this can be helpful to remove
errors from files (e.g. the index), to update file formats to new versions, or to check whether information is lost upon
reading or writing.

Some information about the supported input types:
raw (Thermo Fisher, see above)
d (Bruker timsTOF, see above)
wiff (SCIEX TripleTOF SWATH, see above)
@ref OpenMS::MzMLFile "mzML"
@ref OpenMS::MzXMLFile "mzXML"
@ref OpenMS::MzDataFile "mzData"
@ref OpenMS::MascotGenericFile "mgf"
@ref OpenMS::MSPGenericFile "msp"
@ref OpenMS::DTA2DFile "dta2d"
@ref OpenMS::DTAFile "dta"
@ref OpenMS::FeatureXMLFile "featureXML"
@ref OpenMS::ConsensusXMLFile "consensusXML"
featureparquet (OpenMS internal feature map parquet bundle)
consensusparquet (OpenMS internal consensus map parquet bundle)
@ref OpenMS::MS2File "ms2"
@ref OpenMS::XMassFile "fid/XMASS"
@ref OpenMS::MsInspectFile "tsv"
@ref OpenMS::SpecArrayFile "peplist"
@ref OpenMS::KroenikFile "kroenik"
@ref OpenMS::EDTAFile "edta"
@ref OpenMS::SqMassFile "sqmass"
@ref OpenMS::OMSFile "oms"

@note See @ref TOPP_IDFileConverter for similar functionality for protein/peptide identification file formats.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_FileConverter.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_FileConverter.html
*/


std::string extractCachedMetaFilename(const std::string& in)
{
  // Special handling of cached mzML as input types:
  // we expect two paired input files which we should read into exp
  std::vector<std::string> split_out;
  StringUtils::split(in, ".cachedMzML", split_out);
  if (split_out.size() != 2)
  {
    OPENMS_LOG_ERROR << "Cannot deduce base path from input '" << in
      << "' (note that '.cachedMzML' should only occur once as the final ending)" << std::endl;
    return "";
  }
  std::string in_meta = split_out[0] + ".mzML";
  return in_meta;
}

#ifdef WITH_THERMO_RAW
/// Forwards a streamed Thermo RAW file to a writing consumer: records the source directory as
/// absolute file URI (as loadExperiment() does) and optionally keeps the metadata (spectra
/// as left by the consumer, e.g. without peaks) for the cachedMzML metadata file.
class RawStreamConsumer : public Interfaces::IMSDataConsumer
{
public:
  RawStreamConsumer(Interfaces::IMSDataConsumer* next, const std::string& raw_dir, MSExperiment* meta = nullptr) :
    next_(next), raw_uri_(File::toFileURI(raw_dir)), meta_(meta)
  {
  }
  void setExperimentalSettings(const ExperimentalSettings& settings) override
  {
    ExperimentalSettings copy(settings);
    for (SourceFile& source_file : copy.getSourceFiles()) { source_file.setPathToFile(raw_uri_); }
    next_->setExperimentalSettings(copy);
    if (meta_ != nullptr) { static_cast<ExperimentalSettings&>(*meta_) = copy; }
  }
  void setExpectedSize(Size spectra, Size chromatograms) override
  {
    next_->setExpectedSize(spectra, chromatograms);
    if (meta_ != nullptr)
    {
      meta_->reserveSpaceSpectra(spectra);
      meta_->reserveSpaceChromatograms(chromatograms);
    }
  }
  void consumeSpectrum(SpectrumType& spectrum) override
  {
    next_->consumeSpectrum(spectrum);
    if (meta_ != nullptr) { meta_->addSpectrum(spectrum); }
  }
  void consumeChromatogram(ChromatogramType& chromatogram) override
  {
    next_->consumeChromatogram(chromatogram);
    if (meta_ != nullptr) { meta_->addChromatogram(chromatogram); }
  }

private:
  Interfaces::IMSDataConsumer* next_;
  std::string raw_uri_;
  MSExperiment* meta_;
};
#endif

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class TOPPFileConverter :
  public TOPPExternalToolBase
{
public:
  TOPPFileConverter() :
    TOPPExternalToolBase("FileConverter", "Converts between different MS file formats.")
  {
  }

protected:
  /// Default of RawToMzML:ThermoRaw_executable
  static constexpr const char* THERMO_RAW_PARSER_DEFAULT = "ThermoRawFileParser.exe";

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input file to convert.");
    registerStringOption_("in_type", "<type>", "", "Input file type -- default: determined from file extension or content\n", false, false); // optional and not advanced (for workflow engines to show this param)
    vector<std::string> input_formats = {"mzML", "mzXML", "mgf", "msp", "raw", "cachedMzML", "mzData", "dta", "dta2d", "featureXML", "consensusXML", "featureparquet", "consensusparquet", "ms2", "fid",
#ifdef WITH_OPENTIMS
    "d",
#endif
#ifdef WITH_SCIEX_WIFF
    "wiff",
#endif
#ifdef WITH_MZPEAK
    "mzpeak",
#endif
    "tsv", "peplist", "kroenik", "edta", "oms", "sqMass"};
    setValidFormats_("in", input_formats);
    setValidStrings_("in_type", input_formats);

    registerStringOption_("UID_postprocessing", "<method>", "ensure", "unique ID post-processing for output data.\n'none' keeps current IDs even if invalid.\n'ensure' keeps current IDs but reassigns invalid ones.\n'reassign' assigns new unique IDs.", false, true);
    std::string method("none,ensure,reassign");
    setValidStrings_("UID_postprocessing", ListUtils::create<std::string>(method));

    vector<std::string> output_formats = {"mzML", "mzXML", "cachedMzML", "mgf", "msp", "featureXML", "consensusXML", "featureparquet", "consensusparquet", "edta", "mzData", "dta2d", "csv", "sqMass", "xic", "oms",
#ifdef WITH_MZPEAK
    "mzpeak",
#endif
    };
    registerOutputFile_("out", "<file>", "", "Output file");
    setValidFormats_("out", output_formats);
    registerStringOption_("out_type", "<type>", "", "Output file type -- default: determined from file extension or content\nNote: that not all conversion paths work or make sense.", false, false); // optional and not advanced (for workflow engines to show this param)
    setValidStrings_("out_type", output_formats);
    registerFlag_("TIC_DTA2D", "Export the TIC instead of the entire experiment in mzML/mzData/mzXML -> DTA2D conversions.", true);
    registerFlag_("MGF_compact", "Use a more compact format when writing MGF (no zero-intensity peaks, limited number of decimal places)", true);
    registerFlag_("MGF_possible_charges", "When writing MGF: if the charge of a precursor is unknown but its possible charges are known, write them as a list (e.g. 'CHARGE=2+ and 3+'). By default no charge is written for such a spectrum, because some search engines read only the first charge of a list.", true);
    registerFlag_("force_MaxQuant_compatibility", "[mzXML output only] Make sure that MaxQuant can read the mzXML and set the msManufacturer to 'Thermo Scientific'.", true);
    registerFlag_("force_TPP_compatibility", "[mzML output only] Make sure that TPP parsers can read the mzML and the precursor ion m/z in the file (otherwise it will be set to zero by the TPP).", true);
    registerFlag_("convert_to_chromatograms", "[mzML output only] Assumes that the provided spectra represent data in SRM mode or targeted MS1 mode and converts them to chromatogram data.", true);
    registerFlag_("raw_checksum", "[Thermo raw input, in-process reader only] Record the SHA-1 checksum of the raw file as source file provenance. "
      "This reads the whole raw file once more, which adds about 5-15% to the conversion time.", true);

    registerStringOption_("write_scan_index", "<toggle>", "true", "Append an index when writing mzML or mzXML files. Some external tools might rely on it.", false, true);
    setValidStrings_("write_scan_index", ListUtils::create<std::string>("true,false"));
    registerFlag_("lossy_compression", "Use numpress compression to achieve optimally small file size using linear compression for m/z domain and slof for intensity and float data arrays (attention: may cause small loss of precision; only for mzML data).", true);
    registerFlag_("zstd_compression", "[mzML output only] Compress binary data arrays with Zstandard (zstd) instead of zlib (lossless; can be combined with 'lossy_compression'). Attention: not all external tools can read zstd-compressed mzML files yet.", true);
    registerDoubleOption_("lossy_mass_accuracy", "<error>", -1.0, "Desired (absolute) m/z accuracy for lossy compression (e.g. use 0.0001 for a mass accuracy of 0.2 ppm at 500 m/z, default uses -1.0 for maximal accuracy).", false, true);

    registerFlag_("process_lowmemory", "Whether to process the file on the fly without loading the whole file into memory first (only for conversions of mzXML/mzML/Bruker .d/SCIEX .wiff to mzML, mzML/Bruker .d/SCIEX .wiff to cachedMzML and, with RawToMzML:reader inprocess, Thermo RAW to mzML or cachedMzML).\nNote: this flag will prevent conversion from spectra to chromatograms.", true);
    
#ifdef WITH_OPENTIMS
    registerTOPPSubsection_("bruker", "Options for reading Bruker TimsTOF .d files (requires WITH_OPENTIMS)");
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
    registerStringOption_("bruker:load_ms1", "<toggle>", "true",
      "Load MS1 spectra. Disable for MS2-only workflows (peptide database search) "
      "where MS1 surveys are not needed — substantially cuts memory and time. Affects all export modes.", false, true);
    setValidStrings_("bruker:load_ms1", {"true", "false"});
    registerStringOption_("bruker:load_ms2", "<toggle>", "true",
      "Load MS2 spectra. Disable for MS1-only workflows (feature detection, quantification): "
      "the MS2 frames are then not read. Affects all export modes.", false, true);
    setValidStrings_("bruker:load_ms2", {"true", "false"});
    registerStringOption_("bruker:export_mode", "<mode>", "auto", "Export mode: 'auto' detects DDA/DIA acquisition type, "
      "'spectrum' forces per-precursor MS2 spectra (DDA-style), 'frame' returns raw 4D frames without signal processing.", false, true);
    setValidStrings_("bruker:export_mode", {"auto", "spectrum", "frame"});
    registerDoubleOption_("bruker:ms1_centroid_mz_ppm", "<float>", 10.0,
      "MS1 m/z linking tolerance in ppm. HillBased default 10 ppm is tuned for "
      "detector-centroided TIMS-PASEF MS1: real ions drift up to ~10 ppm in m/z "
      "between consecutive IM scans, so 5 ppm under-links — empirically only ~4% "
      "of MS1 hills end up multi-scan at 5 ppm vs ~9% at 10 ppm. Greedy2D also "
      "uses this and additionally requires ms1_centroid_im_pct > 0.",
      false, true);
    setMinFloat_("bruker:ms1_centroid_mz_ppm", 0.0);
    registerDoubleOption_("bruker:ms1_centroid_im_pct", "<float>", 0.0,
      "MS1 frame IM-centroiding ion mobility tolerance in percent. Both this and ms1_centroid_mz_ppm "
      "must be > 0 to enable. Suggested value: 3.0.", false, true);
    setMinFloat_("bruker:ms1_centroid_im_pct", 0.0);
    registerIntOption_("bruker:dia_ms2_n_neighbors", "<int>", 0,
      "DIA MS2 frame aggregation: number of adjacent frames on each side to sum per SWATH window. "
      "0 = disabled (raw per-frame export), 1 = 3-frame sum, 2 = 5-frame sum. "
      "This switches the entire DIA-MS2 export pipeline (sum + denoise) and applies regardless of "
      "ms2_centroid_algo. For the DIA-PASEF hill recipe, set to 2 together with "
      "ms2_centroid_algo=hillbased + ms2_centroid_min_hill_length=2.",
      false, true);
    setMinInt_("bruker:dia_ms2_n_neighbors", 0);
    registerIntOption_("bruker:dia_ms2_min_support", "<int>", 1,
      "DIA MS2 denoising: minimum occupied neighbor cells in a 3x3 (m/z x IM) grid to keep a point "
      "(center cell excluded from count). Applied after frame aggregation. Only effective when dia_ms2_n_neighbors > 0. "
      "Set to 0 to disable denoising (useful for pure centroiding without noise filtering).", false, true);
    setMinInt_("bruker:dia_ms2_min_support", 0);
    registerStringOption_("bruker:dia_ms2_centroid", "<toggle>", "false",
      "Apply 2D Gaussian smoothing + local maxima peak picking to the denoised DIA MS2 grid. "
      "Produces IM_CENTROIDED spectra with sub-bin (m/z, IM) precision. Only effective when dia_ms2_n_neighbors > 0.", false, true);
    setValidStrings_("bruker:dia_ms2_centroid", {"true", "false"});

    registerIntOption_("bruker:ms1_n_neighbors", "<int>", 0,
      "MS1 frame aggregation: number of adjacent MS1 frames on each side to sum. "
      "0 = disabled (raw export), 1 = 3-frame sum, 2 = 5-frame sum. "
      "Applies to both DIA and DDA; ignored in FRAME export mode.", false, true);
    setMinInt_("bruker:ms1_n_neighbors", 0);
    setMaxInt_("bruker:ms1_n_neighbors", 50);

    registerIntOption_("bruker:ms1_min_support", "<int>", 0,
      "MS1 denoising: minimum occupied neighbor cells in a 3x3 (m/z x IM) grid to keep a point. "
      "Applied after aggregation. 0 = disabled, 8 = all 8 neighbors required (strictest). "
      "Only effective when ms1_n_neighbors > 0. Appropriate for dense survey runs; disable for "
      "rare-species discovery.", false, true);
    setMinInt_("bruker:ms1_min_support", 0);
    setMaxInt_("bruker:ms1_min_support", 8);

    registerDoubleOption_("bruker:ms1_max_rt_distance_sec", "<float>", 0.0,
      "Cap the RT distance (seconds) between a neighbor MS1 frame and the center frame during "
      "aggregation. 0.0 = no cap. Recommended for DDA (e.g. 5.0) where MS1 frame cadence is "
      "irregular. The center frame is always included regardless of this cap.", false, true);
    setMinFloat_("bruker:ms1_max_rt_distance_sec", 0.0);

    registerIntOption_("bruker:ms1_centroid_max_peaks", "<int>", 100000,
      "Cap on the number of centroided peaks retained per MS1 spectrum. Top-intensity peaks "
      "are kept; low-intensity tail is dropped if the limit is hit (a warning is logged in that "
      "case). Only effective when MS1 centroiding is enabled via ms1_centroid_mz_ppm/pct. Raise "
      "for aggregated MS1 (ms1_n_neighbors > 0) on dense surveys; lower to trim long-tail noise.",
      false, true);
    setMinInt_("bruker:ms1_centroid_max_peaks", 1);

    // Hill-based centroiding (IM-axis trace linking + valley splitting).
    registerStringOption_("bruker:ms1_centroid_algo", "<algo>", "off",
      "MS1 centroiding algorithm. 'off' = no IM-axis centroiding. "
      "'greedy2d' = legacy 2D (m/z, IM) box clustering using ms1_centroid_mz_ppm/pct. "
      "'hillbased' = IM-axis hill detection using ms1_centroid_mz_ppm + centroid_valley_factor + "
      "ms1_centroid_min_hill_length (modeled on Biosaur2). When 'off', the legacy combination "
      "ms1_centroid_mz_ppm > 0 + ms1_centroid_im_pct > 0 implies 'greedy2d' (back-compat).",
      false, true);
    setValidStrings_("bruker:ms1_centroid_algo", {"off", "greedy2d", "hillbased"});

    registerStringOption_("bruker:ms2_centroid_algo", "<algo>", "off",
      "MS2 centroiding algorithm (DIA-PASEF + DDA-PASEF). 'off' = no MS2 centroiding (DIA emits "
      "raw IM_PEAK, DDA uses TOF-domain processing). 'greedy2d' = DIA-MS2 Gaussian "
      "smoothing + local maxima (requires dia_ms2_n_neighbors > 0; DDA: same as 'off'). "
      "'hillbased' = IM-axis hill detection — works on both DDA-MS2 and DIA-MS2, including "
      "DIA at dia_ms2_n_neighbors=0 (per-frame hill linking, no cross-RT summing). "
      "Takes precedence over the legacy dia_ms2_centroid boolean.",
      false, true);
    setValidStrings_("bruker:ms2_centroid_algo", {"off", "greedy2d", "hillbased"});

    registerDoubleOption_("bruker:ms2_centroid_mz_ppm", "<float>", 20.0,
      "HillBased DIA-/DDA-MS2 m/z linking tolerance in ppm. Required (>0) when "
      "ms2_centroid_algo=hillbased. Default 20.0 is DIA-PASEF-tuned for fragments.",
      false, true);
    setMinFloat_("bruker:ms2_centroid_mz_ppm", 0.0);

    registerDoubleOption_("bruker:centroid_valley_factor", "<float>", 1.3,
      "HillBased: hill valley factor (hvf). A hill is split at a valley only if both "
      "(left_max/valley) and (right_max/valley) exceed this value. Smaller = more aggressive "
      "splitting. Default 1.3 matches Biosaur2.",
      false, true);
    setMinFloat_("bruker:centroid_valley_factor", 1.0);

    registerIntOption_("bruker:ms1_centroid_min_hill_length", "<int>", 1,
      "HillBased MS1: minimum number of IM scans a hill must span. Default 1 keeps single-"
      "IM-scan ions (common on detector-centroided TIMS-PASEF MS1: ~75% of peaks have no "
      "same-m/z partner in the previous IM scan within 100 ppm).",
      false, true);
    setMinInt_("bruker:ms1_centroid_min_hill_length", 1);

    registerIntOption_("bruker:ms2_centroid_min_hill_length", "<int>", 2,
      "HillBased MS2: minimum number of IM scans a hill must span. Default 2 is "
      "DIA-PASEF-tuned: rejects single-scan singletons (~67% of unfiltered hill output) "
      "and brings volume close to the legacy Gaussian-smooth + local-maxima path. "
      "DDA-PASEF users should override to 1 (narrow precursor IM range → most fragments "
      "seen in only one IM scan, min=2 drops ~93% of DDA fragment peaks).",
      false, true);
    setMinInt_("bruker:ms2_centroid_min_hill_length", 1);

    registerIntOption_("bruker:centroid_max_scan_gap", "<int>", 0,
      "HillBased (MS1 + MS2): maximum number of consecutive empty IM scans a hill may bridge "
      "while linking. 0 = strict consecutive-scan linking (Biosaur2 default). 1 = a single "
      "empty scan at the hill's m/z is tolerated; useful on detector-centroided TIMS-PASEF "
      "where ions occasionally fail to register in one IM scan. Hill length still counts "
      "only the scans where the ion was actually observed, not the bridged gap.",
      false, true);
    setMinInt_("bruker:centroid_max_scan_gap", 0);

    registerStringOption_("bruker:isotopic_prefilter", "<toggle>", "false",
      "MS1 + DIA-MS2 isotopic-partner prefilter applied after aggregation (or after raw "
      "extraction otherwise), before the centroider dispatch. Drops peaks that lack at "
      "least one isotopic partner at m/z ± C13C12_MASSDIFF / q (q in {1..5}) within "
      "± bruker:isotopic_prefilter_tol_ppm AND |Δscan_id| <= 1. Cleans up isolated "
      "detector-noise singletons; preserves both the monoisotopic peak and the "
      "isotopologue (mutual evidence). Pure existence check — no intensity/averagine model. "
      "Not applied to DDA-MS2 (no per-peak IM array). Off by default.",
      false, true);
    setValidStrings_("bruker:isotopic_prefilter", {"true", "false"});
    registerDoubleOption_("bruker:isotopic_prefilter_tol_ppm", "<float>", 50.0,
      "ppm tolerance for isotopic-partner matching by the prefilter. Mass-relative, so the "
      "absolute Da window scales with m/z (50 ppm ≈ 0.01 Da at m/z 200, 0.05 Da at m/z 1000). "
      "Broad by design so per-scan calibration jitter doesn't drop real partners. Only effective "
      "when bruker:isotopic_prefilter is true.",
      false, true);
    setMinFloat_("bruker:isotopic_prefilter_tol_ppm", 0.0);

    registerStringOption_("bruker:expose_hill_bounds", "<toggle>", "false",
      "HillBased (MS1 + DIA-MS2): attach four extra FloatDataArrays per centroided spectrum "
      "('im lower bound', 'im upper bound', 'm/z lower bound', 'm/z upper bound') giving "
      "each centroid's source-hill bounding box. Useful for visual QC of centroiding "
      "(e.g. with tools/scripts/plot_pasef_frames.py --show-hill-bounds). Bloats centroided "
      "mzML by roughly +25%. No effect on DDA-MS2 hill (scalar drift_time schema).",
      false, true);
    setValidStrings_("bruker:expose_hill_bounds", {"true", "false"});
#endif

    registerTOPPSubsection_("RawToMzML", "Options for converting Thermo raw files");
    registerInputFile_("RawToMzML:NET_executable", "<executable>", "", "The .NET framework executable. Only required on linux and mac (external reader only).", false, true, {"is_executable"});
    registerInputFile_("RawToMzML:ThermoRaw_executable", "<file>", THERMO_RAW_PARSER_DEFAULT, "The ThermoRawFileParser executable (external reader only).", false, true, {"is_executable"});
    setValidFormats_("RawToMzML:ThermoRaw_executable", {"exe"});
    registerFlag_("RawToMzML:no_peak_picking", "Disables vendor peak picking for raw files.", true);
    registerFlag_("RawToMzML:no_zlib_compression", "Disables zlib compression for raw file conversion. Enables compatibility with some tools that do not support compressed input files, e.g. X!Tandem (external reader only).", true);
    registerFlag_("RawToMzML:include_noise", "Include vendor sampled noise m/z, noise intensity and baseline arrays in mzML output when available. These preserve noise measurements, not calculated per-peak signal-to-noise ratios.", true);
    // Packages always contain the in-process reader (WITH_THERMO_RAW is ON on every supported
    // platform), which needs a .NET 8 runtime. 'external' needs ThermoRawFileParser.exe on the PATH
    // and, on linux and mac, mono, which the packages there do not provide, so linux and mac default
    // to the in-process reader. The windows installer puts ThermoRawFileParser on the PATH, where it
    // runs on the .NET Framework that windows includes, but does not bundle .NET 8, so windows
    // keeps 'external'.
#if defined(WITH_THERMO_RAW) && !defined(OPENMS_WINDOWSPLATFORM)
    const std::string default_raw_reader = "inprocess";
#else
    const std::string default_raw_reader = "external";
#endif
    registerStringOption_("RawToMzML:reader", "<mode>", default_raw_reader,
      "Reader for Thermo .raw files. 'external' uses ThermoRawFileParser (external .NET process, mzML output only; the default on windows); "
      "'inprocess' uses the built-in ThermoRawFile (in-process, supports any output format; requires WITH_THERMO_RAW build and a .NET 8 runtime; the default on linux and mac).",
      false, true);
    std::vector<std::string> raw_reader_modes = {"external"};
#ifdef WITH_THERMO_RAW
    raw_reader_modes.push_back("inprocess");
#endif
    setValidStrings_("RawToMzML:reader", raw_reader_modes);
    
  // OpenSwath / chromatogram options: allow passing a transition library to map extracted ion chromatograms to their matching metadata in the transition list
  registerTOPPSubsection_("OpenSwathWorkflow", "Options for loading OpenSWATH transition libraries used for chromatogram metadata");
  registerInputFile_("OpenSwathWorkflow:tr", "<file>", "", "Transition library (PQP, TSV, or TraML) providing precursor/transition metadata. Required when converting sqMass to CHROMPARQUET (.xic); XICs without associated metadata are not meaningful.", false, true);
  setValidFormats_("OpenSwathWorkflow:tr", {"pqp", "tsv", "traml", "osw"});
  registerStringOption_("OpenSwathWorkflow:tr_type", "<type>", "", "Type hint for the transition file (pqp, tsv, traml). If not provided, the type is inferred from the file extension.", false, true);
  registerFlag_("OpenSwathWorkflow:legacy_traml_id", "When loading PQP libraries: use legacy TraML IDs (TRAML_ID) instead of numeric IDs.", true);
  }

  // Note: subsection defaults are not overridden here; TransitionTSVFile parameters
  // are available via the standard parameter mechanism when requested.

#ifdef WITH_OPENTIMS
  BrukerTimsFile::Config getBrukerConfig_()
  {
    BrukerTimsFile::Config c;
    c.calibration_tolerance = getDoubleOption_("bruker:calibration_tolerance");
    c.calibrate = (getStringOption_("bruker:calibrate") == "true");
    c.calibration_state = getIntOption_("bruker:calibration_state");
    c.load_ms1 = (getStringOption_("bruker:load_ms1") == "true");
    c.load_ms2 = (getStringOption_("bruker:load_ms2") == "true");
    std::string mode = getStringOption_("bruker:export_mode");
    if (mode == "spectrum") c.export_mode = BrukerTimsFile::Config::SPECTRUM;
    else if (mode == "frame") c.export_mode = BrukerTimsFile::Config::FRAME;
    else c.export_mode = BrukerTimsFile::Config::AUTO;
    c.ms1_centroid_mz_ppm = static_cast<float>(getDoubleOption_("bruker:ms1_centroid_mz_ppm"));
    c.ms1_centroid_im_pct = static_cast<float>(getDoubleOption_("bruker:ms1_centroid_im_pct"));
    c.dia_ms2_n_neighbors = getIntOption_("bruker:dia_ms2_n_neighbors");
    c.dia_ms2_min_support = getIntOption_("bruker:dia_ms2_min_support");
    c.dia_ms2_centroid = (getStringOption_("bruker:dia_ms2_centroid") == "true");
    c.ms1_n_neighbors         = getIntOption_("bruker:ms1_n_neighbors");
    c.ms1_min_support         = getIntOption_("bruker:ms1_min_support");
    c.ms1_max_rt_distance_sec = getDoubleOption_("bruker:ms1_max_rt_distance_sec");
    c.ms1_centroid_max_peaks  = getIntOption_("bruker:ms1_centroid_max_peaks");

    // Hill-based centroiding params.
    using CA = BrukerTimsFile::Config::CentroidAlgo;
    auto parse_algo = [](const std::string& s) {
      if (s == "greedy2d")   return CA::GREEDY2D;
      if (s == "hillbased")  return CA::HILL_BASED;
      return CA::OFF;
    };
    c.ms1_centroid_algo            = parse_algo(getStringOption_("bruker:ms1_centroid_algo"));
    c.ms2_centroid_algo            = parse_algo(getStringOption_("bruker:ms2_centroid_algo"));
    c.ms2_centroid_mz_ppm          = static_cast<float>(getDoubleOption_("bruker:ms2_centroid_mz_ppm"));
    c.centroid_valley_factor       = getDoubleOption_("bruker:centroid_valley_factor");
    c.ms1_centroid_min_hill_length = static_cast<Size>(getIntOption_("bruker:ms1_centroid_min_hill_length"));
    c.ms2_centroid_min_hill_length = static_cast<Size>(getIntOption_("bruker:ms2_centroid_min_hill_length"));
    c.centroid_max_scan_gap        = static_cast<Size>(getIntOption_("bruker:centroid_max_scan_gap"));
    c.expose_hill_bounds           = (getStringOption_("bruker:expose_hill_bounds") == "true");
    c.isotopic_prefilter           = (getStringOption_("bruker:isotopic_prefilter") == "true");
    c.isotopic_prefilter_tol_ppm    = getDoubleOption_("bruker:isotopic_prefilter_tol_ppm");
    return c;
  }
#endif

  ExitCodes main_(int, const char**) override
  {
    //-------------------------------------------------------------
    // parameter handling
    //-------------------------------------------------------------

    //input file names
    std::string in = getStringOption_("in");
    bool write_scan_index = getStringOption_("write_scan_index") == "true" ? true : false;
    bool force_MaxQuant_compatibility = getFlag_("force_MaxQuant_compatibility");
    bool force_TPP_compatibility = getFlag_("force_TPP_compatibility");
    bool convert_to_chromatograms = getFlag_("convert_to_chromatograms");
    bool lossy_compression = getFlag_("lossy_compression");
    double mass_acc = getDoubleOption_("lossy_mass_accuracy");
    bool zstd_compression = getFlag_("zstd_compression");

    // prepare data structures for lossy compression (note that we compress any float data arrays the same as intensity arrays)
    MSNumpressCoder::NumpressConfig npconfig_mz, npconfig_int, npconfig_fda;
    npconfig_mz.estimate_fixed_point = true; // critical
    npconfig_int.estimate_fixed_point = true; // critical
    npconfig_fda.estimate_fixed_point = true; // critical
    npconfig_mz.numpressErrorTolerance = -1.0; // skip check, faster
    npconfig_int.numpressErrorTolerance = -1.0; // skip check, faster
    npconfig_fda.numpressErrorTolerance = -1.0; // skip check, faster
    npconfig_mz.setCompression("linear");
    npconfig_int.setCompression("slof");
    npconfig_fda.setCompression("slof");
    npconfig_mz.linear_fp_mass_acc = mass_acc; // set the desired mass accuracy

    // input file type
    FileHandler fh;
    FileTypes::Type in_type = FileTypes::nameToType(getStringOption_("in_type"));
    if (in_type == FileTypes::UNKNOWN)
    {
      in_type = fh.getType(in);
      writeDebug_(std::string("Input file type: ") + FileTypes::typeToName(in_type), 2);
      if (in_type == FileTypes::UNKNOWN)
      {
        writeLogError_("Error: Could not determine input file type!");
        return PARSE_ERROR;
      }
    }

    // output file names and types
    std::string out = getStringOption_("out");
    FileTypes::Type out_type = FileHandler::getConsistentOutputfileType(out, getStringOption_("out_type"));
    if (out_type == FileTypes::UNKNOWN)
    {
      writeLogError_("Error: Could not determine output file type! Please adjust the 'out_type' parameter of this tool.");
      return PARSE_ERROR;
    }

    // consensus output needs features or consensus features as input; peaks are not converted to consensus features
    // (their handles could only refer to peak indices, not to elements with ids)
    const bool provides_features =
      FileTypeList(FileTypeList::typesWithProperties({FileTypes::FileProperties::PROVIDES_FEATURES})).contains(in_type) ||
      FileTypeList(FileTypeList::typesWithProperties({FileTypes::FileProperties::PROVIDES_CONSENSUSFEATURES})).contains(in_type);
    if ((out_type == FileTypes::CONSENSUSXML || out_type == FileTypes::CONSENSUSPARQUET) && !provides_features)
    {
      writeLogError_("Error: Cannot convert " + FileTypes::typeToName(in_type) + " to " + FileTypes::typeToName(out_type) +
                     ". Only feature and consensus data can be converted to consensus data; detect features first (e.g. with a FeatureFinder tool).");
      return INCOMPATIBLE_INPUT_DATA;
    }

    bool TIC_DTA2D = getFlag_("TIC_DTA2D");
    bool process_lowmemory = getFlag_("process_lowmemory");

    writeDebug_(std::string("Output file type: ") + FileTypes::typeToName(out_type), 1);

    std::string uid_postprocessing = getStringOption_("UID_postprocessing");

    // Options of the mzML writing consumer for -process_lowmemory
    auto configure_writer = [&](PlainMSDataWritingConsumer& consumer) {
      consumer.getOptions().setWriteIndex(write_scan_index);
      consumer.getOptions().setForceTPPCompatability(force_TPP_compatibility);
      // numpress compression
      if (lossy_compression)
      {
        consumer.getOptions().setNumpressConfigurationMassTime(npconfig_mz);
        consumer.getOptions().setNumpressConfigurationIntensity(npconfig_int);
        consumer.getOptions().setNumpressConfigurationFloatDataArray(npconfig_fda);
        consumer.getOptions().setCompression(true);
      }
      consumer.getOptions().setZstdCompression(zstd_compression);
      consumer.addDataProcessing(getProcessingInfo_(DataProcessing::CONVERSION_MZML));
    };
    //-------------------------------------------------------------
    // reading input
    //-------------------------------------------------------------

    MSExperiment exp;
    assert(exp.empty());
    const MSExperiment empty_exp; ///< to determine if 'exp' was modified (loading and storing an MSExp with metadata but empty spectra/chroms should be valid), i.e. checking exp.empty() is not sufficient

    FeatureMap fm;
    ConsensusMap cm;

    writeDebug_(std::string("Loading input file"), 1);

#ifdef WITH_OPENTIMS
    // Bruker .d is read with BrukerTimsFile directly below (FileHandler cannot pass the bruker: options). Reject MALDI
    // imaging data (.d directory or .d.zip archive) as FileHandler::loadExperiment() does: read as DDA, it would lose
    // its pixel geometry.
    if (in_type == FileTypes::BRUKER_TDF && BrukerTimsImagingFile::isImagingDataset(in))
    {
      OPENMS_LOG_ERROR << "Bruker MALDI imaging .d is a mass spectrometry imaging format, which FileConverter cannot convert "
                          "(the spectra would lose their pixel positions). FileHandler::loadImagingExperiment() in the OpenMS "
                          "library and pyOpenMS reads it." << std::endl;
      return INCOMPATIBLE_INPUT_DATA;
    }
#endif

    if (in_type == FileTypes::CONSENSUSXML || in_type == FileTypes::CONSENSUSPARQUET)
    {
      FileHandler().loadConsensusFeatures(in, cm, {FileTypes::CONSENSUSXML, FileTypes::CONSENSUSPARQUET}, log_type_);
      cm.sortByPosition();
      if ((out_type != FileTypes::FEATUREXML) &&
          (out_type != FileTypes::CONSENSUSXML) &&
          (out_type != FileTypes::OMS) &&
          (out_type != FileTypes::FEATUREPARQUET) &&
          (out_type != FileTypes::CONSENSUSPARQUET)
          )
      {
        // You you will lose information and waste memory. Enough reasons to issue a warning!
        writeLogWarn_("Warning: Converting consensus features to peaks. You will lose information!");
        exp.set2DData(cm);
      }
    }
    else if (in_type == FileTypes::RAW)
    {
      // A ZIP archive must hold one .raw file (ThermoRawFile extracts it itself, ThermoRawFileParser gets it extracted
      // below; TOPPBase has rejected other compression). Checked here for both readers, so that a bad archive is not
      // reported as a failure of the in-process reader (whose error message points to the .NET runtime).
      std::string raw_entry; // the .raw file in a ZIP archive
      if (FileNameUtils::compressionType(in) == FileTypes::ZIP)
      {
        raw_entry = ZipArchiveFile::findSingleEntry(in, ".raw");
      }
      std::string raw_reader = getStringOption_("RawToMzML:reader");
#ifdef WITH_THERMO_RAW
      if (raw_reader == "inprocess")
      {
        if (getFlag_("RawToMzML:no_zlib_compression"))
        {
          OPENMS_LOG_WARN << "RawToMzML:no_zlib_compression is specific to the external ThermoRawFileParser; "
                          << "it is ignored when RawToMzML:reader=inprocess." << std::endl;
        }
        // Pipelines written for the old default may still name the external reader's executables.
        // Compare raw values: getStringOption_() would search the PATH for them and throw.
        const std::pair<std::string, std::string> external_only[] = {
          {"RawToMzML:ThermoRaw_executable", THERMO_RAW_PARSER_DEFAULT}, {"RawToMzML:NET_executable", ""}};
        for (const auto& [option, default_value] : external_only)
        {
          if (getParam_().getValue(option).toString() != default_value)
          {
            OPENMS_LOG_WARN << option << " is specific to the external ThermoRawFileParser; it is ignored "
                            << "when RawToMzML:reader=inprocess. Pass '-RawToMzML:reader external' to use it."
                            << std::endl;
          }
        }
        // Read like ThermoRawFileParser does by default: vendor peak picking unless
        // no_peak_picking is set, noise arrays on request. Otherwise the reader choice would
        // change what is written (ThermoRawFile keeps profile scans by default). FileHandler
        // cannot pass these options, so ThermoRawFile is used directly (like BrukerTimsFile below).
        ThermoRawFile raw_file;
        raw_file.setLogType(log_type_);
        ThermoRawFile::Options raw_options = raw_file.getOptions();
        raw_options.centroid = !getFlag_("RawToMzML:no_peak_picking");
        raw_options.noise_data = getFlag_("RawToMzML:include_noise");
        raw_options.checksum = getFlag_("raw_checksum");
        raw_file.setOptions(raw_options);
        // Record the source directory as absolute file URI, as FileHandler::loadExperiment() does
        // (ThermoRawFile stores the path as given, which is empty for a bare file name).
        const std::string raw_dir = File::path(File::absolutePath(in));
        const bool stream = process_lowmemory && (out_type == FileTypes::MZML || out_type == FileTypes::CACHEDMZML);
        if (process_lowmemory && ! stream)
        {
          OPENMS_LOG_WARN << "-process_lowmemory supports Thermo RAW input only with mzML or cachedMzML output; "
                          << "loading the whole file instead." << std::endl;
        }
        try
        {
          if (stream && out_type == FileTypes::MZML)
          {
            // Scans are converted and written one at a time; memory does not grow with the file size.
            PlainMSDataWritingConsumer consumer(out);
            configure_writer(consumer);
            RawStreamConsumer forward(&consumer, raw_dir);
            raw_file.transform(in, &forward);
            consumer.finalize();
            return EXECUTION_OK;
          }
          if (stream)
          {
            const std::string out_meta = extractCachedMetaFilename(out);
            if (out_meta.empty()) { return ILLEGAL_PARAMETERS; }
            PeakMap exp_meta;
            {
              MSDataCachedConsumer consumer(out);
              RawStreamConsumer forward(&consumer, raw_dir, &exp_meta);
              raw_file.transform(in, &forward);
            }
            Internal::CachedMzMLHandler cacher;
            cacher.setLogType(log_type_);
            cacher.writeMetadata(exp_meta, out_meta);
            return EXECUTION_OK;
          }
          raw_file.load(in, exp);
        }
        catch (const Exception::ParseError&)
        {
          // This reader is the default on linux and mac, so name the way back to the external one
          OPENMS_LOG_ERROR << "The in-process Thermo reader failed. It needs the .NET 8 runtime; if that is "
                           << "missing, install it, or pass '-RawToMzML:reader external' to convert with "
                           << "ThermoRawFileParser instead." << std::endl;
          throw;
        }
        for (SourceFile& source_file : exp.getSourceFiles())
        {
          source_file.setPathToFile(File::toFileURI(raw_dir));
        }
        // Fall through to generic output writing — supports any output format.
      }
      else
#endif
      {
      if (out_type != FileTypes::MZML)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Only conversion to mzML supported at this point.");
      }
      bool no_peak_picking = getFlag_("RawToMzML:no_peak_picking");
      bool no_zlib_compression = getFlag_("RawToMzML:no_zlib_compression");
      bool include_noise = getFlag_("RawToMzML:include_noise");
      writeLogInfo_("RawFileReader reading tool. Copyright 2016 by Thermo Fisher Scientific, Inc. All rights reserved");
      std::string net_executable = getStringOption_("RawToMzML:NET_executable");
      std::vector<std::string> arguments;
#ifdef OPENMS_WINDOWSPLATFORM
      if (net_executable.empty())
      { // default on Windows: if NO mono executable is set use the "native" .NET one
        net_executable = getStringOption_("RawToMzML:ThermoRaw_executable");
      }
      else
      { // use e.g., mono
        arguments.push_back(getStringOption_("RawToMzML:ThermoRaw_executable"));
      }
#else
      // default on Mac, Linux: use mono
      net_executable = net_executable.empty() ? "mono" : net_executable;
      arguments.push_back(getStringOption_("RawToMzML:ThermoRaw_executable"));
#endif
      // ThermoRawFileParser reads plain RAW files only; the extracted file is removed after the conversion
      std::unique_ptr<TempDir> unpacked;
      const std::string raw_in = raw_entry.empty() ? in : ZipArchiveFile::extractEntryToTempFile(in, raw_entry, unpacked);
      arguments.push_back("--input=" + raw_in);
      arguments.push_back("--output=" + out);
      arguments.push_back("-f=2"); // indexedMzML
      arguments.push_back("-e"); // ignore instrument errors
      if (no_peak_picking)
      {
        arguments.push_back("--noPeakPicking");
      }
      if (no_zlib_compression)
      {
        arguments.push_back("--noZlibCompression");
      }
      if (include_noise)
      {
        arguments.push_back("--noiseData");
      }
      return runExternalProcess_(net_executable, arguments);
      } // close raw_reader == "external" block
    }
    else if (in_type == FileTypes::EDTA)
    {
      FileHandler().loadConsensusFeatures(in, cm, {FileTypes::EDTA}, log_type_);
      cm.sortByPosition();
      if ((out_type != FileTypes::FEATUREXML) &&
          (out_type != FileTypes::CONSENSUSXML) &&
          (out_type != FileTypes::FEATUREPARQUET) &&
          (out_type != FileTypes::CONSENSUSPARQUET))
      {
        // You you will lose information and waste memory. Enough reasons to issue a warning!
        writeLogWarn_("Warning: Converting consensus features to peaks. You will lose information!");
        exp.set2DData(cm);
      }
    }
    else if (in_type == FileTypes::FEATUREXML ||
             in_type == FileTypes::FEATUREPARQUET ||
             in_type == FileTypes::TSV ||
             in_type == FileTypes::PEPLIST ||
             in_type == FileTypes::KROENIK)
    {
      fh.loadFeatures(in, fm, {in_type});
      fm.sortByPosition();
      if ((out_type != FileTypes::FEATUREXML) &&
          (out_type != FileTypes::CONSENSUSXML) &&
          (out_type != FileTypes::OMS) &&
          (out_type != FileTypes::FEATUREPARQUET) &&
          (out_type != FileTypes::CONSENSUSPARQUET))
      {
        // You will lose information and waste memory. Enough reasons to issue a warning!
        writeLogWarn_("Warning: Converting features to peaks. You will lose information! Mass traces are added, if present as 'num_of_masstraces' and 'masstrace_intensity' (X>=0) meta values.");
        exp.set2DData<true>(fm);
      }
    }
    else if (in_type == FileTypes::CACHEDMZML)
    {
      // Determine location of meta information (empty mzML)
      std::string in_meta = extractCachedMetaFilename(in);
      if (in_meta.empty())
      {
        return ILLEGAL_PARAMETERS;
      }
      Internal::CachedMzMLHandler cacher;
      cacher.setLogType(log_type_);
      PeakMap tmp_exp;

      FileHandler().loadExperiment(in_meta, exp, {FileTypes::MZML}, log_type_);
      cacher.readMemdump(tmp_exp, in);

      // Sanity check
      if (exp.size() != tmp_exp.size())
      {
        OPENMS_LOG_ERROR << "Paired input files do not match, cannot convert: " << in_meta << " and " << in << std::endl;
        return ILLEGAL_PARAMETERS;
      }

      // Populate meta data with actual data points
      for (Size i=0; i < tmp_exp.size(); ++i)
      {
        for (Size j = 0; j < tmp_exp[i].size(); j++)
        {
          exp[i].push_back(tmp_exp[i][j]);
        }
      }
      std::vector<MSChromatogram > old_chromatograms = exp.getChromatograms();
      for (Size i=0; i < tmp_exp.getChromatograms().size(); ++i)
      {
        for (Size j = 0; j < tmp_exp.getChromatograms()[i].size(); j++)
        {
          old_chromatograms[i].push_back(tmp_exp.getChromatograms()[i][j]);
        }
      }
      exp.setChromatograms(old_chromatograms);
    }
    else if (process_lowmemory)
    {
      // Special switch for the low memory options:
      // We can transform the complete experiment directly without first
      // loading the complete data into memory. PlainMSDataWritingConsumer will
      // write out mzML to disk as they are read from the input.

      if ((in_type == FileTypes::MZXML || in_type == FileTypes::MZML || in_type == FileTypes::BRUKER_TDF || in_type == FileTypes::WIFF)
          && out_type == FileTypes::MZML)
      {
        // Prepare the consumer
        PlainMSDataWritingConsumer consumer(out);
        configure_writer(consumer);
        bool skip_full_count = false;

        // for different input file type
        if (in_type == FileTypes::MZML)
        {
          MzMLFile mzmlfile;
          mzmlfile.setLogType(log_type_);
          mzmlfile.transform(in, &consumer, skip_full_count);
          consumer.finalize();
          return EXECUTION_OK;
        }
        else if (in_type == FileTypes::MZXML)
        {
          MzXMLFile mzxmlfile;
          mzxmlfile.setLogType(log_type_);
          mzxmlfile.transform(in, &consumer, skip_full_count);
          consumer.finalize();
          return EXECUTION_OK;
        }
#ifdef WITH_OPENTIMS
        else if (in_type == FileTypes::BRUKER_TDF)
        {
          // the spectra are written as they are read; see BrukerTimsFile::transform() for the two
          // configurations that need the whole run in memory all the same
          BrukerTimsFile tims_file;
          tims_file.setLogType(log_type_);
          tims_file.transform(in, &consumer, getBrukerConfig_());
          consumer.finalize();
          return EXECUTION_OK;
        }
#endif
#ifdef WITH_SCIEX_WIFF
        else if (in_type == FileTypes::WIFF)
        {
          // the spectra are written as they are read and centroided; the source file is rewritten as by loadExperiment()
          fh.transformExperiment(in, &consumer, {FileTypes::WIFF}, log_type_, true, true);
          consumer.finalize();
          return EXECUTION_OK;
        }
#endif
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Process_lowmemory: OpenMS was built without support for reading " + FileTypes::typeToName(in_type) + " input.");
      }
      else if (in_type == FileTypes::MZML && out_type == FileTypes::CACHEDMZML)
      {
        // Determine output path for meta information (empty mzML)
        std::string out_meta = extractCachedMetaFilename(out);
        if (out_meta.empty())
        {
          return ILLEGAL_PARAMETERS;
        }
        Internal::CachedMzMLHandler cacher;
        cacher.setLogType(log_type_);
        PeakMap exp_meta;

        MSDataCachedConsumer consumer(out);
        MzMLFile().transform(in, &consumer, exp_meta);
        cacher.writeMetadata(exp_meta, out_meta);

        return EXECUTION_OK;
      }
#ifdef WITH_OPENTIMS
      else if (in_type == FileTypes::BRUKER_TDF && out_type == FileTypes::CACHEDMZML)
      {
        const std::string out_meta = extractCachedMetaFilename(out);
        if (out_meta.empty())
        {
          return ILLEGAL_PARAMETERS;
        }
        // The spectra go to the cache as they are read. The cache consumer removes their peaks, so only their
        // metadata is kept for the metadata file.
        PeakMap exp_meta;
        {
          MSDataCachedConsumer cache(out);
          MSDataTransformingConsumer keep_meta;
          keep_meta.setExperimentalSettingsFunc([&exp_meta](const ExperimentalSettings& settings) { static_cast<ExperimentalSettings&>(exp_meta) = settings; });
          keep_meta.setSpectraProcessingFunc([&exp_meta](MSSpectrum& spectrum) { exp_meta.addSpectrum(spectrum); });
          MSDataChainingConsumer consumer(std::vector<Interfaces::IMSDataConsumer*>{&cache, &keep_meta});
          BrukerTimsFile tims_file;
          tims_file.setLogType(log_type_);
          tims_file.transform(in, &consumer, getBrukerConfig_());
        }
        Internal::CachedMzMLHandler cacher;
        cacher.setLogType(log_type_);
        cacher.writeMetadata(exp_meta, out_meta);
        return EXECUTION_OK;
      }
#endif
#ifdef WITH_SCIEX_WIFF
      else if (in_type == FileTypes::WIFF && out_type == FileTypes::CACHEDMZML)
      {
        const std::string out_meta = extractCachedMetaFilename(out);
        if (out_meta.empty())
        {
          return ILLEGAL_PARAMETERS;
        }
        // as for Bruker .d above: the spectra go to the cache as they are read, their metadata is kept
        PeakMap exp_meta;
        {
          MSDataCachedConsumer cache(out);
          MSDataTransformingConsumer keep_meta;
          keep_meta.setExperimentalSettingsFunc([&exp_meta](const ExperimentalSettings& settings) { static_cast<ExperimentalSettings&>(exp_meta) = settings; });
          keep_meta.setSpectraProcessingFunc([&exp_meta](MSSpectrum& spectrum) { exp_meta.addSpectrum(spectrum); });
          MSDataChainingConsumer consumer(std::vector<Interfaces::IMSDataConsumer*>{&cache, &keep_meta});
          fh.transformExperiment(in, &consumer, {FileTypes::WIFF}, log_type_, true, true);
        }
        Internal::CachedMzMLHandler cacher;
        cacher.setLogType(log_type_);
        cacher.writeMetadata(exp_meta, out_meta);
        return EXECUTION_OK;
      }
#endif
      else
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Process_lowmemory option can only be used with mzML / mzXML / Bruker .d / SCIEX .wiff input and mzML output, or with mzML / Bruker .d / SCIEX .wiff input and cachedMzML output.");
      }
    }
#ifdef WITH_OPENTIMS
    else if (in_type == FileTypes::BRUKER_TDF)
    {
      auto bruker_config = getBrukerConfig_();
      BrukerTimsFile tims_file;
      tims_file.setLogType(log_type_);
      tims_file.load(in, exp, bruker_config);
    }
#endif
    else
    {
      fh.loadExperiment(in, exp, {in_type}, log_type_, true, true);
    }

    //-------------------------------------------------------------
    // writing output
    //-------------------------------------------------------------

    writeDebug_(std::string("Writing output file"), 1);

    if (out_type == FileTypes::MZML)
    {
      if (exp == empty_exp)
      {
        OPENMS_LOG_ERROR << "No input data: no MS1/MS2 data present! Cannot write mzML. Please use another input/output format combination.";
        return ExitCodes::INCOMPATIBLE_INPUT_DATA;
      }

      //add data processing entry
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::
                                                 CONVERSION_MZML));
      FileHandler mzmlFile;
      mzmlFile.getOptions().setWriteIndex(write_scan_index);
      mzmlFile.getOptions().setForceTPPCompatability(force_TPP_compatibility);
      // numpress compression
      if (lossy_compression)
      {
        mzmlFile.getOptions().setNumpressConfigurationMassTime(npconfig_mz);
        mzmlFile.getOptions().setNumpressConfigurationIntensity(npconfig_int);
        mzmlFile.getOptions().setNumpressConfigurationFloatDataArray(npconfig_fda);
        mzmlFile.getOptions().setCompression(true);
      }
      mzmlFile.getOptions().setZstdCompression(zstd_compression);

      if (convert_to_chromatograms)
      {
        for (auto & s : exp)
        {
          s.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
        }
      }

      ChromatogramTools().convertSpectraToChromatograms(exp, true, convert_to_chromatograms);
      mzmlFile.storeExperiment(out, exp, {FileTypes::MZML}, log_type_);
    }
    else if (out_type == FileTypes::MZDATA)
    {
      if (exp == empty_exp)
      {
        OPENMS_LOG_ERROR << "No input data: no MS1/MS2 data present! Cannot write mzData. Please use another input/output format combination.";
        return ExitCodes::INCOMPATIBLE_INPUT_DATA;
      }

      //annotate output with data processing info
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::
                                                 CONVERSION_MZDATA));
      ChromatogramTools().convertChromatogramsToSpectra<MSExperiment>(exp);
      FileHandler().storeExperiment(out, exp, {FileTypes::MZDATA}, log_type_);
    }
    else if (out_type == FileTypes::MZXML)
    {
      if (exp == empty_exp)
      {
        OPENMS_LOG_ERROR << "No input data: no MS1/MS2 data present! Cannot write mzXML. Please use another input/output format combination.";
        return ExitCodes::INCOMPATIBLE_INPUT_DATA;
      }

      //annotate output with data processing info
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::
                                                 CONVERSION_MZXML));
      FileHandler f;
      f.getOptions().setForceMQCompatability(force_MaxQuant_compatibility);
      f.getOptions().setWriteIndex(write_scan_index);
      f.storeExperiment(out, exp, {FileTypes::MZXML}, log_type_);
    }
    else if (out_type == FileTypes::DTA2D)
    {
      if (exp == empty_exp)
      {
        OPENMS_LOG_ERROR << "No input data: no MS1/MS2 data present! Cannot write DTA2D. Please use another input/output format combination.";
        return ExitCodes::INCOMPATIBLE_INPUT_DATA;
      }
      //add data processing entry
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::
                                                 FORMAT_CONVERSION));
      DTA2DFile f;
      f.setLogType(log_type_);
      ChromatogramTools().convertChromatogramsToSpectra<MSExperiment>(exp);
      if (TIC_DTA2D)
      {
        // store the total ion chromatogram (TIC)
        f.storeTIC(out, exp);
      }
      else
      {
        // store entire experiment
        f.store(out, exp);
      }


    }
    else if (out_type == FileTypes::MGF)
    {
      //add data processing entry
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::
                                                 FORMAT_CONVERSION));
      MascotGenericFile f;
      if (getFlag_("MGF_possible_charges"))
      {
        Param mgf_param = f.getParameters();
        mgf_param.setValue("write_possible_charges", "true");
        f.setParameters(mgf_param);
      }
      f.setLogType(log_type_);
      f.store(out, exp, getFlag_("MGF_compact"));
    }
    else if (out_type == FileTypes::MSP)
    {
      //add data processing entry
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::
                                                 FORMAT_CONVERSION));
      FileHandler().storeExperiment(out, exp, {FileTypes::MSP}, log_type_);
    }
    else if (out_type == FileTypes::FEATUREXML || out_type == FileTypes::FEATUREPARQUET)
    {
      if ((in_type == FileTypes::FEATUREXML) || (in_type == FileTypes::FEATUREPARQUET) || (in_type == FileTypes::TSV) ||
          (in_type == FileTypes::PEPLIST) || (in_type == FileTypes::KROENIK))
      {
        if (uid_postprocessing == "ensure")
        {
          fm.applyMemberFunction(&UniqueIdInterface::ensureUniqueId);
        }
        else if (uid_postprocessing == "reassign")
        {
          fm.applyMemberFunction(&UniqueIdInterface::setUniqueId);
        }
      }
      else if (in_type == FileTypes::CONSENSUSXML || in_type == FileTypes::CONSENSUSPARQUET || in_type == FileTypes::EDTA)
      {
        MapConversion::convert(cm, true, fm);
      }
      else if (in_type == FileTypes::OMS)
      {
        FileHandler().loadFeatures(in, fm, {FileTypes::OMS}, log_type_);
        IdentificationDataConverter::exportFeatureIDs(fm);
      }
      else // not loaded as feature map or consensus map
      {
        // The feature specific information is only defaulted. Enough reasons to issue a warning!
        writeLogWarn_("Warning: Converting peaks to features will lead to incomplete features!");
        fm.clear();
        fm.reserve(exp.getSize());
        Feature feature;
        feature.setQuality(0, 1); // override default
        feature.setQuality(1, 1); // override default
        feature.setOverallQuality(1); // override default
        for (const MSSpectrum& spec : exp)
        {
          feature.setRT(spec.getRT());
          for (const Peak1D& peak : spec)
          {
            feature.setMZ(peak.getMZ());
            feature.setIntensity(peak.getIntensity());
            feature.setUniqueId();
            fm.push_back(feature);
          }
        }
        fm.updateRanges();
      }

      addDataProcessing_(fm, getProcessingInfo_(DataProcessing::
                                                FORMAT_CONVERSION));
      FileHandler().storeFeatures(out, fm, {out_type}, log_type_);
    }
    else if (out_type == FileTypes::CONSENSUSXML || out_type == FileTypes::CONSENSUSPARQUET)
    {
      if ((in_type == FileTypes::FEATUREXML) || (in_type == FileTypes::FEATUREPARQUET) || (in_type == FileTypes::TSV) ||
          (in_type == FileTypes::PEPLIST) || (in_type == FileTypes::KROENIK))
      {
        if (uid_postprocessing == "ensure")
        {
          fm.applyMemberFunction(&UniqueIdInterface::ensureUniqueId);
        }
        else if (uid_postprocessing == "reassign")
        {
          fm.applyMemberFunction(&UniqueIdInterface::setUniqueId);
        }
        MapConversion::convert(0, fm, cm);
        for (auto& pepID : cm.getUnassignedPeptideIdentifications())
        {
          pepID.setMetaValue("map_index", 0);
        }
      }
      // nothing to do for consensus input: its unassigned identifications keep the index of their map
      // (OMS input cannot be loaded here yet; loadExperiment() rejects it above)

      addDataProcessing_(cm, getProcessingInfo_(DataProcessing::
                                                FORMAT_CONVERSION));
      FileHandler().storeConsensusFeatures(out, cm, {out_type}, log_type_);
    }
    else if (out_type == FileTypes::EDTA)
    {
      if (!fm.empty() && !cm.empty())
      {
        OPENMS_LOG_ERROR << "Internal error: cannot decide on container (Consensus or Feature)! This is a bug. Please report it!";
        return INTERNAL_ERROR;
      }
      if (fm.empty() && cm.empty())
      {
        OPENMS_LOG_ERROR << "No input data: either Consensus or Feature data present! Cannot write EDTA. Please use another input/output format combination.";
        return ExitCodes::INCOMPATIBLE_INPUT_DATA;
      }
      if (!fm.empty())
      {
        FileHandler().storeFeatures(out, fm, {FileTypes::EDTA}, log_type_);
      }
      else if (!cm.empty())
      {
        FileHandler().storeConsensusFeatures(out, cm, {FileTypes::EDTA}, log_type_);
      }
    }
    else if (out_type == FileTypes::CACHEDMZML)
    {
      // Determine output path for meta information (empty mzML)
      std::string out_meta = extractCachedMetaFilename(out);
      if (out_meta.empty())
      {
        return ILLEGAL_PARAMETERS;
      }
      Internal::CachedMzMLHandler().writeMetadata(exp, out_meta);
      Internal::CachedMzMLHandler().writeMemdump(exp, out);
    }
    else if (out_type == FileTypes::CSV)
    {
      // as ibspectra is currently the only csv/text based format we assume
      // that out_type == FileTypes::CSV means ibspectra, if more formats
      // are added we need a more intelligent strategy to decide which
      // conversion is requested

      // IBSpectra selected as output type
      if (in_type != FileTypes::CONSENSUSXML && in_type != FileTypes::CONSENSUSPARQUET)
      {
        OPENMS_LOG_ERROR << "Incompatible input data: FileConverter can only convert consensusXML/consensusparquet files to ibspectra format.";
        return INCOMPATIBLE_INPUT_DATA;
      }

      IBSpectraFile ibfile;
      ibfile.store(out, cm);
    }
    else if (out_type == FileTypes::CHROMPARQUET)
    {
      // Convert to OpenSWATH Parquet chromatogram file (.xic)
      if (in_type == FileTypes::SQMASS)
      {
        // A transition library is required: XICs without precursor/transition
        // metadata are not meaningful.
        std::string tr_file = getStringOption_("OpenSwathWorkflow:tr");
        if (tr_file.empty())
        {
          writeLogError_("Error: Converting sqMass to CHROMPARQUET (.xic) requires a transition library "
                         "supplied via -OpenSwathWorkflow:tr. XICs without associated metadata are not meaningful.");
          return ILLEGAL_PARAMETERS;
        }

        // Resolve the file type: honour the explicit type hint first, then
        // fall back to extension/content detection.
        FileHandler fh_local;
        FileTypes::Type tr_type = FileTypes::UNKNOWN;
        const std::string tr_type_hint = getStringOption_("OpenSwathWorkflow:tr_type");
        if (!tr_type_hint.empty())
        {
          tr_type = FileTypes::nameToType(tr_type_hint);
          if (tr_type == FileTypes::UNKNOWN)
          {
            writeLogError_(std::string("Error: Unsupported value for -OpenSwathWorkflow:tr_type: '") + tr_type_hint + "'.");
            return ILLEGAL_PARAMETERS;
          }
        }
        else
        {
          tr_type = fh_local.getType(tr_file);
        }

        OpenSwath::LightTargetedExperiment transition_exp;
        try
        {
          if (tr_type == FileTypes::PQP || tr_type == FileTypes::OSW)
          {
            TransitionPQPFile pqp_reader;
            bool legacy = getFlag_("OpenSwathWorkflow:legacy_traml_id");
            pqp_reader.setLogType(log_type_);
            pqp_reader.convertPQPToTargetedExperiment(tr_file.c_str(), transition_exp, legacy);
          }
          else if (StringUtils::hasSuffix(tr_file, ".oswpq") || StringUtils::hasSuffix(tr_file, ".oswpq.zip"))
          {
            writeLogError_(std::string("Error: .oswpq libraries are not supported by this build of FileConverter. "
                                  "Cannot convert without transition metadata (file: '") + tr_file + "').");
            return ILLEGAL_PARAMETERS;
          }
          else if (tr_type == FileTypes::TSV)
          {
            TransitionTSVFile tsv_reader;
            Param reader_parameters = getParam_().copy("OpenSwathWorkflow:", true);
            tsv_reader.setLogType(log_type_);
            tsv_reader.setParameters(reader_parameters);
            tsv_reader.convertTSVToTargetedExperiment(tr_file.c_str(), tr_type, transition_exp);
          }
          else if (tr_type == FileTypes::TRAML)
          {
            TargetedExperiment targeted_exp;
            FileHandler().loadTransitions(tr_file, targeted_exp, {FileTypes::TRAML});
            OpenSwathDataAccessHelper::convertTargetedExp(targeted_exp, transition_exp);
          }
          else
          {
            writeLogError_(std::string("Error: Unrecognized transition library type for '") + tr_file +
                           "'. Cannot convert sqMass to CHROMPARQUET without valid transition metadata.");
            return ILLEGAL_PARAMETERS;
          }
        }
        catch (const Exception::BaseException& e)
        {
          writeLogError_(std::string("Error: Failed to load transition library '") + tr_file + "': " + e.what());
          return ILLEGAL_PARAMETERS;
        }

        MSChromatogramParquetConsumer consumer(out, 0, in, transition_exp);
        // Stream directly from the sqMass file (memory-efficient)
        SqMassFile().transform(in, &consumer, /*skip_full_count=*/false, /*skip_first_pass=*/false);
        consumer.finalize();
      }
      else
      {
        // For non-sqMass inputs, CHROMPARQUET output requires transition metadata.
        // Only sqMass → CHROMPARQUET is currently supported.
        writeLogError_("Error: CHROMPARQUET (.xic) output is only supported when converting from sqMass input. "
                       "Supply an sqMass file via -in.");
        return INCOMPATIBLE_INPUT_DATA;
      }
    }
    else if (out_type == FileTypes::SQMASS)
    {
      FileHandler().storeExperiment(out, exp, {FileTypes::SQMASS}, log_type_);
    }
    else if (out_type == FileTypes::MZPEAK)
    {
      addDataProcessing_(exp, getProcessingInfo_(DataProcessing::FORMAT_CONVERSION));
      FileHandler().storeExperiment(out, exp, {FileTypes::MZPEAK}, log_type_);
    }
    else if (out_type == FileTypes::OMS)
    {
      if (in_type == FileTypes::FEATUREXML || in_type == FileTypes::FEATUREPARQUET)
      {
        IdentificationDataConverter::importFeatureIDs(fm);
        FileHandler().storeFeatures(out, fm, {FileTypes::OMS}, log_type_);
      }
      else if (in_type == FileTypes::CONSENSUSXML || in_type == FileTypes::CONSENSUSPARQUET)
      {
        IdentificationDataConverter::importConsensusIDs(cm);
        FileHandler().storeConsensusFeatures(out, cm, {FileTypes::OMS}, log_type_);
      }
      else
      {
        OPENMS_LOG_ERROR << "Incompatible input data: FileConverter can only convert featureXML/featureparquet and consensusXML/consensusparquet files to oms format.";
        return INCOMPATIBLE_INPUT_DATA;
      }
    }
    else
    {
      writeLogError_("Error: Unknown output file type given. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    // last check if output file was written:
    if (!File::exists(out))
    {
      OPENMS_LOG_ERROR << "Internal error: Conversion did not create an output file! This is a bug. Please report it!";
      return INTERNAL_ERROR;
    }

    return EXECUTION_OK;
  }

};

int main(int argc, const char** argv)
{
  TOPPFileConverter tool;
  return tool.main(argc, argv);
}

/// @endcond
