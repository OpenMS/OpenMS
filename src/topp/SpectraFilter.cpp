// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer$
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/PROCESSING/FILTERING/NLargest.h>
#include <OpenMS/PROCESSING/FILTERING/ThresholdMower.h>
#include <OpenMS/PROCESSING/FILTERING/WindowMower.h>
#include <OpenMS/PROCESSING/SCALING/Normalizer.h>

using namespace OpenMS;
using namespace std;

/**
@page TOPP_SpectraFilter SpectraFilter

@brief Filters or normalizes the peaks of each spectrum.

<CENTER>
<table>
<tr>
<th ALIGN = "center"> pot. predecessor tools </td>
<td VALIGN="middle" ROWSPAN=2> &rarr; SpectraFilter &rarr;</td>
<th ALIGN = "center"> pot. successor tools </td>
</tr>
<tr>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_PeakPickerHiRes </td>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> any tool operating on MS peak data @n (in mzML format)</td>
</tr>
</table>
</CENTER>

Each spectrum is processed independently. Select the filter with @p filter; its parameters are in the section of the same name:

- @p WindowMower: retains the highest peaks in a sliding or jumping m/z window (see WindowMower).
- @p NLargest: keeps only the n largest peaks (see NLargest).
- @p ThresholdMower: removes all peaks below an intensity threshold (see ThresholdMower).
- @p Normalizer: scales the intensities to sum to 1 or to have a maximum of 1 (see Normalizer).

The filters that remove peaks (all but @p Normalizer) delete meta data arrays of the spectra, as these cannot be kept consistent with the remaining peaks.

This tool replaces the former tools SpectraFilterWindowMower, SpectraFilterNLargest, SpectraFilterThresholdMower and SpectraFilterNormalizer:
use e.g. <tt>SpectraFilter -filter WindowMower -WindowMower:windowsize 20</tt> instead of <tt>SpectraFilterWindowMower -algorithm:windowsize 20</tt>.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_SpectraFilter.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_SpectraFilter.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class TOPPSpectraFilter :
  public TOPPBase
{
public:
  TOPPSpectraFilter() :
    TOPPBase("SpectraFilter", "Filters or normalizes the peaks of each spectrum.")
  {
  }

protected:
  static const std::vector<std::string>& filterNames_()
  {
    static const std::vector<std::string> names{"WindowMower", "NLargest", "ThresholdMower", "Normalizer"};
    return names;
  }

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input file");
    setValidFormats_("in", {"mzML"});
    registerOutputFile_("out", "<file>", "", "Output file");
    setValidFormats_("out", {"mzML"});
    registerStringOption_("filter", "<name>", "", "The filter to apply to each spectrum; its parameters are in the section of the same name.");
    setValidStrings_("filter", filterNames_());

    registerSubsection_("WindowMower", "Parameters for filter 'WindowMower': retains the highest peaks in a sliding or jumping window.");
    registerSubsection_("NLargest", "Parameters for filter 'NLargest': keeps only the n largest peaks.");
    registerSubsection_("ThresholdMower", "Parameters for filter 'ThresholdMower': removes all peaks below an intensity threshold.");
    registerSubsection_("Normalizer", "Parameters for filter 'Normalizer': scales intensities to sum to 1 or to have a maximum of 1.");
  }

  Param getSubsectionDefaults_(const std::string& section) const override
  {
    if (section == "WindowMower") return WindowMower().getParameters();
    if (section == "NLargest") return NLargest().getParameters();
    if (section == "ThresholdMower") return ThresholdMower().getParameters();
    return Normalizer().getParameters();
  }

  /// Applies @p filter (configured from the section @p section) to all spectra of @p exp
  template<typename FilterType>
  void applyFilter_(FilterType filter, const std::string& section, PeakMap& exp)
  {
    Param filter_param = getParam_().copy(section + ":", true);
    writeDebug_("Used filter parameters", filter_param, 3);
    filter.setParameters(filter_param);
    filter.filterPeakMap(exp);
  }

  ExitCodes main_(int, const char**) override
  {
    const std::string in = getStringOption_("in");
    const std::string out = getStringOption_("out");
    const std::string filter = getStringOption_("filter");

    PeakMap exp;
    FileHandler().loadExperiment(in, exp, {FileTypes::MZML}, log_type_);

    // filters that remove peaks invalidate the meta data arrays
    if (filter != "Normalizer" && exp.clearMetaDataArrays())
    {
      writeLogWarn_("Warning: Spectrum meta data arrays cannot be sorted. They are deleted.");
    }

    if (filter == "WindowMower") applyFilter_(WindowMower(), filter, exp);
    else if (filter == "NLargest") applyFilter_(NLargest(), filter, exp);
    else if (filter == "ThresholdMower") applyFilter_(ThresholdMower(), filter, exp);
    else applyFilter_(Normalizer(), filter, exp);

    // name the software after the filter: PSI-MS has a term for each (e.g. 'TOPP SpectraFilterWindowMower'),
    // while the term 'SpectraFilter' is obsolete
    DataProcessing dp = getProcessingInfo_(DataProcessing::FILTERING);
    dp.getSoftware().setName(toolName_() + filter);
    addDataProcessing_(exp, dp);
    FileHandler().storeExperiment(out, exp, {FileTypes::MZML}, log_type_);

    return EXECUTION_OK;
  }
};

int main(int argc, const char** argv)
{
  TOPPSpectraFilter tool;
  return tool.main(argc, argv);
}

/// @endcond
