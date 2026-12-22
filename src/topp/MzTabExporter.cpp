// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/DATASTRUCTURES/StringListUtils.h>
#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/FORMAT/MzTabFile.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/METADATA/MetaInfoInterfaceUtils.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/ProteinHit.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/MzTab.h>

#include <vector>
#include <algorithm>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_MzTabExporter MzTabExporter

@brief This application converts several %OpenMS formats (featureXML/featureparquet, consensusXML/consensusparquet, and idXML/idparquet) to mzTab.

<CENTER>
  <table>
   <tr>
    <th ALIGN = "center"> pot. predecessor tools </td>
       <td VALIGN="middle" ROWSPAN=2> &rarr; MzTabExporter &rarr;</td>
   <th ALIGN = "center"> potential successor tools </td>
  </tr>
  <tr>
    <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> Any tool producing one of the input formats </td>
    <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> External tools (MS Excel, OpenOffice, Notepad)</td>
  </tr>
 </table>
</CENTER>

See the mzTab specification for details on the format.

@experimental This algorithm and underlying format is work in progress and might change.

@note Convert mzid files to/from idXML or idparquet using @ref TOPP_IDFileConverter if necessary.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_MzTabExporter.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_MzTabExporter.html
 */

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES
#ifdef __clang__
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wshadow"
#endif

namespace OpenMS
{
  class TOPPMzTabExporter :
    public TOPPBase
  {
public:
    TOPPMzTabExporter() :
      TOPPBase("MzTabExporter", "Exports various OpenMS XML and parquet formats to an mzTab file.")
    {
    }

protected:

    void registerOptionsAndFlags_() override
    {
      registerInputFile_("in", "<file>", "", "Input files used to generate the mzTab file.", false);
      setValidFormats_("in", ListUtils::create<std::string>("featureXML,featureparquet,consensusXML,consensusparquet,idXML,idparquet,mzid"));
      registerOutputFile_("out", "<file>", "", "Output file (mzTab)", true);
      setValidFormats_("out", ListUtils::create<std::string>("mzTab"));
      registerFlag_("first_run_inference_only", "Does the first IdentificationRun in the file "
                                                "only represent (protein) inference results? If so, read peptide information only "
                                                "from second to last runs.", true);
      registerFlag_("export_all_psms", "Export all PSMs instead of only the best per spectrum", true);
      registerStringList_("opt_columns", "<mods>", {"subfeatures"}, "Add optional columns which are not part of the mzTab standard.", false);
      setValidStrings_("opt_columns", {"subfeatures"});
    }

    ExitCodes main_(int, const char**) override
    {
      // parameter handling
      std::string in = getStringOption_("in");
      FileTypes::Type in_type = FileHandler::getType(in);

      std::string out = getStringOption_("out");

      StringList optional_columns = getStringList_("opt_columns");
      bool export_subfeatures = ListUtils::contains(optional_columns, "subfeatures");

      MzTab mztab;

      if (in_type == FileTypes::FEATUREXML || in_type == FileTypes::FEATUREPARQUET)
      {
        // For featureXML/featureparquet we export a "Summary Quantification" file. This means we don't need to report feature quantification values at the assay level
        // but only at the (single) study variable variable level.

        // load featureXML/featureparquet
        FeatureMap feature_map;
        FileHandler().loadFeatures(in, feature_map, {FileTypes::FEATUREXML, FileTypes::FEATUREPARQUET});
        // a .featureparquet file may hold its identifications as identification data
        if (!feature_map.getIdentificationData().empty()) { IdentificationDataConverter::exportFeatureIDs(feature_map); }

        // calculate coverage
        PeptideIdentificationList pep_ids;
        vector<ProteinIdentification> prot_ids = feature_map.getProteinIdentifications();        

        for (Size i = 0; i < feature_map.size(); ++i) // collect all (assigned and unassigned to a feature) peptide ids
        {
          const PeptideIdentificationList& pep_ids_bf = feature_map[i].getPeptideIdentifications();
          pep_ids.insert(pep_ids.end(), pep_ids_bf.begin(), pep_ids_bf.end());
        }

        pep_ids.insert(pep_ids.end(), feature_map.getUnassignedPeptideIdentifications().begin(), feature_map.getUnassignedPeptideIdentifications().end());

        try // might throw Exception::MissingInformation()
        {
          for (Size i = 0; i < prot_ids.size(); ++i)
          {
            prot_ids[i].computeCoverage(pep_ids);
          }
        }
        catch (Exception::MissingInformation& e)
        {
          OPENMS_LOG_WARN << "Non-critical exception: " << e.what() << "\n";
        }
        feature_map.setProteinIdentifications(prot_ids);

        mztab = MzTab::exportFeatureMapToMzTab(feature_map, in);
      }

      // export identification data from idXML/idparquet
      if (in_type == FileTypes::IDXML || in_type == FileTypes::IDPARQUET)
      {
        vector<ProteinIdentification> prot_ids;
        PeptideIdentificationList pep_ids;
        FileHandler().loadIdentifications(in, prot_ids, pep_ids, {FileTypes::IDXML, FileTypes::IDPARQUET});

        MzTabFile().store(out,
          prot_ids,
          pep_ids,
          getFlag_("first_run_inference_only"),
          false,
          getFlag_("export_all_psms"));
        return EXECUTION_OK;
      }

      // export identification data from mzIdentML
      if (in_type == FileTypes::MZIDENTML)
      {
        std::string document_id;
        vector<ProteinIdentification> prot_ids;
        PeptideIdentificationList pep_ids;
        FileHandler().loadIdentifications(in, prot_ids, pep_ids, {FileTypes::MZIDENTML});

        MzTabFile().store(out,
	        prot_ids,
          pep_ids,
          getFlag_("first_run_inference_only"),
          false,
          getFlag_("export_all_psms"));
        return EXECUTION_OK;
      }

      // export quantification data
      if (in_type == FileTypes::CONSENSUSXML || in_type == FileTypes::CONSENSUSPARQUET)
      {
        ConsensusMap consensus_map;
        FileHandler().loadConsensusFeatures(in, consensus_map, {FileTypes::CONSENSUSXML, FileTypes::CONSENSUSPARQUET});
        // a .consensusparquet file may hold its identifications as identification data
        if (!consensus_map.getIdentificationData().empty()) { IdentificationDataConverter::exportConsensusIDs(consensus_map); }
        IDFilter::removeEmptyIdentifications(consensus_map); // MzTab stream exporter currently doesn't support IDs with empty hits.
        MzTabFile().store(out,
           consensus_map,
           getFlag_("first_run_inference_only"), 
           true, 
           true, 
           export_subfeatures,
           false,
           getFlag_("export_all_psms")); // direct stream to disc
        return EXECUTION_OK;
      }

      MzTabFile().store(out, mztab);
      return EXECUTION_OK;
    }
  };
} //namespace OpenMS

#ifdef __clang__
  #pragma clang diagnostic pop
#endif

int main(int argc, const char** argv)
{
  TOPPMzTabExporter t;
  return t.main(argc, argv);
}

/// @endcond

