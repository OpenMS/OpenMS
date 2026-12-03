// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/Feature.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <fstream>

using namespace OpenMS;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_OpenSwathRewriteToFeatureXML OpenSwathRewriteToFeatureXML

@brief Combines featureXML and mProphet tsv to FDR filtered featureXML.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_OpenSwathRewriteToFeatureXML.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_OpenSwathRewriteToFeatureXML.html

*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class TOPPOpenSwathRewriteToFeatureXML : 
  public TOPPBase, 
  public ProgressLogger
{
 public:

  TOPPOpenSwathRewriteToFeatureXML()
    : TOPPBase("OpenSwathRewriteToFeatureXML","Combines featureXML and mProphet tsv to FDR filtered featureXML.")
  {
  }

 protected:

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("csv","<file>","","mProphet tsv output file: \"all_peakgroups.xls\"", false);
    setValidFormats_("csv", ListUtils::create<std::string>("csv"));
    
    registerInputFile_("featureXML","<file>","","input featureXML file");
    setValidFormats_("featureXML", ListUtils::create<std::string>("featureXML"));

    registerOutputFile_("out","<file>","","output featureXML file");
    setValidFormats_("out", ListUtils::create<std::string>("featureXML"));

    registerDoubleOption_("FDR_cutoff", "<double>", -1, "FDR cutoff (e.g. to remove all features with a an m_score above 0.05 use 0.05 here)", false);
  }

  void applyFDRcutoff(FeatureMap & feature_map, double cutoff, std::string fdr_name)
  {
    FeatureMap out_feature_map = feature_map;
    out_feature_map.clear(false);
    for (Size i = 0; i < feature_map.size(); i++)
    {
      if ((double)feature_map[i].getMetaValue(fdr_name) < cutoff)
      {
        out_feature_map.push_back(feature_map[i]);
      }
    }
    feature_map = out_feature_map;
  }

  void processInput(const char * filename, FeatureMap & feature_map)
  {
    FeatureMap out_feature_map = feature_map;
    std::map<std::string, int> added_already;
    out_feature_map.clear(false);

    std::map<std::string, Feature*> feature_map_ref;
    //for (FeatureMap::iterator feature = feature_map.begin(); feature != feature_map.end(); feature++)
    for (Size i = 0; i < feature_map.size(); i++)
    {
      feature_map_ref[StringUtils::toStr(feature_map[i].getUniqueId())] = &feature_map[i];
    }

    std::ifstream data(to_path(filename));
    std::string   line;

    // Read header
    std::getline(data, line);
    // std::map<int, std::string> header_dict; // not used
    std::map<std::string, int> header_dict_inv;
    {
      std::stringstream          lineStream(line);
      std::string                cell;
      int cnt = 0;
      while (std::getline(lineStream,cell,'\t'))
      {
        //header_dict[cnt] = cell;
        header_dict_inv[cell] = cnt;
        cnt++;
      }
    }

    if (!header_dict_inv.contains("id") || 
        !header_dict_inv.contains("m_score") || 
        !header_dict_inv.contains("d_score") )
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Error: The tsv file is expected to have at least the following headers: id, m_score, d_score. " );
    }

    // Read file
    std::vector<std::string> current_row;
    std::string                cell;
    int line_nr = 0;
    double m_score, d_score;
    while (std::getline(data, line))
    {
      line_nr++;
      current_row.clear();
      std::stringstream  lineStream(line);
      while (std::getline(lineStream,cell,'\t'))
      {
        current_row.push_back(cell);
      }

      std::string id = current_row[header_dict_inv["id"]];
      id = StringUtils::substitute(id, "f_", ""); 
      try
      {
        m_score = StringUtils::toDouble((current_row[header_dict_inv["m_score"]]));
      }
      catch (char* /*str*/)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Error: Could not convert String" + (current_row[header_dict_inv["m_score"]]) + " on line " + StringUtils::toStr(line_nr));
      }
      try
      {
        d_score = StringUtils::toDouble((current_row[header_dict_inv["d_score"]]));
      }
      catch (char* /*str*/)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Error: Could not convert String" + (current_row[header_dict_inv["d_score"]]) + " on line " + StringUtils::toStr(line_nr));
      }

      if (feature_map_ref.contains(id) )
      {
        Feature* feature = feature_map_ref.find(id)->second;
        feature->setMetaValue("m_score", m_score);
        feature->setMetaValue("d_score", d_score);
        // we are not allowed to have duplicate unique ids
        if (added_already.contains(id))
        {
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Error: Duplicate id found in CSV file: " + id );
        }
        out_feature_map.push_back(*feature);
      }
    }
    feature_map = out_feature_map;
  }

  ExitCodes main_(int , const char**) override
  {

  std::string feature_file = getStringOption_("featureXML");
  std::string csv = getStringOption_("csv");
  std::string out = getStringOption_("out");
  double fdr_cutoff = getDoubleOption_("FDR_cutoff");

  FeatureMap feature_map;
  FileHandler().loadFeatures(feature_file, feature_map, {FileTypes::FEATUREXML});

  if (!csv.empty())
  {
    processInput(csv.c_str(), feature_map);
  }

  if (fdr_cutoff >= 0)
  {
    applyFDRcutoff(feature_map, fdr_cutoff, "m_score");
  }


  feature_map.applyMemberFunction(&UniqueIdInterface::ensureUniqueId);
  FileHandler().storeFeatures(out, feature_map, {FileTypes::FEATUREXML});

  return EXECUTION_OK;

  }

};

int main( int argc, const char** argv )
{

  TOPPOpenSwathRewriteToFeatureXML tool;
  int code = tool.main(argc,argv);
  return code;

}

/// @endcond

