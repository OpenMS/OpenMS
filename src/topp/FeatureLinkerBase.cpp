// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Clemens Groepl, Steffen Sass $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithm.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>

#include <OpenMS/KERNEL/ConversionHelper.h>

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <exception>
#include <iomanip>     // setw

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_FeatureLinkerBase FeatureLinkerBase

@brief Base class for different FeatureLinker tools.

*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

// Output is always a ConsensusMap. The serialization track follows the input:
// parquet inputs → consensusparquet; XML (or other) inputs → consensusXML.
static FileTypes::Type consensusOutTypeFor(FileTypes::Type in_type)
{
  switch (in_type)
  {
    case FileTypes::FEATUREPARQUET:
    case FileTypes::CONSENSUSPARQUET:
      return FileTypes::CONSENSUSPARQUET;
    default:
      return FileTypes::CONSENSUSXML;
  }
}

class TOPPFeatureLinkerBase :
  public TOPPBase, 
  public ProgressLogger
{

public:
  TOPPFeatureLinkerBase(std::string name, std::string description) :
    TOPPBase(name, description)
  {
  }

protected:
  void registerOptionsAndFlags_() override   // only for "unlabeled" algorithms!
  {
    registerInputFileList_("in", "<files>", ListUtils::create<std::string>(""), "input files separated by blanks", true);
    setValidFormats_("in", ListUtils::create<std::string>("featureXML,consensusXML,featureparquet,consensusparquet"));
    registerOutputFile_("out", "<file>", "", "Output file", true);
    setValidFormats_("out", ListUtils::create<std::string>("consensusXML,consensusparquet"));
    addEmptyLine_();
    registerFlag_("keep_subelements", "For consensusXML/consensusparquet input only: If set, the sub-features of the inputs are transferred to the output.");
  }

  ExitCodes common_main_(FeatureGroupingAlgorithm * algorithm,
                         bool labeled = false)
  {
    //-------------------------------------------------------------
    // parameter handling
    //-------------------------------------------------------------
    StringList ins;
    if (labeled)
    {
      ins.push_back(getStringOption_("in"));
    }
    else
    {
      ins = getStringList_("in");
    }
    std::string out = getStringOption_("out");
    
    //-------------------------------------------------------------
    // check for valid input
    //-------------------------------------------------------------
    // check if all input files have the correct type
    FileTypes::Type file_type = FileHandler::getType(ins[0]);
    for (Size i = 0; i < ins.size(); ++i)
    {
      if (FileHandler::getType(ins[i]) != file_type)
      {
        writeLogError_("Error: All input files must be of the same type!");
        return ILLEGAL_PARAMETERS;
      }
    }

    //-------------------------------------------------------------
    // set up algorithm
    //-------------------------------------------------------------
    Param algorithm_param = getParam_().copy("algorithm:", true);
    writeDebug_("Used algorithm parameters", algorithm_param, 3);
    algorithm->setParameters(algorithm_param);

    //-------------------------------------------------------------
    // perform grouping
    //-------------------------------------------------------------
    // load input
    ConsensusMap out_map;
    StringList ms_run_locations;

    // A consensus map has the same scores for all identifications. Compare them here, because grouping, which merges the
    // identifications at its end, can take long.
    std::vector<IdentificationData::ScoreDefinition> scores;
    const auto has_other_scores = [&](const std::string& file, const IdentificationData& data)
    {
      const auto& map_scores = data.getScoreDefinitions();
      if (scores.empty()) scores = map_scores;
      if (map_scores.empty() || map_scores == scores) return false;
      writeLogError_("Error: The identifications of '" + file + "' have other scores than those of the maps before it, but a consensus "
                     "map has the same scores (also from the same version of a tool) for all identifications. Rescore the search "
                     "results, e.g. with PercolatorAdapter or IDPosteriorErrorProbability, or select a common score with "
                     "IDScoreSwitcher. Then assign them with IDMapper to features that have no identifications yet, and link these. "
                     "Aborting!");
      return true;
    };

    if (file_type == FileTypes::FEATUREXML || file_type == FileTypes::FEATUREPARQUET)
    {
      OPENMS_LOG_INFO << "Linking " << ins.size() << " feature maps." << endl;

      vector<FeatureMap > maps(ins.size());
      FileHandler f;
      FeatureFileOptions param = f.getFeatOptions();

      // to save memory don't load convex hulls and subordinates
      param.setLoadSubordinates(false);
      param.setLoadConvexHull(false);
      f.setFeatOptions(param);

      setLogType(ProgressLogger::CMD);
      startProgress(0, ins.size(), "reading input");
      vector<std::exception_ptr> errors(ins.size());
#pragma omp parallel for schedule(dynamic, 1)
      for (SignedSize i = 0; i < SignedSize(ins.size()); ++i)
      {
        try
        {
          f.loadFeatures(ins[i], maps[i], {FileTypes::FEATUREXML, FileTypes::FEATUREPARQUET});
          // to save memory, remove convex hulls, subordinates:
          for (Feature& ft : maps[i])
          {
            std::string adduct;
            std::string group;
            //exception: addduct information
            if (ft.metaValueExists(Constants::UserParam::DC_CHARGE_ADDUCTS))
            {
              adduct = ft.getMetaValue(Constants::UserParam::DC_CHARGE_ADDUCTS).toString();
            }
            if (ft.metaValueExists(Constants::UserParam::ADDUCT_GROUP))
            {
              group = ft.getMetaValue(Constants::UserParam::ADDUCT_GROUP).toString();
            }
            ft.getSubordinates().clear();
            ft.getConvexHulls().clear();
            ft.clearMetaInfo();
            if (!adduct.empty())
            {
              ft.setMetaValue(Constants::UserParam::DC_CHARGE_ADDUCTS, adduct);
            }
            if (!group.empty())
            {
              ft.setMetaValue("Group", group);
            }
          }
          maps[i].shrink_to_fit();
          maps[i].updateRanges();
        }
        catch (...) { errors[i] = std::current_exception(); }
#pragma omp critical (FeatureLinkerBase_progress)
        nextProgress();
      }
      endProgress();
      for (const std::exception_ptr& error : errors) { if (error) { std::rethrow_exception(error); } }

      for (Size i = 0; i < ins.size(); ++i)
      {
        if (has_other_scores(ins[i], maps[i].getIdentificationData())) { return INCOMPATIBLE_INPUT_DATA; }

        StringList ms_runs;
        maps[i].getPrimaryMSRunPath(ms_runs);

        // associate mzML file with map i in consensusXML
        if (ms_runs.size() > 1 || ms_runs.empty())
        {
          OPENMS_LOG_WARN << "Exactly one MS run should be associated with a FeatureMap. "
            << ms_runs.size() 
            << " provided." << endl;
        }
        else
        {
          out_map.getColumnHeaders()[i].filename = ms_runs.front();
        }
        out_map.getColumnHeaders()[i].size = maps[i].size();
        out_map.getColumnHeaders()[i].unique_id = maps[i].getUniqueId();

        // copy over information on the primary MS run
        ms_run_locations.insert(ms_run_locations.end(), ms_runs.begin(), ms_runs.end());
      }

      // exception for "labeled" algorithms: copy file descriptions
      if (labeled)
      {
        out_map.getColumnHeaders()[1] = out_map.getColumnHeaders()[0];
        out_map.getColumnHeaders()[0].label = "light";
        out_map.getColumnHeaders()[1].label = "heavy";
        ms_run_locations.push_back(ms_run_locations[0]);
      }

      ////////////////////////////////////////////////////
      // invoke feature grouping algorithm

      algorithm->group(maps, out_map);
    }
    else
    {
      //TODO isn't it better to have this option/functionality in the FeatureGroupingAlgorithm class?
      // Otherwise everyone has to remember e.g. to annotate the old map_index etc.
      bool keep_subelements = getFlag_("keep_subelements");
      vector<ConsensusMap> maps(ins.size());
      FileHandler f;
      for (Size i = 0; i < ins.size(); ++i)
      {
        f.loadConsensusFeatures(ins[i], maps[i], {FileTypes::CONSENSUSXML, FileTypes::CONSENSUSPARQUET});
        if (has_other_scores(ins[i], maps[i].getIdentificationData())) { return INCOMPATIBLE_INPUT_DATA; }
        maps[i].updateRanges();
        // copy over information on the primary MS run
        StringList ms_runs;
        maps[i].getPrimaryMSRunPath(ms_runs);
        ms_run_locations.insert(ms_run_locations.end(), ms_runs.begin(), ms_runs.end());
        if (keep_subelements)
        {
          // grouping gives the identifications the index of their input map; save the one they have in it:
          Size missing = 0;
          auto& data = maps[i].getIdentificationData();
          for (const auto& current : data.getRuns())
          {
            auto& run = data.getRun(current.getIdentifier());
            for (const auto& source : run.getSources())
            {
              for (const auto& query : source.identifications)
              {
                if (!query.metaValueExists("map_index"))
                {
                  ++missing;
                  continue;
                }
                IdentificationData::Observation observation = query;
                observation.setMetaValue("old_map_index", query.getMetaValue("map_index"));
                run.replaceObservation(query.getId(), observation);
              }
            }
          }
          if (missing > 0)
          {
            OPENMS_LOG_WARN << "Warning: map_index not found in " << missing << " identification(s) of " << ins[i]
                            << ". The tool will not be able to assign a consistent one. Check the settings of previous tools." << std::endl;
          }
        }
      }
      // group
      algorithm->group(maps, out_map);

      // set file descriptions:

      if (!keep_subelements)
      {
        for (Size i = 0; i < ins.size(); ++i)
        {
          out_map.getColumnHeaders()[i].filename = ins[i];
          out_map.getColumnHeaders()[i].size = maps[i].size();
          out_map.getColumnHeaders()[i].unique_id = maps[i].getUniqueId();
        }
      }
      else
      {
        // components of the output map are not the input maps themselves, but
        // the components of the input maps:
        algorithm->transferSubelements(maps, out_map);
      }
    }

    // assign unique ids
    out_map.applyMemberFunction(&UniqueIdInterface::setUniqueId);

    // annotate output with data processing info
    addDataProcessing_(out_map,
                       getProcessingInfo_(DataProcessing::FEATURE_GROUPING));


    // (the identifications of a consensus feature are written in the order of the input maps)

    // write output
    FileHandler().storeConsensusFeatures(out, out_map, {consensusOutTypeFor(file_type)});

    // some statistics
    map<Size, UInt> num_consfeat_of_size;
    for (const ConsensusFeature& cf : out_map)
    {
      ++num_consfeat_of_size[cf.size()];
    }

    OPENMS_LOG_INFO << "Number of consensus features:" << endl;
    for (map<Size, UInt>::reverse_iterator i = num_consfeat_of_size.rbegin();
         i != num_consfeat_of_size.rend(); ++i)
    {
      OPENMS_LOG_INFO << "  of size " << setw(2) << i->first << ": " << setw(6) 
               << i->second << endl;
    }
    OPENMS_LOG_INFO << "  total:      " << setw(6) << out_map.size() << endl;

    return EXECUTION_OK;
  }

};

/// @endcond
