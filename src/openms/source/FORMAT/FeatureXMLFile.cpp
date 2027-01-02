// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Chris Bielow, Clemens Groepl $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/FeatureXMLFile.h>

#include <OpenMS/FORMAT/HANDLERS/FeatureXMLHandler.h>

#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/METADATA/ProteinRunReferences.h>

#include <fstream>
#include <optional>

using namespace std;

namespace OpenMS
{
  namespace
  {
    // !!! Hack: set feature FWHM from meta info entries as
    // long as featureXML doesn't support a width entry.
    // See also hack in BaseFeature::setWidth().
    // Applies to the feature and (recursively) to its subordinates.
    void setWidthFromFWHM(Feature& feature)
    {
      const DataValue fwhm = feature.getMetaValue("FWHM");
      if (fwhm.valueType() == DataValue::DOUBLE_VALUE || fwhm.valueType() == DataValue::INT_VALUE)
      {
        feature.setWidth((double)fwhm);
        feature.setMetaValue("FWHM", fwhm); // setWidth() rounds it to float: keep the value of the file
      }
      for (Feature& subordinate : feature.getSubordinates())
      {
        setWidthFromFWHM(subordinate);
      }
    }
  }

  FeatureXMLFile::FeatureXMLFile() :
    Internal::XMLFile("/SCHEMAS/FeatureXML_1_9.xsd", "1.9")
  {
  }

  FeatureXMLFile::~FeatureXMLFile() = default;

  Size FeatureXMLFile::loadSize(const std::string& filename)
  {
    FeatureMap dummy;
    Internal::FeatureXMLHandler handler(dummy, filename);
    handler.setOptions(options_);
    handler.setSizeOnly(true);
    handler.setLogType(getLogType());
    parse_(filename, &handler);

    return handler.getSize();
  }

  void FeatureXMLFile::load(const std::string& filename, FeatureMap& feature_map)
  {
    feature_map.clear(true);
    //set DocumentIdentifier
    feature_map.setLoadedFileType(filename);
    feature_map.setLoadedFilePath(filename);

    Internal::FeatureXMLHandler handler(feature_map, filename);
    handler.setOptions(options_);
    handler.setLogType(getLogType());
    parse_(filename, &handler);

    // featureXML stores the width only as meta value
    for (Feature& feature : feature_map)
    {
      setWidthFromFWHM(feature);
    }

    // put ranges into defined state
    feature_map.updateRanges();
  }

  void FeatureXMLFile::store(const std::string& filename, const FeatureMap& map)
  {
    // featureXML holds legacy identifications: native identification data is written converted. A map with both is
    // rejected, as its legacy identifications may be stale.
    std::optional<FeatureMap> converted;
    const FeatureMap& feature_map = IdentificationDataConverter::withPeptideIdentifications(map, converted);

    if (!FileHandler::hasValidExtension(filename, FileTypes::FEATUREXML))
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "invalid file extension, expected '" + FileTypes::typeToName(FileTypes::FEATUREXML) + "'");
    }

    // every peptide identification needs its protein identification run, and the proteins of its peptide evidences need
    // to be protein hits of that run (they are referenced there): fail before the file is opened (one pass for both)
    ProteinRunReferences::checkProteinAccessions(feature_map);

    if (Size invalid_unique_ids = feature_map.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId))
    {

      // TODO Take care *outside* that this does not happen.
      // We can detect this here but it is too late to fix the problem;
      // there is no straightforward action to be taken in all cases.
      // Note also that we are given a const reference.
      OPENMS_LOG_INFO << std::string("FeatureXMLHandler::store():  found ") + invalid_unique_ids + " invalid unique ids" << std::endl;
    }

    // This will throw if the unique ids are not unique,
    // so we never create bad files in this respect.
    try
    {
      feature_map.updateUniqueIdToIndex();
    }
    catch (Exception::Postcondition& e)
    {
      OPENMS_LOG_FATAL_ERROR << e.getName() << ' ' << e.what() << std::endl;
      throw;
    }

    Internal::FeatureXMLHandler handler(feature_map, filename);
    handler.setOptions(options_);
    handler.setLogType(getLogType());
    save_(filename, &handler);
  }

  FeatureFileOptions& FeatureXMLFile::getOptions()
  {
    return options_;
  }

  const FeatureFileOptions& FeatureXMLFile::getOptions() const
  {
    return options_;
  }

  void FeatureXMLFile::setOptions(const FeatureFileOptions& options)
  {
    options_ = options;
  }


}
