// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/METADATA/MetaInfoInterface.h>

using namespace std;

namespace OpenMS
{
  DefaultParamHandler::DefaultParamHandler(const std::string& name) :
    error_name_(name),
    check_defaults_(true),
    warn_empty_defaults_(true)
  {
  }

  DefaultParamHandler::DefaultParamHandler(const DefaultParamHandler& rhs) = default;

  DefaultParamHandler& DefaultParamHandler::operator=(const DefaultParamHandler& rhs) = default;

  bool DefaultParamHandler::operator==(const DefaultParamHandler& rhs) const
  {
    return param_ == rhs.param_ &&
           defaults_ == rhs.defaults_ &&
           subsections_ == rhs.subsections_ &&
           error_name_ == rhs.error_name_ &&
           check_defaults_ == rhs.check_defaults_ &&
           warn_empty_defaults_ == rhs.warn_empty_defaults_;
  }

  DefaultParamHandler::~DefaultParamHandler() = default;

  void DefaultParamHandler::setParameters(const Param& param)
  {
    //set defaults and apply new parameters
    Param tmp(param);
    tmp.setDefaults(defaults_);
    param_ = tmp;

    if (check_defaults_)
    {
      if (defaults_.empty() && warn_empty_defaults_)
      {
        OPENMS_LOG_WARN << "Warning: No default parameters for DefaultParameterHandler '" << error_name_ << "' specified!" << endl;
      }

      //remove registered subsections
      for (const std::string& subsection : subsections_)
      {
        tmp.removeAll(subsection + ':');
      }

      //check defaults
      tmp.checkDefaults(error_name_, defaults_);
    }

    //do necessary changes to other member variables
    updateMembers_();
  }

  void DefaultParamHandler::defaultsToParam_()
  {
    //check if a description is given for all defaults (only the first missing one is reported)
    for (Param::ParamIterator it = defaults_.begin(); it != defaults_.end(); ++it)
    {
      if (it->description.empty())
      {
        cerr << "Warning: no default parameter description for parameters '" << it.getName() << ",' of DefaultParameterHandler '" << error_name_ << "' given!" << endl;
        break;
      }
    }
    param_.setDefaults(defaults_);
    updateMembers_();
  }

  void DefaultParamHandler::updateMembers_()
  {
  }

  const Param& DefaultParamHandler::getParameters() const
  {
    return param_;
  }

  const Param& DefaultParamHandler::getDefaults() const
  {
    return defaults_;
  }

  const std::string& DefaultParamHandler::getName() const
  {
    return error_name_;
  }

  void DefaultParamHandler::setName(const std::string& name)
  {
    error_name_ = name;
  }

  const std::vector<std::string>& DefaultParamHandler::getSubsections() const
  {
    return subsections_;
  }

  void DefaultParamHandler::writeParametersToMetaValues(const Param& write_this, MetaInfoInterface& write_here, const std::string& prefix)
  {
    std::string key_prefix(prefix);
    if (!key_prefix.empty())
    {
      StringUtils::ensureLastChar(key_prefix, ':');
    }
    for (const Param::ParamEntry& entry : write_this)
    {
      write_here.setMetaValue(key_prefix + entry.name, DataValue(entry.value));
    }
  }

} // namespace OpenMS
