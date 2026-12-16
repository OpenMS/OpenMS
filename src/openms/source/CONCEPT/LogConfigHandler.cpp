// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Stephan Aiche$
// --------------------------------------------------------------------------

#include <iostream>
#include <algorithm>

#include <OpenMS/CONCEPT/LogConfigHandler.h>
#include <OpenMS/DATASTRUCTURES/ParamValue.h>

using std::cout;
using std::cerr;
using std::endl;

namespace OpenMS
{
  std::string LogConfigHandler::PARAM_NAME = "log";
  
  namespace 
  {
    // Order of log levels from lowest to highest priority
    const std::vector<std::string> LOG_LEVELS = {"DEBUG", "INFO", "WARNING", "ERROR", "FATAL_ERROR"};

    /// Returns std::cout or std::cerr for the stream names "cout" and "cerr", nullptr for all other (StreamHandler) streams
    std::ostream* getStdStreamByName(const std::string& stream_name)
    {
      if (stream_name == "cout") return &cout;
      if (stream_name == "cerr") return &cerr;
      return nullptr;
    }

    /// Appends the StreamHandler stream @p stream to @p log, prefixing every line with the time
    void insertWithPrefix(Logger::LogStream& log, std::ostream& stream)
    {
      log.insert(stream);
      log.setPrefix(stream, "[%S] ");
    }

    void printStreamConfig(std::ostream & os, const std::string & name, const std::set<std::string> & stream_names, const std::map<std::string, StreamHandler::StreamType> & stream_type_map)
    {
      os << name << endl;
      for (const std::string& stream_name : stream_names)
      {
        os << "->" << "\t" << stream_name;
        // append stream type; cout and cerr are not managed by the StreamHandler, hence have no type
        const auto type_it = stream_type_map.find(stream_name);
        if (type_it != stream_type_map.end())
        {
          os << " (" << (type_it->second == StreamHandler::STRING ? "STRINGSTREAM" : "FILE") << ")";
        }
        os << std::endl;
      }
    }
  }

  LogConfigHandler::LogConfigHandler()
  {
    // add default configuration: the initial destinations of the global streams (see LogStream.cpp), and
    // std::cout for debug output, which setLogLevel("DEBUG") enables
    fatal_streams_.insert("cerr");
    error_streams_.insert("cerr");
    warn_streams_.insert("cerr");

    info_streams_.insert("cout");
    debug_streams_.insert("cout");
  }

  LogConfigHandler::LogConfigHandler(const LogConfigHandler & other) = default;

  LogConfigHandler::~LogConfigHandler() = default;

  LogConfigHandler & LogConfigHandler::operator=(const LogConfigHandler & source) = default;

  Param LogConfigHandler::parse(const StringList & settings)
  {
    Param p;
    std::vector<std::string> commands;
    commands.reserve(settings.size());
    for (const std::string& setting : settings)
    {
      // split by " " to get all keywords
      StringList l;
      StringUtils::split(setting, ' ', l, true);

      if (l.size() < 2 || l.size() > 3)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, setting, "Error while parsing logger config. Setting can only have 2 or 3 arguments.");
      }

      // we parse a command line here, so we append a FILE to each of the arguments
      // to indicate, that all of these streams are FILE streams
      // for cout/cerr the type parameter is ignored
      commands.push_back(setting + " FILE");
    }

    p.setValue(LogConfigHandler::PARAM_NAME, commands, "List of all settings that should be applied to the current Logging Configuration");

    return p;
  }

  void LogConfigHandler::configure(const Param & param)
  {
    for (const std::string& configuration : param.getValue(LogConfigHandler::PARAM_NAME).toStringVector())
    {
      // split by " " to get the commands
      StringList commands;
      StringUtils::split(configuration, ' ', commands, true);

      Logger::LogStream & log = getLogStreamByName_(commands[0]);
      std::set<std::string> & config_set = getConfigSetByName_(commands[0]);

      // convenience variables
      const std::string & command = commands[1];

      // identify action
      if (command == "add" || command == "remove")
      {
        const std::string & stream_name = commands[2];
        std::ostream * std_stream = getStdStreamByName(stream_name);

        if (std_stream == nullptr && commands.size() <= 3) // write error to cerr and not a LogStream (because we're just configuring it...)
        {
          std::cerr << "Error during configuring logging: the command '" << configuration << "' requires 4 entries but has only " << commands.size() << "\n";
          continue;
        }

        if (command == "add")
        {
          // add the stream given by the 3rd argument to the defined log
          if (std_stream != nullptr)
          {
            log.insert(*std_stream);
          }
          else
          {
            StreamHandler::StreamType type = getStreamTypeByName_(commands[3]);

            // check if a stream with the same name, but different type was already registered
            auto existing = stream_type_map_.find(stream_name);
            if (existing != stream_type_map_.end() && existing->second != type)
            {
              throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "A stream with the same name but different type was already registered.");
            }

            if (!STREAM_HANDLER.registerStream(type, stream_name))
            {
              // operation failed
              throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_name);
            }

            insertWithPrefix(log, STREAM_HANDLER.getStream(type, stream_name));

            stream_type_map_[stream_name] = type;
          }

          // register the stream internally, so that the LogConfigHandler knows
          // which streams were added
          config_set.insert(stream_name);
        }
        else // remove
        {
          // remove the stream given by the 3rd argument from the defined log
          if (std_stream != nullptr)
          {
            log.remove(*std_stream);
          }
          else
          {
            StreamHandler::StreamType type = getStreamTypeByName_(commands[3]);

            // it is a file, get the ostream from the StreamHandler
            if (STREAM_HANDLER.hasStream(type, stream_name))
            {
              log.remove(STREAM_HANDLER.getStream(type, stream_name));
              STREAM_HANDLER.unregisterStream(type, stream_name);
            }
          }
          // unregister the stream internally, so that the LogConfigHandler knows
          // which streams were added
          config_set.erase(stream_name);

          // remove the type from the stream_type_map if there is no
          // stream referencing it anymore
          auto type_it = stream_type_map_.try_emplace(stream_name).first;
          if (!STREAM_HANDLER.hasStream(type_it->second, stream_name))
          {
            stream_type_map_.erase(type_it);
          }
        }
      }
      else if (command == "clear")
      {
        // remove all streams from the given log
        for (const std::string & stream_name : config_set)
        {
          if (std::ostream * std_stream = getStdStreamByName(stream_name))
          {
            log.remove(*std_stream);
          }
          else // handle the file streams
          {
            auto type_it = stream_type_map_.try_emplace(stream_name).first;
            log.remove(STREAM_HANDLER.getStream(type_it->second, stream_name));
            STREAM_HANDLER.unregisterStream(type_it->second, stream_name);

            // remove the type from the stream_type_map if there is no
            // stream referencing it anymore
            if (!STREAM_HANDLER.hasStream(type_it->second, stream_name))
            {
              stream_type_map_.erase(type_it);
            }
          }
        }

        // clean the set
        config_set.clear();
      }
    }
  }

  void LogConfigHandler::setLogLevel(const std::string & log_level)
  {
    // Special case: "NONE" means disable all logging
    if (log_level == "NONE")
    {
      for (const auto& lvl : LOG_LEVELS)
      {
        getLogStreamByName_(lvl).removeAllStreams();
      }
      return;
    }
    
    // Find the index of the target log level
    auto target_it = std::find(LOG_LEVELS.begin(), LOG_LEVELS.end(), log_level);
    if (target_it == LOG_LEVELS.end())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
                                       "Invalid log level '" + log_level + "'. Valid levels are: DEBUG, INFO, WARNING, ERROR, FATAL_ERROR, NONE");
    }
    
    // Remove streams from all levels below the target level
    for (auto it = LOG_LEVELS.begin(); it != target_it; ++it)
    {
      getLogStreamByName_(*it).removeAllStreams();
    }
    
    // Restore configured streams for the target level and all levels above it
    for (auto it = target_it; it != LOG_LEVELS.end(); ++it)
    {
      Logger::LogStream& log = getLogStreamByName_(*it);
      
      // First, remove all current streams
      log.removeAllStreams();
      
      // Then add back the configured streams
      for (const std::string& stream_name : getConfigSetByName_(*it))
      {
        if (std::ostream* std_stream = getStdStreamByName(stream_name))
        {
          log.insert(*std_stream);
          continue;
        }
        // Handle file/string streams from StreamHandler
        auto type_it = stream_type_map_.find(stream_name);
        if (type_it != stream_type_map_.end() && STREAM_HANDLER.hasStream(type_it->second, stream_name))
        {
          insertWithPrefix(log, STREAM_HANDLER.getStream(type_it->second, stream_name));
        }
      }
    }
  }

  Logger::LogStream & LogConfigHandler::getLogStreamByName_(const std::string & stream_name)
  {
    if (stream_name == "DEBUG") return getGlobalLogDebug();
    if (stream_name == "INFO") return getGlobalLogInfo();
    if (stream_name == "WARNING") return getGlobalLogWarn();
    if (stream_name == "ERROR") return getGlobalLogError();
    if (stream_name == "FATAL_ERROR") return getGlobalLogFatal();
    throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_name);
  }

  std::set<std::string> & LogConfigHandler::getConfigSetByName_(const std::string & stream_type)
  {
    if (stream_type == "DEBUG") return debug_streams_;
    if (stream_type == "INFO") return info_streams_;
    if (stream_type == "WARNING") return warn_streams_;
    if (stream_type == "ERROR") return error_streams_;
    if (stream_type == "FATAL_ERROR") return fatal_streams_;
    throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_type);
  }

  std::ostream & LogConfigHandler::getStream(const std::string & name)
  {
    auto it = stream_type_map_.find(name);
    if (it == stream_type_map_.end())
    {
      // there is no stream with this name
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "There is no stream with the given name.");
    }
    return STREAM_HANDLER.getStream(it->second, name);
  }

  StreamHandler::StreamType LogConfigHandler::getStreamTypeByName_(const std::string & stream_type)
  {
    if (stream_type == "FILE") return StreamHandler::FILE;
    if (stream_type == "STRING") return StreamHandler::STRING;
    // unsupported log type
    throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The log type " + stream_type + " is not supported");
  }

  std::ostream & operator<<(std::ostream & os, LogConfigHandler const & lch)
  {
    printStreamConfig(os, "OPENMS_LOG_DEBUG", lch.debug_streams_, lch.stream_type_map_);
    printStreamConfig(os, "OPENMS_LOG_INFO", lch.info_streams_, lch.stream_type_map_);
    printStreamConfig(os, "OPENMS_LOG_WARN", lch.warn_streams_, lch.stream_type_map_);
    printStreamConfig(os, "OPENMS_LOG_ERROR", lch.error_streams_, lch.stream_type_map_);
    printStreamConfig(os, "OPENMS_LOG_FATAL_ERROR", lch.fatal_streams_, lch.stream_type_map_);

    return os;
  }

  LogConfigHandler * LogConfigHandler::instance_ = nullptr;

  LogConfigHandler * LogConfigHandler::getInstance()
  {
    if (LogConfigHandler::instance_ == nullptr)
    {
      LogConfigHandler::instance_ = new LogConfigHandler();
    }
    return LogConfigHandler::instance_;
  }

} // end namespace OpenMS
