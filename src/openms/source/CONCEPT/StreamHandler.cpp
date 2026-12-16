// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Stephan Aiche$
// --------------------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <sstream>

#include <OpenMS/CONCEPT/StreamHandler.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/CONCEPT/LogStream.h>

using std::ostream;

using std::ios_base;
using std::ostringstream;
using std::ofstream;

namespace OpenMS
{
  StreamHandler::StreamHandler() = default;

  StreamHandler::StreamHandler(const StreamHandler & source) = default;

  StreamHandler::~StreamHandler()
  {
    // close all associated streams
    for (const auto& [name, stream_pointer] : name_to_stream_map_)
    {
      // Remove it from the global log streams first (e.g. added by LogConfigHandler): they are never destroyed, and
      // threads that still log, e.g. while STREAM_HANDLER is destroyed at exit, must not write to the deleted stream.
      for (Logger::LogStream* log : {&getGlobalLogFatal(), &getGlobalLogError(), &getGlobalLogWarn(), &getGlobalLogInfo(), &getGlobalLogDebug()})
      {
        log->remove(*stream_pointer);
      }
      delete stream_pointer; // the virtual destructor also closes file streams
    }
  }

  StreamHandler & StreamHandler::operator=(const StreamHandler & source) = default;

  ostream & StreamHandler::getStream(StreamType const type, const std::string & stream_name)
  {
    if (!hasStream(type, stream_name))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_name);
    }
    return *name_to_stream_map_.at(stream_name);
  }

  ostream * StreamHandler::createStream_(const StreamType type, const std::string & stream_name)
  {
    if (type == STRING)
    {
      return new ostringstream();
    }
    return new ofstream(to_path(File::absolutePath(stream_name)), ios_base::app);
  }

  Int StreamHandler::registerStream(StreamType const type, const std::string & stream_name)
  {
    Int state = 1;
    if (!name_to_stream_map_.contains(stream_name)) // this is an unknown stream .. register
    {
      // create the stream before adding any entry: createStream_() can throw (e.g. when a relative path cannot be
      // resolved), and the registry must then stay unchanged
      ostream* stream_pointer = createStream_(type, stream_name);

      // check stream: do not register a stream that could not be created (e.g. a file that cannot be opened)
      if (stream_pointer->fail())
      {
        delete stream_pointer;
        return 0; // indicate that something went wrong while creating this stream
      }
      name_to_stream_map_[stream_name] = stream_pointer;
      name_to_type_map_[stream_name] = type;
      name_to_counter_map_[stream_name] = 1;
    }
    else
    {
      // check type consistency
      if (name_to_type_map_.at(stream_name) != type)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "This stream was already registered with a different type.");
      }
      ++name_to_counter_map_.at(stream_name);
    }

    return state;
  }

  bool StreamHandler::hasStream(const StreamType type, const std::string & stream_name)
  {
    // all maps share the same keys
    auto it = name_to_type_map_.find(stream_name);
    return it != name_to_type_map_.end() && it->second == type;
  }

  void StreamHandler::unregisterStream([[maybe_unused]] StreamType const type, const std::string & stream_name)
  {
    auto stream_it = name_to_stream_map_.find(stream_name);
    if (stream_it == name_to_stream_map_.end()) // check if we know this stream
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_name);
    }

    // if there are still references left to this stream just decrease the number of references
    Size & counter = name_to_counter_map_.at(stream_name);
    if (counter > 1)
    {
      --counter;
      return;
    }

    // otherwise delete the stream (the virtual destructor also closes file streams)
    // and remove its entry from the local registry
    delete stream_it->second;
    name_to_stream_map_.erase(stream_it);
    name_to_counter_map_.erase(stream_name);
    name_to_type_map_.erase(stream_name);
  }

  std::ostream & operator<<(std::ostream & os, StreamHandler const & stream_handler)
  {
    for (const auto& [name, stream_pointer] : stream_handler.name_to_stream_map_)
    {
      os << "[" << name << "] of type"
         << (stream_handler.name_to_type_map_.at(name) == StreamHandler::FILE ? " FILE" : " STRING")
         << " #" << stream_handler.name_to_counter_map_.at(name) << " " << stream_pointer << std::endl;
    }
    return os;
  }

} // end namespace OpenMS
