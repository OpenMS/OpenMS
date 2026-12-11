// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Marc Sturm, Stephan Aiche$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ProgressLogger.h>

#include <OpenMS/CONCEPT/Macros.h>

#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/SYSTEM/StopWatch.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <iostream>

using namespace std;

namespace OpenMS
{

  class CMDProgressLoggerImpl :
    public ProgressLogger::ProgressLoggerImpl
  {
public:
    void startProgress(const SignedSize begin, const SignedSize end, const std::string& label, const int current_recursion_depth) const override
    {
      begin_ = begin;
      current_ = begin_;
      end_ = end;
      cout << string(2 * current_recursion_depth, ' ') << "Progress of '" << label << "':" << endl;
      stop_watch_.reset();
      stop_watch_.start();
    }

    void setProgress(const SignedSize value, const int current_recursion_depth) const override
    {
      if (begin_ == end_)
      {
        cout << '.' << flush;
      }
      else if (value < begin_ || value > end_)
      {
        cout << "ProgressLogger: Invalid progress value '" << value
             << "'. Should be between '" << begin_ << "' and '" << end_ << "'!" << endl;
      }
      else
      {
        const float pct = static_cast<float>(value - begin_) / static_cast<float>(end_ - begin_) * 100.0f;
        cout << '\r' << string(2 * current_recursion_depth, ' ') << StringUtils::number(pct, 2) << " %               " << flush;
      }
    }
    SignedSize nextProgress() const override
    {
      #pragma omp atomic
      ++current_;
      return current_;
    }

    void endProgress(const int current_recursion_depth, UInt64 bytes_processed) const override
    {
      stop_watch_.stop();
      std::string IO_stats;
      if (bytes_processed)
      {
        IO_stats = " @ " + bytesToHumanReadable(bytes_processed / stop_watch_.getClockTime()) + "/s";
      }
      cout << '\r' << string(2 * current_recursion_depth, ' ') << "-- done [took " << StopWatch::toString(stop_watch_.getCPUTime()) << " (CPU), " << StopWatch::toString(stop_watch_.getClockTime()) << " (Wall)" << IO_stats << "] -- " << endl;
    }

private:
    mutable StopWatch stop_watch_;
    mutable SignedSize begin_{0};
    mutable SignedSize end_{0};
    mutable SignedSize current_{0};
  };

  class NoProgressLoggerImpl :
    public ProgressLogger::ProgressLoggerImpl
  {
public:
    void startProgress(const SignedSize /* begin */, const SignedSize /* end */, const std::string& /* label */, const int /* current_recursion_depth */) const override
    {
    }

    void setProgress(const SignedSize /* value */, const int /* current_recursion_depth */) const override
    {
    }

    SignedSize nextProgress() const override
    {
      return 0;
    }
    
    void endProgress(const int /* current_recursion_depth */, UInt64 /*bytes_processed*/) const override
    {
    }

  };

  // Simple runtime plugin system for GUI progress logger.
  // An external library (e.g., OpenMS_GUI) can set this function to provide a GUI logger.
  // As default, it just uses the NoProgressLoggerImpl.
  MakeGUIProgressLoggerFunc make_gui_progress_logger = 
    []() -> ProgressLogger::ProgressLoggerImpl* { return new NoProgressLoggerImpl(); };

  std::atomic<int> ProgressLogger::recursion_depth_{0};

  namespace
  {
    /// creates the logger implementation for @p type
    ProgressLogger::ProgressLoggerImpl* makeLogger(ProgressLogger::LogType type)
    {
      switch (type)
      {
        case ProgressLogger::CMD:
          return new CMDProgressLoggerImpl();
        case ProgressLogger::GUI:
          return make_gui_progress_logger();
        case ProgressLogger::NONE:
          break;
      }
      return new NoProgressLoggerImpl();
    }
  }

  ProgressLogger::ProgressLogger() :
    type_(NONE),
    last_invoke_(),
    current_logger_(new NoProgressLoggerImpl())
  {
  }

  ProgressLogger::ProgressLogger(const ProgressLogger& other) :
    type_(other.type_),
    last_invoke_(other.last_invoke_),
    current_logger_(makeLogger(other.type_))
  {
  }

  ProgressLogger& ProgressLogger::operator=(const ProgressLogger& other)
  {
    if (&other == this)
    {
      return *this;
    }
    last_invoke_ = other.last_invoke_;
    setLogType(other.type_);
    return *this;
  }

  ProgressLogger::~ProgressLogger() = default;

  void ProgressLogger::setLogType(LogType type) const
  {
    type_ = type;
    current_logger_.reset(); // destroy the old logger before creating the new one
    current_logger_.reset(makeLogger(type));
  }

  void ProgressLogger::setLogger(ProgressLoggerImpl* logger)
  {
    current_logger_.reset(logger);
  }

  ProgressLogger::LogType ProgressLogger::getLogType() const
  {
    return type_;
  }

  void ProgressLogger::startProgress(SignedSize begin, SignedSize end, const std::string& label) const
  {
    OPENMS_PRECONDITION(begin <= end, "ProgressLogger::init : invalid range!");
    last_invoke_ = time(nullptr);
    // the depth is raised after the display started, as before (a display that throws leaves it unchanged)
    current_logger_->startProgress(begin, end, label, recursion_depth_.load());
    recursion_depth_.fetch_add(1);
  }

  void ProgressLogger::setProgress(SignedSize value) const
  {
    // update only if at least 1 second has passed
    const time_t now = time(nullptr);
    if (last_invoke_ == now)
    {
      return;
    }
    last_invoke_ = now;
    current_logger_->setProgress(value, recursion_depth_.load());
  }

  void ProgressLogger::nextProgress() const
  {
    // the throttle is repeated here on purpose: calling the exported setProgress() would not be
    // inlined (PLT call per item) and made this per-item hot path ~25% slower
    const SignedSize p = current_logger_->nextProgress();
    const time_t now = time(nullptr);
    if (last_invoke_ == now)
    {
      return;
    }
    last_invoke_ = now;
    current_logger_->setProgress(p, recursion_depth_.load());
  }

  void ProgressLogger::endProgress(UInt64 bytes_processed) const
  {
    // one less, but not below 0 (as before)
    int depth = recursion_depth_.load();
    while (depth > 0 && !recursion_depth_.compare_exchange_weak(depth, depth - 1)) {}
    current_logger_->endProgress(depth > 0 ? depth - 1 : 0, bytes_processed);
  }

} //namespace OpenMS
