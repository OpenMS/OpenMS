// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <workflow/RunLog.h>

#include <OpenMS/CONCEPT/LogStream.h>

#include <ostream>
#include <streambuf>

namespace OpenMS::OpenDIA
{
  namespace
  {
    thread_local std::vector<RunLogLine>* current_run_log_ = nullptr;

    /// Sink of one log level: a complete line of a thread with a capture scope goes to the scope's lines, any other
    /// line to the console stream.
    class RunLogStreamBuf final : public std::streambuf
    {
    public:
      RunLogStreamBuf(std::ostream& console, RunLogLine::Level level) : console_(console), level_(level) {}

      int sync() override
      {
        std::lock_guard<std::mutex> lock(mutex_);
        if (text_.empty()) return 0;
        if (current_run_log_ != nullptr)
        {
          if (text_.back() == '\n') text_.pop_back();
          if (!text_.empty() && text_.back() == '\r') text_.pop_back();
          current_run_log_->push_back({level_, text_});
        }
        else
        {
          console_ << text_ << std::flush;
        }
        text_.clear();
        return 0;
      }

      int_type overflow(int_type c = traits_type::eof()) override
      {
        std::lock_guard<std::mutex> lock(mutex_);
        if (c != traits_type::eof()) text_.push_back(static_cast<char>(c));
        return c;
      }

      std::streamsize xsputn(const char* s, std::streamsize count) override
      {
        std::lock_guard<std::mutex> lock(mutex_);
        text_.append(s, static_cast<std::size_t>(count));
        return count;
      }

    private:
      std::ostream& console_;
      RunLogLine::Level level_;
      std::mutex mutex_;
      std::string text_;
    };

    /// Writes the incomplete lines of this thread's log streams and forgets their repeated-line caches.
    void flushThreadLogs()
    {
      getThreadLocalLogInfo().flushIncomplete();
      getThreadLocalLogWarn().flushIncomplete();
      getThreadLocalLogError().flushIncomplete();
      getThreadLocalLogFatal().flushIncomplete();
      getThreadLocalLogDebug().flushIncomplete();
    }
  }  // namespace

  struct RunLogCapture::Impl
  {
    Impl(std::ostream& out, std::ostream& err)
      : info(out, RunLogLine::Level::INFO), warn(err, RunLogLine::Level::WARN), error(err, RunLogLine::Level::ERROR),
        fatal(err, RunLogLine::Level::ERROR), debug(out, RunLogLine::Level::DEBUG),
        info_stream(&info), warn_stream(&warn), error_stream(&error), fatal_stream(&fatal), debug_stream(&debug)
    {
      try
      {
        capture(getGlobalLogInfo(), out, info_stream);
        capture(getGlobalLogWarn(), err, warn_stream);
        capture(getGlobalLogError(), err, error_stream);
        capture(getGlobalLogFatal(), err, fatal_stream);
        capture(getGlobalLogDebug(), out, debug_stream);
      }
      catch (...)
      {
        release();
        throw;
      }
    }

    ~Impl() { release(); }

    void capture(Logger::LogStream& log, std::ostream& console, std::ostream& sink)
    {
      if (!log.hasStream(console)) return;
      // Record first, so that a failure below still removes what was inserted.
      guards.emplace_back(std::make_unique<Logger::LogSinkGuard>(log, console));
      inserted.emplace_back(&log, &sink);
      log.insert(sink);
    }

    void release()
    {
      for (const auto& [log, sink] : inserted) log->remove(*sink);
      inserted.clear();
      guards.clear();
    }

    RunLogStreamBuf info, warn, error, fatal, debug;
    std::ostream info_stream, warn_stream, error_stream, fatal_stream, debug_stream;
    std::vector<std::unique_ptr<Logger::LogSinkGuard>> guards;
    std::vector<std::pair<Logger::LogStream*, std::ostream*>> inserted;
  };

  RunLogCapture::RunLogCapture(std::ostream& out, std::ostream& err) : impl_(std::make_unique<Impl>(out, err)) {}

  RunLogCapture::~RunLogCapture() = default;

  RunLogCaptureScope::RunLogCaptureScope(std::vector<RunLogLine>& lines) : previous_(current_run_log_)
  {
    flushThreadLogs();
    current_run_log_ = &lines;
  }

  RunLogCaptureScope::~RunLogCaptureScope()
  {
    flushThreadLogs();
    getThreadLocalLogInfo()->clearCache();
    getThreadLocalLogWarn()->clearCache();
    getThreadLocalLogError()->clearCache();
    getThreadLocalLogFatal()->clearCache();
    getThreadLocalLogDebug()->clearCache();
    current_run_log_ = previous_;
  }

  SuspendRunLogCapture::SuspendRunLogCapture() : previous_(current_run_log_)
  {
    flushThreadLogs(); // what the run logged so far stays in its block
    current_run_log_ = nullptr;
  }

  SuspendRunLogCapture::~SuspendRunLogCapture()
  {
    flushThreadLogs(); // what was logged while suspended goes to the console
    current_run_log_ = previous_;
  }

  std::size_t OrderedRunBlocks::start()
  {
    std::lock_guard<std::mutex> lock(mutex_);
    return next_sequence_++;
  }

  void OrderedRunBlocks::finish(std::size_t sequence, std::vector<RunLogLine> lines, const Print& print)
  {
    std::lock_guard<std::mutex> lock(mutex_);
    done_.emplace(sequence, std::move(lines));
    for (auto it = done_.find(printed_sequence_); it != done_.end(); it = done_.find(printed_sequence_))
    {
      print(it->second);
      done_.erase(it);
      ++printed_sequence_;
    }
  }
}  // namespace OpenMS::OpenDIA
