// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <functional>
#include <iosfwd>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA
{
  /// One line of the log block of a run, with the level it was logged at.
  struct RunLogLine
  {
    enum class Level
    {
      INFO,
      WARN,
      ERROR,
      DEBUG
    };
    Level level = Level::INFO;
    std::string text;
  };

  /**
    @brief While it lives, the libOpenMS log lines of a thread with a RunLogCaptureScope go to that scope's lines.

    Each level that writes to the console now (@p out for info and debug, @p err for warnings and errors) is captured.
    A level without a console sink (for example debug at -debug 0) stays silent. Lines of a thread without a
    RunLogCaptureScope (or with a suspended one) go to the console stream directly.
  */
  class RunLogCapture
  {
  public:
    explicit RunLogCapture(std::ostream& out, std::ostream& err);
    ~RunLogCapture();
    RunLogCapture(const RunLogCapture&) = delete;
    RunLogCapture& operator=(const RunLogCapture&) = delete;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

  /// Captures the log lines of this thread into @p lines while it lives (needs a RunLogCapture).
  class RunLogCaptureScope
  {
  public:
    explicit RunLogCaptureScope(std::vector<RunLogLine>& lines);
    ~RunLogCaptureScope();
    RunLogCaptureScope(const RunLogCaptureScope&) = delete;
    RunLogCaptureScope& operator=(const RunLogCaptureScope&) = delete;

  private:
    std::vector<RunLogLine>* previous_;
  };

  /// Log lines of this thread go to the console again while it lives (for live progress lines of a captured run).
  class SuspendRunLogCapture
  {
  public:
    SuspendRunLogCapture();
    ~SuspendRunLogCapture();
    SuspendRunLogCapture(const SuspendRunLogCapture&) = delete;
    SuspendRunLogCapture& operator=(const SuspendRunLogCapture&) = delete;

  private:
    std::vector<RunLogLine>* previous_;
  };

  /// Prints the log blocks of parallel runs in the order in which the runs started.
  class OrderedRunBlocks
  {
  public:
    using Print = std::function<void(const std::vector<RunLogLine>&)>;

    /// The sequence number of a run that starts now.
    std::size_t start();

    /// Stores the block of @p sequence and prints every block that is next in start order. It does not wait, so the
    /// worker can start its next run while an earlier-started run is still running.
    void finish(std::size_t sequence, std::vector<RunLogLine> lines, const Print& print);

  private:
    std::mutex mutex_;
    std::map<std::size_t, std::vector<RunLogLine>> done_;
    std::size_t next_sequence_ = 0;
    std::size_t printed_sequence_ = 0;
  };
}  // namespace OpenMS::OpenDIA
