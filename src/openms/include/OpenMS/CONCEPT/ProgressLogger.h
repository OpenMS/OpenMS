// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Marc Sturm, Stephan Aiche $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <atomic>
#include <string>

namespace OpenMS
{

  /**
    @brief Base class for all classes that want to report their progress.

    Per default the progress log is disabled. Use setLogType to enable it.

    Use startProgress, setProgress and endProgress for the actual logging.

    @note All methods are const, so it can be used through a const reference or in const methods as well!
  */
  class OPENMS_DLLAPI ProgressLogger
  {
public:
    /// Constructor
    ProgressLogger();

    /// Destructor
    virtual ~ProgressLogger();

    /// Copy constructor
    ProgressLogger(const ProgressLogger& other);

    /// Assignment Operator
    ProgressLogger& operator=(const ProgressLogger& other);

    /// Possible log types
    enum LogType
    {
      CMD, ///< Command line progress
      GUI, ///< Progress dialog
      NONE ///< No progress logging
    };

    /**
      @brief This class represents an actual implementation of a logger.
    */
    class OPENMS_DLLAPI ProgressLoggerImpl
    {
public:
      virtual void startProgress(const SignedSize begin, const SignedSize end, const std::string& label, const int current_recursion_depth) const = 0;
      virtual void setProgress(const SignedSize value, const int current_recursion_depth) const = 0;
      virtual SignedSize nextProgress() const = 0; //< does not print/show anything; returns current progress
      /// finalize; usually stops the clock and prints a summary; 
      /// You may optionally pass the number of bytes read/written to get a MB/sec estimate
      virtual void endProgress(const int current_recursion_depth, UInt64 bytes_processed = 0) const = 0;

      virtual ~ProgressLoggerImpl() {}
    };

    /// Sets the progress log that should be used. The default type is NONE!
    void setLogType(LogType type) const;

    /// Returns the type of progress log being used.
    LogType getLogType() const;

    /// @brief  Sets the logger to be used for progress logging
    /// @param[in] logger
    void setLogger(ProgressLoggerImpl* logger);

    /**
      @brief Initializes the progress display

      Sets the progress range from @p begin to @p end.
      If @p begin equals @p end, setProgress only indicates that
      the program is still running, but without showing any absolute progress value.

      Sets the label to @p label.

      @note Make sure to call setLogType first!
    */
    void startProgress(SignedSize begin, SignedSize end, const std::string& label) const;

    /// Sets the current progress
    void setProgress(SignedSize value) const;

    /// Ends the progress display
    /// You may optionally pass the number of bytes read/written to get a MB/sec estimate (if -1 or 0, it will be ignored)
    void endProgress(UInt64 bytes_processed = 0) const;

    /// increment progress by 1 (according to range begin-end)
    void nextProgress() const;

protected:
    mutable LogType type_;
    mutable time_t last_invoke_;
    /// nesting depth of the running progress displays, shared by all loggers; atomic: loggers of different threads
    /// (e.g. ProSE's background idXML writer during the next search) start and end displays at the same time
    static std::atomic<int> recursion_depth_;

    /// owned by this object; kept as a raw pointer because the member is part of the protected (SDK) interface
    mutable ProgressLoggerImpl* current_logger_;
  };

  /**
    @brief Starts a progress display of a ProgressLogger and ends it when the scope is left, also when an exception
    is thrown.

    @code
    {
      ProgressScope progress(*this, 0, n, "reading");
      ... // may throw; endProgress() is called in any case
    }
    @endcode

    The logger must outlive the scope.
  */
  class ProgressScope
  {
public:
    /// Calls logger.startProgress(@p begin, @p end, @p label)
    ProgressScope(const ProgressLogger& logger, SignedSize begin, SignedSize end, const std::string& label) :
      logger_(logger)
    {
      logger_.startProgress(begin, end, label);
    }

    /// Calls endProgress() of the logger
    ~ProgressScope() { logger_.endProgress(); }

    ProgressScope(const ProgressScope&) = delete;
    ProgressScope& operator=(const ProgressScope&) = delete;

private:
    const ProgressLogger& logger_;
  };

  // Function pointer for injecting the GUI progress logger implementation
  typedef ProgressLogger::ProgressLoggerImpl* (*MakeGUIProgressLoggerFunc)();
  extern OPENMS_DLLAPI MakeGUIProgressLoggerFunc make_gui_progress_logger;

} // namespace OpenMS

