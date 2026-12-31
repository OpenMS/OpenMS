// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA
{
  /// A run that the run pool skipped: its index and the RunDataError message.
  struct RunFailure
  {
    std::size_t run = 0;
    std::string reason;
  };

  /// Sets the OpenMP threads of the calling thread (regions without a num_threads clause use them) and restores the
  /// previous number at the end of its scope.
  class ThreadsOfThisThread
  {
  public:
    explicit ThreadsOfThisThread(int threads);
    ~ThreadsOfThisThread();
    ThreadsOfThisThread(const ThreadsOfThisThread&) = delete;
    ThreadsOfThisThread& operator=(const ThreadsOfThisThread&) = delete;

  private:
    int previous_ = 0;
  };

  /**
    @brief Analyses the runs of one call, several at the same time if the cores and the memory of the job permit.

    Each run gets an equal share of @p threads. Its OpenMP regions without a num_threads clause use the share too
    (the worker thread sets its OpenMP threads). Once no run waits, a run can take more threads (threadBudget()). The results do not depend on the number of runs at the same time:
    each run has its own data, and the caller keeps one result slot per run index.

    Automatic number of runs at the same time (parallel_runs = 0):
    - Cores: the cores the process may use (SysInfo::getAvailablePhysicalCores(), the job's affinity and cgroup
      quota), at most @p threads, divided by THREADS_PER_RUN.
    - Memory: the largest run (by input size) runs first and alone. The pool measures the peak memory of the process
      above the memory before that run (its transient peak) and the memory that the run keeps after it ends (its
      result for the cross-run reports). The other runs then share the memory that is still available
      (SysInfo::getAvailableMemory(), or memory_limit_gb): the kept memory of every remaining run is set aside first,
      and each run at the same time needs one transient peak. A measurement of an earlier call (Options::measurement)
      replaces the run alone: all runs share the memory from the start.
    - Before a run starts, the available memory must hold one transient peak. If it does not, the run waits for a
      running run to end (a run starts anyway when no other run is running).

    A RunDataError skips its run, which is returned with its reason. Any other error stops the pool: no new run starts,
    the running runs end, and the first such error propagates.
  */
  class RunPool
  {
  public:
    /// Threads per run for the automatic number of runs. Each run at the same time adds its own extraction peak to
    /// the process. On 16 cores (4 benchmark sets, 6 runs each), 1 run with 16 threads had a 39 to 46 % lower peak
    /// than 2 runs with 8 threads (Orbitrap Astral 34 against 62 GB, timsTOF 65 against 119 GB). With fewer threads per
    /// run the runs finish sooner but use more memory: 12 Orbitrap Astral runs on 48 cores took 2:30 h with 16
    /// threads per run and 2:10 h with 8 (same results). -parallel_runs selects more runs at the same time.
    static constexpr int THREADS_PER_RUN = 16;

    struct Options
    {
      int threads = 1;              ///< The threads for all runs together (-threads).
      int parallel_runs = 0;        ///< Runs at the same time. 0: automatic.
      double memory_limit_gb = 0.0; ///< Memory for the whole process (GB). 0: automatic (SysInfo::getAvailableMemory()).
      /// Process memory now (KB). Default: SysInfo::getProcessMemoryConsumption(). Tests can replace it.
      std::function<std::size_t()> process_memory_kb;
      /// Memory the process may still allocate (KB) and the source of that limit. Default:
      /// SysInfo::getAvailableMemory(). Tests can replace it.
      std::function<bool(std::size_t&, std::string&)> available_memory_kb;
      /// Cores that the process may use. Default: SysInfo::getAvailablePhysicalCores(). Tests can replace it.
      std::function<int()> cores;
      /// Memory of one run measured by an earlier call (for example the first passes, for the cross-run pass), and the
      /// memory measured by this call. The earlier peak is reused only with the same thread share and when the computed
      /// pool size is greater than one. If it holds a transient peak on entry, no run is measured alone. A call that
      /// measures a run writes its measurement here. Null: measure in this call only.
      struct Measurement
      {
        double transient_kb = 0.0; ///< Peak of one run above the process memory before it (0: not measured).
        double kept_kb = 0.0;      ///< Memory one run keeps after it ends.
        int threads = 0;           ///< The threads of the measured run.
      };
      Measurement* measurement = nullptr;
      /// Receives the order in which the runs start (run indices), before the first run starts. Null: not given.
      std::vector<std::size_t>* start_order = nullptr;
      /// Full OpenMP synchronization is available. Tests can replace this decision.
#ifdef _OPENMP
      bool openmp_synchronization = true;
#else
      bool openmp_synchronization = false;
#endif
    };

    /// Called once per run: the run index, its threads, and whether it runs alone (no other run at the same time
    /// during all of its analysis, so it can log directly).
    using Analyze = std::function<void(std::size_t run, int threads, bool alone)>;
    using Log = std::function<void(const std::string&)>;

    /// @p sizes: one input size per run (bytes), to start the largest run first. Empty: input order.
    static std::vector<RunFailure> run(const std::vector<std::uint64_t>& sizes, const Options& options, const Analyze& analyze,
                                       const Log& log = {});

    /// The size of a run input in bytes: a file, or the sum of the files in a directory (a Bruker .d). 0 if unknown.
    static std::uint64_t inputSize(const std::string& path);

    /// The threads the run on the calling pool worker may use from now on, at least @p current: more than its share
    /// once no run waits and fewer runs are running (a lone last run gets every thread). @p current outside a pool.
    static int threadBudget(int current);
  };
}
