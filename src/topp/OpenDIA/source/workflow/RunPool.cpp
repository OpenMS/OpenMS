// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include "workflow/RunPool.h"

#include "workflow/RunDataError.h"

#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <exception>
#include <filesystem>
#include <mutex>
#include <numeric>
#include <sstream>
#include <thread>

#ifdef _OPENMP
  #include <omp.h>
#endif
#if defined(__GLIBC__)
  #include <malloc.h> // malloc_trim
#endif

namespace OpenMS::OpenDIA
{
  namespace
  {
    std::string gigabytes(double kb)
    {
      std::ostringstream text;
      text.precision(1);
      text << std::fixed << kb / 1024.0 / 1024.0 << " GB";
      return text.str();
    }

    /// Sets the OpenMP threads of the calling thread (regions without a num_threads clause use them) and restores
    /// the previous number at the end of its scope.
    class ThreadsOfThisThread
    {
    public:
      explicit ThreadsOfThisThread(int threads)
      {
        SysInfo::setOmpThreadsOfThisThread(threads);
#ifdef _OPENMP
        if (!SysInfo::ompThreadCountIsGlobal())
        {
          previous_ = omp_get_max_threads();
          omp_set_num_threads(threads);
        }
#endif
      }
      ~ThreadsOfThisThread()
      {
        SysInfo::setOmpThreadsOfThisThread(0);
#ifdef _OPENMP
        if (previous_ > 0) omp_set_num_threads(previous_);
#endif
      }
      ThreadsOfThisThread(const ThreadsOfThisThread&) = delete;
      ThreadsOfThisThread& operator=(const ThreadsOfThisThread&) = delete;

    private:
      int previous_ = 0;
    };

    /// Gives freed heap memory back to the system (glibc keeps it in its arenas otherwise), so that the process
    /// memory shows what the runs keep.
    void releaseFreedMemory()
    {
#if defined(__GLIBC__)
      malloc_trim(0);
#endif
    }

    /// The thread budget of the run on this worker thread (RunPool::threadBudget); null outside a pool worker.
    thread_local const std::function<int()>* worker_budget = nullptr;

    /// Installs @p budget for the calling worker thread for the scope.
    class BudgetOfThisThread
    {
    public:
      explicit BudgetOfThisThread(const std::function<int()>& budget) : previous_(worker_budget) { worker_budget = &budget; }
      ~BudgetOfThisThread() { worker_budget = previous_; }
      BudgetOfThisThread(const BudgetOfThisThread&) = delete;
      BudgetOfThisThread& operator=(const BudgetOfThisThread&) = delete;

    private:
      const std::function<int()>* previous_;
    };
  }

  int RunPool::threadBudget(int current)
  {
    if (worker_budget == nullptr) return current;
    return std::max(current, (*worker_budget)());
  }

  std::uint64_t RunPool::inputSize(const std::string& name)
  {
    namespace fs = std::filesystem;
    const fs::path path = to_path(name);
    std::error_code error;
    if (fs::is_regular_file(path, error)) return fs::file_size(path, error);
    std::uint64_t total = 0;
    if (!fs::is_directory(path, error)) return 0;
    for (fs::recursive_directory_iterator it(path, error), end; !error && it != end; it.increment(error))
    {
      std::error_code size_error;
      if (it->is_regular_file(size_error)) total += it->file_size(size_error);
    }
    return total;
  }

  std::vector<RunFailure> RunPool::run(const std::vector<std::uint64_t>& sizes, const Options& options, const Analyze& analyze,
                                       const Log& log)
  {
    const std::size_t runs = sizes.size();
    std::vector<RunFailure> failures;
    if (runs == 0) return failures;
    const auto say = [&](const std::string& line) { if (log) log(line); };
    const int threads = std::max(1, options.threads);
    const auto process_kb = [&]() -> double
    {
      if (options.process_memory_kb) return static_cast<double>(options.process_memory_kb());
      std::size_t kb = 0;
      SysInfo::getProcessMemoryConsumption(kb);
      return static_cast<double>(kb);
    };
    // Memory the process may still allocate (KB), and the source of the limit.
    const auto available_kb = [&](std::string& source) -> double
    {
      if (options.memory_limit_gb > 0.0)
      {
        source = "-memory_limit";
        return std::max(0.0, options.memory_limit_gb * 1024.0 * 1024.0 - process_kb());
      }
      std::size_t kb = 0;
      const bool known = options.available_memory_kb ? options.available_memory_kb(kb, source) : SysInfo::getAvailableMemory(kb, source);
      if (!known) source = "unknown";
      return known ? static_cast<double>(kb) : -1.0;
    };

    // Order: the largest input first (it measures the memory of a run; with several runs at the same time, the
    // longest runs start first). Input order with one run at a time.
    std::vector<std::size_t> order(runs);
    std::iota(order.begin(), order.end(), 0);
    const auto available_cores = [&]()
    {
      if (options.cores) return options.cores();
      std::vector<int> cpus;
#if defined(_OPENMP) && _OPENMP >= 201511
      for (int place = 0; place < omp_get_num_places(); ++place)
      {
        std::vector<int> ids(static_cast<std::size_t>(std::max(0, omp_get_place_num_procs(place))));
        omp_get_place_proc_ids(place, ids.data());
        cpus.insert(cpus.end(), ids.begin(), ids.end());
      }
#endif
      return static_cast<int>(SysInfo::getAvailablePhysicalCores(cpus));
    };
    const int sizing_cores = std::max(1, std::min(threads, available_cores()));
    const bool automatic_one = options.parallel_runs == 0 && sizing_cores / RunPool::THREADS_PER_RUN <= 1;
    const int explicit_parallel = options.parallel_runs > 0 ? std::min<int>(options.parallel_runs, threads) : 0;
    if (options.openmp_synchronization && explicit_parallel != 1 && !automatic_one)
      std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return sizes[a] > sizes[b]; });

    std::mutex mutex;
    std::condition_variable ended;
    std::vector<std::string> failure_reason(runs);
    std::vector<bool> failed(runs, false);
    std::exception_ptr error;
    std::size_t next = 0, running = 0;
    double transient_kb = 0.0; // the transient peak of one run (0: not measured)
    int measured_threads = 0;

    // One run on the calling thread or a worker. Returns false if it failed with a RunDataError.
    const auto analyzeOne = [&](std::size_t r, int run_threads, bool alone)
    {
      try
      {
        analyze(r, run_threads, alone);
        releaseFreedMemory();
        return true;
      }
      catch (const RunDataError& e)
      {
        releaseFreedMemory();
        std::lock_guard<std::mutex> lock(mutex);
        failed[r] = true;
        failure_reason[r] = e.what();
        return false;
      }
    };

    int parallel = options.parallel_runs > 0 ? std::min<int>(options.parallel_runs, threads) : 0;
    if (!options.openmp_synchronization)
    {
      parallel = 1;
      say("Parallel runs: 1 (OpenMP synchronization is not available)");
    }
    if (parallel == 0)
    {
      // Automatic. Cores first: the cores of the job, at most -threads.
      const int cores = std::max(1, std::min(threads, available_cores()));
      const int by_cores = std::max(1, cores / RunPool::THREADS_PER_RUN);
      const int share = std::max(1, threads / by_cores);
      if (by_cores == 1 || runs == 1)
      {
        parallel = 1;
        say("Parallel runs: 1 (" + std::to_string(cores) + " cores, " + std::to_string(RunPool::THREADS_PER_RUN) + " threads per run)");
      }
      else
      {
        // Sizes the pool from one run's memory: the kept memory of the remaining runs is set aside, and each run at the
        // same time needs one transient peak. Returns the runs and the log line.
        const auto size_by_memory = [&](double kept, std::size_t remaining, const std::string& measured)
        {
          std::string source;
          const double free_kb = available_kb(source);
          int by_memory = by_cores;
          std::string memory_text;
          if (free_kb < 0.0)
          {
            memory_text = "memory limit unknown, set -memory_limit";
          }
          else
          {
            const double room = free_kb - kept * static_cast<double>(remaining);
            by_memory = static_cast<int>(std::clamp(room / transient_kb, 1.0, static_cast<double>(by_cores)));
            memory_text = gigabytes(free_kb) + " available from " + source + ", kept per run " + gigabytes(kept) +
                          ", transient per run " + gigabytes(transient_kb) + measured + ": " + std::to_string(by_memory) + " runs";
            if (source == "free system memory")
              memory_text += " (the machine's free memory: in a container or a job without a visible limit, set -memory_limit)";
          }
          const int runs_now = std::min({by_cores, by_memory, static_cast<int>(remaining)});
          return std::make_pair(runs_now, "Parallel runs: " + std::to_string(runs_now) + " (cores " + std::to_string(cores) + " / " +
                                              std::to_string(RunPool::THREADS_PER_RUN) + " threads per run: " +
                                              std::to_string(by_cores) + " runs; " + memory_text + ")");
        };
        if (options.measurement != nullptr && options.measurement->transient_kb > 0.0 && options.measurement->threads == share)
        {
          // An earlier call measured a run with the same threads. If its peak lets several runs share the memory, none is
          // measured alone: all start at once. Otherwise a run of this call is measured, as without the measurement.
          transient_kb = options.measurement->transient_kb;
          const auto [runs_now, line] = size_by_memory(options.measurement->kept_kb, runs, " (measured before)");
          if (runs_now > 1)
          {
            parallel = runs_now;
            measured_threads = share;
            say(line);
          }
          else
          {
            transient_kb = 0.0;
          }
        }
        // Memory: the largest run alone, with the threads it would get with by_cores runs at the same time. A sampler
        // records the peak of the process. A run that fails with a RunDataError measures nothing: the next run is
        // measured.
        while (next < runs && transient_kb <= 0.0)
        {
          const std::size_t r = order[next++];
          const double before = process_kb();
          std::atomic<bool> done{false};
          std::atomic<double> peak{before};
          std::thread sampler([&]()
          {
            while (!done.load())
            {
              const double now = process_kb();
              double seen = peak.load();
              while (now > seen && !peak.compare_exchange_weak(seen, now)) {}
              std::this_thread::sleep_for(std::chrono::milliseconds(50));
            }
          });
          bool ok = false;
          try
          {
            const ThreadsOfThisThread scope(share);
            ok = analyzeOne(r, share, true);
          }
          catch (...)
          {
            done = true;
            sampler.join();
            throw;
          }
          done = true;
          sampler.join();
          if (!ok) continue;
          // Kept: what the run leaves in memory (its result). Transient: the whole peak above the memory before the
          // run (it includes the kept part, so a run at the same time is counted with both).
          const double kept = std::max(0.0, process_kb() - before);
          const double sampled_peak = peak.load();
          transient_kb = sampled_peak > before ? sampled_peak - before : 0.0;
          if (options.measurement != nullptr && transient_kb > 0.0) *options.measurement = {transient_kb, kept, share};
          const std::size_t remaining = runs - next;
          if (remaining == 0) break;
          if (transient_kb <= 0.0)
          {
            // No peak to divide by: the memory need of a run is not known.
            parallel = 1;
            say("Parallel runs: 1 (no memory peak was sampled; one run at a time)");
            break;
          }
          measured_threads = share;
          const auto [runs_now, line] = size_by_memory(kept, remaining, "");
          parallel = runs_now;
          say(line);
        }
        if (parallel == 0) parallel = by_cores; // every measured run failed: the cores decide
      }
    }
    else
    {
      say("Parallel runs: " + std::to_string(parallel) + " (-parallel_runs)");
    }
    parallel = std::max(1, std::min<int>(parallel, static_cast<int>(runs - std::min(next, runs))));
    // With runs at the same time, a run gets the thread share of the measured run, so its peak is the measured peak.
    const int run_threads = parallel > 1 && measured_threads > 0 ? measured_threads : std::max(1, threads / parallel);
    const bool alone = parallel == 1;
    // With no run waiting, the runs still running share every thread: a lone last run takes them all at its next pass.
    // No other run starts after that, so its larger peak shares the memory with no one. Results do not depend on threads.
    const std::function<int()> budget = [&]()
    {
      std::lock_guard<std::mutex> lock(mutex);
      if (next < runs || running == 0) return run_threads;
      return std::max(run_threads, threads / static_cast<int>(running));
    };

    // Worker k takes the next run in order. A run starts only if the available memory holds one transient peak (when
    // measured), or if no other run is running.
    const auto worker = [&]()
    {
      const ThreadsOfThisThread scope(run_threads);
      const BudgetOfThisThread budget_scope(budget);
      for (;;)
      {
        std::size_t r = 0;
        {
          std::unique_lock<std::mutex> lock(mutex);
          for (;;)
          {
            if (error || next >= runs) return;
            if (running == 0 || transient_kb <= 0.0) break;
            std::string source;
            const double free_kb = available_kb(source);
            if (free_kb < 0.0 || free_kb >= transient_kb * static_cast<double>(running + 1)) break;
            if (log)
            {
              try
              {
                say("Parallel runs: waiting for memory (" + gigabytes(free_kb) + " available, " +
                    gigabytes(transient_kb * static_cast<double>(running + 1)) + " needed)");
              }
              catch (...)
              {
                if (!error) error = std::current_exception();
                ended.notify_all();
                return;
              }
            }
            ended.wait_for(lock, std::chrono::seconds(5));
          }
          r = order[next++];
          ++running;
        }
        try
        {
          analyzeOne(r, run_threads, alone);
        }
        catch (...)
        {
          std::lock_guard<std::mutex> lock(mutex);
          if (!error) error = std::current_exception();
        }
        {
          std::lock_guard<std::mutex> lock(mutex);
          --running;
        }
        ended.notify_all();
      }
    };
    if (parallel == 1)
    {
      worker();
    }
    else
    {
      std::vector<std::thread> workers;
      try
      {
        for (int k = 0; k < parallel; ++k) workers.emplace_back(worker);
      }
      catch (...)
      {
        {
          std::lock_guard<std::mutex> lock(mutex);
          error = std::current_exception();
        }
        ended.notify_all();
        for (auto& w : workers) w.join();
        throw;
      }
      for (auto& w : workers) w.join();
    }
    if (error) std::rethrow_exception(error);
    for (std::size_t r = 0; r < runs; ++r)
      if (failed[r]) failures.push_back({r, failure_reason[r]});
    return failures;
  }
}
