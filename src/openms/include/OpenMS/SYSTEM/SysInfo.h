// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <limits>
#include <string>
#include <vector>

namespace OpenMS
{

  /// convert bytes to a human readable unit (TiB, GiB, MiB, KiB), e.g. "45.34 MiB"
  OPENMS_DLLAPI std::string bytesToHumanReadable(UInt64 bytes);

	/**
	@brief Some functions to get system information

	Supports current memory and peak memory consumption.

	*/
	class OPENMS_DLLAPI SysInfo
	{
		public:
			/// Get memory consumption in KiloBytes (KB)
      /// On Windows, this is equivalent to 'Peak Working Set (Memory)' in Task Manager.
      /// On other OS this might be very unreliable, depending on operating system and kernel version.
      ///
			/// @param[out] mem_virtual Total virtual memory currently allocated by this process
			/// @return True on success, false otherwise. If false is returned, then @p mem_virtual is set to 0.
			static bool getProcessMemoryConsumption(size_t& mem_virtual);
  
      /// Get peak memory consumption in KiloBytes (KB)
      /// On Windows, this is equivalent to 'Working Set (Memory)' in Task Manager.
      /// On other OS this might be very unreliable, depending on operating system and kernel version.
      ///
      /// @param[out] mem_virtual Total virtual memory allocated by this process
      /// @return True on success, false otherwise. If false is returned, then @p mem_virtual is set to 0.
      static bool getProcessPeakMemoryConsumption(size_t& mem_virtual);

      /**
        @brief Get currently available physical system memory in KiloBytes (KB).

        On Linux this prefers MemAvailable from /proc/meminfo so file-system
        cache that can be reclaimed by the kernel is counted as available.

        @param[out] mem_available Available physical system memory
        @return True on success, false otherwise. If false is returned, then @p mem_available is set to 0.
      */
      static bool getFreeSystemMemory(size_t& mem_available);

      /**
        @brief Memory in KiloBytes (KB) that this process may still allocate: the smallest of the known limits

        The limits are: the free system memory (getFreeSystemMemory()); on Linux, the memory limit of the cgroup of the
        process and of every cgroup above it that a mount shows (cgroup v2 memory.max, v1 memory.limit_in_bytes) minus
        its working set (the usage without the inactive file cache); SLURM's memory request (SLURM_MEM_PER_NODE, or
        SLURM_MEM_PER_CPU x SLURM_CPUS_ON_NODE, in MB) minus the memory of this process. A batch scheduler sets its
        limit on the job, which is often a cgroup above the cgroup of the task. A container can hide the cgroups and the
        job environment: then only the free system memory, which is the node's, is left (see @p source).

        @param[out] available_kb The smallest limit
        @param[out] source Which limit it is ("free system memory", "cgroup v2 <directory>", "cgroup v1 <directory>",
                    "SLURM_MEM_PER_NODE", "SLURM_MEM_PER_CPU x SLURM_CPUS_ON_NODE"), empty on failure
        @return True on success, false otherwise (then @p available_kb is 0)
      */
    static bool getAvailableMemory(size_t& available_kb, std::string& source);
    /**
      @brief Returns the cgroup working set in bytes: @p usage (memory.current or memory.usage_in_bytes) minus the clean
      file cache of the memory.stat @p text (active and inactive file pages that are not dirty or under writeback).

      Without @p usage, the usage is the anonymous plus file memory of @p text. getAvailableMemory() passes the usage
      file, so charges outside anonymous and file memory (for example kernel memory) stay counted.
    */
    static UInt64 memoryStatWorkingSet(const std::string& text, bool v1, UInt64 usage = std::numeric_limits<UInt64>::max());

      /// `@brief` Get the current process ID
      ///
      /// `@return` The process ID of the current process
      static Int64 getProcessId();

      /**
        @brief The number of physical cores the process may run on (at least 1).

        Counts cores, not their hardware threads (SMT), which std::thread::hardware_concurrency() and
        omp_get_num_procs() count. On Linux: the cores of the CPUs in the affinity mask of the calling thread (taskset,
        cpusets), or of @p cpus if given (e.g. the CPUs of the OpenMP places, if the OpenMP runtime has bound the
        calling thread already), at most the CPU quota of the cgroup of the process and of those above it as far as
        visible (cgroup v2 cpu.max, rounded up). On macOS: hw.physicalcpu. On Windows: the cores of the processors in
        the affinity mask of the process, in the processor group of the calling thread. Falls back to the hardware
        threads where this cannot be found out.

        @param[in] cpus Linux only: the logical CPUs (numbers as in /sys/devices/system/cpu) to count the cores of instead
                    of those of the affinity mask
      */
      static UInt getAvailablePhysicalCores(const std::vector<int>& cpus = {});

      /**
        @brief The OpenMP threads for the parallel regions that the calling thread starts

        omp_get_max_threads(), unless a number was set for this thread with setOmpThreadsOfThisThread(): a helper
        thread of a tool sets its share there when the OpenMP runtime keeps one number of threads for the whole
        process (MSVC's vcomp: omp_set_num_threads() by any thread sets it for every thread), where it must not call
        omp_set_num_threads(). Library code that sizes a team itself (e.g. with a num_threads clause) reads this instead
        of omp_get_max_threads(). Without OpenMP: 1.
      */
      static int ompThreadsOfThisThread();

      /**
        @brief Sets the OpenMP threads that ompThreadsOfThisThread() reports for the calling thread (0: omp_get_max_threads() again)
      */
      static void setOmpThreadsOfThisThread(int threads);

      /**
        @brief Whether the OpenMP runtime keeps one process-wide number of threads

        With MSVC's OpenMP 2.0 runtime (vcomp) omp_set_num_threads() by any thread sets the number for every thread;
        the OpenMP 3.0 runtimes (libgomp, LLVM's libomp, also MSVC's /openmp:llvm) keep one per thread. Code that runs
        OpenMP on helper threads must not call omp_set_num_threads() there on such a runtime (it would change the
        number of the main thread too); it sets its share with setOmpThreadsOfThisThread() instead.
        Probed once, on the first call: a thread sets another number and the caller checks its own, then sets it back.
        Without OpenMP: false.
      */
      static bool ompThreadCountIsGlobal();

      /**
        @brief Whether OpenMP runs on LLVM's runtime (libomp, or Intel's libiomp5, which is built from the same code)

        True for a build with Clang (as on macOS), and for a build with GCC if the process has libomp loaded: conda
        environments can put it in the place of libgomp (as those with PyTorch or MKL do). A process with both runtimes
        counts as one with libomp. Without OpenMP: false.

        In this runtime, a thread that created OpenMP tasks must not end while other OpenMP threads go on: they still
        use the memory of its tasks (see ProSEAlgorithm.cpp).
      */
      static bool ompRuntimeIsLLVM();

      /**
        @brief A convenience class to report either absolute or delta (between two timepoints) RAM usage

        Working RAM and Peak RAM usage are recorded at two time points ('before' and 'after').
        @note Peak RAM is only supported on WindowsOS; other OS will only report Working RAM usage
        
        When constructed, MemUsage automatically queries the present RAM usage (first timepoint), i.e. calls @ref before().
        Data for the second timepoint can be recorded using @ref after().

        @ref delta() reports the difference between the timepoints (before -> after);
        @ref usage() reports only the second timepoint's absolute value (after).

        When @ref delta() or @ref usage() are called, and the second timepoint is not recorded yet, this will be done internally.

      */
      struct OPENMS_DLLAPI MemUsage
      {
        size_t mem_before, mem_before_peak, mem_after, mem_after_peak;

        /// C'tor, calls @ref before() automatically
        MemUsage();

        /// forget all data (you need to call @ref before() again)
        void reset();
        /// record data for the first timepoint
        void before();
        /// record data for the second timepoint
        void after();
        /// get difference in memory usage between the two timepoints
        /// @ref after() will be called unless it was called earlier
        std::string delta(const std::string& event = "delta");

        /// get current memory usage (i.e. 'after')
        /// @ref after() will be called unless it was called earlier
        std::string usage();

      private:
        // convert difference to string
        std::string diff_str_(size_t mem_before, size_t mem_after);

      };
  };
}
