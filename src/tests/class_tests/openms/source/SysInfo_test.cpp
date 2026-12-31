// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/SYSTEM/SysInfo.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <fstream>
#include <iostream>
#include <iterator>
#include <thread>
#ifdef _OPENMP
  #include <omp.h>
#endif

///////////////////////////

#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>


using namespace OpenMS;


START_TEST(SysInfo, "$Id$")


START_SECTION(std::string bytesToHumanReadable(UInt64 bytes))
{
  TEST_EQUAL(bytesToHumanReadable(   2ull << 00), "2 byte")
  TEST_EQUAL(bytesToHumanReadable(2048ull << 00), "2 KiB")
  TEST_EQUAL(bytesToHumanReadable(2048ull << 10), "2 MiB")
  TEST_EQUAL(bytesToHumanReadable(2048ull << 20), "2 GiB")
  TEST_EQUAL(bytesToHumanReadable(2048ull << 30), "2 TiB")
  TEST_EQUAL(bytesToHumanReadable(2048ull << 40), "2 PiB")
}
END_SECTION

START_SECTION(static bool getProcessMemoryConsumption(size_t& mem_virtual))
{
  size_t first, after, final;
  TEST_EQUAL(SysInfo::getProcessMemoryConsumption(first), true);
  std::cout << "Memory consumed initally: " << first << " KB" << std::endl;

  {
    PeakMap exp;
    MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_5_long.mzML"), exp);

    TEST_EQUAL(SysInfo::getProcessMemoryConsumption(after), true);
    std::cout << "Memory consumed after reading 20 MB mzML : " << after << " KB" << std::endl;

    TEST_EQUAL(after - first > 10000, true)
  }

  TEST_EQUAL(SysInfo::getProcessMemoryConsumption(final), true);
  std::cout << "Memory consumed after release of MSExperiment: " << final << " KB" << std::endl;
  // just for fun. There is probably no guarantee that we get the whole mem back by the memory manager
  // (and indeed, it does not work on all OS's; e.g. on Linux, the page tables will remain in RAM, unless mem pressure is high)
  //TEST_EQUAL(after > final, true)

}
END_SECTION

START_SECTION(static bool getAvailableMemory(size_t& available_kb, std::string& source))
{
  size_t available = 0;
  std::string source;
  TEST_EQUAL(SysInfo::getAvailableMemory(available, source), true)
  std::cout << "Available memory: " << available << " KB from " << source << std::endl;
  TEST_EQUAL(source.empty(), false)
#ifndef OPENMS_WINDOWSPLATFORM
  // a SLURM request of 1 MB is the smallest limit (this process uses more than 1 MB)
  const char* before = std::getenv("SLURM_MEM_PER_NODE");
  const std::string saved = before == nullptr ? "" : before;
  setenv("SLURM_MEM_PER_NODE", "1", 1);
  TEST_EQUAL(SysInfo::getAvailableMemory(available, source), true)
  TEST_EQUAL(available, 0)
  TEST_EQUAL(source.empty(), false)
  if (before == nullptr) { unsetenv("SLURM_MEM_PER_NODE"); }
  else { setenv("SLURM_MEM_PER_NODE", saved.c_str(), 1); }
#endif
}
END_SECTION

START_SECTION(static UInt64 memoryStatWorkingSet(const std::string& text, bool v1, UInt64 usage))
{
  TEST_EQUAL(SysInfo::memoryStatWorkingSet("anon 100\nfile 900\nactive_file 400\ninactive_file 300\nfile_dirty 50\nfile_writeback 25\n", false), 375)
  TEST_EQUAL(SysInfo::memoryStatWorkingSet("total_rss 100\ntotal_cache 900\ntotal_active_file 400\ntotal_inactive_file 300\ntotal_dirty 50\ntotal_writeback 25\n", true), 375)
  TEST_EQUAL(SysInfo::memoryStatWorkingSet("anon 100\nfile 100\nactive_file 300\ninactive_file 300\nfile_dirty 0\nfile_writeback 0\n", false), 0)
  // getAvailableMemory() passes the usage file: a charge outside anon + file (here 300 of 1000) stays counted
  TEST_EQUAL(SysInfo::memoryStatWorkingSet("anon 100\nfile 600\nactive_file 400\ninactive_file 100\nfile_dirty 50\nfile_writeback 0\n", false, 1000), 550)
  TEST_EQUAL(SysInfo::memoryStatWorkingSet("total_rss 100\ntotal_cache 600\ntotal_active_file 400\ntotal_inactive_file 100\ntotal_dirty 50\ntotal_writeback 0\n", true, 1000), 550)
}
END_SECTION

START_SECTION(static UInt getAvailablePhysicalCores())
{
  const UInt cores = SysInfo::getAvailablePhysicalCores();
  std::cout << "Physical cores available: " << cores << " (hardware threads: " << std::thread::hardware_concurrency() << ")" << std::endl;
  TEST_EQUAL(cores >= 1, true)
  // no more cores than hardware threads, where these are known
  TEST_EQUAL(std::thread::hardware_concurrency() == 0 || cores <= std::thread::hardware_concurrency(), true)
  TEST_EQUAL(SysInfo::getAvailablePhysicalCores(), cores) // the same again
}
END_SECTION

START_SECTION(static int ompThreadsOfThisThread())
{
  const int threads = SysInfo::ompThreadsOfThisThread();
  TEST_EQUAL(threads >= 1, true)
  // a number set on another thread stays there
  int other = 0;
  std::thread([&other]() { SysInfo::setOmpThreadsOfThisThread(3); other = SysInfo::ompThreadsOfThisThread(); }).join();
  TEST_EQUAL(other, 3)
  TEST_EQUAL(SysInfo::ompThreadsOfThisThread(), threads)
}
END_SECTION

START_SECTION(static void setOmpThreadsOfThisThread(int threads))
{
  const int threads = SysInfo::ompThreadsOfThisThread();
  SysInfo::setOmpThreadsOfThisThread(2);
  TEST_EQUAL(SysInfo::ompThreadsOfThisThread(), 2)
  SysInfo::setOmpThreadsOfThisThread(0); // back to the runtime's number
  TEST_EQUAL(SysInfo::ompThreadsOfThisThread(), threads)
  SysInfo::setOmpThreadsOfThisThread(-5); // like 0
  TEST_EQUAL(SysInfo::ompThreadsOfThisThread(), threads)
}
END_SECTION

START_SECTION(static bool ompThreadCountIsGlobal())
{
#ifdef _OPENMP
  const int before = omp_get_max_threads();
#endif
  const bool global = SysInfo::ompThreadCountIsGlobal();
  TEST_EQUAL(SysInfo::ompThreadCountIsGlobal(), global) // probed once
#ifdef _OPENMP
  TEST_EQUAL(omp_get_max_threads(), before) // the probe leaves the caller's number as it was
  // what it says is what the runtime does: another thread's number reaches this thread only where the number is global
  std::thread([before]() { omp_set_num_threads(before + 2); }).join();
  TEST_EQUAL(omp_get_max_threads() != before, global)
  omp_set_num_threads(before);
  #if _OPENMP >= 200805
  TEST_EQUAL(global, false) // OpenMP 3.0 runtimes keep the number per thread
  #endif
#else
  TEST_EQUAL(global, false)
#endif
}
END_SECTION

START_SECTION(static bool ompRuntimeIsLLVM())
{
#if defined(KMP_VERSION_MAJOR) // (defined by libomp's omp.h)
  TEST_TRUE(SysInfo::ompRuntimeIsLLVM())
#elif defined(_OPENMP) && defined(__linux__)
  // compiled for libgomp: true only if libomp is loaded (in its place)
  std::ifstream maps("/proc/self/maps");
  const std::string loaded((std::istreambuf_iterator<char>(maps)), std::istreambuf_iterator<char>());
  TEST_FALSE(loaded.empty())
  TEST_EQUAL(SysInfo::ompRuntimeIsLLVM(), loaded.find("/libomp.so") != std::string::npos || loaded.find("/libiomp5.so") != std::string::npos)
#else
  TEST_FALSE(SysInfo::ompRuntimeIsLLVM())
#endif
}
END_SECTION

END_TEST
