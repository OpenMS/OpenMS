// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/SYSTEM/SysInfo.h>

#ifdef _OPENMP
  #include <omp.h>
#endif

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <thread>
#include <vector>

#ifdef OPENMS_WINDOWSPLATFORM
  #include "windows.h"
  #include "psapi.h"
  #include <process.h>  // for _getpid()
#elif __APPLE__
  #include <mach/mach.h>
  #include <mach/mach_host.h>
  #include <mach/mach_init.h>
  #include <sys/sysctl.h> // sysctlbyname()
  #include <unistd.h>   // for getpid()
#else
  #define OMS_USELINUXMEMORYPLATFORM
  #include <cstdio>
  #include <unistd.h>
  #ifdef OPENMS_HAS_SYS_RESOURCE_H
    #include <sys/resource.h> // for rusage
  #endif
  #ifdef __linux__
    #include <sched.h> // sched_getaffinity()
  #endif
#endif

namespace OpenMS
{

  std::string bytesToHumanReadable(UInt64 bytes)
  {
    std::array units {"byte", "KiB", "MiB", "GiB", "TiB", "PiB"};

    const int divisor = 1024;
    double db = double(bytes);
    for (const auto u : units)
    {
      if (db < divisor)
      {
        std::stringstream ss;
        ss << std::setprecision(4) /* 4 digits overall, i.e. 1000 or 1.456 */ << db << ' ' << u;
        return ss.str();
      }
      db /= divisor;
    }
    // wow ... you made it here...
    return std::string("Congrats. That's a lot of bytes: ") + std::to_string(bytes);
  }

#ifdef OMS_USELINUXMEMORYPLATFORM
  // see http://stackoverflow.com/questions/1558402/memory-usage-of-current-process-in-c
  typedef struct {
      long size,resident,share,text,lib,data,dt;
  } statm_t;

  bool read_off_memory_status_linux(statm_t& result)
  {
    const char* statm_path = "/proc/self/statm";

    FILE *f = fopen(statm_path,"r");
    if (!f)
    {
      return false;
    }

    // get 'data size (heap + stack)'  (residence size (vmRSS) is usually too
    // small and not changing, total memory (vmSize) is changing but usually
    // too large)

    // From the proc(5) man-page:
    //
    //    /proc/[pid]/statm
    //           Provides information about memory usage, measured in pages.
    //           The columns are:
    //
    //               size       total program size
    //                          (same as VmSize in /proc/[pid]/status)
    //               resident   resident set size
    //                          (same as VmRSS in /proc/[pid]/status)
    //               share      shared pages (from shared mappings)
    //               text       text (code)
    //               lib        library (unused in Linux 2.6)
    //               data       data + stack
    //               dt         dirty pages (unused in Linux 2.6)


    if (7 != fscanf(f,"%ld %ld %ld %ld %ld %ld %ld",
              &result.size,&result.resident,&result.share,&result.text,&result.lib,&result.data,&result.dt))
    {
      fclose(f);
      return false;
    }
    fclose(f);
    return true;
  }

  bool read_available_memory_linux(size_t& mem_available)
  {
    mem_available = 0;

    std::ifstream meminfo("/proc/meminfo");
    std::string line;
    while (std::getline(meminfo, line))
    {
      std::istringstream iss(line);
      std::string key;
      UInt64 value = 0;
      if (!(iss >> key >> value))
      {
        continue;
      }

      if (key == "MemAvailable:")
      {
        if (value > static_cast<UInt64>(std::numeric_limits<size_t>::max()))
        {
          mem_available = std::numeric_limits<size_t>::max();
        }
        else
        {
          mem_available = static_cast<size_t>(value);
        }
        return true;
      }
    }

    const long available_pages = sysconf(_SC_AVPHYS_PAGES);
    const long page_size = sysconf(_SC_PAGESIZE);
    if (available_pages <= 0 || page_size <= 0)
    {
      return false;
    }

    const UInt64 available_kb = static_cast<UInt64>(available_pages) *
                                static_cast<UInt64>(page_size) / 1024ull;
    if (available_kb > static_cast<UInt64>(std::numeric_limits<size_t>::max()))
    {
      mem_available = std::numeric_limits<size_t>::max();
    }
    else
    {
      mem_available = static_cast<size_t>(available_kb);
    }
    return true;
  }
#endif

#ifdef __linux__
  namespace
  {
    /// A field of /proc/self/mountinfo with its octal escapes (of blanks and backslashes) decoded.
    std::string unescapeMountField(const std::string& field)
    {
      std::string text;
      for (Size i = 0; i < field.size(); ++i)
      {
        const auto octal = [&field](Size at) { return at < field.size() && field[at] >= '0' && field[at] <= '7'; };
        if (field[i] == '\\' && octal(i + 1) && octal(i + 2) && octal(i + 3))
        {
          text += static_cast<char>((field[i + 1] - '0') * 64 + (field[i + 2] - '0') * 8 + (field[i + 3] - '0'));
          i += 3;
        }
        else { text += field[i]; }
      }
      return text;
    }

    /**
      The directories of the cgroup of the process and of the cgroups above it, as far as a mount shows them, from
      the cgroup of the process up to the root of the mount. @p controller empty: the cgroup v2 hierarchy
      ("0::<path>" in /proc/self/cgroup, a cgroup2 mount). Else the cgroup v1 hierarchy of that controller
      ("<id>:<controllers>:<path>", a cgroup mount with the controller in its options). A limit can be on any of
      them: a batch scheduler often sets it on the job, which is above the cgroup of the task.
    */
    std::vector<std::string> cgroupDirectories(const std::string& controller)
    {
      const auto listed = [](const std::string& list, const std::string& item)
      {
        std::istringstream items(list);
        for (std::string i; std::getline(items, i, ',');)
        {
          if (i == item) { return true; }
        }
        return false;
      };
      std::string path; // of the cgroup within the hierarchy
      std::ifstream cgroups("/proc/self/cgroup");
      for (std::string line; path.empty() && std::getline(cgroups, line);)
      {
        const size_t first = line.find(':'), second = first == std::string::npos ? first : line.find(':', first + 1);
        if (second == std::string::npos) { continue; }
        const std::string controllers = line.substr(first + 1, second - first - 1);
        if (controller.empty() ? line.compare(0, first, "0") == 0 && controllers.empty() : listed(controllers, controller))
        {
          path = line.substr(second + 1);
        }
      }
      std::vector<std::string> directories;
      std::ifstream mounts("/proc/self/mountinfo");
      for (std::string line; !path.empty() && std::getline(mounts, line);)
      {
        const size_t separator = line.find(" - ");
        if (separator == std::string::npos) { continue; }
        std::istringstream after(line.substr(separator + 3));
        std::string type, source, options;
        after >> type >> source >> options;
        if (controller.empty() ? type != "cgroup2" : type != "cgroup" || !listed(options, controller)) { continue; }
        std::istringstream fields(line.substr(0, separator));
        std::string id, parent, device, root, point;
        if (!(fields >> id >> parent >> device >> root >> point)) { continue; }
        root = unescapeMountField(root);
        point = unescapeMountField(point);
        if (root == "/") { root.clear(); }
        if (path.compare(0, root.size(), root) != 0 || (path.size() > root.size() && path[root.size()] != '/')) { continue; }
        for (std::string below = path.substr(root.size());;)
        {
          directories.push_back(point + below);
          const auto slash = below.rfind('/');
          if (slash == std::string::npos) { break; } // the root of the mount
          below.erase(slash);
        }
      }
      return directories;
    }

    /// The value of @p key in a memory.stat file (bytes), 0 if absent.
    UInt64 memoryStat(const std::string& file, const std::string& key)
    {
      std::ifstream stat(file);
      std::string name;
      UInt64 value = 0;
      while (stat >> name >> value)
      {
        if (name == key) { return value; }
      }
      return 0;
    }

    UInt64 memoryStatWorkingSetText(const std::string& text, bool v1, UInt64 usage)
    {
      std::istringstream stat(text);
      std::string name;
      UInt64 value = 0, active = 0, inactive = 0, dirty = 0, writeback = 0;
      while (stat >> name >> value)
      {
        if (name == (v1 ? "total_active_file" : "active_file")) active = value;
        if (name == (v1 ? "total_inactive_file" : "inactive_file")) inactive = value;
        if (name == (v1 ? "total_dirty" : "file_dirty")) dirty = value;
        if (name == (v1 ? "total_writeback" : "file_writeback")) writeback = value;
      }
      const UInt64 clean_file = active + inactive > dirty + writeback ? active + inactive - dirty - writeback : 0;
      return usage > clean_file ? usage - clean_file : 0;
    }
  }
#endif

  UInt64 SysInfo::memoryStatWorkingSet(const std::string& text, bool v1)
  {
    UInt64 anonymous = 0, file = 0;
    UInt64 active = 0, inactive = 0, dirty = 0, writeback = 0;
    std::istringstream stat(text);
    std::string name;
    UInt64 value = 0;
    while (stat >> name >> value)
    {
      if (name == (v1 ? "total_rss" : "anon")) anonymous = value;
      if (name == (v1 ? "total_cache" : "file")) file = value;
      if (name == (v1 ? "total_active_file" : "active_file")) active = value;
      if (name == (v1 ? "total_inactive_file" : "inactive_file")) inactive = value;
      if (name == (v1 ? "total_dirty" : "file_dirty")) dirty = value;
      if (name == (v1 ? "total_writeback" : "file_writeback")) writeback = value;
    }
    const UInt64 usage = anonymous + file;
    const UInt64 clean_file = active + inactive > dirty + writeback ? active + inactive - dirty - writeback : 0;
    return usage > clean_file ? usage - clean_file : 0;
  }

  bool SysInfo::getProcessMemoryConsumption(size_t& mem_virtual)
  {
    mem_virtual = 0;
#ifdef OPENMS_WINDOWSPLATFORM
    PROCESS_MEMORY_COUNTERS_EX pmc;
    if (!GetProcessMemoryInfo(GetCurrentProcess(), (PROCESS_MEMORY_COUNTERS*)&pmc, sizeof(pmc)))
    {
      return false;
    }
    mem_virtual = pmc.WorkingSetSize / 1024; // byte to KB
#elif __APPLE__
    struct task_basic_info_64 t_info;
    mach_msg_type_number_t t_info_count = TASK_BASIC_INFO_64_COUNT;

    if (KERN_SUCCESS != task_info(mach_task_self(),
                                  TASK_BASIC_INFO_64, (task_info_t)&t_info,
                                  &t_info_count))
    {
      return false;
    }
    mem_virtual = t_info.resident_size / 1024; // byte to KB
#else // Linux
    statm_t mem;
    if (!read_off_memory_status_linux(mem))
    {
      return false;
    }
    mem_virtual = (size_t)mem.resident * (size_t)sysconf(_SC_PAGESIZE) / 1024; // byte to KB
#endif
    return true;
  }

  bool SysInfo::getFreeSystemMemory(size_t& mem_available)
  {
    mem_available = 0;
#ifdef OPENMS_WINDOWSPLATFORM
    MEMORYSTATUSEX status;
    status.dwLength = sizeof(status);
    if (!GlobalMemoryStatusEx(&status))
    {
      return false;
    }
    mem_available = static_cast<size_t>(status.ullAvailPhys / 1024ull);
#elif __APPLE__
    vm_size_t page_size = 0;
    if (KERN_SUCCESS != host_page_size(mach_host_self(), &page_size))
    {
      return false;
    }

    vm_statistics64_data_t vm_stat;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    if (KERN_SUCCESS != host_statistics64(mach_host_self(),
                                          HOST_VM_INFO64,
                                          reinterpret_cast<host_info64_t>(&vm_stat),
                                          &count))
    {
      return false;
    }

    const UInt64 available_pages = static_cast<UInt64>(vm_stat.free_count) +
                                   static_cast<UInt64>(vm_stat.inactive_count);
    mem_available = static_cast<size_t>(available_pages * static_cast<UInt64>(page_size) / 1024ull);
#else // Linux
    if (!read_available_memory_linux(mem_available))
    {
      return false;
    }
#endif
    return true;
  }

  bool SysInfo::getAvailableMemory(size_t& available_kb, std::string& source)
  {
    available_kb = 0;
    source.clear();
    const auto consider = [&](UInt64 kb, const std::string& from)
    {
      if (source.empty() || kb < available_kb)
      {
        available_kb = static_cast<size_t>(std::min<UInt64>(kb, std::numeric_limits<size_t>::max()));
        source = from;
      }
    };
    size_t free_kb = 0;
    if (getFreeSystemMemory(free_kb)) { consider(free_kb, "free system memory"); }
#ifdef __linux__
    // cgroup limits: the limit minus the working set (the usage without the inactive file cache, which the kernel
    // reclaims before it reaches the limit), for the cgroup of the process and every cgroup above it
    const auto cgroup = [&](const std::string& directory, const std::string& limit_file, const std::string& usage_file,
                            const std::string& label)
    {
      std::ifstream limit_in(directory + "/" + limit_file), usage_in(directory + "/" + usage_file);
      std::string limit_text;
      UInt64 usage = 0;
      if (!(limit_in >> limit_text) || limit_text == "max" || !(usage_in >> usage)) { return; }
      const UInt64 limit = std::strtoull(limit_text.c_str(), nullptr, 10);
      // cgroup v1 writes "no limit" as a number near 2^63
      if (limit == 0 || limit >= (UInt64(1) << 62)) { return; }
      std::ifstream stat_in(directory + "/memory.stat");
      const std::string stat_text((std::istreambuf_iterator<char>(stat_in)), std::istreambuf_iterator<char>());
      const bool v1 = limit_file == "memory.limit_in_bytes";
      const UInt64 working = stat_text.empty() ? usage : memoryStatWorkingSetText(stat_text, v1, usage);
      consider(limit > working ? (limit - working) / 1024 : 0, label + " " + directory);
    };
    for (const std::string& directory : cgroupDirectories(""))
    {
      cgroup(directory, "memory.max", "memory.current", "cgroup v2");
    }
    for (const std::string& directory : cgroupDirectories("memory"))
    {
      cgroup(directory, "memory.limit_in_bytes", "memory.usage_in_bytes", "cgroup v1");
    }
#endif
    // SLURM's memory request (MB), if the job environment is visible (a container can remove it), minus the memory of
    // this process. Other processes of the job are not counted.
    const auto variable = [](const char* name) -> UInt64
    {
      const char* value = std::getenv(name);
      return value == nullptr ? 0 : std::strtoull(value, nullptr, 10);
    };
    UInt64 request_mb = variable("SLURM_MEM_PER_NODE");
    std::string request_source = "SLURM_MEM_PER_NODE";
    if (request_mb == 0 && variable("SLURM_MEM_PER_CPU") > 0 && variable("SLURM_CPUS_ON_NODE") > 0)
    {
      request_mb = variable("SLURM_MEM_PER_CPU") * variable("SLURM_CPUS_ON_NODE");
      request_source = "SLURM_MEM_PER_CPU x SLURM_CPUS_ON_NODE";
    }
    if (request_mb > 0)
    {
      size_t used_kb = 0;
      getProcessMemoryConsumption(used_kb);
      const UInt64 request_kb = request_mb * 1024;
      consider(request_kb > used_kb ? request_kb - used_kb : 0, request_source);
    }
    return !source.empty();
  }

  bool SysInfo::getProcessPeakMemoryConsumption(size_t& mem_virtual)
  {
    mem_virtual = 0;
#ifdef OPENMS_WINDOWSPLATFORM
    PROCESS_MEMORY_COUNTERS_EX pmc;
    if (!GetProcessMemoryInfo(GetCurrentProcess(), (PROCESS_MEMORY_COUNTERS*)&pmc, sizeof(pmc)))
    {
      return false;
    }
    mem_virtual = pmc.PeakWorkingSetSize / 1024; // byte to KB
    return true;
#elif __APPLE__
    rusage ru;
    if (getrusage(0, &ru) == 0) // success;
    {
      mem_virtual = ru.ru_maxrss / 1024; // reported in bytes (whereas Linux is KB!). Convert to KB
      return true;
    }
    return false;
#else // Linux
    #ifdef OPENMS_HAS_SYS_RESOURCE_H
    rusage ru;
    if (getrusage(0, &ru) == 0) // success;
    {
      mem_virtual = ru.ru_maxrss; // in KB already
      return true;
    }
    #endif
    return false;
#endif
  }

  Int64 SysInfo::getProcessId()
  {
#ifdef OPENMS_WINDOWSPLATFORM
    return static_cast<Int64>(_getpid());
#else
    return static_cast<Int64>(getpid());
#endif
  }

  namespace
  {
    thread_local int omp_threads_of_this_thread = 0; // see SysInfo::setOmpThreadsOfThisThread()
  }

  int SysInfo::ompThreadsOfThisThread()
  {
    if (omp_threads_of_this_thread > 0) { return omp_threads_of_this_thread; }
#ifdef _OPENMP
    return std::max(1, omp_get_max_threads());
#else
    return 1;
#endif
  }

  void SysInfo::setOmpThreadsOfThisThread(const int threads)
  {
    omp_threads_of_this_thread = std::max(0, threads);
  }

  bool SysInfo::ompThreadCountIsGlobal()
  {
#ifdef _OPENMP
    static const bool global = []()
    {
      const int own = omp_get_max_threads();
      std::thread([own]() { omp_set_num_threads(own + 1); }).join();
      const bool changed = omp_get_max_threads() != own;
      omp_set_num_threads(own); // back (where the other thread's call reached this thread, for every thread)
      return changed;
    }();
    return global;
#else
    return false;
#endif
  }


  UInt SysInfo::getAvailablePhysicalCores([[maybe_unused]] const std::vector<int>& cpus)
  {
    const UInt hardware_threads = std::max(1u, std::thread::hardware_concurrency());
#ifdef OPENMS_WINDOWSPLATFORM
    // processor cores (of the processor group of this thread) with a logical processor in the affinity mask
    DWORD_PTR process_mask = 0, system_mask = 0;
    DWORD length = 0;
    GetLogicalProcessorInformation(nullptr, &length);
    std::vector<SYSTEM_LOGICAL_PROCESSOR_INFORMATION> info(length / sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION));
    if (!GetProcessAffinityMask(GetCurrentProcess(), &process_mask, &system_mask) || info.empty()
        || !GetLogicalProcessorInformation(info.data(), &length))
    {
      return hardware_threads;
    }
    UInt cores = 0;
    for (const auto& i : info)
    {
      if (i.Relationship == RelationProcessorCore && (i.ProcessorMask & process_mask) != 0) { ++cores; }
    }
    return cores > 0 ? cores : hardware_threads;
#elif __APPLE__
    int cores = 0;
    size_t size = sizeof(cores);
    return sysctlbyname("hw.physicalcpu", &cores, &size, nullptr, 0) == 0 && cores > 0 ? UInt(cores) : hardware_threads;
#elif defined(__linux__)
    // @p cpus, or the CPUs of the affinity mask (which can be larger than CPU_SETSIZE)
    std::vector<int> counted = cpus;
    for (int n = CPU_SETSIZE; counted.empty() && n <= (1 << 20); n *= 2)
    {
      const std::unique_ptr<cpu_set_t, void (*)(cpu_set_t*)> set(CPU_ALLOC(n), [](cpu_set_t* s) { CPU_FREE(s); });
      if (set == nullptr) { break; }
      const size_t set_size = CPU_ALLOC_SIZE(n);
      if (sched_getaffinity(0, set_size, set.get()) == 0)
      {
        for (int cpu = 0; cpu < n; ++cpu)
        {
          if (CPU_ISSET_S(cpu, set_size, set.get())) { counted.push_back(cpu); }
        }
        break;
      }
      if (errno != EINVAL) { break; } // EINVAL: the mask is larger
    }
    // one per core: the hardware threads of a core share their list of siblings
    std::set<std::string> cores;
    for (const int cpu : counted)
    {
      std::ifstream topology("/sys/devices/system/cpu/cpu" + std::to_string(cpu) + "/topology/thread_siblings_list");
      std::string siblings;
      cores.insert(std::getline(topology, siblings) && !siblings.empty() ? siblings : "cpu" + std::to_string(cpu));
    }
    UInt available = cores.empty() ? hardware_threads : UInt(cores.size());
    // cgroup v2: the CPU quota (cpu.max: "<quota> <period>" or "max <period>") of the cgroup of the process and of
    // the cgroups above it
    for (const std::string& directory : cgroupDirectories(""))
    {
      std::ifstream max(directory + "/cpu.max");
      std::string quota;
      long long period = 0;
      if (max >> quota >> period && quota != "max" && period > 0)
      {
        const long long q = std::atoll(quota.c_str());
        if (q > 0) { available = std::min<UInt>(available, UInt(std::max(1ll, (q + period - 1) / period))); }
      }
    }
    return available;
#else
    return hardware_threads;
#endif
  }

  SysInfo::MemUsage::MemUsage()
    : mem_before(0), mem_before_peak(0), mem_after(0), mem_after_peak(0)
  {
    before();
  }

  void SysInfo::MemUsage::reset()
  {
    mem_before = mem_before_peak = mem_after = mem_after_peak = 0;
  }

  void SysInfo::MemUsage::before()
  {
    SysInfo::getProcessMemoryConsumption(mem_before);
    SysInfo::getProcessPeakMemoryConsumption(mem_before_peak);
  }

  void SysInfo::MemUsage::after()
  {
    SysInfo::getProcessMemoryConsumption(mem_after);
    SysInfo::getProcessPeakMemoryConsumption(mem_after_peak);
  }

  std::string SysInfo::MemUsage::delta(const std::string& event)
  {
    if (mem_after == 0)
    {
      after(); // collect data if missing; do not test using mem_after_peak, since it might be unsupported on the platform
    }
    std::string s =std::string("Memory usage (") + event + "): ";
    s += diff_str_(mem_before, mem_after) + " (working set delta)";
    if (mem_after_peak > 0)
    { // only if supported
      s+= ", " + diff_str_(mem_before_peak, mem_after_peak) + " (peak working set delta)";
    }
    return s;
  }

  std::string SysInfo::MemUsage::usage()
  {
    if (mem_after == 0)
    {
      after(); // collect data if missing; do not test using mem_after_peak, since it might be unsupported on the platform
    }
    std::string s("Memory usage: ");
    s += diff_str_(0, mem_after) + " (working set)";
    if (mem_after_peak > 0)
    { // only if supported
      s += ", " + diff_str_(0, mem_after_peak) + " (peak working set)";
    }
    return s;
  }

  std::string SysInfo::MemUsage::diff_str_(size_t mem_before, size_t mem_after)
  {
    std::string s;
    if (mem_after < mem_before)
    {
      s +=std::string("-");
    }
    s += StringUtils::toStr(std::abs(((long long)mem_after - (long long)mem_before) / 1024)) + " MB";
    return s;
  }

} // namespace OpenMS
