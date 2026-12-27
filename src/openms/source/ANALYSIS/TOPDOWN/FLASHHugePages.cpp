// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHugePages.h>

#include <cstdlib> // defines __GLIBC__ (via features.h) before the check below

#if defined(__GLIBC__) && defined(__linux__)
  #include <cstring>
  #include <string>
  #include <unistd.h>
#endif

namespace OpenMS
{
  void useTransparentHugePages(const char** argv)
  {
#if defined(__GLIBC__) && defined(__linux__)
    if (std::getenv("FLASH_NO_HUGETLB") != nullptr || std::getenv("FLASH_HUGETLB_EXEC") != nullptr) return;
    if (std::getenv("OMP_PROC_BIND") != nullptr || std::getenv("OMP_PLACES") != nullptr || std::getenv("GOMP_CPU_AFFINITY") != nullptr
        || std::getenv("KMP_AFFINITY") != nullptr)
      return;
    const char* preload = std::getenv("LD_PRELOAD");
    if (preload != nullptr && std::strstr(preload, "vgpreload") != nullptr) return;
    // started through the dynamic loader (ld.so ./FLASHDeconv ...): /proc/self/exe is the loader, not this tool
    char exe[4096];
    const ssize_t exe_length = readlink("/proc/self/exe", exe, sizeof(exe) - 1);
    if (exe_length <= 0 || argv[0] == nullptr) return;
    exe[exe_length] = '\0';
    const char* exe_name = std::strrchr(exe, '/');
    const char* arg_name = std::strrchr(argv[0], '/');
    if (std::strcmp(exe_name != nullptr ? exe_name + 1 : exe, arg_name != nullptr ? arg_name + 1 : argv[0]) != 0) return;
    const char* tunables = std::getenv("GLIBC_TUNABLES");
    if (tunables != nullptr && std::strstr(tunables, "glibc.malloc.hugetlb") != nullptr) return;
    const std::string tunables_before = tunables != nullptr ? tunables : "";
    const std::string value = tunables != nullptr && *tunables != '\0' ? std::string(tunables) + ":glibc.malloc.hugetlb=1" : std::string("glibc.malloc.hugetlb=1");
    if (setenv("GLIBC_TUNABLES", value.c_str(), 1) != 0 || setenv("FLASH_HUGETLB_EXEC", "1", 1) != 0) return;
    execv("/proc/self/exe", const_cast<char* const*>(argv));
    unsetenv("FLASH_HUGETLB_EXEC"); // the re-execution failed: the environment as it was
    if (tunables != nullptr) { setenv("GLIBC_TUNABLES", tunables_before.c_str(), 1); }
    else { unsetenv("GLIBC_TUNABLES"); }
#else
    (void)argv;
#endif
  }
} // namespace OpenMS
