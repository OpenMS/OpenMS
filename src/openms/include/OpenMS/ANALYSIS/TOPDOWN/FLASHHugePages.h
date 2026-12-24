// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/OpenMSConfig.h>

namespace OpenMS
{
  /**
    @brief Called first in main() of FLASHDeconv and FLASHTnT: puts the heap on transparent huge pages (Linux with glibc only).

    glibc backs the heap with transparent huge pages only when asked at start-up (tunable glibc.malloc.hugetlb, read before main), so the
    process executes itself once more with it set. With 4 KiB pages, the per-thread arenas (~20 GB for FLASHDeconv at 192 threads) cost tens
    of seconds of page-fault system time and seconds of page-table teardown at exit; with huge pages FLASHDeconv is ~20 % and FLASHTnT ~23 %
    faster at 192 threads, with identical output. If the re-execution fails, the run continues as before. Skipped:
    - when GLIBC_TUNABLES already names the tunable (set by the user), FLASH_NO_HUGETLB is set, or after the re-execution (FLASH_HUGETLB_EXEC
      marks it, in case glibc drops the variable as in secure-execution mode);
    - with OpenMP thread binding requested (OMP_PROC_BIND, OMP_PLACES, GOMP_CPU_AFFINITY, KMP_AFFINITY): the OpenMP runtime then binds the
      main thread to the first place before main, and the re-executed process would inherit that one-CPU mask, so every thread would run on
      one CPU. With binding, set GLIBC_TUNABLES=glibc.malloc.hugetlb=1 directly;
    - under valgrind, where /proc/self/exe is valgrind's own executable, or when argv[0] names another file than /proc/self/exe
      (started through the dynamic loader, or a link with another name).
  */
  OPENMS_DLLAPI void useTransparentHugePages(const char** argv);
} // namespace OpenMS
