# Vendored ips4o

In-place parallel super scalar samplesort (Axtmann, Witt, Ferizovic, Sanders), header-only.
Source: https://github.com/ips4o/ips4o, commit `1ceaeda624fb098b0be499a26412af1654cdc8e6`.
License: BSD-2-Clause (`LICENSE`), installed with the other vendored licenses (cmake/third_party_licenses.cmake).

Vendored: `include/`, patched as described below, without `include/ips4o/thread_affinity.hpp` (nothing includes it; it needs libnuma).

Used by FragmentIndex::generatePeptides() to sort the peptide entries of the fragment index in place on all threads
(FragmentIndex.cpp only; see src/openms/CMakeLists.txt).

## Local additions (keep when updating)

- `compat/tbb/concurrent_queue.h` is not part of ips4o: a minimal stand-in (mutex + deque: push, try_pop, empty) for
  the one TBB class that ips4o's memory.hpp, parallel.hpp and scheduler.hpp include. OpenMS does not depend on TBB;
  ips4o runs on its std::thread pool (StdThreadPool). It is in a directory of its own so that it cannot shadow a real
  TBB anywhere else.

## Regeneration

Run `python3 tools/scripts/ips4o/sync.py` from the repository. The script exports the pinned
headers and license, applies the tracked OpenMS patch and installs the compatibility header.
Edit the inputs beside the script and rerun it to refresh the import. The patch initializes
aligned pointers, gates worker startup, constructs local data before dispatch and removes
an unused subgroup buffer. Re-evaluate the patch when updating the upstream commit.
