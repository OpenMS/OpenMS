# pyOpenMS Thread-Safety Contract

## Scope

pyOpenMS releases Python's Global Interpreter Lock (GIL) around selected long-running C++ calls so that other Python threads can run while the call is in progress. Releasing the GIL is an interoperability and responsiveness feature; it is **not** a general thread-safety guarantee for OpenMS objects.

This document defines the guarantee made by the pyOpenMS binding layer. General thread safety of the OpenMS core is outside its scope.

## Rules for callers

Unless an individual OpenMS API explicitly documents stronger guarantees, follow these rules:

- Do not call pyOpenMS methods concurrently on the same object unless the type or API documents concurrent read-only access. The object must be fully initialized, and no thread may write to it or receive a writable alias into it.
- Do not read or mutate an input, output, or object reachable from either concurrently with a GIL-releasing call that can modify it or expose writable aliased storage.
- Give each worker its own algorithm and data objects. Use copies or explicit synchronization when data must cross worker boundaries.
- Python callbacks routed through the streaming consumer caster (used by APIs like `MzMLFile.transform()`, `MzXMLFile.transform()` and `ImzMLFile.load()` with a Python consumer object) reacquire the GIL before entering Python. Not all streaming-style APIs use this caster; check the specific binding's docstring.

In particular, an Arrow table or Python buffer that aliases OpenMS storage is shared mutable state for its entire lifetime. It must not be read or written concurrently with an operation that can modify that storage.

## GIL-releasing binding inventory

The current bindings contain 93 GIL-releasing sites: 83 `nb::gil_scoped_release` scopes and ten `nb::call_guard<nb::gil_scoped_release>()` (`BedRModFile.store()`, `ThermoRawFile.load()`, `S3InputSource.finalize()`, `SciexWiffFile.load()`, `IdentificationDataFile.inspect()` and the five methods of `IdentificationDataFile.Writer`). Nine of them are only compiled in builds with Thermo RAW support and six only in builds with Bruker timsTOF (opentims) support. Recount with `grep -o gil_scoped_release src/pyOpenMS/bindings/*.cpp src/pyOpenMS/bindings/*.h | sort | uniq -c`. This is an implementation inventory, not an endorsement of calling the listed operations concurrently.

| Binding source | Calls | Covered operations |
| --- | ---: | --- |
| `bindings/arrow_zerocopy.cpp` | 5 | Arrow table export and import (one shared site each), and for identification data the match table and patches (`IdentificationData.to_arrow()`, `apply_patch()`), the match stream of a native bundle (`IdentificationDataFile.match_stream()`) and subsets of a bundle by keys (`IdentificationDataFile.filter_by_keys()`) |
| `bindings/bind_experiment.cpp` | 2 | `MSExperiment.sortSpectra()` and `sortChromatograms()` |
| `bindings/bind_format.cpp` | 36 | bedRMod file I/O; `ThermoRawFile.load()`/`transform()` and `OnDiscThermoRawExperiment` access (only in builds with Thermo RAW support); `BrukerTimsFile.transform()` and `BrukerTimsImagingFile` loading (only in builds with opentims support); `S3InputSource.finalize()`; `SciexWiffFile.load()`/`transform()`; FileHandler (including `loadIdentificationData()`/`storeIdentificationData()`), imzML, and indexed mzML load/store/validation operations |
| `bindings/bind_identification_data.h` (compiled into `bind_metadata.cpp`) | 10 | `IdentificationDataFile.store()`, `load()`, `loadRun()` and `inspect()`, and `IdentificationDataFile.Writer` (`beginRun()`, `add()`, `endRun()`, `addInferenceResult()`, `close()`) |
| `bindings/bind_misc.cpp` | 36 | File I/O, including the streaming `MzMLFile.transform()` and `MzXMLFile.transform()`, and long-running feature-finding, multiplet resolution (`MultiplexResolverAlgorithm.resolve()`), deconvolution, indexing, search, and transition-list filtering operations |
| `bindings/bind_ml.cpp` | 4 | PeptDeep predictions (`predictSpectra()`, `predictMS2()`, `predictRT()`, `predictCCS()`) |

**Note:** one `bind_misc.cpp` site (`TransitionListEvidenceFilter.filter`) additionally parallelizes internally via a `threads` argument; the active SWATH maps and their spectra, plus derived `candidates`/`precursor_index`, are read by multiple worker threads during the threaded scan. `transition_exp` is read before that phase to build `candidates`.

When adding a GIL-releasing binding, document any API-specific concurrency guarantee in the binding's docstring and update this inventory. Do not infer a thread-safety guarantee merely because the GIL is released.

## Avoiding OpenMP oversubscription
- Many OpenMS algorithms are internally OpenMP-parallelized, invisible from Python.
- Combining that with your own Python-level thread pool multiplies thread count (N Python workers × M OpenMP threads per call).
- Check current cap: `OpenMSBuildInfo.getOpenMPMaxNumThreads()`.
- If you need to cap oversubscription, call `OpenMSBuildInfo.setOpenMPNumThreads(n)` before entering OpenMS-parallel work. This is a task-scoped override for the current worker/context, not a single worker-global setting that automatically applies everywhere.
- After unsetting `OMP_NUM_THREADS`, each Python worker that will do OpenMS-parallel work should call `setOpenMPNumThreads(n)` itself; setting it only in the parent process does not propagate independently to workers.
- Rule of thumb: If running P Python workers concurrently, set OpenMP threads to roughly `total_cores // P` (or 1) in each worker before it starts OpenMS work. This only matters when you're doing your own Python-level threading or multiprocessing; a single-threaded script calling OpenMS functions has nothing to worry about and doesn't need to touch `setOpenMPNumThreads()`.