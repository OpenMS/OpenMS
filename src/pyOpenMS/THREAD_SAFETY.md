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

The current bindings contain 90 GIL-releasing sites: 86 `nb::gil_scoped_release` scopes and four `nb::call_guard<nb::gil_scoped_release>()` (`OMSFile.load()`, `OMSFile.store()`, `BedRModFile.store()` and `ThermoRawFile.load()`). Nine of them are only compiled in builds with Thermo RAW support and three only in builds with Bruker timsTOF (opentims) support. Recount with `grep -o gil_scoped_release src/pyOpenMS/bindings/*.cpp | sort | uniq -c`. This is an implementation inventory, not an endorsement of calling the listed operations concurrently.

| Binding source | Calls | Covered operations |
| --- | ---: | --- |
| `bindings/arrow_zerocopy.cpp` | 16 | Arrow import/export, including experimental zero-copy paths |
| `bindings/bind_experiment.cpp` | 5 | `MSExperiment.sortSpectra()` and `sortChromatograms()`; `OnDiscMSImagingExperiment` construction, its spectrum iterator, and the release branch of `callWithGil` (the methods shared by the imaging experiment classes on the on-disc class, and the free functions `extractIonImage()`, `extractIonImages()` and `validate()` on an on-disc argument) |
| `bindings/bind_format.cpp` | 33 | OMS and bedRMod file I/O; `ThermoRawFile.load()`/`transform()` and `OnDiscThermoRawExperiment` access (only in builds with Thermo RAW support); `BrukerTimsFile.transform()` and `BrukerTimsImagingReader` construction (only in builds with opentims support); FileHandler, imzML, and indexed mzML load/store/validation operations; `ImzMLImagingReader` construction and `FileHandler.openImagingExperiment()` (on disc and with `in_memory=True`) |
| `bindings/bind_misc.cpp` | 36 | File I/O, including the streaming `MzMLFile.transform()` and `MzXMLFile.transform()`, and long-running feature-finding, multiplet resolution (`MultiplexResolverAlgorithm.resolve()`), deconvolution, indexing, search, and transition-list filtering operations |

**Note:** one `bind_misc.cpp` site (`TransitionListEvidenceFilter.filter`) additionally parallelizes internally via a `threads` argument; the active SWATH maps and their spectra, plus derived `candidates`/`precursor_index`, are read by multiple worker threads during the threaded scan. `transition_exp` is read before that phase to build `candidates`.

The release branch of `callWithGil` in `bind_experiment.cpp` is one site in the count. The methods shared by the imaging experiment classes are bound through it once per class: with the GIL released for `OnDiscMSImagingExperiment` and held for `MSImagingExperiment`. The free functions `extractIonImage()`, `extractIonImages()` and `validate()` reach it through `callWithGilFor`, which releases the GIL when a runtime type check finds an on-disc experiment. `extractIonImages()` and `get_peaks()` emit their `ResourceWarning` with the GIL held.

**On-disc imaging experiments.** An `OnDiscMSImagingExperiment` and its reader (`ImzMLImagingReader` or `BrukerTimsImagingReader`) cannot be changed after construction. Concurrent calls on one on-disc experiment from several threads are safe: methods, iteration and the free functions. These calls release the GIL: `exp[i]`, `exp[y, x]`, `getSpectrum()`, `getCoordinates()`, `getSpectrumIndices()`, `get_peaks()`, `next()` on an iterator, the constructor from a reader, and the free functions `extractIonImage()`, `extractIonImages()` and `validate()`. The other calls, such as `len(exp)`, `getGeometry()`, `getNrSpectra()`, `getExperimentalSettings()` and creating an iterator, hold it; they read no file. This is tested in `tests/unittests/test_imaging_access.py` by `test_concurrent_calls_on_one_on_disc_experiment_equal_a_serial_run` (eight Python threads on one experiment, compared with a serial run), `test_on_disc_calls_release_the_interpreter_lock_and_in_memory_calls_hold_it` (for `get_peaks()`, `extractIonImages()`, `next()` and `exp[i]`: released on disc, held in memory) and `test_second_thread_on_one_on_disc_iterator_gets_value_error` (two threads on one iterator), and by the thread sections of the C++ tests `OnDiscMSImagingExperiment_test` and `ImzMLImagingReader_test`. Each iterator (`iter(exp)`, `exp.iter_spectra()`) reads through a cursor of its own and must be used by one thread only; a thread that advances an iterator while another thread is advancing it gets `ValueError`. A region or window passed with an on-disc experiment must not be changed during the call, as for any GIL-releasing call; the bindings give no way to change a region in place.

For `BrukerTimsImagingReader`, each cursor has its own decompression context and buffer (TDF data) or its own stream on `analysis.tsf_bin` (TSF data); every iterator and every call that reads spectra uses a cursor of its own. When the converters of the Bruker SDK are in use (see `tims_calibration_strategy` and `bruker_sdk_path` of `BrukerTimsFile.Config`), every call into the SDK, made by OpenMS or by opentims, holds one process-wide mutex of opentims: in the construction and destruction of a reader (which open and close the SDK's handle on the data), in the m/z and 1/K0 conversions of reads through its cursors, and in the Bruker loaders (`BrukerTimsFile.load()`, `transform()` and `readDIAMetadata()`, `BrukerTimsImagingFile.load()`, and `FileHandler.loadExperiment()`, `FileHandler.loadImagingExperiment()` and `FileHandler.openImagingExperiment(..., in_memory=True)` for Bruker data). The threads of all Bruker readers and loaders of the process then make these calls one at a time; the rest of a read (the decompression and decode of a TDF frame, the reading and decompression of a TSF line spectrum) runs without a lock. Without the SDK no lock is taken. The concurrent reads are tested by the thread section of the C++ test `BrukerTimsImagingReader_test`, without the SDK; the mutex has no automated test, because no SDK is available to the tests.

Every call on an in-memory imaging experiment (`MSImagingExperiment`), including the free functions `extractIonImage()`, `extractIonImages()` and `validate()` when they are given one, holds the GIL: the experiment can be edited, also through a view such as `spectrum_view()` or `experiment_view()`, so a released call could race with such an edit.

When adding a GIL-releasing binding, document any API-specific concurrency guarantee in the binding's docstring and update this inventory. Do not infer a thread-safety guarantee merely because the GIL is released.

## Avoiding OpenMP oversubscription
- Many OpenMS algorithms are internally OpenMP-parallelized, invisible from Python.
- Combining that with your own Python-level thread pool multiplies thread count (N Python workers × M OpenMP threads per call).
- Check current cap: `OpenMSBuildInfo.getOpenMPMaxNumThreads()`.
- If you need to cap oversubscription, call `OpenMSBuildInfo.setOpenMPNumThreads(n)` before entering OpenMS-parallel work. This is a task-scoped override for the current worker/context, not a single worker-global setting that automatically applies everywhere.
- After unsetting `OMP_NUM_THREADS`, each Python worker that will do OpenMS-parallel work should call `setOpenMPNumThreads(n)` itself; setting it only in the parent process does not propagate independently to workers.
- Rule of thumb: If running P Python workers concurrently, set OpenMP threads to roughly `total_cores // P` (or 1) in each worker before it starts OpenMS work. This only matters when you're doing your own Python-level threading or multiprocessing; a single-threaded script calling OpenMS functions has nothing to worry about and doesn't need to touch `setOpenMPNumThreads()`.