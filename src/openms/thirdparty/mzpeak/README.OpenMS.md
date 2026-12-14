# Vendored mzPeak C++ library

Source: https://github.com/okohlbacher/mzpeak-openms, branch `trunk`, commit
`1d487a3a22be18d1e5fe9cf5f04517ceced7fd59` (2 Oct 2026), a fork of the upstream
https://github.com/OpenMS/mzpeak (`trunk`, `d70ce3ac21ff885efb23bb3b49f148907e7a5e3b`,
14 Sep 2026, the fork's merge base; the fork is 266 commits ahead, upstream has no
commits the fork lacks). License: BSD-3-Clause (`LICENSE`); the third-party notes of the
library are in `THIRD_PARTY.upstream.md`.

The library implements the mzPeak format of HUPO-PSI (https://github.com/HUPO-PSI/mzPeak):
`metadata.version` `0.9.0`, audited against `HUPO-PSI/mzPeak-specification` up to
commit `840ba4a` (29 Sep 2026) per the fork's `docs/spec-compliance.md`. The reader reads
both metadata layouts (nested and split facets), point and chunked signals (delta,
MS-Numpress), Bruker ims-compact, per-peak ion mobility; retention times are returned in
seconds. The writer emits the split-metadata layout.

Vendored: `include/` and `src/` of the library (not its tests, tools, examples, docs or
meson files). Built by `CMakeLists.txt` here as the static library `OpenMS_mzpeak`, linked
PRIVATE into libOpenMS when `OPENMS_ENABLE_MZPEAK` is ON; `OpenMS/FORMAT/MzPeakFile.h` is
the OpenMS interface.

## Local changes (keep when updating)

- `src/util/numpress.cpp`: includes `OpenMS/FORMAT/MSNUMPRESS/MSNumpress.h` (the copy that
  libOpenMS compiles) instead of the meson subproject's `MSNumpress.hpp`.
- `src/util/planner.cpp`: the unused `#include <print>` is dropped (libstdc++ 13 has no
  `<print>`).
- Writer: `SpectrumData` / `Util::SpectrumMetaRow` carry a scan-level ion mobility
  (`ion_mobility`, `ion_mobility_type`), written to the scans facet as the
  `ion_mobility_value` / `ion_mobility_type` columns that the reader already joins
  (`include/mzpeak/writer.h`, `include/mzpeak/util/parquet_writer.h`,
  `src/util/parquet_writer.cpp`, `src/writer.cpp`).
- Writer: `Util::minutes_from_seconds()` picks the stored minutes so that the reader's
  `* 60.0` returns the seconds exactly (`src/util/parquet_writer.cpp`, used for spectra,
  chromatograms and wavelength spectra).
- Writer: the points of a spectrum (and of a chromatogram / wavelength spectrum) are sorted along
  their axis with a stable sort, so that peaks of equal m/z keep the caller's order (`src/writer.cpp`,
  three places); the unstable sort permuted them and changed a consumer's deisotoping.
- Writer: a run whose spectra all have no points gets an empty peaks table, so that the reader
  reports the spectra (`RunArchiveWriter::finish()` in `src/writer.cpp`).
- Reader: a spectrum (or wavelength spectrum) whose metadata row has no `time` takes the
  retention time of its scan (`src/util/metadata_model.cpp`: `value_or(from_scan)` made the
  comparison a no-op, so a scan-only retention time was never assigned; found by the review).
- Reader: `Spectrum::ion_mobility_array_type()` tells the array type of the per-peak ion mobility
  array (`include/mzpeak/spectrum.h`, `src/spectrum.cpp`); a timed scan replaces an untimed
  representative scan (`src/util/metadata_model.cpp`).
- `include/mzpeak/util/compat.h`, `include/mzpeak/util/query.h`, `src/util/numpress.cpp`: `MzPeak::Util::function_ref`
  (in compat.h) replaces `boost::compat::function_ref` (Boost 1.86) in the query evaluation callbacks and
  `std::move_only_function` in the numpress decoders, whose fallback for libc++ without it was
  `boost::compat::move_only_function` (Boost 1.89). The library then needs no newer Boost than OpenMS (1.81) and no
  Boost.Compat.
- `src/writer.cpp`: `ZIP_LENGTH_TO_END` is defined as -1 where libzip does not define it (before 1.10.1, e.g.
  1.7.3 of Ubuntu 24.04), which reads the file to its end there as well.
- Reader robustness (review of OpenMS#10771): `src/chromatograms.cpp`, `src/wavelength_spectra.cpp` derive the
  count from the row-group statistics only when the declared count is missing or zero (a file without statistics
  failed to open otherwise); `Index::spectra()` (`src/index.cpp`) takes the first `metadata` member, as the
  chromatogram and wavelength readers do; `src/util/metadata_model.cpp` reads `mz_delta_model` only as float64
  (another value type was cast unchecked and read past its buffer); `src/util/planner.cpp` takes a column as sorted
  only if it is the first Parquet sorting column (a later one is ordered only within runs of the first), and its
  contiguous-group fast path also needs the row groups in ascending order of the column by their statistics, compared
  as signed or unsigned by the column's type (the sorting columns describe each row group only).
- Typed Arrow arrays and Parquet statistics are taken by their type id (`type_id()`, `physical_type()`) and
  `static_pointer_cast`, not by `dynamic_pointer_cast`: `DoubleArray`, `Int64Array`, `UInt8Array`, `UInt64Array`,
  `Int64Statistics` and the like are template instances, whose `type_info` can differ between the images of a process
  (macOS), and then the cast fails silently. On macOS the numeric values of CV parameters were lost that way (e.g.
  the collision energy). In `src/util/metadata_model.cpp` (CV parameter values, the promoted activation columns,
  `mz_delta_model`, auxiliary array data), `src/util/parquet_writer.cpp`, `src/util/planner.cpp` and
  `src/data/signals.cpp`; the library's own typed readers already did it this way.
- Untrusted input (second review of OpenMS#10771): `include/mzpeak/util/decoders.h` (`check_array_type()`, used by
  `Decoders::Scalar::decode`), `include/mzpeak/util/algorithm.h` (`null_delta_decode`) and
  `include/mzpeak/data/transformer/primary.h` (the `chunk_end` check) throw a `TypeError` when a chunk's Arrow type
  is not the one the array index declares, instead of casting it to the declared type's array class (a 64-bit
  declaration over a 32-bit column read past the buffer, the reverse gave wrong values). `src/util/numpress.cpp`
  rejects SLOF data whose length is not 8 + 2n bytes (OpenMS' `MSNumpress::decodeSlof` wrote one value past its
  output for an odd length).
- Reader speed, same output (`src/util/metadata_model.cpp`): the columns of a CV-parameter list, its items and value
  arms, the term markers and the promoted activation columns are resolved once per facet (`CvParamList`,
  `CvParamItems`, `TermMarkers`, `ActivationColumns`), not per row or per item, and so are the scan windows' columns;
  `format_double_canonical` formats finite values with `std::to_chars(general, 17)` (the characters of the former
  `std::ostringstream` at precision 17 in the classic locale); the scan pass runs in the four index ranges of the
  precursor pass, on four threads of its own.
- Chunked-layout decode without Arrow objects per chunk: `Decoders::Flattened` (`include/mzpeak/util/decoders.h`) reads
  a chunk straight from the list's child array (values buffer and validity bitmap) when its transformer describes the
  chunk with `raw_step()` (`Decoders::RawStep`: as is, start value prepended, or delta decoded as
  `Algorithm::null_delta_decode` does), instead of a `value_slice()`, a builder on the default pool and a new array
  per chunk; `Decoders::visit_rows()` visits the list without slicing it, and `guess_array_length()`
  (`src/util/decoders.cpp`) takes `value_length()`. `Transformer::Primary::Decoder` (no compression, delta) and
  `Transformer::Secondary::Decoder` (no transform, zero-intensity transforms) offer `raw_step()`; Numpress, grid rows,
  and chunks with nulls under null marking (whose decoder maps the decoded chunk) keep the Arrow path. Same values,
  in the same order, with the same null decoder calls.
- `Spectra::metadata_map()` (`include/mzpeak/spectra.h`): the shared metadata map, so that a caller reads a
  spectrum's metadata without making a `Spectrum` (and without a reader per thread for a metadata-only pass).
- `MetadataDetail::Deferred` and `SpectrumExtras` (`include/mzpeak/spectrum_metadata.h`, `include/mzpeak/index.h`,
  `include/mzpeak/util/{metadata_model,manager}.h`, `include/mzpeak/metadata/table.h`, `src/index.cpp`,
  `src/util/{metadata_model,manager}.cpp`, `src/metadata/table.cpp`): a map with Lean's fields plus the scan windows
  and the auxiliary arrays, whose records name the rows of their Full-only fields (`deferred_row`,
  `deferred_scan_row`); `Index::spectrum_extras()` reads those columns once per archive (only those) and
  `SpectrumExtras::fill()` gives a record what Full gives it, with the Full path's readers. A facet nested in the
  primary table is read as at Full.
- `SpectraParts` and `Index::spectra(detail, parts, source)` (`include/mzpeak/spectrum_metadata.h`,
  `include/mzpeak/index.h`, `src/index.cpp`): a reader that keeps only the peak members open, for per-thread readers
  that read the shared map; `Spectrum` no longer holds the metadata `Table` it never read (`include/mzpeak/spectrum.h`,
  `src/spectrum.cpp`, `src/spectra.cpp`).
- `read_spectrum_extras()` (`src/util/metadata_model.cpp`) reads the extras' members (primary parameters, scans,
  precursors, selected ions) at the same time, each on a thread of its own; members that are the same Parquet reader
  are read one after another. Same extras.
- `DecodePool::Reallocate()` (`src/util/decode_pool.cpp`, `include/mzpeak/util/decode_pool.h`): on Linux a block of
  2 MB or more that changes class is resized with `mremap()` (grown with `MREMAP_MAYMOVE`, the kernel picks the
  place) instead of being copied into a new block; the copy stays as the fallback and on other systems.
- `src/boost_json_src.cpp` (new): Boost.JSON compiled header-only, so libOpenMS links no
  compiled Boost library.
- `sources.cmake`, `CMakeLists.txt`, this file.

## Updating

Copy `include/` and `src/` from the library, re-apply the changes above, regenerate
`sources.cmake` from the `lib_sources` list of its `meson.build`, and record the commit here.
