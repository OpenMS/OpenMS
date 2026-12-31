# Vendored mzPeak C++ library

Source: https://github.com/okohlbacher/mzpeak-openms, branch `trunk`, commit
`a740241433f7e33b6d48703b04a8f7008ce826ff` (16 Dec 2026), a fork of
https://github.com/OpenMS/mzpeak. The pinned revision shares upstream base
`d70ce3ac21ff885efb23bb3b49f148907e7a5e3b` and predates six upstream commits
through `abba612` (25 Nov 2026). The later fork merge `14c18d6` integrates
that history while retaining the fork's per-reader Parquet handles, StatsIndex
planner and bulk metadata cache. This pin does not include that merge.
Upstream `0777091` changes the separate Plan implementation. The fork already
checks for missing page indexes and falls back to scanning when statistics
cannot exclude a row group. Keep the local planner fixes below.

License: BSD-3-Clause (`LICENSE`); the third-party notes of the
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

- Spectrum type (OpenMS #11259) is present in both trees. In OpenMS,
  `include/mzpeak/writer.h` places `SpectrumData::spectrum_type` after
  `filter_string` and before `polarity`. The fork appends it after `precursors`.
  In `include/mzpeak/util/parquet_writer.h`, OpenMS appends it after the local
  mobility and filter fields of `SpectrumMetaRow`. Keep the positional initializer
  in `src/writer.cpp` in the same order. Several fields are optional strings, so
  the compiler cannot detect a swap. OpenMS lists the type **after** representation
  in both mass spectrum mappings, whereas the fork lists it **before**.
- Scan filter string: `include/mzpeak/writer.h`, `include/mzpeak/util/parquet_writer.h`,
  `src/writer.cpp` and `src/util/parquet_writer.cpp` carry `filter_string` into the
  scans table. `include/mzpeak/spectrum_metadata.h` and `src/util/metadata_model.cpp`
  retain it at `MetadataDetail::Full` (and at `MetadataDetail::Deferred`, through
  `SpectrumExtras::fill()`).
- `src/util/manager.cpp`: use `major_version` to avoid the glibc `major()` macro.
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
  precursor pass, on four threads of its own. PASS 1 (the spectrum rows) runs in row ranges as well, four from
  `kParallelAttachMinSpectra` rows of a facet on (as the precursor pass), each on a thread of its own:
  `IndexMap::grow()` adds a facet's rows as entries that the ranges fill in place, and `IndexMap::erase_flagged()`
  drops the entries of the rows they skip, so that the map keeps the order of a row-by-row append
  (`include/mzpeak/util/index_map.h`, both new). These threads, those of the facet reads, the scan pass and the
  precursor pass, and those of `read_spectrum_extras()` are started by `async_or_deferred()`, which runs a part on the
  calling thread (deferred to its `get()`) when no thread can be started: `std::launch::async` alone threw
  `std::system_error` under a process or cgroup thread limit, and the open failed.
- CV parameter values as text (`src/util/metadata_model.cpp`, `src/run_metadata.cpp`): `format_double_canonical` no
  longer trims trailing zeros after `to_chars(general, 17)`, which (as `%.17g`) drops them itself; the trim cut
  exponents that end in 0 (1.25e+20 became "1.25e+2", 1.5e-10 "1.5e-1"). The JSON numbers of the run metadata's CV
  parameters are formatted with `std::format("{:f}")` instead of `std::to_string()`: the same characters as the latter
  in the C locale, but always with '.' as the decimal point (a decimal comma in the C locale gave "2,500000").
- Chunked-layout decode without Arrow objects per chunk: `Decoders::Flattened` (`include/mzpeak/util/decoders.h`) reads
  a chunk straight from the list's child array (values buffer and validity bitmap) when its transformer describes the
  chunk with `raw_step()` (`Decoders::RawStep`: as is, start value prepended, or delta decoded as
  `Algorithm::null_delta_decode` does), instead of a `value_slice()`, a builder on the default pool and a new array
  per chunk; `Decoders::visit_rows()` visits the list without slicing it, and `guess_array_length()`
  (`src/util/decoders.cpp`) takes `value_length()`. `Transformer::Primary::Decoder` (no compression, delta;
  `include/mzpeak/data/transformer/primary.h`) and `Transformer::Secondary::Decoder` (no transform, zero-intensity
  transforms; `include/mzpeak/data/transformer/secondary.h`, which now includes `mzpeak/util/decoders.h`) offer
  `raw_step()`, and `include/mzpeak/data/encoding.h` checks with a `static_assert` that both do for arithmetic value
  types; Numpress, grid rows, and chunks with nulls under null marking (whose decoder maps the decoded chunk) keep the
  Arrow path. Same values, in the same order, with the same null decoder calls.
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
- `#include <cstdint>` in the 18 headers under `include/mzpeak/` that use the fixed-width integer types
  (`uint64_t`, `uint8_t`, ...) without including it; they relied on other standard headers to pull it in, which
  libstdc++ of GCC 16 no longer does (`src/metadata/scans.cpp`, `src/metadata/spectrum.cpp` failed to compile).
  Also proposed for the fork; drop this entry when an update brings it.
- Reader, array index of the current specification (`src/data/array_index.cpp`): an entry with the buffer format
  `index` (the column of the spectrum index) is skipped, `unit` may be null or missing, and the sorting ranks are
  counted from the lowest one, because the index column takes rank 0 there and `needs_delta_model()` looks for the
  main axis at rank 0. Such archives did not open ("value is not a string").
- Reader, m/z interpolation model (`src/util/metadata_model.cpp`): the column is also found under its later names,
  `polynomial_delta_coordinate_interpolation` and `polynomial_delta_coordinate_interpolation_parameters` (current).
- Reader, Numpress and uncompressed m/z chunks in one spectrum (`include/mzpeak/data/encoding.h`): a main axis with
  both columns is decoded row by row by its `chunk_encoding` (`Decoder::grid()`). Only the Numpress column was read
  before, so that a spectrum with a chunk of one point, which mzPeakConverter stores uncompressed, failed with a
  count error.
- Reader, delta encoded and uncompressed m/z chunks (`include/mzpeak/data/transformer/primary.h`): a `chunk_end` of 0,
  which the reference writer records for a chunk of one point, is accepted, as for grid chunks. Such archives failed
  with "chunk_start exceeds chunk_end".
- Run metadata (`src/run_metadata.cpp`): the names of Draft 6 of the specification (`c376de7`) are written, `software_id` (before:
  `software_reference`) and `default_instrument_configuration_id` (before: `default_instrument_id`); both are read.
- `sources.cmake`, `CMakeLists.txt`, this file.

## Updating

Before refreshing, capture the complete local changes relative to the **currently
pinned** fork revision. Use an empty temporary directory outside both repositories.
Set `fork` to the absolute path of the fork checkout, `vendor` to this directory,
`pin` to the commit above and `next` to the proposed revision. In the fork checkout, fetch the upstream repository
as `upstream` and check `git log "$pin"..upstream/trunk -- include src` and
`git diff "$pin" "$next" -- include src` before applying any changes.

```sh
set -eu
mkdir base local fresh
git -C "$fork" archive "$pin" include src | tar -xf - -C base
cp -R "$vendor/include" "$vendor/src" local/
git diff --no-index --binary base local >openms.patch || test $? = 1
git -C "$fork" archive "$next" include src | tar -xf - -C fresh
if test -s openms.patch; then
  grep '^diff --git' openms.patch
  (cd fresh && git apply -p2 ../openms.patch)
fi
diff -ru local fresh
```

With `next=$pin` the final diff must be empty. This checks the recipe only.
Compare every patch path and hunk with the list above. For a new revision,
review the final diff (exit 1 indicates differences). If application fails,
start from the clean new archive and port only the remaining local changes,
file by file. A three-way merge from the old `1d487a3` pin can silently add
a second type mapping on the other side of the representation entry.
Verify exactly one MS:1000559 mapping per spectrum table in
`spectra_index_json()` and `build_run_members()` (including a separate
wavelength mapping). Check `metadata_row()` against the struct field order
before replacing the vendored trees. Regenerate `sources.cmake` from `lib_sources` in
`meson.build` if needed. Update the pin and local changes here. Run the fork's
`run_writer` test and OpenMS `MzPeakFile_test` with mzPeak enabled, including
the SRM, unknown and unmapped spectrum type checks.
