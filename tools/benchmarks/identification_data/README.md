# IdentificationData native I/O benchmark

Build against a Release OpenMS build with its dependencies available:

```bash
cmake -S tools/benchmarks/identification_data -B ../id-benchmark \
  -DOpenMS_DIR=/absolute/path/to/OpenMS-build -DCMAKE_BUILD_TYPE=Release
cmake --build ../id-benchmark
```

Each operation runs in its own process so peak RSS from owning construction does not
contaminate the standalone streaming measurements. Outputs are operation, match rows,
seconds and a score checksum, separated by tabs. Additional dimension and size lines
start with `#`. Every operation checks record counts. `scan` projects numeric score
columns without molecule, evidence, annotation or metadata payloads; `full-scan`
decodes every match field. The checksum sums the first score column where present;
it is a consistency check, not a comparable scientific score across different runs.

For an existing search result, one invocation separates XML parsing, owning conversion,
native writing, projected scanning and full scanning:

```bash
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark \
  idxml /data/search.idXML /data/search-native.idparquet
```

The repository contains an MS-GF+ result with modifications, target/decoy annotations,
protein sequences and repeated search metadata. From the repository root:

```bash
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark \
  idxml src/tests/topp/IDFilter_missed_cleavages_input.idXML \
  ../msgf-native.idparquet
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark scan ../msgf-native.idparquet
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark full-scan ../msgf-native.idparquet
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark load ../msgf-native.idparquet
```

`idxml` checks that importing preserves query and match counts and that both native
scans reproduce those counts and the owning score checksum. It reports input/native
bytes, Parquet file count, run/source dimensions and resident manifest text bytes.
Its scan timings are warm immediately after writing. Its process-wide peak RSS includes
XML parsing and conversion with both representations resident, even though those
objects are released before scanning. Use the separate `scan` processes above for
streaming peak RSS. The small bundled result exercises realistic record structure;
use a complete local search result for representative throughput.

Synthetic scaling examples:

```bash
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark generate sample.idparquet 1000000 1000
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark scan sample.idparquet
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark full-scan sample.idparquet
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark filter sample.idparquet reduced.idparquet
/usr/bin/time -v ../id-benchmark/IdentificationDataBenchmark load sample.idparquet
```

This deliberately simple synthetic workload has two score columns, repeated molecular
strings and parent evidence, and one candidate per query. It isolates storage/scan
scaling; it is not a representative estimate of biological sequence diversity, inference
cost or compression ratios. Output directories must not already exist. Report compiler,
build flags, dataset dimensions, filesystem cache state and peak RSS with timings.
The benchmark never overwrites or removes an existing output directory.

Pooled inference can be measured separately:

```bash
OMP_NUM_THREADS=1 /usr/bin/time -v ./IdentificationDataBenchmark inference 100000 10
```

This mode uses 10,000 distinct peptidoforms and 2,000 proteins with consistent
mappings across runs, and validates the contributing-run count. Its graph
is synthetic; inference cost for other ambiguity structures can differ substantially.
Results are not committed: they depend on hardware, build flags and filesystem cache state.

## Comparison against legacy

`IdentificationDataLegacyBenchmark` compares idXML and the owning native format
with equivalent modified-peptide input. (The four-table PSM Parquet bundle of
OpenMS 3.6 is no longer supported.) Run on Linux:

```bash
python3 tools/benchmarks/identification_data/run_legacy_comparison.py \
  ../id-benchmark/IdentificationDataLegacyBenchmark ../legacy-comparison-results
```

The output directory must not exist. Configure runtime library/data paths for your
OpenMS build first. The driver measures fresh-process peak RSS, rotates read order,
and includes one warmup plus three measured reads per format.

Compare serial and threaded native I/O with idXML:

```bash
python3 tools/benchmarks/identification_data/run_legacy_comparison.py \
  ../id-benchmark/IdentificationDataLegacyBenchmark ../thread-comparison \
  --formats idxml native --cases 1000000:1 1000000:1000 \
  --native-threads 1 2 4 8
```

`--cases` accepts `PSMS:RUNS` pairs. `--read-repetitions` defaults to three measured
reads after one warmup. Each native worker count gets its own regenerated dataset;
all variants must retain the same content digest. Native I/O uses a private CPU
pool per operation and does not change Arrow's global pool. Native single-threaded
operation remains the default.
The output includes the method, raw phase timings, process CPU time and peak RSS.
Process CPU/RSS includes verification and, for writes, generation and conversion;
the separate I/O wall-clock phases exclude that work.

## Many runs

`IdentificationDataManyRunsBenchmark` measures reading bundles with many small runs: `inspect()`,
the size of `manifest.json`, the time to the first batch and to the end of
`IdentificationDataArrow::matchStream()` over all runs (score columns only, and score plus metadata
columns), `loadRun()` of the last run and `load()`. The driver writes one bundle per number of runs
and kind of metadata keys, then runs each operation in its own process (one warmup, then the median
of `--repetitions`, default three) and checks that the streams and `load()` reproduce the written
rows and primary scores:

```bash
python3 tools/benchmarks/identification_data/run_many_runs.py \
  ../id-benchmark/IdentificationDataManyRunsBenchmark ../many-runs-results
```

The defaults are 1,000 and 10,000 runs (`--runs`) of 100 queries with one match each
(`--matches-per-run`). Every other match has one value in the generic metadata list; `--keys`
selects how many distinct keys the bundle has: `0` (none), a number (keys shared by the runs, each
run uses up to 50 consecutive ones) or `own` (every value has its own key, so every run has 50 keys
of its own, as converter traces had). Each key is in under 10% of the matches, so the writer chooses
no typed `meta_` column for it. Runs are written with `IdentificationDataFile::Writer`, as a producer
of many runs would write them; the run settings name a software, charges, modifications and
tolerances. The stream is read through the Arrow C stream interface (`arrow_c_stream.h`), as
pyOpenMS reads it, so the program links no Arrow library of its own. `summary.md` holds the table,
`measurements.json` the phases, counts, CPU time and peak RSS of every process.

## Multirun workflow

`IdentificationDataWorkflowBenchmark` runs a workflow over per-run bundles on the owning model and
reports each step with its time, its peak RSS (the peak is reset before the step through
`/proc/self/clear_refs`, so it includes what earlier steps left resident; Linux only) and the RSS
after it:

1. load of the bundles with `FileHandler` and repeated `IdentificationData::merge()` into one
   dataset, as IDMerger does (load and merge times are also reported separately, with the first and
   the last merge);
2. Arrow extraction of the score columns and keys (`ArrowTableStream::exportMatches()` with a
   projection, i.e. `IdentificationDataArrow::matchTable()`, read through the Arrow C stream
   interface);
3. a rescoring patch that adds a score column computed from the extracted scores
   (`IdentificationDataArrow::applyPatch()` with `add_scores`);
4. FDR on the new score (`FalseDiscoveryRate::applyToObservationMatches()`, best match per spectrum);
5. best-match filtering and a q-value filter at 1% (`IDFilter::keepBestMatchPerObservation()`,
   `IDFilter::filterObservationMatchesByScore()`);
6. pooled protein inference over all runs (`IdentificationDataInference::infer()`), attached to the
   dataset;
7. store as `.idparquet`, and legacy export (`IdentificationDataAdapter::toLegacy()` with
   `LossPolicy::ALLOW`, since the added scores are secondary) and `IdXMLFile::store()`.

```bash
python3 tools/benchmarks/identification_data/run_workflow.py \
  ../id-benchmark/IdentificationDataWorkflowBenchmark ../workflow-results
```

The defaults are 10 runs of 100,000 matches and 100 runs of 10,000 (`--cases RUNS:MATCHES`) and
three repetitions, each in a fresh process on the same generated inputs; `summary.md` holds the
medians. Each input bundle has one run (as a search engine adapter writes it) with two candidates
per spectrum: 60% of the first candidates are correct targets with higher scores, the others are
targets or decoys of 20,000 peptides of 4,000 proteins (every seventh peptide shared with a second
protein), with a search score, a posterior error probability and two metadata values per match.
The workload is synthetic: score distributions, sequence diversity and protein ambiguity of real
searches differ.

The `rows` column counts the matches in the dataset after the step, except for the extraction and
the patch (rows read and written), FDR (matches that received a q-value), inference (proteins) and
the idXML store (peptide identifications). `applyPatch()` edits copies of the runs it changes and
swaps them in after the last batch, so the peak of that step includes a second copy of the edited
runs, and the RSS of the process stays close to that peak after the step.
