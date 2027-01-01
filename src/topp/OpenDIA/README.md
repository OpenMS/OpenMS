# OpenDIA

Identification-free DIA analysis on a predicted spectral library. Targets and decoys are treated identically; no labels
or external identifications are used.

## One command: `OpenDIA`

```
OpenDIA -in run1.raw run2.raw ... -lib library.pqp [-library:scoring_lib library12.pqp] -out_dir results -threads 8
```

The OpenDIA-specific options are grouped into the `library`, `fasta_library`, `calibration`, `extraction`, `scoring`, `report`, and `ipf` TOPP sections. Shared OpenMS options such as `-debug`, `-threads`, `-log`, and `-no_progress` remain at the top level. Resource-heavy and experimental controls are marked advanced and stay out of the normal parameter view, while remaining available in the generated INI and extended help.

### Several runs at the same time

OpenDIA can analyse several runs of one call at the same time. Each run gets an equal share of `-threads`. When no run
waits any more, the runs that are left share all threads from their next search or scoring step on. The results
do not depend on the number of runs at the same time: each run has its own data and options, and the cross-run reports
get the runs in input order.

- `-parallel_runs 0` (default): automatic. The cores of the job (its CPU affinity and cgroup quota, at most `-threads`)
  give one run for each 16 threads. One run scales to about 16 threads (measured on 16 timsTOF Ultra runs: 74 % of 16
  threads busy, 53 % of 48 and of 96 threads). On 16 cores, 1 run with 16 threads had a 25 to 42 % lower peak memory
  than 2 runs with 8 threads (4 benchmark sets). The 2 runs with 8 threads took 13 to 29 % less time. On 24 to 48
  cores (Orbitrap Astral), 8 threads per run took 18 to 42 % less time than the default. Their peak memory was 1.9 to
  2.5 times higher. Use `-parallel_runs` if the memory is sufficient and the time is more important. With fewer than
  32 cores, the runs go one at a time in input order, and OpenDIA does not measure the memory of a run. With 32 cores
  or more, the largest run (by input size) runs first and alone. OpenDIA
  measures its peak memory and the memory that it keeps, and starts only as many runs as the available memory holds.
  Before each run starts, the available memory must hold one more peak, else the run waits.
  The cross-run pass reuses this measurement, plus twice the largest feature matrix and the largest set of windows on
  disk for each run, if it leaves room for
  more than one run. It then starts as many runs as the cores and the memory allow, and does not first measure one run
  alone.
- `-parallel_runs <n>`: at most `n` runs at the same time, without the measurement.
- The spectrum cache uses one cache for each concurrent run. Make sure that the cache directory has room for the selected number of runs.
  A complete cache stays for a later stage that reads the same run again (FASTA survey to run stage, run stage to
  cross-run pass), but only while the disk has room for one more cache per concurrent run.
  With two or more runs, the cache of the next run is written while the current run scores, if the disk has room for it
  in addition. Otherwise, the next run writes its own cache when it starts. The results are the same.
- With cross-run RT (two or more runs), the feature matrix and the candidate windows of each run wait for the cross-run
  pass on disk, in `opendia_feature_spill/` under `-extraction:spectrum_cache_dir` (`-out_dir` if that is not set, or
  with `-extraction:no_spectrum_cache`). This needs about 1.5 matrix sizes per run in free disk space (the windows are
  about half the size of the matrix). A matrix or a set of windows stays in memory if less than twice its size is free
  when it is written. The `Feature matrix:` and `Windows:` log lines of the run say which. The files are removed when
  they are read back.
- `-memory_limit <GB>`: the memory for the whole process. Default 0: the smallest of the cgroup memory limit of the job
  (also on a cgroup above the task), SLURM's memory request and the free system memory. A container can hide the job
  limits (for example Singularity `--cleanenv`): then only the free memory of the machine is left. Set
  `-memory_limit` in that case. The `Parallel runs:` log line gives the number, the reason and the source of the
  memory limit.

A run alone logs as before. Runs beside others print a live start and finish line, while each complete block is printed in dispatch order. OpenMS log lines emitted by the run thread are included in that run's block; messages from unrelated threads remain live console output.

### Logging

The default `-debug 0` output is a concise run summary. It reports library construction or loading, run progress,
calibration anchors and fit quality, calibrated RT/mass/mobility tolerances, candidate search and scoring totals,
precursor/peptide/protein counts at the reporting q-value cuts (`-report:q`, `-report:peptide_q`,
`-report:protein_q`; 1 % by default) and output timing. The `Overall` line reports `run_seconds`. This
value is the sum of the per-run analysis times. It does not include library preparation, QPX export or report
writing. Use `-debug 1` through
`-debug 9` for stage details without memory diagnostics, or `-debug 10` for the full diagnostic log including memory
and scorer diagnostics.

Per run:
1. **Calibration**, identification-free: library RT to run RT map and tolerance, fragment and precursor m/z offsets and fitted ppm
   tolerance, 1/K0 line, peak-boundary cap. A windowed second pass runs when the whole-run pass finds too few anchors.
   If the library panel also fails in that pass, a spectrum-centric search of the run (`PanelSearch`: pseudo-spectra
   matched to the b/y ions of every target-decoy pair, binomial score) chooses a new panel: the pairs with the best
   scores. `-calibration:panel search` uses that search panel first and the library panel as the fallback.
   The search, grid and interference use 0.6 × the calibrated 1/K0 half width (`-extraction:im_tolerance_scale`, with
   +4.3 % IDs at 1 % true FDP on the r ≈ 7 HeLa entrapment, calibration unchanged). `-extraction:im_tolerance_scale 1` restores
   the calibrated width.
2. **Run survey** with the calibrated library and the spectrum cache of the run (about 1-3 s): a spectrum-centric search
   of every target-decoy pair, then a fragment and MS1 search around the best spectrum of each pair. A survey model
   trained on this run only scores the pairs (pooled pair q-values). The log line `Run survey:` gives the counts.
   - **RT refine**: a ridge RT correction on sequence composition is fitted from the survey pair winners at a fixed
     q ≤ 0.01. `-report:q` does not change this cut. The full search uses the corrected RTs and a narrower RT window.
     With fewer than `-calibration:rt_refine_min_ids` winners, or with `-calibration:no_rt_refine`, it uses the
     calibration RT map.
   - The survey pair winners at q ≤ 0.2 are the claimants of the claim competition (see below).
3. **Candidate search** (the only full search of the run before the cross-run pass): native-scan XIC peak picking, up
   to 28 peaks per precursor (`-extraction:max_peaks 0`, default; a fixed count otherwise). A
   fragment's value in a scan is the sum of the points inside its m/z and 1/K0 window (on diaPASEF, one fragment is
   many points of a frame), as in the extraction grid and the calibration.
   - **Window pruning** (runs with a survey): each precursor keeps its K = 16 best candidates before the next steps. A two-stage fit uses LDA on survey-boundary labels, then a 3-feature logistic fit on the LDA winners. A user-set `-extraction:max_peaks` turns pruning off. Windows without a measurable co-elution score, mostly extra charge states at low load, can be removed. On 5 benchmark sets, the run stage was 4 to 28 % faster, peak memory was 18 to 39 % lower, and precursors at equal entrapment FDP 1 % changed by -0.9 to +0.9 %. If the fit has too few rows, the run keeps all windows. The log has one `Window prune fit:` line and one `Window prune:` line per pass.

4. **Population**: every candidate of each target-decoy pair whose best candidate has at least 3 supporting fragments.
5. **One more pass over the spectra** collects the scoring evidence: 6-fragment traces (each fragment within ±10 ppm,
   `-scoring:trace_tolerance_ppm`) and apex b/y ions (a match counts above the median peak intensity of the spectrum), and the 12-fragment grid of every window. A grid is held only while its
   window is open.
6. **55 scorer features**:
   - search 6 (with the co-elution rank of the peak and the peaks in the window), boundary 5, b/y ions 2, 12-fragment evidence 6, fragment deficit 3, shared-signal interference 4;
   - evidence block 12 (core fragment and MS1 mass error, MS1 co-elution, isotope and area, MS2 area, ion-mobility
     centroid, co-elution and share);
   - matched filter 9 (`mt_`; per-fragment robust z, leave-one-out correlation, cosine, dominance, LLR);
   - charge-state siblings 4 (`s_n`, `s_co`, `s_best`, `s_best_d`, from the first scoring round; see step 7);
   - claim competition 4 (`cc_*`).
7. **Scoring**:
   - `OpenDIA::CrossFitScorer`, three folds by peptide family. Seeds are the calibration anchors' windows and decoy
     windows. The scorer is a small network with a decoy-whitened readout and two self-training rounds (the first also keeps
     the seed positives; more rounds follow while the positives grow by more than the q share), then one window
     per precursor, decoy-tail calibrated scores and pooled paired target-decoy q-values.
   - Sibling rescoring: the sibling features are computed from those out-of-fold scores and the network scores again,
     with the first-run targets at `-scoring:gbm_positive_q` as the seed positives.
   - Hard-negative GBM rescoring: up to three cross-fitted histogram gradient boosting rounds on the final features,
     trained on q ≤ 0.01 targets against all windows of the hardest 2 % of decoy precursors of each fold. Each fold has
     its own model, so targets and decoys compete inside each fold (q = (D + 1) / T per fold), not across folds, and the
     hard decoys are also selected inside each fold. The rounds form one chain with a fixed number of rounds: no round
     is chosen by its target count, because that would select on the statistic that gives the q-values. Only a
     degenerate round (no split, no training rows or one held-out score in a fold) stops the chain at the round
     before. A fold that loses all its targets at q <= `-scoring:gbm_positive_q` in a round keeps its scores of the
     round before. The chain is cross-fitted but not nested: from round 2 on, a fold's model depends on its own decoys
     through the labels of the other folds.
     The scores are on the per-fold decoy tail scale (comparable across folds), the q-values come from the competition
     inside each fold. Both are final.
     The per-fold q-value has a floor: every q of a fold is at least 1 / T, with T the fold's target pair winners.
     Thus a fold needs at least 100 target winners before its own targets can reach q ≤ 0.01. Each fold has its own
     floor. A warning is logged for each fold that has target winners but none at q ≤ 0.01.

**Claim competition.** The full search lets a strong survey result claim shared fragment signal from a weaker
candidate. A precursor can claim only if it is the survey pair winner at q ≤ 0.2. Targets and decoys follow the same
rule. The fixed cut q = 0.2 only selects the claimants. It does not depend on `-report:q`. A survey finds fewer IDs
than a full search: at 100-250 pg (PXD046357, PXD049412) claimants at q ≤ 0.01 alone lost 2.6 % of the precursors.
A claimant ranks by its survey score. It can claim from a window only if its rank is higher than the rank of the window's own precursor.
A precursor that is not a claimant has no rank, so every claimant ranks above it. Precursors of one peptide family share
`family_seed` (the unmodified target sequence). This includes the decoy of a target, its charge states and its modified
forms. A precursor cannot claim from a window of its own family. The rule uses no label other than the survey
q-value. It does not use the target or decoy status. Thus targets and decoys compete with the same chance, and the
paired target-decoy competition stays valid.
The cross-run pass has its own claimants: the pair winners of the run's earlier result at q ≤ 0.01, ranked by their
score there.

Decoys come from the library, or with `-library:decoys predict` (`-library:decoy_model_dir`, `-library:decoy_cache`) pseudo-reversed decoys are
predicted like the targets, matching each precursor charge's fragment-charge cap from the library's annotated detecting target `b`/`y` transitions
of supported charge (allowing a fragment charge present in at least 1% of those transitions for that precursor charge, falling back to
`max(1, min(2, z - 1))` when unannotated).

**FASTA library** (`-fasta` instead of `-lib`; needs a WITH_ONNX build):

```
OpenDIA -in run1.d run2.d ... -fasta human.fasta -fasta_library:prefilter_pairs K -out_dir results -threads 16
```

One fixed library is built for all runs, then the analysis runs on it unchanged.
1. **Candidates.** OpenMS digestion (`-fasta_library:enzyme` Trypsin/P, `-fasta_library:missed_cleavages` 1, `-fasta_library:min_length`/`-fasta_library:max_length` 7-30)
   and modifications (`-fasta_library:fixed_mods` Carbamidomethyl (C), `-fasta_library:variable_mods` Oxidation (M), `-fasta_library:max_variable_mods` 1) give
   target peptidoforms, each with every protein it occurs in. Each target gets one pseudo-reversed decoy (the
   `decoySequences` rule, shared code), and each pair is kept at every charge (`-fasta_library:min_charge`/`-fasta_library:max_charge` 2-4) at which
   the target m/z is in `-fasta_library:min_mz`/`-fasta_library:max_mz` (400-1200). A target with no admissible decoy, or whose decoy equals a
   target or an earlier decoy, is dropped. The library holds complete pairs only. Only residue modifications with a
   UniMod formula are accepted: a terminal modification leaves no pseudo-reversed decoy.
2. **Coordinates.** PeptDeep RT for every peptidoform (library RT = 100 x PeptDeep RT; the calibration maps any
   monotone scale) and, with `-fasta_library:library_im` (auto: for Bruker `.d` and `.d.zip` runs), CCS converted to 1/K0 for every precursor.
3. **Survey library** (`<stem>.candidates.<key hash>.parquet`): every pair gets PeptDeep MS2 once, with the fragment
   rules of step 5. The survey library holds the top 6 fragments, and
   `<survey library>.fragments.parquet` the next ones up to `-fasta_library:fragments`. The survey searches all of them. Up to
   40,000 calibration panel pairs (charge 2, no variable modification or
   missed cleavage, length 7-20, even stride over RT) come first. Only the panel pairs calibrate. A survey run that
   fails calibration on this panel is surveyed again with a panel of the same size from the other runs: the pairs with
   the largest stage-1 score of target or decoy.
4. **Survey** (`-fasta_library:prefilter_pairs K > 0`): per run, the unchanged calibration and a two-stage candidate
   search, with no extraction or scoring. Stage 1 is the calibrated spectrum-centric search (`PanelSearch`) of every
   pair: pseudo-spectra (peak clusters per mobility slice) are matched to the survey fragments of each precursor with
   the calibrated fragment m/z offset and tolerance and the calibrated 1/K0. Each precursor is scored only in its
   calibrated RT window. Its stage-1 score is its best binomial score, and the RT of that spectrum is its apex. The pairs
   of the run are ranked by the larger stage-1 score of target and decoy. For the top
   2 × K pairs of this ranking, stage 2 searches every survey fragment (the survey library and its side file) and the
   MS1 isotopes M0..M2 again, only in ±10 s around the stage-1 apex (from the spectrum cache). Each
   precursor with a stage-2 peak gives one row per run of 15 features: co-elution, fragment support, matched scans, RT
   error, FWHM, peaks in the window, cosine of the apex and area intensities with the library, top-1 and top-3 library
   fragments at the apex, 1/K0 error, MS1 M0 area and apex, MS1 correlation with the fragments and MS1 isotope shape.
   A logistic model of these features is learned on the run set in 2 rounds that start from the stage-1 score:
   positives are targets at pair q-value <= 1 %, negatives are decoys, with 3 folds by pair (each fold is scored by
   the model of the other two). The statistic of a target or decoy is its largest probability over all runs, and the
   pair's raw statistic is the larger of its target and decoy statistics. Thus targets and decoys are selected alike.
   `<stem>.survey.<key hash>.tsv` holds every pair's target and decoy statistic. Then
   OpenDIA pools the statistic. A pair gets the largest statistic of its charge siblings (same target modified
   sequence). It also gets 0.5 × the protein evidence. The protein evidence is the largest mean of the top 3 pair
   statistics over the pair's proteins. The pooling uses only target attributes, so it is symmetric in target and
   decoy. The K pairs with the largest pooled statistic > 0 are kept (ties by FNV-1a of the target TRAML_ID). The
   calibration panel of the final library is the top pairs of the raw statistic (as many as the survey panel pairs,
   each member with a finite library RT and at least 5 final fragments, also statistic-0 pairs if too few have
   evidence). These pairs are always kept. The fixed survey panel is not kept for its own sake.
   `K = 0` runs no survey and predicts every pair.
5. **Final library**: the survey library's PeptDeep MS2 (`-fasta_library:instrument` auto: timsTOF for Bruker `.d` and
   `.d.zip`, SciexTOF for `.wiff`, QE otherwise; `-fasta_library:nce` 30) for both members of each kept pair, with no
   second prediction (`K = 0` predicts here, as it has no survey library). b/y ions of ordinal >= 3, fragment charge <= max(1, min(2, z - 1)), m/z in
   `-fasta_library:fragment_min_mz`/`-fasta_library:fragment_max_mz` (200-1800), top `-fasta_library:fragments` (12) by intensity. A pair is dropped if a member
   has fewer than 3. `<stem>.library.parquet` holds them all (scoring uses the top 12) and
   `<stem>.library.search.parquet` the top 6 (search).

Every file has a `.key` next to it (FASTA SHA-1, settings, model SHA-1s, OpenMS revision; for the survey and final
library also the search settings, K and each run's path and size). A file whose key matches is reused, so a study pays
for prediction once (`-fasta_library:library_cache`, default `out_dir`). `-fasta_library:survey_only` stops after the survey and logs the full survey path (the file name holds the key hash).

**Prediction store.** PeptDeep RT, CCS and MS2 predictions go to a store that all runs and studies share
(`-fasta_library:prediction_store`). OpenDIA predicts only the inputs that are not in the store. Empty (default): the
directory in `$OPENDIA_PREDICTION_STORE`, else the user cache directory (`$XDG_CACHE_HOME/OpenDIA/predictions` or
`~/.cache/OpenDIA/predictions`, `~/Library/Caches/OpenDIA/predictions` on macOS, `%LOCALAPPDATA%\OpenDIA\predictions`
on Windows). `none`: no store. The store keys each prediction by the model file content, the input sequence, the
charge, the NCE and the instrument, so models and settings never mix.
- MS2 values are kept as a 16-bit code of ln(intensity) over [1e-4, 1] (at most 0.007 % relative error). OpenDIA uses
  the coded value also for predictions that it makes itself, so the results do not depend on the store content.
- Many processes on many nodes can use one store (also on NFS). A writer writes a new segment file under a temporary
  name, then renames it. Readers take no lock. Above 8 segments, one process merges them.
- Above 20 GB, the store removes whole namespaces (one model each) by least recent use, never the one in use.

Caveat: the survey uses the same runs as the analysis. Selection by max(target, decoy) keeps a null pair's target and
decoy exchangeable, and this behavior is checked on entrapment data.

**Library format.** `-lib` and `-library:scoring_lib` take a PQP or an OpenDIA Parquet library (`.parquet`); `-lib` also
takes an OpenSWATH TSV library, which is read into a Parquet copy that is the library from then on (not with
`-library:decoys predict`, which reads the TSV itself). A PQP of at least
100,000 fragments is converted once, without any option: `<stem>.opendia.parquet` is written next to it (temporary name,
then rename) and later runs read it instead while the PQP keeps its size and modification time. If the directory is
not writable the PQP is read each run. Both formats give the same in-memory library, so results are byte-identical.
The Parquet file (schema version 1, zstd) has one row per fragment in library order: precursor index, ID, TRAML_ID,
decoy, m/z, charge, library RT and 1/K0, sequence, proteins, transition ID, product m/z, intensity, ion type, ordinal,
charge and intensity rank within the precursor; precursors without fragments are one row without a fragment.
`-library:decoys predict` still needs a PQP or an OpenSWATH TSV.

**Library memory.** Parquet inputs and valid automatic caches are decoded one row group at a time into a compact
analysis table. Search fragments retain only m/z, intensity and the numeric transition ID. Precursor IDs and protein
sets are interned, and folds, pair hashes, decoy partners and sibling groups are computed once. A separate scoring
library is streamed into the twelve lowest transition IDs per precursor, not retained as another library. Calibration
and trace collectors read indexed coordinates. Search applies calibration and RT corrections on the fly, without
copying the library for any pass. RT refinement keeps feature rows only for its training IDs and predicts the
remaining rows individually. The first PQP read still materializes the source library to create the automatic cache.

Across runs, a precursor's global q-value comes from its best run score, by paired target-decoy competition.

## Results and evidence

QPX is the canonical low-level evidence dataset. It is a directory of linked Parquet views, not a single `.qpx`
file. High-level reports are separate convenience views. Scoring, candidate selection, RT boundaries and raw MS2
areas are unchanged by the export layer.

| Output in `-out_dir` | Contents |
| --- | --- |
| `qpx/opendia.feature.parquet` | Every final-scored candidate peak, including decoys, with QPX identities, peptide metadata, boundaries, scores and q-values. Windows with `NOT_KEPT` are omitted. |
| `qpx/opendia.pg.parquet` | Run-level target and decoy protein-group evidence, quantities and independent protein-group q-values |
| `qpx/opendia.run.parquet`, `qpx/opendia.sample.parquet`, `qpx/opendia.provenance.parquet` | Run/channel bindings, unannotated injection sample identifiers, calibration and processing/threshold metadata |
| `qpx/opendia/<run>.candidates.parquet` | All candidate scorer features and full-precision diagnostic values, including `NOT_KEPT` windows, linked by `feature_id` |
| `qpx/opendia/inference.parquet` | Full-precision peptide/protein best scores, p-values, q-values and PEPs in all three contexts |
| `precursors.tsv` | Every retained precursor winner across all runs, including decoys and rows failing reporting cuts |
| `precursor_matrix.tsv` | Target precursor raw MS2 areas passing both run and global peak-group cuts |
| `peptides.tsv`, `peptide_matrix.tsv` | Modified-sequence evidence and target peptide quantities, with charge states collapsed |
| `protein_groups.tsv`, `protein_group_matrix.tsv` | Protein-group evidence and target protein-group quantities |
| `peptidoforms.tsv`, `peptidoform_matrix.tsv`, with `-ipf:enable` | Inferred peptidoforms (site localization of the `-ipf:modifications`) and their quantities |
| `failed_runs.tsv` | One line per run that was skipped, with the reason (only the header when every run was analysed) |
| `<run>.calibration.parquet` | Full calibration sidecar with model metadata and one row per calibration panel member |
| `parameters.ini` | Effective CLI parameters, including libraries, seed, threads and reporting cuts |
| `<run>.xipm`, with `-report:peakmaps_out` | Optional measured MS1/MS2 peak maps for visualization |
| `<run>.features.tsv`, with `-report:features_out` | Optional scorer-feature dump |

`-report:output_format tsv|parquet|both` chooses the high-level table/matrix formats. The default is TSV. QPX and XIPM
remain Parquet regardless of this option. The precursor table includes original precursor ID, modified and
unmodified sequence, charge, proteins, available genes, RT apex/start/end in seconds, raw MS2 area, discriminant
score, decoy status, run/global precursor q-values, all-context peptide/protein q-values, p-values and PEPs, and reporting pass flags. Missing
annotations and unestimable level q-values are `NA` in TSV or null in Parquet, not invented values.

### Configurable reporting filters

`-report:q 0.01`, `-report:peptide_q 0.01` and `-report:protein_q 0.01` are the defaults. Precursor quantities require both run-level
and global precursor cuts. The global cut controls the search over the whole library. The run q of a precursor that passes
it is therefore estimated only over the confident library (the target-decoy pairs whose target passes the global cut, as
the match-between-runs pass of DIA-NN). Other precursors keep the run q of the whole-library search. Peptide/protein
quantities require their selected-context and global cuts in addition.
`-report:inference_context run-specific|experiment-wide|global` selects the reporting context (default `run-specific`).
With `global`, a peptide or protein group is gated on its global q alone, and a run value still needs a precursor that
passes the cuts in that run. All three
contexts remain exported, and explicit run-specific columns never change meaning with this option. These options
filter reports and quantities, not the underlying candidate evidence.

- Peptide quantities additionally require peptide cuts. A peptide is a **canonical modified sequence**, summed across
  accepted charge states. Different modifications remain separate analytes, consistent with PQP peptide identities.
- Protein quantities require the peak-group and protein cuts, independently of the peptide reporting cut. Every
  modified peptide with a supplied accession contributes to exactly one protein group, its razor group. The protein
  score is the sum of the positive peptide log-odds log10((1 - PEP) / PEP) of the group: a peptide counts when its run
  PEP is below 0.5. A group without such a peptide has the largest peptide log-odds (a peptide without a PEP counts
  as PEP = 1). Equal scores are ordered by the best precursor score of the group in the run, kept below the next
  larger protein score of the run.
  The `protein_groups` files contain inferred indistinguishable groups. A shared peptide goes to its candidate group
  with the largest sum of positive global peptide log-odds (the observed evidence of the group). Ties use the number
  of library peptides of the group, then the group name. Targets and decoys use the same rule. The assignment uses
  the global PEP over all runs, so a run analysed alone can give a different assignment. QPX `unique` is true only
  when all accessions of the peptide are in its assigned group.
- Peptide and protein inference is OpenDIA's own `EntityInference` (`source/results/EntityInference.cpp`), the
  method of PyProphet and Rosenberger et al. (2017), DOI `10.1038/nmeth.4398`, with PyProphet's default settings.
  It uses only OpenMS's general `MultipleTesting` statistics, no OpenSWATH code. Best entity scores are selected
  before report filtering. Target and decoy classes remain separate. A matched decoy takes its candidate groups from
  its target precursor, so the decoy accession prefix is not used. Then it uses the same razor rule with the decoy
  evidence. Decoy groups are named `DECOY_` plus the target-space group name. Peptide mappings keep the source decoy
  accessions.
- Run-specific statistics use separate distributions per run. Experiment-wide statistics pool entity/run best scores.
  Global statistics use the best score per entity over all runs. The defaults are empirical p-values, bootstrap
  pi0 estimation and probit local-FDR estimation. Unestimable contexts are null with explicit warnings, without a
  substitute estimator. Successful contexts/runs remain available. Reusing the established method is not an empirical
  guarantee of true FDR calibration on every OpenDIA dataset.
- Quantities are **raw integrated MS2 areas summed without normalization, imputation or MaxLFQ**. On diaPASEF, each
  fragment value in a scan is the sum of the points inside its m/z and 1/K0 window, so these areas are on a different
  scale than the areas of OpenDIA versions that used the most intense point. Missing matrix cells are `NA`/null. A genuinely measured zero stays zero. Matrices contain targets only.

OpenDIA supplies opaque QPX feature IDs generated from run name, original precursor ID and candidate row, avoiding
rounded-RT collisions. The producer composite is recorded in the footer and checked independently of QPX's default
identity recipe. Full-precision numeric `opendia_*` columns remain in the linked producer candidate diagnostics.
Canonical QPX uses standards-compliant nullable string `x_opendia_*` extensions for producer-specific values, with
round-trip numeric representations where needed, alongside its standard float32 fields. The canonical feature view
omits windows that the final scorer did not keep. The linked producer candidate diagnostics retain those windows and
their features. Nonwinning scored candidates retain their features and diagnostics, but no measured intensity or unmasked final
score is fabricated. Unavailable observed m/z, PEP, scan IDs and fragment measurements remain absent/null. The
library's predicted fragment intensities are never presented as measured fragment evidence.

### Optional visualization evidence

`-report:peakmaps_out` writes native OpenMS `.xipm` peak maps from a separate spectrum replay after final scoring, while
the run-local cache is still available. `-report:peakmaps_q` selects run-level precursor winners (default 0.01),
`-report:peakmaps_rt_padding` adds seconds around each winning RT boundary (default 15), and `-report:peakmaps_decoys` includes
passing decoys. Maps contain actual m/z, RT, available mobility and intensity samples for precursor MS1 and search
fragment MS2 channels. When the library annotates a fragment, its MS2 channel has that annotation in `ANNOTATION`
(for example `y7^1`), so viewers can label it the same way in every run. OpenDIA rebuilds this annotation from the
fragment type, ordinal and charge of the library. It does not copy the `ANNOTATION` column of a PQP, so a neutral loss
that is not in the fragment type (for example a PQP with `TYPE` `y` for `y7-H2O`) is not shown. Precursor MS1 channels,
fragments without a type and fragments of an unrecognized type have a null `ANNOTATION`. OpenDIA normalises the fragment
type of a PQP and of a Parquet library in the same way (for example `b-H20` becomes `b-H2O`).
This is optional additional I/O, not another scoring pass. Without the flag there is no
peak-map extraction overhead. XIPM is separate from QPX for now, with candidate identifiers linking the evidence.

**Raw files** need a .NET 8 runtime (set `DOTNET_ROOT` if it is not in a standard location); mzML works without it.

**Cost** on one Astral 15 min raw file (8 threads): about 8-10 min and 9.6 GB peak.
- Search: 30-40 s.
- Evidence pass: 5-6 min. It holds about 90,000 open 12-fragment grids and the 6-fragment trace tensor of 1.6 M windows.
- Scorer: 1-2 min.
- Calibration adds 1-2 passes; the run survey takes 1-3 s from the spectrum cache.

## Interference features

Co-eluting precursors in one isolation window often share fragment m/z. A candidate that borrows a strong ion from its
neighbour then looks better than it is, and a real peptide whose fragments overlap a neighbour looks worse.

`OpenDIA::InterferenceResolver` links candidate peaks of different precursors that:
- are in the same isolation window;
- overlap in RT;
- share a fragment within the fitted tolerance.

For every link, the claimant's abundance is estimated from its own unshared fragments. Its elution profile gives how
much of the shared signal it explains in the candidate's window, and that part is removed. Four features describe the
result:
- `i_explained`: the explained share of the central signal;
- `i_libcos_resid`: the library cosine of the residual;
- `i_dlibcos`: the change in that cosine;
- `i_nclaim`: log(1 + claimants).

**Validation** (Astral entrapment raws 01/02, 12-fragment DIALibGen library):
- **Python prototype:** added to the prototype's scorer, it raised N at entrapment FDP 1 % from 1694 / 1628 to 1879 / 1921 (frozen seed).
- **C++ implementation:**
  - +143..+185 (raw01) and +260..+367 (raw02) at 1 % over five training seeds, against +118..+185 and +199..+351 for the Python features.
  - At 2 % the raw01 gain depends on the seed: +14..+131.
  - Entrapment FDP_c at q ≤ 0.01 stayed ≤ 0.0071.
- **Benchmark-specific share:** about a third of the raw02 gain comes from same-composition entrapment/parent pairs that only exist in the benchmark.

## Module layout

`OpenDIA.cpp` is the command-line entry point. Core headers in `include/` and implementations in `source/` use
the same module directories, with no `OpenDIA` prefix on header or implementation filenames:

| Module | Files |
| --- | --- |
| `workflow/` | `Workflow`, `FastaWorkflow`, `CrossRunRT`, `FeatureSpill`, `RunPool`, `RunLog`, `RunDataError`, `SurveyModel` |
| `library/` | `Library`, `LibraryParquet` |
| `library/openswath/` | `OpenSwathFormats` (the OpenSWATH file-format boundary: TSV and PQP reader/writer) |
| `library/preparation/` | `Assay`, `DecoySequences`, `AssayPrediction`, `PredictionStore`, `Preparation`, `FastaLibrary` |
| `io/` | `SpectrumCache`, `PeakMapExport` |
| `results/` | `Annotations`, `EntityInference`, `Quantification`, `QpxExport`, `ReportExport`, `StagedFiles` |
| `calibration/` | `Calibration`, `PanelSearch`, `RTMap`, `RTRefine` |
| `extraction/` | `Search`, `Traces`, `FragmentGrid`, `IonGrid`, `PeakPicker`, `MzIndex`, `ParallelSort` |
| `features/` | `PeakFeatures`, `Interference` |
| `scoring/` | `Scorer`, `GBM` |
| `ipf/` | `Peptidoforms`, `Evidence`, `Inference`, `RunInference`, `CrossRun`, `Report` |
| `common/` | `CompetitionQ`, `IonMobility`, `Median`, `ParallelError`, `PyProphet`, `Random`, `ResidueLetters` (small helpers that several modules use) |

Includes are qualified relative to `include/`, for example `#include <extraction/Search.h>` and
`#include <library/Library.h>`. Header-only components and implementations without a separate header remain in
their module directory, so the mirrored layout does not require artificial header/source pairs.

Library preparation owns separate assay records, pseudo-reverse sequence generation and direct PeptDeep inference.
`Preparation` composes these into the existing predicted-decoy workflow. It has no analysis-state or file-format
ownership. `library/openswath/OpenSwathFormats` adapts PQP records through `TransitionPQPFile` and reads OpenSWATH TSV
libraries. It is the only OpenDIA code that uses OpenSWATH classes (`TransitionTSVFile`, `TransitionPQPFile`,
`OpenSwathLibraryIDNormalizer`), and its header exposes OpenDIA types only (`no_openswath.cmake`). `FastaLibrary` composes the shared decoy rule
and direct PeptDeep inference into FASTA candidates and the survey and final Parquet libraries (streamed with
`ParquetLibraryWriter`); `FastaWorkflow` adds the survey (`RunAnalysis::survey`) and the cache.

Tests remain flat in `test/`, with filenames such as `Workflow_test.cpp`, `FragmentGrid_cases.inc` and
`no_openswath.cmake`. Build targets and CTest names retain their `OpenDIA` prefixes, independently of source filenames.

## Tests

Run `ctest -R 'OpenDIA'` to include the TOPP INI/CTD checks as well as the core tests.
- **Output tests:** `OpenDIAQuantification_test` checks independent hand-counted level competition, shared peptides,
  missing counterparts and raw-area aggregation. `OpenDIAQpxExport_test` and `OpenDIAReportExport_test` inspect
  linked IDs, schemas, precision, null/zero handling, decoys, matrices and publication with rollback. When a later
  rename fails, OpenDIA restores the previous report set. The publication is not atomic for concurrent readers.
  `OpenDIAPeakMapExport_test` round-trips real sampled points through the native XIPM reader.
  `OpenDIAAnnotations_test` checks optional PQP/Parquet gene metadata.
- **`OpenDIAPreparation_test`:** sequence and annotation eligibility against the legacy decoy generator.
  With ONNX, **`OpenDIAPreparation_prediction_test`** also checks real-model assay predictions, field-by-field
  parity with the legacy preparation path outside charge-2 decoys, and the per-precursor-charge fragment-charge cap
  on both `1+`-only and mixed `1+`/`2+` charge-2 target libraries. Legacy dependencies occur only in these test oracles.
- **`OpenDIAFastaLibrary_test`:** the shared pseudo-reverse rule (also through `decoySequences`), ion ladders against
  `AASequence`, the survey and predicted fragment rules, candidate pairs, proteins and modifications from a small
  FASTA, the calibration panel stride, pair selection and the streaming Parquet writer. With ONNX, the survey and final
  library round trip with real models.
- **`OpenDIAWorkflow_test`:** compact-table grouping, top-twelve scoring, identities, moves and partial-cache fallback
  against an independent materialized library oracle, including shuffled/interleaved fragments.
- **`OpenDIACalibration_test` and `OpenDIATraces_test`:** indexed and Library-based collector equivalence, including
  fragment ties, repeated precursor windows, mobility and b/y-ion callbacks.
- **`OpenDIARTRefine_test`:** byte-identical ridge fits, out-of-fold predictions and final predictions from full-library
  and training-only feature matrices, with an identical all-library vocabulary.
- **`OpenDIAScorer_test`:**
  - gradients against finite differences;
  - the readout in closed form;
  - paired competition on a hand example;
  - tail calibration monotonicity;
  - thread independence and recovery of a synthetic population.
- **`OpenDIAFragmentGrid_test`:** the 12-fragment and deficit formulas against numpy reference values, and the streaming grid collector against a brute-force fill.
- **`OpenDIAInterference_test`:** the explained share against an all-pairs brute force.
