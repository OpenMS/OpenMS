# PLAN_PRIDE_BENCH: OpenDIA against DIA-NN 2.2 on 8 PRIDE datasets, with entrapment (30 November 2026)

Written before any benchmark run. Code: OpenMS **431aa83ab7** (PR stack head, `pr/opendia-06-doc-cleanup`).

## Why this plan
- The reviews of #11014-#11019 ask for measurements that the single-file HeLa and Astral gates do not give:
  - more datasets, instruments and species;
  - IDs at precursor, peptide, protein and protein-group level;
  - wall time and memory against DIA-NN;
  - the effect of the input format (vendor file against mzML).
- This plan is **descriptive**. It has no pass/fail gate. Every number in the result comes from the files that this
  plan names, graded by the evaluator that this plan freezes.

## Datasets (8)
All runs were downloaded from the PRIDE archive (HTTPS). The selection was made from the file names and the
ProteomeXchange metadata only, before any search.

| ID | PXD | Instrument | Sample | Runs searched together | Entrapment DB |
|---|---|---|---|---|---|
| D1 | PXD028735 | timsTOF Pro, diaPASEF | HYE mix A and B, E. coli only | Condition_A_Sample_Alpha_01, Condition_B_Sample_Alpha_01, Ecoli_01 (.d) | hye |
| D2 | PXD028735 | Q Exactive HF-X, DIA | HYE mix A and B, E. coli only, human only | AIF Condition_A_Sample_Alpha_01, Condition_B_Sample_Alpha_01, Ecoli_01, Human_01 (.raw) | hye |
| D3 | PXD046444 | Orbitrap Exploris 480, 30 SPD | HYE ratios E45H50Y5 and E5H50Y45 | DIA_1 and DIA_2 of each (.raw) | hye |
| D4 | PXD046283 | Orbitrap Astral, 60 min | HEK293T dilution 100, 300, 1000 ng | replicate 01 of each (.raw) | human |
| D5 | PXD088052 | Orbitrap Astral | mouse liver | PA1_1, PB1_9, PC1_17 (one per group, .raw) | mouse |
| D6 | PXD055981 | timsTOF Ultra, 200 SPD | HYE (H1E-A) amount series 0.75, 1.5, 3, 15 ng | first H1E_A run of each amount (.d) | hye |
| D7 | PXD071205 | Orbitrap Astral, 15 min, 50 ng | human / E. coli, conditions A, B, C | TE_15min_50ng REP1 of each (.raw) | he |
| D8 | PXD027359 | timsTOF Pro, diaPASEF | HeLa 400 ng and 50 ng (5.6 min) | 7546, 25186 (.d, already on codon) | human |

Coverage: Thermo .raw on 3 instrument types (D2-D5, D7), Bruker .d on 2 (D1, D6, D8), single species human (D4, D8),
mouse (D5), E. coli (D1, D2 Ecoli runs), two dilution series (D4, D6), three-species mixtures (D1-D3, D6). SCIEX data
is not used.

## Databases
- UniProt reviewed proteomes: human = the FASTA of all earlier gates (b205ed99, 20,431), mouse UP000000589 (17,279),
  yeast UP000002311 (6,067), E. coli K-12 UP000000625 (4,403), downloaded 30 Nov 2026 (`fasta/`). hye, hy, he are
  concatenations. No contaminants.
- **Entrapment:** FDRBench 1.1.1 (zip d1740d90, jar 45817391), the README protein-level command, unchanged:
  `java -jar fdrbench-1.1.1.jar -level protein -db X.fasta -o X_fdrbench.fasta -I2L -diann -uniprot -fix_nc c -check`.
  The human output is byte-identical to the earlier `human_fdrbench.fasta` (4d6272d4). One shuffled entrapment protein
  per target protein, so r = 1.
- Pair maps (`paired.py`, composition-checked): human 2,274,707, mouse 1,994,641, hye 3,132,791, he 2,522,133 pairs
  (`pairmap_check.txt`).
  **One evaluator change:** a pair whose target contains a non-standard letter (X) and whose composition differs is
  now dropped and counted, not a reason to reject the whole map. FDRBench rewrites X in the entrapment. Mouse and
  E. coli proteins have X. Counts: mouse 110, hye and he 21. Human is unchanged (0 such pairs, same map size as
  before).

## Tools and settings
- **OpenDIA:** `opendia-bench-20261130.sif` (sha256 012e70e5), binary 5fdae2ce (the tip build), PeptDeep models of the
  build tree. Defaults, with these exceptions:
  - `-fasta_library:instrument ThermoTOF` for the Astral datasets (D4, D5, D7). Auto would select QE.
  - D8 as mzML: `-fasta_library:instrument timsTOF -fasta_library:library_im on` (auto keys on the `.d` suffix).
  - `-extraction:spectrum_cache_dir` on node-local /tmp (outputs are the same; I/O placement only).
  - A cold library cache in the run directory.
- **DIA-NN 2.2.0** (Academia): the existing `diann:2.2.0` image plus the Ubuntu .NET 8 runtime, needed to read .raw on
  Linux (`diann-2.2.0-dotnet.sif`, sha256 76b77fd0). Library-free FASTA search, settings matched to the OpenDIA
  defaults: `--fasta-search --predictor --gen-spec-lib --cut K*,R* --missed-cleavages 1 --min-pep-len 7
  --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 4 --min-pr-mz 400 --max-pr-mz 1200 --min-fr-mz 200
  --max-fr-mz 1800 --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M --qvalue 0.05 --matrices`. No MBR
  (`--reanalyse` off), mass accuracy and scan window automatic (DIA-NN defaults).
- Both: 16 threads, one job per dataset with all its runs, codon `standard` nodes, `/usr/bin/time -v`, node CPU model
  logged. Script: `run_bench.sbatch`.

## Arms
- Native format: D1-D8 for both tools (16 jobs).
- **Format:**
  - Thermo: D2 (QE HF-X) and D5 (Astral) converted with ThermoRawFileParser 1.4.5 (`-f 2`, indexed mzML, vendor
    centroiding). Arms: mzML for both tools, mzML.gz (gzip -6 of the same file) for OpenDIA. DIA-NN does not read
    mzML.gz.
  - Bruker: D8 converted with the OpenDIA image's FileConverter (diaPASEF frames to mzML with a 1/K0 array). Arms:
    mzML and mzML.gz for OpenDIA only. DIA-NN does not support timsTOF data as mzML.
  - Conversion wall time and peak RSS are reported apart from the search.

## Evaluator (`eval_bench.py` + `paired.py`, frozen here)
Per run, at each tool's own run-level q <= 0.01 (DIA-NN `Q.Value`, OpenDIA `run_q_value`). Entrapment = every protein
of the entry ends with `_p_target`.
- **Precursors:** native count (modified sequence, charge) and the paired-estimator key (unmodified sequence with
  I->L, charge, number of modifications). FDP lower = N_E/N, combined = 2 N_E/N (r = 1), paired = FDRBench eq. 4.
  Paired needs a score: OpenDIA `discriminant_score`, DIA-NN the rank by (Q.Value, PEP).
- **Peptides:** distinct unmodified sequences (I->L) of accepted precursors.
- **Proteins:** distinct accessions with an accepted precursor that maps to that protein only. There is no
  protein-level q here, so its entrapment fraction is expected to be higher than at precursor level.
- **Protein groups:** OpenDIA `protein_groups.tsv` targets at run_q_value <= 0.01 (run-specific context); DIA-NN
  distinct `Protein.Group` with Q.Value <= 0.01 and PG.Q.Value <= 0.01. Entrapment group = every member is entrapment.
- **Species:** accepted non-entrapment precursors per organism. For the single-species runs (D1 and D2 Ecoli_01, D2
  Human_01) foreign-species IDs are a second false-ID signal, reported but not used as an FDP (shared peptides).
- Global q <= 0.01 counts, and the q grid 0.1-5 % for the paired estimator.
- **Self-check:** on the recorded run `generalize/runs/D_s0`, the evaluator gives N 20,714, N_E 135, 20,579 human
  (native key), the RESULT_GENERALIZE values.

## Reported, for each dataset and tool
IDs at the 4 levels (median over the runs and per run), the three FDP estimates, the paired SE, wall time per job and
per run, peak RSS, CPU time, and the format arms against the native arm. A paired FDP above 1.5 % at q <= 0.01 is
called "not controlled" in the result text. Nothing else is decided from these numbers.

## Not in scope
MBR or second-pass searches, quantitative accuracy of the mixtures (ratios), more than 4 runs per dataset, and runs
with 50 or more files (the memory-scaling item stays open).
