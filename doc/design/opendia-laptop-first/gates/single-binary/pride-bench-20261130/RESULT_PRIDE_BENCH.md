# RESULT_PRIDE_BENCH: OpenDIA against DIA-NN 2.2 on 8 PRIDE datasets, with entrapment (30 November 2026)

Plan: [PLAN_PRIDE_BENCH.md](PLAN_PRIDE_BENCH.md) (frozen 15:07 UTC, commit 8e4ee141f3, before any run). Code: OpenMS
431aa83ab7 (PR stack head). Tables: [results/TABLES.md](results/TABLES.md), from `eval/eval_bench.py` (frozen) and
`eval/collect.py`. Raw evaluator output: `results/EVAL*.json`, `results/EVAL*.txt`.

## Summary
- **OpenDIA stops in calibration on many runs.** The cause is "Calibration found only N anchors". This happened on:
  - 9 of the 15 runs searched with the three-species (HYE) FASTA;
  - the 5.6 min HeLa run (already known, RESULT_EVSHARE).

  DIA-NN processed all 26 runs.
  - The HYE runs that failed: all 3 timsTOF Pro runs (D1), QE HF-X mix B and E. coli only (D2), 1 of 4 Exploris runs
    (D3), and timsTOF Ultra 0.75, 1.5 and 3 ng (D6). These runs are in `results/SINGLE_ERRORS.txt`.
  - A multi-run OpenDIA job stops at the first run that fails. So the planned one-job-per-dataset arms D1, D2, D3, D6
    and D8 gave no output.
  - The FASTA has an effect. D1 Condition A with the human-only entrapment DB calibrates (140 anchors). With the
    human + yeast + E. coli DB, the same run finds 0 stage-1 anchors (`results/DIAG_HUMAN_DB.txt`).
  - All Astral runs (D4, D5, D7) and the 400 ng HeLa diaPASEF run (D8a) calibrate.
- **IDs, where OpenDIA runs.** Same run, native format, run q ≤ 0.01, non-entrapment IDs. The values are the per-run
  range of OpenDIA / DIA-NN:

  | Instrument (dataset) | Precursors | Peptides | Protein groups |
  |---|---|---|---|
  | Orbitrap Astral, human / E. coli (D7) | 104-105 % | 87-89 % | 86-87 % |
  | Orbitrap Astral, mouse liver (D5) | 93-97 % | 75-80 % | 83-86 % |
  | Orbitrap Astral, HEK dilution 100-1000 ng (D4) | 86-89 % | 79-83 % | 90 % |
  | Q Exactive HF-X, HYE and human (D2, 2 runs) | 74-82 % | 70-79 % | 79-84 % |
  | Exploris 480, HYE (D3, 3 runs) | 78-82 % | 70-74 % | 69-76 % |
  | timsTOF Ultra, HYE 15 ng (D6, 1 run) | 80 % | 59 % | 63 % |
  | timsTOF Pro, HeLa 400 ng (D8a) | 65 % | 61 % | 81 % |
- **Entrapment FDP at q ≤ 0.01 (paired estimate, per run).**
  - OpenDIA: 0.81-1.16 %. DIA-NN: 0.64-1.38 % (pooled per arm: OpenDIA 0.86-1.15 %, DIA-NN 0.71-1.31 %). The
    highest DIA-NN values are the E. coli-only runs in the HYE FASTA (1.24-1.38 %).
  - No arm is above the 1.5 % mark of the plan. OpenDIA is 0.1-0.4 points above DIA-NN on every dataset except the
    400 ng diaPASEF run (1.08 % against 1.31 %).
  - At protein-group level (combined bound) OpenDIA is 1.3-2.2 % and DIA-NN 0.4-2.1 %.
- **Runtime and memory.** Same CPU model (EPYC 9455), 16 threads, whole job:

  | Dataset | Wall, OpenDIA / DIA-NN | Ratio | Peak RSS GB, OpenDIA / DIA-NN |
  |---|---|---|---|
  | D4 Astral, 3 × 60 min | 2:03:02 / 0:54:32 | 2.3× | 36.6 / 34.2 |
  | D5 Astral, 3 runs | 2:00:16 / 0:24:14 | 5.0× | 27.9 / 16.8 |
  | D7 Astral, 3 × 15 min | 1:59:22 / 0:31:45 | 3.8× | 33.0 / 18.4 |
  | D8a timsTOF Pro, 1 × 2 h | 1:35:53 / 1:43:40 | 0.92× | 64.7 / 39.9 |

  The single-run jobs (D2, D3, D6) took 1:00-1:14 per run for OpenDIA and 40-55 GB. Each one builds its own library.
- **Input format does not change the IDs.**
  - OpenDIA: .raw, mzML and mzML.gz give the same IDs within 0.3 %. Mouse Astral (D5) median precursors: 73,910 /
    73,926 / 73,926. HeLa .d, mzML and mzML.gz (D8a): 69,901 / 70,047 / 70,047.
  - DIA-NN: .raw and mzML are within 0.7 % (D2, D5).
  - Wall time: mzML.gz adds 10 min (D5) and 26 min (D8a) to OpenDIA against mzML. On D8a, mzML is faster than the .d
    (1:19:53 against 1:35:53), and mzML.gz is slower (1:46:08).
  - The diaPASEF mzML is large: the 15.8 GB .d gives 136 GB mzML and 57 GB mzML.gz. The conversion needs 152 GB RSS.

## Deviations from the plan
1. **DIA-NN could not read .raw in the first submission.** The image had only the .NET runtime (log: "cannot read .raw
   files, please download and install .NET Runtime .NET SDK 8.0.407 or later"). DIA-NN exited 0 with 0 files.
   - Those 5 arms are kept, not graded, in `runs/void_no_dotnet_sdk/`.
   - The image was rebuilt with the Microsoft .NET SDK 8.0.428 (`container/Dockerfile.diann.sdk`, SIF 5b51aafc). The
     .raw arms were rerun with it. The DIA-NN binary is the same.
   - The .d and mzML arms do not need .NET, so they kept the first image.
   - `run_bench.sbatch` now fails a DIA-NN arm that reads no file (`scripts/post_freeze/`).
2. **D8 → D8a.** OpenDIA stops on run 25186 (5.6 min, 50 ng), as in RESULT_EVSHARE. D8a is run 7546 alone, for both
   tools and for the format arms. DIA-NN's D8 job (both runs) is reported as well.
3. **Single-run OpenDIA jobs for D1, D2, D3, D6.** The multi-run jobs stopped. Each run was then searched alone
   (`scripts/post_freeze/diag.sbatch`, same image and settings, hye DB) to find the runs that calibrate. Each such run
   has its own survey and library, so it differs from the planned multi-run search. Their nodes were not logged. The
   DIA-NN numbers for these runs come from its multi-run jobs.
4. **D2 format arms for OpenDIA** stopped for the same reason as D2 (calibration of mix B and E. coli). The D2 format
   comparison is DIA-NN only.
5. **Conversion:** FileConverter holds the whole .d in memory. The first D8 conversion was OOM-killed at 64 GB and was
   rerun with 300 GB. Files that already had an mzML were skipped.
6. **Diagnostics outside the plan:** D2 Human_01, D3 run 1 and D1 Condition A with the human-only DB
   (`results/DIAG_HUMAN_DB.txt`). These are used only to show the database effect.
- D1 and D8 ran on EPYC 9555 nodes, all other arms on EPYC 9455 (`results/nodes.txt`).

## Reading
- **The main finding is robustness, not depth.**
  - OpenDIA's calibration panel is an even RT stride over all candidate pairs (40,000). With a three-species FASTA
    plus entrapment, a smaller fraction of the panel is present in the sample. Low loads, E. coli-only runs and
    timsTOF Pro HYE then give too few stage-1 anchors.
  - Then the whole job stops. DIA-NN has no such stop on these files.
  - Two changes would remove the stop: a fallback (a larger panel, or a second panel from the survey's best pairs)
    when stage 1 finds fewer than 30 anchors, and a per-run failure that skips the run instead of the job. Both need a
    decision and a new gate. This result does not change the code.
- **Where it runs, OpenDIA is close to DIA-NN on Astral and further behind on QE, Exploris and timsTOF.**
  - Astral: OpenDIA reaches DIA-NN at precursor level (86-105 %) and 79-89 % at peptide level.
  - OpenDIA has more precursors per peptide than DIA-NN. Its precursor/peptide ratio is 1.25-1.54 (DIA-NN
    1.07-1.25). Thus the peptide ratios are the fairer depth measure.
- **Error control holds on all graded runs.** The paired entrapment FDP is at or below 1.16 % for OpenDIA. It is
  slightly higher than DIA-NN, except on the 400 ng diaPASEF run. Protein-group FDP is higher for OpenDIA (combined
  1.3-2.2 %).
- **Cost:** OpenDIA is 2-5× slower than DIA-NN on Astral and about equal on the long diaPASEF run. It uses 1.1-1.8×
  the memory. With the HYE FASTA (19 M precursors), the survey library build alone takes 24-26 min (log:
  `FASTA survey library ... seconds=1437-1544`).
- **Format:** both tools give the same IDs from vendor files and mzML. For OpenDIA, mzML.gz costs wall time only.

## Not measured
- OpenDIA on the D1 timsTOF Pro HYE runs and on the low-load timsTOF Ultra runs (calibration stops).
- Quantitative accuracy of the mixtures, MBR, and runs with 50 or more files.
