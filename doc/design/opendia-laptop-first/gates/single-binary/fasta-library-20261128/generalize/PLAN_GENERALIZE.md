# PLAN_GENERALIZE: the new defaults on more files, graded by FDRBench's paired estimator (29 November 2026)

Written before any run of the new default binary. Code: OpenMS **dc5f87cf7a** (pushed to singjc/OpenMS). All OpenDIA
tests pass (29/29).

## What changed in the code (dc5f87cf7a and 753eeb92c2)
- **The best setting is now the default and its flags are gone.** It was claim competition with V1+pool
  (RESULT_CLAIM_COMPETITION: 20,579 human IDs, FDP_c 1.30 % on D).
  - The survey always uses the top 6 predicted fragments of every pair (`-survey_predicted` removed). The
    theoretical survey fragments and their test are deleted.
  - Pair selection always uses the pooled statistic: charge siblings plus 0.5 × protein top-3 (`-survey_pool` removed).
  - Claim competition always runs in the RT-refined second pass, with claimant q fixed at 0.01 (`-claim_competition`
    and `-claim_q` removed).
- **Sibling competition was reverted** (753eeb92c2). RESULT_SIBLING_COMPETITION found no effect and extra wall time.
- **Disclosed consequences:**
  - Claim competition runs in the shared second pass, so **empirical-library (`-lib`) results change too**. The
    earlier G1 byte-identity reference (out_pasef_owned) no longer applies to the default path. E1 below reports the
    change.
  - `-prefilter_pairs` stays at 800,000. Choosing the default K is still the user's decision.
  - Cache keys keep `predicted_survey=1` and `survey_pool=1`, so a new cache is never confused with an older V0 one.

## Why this plan
- So far every FDP number came from one diaPASEF file (D), and the combined estimator was the main one.
- **The user asked for two things:**
  - FDRBench's **paired** estimator (Wen et al. 2025, eq. 4). It is a tighter upper bound when each entrapment has a
    known paired target.
  - More raw files and datasets.

## Evaluator (`paired.py`, `eval_gen.py`, frozen here)
- **Pair maps come only from the searched FASTA:**
  - **HeLa (FDRBench protein DB, `human_fdrbench.fasta`, unchanged since PLAN_ENTRAP_FDRBENCH):**
    - target and `_p_target` proteins are cut after every K/R;
    - piece i maps to piece i, and runs of 1-3 pieces map to the same runs (missed cleavages), within 7-35 residues;
    - every piece pair has equal composition and C-terminus: 1,315,061 of 1,315,061 checked. The map is rejected
      otherwise;
    - 608 of 2,275,315 candidate pairs are ambiguous (a concatenation that recurs with another image) and are dropped.
      Their entrapments count as unpaired, the conservative choice.
  - **Astral (ProteoBench peptide FASTA, 2,841,736 records):**
    - record 2k is the target and 2k+1 its entrapment;
    - all 1,420,868 pairs have equal composition and C-terminus;
    - no duplicates, and no target equals an entrapment.
  - This settles the blocker in PLAN_ASTRAL_FULL ("paired estimator remains blocked unless original generator map is
    authenticated"). The map is checked by composition, not taken from the generator.
- **Key and estimators:**
  - The precursor key is (unmodified peptide with I→L, charge, number of modifications).
  - Accepted = target precursor winners at run q ≤ α, on the grid 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3 and 5 %.
  - lower = N_E / N.
  - combined = N_E (1 + 1/r) / N, with r0 (candidates) and r_lib (final library).
  - paired = (N_E + N_{E≥s>T} + 2 N_{E>T≥s}) / N. A paired target that is absent from the table (not searched, or cut
    by the prefilter) counts as T < s.
  - SE_paired = √(N_E + n1 + 4 n2) / N (Poisson on the numerator terms).
- **Cross-check against FDRBench 1.1.1's own Java paired method** (`-level precursor`, same pair file, on CcPp
  collapsed to the best row per peptide and charge, FDRBench's key):
  - identical N, N_E, n1, n2 and paired FDP at every α ≤ 1.5 %;
  - at α ≥ 2 % they differ by 1-2 entrapments. These are two shuffled sequences (LKEESLK, LEEEKEK) that are also real
    human peptides: FDRBench labels them by pair type, and OpenDIA's protein mapping labels them human.
  - Output in `crosscheck_CcPp.txt`.
- **Tests:** `test_paired.py` passes 6/6 (synthetic map, estimator, modification key and CLI checks).
  `eval_gen.py` self-check on relabelled Cc slims: `selfcheck_eval.txt`.

## Already known before freezing (disclosed)
Developing the evaluator meant running it on existing D outputs:

| run (old flags) | config | N | paired | limit 1 % + 1.96 SE |
|---|---|---|---|---|
| CcPp | = new default, seed 0 | 20,714 | **1.24 %** | 1.15 % |
| CcV1_s1 | V1 without pool, seed 1 (not the default) | 15,272 | 1.53 % | 1.20 % |
| CcF | K = 0 | 8,075 | 1.20 % | 1.24 % |

So **C1 is expected to fail on D**. This plan tests whether that holds on other files. The criteria were not
chosen with these numbers in mind beyond what is stated here. C1 is the conventional "estimate consistent with 1 %"
test.

## Arms (`arms_gen.sbatch`; SIF `opendia-fasta-def-20261129.sif` with binary sha efdf3695…; cold caches; 16 threads)

| arm | raw | FASTA | flags |
|---|---|---|---|
| D_s0, D_s1 | HeLa diaPASEF 200SPD (2737), "D" | FDRBench protein DB | defaults, seed 0 / 1 |
| D_K0 | D | same | `-prefilter_pairs 0` |
| H_s0, H_s1 | HeLa diaPASEF 21 min high speed (22474), "H" | same | defaults, seed 0 / 1 |
| H_K0 | H | same | `-prefilter_pairs 0` |
| N2_s0 | HeLa diaPASEF PXD027359 7546 (400 ng, TIMS01, other LC, 2 h, 15 GB), "N2" | same | defaults, seed 0 |
| N2_K0 | N2 | same | `-prefilter_pairs 0` |
| A1_s0, A2_s0, A3_s0 | ProteoBench Astral 15 min 50 ng HeLa, raw 01/02/03 | ProteoBench peptide FASTA | Astral settings |
| A1_K0 | raw 01 | same | Astral settings + `-prefilter_pairs 0` |

- **Astral settings** follow the ProteoBench module (NCE 25, isolation 380-980 m/z, pre-digested peptides, no
  variable mods): `-enzyme "no cleavage" -missed_cleavages 0 -max_variable_mods 0 -min_mz 380 -max_mz 980
  -instrument ThermoTOF -nce 25`. ThermoTOF is PeptDeep's Astral model.
  - A local smoke run confirmed that the no-cleavage digestion reads the peptides unchanged.
  - The `.raw` reader needs .NET. The container has it.
- **All arms use `-legacy_outputs`**, so D_s0 has exactly the CcPp command apart from the removed flags.
- **Collection:** `collect_gen.sh` makes the slim tables, the r0 and r_lib ratios (`_p_target` suffix) and G1.
- **Submission:** `submit_gen.sh` checks `inputs.sha256` (the SIF fda6f93e…, `arms_gen.sbatch`, `collect_gen.sh`
  and both FASTAs), then submits the 12 arms once each. No other jobs are touched.
- **Container:** `build_container_def.sh` (the sb recipe with a new name). The local, Docker and SIF binary SHA256
  values are equal (efdf3695…), and the source commit is dc5f87cf7a (`container_def/`).

## Gates
- **G1, refactor exactness:** D_s0's precursors.tsv is byte-identical to CcPp's (same configuration, old flags,
  86f3199513).
  - If it differs, I stop before reading the criteria and find out why: refactor bug or nondeterminism.
  - The result reports this either way.
- **G2:** every arm exits 0 and writes precursors.tsv. A failed arm stays in the denominator as a C1 fail. There
  are no reruns, except an infrastructure retry with the identical command, recorded.

## Criteria (frozen)
- **C1, FDR control at the default (per default arm, 8 arms):**
  - lower ≤ 1 % (a hard fail otherwise);
  - **and** paired ≤ 1 % + 1.96 SE_paired, at run q ≤ 0.01.
  - Verdict: "controls on file X" per file (all its seeds pass); "controls across files" if all 8 pass.
- **C2, the prefilter excess (D, H, N2, A1):**
  - Δ = paired(default s0) − paired(K0), with a 95 % CI from the two SEs;
  - "excess present" if the CI lower bound > 0.
- **C3, sensitivity (D, H, N2, A1):** human IDs(default s0) / human IDs(K0) at run q ≤ 0.01.
- **Descriptive:**
  - the full α grid with lower, combined (r0, r_lib) and paired;
  - human IDs per arm, and the range across seeds;
  - wall time and peak RSS.
- **E1 (descriptive, local):** the empirical-library D run (identity_D command) with the new binary, against the
  read-only out_pasef_owned reference: IDs at q ≤ 0.01 and whether the outputs changed. This has no entrapment and
  no verdict. It records the effect of the default change on `-lib` users.

## Predictions (for honesty)
- **D:** C1 fails (paired about 1.2-1.3 %). C2 shows no excess (Δ about 0, as CcPp − CcF is +0.04 points). C3 about 2.5.
- **H:** similar. H is a longer, denser run, so IDs are higher and C1 is borderline.
- **N2** (never run with the FASTA path; other instrument and LC; G0 runs there were usable in SUBMITTED_EVSHARE):
  no specific prediction beyond "like H". N2_K0 is the riskiest arm for time and memory (2 h gradient, full
  library). An out-of-memory or timeout failure is reported as operational, and C2 and C3 for N2 are then undefined.
- **Astral:** with a peptide-level entrapment and r ≈ 1, I expect paired around 1-1.5 %, because the earlier
  empirical-library Astral runs had combined 1.41-1.47 % at 1 % (astral-full).
- **Wall time:**
  - the Astral survey predicts MS2 for about 3-4 M pairs (D: 6.8 M pairs in 989 s);
  - A*_K0 predicts everything at 12 fragments and searches the full library. It may need most of the 240 GB.

## Caveats (to state in the result)
- **The paired method's assumptions:**
  - Each entrapment is about as likely as its paired target to outscore a given null. Shuffled HeLa entrapments keep
    composition and termini, and Astral entrapments are the benchmark's own pairs.
  - Entrapments whose paired target was cut by the prefilter count once more. This makes the estimate conservative.
    It also means paired is not identical in meaning between default and K = 0 arms. The share of
    E_paired_target_absent is reported.
- **Statistics:**
  - Same-raw seeds are not independent replicates.
  - Three Astral raws are technical replicates of one sample.
- **Scope:**
  - Single-run q only. No MBR, and no protein- or peptide-level claims.
  - The Astral FASTA's "proteins" are peptides.
- **Untested here:**
  - the default K (800k) is not tuned for Astral;
  - three diaPASEF runs and one Astral sample do not cover single-cell or low-input data (N1, 50 ng, was unusable
    in SUBMITTED_EVSHARE and is not used).
