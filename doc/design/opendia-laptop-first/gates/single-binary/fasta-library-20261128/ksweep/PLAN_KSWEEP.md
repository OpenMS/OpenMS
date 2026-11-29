# PLAN_KSWEEP: choosing the prefilter depth K from the data (29 November 2026)

Written before any sweep run. User request: "estimate or optimize K from the data". RESULT_GENERALIZE showed
that the 800,000-pair default is not best on every file: human IDs at default / K = 0 were D 2.56×, H 0.89×,
N2 0.83× and A1 0.94×.

## Question
1. How do IDs and FDP change with K on each file?
2. Can a **label-blind** rule pick a good K per file? The rule may use only what the pipeline sees (targets
   against decoys), never entrapment labels.
3. Is one default K adequate on all four files?

## Code and container
- **Sweep arms:** the def SIF of PLAN_GENERALIZE (OpenMS dc5f87cf7a, binary sha efdf3695…). The K > 0 code path is
  unchanged in 1d06051037, which touches only K = 0.
- **K = 0:** the reference K0 arms of PLAN_GENERALIZE are reused. The K = 0 fix in 1d06051037 keeps their libraries
  unchanged. That is checked separately (k0check, job 45695340), and the plan does not depend on it.

## Arms (`ksweep.sbatch`, seed 0, 16 threads, the PLAN_GENERALIZE commands plus `-prefilter_pairs K`)

| file | new arms (K, pairs) | reference arms reused (read-only) |
|---|---|---|
| D (HeLa diaPASEF 200SPD) | 100k, 200k, 400k, 1.6M, 3.2M | D_s0 (800k), D_K0 (all 6,855,713) |
| H (HeLa diaPASEF 21 min) | same | H_s0, H_K0 |
| N2 (HeLa diaPASEF PXD027359, 2 h) | same | N2_s0, N2_K0 |
| A1 (Astral raw 01) | same | A1_s0, A1_K0 (all 4,934,989) |

- **Survey reuse.** Each arm copies the candidates library and the `survey.tsv` statistics from
  `generalize/cache/<FILE>_s0`. It uses the same binary, so the cache keys match. The selection reads the TSV back
  in every run, so a reused survey selects exactly the pairs a cold run would.
  - The logs record `reused_candidates` and `reused_survey`.
  - A run that recomputes the survey still counts. It is the same deterministic computation, and it is disclosed.
- 20 new arms in total. Each is submitted once. A failed arm stays missing. The only allowed retry is an
  infrastructure retry with the identical command, and it is recorded.

## Evaluator (frozen: `eval_ksweep.py`, `eval_gen.py`, `paired.py`, `ratio.py`, `ksurvey.py`, `collect_ksweep.sh`)
- **Per arm:** `eval_gen.arm_result`, unchanged from PLAN_GENERALIZE. It gives N, N_E, human IDs, lower, combined
  and paired FDP, and SE_paired at run q ≤ 0.01.
  - The pair maps are the same.
  - r0 is the reference candidates ratio (the same file).
  - r_lib comes from `ratio.py`, the batch rule of `collect_gen_v2.sh` restricted to final libraries. Its self-check
    against the recorded FbV1 values is rerun.
- **S1, label-blind choice:** K*_f = argmax over the grid {100k, 200k, 400k, 800k, 1.6M, 3.2M, all} of N_f(K).
  N_f(K) is the number of target winners at run q ≤ 0.01, entrapments included, because the pipeline cannot tell
  them apart. Ties go to the smaller K.
- **S2, regret of the label-blind choice:** 1 − human_f(K*_f) / max_K human_f(K). The label-blind choice is
  "adequate" if the regret is ≤ 2 % on every file.
- **S3, FDR across K:** Δ_f(K) = paired_f(K) − paired_f(800k), with a 95 % CI from the two SE_paired values.
  "K-dependent FDR" holds if any CI excludes 0. The direction is reported.
- **S4, one default:** for each K, the worst-file share min_f human_f(K) / max_K' human_f(K'). The plan reports
  the best K and its value. One default is "adequate" if that value is ≥ 0.97.
- **S5, survey depths (exploratory, label-blind, no verdict):** `ksurvey.py` on the four s0 surveys gives:
  - the tail target-win share b;
  - the bias-corrected cumulative excess S;
  - k50, k90, k95 and k99.

  These are reported beside K*_f. Four files cannot validate a predictor.
- **Self-check (before the sweep):** `selfcheck_ksweep.sh` runs the evaluator on the 8 reference arms, plus D_k100
  and D_k200 as relabelled copies of D_s1. The output is in `selfcheck_out.txt`, and the reference arms reproduce
  eval_gen.txt (for example D_s0: N 20,714, paired 1.24 %).
  - It also ran `ksurvey.py` on the real surveys. The S5 values are therefore known before the sweep. They are
    label-blind and fixed by the s0 surveys:

    | file | b | k95 | k99 |
    |---|---|---|---|
    | D | 0.508 | 202k | 309k |
    | H | 0.508 | 236k | 471k |
    | N2 | 0.508 | 305k | 500k |
    | A1 | 0.509 | 837k | 1.22M |

## Already known (disclosed)
- **From RESULT_GENERALIZE (800k against all pairs):**
  - human IDs (800k vs all pairs): D 20,579 vs 8,026, H 41,377 vs 46,725, N2 63,502 vs 76,099, A1 74,766 vs
    79,534;
  - paired FDP at 1 %: 800k gives D 1.24, H 1.12, N2 1.12 and A1 1.17 %; all pairs gives D 1.20, H 1.28, N2 1.12
    and A1 1.14 %. No file showed a prefilter excess (C2: CI lower bound > 0). On H the CI lies below 0: all pairs
    had the higher FDP.
- **An exploratory survey analysis was done before this plan, on the raw statistic in 50k blocks:**
  - the tail target-win share is about 0.505-0.508;
  - the bias-corrected k95 is about D 50k, H 100k, N2 250k and A1 700k.

  Those depths contradict C3 on H and N2, where all pairs beat 800k. So the survey excess is expected to be a poor
  predictor. S5 is kept only as a description.
- `r_lib` at 800k is D 0.80, H 0.61, N2 0.42 and A1 0.82. The prefilter strongly enriches human pairs. This is
  label information and is not used by any rule.

## Predictions
- **D:** K* is around 200k-800k. Below 800k, IDs rise or stay level. All pairs is far worse.
- **H and N2:** IDs rise with K up to 3.2M or all pairs, so K* is 3.2M or all.
- **A1:** flat between 800k and all pairs (0.94× at 800k), so K* is 1.6M or all.
- **S2:** the label-blind N-argmax tracks the human-ID argmax (regret ≤ 2 %). N and human IDs differ only by
  N_E, which is about 1 % of N.
- **S3:** at most a small K dependence. Between 800k and all pairs, C2 found no excess, and H showed a
  difference in the opposite direction.
- **S4:** no single K is within 3 % on every file, because D and N2 pull in opposite directions. So a fixed
  default is a compromise, and a per-file K needs a cheap estimator. None is validated here.
- **Cost:** K = 3.2M takes about 1.5-2.5 h and 50-70 GB. The smaller K values are faster than the defaults.

## Caveats
- One seed. Same-raw seeds were within about 1 % in PLAN_GENERALIZE (D_s0 / D_s1, H_s0 / H_s1).
- Choosing K by maximal N is a selection among 7 analyses of the same data. With a TDC q this inflates FDR by a
  small amount that this plan does not bound. S3 reports paired FDP at K* alongside.
- The calibration excess (paired about 1.1-1.24 % at 1 %, AMEND_CALIBRATION) is present at every K. This plan
  is about depth, not calibration.
- The grid is coarse (×2 steps). K* is a grid point, not an optimum.
- The default K is the user's decision. This plan only supplies the curve.
