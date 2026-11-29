# RESULT_GENERALIZE: new defaults on four files under the paired estimator (29 November 2026)

**Plan and setup:**
- Plan: PLAN_GENERALIZE (docs 965fd95764, sha 285d1a07…).
- Code: OpenMS dc5f87cf7a.
- SIF: fda6f93e… (binary efdf3695…).
- Jobs: 45656241-52. All 12 arms exited 0 with Slurm COMPLETED.
- Evaluator: the frozen `eval_gen.py` and `paired.py` (sha 8c992f31…, 9d5949ea…).

## Gates
| gate | result |
|---|---|
| G1: D_s0 precursors.tsv against CcPp | **pass**: byte-identical (sha 873e7954…). Removing the flags changed nothing. |
| G2: 12/12 exit 0 with precursors.tsv | **pass** |

## Per arm, at run q ≤ 0.01
| arm | N | N_E | human | lower | combined (r0) | combined (r_lib) | **paired** | SE | limit | wall h | RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D_s0 | 20,714 | 135 | 20,579 | 0.65 % | 1.30 % | 1.46 % | **1.24 %** | 0.08 | 1.15 % | 0.73 | 34 |
| D_s1 | 20,665 | 137 | 20,528 | 0.66 % | 1.33 % | 1.49 % | **1.24 %** | 0.08 | 1.15 % | 0.73 | 34 |
| H_s0 | 41,621 | 244 | 41,377 | 0.59 % | 1.17 % | 1.55 % | **1.12 %** | 0.05 | 1.10 % | 1.01 | 43 |
| H_s1 | 41,586 | 237 | 41,349 | 0.57 % | 1.14 % | 1.51 % | **1.10 %** | 0.05 | 1.10 % | 0.86 | 45 |
| N2_s0 | 63,895 | 393 | 63,502 | 0.62 % | 1.23 % | 2.07 % | **1.12 %** | 0.04 | 1.08 % | 1.19 | 66 |
| A1_s0 | 75,237 | 471 | 74,766 | 0.63 % | 1.25 % | 1.39 % | **1.17 %** | 0.04 | 1.08 % | 0.57 | 22 |
| A2_s0 | 75,723 | 482 | 75,241 | 0.64 % | 1.27 % | 1.42 % | **1.20 %** | 0.04 | 1.08 % | 0.59 | 22 |
| A3_s0 | 74,722 | 470 | 74,252 | 0.63 % | 1.26 % | 1.40 % | **1.19 %** | 0.04 | 1.08 % | 0.59 | 21 |
| D_K0 | 8,075 | 49 | 8,026 | 0.61 % | 1.21 % | 1.21 % | **1.20 %** | 0.12 | | 3.24 | 75 |
| H_K0 | 47,036 | 311 | 46,725 | 0.66 % | 1.32 % | 1.32 % | **1.28 %** | 0.05 | | 3.34 | 76 |
| N2_K0 | 76,557 | 458 | 76,099 | 0.60 % | 1.20 % | 1.20 % | **1.12 %** | 0.04 | | 3.06 | 74 |
| A1_K0 | 80,016 | 482 | 79,534 | 0.60 % | 1.20 % | 1.20 % | **1.14 %** | 0.04 | | 1.51 | 38 |

- **Ratios:** r0 is 0.9994 (HeLa) and 1.0000 (Astral). r_lib is 0.80 (D), 0.61 (H), 0.42 (N2) and 0.82 (Astral) with the
  prefilter, and equals r0 at K = 0.
- **Entrapments with no paired target in the table** (counted in n1):
  - default arms: D 96, H 160, N2 245, A 225-242;
  - K = 0 arms: 4-76.
  - Most of n1 in the default arms is therefore entrapments whose target was cut by the prefilter.
- **Map:** 608 HeLa pairs were dropped as ambiguous, and no accepted entrapment lacks a map entry.

## Criteria (frozen)
- **C1, FDR control at the default: fails, 1 of 8 arms pass** (H_s1, by 0.005 points).
  - The lower bound is about 0.6 % in every arm, so no hard fail.
  - The paired estimate is **1.10-1.24 %** everywhere: D 1.24, H 1.10-1.12, N2 1.12, Astral 1.17-1.20.
  - The excess over 1 % is small (0.1-0.25 points) but systematic, across two instruments, four files and two
    entrapment designs.
- **C2, prefilter excess: none in any file.**

  | file | Δ paired (default − K0) | 95 % CI |
  |---|---|---|
  | D | +0.04 points | −0.24 to +0.32 |
  | H | −0.16 points | −0.30 to −0.01 |
  | N2 | +0.00 points | −0.11 to +0.11 |
  | A1 | +0.03 points | −0.08 to +0.14 |

  - **The prefilter excess that motivated this thread is gone with the new defaults**, as RESULT_CLAIM_COMPETITION's
    V1+pool arm suggested.
  - Under paired, the default is never worse than K = 0. It is better on H.
- **C3, sensitivity, default against K = 0:**

  | file | human IDs, default / K = 0 |
  |---|---|
  | D | **2.56×** (20,579 / 8,026) |
  | H | **0.89×** (41,377 / 46,725) |
  | N2 | **0.83×** (63,502 / 76,099) |
  | A1 | **0.94×** (74,766 / 79,534) |

  - K = 800k helps the short, sparse run D a lot. It costs 6-17 % of IDs on deeper runs, where K = 0 finds more.
- **E1:** the empirical library on D gives 27,410 → 27,344 IDs (−0.24 %), with calibration unchanged.

## What this means
1. **The remaining FDP excess is not from the prefilter.**
   - OpenDIA's single-run q at 1 % corresponds to a paired FDP of about 1.1-1.25 % with or without the prefilter, on
     timsTOF and Astral alike.
   - It is a scoring and q-calibration property (the AMEND_CALIBRATION question), not a library one.
   - The lower bound of about 0.6 % brackets the truth from below.
2. **The default K is the real open trade-off:**
   - 800k is right for sparse or short runs (D: 2.6× the IDs);
   - it is too small for deep runs (H, N2, Astral: −6 to −17 %);
   - K = 0 costs about 3× the wall time and about 75 GB RSS on HeLa.
   - A K that scales with run depth, or a larger fixed K, is the obvious next design (user decision).
3. **Seeds are stable:** D 1.24 / 1.24 %, H 1.12 / 1.10 %, and IDs within 0.2 %.

## Deviations (disclosed)
- **The ratio step in `collect_gen.sh` failed.** pyarrow raised an offset overflow when it combined the proteins
  column of the large candidate libraries.
  - `collect_gen_v2.sh` (sha af92a78d…) applies the same rule over row batches.
  - Its self-check reproduces the recorded FbV1 ratios exactly (0.9994012382639613 and 0.9587164699877345,
    `ratio_check.txt`).
  - Nothing else changed.
- **The evaluation ran on codon, not locally.** The download ran at about 20 KB/s, so I copied the same
  `eval_gen.py` and `paired.py` there (the sha values are listed above). The FASTAs are the ones checked by
  `inputs.sha256`. Only results came back.
- **Wall times in the table** come from GNU time (`*.time`).
- **The H_s0 N** is 41,621 in the evaluator against 41,620 in the log's "Combined" line. The evaluator counts run
  q ≤ 0.01 winners, and the log line counts global q. This is cosmetic.

## Caveats
- **Paired is conservative under the prefilter**, because a cut paired target counts as T < s. Even so, default and
  K = 0 agree.
- **SE is a Poisson approximation.** Seeds share a raw file, and the Astral raws are technical replicates of one
  sample.
- **C1's limit is a one-sided 95 % bound per arm**, with no multiplicity correction. The pattern (8 of 8 point
  estimates > 1 %) matters more than any single arm.
- **Single-run q only.**
- **Follow-up found during the run:**
  - With `-prefilter_pairs 0`, the survey library now predicts MS2 for every pair (about 15 min on 6.8 M pairs),
    which K = 0 never uses.
  - Before dc5f87cf7a, the default theoretical survey made this cheap.
  - This does not affect results, only K = 0 wall time. The fix is to skip survey prediction when K = 0.
