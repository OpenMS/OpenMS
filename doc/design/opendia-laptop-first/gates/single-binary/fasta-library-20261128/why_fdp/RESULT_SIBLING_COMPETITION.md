# RESULT_SIBLING_COMPETITION (29 November 2026)

Plan: PLAN_SIBLING_COMPETITION (frozen b43336d2af). Code: OpenMS b0afc93e58 (`-sibling_competition`, off by default).
SIF `opendia-fasta-sb-20261129.sif`, sha256 1fa79d58…9c84, codon copy verified. Jobs 45549493-99 (arms),
45549556 (S4 + G2), 45549557 (ratios). `eval_sb.py` self-check before the runs: it reproduces eval_cc exactly
(`eval_sb_selfcheck.txt`).

## Gates
| gate | result |
|---|---|
| **G1** default path unchanged (flag off) | **pass**: 3/3 byte-identical, 15/15 the same (`G1_identity_sb.txt`) |
| **G2** fires, not saturated (SbV1) | **pass**: share of windows with sb_nclaim > 0 is 31.2 % against i_nclaim 99.9 % (ratio 0.31 ≤ 0.5; ≥ 0.001) |
| **G3** all runs complete | **pass**: 7/7 exit 0 |

## Results (FDP_c(r0), each arm's own r0; 95 % Poisson CI on N_e)
| arm | N (Cc) | N_e (Cc) | FDP_c Sb | FDP_c Cc | FDP_c original | human IDs Sb / Cc | wall Sb (Cc) | peak RSS |
|---|---|---|---|---|---|---|---|---|
| SbV1 | 15,364 (15,347) | 124 (119) | 1.61 % (1.33-1.90) | 1.55 % | 1.72 % | 1.001 | 3,915 s (2,694) | 33.9 GB |
| SbV1_s1 | 15,266 (15,272) | 118 (123) | 1.55 % (1.27-1.83) | 1.61 % | 1.60 % | 1.000 | 3,034 s (2,728) | 33.9 GB |
| SbP | 11,564 (11,411) | 80 (71) | 1.38 % (1.08-1.69) | 1.24 % | 1.53 % | 1.013 | 2,176 s (1,715) | 34.9 GB |
| SbPp | 20,678 (20,714) | 129 (135) | 1.25 % (1.03-1.46) | 1.30 % | 1.47 % | 0.999 | 2,434 s (2,393) | 33.9 GB |
| SbF (K = 0) | 8,060 (8,075) | 50 (49) | 1.24 % (0.90-1.58) | 1.21 % | 1.21 % | 0.998 | 10,997 s (10,274) | 73.5 GB |
| Se (custom, K = 0) | 9,237 (9,245) | 45 (49) | 1.31 % (0.93-1.70) | 1.43 % | 1.63 % | 1.000 | 7,779 s (7,510) | 57.6 GB |
| SbPep (custom, V1+pool) | 23,892 (23,770) | 71 (75) | 0.80 % (0.61-0.99) | 0.85 % | 0.94 % | 1.005 | 2,186 s (2,255) | 25.3 GB |

## Criteria (frozen)
| criterion | value | result |
|---|---|---|
| **S1** excess (mean of 4 prefilter arms − SbF) ≤ 0.5 × original 0.366 | **0.207** points (Cc 0.214), limit 0.183 | **fail** |
| S1 SbV1 − SbF, 95 % CI | +0.37 (−0.07, +0.82) | pass (includes 0) |
| **S2** no FDP harm (SbF, Se, SbPep ≤ Cc + 0.25) | 1.24 / 1.31 / 0.80 % against 1.21 / 1.43 / 0.85 % | pass |
| **S3** human IDs ≥ 0.97 × Cc | 0.998-1.013 | pass |
| **S4** F1 D excess per 1,000 IDs falls ≥ 50 % (SbV1 against CcV1) | 1.17 against 1.24 (−5 %) | **fail** |

**Verdict under the frozen rule: "fails (S1)".** S4 fails too: the mechanism does not remove the sub-threshold parent
excess it targeted. Per the plan, no retuning of sibling_ppm or the rule.

## Reading
**Sibling competition has no measurable effect.**
- Every arm differs from its Cc counterpart by at most 0.14 points (SbP +0.14, Se −0.12), in both directions.
- The two V1 seeds move in opposite directions (+0.06 and −0.06 points). That is the size of the seed spread.
- IDs are unchanged (±1 %).

**The mechanism check confirms the null:**
- SbV1 categories: A 10 / 2, C 33 / 26, D 81 / 36. The F1-flagged D excess is 24 − 6 = 18, against 19 in CcV1.
- Post hoc feature contrast (`rd_sb_q2.json`, not in the plan), as SMD between target and decoy null winners:
  - D category: sb_explained +0.16, sb_nclaim +0.13;
  - all null winners: sb_explained +0.19.
- The GBM gets little target/decoy contrast from these features.

**Likely reason (post hoc, not tested here): the isobaric test is not specific on FDRBench.**
- An FDRBench null is a composition-preserving shuffle of its parent. The parent, the null, and both their
  pseudo-reversed decoys are therefore all **exactly isobaric**, and decoys get isobaric siblings just as often.
  sb_nclaim > 0 for 31 % of all windows.
- The parents in F1 are sub-threshold (median q 0.95). Their scale, which comes from their own unshared fragments,
  is weak or noise, so the signal they explain on shared fragments is small.

## Cost
- Wall time rose 1-45 % (SbV1 +45 %, SbP +27 %, others +1-13 %); some of this is node variance.
- Peak RSS is unchanged.

## What this means
- RESULT_D_DIAG's sub-threshold parent signal is real, but it cannot be removed by giving every isobaric scored window
  a claim. A specific remedy would need claimants whose own evidence is independent of the shared fragments. I have
  no frozen design for that and do not propose one here.
- Recommendation: **do not use `-sibling_competition`**. Keep `-claim_competition` as the opt-in candidate (it
  passed K2-K4 and narrowly failed K1).
- The remaining FDRBench V1 excess is about 0.3-0.4 points over K = 0 (CI includes 0 for SbV1 − SbF). Most of it is
  a construction of FDRBench (isobaric shuffled twins). The custom entrapment, which excludes such nulls, shows no
  prefilter increase (SbPep 0.80 %, Se 1.31 %).

## Caveats
- One raw file, two entrapment designs, small counts (about 50-130 null hits per arm). Between-arm differences of
  0.1-0.15 points are within one run's noise.
- S4 uses a single seed.
