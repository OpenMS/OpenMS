# RESULT_CLAIM_COMPETITION (28 November 2026)

Plan: PLAN_CLAIM_COMPETITION (frozen a5e180dac9). Code: OpenMS 86f3199513 (`-claim_competition`, off by default).
SIF `opendia-fasta-cc-20261128.sif`, sha256 a84ed805…26ce, codon copy verified. The evaluator `eval_cc.py` and
`ratio_cc.sh` were committed before any result (4d5e1a7975). Jobs 45510809-16. These are fresh full runs on D, cold
caches, seed 0 unless stated.

## Gates
| gate | result |
|---|---|
| **G1** default path unchanged (flag off) | **pass**: the 3 reference files byte-identical and the 15 v1 files the same (`G1_identity_cc.txt`) |
| **G2** mechanism not saturated (CcV1) | **pass**: windows with i_nclaim > 0 99.93 %, with cc_nclaim > 0 34.0 %, ratio 0.34 (limit 0.5) |
| **G3** all runs complete | **pass**: 7/7 exit 0 |

The ratio script reproduces the recorded r0 values: Fe 0.58938, Pe' 0.59024 and FbV1 0.99940. First-pass claimants
in each run are target and decoy pair winners chosen by the same rule. Example, CcV1: 14,731 targets and 146 decoys.

## Results (FDP_c(r0), each arm's own r0; 95 % Poisson CI on N_e)
| arm | N (before) | N_e (before) | FDP_c after | FDP_c before | human IDs after / before | wall | peak RSS |
|---|---|---|---|---|---|---|---|
| CcV1 | 15,347 (14,994) | 119 (129) | **1.55 %** (1.27-1.83) | 1.72 % | 1.024 | 2,694 s | 33.9 GB |
| CcV1_s1 | 15,272 (14,774) | 123 (118) | 1.61 % (1.33-1.90) | 1.60 % | 1.034 | 2,728 s | 33.9 GB |
| CcP | 11,411 (11,120) | 71 (85) | **1.24 %** (0.96-1.53) | 1.53 % | 1.028 | 1,715 s | 35.0 GB |
| CcPp | 20,714 (20,258) | 135 (149) | **1.30 %** (1.08-1.52) | 1.47 % | 1.023 | 2,393 s | 33.9 GB |
| CcF (K = 0) | 8,075 (8,074) | 49 (49) | 1.21 % (0.87-1.55) | 1.21 % | 1.000 | 10,274 s | 74.7 GB |
| Ce (custom, K = 0) | 9,245 (9,270) | 49 (56) | 1.43 % (1.03-1.83) | 1.63 % | 0.998 | 7,510 s | 57.5 GB |
| CcPe' (custom, V1+pool) | 23,770 (23,546) | 75 (82) | 0.85 % (0.66-1.04) | 0.94 % | 1.010 | 2,255 s | 25.5 GB |

Before = the matching earlier arms (FbV1, FbV1_s1, FbP, FbPp, FbF, Fe, Pe') on the same code except for the flag.

## Criteria (frozen)
| criterion | value | result |
|---|---|---|
| **K1** excess (mean of 4 prefilter arms − K = 0) | 0.366 → **0.214** points, limit ≤ 0.183 | **fail** (42 % reduction, 50 % needed) |
| **K1** CcV1 − CcF, 95 % CI | +0.34 (−0.10, +0.78) | pass (includes 0) |
| **K2** no FDP harm (CcF, Ce, CcPe' ≤ before + 0.25) | 1.21 / 1.43 / 0.85 % against 1.21 / 1.63 / 0.94 % | **pass** (all equal or lower) |
| **K3** human IDs ≥ 0.97 × before | 0.998-1.034 | **pass** (IDs rise in every prefilter arm) |
| **K4** A+C excess per 1,000 IDs (CcV1 against FbV1) | 2.60 → **0.91** (−65 %) | **pass** (supporting) |

**Verdict under the frozen rule: "fails (K1)".** The excess fell by 42 %, short of the 50 % required. Per the plan, I
do not retune claim_q, anchor_apex_s or the rule.

## Reading
- **It does what it was designed to do:**
  - The neighbour component (categories A + C) of V1's null-target excess falls by 65 %. Category C goes from
    55 T / 36 D to 30 / 28, essentially balanced.
  - Category A goes from 20 / 0 to 13 / 1.
- **What remains is category D** (no identified neighbour): 54 / 24 → 76 / 36, excess 30 → 40.
  - That is the part RESULT_RESIDUAL_DIAG already flagged as unexplained. Claim competition is not designed to reach
    it, and it doesn't.
  - Some former A/C nulls may now sit in D (their neighbour no longer co-elutes inside the claimed span). Categories
    are recomputed per run, so this is not separable here.
- **Gain with no cost:**
  - FDP falls or stays the same in all 7 arms, including both K = 0 references and the custom entrapment, which has
    no designed neighbours.
  - Human IDs rise 2.3-3.4 % in every prefilter arm. Removing borrowed signal seems to help real IDs win their
    competition too.
- **By prefilter:**
  - V0 (CcP, 1.24 %) and V1+pool (CcPp, 1.30 %) are now within about 0.1 point of K = 0 (1.21 %).
  - V1 alone stays elevated: CcV1 1.55 % and CcV1_s1 1.61 %, mean 1.58 % against 1.21 %.
  - Seed s1 did not move (1.60 → 1.61 %). The seed spread is still about ±0.05 points.
- **Validity:**
  - The rule is label-blind: claimants are pair winners chosen identically for targets and decoys, and a pair never
    claims within its own family.
  - G1 shows defaults are untouched.
  - The features only enter the scorer, so no identification is removed after scoring, and TDC is unchanged.

## Caveats
- One raw file (D) with small counts (about 50-150 entrapment hits per arm). The K1 shortfall (0.214 against 0.183
  points) is within one run's noise.
- Runtime: the interference step runs twice in the second pass. Wall time is within ±1 % of the matching Fb arms,
  and peak RSS is unchanged.
- The remaining V1 excess is category D. Its cause is open; the plan's next step is a check of prediction quality for
  shuffled targets against decoys.

## Decisions for the user (not made here)
- Whether to keep `-claim_competition` as opt-in, or plan a default-on change. It passed K2, K3 and K4 but failed K1
  narrowly.
- Whether to plan the category-D diagnosis next.
