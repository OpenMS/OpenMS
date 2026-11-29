# PLAN_D_DIAG: why null targets with no identified neighbour still beat their decoys (28-29 November 2026)

Written before any target/decoy split of the flags below has been seen. The only planned run before freezing is the
label-blind dry run (`DRY=1`).

## Why
- RESULT_CLAIM_COMPETITION: claim competition removed 65 % of the neighbour excess (categories A + C). The remaining
  V1 null-target excess sits in **category D** (no accepted, co-eluting parent or other neighbour): CcV1 76 T / 36 D.
- The user asks to diagnose these remaining false hits.

## Already seen, disclosed now
From existing outputs, I computed the D excess per identification, (T_D − D_D) / N:

| arm | points | SE |
|---|---|---|
| FbF (K = 0) | 0.124 | 0.094 |
| FbV1 s0, s1, s2, g1 | 0.200, 0.176, 0.169, 0.203 | about 0.06 |
| CcV1 | 0.261 | 0.069 |

- Of the 76 CcV1 D target winners, 42 were D target winners in FbV1, 33 were not accepted there, and 1 was C.
- No other target/decoy split of category D has been looked at beyond RESULT_RESIDUAL_DIAG (SMD: D target winners
  have generally better co-elution and match features, mt_*, x_fragment_coelution, 0.4-0.8 SD).

## Hypotheses
- **H_D1, sub-threshold parent:** the FDRBench parent is in the sample and co-elutes, but it was never accepted, so
  categories A and B miss it and claim competition cannot claim it (claimants are accepted winners only). The shuffled
  target still borrows the parent's shared fragments (about 23 % of b/y masses are shared).
- **H_D2, sub-threshold other neighbour:** as H_D1, but another human peptide (not the parent) is scored, not
  accepted, and co-elutes sharing ≥ 3 of the winner's 6 search fragments.
- **H_D3, similarity without a detected window:** target-won D pairs have higher target-to-parent fragment similarity
  (s_par) than decoy-won D pairs, even when no parent window co-elutes. That would point to borrowing a signal no
  scored window covers, such as a parent span outside the reported best window.
- **H_D0, baseline:** D is the excess that K = 0 also has, not something the prefilter adds.

## Flags (`diag_d.py`)
Flags are computed for every accepted null pair winner in category D (and A, as a positive control). They use the
pair's target sequence, its FDRBench parents and the **winner's** apex and fragments. The rule is identical for
target and decoy winners.

| flag | definition |
|---|---|
| **F1** | A parent (any charge) has a scored target window whose RT span contains the winner apex, in the K = 0 reference FbF (full library) or in this arm, at any q |
| F1_lib / F1_cut | F1, and the parent is / is not in this arm's searched library |
| **F2** (k = 3) | Not F1. Another human target scored in FbF (not entrapment, not the parent, not the pair's sequence), span containing the apex, \|Δ m/z\| ≤ 25, \|Δ 1/K0\| ≤ 0.05, sharing ≥ 3 of the winner's 6 search fragments within 10 ppm. k = 2 and k = 4 are secondary |
| **s_par** | Share of the target sequence's b2..b(L−1) and y1..y(L−1) masses (0.01 Da) present in a parent's set (max over parents) |

**Per flag:** T_F, D_F, rate among target and decoy winners, difference with 95 % Wald CI, and the share of the D
excess carried, (T_F − D_F) / (T − D).

**Limitations:** FbF reports one window per precursor (its best), so "span" means the best window's span. A parent
whose best window lies elsewhere but which elutes at the apex is missed by F1 and counted under H_D3.

## Groups
- **Primary:** Cc V1 = CcV1 + CcV1_s1.
- **Secondary:** Fb V1 = FbV1 s0/s1/s2/g1, and K = 0 = FbF.

Per-pair categories come from the frozen `diag_residual.py`:
- Fb arms and FbF: `rd_main3.json`.
- CcV1: `k4_cc.json`.
- CcV1_s1: a new `diag_residual.py` run with the same code (`rd_ccs1.json`, no survey or features join). Its
  category counts are printed by that script and will be reported as they come.

## Decision rules (primary group; fixed now)
A flag **explains** the D excess when all three hold:
1. its rate difference (T − D winners) has a 95 % CI excluding 0;
2. it carries ≥ 40 % of the D excess;
3. it is not saturated (decoy-winner rate < 0.8).

| outcome | conclusion and next step (each needs its own frozen plan) |
|---|---|
| F1 explains | Sub-threshold parent borrowing. Fix candidate: label-blind **isobaric sibling competition**, where scored candidates in the same window with the same precursor m/z (within tolerance) and ≥ 50 % shared theoretical b/y ions compete before the GBM (best one keeps the shared signal), whatever their q. Decoys compete with their own isobaric siblings under the same rule. |
| F2 explains (F1 does not) | Sub-threshold non-parent neighbour. Fix candidate: extend claimants to non-accepted windows weighted by first-pass score, with a saturation check (G2-like) first. |
| F1 and F2 both explain | Report both. The fix candidate is the union. |
| Neither explains, and s_par's T − D difference has a CI excluding 0 | Similarity-linked borrowing outside the scored windows (H_D3). Next step: an XIC-level check of parent fragment signal at the winner apex. Not a fix yet. |
| None of the above | The cause is not located at this resolution. Report H_D0 descriptively: the Cc V1 − FbF difference in D excess per ID with a CI. Stop. |

**Predictions** (for honesty):
- F1 carries the largest share, 30-60 %.
- F1_cut is small (B_cut was 0 for accepted parents, though sub-threshold parents may differ).
- F2 at k = 3 carries < 25 %.
- The Fb V1 group shows the same pattern as Cc V1.

## Plumbing gate (dry run, label-blind)
Every arm must pass all of these:
- target row found for 100 % of D pairs;
- parent mapped for ≥ 99 %;
- winner fragments found for ≥ 99 %;
- F1 positive control: F1 = 1.0 on category A (A means an accepted parent co-elutes, so F1 must fire).

The dry run also reports the pooled (T + D) D-pair rate of each flag:
- If a primary flag (F1 or F2_3) has a pooled rate ≥ 0.9, it is non-informative. I will say so before the main run
  and keep it in the report, without changing its definition.
- If a gate check fails, I fix the plumbing only and rerun the dry run.

## Caveats (state in the result)
- These are descriptive diagnostics on existing outputs of one raw file, with small counts (Cc V1 D: about 150-230
  pairs).
- Differences below about 15 points of rate are not resolvable.
- Nothing here changes OpenDIA.
