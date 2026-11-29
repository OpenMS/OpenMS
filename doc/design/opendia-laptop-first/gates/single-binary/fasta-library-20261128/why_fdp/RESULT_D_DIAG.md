# RESULT_D_DIAG (29 November 2026)

Plan: PLAN_D_DIAG (frozen d6c4aeaea8). Dry-run gate 45541623 **passes** (`dd_dry.txt`, 99513cfe7d):
- target row, parent mapping and winner fragments found for 100 % of D pairs in all 7 arms;
- F1 = 1.0 on category A in all 7 (positive control);
- no primary flag at a pooled rate ≥ 0.9 (F1 0.22-0.33, F2_3 0.10-0.23).

Main job 45541873 → `dd_main.json` and `dd-dd-main.45541873.out`. Per-pair categories for CcV1_s1 come from a fresh
run of the frozen `diag_residual.py` (`rd_ccs1.json`): A 12 / 1, B 0, C 33 / 24, **D 78 / 41**.

## Category-D null pair winners, flagged (primary group Cc V1 = CcV1 + CcV1_s1: D 154 T / 77 D, excess 77)
| flag | T_F / D_F | rate T / D winners | difference (95 % CI) | share of D excess | explains? |
|---|---|---|---|---|---|
| **F1** parent window co-elutes (any q) | 50 / 10 | 0.325 / 0.130 | **+0.195 (+0.089, +0.300)** | **52 %** | **yes** |
| F1_lib (parent in the searched library) | 31 / 3 | 0.201 / 0.039 | +0.162 (+0.086, +0.239) | 36 % | (sub-flag) |
| F1_cut (prefilter cut the parent) | 19 / 7 | 0.123 / 0.091 | +0.032 (−0.050, +0.115) | 16 % | no |
| **F2** other human neighbour, ≥ 3 of 6 fragments | 25 / 21 | 0.162 / 0.273 | −0.110 (−0.226, +0.005) | 5 % | no |
| F2, ≥ 2 of 6 | 67 / 52 | 0.435 / 0.675 | −0.240 (−0.371, −0.110) | 19 % | no (opposite sign) |
| F2, ≥ 4 of 6 | 3 / 7 | 0.019 / 0.091 | −0.071 (−0.139, −0.004) | −5 % | no |
| s_par (target-parent b/y share) | 0.250 / 0.195 | | +0.055 (+0.007, +0.103) | | (only used if F1 and F2 fail) |

**Per arm, F1:**

| arm | F1 T_F / D_F | difference (95 % CI) | share of D excess |
|---|---|---|---|
| CcV1 | 23 / 4 | +0.19 (+0.05, +0.34) | 48 % |
| CcV1_s1 | 27 / 6 | +0.20 (+0.05, +0.35) | 57 % |
| Fb V1 group | 64 / 13 | +0.17 (+0.09, +0.26) | 46 % |
| FbF (K = 0) | 14 / 5 | +0.20 (−0.03, +0.44) | 90 % of a small excess of 10 |

## Verdict under the frozen rule: **F1 explains** (sub-threshold parent borrowing); F2 does not
Many of the remaining excess null targets co-elute with their FDRBench parent. The parent has a scored window at that
apex, but it was never accepted. Claim competition cannot reach these pairs, because its claimants are accepted
winners only.

| prediction | outcome |
|---|---|
| F1 largest, 30-60 % | met (52 %) |
| F1_cut small | met (16 %, CI includes 0) |
| F2 (k = 3) < 25 % | met (5 %) |
| Fb V1 same pattern | met (46 %, CI excludes 0) |

## Post hoc (not in the plan; descriptive)
**Parents are weak.** For F1 target winners, the parent's best co-eluting window has a median q of 0.95 (Cc V1;
quartiles 0.77-1.0). Five of 50 have q < 0.2. The parent signal is present but far below the threshold, so the parent
never becomes a claimant.

**Enrichment over chance** (`dd_exposure.py`, all scored null pairs, the same F1 span rule applied to each member's
apex). The fraction of apexes falling in a parent span:

| scope | target apex | decoy apex | difference |
|---|---|---|---|
| CcV1, all pairs | 18.3 % | 16.3 % | +2.1 points |
| CcV1, top 0.1 % by pair score | 23.6 % | 15.5 % | +8.1 points |
| CcV1 accepted D winners (above) | 32.5 % | 13.0 % | +19.5 points |

- Parent window spans are wide and cover about 16 % of decoy apexes by chance, so F1 includes coincidences.
- The target excess grows steadily with score, which is what borrowing predicts. Coincidence would give a flat
  difference.
- The pattern is the same at K = 0 (FbF top 0.1 %: +4.5 points) but weaker there.

**What remains:** with F1 removed, Cc V1 D is 104 T / 67 D (excess 37, about 48 % of D). The cause is not located:
- F2 is negative: decoy winners more often have a sub-threshold human neighbour sharing 2-3 fragments.
- s_par is slightly higher for target-won pairs (+0.055, CI just excludes 0). That is consistent with weaker,
  unwindowed parent borrowing (H_D3), but small.

**H_D0:** D excess per ID is Cc V1 0.251 points against FbF 0.124. The difference, +0.128 (−0.081, +0.337), has a CI
that includes 0. D is partly a baseline that K = 0 also has.

## What this means
1. **Mechanism (V1, after claim competition):** the null-target excess comes from:
   - accepted co-eluting neighbours: A 12 + C 2 = 14;
   - sub-threshold parents: about 19 of D's 40 in CcV1;
   - an unlocated remainder: about 20.

   The first two routes involve the FDRBench parent or a neighbour. The third is not located.
2. **The frozen next step is a fix candidate: label-blind isobaric sibling competition.**
   - Scored candidates in the same window with the same precursor m/z (within tolerance) and ≥ 50 % shared
     theoretical b/y ions compete before the GBM, whatever their q. The better one keeps the shared signal.
   - Decoys compete with their own isobaric siblings under the same rule.
   - Sibling competition was already one of the open options ("sibling-only variant"). It needs its own frozen plan
     and fresh runs.
3. **Relevance to real data:** FDRBench builds every null as a composition-preserving shuffle of a human peptide. Each
   null therefore has an isobaric parent sharing about 23 % of b/y ions, often present in the sample. Real false
   targets with an isobaric, fragment-similar, present sibling exist (positional isomers, I/L, swapped residues), but
   are much rarer. This route mostly inflates FDRBench's FDP estimate for prefiltered searches. The custom entrapment,
   which excludes such nulls, showed no prefilter increase.

## Caveats
- One raw file, with small counts (Cc V1 D: 231 pairs). F1's lower CI bound is +0.09.
- FbF and the arms report one window per precursor. "Parent window" therefore means the parent's best window, and
  span coincidence is common (about 16 % for decoys).
- The analysis is descriptive. Nothing here changes OpenDIA.
