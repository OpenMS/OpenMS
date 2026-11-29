# PLAN_SIBLING_COMPETITION: built-in, rank-free isobaric sibling competition (29 November 2026)

Written before any run with the flag. Code: OpenMS b0afc93e58, `-sibling_competition` (off by default). All OpenDIA
tests pass (29/29), including the new `testSiblingFilter`.

## Why
- RESULT_D_DIAG found that about half of the remaining V1 null-target excess (category D, after claim competition)
  is **sub-threshold parent borrowing**:
  - the FDRBench parent co-elutes and has a scored window, but it is not accepted (median q 0.95);
  - claim competition cannot claim for it, because its claimants are accepted first-pass winners only.
- The frozen next step was label-blind isobaric sibling competition.

## Mechanism (code b0afc93e58)
- **New mode** of `InterferenceResolver::ClaimFilter`: no rank, plus an isobaric test.
  - b claims from window a only when b and a are of different peptide families, have the same precursor charge,
    and have precursor m/z within `sibling_ppm` (10 ppm, of a's m/z).
  - Every scored window is a claimant **whatever its score**.
  - All other link tests are unchanged: same isolation window, RT overlap, a shared fragment within the calibrated
    ppm, and 1/K0.
- **The explained signal** uses the existing intensity model: the claimant's scale from its *unshared* fragments,
  times its library intensity on the shared fragment, times the RT-profile overlap.
  - A sibling with no unshared signal explains nothing.
  - Siblings claim in both directions, so the data decide which one keeps the shared fragments.
- **Four new features in every pass:** sb_explained, sb_libcos_resid, sb_dlibcos and sb_nclaim, appended after
  cc_*. Nothing is removed after scoring.
- **Label-blind:**
  - The filter reads no labels.
  - A pseudo-reversed decoy of an entrapment target is isobaric with the parent too, and is claimed by the same rule.
    Its claim is small only if it really shares fewer fragments with the parent (about 5 % of b/y masses, against
    23 % for the shuffled target).
  - The asymmetry comes from the data, not the rule.

## Arms (D, FDRBench database, SIF built from b0afc93e58, seed 0; fresh full runs, cold caches)
All arms run **`-claim_competition -sibling_competition`** and are compared with the claim-competition arms on the
same flags except `-sibling_competition`.

| arm | extra flags | compared with |
|---|---|---|
| SbV1 | `-survey_predicted`, plus `-features_out` | CcV1 |
| SbV1_s1 | as SbV1, seed 1 | CcV1_s1 |
| SbP | (V0 survey) | CcP |
| SbPp | `-survey_predicted -survey_pool` | CcPp |
| SbF | `-prefilter_pairs 0` | CcF |
| Se | custom entrapment, `-prefilter_pairs 0` | Ce |
| SbPep | custom entrapment, `-survey_predicted -survey_pool` | CcPep |

- **Scripts:** `arms_sb.sbatch`, `slim_sb.sh`, `ratio_sb.sh`, and `eval_sb.py` (S1-S3, mechanical).
- **Evaluator self-check:** fed with the Cc slim files relabelled as Sb arms, `eval_sb.py` reproduces eval_cc's
  N, N_e, FDP_c and excess (0.2139 points), and gives S3 ratios of 1.000. Output in `eval_sb_selfcheck.txt`.

## Gates before the criteria are read
- **G1, default path unchanged:** without the flag, the empirical-library identity run on D (`identity_D_sb.sh`)
  gives the 3 reference files byte-identical and the 15 v1 files the same. Any difference: stop and fix.
- **G2, the mechanism fires and is not saturated** (SbV1 `-features_out`, all windows, label-blind):
  - share(sb_nclaim > 0) ≤ 0.5 × share(i_nclaim > 0);
  - **and** share(sb_nclaim > 0) ≥ 0.001.
- **G3:** all 7 runs exit 0, and each log reports N.

## Criteria (frozen)
- **S1, excess:**
  - mean FDP_c(r0) of SbV1, SbV1_s1, SbP and SbPp, minus SbF, is ≤ 0.5 × the **original** excess (0.366 points,
    Fb arms, the K1 baseline). The limit is therefore ≤ 0.183 points, the bar claim competition alone missed
    (0.214);
  - **and** SbV1 − SbF has a 95 % CI (independent Poisson on N_e) that includes 0.
- **S2, no FDP harm:** SbF, Se and SbPep are each ≤ their Cc arm + 0.25 points.
- **S3, sensitivity cost:** human IDs at run q ≤ 0.01 are ≥ 0.97 × the matching Cc arm in every arm.
- **S4, mechanism (supporting):**
  - `diag_residual.py` and `diag_d.py`, unchanged, are rerun on SbV1. The F1-flagged D excess (T_F − D_F) per
    1,000 IDs must fall ≥ 50 % against CcV1 (23 − 4 = 19 per 15,347 IDs, so 1.24).
  - If S1 passes but S4 does not, the gain is not from the intended mechanism; I report that.

**Verdict:**
- **"Sibling competition works":** S1, S2 and S3 pass. It stays opt-in until the user decides on defaults.
- **"Fails (S1)":** report it. No retuning of sibling_ppm or the rule.
- **"Costs IDs":** S1 passes but S3 fails.

**Predictions** (for honesty):
- S4 passes on the F1_lib part only. Parents cut by the prefilter (F1_cut, about 16 % of the D excess) are not in
  the library, so they cannot claim.
- So S1 is borderline: the expected excess is about 0.15-0.20 points.
- SbF is unchanged within ±0.1 point.
- Human IDs change by less than 1 %.

## Caveats (to state in the result)
- One raw file and two entrapment designs, with small counts.
- **Why FDRBench is the stress case:** FDRBench nulls have an isobaric parent by construction, and real false
  targets rarely do. Real isobaric siblings of other families (I/L variants, positional isomers, residue swaps) also
  compete under the rule. That is intended, but it could cost real IDs where two true isobaric peptides co-elute.
  S3 measures this cost.
- The sb_* features are computed in both passes, so the first-pass claimants of claim competition can change too.
  That is part of the tested configuration.
- The sibling resolver call adds a third interference pass per group. Wall time and peak RSS are reported.
