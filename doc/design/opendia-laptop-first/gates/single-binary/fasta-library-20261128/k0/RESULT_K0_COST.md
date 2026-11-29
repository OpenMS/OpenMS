# RESULT_K0_COST: direct K = 0 library path

Written 29 November 2026 after the real-data K = 0 check completed. This note records the full real-data equivalence gate for the cost fix.

## Change

OpenDIA commit `1d06051037` makes `-prefilter_pairs 0` bypass `writeSurveyLibrary` and the survey search. It writes the final library directly from the enumerated candidates. The direct route still predicts the accepted calibration panel and then the final fragments for every candidate pair. It uses the same panel rule, pair order, metadata, and final writer as the survey route.

This removes the unused top-six survey MS2 prediction for all 6,855,713 pairs. It does not remove the final library prediction or the raw-data search.

## Real-data check

- Raw: HeLa diaPASEF D, `20200505_Evosep_200SPD_SG06-16_MLHeLa_200ng_py8_S3-A1_1_2737.d`.
- FASTA: `human_fdrbench.fasta`, 6,855,713 target-decoy pairs.
- Command setting: `-prefilter_pairs 0`, seed 0, 16 threads.
- New binary SHA256: `4c3e379e80584fae5fc66f0eaf92040462859b4899b21e9e1ffce71dad022e6e`.
- Direct final library: 6,054,379 pairs, 801,334 pairs dropped below three fragments.
- Calibration panel: 38,563 pairs.
- Direct final MS2 prediction: 1,101.250821 seconds, including the final writer's completion message.

The two library outputs are byte-identical to the read-only PLAN_GENERALIZE D K = 0 cache:

| output | SHA256 |
|---|---|
| `human_fdrbench.library.parquet` | `a825e98a0a9b8d221459c46d2ec42c562ef01d5fef0cd9e2eeec19f05f6fe811` |
| `human_fdrbench.library.search.parquet` | `ffb5c2830daac32b7c183b7091d34133dd436aed768c906f8e3e65838c05543b` |

The same SHA256 was obtained for each file in both `generalize/cache/D_K0/` and `generalize/k0check/cache/`, and `cmp` reported `SAME_BYTES` for both files.

The complete downstream output is also byte-identical:

| output | SHA256 |
|---|---|
| `precursors.tsv` | `b8a24921f0d9dadb49e26a3e259e622509c85d0620e4ceeede2eac25936a8e69` |

`cmp` reported `SAME_BYTES precursors.tsv` between `generalize/runs/D_K0/` and the direct K = 0 run.

## Cost comparison

The old PLAN_GENERALIZE D K = 0 run took 3:14:39 wall time. The direct route took 2:50:29 wall time, saving 24 minutes 10 seconds end to end. The direct route avoids the unused survey prediction stage, which took 1,101.250821 seconds, or 18 minutes 21 seconds, on this same input and configuration. Peak resident memory was 77,673,556 kB.

## Caveat

This gate proves real-data equivalence of the final and search libraries and the complete downstream `precursors.tsv` output. No label-dependent rule or post-search filter is involved.
