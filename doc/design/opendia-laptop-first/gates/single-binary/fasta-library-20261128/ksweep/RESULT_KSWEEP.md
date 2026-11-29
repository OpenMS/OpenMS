# RESULT_KSWEEP: label-blind FASTA prefilter depth

Written 29 November 2026 after the frozen K sweep completed. This record evaluates the predeclared PLAN_KSWEEP rule and records the fixed-default decision.

## Question and frozen rule

The experiment compared K = 100k, 200k, 400k, 800k, 1.6M, 3.2M and all pairs on four raw files. The 800k arms and the all-pairs arms were the read-only PLAN_GENERALIZE references. The 20 new arms used the PLAN_GENERALIZE binary and settings, seed 0, 16 threads, copied candidate and survey caches, and changed only `-prefilter_pairs`.

The label-blind per-file choice was frozen before the sweep:

```
K*_f = argmax_K N_f(K)
```

where N is the number of target winners at run q <= 0.01, including entrapments because the pipeline cannot identify them. Ties choose the smaller K. The evaluator then measured human-ID regret, paired FDR changes relative to 800k, and the best single fixed K by worst-file human-ID share.

## Completion and integrity

- All 20 new arms exited 0. The eight PLAN_GENERALIZE reference arms were reused read-only.
- Collection and evaluation ran on Codon because the transfer link is too slow for the large precursor tables.
- The ratio self-check reproduced the recorded values exactly:
  - candidates: `0.9994012382639613`
  - final library: `0.9587164699877345`
- Evaluator JSON SHA256: `b0768afd1684ea45f0c1a6ac58bcfe203dd454238bd096c2313805d25f6d27a2`
- Evaluator text SHA256: `698c056eeb2a1fc0cb9a41b41cbedfe6d86a352da132cf6f0470c3f1774f1a80`
- Ratio self-check SHA256: `e046236768d90dbbb13040330bbcb8633c86048cd181742860c5758a5f0d90b7`
- Survey-depth JSON SHA256: `7f20671296fb9b269dee1e20900016e919a135e6d56647b895e68efb41cb0936`

## Arm results

Counts are at run q <= 0.01. `N` includes target winners, `N_E` is the entrapment count, and `human` is the target count after the frozen entrapment map. Paired is FDRBench's paired estimator.

| file | K | N | N_E | human | lower | paired | wall h | RSS GiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| D | 100k | 13,130 | 72 | 13,058 | 0.55% | 1.04% | 0.05 | 4.4 |
| D | 200k | 15,542 | 84 | 15,458 | 0.54% | 1.03% | 0.07 | 4.9 |
| D | 400k | 17,846 | 111 | 17,735 | 0.62% | 1.19% | 0.14 | 7.3 |
| D | 800k | 20,714 | 135 | 20,579 | 0.65% | 1.24% | 0.73 | 33.8 |
| D | 1.6M | 22,712 | 154 | 22,558 | 0.68% | 1.30% | 0.55 | 19.7 |
| D | 3.2M | 8,515 | 44 | 8,471 | 0.52% | 1.01% | 1.18 | 38.2 |
| D | all | 8,075 | 49 | 8,026 | 0.61% | 1.20% | 3.24 | 74.5 |
| H | 100k | 26,866 | 143 | 26,723 | 0.53% | 0.99% | 0.07 | 4.2 |
| H | 200k | 31,905 | 155 | 31,750 | 0.49% | 0.89% | 0.11 | 4.8 |
| H | 400k | 36,576 | 170 | 36,406 | 0.46% | 0.88% | 0.19 | 6.9 |
| H | 800k | 41,621 | 244 | 41,377 | 0.59% | 1.12% | 1.01 | 43.2 |
| H | 1.6M | 45,637 | 289 | 45,348 | 0.63% | 1.22% | 0.67 | 22.8 |
| H | 3.2M | 48,016 | 318 | 47,698 | 0.66% | 1.27% | 1.32 | 42.5 |
| H | all | 47,036 | 311 | 46,725 | 0.66% | 1.28% | 3.34 | 76.2 |
| N2 | 100k | 38,679 | 188 | 38,491 | 0.49% | 0.84% | 0.16 | 17.3 |
| N2 | 200k | 48,457 | 258 | 48,199 | 0.53% | 0.95% | 0.27 | 18.4 |
| N2 | 400k | 56,905 | 335 | 56,570 | 0.59% | 1.07% | 0.28 | 20.2 |
| N2 | 800k | 63,895 | 393 | 63,502 | 0.62% | 1.12% | 1.19 | 66.0 |
| N2 | 1.6M | 71,138 | 427 | 70,711 | 0.60% | 1.11% | 0.72 | 29.6 |
| N2 | 3.2M | 75,978 | 488 | 75,490 | 0.64% | 1.19% | 1.59 | 41.5 |
| N2 | all | 76,557 | 458 | 76,099 | 0.60% | 1.12% | 3.06 | 73.8 |
| A1 | 100k | 56,176 | 340 | 55,836 | 0.61% | 1.11% | 0.06 | 3.5 |
| A1 | 200k | 65,843 | 414 | 65,429 | 0.63% | 1.17% | 0.10 | 3.7 |
| A1 | 400k | 71,849 | 444 | 71,405 | 0.62% | 1.16% | 0.17 | 5.7 |
| A1 | 800k | 75,237 | 471 | 74,766 | 0.63% | 1.17% | 0.57 | 22.0 |
| A1 | 1.6M | 78,070 | 518 | 77,552 | 0.66% | 1.24% | 0.55 | 17.5 |
| A1 | 3.2M | 79,996 | 505 | 79,491 | 0.63% | 1.19% | 1.04 | 33.0 |
| A1 | all | 80,016 | 482 | 79,534 | 0.60% | 1.14% | 1.51 | 38.2 |

The wall and RSS values for new arms are the final-library and search stage with the survey cache reused. They are not cold end-to-end FASTA-library costs.

## Frozen criteria

### S1 and S2: label-blind K and regret

The label-blind choices were:

| file | K* from N | human at K* | best human K | regret |
|---|---:|---:|---:|---:|
| D | 1.6M | 22,558 | 22,558 at 1.6M | 0.00% |
| H | 3.2M | 47,698 | 47,698 at 3.2M | 0.00% |
| N2 | all | 76,099 | 76,099 at all | 0.00% |
| A1 | all | 79,534 | 79,534 at all | 0.00% |

S2 passes. The label-blind N argmax selected the same grid point as the human-ID argmax on all four files. This is an observational result on four files, not a proof that the selection rule is unbiased after searching seven depths.

### S3: paired FDR relative to 800k

K dependence exists somewhere on the grid. H has significantly lower paired FDR at 200k and 400k and significantly higher paired FDR at 3.2M and all pairs. N2 has significantly lower paired FDR at 100k and 200k. D and A1 have no grid comparison whose 95% interval excludes zero.

The 1.6M choice is not significantly different from 800k on any file. The paired-FDR deltas for 1.6M minus 800k are:

| file | delta | 95% CI | conclusion |
|---|---:|---:|---|
| D | +0.06 points | -0.15 to +0.28 | interval includes zero |
| H | +0.10 points | -0.05 to +0.24 | interval includes zero |
| N2 | -0.00 points | -0.12 to +0.11 | interval includes zero |
| A1 | +0.07 points | -0.04 to +0.19 | interval includes zero |

The calibration excess remains present across the grid. This experiment does not amend q calibration.

### S4: one fixed default

The best single K is 1.6M, with worst-file human-ID share 0.929 relative to each file's best depth. The frozen adequacy bar is 0.97, so S4 fails. No single fixed K is within 3% of the best file-specific human count on all four files.

The 1.6M choice is nevertheless the best fixed compromise under the frozen S4 criterion. It improves human IDs over 800k on every file, with no significant paired-FDR change relative to 800k, and avoids the collapse seen at 3.2M on D and the full-library cost. The default is therefore changed from 800k to 1.6M. This is a fixed compromise, not a claim that one K is optimal for every file.

### S5: survey-depth diagnostic

The bias-corrected survey depths were:

| file | tail target-win share | k50 | k90 | k95 | k99 |
|---|---:|---:|---:|---:|---:|
| D | 0.5084 | 15,605 | 162,743 | 202,138 | 309,228 |
| H | 0.5083 | 18,110 | 161,715 | 236,225 | 471,101 |
| N2 | 0.5081 | 25,676 | 189,897 | 305,364 | 499,580 |
| A1 | 0.5088 | 39,304 | 225,542 | 837,438 | 1,217,493 |

S5 is exploratory and has no verdict. These survey-excess depths do not predict useful final-library depth. For example, D's survey k95 is about 202k while its final-ID optimum is 1.6M, and N2/A1 continue gaining IDs through the all-pairs arm.

## Decision and follow-up

- Set the hard default to `-prefilter_pairs 1600000`.
- Keep `0` as the explicit no-prefilter mode. The K = 0 cost fix is recorded separately in `k0/RESULT_K0_COST.md`.
- Do not add an automatic per-file K selector. S2 is encouraging, but four files and seven analyses do not bound selection-induced FDR inflation. A future adaptive selector needs its own frozen plan.
- Keep AMEND_CALIBRATION separate. The K sweep changes depth, not the residual paired-FDR calibration excess.
