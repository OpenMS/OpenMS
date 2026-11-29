#!/usr/bin/env python3
"""PLAN_KSWEEP S5 (exploratory, label-blind): survey-only depth estimates per file. Usage: ksurvey.py FILE=survey.tsv ...

survey.tsv columns: pair, traml_id, target_coelution, decoy_coelution, statistic (max of the two). Uses only the
target-vs-decoy competition of the survey, never entrapment labels. Pairs sorted by statistic (descending, ties by pair).
  b       = share of target wins among decided pairs (t != d) in the bottom half by statistic (the null-tail bias)
  e_i     = 1(t > d) - 1(d > t) - (2 b - 1) 1(t != d)   (bias-corrected excess of pair i)
  S       = max over k of the cumulative sum E(k) of e_i over the top k pairs
  k_q     = smallest k with E(k) >= q S, for q = 0.5, 0.9, 0.95, 0.99
Note: the prefilter ranks by the pooled statistic (charge siblings + 0.5 x protein top-3), which the TSV does not hold;
these depths use the raw per-pair statistic.
"""
import json, sys


def depths(path):
    rows = []
    with open(path) as h:
        next(h)
        for line in h:
            p = line.rstrip("\n").split("\t")
            rows.append((-float(p[4]), int(p[0]), float(p[2]), float(p[3])))
    rows.sort()
    n = len(rows)
    tail = rows[n // 2:]
    tw = sum(1 for _, _, t, d in tail if t > d)
    dw = sum(1 for _, _, t, d in tail if d > t)
    b = tw / (tw + dw)
    c = 2 * b - 1
    e = 0.0
    cum = []
    for _, _, t, d in rows:
        e += (t > d) - (d > t) - c * (t != d)
        cum.append(e)
    S = max(cum)
    out = {"pairs": n, "tail_target_win": b, "S": S}
    for q in (0.5, 0.9, 0.95, 0.99):
        out[f"k{int(q * 100)}"] = next(i + 1 for i, v in enumerate(cum) if v >= q * S)
    return out


if __name__ == "__main__":
    R = {}
    for arg in sys.argv[1:]:
        name, path = arg.split("=", 1)
        R[name] = depths(path)
    print(json.dumps(R, indent=1))
