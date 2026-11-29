#!/usr/bin/env python3
"""PLAN_SIBLING_COMPETITION evaluation (written before any Sb result). Applies S1-S3 mechanically.

Usage: eval_sb.py <slim_dir> <ratios_sb.json> <eval_cc.json> <out.json>
  slim_dir/runs_sb/<ARM>/precursors.slim.tsv.gz (+ <ARM>.time); ratios_sb.json from ratio_sb.sh: candidates_<ARM>.
Per arm: N (target precursor winners at run q <= 0.01), N_e, N_human, FDP_c(r0) = N_e (1 + 1/r0) / N with each arm's
own r0, 95 % Poisson CI on N_e, wall, peak RSS. Same estimator as eval_fb.py / eval_fasta.py.
Baselines: the claim-competition arms (eval_cc.json, RESULT_CLAIM_COMPETITION) and, for S1, the original arms (BEFORE).
"""
import csv, glob, gzip, json, math, re, sys

slim, ratios, ccjson, out = sys.argv[1:5]
SPLIT = re.compile(r"[;,]")
LABEL = {"SbV1": "fdrbench", "SbV1_s1": "fdrbench", "SbP": "fdrbench", "SbPp": "fdrbench", "SbF": "fdrbench",
         "Se": "entrap", "SbPep": "entrap"}
# Before (recorded; N, N_e, FDP_c(r0), N_human). FbV1_s1 human = T - T_e from d1_pf.json.
BEFORE = {"FbV1": (14994, 129, 0.017212, 14865), "FbV1_s1": (14774, 118, 0.015979, 14656), "FbP": (11120, 85, 0.015291, 11035),
          "FbPp": (20258, 149, 0.014715, 20109), "FbF": (8074, 49, 0.012140, 8025), "Fe": (9270, 56, 0.016291, 9214),
          "Pep": (23546, 82, 0.009383, 23464)}
MATCH = {"SbV1": "CcV1", "SbV1_s1": "CcV1_s1", "SbP": "CcP", "SbPp": "CcPp", "SbF": "CcF", "Se": "Ce", "SbPep": "CcPep"}


def member(mode):
    return (lambda p: p.endswith("_p_target")) if mode == "fdrbench" else (lambda p: p.startswith("ENTRAP_"))


def timefield(arm, key):
    for line in open(f"{slim}/runs_sb/{arm}.time"):
        if key in line: return line.rsplit(" ", 1)[1].strip()


def evaluate(arm, r0):
    is_e = member(LABEL[arm])
    rows = [r for r in csv.DictReader(gzip.open(f"{slim}/runs_sb/{arm}/precursors.slim.tsv.gz", "rt"), delimiter="\t")
            if r["decoy"] == "false" and float(r["run_q_value"]) <= 0.01]
    n = len(rows)
    ne = sum(1 for r in rows if (lambda ps: bool(ps) and all(is_e(p) for p in ps))([p for p in SPLIT.split(r["proteins"]) if p]))
    k = 1 + 1 / r0
    t = [float(x) for x in timefield(arm, "Elapsed (wall clock)").split(":")]
    return {"N": n, "N_e": ne, "N_human": n - ne, "r0": r0, "FDP_c": ne * k / n,
            "ci95": [max(ne - 1.96 * math.sqrt(ne), 0) * k / n, (ne + 1.96 * math.sqrt(ne)) * k / n],
            "var": ne * (k / n) ** 2, "wall_s": sum(v * 60 ** i for i, v in enumerate(reversed(t))),
            "maxrss_gb": int(timefield(arm, "Maximum resident")) / 1024 ** 2}


CCMATCH = {"CcV1": "FbV1", "CcV1_s1": "FbV1_s1", "CcP": "FbP", "CcPp": "FbPp", "CcF": "FbF", "Ce": "Fe", "CcPep": "Pep"}


RT = json.load(open(ratios))
CC = json.load(open(ccjson))
R = {a: evaluate(a, RT[f"candidates_{a}"]["ratio"]) for a in LABEL}
PRE_AFTER, PRE_ORIG = ["SbV1", "SbV1_s1", "SbP", "SbPp"], ["FbV1", "FbV1_s1", "FbP", "FbPp"]
ex_orig = sum(BEFORE[a][2] for a in PRE_ORIG) / 4 - BEFORE["FbF"][2]
ex_cc = sum(CC[MATCH[a]]["FDP_c"] for a in PRE_AFTER) / 4 - CC["CcF"]["FDP_c"]
ex_after = sum(R[a]["FDP_c"] for a in PRE_AFTER) / 4 - R["SbF"]["FDP_c"]
d = R["SbV1"]["FDP_c"] - R["SbF"]["FDP_c"]; h = 1.96 * math.sqrt(R["SbV1"]["var"] + R["SbF"]["var"])
S1 = {"excess_original": ex_orig, "excess_cc": ex_cc, "excess_after": ex_after, "limit": 0.5 * ex_orig,
      "SbV1_minus_SbF": [d, d - h, d + h], "pass": ex_after <= 0.5 * ex_orig and d - h <= 0 <= d + h}
S2 = {a: {"after": R[a]["FDP_c"], "cc": CC[MATCH[a]]["FDP_c"], "pass": R[a]["FDP_c"] <= CC[MATCH[a]]["FDP_c"] + 0.0025}
      for a in ("SbF", "Se", "SbPep")}
S2["pass"] = all(v["pass"] for v in S2.values())
S3 = {a: {"human_after": R[a]["N_human"], "human_cc": CC[MATCH[a]]["N_human"],
          "ratio": R[a]["N_human"] / CC[MATCH[a]]["N_human"]} for a in LABEL}
for v in S3.values(): v["pass"] = v["ratio"] >= 0.97
S3["pass"] = all(v["pass"] for k, v in S3.items() if k != "pass")
if S1["pass"] and S2["pass"] and S3["pass"]: verdict = "sibling competition works"
elif not S1["pass"]: verdict = "fails (S1)"
elif not S3["pass"]: verdict = "costs IDs (S1 passes, S3 fails)"
else: verdict = "S1 and S3 pass, S2 fails (FDP harm)"
R["criteria"] = {"S1": S1, "S2": S2, "S3": S3, "verdict": verdict}
json.dump(R, open(out, "w"), indent=1)
for a in LABEL:
    r = R[a]; c = CC[MATCH[a]]; b = BEFORE[CCMATCH[MATCH[a]]]
    print(f"{a:8s} N {r['N']:6d} (cc {c['N']:6d})  N_e {r['N_e']:4d} ({c['N_e']:4d})  FDP_c {100 * r['FDP_c']:.2f} % "
          f"({100 * r['ci95'][0]:.2f}-{100 * r['ci95'][1]:.2f}; cc {100 * c['FDP_c']:.2f} %, original {100 * b[2]:.2f} %)  "
          f"human x{r['N_human'] / c['N_human']:.3f}  wall {r['wall_s']:.0f} s  rss {r['maxrss_gb']:.1f} GB")
print(json.dumps(R["criteria"], indent=1))
