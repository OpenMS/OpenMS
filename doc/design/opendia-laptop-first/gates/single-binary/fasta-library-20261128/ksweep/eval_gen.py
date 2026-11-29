#!/usr/bin/env python3
"""PLAN_GENERALIZE evaluation (frozen with the plan). Usage: eval_gen.py <collected dir> <out.json>

<collected dir>: runs/<ARM>/precursors.slim.tsv.gz, runs/<ARM>.time, ratios.json, G1.txt (from collect_gen.sh).
Pair maps: HeLa arms the FDRBench protein DB (map "protein"), Astral arms the ProteoBench peptide FASTA ("adjacent").

Per arm at run q <= 0.01 (and the full grid of paired.py): N, N_E, human IDs, FDP lower / combined(r0, r_lib) /
paired, SE_paired = sqrt(N_E + n1 + 4 n2) / N (Poisson on the paired numerator terms), wall, peak RSS.
Criteria (PLAN_GENERALIZE):
  C1 per default arm: lower <= 0.01 and paired <= 0.01 + 1.96 SE_paired.
  C2 per file (D, H, N2, A1): delta = paired(default s0) - paired(K0), CI95 = delta +- 1.96 sqrt(SE1^2 + SE2^2).
  C3 per file (D, H, N2, A1): human IDs(default s0) / human IDs(K0).
"""
import json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paired

FB = os.environ.get("GEN_FB", "/home/singjc/.jcode/scratch/fasta-library-20261128/fdrbench/human_fdrbench.fasta")
AF = os.environ.get("GEN_AF", "/home/singjc/.jcode/scratch/fasta-library-20261128/gen/fasta/"
                    "ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta")
DEFAULT = ["D_s0", "D_s1", "H_s0", "H_s1", "N2_s0", "A1_s0", "A2_s0", "A3_s0"]
K0 = {"D": "D_K0", "H": "H_K0", "N2": "N2_K0", "A1": "A1_K0"}


def timefield(path, key):
    for line in open(path):
        if key in line:
            return line.rsplit(" ", 1)[1].strip()


def wall(path):
    t = [float(x) for x in timefield(path, "Elapsed (wall clock)").split(":")]
    return sum(v * 60 ** i for i, v in enumerate(reversed(t)))


def arm_result(d, arm, ratios):
    table = f"{d}/runs/{arm}/precursors.slim.tsv.gz"
    if not os.path.exists(table):
        return {"status": "FAILED_OR_MISSING"}
    kind, fasta = ("adjacent", AF) if arm.startswith("A") else ("protein", FB)
    r0 = ratios.get(f"candidates_{arm}", {}).get("ratio")
    rl = ratios.get(f"library_{arm}", {}).get("ratio")
    res = paired.evaluate(kind, fasta, table, r0)
    for g in res["grid"]:
        n = g["N"]
        g["se_paired"] = math.sqrt(g["N_E"] + g["E_ge_s_gt_T"] + 4 * g["E_gt_T_ge_s"]) / n if n else None
        g["combined_r_lib"] = g["N_E"] * (1 + 1 / rl) / n if n and rl else None
        g["human"] = g["N_T"]
    one = next(g for g in res["grid"] if g["alpha"] == 0.01)
    tf = f"{d}/runs/{arm}.time"
    res.update({"status": "SUCCESS", "r0": r0, "r_lib": rl, "at_1pct": one, "wall_s": wall(tf),
                "maxrss_gb": int(timefield(tf, "Maximum resident")) / 1024 ** 2})
    return res


def main(d, out):
    ratios = json.load(open(f"{d}/ratios.json")) if os.path.exists(f"{d}/ratios.json") else {}
    arms = DEFAULT + list(K0.values())
    R = {"arms": {a: arm_result(d, a, ratios) for a in arms}}
    R["G1"] = open(f"{d}/G1.txt").read() if os.path.exists(f"{d}/G1.txt") else "MISSING"
    c1 = {}
    for a in DEFAULT:
        x = R["arms"][a]
        if x["status"] != "SUCCESS":
            c1[a] = {"pass": False, "reason": "run failed or missing"}
            continue
        g = x["at_1pct"]
        limit = 0.01 + 1.96 * g["se_paired"]
        c1[a] = {"lower": g["lower"], "paired": g["paired"], "limit": limit,
                 "pass": g["lower"] <= 0.01 and g["paired"] <= limit}
    R["C1"] = {"per_arm": c1, "all_pass": all(v["pass"] for v in c1.values())}
    c2, c3 = {}, {}
    for f, k in K0.items():
        a, b = R["arms"][f"{f}_s0"], R["arms"][k]
        if a["status"] != "SUCCESS" or b["status"] != "SUCCESS":
            c2[f] = c3[f] = None
            continue
        ga, gb = a["at_1pct"], b["at_1pct"]
        delta = ga["paired"] - gb["paired"]
        half = 1.96 * math.sqrt(ga["se_paired"] ** 2 + gb["se_paired"] ** 2)
        c2[f] = {"delta": delta, "ci95": [delta - half, delta + half], "excess_present": delta - half > 0}
        c3[f] = {"human_default": ga["human"], "human_K0": gb["human"], "ratio": ga["human"] / gb["human"]}
    R["C2"], R["C3"] = c2, c3
    json.dump(R, open(out, "w"), indent=1)
    print(f"{'arm':7} {'N':>7} {'N_E':>5} {'human':>7} {'lower':>7} {'comb':>7} {'paired':>7} {'se':>6} {'wall_h':>6} {'rss':>5}")
    for a, x in R["arms"].items():
        if x["status"] != "SUCCESS":
            print(f"{a:7} {x['status']}")
            continue
        g = x["at_1pct"]
        comb = g.get("combined")
        print(f"{a:7} {g['N']:7d} {g['N_E']:5d} {g['human']:7d} {100*g['lower']:6.2f}% {100*comb if comb else float('nan'):6.2f}% "
              f"{100*g['paired']:6.2f}% {100*g['se_paired']:5.2f} {x['wall_s']/3600:6.2f} {x['maxrss_gb']:5.1f}")
    print(json.dumps({k: R[k] for k in ("C1", "C2", "C3")}, indent=1))
    print(R["G1"])


if __name__ == "__main__":
    main(*sys.argv[1:3])
