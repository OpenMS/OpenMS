#!/usr/bin/env python3
"""PLAN_KSWEEP evaluation (frozen with the plan). Usage: eval_ksweep.py <collected dir> <out.json>

<collected dir> (collect_ksweep.sh): runs/<ARM>/precursors.slim.tsv.gz and runs/<ARM>.time for the 20 sweep arms and
the 8 PLAN_GENERALIZE reference arms (<FILE>_s0 = K 800k, <FILE>_K0 = every pair), ratios.json (r_lib of the sweep arms),
ksurvey.json (S5). Per arm: eval_gen.arm_result (paired.py estimators at run q <= 0.01, the same pair maps), r0 from
the reference run's candidates ratio (the candidates library is the same file).

  S1 label-blind choice   K*_f = argmax_K N_f(K): target winners at run q <= 0.01 (entrapments included, as the
                          pipeline cannot tell them apart); ties to the smaller K.
  S2 regret               1 - human_f(K*_f) / max_K human_f(K); "label-blind choice adequate" if <= 0.02 on every file.
  S3 FDR across K         delta_f(K) = paired_f(K) - paired_f(800k), CI95 from the two SEs; "K-dependent FDR" if any
                          CI excludes 0 (reported with direction).
  S4 one default          for each K, min over files of human_f(K) / max_K' human_f(K'); best K and its value;
                          "one default adequate" if that value >= 0.97.
  S5 survey depths        ksurvey.json beside K*_f (exploratory, no verdict).
"""
import json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
import eval_gen

FILES = ["D", "H", "N2", "A1"]
GRID = [100, 200, 400, 800, 1600, 3200, 0]  # thousands; 0 = every pair (K0)
PAIRS = {"D": 6855713, "H": 6855713, "N2": 6855713, "A1": 4934989}


def arm(f, k):
    return {800: f"{f}_s0", 0: f"{f}_K0"}.get(k, f"{f}_k{k}")


def main(d, out):
    ratios = json.load(open(f"{d}/ratios.json"))
    ref = json.load(open(f"{d}/ratios_generalize.json"))
    for f in FILES:
        for k in GRID:
            a = arm(f, k)
            ratios[f"candidates_{a}"] = ref[f"candidates_{f}_s0"]
            if k in (800, 0):
                ratios[f"library_{a}"] = ref[f"library_{a}"]
    R = {"arms": {}, "S1": {}, "S2": {}, "S3": {}, "S4": {}}
    for f in FILES:
        for k in GRID:
            R["arms"][arm(f, k)] = eval_gen.arm_result(d, arm(f, k), ratios)
    ok = lambda a: R["arms"][a]["status"] == "SUCCESS"
    best_k = {}
    for f in FILES:
        ks = [k for k in GRID if ok(arm(f, k))]
        if not ks:
            R["S1"][f] = {"K_star": None, "missing": GRID}
            best_k[f] = {}
            R["S3"][f] = {}
            continue
        N = {k: R["arms"][arm(f, k)]["at_1pct"]["N"] for k in ks}
        H = {k: R["arms"][arm(f, k)]["at_1pct"]["human"] for k in ks}
        eff = lambda k: k if k else PAIRS[f] // 1000  # K0 = all pairs, for the tie rule
        top = max(N.values())
        kstar = min((k for k in ks if N[k] == top), key=eff)
        hmax = max(H.values())
        best_k[f] = H
        R["S1"][f] = {"K_star": kstar, "N": N, "missing": [k for k in GRID if k not in ks]}
        R["S2"][f] = {"human_at_K_star": H[kstar], "human_max": hmax, "K_human_max": max(H, key=H.get),
                      "regret": 1 - H[kstar] / hmax}
        g0 = R["arms"][arm(f, 800)]["at_1pct"] if ok(arm(f, 800)) else None
        s3 = {}
        for k in ks:
            if k == 800 or g0 is None:
                continue
            g = R["arms"][arm(f, k)]["at_1pct"]
            delta = g["paired"] - g0["paired"]
            half = 1.96 * math.sqrt(g["se_paired"] ** 2 + g0["se_paired"] ** 2)
            s3[k] = {"paired": g["paired"], "delta": delta, "ci95": [delta - half, delta + half],
                     "excludes_0": "higher" if delta - half > 0 else "lower" if delta + half < 0 else None}
        R["S3"][f] = s3
    R["S2_adequate"] = all(R["S2"][f]["regret"] <= 0.02 for f in FILES if f in R["S2"])
    R["S3_K_dependent"] = any(v["excludes_0"] for f in FILES for v in R["S3"][f].values())
    worst = {}
    for k in GRID:
        if all(k in best_k[f] for f in FILES):
            worst[k] = min(best_k[f][k] / max(best_k[f].values()) for f in FILES)
    kb = max(worst, key=worst.get) if worst else None
    R["S4"] = {"worst_file_share": worst, "best_K": kb, "value": worst.get(kb), "adequate": bool(kb is not None and worst[kb] >= 0.97)}
    R["S5"] = json.load(open(f"{d}/ksurvey.json")) if os.path.exists(f"{d}/ksurvey.json") else "MISSING"
    json.dump(R, open(out, "w"), indent=1, default=str)
    print(f"{'arm':9} {'N':>7} {'N_E':>5} {'human':>7} {'lower':>7} {'paired':>7} {'se':>6} {'wall_h':>6} {'rss':>5}")
    for a, x in R["arms"].items():
        if x["status"] != "SUCCESS":
            print(f"{a:9} {x['status']}")
            continue
        g = x["at_1pct"]
        print(f"{a:9} {g['N']:7d} {g['N_E']:5d} {g['human']:7d} {100*g['lower']:6.2f}% {100*g['paired']:6.2f}% "
              f"{100*g['se_paired']:5.2f} {x['wall_s']/3600:6.2f} {x['maxrss_gb']:5.1f}")
    print(json.dumps({k: R[k] for k in ("S1", "S2", "S2_adequate", "S3", "S3_K_dependent", "S4", "S5")}, indent=1, default=str))


if __name__ == "__main__":
    main(*sys.argv[1:3])
