#!/usr/bin/env python3
"""Merge eval_bench.py results of single-run OpenDIA jobs (diag/single_<DS>_<run>) into one arm per dataset,
<DS>_od_single: the runs are joined, wall and CPU times are summed (the runs ran as separate jobs), peak RSS is the
maximum. Arms of runs that failed have no entry; the merged arm lists them under "failed_runs".
Usage: merge_single.py EVAL_SINGLE.json FAILED.txt OUT.json   (FAILED.txt: one 'single_<DS>_<run>' per line)"""
import json, sys

single, failed_path, out = sys.argv[1:4]
failed = [l.strip() for l in open(failed_path) if l.strip()]
merged = {}
for r in json.load(open(single)):
    ds = r["arm"].split("_")[1]
    m = merged.setdefault(ds, {"arm": f"{ds}_od_single", "tool": "opendia", "fasta": r["fasta"], "pair_map": r["pair_map"],
                               "time": {"wall_s": 0.0, "user_s": 0.0, "sys_s": 0.0, "peak_rss_gb": 0.0, "exit": 0},
                               "runs": {}, "jobs": [], "failed_runs": []})
    m["runs"].update(r["runs"])
    m["jobs"].append(r["arm"])
    for k in ("wall_s", "user_s", "sys_s"):
        m["time"][k] += r["time"].get(k, 0.0)
    m["time"]["peak_rss_gb"] = max(m["time"]["peak_rss_gb"], r["time"].get("peak_rss_gb", 0.0))
for f in failed:
    ds = f.split("_")[1]
    merged.setdefault(ds, {"arm": f"{ds}_od_single", "tool": "opendia", "runs": {}, "jobs": [], "failed_runs": [],
                           "time": {}})["failed_runs"].append(f)
json.dump(list(merged.values()), open(out, "w"), indent=1)
for m in merged.values():
    print(m["arm"], len(m["runs"]), "runs, failed:", m["failed_runs"], m["time"])
