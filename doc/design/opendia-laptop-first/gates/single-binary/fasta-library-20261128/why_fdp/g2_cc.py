#!/usr/bin/env python3
"""PLAN_CLAIM_COMPETITION gate G2: among all windows of an arm's features.tsv, share with cc_nclaim > 0 vs i_nclaim > 0.
Pass: share(cc_nclaim > 0) <= 0.5 x share(i_nclaim > 0). Label-blind (no target/decoy split). Usage: g2_cc.py features.tsv"""
import sys, json
import pyarrow as pa, pyarrow.compute as pc, pyarrow.csv as pcsv
rd = pcsv.open_csv(sys.argv[1], parse_options=pcsv.ParseOptions(delimiter="\t"), read_options=pcsv.ReadOptions(block_size=1 << 26),
                   convert_options=pcsv.ConvertOptions(include_columns=["i_nclaim", "cc_nclaim"]))
n = i = c = 0
for b in rd:
    n += b.num_rows
    i += pc.sum(pc.greater(b.column("i_nclaim"), 0)).as_py() or 0
    c += pc.sum(pc.greater(b.column("cc_nclaim"), 0)).as_py() or 0
r = {"windows": n, "share_i_nclaim_pos": i / n, "share_cc_nclaim_pos": c / n}
r["ratio"] = r["share_cc_nclaim_pos"] / r["share_i_nclaim_pos"]
r["pass"] = r["ratio"] <= 0.5
print(json.dumps(r, indent=1))
