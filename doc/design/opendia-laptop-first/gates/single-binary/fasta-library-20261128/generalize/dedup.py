"""Collapse an OpenDIA precursor table to the best-scoring target row per (unmodified peptide, charge) (FDRBench's
precursor key), so FDRBench and paired.py can be compared on identical input."""
import csv, gzip, sys
src, dst = sys.argv[1:3]
f = gzip.open(src, "rt") if src.endswith(".gz") else open(src)
r = csv.DictReader(f, delimiter="\t"); best = {}
for row in r:
    if row["decoy"] != "false": continue
    k = (row["unmodified_sequence"].replace("I", "L"), row["charge"])
    if k not in best or float(row["discriminant_score"]) > float(best[k]["discriminant_score"]): best[k] = row
with gzip.open(dst, "wt") as g:
    w = csv.DictWriter(g, fieldnames=r.fieldnames, delimiter="\t"); w.writeheader(); w.writerows(best.values())
