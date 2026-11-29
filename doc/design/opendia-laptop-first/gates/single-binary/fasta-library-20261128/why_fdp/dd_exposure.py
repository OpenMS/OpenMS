#!/usr/bin/env python3
"""Post hoc (after PLAN_D_DIAG main, descriptive): F1 exposure baseline. Over ALL scored null (FDRBench entrapment)
pairs of an arm (both members scored), the share whose target member's apex / decoy member's apex lies in a parent
window span (FbF or this arm, any q) -- the same F1 rule as diag_d.py, without conditioning on acceptance.
Also by pair-score bins (top 1 %, top 0.1 % of null pairs by max score). Usage: dd_exposure.py ARM:precursors.tsv ...
"""
import re, sys
import numpy as np, pyarrow as pa, pyarrow.csv as pcsv
sys.argv, args = sys.argv[:1], sys.argv[1:]
W = "/nfs/research/juan/singj/opendia/fasta-20261128"
COLS = ["precursor_id", "unmodified_sequence", "proteins", "rt_apex", "rt_start", "rt_end", "discriminant_score", "decoy"]
SPLIT = re.compile(r"[;,]")
prot, acc = {}, None
for line in open(f"{W}/fasta/human_fdrbench.fasta"):
    if line.startswith(">"):
        parts = line[1:].split()[0].split("|"); acc = parts[1] if len(parts) >= 3 and parts[0] in ("sp", "tr") else parts[0]; prot[acc] = []
    else: prot[acc].append(line.strip())
prot = {k: "".join(v) for k, v in prot.items()}
def parents(pep, ps):
    res = set()
    for p in ps:
        if not p.endswith("_p_target"): continue
        es, hs = prot.get(p), prot.get(p[:-9])
        if not es or not hs or len(es) != len(hs): continue
        i = es.find(pep)
        while i >= 0: res.add(hs[i:i + len(pep)]); i = es.find(pep, i + 1)
    return res
def load(p):
    t = pcsv.read_csv(p, parse_options=pcsv.ParseOptions(delimiter="\t"), convert_options=pcsv.ConvertOptions(
        include_columns=COLS, strings_can_be_null=False, column_types={"precursor_id": pa.int64(), "decoy": pa.string(), "proteins": pa.string()}))
    return {c: t.column(c).to_numpy(zero_copy_only=False) for c in COLS}
def spans(x):
    out = {}
    for i in np.where(x["decoy"] == "false")[0]: out.setdefault(x["unmodified_sequence"][i], []).append((x["rt_start"][i], x["rt_end"][i]))
    return out
REF = spans(load(f"{W}/runs_fb/FbF/precursors.tsv"))
for spec in args:
    arm, path = spec.split(":")
    x = load(path); sp = spans(x) if arm != "FbF" else REF
    pid = x["precursor_id"]; dec = x["decoy"] == "true"
    row = {int(p): i for i, p in enumerate(pid)}
    recs = []
    for i in np.where(~dec)[0]:
        ps = [q for q in SPLIT.split(x["proteins"][i]) if q]
        if not ps or not all(q.endswith("_p_target") for q in ps): continue
        j = row.get(int(pid[i]) + 1)
        if j is None: continue
        par = parents(x["unmodified_sequence"][i], ps)
        S = [s for p in par for s in REF.get(p, []) + sp.get(p, [])]
        hit = lambda a: any(s[0] <= a <= s[1] for s in S)
        recs.append((max(x["discriminant_score"][i], x["discriminant_score"][j]), hit(x["rt_apex"][i]), hit(x["rt_apex"][j])))
    recs.sort(key=lambda r: -r[0]); n = len(recs)
    for name, k in (("all", n), ("top1%", n // 100), ("top0.1%", n // 1000)):
        r = recs[:k]; t = sum(z[1] for z in r) / k; d = sum(z[2] for z in r) / k
        print(f"{arm:8s} {name:8s} n={k:8d} target-apex-in-parent-span {t:.4f}  decoy-apex-in-parent-span {d:.4f}  diff {t - d:+.4f}", flush=True)
