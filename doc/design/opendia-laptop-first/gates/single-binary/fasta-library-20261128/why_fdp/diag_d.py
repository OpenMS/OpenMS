#!/usr/bin/env python3
"""PLAN_D_DIAG: why do accepted null (FDRBench entrapment) target winners with no identified neighbour (category D of
PLAN_RESIDUAL_DIAG) still beat their decoys?

Input: per-pair dumps of diag_residual.py (category, winner pid, target pid, decoy_won, winner apex). For every pair in
category D (and, as a positive control, category A) the same label-blind flags are computed from the winning member:
  F1      sub-threshold parent: an FDRBench parent (any charge) has a scored target window, in the K = 0 reference
          FbF (full library) or in this arm, whose RT span contains the winner apex (any q; in D it is never accepted,
          or the pair would be A or B)
  F1_lib  F1 and the parent is in this arm's searched library;  F1_cut  F1 and the prefilter cut the parent
  F2      not F1; another human target (not entrapment, not the parent, not the pair's own sequence) scored in FbF
          (any q) with span containing the apex, |d precursor m/z| <= 25, |d 1/K0| <= 0.05, sharing >= 3 of the
          winner's 6 search fragments within 10 ppm (>= 2 and >= 4 reported as secondary)
  s_par   share of the target member's b2..b(L-1)/y1..y(L-1) fragment masses (0.01 Da) also in the parent's set
For each flag: T_F, D_F, rate among target winners and decoy winners (difference, 95 % Wald CI), and the share of the
D excess it carries, (T_F - D_F) / (T - D).
DRY=1 prints join rates, the F1 positive control on category A and pooled (T+D) flag rates only; it never splits by
target/decoy.
Usage: diag_d.py OUT.json ARM:pairs.json:precursors.tsv:library.search.parquet ...
"""
import bisect, json, math, os, re, sys
import numpy as np
import pyarrow as pa, pyarrow.compute as pc, pyarrow.csv as pcsv, pyarrow.parquet as pq

W = "/nfs/research/juan/singj/opendia/fasta-20261128"
REF, REFLIB = f"{W}/runs_fb/FbF/precursors.tsv", f"{W}/cache_fb/FbF/human_fdrbench.library.search.parquet"
MZ, IM, PPM, KS = 25.0, 0.05, 10e-6, (2, 3, 4)
DRY = os.environ.get("DRY", "0") == "1"
SPLIT = re.compile(r"[;,]")
COLS = ["precursor_id", "unmodified_sequence", "proteins", "rt_apex", "rt_start", "rt_end", "run_q_value", "decoy"]
MASS = {"G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276, "V": 99.06841, "T": 101.04768, "C": 160.03065,
        "L": 113.08406, "I": 113.08406, "N": 114.04293, "D": 115.02694, "Q": 128.05858, "K": 128.09496, "E": 129.04259,
        "M": 131.04049, "H": 137.05891, "F": 147.06841, "R": 156.10111, "Y": 163.06333, "W": 186.07931}

prot, acc = {}, None
for line in open(f"{W}/fasta/human_fdrbench.fasta"):
    if line.startswith(">"):
        parts = line[1:].split()[0].split("|")
        acc = parts[1] if len(parts) >= 3 and parts[0] in ("sp", "tr") else parts[0]
        prot[acc] = []
    else:
        prot[acc].append(line.strip())
prot = {k: "".join(v) for k, v in prot.items()}


def parents(pep, proteins):
    res = set()
    for p in proteins:
        if not p.endswith("_p_target"): continue
        es, hs = prot.get(p), prot.get(p[:-len("_p_target")])
        if not es or not hs or len(es) != len(hs): continue
        i = es.find(pep)
        while i >= 0:
            res.add(hs[i:i + len(pep)]); i = es.find(pep, i + 1)
    return res


def ionset(s):
    if set(s) - set(MASS): return None
    b, out = 0.0, set()
    for i, a in enumerate(s[:-1]):
        b += MASS[a]
        if i >= 1: out.add(("b", round(b + 1.00728, 2)))
    y = 18.01056
    for a in reversed(s[1:]):
        y += MASS[a]; out.add(("y", round(y + 1.00728, 2)))
    return out


def s_par(t, ps):
    ft = ionset(t)
    if not ft: return None
    v = [len(ft & fp) / len(ft) for fp in (ionset(p) for p in ps) if fp]
    return max(v) if v else None


def nshared(cf, nf):
    """cf: (6,) winner fragments; nf: (n, 6) neighbour fragments (NaN padded) -> (n,) count of cf matched."""
    d = np.abs(nf[:, None, :] - cf[None, :, None])
    return (np.nanmin(np.where(np.isnan(d), np.inf, d), axis=2) <= PPM * cf[None, :]).sum(1)


def load(path):
    t = pcsv.read_csv(path, parse_options=pcsv.ParseOptions(delimiter="\t"),
                      convert_options=pcsv.ConvertOptions(include_columns=COLS, strings_can_be_null=False,
                                                          column_types={"precursor_id": pa.int64(), "decoy": pa.string(),
                                                                        "proteins": pa.string()}))
    t = t.filter(pc.equal(t.column("decoy"), "false"))
    lst = pc.split_pattern_regex(t.column("proteins"), "[;,]")
    flat = pc.list_flatten(lst); par = pc.list_parent_indices(lst).to_numpy()
    ent = pc.ends_with(flat, "_p_target").to_numpy(zero_copy_only=False)
    nonempty = pc.greater(pc.utf8_length(flat), 0).to_numpy(zero_copy_only=False)
    n = t.num_rows
    human = np.bincount(par, weights=(~ent) & nonempty, minlength=n) > 0
    x = {c: t.column(c).to_numpy(zero_copy_only=False) for c in COLS if c != "decoy"}
    x["human"] = human
    return x


def spans_by_seq(x, mask=None):
    out = {}
    idx = np.arange(len(x["precursor_id"])) if mask is None else np.where(mask)[0]
    for i in idx:
        out.setdefault(x["unmodified_sequence"][i], []).append((x["rt_start"][i], x["rt_end"][i], x["run_q_value"][i]))
    return out


def frag_table(lib, ids=None):
    """precursor_id -> (mz, im, sorted 6 fragments); ids None = all targets."""
    f = pq.ParquetFile(lib); P, MZs, IMs, FM, RK = [], [], [], [], []
    want = None if ids is None else pa.array([str(i) for i in ids])
    for g in range(f.num_row_groups):
        t = f.read_row_group(g, columns=["precursor_id", "decoy", "precursor_mz", "precursor_im", "product_mz", "fragment_rank"])
        m = pc.less_equal(t.column("fragment_rank"), 6)
        m = pc.and_(m, pc.invert(t.column("decoy"))) if want is None else pc.and_(m, pc.is_in(t.column("precursor_id"), value_set=want))
        t = t.filter(m)
        P.append(pc.cast(t.column("precursor_id"), pa.int64()).to_numpy()); MZs.append(t.column("precursor_mz").to_numpy())
        IMs.append(t.column("precursor_im").to_numpy()); FM.append(t.column("product_mz").to_numpy())
    P, MZs, IMs, FM = (np.concatenate(v) for v in (P, MZs, IMs, FM))
    o = np.lexsort((FM, P)); P, MZs, IMs, FM = P[o], MZs[o], IMs[o], FM[o]
    uid, start = np.unique(P, return_index=True)
    frag = np.full((len(uid), 6), np.nan)
    pos = np.arange(len(P)) - np.repeat(start, np.diff(np.append(start, len(P))))
    frag[np.searchsorted(uid, P), np.minimum(pos, 5)] = FM
    return uid, MZs[start], IMs[start], frag


print("loading FbF", flush=True)
REFX = load(REF)
REFSP = spans_by_seq(REFX)
print("loading FbF fragments", flush=True)
uid, umz, uim, ufr = frag_table(REFLIB)
# human target neighbours with fragments and an FbF window, sorted by precursor m/z
row = {int(p): i for i, p in enumerate(REFX["precursor_id"]) if REFX["human"][i]}
hi = np.array([k for k, p in enumerate(uid) if int(p) in row]); hr = np.array([row[int(uid[k])] for k in hi])
o = np.argsort(umz[hi]); hi, hr = hi[o], hr[o]
H = {"mz": umz[hi], "im": uim[hi], "frag": ufr[hi], "start": REFX["rt_start"][hr], "end": REFX["rt_end"][hr],
     "seq": REFX["unmodified_sequence"][hr]}
print("human neighbours", len(hi), flush=True)
del uid, umz, uim, ufr, row
R = {"params": {"MZ": MZ, "IM": IM, "PPM": PPM, "F2_k": 3, "dry": DRY}}


def run(arm, dump, path, lib):
    pairs = json.load(open(dump))[arm]["pairs"]
    x = load(path)
    rowof = {int(p): i for i, p in enumerate(x["precursor_id"])}
    armsp = spans_by_seq(x)
    sel = [e for e in pairs if e["cat"] in ("D", "A")]
    wid, wmz, wim, wfr = frag_table(lib, {e["pid"] for e in sel})
    wpos = {int(p): k for k, p in enumerate(wid)}
    res = {"pairs_D": sum(e["cat"] == "D" for e in pairs), "pairs_A": sum(e["cat"] == "A" for e in pairs),
           "target_row": 0, "parent_mapped": 0, "winner_fragments": 0}
    out = []
    for e in sel:
        t = rowof.get(e["target_pid"])
        if t is None: continue
        res["target_row"] += e["cat"] == "D"
        tseq = x["unmodified_sequence"][t]
        par = parents(tseq, [q for q in SPLIT.split(x["proteins"][t]) if q])
        res["parent_mapped"] += bool(par) and e["cat"] == "D"
        apex = e["apex"]
        co_ref = [s for p in par for s in REFSP.get(p, []) if s[0] <= apex <= s[1]]
        co_arm = [s for p in par for s in armsp.get(p, []) if s[0] <= apex <= s[1]]
        in_lib = any(p in armsp for p in par)
        f1 = bool(co_ref or co_arm)
        rec = {"cat": e["cat"], "decoy_won": e["decoy_won"], "F1": f1, "F1_lib": f1 and in_lib, "F1_cut": f1 and not in_lib,
               "parent_in_lib": in_lib, "s_par": s_par(tseq, par),
               "parent_best_q": min([s[2] for s in co_ref + co_arm], default=None)}
        k = wpos.get(e["pid"])
        if k is not None:
            res["winner_fragments"] += e["cat"] == "D"
            cf = np.sort(wfr[k][~np.isnan(wfr[k])])
            lo, up = np.searchsorted(H["mz"], wmz[k] - MZ), np.searchsorted(H["mz"], wmz[k] + MZ, "right")
            m = (H["start"][lo:up] <= apex) & (apex <= H["end"][lo:up]) & (np.abs(H["im"][lo:up] - wim[k]) <= IM)
            cand = np.where(m)[0] + lo
            cand = np.array([c for c in cand if H["seq"][c] not in par and H["seq"][c] != tseq], dtype=int)
            best = int(nshared(cf, H["frag"][cand]).max()) if len(cand) and len(cf) else 0
            rec["nb_best_shared"] = best
            for kk in KS: rec[f"F2_{kk}"] = (not f1) and best >= kk
        out.append(rec)
    res["A_F1_positive_control"] = (sum(r["F1"] for r in out if r["cat"] == "A") / max(1, sum(r["cat"] == "A" for r in out)))
    res["records"] = out
    return res


FLAGS = ["F1", "F1_lib", "F1_cut", "F2_3", "F2_2", "F2_4", "F1|F2_3"]


def flag(r, f):
    return (r["F1"] or r.get("F2_3", False)) if f == "F1|F2_3" else r.get(f, False)


def summarise(recs):
    d = [r for r in recs if r["cat"] == "D"]
    T = sum(not r["decoy_won"] for r in d); D = len(d) - T
    s = {"T": T, "D": D, "excess": T - D}
    for f in FLAGS:
        tf = sum(flag(r, f) and not r["decoy_won"] for r in d); df = sum(flag(r, f) and r["decoy_won"] for r in d)
        pt, pd = (tf / T if T else float("nan")), (df / D if D else float("nan"))
        h = 1.96 * math.sqrt(pt * (1 - pt) / T + pd * (1 - pd) / D) if T and D else float("nan")
        s[f] = {"T_F": tf, "D_F": df, "rate_T": pt, "rate_D": pd, "diff": [pt - pd, pt - pd - h, pt - pd + h],
                "carried": (tf - df) / (T - D) if T != D else None, "saturated": pd >= 0.8}
    for side, won in (("T", False), ("D", True)):
        v = [r["s_par"] for r in d if r["decoy_won"] == won and r["s_par"] is not None]
        s[f"s_par_{side}"] = [float(np.mean(v)) if v else None, float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else None, len(v)]
    return s


def dry(recs):
    d = [r for r in recs if r["cat"] == "D"]
    return {"n_D": len(d), **{f"pooled_rate_{f}": (sum(flag(r, f) for r in d) / len(d) if d else None) for f in FLAGS}}


out = sys.argv[1]
GROUPS = {"Cc V1 (CcV1, CcV1_s1)": ["CcV1", "CcV1_s1"], "Fb V1 (FbV1 s0/s1/s2/g1)": ["FbV1", "FbV1_s1", "FbV1_s2", "FbV1_g1"],
          "K = 0 (FbF)": ["FbF"]}
for spec in sys.argv[2:]:
    arm, dump, path, lib = spec.split(":")
    r = run(arm, dump, path, lib)
    if DRY:
        R[arm] = {k: v for k, v in r.items() if k != "records"} | dry(r["records"])
    else:
        R[arm] = {k: v for k, v in r.items() if k != "records"} | {"summary": summarise(r["records"]), "records": r["records"]}
    print(arm, json.dumps({k: v for k, v in R[arm].items() if k not in ("records", "summary")}), flush=True)
    json.dump(R, open(out, "w"), indent=1, default=str)
if not DRY:
    R["pooled"] = {}
    for g, arms in GROUPS.items():
        recs = [rr for a in arms if a in R for rr in R[a]["records"]]
        if recs: R["pooled"][g] = summarise(recs)
    json.dump(R, open(out, "w"), indent=1, default=str)
    for g, s in list(R["pooled"].items()) + [(a, R[a]["summary"]) for a in R if a not in ("params", "pooled")]:
        print(f"{g}: D T {s['T']} D {s['D']} excess {s['excess']}; s_par T {s['s_par_T']} D {s['s_par_D']}")
        for f in FLAGS:
            v = s[f]
            print(f"   {f:8s} T_F {v['T_F']:3d} D_F {v['D_F']:3d} rate_T {v['rate_T']:.3f} rate_D {v['rate_D']:.3f} "
                  f"diff {v['diff'][0]:+.3f} ({v['diff'][1]:+.3f}, {v['diff'][2]:+.3f}) carried {v['carried']}"
                  f"{' SATURATED' if v['saturated'] else ''}")
