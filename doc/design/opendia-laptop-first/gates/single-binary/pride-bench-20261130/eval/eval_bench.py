#!/usr/bin/env python3
"""PLAN_PRIDE_BENCH evaluator: OpenDIA (precursors.tsv, protein_groups.tsv) and DIA-NN 2.2 (report.parquet) graded the
same way against the FDRBench protein-level entrapment FASTA that both tools searched. Entrapment labels are read here
only. Per run, at the tool's own run-level q <= 0.01 (DIA-NN Q.Value, OpenDIA run_q_value):

  precursors     target precursors (unmodified peptide I->L, charge, number of modifications); entrapment = every
                 protein ends with _p_target. FDP lower = N_E/N, combined = N_E(1+1/r)/N with r = 1 (FDRBench protein
                 level, one shuffled entrapment protein per target protein), paired = FDRBench eq. 4 with the
                 composition-checked pair map (paired.py). The paired estimator needs a score: OpenDIA
                 discriminant_score, DIA-NN rank by (Q.Value, PEP).
  peptides       distinct unmodified sequences (I->L) of accepted precursors; lower and combined FDP.
  proteins       distinct accessions with an accepted precursor that maps to that one protein only; lower/combined.
  protein groups OpenDIA protein_groups.tsv rows with run_q_value <= 0.01 (run-specific context, targets); DIA-NN
                 distinct Protein.Group with Q.Value <= 0.01 and PG.Q.Value <= 0.01 (its usual count). A group is an
                 entrapment when every member ends with _p_target; lower/combined.
  species        accepted non-entrapment precursors by organism (FASTA OS=), for the mixed-species and single-species
                 runs (a foreign-species ID in a single-species run is a second, independent false-ID signal).
Also: wall time, peak RSS and CPU time from GNU time (the whole job, all runs).

Usage: eval_bench.py OUT.json ARM_DIR FASTA [ARM_DIR FASTA ...]   (ARM_DIR = runs/<arm>, with <arm>.time next to it)
"""
import gzip, json, math, os, re, sys
from collections import defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paired  # noqa: E402

ALPHA = 0.01
GRID = [0.001, 0.005, 0.01, 0.02, 0.05]
R = 1.0
LABEL = paired.LABEL
SPLIT = re.compile(r"[;,]")


def is_e(prots):
    ps = [p for p in SPLIT.split(prots) if p]
    return bool(ps) and all(p.endswith(LABEL) for p in ps)


def organisms(fasta):
    org = {}
    for head, _ in paired.read_fasta(fasta):
        acc = head.split("|")[1] if "|" in head else head.split()[0]
        m = re.search(r" OS=(.+?) OX=", head)
        sp = m.group(1).split()[:2] if m else ["?"]
        org[acc] = " ".join(sp)
    return org


def gnu_time(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            v = line.rsplit(" ", 1)[1].split(":")
            out["wall_s"] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(v)))
        elif line.startswith("Maximum resident set size"):
            out["peak_rss_gb"] = int(line.rsplit(" ", 1)[1]) / 1024 ** 2
        elif line.startswith("User time"):
            out["user_s"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("System time"):
            out["sys_s"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("Exit status"):
            out["exit"] = int(line.rsplit(" ", 1)[1])
    return out


def nmods(seq):
    return seq.count("(")


def load_opendia(d):
    p = os.path.join(d, "precursors.tsv")
    f = gzip.open(p + ".gz", "rt") if not os.path.exists(p) else open(p)
    t = pd.read_csv(f, sep="\t", usecols=["run", "sequence", "unmodified_sequence", "charge", "proteins",
                                           "discriminant_score", "run_q_value", "global_q_value", "decoy"],
                    dtype={"decoy": str, "proteins": str})
    t = t[t.decoy == "false"].copy()
    t = t[t.discriminant_score.apply(lambda s: math.isfinite(s) and s > -1e29)]
    pre = pd.DataFrame({"run": t.run, "pep": t.unmodified_sequence.str.replace("I", "L"), "z": t.charge.astype(int),
                        "k": t.sequence.map(nmods), "score": t.discriminant_score, "q": t.run_q_value,
                        "gq": t.global_q_value, "prots": t.proteins.fillna(""), "ms": t.sequence})
    g = pd.read_csv(os.path.join(d, "protein_groups.tsv"), sep="\t", dtype={"decoy": str, "proteins": str})
    g = g[(g.decoy == "false") & (g.inference_context == "run-specific") & (g.run_q_value <= ALPHA)]
    groups = {r: list(x.proteins.fillna("")) for r, x in g.groupby("run")}
    return pre, groups


def load_diann(d):
    cols = ["Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Protein.Ids", "Protein.Group",
            "Q.Value", "PEP", "PG.Q.Value", "Global.Q.Value"]
    t = pd.read_parquet(os.path.join(d, "report.parquet"), columns=cols)
    t = t.sort_values(["Run", "Q.Value", "PEP"]).reset_index(drop=True)
    t["rank"] = t.groupby("Run").cumcount()
    pre = pd.DataFrame({"run": t.Run, "pep": t["Stripped.Sequence"].str.replace("I", "L"),
                        "z": t["Precursor.Charge"].astype(int), "k": t["Modified.Sequence"].map(nmods),
                        "score": -t["rank"].astype(float), "q": t["Q.Value"], "gq": t["Global.Q.Value"],
                        "prots": t["Protein.Ids"].fillna(""), "ms": t["Modified.Sequence"]})
    a = t[(t["Q.Value"] <= ALPHA) & (t["PG.Q.Value"] <= ALPHA)]
    groups = {r: sorted(set(x["Protein.Group"])) for r, x in a.groupby("Run")}
    return pre, groups


def paired_grid(m, inv, rows):
    """rows: one run's DataFrame with pep, z, k, score, q, e. Same rules as paired.evaluate."""
    best = {}
    for pep, z, k, s, q in rows[~rows.e][["pep", "z", "k", "score", "q"]].itertuples(index=False):
        key = (pep, z, k)
        if key not in best or s > best[key][0]:
            best[key] = (s, q)
    out = []
    for alpha in GRID:
        acc = rows[rows.q <= alpha]
        n_e = int(acc.e.sum())
        n = len(acc)
        one = two = 0
        for pep, z, k, s in acc[acc.e][["pep", "z", "k", "score"]].itertuples(index=False):
            t = inv.get(pep)
            hit = best.get((t, z, k)) if t is not None else None
            if hit is None or hit[1] > alpha:
                one += 1
            elif s > hit[0]:
                two += 1
        out.append({"alpha": alpha, "N": n, "N_E": n_e, "n1": one, "n2": two,
                    "lower": n_e / n if n else None, "combined": n_e * (1 + 1 / R) / n if n else None,
                    "paired": (n_e + one + 2 * two) / n if n else None,
                    "paired_se": math.sqrt(n_e + one + 4 * two) / n if n else None})
    return out


def level(items, ent):
    n = len(items)
    n_e = sum(1 for x in items if ent(x))
    return {"N": n, "N_E": n_e, "N_T": n - n_e, "lower": n_e / n if n else None,
            "combined": n_e * (1 + 1 / R) / n if n else None}


def evaluate(arm_dir, fasta, cache):
    if fasta not in cache:
        st = {}
        m = paired.pair_map("protein", fasta, st)
        cache[fasta] = (m, {y: x for x, y in m.items()}, organisms(fasta), st)
    m, inv, org, st = cache[fasta]
    tool = "diann" if os.path.exists(os.path.join(arm_dir, "report.parquet")) else "opendia"
    pre, groups = (load_diann if tool == "diann" else load_opendia)(arm_dir)
    pre = pre.copy()
    pre["e"] = pre.prots.map(is_e)
    native = pre[pre.q <= ALPHA].drop_duplicates(["run", "ms", "z"])
    # Collapse to one row per (run, key): a precursor may appear with several rows only if a tool reports duplicates.
    pre = pre.sort_values("score", ascending=False).drop_duplicates(["run", "pep", "z", "k"])
    res = {"arm": os.path.basename(arm_dir.rstrip("/")), "tool": tool, "fasta": os.path.basename(fasta),
           "pair_map": len(m), **{"map_" + k: v for k, v in st.items()},
           "time": gnu_time(arm_dir.rstrip("/") + ".time"), "runs": {}}
    for run, rows in pre.groupby("run"):
        acc = rows[rows.q <= ALPHA]
        tgt = acc[~acc.e]
        uniq = acc[~acc.prots.str.contains(";|,", regex=True)]
        sp = defaultdict(int)
        for p in tgt.prots:
            names = {org.get(a, "?") for a in SPLIT.split(p) if a}
            sp[" / ".join(sorted(names)) if len(names) > 1 else (names.pop() if names else "?")] += 1
        peps = acc.groupby("pep").e.all()
        res["runs"][run] = {
            "precursor": level(list(acc.itertuples(index=False)), lambda x: x.e),
            "precursor_paired": paired_grid(m, inv, rows),
            "precursor_native": level(list(native[native.run == run].itertuples(index=False)), lambda x: x.e),
            "precursor_global_q": int(((rows.gq <= ALPHA) & ~rows.e).sum()),
            "peptide": level(list(peps.items()), lambda x: x[1]),
            "protein": level(sorted(set(uniq.prots)), lambda x: x.endswith(LABEL)),
            "protein_group": level(groups.get(run, []), is_e),
            "species_precursors": dict(sorted(sp.items(), key=lambda kv: -kv[1])),
        }
    return res


if __name__ == "__main__":
    out, args = sys.argv[1], sys.argv[2:]
    cache, res = {}, []
    for i in range(0, len(args), 2):
        r = evaluate(args[i], args[i + 1], cache)
        res.append(r)
        for run, v in r["runs"].items():
            g = next(x for x in v["precursor_paired"] if x["alpha"] == ALPHA)
            print(f"{r['arm']:16s} {run[:60]:60s} prec {v['precursor']['N_T']:7d} pep {v['peptide']['N_T']:7d} "
                  f"prot {v['protein']['N_T']:6d} pg {v['protein_group']['N_T']:6d} | FDP prec lower "
                  f"{v['precursor']['lower']:.4f} comb {v['precursor']['combined']:.4f} paired {g['paired']:.4f} "
                  f"| pg comb {(v['protein_group']['combined'] or 0):.4f}")
        print(f"{r['arm']:16s} time {r['time']}")
    json.dump(res, open(out, "w"), indent=1)
