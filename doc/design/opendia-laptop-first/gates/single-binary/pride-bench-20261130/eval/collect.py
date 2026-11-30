#!/usr/bin/env python3
"""Tables for RESULT_PRIDE_BENCH from eval_bench.py JSON. Usage: collect.py EVAL.json [conversion_times.json]"""
import json, statistics, sys

res = {}
for path in sys.argv[1].split(","):
    for r in json.load(open(path)):
        res[r["arm"]] = r
conv = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else {}
failed = {a: r.get("failed_runs", []) for a, r in res.items() if r.get("failed_runs")}
res = {a: r for a, r in res.items() if r["runs"]}
TOOL = {"od": "OpenDIA", "dn": "DIA-NN"}


def fmt_t(s):
    if s is None:
        return "-"
    s = int(round(s))
    return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}"


def pct(x):
    return "-" if x is None else f"{100 * x:.2f} %"


def pooled(r, key):
    n = sum(v[key]["N"] for v in r["runs"].values())
    e = sum(v[key]["N_E"] for v in r["runs"].values())
    return n, e


def paired_pooled(r, alpha=0.01):
    n = e = one = two = 0
    for v in r["runs"].values():
        g = next(x for x in v["precursor_paired"] if x["alpha"] == alpha)
        n += g["N"]; e += g["N_E"]; one += g["n1"]; two += g["n2"]
    return (e + one + 2 * two) / n if n else None, ((e + one + 4 * two) ** 0.5) / n if n else None


def med(r, key):
    return statistics.median(v[key]["N_T"] for v in r["runs"].values())


def row(arm):
    r = res[arm]
    ds, tool, fmt = arm.split("_", 2)
    nr = len(r["runs"])
    n, e = pooled(r, "precursor")
    pn, pe = pooled(r, "protein_group")
    p, se = paired_pooled(r)
    t = r["time"]
    return (f"| {ds} | {TOOL[tool]} | {fmt} | {nr} | {med(r, 'precursor_native'):,.0f} | {med(r, 'peptide'):,.0f} | "
            f"{med(r, 'protein'):,.0f} | {med(r, 'protein_group'):,.0f} | {pct(e / n if n else None)} | "
            f"{pct(2 * e / n if n else None)} | {pct(p)} ± {100 * se:.2f} | {pct(2 * pe / pn if pn else None)} | "
            f"{fmt_t(t.get('wall_s'))} | {fmt_t(t['wall_s'] / nr) if t.get('wall_s') else '-'} | "
            f"{t.get('peak_rss_gb', 0):.1f} |")


H = ("| DS | Tool | Format | Runs | Precursors | Peptides | Proteins | Protein groups | Prec. FDP lower | "
     "Prec. FDP combined | Prec. FDP paired ± SE | PG FDP combined | Wall (job) | Wall / run | Peak RSS GB |\n"
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
print("## Summary (IDs: median over runs of non-entrapment IDs at run q <= 0.01; FDP: pooled over runs)\n")
print(H)
for a in sorted(res, key=lambda a: (a.split("_")[0], a.split("_", 2)[2] != "native", a.split("_")[1] != "od", a)):
    print(row(a))

print("\n## Per run\n")
print("| DS | Run | Tool | Format | Precursors | Peptides | Proteins | Protein groups | Prec. FDP paired | "
      "Prec. global q | Species (non-entrapment precursors) |\n|---|---|---|---|---|---|---|---|---|---|---|")
for a in sorted(res):
    r = res[a]
    ds, tool, fmt = a.split("_", 2)
    for run, v in sorted(r["runs"].items()):
        g = next(x for x in v["precursor_paired"] if x["alpha"] == 0.01)
        sp = ", ".join(f"{k} {c:,}" for k, c in list(v["species_precursors"].items())[:4])
        print(f"| {ds} | {run} | {TOOL[tool]} | {fmt} | {v['precursor_native']['N_T']:,} | {v['peptide']['N_T']:,} | "
              f"{v['protein']['N_T']:,} | {v['protein_group']['N_T']:,} | {pct(g['paired'])} | "
              f"{v['precursor_global_q']:,} | {sp} |")

print("\n## OpenDIA / DIA-NN on the same run (native format, run q <= 0.01, non-entrapment IDs)\n")
print("| DS | Run | OpenDIA arm | Precursors OD / DN | Peptides OD / DN | Protein groups OD / DN | "
      "Paired FDP OD / DN |\n|---|---|---|---|---|---|---|")
for a in sorted(res):
    ds, tool, fmt = a.split("_", 2)
    if tool != "od" or fmt not in ("native", "single"):
        continue
    dn = res.get(f"{ds}_dn_native")
    if not dn:
        continue
    for run, v in sorted(res[a]["runs"].items()):
        w = dn["runs"].get(run)
        if not w:
            continue
        g = lambda x: next(y for y in x["precursor_paired"] if y["alpha"] == 0.01)["paired"]
        r3 = lambda k: f"{v[k]['N_T']:,} / {w[k]['N_T']:,} ({100 * v[k]['N_T'] / max(w[k]['N_T'], 1):.0f} %)"
        print(f"| {ds} | {run} | {fmt} | {r3('precursor_native')} | {r3('peptide')} | {r3('protein_group')} | "
              f"{pct(g(v))} / {pct(g(w))} |")

if failed:
    print("\n## OpenDIA runs that stopped in calibration\n")
    for a, f in sorted(failed.items()):
        print(f"- {a}: " + ", ".join(x.split("_", 2)[2] for x in f))

if conv:
    print("\n## Conversion\n\n| File | Wall | Peak RSS GB | Size in GB | mzML GB | mzML.gz GB |\n|---|---|---|---|---|---|")
    for k, v in sorted(conv.items()):
        print(f"| {k} | {fmt_t(v.get('wall_s'))} | {v.get('peak_rss_gb', 0):.1f} | {v.get('in_gb', 0):.2f} | "
              f"{v.get('mzml_gb', 0):.2f} | {v.get('mzmlgz_gb', 0):.2f} |")
