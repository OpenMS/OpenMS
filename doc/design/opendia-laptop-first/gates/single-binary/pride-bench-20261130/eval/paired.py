#!/usr/bin/env python3
"""PLAN_GENERALIZE evaluator: precursor-level entrapment FDP by the lower-bound, combined and paired (Wen et al. 2025,
eq. 4) estimators from one OpenDIA run, label-blind with respect to OpenDIA (entrapment labels only grade outputs).

Pair maps (target peptide -> its entrapment peptide), built from the searched FASTA only:
  protein  FDRBench protein-level DB (`<acc>` and `<acc>_p_target` records). Target and entrapment proteins are cut after
           every K/R (FDRBench's "Trypsin (no P rule)"); piece i of the target maps to piece i of the entrapment. Runs of
           1..3 consecutive pieces map to the same runs, so missed-cleavage peptides are paired too. Only 7-35 residue
           peptides are mapped (FDRBench's shuffling range).
  adjacent peptide FASTA in which record 2k is a target and 2k+1 its entrapment (ProteoBench Astral entrapment).
A map is rejected (exit 1) unless every pair has equal composition and C-terminus. Pairs whose target or entrapment
sequence occurs in another pair are dropped (counted in ambiguous_dropped); an accepted entrapment without a map entry
counts in N_{E>=s>T}, the conservative choice.

Precursor key: (unmodified peptide, charge, number of modifications). The paired target score of an entrapment
precursor is the best discriminant score of its paired target's precursors with the same key, or absent (-inf) when the
paired target is not in the table (not searched or not found). Accepted = target precursor winners at run q <= alpha.

  FDP_lower    = N_E / (N_T + N_E)
  FDP_combined = N_E (1 + 1/r) / (N_T + N_E)
  FDP_paired   = (N_E + N_{E>=s>T} + 2 N_{E>T>=s}) / (N_T + N_E)
with N_{E>=s>T} accepted entrapments whose paired target is not accepted and N_{E>T>=s} accepted entrapments whose
paired target is accepted with a lower score. Ties count as T >= E (not counted).

Usage: paired.py MAPKIND FASTA TABLE OUT.json [r]
  TABLE: OpenDIA precursors.tsv or precursors.slim.tsv.gz (columns proteins, discriminant_score, run_q_value, decoy,
         sequence, unmodified_sequence, charge)
"""
import csv, gzip, json, math, re, sys

ALPHAS = [0.001, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05]
SPLIT = re.compile(r"[;,]")
LABEL = "_p_target"
NONSTD = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]")
MIN_LEN, MAX_LEN = 7, 35  # FDRBench's build range (it shuffles 7-35 residue pieces; shorter ones are not unique)


def read_fasta(path):
    head, seq = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if head is not None:
                    yield head, "".join(seq)
                head, seq = line[1:], []
            else:
                seq.append(line)
    if head is not None:
        yield head, "".join(seq)


def pieces(protein):
    return [p for p in re.findall(r".*?[KR]|.+?$", protein) if p]


def check(target, entrap):
    if sorted(target) != sorted(entrap) or target[-1] != entrap[-1]:
        sys.exit(f"pair map rejected: {target} -> {entrap}")


def pair_map(kind, fasta, stats=None):
    cand = []
    nonstd = 0
    if kind == "protein":
        t, e = {}, {}
        for head, seq in read_fasta(fasta):
            acc = head.split("|")[1] if "|" in head else head.split()[0]
            (e if acc.endswith(LABEL) else t)[acc.removesuffix(LABEL)] = seq
        if set(t) != set(e):
            sys.exit("pair map rejected: target and entrapment accessions differ")
        for acc in t:
            a, b = pieces(t[acc].replace("I", "L")), pieces(e[acc])
            if len(a) != len(b):
                sys.exit(f"pair map rejected: piece counts differ for {acc}")
            for i in range(len(a)):
                for k in range(1, 4):
                    if i + k > len(a):
                        break
                    x, y = "".join(a[i:i + k]), "".join(b[i:i + k])
                    if not MIN_LEN <= len(x) <= MAX_LEN:
                        continue
                    if NONSTD.search(x) and (sorted(x) != sorted(y) or x[-1] != y[-1]):
                        # FDRBench rewrites X (and other ambiguous letters) in the entrapment, so composition cannot
                        # match. Neither tool searches such peptides. The pair is dropped (counted), its entrapment
                        # counts as unpaired.
                        nonstd += 1
                        continue
                    check(x, y)
                    cand.append((x, y))
    elif kind == "adjacent":
        recs = list(read_fasta(fasta))
        for k in range(0, len(recs), 2):
            (ht, x), (he, y) = recs[k], recs[k + 1]
            if LABEL in ht or LABEL not in he:
                sys.exit(f"pair map rejected: record {k} is not a target followed by its entrapment")
            check(x, y)
            cand.append((x, y))
    else:
        sys.exit("MAPKIND must be protein or adjacent")
    # Ambiguous pairs (a concatenated missed-cleavage peptide that also arises elsewhere with another image or
    # preimage) are dropped; their entrapments count as unpaired, which only raises the paired estimate.
    img, pre = {}, {}
    for x, y in set(cand):
        img.setdefault(x, set()).add(y)
        pre.setdefault(y, set()).add(x)
    m = {x: next(iter(ys)) for x, ys in img.items() if len(ys) == 1 and len(pre[next(iter(ys))]) == 1}
    if stats is not None:
        stats["candidate_pairs"] = len(set(cand))
        stats["nonstandard_dropped"] = nonstd
        stats["ambiguous_dropped"] = len(set(cand)) - len(m)
    if kind == "adjacent" and len(m) != len(cand):
        sys.exit("pair map rejected: the adjacent peptide FASTA is not one-to-one")
    return m


def is_entrap(proteins):
    ps = [p for p in SPLIT.split(proteins) if p]
    return bool(ps) and all(p.endswith(LABEL) for p in ps)


def nmods(sequence):
    return sequence.count("(")


def evaluate(kind, fasta, table, r=None):
    stats = {}
    m = pair_map(kind, fasta, stats)
    inv = {y: x for x, y in m.items()}
    f = gzip.open(table, "rt") if table.endswith(".gz") else open(table)
    rows = []
    for row in csv.DictReader(f, delimiter="\t"):
        if row["decoy"] != "false":
            continue
        score = float(row["discriminant_score"])
        if not math.isfinite(score) or score < -1e29:
            continue
        rows.append((row["unmodified_sequence"].replace("I", "L"), int(row["charge"]), nmods(row["sequence"]),
                     score, float(row["run_q_value"]), is_entrap(row["proteins"])))
    best = {}  # target key -> (score, q)
    for pep, z, k, s, q, e in rows:
        if not e:
            key = (pep, z, k)
            if key not in best or s > best[key][0]:
                best[key] = (s, q)
    out = {"table": table, "map": kind, "map_pairs": len(m), **stats, "rows": len(rows), "grid": []}
    unpaired = 0
    for alpha in ALPHAS:
        acc = [x for x in rows if x[4] <= alpha]
        n_e = sum(x[5] for x in acc)
        n_t = len(acc) - n_e
        one = two = absent = 0
        for pep, z, k, s, q, e in acc:
            if not e:
                continue
            t = inv.get(pep)
            if t is None:
                unpaired += alpha == 0.01
                one += 1
                continue
            hit = best.get((t, z, k))
            if hit is None:
                absent += 1
                one += 1
            elif hit[1] > alpha:
                one += 1
            elif s > hit[0]:
                two += 1
        n = n_t + n_e
        g = {"alpha": alpha, "N": n, "N_T": n_t, "N_E": n_e, "E_ge_s_gt_T": one, "E_gt_T_ge_s": two,
             "E_paired_target_absent": absent,
             "lower": n_e / n if n else None, "paired": (n_e + one + 2 * two) / n if n else None}
        if r:
            g["combined"] = n_e * (1 + 1 / r) / n if n else None
        out["grid"].append(g)
    out["entrapments_without_map_at_1pct"] = unpaired
    return out


if __name__ == "__main__":
    kind, fasta, table, dest = sys.argv[1:5]
    r = float(sys.argv[5]) if len(sys.argv) > 5 else None
    res = evaluate(kind, fasta, table, r)
    json.dump(res, open(dest, "w"), indent=1)
    g = next(x for x in res["grid"] if x["alpha"] == 0.01)
    print(json.dumps(g))
