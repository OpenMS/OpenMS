#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=96G
#SBATCH -t 6:00:00
# PLAN_SIBLING_COMPETITION S4 (frozen diag_residual.py + diag_d.py on SbV1) and G2 (g2_cc.py-style on sb_nclaim).
set -euo pipefail
W=/nfs/research/juan/singj/opendia/fasta-20261128; cd $W
PY="$HOME/.local/bin/uv run -q --with pyarrow --with numpy python"
L=cache_sb/SbV1/human_fdrbench.library.search.parquet
DRY=0 $PY why_fdp/diag_residual.py why_fdp/rd_sb.json SbV1:runs_sb/SbV1/precursors.tsv:$L:-:-
DRY=0 $PY why_fdp/diag_d.py why_fdp/dd_sb.json SbV1:why_fdp/rd_sb.json:runs_sb/SbV1/precursors.tsv:$L
$PY - <<'PY'
import json, pyarrow.compute as pc, pyarrow.csv as pcsv, glob
f = glob.glob("runs_sb/SbV1/*.features.tsv")[0]
rd = pcsv.open_csv(f, parse_options=pcsv.ParseOptions(delimiter="\t"), read_options=pcsv.ReadOptions(block_size=1 << 26),
                   convert_options=pcsv.ConvertOptions(include_columns=["i_nclaim", "cc_nclaim", "sb_nclaim"]))
n = i = c = s = 0
for b in rd:
    n += b.num_rows
    i += pc.sum(pc.greater(b.column("i_nclaim"), 0)).as_py() or 0
    c += pc.sum(pc.greater(b.column("cc_nclaim"), 0)).as_py() or 0
    s += pc.sum(pc.greater(b.column("sb_nclaim"), 0)).as_py() or 0
r = {"windows": n, "share_i": i / n, "share_cc": c / n, "share_sb": s / n}
r["ratio_sb_i"] = r["share_sb"] / r["share_i"]
r["G2_pass"] = r["ratio_sb_i"] <= 0.5 and r["share_sb"] >= 0.001
print("G2", json.dumps(r))
PY
