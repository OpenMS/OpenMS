#!/bin/bash
# Run on codon (Slurm, after all arms): slim tables of PLAN_GENERALIZE arms, the target/entrapment ratios r0
# (candidates) and r_lib (final library), and the G1 comparison of D_s0 with CcPp. Writes a tar to stdout.
#SBATCH -c 4
#SBATCH --mem=96G
#SBATCH -t 2:00:00
set -euo pipefail
W=/nfs/research/juan/singj/opendia/fasta-20261128; G=$W/generalize
cd $G
out=${TMPDIR:-/tmp}/gen_slim_$$; mkdir -p $out/runs
for a in D_s0 D_s1 D_K0 H_s0 H_s1 H_K0 N2_s0 N2_K0 A1_s0 A2_s0 A3_s0 A1_K0; do
  test -s runs/$a.time || { echo "skip unfinished $a" >&2; continue; }
  f=runs/$a/precursors.tsv
  test -s $f || { echo "no table $a" >&2; cp runs/$a.log runs/$a.time $out/runs/; continue; }
  sha256sum $f >> $out/full.sha256
  mkdir -p $out/runs/$a
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i} {print $c["precursor_id"]"\t"$c["proteins"]"\t"$c["discriminant_score"]"\t"$c["run_q_value"]"\t"$c["decoy"]"\t"$c["sequence"]"\t"$c["unmodified_sequence"]"\t"$c["charge"]"\t"$c["run"]}' $f | gzip -1 > $out/runs/$a/precursors.slim.tsv.gz
  cp runs/$a.log runs/$a.time $out/runs/
done
# G1: D_s0 against the claim-competition arm CcPp (same configuration under the old flags).
{ sha256sum $W/runs_cc/CcPp/precursors.tsv runs/D_s0/precursors.tsv
  cmp $W/runs_cc/CcPp/precursors.tsv runs/D_s0/precursors.tsv && echo "G1 BYTE_IDENTICAL precursors.tsv" || echo "G1 DIFFERENT precursors.tsv"; } > $out/G1.txt 2>&1 || true
cat > $out/ratio.py <<'PY'
import json, glob, sys
import numpy as np, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
def library_ratio(path):
    # Row batches (the combined proteins column of the large candidate libraries overflows 32-bit string offsets);
    # same rule as before: a target precursor is an entrapment if all its proteins end with _p_target.
    e = n = 0
    last = None
    for b in pq.ParquetFile(path).iter_batches(columns=["precursor_index", "decoy", "proteins"], batch_size=1 << 20):
        idx = b.column(0).to_numpy()
        first = np.ones(len(idx), bool); first[1:] = idx[1:] != idx[:-1]
        if last is not None and len(idx) and idx[0] == last:
            first[0] = False
        if len(idx):
            last = idx[-1]
        keep = first & ~b.column(1).to_numpy(zero_copy_only=False)
        prot = b.column(2).filter(pa.array(keep))
        flat = pc.ends_with(pc.list_flatten(prot), "_p_target").to_numpy(zero_copy_only=False)
        parent = pc.list_parent_indices(prot).to_numpy(); k = len(prot)
        human_any = np.bincount(parent, weights=~flat, minlength=k) > 0
        has = np.bincount(parent, minlength=k) > 0
        e += int((has & ~human_any).sum()); n += k
    return {"entrapment_targets": e, "human_targets": n - e, "ratio": e / (n - e)}
R = {}
if len(sys.argv) > 1 and sys.argv[1] == "check":
    # Batch rule against the recorded whole-table ratios (FbV1 candidates 0.9994012382639613, library 0.9587164699877345).
    for f in ("../cache_fb/FbV1/human_fdrbench.candidates.parquet", "../cache_fb/FbV1/human_fdrbench.library.parquet"):
        print(f, library_ratio(f)["ratio"])
    sys.exit(0)
for f in sorted(glob.glob("cache/*/*.parquet")):
    a, name = f.split("/")[1], f.split("/")[2]
    for kind in ("candidates", "library"):
        if name.endswith(f".{kind}.parquet"):
            R[f"{kind}_{a}"] = library_ratio(f)
print(json.dumps(R, indent=1))
PY
$HOME/.local/bin/uv run -q --with pyarrow --with numpy python $out/ratio.py check > $out/ratio_check.txt
$HOME/.local/bin/uv run -q --with pyarrow --with numpy python $out/ratio.py > $out/ratios.json
rm $out/ratio.py
cp $G/logs/*.out $out/ 2>/dev/null || true
tar -C $out -cf - .
rm -rf $out
