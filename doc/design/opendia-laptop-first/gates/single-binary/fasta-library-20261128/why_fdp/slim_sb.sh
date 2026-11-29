#!/bin/bash
# Run on codon: slim tables of finished FDRBench arms (eval_fb.py columns plus sequence/charge for FDRBench's own FDP).
set -euo pipefail
cd /nfs/research/juan/singj/opendia/fasta-20261128
out=${TMPDIR:-/tmp}/fastasb_slim_$$; mkdir -p $out/runs_sb
for a in "$@"; do
  test -s runs_sb/$a.time || { echo "skip unfinished $a" >&2; continue; }
  f=runs_sb/$a/precursors.tsv
  sha256sum $f >> $out/full.sha256
  mkdir -p $out/runs_sb/$a
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i} {print $c["precursor_id"]"\t"$c["proteins"]"\t"$c["discriminant_score"]"\t"$c["run_q_value"]"\t"$c["decoy"]"\t"$c["sequence"]"\t"$c["unmodified_sequence"]"\t"$c["charge"]"\t"$c["run"]}' $f | gzip -1 > $out/runs_sb/$a/precursors.slim.tsv.gz
  cp runs_sb/$a.log runs_sb/$a.time $out/runs_sb/
done
cp logs_sb/*.out $out/ 2>/dev/null || true
tar -C $out -cf - .
rm -rf $out
