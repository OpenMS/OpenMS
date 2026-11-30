#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=64G
#SBATCH -t 4:00:00
# Run the frozen evaluator (eval/eval_bench.py) on every finished arm (GNU time exit status 0). Output: results/EVAL.*
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; mkdir -p $W/results
args=()
for d in $W/runs/D*_*_*; do
  [ -d $d ] || continue; grep -q 'Exit status: 0' $d.time 2>/dev/null || continue
  a=$(basename $d); ds=${a%%_*}
  [ -s $d/report.parquet ] || [ -s $d/precursors.tsv ] || continue
  case $ds in D1|D2|D3|D6) db=hye ;; D4|D8|D8a) db=human ;; D5) db=mouse ;; D7) db=he ;; esac
  args+=("$d" "$W/fasta/${db}_fdrbench.fasta")
done
cd $W/eval && $W/venv/bin/python eval_bench.py $W/results/EVAL.json "${args[@]}" > $W/results/EVAL.txt 2>&1
echo "eval exit=$?"
