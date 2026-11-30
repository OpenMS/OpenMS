#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=64G
#SBATCH -t 4:00:00
# Grade the single-run OpenDIA jobs (diag/) with the frozen evaluator and merge them per dataset (merge_single.py).
# The first three single runs had diagnostic names; they are linked under the single_<DS>_<run> names here.
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; D=$W/diag; cd $D
ln -sfn D2A_hye single_D2_LFQ_Orbitrap_AIF_Condition_A_Sample_Alpha_01; ln -sf D2A_hye.time single_D2_LFQ_Orbitrap_AIF_Condition_A_Sample_Alpha_01.time
ln -sfn D2hum_hye single_D2_LFQ_Orbitrap_AIF_Human_01; ln -sf D2hum_hye.time single_D2_LFQ_Orbitrap_AIF_Human_01.time
ln -sfn D3r1_hye single_D3_20220909_EXPL8_Evo5_ZY_MixedSpecies_500ng_E45H50Y5_30SPD_DIA_1; ln -sf D3r1_hye.time single_D3_20220909_EXPL8_Evo5_ZY_MixedSpecies_500ng_E45H50Y5_30SPD_DIA_1.time
args=(); : > $W/results/FAILED_SINGLE.txt
for t in single_*.time; do
  n=${t%.time}
  if grep -q 'Exit status: 0' $t && [ -s $n/precursors.tsv ]; then args+=("$D/$n" "$W/fasta/hye_fdrbench.fasta"); else echo $n >> $W/results/FAILED_SINGLE.txt; fi
done
cd $W/eval && $W/venv/bin/python eval_bench.py $W/results/EVAL_SINGLE.json "${args[@]}" > $W/results/EVAL_SINGLE.txt 2>&1
$W/venv/bin/python merge_single.py $W/results/EVAL_SINGLE.json $W/results/FAILED_SINGLE.txt $W/results/EVAL_SINGLE_MERGED.json >> $W/results/EVAL_SINGLE.txt 2>&1
for f in $D/single_*.log; do echo "$(basename $f .log) $(grep -h -E '^Error' $f | cut -c1-300)"; done > $W/results/SINGLE_ERRORS.txt
echo done
