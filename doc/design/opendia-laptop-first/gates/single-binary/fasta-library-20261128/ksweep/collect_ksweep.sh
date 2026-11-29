#!/bin/bash
#SBATCH -c 4
#SBATCH --mem=96G
#SBATCH -t 4:00:00
# PLAN_KSWEEP collection and evaluation on codon (after all 20 sweep arms). Writes ksweep/collected/ (slim tables of the
# 20 sweep arms and the 8 PLAN_GENERALIZE reference arms, r_lib of the sweep libraries, ksurvey.json) and
# ksweep/eval_ksweep.{json,txt}. Reads generalize/runs and generalize/cache only.
set -euo pipefail
W=/nfs/research/juan/singj/opendia/fasta-20261128; G=$W/generalize; KS=$G/ksweep
cd $KS
UV=$HOME/.local/bin/uv
out=$KS/collected; test ! -e $out; mkdir -p $out/runs
cp ratios_generalize.json $out/
arms=()
for f in D H N2 A1; do for k in 100 200 400 1600 3200; do arms+=("$KS/runs:${f}_k$k"); done; arms+=("$G/runs:${f}_s0" "$G/runs:${f}_K0"); done
for x in "${arms[@]}"; do
  dir=${x%%:*}; a=${x##*:}
  test -s $dir/$a.time || { echo "skip unfinished $a" >&2; continue; }
  t=$dir/$a/precursors.tsv
  test -s $t || { echo "no table $a" >&2; cp $dir/$a.log $dir/$a.time $out/runs/; continue; }
  sha256sum $t >> $out/full.sha256
  mkdir -p $out/runs/$a
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i} {print $c["precursor_id"]"\t"$c["proteins"]"\t"$c["discriminant_score"]"\t"$c["run_q_value"]"\t"$c["decoy"]"\t"$c["sequence"]"\t"$c["unmodified_sequence"]"\t"$c["charge"]"\t"$c["run"]}' $t | gzip -1 > $out/runs/$a/precursors.slim.tsv.gz
  cp $dir/$a.log $dir/$a.time $out/runs/
done
# r_lib of the sweep libraries: ratio.py is collect_gen_v2.sh's batch rule with the glob limited to final libraries.
(cd $G && $UV run -q --with pyarrow --with numpy python $KS/ratio.py check) > $out/ratio_check.txt
$UV run -q --with pyarrow --with numpy python ratio.py > $out/ratios.json
python3 ksurvey.py D=$G/cache/D_s0/human_fdrbench.survey.tsv H=$G/cache/H_s0/human_fdrbench.survey.tsv \
  N2=$G/cache/N2_s0/human_fdrbench.survey.tsv \
  A1=$G/cache/A1_s0/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.survey.tsv > $out/ksurvey.json
cp $G/logs/ks-*.out $out/ 2>/dev/null || true
GEN_FB=$W/fasta/human_fdrbench.fasta \
GEN_AF=/nfs/research/juan/singj/opendia/proteobench-astral-entrapment/transfer/full_fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta \
  $UV run -q --with numpy python eval_ksweep.py $out eval_ksweep.json > eval_ksweep.txt
cat eval_ksweep.txt
