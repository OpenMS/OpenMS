#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 2:00:00
# PLAN_KSWEEP evaluator self-check (before any sweep run): the 8 reference arms from generalize/eval/collected, with
# D_k100 and D_k200 relabelled copies of D_s1 (so S1-S4 run on every branch), and ksurvey.py on the four s0 surveys.
set -euo pipefail
W=/nfs/research/juan/singj/opendia/fasta-20261128; G=$W/generalize; KS=$G/ksweep; E=$G/eval/collected/runs
S=$KS/selfcheck; test ! -e $S; mkdir -p $S/runs
cd $KS
cp ratios_generalize.json $S/
for f in D H N2 A1; do for a in ${f}_s0 ${f}_K0; do mkdir -p $S/runs/$a; ln -s $E/$a/precursors.slim.tsv.gz $S/runs/$a/; ln -s $E/$a.time $S/runs/$a.time; done; done
for k in 100 200; do mkdir -p $S/runs/D_k$k; ln -s $E/D_s1/precursors.slim.tsv.gz $S/runs/D_k$k/; ln -s $E/D_s1.time $S/runs/D_k$k.time; done
echo '{"library_D_k100": {"ratio": 0.80363}, "library_D_k200": {"ratio": 0.80363}}' > $S/ratios.json
python3 ksurvey.py D=$G/cache/D_s0/human_fdrbench.survey.tsv H=$G/cache/H_s0/human_fdrbench.survey.tsv \
  N2=$G/cache/N2_s0/human_fdrbench.survey.tsv \
  A1=$G/cache/A1_s0/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.survey.tsv > $S/ksurvey.json
GEN_FB=$W/fasta/human_fdrbench.fasta \
GEN_AF=/nfs/research/juan/singj/opendia/proteobench-astral-entrapment/transfer/full_fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta \
  $HOME/.local/bin/uv run -q --with numpy python eval_ksweep.py $S $S/out.json > $S/out.txt
cat $S/out.txt
