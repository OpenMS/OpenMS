#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=96G
#SBATCH -t 6:00:00
# PLAN_D_DIAG. Usage: sbatch --export=ALL,DRY=0|1 -J dd-<tag> -o why_fdp/dd-%x.%j.out diag_d.sbatch OUT.json
set -euo pipefail
W=/nfs/research/juan/singj/opendia/fasta-20261128; cd $W
PY="$HOME/.local/bin/uv run -q --with pyarrow --with numpy python"
if [ ! -s why_fdp/rd_ccs1.json ]; then
  DRY=0 $PY why_fdp/diag_residual.py why_fdp/rd_ccs1.json \
    CcV1_s1:runs_cc/CcV1_s1/precursors.tsv:cache_cc/CcV1_s1/human_fdrbench.library.search.parquet:-:-
fi
L() { echo "$1/human_fdrbench.library.search.parquet"; }
DRY=${DRY:-0} $PY why_fdp/diag_d.py $1 \
  CcV1:why_fdp/k4_cc.json:runs_cc/CcV1/precursors.tsv:$(L cache_cc/CcV1) \
  CcV1_s1:why_fdp/rd_ccs1.json:runs_cc/CcV1_s1/precursors.tsv:$(L cache_cc/CcV1_s1) \
  FbV1:why_fdp/rd_main3.json:runs_fb/FbV1/precursors.tsv:$(L cache_fb/FbV1) \
  FbV1_s1:why_fdp/rd_main3.json:runs_pf/FbV1_s1/precursors.tsv:$(L cache_pf/FbV1_s1) \
  FbV1_s2:why_fdp/rd_main3.json:runs_pf/FbV1_s2/precursors.tsv:$(L cache_pf/FbV1_s2) \
  FbV1_g1:why_fdp/rd_main3.json:runs_pf/FbV1_g1/precursors.tsv:$(L cache_pf/FbV1_g1) \
  FbF:why_fdp/rd_main3.json:runs_fb/FbF/precursors.tsv:$(L cache_fb/FbF)
