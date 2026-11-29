#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=64G
#SBATCH -t 3:00:00
set -euo pipefail
cd /nfs/research/juan/singj/opendia/fasta-20261128
$HOME/.local/bin/uv run -q --with pyarrow --with numpy python why_fdp/dd_exposure.py \
  CcV1:runs_cc/CcV1/precursors.tsv CcV1_s1:runs_cc/CcV1_s1/precursors.tsv FbV1:runs_fb/FbV1/precursors.tsv FbF:runs_fb/FbF/precursors.tsv
