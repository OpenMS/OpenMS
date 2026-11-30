#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=300G
#SBATCH -t 12:00:00
# Diagnostic (outside PLAN_PRIDE_BENCH): one OpenDIA run, chosen DB, optional extra flags.
# Usage: sbatch diag.sbatch NAME DB RUN [extra OpenDIA args...]
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; C=/nfs/research/juan/singj/opendia
NAME=$1; DB=$2; RUN=$3; shift 3
O=$W/diag/$NAME; test ! -e $O || { echo "exists $O"; exit 1; }; mkdir -p $O
SC=${TMPDIR:-/tmp}/pbd-$SLURM_JOB_ID; mkdir -p $SC
/usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp --bind $C --bind $SC:/tmp \
  $W/sif/opendia-bench-20261130.sif OpenDIA -in $RUN -fasta $W/fasta/${DB}_fdrbench.fasta "$@" \
  -fasta_library:library_cache $O/cache -out_dir $O -threads 16 -extraction:spectrum_cache_dir /tmp > $O.log 2>&1
rc=$?; rm -rf $SC; echo "$NAME exit=$rc"; grep -E 'Calibration|Error|Scoring: pass=rt' $O.log | cut -c1-300
