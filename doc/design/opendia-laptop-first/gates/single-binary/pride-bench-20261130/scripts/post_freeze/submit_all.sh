#!/bin/bash
# Submit every PLAN_PRIDE_BENCH arm after the download job (FETCH) and the conversions. D8 native arms and the D8
# conversion were submitted first (no download needed). Usage: bash submit_all.sh FETCH_JOBID D8CONV_JOBID
set -euo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; cd $W; F=$1; C8=$2
sb() { sbatch --parsable -p standard "$@"; }
for ds in D1 D2 D3 D4 D5 D6 D7; do for t in od dn; do
  sb -d afterany:$F -J pb-${ds}_${t}_native -o $W/logs/%x.%j.out scripts/run_bench.sbatch ${ds}_${t}_native; done; done
c2=$(sb -d afterany:$F -J pb-conv-D2 -o $W/logs/%x.%j.out scripts/convert.sbatch D2)
c5=$(sb -d afterany:$F -J pb-conv-D5 -o $W/logs/%x.%j.out scripts/convert.sbatch D5)
for a in D2_od_mzml D2_dn_mzml D2_od_mzmlgz; do sb -d afterok:$c2 -J pb-$a -o $W/logs/%x.%j.out scripts/run_bench.sbatch $a; done
for a in D5_od_mzml D5_dn_mzml D5_od_mzmlgz; do sb -d afterok:$c5 -J pb-$a -o $W/logs/%x.%j.out scripts/run_bench.sbatch $a; done
for a in D8_od_mzml D8_od_mzmlgz; do sb -d afterok:$C8 -J pb-$a -o $W/logs/%x.%j.out scripts/run_bench.sbatch $a; done
