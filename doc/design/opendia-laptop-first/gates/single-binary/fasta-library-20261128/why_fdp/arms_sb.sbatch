#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=240G
#SBATCH -t 24:00:00
# PLAN_SIBLING_COMPETITION arms on D, SIF sb (OpenMS b0afc93e58), cold caches. Usage:
#   sbatch -J fastasb-<ARM> -o logs_sb/%x.%j.out arms_sb.sbatch ARM
#   all arms: -claim_competition -sibling_competition (on top of RESULT_CLAIM_COMPETITION's flags)
#   SbV1    FDRBench, -survey_predicted                       <-> CcV1
#   SbV1_s1 as SbV1, seed 1                                   <-> CcV1_s1
#   SbP     FDRBench, V0 survey                               <-> CcP
#   SbPp    FDRBench, -survey_predicted -survey_pool          <-> CcPp
#   SbF     FDRBench, -prefilter_pairs 0                      <-> CcF
#   Se      custom entrapment, -prefilter_pairs 0             <-> Ce
#   SbPep   custom entrapment, -survey_predicted -survey_pool <-> CcPep
# SbV1 also writes -features_out (gate G2).
set -uo pipefail
C=/nfs/research/juan/singj/opendia; W=$C/fasta-20261128; V=$C/entlib-hela-20261118/data
DD=$V/20200505_Evosep_200SPD_SG06-16_MLHeLa_200ng_py8_S3-A1_1_2737.d
FB=$W/fasta/human_fdrbench.fasta; EN=$W/fasta/human_entrapment.fasta
SIF=$W/opendia-fasta-sb-20261129.sif
ARM=$1
SEED=0; FASTA=$FB; FO=""
case $ARM in
  SbV1)    X="-survey_predicted"; FO="-features_out" ;;
  SbV1_s1) X="-survey_predicted"; SEED=1 ;;
  SbP)     X="" ;;
  SbPp)    X="-survey_predicted -survey_pool" ;;
  SbF)     X="-prefilter_pairs 0" ;;
  Se)      X="-prefilter_pairs 0"; FASTA=$EN ;;
  SbPep)   X="-survey_predicted -survey_pool"; FASTA=$EN ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
O=$W/runs_sb/$ARM; CACHE=$W/cache_sb/$ARM
test ! -e $O || { echo "exists $O"; exit 1; }
test ! -e $CACHE || { echo "cache exists $CACHE"; exit 1; }
mkdir -p $O $CACHE
echo "node $(hostname) cpu $(lscpu | grep 'Model name' | sed 's/.*: *//') arm $ARM"
sha256sum $SIF $FASTA
SC=${TMPDIR:-/tmp}/fastasb-$SLURM_JOB_ID; mkdir -p $SC
/usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp --bind $C --bind $SC:/tmp \
  $SIF OpenDIA -in $DD -fasta $FASTA $X -claim_competition -sibling_competition -library_cache $CACHE -out_dir $O -threads 16 -seed $SEED $FO \
  -legacy_outputs -trace_tensor_gb 200 -spectrum_cache_dir /tmp > $O.log 2>&1
rc=$?
rm -rf $SC
echo "$ARM exit=$rc $(grep -E 'Elapsed' $O.time | awk '{print $NF}') maxrss_kb=$(grep 'Maximum resident' $O.time | awk '{print $NF}')"
grep -E 'FASTA|Combined|Calibration: passes|Claim competition|Sibling' $O.log | grep -v 'pairs predicted' | cut -c1-260
