#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=240G
#SBATCH -t 24:00:00
# PLAN_KSWEEP arms: the PLAN_GENERALIZE default command (SIF def, OpenMS dc5f87cf7a, seed 0) with -prefilter_pairs K.
# The candidates (survey) library and the survey statistics are copied from generalize/cache/<FILE>_s0 (same binary,
# same keys, so they are reused; the TSV read-back makes the selection identical to a cold run). Only the final library
# and the search are new. Usage: sbatch -J ks-<ARM> -o $G/logs/%x.%j.out ksweep.sbatch ARM, ARM = <FILE>_k<thousands>
#   FILE in D H N2 A1; thousands in 100 200 400 1600 3200
set -uo pipefail
C=/nfs/research/juan/singj/opendia; W=$C/fasta-20261128; G=$W/generalize; KS=$G/ksweep
V=$C/entlib-hela-20261118/data
FB=$W/fasta/human_fdrbench.fasta
AF=$C/proteobench-astral-entrapment/transfer/full_fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta
AR=$C/proteobench-astral-entrapment/transfer/raw
SIF=$W/opendia-fasta-def-20261129.sif
ARM=$1; F=${ARM%_k*}; KT=${ARM##*_k}
case $KT in 100|200|400|1600|3200) ;; *) echo "unknown K $KT"; exit 2 ;; esac
K=$((KT * 1000)); X=()
case $F in
  D) IN=$V/20200505_Evosep_200SPD_SG06-16_MLHeLa_200ng_py8_S3-A1_1_2737.d; FASTA=$FB; STEM=human_fdrbench ;;
  H) IN=$V/20201207_tims03_Evo03_PS_SA_HeLa_200ng_EvoSep_prot_high_speed_21min_8cm_S1-C8_1_22474.d; FASTA=$FB; STEM=human_fdrbench ;;
  N2) IN=$C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d; FASTA=$FB; STEM=human_fdrbench ;;
  A1) IN=$AR/LFQ_Astral_DIA_15min_50ng_Human_01.raw; FASTA=$AF; STEM=ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep
      X=(-enzyme "no cleavage" -missed_cleavages 0 -max_variable_mods 0 -min_mz 380 -max_mz 980 -instrument ThermoTOF -nce 25) ;;
  *) echo "unknown file $F"; exit 2 ;;
esac
O=$KS/runs/$ARM; CACHE=$KS/cache/$ARM; SRC=$G/cache/${F}_s0
test ! -e $O || { echo "exists $O"; exit 1; }
test ! -e $CACHE || { echo "cache exists $CACHE"; exit 1; }
mkdir -p $O $CACHE
# Copies, not links: a key mismatch would rewrite the file, and the generalize cache is read-only.
for s in candidates.parquet candidates.parquet.key survey.tsv survey.tsv.key; do cp $SRC/$STEM.$s $CACHE/; done
echo "node $(hostname) cpu $(lscpu | grep 'Model name' | sed 's/.*: *//') arm $ARM K=$K"
sha256sum $SIF $FASTA $CACHE/$STEM.survey.tsv
SC=${TMPDIR:-/tmp}/ks-$SLURM_JOB_ID; mkdir -p $SC
/usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp --bind $C --bind $SC:/tmp \
  $SIF OpenDIA -in $IN -fasta $FASTA "${X[@]}" -prefilter_pairs $K -library_cache $CACHE -out_dir $O -threads 16 -seed 0 \
  -legacy_outputs -trace_tensor_gb 200 -spectrum_cache_dir /tmp > $O.log 2>&1
rc=$?
rm -rf $SC
echo "$ARM exit=$rc $(grep -E 'Elapsed' $O.time | awk '{print $NF}') maxrss_kb=$(grep 'Maximum resident' $O.time | awk '{print $NF}')"
grep -c 'FASTA library: reusing .*candidates.parquet' $O.log | sed 's/^/reused_candidates=/'
grep -c 'FASTA survey: reusing' $O.log | sed 's/^/reused_survey=/'
rm -f $CACHE/$STEM.candidates.parquet  # a copy of the s0 file; the final library and survey TSV stay
grep -E 'FASTA|Combined|Calibration: passes|Claim competition' $O.log | grep -v 'pairs, seconds\|pairs predicted' | cut -c1-260
