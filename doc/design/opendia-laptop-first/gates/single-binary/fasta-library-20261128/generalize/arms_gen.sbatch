#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=240G
#SBATCH -t 24:00:00
# PLAN_GENERALIZE arms: the new defaults (OpenMS dc5f87cf7a: V1 survey + pool + claim competition, no flags), SIF def,
# cold caches. Usage: sbatch -J gen-<ARM> -o $G/logs/%x.%j.out arms_gen.sbatch ARM
#   D_s0 D_s1 D_K0   HeLa diaPASEF D (200SPD, 2737), FDRBench protein DB; K0 = -prefilter_pairs 0
#   H_s0 H_s1 H_K0   HeLa diaPASEF H (21 min high speed, 22474), same DB
#   N2_s0 N2_K0      HeLa diaPASEF N2 (PXD027359 7546, 400 ng, TIMS01, other LC), same DB
#   A1_s0 A2_s0 A3_s0 A1_K0   ProteoBench Astral entrapment raw 01/02/03, pre-digested peptide FASTA
set -uo pipefail
C=/nfs/research/juan/singj/opendia; W=$C/fasta-20261128; G=$W/generalize; V=$C/entlib-hela-20261118/data
FB=$W/fasta/human_fdrbench.fasta
AF=$C/proteobench-astral-entrapment/transfer/full_fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta
AR=$C/proteobench-astral-entrapment/transfer/raw
SIF=$W/opendia-fasta-def-20261129.sif
ARM=$1
# Astral: pre-digested peptides (no digestion), ProteoBench module settings (NCE 25, 380-980 m/z isolation range,
# no variable modifications), PeptDeep ThermoTOF model (Astral).
SEED=0; K=""
case $ARM in
  D_s0|D_s1|D_K0) IN=$V/20200505_Evosep_200SPD_SG06-16_MLHeLa_200ng_py8_S3-A1_1_2737.d; FASTA=$FB; X=() ;;
  H_s0|H_s1|H_K0) IN=$V/20201207_tims03_Evo03_PS_SA_HeLa_200ng_EvoSep_prot_high_speed_21min_8cm_S1-C8_1_22474.d; FASTA=$FB; X=() ;;
  N2_s0|N2_K0) IN=$C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d; FASTA=$FB; X=() ;;
  A1_s0|A1_K0) IN=$AR/LFQ_Astral_DIA_15min_50ng_Human_01.raw ;;
  A2_s0) IN=$AR/LFQ_Astral_DIA_15min_50ng_Human_02.raw ;;
  A3_s0) IN=$AR/LFQ_Astral_DIA_15min_50ng_Human_03.raw ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
case $ARM in
  A*) FASTA=$AF
      X=(-enzyme "no cleavage" -missed_cleavages 0 -max_variable_mods 0 -min_mz 380 -max_mz 980 -instrument ThermoTOF -nce 25) ;;
esac
case $ARM in *_s1) SEED=1 ;; esac
case $ARM in *_K0) K="-prefilter_pairs 0" ;; esac
O=$G/runs/$ARM; CACHE=$G/cache/$ARM
test ! -e $O || { echo "exists $O"; exit 1; }
test ! -e $CACHE || { echo "cache exists $CACHE"; exit 1; }
mkdir -p $O $CACHE
echo "node $(hostname) cpu $(lscpu | grep 'Model name' | sed 's/.*: *//') arm $ARM"
sha256sum $SIF $FASTA
SC=${TMPDIR:-/tmp}/gen-$SLURM_JOB_ID; mkdir -p $SC
/usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp --bind $C --bind $SC:/tmp \
  $SIF OpenDIA -in $IN -fasta $FASTA "${X[@]}" $K -library_cache $CACHE -out_dir $O -threads 16 -seed $SEED \
  -legacy_outputs -trace_tensor_gb 200 -spectrum_cache_dir /tmp > $O.log 2>&1
rc=$?
rm -rf $SC
echo "$ARM exit=$rc $(grep -E 'Elapsed' $O.time | awk '{print $NF}') maxrss_kb=$(grep 'Maximum resident' $O.time | awk '{print $NF}')"
grep -E 'FASTA|Combined|Calibration: passes|Claim competition' $O.log | grep -v 'pairs, seconds' | cut -c1-260
