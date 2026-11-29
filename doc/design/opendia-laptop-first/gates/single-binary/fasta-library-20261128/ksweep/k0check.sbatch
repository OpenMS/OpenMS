#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=240G
#SBATCH -t 24:00:00
# K = 0 fix check (OpenMS 1d06051037): the D_K0 arm of PLAN_GENERALIZE with the new binary bound over the def SIF's
# binary (only src/topp/OpenDIA changed; lib/ and models are the SIF's). Expected: the same final and search
# libraries and precursors.tsv as generalize/runs/D_K0, without the survey library.
set -uo pipefail
C=/nfs/research/juan/singj/opendia; W=$C/fasta-20261128; G=$W/generalize; K0=$G/k0check
SIF=$W/opendia-fasta-def-20261129.sif
BIN=$G/OpenDIA.k0.1d06051037
IN=$C/entlib-hela-20261118/data/20200505_Evosep_200SPD_SG06-16_MLHeLa_200ng_py8_S3-A1_1_2737.d
FASTA=$W/fasta/human_fdrbench.fasta
O=$K0/run; CACHE=$K0/cache
test ! -e $O || { echo "exists $O"; exit 1; }
mkdir -p $O $CACHE
echo "node $(hostname)"; sha256sum $SIF $BIN $FASTA
SC=${TMPDIR:-/tmp}/k0-$SLURM_JOB_ID; mkdir -p $SC
/usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp --bind $C --bind $SC:/tmp \
  --bind $BIN:/home/singjc/Documents/github/OpenMS-r1-full-ninja-build/bin/OpenDIA \
  $SIF bash -c 'sha256sum $(which OpenDIA) && exec OpenDIA "$@"' _ -in $IN -fasta $FASTA -prefilter_pairs 0 -library_cache $CACHE -out_dir $O \
  -threads 16 -seed 0 -legacy_outputs -trace_tensor_gb 200 -spectrum_cache_dir /tmp > $O.log 2>&1
echo "exit=$? $(grep -E 'Elapsed' $O.time | awk '{print $NF}') maxrss_kb=$(grep 'Maximum resident' $O.time | awk '{print $NF}')"
rm -rf $SC
grep -E 'FASTA' $O.log | grep -v 'pairs, seconds\|pairs predicted' | cut -c1-260
ls $CACHE
R=$G/cache/D_K0
for f in human_fdrbench.library.parquet human_fdrbench.library.search.parquet; do
  cmp $R/$f $CACHE/$f && echo "SAME_BYTES $f" || echo "DIFFERENT_BYTES $f"
done
cmp $G/runs/D_K0/precursors.tsv $O/precursors.tsv && echo "SAME_BYTES precursors.tsv" || echo "DIFFERENT_BYTES precursors.tsv"
sha256sum $R/human_fdrbench.library*.parquet $CACHE/human_fdrbench.library*.parquet $G/runs/D_K0/precursors.tsv $O/precursors.tsv
