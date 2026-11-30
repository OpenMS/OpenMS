#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=400G
#SBATCH -t 72:00:00
# PLAN_PRIDE_BENCH arm. Usage: sbatch -J pb-<ARM> -o $W/logs/%x.%j.out run_bench.sbatch ARM
#   ARM = <DS>_<TOOL>_<FMT>; DS D1..D8, D8a (D8 without the 5.6 min run 25186, see RESULT); TOOL od (OpenDIA, PR stack head) | dn (DIA-NN 2.2.0); FMT native | mzml | mzmlgz
# Every selected run of a dataset is searched in one job (one library for all runs, as a user would). Both tools search
# the same FDRBench entrapment FASTA with matched digestion and precursor settings (PLAN_PRIDE_BENCH.md). Entrapment
# labels are used only in the evaluation. Wall time and peak RSS come from GNU time.
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; C=/nfs/research/juan/singj/opendia
ARM=$1; DS=${ARM%%_*}; rest=${ARM#*_}; TOOL=${rest%%_*}; FMT=${rest#*_}
case $DS in
  D1|D2|D3|D6) DB=hye ;; D4|D8|D8a) DB=human ;; D5) DB=mouse ;; D7) DB=he ;; *) echo "bad DS $DS"; exit 2 ;;
esac
FASTA=$W/fasta/${DB}_fdrbench.fasta
case $DS in D4|D5|D7) ASTRAL=1 ;; *) ASTRAL=0 ;; esac
case $DS:$FMT in
  D1:native) IN=($(ls -d $W/data/D1/*.d)) ;;
  D6:native) IN=($(for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do ls -d $W/data/D6/$z/*.d | sort | head -1; done)) ;;
  D8a:native) IN=($C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d) ;;
  D8a:mzml) IN=($(ls $W/data/D8_mzml/*7546.mzML)) ;;
  D8a:mzmlgz) IN=($(ls $W/data/D8_mzml/*7546.mzML.gz)) ;;
  D8:native) IN=($C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d
                 $C/evshare-20261126/data/20210510_TIMS03_EVO03_PaSk_SA_HeLa_50ng_5_6min_DIA_high_speed_S1-B2_1_25186.d) ;;
  *:native) IN=($(ls $W/data/$DS/*.raw)) ;;
  *:mzml) IN=($(ls $W/data/${DS}_mzml/*.mzML)) ;;
  *:mzmlgz) IN=($(ls $W/data/${DS}_mzml/*.mzML.gz)) ;;
  *) echo "bad FMT $FMT"; exit 2 ;;
esac
[ ${#IN[@]} -ge 1 ] || { echo "no inputs"; exit 2; }
O=$W/runs/$ARM; test ! -e $O || { echo "exists $O"; exit 1; }
mkdir -p $O
echo "node $(hostname) cpu $(lscpu | grep 'Model name' | sed 's/.*: *//') arm $ARM db $DB runs ${#IN[@]}"
printf '%s\n' "${IN[@]}" > $O/inputs.txt
sha256sum $FASTA $W/sif/*.sif > $O/hashes.txt
SC=${TMPDIR:-/tmp}/pb-$SLURM_JOB_ID; mkdir -p $SC
BIND="--bind $C --bind $SC:/tmp"
if [ $TOOL = od ]; then
  X=(); [ $ASTRAL = 1 ] && X=(-fasta_library:instrument ThermoTOF)
  # timsTOF runs as mzML: the automatic choice keys on the .d suffix, so name the model and predict 1/K0 as for .d.
  [ ${DS:0:2} = D8 ] && [ $FMT != native ] && X=(-fasta_library:instrument timsTOF -fasta_library:library_im on)
  /usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp $BIND \
    $W/sif/opendia-bench-20261130.sif OpenDIA -in "${IN[@]}" -fasta $FASTA "${X[@]}" \
    -fasta_library:library_cache $O/cache -out_dir $O -threads 16 -extraction:spectrum_cache_dir /tmp > $O.log 2>&1
  rc=$?
elif [ $TOOL = dn ]; then
  F=(); for i in "${IN[@]}"; do F+=(--f "$i"); done
  /usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp $BIND \
    $W/sif/diann-2.2.0-dotnetsdk.sif /usr/diann-2.2.0/diann-linux "${F[@]}" --fasta $FASTA --fasta-search --predictor \
    --gen-spec-lib --out-lib $O/library.parquet --out $O/report.parquet --temp /tmp --threads 16 --verbose 1 \
    --qvalue 0.05 --matrices --cut 'K*,R*' --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 \
    --min-pr-charge 2 --max-pr-charge 4 --min-pr-mz 400 --max-pr-mz 1200 --min-fr-mz 200 --max-fr-mz 1800 \
    --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M > $O.log 2>&1
  rc=$?
  # DIA-NN exits 0 when it cannot read a file (it then processes 0 files): treat that as a failure.
  if grep -q "cannot read" $O.log || [ ! -s $O/report.parquet ]; then rc=9; fi
else echo "bad TOOL $TOOL"; exit 2; fi
rm -rf $SC
echo "$ARM exit=$rc wall=$(grep -E 'Elapsed' $O.time | awk '{print $NF}') maxrss_kb=$(grep 'Maximum resident' $O.time | awk '{print $NF}')"
exit $rc
