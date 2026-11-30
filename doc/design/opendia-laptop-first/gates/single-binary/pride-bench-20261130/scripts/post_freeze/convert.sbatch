#!/bin/bash
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 24:00:00
# Format arms: Thermo .raw -> indexed mzML with ThermoRawFileParser 1.4.5 (vendor centroiding, the default), then
# gzip -6 of the same file (mzML.gz). Bruker .d (D8) -> mzML with the OpenDIA image's FileConverter, then gzip.
# Usage: sbatch convert.sbatch DS (files that already have an mzML are skipped; FileConverter holds the whole .d in
# memory: about 120 GB for a 21 min diaPASEF run, so D8 runs with --mem=300G)
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; C=/nfs/research/juan/singj/opendia; DS=$1
O=$W/data/${DS}_mzml; mkdir -p $O
if [ $DS = D8 ]; then
  for d in $C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d \
           $C/evshare-20261126/data/20210510_TIMS03_EVO03_PaSk_SA_HeLa_50ng_5_6min_DIA_high_speed_S1-B2_1_25186.d; do
    b=$(basename $d .d); [ -s $O/$b.mzML ] && continue
    /usr/bin/time -v -o $O/$b.convert.time singularity exec --cleanenv --bind $C $W/sif/opendia-bench-20261130.sif \
      FileConverter -in $d -out $O/$b.mzML -threads 8 > $O/$b.convert.log 2>&1 || echo "FAILED $b"
  done
else
  for r in $W/data/$DS/*.raw; do
    b=$(basename $r .raw); [ -s $O/$b.mzML ] && continue
    /usr/bin/time -v -o $O/$b.convert.time singularity exec --cleanenv --bind $C $W/sif/trfp-1.4.5.sif \
      ThermoRawFileParser.sh -i $r -o $O -f 2 > $O/$b.convert.log 2>&1 || echo "FAILED $b"
  done
fi
for m in $O/*.mzML; do [ -s "$m.gz" ] || gzip -6 -k "$m"; done
ls -la $O
