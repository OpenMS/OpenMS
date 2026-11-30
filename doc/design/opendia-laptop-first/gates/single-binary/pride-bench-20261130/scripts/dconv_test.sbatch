#!/bin/bash
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 2:00:00
# Feasibility: can the OpenDIA image's FileConverter write mzML(.gz) from a Bruker .d (needed for the .d vs mzML arm)?
W=/nfs/research/juan/singj/opendia/pridebench-20261130; C=/nfs/research/juan/singj/opendia
IN=$C/evshare-20261126/data/20210510_TIMS03_EVO03_PaSk_SA_HeLa_50ng_5_6min_DIA_high_speed_S1-B2_1_25186.d
O=$W/runs/dconv_test; mkdir -p $O
/usr/bin/time -v -o $O/fc.time singularity exec --cleanenv --bind $C $W/sif/opendia-bench-20261130.sif FileConverter -in $IN -in_type d -out $O/25186.mzML -threads 8 > $O/fc.log 2>&1
echo "rc=$?"; ls -la $O; tail -20 $O/fc.log
