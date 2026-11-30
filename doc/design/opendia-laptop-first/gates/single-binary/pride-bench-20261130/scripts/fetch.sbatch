#!/bin/bash
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 24:00:00
# Download the PLAN_PRIDE_BENCH inputs. Thermo .raw and Bruker .d.zip by HTTPS from the PRIDE archive (wget -c), the
# PXD055981 .d folders by HTTP range reads from the per-amount zips (only the selected runs), then unzip D1.
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130; S=$W/scripts
while IFS=$'\t' read -r ds url; do
  mkdir -p $W/data/$ds; ( cd $W/data/$ds && wget -c -nv --tries=10 --timeout=120 "$url" ) || echo "FAILED $url"
done < $S/files.tsv
U=https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD055981
mkdir -p $W/data/D6
for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do
  python3 $S/zipget.py $U/$z.zip '_H1E_A_.*\.d$' $W/data/D6/$z > $W/data/D6/$z.selected.txt 2>&1 || echo "FAILED $z"
done
cd $W/data/D1 && for f in *.d.zip; do [ -d "${f%.zip}" ] || unzip -q "$f" || echo "FAILED unzip $f"; done
find $W/data -maxdepth 3 -name "*.raw" -o -maxdepth 3 -name "*.d" -type d | sort > $W/data/inventory.txt
du -sh $W/data/* >> $W/data/inventory.txt
echo done
