#!/bin/bash
# Run on codon after PLAN_KSWEEP is pushed: check the scripts against scripts.sha256 and the SIF, then submit the 20
# sweep arms once each (an existing run directory makes an arm exit without running).
set -euo pipefail
G=/nfs/research/juan/singj/opendia/fasta-20261128/generalize; KS=$G/ksweep
cd $KS
sha256sum -c scripts.sha256
echo "fda6f93e" | grep -q "^$(sha256sum $G/../opendia-fasta-def-20261129.sif | cut -c1-8)$"
mkdir -p runs cache
for f in D H N2 A1; do for k in 100 200 400 1600 3200; do
  a=${f}_k$k
  sbatch --parsable -J ks-$a -o $G/logs/%x.%j.out $KS/ksweep.sbatch $a | sed "s/^/$a /"
done; done | tee -a job_ids.txt
