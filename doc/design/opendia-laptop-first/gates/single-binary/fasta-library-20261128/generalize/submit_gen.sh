#!/bin/bash
# Run on codon after PLAN_GENERALIZE is pushed: check the SIF and scripts against inputs.sha256, then submit the 12 arms
# (at most one submission per arm; an existing run directory makes the arm exit without running).
set -euo pipefail
G=/nfs/research/juan/singj/opendia/fasta-20261128/generalize
cd $G
sha256sum -c inputs.sha256
mkdir -p logs runs cache
for a in D_s0 D_s1 D_K0 H_s0 H_s1 H_K0 N2_s0 N2_K0 A1_s0 A2_s0 A3_s0 A1_K0; do
  sbatch --parsable -J gen-$a -o $G/logs/%x.%j.out $G/arms_gen.sbatch $a | sed "s/^/$a /"
done | tee -a job_ids.txt
