# PLAN_KSWEEP submission (29 November 2026)

- Plan frozen at docs 0e048704ac (PLAN_KSWEEP.md sha 44496961…). `submit_ksweep.sh` passed `sha256sum -c scripts.sha256`
  for all 9 scripts and the SIF check (fda6f93e…).
- 20 arms, one submission each (Slurm job IDs):
  D_k100 45696078, D_k200 45696079, D_k400 45696080, D_k1600 45696081, D_k3200 45696082,
  H_k100 45696083, H_k200 45696084, H_k400 45696085, H_k1600 45696086, H_k3200 45696087,
  N2_k100 45696088, N2_k200 45696089, N2_k400 45696090, N2_k1600 45696091, N2_k3200 45696092,
  A1_k100 45696093, A1_k200 45696094, A1_k400 45696095, A1_k1600 45696096, A1_k3200 45696097.
- `submit_ksweep.sh` was added to this folder after the freeze commit. It only checks hashes and submits.
- Separate check of the K = 0 fix (OpenMS 1d06051037): job 45695340 (`k0check.sbatch`), D with `-prefilter_pairs 0`.
  The new binary is bound over the def SIF's binary, and the output is compared with generalize D_K0.
