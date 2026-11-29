"""Write the paired.py pair map in FDRBench's peptide pair file format (sequence decoy proteins peptide_type peptide_pair_index)."""
import sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from paired import pair_map
kind, fasta, out = sys.argv[1:4]
m = pair_map(kind, fasta)
with open(out, "w") as f:
    f.write("sequence\tdecoy\tproteins\tpeptide_type\tpeptide_pair_index\n")
    for i, (x, y) in enumerate(m.items()):
        f.write(f"{x}\tNo\tP{i}\ttarget\t{i}\n{y}\tNo\tP{i}_p_target\tp_target\t{i}\n")
