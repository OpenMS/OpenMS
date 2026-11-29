import json, glob, sys
import numpy as np, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
def library_ratio(path):
    # Row batches (the combined proteins column of the large candidate libraries overflows 32-bit string offsets);
    # same rule as before: a target precursor is an entrapment if all its proteins end with _p_target.
    e = n = 0
    last = None
    for b in pq.ParquetFile(path).iter_batches(columns=["precursor_index", "decoy", "proteins"], batch_size=1 << 20):
        idx = b.column(0).to_numpy()
        first = np.ones(len(idx), bool); first[1:] = idx[1:] != idx[:-1]
        if last is not None and len(idx) and idx[0] == last:
            first[0] = False
        if len(idx):
            last = idx[-1]
        keep = first & ~b.column(1).to_numpy(zero_copy_only=False)
        prot = b.column(2).filter(pa.array(keep))
        flat = pc.ends_with(pc.list_flatten(prot), "_p_target").to_numpy(zero_copy_only=False)
        parent = pc.list_parent_indices(prot).to_numpy(); k = len(prot)
        human_any = np.bincount(parent, weights=~flat, minlength=k) > 0
        has = np.bincount(parent, minlength=k) > 0
        e += int((has & ~human_any).sum()); n += k
    return {"entrapment_targets": e, "human_targets": n - e, "ratio": e / (n - e)}
R = {}
if len(sys.argv) > 1 and sys.argv[1] == "check":
    # Batch rule against the recorded whole-table ratios (FbV1 candidates 0.9994012382639613, library 0.9587164699877345).
    for f in ("../cache_fb/FbV1/human_fdrbench.candidates.parquet", "../cache_fb/FbV1/human_fdrbench.library.parquet"):
        print(f, library_ratio(f)["ratio"])
    sys.exit(0)
for f in sorted(glob.glob("cache/*/*.library.parquet")):  # PLAN_KSWEEP: the sweep final libraries only
    a, name = f.split("/")[1], f.split("/")[2]
    for kind in ("candidates", "library"):
        if name.endswith(f".{kind}.parquet"):
            R[f"{kind}_{a}"] = library_ratio(f)
print(json.dumps(R, indent=1))
