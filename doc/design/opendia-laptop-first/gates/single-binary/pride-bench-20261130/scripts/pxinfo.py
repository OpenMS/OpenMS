#!/usr/bin/env python3
"""Usage: pxinfo.py PXD... -> JSON summary per dataset (title, instruments, species, raw files with FTP sizes).
Metadata from the ProteomeXchange PROXI API, sizes from the PRIDE FTP directory listing."""
import json, re, subprocess, sys, urllib.request

def get(url, timeout=90):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read().decode()

def ftp_sizes(dirurl):
    out = subprocess.run(["curl", "-s", "-m", "120", dirurl + "/"], capture_output=True, text=True).stdout
    sizes = {}
    for line in out.splitlines():
        parts = line.split(None, 8)
        if len(parts) == 9 and parts[4].isdigit():
            sizes[parts[8]] = int(parts[4])
    return sizes

res = {}
for p in sys.argv[1:]:
    try:
        d = json.loads(get(f"https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets/{p}"))
    except Exception as e:
        res[p] = {"error": str(e)}
        continue
    def terms(key):
        vals = []
        for g in d.get(key, []) or []:
            for t in (g.get("terms", []) if isinstance(g, dict) and "terms" in g else [g]):
                if isinstance(t, dict) and t.get("name") not in ("dataset submitter",):
                    vals.append(t.get("value") or t.get("name"))
        return vals
    files = [f.get("value") for f in d.get("datasetFiles", []) if f.get("value", "").startswith("ftp://")]
    dirs = sorted({f.rsplit("/", 1)[0] for f in files})
    sizes = {}
    for dd in dirs[:3]:
        sizes.update(ftp_sizes(dd))
    raw = [f for f in files if re.search(r"\.(raw|d\.zip|d\.tar|zip|mzML|mzML\.gz|wiff|wiff2|wiff\.scan|tar|tdf)$", f, re.I)]
    res[p] = {"title": d.get("title"), "instruments": terms("instruments"), "species": terms("species"),
              "dirs": dirs, "n_files": len(files),
              "raw": [[f.rsplit("/", 1)[1], sizes.get(f.rsplit("/", 1)[1])] for f in raw],
              "other": [[f.rsplit("/", 1)[1], sizes.get(f.rsplit("/", 1)[1])] for f in files if f not in raw][:40]}
json.dump(res, sys.stdout, indent=1)
