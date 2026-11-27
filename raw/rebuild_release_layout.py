"""Rebuild the recompute release layout (inputs/<salt>/..., code/, tests/, expected/) from the flattened Borealis download,
identifying every file by sha256 against the deposited MANIFEST.csv (Borealis renames duplicates, e.g. couplings_dense-3.json).

    python rebuild_release_layout.py DEPOSIT_DIR RELEASE_DIR
DEPOSIT_DIR holds dataset_metadata.json (the Borealis metadata API response) and the files saved as <file_id>__<original name>
(download: https://borealisdata.ca/api/access/datafile/<file_id>?format=original). Writes DEPOSIT_DIR/../deposit_index.json.
"""
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

dep, rel = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
meta = json.loads((dep / "dataset_metadata.json").read_text())
files = meta["data"]["latestVersion"]["files"]
manifest = next(dep.glob("*__MANIFEST.csv"))
by_sha = {}
for r in csv.DictReader(open(manifest)):
    by_sha.setdefault(r["sha256"], []).append(r["path"])
index = []
for f in files:
    df = f["dataFile"]
    name = df.get("originalFileName", df["filename"])
    p = dep / f"{df['id']}__{name}"
    if not p.exists():
        continue
    b = p.read_bytes()
    md5, sha = hashlib.md5(b).hexdigest(), hashlib.sha256(b).hexdigest()
    if not df.get("originalFileFormat"):
        assert md5 == (df.get("md5") or df.get("checksum", {}).get("value")), name
    paths = by_sha.get(sha, [])
    index.append(dict(file_id=df["id"], borealis_filename=df["filename"], original_filename=name, bytes=len(b), md5=md5,
                      borealis_checksum=df.get("md5") or df.get("checksum", {}).get("value"), sha256=sha, recompute_release_paths=";".join(paths)))
    for rp in paths:
        out = rel / rp
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, out)  # copies, not links: the deposited tests resolve their own path
(dep.parent / "deposit_index.json").write_text(json.dumps(index, indent=0))
missing = [r["path"] for r in csv.DictReader(open(manifest)) if not (rel / r["path"]).exists()]
print(f"{len(index)} files indexed; release paths missing: {missing}")
