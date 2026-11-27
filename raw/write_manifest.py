"""manifest/manifest.json: every package file (bytes, sha256) and the deposit files the exports were built from.

    python write_manifest.py PKG_DIR
"""
import hashlib
import json
import sys
from pathlib import Path

pkg = Path(sys.argv[1]).resolve()
dep = json.loads((pkg / "manifest" / "deposit_index.json").read_text())
used = [r for r in dep if r["recompute_release_paths"] and any(k in r["recompute_release_paths"] for k in
        ("/SEED/", "/R3_F/", "/R4_pCl/", "/R4_pBr/", "/R5_pI/", "code/", "tests/", "expected/"))]
used += [r for r in dep if r["original_filename"] in ("t1_vs_sigma.csv", "pair_mismatch_decomposition.csv", "MANIFEST.csv", "README.md", "README-1.md",
         "POWDER_AVERAGING_NOTE.md", "flat_ligand_screen.csv", "uma_vs_dft_fold_calibration.csv") or r["original_filename"].endswith(("_anion_embedded_cluster.xyz", ".extxyz"))
         and r["original_filename"].split("_anion")[0].split(".")[0] in ("SEED", "R3_F", "R4_pCl", "R4_pBr", "R5_pI")]
files = []
for p in sorted(pkg.rglob("*")):
    if p.is_file() and p.name != "manifest.json":
        files.append(dict(path=p.relative_to(pkg).as_posix(), bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(pkg / "manifest" / "manifest.json").write_text(json.dumps(dict(
    package="interactive_report_extras", exporter_version="1.0.0", deposit="doi:10.5683/SP4/SG6QHU v1.0 (released 2026-11-25; 411 files)",
    deposit_download="https://borealisdata.ca/api/access/datafile/<borealis_file_id>?format=original",
    deposit_files_used={r["file_id"]: r for r in {r["file_id"]: r for r in used}.values()}, package_files=files), indent=1))
print(len(files), "package files;", len({r['file_id'] for r in used}), "deposit files referenced")
