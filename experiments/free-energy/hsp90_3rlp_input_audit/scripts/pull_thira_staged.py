#!/usr/bin/env python3
"""Pull Stage-2 hsp90_kung (3RLP) staged inputs, Amber preps, and S0 GCMC outputs from thira.

Writes a deterministic SHA256 manifest at inputs/thira_staged/PULL_MANIFEST.json.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from typing import Any


DEFAULT_REMOTE_HOST = "thira"
DEFAULT_REMOTE_ROOT = "/work/ben/hsp90_3rlp_openfe"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--remote-host", default=DEFAULT_REMOTE_HOST)
    p.add_argument("--remote-root", default=DEFAULT_REMOTE_ROOT)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--skip-rsync", action="store_true")
    return p.parse_args(argv)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_rsync(args: list[str]) -> None:
    cmd = ["rsync", "-av", "--no-perms", "--no-owner", "--no-group", *args]
    res = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"rsync failed (exit {res.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{res.stdout}\nstderr:\n{res.stderr}"
        )


def pull_from_thira(remote_host: str, remote_root: str, out_dir: Path) -> None:
    inputs_dir = out_dir / "inputs"
    prep_dir = out_dir / "prep"
    s0_dir = out_dir / "s0_slice"
    for d in (inputs_dir, prep_dir, s0_dir):
        d.mkdir(parents=True, exist_ok=True)

    remote_base = f"{remote_host}:{remote_root.rstrip('/')}"

    # 1. Staged receptor PDBs, ligands.sdf, and ligand_network.graphml
    run_rsync([
        "--include=hsp90_kung_3rlp_crystal.pdb",
        "--include=hsp90_kung_unseeded_dry.pdb",
        "--include=protein.pdb",
        "--include=ligands.sdf",
        "--include=ligand_network.graphml",
        "--exclude=*",
        f"{remote_base}/inputs/",
        str(inputs_dir) + "/",
    ])

    # 2. All prepared ligands currently in prep/ (including any completed by 132209)
    run_rsync([
        "--include=*/",
        "--include=hsp90_*_solvated.pdb",
        "--include=hsp90_*_solvated.prmtop",
        "--include=ligand_input.sdf",
        "--include=ligand.mol2",
        "--include=preparation.complete.json",
        "--include=ligand_parameterization.complete.json",
        "--exclude=*",
        f"{remote_base}/prep/",
        str(prep_dir) + "/",
    ])

    # 3. Stage-1 calibrated GCMC-seeded structures (PDB + completion JSON only; skip DCDs)
    run_rsync([
        "--include=*/",
        "--include=prod/",
        "--include=prod/*.pdb",
        "--include=prod/*.complete.json",
        "--exclude=*",
        f"{remote_base}/s0_slice/",
        str(s0_dir) + "/",
    ])


def build_manifest(out_dir: Path, remote_host: str, remote_root: str) -> dict[str, Any]:
    files: list[dict[str, Any]] = []
    for p in sorted(out_dir.rglob("*")):
        if not p.is_file() or p.name == "PULL_MANIFEST.json":
            continue
        rel = p.relative_to(out_dir).as_posix()
        files.append({
            "relpath": rel,
            "size_bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })

    prep_slugs = sorted(d.name for d in (out_dir / "prep").iterdir() if d.is_dir()) if (out_dir / "prep").is_dir() else []
    s0_pdbs = sorted(str(p.relative_to(out_dir)) for p in (out_dir / "s0_slice").rglob("prod/*-production-final.pdb")) if (out_dir / "s0_slice").is_dir() else []
    return {
        "pulled_utc": datetime.now(timezone.utc).isoformat(),
        "remote_host": remote_host,
        "remote_root": remote_root,
        "out_dir": str(out_dir.resolve()),
        "n_files": len(files),
        "prep_ligands": prep_slugs,
        "n_s0_production_pdbs": len(s0_pdbs),
        "files": files,
    }


def main(argv: list[str] | None = None) -> int:
    opt = parse_args(argv)
    out_dir = opt.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    if not opt.skip_rsync:
        pull_from_thira(opt.remote_host, opt.remote_root, out_dir)
    manifest = build_manifest(out_dir, opt.remote_host, opt.remote_root)
    manifest_path = out_dir / "PULL_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        f"Staged {manifest['n_files']} files from {opt.remote_host}:{opt.remote_root} "
        f"(prep={manifest['prep_ligands']}, s0_final_pdbs={manifest['n_s0_production_pdbs']})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
