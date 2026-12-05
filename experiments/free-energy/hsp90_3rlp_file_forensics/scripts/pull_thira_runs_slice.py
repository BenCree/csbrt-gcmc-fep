#!/usr/bin/env python3
"""Pull Stage-1 runs_slice setup and hybrid_system files from thira into inputs/thira_runs_slice/.

Writes a deterministic SHA-256 manifest at inputs/thira_runs_slice/PULL_MANIFEST.json.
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
DEFAULT_REMOTE_ROOT = "/work/ben/hsp90_3rlp_openfe/runs_slice"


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
    cmd = ["rsync", "-az", "--no-perms", "--no-owner", "--no-group", *args]
    res = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"rsync failed (exit {res.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{res.stdout}\nstderr:\n{res.stderr}"
        )


def pull_from_thira(remote_host: str, remote_root: str, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    remote_base = f"{remote_host}:{remote_root.rstrip('/')}/"
    run_rsync([
        "--include=*/",
        "--include=complex_receptor.pdb",
        "--include=gcmc_seeded_raw.pdb",
        "--include=fep_preparation.complete.json",
        "--include=complex_transformation.json",
        "--include=solvent_transformation.json",
        "--include=hybrid_system.pdb",
        "--include=hybrid_system.xml.bz2",
        "--include=hybrid_positions.npy",
        "--exclude=*",
        remote_base,
        str(out_dir) + "/",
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

    complex_receptors = sorted(
        p.relative_to(out_dir).as_posix()
        for p in out_dir.rglob("setup/complex_receptor.pdb")
    )
    hybrid_pdbs = sorted(
        p.relative_to(out_dir).as_posix()
        for p in out_dir.rglob("hybrid_system.pdb")
    )
    return {
        "pulled_utc": datetime.now(timezone.utc).isoformat(),
        "remote_host": remote_host,
        "remote_root": remote_root,
        "out_dir": str(out_dir.resolve()),
        "n_files": len(files),
        "n_complex_receptors": len(complex_receptors),
        "n_hybrid_pdbs": len(hybrid_pdbs),
        "files": files,
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not args.skip_rsync:
        pull_from_thira(args.remote_host, args.remote_root, args.out_dir)
    manifest = build_manifest(args.out_dir, args.remote_host, args.remote_root)
    manifest_path = args.out_dir / "PULL_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        f"Wrote {manifest_path}: {manifest['n_files']} files "
        f"({manifest['n_complex_receptors']} complex_receptor.pdb, "
        f"{manifest['n_hybrid_pdbs']} hybrid_system.pdb)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
