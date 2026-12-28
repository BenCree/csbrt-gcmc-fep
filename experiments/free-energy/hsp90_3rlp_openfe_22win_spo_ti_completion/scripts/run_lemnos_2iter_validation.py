#!/usr/bin/env python3
"""Run Phase 1b 2-iteration OpenFE CUDA validation test on lemnos GB10 (openfe-sm121)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, required=True)
    ap.add_argument("--csbrt-src", type=Path, required=True)
    ap.add_argument("--graphml", type=Path, required=True)
    ap.add_argument("--crystal-pdb", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--smoke-settings", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument("--remote-host", default="lemnos")
    ap.add_argument("--remote-root", default="/home/ben/work/hsp90_openfe_22win_runs")
    ap.add_argument("--remote-py", default="/home/ben/miniforge3/envs/openfe-sm121/bin/python")
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    remote = args.remote_host
    rroot = args.remote_root

    # Sync minimal read-only payload to lemnos scratch
    setup_cmd = (
        f"mkdir -p '{rroot}/csbrt_src' '{rroot}/scripts' '{rroot}/cluster/configs' "
        f"'{rroot}/inputs' '{rroot}/manifests' '{rroot}/logs' '{rroot}/smoke_2iter'"
    )
    subprocess.run(["ssh", "-o", "BatchMode=yes", remote, setup_cmd], check=True)

    sync_pairs = [
        (f"{args.csbrt_src}/", f"{remote}:{rroot}/csbrt_src/"),
        (f"{exp_dir}/scripts/", f"{remote}:{rroot}/scripts/"),
        (f"{exp_dir}/cluster/", f"{remote}:{rroot}/cluster/"),
        (f"{args.crystal_pdb}", f"{remote}:{rroot}/inputs/hsp90_kung_3rlp_crystal.pdb"),
        (f"{args.graphml}", f"{remote}:{rroot}/inputs/ligand_network.graphml"),
        (f"{args.manifest}", f"{remote}:{rroot}/manifests/openfe_22win_12tasks.tsv"),
        (f"{args.smoke_settings}", f"{remote}:{rroot}/cluster/configs/openfe_22win_lemnos_smoke_settings.yaml"),
    ]
    for src, dst in sync_pairs:
        subprocess.run(["rsync", "-az", src, dst], check=True)

    run_cmd = (
        f"OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
        f"PYMBAR_DISABLE_JAX=1 CUDA_VISIBLE_DEVICES=0 "
        f"TMPDIR='{rroot}/tmp_smoke' CUDA_CACHE_PATH='{rroot}/cuda_cache' OPENMM_CACHE_DIR='{rroot}/openmm_cache' "
        f"mkdir -p '{rroot}/tmp_smoke' '{rroot}/cuda_cache' '{rroot}/openmm_cache' && "
        f"OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYMBAR_DISABLE_JAX=1 CUDA_VISIBLE_DEVICES=0 "
        f"{args.remote_py} -u '{rroot}/scripts/run_openfe_22win_task.py' "
        f"--manifest '{rroot}/manifests/openfe_22win_12tasks.tsv' "
        f"--task-id 7 "
        f"--work-root '{rroot}/smoke_2iter' "
        f"--receptor-pdb '{rroot}/inputs/hsp90_kung_3rlp_crystal.pdb' "
        f"--graphml '{rroot}/inputs/ligand_network.graphml' "
        f"--settings '{rroot}/cluster/configs/openfe_22win_lemnos_smoke_settings.yaml' "
        f"--csbrt-src '{rroot}/csbrt_src' "
        f"--shim-dir '{rroot}/scripts/openfe_thermo_shim' "
        f"--python-bin '{args.remote_py}' "
        f"--platform CUDA --smoke"
    )
    proc = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", remote, run_cmd],
        capture_output=True,
        text=True,
        check=False,
    )
    payload = {
        "host": remote,
        "python": args.remote_py,
        "returncode": proc.returncode,
        "cuda_ok": proc.returncode == 0,
        "stdout_tail": proc.stdout[-4000:],
        "stderr_tail": proc.stderr[-4000:],
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"cuda_ok": payload["cuda_ok"], "returncode": proc.returncode}, indent=2), flush=True)
    return 0 if proc.returncode == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
