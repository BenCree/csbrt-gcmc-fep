#!/usr/bin/env python3
"""Sync all 90 completed Stage-2 GPU receipts from thira (or a local directory fixture),
verify every receipt against cluster/holo_placement_90_tasks.tsv via check_holo_placement.py,
and record host-attributed SHA-256 provenance in data/thira_receipts_sha256.tsv.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path
import shutil
import socket
import subprocess
import sys
from typing import Any

EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
if str(CLUSTER_DIR) not in sys.path:
    sys.path.insert(0, str(CLUSTER_DIR))

from check_holo_placement import evaluate_holo_placement_receipt  # noqa: E402


DEFAULT_REMOTE_SPEC = "thira:/work/ben/gcmc_placement_holo/receipts/"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sync_receipts(
    out_dir: Path,
    *,
    remote_spec: str = DEFAULT_REMOTE_SPEC,
    local_source_dir: Path | None = None,
    expected_count: int = 90,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    if local_source_dir is not None:
        src_root = local_source_dir.resolve()
        for tid in range(expected_count):
            fname = f"task_{tid:02d}.result.json"
            src = src_root / fname
            if not src.is_file():
                raise FileNotFoundError(f"Missing local source receipt: {src}")
            dst = out_dir / fname
            if src != dst.resolve():
                shutil.copy2(src, dst)
        return

    cmd = [
        "rsync",
        "-az",
        "--include=task_*.result.json",
        "--exclude=*",
        remote_spec.rstrip("/") + "/",
        str(out_dir) + "/",
    ]
    subprocess.run(cmd, check=True)


def verify_and_write_manifest(
    exp_dir: Path,
    receipts_dir: Path,
    tasks_tsv: Path,
    manifest_out: Path,
    *,
    source_label: str,
    expected_count: int = 90,
) -> list[dict[str, Any]]:
    task_rows = list(csv.DictReader(tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    if len(task_rows) != expected_count:
        raise RuntimeError(f"Expected {expected_count} rows in {tasks_tsv}, found {len(task_rows)}")
    task_by_id = {int(r["task_id"]): r for r in task_rows}

    docs_by_pair: dict[tuple[str, str], dict[str, dict[str, Any]]] = {}
    manifest_rows: list[dict[str, Any]] = []

    for tid in range(expected_count):
        rp = receipts_dir / f"task_{tid:02d}.result.json"
        if not rp.is_file():
            raise FileNotFoundError(f"Missing synced receipt: {rp}")
        doc = json.loads(rp.read_text(encoding="utf-8"))
        trow = task_by_id[tid]
        ok, reasons = evaluate_holo_placement_receipt(
            doc,
            expected_task_id=tid,
            expected_arm=trow["arm"],
            expected_receptor=trow["receptor"],
            expected_start_prmtop_sha256=trow["start_prmtop_sha256"],
            expected_start_rst7_sha256=trow["start_rst7_sha256"],
            expected_shared_npt_seed=int(trow["shared_npt_seed"]),
        )
        if not ok:
            raise RuntimeError(f"Receipt task_{tid:02d} failed validation: {reasons}")

        pair_key = (str(doc["receptor"]).upper(), str(doc["seed_label"]))
        docs_by_pair.setdefault(pair_key, {})[str(doc["arm"])] = doc

        try:
            rel_path = rp.resolve().relative_to(exp_dir.resolve()).as_posix()
        except ValueError:
            rel_path = str(rp.resolve())

        manifest_rows.append({
            "task_id": f"task_{tid:02d}",
            "receptor": str(doc["receptor"]).upper(),
            "arm": str(doc["arm"]),
            "seed_label": str(doc["seed_label"]),
            "slurm_job_id": str(doc.get("slurm_job_id", "")),
            "compute_host": str(doc.get("host", "")),
            "bytes": rp.stat().st_size,
            "sha256": sha256_file(rp),
            "relative_path": rel_path,
        })

    for pair_key, pair_docs in sorted(docs_by_pair.items()):
        if "holo_loch_gcmc" in pair_docs and "holo_plain_npt_md" in pair_docs:
            g = pair_docs["holo_loch_gcmc"]
            m = pair_docs["holo_plain_npt_md"]
            for k_sha in ("start_prmtop_sha256", "start_rst7_sha256", "shared_npt_seed"):
                if g.get(k_sha) != m.get(k_sha):
                    raise RuntimeError(f"Pair {pair_key} mismatched {k_sha}: {g.get(k_sha)} vs {m.get(k_sha)}")

    manifest_out.parent.mkdir(parents=True, exist_ok=True)
    tmp = manifest_out.with_suffix(manifest_out.suffix + ".tmp")
    host_now = socket.gethostname().split(".")[0]
    taken_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fieldnames = [
        "task_id",
        "receptor",
        "arm",
        "seed_label",
        "slurm_job_id",
        "compute_host",
        "bytes",
        "sha256",
        "relative_path",
    ]
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        fh.write(f"# host={host_now} taken={taken_utc} source={source_label} verified_receipts={expected_count}\n")
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest_rows)
    tmp.replace(manifest_out)
    return manifest_rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    ap.add_argument("--receipts-dir", type=Path, default=None)
    ap.add_argument("--tasks-tsv", type=Path, default=None)
    ap.add_argument("--manifest-out", type=Path, default=None)
    ap.add_argument("--remote-spec", type=str, default=DEFAULT_REMOTE_SPEC)
    ap.add_argument("--local-source-dir", type=Path, default=None)
    ap.add_argument("--expected-count", type=int, default=90)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    receipts_dir = (args.receipts_dir or (exp_dir / "data" / "thira_receipts")).resolve()
    tasks_tsv = (args.tasks_tsv or (exp_dir / "cluster" / "holo_placement_90_tasks.tsv")).resolve()
    manifest_out = (args.manifest_out or (exp_dir / "data" / "thira_receipts_sha256.tsv")).resolve()

    sync_receipts(
        receipts_dir,
        remote_spec=args.remote_spec,
        local_source_dir=args.local_source_dir,
        expected_count=int(args.expected_count),
    )
    src_label = str(args.local_source_dir.resolve()) if args.local_source_dir is not None else args.remote_spec
    verify_and_write_manifest(
        exp_dir,
        receipts_dir,
        tasks_tsv,
        manifest_out,
        source_label=src_label,
        expected_count=int(args.expected_count),
    )
    print(f"OK: synced and verified {args.expected_count} receipts -> {manifest_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
