#!/usr/bin/env python3
"""Pull Stage-1 8-run S0 GCMC and 9-task OpenFE slice outputs from thira, validate, and plot overlaps."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


SAMPLER_RE = re.compile(
    r"Production\s+(?P<cur>\d+)/(?P<tot>\d+):\s+"
    r"sphere_waters=(?P<sw>-?\d+)\s+"
    r"move_calls=(?P<calls>\d+)\s+"
    r"accepted_transitions=(?P<acc>\d+)\s+"
    r"insertions=(?P<ins>\d+)\s+"
    r"deletions=(?P<dels>\d+)"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--remote-host", default="thira")
    parser.add_argument("--remote-root", default="/work/ben/hsp90_3rlp_openfe")
    parser.add_argument("--s0-manifest", type=Path, required=True)
    parser.add_argument("--slice-manifest", type=Path, required=True)
    parser.add_argument("--slice-settings", type=Path, required=True)
    parser.add_argument("--checker", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--skip-rsync", action="store_true")
    return parser.parse_args()


def sync_from_remote(host: str, remote_root: str, stage1_dir: Path) -> None:
    stage1_dir.mkdir(parents=True, exist_ok=True)
    for sub in ("s0_slice", "runs_slice", "logs"):
        subprocess.run(
            [
                "rsync", "-az",
                "--exclude", "*.dcd",
                "--exclude", "*.nc",
                "--exclude", "*.chk",
                "--exclude", "*.xtc",
                "--exclude", "checkpoint.nc",
                "--exclude", "simulation.nc",
                "--exclude", "*.h5",
                f"{host}:{remote_root.rstrip('/')}/{sub}/",
                str(stage1_dir / sub) + "/",
            ],
            check=True,
        )


def parse_s0_stats(prod_dir: Path, s0_logs: list[Path]) -> dict[str, Any]:
    marker = json.loads((prod_dir / "production.complete.json").read_text(encoding="utf-8"))
    if marker.get("status") != "completed":
        raise RuntimeError(f"S0 run in {prod_dir} did not complete cleanly")

    stdout_candidates = [prod_dir / "production.stdout.log", *s0_logs]
    last_match: re.Match[str] | None = None
    for cand in stdout_candidates:
        if not cand.is_file():
            continue
        for line in cand.read_text(encoding="utf-8", errors="replace").splitlines():
            m = SAMPLER_RE.search(line)
            if m:
                last_match = m
        if last_match is not None:
            break
    if last_match is None:
        raise RuntimeError(f"Missing Production accepted_transitions line in {stdout_candidates}")

    acc = int(last_match.group("acc"))
    ins = int(last_match.group("ins"))
    dels = int(last_match.group("dels"))
    sw = int(last_match.group("sw"))
    wall_s = float(marker.get("wall_seconds", 0.0))
    return {
        "accepted_gcmc_moves": acc,
        "insertions": ins,
        "deletions": dels,
        "final_sphere_waters": sw,
        "moves_ge_50": 1 if acc >= 50 else 0,
        "wall_seconds": round(wall_s, 3),
    }


def draw_overlap_figure(slice_rows: list[dict[str, Any]], png_path: Path, commentary_path: Path) -> None:
    """Draw a Nature-compliant plot of min adjacent MBAR overlaps (zero canvas clutter)."""
    png_path.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    edge_order = [
        ("hsp90_cmpd_9__to__cmpd_7", "cmpd 9 -> cmpd 7"),
        ("hsp90_cmpd_12__to__cmpd_10", "cmpd 12 -> cmpd 10"),
        ("hsp90_cmpd_16__to__cmpd_17", "cmpd 16 -> cmpd 17"),
    ]
    modes = [
        ("unseeded_dry", "unseeded_dry", "#5D6D7E"),
        ("crystal_retained", "crystal_retained", "#2980B9"),
        ("gcmc_seeded", "gcmc_seeded", "#C0392B"),
    ]

    lookup = {(r["edge_id"], r["water_mode"]): r for r in slice_rows}
    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 110.0 / 25.4), dpi=300)
    x_centers = np.arange(len(edge_order), dtype=float)
    width = 0.24

    for m_idx, (mode_key, mode_label, color) in enumerate(modes):
        offsets = (m_idx - 1) * width
        vals = []
        for eid, _ in edge_order:
            row = lookup.get((eid, mode_key))
            val = float(row["min_adj_overlap"]) if row and row["min_adj_overlap"] != "" else 0.0
            vals.append(val)
        ax.bar(x_centers + offsets, vals, width=width * 0.9, color=color, edgecolor="black", linewidth=0.6, label=mode_label, zorder=3)

    ax.axhline(0.03, linestyle="--", color="#222222", linewidth=0.6, label="0.03 threshold", zorder=2)
    ax.set_xticks(x_centers)
    ax.set_xticklabels([lbl for _, lbl in edge_order])
    ax.set_xlabel("Perturbation edge (categorical)")
    ax.set_ylabel("Minimum adjacent MBAR overlap (1)")
    ax.set_ylim(0.0, max(0.20, max((float(r["min_adj_overlap"]) for r in slice_rows if r["min_adj_overlap"] != ""), default=0.18)) + 0.04)
    ax.legend(frameon=False, loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(png_path, dpi=300)
    plt.close(fig)

    commentary_path.write_text(
        "# Commentary: Minimum Adjacent MBAR Overlap Across 9 Stage-1 OpenFE Slice Tasks\n\n"
        "Hsp90 alpha (`hsp90_kung`, PDB `3RLP`), 9 Stage-1 OpenFE `RelativeHybridTopologyProtocol` tasks across "
        "3 perturbation edges and 3 hydration modes (`/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/data/slice_runs.csv`); "
        "one bar is one 11-window HREX RBFE task (minimum first off-diagonal MBAR state overlap across bound and free legs); "
        "no error bars are drawn because each bar shows the single-replicate overlap minimum of one Stage-1 validation task.\n\n"
        "- **X-axis groups (n = 3 edges)**: `cmpd 9 -> cmpd 7` (`labile`, ring breaking), "
        "`cmpd 12 -> cmpd 10` (`dewet_structural`), and `cmpd 16 -> cmpd 17` (`intact_structural`).\n"
        "- **Bar colours**: grey (`unseeded_dry`), blue (`crystal_retained`), red (`gcmc_seeded`).\n"
        "- **Dashed horizontal line**: pre-registered overlap floor (`0.03`).\n",
        encoding="utf-8",
    )


def main() -> None:
    opt = parse_args()
    out_dir = opt.out_dir.resolve()
    stage1_dir = out_dir / "stage1_pulled"
    if not opt.skip_rsync:
        sync_from_remote(opt.remote_host, opt.remote_root, stage1_dir)

    # 1. Extract 8-run calibrated S0 table
    s0_manifest = list(csv.DictReader(opt.s0_manifest.open(newline="", encoding="utf-8"), delimiter="\t"))
    s0_rows: list[dict[str, Any]] = []
    logs_dir = stage1_dir / "logs"
    for row in s0_manifest:
        task = row["task"]
        slug = row["slug"]
        rep = row["replicate"]
        prod_dir = stage1_dir / "s0_slice" / slug / f"rep{rep}" / "prod"
        task_logs = sorted(logs_dir.glob(f"*_{task}.out")) if logs_dir.is_dir() else []
        stats = parse_s0_stats(prod_dir, task_logs)
        s0_rows.append({
            "s0_run_id": row["s0_run_id"],
            "ligand_slug": slug,
            "replicate": int(rep),
            "eq_seed": int(row["eq_seed"]),
            "prod_seed": int(row["prod_seed"]),
            **stats,
        })

    with (out_dir / "s0_calibration.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(s0_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(s0_rows)

    # 2. Check all 9 OpenFE Stage-1 slice tasks via check_hsp90_openfe_run.py
    sys.path.insert(0, str(opt.checker.resolve().parent))
    from check_hsp90_openfe_run import check_run, load_json, parse_ddg

    expected_cfg_sha = hashlib.sha256(opt.slice_settings.read_bytes()).hexdigest()
    manifest_rows = list(csv.DictReader(opt.slice_manifest.open(newline="", encoding="utf-8"), delimiter="\t"))
    rng = np.random.default_rng(20261206)
    slice_rows: list[dict[str, Any]] = []
    for row in manifest_rows:
        run_dir = stage1_dir / "runs_slice" / row["water_mode"] / f"rep{row['replicate']}" / row["edge_id"]
        problems, _ = check_run(
            run_dir,
            expected_config_sha=expected_cfg_sha,
            expected_water_mode=row["water_mode"],
            expected_allow_ring_breaking=bool(int(row["allow_ring_breaking"])),
        )
        analysis = load_json(run_dir / "analysis.json") or {}
        ddg = parse_ddg(analysis)
        ddg_err = analysis.get("ddg_uncertainty_kcal_mol")
        b_ov = analysis.get("bound_adjacent_overlap_minimum")
        f_ov = analysis.get("free_adjacent_overlap_minimum")
        min_ov: float | None = None
        if b_ov is not None and f_ov is not None:
            fb, ff = float(b_ov), float(f_ov)
            if math.isfinite(fb) and math.isfinite(ff):
                min_ov = min(fb, ff)
        slice_rows.append({
            "task_id": int(row["task"]),
            "edge_id": row["edge_id"],
            "regime": row["regime"],
            "water_mode": row["water_mode"],
            "allow_ring_breaking": int(row["allow_ring_breaking"]),
            "accepted": 1 if not problems else 0,
            "calc_ddg_kcal": round(ddg, 6) if ddg is not None else "nan",
            "ddg_err_kcal": round(float(ddg_err), 6) if ddg_err is not None else "nan",
            "bound_adj_overlap_min": round(float(b_ov), 6) if b_ov is not None else "",
            "free_adj_overlap_min": round(float(f_ov), 6) if f_ov is not None else "",
            "min_adj_overlap": round(min_ov, 6) if min_ov is not None else "",
            "overlap_ge_0p03": 1 if (min_ov is not None and min_ov >= 0.03) else 0,
            "random_draw": float(rng.uniform(0.0, 1.0)),
            "problems": "; ".join(problems),
        })

    with (out_dir / "slice_runs.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(slice_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(slice_rows)

    draw_overlap_figure(
        slice_rows,
        opt.figure,
        opt.figure.with_suffix(".commentary.md"),
    )

    accepted_n = sum(r["accepted"] for r in slice_rows)
    ov_n = sum(r["overlap_ge_0p03"] for r in slice_rows)
    s0_pass = sum(r["moves_ge_50"] for r in s0_rows)
    print(
        f"Pulled Stage-1 OpenFE: S0 >=50 moves={s0_pass}/{len(s0_rows)}, "
        f"slice accepted={accepted_n}/{len(slice_rows)}, overlap>=0.03={ov_n}/{len(slice_rows)}"
    )
    if accepted_n != len(slice_rows):
        for r in slice_rows:
            if not r["accepted"]:
                print(f"  REFUSED task {r['task_id']}: {r['problems']}")


if __name__ == "__main__":
    main()
