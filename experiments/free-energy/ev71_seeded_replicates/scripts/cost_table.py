#!/usr/bin/env python3
"""Price the seeded campaign from what the earlier campaigns actually cost.

Cost is GPU-hours: each sacct array task's Elapsed (wall clock) times the GPUs it
was allocated (`gres/gpu` in AllocTRES), never a nanosecond count. Two protocols:

  5ns   moshe's fep-runs-rep{1,2,3}, the protocol this campaign repeats
  2.5ns /work/ben/fep_ab gcmc_off, the same pipeline at half the runtime

One edge-replicate can have several attempts (an array resubmitted after a
failure resumes from checkpoints). `gpu_hours_completed` is the wall time of the
attempt that completed; `gpu_hours_all_attempts` adds every attempt, failed ones
included, which is what was spent. Ada and 3090 cards run at different speeds, so
the GPU class of the completing node is kept on every row.

Outputs, one row per resampling unit (the edge):
  cost_edges_5ns.csv, cost_edges_2p5ns.csv   mean over that edge's replicates
  cost_tasks.csv                              every sacct task, for audit
  cost_summary.csv                            per protocol: mean per run with a
                                              bootstrap interval over edges and
                                              the projection to 51 edges x 3
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np

#: Job id -> (protocol, replicate). 5 ns ids from the edge-<job>_<task> log names in each fep-runs-rep*/_logs
#: directory on thira; 2.5 ns ids from /work/ben/fep_ab/runs/gcmc_off/rep*/arm.json.
JOBS = {
    "65970": ("5ns", 1), "66026": ("5ns", 1), "66049": ("5ns", 1),
    "66104": ("5ns", 2), "66117": ("5ns", 2), "66126": ("5ns", 2),
    "66135": ("5ns", 3),
    "78862": ("2.5ns", 1), "78868": ("2.5ns", 2), "78874": ("2.5ns", 3),
}
GPU_CLASS = {"k": "rtx4000ada", "l": "rtx4000ada", "h": "rtx3090", "i": "rtx3090",
             "j": "rtx4090", "m": "rtxpro4500", "g": "rtx2080ti"}
N_EDGES, N_REPLICATES = 51, 3
BOOT = 10000


def gpus(tres: str) -> int:
    match = re.search(r"gres/gpu(?::[^=,]+)?=(\d+)", tres)
    return int(match.group(1)) if match else 0


def parse_sacct(path: Path) -> list[dict]:
    rows = []
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="|"):
            job_id = row["JobID"]
            if "_" not in job_id or "[" in job_id:
                continue  # a pending range or a non-array record
            job, task = job_id.split("_", 1)
            if job not in JOBS:
                continue
            protocol, replicate = JOBS[job]
            n_gpu = gpus(row["AllocTRES"])
            hours = int(row["ElapsedRaw"]) / 3600.0
            node = row["NodeList"]
            rows.append({
                "protocol": protocol, "job": job, "replicate": replicate,
                "task": int(task), "state": row["State"].split()[0],
                "node": node, "gpu_class": GPU_CLASS.get(node[:1], "unknown"),
                "elapsed_h": round(hours, 4), "gpus": n_gpu,
                "gpu_hours": round(hours * n_gpu, 4),
            })
    return rows


def edge_map(manifest: Path) -> dict[int, str]:
    with manifest.open(newline="") as handle:
        return {int(r["edge_index"]): r["edge_id"]
                for r in csv.DictReader(handle, delimiter="\t")}


def per_edge(tasks: list[dict], edges: dict[int, str]) -> list[dict]:
    by_run: dict[tuple[str, int], list[dict]] = {}
    for t in tasks:
        edge = edges.get(t["task"])
        if edge is None:
            continue
        t["edge_id"] = edge
        by_run.setdefault((edge, t["replicate"]), []).append(t)
    out: dict[str, dict] = {}
    for (edge, _replicate), attempts in sorted(by_run.items()):
        done = [a for a in attempts if a["state"] == "COMPLETED"]
        row = out.setdefault(edge, {"edge_id": edge, "completed": [], "all": [],
                                    "ada": [], "n_attempts": 0})
        row["n_attempts"] += len(attempts)
        row["all"].append(sum(a["gpu_hours"] for a in attempts))
        if done:
            row["completed"].append(done[-1]["gpu_hours"])
            if done[-1]["gpu_class"] == "rtx4000ada":
                row["ada"].append(done[-1]["gpu_hours"])
    rows = []
    for edge, row in sorted(out.items()):
        if not row["completed"]:
            continue
        rows.append({
            "edge_id": edge,
            "n_replicates_completed": len(row["completed"]),
            "n_attempts": row["n_attempts"],
            "gpu_hours_completed": round(float(np.mean(row["completed"])), 4),
            "gpu_hours_all_attempts": round(float(np.mean(row["all"])), 4),
            "gpu_hours_completed_ada": (round(float(np.mean(row["ada"])), 4)
                                        if row["ada"] else ""),
        })
    return rows


def boot_mean(values: list[float], seed: int = 0) -> tuple[float, float, float]:
    v = np.asarray(values, dtype=float)
    rng = np.random.default_rng(seed)
    means = v[rng.integers(0, len(v), size=(BOOT, len(v)))].mean(axis=1)
    return float(v.mean()), float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def summary(protocol: str, rows: list[dict], tasks: list[dict]) -> list[dict]:
    out = []
    runs = N_EDGES * N_REPLICATES
    for column in ("gpu_hours_completed", "gpu_hours_all_attempts", "gpu_hours_completed_ada"):
        values = [float(r[column]) for r in rows if r[column] != ""]
        if len(values) < 3:
            out.append({"protocol": protocol, "quantity": column, "n_edges": len(values),
                        "mean_per_run": "", "ci_lo": "", "ci_hi": "", "median_per_run": "",
                        "projected_gpu_hours_153_runs": "", "proj_ci_lo": "", "proj_ci_hi": ""})
            continue
        mean, lo, hi = boot_mean(values)
        out.append({
            "protocol": protocol, "quantity": column, "n_edges": len(values),
            "mean_per_run": round(mean, 3), "ci_lo": round(lo, 3), "ci_hi": round(hi, 3),
            "median_per_run": round(float(np.median(values)), 3),
            "projected_gpu_hours_153_runs": round(mean * runs, 1),
            "proj_ci_lo": round(lo * runs, 1), "proj_ci_hi": round(hi * runs, 1),
        })
    failed = [t for t in tasks if t["protocol"] == protocol and t["state"] != "COMPLETED"]
    out.append({"protocol": protocol, "quantity": "gpu_hours_in_attempts_not_completed",
                "n_edges": len(failed), "mean_per_run": "", "ci_lo": "", "ci_hi": "",
                "median_per_run": "",
                "projected_gpu_hours_153_runs": round(sum(t["gpu_hours"] for t in failed), 2),
                "proj_ci_lo": "", "proj_ci_hi": ""})
    return out


def rerun_projection(summaries: list[dict], n_runs: int) -> list[dict]:
    """Mean GPU-hours per run, and its interval, times the number of rerun runs."""
    out = []
    for s in summaries:
        if s["mean_per_run"] == "":
            continue
        out.append({
            "protocol": s["protocol"], "quantity": s["quantity"], "n_runs": n_runs,
            "mean_per_run": s["mean_per_run"],
            "projected_gpu_hours": round(float(s["mean_per_run"]) * n_runs, 1),
            "proj_ci_lo": round(float(s["ci_lo"]) * n_runs, 1),
            "proj_ci_hi": round(float(s["ci_hi"]) * n_runs, 1),
        })
    return out


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--rerun-edges", type=Path,
                        help="rerun_edges.csv; the failed-edge rerun is priced at 3 runs per row")
    opt = parser.parse_args()
    tasks = (parse_sacct(opt.raw / "sacct" / "sacct_5ns.psv")
             + parse_sacct(opt.raw / "sacct" / "sacct_2.5ns.psv"))
    edges_5 = edge_map(opt.raw / "old" / "fep-runs-rep1_manifest.tsv")
    edges_25 = edge_map(opt.raw / "old" / "fep_ab_manifest.tsv")
    rows_5 = per_edge([t for t in tasks if t["protocol"] == "5ns"], edges_5)
    rows_25 = per_edge([t for t in tasks if t["protocol"] == "2.5ns"], edges_25)
    for t in tasks:
        t.setdefault("edge_id", "")
    write(opt.out_dir / "cost_tasks.csv", tasks)
    write(opt.out_dir / "cost_edges_5ns.csv", rows_5)
    write(opt.out_dir / "cost_edges_2p5ns.csv", rows_25)
    summaries = summary("5ns", rows_5, tasks) + summary("2.5ns", rows_25, tasks)
    write(opt.out_dir / "cost_summary.csv", summaries)
    if opt.rerun_edges:
        with opt.rerun_edges.open(newline="") as handle:
            n_runs = N_REPLICATES * sum(1 for _ in csv.DictReader(handle))
        write(opt.out_dir / "cost_rerun.csv", rerun_projection(summaries, n_runs))
    print(f"tasks {len(tasks)}, edges 5ns {len(rows_5)}, edges 2.5ns {len(rows_25)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
