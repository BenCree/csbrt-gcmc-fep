#!/usr/bin/env python3
"""Tables of the seeded FEP runs, from their own records, for claimcheck.

runs.csv, one row per (edge, replicate) in replicates.tsv, present or not:
  accepted            1 when cluster/check_seeded_run.py accepts the run (the
                      same function the cluster acceptance check calls)
  seed_readback_ok    1 when both legs record signature.seed equal to the
                      receipt and every ledger context read back the seed set
  protocol_ok         1 when both legs record gcmc false and the pinned config
  frame_ok            1 when preparation consumed the receipt's frame
  ddg_kcal_mol        dG_bound - dG_free, G(state_b) - G(state_a); blank if absent

edge_spread.csv, one row per edge whose three replicates are all accepted:
  range_new           max - min of the three ddG here (frame and seed vary)
  range_old           the same edge's range in the completed campaign (seed
                      varies, frame fixed), from gcmc_fep_scatter/data/edges.csv
  range_diff          range_new - range_old; positive means wider here
  distinct_seeds, distinct_frames   0/1 over the three replicates
  random_control      seeded uniform draw, one per edge

A figure is drawn by the same rule: per edge, range here against range in the
completed campaign, with y = x.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cluster"))
from check_seeded_run import CONFIG_SHA, check_ledger, check_run, load  # noqa: E402

SEED = 20261201


def run_rows(runs_root: Path, replicates: list[dict]) -> list[dict]:
    """Runs that have finished (an analysis.json exists). A run not started or
    still running is work not done, not a failure, so it has no row; a run that
    died is refused by the cluster acceptance check, which reads every task."""
    rows = []
    for rep in replicates:
        run_dir = runs_root / f"rep{rep['replicate']}" / rep["edge_id"]
        # ended.json is written by seeded_fep.sbatch with the task's exit status
        # (from 2026-12-02), so a run that died has a row and is refused.
        if not ((run_dir / "analysis.json").is_file() or (run_dir / "ended.json").is_file()):
            continue
        present = (run_dir / "receipt.json").is_file()
        problems, facts = check_run(run_dir) if present else (["no receipt"], {})
        receipt = load(run_dir / "receipt.json") or {}
        seed = receipt.get("run_seed")
        seed_ok, protocol_ok = 1, 1
        for leg in ("bound", "free"):
            marker = load(run_dir / leg / "fep_leg.complete.json") or {}
            sig = marker.get("signature", {})
            if sig.get("seed") != seed or check_ledger(run_dir / leg / "seed_ledger.jsonl", 11):
                seed_ok = 0
            if sig.get("gcmc") is not False or sig.get("config_sha256") != CONFIG_SHA or (
                    not sig):
                protocol_ok = 0
        prep = load(run_dir / "setup" / "fep_preparation.complete.json") or {}
        frame_ok = int(bool(receipt) and prep.get("signature", {}).get(
            "bound_input_coordinates_sha256") == receipt.get("bound_rst7_sha256"))
        rows.append({
            "run_id": f"{rep['edge_id']}_rep{rep['replicate']}",
            "edge_id": rep["edge_id"],
            "replicate": int(rep["replicate"]),
            "present": int(present),
            "accepted": int(present and not problems),
            "seed_readback_ok": int(present and seed_ok),
            "protocol_ok": int(present and protocol_ok),
            "frame_ok": frame_ok,
            "run_seed": rep["run_seed"],
            "frame_density_rep": rep["frame_density_rep"],
            "ddg_kcal_mol": "" if facts.get("ddg") is None else round(facts["ddg"], 4),
            "free_minimisation_fail_lines": failure_lines(run_dir / "free" / "log.txt"),
            "ptx_error_lines": (pattern_lines(run_dir / "bound" / "log.txt", PTX)
                                + pattern_lines(run_dir / "free" / "log.txt", PTX)),
            "refusal": "; ".join(problems)[:300],
        })
    return rows


def edge_rows(runs: list[dict], replicates: list[dict], old: dict[str, dict]) -> list[dict]:
    rng = np.random.default_rng(SEED)
    frames = {(r["edge_id"], int(r["replicate"])): r["bound_rst7_sha256"] for r in replicates}
    seeds = {(r["edge_id"], int(r["replicate"])): r["run_seed"] for r in replicates}
    by_edge: dict[str, list[dict]] = {}
    for row in runs:
        by_edge.setdefault(row["edge_id"], []).append(row)
    out = []
    for edge, rows in by_edge.items():
        draw = float(rng.uniform())
        if len(rows) != 3 or not all(r["accepted"] for r in rows) or edge not in old:
            continue
        values = [float(r["ddg_kcal_mol"]) for r in rows]
        range_new = max(values) - min(values)
        range_old = float(old[edge]["range_kcal_mol"])
        out.append({
            "edge_id": edge,
            "range_new": round(range_new, 4),
            "range_old": round(range_old, 4),
            "range_diff": round(range_new - range_old, 4),
            "ddg_new_mean": round(float(np.mean(values)), 4),
            "ddg_old_mean": round(float(np.mean([float(old[edge][f"ddg_rep{i}"])
                                                 for i in (1, 2, 3)])), 4),
            "distinct_seeds": int(len({seeds[(edge, i)] for i in (1, 2, 3)}) == 3),
            "distinct_frames": int(len({frames[(edge, i)] for i in (1, 2, 3)}) == 3),
            "random_control": round(draw, 6),
        })
    return out


def write(path: Path, rows: list[dict], header: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


RUN_HEADER = ["run_id", "edge_id", "replicate", "present", "accepted", "seed_readback_ok",
              "protocol_ok", "frame_ok", "run_seed", "frame_density_rep", "ddg_kcal_mol",
              "free_minimisation_fail_lines", "ptx_error_lines", "refusal"]
RERUN_HEADER = ["edge_id", "failure_classes", "n_accepted", "all_three_accepted",
                "distinct_seeds_and_frames",
                "free_leg_clean", "random_control"]

#: The discriminator METHODS_GATHERED_2026-12-01.md section e used for the S1/S2
#: free-leg failures: "Minimisation failed" lines and "satisfying the constraints".
MINIMISATION = ("Minimisation failed", "satisfying the constraints")
PTX = ("UNSUPPORTED_PTX", "PTX version")


def pattern_lines(path: Path, patterns: tuple[str, ...]) -> int:
    if not path.is_file():
        return 0
    return sum(1 for line in path.read_text(errors="replace").splitlines()
               if any(p in line for p in patterns))


def failure_lines(path: Path) -> int:
    """Minimisation-failure lines that are not the PTX error 222."""
    if not path.is_file():
        return 0
    return sum(1 for line in path.read_text(errors="replace").splitlines()
               if any(p in line for p in MINIMISATION) and "222" not in line)


def rerun_rows(runs: list[dict], rerun_edges: list[dict]) -> list[dict]:
    """One row per edge on the failed-edge rerun list whose three replicates
    have all finished. all_three_accepted is the claim; free_leg_clean says the
    S1/S2 failure mode did not recur."""
    rng = np.random.default_rng(SEED + 1)
    out = []
    for edge in rerun_edges:
        draw = float(rng.uniform())
        rows = [r for r in runs if r["edge_id"] == edge["edge"]]
        if len(rows) < 3:
            continue
        out.append({
            "edge_id": edge["edge"],
            "failure_classes": edge["failure_classes"],
            "n_accepted": sum(r["accepted"] for r in rows),
            "all_three_accepted": int(all(r["accepted"] for r in rows)),
            "distinct_seeds_and_frames": int(len({r["run_seed"] for r in rows}) == 3
                                             and len({r["frame_density_rep"] for r in rows}) == 3),
            "free_leg_clean": int(all(r["free_minimisation_fail_lines"] == 0 for r in rows)),
            "random_control": round(draw, 6),
        })
    return out
EDGE_HEADER = ["edge_id", "range_new", "range_old", "range_diff", "ddg_new_mean",
               "ddg_old_mean", "distinct_seeds", "distinct_frames", "random_control"]


def figure(edges: list[dict], path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mm = 1 / 25.4
    plt.rcParams.update({"font.size": 7, "font.family": "sans-serif",
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                         "ytick.major.width": 0.6})
    fig, ax = plt.subplots(figsize=(89 * mm, 80 * mm))
    x = [e["range_old"] for e in edges]
    y = [e["range_new"] for e in edges]
    top = max([1.0, *x, *y]) * 1.05
    ax.plot([0, top], [0, top], color="0.4", linewidth=0.6)
    ax.scatter(x, y, s=10, color="#0072B2", linewidths=0)
    ax.set_xlim(0, top)
    ax.set_ylim(0, top)
    ax.set_xlabel("Replicate range, one shared frame (kcal/mol)")
    ax.set_ylabel("Replicate range, one frame per replicate (kcal/mol)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
    path.with_suffix(".commentary.md").write_text(
        "# Replicate range with and without varied water\n\n"
        f"EV-A71 2A, {len(edges)} edges with all three seeded replicates accepted. "
        "One point is one edge. x is the range of the three ddG values of the "
        "completed campaign (one bound frame, unrecorded seeds); y is the range here "
        "(a different GCMC frame and a recorded seed per replicate). The line is "
        "y = x. No error bars: a range of three values has no interval of its own. "
        "Source: data/edge_spread.csv, written with this figure by the `run_tables` "
        "rule.\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--replicates", type=Path, required=True)
    parser.add_argument("--old-edges", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--rerun-edges", type=Path, required=True)
    opt = parser.parse_args()
    with opt.replicates.open(newline="") as handle:
        replicates = list(csv.DictReader(handle, delimiter="\t"))
    with opt.old_edges.open(newline="") as handle:
        old = {r["edge"]: r for r in csv.DictReader(handle)}
    with opt.rerun_edges.open(newline="") as handle:
        rerun_edges = list(csv.DictReader(handle))
    runs = run_rows(opt.runs, replicates)
    edges = edge_rows(runs, replicates, old)
    write(opt.out_dir / "runs.csv", runs, RUN_HEADER)
    write(opt.out_dir / "edge_spread.csv", edges, EDGE_HEADER)
    write(opt.out_dir / "rerun_results.csv", rerun_rows(runs, rerun_edges), RERUN_HEADER)
    figure(edges, opt.figure)
    print(f"runs {len(runs)}, present {sum(r['present'] for r in runs)}, accepted "
          f"{sum(r['accepted'] for r in runs)}, edges complete {len(edges)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
