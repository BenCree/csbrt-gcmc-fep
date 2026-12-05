#!/usr/bin/env python
"""build_tables.py: build the four claimcheck tables and the titration figure for ev71_gci_titration_pilot.

Reads the 36 completed window directories under --runs-dir, discards the first 125 cycles (20% of 625),
averages sphere_waters over 5 blocks of 100 cycles per window, and writes:
  - data/blocks.csv
  - data/blocks_low_b.csv
  - data/windows.csv
  - data/pairs.csv
  - figures/gci_titration.png + figures/gci_titration.commentary.md
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DISCARD_CYCLES = 125
BLOCK_SIZE = 100
N_BLOCKS = 5
LOW_B_VALUES = (-30.0, -28.5, -27.0)
BEQUIL_NEAREST = -8.5
BEQUIL_THEORY = -8.04
DROP_TOL = 0.1


def summarise_window(titration_csv: Path, complete_json: Path) -> dict:
    meta = json.loads(complete_json.read_text())
    if meta.get("status") != "completed":
        raise ValueError(f"{complete_json} status is not completed: {meta.get('status')}")
    target_b = float(meta["window"]["target_b"])
    win_idx = int(meta["signature"]["window_index"])
    waters = []
    with titration_csv.open(newline="") as fh:
        for row in csv.DictReader(fh):
            waters.append(float(row["sphere_waters"]))
    expected = DISCARD_CYCLES + BLOCK_SIZE * N_BLOCKS
    if len(waters) != expected:
        raise ValueError(f"{titration_csv} has {len(waters)} rows, expected {expected}")
    tail = waters[DISCARD_CYCLES:]
    block_means = [
        statistics.fmean(tail[i * BLOCK_SIZE : (i + 1) * BLOCK_SIZE])
        for i in range(N_BLOCKS)
    ]
    tail_mean = statistics.fmean(block_means)
    block_sd = statistics.stdev(block_means) if len(block_means) > 1 else 0.0
    return {
        "window": f"window_{win_idx:02d}",
        "window_index": win_idx,
        "b": target_b,
        "block_means": block_means,
        "tail_mean_n": tail_mean,
        "block_sd": block_sd,
    }


def build_rows(summaries: list[dict]) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    ordered = sorted(summaries, key=lambda d: d["b"])
    blocks, blocks_low_b, windows, pairs = [], [], [], []
    for s in ordered:
        w = s["window"]
        b = s["b"]
        is_bequil = math.isclose(b, BEQUIL_NEAREST, abs_tol=1e-6)
        is_low_b = any(math.isclose(b, lb, abs_tol=1e-6) for lb in LOW_B_VALUES)
        for bi, bm in enumerate(s["block_means"], start=1):
            bid = f"{w}_b{bi}"
            row = {
                "block": bid,
                "window": w,
                "b": f"{b:g}",
                "block_index": bi,
                "mean_n": f"{bm:.6f}",
                "at_bequil_present": ("1" if bm >= 1.0 else "0") if is_bequil else "",
            }
            blocks.append(row)
            if is_low_b:
                blocks_low_b.append({
                    "block": bid,
                    "window": w,
                    "b": f"{b:g}",
                    "block_index": bi,
                    "mean_n": f"{bm:.6f}",
                })
        windows.append({
            "window": w,
            "b": f"{b:g}",
            "tail_mean_n": f"{s['tail_mean_n']:.6f}",
            "block_sd": f"{s['block_sd']:.6f}",
            "const_one": "1",
        })
    for i in range(len(ordered) - 1):
        lo, hi = ordered[i], ordered[i + 1]
        delta = hi["tail_mean_n"] - lo["tail_mean_n"]
        pairs.append({
            "pair": f"{lo['window']}_to_{hi['window']}",
            "window_lo": lo["window"],
            "window_hi": hi["window"],
            "b_lo": f"{lo['b']:g}",
            "b_hi": f"{hi['b']:g}",
            "delta_n": f"{delta:.6f}",
            "monotone_ok": "1" if delta >= -DROP_TOL else "0",
        })
    return blocks, blocks_low_b, windows, pairs


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def draw_figure(windows: list[dict], out_png: Path, out_md: Path) -> None:
    bs = [float(r["b"]) for r in windows]
    ys = [float(r["tail_mean_n"]) for r in windows]
    es = [float(r["block_sd"]) for r in windows]

    mm = 1 / 25.4
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    })
    fig, ax = plt.subplots(figsize=(183 * mm, 82 * mm), dpi=300)
    ax.errorbar(
        bs, ys, yerr=es, fmt="o-", color="#111987", ecolor="#5A607F",
        markersize=3.2, linewidth=0.8, elinewidth=0.6, capsize=1.8,
    )
    ax.axvline(BEQUIL_THEORY, color="#C0392B", linestyle="--", linewidth=0.7)
    ax.axhline(0.1, color="#8a8a8a", linestyle=":", linewidth=0.6)
    ax.set_xlabel("Adams value B (dimensionless)")
    ax.set_ylabel("Mean sphere occupancy (waters)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(min(bs) - 0.8, max(bs) + 0.8)
    ax.set_ylim(-0.15, max(y + e for y, e in zip(ys, es)) + 0.25)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    out_md.write_text(
        "# GCI titration curve for HS001 of EV-A71 2A x7259a\n\n"
        "System: EV-A71 2A x7259a, 4 Å sphere centred on buried water site HS001 "
        "(36 Adams windows from B = -30 to -4, 625 cycles per window, first 125 cycles discarded). "
        "Each blue point is the mean water count over 5 blocks of 100 cycles; error bars show "
        "the standard deviation across those 5 blocks. The red dashed vertical line marks "
        "B_equil = -8.04. The grey dotted horizontal line marks the 0.1 water leak-check bound.\n"
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs-dir", required=True)
    ap.add_argument("--prefix", default="ev71x7259a")
    ap.add_argument("--blocks-out", required=True)
    ap.add_argument("--blocks-low-b-out", required=True)
    ap.add_argument("--windows-out", required=True)
    ap.add_argument("--pairs-out", required=True)
    ap.add_argument("--fig-out", required=True)
    ap.add_argument("--commentary-out", required=True)
    a = ap.parse_args(argv)

    runs_dir = Path(a.runs_dir)
    summaries = []
    for wdir in sorted(runs_dir.glob("window_*")):
        comp = wdir / "gci_window.complete.json"
        tcsv = wdir / f"{a.prefix}_titration.csv"
        if comp.is_file() and tcsv.is_file():
            summaries.append(summarise_window(tcsv, comp))
    if len(summaries) != 36:
        raise RuntimeError(f"Expected 36 completed windows under {runs_dir}, found {len(summaries)}")

    blocks, blocks_low_b, windows, pairs = build_rows(summaries)
    write_csv(Path(a.blocks_out), ["block", "window", "b", "block_index", "mean_n", "at_bequil_present"], blocks)
    write_csv(Path(a.blocks_low_b_out), ["block", "window", "b", "block_index", "mean_n"], blocks_low_b)
    write_csv(Path(a.windows_out), ["window", "b", "tail_mean_n", "block_sd", "const_one"], windows)
    write_csv(Path(a.pairs_out), ["pair", "window_lo", "window_hi", "b_lo", "b_hi", "delta_n", "monotone_ok"], pairs)
    draw_figure(windows, Path(a.fig_out), Path(a.commentary_out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
