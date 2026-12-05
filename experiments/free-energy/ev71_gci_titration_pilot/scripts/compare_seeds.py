#!/usr/bin/env python
"""compare_seeds.py: put the two seeds of the HS001 titration side by side.

Reads data/windows.csv (first seed) and data/seed2/windows.csv (second seed),
matches them on the Adams value, and writes:
  - data/seed_windows.csv   one row per window: both tail means, their
                            difference, their mean, a fixed-seed permutation of
                            the second-seed column (the random control) and a
                            constant column (the degenerate control)
  - data/pairs_pooled.csv   one row per adjacent pair on the two-seed mean
  - figures/seed_agreement.png + .commentary.md   seed 2 against seed 1, y = x

Nothing is averaged across windows here. The unit is the window.
"""
from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DROP_TOL = 0.1
SHUFFLE_SEED = 20261204


def read_windows(path: Path) -> dict[float, float]:
    """Adams value -> tail-mean water count."""
    with path.open(newline="") as fh:
        return {float(r["b"]): float(r["tail_mean_n"]) for r in csv.DictReader(fh)}


def build(seed1: dict[float, float], seed2: dict[float, float]) -> tuple[list[dict], list[dict]]:
    if set(seed1) != set(seed2):
        missing = sorted(set(seed1) ^ set(seed2))
        raise ValueError(f"the two seeds do not cover the same Adams values: {missing}")
    bs = sorted(seed1)
    shuffled = [seed2[b] for b in bs]
    random.Random(SHUFFLE_SEED).shuffle(shuffled)
    windows = []
    for b, sh in zip(bs, shuffled):
        s1, s2 = seed1[b], seed2[b]
        windows.append({
            "window": f"b_{b:g}",
            "b": f"{b:g}",
            "tail_mean_n_s1": f"{s1:.6f}",
            "tail_mean_n_s2": f"{s2:.6f}",
            "tail_mean_n_s2_shuffled": f"{sh:.6f}",
            "diff_s2_minus_s1": f"{s2 - s1:.6f}",
            "pooled_mean_n": f"{(s1 + s2) / 2:.6f}",
            "const_one": "1",
        })
    pairs = []
    for lo, hi in zip(windows, windows[1:]):
        delta = float(hi["pooled_mean_n"]) - float(lo["pooled_mean_n"])
        pairs.append({
            "pair": f"{lo['window']}_to_{hi['window']}",
            "b_lo": lo["b"],
            "b_hi": hi["b"],
            "delta_n": f"{delta:.6f}",
            "monotone_ok": "1" if delta >= -DROP_TOL else "0",
        })
    return windows, pairs


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def draw(windows: list[dict], out_png: Path, out_md: Path) -> None:
    x = [float(r["tail_mean_n_s1"]) for r in windows]
    y = [float(r["tail_mean_n_s2"]) for r in windows]
    top = max(x + y) * 1.05 or 1.0
    fig, ax = plt.subplots(figsize=(183 / 25.4, 120 / 25.4), dpi=300)
    ax.plot([0, top], [0, top], color="0.4", lw=0.6)
    ax.scatter(x, y, s=10, color="#0072B2", linewidths=0)
    ax.set_xlabel("Water count in sphere, first seed (waters)", fontsize=7)
    ax.set_ylabel("Water count in sphere, second seed (waters)", fontsize=7)
    ax.tick_params(labelsize=7, width=0.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.5)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png)
    plt.close(fig)
    out_md.write_text(
        "# Two seeds of the HS001 titration, window by window\n\n"
        f"System: EV-A71 2A x7259a, 4 A sphere centred on hydration site HS001, {len(windows)} "
        "Adams windows from B = -30 to -4. One point is one window: its tail-mean water count "
        "(625 cycles, first 125 discarded) from the second seed against the first. The two sweeps "
        "differ only in the random seed and start from the same equilibrated structure. The grey "
        "line is y = x. No error bars are drawn: each point is one run per seed.\n"
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed1", required=True)
    ap.add_argument("--seed2", required=True)
    ap.add_argument("--windows-out", required=True)
    ap.add_argument("--pairs-out", required=True)
    ap.add_argument("--fig-out", required=True)
    ap.add_argument("--commentary-out", required=True)
    a = ap.parse_args(argv)
    windows, pairs = build(read_windows(Path(a.seed1)), read_windows(Path(a.seed2)))
    write_csv(Path(a.windows_out), windows)
    write_csv(Path(a.pairs_out), pairs)
    draw(windows, Path(a.fig_out), Path(a.commentary_out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
