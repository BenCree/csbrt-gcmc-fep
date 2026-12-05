#!/usr/bin/env python3
"""Build Stage B claimcheck CSV tables and titration figure for paros HS005 and thira 3-receptor slice."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LOW_B_TARGETS = (-30.0, -28.5, -27.0)
DROP_TOL = 0.10


def summarise_sweep_windows(
    runs_dir: Path,
    prefix: str,
    receptor_id: str,
    is_open_groove: int,
    equilibrated_fraction: float = 0.5,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    """Read 36 completed gci_window dirs under runs_dir and return window, low_b, pair, and summary rows."""
    win_dirs = sorted(p for p in runs_dir.iterdir() if p.is_dir() and p.name.startswith("window_"))
    if len(win_dirs) != 36:
        raise RuntimeError(f"{runs_dir}: expected 36 window_* dirs, found {len(win_dirs)}")

    win_rows: list[dict[str, Any]] = []
    for wdir in win_dirs:
        comp_path = wdir / "gci_window.complete.json"
        if not comp_path.is_file():
            raise FileNotFoundError(f"Missing {comp_path}")
        comp = json.loads(comp_path.read_text())
        if comp.get("status") != "completed":
            raise RuntimeError(f"{comp_path}: status != completed")
        details = comp.get("details")
        payload = details if isinstance(details, dict) else comp
        handoff = payload["handoff"]
        win_meta = payload["window"]
        tcsv = wdir / f"{prefix}_titration.csv"
        with tcsv.open(newline="") as fh:
            occ = [float(r["sphere_waters"]) for r in csv.DictReader(fh)]
        n_tail = max(1, int(round(len(occ) * equilibrated_fraction)))
        mean_n = float(np.mean(occ[-n_tail:]))
        target_b = float(win_meta["target_b"])
        adams_loch = float(win_meta["adams_value_from_loch"])
        min_ghost = int(win_meta["minimum_ghost_pool"])
        zero_wat = int(handoff["zero_interaction_waters"])
        valid_ok = 1 if (zero_wat == 0 and min_ghost > 0 and abs(adams_loch - target_b) <= 1e-5) else 0
        sig = comp.get("signature") if isinstance(comp.get("signature"), dict) else payload.get("signature")
        if isinstance(sig, dict) and "window_index" in sig:
            widx = int(sig["window_index"])
        elif "window_index" in win_meta:
            widx = int(win_meta["window_index"])
        else:
            widx = int(wdir.name.split("_")[-1])
        win_rows.append(
            {
                "window_uid": f"{receptor_id}_w{widx:02d}",
                "window": f"window_{widx:02d}",
                "receptor_id": receptor_id,
                "is_open_groove": is_open_groove,
                "b": f"{target_b:g}",
                "target_b": target_b,
                "mean_n": f"{mean_n:.6f}",
                "mean_n_val": mean_n,
                "min_ghost_pool": min_ghost,
                "window_valid_ok": valid_ok,
            }
        )

    win_rows.sort(key=lambda r: r["target_b"])
    low_b_rows = [
        {k: v for k, v in r.items() if k not in ("target_b", "mean_n_val")}
        for r in win_rows
        if any(abs(r["target_b"] - lb) < 0.05 for lb in LOW_B_TARGETS)
    ]
    pair_rows: list[dict[str, Any]] = []
    for i in range(len(win_rows) - 1):
        lo, hi = win_rows[i], win_rows[i + 1]
        delta = hi["mean_n_val"] - lo["mean_n_val"]
        pair_rows.append(
            {
                "pair": f"{lo['window']}_to_{hi['window']}",
                "receptor_id": receptor_id,
                "b_lo": lo["b"],
                "b_hi": hi["b"],
                "delta_n": f"{delta:.6f}",
                "monotone_ok": 1 if delta >= -DROP_TOL else 0,
            }
        )

    clean_wins = [{k: v for k, v in r.items() if k not in ("target_b", "mean_n_val")} for r in win_rows]
    low_b_mean = float(np.mean([float(r["mean_n"]) for r in low_b_rows]))
    min_ghost_all = min(int(r["min_ghost_pool"]) for r in win_rows)
    all_valid = 1 if all(int(r["window_valid_ok"]) == 1 for r in win_rows) else 0
    monotone_frac = float(np.mean([int(r["monotone_ok"]) for r in pair_rows]))
    summary = {
        "receptor_id": receptor_id,
        "is_open_groove": is_open_groove,
        "n_windows": len(win_rows),
        "low_b_mean_n": f"{low_b_mean:.6f}",
        "min_ghost_pool": min_ghost_all,
        "monotone_pair_frac": f"{monotone_frac:.6f}",
        "all_36_valid_ok": all_valid,
    }
    return clean_wins, low_b_rows, pair_rows, summary


def write_csv(path: Path, fieldnames: Sequence[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def draw_paros_hs005_fig(win_rows: list[dict[str, Any]], out_png: Path, out_md: Path) -> None:
    mm = 1.0 / 25.4
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6}
    )
    bs = [float(r["b"]) for r in win_rows]
    ns = [float(r["mean_n"]) for r in win_rows]
    fig, ax = plt.subplots(figsize=(183 * mm, 90 * mm), dpi=300)
    ax.plot(bs, ns, "o-", color="#2166ac", markersize=3.2, linewidth=0.8)
    ax.axhline(0.1, color="#8a8a8a", linestyle=":", linewidth=0.6)
    ax.set_xlabel("Adams value B (dimensionless)")
    ax.set_ylabel("Mean sphere occupancy (waters)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    out_md.write_text(
        "# GCI titration curve for EV-A71 2A x7259a ligand-bridging site HS005\n\n"
        "System: EV-A71 2A x7259a, 4.0 A sphere centred on HS005 across 36 Adams windows "
        "(-30 to -4, 1.0 ns per window on paros OpenCL). Each blue circle shows the tail-half "
        "mean water occupancy over the final 63 cycles. The grey dotted horizontal line marks "
        "the 0.1 water leak-check bound.\n"
    )


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("paros_hs005", "thira_slice", "rex_hs001"), required=True)
    ap.add_argument("--runs-dir", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--fig", type=Path, default=None)
    ap.add_argument("--commentary", type=Path, default=None)
    args = ap.parse_args(argv)

    if args.mode == "rex_hs001":
        win_dirs = sorted(p for p in args.runs_dir.iterdir() if p.is_dir() and p.name.startswith("window_"))
        if len(win_dirs) != 36:
            raise RuntimeError(f"{args.runs_dir}: expected 36 window_* dirs, found {len(win_dirs)}")
        pts = []
        for wdir in win_dirs:
            meta = json.loads((wdir / "ev71rex_titration.json").read_text())
            with (wdir / "ev71rex_titration.csv").open(newline="") as fh:
                occ = [float(r["sphere_waters"]) for r in csv.DictReader(fh)]
            n_tail = max(1, int(round(len(occ) * 0.5)))
            pts.append((float(meta["target_b"]), float(np.mean(occ[-n_tail:])), int(meta["window_index"])))
        pts.sort(key=lambda t: t[0])
        pair_rows = []
        for i in range(len(pts) - 1):
            b0, n0, w0 = pts[i]
            b1, n1, w1 = pts[i + 1]
            delta = n1 - n0
            pair_rows.append(
                {
                    "pair": f"window_{w0:02d}_to_window_{w1:02d}",
                    "b_lo": f"{b0:g}",
                    "b_hi": f"{b1:g}",
                    "rex_mean_n_lo": f"{n0:.6f}",
                    "rex_mean_n_hi": f"{n1:.6f}",
                    "delta_n": f"{delta:.6f}",
                    "rex_monotone_ok": 1 if delta >= -DROP_TOL else 0,
                }
            )
        write_csv(
            args.outdir / "rex_vs_indep_pairs.csv",
            ["pair", "b_lo", "b_hi", "rex_mean_n_lo", "rex_mean_n_hi", "delta_n", "rex_monotone_ok"],
            pair_rows,
        )
        return 0

    if args.mode == "paros_hs005":
        wins, low_b, pairs, _ = summarise_sweep_windows(args.runs_dir, "ev71hs005", "ev71_2a", 0)
        write_csv(
            args.outdir / "paros_hs005_windows.csv",
            ["window_uid", "window", "receptor_id", "is_open_groove", "b", "mean_n", "min_ghost_pool", "window_valid_ok"],
            wins,
        )
        write_csv(
            args.outdir / "paros_hs005_low_b.csv",
            ["window_uid", "window", "receptor_id", "is_open_groove", "b", "mean_n", "min_ghost_pool", "window_valid_ok"],
            low_b,
        )
        write_csv(
            args.outdir / "paros_hs005_pairs.csv",
            ["pair", "receptor_id", "b_lo", "b_hi", "delta_n", "monotone_ok"],
            pairs,
        )
        if args.fig and args.commentary:
            draw_paros_hs005_fig(wins, args.fig, args.commentary)
    else:
        specs = [("thrombin", 0), ("hsp90_kung", 0), ("taf12", 1)]
        all_wins, all_low, slice_rows = [], [], []
        for rec, is_open in specs:
            wins, low_b, _, summary = summarise_sweep_windows(
                args.runs_dir / rec, f"GCI_{rec}", rec, is_open
            )
            all_wins.extend(wins)
            all_low.extend(low_b)
            slice_rows.append(summary)
        write_csv(
            args.outdir / "stage_b_slice.csv",
            ["receptor_id", "is_open_groove", "n_windows", "low_b_mean_n", "min_ghost_pool", "monotone_pair_frac", "all_36_valid_ok"],
            slice_rows,
        )
        write_csv(
            args.outdir / "stage_b_windows.csv",
            ["window_uid", "window", "receptor_id", "is_open_groove", "b", "mean_n", "min_ghost_pool", "window_valid_ok"],
            all_wins,
        )
        write_csv(
            args.outdir / "stage_b_low_b.csv",
            ["window_uid", "window", "receptor_id", "is_open_groove", "b", "mean_n", "min_ghost_pool", "window_valid_ok"],
            all_low,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
