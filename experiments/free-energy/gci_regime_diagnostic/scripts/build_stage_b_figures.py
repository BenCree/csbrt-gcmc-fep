#!/usr/bin/env python3
"""Render Nature-compliant Stage B comparison figures and commentary files.

1. figures/stage_b_multi_receptor_isotherms.png + .commentary.md
   Compares <N(B)> across enclosed single-water (thrombin), enclosed multi-water
   (hsp90_kung, ev71_2a HS001 & HS005), and open-groove (taf12) sites.

2. figures/rex_vs_independent_hs001.png + .commentary.md
   Two-panel paired comparison on EV-A71 2A HS001:
     (a) <N(B)> titration curves for independent seeds 1 & 2 vs gci_rex.py
     (b) dF_bind(N) free energy profiles (raw vs isotonic vs gci_rex.py)
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Any, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CSBRT_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
if str(CSBRT_DIR) not in sys.path:
    sys.path.insert(0, str(CSBRT_DIR))

from gci_analyse import compute_df_bind, isotonic_non_decreasing  # noqa: E402

KT_300K = 0.5961619502868069
MU_HYD = -6.09


def _load_curve_from_windows_csv(path: Path, receptor_id: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    rows = []
    with path.open(newline="") as fh:
        for r in csv.DictReader(fh):
            if receptor_id is not None and r.get("receptor_id") != receptor_id:
                continue
            rows.append((float(r["b"]), float(r["mean_n"])))
    rows.sort(key=lambda t: t[0])
    return np.array([t[0] for t in rows]), np.array([t[1] for t in rows])


def _load_ev71_independent_curve(runs_dir: Path, eq_frac: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    import json

    pts = []
    for wdir in sorted(p for p in runs_dir.iterdir() if p.is_dir() and p.name.startswith("window_")):
        meta = json.loads((wdir / "ev71x7259a_titration.json").read_text())
        with (wdir / "ev71x7259a_titration.csv").open(newline="") as fh:
            occ = [float(r["sphere_waters"]) for r in csv.DictReader(fh)]
        n_tail = max(1, int(round(len(occ) * eq_frac)))
        pts.append((float(meta["target_b"]), float(np.mean(occ[-n_tail:]))))
    pts.sort(key=lambda t: t[0])
    return np.array([t[0] for t in pts]), np.array([t[1] for t in pts])


def _load_rex_curve(pairs_csv: Path) -> tuple[np.ndarray, np.ndarray]:
    with pairs_csv.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    bs = [float(rows[0]["b_lo"])] + [float(r["b_hi"]) for r in rows]
    ns = [float(rows[0]["rex_mean_n_lo"])] + [float(r["rex_mean_n_hi"]) for r in rows]
    return np.array(bs), np.array(ns)


def _df_curve(b_pts: np.ndarray, n_pts: np.ndarray, max_n: int = 4) -> tuple[list[int], list[float]]:
    iso = isotonic_non_decreasing(n_pts)
    ns = list(range(0, max_n + 1))
    dfs = [float(compute_df_bind(n, b_pts, iso, KT_300K, MU_HYD)[0]) for n in ns]
    return ns, dfs


def draw_multi_receptor_figure(
    *,
    stage_b_windows: Path,
    paros_hs005_windows: Path,
    rex_pairs_csv: Path,
    out_png: Path,
    out_md: Path,
) -> None:
    mm = 1.0 / 25.4
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 7,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
        }
    )
    fig, ax = plt.subplots(figsize=(183 * mm, 105 * mm), dpi=300)

    series = [
        ("thrombin (2ZFF, enclosed N*=1)", "#1b7837", "o", _load_curve_from_windows_csv(stage_b_windows, "thrombin")),
        ("hsp90_kung (3RLP, enclosed multi)", "#2166ac", "s", _load_curve_from_windows_csv(stage_b_windows, "hsp90_kung")),
        ("ev71_2a HS001 (B-exchange)", "#762a83", "D", _load_rex_curve(rex_pairs_csv)),
        ("ev71_2a HS005 (bridging site)", "#01665e", "v", _load_curve_from_windows_csv(paros_hs005_windows)),
        ("taf12 (5I1Q, open groove)", "#b2182b", "^", _load_curve_from_windows_csv(stage_b_windows, "taf12")),
    ]
    for label, color, marker, (bs, ns) in series:
        ax.plot(bs, ns, marker=marker, color=color, markersize=3.0, linewidth=0.8, label=label)

    ax.axhline(0.10, color="#7f7f7f", linestyle=":", linewidth=0.6)
    ax.set_xlabel("Adams value B (dimensionless)")
    ax.set_ylabel("Mean sphere occupancy (waters)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    out_md.write_text(
        "# Multi-receptor GCI titration isotherms across enclosed and open-groove regimes\n\n"
        "Cohort: 5 GCI sphere titrations across 4 independent protein targets (`thrombin` 2ZFF "
        "enclosed single-water site, `hsp90_kung` 3RLP enclosed multi-water site, `ev71_2a` x7259a "
        "buried site `HS001` via adjacent-B replica exchange and ligand-bridging site `HS005`, "
        "and `taf12` 5I1Q solvent-connected groove), each sampled over 36 Adams windows from B = -30 "
        "to -4 (1.0 ns per window, tail-half mean occupancy). Each marker is the mean water count "
        "in the 4.0 A sphere for one Adams window; no error bars are shown for visual clarity across "
        "five series. The grey dotted horizontal line marks the 0.10 water leak-check threshold.\n"
    )


def draw_rex_vs_independent_figure(
    *,
    ev71_runs_dir: Path,
    rex_pairs_csv: Path,
    out_png: Path,
    out_md: Path,
) -> None:
    mm = 1.0 / 25.4
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 7,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
        }
    )
    b1, n1 = _load_ev71_independent_curve(ev71_runs_dir)
    b2, n2 = _load_ev71_independent_curve(ev71_runs_dir / "seed2")
    br, nr = _load_rex_curve(rex_pairs_csv)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183 * mm, 88 * mm), dpi=300)

    for ax, tag in ((ax1, "a"), (ax2, "b")):
        ax.text(-0.14, 1.04, tag, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.minorticks_off()

    ax1.plot(b1, n1, "o-", color="#999999", markersize=2.6, linewidth=0.7, label="Independent seed 1 (5 ns)")
    ax1.plot(b2, n2, "s--", color="#4d4d4d", markersize=2.6, linewidth=0.7, label="Independent seed 2 (5 ns)")
    ax1.plot(br, nr, "D-", color="#2166ac", markersize=3.0, linewidth=0.9, label="B-exchange (1 ns)")
    ax1.axhline(0.10, color="#b2182b", linestyle=":", linewidth=0.6)
    ax1.set_xlabel("Adams value B (dimensionless)")
    ax1.set_ylabel("Mean sphere occupancy (waters)")
    ax1.legend(frameon=False, fontsize=7, loc="upper left")

    ns1, df1 = _df_curve(b1, n1)
    ns2, df2 = _df_curve(b2, n2)
    nsr, dfr = _df_curve(br, nr)
    ax2.plot(ns1, df1, "o-", color="#999999", markersize=3.0, linewidth=0.7, label="Independent seed 1 (isotonic)")
    ax2.plot(ns2, df2, "s--", color="#4d4d4d", markersize=3.0, linewidth=0.7, label="Independent seed 2 (isotonic)")
    ax2.plot(nsr, dfr, "D-", color="#2166ac", markersize=3.4, linewidth=0.9, label="B-exchange (isotonic)")
    ax2.axhline(0.0, color="#7f7f7f", linestyle=":", linewidth=0.6)
    ax2.set_xlabel("Bound waters N (waters)")
    ax2.set_ylabel("Binding free energy dF_bind (kcal/mol)")
    ax2.legend(frameon=False, fontsize=7, loc="lower left")

    fig.tight_layout(w_pad=2.0)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    out_md.write_text(
        "# Independent windows versus adjacent-B replica exchange on EV-A71 2A HS001\n\n"
        "System: EV-A71 2A x7259a buried hydration site HS001 (4.0 A sphere, 36 Adams windows "
        "from B = -30 to -4). Panel a shows tail-half mean occupancy <N(B)> for independent 5 ns "
        "sweeps (grey circles, seed 1; dark grey squares, seed 2) against 1.0 ns adjacent-B "
        "replica exchange (blue diamonds); the red dotted line marks 0.10 waters. Panel b shows "
        "the resulting isotonic-fitted Grand Canonical Integration binding free energy dF_bind(N) "
        "in kcal/mol from N = 0 to 4 waters; the grey dotted line marks dF_bind = 0. No error bars "
        "are plotted on individual points.\n"
    )


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage-b-windows", type=Path, required=True)
    ap.add_argument("--paros-hs005-windows", type=Path, required=True)
    ap.add_argument("--rex-pairs", type=Path, required=True)
    ap.add_argument("--ev71-runs-dir", type=Path, required=True)
    ap.add_argument("--fig-multi", type=Path, required=True)
    ap.add_argument("--md-multi", type=Path, required=True)
    ap.add_argument("--fig-rex", type=Path, required=True)
    ap.add_argument("--md-rex", type=Path, required=True)
    args = ap.parse_args(argv)

    draw_multi_receptor_figure(
        stage_b_windows=args.stage_b_windows,
        paros_hs005_windows=args.paros_hs005_windows,
        rex_pairs_csv=args.rex_pairs,
        out_png=args.fig_multi,
        out_md=args.md_multi,
    )
    draw_rex_vs_independent_figure(
        ev71_runs_dir=args.ev71_runs_dir,
        rex_pairs_csv=args.rex_pairs,
        out_png=args.fig_rex,
        out_md=args.md_rex,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
