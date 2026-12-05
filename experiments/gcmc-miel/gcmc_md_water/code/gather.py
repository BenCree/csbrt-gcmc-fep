"""Join the per-receptor analysis tables, apply the registered sign tests, draw.

Registered (context.toml), computed here because they are not correlations:
  S1  per receptor, median stay_fraction of pocket waters above that of bulk
      waters (the standard) in at least 10 of 15 receptors;
  S2  per receptor, median md_occupancy of sites at GCMC occupancy >= 0.5 above
      that of the random points in at least 12 of 15.
A receptor whose GCMC production drifted by more than 0.5 waters (the check's
UNSETTLED) is quarantined by name and enters neither test. Two-sided exact
binomial p over receptors, ties dropped. No mean over receptors is formed.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


def sign_p(w: int, l: int) -> float:
    n = w + l
    if n == 0:
        return float("nan")
    k = max(w, l)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", type=Path, required=True)
    ap.add_argument("--unsettled", default="", help="comma-separated receptors to quarantine")
    ap.add_argument("--sites", type=Path, required=True)
    ap.add_argument("--waters", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    ap.add_argument("--figure", type=Path, required=True)
    ap.add_argument("--figure-time", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    a = ap.parse_args()
    s = pd.concat([pd.read_csv(p) for p in sorted(a.analysis.glob("*_sites.csv"))])
    w = pd.concat([pd.read_csv(p) for p in sorted(a.analysis.glob("*_waters.csv"))])
    t = pd.concat([pd.read_csv(p) for p in sorted(a.analysis.glob("*_disp_time.csv"))])
    quarantine = [c for c in a.unsettled.split(",") if c]
    s.to_csv(a.sites, index=False)
    w.to_csv(a.waters, index=False)

    rows = []
    for code in sorted(set(s.receptor)):
        ss, ww = s[s.receptor == code], w[w.receptor == code]
        hi = ss[(ss.kind == "site") & (ss.gcmc_occupancy >= 0.5)].md_occupancy
        rnd = ss[ss.kind == "random"].md_occupancy
        rows.append(dict(receptor=code, quarantined=code in quarantine,
                         n_pocket=int((ww.set == "pocket").sum()), n_bulk=int((ww.set == "bulk").sum()),
                         stay_pocket=float(ww[ww.set == "pocket"].stay_fraction.median()),
                         stay_bulk=float(ww[ww.set == "bulk"].stay_fraction.median()),
                         rmsd_pocket_A=float(ww[ww.set == "pocket"].rmsd_A.median()),
                         rmsd_bulk_A=float(ww[ww.set == "bulk"].rmsd_A.median()),
                         n_sites_05=len(hi), md_occ_sites_05=float(hi.median()) if len(hi) else np.nan,
                         md_occ_random=float(rnd.median()) if len(rnd) else np.nan))
    per = pd.DataFrame(rows)
    use = per[~per.quarantined]
    s1w, s1l = int((use.stay_pocket > use.stay_bulk).sum()), int((use.stay_pocket < use.stay_bulk).sum())
    u2 = use.dropna(subset=["md_occ_sites_05", "md_occ_random"])
    s2w, s2l = int((u2.md_occ_sites_05 > u2.md_occ_random).sum()), int((u2.md_occ_sites_05 < u2.md_occ_random).sum())
    summary = dict(n_receptors=len(per), quarantined=quarantine,
                   S1=dict(pocket_above_bulk=s1w, below=s1l, n=len(use), p=sign_p(s1w, s1l),
                           registered="at least 10 of 15", holds=s1w >= 10),
                   S2=dict(sites_above_random=s2w, below=s2l, n=len(u2), p=sign_p(s2w, s2l),
                           registered="at least 12 of 15", holds=s2w >= 12),
                   per_receptor=per.to_dict(orient="records"))
    a.summary.write_text(json.dumps(summary, indent=1, default=float))
    lines = [f"{len(per)} receptors, quarantined (unsettled GCMC): {quarantine or 'none'}",
             f"S1 pocket waters stay longer than bulk: {s1w} above, {s1l} below of {len(use)} (p = {sign_p(s1w, s1l):.3g}); registered at least 10 of 15",
             f"S2 GCMC sites >= 0.5 more occupied in MD than random points: {s2w} above, {s2l} below of {len(u2)} (p = {sign_p(s2w, s2l):.3g}); registered at least 12 of 15"]
    for r in rows:
        lines.append(f"  {r['receptor']}: stay pocket {r['stay_pocket']:.2f} vs bulk {r['stay_bulk']:.2f}; "
                     f"RMSD pocket {r['rmsd_pocket_A']:.1f} vs bulk {r['rmsd_bulk_A']:.1f} A; "
                     f"MD occupancy of {r['n_sites_05']} sites >= 0.5: {r['md_occ_sites_05']:.2f} vs random {r['md_occ_random']:.2f}"
                     + (" [quarantined]" if r["quarantined"] else ""))
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    figures(s, w, t, per, a.figure, a.figure_time)
    return 0


def figures(s, w, t, per, path, path_time):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    codes = sorted(set(s.receptor))
    nc = min(5, len(codes)); nr = math.ceil(len(codes) / nc)
    fig, axes = plt.subplots(nr, nc, figsize=(3.4 * nc, 3.3 * nr), squeeze=False)
    for ax in axes.flat:
        ax.set_axis_off()
    for ax, code in zip(axes.flat, codes):
        ax.set_axis_on()
        ss = s[s.receptor == code]
        site, rnd = ss[ss.kind == "site"], ss[ss.kind == "random"]
        ax.scatter(site.gcmc_occupancy, site.md_occupancy, s=12, c="tab:blue", label="GCMC site")
        ax.scatter(np.full(len(rnd), -0.05), rnd.md_occupancy, s=8, c="0.6", marker="_", label="random point")
        ax.plot([0, 1], [0, 1], c="0.5", lw=0.7, ls="--")
        ax.set_xlim(-0.1, 1.05); ax.set_ylim(-0.05, 1.05)
        ax.set_title(code, fontsize=9)
        ax.set_xlabel("GCMC occupancy", fontsize=8); ax.set_ylabel("plain-MD occupancy", fontsize=8)
    axes.flat[0].legend(fontsize=7)
    fig.suptitle(f"PLA15, {len(codes)} receptors: does plain MD keep water on the GCMC sites? One point per site "
                 "(occupancy >= 0.2); grey dashes at x = -0.05 are random accessible points (control); "
                 "occupancy = water O within 1.4 A", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(path, dpi=130); plt.close(fig)

    fig, axes = plt.subplots(nr, nc, figsize=(3.4 * nc, 3.0 * nr), squeeze=False)
    for ax in axes.flat:
        ax.set_axis_off()
    for ax, code in zip(axes.flat, codes):
        ax.set_axis_on()
        tt = t[t.receptor == code]
        ax.plot((tt.frame + 1) * 0.01, tt.pocket_median_disp_A, c="tab:blue", label="pocket (GCMC-placed)")
        ax.plot((tt.frame + 1) * 0.01, tt.bulk_median_disp_A, c="0.5", label="bulk, 12-16 A (standard)")
        ax.axhline(1.4, c="k", lw=0.6, ls=":")
        ax.set_title(code, fontsize=9); ax.set_xlabel("MD time (ns)", fontsize=8)
        ax.set_ylabel("median O displacement (A)", fontsize=8)
    axes.flat[0].legend(fontsize=7)
    fig.suptitle(f"PLA15, {len(codes)} receptors: median displacement of each water from its position at the "
                 "end of GCMC, C-alpha superposed; dotted line 1.4 A", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(path_time, dpi=130); plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
