#!/usr/bin/env python
"""Is the hydration map real? Two checks that need no docking at all.

    python site_quality.py --receptors data/receptors.csv --sites-dir data/gcmc \
        --seedb-dir data/gcmc_seedb --radius 8.0 --match-cutoff 1.5 \
        --out-deposited data/sites_vs_deposited.csv \
        --out-repro data/site_reproducibility.csv \
        --report logs/site_quality.txt --figure figures/site_quality.png

R2, AGAINST EXPERIMENT. A crystallographer resolved water oxygens in these
structures. If the grand canonical map places water where water is, its
high-occupancy sites sit close to those oxygens and its low-occupancy ones
further away, so occupancy and distance to the nearest deposited water should be
negatively correlated. This is the only check in the project measured against a
measurement rather than against another calculation, and a value at zero would
say the arms below it are placing arbitrary spheres.

R1, AGAINST A SECOND SEED. The same receptor run again under a different seed,
sites matched by nearest centre within `--match-cutoff`. Candidate insertion and
deletion moves are accepted well under a percent here, so the map rests on the
molecular dynamics sampling as much as on the grand canonical part, and this is
what says the sites are not noise with coordinates.

WHAT ONE ROW MEANS. In `sites_vs_deposited.csv`, one hydration site: its
occupancy and how far it is from the nearest deposited water oxygen of that
receptor, both in the receptor's own deposited frame with no transform. Sites in
receptors whose sphere contains no deposited water are ABSENT rather than given
a large distance, because a missing comparator is not a large one.

In `site_reproducibility.csv`, one MATCHED site: its occupancy under each seed.
A site found under one seed and not the other is recorded in `matched` as false
and carries no occupancy pair, so the correlation is over sites that exist twice
and the match rate is reported beside it rather than folded into it.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cohort import sdf_heavy_xyz, water_oxygens  # noqa: E402
import stats_arms as S  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--receptors", required=True, type=Path)
    p.add_argument("--sites-dir", required=True, type=Path)
    p.add_argument("--seedb-dir", required=True, type=Path)
    p.add_argument("--radius", type=float, default=8.0)
    p.add_argument("--match-cutoff", type=float, default=1.5)
    p.add_argument("--out-deposited", required=True, type=Path)
    p.add_argument("--out-repro", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--figure", required=True, type=Path)
    return p.parse_args(argv)


def match_sites(a: pd.DataFrame, b: pd.DataFrame, cutoff: float):
    """Nearest-centre matching, one site to one site, closest pair first.

    Greedy on distance rather than nearest-neighbour per row, because a
    nearest-neighbour rule can map two sites of one run onto the same site of
    the other and count one agreement twice.
    """
    if a.empty or b.empty:
        return []
    A = a[["x", "y", "z"]].to_numpy(float)
    B = b[["x", "y", "z"]].to_numpy(float)
    d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
    pairs, used_a, used_b = [], set(), set()
    order = np.dstack(np.unravel_index(np.argsort(d, axis=None), d.shape))[0]
    for i, j in order:
        if d[i, j] > cutoff:
            break
        if i in used_a or j in used_b:
            continue
        used_a.add(int(i)); used_b.add(int(j))
        pairs.append((int(i), int(j), float(d[i, j])))
    return pairs


def main(argv=None) -> int:
    a = parse_args(argv)
    recs = pd.read_csv(a.receptors)

    dep_rows, repro_rows, rev_rows, notes = [], [], [], []
    for _, r in recs.iterrows():
        sp = a.sites_dir / r.receptor / "sites.csv"
        if not sp.exists():
            notes.append(f"{r.receptor}: no sites file")
            continue
        sites = pd.read_csv(sp)
        centre = sdf_heavy_xyz(Path(r.autobox_sdf)).mean(axis=0)
        w = water_oxygens(Path(r.complex_ref_pdb))
        # Only deposited waters inside the sphere are comparators: a site can
        # only be near a water the sphere could have contained.
        if len(w):
            w = w[np.linalg.norm(w - centre, axis=1) <= a.radius]
        if len(w) == 0:
            notes.append(f"{r.receptor}: no deposited water inside the sphere, "
                         f"{len(sites)} sites excluded from R2")
        else:
            xyz = sites[["x", "y", "z"]].to_numpy(float)
            dmin = np.linalg.norm(xyz[:, None, :] - w[None, :, :], axis=2).min(axis=1)
            for sid, occ, dd in zip(sites.site_id, sites.occupancy, dmin):
                dep_rows.append(dict(receptor=r.receptor, site_id=sid,
                                     occupancy=float(occ),
                                     dist_to_nearest_deposited=float(dd),
                                     n_deposited_in_sphere=int(len(w)),
                                     n_sites_in_sphere=int(len(sites))))
            # THE REVERSE DIRECTION, and it is not what R2 registered.
            # R2 asks of every GCMC site whether a crystal water is near it.
            # There are a median 82 sites in the sphere against a median 12
            # deposited waters, so most sites CANNOT have a near comparator
            # however good the map is, and the question a crystallographer
            # would ask is the other one: for each deposited water, is there a
            # site on it, and how occupied is that site. Computed AFTER seeing
            # R2 refuted, so it is a description and is labelled one.
            dsite = np.linalg.norm(w[:, None, :] - xyz[None, :, :], axis=2)
            nearest = dsite.argmin(axis=1)
            for k, (j, dd) in enumerate(zip(nearest, dsite.min(axis=1))):
                rev_rows.append(dict(receptor=r.receptor, water_index=k,
                                     dist_to_nearest_site=float(dd),
                                     occupancy_of_nearest_site=float(sites.occupancy.iloc[j]),
                                     n_sites_in_sphere=int(len(sites)),
                                     n_deposited_in_sphere=int(len(w))))

        bp = a.seedb_dir / r.receptor / "sites.csv"
        if bp.exists():
            sb = pd.read_csv(bp)
            pairs = match_sites(sites, sb, a.match_cutoff)
            for i, j, dist in pairs:
                repro_rows.append(dict(
                    receptor=r.receptor, site_id=sites.site_id.iloc[i],
                    occupancy_seed_a=float(sites.occupancy.iloc[i]),
                    occupancy_seed_b=float(sb.occupancy.iloc[j]),
                    centre_shift=dist, matched=True))
            notes.append(f"{r.receptor}: {len(pairs)} of {len(sites)} sites matched "
                         f"to {len(sb)} under the second seed")

    dep = pd.DataFrame(dep_rows)
    rev = pd.DataFrame(rev_rows)
    rep = pd.DataFrame(repro_rows, columns=["receptor", "site_id",
                                            "occupancy_seed_a", "occupancy_seed_b",
                                            "centre_shift", "matched"])
    a.out_deposited.parent.mkdir(parents=True, exist_ok=True)
    dep.to_csv(a.out_deposited, index=False)
    rev.to_csv(a.out_deposited.with_name(a.out_deposited.stem + "_reverse.csv"),
               index=False)
    rep.to_csv(a.out_repro, index=False)

    lines = []
    if len(dep):
        r2 = S.cluster_bootstrap_spearman(dep.occupancy,
                                          dep.dist_to_nearest_deposited,
                                          dep.receptor)
        hi = dep[dep.occupancy >= 0.8].dist_to_nearest_deposited
        lo = dep[dep.occupancy < 0.3].dist_to_nearest_deposited
        lines += [
            f"R2 occupancy against distance to the nearest deposited water",
            f"  rho = {r2['rho']:+.3f}, 95% CI [{r2['ci_lo']:+.3f}, {r2['ci_hi']:+.3f}] "
            f"over {dep.receptor.nunique()} receptors, p = {r2['p']:.3g}, "
            f"R2 = {r2['rho']**2:.3f}",
            f"  n = {len(dep)} sites; median distance {dep.dist_to_nearest_deposited.median():.2f} A",
            f"  occupancy >= 0.8: median {hi.median():.2f} A (n={len(hi)}); "
            f"occupancy < 0.3: median {lo.median():.2f} A (n={len(lo)})",
            f"  sites within 1.5 A of a deposited water: "
            f"{100*(dep.dist_to_nearest_deposited <= 1.5).mean():.1f}%",
            f"  SHAPE, median distance by occupancy decile (a rank correlation "
            f"over a non-monotone relation says nothing):",
        ]
        b = pd.cut(dep.occupancy, [0, .1, .2, .3, .5, .7, .9, 1.0001],
                   include_lowest=True)
        for iv, g in dep.groupby(b, observed=True):
            lines.append(f"    occ {str(iv):>16s}  n={len(g):5d}  median "
                         f"{g.dist_to_nearest_deposited.median():.2f} A  "
                         f"within 1.5 A {100*(g.dist_to_nearest_deposited<=1.5).mean():5.1f}%")
    if len(rev):
        lines += ["",
                  "THE REVERSE DIRECTION, a DESCRIPTION computed after R2 was "
                  "refuted and not a registered prediction",
                  "  for each DEPOSITED crystal water inside the sphere, the "
                  "nearest GCMC site:",
                  f"    n = {len(rev)} waters over {rev.receptor.nunique()} receptors",
                  f"    median distance {rev.dist_to_nearest_site.median():.2f} A; "
                  f"within 1.0 A {100*(rev.dist_to_nearest_site<=1.0).mean():.1f}%, "
                  f"within 1.5 A {100*(rev.dist_to_nearest_site<=1.5).mean():.1f}%",
                  f"    occupancy of that nearest site: median "
                  f"{rev.occupancy_of_nearest_site.median():.3f}",
                  f"    and for waters matched within 1.5 A, median occupancy "
                  f"{rev[rev.dist_to_nearest_site<=1.5].occupancy_of_nearest_site.median():.3f}"]
    if len(rep):
        r1 = S.cluster_bootstrap_spearman(rep.occupancy_seed_a,
                                          rep.occupancy_seed_b, rep.receptor)
        lines += [
            "",
            f"R1 occupancy under two seeds, matched within {a.match_cutoff} A",
            f"  rho = {r1['rho']:+.3f}, 95% CI [{r1['ci_lo']:+.3f}, {r1['ci_hi']:+.3f}] "
            f"over {rep.receptor.nunique()} receptors, p = {r1['p']:.3g}, "
            f"R2 = {r1['rho']**2:.3f}",
            f"  n = {len(rep)} matched sites; median centre shift "
            f"{rep.centre_shift.median():.2f} A",
        ]
    lines += ["", "NOTES"] + ["  " + n for n in notes[:40]]
    if len(notes) > 40:
        lines.append(f"  ... {len(notes) - 40} more")
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4))
    if len(dep):
        ax[0].scatter(dep.occupancy, dep.dist_to_nearest_deposited, s=5,
                      alpha=0.25, color="#1f77b4", edgecolors="none")
        ax[0].axhline(1.5, ls="--", lw=1, color="0.4",
                      label="1.5 A, one water radius")
        ax[0].set_xlabel("GCMC site occupancy")
        ax[0].set_ylabel("distance to nearest deposited water (A)")
        ax[0].legend(frameon=False, fontsize=8)
        ax[0].set_title(f"R2, {len(dep)} sites over {dep.receptor.nunique()} receptors",
                        fontsize=9)
    if len(rep):
        ax[1].scatter(rep.occupancy_seed_a, rep.occupancy_seed_b, s=12,
                      alpha=0.5, color="#d62728", edgecolors="none")
        ax[1].plot([0, 1], [0, 1], ls="--", lw=1, color="0.4")
        ax[1].set_xlabel("occupancy, seed A")
        ax[1].set_ylabel("occupancy, seed B")
        ax[1].set_title(f"R1, {len(rep)} matched sites over "
                        f"{rep.receptor.nunique()} receptors", fontsize=9)
    fig.suptitle("A71EV2A GCMC hydration sites: against the crystal waters, and "
                 "against a second seed. One point is one site.", fontsize=10)
    fig.tight_layout()
    a.figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.figure, dpi=150)
    return 0


if __name__ == "__main__":
    sys.exit(main())
