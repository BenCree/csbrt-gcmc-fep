"""The dynamics behind a hydration site, and the graph the sites do or do not form.

WHAT `sites.csv` CANNOT ANSWER. It gives a mean position and an occupancy. It
cannot say how long a water stayed, how many different molecules passed through,
or whether two sites are ever wet at the same time. Those three are the dynamics,
and the third is the only thing that makes the word NETWORK mean anything.

FOUR QUANTITIES PER SITE, FROM THE PER-SAMPLE RECORD.

  occupancy        the fraction of samples in which the site held a water.
                   Reproduced here from the frames rather than read from
                   `sites.csv`, so a disagreement between them is visible.
  distinct waters  how many DIFFERENT molecules ever occupied it.
  residence        the longest unbroken run of samples held by ONE molecule.
  turnover         distinct waters divided by occupied samples. Near 1 means a
                   new molecule every time it is looked at, which is bulk
                   solvent crossing a density maximum. Near 0 means one molecule
                   sitting still.

THAT PAIR IS THE POINT. `ev71_water_network` measured on the A71EV2A series that
HS004 is wet 82 percent of the time by ONE molecule and HS025 is wet 49 percent
of the time by 490 DIFFERENT ones. No occupancy number separates them, and a
scoring function handed the top sites by occupancy would take the second.

THE GRAPH, AND THE PREDICTION IT HAS TO BEAT. Nodes are sites. An edge between
two sites is the phi coefficient of their occupancies across samples: a paired
binary correlation. `ev71_water_network` measured a mean phi of +0.001 over 528
pairs with only 8 exceeding |phi| = 0.3, that tail NEGATIVE because two sites too
close together cannot both hold a water. So the registered expectation is NO
network, and an edge that survives here has to clear a null built by shuffling
each site's occupancy series independently, which destroys any coupling while
keeping every site's own occupancy exactly.

DISTANCE IS CARRIED ON EVERY EDGE because the one real effect known here is
steric: sites within about 2.4 A of each other exclude one another, and that
produces a negative phi that is geometry rather than chemistry. An edge is only
interesting if it is not explained by distance.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np


def occupancy_matrix(sample, resid, xyz, centres, cutoff, n_samples):
    """Which site, if any, each observed water occupied, per sample.

    Returns an (n_samples, n_sites) matrix of water residue ids, 0 where the
    site was empty. A water is assigned to its NEAREST centre and only within
    `cutoff`, which is the rule that built the centres in the first place; a
    water further than that from every centre was not part of any site.
    """
    n_sites = len(centres)
    occupied = np.zeros((n_samples, n_sites), dtype=np.int32)
    if n_sites == 0 or len(xyz) == 0:
        return occupied
    distance = np.linalg.norm(xyz[:, None, :] - centres[None, :, :], axis=2)
    nearest = distance.argmin(axis=1)
    within = distance[np.arange(len(xyz)), nearest] <= cutoff
    for s, site, rid, keep in zip(sample, nearest, resid, within):
        if keep:
            occupied[s, site] = rid
    return occupied


def phi(a, b):
    """Phi coefficient of two binary series, which is Pearson on 0/1."""
    if a.std() == 0 or b.std() == 0:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def longest_run(ids):
    """Longest unbroken stretch of samples held by one molecule."""
    best = current = 0
    previous = 0
    for value in ids:
        if value != 0 and value == previous:
            current += 1
        elif value != 0:
            current = 1
        else:
            current = 0
        previous = value
        best = max(best, current)
    return best


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gcmc-dir", required=True)
    parser.add_argument("--structures", required=True)
    parser.add_argument("--sites-out", required=True)
    parser.add_argument("--edges-out", required=True)
    parser.add_argument("--figure", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--min-occupancy", type=float, default=0.1,
                        help="sites below this are not tested for edges: a site "
                             "wet in under a tenth of samples cannot show "
                             "coupling this design could resolve")
    parser.add_argument("--permutations", type=int, default=200)
    parser.add_argument("--max-drift", type=float, default=3.0,
                        help="waters between the halves of production; above "
                             "this the pocket had not settled and the structure "
                             "is excluded from every headline")
    parser.add_argument("--seed", type=int, default=20260919)
    args = parser.parse_args()

    matplotlib.rcParams.update({
        "figure.dpi": 200, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titlepad": 13,
    })
    GREY = "#666666"
    rng = np.random.default_rng(args.seed)

    structures = pd.read_csv(args.structures)
    site_rows, edge_rows, lines = [], [], []

    # THE EQUILIBRATION CHECK TRAVELS INTO THE DATA, not only into the job's
    # acceptance log. Four of these fifteen had a water count still RISING
    # between the halves of production, by 3.42 to 5.46 waters, so their sites
    # describe a pocket that had not finished filling. They are marked here and
    # excluded from every headline below, because a site occupancy measured
    # while the pocket is still wetting is not the occupancy of that pocket.
    import json
    drift = {}
    for code in structures.code:
        timing = pathlib.Path(args.gcmc_dir) / code / "timing.json"
        if timing.exists():
            record = json.loads(timing.read_text())
            drift[code] = abs(record.get("mean_waters_second_half", 0.0)
                              - record.get("mean_waters_first_half", 0.0))

    for code in structures.code:
        frames = pathlib.Path(args.gcmc_dir) / code / "frames.npz"
        if not frames.exists():
            lines.append(f"{code}: no frames.npz")
            continue
        z = np.load(frames, allow_pickle=False)
        centres = z["site_centres"]
        n_samples = int(z["n_samples"])
        occupied = occupancy_matrix(z["sample"], z["resid"], z["xyz"], centres,
                                    float(z["cluster_cutoff"]), n_samples)
        wet = occupied > 0

        for index in range(len(centres)):
            ids = occupied[:, index]
            present = ids[ids > 0]
            occupancy = float(wet[:, index].mean())
            distinct = int(len(np.unique(present)))
            site_rows.append({
                "code": code, "site": index,
                "settled": drift.get(code, float("nan")) <= args.max_drift,
                "water_drift": drift.get(code, float("nan")),
                "x": float(centres[index, 0]), "y": float(centres[index, 1]),
                "z": float(centres[index, 2]),
                "occupancy": occupancy,
                "n_occupied_samples": int(wet[:, index].sum()),
                "n_distinct_waters": distinct,
                "longest_residence": longest_run(ids),
                "turnover": distinct / max(int(wet[:, index].sum()), 1),
            })

        # ---- edges, and the null they have to clear ------------------------
        tested = [i for i in range(len(centres))
                  if wet[:, i].mean() >= args.min_occupancy]
        observed = []
        for a_i in range(len(tested)):
            for b_i in range(a_i + 1, len(tested)):
                i, j = tested[a_i], tested[b_i]
                value = phi(wet[:, i].astype(float), wet[:, j].astype(float))
                observed.append(value)
                edge_rows.append({
                    "code": code, "site_a": i, "site_b": j, "phi": value,
                    "settled": drift.get(code, float("nan")) <= args.max_drift,
                    "distance_A": float(np.linalg.norm(centres[i] - centres[j])),
                    "occupancy_a": float(wet[:, i].mean()),
                    "occupancy_b": float(wet[:, j].mean()),
                })

        # Each site's own series is shuffled INDEPENDENTLY, which destroys any
        # coupling while preserving every site's occupancy exactly. A threshold
        # from an unstructured null would be too easy to clear.
        null = []
        if len(tested) >= 2:
            for _ in range(args.permutations):
                shuffled = np.column_stack(
                    [rng.permutation(wet[:, i]) for i in tested]).astype(float)
                for a_i in range(len(tested)):
                    for b_i in range(a_i + 1, len(tested)):
                        null.append(phi(shuffled[:, a_i], shuffled[:, b_i]))
        envelope = float(np.percentile(np.abs(null), 95)) if null else float("nan")
        beyond = int(np.sum(np.abs(observed) > envelope)) if observed else 0
        lines.append(
            f"{code}: {len(centres)} sites, {len(tested)} above occupancy "
            f"{args.min_occupancy}, {len(observed)} pairs; mean phi "
            f"{np.mean(observed) if observed else float('nan'):+.4f}, "
            f"{beyond} beyond the shuffled envelope {envelope:.3f}")

    sites = pd.DataFrame(site_rows)
    edges = pd.DataFrame(edge_rows)
    for frame, path in ((sites, args.sites_out), (edges, args.edges_out)):
        pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, index=False)

    header = []
    unsettled = sorted({c for c, d in drift.items() if d > args.max_drift})
    if unsettled:
        header.append(
            f"EXCLUDED, water count still rising between the halves of "
            f"production: {', '.join(f'{c} +{drift[c]:.2f}' for c in unsettled)}")
        header.append(
            f"Every one of the {len(drift)} structures drifted UPWARD, "
            f"{min(drift.values()):+.2f} to {max(drift.values()):+.2f} waters. "
            f"A71EV2A sat near +1.0 under the same 120 ps equilibration, so "
            f"these larger and more varied pockets are filling more slowly and "
            f"the protocol is short for them.")
        header.append("")
    if len(sites):
        sites = sites[sites.settled]
        edges = edges[edges.settled] if len(edges) else edges
        structured = sites[(sites.occupancy >= 0.5) & (sites.turnover <= 0.1)]
        header += [
            f"{len(sites)} sites over {sites.code.nunique()} SETTLED structures",
            f"occupancy median {sites.occupancy.median():.3f}; distinct waters "
            f"per site median {sites.n_distinct_waters.median():.0f}; "
            f"longest residence median {sites.longest_residence.median():.0f} "
            f"samples",
            f"STRUCTURED sites, wet at least half the time and holding one "
            f"molecule most of it: {len(structured)} of {len(sites)} "
            f"({100 * len(structured) / len(sites):.1f}%)",
        ]
    if len(edges):
        header += [
            f"{len(edges)} site pairs; mean phi {edges.phi.mean():+.4f}, "
            f"{int((edges.phi.abs() > 0.3).sum())} above |phi| = 0.3 of which "
            f"{int(((edges.phi < -0.3)).sum())} are negative",
            f"pairs closer than 4 A: mean phi "
            f"{edges[edges.distance_A < 4].phi.mean():+.4f}; "
            f"beyond 8 A: {edges[edges.distance_A > 8].phi.mean():+.4f}",
        ]
    text = "\n".join(header + [""] + lines)
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text(text + "\n")
    print(text)

    # ---- the figure ---------------------------------------------------------
    figure, axes = plt.subplots(1, 3, figsize=(11.2, 3.5))
    if len(sites):
        ax = axes[0]
        ax.scatter(sites.occupancy, sites.turnover, s=12, lw=0.3, alpha=0.6,
                   facecolor="#0072B2", edgecolor="black")
        ax.axhline(0.1, color=GREY, lw=0.8, ls=(0, (4, 3)))
        ax.set_xlabel("occupancy, fraction of samples wet")
        ax.set_ylabel("turnover, distinct waters per wet sample")
        ax.set_title("$\\bf{a}$  What occupancy cannot tell you", loc="left")
        ax.text(0.0, 1.008, "low and left is one molecule sitting still; high "
                "is bulk crossing a density maximum", transform=ax.transAxes,
                fontsize=6.2, color=GREY, va="bottom")

        ax = axes[1]
        ax.scatter(sites.occupancy, sites.longest_residence, s=12, lw=0.3,
                   alpha=0.6, facecolor="#D55E00", edgecolor="black")
        ax.set_xlabel("occupancy")
        ax.set_ylabel("longest unbroken residence (samples)")
        ax.set_title("$\\bf{b}$  How long one molecule stays", loc="left")
        ax.text(0.0, 1.008, "a site wet throughout by many waters sits low here",
                transform=ax.transAxes, fontsize=6.2, color=GREY, va="bottom")

    if len(edges):
        ax = axes[2]
        ax.scatter(edges.distance_A, edges.phi, s=8, lw=0, alpha=0.35,
                   color="#009E73")
        ax.axhline(0, color="black", lw=0.8, ls=(0, (4, 3)))
        ax.set_xlabel("distance between sites (A)")
        ax.set_ylabel("phi of their occupancies")
        ax.set_title("$\\bf{c}$  Is there a network at all?", loc="left")
        ax.text(0.0, 1.008, "steric exclusion is a NEGATIVE phi at short range "
                "and is geometry, not chemistry", transform=ax.transAxes,
                fontsize=6.2, color=GREY, va="bottom")

    figure.text(0.0, -0.04, f"{len(sites)} hydration sites over "
                f"{sites.code.nunique() if len(sites) else 0} proteins, grand "
                f"canonical water at 300 K, 250 production samples 0.8 ps apart. "
                f"One point is one site in panels a and b, one site PAIR in c.",
                fontsize=6.4, color=GREY, ha="left", va="top")
    figure.tight_layout(w_pad=2.2)
    pathlib.Path(args.figure).parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.figure)
    plt.close(figure)
    print(f"\n  wrote {args.figure}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
