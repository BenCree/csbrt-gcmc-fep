#!/usr/bin/env python3
"""Did GCMC put waters where the crystallographer found them, what did it cost, and was it
grand canonical sampling at all? p38, tyk2 and thrombin, one target at a time.

THE LAB-BOOK ENTRY THIS REPEATS (../LOG.md, 2026-11-13, written before this file existed).

1. QUESTION. Does the GCMC run place water where the crystallographer deposited it, in each of
   p38, tyk2 and thrombin separately? Recovery of the deposited waters by the sites at occupancy
   >= 0.5, above a count-matched accessible random control (W12, W13) and above the polar-contact
   standard on most waters (W14), says the placement carries information; at or below either says
   the GCMC arm of the water A/B must not be built on it. Separately, if the accepted exchange
   count cannot cover the total variation of the water count over production, the fluctuation is
   water diffusing across a sphere boundary fixed in space and not exchange (W10), and what was
   sampled is molecular dynamics with a grand canonical move that rarely fired.
2. FILES, ROWS, UNITS OF ANALYSIS. --runs data/runs/<target>/{sites.csv, timing.json, trace.csv},
   fetched from /work/ben/gcmc_ab_targets/runs on thira (job 107450); the deposited waters from
   --sources <plbenchmark>/<target>/01_protein/crd/protein.pdb, which still holds them;
   data/prepared/<target>/{receptor.pdb, site.sdf}, the files the run itself was given. The
   prepared receptor carries no HOH or WAT record at all, so the deposited waters were never shown
   to the simulation and are a held-out answer. The independent unit is the deposited water for
   recovery, the GCMC site for the occupancy claims, and the run for cost and exchange. Three
   targets are three pockets and are never pooled: every number is per target.
3. METHOD, AND THE CHOICES THAT COULD HAVE GONE DIFFERENTLY. Every geometric and statistical
   function here is one this repository already had; see WHAT IS CALLED, below. The choices:
   the 1.5 A recovery cutoff (registered in context.toml for W2; the package's own 1.4 A is
   carried as recovered_occ50_14A); the 0.5 occupancy floor (the floor gcmc_apo.py's own receipt
   counts as n_sites_occ_ge_0p5, with placement.NOISE_FLOOR = 0.2 carried as recovered_occ20);
   whether the control is uniform in the sphere (W3, as registered) or uniform in the
   water-accessible volume with no receptor heavy atom within 2.6 A (W12, W13, the harder
   control); and keeping sites inside the crystal ligand's own volume, which is kept because W2
   was registered that way and because GCMC ran apo, with d_ligand carried so the choice can be
   revisited without rerunning anything.
4. CONTROLS, NAMED. Random: count-matched accessible points, 200 seeded draws (seed 20261113),
   paired per water against the GCMC arm as a sign test (W13). Standard: placement.polar_standard,
   the same number of points, greedy on receptor N and O contacts, no simulation (W14). Known
   answers: occupancy against n_obs / n_prod_cycles from the run's own receipt (K2, claimed 1.0);
   the deposited waters sit on the prepared receptor (K1); each run's sites, receipt and input SDF
   describe one target (K3). Degenerate cases live in ../tests/test_water_tables.py.
5. UNITS. Distances in angstrom. A recovery fraction is a share of ONE target's deposited waters
   inside the 8 A sphere. Occupancy is the share of the production cycles in which a site held a
   water. GPU-hours are wall clock on one card, seconds_total / 3600. Drift is in waters, the
   production second-half mean minus the first-half mean.
6. COST. CPU seconds, local, deterministic, no GPU and no cluster work.

WHAT IS CALLED, AND WHAT IS NEW. The owner's instruction was to use the GCMC analysis this
repository already has rather than write another one. The files, by absolute path:

  /home/ben/code/projects/water-network/gcmc-miel/water_placement/placement.py
  /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/scripts/compute_f1.py
  /home/ben/code/projects/water-network/gcmc-miel/gcmc_md_water/code/gcmc_apo.py
  /home/ben/code/projects/water-network/gcmc-miel/gcmc_docking_waters/gcmc_quarantine.py
  this experiment's own cluster/check_gcmc_targets.py

WHAT IS ACTUALLY CALLED WHEN THIS RUNS, as against what is only called by the tests:
  at run time   placement.read_pdb_atoms, water_oxygens, sdf_heavy, nearest, recall,
                accessible_points, polar_standard, frame_ok, NOISE_FLOOR, ACCESSIBLE, FRAME_TOL;
                compute_f1.counts (which calls match_one_to_one itself);
                gcmc_apo.sdf_heavy_xyz; gcmc_quarantine.classify; check_gcmc_targets.check_target.
  tests only    compute_f1.any_within_recall (as the second way of computing the recovery share,
                which is what makes it a known answer), gcmc_apo.cluster_sites (on synthetic
                samples, because these runs were launched without --frames and the per-sample
                record needed to re-cluster does not exist).
  not called    placement.sign_test and compute_f1.drop_near_ligand. The sign tests are
                adjudicated by claimcheck's own `sign_test` estimator, which is where a verdict
                belongs, and no claim here drops sites inside the ligand volume, as W2 was
                registered; d_ligand is carried so that arm can be added without rerunning.

WHAT WAS LOOKED FOR AND NOT USED, with the reason, because "the package has nothing" is a claim:
  gcmc_md_water/cluster/check_gcmc_md.py holds the drift criterion W5 uses but FAILs any run with
    no md.log, and this experiment has no plain-MD stage, so its criterion (|drift| > 0.5 waters
    is UNSETTLED) is applied to the same receipt fields that function reads.
  placement.analyse_receptor is this whole analysis for PLA15, but reads that layout
    (raw/prepared/<code>/deposited_waters.pdb, ligand.sdf, receptor_whole.pdb), which does not
    exist here; its component functions are called instead and nothing it does is reimplemented.
  pla15_water_sites/equilibration.py (by_pymser, by_red, by_pymbar) is not called because each
    run's own receipt already carries the pymser verdict, computed by code/equil_pymser.py DURING
    the run and acted on: equilibration continued in blocks until it said settled. Recomputing it
    here would recompute a decision already taken, and adding RED or pymbar would be a new
    comparison and a registered choice, not an analysis of this run.
  gcmc_docking_waters/site_quality.match_sites matches one SITE TABLE to another site table, which
    is the two-run reproducibility question, not sites against deposited waters.
  water_site_geometry/site_geometry.py answers whether sites mark a ligand's polar atoms, with
    burial at four radii; no claim here is about burial or ligand atoms.
  bestpractices/monte_carlo.py implements W10's criterion as `_fluctuation_is_exchange_not_
    diffusion`, and `total_variation` below is written to match its definition exactly (the sum of
    the absolute change between consecutive production samples, against accepted moves over the
    whole run). It is not imported: the registry is a separate instrument with its own baseline
    over every cohort on disk, and wrapping one checker in another buys nothing.

Written here because nothing does it: that total variation (four lines); the join of a site table
to its own receipt (K2, K3); the three figures; and the per-water paired columns the claim tables
need, because placement.recall and compute_f1.any_within_recall return a target's mean and a claim
table has to carry one row per unit.

PROVENANCE OF THE CODE THAT RAN. The local gcmc_md_water/code/gcmc_apo.py is NOT byte-identical to
the copy that ran on thira (local sha256 4d7e392f..., thira 9e66540b..., 110 diff lines: the local
one has gained --bulk-water-box-A since the run). The two functions used from it, sdf_heavy_xyz
and cluster_sites, are byte-identical between the two copies, which is checked by diffing them and
is the only reason the local one may stand in for the one that ran.

NOTHING IS DROPPED. A run that fails the acceptance check gets a quarantine row with its reason
and empty tables, so its claims come back unverifiable rather than missing. A deposited water
outside the sphere gets a row in data/excluded_waters.csv with the reason and both counts.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

#: The registered cutoff of W2 and W3. 1.5 A is this experiment's own choice, stated as such in
#: context.toml, and 1.4 A (the sibling experiments' registered value) is carried beside it.
RECOVERY_A = 1.5
CUTOFF_SENSITIVITY_A = 1.4
#: The occupancy floor of W11 to W14 and of the topn_recovery shortlist. Not invented here: it is
#: the floor gcmc_apo.py's receipt counts (n_sites_occ_ge_0p5) and the one water_placement and
#: gcmc_placement_f1 registered. placement.NOISE_FLOOR = 0.2 is the sensitivity column.
OCCUPANCY_FLOOR = 0.5
#: W2 and W3 were registered with this seed; W12 and W13's accessible control with the second.
CONTROL_SEED = 20261112
ACCESSIBLE_SEED = 20261113
#: Draws of the accessible control. 200 is the number water_placement and gcmc_placement_f1 use,
#: so a control rate here is comparable with theirs.
N_DRAWS = 200
#: A deposited water in the hydration layer of the structure it came from has a receptor heavy
#: atom this close. Loose on purpose: K1 is a frame check, not a contact criterion.
ON_RECEPTOR_A = 6.0
#: check_gcmc_md.py's UNSETTLED tolerance, in waters, and gcmc_quarantine.py's own default. Both
#: are reported; neither drops a run here.
DRIFT_TOL = 0.5
QUARANTINE_DRIFT_TOL = 2.0

REPO = "/home/ben/code/projects/water-network"
PLACEMENT_DIR = f"{REPO}/gcmc-miel/water_placement"
F1_DIR = f"{REPO}/experiments/gcmc_placement_f1/scripts"
GCMC_CODE = f"{REPO}/gcmc-miel/gcmc_md_water/code"
QUARANTINE_DIR = f"{REPO}/gcmc-miel/gcmc_docking_waters"
CHECK_DIR = str(Path(__file__).resolve().parents[1] / "cluster")

# IN THIS ORDER, AND REVERSED BECAUSE EACH INSERT GOES TO THE FRONT. gcmc_docking_waters holds
# its own copy of a file called gcmc_apo.py and the two copies are NOT the same file: the docking
# copy has no --bulk-water-box-A and no --solute, so it is an older state of the sampler. Inserting
# the tuple in order put that copy first and `import gcmc_apo` took it, which the module receipt
# printed and which is the only reason it was noticed. The code that actually ran on thira is
# gcmc_md_water/code/gcmc_apo.py and its directory must come first in sys.path.
for _d in reversed((GCMC_CODE, PLACEMENT_DIR, F1_DIR, QUARANTINE_DIR, CHECK_DIR)):
    if _d in sys.path:
        sys.path.remove(_d)
    sys.path.insert(0, _d)

import check_gcmc_targets  # noqa: E402  this experiment's acceptance check
import compute_f1  # noqa: E402  gcmc_placement_f1: counts, match_one_to_one, any_within_recall
import gcmc_apo  # noqa: E402  the run's own code: sdf_heavy_xyz, cluster_sites
import gcmc_quarantine  # noqa: E402  classify
import placement  # noqa: E402  water_placement: the recovery and control geometry

PACKAGE_MODULES = (placement, compute_f1, gcmc_apo, gcmc_quarantine, check_gcmc_targets)


def module_receipt() -> list[dict]:
    """Which file each imported package function came from, and its digest.

    A function called by name is a claim about which file is on the path. This records the answer
    in the log beside the numbers it produced.
    """
    out = []
    for m in PACKAGE_MODULES:
        p = Path(m.__file__).resolve()
        out.append({"module": m.__name__, "path": str(p),
                    "sha256": hashlib.sha256(p.read_bytes()).hexdigest()[:16]})
    return out


def receptor_heavy(path: Path, centre: np.ndarray, radius: float):
    """Receptor heavy atoms, all of them and the ones near the sphere, plus the polar subset.

    placement.read_pdb_atoms is the parser; the near set is restricted exactly as
    placement.analyse_receptor restricts it (radius + 4 A), because polar_standard builds a
    0.5 A grid over the sphere and the distance matrix against every atom of a 5,600-atom
    receptor is the only part of this script that is not instant.
    """
    rec = placement.read_pdb_atoms(path)
    rec = rec[(rec.elem != "H") & ~rec.resn.isin(["HOH", "WAT", "DOD"])]
    xyz = rec[["x", "y", "z"]].to_numpy(float)
    near = np.linalg.norm(xyz - centre, axis=1) <= radius + 4.0
    near_rec, near_xyz = rec[near], xyz[near]
    polar = near_xyz[near_rec.elem.isin(["N", "O"]).to_numpy()]
    return xyz, near_xyz, polar


def total_variation(trace: pd.DataFrame) -> tuple[float, int, float]:
    """Sum of |N(i+1) - N(i)| over the production cycles, with their count and the peak N.

    W10's criterion needs the movement of the water count that the accepted exchanges would have
    to account for. This is bestpractices/monte_carlo.py's own definition in
    `_fluctuation_is_exchange_not_diffusion`, written out rather than imported for the reason in
    the module docstring. The peak is returned because a run that
    reached the ghost ceiling is flat for a reason that has nothing to do with equilibration
    (gcmc_apo.py records n_ghosts for exactly this).
    """
    prod = trace[trace.phase == "prod"].n_waters_in_sphere.to_numpy(float)
    if len(prod) < 2:
        return float("nan"), len(prod), float("nan")
    return float(np.abs(np.diff(prod)).sum()), len(prod), float(prod.max())


def control_recovery_probability(crystal: np.ndarray, draws: list, cutoff: float) -> np.ndarray:
    """Per deposited water, the share of control draws that recover it.

    The control's RATE, which is what W15 adjudicates. One draw is a coin toss at six to nine
    points, so the paired columns take draw 0 and this takes all of them. Zero-length when there
    is no water or no draw, which is a target with nothing to measure rather than a rate of 0.
    """
    if not len(crystal) or not draws:
        return np.zeros(len(crystal))
    return np.mean([placement.nearest(crystal, d) <= cutoff for d in draws], axis=0)


def exchange_covers_fluctuation(n_accepted: int, total_var: float) -> int:
    """W10's verdict for one run: can the accepted exchanges account for the movement of N?

    1 when the accepted moves over the whole run are at least the production total variation,
    0 when they are not. A run with no measurable total variation returns 0: a sampler that
    produced no movement to explain has not demonstrated that its exchange explains any.
    """
    return int(np.isfinite(total_var) and n_accepted >= total_var)


def recovery_rows(target: str, crystal: np.ndarray, arms: dict, p_random: np.ndarray,
                  receptor_xyz: np.ndarray, labels: list[str]) -> list[dict]:
    """One row per deposited water inside the sphere, with every arm's nearest distance.

    placement.nearest gives each water's distance to its nearest point of an arm; the indicator
    columns are the comparisons the claims read. The package's recall() returns a target's mean,
    which a claim table cannot carry, so the per-water indicator is formed here and the tests
    check that its mean reproduces placement.recall and compute_f1.any_within_recall exactly.
    """
    d = {name: placement.nearest(crystal, xyz) for name, xyz in arms.items()}
    d_receptor = placement.nearest(crystal, receptor_xyz)
    rows = []
    for i, label in enumerate(labels):
        rec50 = int(d["occ50"][i] <= RECOVERY_A)
        rnd50 = int(p_random[i] >= 0.5)
        std50 = int(d["standard"][i] <= RECOVERY_A)
        rows.append({
            "target": target, "water": label,
            "x": round(float(crystal[i, 0]), 4), "y": round(float(crystal[i, 1]), 4),
            "z": round(float(crystal[i, 2]), 4),
            "dist_to_gcmc_site": round(float(d["all"][i]), 4),
            "dist_to_random_site": round(float(d["random_all"][i]), 4),
            "d_gcmc_occ50": round(float(d["occ50"][i]), 4),
            "d_random_occ50": round(float(d["random50"][i]), 4),
            "d_standard_occ50": round(float(d["standard"][i]), 4),
            "d_receptor_heavy": round(float(d_receptor[i]), 4),
            "recovered": int(d["all"][i] <= RECOVERY_A),
            "recovered_random": int(d["random_all"][i] <= RECOVERY_A),
            "recovered_occ50": rec50,
            "recovered_occ50_14A": int(d["occ50"][i] <= CUTOFF_SENSITIVITY_A),
            "recovered_occ20": int(d["occ20"][i] <= RECOVERY_A),
            "p_random_recovered": round(float(p_random[i]), 4),
            "recovered_random_occ50": rnd50,
            "recovered_standard_occ50": std50,
            "gcmc_beats_random_occ50": rec50 - rnd50,
            "gcmc_beats_standard_occ50": rec50 - std50,
            "on_receptor": int(d_receptor[i] <= ON_RECEPTOR_A),
            "constant_control": 1,
        })
    return rows


RECOVERY_COLUMNS = ["target", "water", "x", "y", "z", "dist_to_gcmc_site", "dist_to_random_site",
                    "d_gcmc_occ50", "d_random_occ50", "d_standard_occ50", "d_receptor_heavy",
                    "recovered", "recovered_random", "recovered_occ50", "recovered_occ50_14A",
                    "recovered_occ20", "p_random_recovered", "recovered_random_occ50",
                    "recovered_standard_occ50", "gcmc_beats_random_occ50",
                    "gcmc_beats_standard_occ50", "on_receptor", "constant_control"]

SITE_COLUMNS = ["target", "site", "x", "y", "z", "occupancy", "occupancy_from_receipt", "n_obs",
                "dist_to_centre", "d_crystal", "d_ligand", "near_crystal", "top_occupancy",
                "top_occupancy_permuted"]


def site_rows(target: str, sites: pd.DataFrame, crystal: np.ndarray, ligand: np.ndarray,
              n_prod: int, rng: np.random.Generator) -> pd.DataFrame:
    """One row per site of the run: the occupancy, the join back to the receipt, the distances.

    `top_occupancy_permuted` is the random control of W6: the same number of shortlist places,
    permuted over the sites with a declared seed, so the table's structure is unchanged.
    """
    sxyz = sites[["x", "y", "z"]].to_numpy(float)
    d_crystal = placement.nearest(sxyz, crystal)
    top = (sites.occupancy.to_numpy(float) >= OCCUPANCY_FLOOR).astype(int)
    out = pd.DataFrame({
        "target": target, "site": sites.site_id.to_numpy(),
        "x": sxyz[:, 0].round(4), "y": sxyz[:, 1].round(4), "z": sxyz[:, 2].round(4),
        "occupancy": sites.occupancy.to_numpy(float),
        "occupancy_from_receipt": (sites.n_obs.to_numpy(float) / n_prod).round(6),
        "n_obs": sites.n_obs.to_numpy(int),
        "dist_to_centre": sites.dist_to_centre.to_numpy(float).round(4),
        "d_crystal": np.round(d_crystal, 4),
        "d_ligand": np.round(placement.nearest(sxyz, ligand), 4),
        # NaN, not 0, when the target deposits no water inside the sphere: an absent label is
        # missing and makes the claim unverifiable, which is the honest verdict. A zero would
        # assert that no site sits on a water, which is a different statement.
        "near_crystal": np.where(np.isnan(d_crystal), np.nan, (d_crystal <= RECOVERY_A).astype(float)),
        "top_occupancy": top,
        "top_occupancy_permuted": rng.permutation(top),
    })
    return out[SITE_COLUMNS]


def figure_recovery(rows: pd.DataFrame, path: Path) -> None:
    """One point per deposited water: the GCMC arm against the matched control, paired.

    The point of the figure: whether the occupied GCMC sites land closer to the deposited waters
    than as many accessible random points do. Marks: y = x (equal performance), and the 1.5 A
    recovery criterion on both axes. Caption in the companion .commentary.md.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(3.3, 3.1))
    markers = {"p38": "o", "thrombin": "s", "tyk2": "^"}
    colours = {"p38": "#4878cf", "thrombin": "#c44e52", "tyk2": "#55a868"}
    hi = 1.0
    for t, g in rows.groupby("target"):
        xs = g.d_random_occ50.to_numpy(float)
        ys = g.d_gcmc_occ50.to_numpy(float)
        finite = np.isfinite(xs) & np.isfinite(ys)
        hi = max(hi, float(np.nanmax(np.concatenate([xs[finite], ys[finite]]))) if finite.any() else 1.0)
        ax.scatter(xs[finite], ys[finite], s=14, marker=markers.get(t, "o"),
                   facecolors="none", edgecolors=colours.get(t, "0.3"), linewidths=0.9,
                   label=f"{t} ({int(finite.sum())})")
    lim = (0.0, 1.08 * hi)
    ax.plot(lim, lim, color="0.5", lw=0.7, ls="--", zorder=0)
    ax.axhline(RECOVERY_A, color="0.2", lw=0.6, ls=":", zorder=0)
    ax.axvline(RECOVERY_A, color="0.2", lw=0.6, ls=":", zorder=0)
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("distance to nearest matched control point (A)", fontsize=7)
    ax.set_ylabel("distance to nearest GCMC site, occupancy >= 0.5 (A)", fontsize=7)
    ax.tick_params(labelsize=6)
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def figure_trace(traces: dict, receipts: dict, path: Path) -> None:
    """The water count against dynamics time, equilibration and production apart, one panel each.

    The point of the figure: where the water number stopped rising, and what production sampled.
    A cycle is not a unit of time here: equilibration runs 1,000 MD steps a cycle and production
    400, so the x axis is cumulative picoseconds from trace.csv's own ps_per_cycle column.
    Marks: the vertical line is pymser's t0, the start of the equilibrated region, as the run's
    own receipt recorded it (code/equil_pymser.py, MSER with an ADF stationarity test).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    targets = sorted(traces)
    fig, axes = plt.subplots(1, len(targets), figsize=(2.3 * len(targets), 2.3), squeeze=False)
    for i, (ax, t) in enumerate(zip(axes[0], targets)):
        tr = traces[t]
        for phase, colour, label in (("equil", "0.55", "equilibration"), ("prod", "#4878cf", "production")):
            g = tr[tr.phase == phase]
            if g.empty:
                continue
            ps = g.ps_cumulative.to_numpy(float)
            ax.plot(ps, g.n_waters_in_sphere.to_numpy(float), lw=0.6, color=colour,
                    label=label if i == 0 else None)
        pm = (receipts[t].get("equil_pymser") or [{}])[-1].get("t0")
        if pm is not None:
            per = float(receipts[t].get("equil_md_steps_per_cycle", 1000)) * 0.002
            ax.axvline(float(pm) * per, color="#c44e52", lw=0.7, ls="--",
                       label="pymser t0" if i == 0 else None)
        ax.set_xlabel(f"{'abc'[i]}  dynamics time (ps)", fontsize=7)
        ax.tick_params(labelsize=6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        if i == 0:
            ax.set_ylabel("waters in the 8 A sphere", fontsize=7)
            ax.legend(frameon=False, fontsize=6, loc="lower right")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def figure_occupancy(sites: pd.DataFrame, path: Path) -> None:
    """One point per GCMC site: its occupancy against its distance to the nearest deposited water.

    The point of the figure: whether occupancy tells you which sites a workflow should keep.
    Marks: the horizontal line is the 1.5 A recovery criterion, the vertical line the occupancy
    0.5 shortlist that W6 and W7 are cut at. Caption in the companion .commentary.md.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(3.3, 3.1))
    markers = {"p38": "o", "thrombin": "s", "tyk2": "^"}
    colours = {"p38": "#4878cf", "thrombin": "#c44e52", "tyk2": "#55a868"}
    for t, g in sites.groupby("target"):
        d = g.d_crystal.to_numpy(float)
        ok = np.isfinite(d)
        ax.scatter(g.occupancy.to_numpy(float)[ok], d[ok], s=10, marker=markers.get(t, "o"),
                   facecolors="none", edgecolors=colours.get(t, "0.3"), linewidths=0.7,
                   label=f"{t} ({int(ok.sum())})")
    ax.axhline(RECOVERY_A, color="0.2", lw=0.6, ls=":", zorder=0)
    ax.axvline(OCCUPANCY_FLOOR, color="0.2", lw=0.6, ls="--", zorder=0)
    ax.set_xlabel("site occupancy (share of production cycles)", fontsize=7)
    ax.set_ylabel("distance to nearest deposited water (A)", fontsize=7)
    ax.tick_params(labelsize=6)
    # Lower right, where few sites fall, so the legend covers no point. Upper right overlapped
    # three. Where the sites are is what the figure is for; nothing is concluded here.
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def commentary(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.lstrip() + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", required=True, type=Path)
    ap.add_argument("--prepared", required=True, type=Path)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--sources", required=True, type=Path)
    ap.add_argument("--cost", required=True, type=Path)
    ap.add_argument("--recovery-dir", required=True, type=Path)
    ap.add_argument("--figure-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    targets = a.targets.split(",")

    print("package functions called, with the file each came from:")
    for r in module_receipt():
        print(f"  {r['module']:22s} {r['path']}  sha256 {r['sha256']}")

    cost, quarantine, excluded, summary = [], [], [], []
    all_recovery, all_sites, traces, receipts = [], [], {}, {}

    for t in targets:
        d = a.runs / t
        # THE ACCEPTANCE CHECK DECIDES WHETHER A RUN IS ANALYSABLE, and it is this experiment's
        # own, reading the occupancies rather than counting files. A run it complains about is
        # quarantined with the complaint as the reason and gets empty tables, so its claims come
        # back unverifiable instead of absent.
        # min_sites=5 and min_occupancy=0.1 are the values the PRODUCTION submission registered
        # with jobreg (the cost run used 3); the acceptance check a run passed at submission is
        # the one the analysis must apply, or a run could be analysed on a laxer rule than it was
        # accepted under.
        complaints = check_gcmc_targets.check_target(str(d), min_sites=5, min_occ=0.1)
        if complaints:
            quarantine.append({"run": t, "target": t, "quarantined": True,
                               "reason": "acceptance_check_failed",
                               "detail": "; ".join(complaints)[:500],
                               "reason_drift_tol_0p5": "", "reason_drift_tol_2p0": "",
                               "gcmc_moves_accepted": "", "drift_waters": ""})
            pd.DataFrame(columns=RECOVERY_COLUMNS).to_csv(a.recovery_dir / f"water_recovery_{t}.csv", index=False)
            pd.DataFrame(columns=SITE_COLUMNS).to_csv(a.recovery_dir / f"gcmc_sites_{t}.csv", index=False)
            print(f"{t}: QUARANTINED by the acceptance check: {'; '.join(complaints)}")
            continue

        timing = json.loads((d / "timing.json").read_text())
        sites = pd.read_csv(d / "sites.csv")
        trace = pd.read_csv(d / "trace.csv")
        trace["ps_cumulative"] = trace.ps_per_cycle.cumsum()
        traces[t], receipts[t] = trace, timing
        centre = np.asarray(timing["sphere_centre_A"], float)
        radius = float(timing["sphere_radius_A"])
        n_prod = int(timing["n_prod_cycles"])

        # --- the two joins that can silently go wrong (K3) -------------------------------
        frame_ok, frame_worst = placement.frame_ok(sites, centre, placement.FRAME_TOL)
        centre_sdf = gcmc_apo.sdf_heavy_xyz(a.prepared / t / "site.sdf").mean(axis=0)
        centre_offset = float(np.linalg.norm(centre - centre_sdf))
        run_identity_ok = int(bool(frame_ok) and centre_offset <= 1e-3)

        # --- the receptor, the ligands, the deposited waters -----------------------------
        rec_all, rec_near, polar = receptor_heavy(a.prepared / t / "receptor.pdb", centre, radius)
        ligand, _ = placement.sdf_heavy(a.prepared / t / "site.sdf")
        source = a.sources / t / "01_protein" / "crd" / "protein.pdb"
        waters = placement.water_oxygens(source)
        r = np.linalg.norm(waters - centre, axis=1) if len(waters) else np.zeros(0)
        inside = r <= radius
        crystal = waters[inside].reshape(-1, 3)
        labels = [f"HOH{i + 1:03d}" for i in np.flatnonzero(inside)]
        for i in np.flatnonzero(~inside):
            excluded.append({"target": t, "water": f"HOH{i + 1:03d}",
                             "x": round(float(waters[i, 0]), 4), "y": round(float(waters[i, 1]), 4),
                             "z": round(float(waters[i, 2]), 4),
                             "dist_to_sphere_centre_A": round(float(r[i]), 4),
                             "n_deposited_total": len(waters), "n_inside_sphere": int(inside.sum()),
                             "reason": f"outside the {radius:.1f} A GCMC sphere, so no site could have been placed on it"})

        # --- the arms -------------------------------------------------------------------
        occ = sites.occupancy.to_numpy(float)
        sxyz = sites[["x", "y", "z"]].to_numpy(float)
        placed_all = sxyz
        placed50 = sxyz[occ >= OCCUPANCY_FLOOR]
        placed20 = sxyz[occ >= placement.NOISE_FLOOR]
        rng_w3 = np.random.default_rng(CONTROL_SEED)
        rng_acc = np.random.default_rng(ACCESSIBLE_SEED)
        # W3 AS REGISTERED: as many points as there are SITES, uniform in the same sphere, one
        # seed. placement.accessible_points with no protein is that uniform sampler, so there is
        # one random-point function in this analysis and not two.
        random_all = placement.accessible_points(centre, np.zeros((0, 3)), len(placed_all), rng_w3,
                                                 radius=radius)
        # W12 AND W13: count matched to the arm it is compared with, drawn in the water-accessible
        # volume (no receptor heavy atom within placement.ACCESSIBLE = 2.6 A), 200 draws.
        draws = [placement.accessible_points(centre, rec_near, len(placed50), rng_acc, radius=radius)
                 for _ in range(N_DRAWS)] if len(placed50) else []
        p_random = control_recovery_probability(crystal, draws, RECOVERY_A)
        standard = placement.polar_standard(centre, rec_near, polar, len(placed50), radius=radius)
        arms = {"all": placed_all, "occ50": placed50, "occ20": placed20,
                "random_all": random_all, "random50": draws[0] if draws else np.zeros((0, 3)),
                "standard": standard}

        rows = recovery_rows(t, crystal, arms, p_random, rec_all, labels)
        pd.DataFrame(rows, columns=RECOVERY_COLUMNS).to_csv(
            a.recovery_dir / f"water_recovery_{t}.csv", index=False)
        all_recovery += rows

        st = site_rows(t, sites, crystal, ligand, n_prod, np.random.default_rng(ACCESSIBLE_SEED))
        st.to_csv(a.recovery_dir / f"gcmc_sites_{t}.csv", index=False)
        all_sites.append(st)

        # --- what the placement is worth, counted as the F1 experiment counts it ---------
        # compute_f1.counts does the one-to-one Hungarian matching, so one site cannot cover two
        # waters. Reported as counts, per target, per arm. No claim is registered on F1: with
        # three receptors there is no unit to resample an F1 over, and the cohort is the owner's
        # decision.
        # THE CONTROL'S OWN BAND, over all 200 draws and not the one draw the paired columns use,
        # exactly as placement.analyse_receptor reports it. Without it the control is represented
        # by a single realisation, and a single realisation of a 6-point control is a coin toss.
        rand_recalls = np.asarray([placement.recall(crystal, dr, RECOVERY_A) for dr in draws],
                                  float) if (draws and len(crystal)) else np.zeros(0)
        band = {"recall_random_mean": float(rand_recalls.mean()) if len(rand_recalls) else "",
                "recall_random_lo": float(np.percentile(rand_recalls, 2.5)) if len(rand_recalls) else "",
                "recall_random_hi": float(np.percentile(rand_recalls, 97.5)) if len(rand_recalls) else "",
                "n_draws": len(rand_recalls)}
        for name, pts in (("gcmc_all_sites", placed_all), ("gcmc_occ_ge_0.5", placed50),
                          ("gcmc_occ_ge_0.2", placed20), ("accessible_random_matched", arms["random50"]),
                          ("polar_contact_standard", standard), ("deposited_waters_KNOWN", crystal)):
            c = compute_f1.counts(pts, crystal, RECOVERY_A)
            row = {"target": t, "arm": name, "n_points": len(pts), "n_crystal": len(crystal),
                   "tp": c["tp"], "fp": c["fp"], "fn": c["fn"],
                   "precision": c["precision"], "recall_one_to_one": c["recall"],
                   "f1": c["f1"],
                   "recall_any_within": placement.recall(crystal, pts, RECOVERY_A)}
            # On the control's own row only: these three describe the 200 draws, not this arm.
            row |= band if name == "accessible_random_matched" else {
                "recall_random_mean": "", "recall_random_lo": "", "recall_random_hi": "", "n_draws": ""}
            summary.append(row)

        # --- the run, its cost and whether it was grand canonical -----------------------
        tv, n_prod_rows, peak = total_variation(trace)
        drift = float(timing["mean_waters_second_half"] - timing["mean_waters_first_half"])
        n_acc = int(timing["gcmc_moves_accepted"])
        pm = (timing.get("equil_pymser") or [{}])[-1]
        cost.append({
            "run": t, "target": t, "gpu_hours": round(float(timing["seconds_total"]) / 3600.0, 4),
            "settled": int(bool(timing.get("equil_settled"))),
            "drift_waters": round(drift, 4),
            "production_drift_ok": int(abs(drift) <= DRIFT_TOL),
            "gcmc_moves_accepted": n_acc,
            "gcmc_moves_attempted": int(timing["gcmc_moves_attempted"]),
            "acceptance_rate": round(float(timing["acceptance_rate"]), 8),
            "total_variation_prod": round(tv, 1),
            "exchange_covers_fluctuation": exchange_covers_fluctuation(n_acc, tv),
            "run_identity_ok": run_identity_ok,
            "frame_worst_A": round(float(frame_worst), 5),
            "centre_offset_A": round(centre_offset, 6),
            "adams_B": round(float(timing["adams_B"]), 5),
            "n_system_atoms": int(timing["n_system_atoms"]),
            "n_protein_atoms": int(timing["n_protein_atoms"]),
            "n_ghosts": int(timing["n_ghosts"]),
            "peak_waters_prod": peak,
            "ghost_ceiling_reached": int(np.isfinite(peak) and peak >= int(timing["n_ghosts"]) - 1),
            "n_sites": len(sites), "n_sites_occ_ge_0p5": int((occ >= OCCUPANCY_FLOOR).sum()),
            "n_sites_occ_ge_0p2": int((occ >= placement.NOISE_FLOOR).sum()),
            "n_cycles_equil": int(timing["n_equil_cycles_run"]), "n_cycles_prod": n_prod,
            "n_prod_cycles_in_trace": n_prod_rows,
            "equil_ps": float(timing["equil_ps"]), "production_ps": float(timing["production_ps"]),
            "mean_waters_in_sphere": round(float(timing["mean_waters_in_sphere"]), 4),
            "sd_waters_in_sphere": round(float(timing["sd_waters_in_sphere"]), 4),
            "pymser_t0_cycles": pm.get("t0"), "pymser_adf_p": pm.get("pvalue"),
            "pymser_uncorr_samples": pm.get("uncorr_samples"), "pymser_ac_time": pm.get("ac_time"),
            "n_deposited_total": len(waters), "n_deposited_in_sphere": int(inside.sum()),
            "seconds_total": float(timing["seconds_total"]),
            "sphere_radius_A": radius, "gpu": timing.get("gpu", ""),
        })
        quarantine.append({
            "run": t, "target": t,
            "quarantined": bool(gcmc_quarantine.classify(n_acc, drift, DRIFT_TOL)),
            "reason": gcmc_quarantine.classify(n_acc, drift, DRIFT_TOL),
            "detail": f"{n_acc} of {int(timing['gcmc_moves_attempted'])} moves accepted, "
                      f"drift {drift:+.3f} waters over production",
            "reason_drift_tol_0p5": gcmc_quarantine.classify(n_acc, drift, DRIFT_TOL),
            "reason_drift_tol_2p0": gcmc_quarantine.classify(n_acc, drift, QUARANTINE_DRIFT_TOL),
            "gcmc_moves_accepted": n_acc, "drift_waters": round(drift, 4)})

        print(f"{t}: {len(sites)} sites ({int((occ >= OCCUPANCY_FLOOR).sum())} at occupancy >= 0.5), "
              f"{len(waters)} deposited waters of which {int(inside.sum())} inside the {radius:.1f} A "
              f"sphere; recovered {sum(r['recovered_occ50'] for r in rows)} of {len(rows)} at "
              f"occupancy >= 0.5 ({sum(r['recovered'] for r in rows)} by any site), control "
              f"{sum(r['recovered_random_occ50'] for r in rows)}, standard "
              f"{sum(r['recovered_standard_occ50'] for r in rows)}; {n_acc} accepted moves against "
              f"a production total variation of {tv:.0f} waters; frame worst {frame_worst:.4f} A, "
              f"centre offset {centre_offset:.2e} A")

    # --- the tables ---------------------------------------------------------------------
    a.cost.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(cost).to_csv(a.cost, index=False)
    pd.DataFrame(quarantine).to_csv(a.recovery_dir / "quarantine.csv", index=False)
    pd.DataFrame(excluded, columns=["target", "water", "x", "y", "z", "dist_to_sphere_centre_A",
                                    "n_deposited_total", "n_inside_sphere", "reason"]
                 ).to_csv(a.recovery_dir / "excluded_waters.csv", index=False)
    pd.DataFrame(summary).to_csv(a.recovery_dir / "placement_summary.csv", index=False)

    # --- the figures, in the same rule as the tables -------------------------------------
    rec = pd.DataFrame(all_recovery, columns=RECOVERY_COLUMNS)
    sit = pd.concat(all_sites) if all_sites else pd.DataFrame(columns=SITE_COLUMNS)
    figure_recovery(rec, a.figure_dir / "water_recovery.png")
    figure_occupancy(sit, a.figure_dir / "site_occupancy.png")
    if traces:
        figure_trace(traces, receipts, a.figure_dir / "n_trace.png")

    n_by = {t: int((rec.target == t).sum()) for t in sorted(set(rec.target))} if len(rec) else {}
    cohort = ", ".join(f"{t} {n}" for t, n in n_by.items()) or "no target scored"
    site_cohort = ", ".join(f"{t} {int((sit.target == t).sum())}" for t in sorted(set(sit.target))) \
        if len(sit) else "no sites"
    commentary(a.figure_dir / "water_recovery.commentary.md", f"""
# water_recovery.png

**Caption.** GCMC water placement against a count-matched accessible control in the p38, tyk2 and
thrombin pockets of the hidden-hit bench ({cohort} deposited water oxygens inside the 8 A GCMC
sphere, the legend giving the count per target). One point is one deposited water: its distance to
the nearest GCMC site of occupancy >= 0.5 against its distance to the nearest point of the control,
as many points as that arm has sites, drawn uniformly in the water-accessible volume of the same
sphere (no receptor heavy atom within 2.6 A). Dashed line y = x; dotted lines the 1.5 A recovery
criterion on each axis. No error bars: one point is one water, not an estimate. The intervals are
in results/claims.json (W11, W15 per target).

**The x axis is ONE draw** (the first of the 200, seed 20261113), because a paired plot needs one
control position per water. It is not the control's rate: that is `p_random_recovered` in the same
table, the share of all 200 draws in which some control point lands within 1.5 A of that water,
and the 200-draw band of the target-level recall is in data/placement_summary.csv on the
accessible_random_matched row. W15 adjudicates the rate; W12 and W13 read a thresholded version of
it that cannot fire and carry a note saying so.

**How to read it.** A point below the dashed line is a water the GCMC arm is closer to than the
control is. A point in the lower left quadrant of the dotted lines is recovered by both arms, in
the lower right by GCMC only, in the upper left by the control only. The claims adjudicate the
counts: W11 the share of waters GCMC recovers, W12 the control's share, W13 the paired sign test
over the waters where the two arms disagree.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/water_recovery_<target>.csv,
written by the `water_tables` rule of that directory's Snakefile from thira job 107450.
""")
    commentary(a.figure_dir / "site_occupancy.commentary.md", f"""
# site_occupancy.png

**Caption.** Does occupancy say which GCMC hydration sites to keep? One point is one GCMC site of
one run ({site_cohort} sites, the legend giving the count with a finite distance): its occupancy, the share of the
production cycles in which it held a water, against its distance to the nearest deposited water
oxygen inside the sphere. Dashed vertical line the occupancy 0.5 shortlist; dotted horizontal line
the 1.5 A recovery criterion. No error bars: one point is one site, and a per-site occupancy
interval would need the per-cycle record (`--frames`), which these runs did not write.

**How to read it.** Points in the lower right are sites that are both occupied and on a
crystallographic water. If the points on the water (below the dotted line) are spread evenly in
occupancy, then occupancy does not identify them, and the selection step of the water A/B cannot
use it. W6 adjudicates that as a recovery at shortlist depth with the exact hypergeometric p
against the chance share of shortlist places; W7 is the same with the shortlist permuted.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/gcmc_sites_<target>.csv.
""")
    commentary(a.figure_dir / "n_trace.commentary.md", f"""
# n_trace.png

**Caption.** Water number in the 8 A GCMC sphere against dynamics time, equilibration (grey) and
production (blue) apart, for {len(traces)} runs: panels a to c are {', '.join(sorted(traces)) or 'none'}.
One point is one GCMC/MD cycle, 2.0 ps of dynamics per equilibration cycle and 0.8 ps per
production cycle, which is why the axis is picoseconds and not cycles. The dashed red line is
pymser's t0, the start of the equilibrated region, as each run's own receipt recorded it (MSER with
an ADF stationarity test, code/equil_pymser.py). No error bars: this is the trace itself.

**How to read it.** Equilibration continued in blocks until pymser called the count stationary, so
t0 well inside the grey region is the intended outcome. What the figure cannot show is whether the
movement of the count is grand canonical exchange or water diffusing across a boundary fixed in
space: the accepted exchange count against the total variation of the production count is in
data/gcmc_cost.csv and is adjudicated by W10.

**Data.** data/runs/<target>/trace.csv and timing.json, fetched from
/work/ben/gcmc_ab_targets/runs on thira (job 107450).
""")
    print(f"wrote {a.cost}, {len(targets)} target(s); "
          f"figures in {a.figure_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
