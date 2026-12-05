#!/usr/bin/env python
"""What Loch's GCMC sampler does to the protein, on three EV-A71 2A edges.

LAB BOOK ENTRY, written 2026-09-07 before any trajectory was opened.

QUESTION. Does activating the GCMC sampler change the protein's conformational
ensemble, and is the change confined to the 10 A sphere it samples in? A
between-arm change that decays with distance from the sphere and exceeds the
seed-only envelope says the sampler is doing something local and physical. A
change flat in distance, or inside the envelope, says the 45 ghost waters
perturb the whole system or nothing measurable. A free energy cannot separate
those two because it arrives as one number per edge; the protein can.

FILES, ROWS, INDEPENDENT UNITS. `<runs>/{gcmc_on/rep1, gcmc_off/rep1..3}/<edge>/
bound/traj_<lambda>.dcd` with topology `system0.prm7`, for the three edges all
four runs share: x7011a_to_x7147a, x7026a_to_x7247a, x7026a_to_x7257a. 139
protein residues, one 66-atom ligand named LIG, about 25 frames per window at
frame_frequency 100 ps over 2.5 ns. One row per residue per edge.

THE TWO ARMS ARE NOT THE SAME SYSTEM, measured 2026-09-07 from the prm7
headers before any trajectory was opened: the on arm carries 4629 waters and
16054 atoms, the off arm 4584 waters and 15919 atoms, a difference of exactly
45, which is the `gcmc_num_waters` setting. So "sampler on" and "45 more
waters in the box" are confounded by construction and cannot be separated by
this comparison. The protein is identical in both, 139 residues, so the
conformational comparison stands, but every row is keyed on residue id and
never on atom index, and the confound is stated wherever a verdict is read.
Three edges are the independent units; profile claims resample contiguous
10-residue blocks, 14 per edge, 42 in total, and blocks within one protein are
NOT independent, so those intervals are optimistic by an unknown factor.

METHOD, AND THE CHOICES THAT COULD HAVE GONE OTHERWISE. Per-residue C-alpha
RMSF about each residue's own mean position, after superposition on all
C-alpha atoms. Distances under the EXACT triclinic minimum image via
MDAnalysis.lib.distances.minimize_vectors; the box is 59.385 A at 109.47
degrees and the orthorhombic correction looks like a fix and is not
(ledger/ERRORS.md #295). Every run is checked for a protein split across the
periodic boundary and quarantined with a reason rather than measured.
  (a) lambda = 0 is primary, not the pool of 11 windows, because
      replica_exchange is false and the eleven windows are eleven different
      chemical states; pooling would average the protein over a ligand being
      transmuted. lambda = 1 is reported beside it as a sensitivity.
  (b) Block length 10 residues, a stated assumption about correlation along the
      chain, not a measured one.
  (c) Superposition on all C-alpha rather than on the pocket. This is the choice
      C2 exists to check: whole-chain alignment inflates apparent motion far
      from the centroid, which would put a distance dependence in every arm.

CONTROLS.
  KNOWN ANSWER  the seed-only null must not depend on distance to the sphere,
                because a random seed knows nothing about the ligand position
                (claim C2). If it does, the distance axis carries the alignment
                and nothing else is readable.
  EMPIRICAL NULL the three gcmc_off replicates, differing only by seed, give the
                envelope every between-arm number is read against.
  RANDOM        a seeded permutation of the four run labels through the identical
                difference (claim C4).

UNITS. One number is one residue of one edge. RMSF in angstrom about that
residue's own mean C-alpha position within one lambda window. Distance in
angstrom from that residue's C-alpha in the off-arm mean structure to the ligand
centre of mass, which is the sphere centre because the pipeline sets
gcmc_selection to `resname LIG` with gcmc_radius 10 A. chi1_shift is the total
variation distance between two rotamer occupancy histograms over three staggered
bins, dimensionless in [0, 1].

COST. About 630 MB of rsync and one local CPU pass. No GPU, no new simulation.

NOT CLAIMED. Absolute RMSF values are not quotable as fluctuations of this
protein: 25 saved frames is thin for a fluctuation. The design survives that
because a thin estimate is thin equally in every arm and every replicate, so the
between-run comparison holds where an absolute value would not.
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

EDGES = ["x7011a_to_x7147a", "x7026a_to_x7247a", "x7026a_to_x7257a"]
RUNS = [("gcmc_on", "rep1"), ("gcmc_off", "rep1"), ("gcmc_off", "rep2"), ("gcmc_off", "rep3")]
OFF_RUNS = [r for r in RUNS if r[0] == "gcmc_off"]
BLOCK = 10
POCKET_CUTOFF = 6.0
CHI1_CG = ("CG", "CG1", "OG", "OG1", "SG", "CB2")
SPLIT_TOLERANCE = 0.9  # fraction of the shortest box vector; above it, quarantine


def _rotamer_bin(deg: np.ndarray) -> np.ndarray:
    """Three staggered chi1 bins: gauche-minus, trans, gauche-plus."""
    d = np.mod(deg + 360.0, 360.0)
    out = np.full(d.shape, 1, dtype=int)          # trans, 120 to 240
    out[d < 120.0] = 2                            # gauche-plus, 0 to 120
    out[d >= 240.0] = 0                           # gauche-minus, 240 to 360
    return out


def _tvd(a: np.ndarray, b: np.ndarray) -> float:
    """Total variation distance between two occupancy histograms."""
    pa = a / a.sum() if a.sum() else np.zeros_like(a, dtype=float)
    pb = b / b.sum() if b.sum() else np.zeros_like(b, dtype=float)
    return float(0.5 * np.abs(pa - pb).sum())


def _read_run(root: Path, arm: str, rep: str, edge: str, lam: str, report: list) -> dict | None:
    """One run: per-residue C-alpha RMSF, mean structure, ligand centre, chi1 bins.

    Returns None and writes a quarantine row if the protein is split across the
    periodic boundary, per ERRORS #295. Never raises on one run: a campaign is
    not exited by one bad item.
    """
    import MDAnalysis as mda
    from MDAnalysis.analysis import align, rms
    from MDAnalysis.lib.distances import minimize_vectors

    base = root / arm / rep / edge / "bound"
    # system0.prm7, not system0.pdb: only the GCMC-on runs write a PDB, so a
    # PDB topology would silently restrict this comparison to one arm. The
    # prm7 is written by both and carries the same protein.
    top, trj = base / "system0.prm7", base / f"traj_{lam}.dcd"
    tag = f"{arm}/{rep}/{edge}/lambda={lam}"
    if not top.exists() or not trj.exists():
        report.append({"run": tag, "reason": "missing topology or trajectory"})
        return None

    try:
        u = mda.Universe(str(top), str(trj), topology_format="PRMTOP",
                         format="DCD")
        ca = u.select_atoms("protein and name CA")
        lig = u.select_atoms("resname LIG and not name H*")
        if not len(ca) or not len(lig):
            report.append({"run": tag, "reason": f"selection empty: {len(ca)} CA, {len(lig)} ligand"})
            return None

        # ERRORS #295. A protein split across the boundary gives a C-alpha extent
        # larger than the box and a superposed RMSF an order of magnitude high,
        # with no exception raised. Measure the extent under the exact minimum
        # image and quarantine rather than measure.
        u.trajectory[0]
        box = u.dimensions
        pos = ca.positions
        d = minimize_vectors(pos - pos.mean(axis=0), box=box)
        extent = float(np.linalg.norm(d, axis=1).max() * 2.0)
        shortest = float(min(box[:3]))
        report.append({"run": tag, "reason": None, "pbc_extent_A": round(extent, 2),
                       "shortest_box_vector_A": round(shortest, 2),
                       "split": bool(extent > SPLIT_TOLERANCE * shortest)})
        if extent > SPLIT_TOLERANCE * shortest:
            report.append({"run": tag, "reason":
                           f"protein extent {extent:.1f} A against shortest box vector "
                           f"{shortest:.1f} A: split across the periodic boundary"})
            return None

        n_frames = len(u.trajectory)
        align.AlignTraj(u, u, select="protein and name CA", in_memory=True).run()

        rmsf = rms.RMSF(ca).run().results.rmsf
        mean_ca = np.zeros((len(ca), 3))
        lig_com = np.zeros(3)
        chi1_counts: dict[int, np.ndarray] = {}

        # chi1 atom quadruples, resolved once against the reference frame.
        quads = []
        for res in ca.residues:
            names = set(res.atoms.names)
            cg = next((c for c in CHI1_CG if c in names), None)
            if cg is None or "CB" not in names or "N" not in names or "CA" not in names:
                continue
            idx = [res.atoms.select_atoms(f"name {n}")[0].index for n in ("N", "CA", "CB", cg)]
            quads.append((res.resid, idx))
            chi1_counts[res.resid] = np.zeros(3, dtype=float)

        for _ in u.trajectory:
            mean_ca += ca.positions
            lig_com += lig.center_of_mass()
            p = u.atoms.positions
            for resid, idx in quads:
                b1 = minimize_vectors(p[idx[1]] - p[idx[0]], box=u.dimensions)
                b2 = minimize_vectors(p[idx[2]] - p[idx[1]], box=u.dimensions)
                b3 = minimize_vectors(p[idx[3]] - p[idx[2]], box=u.dimensions)
                n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
                m = np.cross(n1, b2 / np.linalg.norm(b2))
                ang = np.degrees(np.arctan2(np.dot(m, n2), np.dot(n1, n2)))
                chi1_counts[resid][_rotamer_bin(np.array([ang]))[0]] += 1.0

        mean_ca /= n_frames
        lig_com /= n_frames
        return {"tag": tag, "resids": ca.residues.resids.copy(), "rmsf": rmsf,
                "mean_ca": mean_ca, "lig_com": lig_com, "chi1": chi1_counts,
                "n_frames": n_frames, "box": box,
                "resnames": np.array([r.resname for r in ca.residues])}
    except Exception as exc:                                    # noqa: BLE001
        report.append({"run": tag, "reason": f"{type(exc).__name__}: {exc}"})
        return None


def build(root: Path, lam: str, seed: int) -> tuple[pd.DataFrame, pd.DataFrame, list, list]:
    from MDAnalysis.lib.distances import minimize_vectors

    rng = np.random.default_rng(seed)
    quarantine: list = []
    notes: list = []
    res_rows, pk_rows = [], []

    for edge in EDGES:
        runs = {f"{a}/{r}": _read_run(root, a, r, edge, lam, quarantine) for a, r in RUNS}
        have_off = [k for k in runs if k.startswith("gcmc_off") and runs[k] is not None]
        on = runs.get("gcmc_on/rep1")
        if on is None or len(have_off) < 2:
            notes.append(f"{edge}: skipped, on={on is not None}, off replicates={len(have_off)}")
            continue

        off = [runs[k] for k in have_off]
        resids = on["resids"]
        if not all(np.array_equal(o["resids"], resids) for o in off):
            notes.append(f"{edge}: skipped, residue indices disagree between runs")
            continue

        rmsf_on = on["rmsf"]
        rmsf_off = np.vstack([o["rmsf"] for o in off])
        rmsf_off_mean = rmsf_off.mean(axis=0)
        arm_delta = np.abs(rmsf_on - rmsf_off_mean)
        null_delta = np.mean([np.abs(a - b) for a, b in itertools.combinations(rmsf_off, 2)], axis=0)

        # Random control: permute the run labels, then recompute the identical
        # statistic. One label set is drawn per edge under the caller's seed.
        allr = [rmsf_on] + list(rmsf_off)
        perm = rng.permutation(len(allr))
        pr_on, pr_off = allr[perm[0]], np.vstack([allr[i] for i in perm[1:]])
        random_delta = np.abs(pr_on - pr_off.mean(axis=0))

        centre = np.mean([o["lig_com"] for o in off], axis=0)
        mean_struct = np.mean([o["mean_ca"] for o in off], axis=0)
        box = off[0]["box"]
        dist = np.linalg.norm(minimize_vectors(mean_struct - centre, box=box), axis=1)

        for i, resid in enumerate(resids):
            res_rows.append({
                "edge": edge, "resid": int(resid), "resname": str(on["resnames"][i]),
                "block": f"{edge}_b{i // BLOCK:02d}",
                "dist_to_sphere_A": float(dist[i]),
                "rmsf_on_A": float(rmsf_on[i]), "rmsf_off_mean_A": float(rmsf_off_mean[i]),
                "arm_delta_A": float(arm_delta[i]), "null_delta_A": float(null_delta[i]),
                "random_delta_A": float(random_delta[i]),
                "n_off_replicates": len(off), "n_frames_on": on["n_frames"],
            })

        # Pocket side chains, chosen on the off arm so the selection does not
        # depend on the quantity under test.
        pocket = [i for i in range(len(resids)) if dist[i] <= POCKET_CUTOFF + 10.0]
        for i in pocket:
            resid = int(resids[i])
            if resid not in on["chi1"]:
                continue
            h_on = on["chi1"][resid]
            h_off = [o["chi1"][resid] for o in off if resid in o["chi1"]]
            if len(h_off) < 2 or h_on.sum() == 0:
                continue
            shift = float(np.mean([_tvd(h_on, h) for h in h_off]))
            null = float(np.mean([_tvd(a, b) for a, b in itertools.combinations(h_off, 2)]))
            hall = [h_on] + h_off
            p2 = rng.permutation(len(hall))
            rnd = float(np.mean([_tvd(hall[p2[0]], hall[j]) for j in p2[1:]]))
            pk_rows.append({
                "edge": edge, "resid": resid, "resname": str(on["resnames"][i]),
                "pocket_residue": f"{edge}_{resid}",
                "dist_to_lig_A": float(dist[i]),
                "chi1_shift": shift, "chi1_null": null, "chi1_random": rnd,
                "exceeds_seed_envelope": int(shift > null),
            })

    return pd.DataFrame(res_rows), pd.DataFrame(pk_rows), quarantine, notes


def selftest() -> int:
    """Two-sided, on synthetic data, before any real number is computed.

    KNOWN GOOD  a profile whose between-arm change decays with distance must give
                a clearly negative Spearman, which is what a refuted C1 looks like.
    KNOWN BAD   a profile with no distance dependence must give a Spearman near
                zero, which is what an agreeing C1 looks like. A test that only
                checks the first would pass on a function that always returns a
                negative number.
    Plus: the rotamer distance is a metric (zero on identity, one on disjoint
    support), and the bin edges put a known angle in the intended bin.
    """
    from scipy.stats import spearmanr
    ok = True
    d = np.linspace(2.0, 30.0, 140)
    rng = np.random.default_rng(0)

    good = np.exp(-d / 6.0) + rng.normal(0, 0.01, d.size)
    r_good = spearmanr(good, d).statistic
    print(f"  known-good decaying profile: rho = {r_good:+.3f} (want strongly negative)")
    ok &= r_good < -0.8

    bad = rng.normal(0.5, 0.05, d.size)
    r_bad = spearmanr(bad, d).statistic
    print(f"  known-bad flat profile:      rho = {r_bad:+.3f} (want near zero)")
    ok &= abs(r_bad) < 0.25

    same = _tvd(np.array([10.0, 5.0, 1.0]), np.array([20.0, 10.0, 2.0]))
    disj = _tvd(np.array([10.0, 0.0, 0.0]), np.array([0.0, 0.0, 7.0]))
    print(f"  tvd identical shape = {same:.3f} (want 0.000); disjoint = {disj:.3f} (want 1.000)")
    ok &= abs(same) < 1e-9 and abs(disj - 1.0) < 1e-9

    bins = _rotamer_bin(np.array([-65.0, 180.0, 65.0]))
    print(f"  chi1 bins for -65, 180, +65 = {bins.tolist()} (want [0, 1, 2])")
    ok &= bins.tolist() == [0, 1, 2]

    print("SELFTEST", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", type=Path)
    ap.add_argument("--lam", default="0.00000")
    ap.add_argument("--residues", type=Path)
    ap.add_argument("--pocket", type=Path)
    ap.add_argument("--report", type=Path)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    res, pk, quarantine, notes = build(a.runs, a.lam, a.seed)
    lines = [f"gcmc_conformation, lambda = {a.lam}, seed = {a.seed}",
             f"residue rows {len(res)}, pocket rows {len(pk)}",
             f"edges kept {sorted(res['edge'].unique()) if len(res) else []}",
             f"blocks {res['block'].nunique() if len(res) else 0}"]
    if len(pk):
        moved = pk[pk.exceeds_seed_envelope == 1]
        lines.append(f"pocket side chains whose chi1 shift exceeds the seed envelope: "
                     f"{len(moved)} of {len(pk)}")
        for _, r in moved.sort_values("chi1_shift", ascending=False).head(15).iterrows():
            lines.append(f"    {r.edge} {r.resname}{r.resid} shift {r.chi1_shift:.3f} "
                         f"against seed {r.chi1_null:.3f} at {r.dist_to_lig_A:.1f} A")
    pbc = [q for q in quarantine if q.get("reason") is None]
    bad = [q for q in quarantine if q.get("reason") is not None]
    lines.append(f"PERIODIC BOUNDARY CHECK (ERRORS #295), {len(pbc)} runs read:")
    for q in pbc:
        lines.append(f"    {q['run']}: C-alpha extent {q['pbc_extent_A']} A against "
                     f"shortest box vector {q['shortest_box_vector_A']} A, "
                     f"split={q['split']}")
    lines.append(f"QUARANTINED RUNS: {len(bad)}")
    lines += [f"    {q['run']}: {q['reason']}" for q in bad]
    lines += [f"    NOTE {n}" for n in notes]
    report = "\n".join(lines)
    print(report)

    a.residues.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(a.residues, index=False)
    pk.to_csv(a.pocket, index=False)
    a.report.write_text(report + "\n")
    (a.report.parent / "quarantine.json").write_text(json.dumps(quarantine, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
