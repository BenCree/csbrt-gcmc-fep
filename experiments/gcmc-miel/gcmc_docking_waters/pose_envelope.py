#!/usr/bin/env python
"""Does the ligand actually sit inside the sphere the waters were computed in?

    python pose_envelope.py --cells data/cells.csv \
        --frame-ids data/frame_ca_ids_full.npy --pose-dir data/dry_poses \
        --radius 8.0 --threshold 20.0 --out data/pose_envelope.csv \
        --report logs/pose_envelope.txt --figure figures/pose_envelope.png

WHY THIS EXISTS, AND WHY IT RUNS BEFORE THE FULL SUBMISSION
------------------------------------------------------------
The grand canonical run places waters inside an 8 A sphere on the receptor's own
crystal ligand centroid. `select_waters.py` refuses a cell whose mapped crystal
pose lands more than 20 A from that centre, and five cells tripped it at 20.3 to
20.9 A. Five failures at almost the same distance is a population, not five
accidents, and a threshold at 20 A says nothing about a cell at 12 A.

A cell whose ligand sits well outside the sphere is docked into a water map
computed somewhere else, and NOTHING in the output would say so: the docking
succeeds, an RMSD comes back, and the waters simply describe a different piece
of the protein. That is the shape this project has been caught by before, most
recently in ERRORS #311, where a threshold caught the extreme case and the rest
went unexamined.

So this reports the whole distribution over every cell rather than the tail that
exceeded a cutoff. What would make the threshold adequate is a bimodal
distribution with a clean gap: a bulk of cells inside the sphere and a handful
far outside. What would make it inadequate is a continuous tail.

WHAT IS MEASURED, and the centroid is the weakest of the three
--------------------------------------------------------------
A centroid can sit inside the sphere while half the ligand hangs out of it, so
the quantity that actually answers the question is the FRACTION OF HEAVY ATOMS
inside, reported for the crystal pose and for the dry docked pose separately.

`ca_rmsd_after_superposition` separates the two explanations the distance cannot.
A large distance with a small CA residual means the two structures superpose
well and the ligand genuinely binds elsewhere. A large distance with a large CA
residual means the superposition failed and the mapped pose is an artefact.

WHAT ONE ROW MEANS. One cell: how far its crystal ligand and its dry docked pose
sit from the centre of the sphere its waters came from, and how much of each
lies inside that sphere.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "cluster"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from crossdock_array import kabsch, pocket_ca  # noqa: E402
from cohort import sdf_heavy_xyz  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--frame-ids", required=True, type=Path)
    p.add_argument("--pose-dir", required=True, type=Path)
    p.add_argument("--radius", type=float, default=8.0)
    p.add_argument("--threshold", type=float, default=20.0,
                   help="the refusal cutoff select_waters.py already applies")
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--figure", required=True, type=Path)
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    cells = pd.read_csv(a.cells)
    frame_ids = np.load(a.frame_ids)

    ca_cache: dict[str, np.ndarray] = {}

    def ca(path: str):
        if path not in ca_cache:
            arr, got = pocket_ca(Path(path), frame_ids)
            ca_cache[path] = arr if len(got) == len(frame_ids) else None
        return ca_cache[path]

    centre_cache: dict[str, np.ndarray] = {}
    rows, notes = [], []
    for _, r in cells.iterrows():
        P, Q = ca(r.receptor_pdb), ca(r.ligand_pdb)
        if P is None or Q is None:
            notes.append(f"{r.cell}: frame CA set incomplete")
            continue
        if r.autobox_sdf not in centre_cache:
            centre_cache[r.autobox_sdf] = sdf_heavy_xyz(Path(r.autobox_sdf)).mean(axis=0)
        centre = centre_cache[r.autobox_sdf]

        R_rot, pc, qc = kabsch(P, Q)
        ca_res = float(np.sqrt(((((P - pc) @ R_rot + qc) - Q) ** 2).sum(axis=1).mean()))
        crystal = (sdf_heavy_xyz(Path(r.ligand_sdf)) - qc) @ R_rot.T + pc
        d_cr = np.linalg.norm(crystal - centre, axis=1)

        f = a.pose_dir / f"{r.cell}.sdf"
        if f.exists() and f.stat().st_size:
            try:
                dry = sdf_heavy_xyz(f)
                d_dry = np.linalg.norm(dry - centre, axis=1)
                dry_cent = float(np.linalg.norm(dry.mean(axis=0) - centre))
                dry_frac = float((d_dry <= a.radius).mean())
                dry_max = float(d_dry.max())
            except (ValueError, IndexError):
                dry_cent = dry_frac = dry_max = np.nan
        else:
            dry_cent = dry_frac = dry_max = np.nan

        rows.append(dict(
            cell=r.cell, ligand=r.ligand, receptor=r.receptor,
            diagonal=bool(r.diagonal), in_q41=bool(r.in_q41),
            crystal_centroid_dist=float(np.linalg.norm(crystal.mean(axis=0) - centre)),
            crystal_frac_in_sphere=float((d_cr <= a.radius).mean()),
            crystal_max_atom_dist=float(d_cr.max()),
            dry_centroid_dist=dry_cent, dry_frac_in_sphere=dry_frac,
            dry_max_atom_dist=dry_max,
            ca_rmsd_after_superposition=ca_res,
            refused_by_threshold=bool(np.linalg.norm(crystal.mean(axis=0) - centre)
                                      > a.threshold)))

    df = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)

    d = df.crystal_centroid_dist
    lines = [f"{len(df)} cells, {df.ligand.nunique()} ligands, "
             f"{df.receptor.nunique()} receptors",
             f"sphere radius {a.radius} A, refusal threshold {a.threshold} A",
             "",
             "crystal pose centroid to sphere centre, the full distribution:"]
    for q in (50, 75, 90, 95, 99, 99.5, 100):
        lines.append(f"  p{q:<5g} {np.percentile(d, q):7.2f} A")
    lines += ["",
              "  cells in each band, which is what says whether the threshold "
              "catches a population or a tail:"]
    edges = [0, a.radius, 10, 12, 15, a.threshold, 25, 1e9]
    names = [f"<= {a.radius:g} (inside the sphere)", f"{a.radius:g} to 10",
             "10 to 12", "12 to 15", f"15 to {a.threshold:g}",
             f"{a.threshold:g} to 25", "> 25"]
    for lo, hi, nm in zip(edges[:-1], edges[1:], names):
        n = int(((d > lo) & (d <= hi)).sum())
        lines.append(f"    {nm:<28s} {n:5d}  {100*n/len(df):6.2f}%")
    lines += ["",
              "fraction of crystal heavy atoms inside the sphere, which is the "
              "quantity that matters (a centroid can be inside while half the "
              "ligand hangs out):"]
    for thr in (1.0, 0.9, 0.75, 0.5, 0.25, 0.0):
        n = int((df.crystal_frac_in_sphere >= thr).sum())
        lines.append(f"  >= {thr:4.2f} of atoms inside: {n:5d}  {100*n/len(df):6.2f}%")
    lines.append(f"  median fraction inside {df.crystal_frac_in_sphere.median():.3f}; "
                 f"cells with NO atom inside: "
                 f"{int((df.crystal_frac_in_sphere == 0).sum())}")
    dd = df.dropna(subset=["dry_frac_in_sphere"])
    if len(dd):
        lines += ["",
                  f"the DRY docked pose, on {len(dd)} cells: median fraction inside "
                  f"{dd.dry_frac_in_sphere.median():.3f}, cells with no atom inside "
                  f"{int((dd.dry_frac_in_sphere == 0).sum())}"]
    far = df[d > a.radius]
    if len(far):
        lines += ["",
                  "is a large distance a different site or a failed superposition?",
                  f"  cells beyond the sphere radius: {len(far)}",
                  f"  their CA residual after superposition: median "
                  f"{far.ca_rmsd_after_superposition.median():.3f} A, max "
                  f"{far.ca_rmsd_after_superposition.max():.3f} A",
                  f"  all cells' CA residual: median "
                  f"{df.ca_rmsd_after_superposition.median():.3f} A, max "
                  f"{df.ca_rmsd_after_superposition.max():.3f} A"]
    if notes:
        lines += ["", "NOTES"] + ["  " + n for n in notes[:20]]
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    ax[0].hist(d, bins=np.arange(0, max(30, d.max()) + 1, 0.5), color="#1f77b4")
    ax[0].axvline(a.radius, ls="--", lw=1.2, color="#2ca02c", label=f"sphere {a.radius:g} A")
    ax[0].axvline(a.threshold, ls="--", lw=1.2, color="#d62728",
                  label=f"refusal {a.threshold:g} A")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("crystal pose centroid to sphere centre (A)")
    ax[0].set_ylabel("cells (log)")
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].hist(df.crystal_frac_in_sphere, bins=np.arange(0, 1.05, 0.05),
               color="#ff7f0e")
    ax[1].set_xlabel("fraction of crystal heavy atoms inside the sphere")
    ax[1].set_ylabel("cells")
    ax[2].scatter(df.ca_rmsd_after_superposition, d, s=4, alpha=0.2,
                  color="#7f7f7f", edgecolors="none")
    ax[2].axhline(a.radius, ls="--", lw=1, color="#2ca02c")
    ax[2].axhline(a.threshold, ls="--", lw=1, color="#d62728")
    ax[2].set_xlabel("CA residual after superposition (A)")
    ax[2].set_ylabel("centroid to sphere centre (A)")
    fig.suptitle(f"Does the ligand sit in the sphere its waters came from? "
                 f"A71EV2A, {len(df)} cells over {df.ligand.nunique()} ligands. "
                 f"One point is one cell. No docking involved.", fontsize=9)
    fig.tight_layout()
    a.figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.figure, dpi=150)
    return 0


if __name__ == "__main__":
    sys.exit(main())
