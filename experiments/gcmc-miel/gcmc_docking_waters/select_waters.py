#!/usr/bin/env python
"""Per-ligand water selection: which of a receptor's hydration sites survive a pose.

    python select_waters.py --receptor A71EV2A-x1346a --cells data/cells.csv \
        --sites data/gcmc/A71EV2A-x1346a/sites.csv --pose-dir data/dry_poses \
        --frame-ids data/frame_ca_ids_full.npy --outdir data/watered \
        --report data/waters/A71EV2A-x1346a.csv --clash 2.6

THE ONE THING THAT DIFFERS BETWEEN THE THREE GCMC ARMS
-------------------------------------------------------
Which pose defines the displacement. Nothing else: same receptor, same
hydration sites from the same grand canonical run, same number of waters kept.

  gcmc_self     this cell's own gnina top-1 pose from the DRY run, job 66901.
                THE METHOD. Available at docking time; no crystal pose is read.
  gcmc_perm     the top-1 dry pose of a DIFFERENT ligand docked into the SAME
                receptor, named in `cells.csv` as `perm_ligand`. THE RANDOM
                CONTROL: matched receptor, matched site pool, matched count,
                wrong ligand. Section 66 could not build this from deposited
                waters because the far-water pool is empty; GCMC makes its own.
  gcmc_oracle   this cell's crystal pose. AN ORACLE. It reads the answer the
                metric is scored against and is never a method.

THE SELECTION RULE, FIXED BEFORE ANY DOCKING
---------------------------------------------
1. Take the receptor's hydration sites, sorted by occupancy descending.
2. Displace every site whose oxygen lies within `--clash` of a heavy atom of the
   defining pose. 2.6 A is below a hydrogen bond, 2.8 to 3.0 A, so a water
   donating or accepting to the ligand survives while an overlapping one does
   not.
3. Keep the top `k_waters` survivors, where `k_waters` is how many deposited
   waters that receptor contributed in job 67952. Count-matching to the
   deposited arm is what makes the comparison a comparison of PLACEMENT RULES
   rather than of how much water was added.
4. If fewer than `k_waters` survive, keep every survivor and top up from the
   displaced sites in occupancy order. Recorded per cell as `n_topped_up`, never
   silent: a topped-up water is one the pose said to remove, so a cell with many
   of them is a cell where the count match had to override the displacement.

THE FRAME, WHICH IS WHERE THIS COULD GO WRONG SILENTLY
-------------------------------------------------------
gnina writes poses in the RECEPTOR's frame. The hydration sites are in that same
frame, because the grand canonical run used the receptor's own deposited
coordinates and its protein was frozen. So the dry pose and the sites need no
transform between them, and self and perm arms are computed directly.

The CRYSTAL pose is not in that frame. It belongs to the ligand's own crystal
structure, and job 66901 compares them by superposing receptor R onto the
ligand's receptor L on the CA positions common to all 493. The oracle arm needs
the inverse of that map, crystal pose into the receptor frame, and it is applied
here from the same `frame_ca_ids_full.npy` job 66901 used, through the same
`pocket_ca` and `kabsch` imported from `cluster/crossdock_array.py` rather than
rewritten. A second implementation of a superposition is a second answer.

The check that can fail: a crystal pose mapped into the receptor frame must land
in the pocket. Every cell's mapped pose is required to sit within
`--max-pose-to-centre` of the GCMC sphere centre, and a cell that does not is
quarantined with a reason rather than watered from a pose in the wrong place.

WHAT ONE ROW OF THE REPORT MEANS
--------------------------------
One (cell, arm). `n_retained` is how many waters went into that arm's receptor
file, `n_displaced` how many sites the defining pose removed, and
`n_obstructing` how many RETAINED waters lie within `--obstruct` of the cell's
CRYSTAL ligand. It is a diagnostic and enters no selection: it is the quantity
section 66's mechanism is about, waters sitting where the right answer has to go.

THE OBSTRUCTION CUTOFF IS NOT THE DISPLACEMENT CUTOFF. At 2.6 A for both, the
oracle arm returns exactly zero on every cell BY CONSTRUCTION, since it
displaced everything within 2.6 A of the crystal pose in the first place, and a
number fixed by the construction it is checking is not a check. The oracle's
zero is therefore stated as a property of the design and never quoted as a
result.

2.0 A is used because it is a genuine steric overlap, where 2.6 A also counts
waters at hydrogen-bonding distance from the ligand, which are not obstructing
it. It does not change any conclusion: on the same 40 pilot cells the method
leads its control 0.57 to 0.80 at 2.0 A and 1.27 to 1.48 at 2.6 A, the same
direction either way (`data/selection_design.csv`). ERRORS #311.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "cluster"))
from crossdock_array import kabsch, pocket_ca  # noqa: E402

ARMS = ("gcmc_self", "gcmc_perm", "gcmc_oracle")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--receptor", required=True)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--sites", required=True, type=Path)
    p.add_argument("--pose-dir", required=True, type=Path)
    p.add_argument("--frame-ids", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--clash", type=float, default=2.6)
    p.add_argument("--obstruct", type=float, default=2.0,
                   help="a kept water this close to a crystal ligand heavy atom "
                        "is obstructing. It is DELIBERATELY not the displacement "
                        "cutoff: measured at the cutoff that defined the "
                        "displacement, the oracle is zero by construction and "
                        "the diagnostic cannot fail")
    p.add_argument("--arms", nargs="+", default=list(ARMS),
                   help="which arms to build; the cutoff sensitivity needs only "
                        "the method arm, and building the other two again at a "
                        "cutoff the headline does not use would cost docking "
                        "time for a contrast nobody asked for")
    p.add_argument("--max-pose-to-centre", type=float, default=20.0)
    return p.parse_args(argv)


def sdf_heavy_xyz(sdf: Path) -> np.ndarray:
    lines = sdf.read_text().splitlines()
    n_atoms = int(lines[3][:3])
    xyz = [[float(ln[0:10]), float(ln[10:20]), float(ln[20:30])]
           for ln in lines[4:4 + n_atoms] if ln[31:34].strip() != "H"]
    return np.asarray(xyz, dtype=float).reshape(-1, 3)


def top1_pose_xyz(sdf: Path) -> np.ndarray:
    """Heavy atoms of the FIRST record of a gnina output, which is its top pose.

    gnina writes modes in rank order, so record 1 is rank 1. Read by column
    rather than with RDKit because only coordinates are wanted and a docked pose
    may not sanitise.
    """
    return sdf_heavy_xyz(sdf)


def write_watered(prepared: Path, waters: np.ndarray, dest: Path) -> int:
    """`_prepared.pdb` with water OXYGENS appended as HETATM, in chain W.

    The same construction job 67952 used, so the arms differ in water positions
    and in nothing else. Oxygen only: the deposited waters in this dataset carry
    no hydrogens either, and gnina needs the excluded volume and the acceptor.
    Appended before any END record, with serial numbers continuing from the
    protein, so the file stays one valid model.
    """
    lines = [ln for ln in prepared.read_text().splitlines()
             if not ln.startswith(("END", "CONECT", "MASTER"))]
    serial = 0
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")):
            try:
                serial = max(serial, int(ln[6:11]))
            except ValueError:
                pass
    out = list(lines)
    for i, (x, y, z) in enumerate(waters, start=1):
        serial += 1
        out.append(f"HETATM{serial:5d}  O   HOH W{i:4d}    "
                   f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           O")
    out.append("END")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("\n".join(out) + "\n")
    return len(waters)


def select(sites_xyz: np.ndarray, occ: np.ndarray, pose_xyz: np.ndarray,
           k: int, clash: float):
    """Sites kept, given a pose that displaces them and a count to match.

    Returns (indices kept, n_displaced, n_topped_up). Sites arrive in occupancy
    order, so `argsort` is not repeated here and the order is the tie-break.
    """
    if len(sites_xyz) == 0 or k == 0:
        return np.zeros(0, dtype=int), 0, 0
    d = np.linalg.norm(sites_xyz[:, None, :] - pose_xyz[None, :, :], axis=2).min(axis=1)
    survivors = np.flatnonzero(d >= clash)
    displaced = np.flatnonzero(d < clash)
    keep = survivors[:k]
    topped = 0
    if len(keep) < k:
        topped = min(k - len(keep), len(displaced))
        keep = np.concatenate([keep, displaced[:topped]])
    return keep, int(len(displaced)), int(topped)


def main(argv=None) -> int:
    a = parse_args(argv)
    cells = pd.read_csv(a.cells)
    mine = cells[cells.receptor == a.receptor].copy()
    if mine.empty:
        raise SystemExit(f"{a.receptor}: no cells")

    sites = pd.read_csv(a.sites)
    sites_xyz = sites[["x", "y", "z"]].to_numpy(dtype=float)
    occ = sites.occupancy.to_numpy(dtype=float)
    if len(sites) and not np.all(np.diff(occ) <= 1e-12):
        raise SystemExit(f"{a.sites}: sites are not in occupancy order")

    frame_ids = np.load(a.frame_ids)
    receptor_pdb = Path(mine.receptor_pdb.iloc[0])
    ca_receptor, got = pocket_ca(receptor_pdb, frame_ids)
    if len(got) != len(frame_ids):
        raise SystemExit(f"{receptor_pdb}: {len(got)}/{len(frame_ids)} frame CAs")
    centre = sdf_heavy_xyz(Path(mine.autobox_sdf.iloc[0])).mean(axis=0)

    # Every cell's dry top-1 pose, in the receptor frame, keyed by ligand: the
    # perm arm needs another ligand's pose in THIS receptor, so they are all
    # loaded once.
    poses, quarantine = {}, []
    for _, r in mine.iterrows():
        f = a.pose_dir / f"{r.cell}.sdf"
        if not f.exists() or f.stat().st_size == 0:
            quarantine.append(dict(cell=r.cell, arm="all", reason="dry pose absent or empty"))
            continue
        try:
            poses[r.ligand] = top1_pose_xyz(f)
        except (ValueError, IndexError) as e:
            quarantine.append(dict(cell=r.cell, arm="all",
                                   reason=f"unreadable dry pose: {type(e).__name__}"))

    ca_cache: dict[str, np.ndarray] = {}
    rows = []
    for _, r in mine.iterrows():
        if r.ligand not in poses:
            continue
        # The crystal pose, mapped from the ligand's own frame into this
        # receptor's. Job 66901 maps the other way, receptor onto ligand, so
        # this is that transform inverted.
        if r.ligand_pdb not in ca_cache:
            arr, got_l = pocket_ca(Path(r.ligand_pdb), frame_ids)
            if len(got_l) != len(frame_ids):
                quarantine.append(dict(cell=r.cell, arm="gcmc_oracle",
                                       reason="ligand receptor missing frame CAs"))
                continue
            ca_cache[r.ligand_pdb] = arr
        R_rot, pc, qc = kabsch(ca_receptor, ca_cache[r.ligand_pdb])
        crystal_L = sdf_heavy_xyz(Path(r.ligand_sdf))
        crystal_R = (crystal_L - qc) @ R_rot.T + pc
        if np.linalg.norm(crystal_R.mean(axis=0) - centre) > a.max_pose_to_centre:
            quarantine.append(dict(
                cell=r.cell, arm="gcmc_oracle",
                reason=f"mapped crystal pose {np.linalg.norm(crystal_R.mean(axis=0)-centre):.1f} A "
                       f"from the sphere centre"))
            continue

        defining = {"gcmc_self": poses[r.ligand],
                    "gcmc_perm": poses.get(r.perm_ligand),
                    "gcmc_oracle": crystal_R}
        for arm in a.arms:
            pose = defining[arm]
            if pose is None:
                quarantine.append(dict(cell=r.cell, arm=arm,
                                       reason=f"control partner {r.perm_ligand} has no dry pose"))
                continue
            keep, n_disp, n_top = select(sites_xyz, occ, pose, int(r.k_waters), a.clash)
            kept_xyz = sites_xyz[keep]
            # `receptor_pdb` in the cross-dock manifest IS the dry
            # `_prepared.pdb`, verified to carry zero HETATM in job 67952's own
            # per-receptor check, so the watered file differs from the dry arm's
            # receptor by the appended waters and by nothing else.
            n = write_watered(receptor_pdb, kept_xyz,
                              a.outdir / arm / f"{r.cell}.pdb")
            if len(kept_xyz):
                d_cr = np.linalg.norm(kept_xyz[:, None, :] - crystal_R[None, :, :],
                                      axis=2).min(axis=1)
                n_obs = int((d_cr < a.obstruct).sum())
                min_d = float(d_cr.min())
            else:
                n_obs, min_d = 0, float("nan")
            rows.append(dict(cell=r.cell, arm=arm, receptor=r.receptor,
                             ligand=r.ligand, diagonal=bool(r.diagonal),
                             k_waters=int(r.k_waters), n_sites=len(sites),
                             n_retained=n, n_displaced=n_disp, n_topped_up=n_top,
                             n_obstructing=n_obs, min_water_to_crystal=min_d,
                             mean_occupancy_retained=float(occ[keep].mean())
                             if len(keep) else float("nan")))

    a.report.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(a.report, index=False)
    qpath = a.report.with_name(a.report.stem + "_quarantine.csv")
    pd.DataFrame(quarantine, columns=["cell", "arm", "reason"]).to_csv(qpath, index=False)
    print(f"{a.receptor}: {len(rows)} (cell, arm) rows, {len(quarantine)} quarantined, "
          f"{len(sites)} sites, k={int(mine.k_waters.iloc[0])}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
