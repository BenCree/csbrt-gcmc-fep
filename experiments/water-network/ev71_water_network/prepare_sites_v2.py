"""Select each site's water by its RECORDED IDENTITY, not by distance.

The first attempt matched site centres to the nearest water oxygen and scored
bulk solvent, because the hydration-site catalogue is expressed in the density
analysis's aligned frame while the restart file is in the raw simulation frame.
Every assigned water sat a median 24.3 A from the ligand and every energy came
back at about +0.16 kcal/mol. With 4681 waters in the box, any arbitrary point
has one within 3 A, so the 1.4 A assignment check could not fail in the way that
mattered.

This avoids the problem rather than fixing it. `assigned_water_residue` in the
frame-site series records WHICH residue occupies each site in each frame, so the
molecule is selected by index from the topology and no coordinate transform is
involved at all.

THE FRAME MATTERS AND IS CHECKED. `-loch-ghosts.rst7` corresponds to frame 0 of
the series: assignments from frame 0 put the waters a median 3.2 A from the
ligand, while frame 1249 or 2499 put them at 29.5 A. The frame is an argument,
and every selected water is REFUSED if it lies further from the pocket than a
stated cutoff, which is a check that can actually fail because it is testing the
thing that went wrong.
"""
from __future__ import annotations
import argparse, sys
from pathlib import Path

import numpy as np

IONS = {"WAT", "HOH", "NA", "CL", "K", "MG", "ZN", "NA+", "CL-"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prmtop", required=True); ap.add_argument("--rst7", required=True)
    ap.add_argument("--series", required=True, help="the *-frame-site-series.npz")
    ap.add_argument("--frame", type=int, default=0)
    ap.add_argument("--pocket-cutoff", type=float, default=6.0)
    ap.add_argument("--max-water-to-pocket", type=float, default=8.0,
                    help="a selected water further than this is refused, which is the "
                         "check that catches a frame mismatch")
    ap.add_argument("--out", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    import MDAnalysis as mda
    from MDAnalysis.topology.guessers import guess_atom_element
    SYM = {s: i for i, s in enumerate(
        "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca".split())}
    def znum(ag):
        return np.array([SYM.get(guess_atom_element(n).capitalize(), 0) for n in ag.names], int)

    z = np.load(a.series)
    ids = [str(s) for s in z["site_ids"]]
    occ, wid = z["occupied"][a.frame], z["assigned_water_residue"][a.frame]
    u = mda.Universe(a.prmtop, a.rst7, format="INPCRD")
    lig = max((r for r in u.residues if r.resname not in IONS and len(r.atoms) > 10),
              key=lambda r: len(r.atoms))
    Lz, Lx = znum(lig.atoms), lig.atoms.positions
    prot = u.select_atoms("protein")
    d = np.linalg.norm(prot.positions[:, None, :] - Lx[None, :, :], axis=2).min(axis=1)
    pocket = u.residues[np.unique(prot.resindices[d <= a.pocket_cutoff])].atoms
    Pz, Px = znum(pocket), pocket.positions
    say(f"frame {a.frame}: ligand {lig.resname} {len(Lz)} atoms; pocket {len(Pz)} atoms; "
        f"{int(occ.sum())} of {len(ids)} sites occupied")

    keep_ids, wz, wx, dpock, refused = [], [], [], [], []
    for sid, o, rid in zip(ids, occ, wid):
        if not o:
            refused.append((sid, "site empty in this frame")); continue
        r = u.residues[int(rid)]
        if r.resname not in ("WAT", "HOH"):
            refused.append((sid, f"recorded residue {rid} is {r.resname}, not water")); continue
        dp = float(np.linalg.norm(r.atoms.positions[:, None, :] - Px[None, :, :], axis=2).min())
        if dp > a.max_water_to_pocket:
            refused.append((sid, f"water {dp:.1f} A from the pocket, beyond "
                                 f"{a.max_water_to_pocket} A")); continue
        keep_ids.append(sid); wz.append(znum(r.atoms)); wx.append(r.atoms.positions); dpock.append(dp)

    say(f"  selected {len(keep_ids)} site waters, refused {len(refused)}")
    for sid, why in refused[:8]:
        say(f"    REFUSED {sid}: {why}")
    if dpock:
        say(f"  selected waters: distance to pocket median {np.median(dpock):.2f} A, "
            f"max {max(dpock):.2f} A")
    np.savez_compressed(a.out, Pz=Pz, Px=Px, Lz=Lz, lx=Lx,
                        site_ids=np.array(keep_ids),
                        wz=np.array(wz, dtype=object), wx=np.array(wx, dtype=object),
                        dsite=np.array(dpock), frame=a.frame)
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
