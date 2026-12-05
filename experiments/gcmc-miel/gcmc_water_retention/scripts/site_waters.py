#!/usr/bin/env python3
"""Every deposited water in and near the GCMC site, with how probable and how smeared it is.

THE POINT (project owner, 2026-11-13): "we want to start from xstal water and in reality its
probability and arbitrarily assigned electron density can use that plus beta factors". A deposited
water is not a ground-truth position. It is a model of a blob of electron density that a
crystallographer decided was a water, and it carries an occupancy, which is how much of a water is
there, and a B-factor, which is how smeared it is. This script turns the deposited entry into a
table that says both, per water, so a later rule can weight by the first and set a tolerance from
the second instead of asking a hit-or-miss question against a flat 1.5 A.

THE TOLERANCE, AND ITS SOURCE. The wwPDB mmCIF dictionary defines the B column as
`Bij = 8 pi^2 Uij` (_atom_site.B_iso_or_equiv, ref. Fischer, R. X. & Tillmanns, E. (1988), Acta
Cryst. C44, 775-776), where U is the mean square displacement in A^2. So the root mean square
displacement along one axis is u = sqrt(B / (8 pi^2)): 0.616 A at B = 30, 0.872 A at B = 60. That
is `u_iso_A` and, as the owner specified, `tolerance_A` is equal to it.

THREE THINGS ABOUT THAT TOLERANCE ARE CHOICES, and all three are carried as columns rather than
decided here:
  u is the displacement along ONE axis. The radial root mean square displacement in three
  dimensions is sqrt(3) * u, which is 1.07 A at B = 30, so a three-dimensional distance compared
  against a one-dimensional sigma is a stricter test than it looks. `tolerance_3d_A` carries it.
  A tolerance tighter than the coordinate error of the structure asks for more precision than the
  refinement has. PLBenchmark records the diffraction-component precision index per target
  (`dpi` in 00_data/target.yml: 0.12, 0.15 and 0.15 A here), and `tolerance_dpi_A` is
  sqrt(u^2 + dpi^2).
  One sigma is a 1.0 A-ish ball at ordinary B values and k sigma is k times that.
  `tolerance_2sigma_A` carries k = 2.

EVERY ROW IS KEPT. A water below the occupancy floor, outside the sphere, or alternate-location
B is written with `excluded` set and the reason stated; nothing is dropped silently and the
counts in and out are both in the table.

    python site_waters.py --entry 3FLY.pdb --target p38 --sdf <site.sdf> --receptor <prepared.pdb>
        --meta <target.yml> --radius 8.0 --out data/site_waters_p38.csv
"""
from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = "/home/ben/code/projects/water-network"
sys.path.insert(0, f"{REPO}/gcmc-miel/water_placement")
import placement  # noqa: E402  read_pdb_atoms, sdf_heavy, nearest

#: B = 8 pi^2 U (wwPDB mmCIF dictionary, _atom_site.B_iso_or_equiv; Fischer & Tillmanns 1988).
EIGHT_PI_SQ = 8.0 * math.pi ** 2
#: Waters below this occupancy are excluded, with their rows kept and the reason stated. 0.5 is
#: the point at which a modelled water is less than half present; it is a declared choice.
OCCUPANCY_FLOOR = 0.5
#: Margin beyond the GCMC sphere kept in the table, so a water just outside is visible as an
#: exclusion rather than absent.
MARGIN_A = 2.0


def b_to_u(b: float) -> float:
    """Root mean square displacement along one axis, in angstrom, from the B column."""
    return math.sqrt(max(b, 0.0) / EIGHT_PI_SQ)


def resolution_of(text: str) -> float | None:
    m = re.search(r"^REMARK\s+2\s+RESOLUTION\.\s+([0-9.]+)\s+ANGSTROM", text, re.M)
    return float(m.group(1)) if m else None


def waters_with_occupancy(path: Path) -> pd.DataFrame:
    """Deposited water oxygens with occupancy, B-factor and identity.

    placement.read_pdb_atoms is the parser (one PDB reader in this repository, not two). It keeps
    the raw line, which is where the occupancy column lives: it carries `b` but not `occupancy`,
    so the field is taken from columns 55-60 of the line it kept rather than parsing the file a
    second time.
    """
    atoms = placement.read_pdb_atoms(path)
    w = atoms[atoms.resn.isin(["HOH", "WAT", "DOD"]) & atoms.name.str.startswith("O")].copy()
    w["occupancy"] = [float(ln[54:60]) if ln[54:60].strip() else 1.0 for ln in w.line]
    w["altloc"] = [ln[16] for ln in w.line]
    w["water"] = [f"{c.strip() or '_'}{r}{'' if a in (' ', '') else '_' + a}"
                  for c, r, a in zip(w.chain, w.resi, w.altloc)]
    return w.reset_index(drop=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--entry", required=True, type=Path)
    ap.add_argument("--target", required=True)
    ap.add_argument("--pdb-id", required=True)
    ap.add_argument("--sdf", required=True, type=Path, help="site.sdf: the sphere centre")
    ap.add_argument("--receptor", required=True, type=Path, help="the prepared simulation receptor")
    ap.add_argument("--meta", required=True, type=Path, help="PLBenchmark 00_data/target.yml")
    ap.add_argument("--radius", type=float, default=8.0)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--in-sphere-out", required=True, type=Path,
                    help="the same rows restricted to the waters inside the sphere and not excluded")
    a = ap.parse_args(argv)

    text = a.entry.read_text()
    resolution = resolution_of(text)
    dpi = None
    for line in a.meta.read_text().splitlines():
        if line.startswith("dpi:"):
            dpi = float(line.split(":", 1)[1])
    if dpi is None:
        raise SystemExit(f"{a.meta}: no dpi recorded; the tolerance column needs it")

    lig, _ = placement.sdf_heavy(a.sdf)
    centre = lig.mean(axis=0)
    w = waters_with_occupancy(a.entry)
    anisou = {f"{ln[21].strip() or '_'}{ln[22:27].strip()}" for ln in text.splitlines()
              if ln.startswith("ANISOU") and ln[17:20].strip() in ("HOH", "WAT", "DOD")}

    # THE FRAME. The prepared receptor the simulation uses must be in the entry's own frame, or
    # every distance below is meaningless. Checked here, on the heavy atoms the two files share,
    # and written into the table as a column so the claim that reads it can fail on it.
    rec_entry = placement.read_pdb_atoms(a.entry)
    rec_entry = rec_entry[(rec_entry.elem != "H") & ~rec_entry.resn.isin(["HOH", "WAT", "DOD"])]
    rec_prep = placement.read_pdb_atoms(a.receptor)
    rec_prep = rec_prep[(rec_prep.elem != "H") & ~rec_prep.resn.isin(["HOH", "WAT", "DOD"])]
    ca_e = rec_entry[rec_entry.name == "CA"][["x", "y", "z"]].to_numpy(float)
    ca_p = rec_prep[rec_prep.name == "CA"][["x", "y", "z"]].to_numpy(float)
    frame_worst = float(np.max(placement.nearest(ca_p, ca_e))) if len(ca_p) and len(ca_e) else float("nan")

    # THE SAME CHECK DONE PROPERLY, by residue identity rather than by nearest neighbour. The two
    # files do not hold the same residues (349 C-alpha against 347 for p38, 286 against 296 for
    # thrombin), so a nearest-neighbour maximum pairs a prepared residue that the entry does not
    # have with whatever is closest, and reports that mismatch as a frame error. Matching on
    # chain, residue number and atom name compares only atoms that are the same atom.
    key_e = {(c, r, n): (x, y, z) for c, r, n, x, y, z in
             zip(rec_entry.chain, rec_entry.resi, rec_entry.name,
                 rec_entry.x, rec_entry.y, rec_entry.z)}
    pairs = [(np.array([x, y, z]), np.array(key_e[(c, r, n)]))
             for c, r, n, x, y, z in zip(rec_prep.chain, rec_prep.resi, rec_prep.name,
                                         rec_prep.x, rec_prep.y, rec_prep.z)
             if (c, r, n) in key_e]
    if pairs:
        pp = np.array([p for p, _ in pairs])
        ee = np.array([e for _, e in pairs])
        dd = np.linalg.norm(pp - ee, axis=1)
        matched = {"n_atoms_matched": len(dd), "rmsd_matched_A": float(np.sqrt((dd ** 2).mean())),
                   "max_matched_A": float(dd.max()),
                   "frac_matched_within_0p5A": float((dd <= 0.5).mean())}
    else:
        matched = {"n_atoms_matched": 0, "rmsd_matched_A": float("nan"),
                   "max_matched_A": float("nan"), "frac_matched_within_0p5A": float("nan")}

    # THE ENTRY'S OWN LIGAND, the one the waters were modelled with. A water in contact with it was
    # modelled in a pocket that held that molecule, and an apo simulation puts water where the
    # molecule was, so this distance decides whether a retention run has to be holo.
    het = rec_entry[rec_entry.line.str.startswith("HETATM")].copy()
    lig_xyz = np.zeros((0, 3))
    lig_name = ""
    if not het.empty:
        het["key"] = het.resn + "|" + het.chain + het.resi
        lig_name = het.key.value_counts().index[0]
        lig_xyz = het[het.key == lig_name][["x", "y", "z"]].to_numpy(float)

    # PER WATER, DID ITS OWN NEIGHBOURHOOD MOVE? The frame is shared, but the prepared receptor was
    # minimised, so individual residues differ. What matters for one water is whether the atoms
    # AROUND IT moved, not whether some loop across the protein did.
    prep_key = {(c, r, n): np.array([x, y, z]) for c, r, n, x, y, z in
                zip(rec_prep.chain, rec_prep.resi, rec_prep.name,
                    rec_prep.x, rec_prep.y, rec_prep.z)}
    ent_xyz_all = rec_entry[["x", "y", "z"]].to_numpy(float)
    ent_keys = list(zip(rec_entry.chain, rec_entry.resi, rec_entry.name))

    xyz = w[["x", "y", "z"]].to_numpy(float).reshape(-1, 3)
    d_centre = np.linalg.norm(xyz - centre, axis=1) if len(xyz) else np.zeros(0)
    d_receptor = placement.nearest(xyz, rec_prep[["x", "y", "z"]].to_numpy(float))
    u = np.array([b_to_u(b) for b in w.b]) if len(w) else np.zeros(0)

    d_ligand = placement.nearest(xyz, lig_xyz) if len(xyz) else np.zeros(0)

    rows = []
    for i in range(len(w)):
        # The local environment of THIS water: matched heavy atoms within 5 A of it in the entry.
        near = np.flatnonzero(np.linalg.norm(ent_xyz_all - xyz[i], axis=1) <= 5.0)
        moved = [np.linalg.norm(prep_key[ent_keys[j]] - ent_xyz_all[j])
                 for j in near if ent_keys[j] in prep_key]
        local_rmsd = float(np.sqrt(np.mean(np.square(moved)))) if moved else float("nan")
        reasons = []
        if d_centre[i] > a.radius:
            reasons.append(f"outside the {a.radius:.1f} A GCMC sphere")
        if w.occupancy[i] < OCCUPANCY_FLOOR:
            reasons.append(f"occupancy {w.occupancy[i]:.2f} below the {OCCUPANCY_FLOOR} floor")
        if w.altloc[i] not in (" ", ""):
            reasons.append(f"alternate location {w.altloc[i]!r}")
        rows.append({
            "target": a.target, "pdb_id": a.pdb_id, "water": w.water[i],
            "x": round(float(xyz[i, 0]), 4), "y": round(float(xyz[i, 1]), 4),
            "z": round(float(xyz[i, 2]), 4),
            "occupancy": round(float(w.occupancy[i]), 3),
            "b_factor": round(float(w.b[i]), 2),
            "u_iso_A": round(float(u[i]), 4),
            "tolerance_A": round(float(u[i]), 4),
            "tolerance_2sigma_A": round(float(2 * u[i]), 4),
            "tolerance_3d_A": round(float(math.sqrt(3) * u[i]), 4),
            "tolerance_dpi_A": round(float(math.hypot(u[i], dpi)), 4),
            "dist_to_centre_A": round(float(d_centre[i]), 4),
            "dist_to_receptor_heavy_A": round(float(d_receptor[i]), 4),
            "in_sphere": int(d_centre[i] <= a.radius),
            "in_sphere_with_margin": int(d_centre[i] <= a.radius + MARGIN_A),
            "excluded": int(bool(reasons)),
            "exclusion_reason": "; ".join(reasons),
            "dist_to_entry_ligand_A": round(float(d_ligand[i]), 4) if len(d_ligand) else float("nan"),
            "contacts_entry_ligand": int(len(d_ligand) and d_ligand[i] <= 4.5),
            "local_env_rmsd_A": round(local_rmsd, 4),
            "local_env_ok": int(np.isfinite(local_rmsd) and local_rmsd <= 0.5),
            "has_anisou": int(w.water[i].split("_")[0] in anisou),
            "resolution_A": resolution, "dpi_A": dpi,
            "frame_worst_ca_A": round(frame_worst, 4),
            "ca_rmsd_matched_A": round(matched["rmsd_matched_A"], 4),
            "ca_max_matched_A": round(matched["max_matched_A"], 4),
            "frac_matched_within_0p5A": round(matched["frac_matched_within_0p5A"], 4),
            "n_atoms_matched": matched["n_atoms_matched"],
            "entry_ligand": lig_name,
        })
    df = pd.DataFrame(rows).sort_values("dist_to_centre_A")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)
    kept = df[(df.excluded == 0) & (df.in_sphere == 1)]
    # THE COHORT A RETENTION RUN WOULD SEED, as its own table: the waters inside the sphere that
    # survived every exclusion. The full table keeps every row of the entry, so nothing is lost by
    # writing this subset; what it buys is a claim whose population is the site rather than the
    # surface, which is where F3 went wrong.
    kept.to_csv(a.in_sphere_out, index=False)
    print(f"{a.target} ({a.pdb_id}, {resolution} A, dpi {dpi} A): {len(df)} deposited waters in the "
          f"entry, {int(df.in_sphere.sum())} inside the {a.radius:.1f} A sphere, {len(kept)} kept "
          f"after exclusions; occupancy {kept.occupancy.min() if len(kept) else float('nan')} to "
          f"{kept.occupancy.max() if len(kept) else float('nan')}, B {kept.b_factor.min() if len(kept) else float('nan')} "
          f"to {kept.b_factor.max() if len(kept) else float('nan')}, tolerance "
          f"{kept.tolerance_A.min() if len(kept) else float('nan')} to "
          f"{kept.tolerance_A.max() if len(kept) else float('nan')} A; worst CA offset between the "
          f"entry and the prepared receptor {frame_worst:.4f} A -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
