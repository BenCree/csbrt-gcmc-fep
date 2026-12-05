"""Four receptor preparations differing only in which waters are present.

E_int = E(pocket + waters + ligand) - E(pocket + waters) - E(ligand)

THE WATERS APPEAR IN BOTH THE COMPLEX AND THE RECEPTOR TERM, so their internal
energy and their interaction with the pocket cancel, and what survives is the
ligand's interaction with the pocket plus its interaction with those waters.
That is the quantity a scoring function would gain by knowing where the water
is, and it is why the dry arm is the paired control rather than a separate
calculation.

THE FOUR ARMS PLACE THE SAME NUMBER OF WATERS IN THE SAME POCKET.
  dry      none.
  gcmc     the top k sites by occupancy from that receptor's own apo run.
  crystal  the k deposited water oxygens nearest the ligand.
  random   k positions drawn uniformly inside the pocket, rejecting anything
           that clashes with the receptor, the ligand or another water.
k is that receptor's deposited water count, fixed in `cohort.py`. Arms differing
in count as well as position would confound the two.

WHERE THE HYDROGENS COME FROM, WHICH IS A REAL DECISION. `sites.csv` gives an
oxygen position and nothing else, and a water's orientation changes its
interaction energy. Rather than invent a geometry, each placed water is a REAL
water taken from the same receptor's `ghosts.pdb`, the final GCMC frame, rigidly
translated so its oxygen sits on the target position. Every arm is given
hydrogens the same way, including the crystal arm, whose deposited oxygens carry
no hydrogens in the PDB either. So the arms differ in position and not in how
they were dressed.

CLASHING WATERS ARE DISPLACED, NOT KEPT. A ligand occupies space, and a water
the crystallographer resolved in the apo structure is not there when the ligand
binds. Any candidate within `--clash` of a ligand heavy atom is dropped before
the top k is taken, so k is the number PLACED and the report says how many were
displaced.

THE POCKET CUT IS ON ATOMS, NOT RESIDUES, matching `pla15_crosscheck` so the two
projects' energies are comparable, and stated because it differs from
`frame_eint`, which cuts by residue.

THE CHARGE IS COMPUTED AND NOT ASSUMED. UMA accepts a total charge and the
PLA15 crosscheck measured that supplying the real one moves the interaction
energy by a median 12 kcal/mol and lifts rho from 0.907 to 0.964. A truncated
pocket's charge is the sum over whole charged residues it retains, which is why
the cut keeps a residue's charge only when it keeps that residue's charged
group, and the count of each is written into the output.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np

# Charged side-chain groups: the atoms whose presence in the cut means the
# residue's formal charge is present too. A truncated pocket that keeps a
# lysine's backbone but not its NZ does not carry the +1.
CHARGE_GROUPS = {
    "ASP": (-1, {"OD1", "OD2", "CG"}),
    "GLU": (-1, {"OE1", "OE2", "CD"}),
    "LYS": (+1, {"NZ"}),
    "ARG": (+1, {"NH1", "NH2", "CZ"}),
}


def read_pdb(path, want_waters=False):
    """Atoms of a PDB. Returns z, xyz and a per-atom (resname, resid, atomname)."""
    from ase.data import atomic_numbers

    z, xyz, tag = [], [], []
    for line in pathlib.Path(path).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resname = line[17:20].strip()
        is_water = resname in ("HOH", "WAT", "DOD")
        if is_water != want_waters:
            continue
        symbol = (line[76:78].strip() or line[12:16].strip()[0]).capitalize()
        if symbol not in atomic_numbers:
            continue
        z.append(atomic_numbers[symbol])
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        tag.append((resname, line[22:27].strip(), line[12:16].strip()))
    return np.array(z, int), np.array(xyz, float).reshape(-1, 3), tag


def read_ligand(sdf):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = next((m for m in Chem.SDMolSupplier(str(sdf), removeHs=False,
                                              sanitize=True) if m is not None), None)
    if mol is None:
        return None, None, None
    mol = Chem.AddHs(mol, addCoords=True)
    conformer = mol.GetConformer()
    xyz = np.asarray([list(conformer.GetAtomPosition(i))
                      for i in range(mol.GetNumAtoms())], float)
    z = np.asarray([a.GetAtomicNum() for a in mol.GetAtoms()], int)
    return z, xyz, Chem.GetFormalCharge(mol)


def pocket_charge(tags):
    """Formal charge of the cut, counting a residue only if its group survived."""
    present = {}
    for resname, resid, atom in tags:
        present.setdefault((resname, resid), set()).add(atom)
    total = 0
    for (resname, _), atoms in present.items():
        if resname in CHARGE_GROUPS:
            charge, group = CHARGE_GROUPS[resname]
            if group <= atoms:
                total += charge
    return total


def water_template(ghost_path):
    """One real water from the GCMC frame: its three atoms, oxygen at the origin.

    Returns the oxygen positions of every ghost water as well, so a placed water
    can borrow the orientation of the ghost nearest to where it is going.
    """
    z, xyz, tags = read_pdb(ghost_path, want_waters=True)
    if len(z) == 0:
        return None, None, None
    waters, current = [], []
    last = None
    for index, (resname, resid, atom) in enumerate(tags):
        if last is not None and resid != last and current:
            waters.append(current)
            current = []
        current.append(index)
        last = resid
    if current:
        waters.append(current)
    waters = [w for w in waters if len(w) == 3]
    if not waters:
        return None, None, None
    oxygens = np.array([xyz[[i for i in w if z[i] == 8][0]] for w in waters])
    frames = []
    for w in waters:
        o = [i for i in w if z[i] == 8][0]
        order = [o] + [i for i in w if i != o]
        frames.append(xyz[order] - xyz[o])
    return np.array([8, 1, 1]), np.array(frames), oxygens


def place_waters(centres, template_z, frames, ghost_oxygens):
    """A real water at each centre, borrowing the nearest ghost's orientation."""
    if len(centres) == 0:
        return np.zeros(0, int), np.zeros((0, 3))
    z, xyz = [], []
    for centre in centres:
        nearest = int(np.argmin(np.linalg.norm(ghost_oxygens - centre, axis=1)))
        z.extend(template_z.tolist())
        xyz.extend((frames[nearest] + centre).tolist())
    return np.array(z, int), np.array(xyz, float)


def random_centres(rng, pocket_xyz, ligand_xyz, k, clash, tries=4000):
    """k positions inside the pocket that clash with nothing already there."""
    if k == 0:
        return np.zeros((0, 3))
    lo, hi = pocket_xyz.min(axis=0), pocket_xyz.max(axis=0)
    centre = ligand_xyz.mean(axis=0)
    radius = float(np.linalg.norm(ligand_xyz - centre, axis=1).max()) + 3.0
    kept = []
    for _ in range(tries):
        if len(kept) == k:
            break
        point = rng.uniform(lo, hi)
        if np.linalg.norm(point - centre) > radius:
            continue
        if np.linalg.norm(pocket_xyz - point, axis=1).min() < clash:
            continue
        if np.linalg.norm(ligand_xyz - point, axis=1).min() < clash:
            continue
        if kept and np.linalg.norm(np.array(kept) - point, axis=1).min() < 2.4:
            continue
        kept.append(point)
    return np.array(kept).reshape(-1, 3)


def main() -> int:
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--gcmc-dir", required=True)
    parser.add_argument("--cutoff", type=float, default=6.0,
                        help="pocket cut around the ligand, atoms not residues")
    parser.add_argument("--clash", type=float, default=2.6,
                        help="a candidate water this close to a ligand heavy "
                             "atom is displaced")
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--seed", type=int, default=20260919)
    parser.add_argument("--arms", default="dry,gcmc,crystal,random")
    args = parser.parse_args()

    # ONE DEFINITION OF THE UMA CALL, IMPORTED RATHER THAN COPIED.
    # `pla15_crosscheck/score_pla15.py` already wraps fairchem's predict unit and
    # is the code whose numbers were checked against a CCSD(T)/CBS reference.
    # Copying it here would give this project a second definition that could
    # drift from the one the benchmark validated.
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]
                           / "pla15_crosscheck"))
    from score_pla15 import uma_energy

    cohort = pd.read_csv(args.cohort)
    rows = cohort.iloc[args.start::args.stride]
    if args.limit:
        rows = rows.iloc[: args.limit]
    arms = [a.strip() for a in args.arms.split(",")]
    outdir = pathlib.Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    energy = uma_energy(device=args.device)

    for row in rows.itertuples():
        target = outdir / f"{row.compound_group}.json"
        if target.exists():
            continue
        record = {"compound_group": row.compound_group, "receptor": row.receptor,
                  "pkd": row.pkd, "n_heavy": row.n_heavy,
                  "butina_cluster": row.butina_cluster, "k_waters": row.k_waters,
                  "failed": False, "reason": ""}
        try:
            lz, lxyz, lcharge = read_ligand(row.ligand_sdf)
            if lz is None:
                raise ValueError("ligand unreadable")
            rz, rxyz, rtags = read_pdb(row.receptor_pdb, want_waters=False)
            d = np.linalg.norm(rxyz[:, None, :] - lxyz[None, :, :], axis=2).min(axis=1)
            keep = d <= args.cutoff
            pz, pxyz = rz[keep], rxyz[keep]
            ptags = [t for t, k in zip(rtags, keep) if k]
            pcharge = pocket_charge(ptags)

            ghost = pathlib.Path(args.gcmc_dir) / row.receptor / "ghosts.pdb"
            template_z, frames, ghost_oxygens = water_template(ghost)
            if template_z is None:
                raise ValueError("no ghost waters to take a geometry from")

            heavy = lxyz[lz > 1]
            sites = pd.read_csv(row.sites_csv)
            site_xyz = sites[["x", "y", "z"]].to_numpy(float)
            near = np.linalg.norm(site_xyz - lxyz.mean(axis=0), axis=1) <= (
                np.linalg.norm(lxyz - lxyz.mean(axis=0), axis=1).max() + args.cutoff)
            free = np.linalg.norm(
                site_xyz[:, None, :] - heavy[None, :, :], axis=2).min(axis=1) > args.clash
            usable = sites[near & free].sort_values("occupancy", ascending=False)
            record["n_sites_displaced"] = int((near & ~free).sum())

            crystal_z, crystal_xyz, _ = read_pdb(row.complex_ref_pdb, want_waters=True)
            crystal_o = crystal_xyz[crystal_z == 8] if len(crystal_z) else np.zeros((0, 3))
            if len(crystal_o):
                dl = np.linalg.norm(crystal_o[:, None, :] - heavy[None, :, :],
                                    axis=2).min(axis=1)
                crystal_o = crystal_o[(dl > args.clash) & (dl <= args.cutoff + 3.0)]

            k = int(row.k_waters)
            rng = np.random.default_rng(args.seed + abs(hash(row.compound_group)) % 10**6)
            centres = {
                "dry": np.zeros((0, 3)),
                "gcmc": usable[["x", "y", "z"]].to_numpy(float)[:k],
                "crystal": crystal_o[:k],
                "random": random_centres(rng, pxyz, lxyz, k, args.clash),
            }

            e_ligand = energy(lz, lxyz, charge=lcharge)
            for arm in arms:
                c = centres[arm]
                wz, wxyz = place_waters(c, template_z, frames, ghost_oxygens)
                rec_z = np.concatenate([pz, wz]) if len(wz) else pz
                rec_xyz = np.vstack([pxyz, wxyz]) if len(wz) else pxyz
                e_receptor = energy(rec_z, rec_xyz, charge=pcharge)
                e_complex = energy(np.concatenate([rec_z, lz]),
                                   np.vstack([rec_xyz, lxyz]),
                                   charge=pcharge + lcharge)
                record[f"e_int_{arm}"] = float(
                    (e_complex - e_receptor - e_ligand) * 23.060548)
                record[f"n_waters_{arm}"] = int(len(c))
            record["n_pocket_atoms"] = int(len(pz))
            record["pocket_charge"] = int(pcharge)
            record["ligand_charge"] = int(lcharge)
        except Exception as error:                      # noqa: BLE001
            record["failed"] = True
            record["reason"] = f"{type(error).__name__}: {error}"[:300]
        target.write_text(json.dumps(record))
        state = "FAILED " + record["reason"] if record["failed"] else " ".join(
            f"{a} {record.get(f'e_int_{a}', float('nan')):+8.2f}" for a in arms)
        print(f"{row.compound_group:24s} k={row.k_waters:3d}  {state}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
