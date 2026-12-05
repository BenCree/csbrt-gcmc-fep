"""Score PLA15 systems with MACE-OFF23 and UMA under four water conditions.

E_int = (E(receptor + waters + ligand) - E(receptor + waters) - E(ligand)) * EV_TO_KCAL

Arms:
  dry:     No waters in the active site (baseline).
  gcmc:    Top k GCMC-equilibrated waters from apo simulation by occupancy.
  crystal: Deposited crystal waters nearest the ligand (ceiling).
  random:  k randomly placed non-clashing waters in the binding site (control).

k is matched per system to the number of non-clashing deposited waters.
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

import numpy as np

EV_TO_KCAL = 23.060541945329334

CHARGE_GROUPS = {
    "ASP": (-1, {"OD1", "OD2", "CG"}),
    "GLU": (-1, {"OE1", "OE2", "CD"}),
    "LYS": (+1, {"NZ"}),
    "ARG": (+1, {"NH1", "NH2", "CZ"}),
}


def read_pdb(path, want_waters=False):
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


def read_ligands(sdf):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    out = {}
    for mol in Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"lig{len(out)}"
        conf = mol.GetConformer()
        z = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], int)
        xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())], float)
        q = Chem.GetFormalCharge(mol)
        out[name] = (z, xyz, q)
    return out


def water_template(ghost_path):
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
    if len(centres) == 0:
        return np.zeros(0, int), np.zeros((0, 3))
    z, xyz = [], []
    for centre in centres:
        nearest = int(np.argmin(np.linalg.norm(ghost_oxygens - centre, axis=1)))
        z.extend(template_z.tolist())
        xyz.extend((frames[nearest] + centre).tolist())
    return np.array(z, int), np.array(xyz, float)


def random_centres(rng, pocket_xyz, ligand_xyz, k, clash=2.6, tries=4000):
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


def get_mace_calc(device="cpu"):
    from mace.calculators import mace_off
    return mace_off(model="medium", device=device, default_dtype="float64")


def get_uma_calc(device="cuda"):
    from fairchem.core import pretrained_mlip
    return pretrained_mlip.get_predict_unit("uma-s-1p1", device=device)


def mace_energy(calc, z, xyz):
    from ase import Atoms
    a = Atoms(numbers=z, positions=xyz)
    a.calc = calc
    return float(a.get_potential_energy())


def uma_energy(unit, z, xyz, charge=0):
    from ase import Atoms
    from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
    a = Atoms(numbers=z, positions=xyz)
    a.info.update({"charge": int(charge), "spin": 1})
    a.calc = FAIRChemCalculator(unit, task_name="omol")
    return float(a.get_potential_energy())


def main() -> int:
    import pandas as pd

    parser = argparse.ArgumentParser()
    parser.add_argument("--crosscheck-dir", required=True)
    parser.add_argument("--waters-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--scorers", default="mace,uma")
    parser.add_argument("--clash", type=float, default=2.6)
    parser.add_argument("--seed", type=int, default=20260921)
    args = parser.parse_args()

    cross_dir = pathlib.Path(args.crosscheck_dir)
    wat_dir = pathlib.Path(args.waters_dir)
    ref_df = pd.read_csv(cross_dir / "data" / "reference_and_orb.csv")
    charges_df = pd.read_csv(cross_dir / "data" / "charges.csv").set_index("system")
    ligands = read_ligands(cross_dir / "data" / "ligands.sdf")

    rng = np.random.default_rng(args.seed)

    scorers = [s.strip() for s in args.scorers.split(",")]
    mace_calc = get_mace_calc("cpu") if "mace" in scorers else None
    uma_calc = get_uma_calc("cuda") if "uma" in scorers else None

    results = []
    report_lines = []

    for _, row in ref_df.iterrows():
        sys_id = row["system"]
        q_ref = row["reference_energy_kcal_mol"]
        orb = row["orb_energy_kcal_mol"]

        rec_pdb = cross_dir / "data" / "receptors" / f"{sys_id}.pdb"
        rz, rxyz, rtags = read_pdb(rec_pdb, want_waters=False)
        lz, lxyz, lq = ligands[sys_id]

        qc = int(charges_df.loc[sys_id, "charge_complex"])
        qr = int(charges_df.loc[sys_id, "charge_receptor"])
        ql = int(charges_df.loc[sys_id, "charge_ligand"])

        # Water sources
        ghost_pdb = wat_dir / "data" / "gcmc" / sys_id / "ghosts.pdb"
        tpl_z, tpl_frames, ghost_oxygens = water_template(ghost_pdb)

        # 1. Crystal waters (non-clashing)
        cwat_pdb = wat_dir / "data" / "prepared" / sys_id / "deposited_waters.pdb"
        cwz, cwxyz, _ = read_pdb(cwat_pdb, want_waters=True)
        if len(cwxyz) > 0:
            d_l = np.linalg.norm(cwxyz[:, None, :] - lxyz[None, :, :], axis=-1).min(axis=1)
            valid_c = cwxyz[d_l >= args.clash]
        else:
            valid_c = np.zeros((0, 3))
        k = len(valid_c)

        # 2. GCMC waters (top k by occupancy, non-clashing)
        gcmc_csv = wat_dir / "data" / "gcmc" / sys_id / "sites.csv"
        gcmc_df = pd.read_csv(gcmc_csv).sort_values("occupancy", ascending=False)
        g_xyz = gcmc_df[["x", "y", "z"]].values
        if len(g_xyz) > 0:
            d_gl = np.linalg.norm(g_xyz[:, None, :] - lxyz[None, :, :], axis=-1).min(axis=1)
            d_gr = np.linalg.norm(g_xyz[:, None, :] - rxyz[None, :, :], axis=-1).min(axis=1)
            valid_g = g_xyz[(d_gl >= args.clash) & (d_gr >= 2.2)]
        else:
            valid_g = np.zeros((0, 3))
        gcmc_centres = valid_g[:k]

        # 3. Random waters (k random points)
        rand_centres = random_centres(rng, rxyz, lxyz, k, clash=args.clash)

        # Dress waters with ghost hydrogens
        w_crystal_z, w_crystal_xyz = place_waters(valid_c, tpl_z, tpl_frames, ghost_oxygens)
        w_gcmc_z, w_gcmc_xyz = place_waters(gcmc_centres, tpl_z, tpl_frames, ghost_oxygens)
        w_rand_z, w_rand_xyz = place_waters(rand_centres, tpl_z, tpl_frames, ghost_oxygens)

        arm_waters = {
            "dry": (np.zeros(0, int), np.zeros((0, 3))),
            "crystal": (w_crystal_z, w_crystal_xyz),
            "gcmc": (w_gcmc_z, w_gcmc_xyz),
            "random": (w_rand_z, w_rand_xyz),
        }

        res_row = {
            "system": sys_id,
            "reference_energy_kcal_mol": q_ref,
            "orb_energy_kcal_mol": orb,
            "k_waters": k,
            "n_gcmc_placed": len(gcmc_centres),
            "random_control": float(rng.uniform(-1.0, 1.0)),
        }

        # Energy of ligand isolated
        if mace_calc:
            e_lig_mace = mace_energy(mace_calc, lz, lxyz)
        if uma_calc:
            e_lig_uma = uma_energy(uma_calc, lz, lxyz, charge=ql)

        for arm_name, (wz, wxyz) in arm_waters.items():
            if len(wz) > 0:
                rz_tot = np.concatenate([rz, wz])
                rxyz_tot = np.concatenate([rxyz, wxyz])
            else:
                rz_tot, rxyz_tot = rz, rxyz
            cz_tot = np.concatenate([rz_tot, lz])
            cxyz_tot = np.concatenate([rxyz_tot, lxyz])

            if mace_calc:
                e_rec = mace_energy(mace_calc, rz_tot, rxyz_tot)
                e_com = mace_energy(mace_calc, cz_tot, cxyz_tot)
                e_int = (e_com - e_rec - e_lig_mace) * EV_TO_KCAL
                res_row[f"mace_{arm_name}_kcal_mol"] = e_int

            if uma_calc:
                e_rec = uma_energy(uma_calc, rz_tot, rxyz_tot, charge=qr)
                e_com = uma_energy(uma_calc, cz_tot, cxyz_tot, charge=qc)
                e_int = (e_com - e_rec - e_lig_uma) * EV_TO_KCAL
                res_row[f"uma_{arm_name}_kcal_mol"] = e_int

        results.append(res_row)
        report_lines.append(f"{sys_id}: k={k} waters | "
                            f"QM={q_ref:.1f} | "
                            f"mace_dry={res_row.get('mace_dry_kcal_mol', 0.0):.1f} | "
                            f"mace_gcmc={res_row.get('mace_gcmc_kcal_mol', 0.0):.1f} | "
                            f"mace_crystal={res_row.get('mace_crystal_kcal_mol', 0.0):.1f}")
        print(report_lines[-1])

    pd.DataFrame(results).to_csv(args.out, index=False)
    pathlib.Path(args.report).write_text("\n".join(report_lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
