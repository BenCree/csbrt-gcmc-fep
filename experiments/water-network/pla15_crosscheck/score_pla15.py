"""Score the PLA15 systems with MACE-OFF23 and UMA, four arms.

    E_int = E(complex) - E(receptor) - E(ligand)

single point, no relaxation, exactly the quantity `miel` computes and exactly the
quantity `cluster/md10ns_rescore_mace.py::frame_eint` computes. The receptor is
taken AS SUPPLIED, because these files are already active-site models and
re-cutting them would make the comparison a difference of preparation rather than
of scorer. One arm cuts anyway, at 6 A, to measure what our own truncation does.

## The charge arm, which is the reason this is worth running

All 15 systems carry a non-zero formal charge on receptor or ligand. MACE-OFF23
takes no charge at all, so its two arms are charge-blind by construction. UMA
accepts one, so it is run twice: once with the real charges from the PLA15
`REMARK charge_a` / `charge_b` metadata, once with all three systems forced
neutral, which is what `miel_benchmarking` had to do. The pair isolates the
approximation.

## What is NOT done here

No relaxation, no protonation change, no re-preparation. Their files, unmodified.
A difference in the result is then a difference of scorer, which is the only way
this comparison means anything.
"""

import argparse, csv, json, random, re, sys
from pathlib import Path

import numpy as np

EV_TO_KCAL = 23.060541945329334


def read_pdb(path):
    """Atomic numbers and coordinates from a PDB, keeping every atom."""
    from ase.data import atomic_numbers
    z, xyz = [], []
    for line in Path(path).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        sym = (line[76:78].strip() or line[12:16].strip()[0]).capitalize()
        if sym not in atomic_numbers:
            continue
        z.append(atomic_numbers[sym])
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(z, int), np.array(xyz, float)


def read_ligands(sdf):
    """`_Name` -> (z, xyz). One record per ligand, in file order."""
    from rdkit import Chem
    out = {}
    for mol in Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"lig{len(out)}"
        conf = mol.GetConformer()
        z = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], int)
        xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
        out[name] = (z, xyz)
    return out


def cut_pocket(rz, rxyz, lxyz, cutoff):
    """Receptor atoms within `cutoff` of any ligand atom.

    A plain distance cut on ATOMS, not residues, because these files carry
    non-standard residue names (`bbn`) and a residue-aware cut would silently
    keep or drop whole fragments on a naming convention rather than on geometry.
    Stated because it differs from `frame_eint`, which cuts by residue.
    """
    d = np.linalg.norm(rxyz[:, None, :] - lxyz[None, :, :], axis=-1).min(axis=1)
    keep = d <= cutoff
    return rz[keep], rxyz[keep]


def mace_energy(model_size="medium"):
    from mace.calculators import mace_off
    calc = mace_off(model=model_size, device="cpu", default_dtype="float64")

    def energy(z, xyz, charge=None):        # charge ignored: MACE-OFF takes none
        from ase import Atoms
        a = Atoms(numbers=z, positions=xyz)
        a.calc = calc
        return float(a.get_potential_energy())
    return energy


def orb_energy(model="orbmol_v2", device="cuda"):
    """Orb, including `orbmol_v2`, which is the model miel_benchmarking used.

    Their PLA15 number is quoted in this project's tables as a published figure.
    Running the same model here turns a citation into a measurement, and any
    difference between the two is preparation rather than model.
    """
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.calculator import ORBCalculator

    potential = getattr(pretrained, model)(device=device, precision="float32-high")
    calc = ORBCalculator(potential, device=device)

    def energy(z, xyz, charge=None):       # charge ignored: Orb takes none
        from ase import Atoms
        a = Atoms(numbers=z, positions=xyz)
        a.calc = calc
        return float(a.get_potential_energy())
    return energy


def sevennet_energy(model="7net-0", device="cuda"):
    """SevenNet, trained on MPtrj: INORGANIC and PERIODIC.

    Included as a deliberate out-of-domain arm. A 300-atom organic active site
    is nothing like its training distribution, so the prediction is that it
    fails or returns nonsense. That is a result worth having on the record
    rather than an omission, and it is the only arm here expected to lose.
    """
    from sevenn.calculator import SevenNetCalculator

    calc = SevenNetCalculator(model=model, device=device)

    def energy(z, xyz, charge=None):
        from ase import Atoms
        a = Atoms(numbers=z, positions=xyz)
        a.calc = calc
        return float(a.get_potential_energy())
    return energy


def ani_energy(device="cuda"):
    """ANI-2x, which covers H, C, N, O, F, S and Cl and NOTHING ELSE.

    A system containing any other element is REFUSED rather than scored, and
    the refusal count is part of the answer: PLA15 carries bromine and metals
    in several entries, so an arm that silently returned a number for those
    would be reporting an extrapolation as a measurement.
    """
    import torch
    import torchani

    model = torchani.models.ANI2x(periodic_table_index=True).to(device)
    allowed = {1, 6, 7, 8, 9, 16, 17}

    def energy(z, xyz, charge=None):
        missing = sorted(set(int(v) for v in z) - allowed)
        if missing:
            raise ValueError(f"ANI-2x does not cover element(s) {missing}")
        species = torch.tensor([list(int(v) for v in z)], device=device)
        coords = torch.tensor([xyz], dtype=torch.float32, device=device)
        return float(model((species, coords)).energies.item()) * 27.211386245988
    return energy


def uma_energy(device="cuda"):
    from fairchem.core import pretrained_mlip
    from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
    unit = pretrained_mlip.get_predict_unit("uma-s-1p1", device=device)

    def energy(z, xyz, charge=0):
        from ase import Atoms
        a = Atoms(numbers=z, positions=xyz)
        a.info.update({"charge": int(charge), "spin": 1})
        a.calc = FAIRChemCalculator(unit, task_name="omol")
        return float(a.get_potential_energy())
    return energy


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--receptors"); ap.add_argument("--ligands")
    ap.add_argument("--charges"); ap.add_argument("--reference")
    ap.add_argument("--waters", default="",
                    help="directory of <system>_occNNN.pdb water networks. When "
                         "given, every arm is computed a second time with the "
                         "network added to the RECEPTOR side, and the "
                         "difference is written as <arm>_water_kcal_mol. "
                         "Without it the output is byte-identical to before.")
    ap.add_argument("--out"); ap.add_argument("--report")
    ap.add_argument("--arms", default="mace_asis,mace_cut6")
    ap.add_argument("--cutoff", type=float, default=6.0)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    arms = a.arms.split(",")
    ligs = read_ligands(a.ligands)
    charges = {r["system"]: r for r in csv.DictReader(open(a.charges, newline=""))}
    # OPTIONAL, because this script is now also run on a cohort whose endpoint is
    # experimental affinity rather than a QM interaction energy. PLA15 carries a
    # dry QM reference and nothing else; the Rowan 32 carry pK_D and no QM. The
    # scorer's job is E_int either way, and what it is compared against belongs
    # to the analysis.
    ref = ({r["system"]: r for r in csv.DictReader(open(a.reference, newline=""))}
           if a.reference else {})
    say(f"{len(ligs)} ligands, {len(charges)} charge records, {len(ref)} references")
    say(f"arms: {', '.join(arms)}")

    # ONE LOADER PER ARM NAME, so adding a model is a line here and a line in
    # the dispatch below rather than an edit to the loop.
    LOADERS = {
        "mace_asis":    lambda: mace_energy("medium"),
        "mace_cut6":    lambda: mace_energy("medium"),
        "mace_small":   lambda: mace_energy("small"),
        "mace_large":   lambda: mace_energy("large"),
        "uma_charged":  lambda: uma_energy(a.device),
        "uma_neutral":  lambda: uma_energy(a.device),
        "orbmol_v2":    lambda: orb_energy("orbmol_v2", a.device),
        "orb_v3_omol":  lambda: orb_energy("orb_v3_conservative_omol", a.device),
        "sevennet":     lambda: sevennet_energy(device=a.device),
        "ani2x":        lambda: ani_energy(a.device),
    }
    engines, shared = {}, {}
    for arm in arms:
        if arm not in LOADERS:
            say(f"  no loader for arm {arm!r}, it will be skipped")
            continue
        # MACE medium and UMA are each shared by two arms; loading twice would
        # double the memory for no benefit.
        key = ("mace_medium" if arm in ("mace_asis", "mace_cut6")
               else "uma" if arm.startswith("uma") else arm)
        if key not in shared:
            say(f"loading {arm}")
            shared[key] = LOADERS[arm]()
        engines[arm] = shared[key]
    mace = shared.get("mace_medium")
    uma = shared.get("uma")

    rng = random.Random(a.seed)
    rows = []
    for pdb in sorted(Path(a.receptors).glob("*.pdb")):
        sysid = pdb.stem
        if sysid not in ligs or (ref and sysid not in ref):
            say(f"  SKIP {sysid}: no ligand"
                f"{' or no reference' if ref else ''}"); continue
        rz, rxyz = read_pdb(pdb)
        lz, lxyz = ligs[sysid]
        q = charges.get(sysid, {})
        qr, ql = int(q.get("charge_receptor", 0)), int(q.get("charge_ligand", 0))
        qc = int(q.get("charge_complex", qr + ql))

        r = {"system": sysid,
             **({"reference_energy_kcal_mol":
                 float(ref[sysid]["reference_energy_kcal_mol"]),
                 "orb_energy_kcal_mol": float(ref[sysid]["orb_energy_kcal_mol"])}
                if ref else {}),
             "n_receptor_atoms": len(rz), "n_ligand_atoms": len(lz),
             "charge_receptor": qr, "charge_ligand": ql, "charge_complex": qc,
             "random_control": rng.uniform(0, 1)}

        # THE WET RECEPTOR. Waters join the RECEPTOR side, so the quantity is
        # still E(complex) - E(receptor) - E(ligand) and the ligand term is
        # unchanged. What moves is how much of the interaction is mediated by
        # water rather than made directly.
        #
        # This does NOT become comparable to the QM reference by doing so. That
        # reference is a dry interaction energy, so a wet arm predicts a
        # different quantity and the benchmark cannot reward it. What the pair
        # measures is the SIZE of the term the dry protocol omits, which is a
        # statement about the approximation rather than about accuracy. The
        # accuracy question needs an affinity, and PLA15 has none.
        waters = {}
        if a.waters:
            for candidate in sorted(Path(a.waters).glob(f"{sysid}_occ*.pdb")):
                tag = candidate.stem.split("_occ")[-1]
                wz, wxyz = read_pdb(candidate)
                if len(wz):
                    waters[tag] = (wz, wxyz)
            if not waters:
                say(f"  {sysid}: no water network found under {a.waters}, "
                    f"the dry arms still run")

        cz = np.concatenate([rz, lz]); cxyz = np.vstack([rxyz, lxyz])
        pz, pxyz = cut_pocket(rz, rxyz, lxyz, a.cutoff)
        pcz = np.concatenate([pz, lz]); pcxyz = np.vstack([pxyz, lxyz])
        r["n_pocket_atoms_cut6"] = len(pz)

        for arm in arms:
            try:
                if arm == "mace_asis":
                    e = (mace(cz, cxyz) - mace(rz, rxyz) - mace(lz, lxyz)) * EV_TO_KCAL
                elif arm == "mace_cut6":
                    e = (mace(pcz, pcxyz) - mace(pz, pxyz) - mace(lz, lxyz)) * EV_TO_KCAL
                elif arm == "uma_charged":
                    e = (uma(cz, cxyz, qc) - uma(rz, rxyz, qr)
                         - uma(lz, lxyz, ql)) * EV_TO_KCAL
                elif arm == "uma_neutral":
                    e = (uma(cz, cxyz, 0) - uma(rz, rxyz, 0)
                         - uma(lz, lxyz, 0)) * EV_TO_KCAL
                elif arm in engines:
                    # THE miel PROTOCOL: receptor exactly as supplied, and
                    # neutral, which every model here but UMA is by
                    # construction since none of them accepts a charge.
                    fn = engines[arm]
                    e = (fn(cz, cxyz) - fn(rz, rxyz) - fn(lz, lxyz)) * EV_TO_KCAL
                else:
                    raise ValueError(f"unknown arm {arm}")
                r[f"{arm}_kcal_mol"] = e

                for tag, (wz, wxyz) in waters.items():
                    # The pocket cut is redone with the waters present, or a
                    # water outside the 6 A shell of the dry cut would be
                    # dropped from the receptor and kept in the complex, which
                    # would put its whole self-energy into the interaction.
                    wrz = np.concatenate([rz, wz])
                    wrxyz = np.vstack([rxyz, wxyz])
                    wcz = np.concatenate([wrz, lz])
                    wcxyz = np.vstack([wrxyz, lxyz])
                    if arm == "mace_asis":
                        wet = (mace(wcz, wcxyz) - mace(wrz, wrxyz)
                               - mace(lz, lxyz)) * EV_TO_KCAL
                    elif arm == "mace_cut6":
                        wpz, wpxyz = cut_pocket(wrz, wrxyz, lxyz, a.cutoff)
                        wpcz = np.concatenate([wpz, lz])
                        wpcxyz = np.vstack([wpxyz, lxyz])
                        wet = (mace(wpcz, wpcxyz) - mace(wpz, wpxyz)
                               - mace(lz, lxyz)) * EV_TO_KCAL
                    elif arm == "uma_charged":
                        wet = (uma(wcz, wcxyz, qc) - uma(wrz, wrxyz, qr)
                               - uma(lz, lxyz, ql)) * EV_TO_KCAL
                    elif arm == "uma_neutral":
                        wet = (uma(wcz, wcxyz, 0) - uma(wrz, wrxyz, 0)
                               - uma(lz, lxyz, 0)) * EV_TO_KCAL
                    else:
                        fn = engines[arm]
                        wet = (fn(wcz, wcxyz) - fn(wrz, wrxyz)
                               - fn(lz, lxyz)) * EV_TO_KCAL
                    r[f"{arm}_wet{tag}_kcal_mol"] = wet
                    r[f"{arm}_water_term{tag}_kcal_mol"] = wet - e
                    r[f"n_waters_occ{tag}"] = int(len(wz))
            except Exception as exc:
                r[f"{arm}_kcal_mol"] = ""
                say(f"  {sysid} {arm} FAILED: {type(exc).__name__}: {str(exc)[:90]}")
        say(f"  {sysid:6} {len(rz):>4}+{len(lz):<3} atoms  q {qr:+d}/{ql:+d}  "
            + (f"ref {r['reference_energy_kcal_mol']:>8.1f}  " if ref else "")
            + "  ".join(f"{k.replace('_kcal_mol','')} "
                        f"{r[k]:>8.1f}" if r.get(k) != "" else f"{k} FAILED"
                        for k in (f"{x}_kcal_mol" for x in arms)))
        rows.append(r)

    if rows:
        cols = sorted({k for r in rows for k in r},
                      key=lambda c: (c != "system", c))
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
            for r in rows:
                w.writerow({c: r.get(c, "") for c in cols})
        say(f"wrote {a.out}: {len(rows)} systems")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
