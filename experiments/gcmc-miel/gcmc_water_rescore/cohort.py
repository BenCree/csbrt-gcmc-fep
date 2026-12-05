"""One row per compound: its receptor, its pose, its label, its cluster, its waters.

WHAT THIS JOIN HAS TO SURVIVE. The label table keys on `compound_group`, which
names a GROUP of crystal structures for one compound and looks like
`x0332a_x2458a`. The GCMC runs key on a receptor, which looks like
`A71EV2A-x1346a`. Neither is a prefix of the other, so a naive merge returns
zero rows and looks like an empty cohort rather than a broken key. The group is
split on `_` and each part matched against the receptor's short name, which
recovers 493 of 494 compounds at exactly one receptor each.

NOTHING IS DROPPED SILENTLY. A compound with no receptor, a receptor with no
sites file, a missing pose: each is written to the quarantine table with the
reason, and the cohort continues. That is the rule this repository runs on, and
the count in and the count out are both printed.

THE WATER COUNT IS MATCHED ACROSS ARMS, AND THAT IS A DECISION. `k` for a
receptor is how many deposited crystal waters sit near its pocket. Every water
arm then places exactly k waters: the gcmc arm takes its top k sites by
occupancy, the crystal arm takes the k deposited waters, the random arm draws k
positions. Arms that differ in COUNT as well as in POSITION would confound the
two, and the count is the thing a reader would assume was held fixed.

WHY THE OCCUPANCY RANKING IS USED ANYWAY. `gcmc_docking_waters` measured that
occupancy does not rank sites by proximity to a deposited water, rho = -0.047
[-0.067, -0.027] over 12,105 sites, and that the top decile is the furthest
away. Occupancy is used here regardless because it is the rule a user of this
map would apply, and the point of the arm is to test that rule rather than a
better one nobody has. `--select` carries an alternative for the sensitivity
run, and the choice is written into every output row.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np


def short_name(receptor: str) -> str:
    """`A71EV2A-x1346a` -> `x1346a`."""
    return receptor.split("-")[-1]


def deposited_waters(complex_pdb: pathlib.Path, ligand_xyz, radius: float):
    """Water oxygens of the deposited complex within `radius` of the ligand."""
    oxygens = []
    for line in complex_pdb.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() not in ("HOH", "WAT", "DOD"):
            continue
        name = line[12:16].strip()
        if not name.startswith("O"):
            continue
        oxygens.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if not oxygens or len(ligand_xyz) == 0:
        return np.zeros((0, 3))
    oxygens = np.asarray(oxygens, dtype=float)
    d = np.linalg.norm(oxygens[:, None, :] - ligand_xyz[None, :, :], axis=2).min(axis=1)
    return oxygens[d <= radius]


def ligand_coordinates(sdf: pathlib.Path):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    supplier = Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=True)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None or mol.GetNumConformers() == 0:
        return None, None
    conformer = mol.GetConformer()
    xyz = np.asarray([list(conformer.GetAtomPosition(i))
                      for i in range(mol.GetNumAtoms())], dtype=float)
    return mol, xyz


def main() -> int:
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--receptors", required=True)
    parser.add_argument("--gcmc-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--quarantine", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--water-radius", type=float, default=6.0,
                        help="a deposited water counts as near the pocket within "
                             "this distance of any ligand atom")
    parser.add_argument("--select", default="occupancy",
                        choices=["occupancy", "nearest_centre"],
                        help="how the gcmc arm ranks its sites; written into "
                             "every row so a sensitivity run is distinguishable")
    args = parser.parse_args()

    labels = pd.read_csv(args.labels)
    receptors = pd.read_csv(args.receptors)
    by_short = {short_name(r.receptor): r for r in receptors.itertuples()}
    gcmc_dir = pathlib.Path(args.gcmc_dir)

    rows, quarantine = [], []
    for row in labels.itertuples():
        group = str(row.compound_group)
        matched = [by_short[p] for p in group.split("_") if p in by_short]
        if not matched:
            quarantine.append((group, "no A71EV2A receptor carries any structure "
                                      "of this compound group"))
            continue
        if len(matched) > 1:
            # Not seen in this cohort, but a silent first-wins here would be the
            # `.iloc[0]` defect this repository has already recorded once.
            quarantine.append((group, f"{len(matched)} receptors match this group; "
                                      f"ambiguous, not scored"))
            continue
        receptor = matched[0]

        sites_path = gcmc_dir / receptor.receptor / "sites.csv"
        if not sites_path.exists():
            quarantine.append((group, f"{receptor.receptor} has no sites.csv, so "
                                      f"the gcmc arm has nothing to place"))
            continue

        ligand_sdf = pathlib.Path(receptor.autobox_sdf)
        mol, ligand_xyz = ligand_coordinates(ligand_sdf)
        if mol is None:
            quarantine.append((group, f"{ligand_sdf.name} holds no readable "
                                      f"conformer"))
            continue

        crystal = deposited_waters(pathlib.Path(receptor.complex_ref_pdb),
                                   ligand_xyz, args.water_radius)
        sites = pd.read_csv(sites_path)
        heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)

        rows.append({
            "compound_group": group,
            "receptor": receptor.receptor,
            "receptor_pdb": receptor.receptor_pdb,
            "ligand_sdf": str(ligand_sdf),
            "complex_ref_pdb": receptor.complex_ref_pdb,
            "sites_csv": str(sites_path),
            "pkd": float(row.pkd),
            "n_heavy": heavy,
            "n_heavy_label": int(row.n_heavy),
            "butina_cluster": int(row.butina_cluster),
            "n_sites_available": len(sites),
            "k_waters": int(len(crystal)),
            "select": args.select,
        })

    cohort = pd.DataFrame(rows)
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    cohort.to_csv(out, index=False)

    quarantine_path = pathlib.Path(args.quarantine)
    quarantine_path.parent.mkdir(parents=True, exist_ok=True)
    with quarantine_path.open("w") as handle:
        handle.write("compound_group,reason\n")
        for group, reason in quarantine:
            handle.write(f'"{group}","{reason}"\n')

    # The heavy-atom count is recomputed from the pose rather than trusted from
    # the label table, because a disagreement means the pose and the label
    # describe different molecules and every energy would be joined to the wrong
    # affinity. It is reported, not silently reconciled.
    disagree = int((cohort.n_heavy != cohort.n_heavy_label).sum())

    lines = [
        f"in  {len(labels)} compounds",
        f"out {len(cohort)} compounds over {cohort.butina_cluster.nunique()} "
        f"Butina clusters, {len(quarantine)} quarantined",
        f"pKD {cohort.pkd.min():.2f} to {cohort.pkd.max():.2f}, "
        f"median heavy atoms {cohort.n_heavy.median():.0f}",
        f"heavy-atom count from the pose disagrees with the label table on "
        f"{disagree} of {len(cohort)} compounds",
        f"waters per compound, k matched across every water arm: "
        f"median {cohort.k_waters.median():.0f}, "
        f"range {cohort.k_waters.min()} to {cohort.k_waters.max()}, "
        f"{int((cohort.k_waters == 0).sum())} compounds have k = 0 and so have "
        f"identical water arms by construction",
        f"GCMC sites available: median {cohort.n_sites_available.median():.0f}, "
        f"range {cohort.n_sites_available.min()} to "
        f"{cohort.n_sites_available.max()}",
    ]
    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
