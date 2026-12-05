#!/usr/bin/env python
"""Assemble the cells this experiment runs on, and carry the published baselines onto them.

    python cohort.py --manifest <crossdock493 manifest_full.csv> \
        --water-report <results/q41/water_receptor_report.csv> \
        --dry-glob '<results/crossdock493/crossdock493_chunk*.csv>' \
        --deposited-glob '<results/q41/near/crossdock493_chunk*.csv>' \
        --out-cells data/cells.csv --out-receptors data/receptors.csv --seed 20260910

THE COHORT IS THE WHOLE CROSS-DOCK, AND THE HEADLINE IS A SUBSET OF IT
----------------------------------------------------------------------
Job 66901 docked 5,423 cells dry: 493 ligands, each into its own crystal
structure and ten non-cognate ones, so 493 receptors, 493 diagonal cells and a
median of 11 cells per receptor. Job 67952 re-docked 2,200 of those, 200 ligands
by 11 receptors, with the receptor's own deposited crystal waters added, and
measured -7.6 pp top-1 under 2 A, CI [-11.3, -4.2] over 200 ligands
(FINDINGS section 66).

This experiment simulates once per RECEPTOR, not once per cell, so the cost of
going from 2,200 cells to all 5,423 is 7 extra grand canonical runs and some
docking. All 5,423 are therefore included, and the two questions they answer are
kept apart:

  HEADLINE, on the 2,200 cells of job 67952 (`in_q41` true, 200 ligands): the
  GCMC arms against BOTH published baselines, paired cell by cell, which is the
  only place the -7.6 pp number can be paired against.

  EXTENSION, on all 5,423 cells (493 ligands): the GCMC arms against the dry
  baseline and against the permuted control. There is no deposited arm on the
  other 3,223 cells, so no comparison against -7.6 pp is available there.

WHAT COMES ACROSS FROM THE PUBLISHED RUNS
------------------------------------------
`rmsd_dry` is job 66901's top-1 RMSD, `rmsd_deposited` is job 67952's where it
exists and empty elsewhere. Neither is recomputed here. Restricted to the 2,200
they reproduce section 66 exactly: 71.45% and 63.86% top-1 under 2 A, 89.50% and
89.00% on the diagonal, 593 discordant cells.

`k_waters` is how many deposited waters that receptor would contribute under job
67952's rule: HOH oxygens in the receptor's own `_complex_ref.pdb` within 5.0 A
of a heavy atom of its own `_ligand_ref.sdf`. Every GCMC arm keeps exactly that
many waters, so a comparison against the deposited arm changes the placement
rule and not the number of waters. Recomputed here rather than read across,
because 7 of the 493 receptors were never in job 67952, and CHECKED against
`water_receptor_report.csv` on the 486 that were: a disagreement means the rule
was not reproduced and the run refuses rather than continuing.

`perm_ligand` names the ligand whose docked pose defines the water displacement
in the RANDOM CONTROL: a different ligand docked into the SAME receptor, chosen
by a seeded derangement within each receptor. Section 66 records that a matched
decoy could not be built from deposited waters at all, the far-water pool being
empty (`results/q41/decoy_infeasible.txt`, 5,989 near waters against 40 far).
GCMC makes its own waters, so the control exists here: same receptor, same site
pool, same count, wrong ligand.

EVERY PATH COMES FROM THE MANIFEST, NONE IS CONSTRUCTED
--------------------------------------------------------
Directory names in this dataset are not a function of the receptor name:
`A71EV2A-x1445a` lives under `structures/x1445a_x1445b/`, and 143 of the 493 are
grouped that way. A path built from the receptor name resolves for most of them
and silently misses those, so paths are read from the manifest and only the
suffix is substituted.

WHAT ONE ROW MEANS
------------------
One cell: one ligand docked into one receptor. `diagonal` is true when the
receptor is the ligand's own crystal structure.
"""

from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
WORK_ROOT = "/work/ben/al_mace"
#: Job 67952's rule, restated so it can be reproduced rather than trusted.
NEAR_CUTOFF_A = 5.0


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--manifest", required=True, type=Path)
    p.add_argument("--water-report", required=True, type=Path)
    p.add_argument("--dry-glob", required=True)
    p.add_argument("--deposited-glob", required=True)
    p.add_argument("--n-receptors", type=int, default=0,
                   help="0 means every receptor; a positive number takes the "
                        "most-used N, which exists only for pilots")
    p.add_argument("--out-cells", required=True, type=Path)
    p.add_argument("--out-receptors", required=True, type=Path)
    p.add_argument("--seed", type=int, default=20260910)
    return p.parse_args(argv)


def localise(path: str) -> str:
    return str(path).replace(WORK_ROOT, str(REPO))


def top1(pattern: str, name: str) -> pd.DataFrame:
    files = sorted(glob.glob(pattern))
    if not files:
        raise SystemExit(f"no files match {pattern}")
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    t = df[df.gnina_rank == 1][["cell", "rmsd"]].rename(columns={"rmsd": name})
    if t.cell.duplicated().any():
        raise SystemExit(f"{pattern}: duplicated cells at rank 1")
    return t


def sdf_heavy_xyz(sdf: Path) -> np.ndarray:
    lines = sdf.read_text().splitlines()
    n_atoms = int(lines[3][:3])
    xyz = [[float(ln[0:10]), float(ln[10:20]), float(ln[20:30])]
           for ln in lines[4:4 + n_atoms] if ln[31:34].strip() != "H"]
    return np.asarray(xyz, dtype=float).reshape(-1, 3)


def water_oxygens(pdb: Path) -> np.ndarray:
    """Deposited water OXYGEN positions. These files carry no water hydrogens.

    PROGRESS 2.1 records ProLIF raising `No hydrogen atom could be found` on
    exactly these files. That is fine for docking, which needs the excluded
    volume and the acceptor, and it is stated so nobody reads a hydrogen-bond
    geometry off them later.
    """
    xyz = []
    for ln in pdb.read_text().splitlines():
        if ln.startswith(("ATOM", "HETATM")) and ln[17:20].strip() == "HOH":
            if ln[76:78].strip() in ("O", "") and ln[12:16].strip().startswith("O"):
                xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return np.asarray(xyz, dtype=float).reshape(-1, 3)


def count_near_waters(complex_ref: Path, ligand_ref: Path) -> int:
    w = water_oxygens(complex_ref)
    l = sdf_heavy_xyz(ligand_ref)
    if len(w) == 0 or len(l) == 0:
        return 0
    d = np.linalg.norm(w[:, None, :] - l[None, :, :], axis=2).min(axis=1)
    return int((d <= NEAR_CUTOFF_A).sum())


def derange_within_receptor(cells: pd.DataFrame, seed: int) -> pd.Series:
    """For each cell, another ligand docked into the SAME receptor.

    A seeded shuffle of the receptor's cells followed by a cyclic shift: every
    cell gets a partner, no cell gets itself, and the assignment is a
    permutation, so each ligand's pose is used as a displacement rule as often
    as its own pose is.
    """
    rng = np.random.default_rng(seed)
    out = pd.Series(index=cells.index, dtype=object)
    for _, grp in cells.groupby("receptor", sort=True):
        idx = grp.index.to_numpy()
        if len(idx) < 2:
            raise SystemExit("a receptor with one cell has no control partner")
        order = rng.permutation(len(idx))
        for a, b in zip(idx[order], idx[np.roll(order, 1)]):
            out.loc[a] = cells.loc[b, "ligand"]
    return out


def main(argv=None) -> int:
    a = parse_args(argv)
    man = pd.read_csv(a.manifest)

    if a.n_receptors > 0:
        counts = man.receptor.value_counts()
        chosen = sorted(counts.index, key=lambda r: (-counts[r], r))[:a.n_receptors]
        man = man[man.receptor.isin(chosen)].copy()
    cells = man.reset_index(drop=True)

    for col in ("receptor_pdb", "ligand_sdf", "autobox_sdf", "ligand_pdb"):
        cells[col] = cells[col].map(localise)
    cells["complex_ref_pdb"] = cells.receptor_pdb.str.replace(
        "_prepared.pdb", "_complex_ref.pdb", regex=False)
    absent = [p for p in pd.unique(cells[["receptor_pdb", "complex_ref_pdb",
                                          "autobox_sdf", "ligand_sdf"]].values.ravel())
              if not Path(p).exists()]
    if absent:
        raise SystemExit(f"{len(absent)} input files absent, first {absent[0]}")

    cells = cells.merge(top1(a.dry_glob, "rmsd_dry"), on="cell", how="left")
    if cells.rmsd_dry.isna().any():
        raise SystemExit(f"{int(cells.rmsd_dry.isna().sum())} cells lack a dry "
                         "baseline RMSD; the join is wrong, refusing rather than "
                         "dropping rows")
    dep = top1(a.deposited_glob, "rmsd_deposited")
    cells = cells.merge(dep, on="cell", how="left")
    cells["in_q41"] = cells.cell.isin(set(dep.cell))

    # k_waters, recomputed and then checked against the published counts.
    per_rec = cells.groupby("receptor").agg(
        complex_ref_pdb=("complex_ref_pdb", "first"),
        autobox_sdf=("autobox_sdf", "first"),
        receptor_pdb=("receptor_pdb", "first"),
        n_cells=("cell", "size")).reset_index()
    per_rec["k_waters"] = [count_near_waters(Path(c), Path(s))
                           for c, s in zip(per_rec.complex_ref_pdb, per_rec.autobox_sdf)]
    rep = pd.read_csv(a.water_report).set_index("receptor")
    shared = per_rec[per_rec.receptor.isin(rep.index)]
    published = rep.loc[shared.receptor, "n_near"].to_numpy()
    disagree = int((published != shared.k_waters.to_numpy()).sum())
    if disagree:
        bad = shared.receptor.to_numpy()[published != shared.k_waters.to_numpy()][:3]
        raise SystemExit(f"k_waters disagrees with job 67952 on {disagree}/{len(shared)} "
                         f"receptors, first {list(bad)}; the deposited-water rule "
                         "was not reproduced")
    if (per_rec.k_waters == 0).any():
        n0 = int((per_rec.k_waters == 0).sum())
        print(f"NOTE {n0} receptors have zero deposited waters within "
              f"{NEAR_CUTOFF_A} A; their GCMC arms will carry zero waters and are "
              "byte-identical to the dry arm", flush=True)

    cells = cells.merge(per_rec[["receptor", "k_waters"]], on="receptor", how="left")
    cells = cells.sort_values("cell").reset_index(drop=True)
    cells["perm_ligand"] = derange_within_receptor(cells, a.seed)
    if (cells.perm_ligand == cells.ligand).any():
        raise SystemExit("a cell was assigned its own ligand as its control")
    # The control needs the partner's pose in the SAME receptor, so the partner
    # must itself be a cell. Checked rather than assumed.
    have = set(zip(cells.ligand, cells.receptor))
    orphan = [(pl, r) for pl, r in zip(cells.perm_ligand, cells.receptor)
              if (pl, r) not in have]
    if orphan:
        raise SystemExit(f"{len(orphan)} control partners are not cells, first {orphan[0]}")

    a.out_cells.parent.mkdir(parents=True, exist_ok=True)
    cells.to_csv(a.out_cells, index=False)
    per_rec.sort_values("receptor").to_csv(a.out_receptors, index=False)

    q = cells[cells.in_q41]
    print(f"{len(cells)} cells, {cells.ligand.nunique()} ligands, "
          f"{cells.receptor.nunique()} receptors, {int(cells.diagonal.sum())} diagonal",
          flush=True)
    print(f"headline subset (job 67952): {len(q)} cells, {q.ligand.nunique()} ligands, "
          f"{int(q.diagonal.sum())} diagonal", flush=True)
    print(f"published on the headline rows: dry {100*(q.rmsd_dry < 2).mean():.2f}% "
          f"deposited {100*(q.rmsd_deposited < 2).mean():.2f}% "
          f"discordant {int(((q.rmsd_dry < 2) != (q.rmsd_deposited < 2)).sum())}",
          flush=True)
    print(f"published on all rows: dry {100*(cells.rmsd_dry < 2).mean():.2f}%", flush=True)
    print(f"k_waters over {len(per_rec)} receptors: median "
          f"{int(per_rec.k_waters.median())} IQR {int(per_rec.k_waters.quantile(.25))}-"
          f"{int(per_rec.k_waters.quantile(.75))} min {int(per_rec.k_waters.min())} "
          f"max {int(per_rec.k_waters.max())}; reproduced job 67952 on "
          f"{len(shared)}/{len(shared)} shared receptors", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
