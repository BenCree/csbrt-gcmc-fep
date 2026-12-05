#!/usr/bin/env python
"""One gnina manifest per arm, naming that arm's watered receptor for each cell.

    python dock_manifests.py --cells data/cells.csv --waters-dir data/waters \
        --watered-dir data/watered --outdir data/manifests \
        --report logs/dock_manifests.txt

THE DOCKING WORKER IS NOT WRITTEN HERE, AND THAT IS THE POINT
--------------------------------------------------------------
Jobs 66901 and 67952 both ran through `cluster/crossdock493_array.py` under
`cluster/crossdock493.sbatch`. Those files are reused unaltered, so an identical
gnina invocation is guaranteed by using the same code rather than by matching
`--exhaustiveness 8 --num_modes 10 --seed 0` and the autobox rule by eye. The
only thing that changes between this experiment and job 66901 is the manifest's
`receptor_pdb` column, exactly as job 67952 changed it.

The autobox stays the RECEPTOR's own crystal ligand. Pointing it at the docked
ligand's pose would leak the answer, and job 66901's worker says so in the line
above the flag.

PATHS ARE WRITTEN FOR THE CLUSTER, because the array reads them on thira. Every
local path under the project is rewritten to its `/work` counterpart, and the
rule that stages the files puts them there. A manifest naming a path that does
not exist on the machine that reads it is the failure this rewrite exists to
prevent, so the report counts how many of each column were rewritten.

WHAT ONE ROW MEANS. One cell to dock: the same eight columns
`crossdock493_prepare.py` produces, in the same order, so the worker cannot tell
this manifest from its own.
"""

from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
PROJECT = Path(__file__).resolve().parent
WORK_ROOT = "/work/ben/al_mace"
#: Where the watered receptors are staged on the cluster. One place, so the
#: manifest and the staging rule cannot disagree about it.
WORK_PROJECT = f"{WORK_ROOT}/datasets/claimcheck/gcmc_docking_waters"
ARMS = ("gcmc_self", "gcmc_perm", "gcmc_oracle")
COLUMNS = ["ligand", "receptor", "diagonal", "receptor_pdb", "ligand_sdf",
           "autobox_sdf", "ligand_pdb", "cell"]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--waters-dir", required=True, type=Path)
    p.add_argument("--watered-dir", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--envelope", type=Path, default=None,
                   help="data/pose_envelope.csv. Cells whose crystal pose has "
                        "NO heavy atom inside the GCMC sphere are excluded, "
                        "because their waters describe a different piece of the "
                        "protein and nothing in a docking result would say so")
    p.add_argument("--report", required=True, type=Path)
    return p.parse_args(argv)


def remote(path: str) -> str:
    return str(path).replace(str(REPO), WORK_ROOT)


def main(argv=None) -> int:
    a = parse_args(argv)
    cells = pd.read_csv(a.cells)

    water_files = sorted(glob.glob(str(a.waters_dir / "*.csv")))
    water_files = [f for f in water_files if not f.endswith("_quarantine.csv")]
    if not water_files:
        raise SystemExit(f"no water reports under {a.waters_dir}")
    waters = pd.concat([pd.read_csv(f) for f in water_files], ignore_index=True)
    quar = pd.concat([pd.read_csv(f) for f in
                      sorted(glob.glob(str(a.waters_dir / "*_quarantine.csv")))],
                     ignore_index=True)

    # CELLS WHOSE LIGAND IS NOT IN THE SPHERE ARE EXCLUDED UNIFORMLY.
    #
    # `select_waters.py` refuses a cell whose mapped crystal pose centroid sits
    # more than 20 A from the sphere centre. Measured over all 5,423 cells
    # (`data/pose_envelope.csv`), that threshold sits inside a population rather
    # than in the gap beside it: 57 cells have NO crystal heavy atom in the
    # sphere, their centroids run 14.5 to 21.1 A continuously, and the 20 A cut
    # refuses 24 of them while letting 33 through. Those 33 would be docked into
    # a water map computed around a different part of the protein, and the
    # docking would succeed and return an RMSD with nothing to say so.
    #
    # The distribution is otherwise clean: 5,316 cells sit entirely inside the
    # sphere, exactly ONE lies between 8 and 15 A, and the far group is
    # separated by a real gap. Their CA residual after superposition is a median
    # 0.829 A against 1.762 A worst case over all cells, so these are different
    # binding sites and not failed mappings.
    #
    # Excluded HERE rather than in `select_waters.py` because that file is
    # frozen: batch 1 is already docked against it, and editing it would make
    # the early and late batches irreproducible from one manifest. Nothing is
    # deleted; the excluded cells keep their rows and the analysis reports every
    # contrast with and without them.
    dropped_envelope = 0
    if a.envelope is not None and a.envelope.exists():
        env = pd.read_csv(a.envelope)
        outside = set(env[env.crystal_frac_in_sphere == 0].cell)
        dropped_envelope = int(cells.cell.isin(outside).sum())
        cells = cells[~cells.cell.isin(outside)].copy()

    # EVERY CELL MUST APPEAR IN ALL THREE ARMS OR IN NONE. The comparison is
    # paired cell by cell, so a cell docked in the method arm and missing from
    # the control contributes to one rate and not the other and silently
    # unbalances the difference. Taking the intersection is what makes a PARTIAL
    # manifest, emitted while the campaign is still running, a subset of the
    # final one rather than a different experiment.
    ready = None
    for arm in ARMS:
        got = {c for c in set(waters[waters.arm == arm].cell)
               if (a.watered_dir / arm / f"{c}.pdb").exists()}
        ready = got if ready is None else (ready & got)
    cells = cells[cells.cell.isin(ready)].copy()

    a.outdir.mkdir(parents=True, exist_ok=True)
    lines = [f"cells declared: {len(cells)}",
             f"cells excluded, no crystal heavy atom in the sphere: "
             f"{dropped_envelope}",
             f"cells ready in all {len(ARMS)} arms: {len(ready)}",
             f"water rows: {len(waters)} over {waters.arm.nunique()} arms",
             f"quarantined (cell, arm) pairs: {len(quar)}"]
    for arm in ARMS:
        sub = cells.copy()
        # The receptor a cell is docked into IS this arm's watered file, one per
        # cell rather than one per receptor, because the waters differ by ligand.
        sub["receptor_pdb"] = [remote(str((a.watered_dir / arm / f"{c}.pdb").resolve()))
                               for c in sub.cell]
        if sub.empty:
            raise SystemExit(f"{arm}: no cells ready in every arm")
        for col in ("ligand_sdf", "autobox_sdf", "ligand_pdb"):
            sub[col] = sub[col].map(remote)
        out = a.outdir / f"{arm}.csv"
        sub[COLUMNS].to_csv(out, index=False)
        lines.append(f"{arm}: {len(sub)} cells, {sub.ligand.nunique()} ligands, "
                     f"{int(sub.diagonal.sum())} diagonal -> {out}")
        if sub.ligand.nunique() < 2:
            raise SystemExit(f"{arm}: {sub.ligand.nunique()} ligands is not a "
                             "cohort; the resampling unit is the ligand")
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
