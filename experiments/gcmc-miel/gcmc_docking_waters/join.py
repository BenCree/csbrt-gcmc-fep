#!/usr/bin/env python
"""Bring the five arms onto one row per cell, and recompute the dry RMSD from its own pose.

    python join.py --cells data/cells.csv --dock-dir data/dock \
        --waters-dir data/waters --pose-dir data/dry_poses \
        --frame-ids data/frame_ca_ids_full.npy \
        --out-cells data/cells_scored.csv --out-ligand data/per_ligand.csv \
        --out-waters data/waters_all.csv --report logs/join.txt

WHY THE DRY RMSD IS RECOMPUTED HERE
------------------------------------
Job 66901's number is carried across, and a SECOND copy is derived from that
job's own stored pose through the same `pocket_ca` and `kabsch` this project
uses everywhere else. The two must agree. If they do not, this project's
geometry stack differs from the accepted one, and since the oracle arm maps the
crystal pose by inverting exactly that transform, an unnoticed difference would
put the oracle's waters in the wrong place while every other arm stayed right.
Section 64 ran the equivalent check and reproduced job 66901 at max |dRMSD|
7.55e-15 with 0 disagreements on the 2 A call.

The verdict on it is registered as K1. ERRORS #310 warns that a claim at exactly
1.0 can measure the bootstrap's resolution rather than the science, so the
maximum absolute difference and the count of cells that disagree on the 2 A call
are reported here as plain numbers beside it, and those are what a reader should
believe.

WHAT ONE ROW MEANS
------------------
`cells_scored.csv`: one cell, with every arm's top-1 RMSD in angstroms and an
empty value where an arm did not cover it. `per_ligand.csv`: one ligand, with
the fraction of its cells each arm recovered within 2 A, which is the row a
bootstrap resamples. `waters_all.csv`: one (cell, arm), the water diagnostics
joined to that arm's outcome, plus the method's and the control's obstruction
counts side by side on the same row so M2 can be computed.

RESTRICTING TO THE DOCKED CELLS, `--manifest`
---------------------------------------------
Without it every cell in `--cells` is kept, and a per-ligand rate for the dry
arm is taken over ALL of that ligand's cells while the GCMC arms' rates are
taken over the cells that were docked. On a partial docking batch that compares
a ligand's success over eleven cells with its success over three, which is not a
paired number. With `--manifest` (the three arm manifests, which must name the
same cells) every output is restricted to those cells before anything is
averaged, so every arm's rate for a ligand is over the same rows.

WHAT A DOCKED CELL IS
---------------------
A cell counts as docked in an arm only if a chunk file holds a row for it with
`gnina_rank == 1`, `failed == False` and a finite RMSD. Every restricted cell
lacking that is written to `--out-dock-quarantine` with the reason read from the
rows themselves (ERRORS #285: a task can exit 0 with every row failed), and is
never dropped silently.
"""

from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "cluster"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from crossdock_array import kabsch, pocket_ca  # noqa: E402
import stats_arms as S  # noqa: E402

ARMS = ("gcmc_self", "gcmc_perm", "gcmc_oracle")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--dock-dir", required=True, type=Path)
    p.add_argument("--waters-dir", required=True, type=Path)
    p.add_argument("--pose-dir", required=True, type=Path)
    p.add_argument("--frame-ids", required=True, type=Path)
    p.add_argument("--out-cells", required=True, type=Path)
    p.add_argument("--out-ligand", required=True, type=Path)
    p.add_argument("--out-waters", required=True, type=Path)
    p.add_argument("--out-waters-mc", required=True, type=Path,
                   help="the same rows for the METHOD and CONTROL arms only. "
                        "The oracle displaces by the crystal pose, so every "
                        "water it keeps is at least the displacement cutoff "
                        "from the ligand the obstruction is counted against and "
                        "its count is zero by construction; pooling a "
                        "structurally constant arm into that correlation would "
                        "make it describe the design rather than the physics")
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--manifest", nargs="+", type=Path, default=None,
                   help="the arm manifests that were docked. Every output is "
                        "restricted to their cells, which must be identical "
                        "across arms because the comparison is paired")
    p.add_argument("--out-dock-quarantine", type=Path, default=None,
                   help="one row per (cell, arm) with no usable rank-1 row, "
                        "and the reason read from the chunk rows")
    p.add_argument("--obstruct", type=float, default=2.0,
                   help="the obstruction counting distance the water reports "
                        "are expected to carry; checked against their content")
    return p.parse_args(argv)


def read_arm(pattern: str) -> pd.DataFrame:
    files = sorted(glob.glob(pattern))
    if not files:
        return pd.DataFrame(columns=["cell", "gnina_rank", "rmsd", "failed"])
    return pd.concat([pd.read_csv(f) for f in files], ignore_index=True)


def usable_top1(df: pd.DataFrame) -> pd.DataFrame:
    """Rank-1 rows that are neither flagged failed nor missing an RMSD."""
    failed = df.failed.astype(str).str.lower().eq("true")
    return df[(df.gnina_rank == 1) & ~failed & np.isfinite(df.rmsd.astype(float))]


def arm_top1(df: pd.DataFrame, name: str) -> tuple[pd.DataFrame, int, int]:
    """One top-1 RMSD per cell, and how many cells had more than one rank-1 row.

    Returns (table, n_duplicated_cells, n_duplicated_that_disagree). A cell
    docked twice keeps its first row; the counts say whether that choice could
    have mattered.
    """
    ok = usable_top1(df)
    dup = ok[ok.cell.duplicated(keep=False)]
    n_dup = int(dup.cell.nunique())
    n_disagree = int((dup.groupby("cell").rmsd.nunique() > 1).sum()) if n_dup else 0
    t = ok[["cell", "rmsd"]].rename(columns={"rmsd": name}).drop_duplicates("cell")
    return t, n_dup, n_disagree


def dock_quarantine(df: pd.DataFrame, cells: list[str], arm: str) -> pd.DataFrame:
    """Every expected cell without a usable rank-1 row, with the reason from its rows."""
    rows = []
    ok = set(usable_top1(df).cell)
    by_cell = {c: g for c, g in df.groupby("cell")} if len(df) else {}
    for c in cells:
        if c in ok:
            continue
        g = by_cell.get(c)
        if g is None:
            why = "no row in any chunk file"
        elif g.failed.astype(str).str.lower().eq("true").any():
            why = "failed=True in the chunk rows"
        elif not (g.gnina_rank == 1).any():
            why = "rows present but no rank-1 pose"
        else:
            why = "rank-1 RMSD is not finite"
        rows.append(dict(cell=c, arm=arm, reason=why))
    return pd.DataFrame(rows, columns=["cell", "arm", "reason"])


def manifest_cells(paths: list[Path]) -> set[str]:
    """The docked cell set, refused unless every arm names the same cells."""
    sets = {p.name: set(pd.read_csv(p).cell) for p in paths}
    first = next(iter(sets.values()))
    for name, s in sets.items():
        if s != first:
            raise SystemExit(f"{name} names {len(s ^ first)} cells the others do "
                             "not; the comparison is paired and needs one cell set")
    return first


def obstruction_inconsistent(waters: pd.DataFrame, cutoff: float) -> int:
    """Rows whose count disagrees with their own nearest-water distance at `cutoff`.

    A nearest retained water at or beyond the cutoff forces a count of zero, and
    one inside it forces at least one. Rows written at any other counting
    distance fail this wherever a nearest water falls between the two.
    """
    d = pd.to_numeric(waters.min_water_to_crystal, errors="coerce")
    n = pd.to_numeric(waters.n_obstructing, errors="coerce")
    ok = d.notna() & n.notna()
    bad = ((d >= cutoff) & (n > 0)) | ((d < cutoff) & (n == 0))
    return int((bad & ok).sum())


def recompute_dry(cells: pd.DataFrame, pose_dir: Path, frame_ids: np.ndarray):
    """The dry top-1 RMSD, from job 66901's own pose, through this project's stack."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdMolAlign
    RDLogger.DisableLog("rdApp.*")
    ca_cache: dict[str, np.ndarray] = {}

    def ca(path: str) -> np.ndarray:
        if path not in ca_cache:
            arr, got = pocket_ca(Path(path), frame_ids)
            if len(got) != len(frame_ids):
                raise SystemExit(f"{path}: {len(got)}/{len(frame_ids)} frame CAs")
            ca_cache[path] = arr
        return ca_cache[path]

    out, notes = {}, []
    for _, r in cells.iterrows():
        f = pose_dir / f"{r.cell}.sdf"
        if not f.exists() or f.stat().st_size == 0:
            notes.append(f"{r.cell}: dry pose absent")
            continue
        try:
            poses = [m for m in Chem.SDMolSupplier(str(f)) if m is not None]
            crystal = Chem.MolFromMolFile(str(r.ligand_sdf))
        except OSError as e:
            notes.append(f"{r.cell}: unreadable ({type(e).__name__})")
            continue
        if not poses or crystal is None:
            notes.append(f"{r.cell}: no parseable pose or crystal ligand")
            continue
        R_rot, pc, qc = kabsch(ca(r.receptor_pdb), ca(r.ligand_pdb))
        pose = poses[0]
        conf = pose.GetConformer()
        xyz = (np.array(conf.GetPositions()) - pc) @ R_rot + qc
        for i in range(pose.GetNumAtoms()):
            conf.SetAtomPosition(i, xyz[i].tolist())
        try:
            out[r.cell] = float(rdMolAlign.CalcRMS(pose, crystal))
        except Exception as e:
            notes.append(f"{r.cell}: CalcRMS failed ({type(e).__name__})")
    return out, notes


def main(argv=None) -> int:
    a = parse_args(argv)
    cells = pd.read_csv(a.cells)
    n_declared = len(cells)
    restricted = None
    if a.manifest:
        restricted = manifest_cells(a.manifest)
        unknown = restricted - set(cells.cell)
        if unknown:
            raise SystemExit(f"{len(unknown)} manifest cells are not in {a.cells}")
        cells = cells[cells.cell.isin(restricted)].reset_index(drop=True)
    frame_ids = np.load(a.frame_ids)

    rec, notes = recompute_dry(cells, a.pose_dir, frame_ids)
    cells["rmsd_dry_recomputed"] = cells.cell.map(rec)

    dup_lines, quarantine = [], []
    for arm in ARMS:
        raw = read_arm(str(a.dock_dir / arm / "*.csv"))
        t, n_dup, n_dis = arm_top1(raw, f"rmsd_{arm}")
        dup_lines.append(f"  {arm:12s} {len(raw)} chunk rows, "
                         f"{raw.cell.nunique()} cells, {len(t)} usable top-1; "
                         f"{n_dup} cells with more than one rank-1 row, "
                         f"{n_dis} of them disagreeing")
        quarantine.append(dock_quarantine(raw, list(cells.cell), arm))
        cells = cells.merge(t, on="cell", how="left")
    quarantine = pd.concat(quarantine, ignore_index=True)
    if a.out_dock_quarantine is not None:
        a.out_dock_quarantine.parent.mkdir(parents=True, exist_ok=True)
        quarantine.to_csv(a.out_dock_quarantine, index=False)
    a.out_cells.parent.mkdir(parents=True, exist_ok=True)
    cells.to_csv(a.out_cells, index=False)

    # Per ligand, which is the row a bootstrap resamples.
    arms_all = ["dry", "deposited"] + list(ARMS)
    per = cells.groupby("ligand").apply(
        lambda g: pd.Series({
            "n_cells": len(g),
            "n_diagonal": int(g.diagonal.sum()),
            "in_q41": bool(g.in_q41.any()),
            **{f"succ_{arm}": np.nanmean(S.success(g[f"rmsd_{arm}"]))
               for arm in arms_all},
        }), include_groups=False).reset_index()
    per.to_csv(a.out_ligand, index=False)

    # Waters, joined to the outcome of the arm each row describes.
    wf = [f for f in sorted(glob.glob(str(a.waters_dir / "*.csv")))
          if not f.endswith("_quarantine.csv")]
    waters = pd.concat([pd.read_csv(f) for f in wf], ignore_index=True)
    if restricted is not None:
        waters = waters[waters.cell.isin(restricted)].reset_index(drop=True)
    n_inconsistent = obstruction_inconsistent(waters, a.obstruct)
    long = cells.melt(id_vars=["cell"],
                      value_vars=[f"rmsd_{x}" for x in ARMS],
                      var_name="arm", value_name="rmsd_top1")
    long["arm"] = long.arm.str.replace("rmsd_", "", regex=False)
    waters = waters.merge(long, on=["cell", "arm"], how="left")
    # The method's and the control's obstruction counts on ONE row, which is what
    # M2 needs: relate correlates two columns of one file.
    wide = waters.pivot_table(index="cell", columns="arm", values="n_obstructing")
    for arm in ARMS:
        if arm in wide.columns:
            waters[f"n_obstructing_{arm.replace('gcmc_', '')}"] = \
                waters.cell.map(wide[arm])
    waters = waters.rename(columns={"n_obstructing_self": "n_obstructing_self",
                                    "n_obstructing_perm": "n_obstructing_perm"})
    waters.to_csv(a.out_waters, index=False)
    mc = waters[waters.arm.isin(["gcmc_self", "gcmc_perm"])]
    mc.to_csv(a.out_waters_mc, index=False)

    d = cells.dropna(subset=["rmsd_dry", "rmsd_dry_recomputed"])
    diff = (d.rmsd_dry - d.rmsd_dry_recomputed).abs()
    call = ((d.rmsd_dry < 2) != (d.rmsd_dry_recomputed < 2)).sum()
    lines = [
        f"cells: {len(cells)} of {n_declared} declared"
        + (f", restricted to the {len(restricted)} cells named by "
           f"{', '.join(p.name for p in a.manifest)}" if restricted is not None
           else "")
        + f"; ligands: {cells.ligand.nunique()}, receptors: "
          f"{cells.receptor.nunique()}",
        "",
        "docking rows, read from the chunk files' own content",
        *dup_lines,
        f"  (cell, arm) pairs with no usable rank-1 row: {len(quarantine)}"
        + (f" -> {a.out_dock_quarantine}" if a.out_dock_quarantine else ""),
        *[f"    {r.arm} {r.cell}: {r.reason}" for r in quarantine.head(20).itertuples()],
        "",
        f"water reports: {len(waters)} rows; rows whose n_obstructing disagrees "
        f"with their own nearest-water distance at {a.obstruct} A: {n_inconsistent}",
        "",
        "K1, the known answer, as plain numbers rather than a verdict",
        f"  recomputed on {len(d)} of {len(cells)} cells",
        f"  max |dRMSD| = {diff.max():.3e} A, mean {diff.mean():.3e} A",
        f"  cells disagreeing on the 2 A call: {int(call)}",
        f"  pearson r = {np.corrcoef(d.rmsd_dry, d.rmsd_dry_recomputed)[0,1]:.12f}",
        "",
        "arm coverage",
    ]
    for arm in arms_all:
        col = f"rmsd_{arm}"
        n = int(cells[col].notna().sum())
        lines.append(f"  {arm:14s} {n:5d} cells "
                     f"({100*np.nanmean(S.success(cells[col])):.2f}% under 2 A)")
    lines += ["", f"water rows: {len(waters)}, of which method and control "
              f"{len(mc)} (the oracle is excluded from M1 by construction, "
              f"mean obstruction {waters[waters.arm=='gcmc_oracle'].n_obstructing.mean():.3f})",
              "", "NOTES"] + \
        ["  " + n for n in notes[:30]]
    if len(notes) > 30:
        lines.append(f"  ... {len(notes) - 30} more")
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
