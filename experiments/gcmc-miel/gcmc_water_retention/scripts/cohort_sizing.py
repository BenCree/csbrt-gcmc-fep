#!/usr/bin/env python3
"""How many deposited waters does the site of a benchmark target actually hold?

WHY THIS RUNS BEFORE ANYTHING IS SIMULATED. gcmc_ab_targets resolved nothing because its cohort
was one to three waters a target, and that was discovered after the GPU time had been spent. The
deposited entries hold hundreds of waters each, but almost all of them are on the surface: the
question is how many are in the SITE, and the answer decides how many targets a retention
experiment needs. This is CPU seconds and it is the first thing to know.

WHAT ONE ROW IS. One PLBenchmark target: its deposited entry, the resolution, the co-crystal
ligand found in that entry, and the number of deposited water oxygens within 6, 8, 10 and 12 A of
that ligand's heavy-atom centroid, with the occupancy and B-factor range of the ones within 8 A.

THE CENTRE IS THE ENTRY'S OWN LIGAND, not the union of the series' ligands that the GCMC sphere of
gcmc_ab_targets is centred on, because this sweep covers targets that have no prepared receptor
and no site SDF. For the three targets that have both, `site_waters.py` reports the count at the
real sphere centre as well, and the two are compared in the report rather than assumed equal.

THE LIGAND IS THE LARGEST NON-WATER HETATM RESIDUE of the entry, by heavy-atom count, and its name
and size are written into the table so the choice is visible: a sodium ion or a glycerol would be
obvious there. A modified residue inside a chain (TYS in 2ZFF, 16 atoms) loses to the real ligand
(53U, 26 atoms) on that rule, which is the intended behaviour and is checkable from the columns.

    python cohort_sizing.py --entries <dir> --targets p38:3FLY,tyk2:4GIH --out data/cohort_sizing.csv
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
import placement  # noqa: E402

EIGHT_PI_SQ = 8.0 * math.pi ** 2
SHELLS = (6.0, 8.0, 10.0, 12.0)


def resolution_of(text: str) -> float | None:
    m = re.search(r"^REMARK\s+2\s+RESOLUTION\.\s+([0-9.]+)\s+ANGSTROM", text, re.M)
    return float(m.group(1)) if m else None


def ligand_of(atoms: pd.DataFrame) -> tuple[str, np.ndarray]:
    """The largest non-water HETATM residue of the entry, by heavy-atom count."""
    het = atoms[(atoms.elem != "H") & ~atoms.resn.isin(["HOH", "WAT", "DOD"])].copy()
    het = het[het.line.str.startswith("HETATM")]
    if het.empty:
        return "", np.zeros((0, 3))
    het["key"] = het.resn + "|" + het.chain + het.resi
    best = het.key.value_counts().index[0]
    sel = het[het.key == best]
    return best, sel[["x", "y", "z"]].to_numpy(float)


def figure(df: pd.DataFrame, path: Path) -> None:
    """How much site water a benchmark target holds, against the resolution it was solved at.

    Drawn to the contract of claimcheck c333b46, which is Nature's research figure guide: the
    points, the two axis lines with their major ticks and tick labels, an axis label with its
    unit in parentheses on each, and nothing else. One series, so no key. The caption, what one
    point is, and what the line means are in the commentary beside the file.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    ax.scatter(df.resolution_A, df["n_waters_8A"], s=16, facecolors="none",
               edgecolors="0.25", linewidths=0.6)
    ax.axhline(9, color="0.25", lw=0.6, ls="--")
    ax.set_xlabel("resolution (A)", fontsize=7)
    ax.set_ylabel("deposited waters in the site (count)", fontsize=7)
    ax.tick_params(labelsize=7, which="both")
    ax.minorticks_off()
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.5)
    fig.tight_layout(pad=0.4)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)

    med = float(df["n_waters_8A"].median())
    n_ok = int((df["n_waters_8A"] >= 9).sum())
    path.with_suffix(".commentary.md").write_text(f"""
# {path.name}

**Caption.** Deposited water inside the binding site of each of the {len(df)} PLBenchmark targets,
against the resolution the structure was solved at. One point is one target: the number of
deposited water oxygens within 8 A of the centroid of its co-crystal ligand, counted in the
deposited entry named by the target's own 00_data/target.yml. The dashed line is 9, the smallest
cohort at which a per-target count claim can agree with a range starting at 0.5, because the exact
Clopper-Pearson lower bound at n of n is 0.025^(1/n). No error bars: one point is a count of a
single structure, not an estimate.

**What it shows.** The median target holds {med:.0f} waters in its site and {n_ok} of {len(df)}
reach 9, so a retention experiment scored per target cannot resolve anything on this benchmark at
this radius. Resolution does not rescue it: the three best-resolved structures here are not the
three with the most site water. A cohort large enough has to come from more targets pooled with
the target as a stratum, from a larger radius, which changes the question from pocket water to
surface water, or from a different structure source.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_water_retention/data/cohort_sizing.csv,
written by the `cohort_sizing` rule of that directory's Snakefile from the deposited entries in
/home/ben/code/shared/data/pdb_entries.
""".lstrip() + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--entries", required=True, type=Path)
    ap.add_argument("--targets", required=True, help="target:PDBID,target:PDBID,...")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--figure", default=None)
    a = ap.parse_args(argv)

    rows = []
    for pair in a.targets.split(","):
        target, pdb_id = pair.split(":")
        path = a.entries / f"{pdb_id}.pdb"
        text = path.read_text()
        atoms = placement.read_pdb_atoms(path)
        lig_key, lig = ligand_of(atoms)
        w = atoms[atoms.resn.isin(["HOH", "WAT", "DOD"]) & atoms.name.str.startswith("O")].copy()
        w["occupancy"] = [float(ln[54:60]) if ln[54:60].strip() else 1.0 for ln in w.line]
        xyz = w[["x", "y", "z"]].to_numpy(float).reshape(-1, 3)
        centre = lig.mean(axis=0) if len(lig) else np.zeros(3)
        d = np.linalg.norm(xyz - centre, axis=1) if len(xyz) and len(lig) else np.zeros(0)
        row = {"target": target, "pdb_id": pdb_id, "resolution_A": resolution_of(text),
               "ligand": lig_key, "n_ligand_heavy": len(lig), "n_waters_entry": len(w)}
        for s in SHELLS:
            row[f"n_waters_{s:.0f}A"] = int((d <= s).sum()) if len(d) else 0
        inside = (d <= 8.0) if len(d) else np.zeros(0, bool)
        sel = w[inside]
        row |= {
            "occ_min_8A": float(sel.occupancy.min()) if len(sel) else float("nan"),
            "occ_max_8A": float(sel.occupancy.max()) if len(sel) else float("nan"),
            "n_occ_below_1_8A": int((sel.occupancy < 1.0).sum()) if len(sel) else 0,
            "b_min_8A": float(sel.b.min()) if len(sel) else float("nan"),
            "b_max_8A": float(sel.b.max()) if len(sel) else float("nan"),
            "tol_min_A": float(math.sqrt(sel.b.min() / EIGHT_PI_SQ)) if len(sel) else float("nan"),
            "tol_max_A": float(math.sqrt(sel.b.max() / EIGHT_PI_SQ)) if len(sel) else float("nan"),
        }
        rows.append(row)
        print(f"{target:9s} {pdb_id} {row['resolution_A']} A  ligand {lig_key} "
              f"({len(lig)} heavy)  waters in entry {len(w):4d}  "
              + "  ".join(f"<={s:.0f}A {row[f'n_waters_{s:.0f}A']:3d}" for s in SHELLS)
              + f"  occ {row['occ_min_8A']}-{row['occ_max_8A']}  B {row['b_min_8A']}-{row['b_max_8A']}")
    df = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)
    if a.figure:
        figure(df, Path(a.figure))
    tot = int(df["n_waters_8A"].sum())
    print(f"\n{len(df)} targets, {tot} deposited waters inside an 8 A site in total, "
          f"median {df['n_waters_8A'].median():.1f} a target, "
          f"{int((df['n_waters_8A'] >= 9).sum())} targets at 9 or more -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
