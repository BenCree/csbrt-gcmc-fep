"""Starting structures beside miel's originals, for inspection by eye.

QUESTION. Are our GCMC starting structures the same molecules, in the same
frame, as the complexes miel benchmarks on, and where do our hydration sites
sit relative to miel's truncated pocket? A site inside space miel's cut removed
would be water where miel's calculation has vacuum or a cap.

A DEFECT FOUND BY THIS SCRIPT. pla15_water_sites/prepare.py writes ligand.sdf
with every atom labelled carbon, hydrogens included, on the stated ground that
PLA15's `unk` residue has no element column; it has one. gcmc_apo.py takes the
sphere centre as the mean of the non-hydrogen atoms of that file, so the centre
averaged hydrogens in. centre_shift_A records how far that moved it. The PyMOL
view loads ligand_elements.pdb, miel's own `unk` records, instead.

INPUTS. miel_benchmarking at commit 3299e49 (cole-group), PLA15_source/<code>.pdb:
the truncated complex miel scores, ligand as residue UNK, no water. Ours, from
the pull rule: prepared/<code>/receptor_whole.pdb, ligand.sdf,
deposited_waters.pdb, and the site PDBs placement.py wrote (occupancy >= 0.2,
B-factor = occupancy).

WHAT IS MEASURED, per receptor, heavy atoms only:
  ligand_offset_A     mean distance from each miel ligand atom to the nearest
                      atom of our ligand. About 0 means same molecule, same frame.
  receptor_matched    fraction of miel's receptor atoms, caps excluded, with an
                      atom of our receptor within 0.1 A.
  n_caps              miel's truncation-cap atoms (residue bbn and similar),
                      which have no counterpart in a whole protein.
  sites_clash         our sites at occupancy >= 0.5 within 2.6 A of a miel
                      receptor atom: water where miel's model has protein.
  sites_in_pocket     nearest miel receptor atom 2.6 to 4.0 A: a water that
                      would touch miel's pocket.
  sites_beyond        nearest miel receptor atom beyond 4.0 A: outside the
                      truncated model, which miel never sees.

Not a registered claim: this is a structural comparison for inspection. The
frame agreement is its check and is printed first in the report.

COST. Seconds, CPU.
"""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

import placement as pl

CAPS = {"BBN", "BNC", "BCC", "BCB", "NME", "ACE", "NMA"}


def pml(code: str, runs: list[str]) -> str:
    lines = [
        "reinitialize",
        f"load miel_original.pdb, miel_{code}",
        f"load ours_receptor.pdb, ours_{code}",
        f"load ligand_elements.pdb, ligand_{code}",
        f"load crystal_waters.pdb, crystal_{code}",
        f"hide everything",
        f"show cartoon, ours_{code}",
        f"color grey80, ours_{code}",
        f"show sticks, miel_{code} and not resn UNK",
        f"color slate, miel_{code} and elem C",
        f"show sticks, miel_{code} and resn UNK",
        f"color yellow, miel_{code} and resn UNK and elem C",
        f"show sticks, ligand_{code}",
        f"color orange, ligand_{code} and elem C",
        f"show nb_spheres, crystal_{code}",
        f"color red, crystal_{code}",
        f"set nb_spheres_size, 0.35",
    ]
    for run in runs:
        lines += [f"load gcmc_{run}_sites.pdb, gcmc_{run}_{code}",
                  f"show spheres, gcmc_{run}_{code}",
                  f"set sphere_scale, 0.3, gcmc_{run}_{code}",
                  f"spectrum b, blue_white_red, gcmc_{run}_{code}, minimum=0.2, maximum=1.0"]
    lines += [f"orient ligand_{code}", "# sites: B = GCMC occupancy, blue 0.2 to red 1.0; "
              "red nb_spheres = deposited waters; yellow = miel ligand, orange = ours"]
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--miel-source", type=Path, required=True)
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--site-pdb", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--figure", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    a = ap.parse_args()

    runs = sorted(p.name for p in a.site_pdb.iterdir() if p.is_dir())
    rows = []
    for src in sorted(a.miel_source.glob("*.pdb")):
        code = src.stem
        prep = a.raw / "prepared" / code
        d = a.out / code
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, d / "miel_original.pdb")
        shutil.copy2(prep / "receptor_whole.pdb", d / "ours_receptor.pdb")
        shutil.copy2(prep / "ligand.sdf", d / "ours_ligand_all_carbon.sdf")
        allm = pl.read_pdb_atoms(src)
        unk = allm[allm.resn.str.upper() == "UNK"]
        (d / "ligand_elements.pdb").write_text("\n".join(unk.line) + "\nEND\n")
        shutil.copy2(prep / "deposited_waters.pdb", d / "crystal_waters.pdb")
        present = []
        for run in runs:
            s = a.site_pdb / run / f"{code}_sites.pdb"
            if s.exists():
                shutil.copy2(s, d / f"gcmc_{run}_sites.pdb")
                present.append(run)
        (d / "inspect.pml").write_text(pml(code, present))

        miel = pl.read_pdb_atoms(src)
        miel = miel[miel.elem != "H"]
        up = miel.resn.str.upper()
        mlig = miel[up == "UNK"][["x", "y", "z"]].to_numpy(float)
        caps = up.isin(CAPS)
        mrec = miel[(up != "UNK") & ~caps][["x", "y", "z"]].to_numpy(float)
        mrec_all = miel[up != "UNK"][["x", "y", "z"]].to_numpy(float)
        lig, _ = pl.sdf_heavy(prep / "ligand.sdf")   # every atom labelled C, hydrogens included
        uxyz = unk[["x", "y", "z"]].to_numpy(float)
        heavy = unk[unk.elem != "H"][["x", "y", "z"]].to_numpy(float)
        centre_shift = float(np.linalg.norm(uxyz.mean(0) - heavy.mean(0)))
        ours = pl.read_pdb_atoms(prep / "receptor_whole.pdb")
        ours = ours[ours.elem != "H"][["x", "y", "z"]].to_numpy(float)
        row = dict(receptor=code, n_miel_ligand=len(mlig), n_our_ligand=len(lig),
                   n_ligand_hydrogens=int((unk.elem == "H").sum()), centre_shift_A=centre_shift,
                   ligand_offset_A=float(np.mean(pl.nearest(mlig, lig))),
                   n_miel_receptor=len(mrec), n_caps=int(caps.sum()),
                   receptor_matched=float(np.mean(pl.nearest(mrec, ours) <= 0.1)) if len(mrec) else np.nan)
        for run in runs:
            s = a.site_pdb / run / f"{code}_sites.pdb"
            if not s.exists():
                continue
            at = pl.read_pdb_atoms(s)
            hi = at[at.b >= 0.5][["x", "y", "z"]].to_numpy(float)
            dn = pl.nearest(hi, mrec_all)
            row[f"{run}_sites_occ05"] = len(hi)
            row[f"{run}_sites_clash"] = int((dn < 2.6).sum())
            row[f"{run}_sites_in_pocket"] = int(((dn >= 2.6) & (dn <= 4.0)).sum())
            row[f"{run}_sites_beyond"] = int((dn > 4.0).sum())
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(a.table, index=False)
    figure(df, runs, a.figure)
    lines = ["FRAME CHECK (ligand_offset_A should be about 0; receptor_matched about 1):"]
    for _, r in df.iterrows():
        lines.append(f"  {r.receptor}: ligand offset {r.ligand_offset_A:.3f} A over {r.n_miel_ligand} atoms "
                     f"(ours {r.n_our_ligand}); {r.receptor_matched:.3f} of {r.n_miel_receptor} miel receptor "
                     f"atoms matched; {r.n_caps} cap atoms; our SDF counts {r.n_ligand_hydrogens} hydrogens "
                     f"as carbon, moving the GCMC sphere centre {r.centre_shift_A:.3f} A")
    for run in runs:
        c = [f"{run}_sites_{k}" for k in ("occ05", "clash", "in_pocket", "beyond")]
        if c[0] in df:
            t = df[c].sum()
            lines.append(f"{run}: of {int(t[c[0]])} sites at occupancy >= 0.5, {int(t[c[1]])} clash with miel's "
                         f"model, {int(t[c[2]])} touch its pocket, {int(t[c[3]])} lie beyond it (summed over "
                         "receptors for the count only; per receptor in the table)")
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def figure(df: pd.DataFrame, runs: list[str], path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 1 + len(runs), figsize=(5 + 5.5 * len(runs), 4.8), squeeze=False)
    ax = axes[0, 0]
    ax.scatter(df.ligand_offset_A, df.receptor_matched, c="k")
    for _, r in df.iterrows():
        ax.annotate(r.receptor, (r.ligand_offset_A, r.receptor_matched), fontsize=7,
                    xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("miel ligand atom to nearest atom of ours (A, mean)")
    ax.set_ylabel("fraction of miel receptor atoms (caps excluded)\nwith an atom of ours within 0.1 A")
    ax.set_title("same molecules, same frame?", fontsize=9)
    for ax, run in zip(axes[0, 1:], runs):
        col = f"{run}_sites_occ05"
        d = df[df[col].notna()] if col in df else df.iloc[0:0]
        x = np.arange(len(d))
        b = np.zeros(len(d))
        for k, c in (("clash", "tab:red"), ("in_pocket", "tab:blue"), ("beyond", "0.7")):
            v = d[f"{run}_sites_{k}"].to_numpy(float)
            ax.bar(x, v, bottom=b, color=c, label={"clash": "< 2.6 A from miel atom (clash)",
                                                    "in_pocket": "2.6 to 4.0 A (touches miel pocket)",
                                                    "beyond": "> 4.0 A (outside miel's model)"}[k])
            b += v
        ax.set_xticks(x, d.receptor, rotation=60, fontsize=7)
        ax.set_ylabel("GCMC sites at occupancy >= 0.5")
        ax.set_title(f"{run} run: where our sites sit relative to miel's truncated pocket", fontsize=9)
        ax.legend(fontsize=7)
    fig.suptitle(f"PLA15, {len(df)} receptors: our starting structures against miel_benchmarking "
                 "PLA15_source (3299e49); one bar per receptor, no pooling", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
