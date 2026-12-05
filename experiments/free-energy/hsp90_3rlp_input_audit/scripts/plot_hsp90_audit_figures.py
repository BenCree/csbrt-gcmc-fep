#!/usr/bin/env python3
"""Generate Nature-compliant clearance scatter and visual inspection PNGs for hsp90_3rlp_input_audit."""

from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import networkx as nx
import numpy as np
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem, Draw


WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "SOL", "SPC", "T3P", "TIP3"})


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--staged-dir", type=Path, required=True)
    p.add_argument("--openfe-exp-dir", type=Path, required=True)
    p.add_argument("--ligands-csv", type=Path, required=True)
    p.add_argument("--edges-csv", type=Path, required=True)
    p.add_argument("--out-figures-dir", type=Path, required=True)
    return p.parse_args(argv)


def _apply_nature_rc() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.visible": False,
        "ytick.minor.visible": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
    })


def draw_clearance_scatter(
    lig_rows: list[dict[str, str]],
    png_path: Path,
    commentary_path: Path,
    ligands_csv: Path,
) -> None:
    """Draw Nature-compliant scatter: protein clearance vs restored 3RLP crystal-water clearance."""
    _apply_nature_rc()
    png_path.parent.mkdir(parents=True, exist_ok=True)

    prot_d = np.array([float(r["min_dist_to_protein_heavy_A"]) for r in lig_rows], dtype=float)
    wat_d = np.array([float(r["min_dist_to_crystal_water_A"]) for r in lig_rows], dtype=float)
    displacing = wat_d < 2.0

    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 115.0 / 25.4), dpi=300)

    if np.any(~displacing):
        ax.scatter(
            prot_d[~displacing],
            wat_d[~displacing],
            s=36,
            marker="s",
            color="#2980B9",
            edgecolors="black",
            linewidths=0.6,
            zorder=4,
            label="Clears restored 3RLP waters (>= 2.0 A)",
        )
    if np.any(displacing):
        ax.scatter(
            prot_d[displacing],
            wat_d[displacing],
            s=38,
            marker="o",
            color="#C0392B",
            edgecolors="black",
            linewidths=0.6,
            zorder=4,
            label="Overlaps restored 3RLP waters (< 2.0 A)",
        )

    ax.axvline(1.5, linestyle="--", color="#222222", linewidth=0.6, zorder=2, label="Protein clash limit (1.5 A)")
    ax.axhline(2.0, linestyle=":", color="#555555", linewidth=0.6, zorder=2, label="Water displacement cutoff (2.0 A)")

    x_lo = min(1.3, float(np.min(prot_d)) - 0.15)
    x_hi = float(np.max(prot_d)) + 0.15
    y_lo = 0.0
    y_hi = float(np.max(wat_d)) + 0.45
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.set_xlabel("Minimum ligand-to-protein heavy-atom distance (A)")
    ax.set_ylabel("Minimum ligand-to-restored-water distance (A)")
    ax.legend(frameon=False, loc="upper left", fontsize=7)

    fig.tight_layout()
    fig.savefig(png_path, dpi=300)
    plt.close(fig)

    n_disp = int(np.sum(displacing))
    n_clr = int(np.sum(~displacing))
    disp_names = [r["ligand"] for r, d in zip(lig_rows, displacing) if d]
    clr_names = [r["ligand"] for r, d in zip(lig_rows, displacing) if not d]
    commentary_path.write_text(
        "# Commentary: Protein and Crystal-Water Heavy-Atom Clearance Across 11 hsp90_kung Ligands\n\n"
        f"Hsp90 alpha (`hsp90_kung`, PDB `3RLP`), `11` congeneric ligands in `{ligands_csv.resolve()}`; "
        "one point is one input ligand pose from `ligands.sdf` measured against receptor heavy atoms and the `3` restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`); "
        "no error bars are drawn because each value is a deterministic Euclidean minimum distance on the single crystallographic input pose.\n\n"
        f"- **Red circles (`n = {n_disp}`)**: ligands within `2.0` A of at least one restored buried crystal water ({', '.join(disp_names)}).\n"
        f"- **Blue squares (`n = {n_clr}`)**: ligands at `>= 2.0` A from all three restored buried crystal waters ({', '.join(clr_names)}).\n"
        "- **Vertical dashed line**: `1.5` A protein heavy-atom steric clash threshold (all `11` ligands exceed this threshold).\n"
        "- **Horizontal dotted line**: `2.0` A crystal-water steric displacement threshold.\n",
        encoding="utf-8",
    )


def draw_ligands_2d_grid(
    ligands_sdf: Path,
    lig_rows: list[dict[str, str]],
    out_png: Path,
) -> None:
    """Render 300 dpi RDKit 2D structure grid of all 11 ligands with exp dG and formal charge."""
    out_png.parent.mkdir(parents=True, exist_ok=True)
    by_name = {r["ligand"]: r for r in lig_rows}
    mols: list[Chem.Mol] = []
    legends: list[str] = []
    for raw in Chem.SDMolSupplier(str(ligands_sdf), removeHs=True, sanitize=True, strictParsing=True):
        if raw is None:
            continue
        name = raw.GetProp("_Name").strip()
        m2d = Chem.Mol(raw)
        AllChem.Compute2DCoords(m2d)
        row = by_name[name]
        dg = float(row["exp_dg_kcal"])
        chg = int(row["formal_charge"])
        mols.append(m2d)
        legends.append(f"{name} | dG={dg:.2f} kcal/mol | q={chg:+d}e")

    img = Draw.MolsToGridImage(
        mols,
        molsPerRow=4,
        subImgSize=(500, 380),
        legends=legends,
        useSVG=False,
    )
    if not isinstance(img, Image.Image):
        img = Image.open(io.BytesIO(img.data))
    img.save(out_png, dpi=(300, 300))


def draw_edges_network(
    edge_rows: list[dict[str, str]],
    out_png: Path,
) -> None:
    """Draw 300 dpi network topology diagram of the 13 OpenFE edges colored by water regime."""
    _apply_nature_rc()
    out_png.parent.mkdir(parents=True, exist_ok=True)

    g = nx.Graph()
    for r in edge_rows:
        g.add_edge(
            r["ligand_a"],
            r["ligand_b"],
            regime=r["regime"],
            in_cycle=int(r["in_cycle"]),
            rb=int(r["allow_ring_breaking"]),
            unmapped=int(r["n_heavy_unmapped"]),
        )

    pos = nx.kamada_kawai_layout(g)
    regime_colors = {
        "dewet_structural": "#E67E22",
        "intact_structural": "#2980B9",
        "labile": "#C0392B",
    }

    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 125.0 / 25.4), dpi=300)
    ax.axis("off")

    for u, v, data in g.edges(data=True):
        col = regime_colors.get(data["regime"], "#555555")
        ls = "--" if data["rb"] == 1 else ("-" if data["in_cycle"] == 1 else ":")
        lw = 2.0 if data["rb"] == 1 else 1.2
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        ax.plot([x0, x1], [y0, y1], linestyle=ls, color=col, linewidth=lw, zorder=2)

    xs = [pos[n][0] for n in g.nodes()]
    ys = [pos[n][1] for n in g.nodes()]
    ax.scatter(xs, ys, s=360, color="#F4F6F7", edgecolors="#1C2833", linewidths=0.8, zorder=3)
    for n, (x, y) in pos.items():
        ax.text(x, y, n.replace("cmpd ", "c"), ha="center", va="center", fontsize=6.5, fontweight="bold", zorder=4)

    handles = [
        Line2D([0], [0], color="#E67E22", lw=1.4, label="dewet_structural"),
        Line2D([0], [0], color="#2980B9", lw=1.4, label="intact_structural"),
        Line2D([0], [0], color="#C0392B", lw=1.4, label="labile"),
        Line2D([0], [0], color="#222222", lw=2.0, ls="--", label="22-window ring-breaking (in cycle)"),
        Line2D([0], [0], color="#222222", lw=1.2, ls="-", label="11-window edge (in cycle)"),
        Line2D([0], [0], color="#222222", lw=1.2, ls=":", label="11-window bridge/leaf (not in cycle)"),
    ]
    ax.legend(handles=handles, frameon=False, loc="upper right", fontsize=6.5)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def _cell_matrix_from_cryst1(line: str) -> np.ndarray | None:
    """Build row-major 3x3 Cartesian box matrix from a PDB CRYST1 line."""
    if not line.startswith("CRYST1"):
        return None
    a = float(line[6:15])
    b = float(line[15:24])
    c = float(line[24:33])
    alpha = np.deg2rad(float(line[33:40]))
    beta = np.deg2rad(float(line[40:47]))
    gamma = np.deg2rad(float(line[47:54]))
    v_a = np.array([a, 0.0, 0.0], dtype=float)
    v_b = np.array([b * np.cos(gamma), b * np.sin(gamma), 0.0], dtype=float)
    cx = c * np.cos(beta)
    cy = c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma)
    cz = np.sqrt(max(0.0, c * c - cx * cx - cy * cy))
    v_c = np.array([cx, cy, cz], dtype=float)
    return np.vstack([v_a, v_b, v_c])


def _extract_reference_ca(pdb_path: Path) -> np.ndarray:
    ca: list[np.ndarray] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[12:16].strip() == "CA" and line[17:20].strip() not in {"ACE", "NME", "NMA"}:
            ca.append(np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float))
    return np.vstack(ca)


def _kabsch_align(mobile_ca: np.ndarray, ref_ca: np.ndarray, pts: np.ndarray) -> np.ndarray:
    mob_mean = mobile_ca.mean(axis=0)
    ref_mean = ref_ca.mean(axis=0)
    h = (mobile_ca - mob_mean).T @ (ref_ca - ref_mean)
    u, _, vt = np.linalg.svd(h)
    d = np.linalg.det(vt.T @ u.T)
    s = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    rot = vt.T @ s @ u.T
    return (pts - mob_mean) @ rot.T + ref_mean


def _extract_s0_pocket_waters(
    s0_dir: Path,
    ref_pdb: Path,
    centre: np.ndarray,
    radius_a: float = 10.0,
) -> np.ndarray:
    """Wrap S0 waters by triclinic minimum image, Kabsch-align to 3RLP, and filter within radius_a."""
    ref_ca = _extract_reference_ca(ref_pdb)
    pts: list[np.ndarray] = []
    for pdb in sorted(s0_dir.glob("*/*/prod/*-production-final.pdb")):
        cell: np.ndarray | None = None
        mob_ca: list[np.ndarray] = []
        wat_o: list[np.ndarray] = []
        for line in pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("CRYST1"):
                cell = _cell_matrix_from_cryst1(line)
                continue
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            resname = line[17:20].strip()
            name = line[12:16].strip()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            if resname in WATER_RESNAMES:
                elem = (line[76:78].strip() if len(line) >= 78 else "").upper()
                if elem == "O" or name.startswith("O"):
                    wat_o.append(xyz)
            elif name == "CA" and resname not in {"ACE", "NME", "NMA"}:
                mob_ca.append(xyz)
        if not wat_o or len(mob_ca) != len(ref_ca):
            continue
        mob_ca_arr = np.vstack(mob_ca)
        wat_arr = np.vstack(wat_o)
        if cell is not None:
            inv_cell = np.linalg.inv(cell)
            anchor = mob_ca_arr.mean(axis=0)
            delta = wat_arr - anchor[None, :]
            frac = delta @ inv_cell
            wat_arr = wat_arr - np.round(frac) @ cell
        aligned_w = _kabsch_align(mob_ca_arr, ref_ca, wat_arr)
        keep = np.linalg.norm(aligned_w - centre[None, :], axis=1) <= radius_a
        if np.any(keep):
            pts.append(aligned_w[keep])
    return np.vstack(pts) if pts else np.empty((0, 3), dtype=float)


def draw_pocket_waters_projection(
    ligands_sdf: Path,
    ref_pdb: Path,
    water_json_path: Path,
    s0_dir: Path,
    out_png: Path,
) -> None:
    """Draw 300 dpi XY and XZ orthogonal projections of ligands, restored 3RLP waters, 10 A sphere, and S0 waters."""
    _apply_nature_rc()
    out_png.parent.mkdir(parents=True, exist_ok=True)

    water_meta = json.loads(water_json_path.read_text(encoding="utf-8"))
    centre = np.asarray(water_meta["restored_centroid_angstrom"], dtype=float)
    restored_xyz = np.asarray([w["xyz"] for w in water_meta["restored_waters"]], dtype=float)

    lig_heavy_pts: list[np.ndarray] = []
    for mol in Chem.SDMolSupplier(str(ligands_sdf), removeHs=True, sanitize=True, strictParsing=True):
        if mol is None or mol.GetNumConformers() == 0:
            continue
        pos = np.asarray(mol.GetConformer().GetPositions(), dtype=float)
        lig_heavy_pts.append(pos)
    lig_xyz = np.vstack(lig_heavy_pts)
    s0_xyz = _extract_s0_pocket_waters(s0_dir, ref_pdb, centre, radius_a=10.0)

    fig, axes = plt.subplots(1, 2, figsize=(183.0 / 25.4, 98.0 / 25.4), dpi=300)
    panels = [
        (axes[0], 0, 1, "x (A)", "y (A)"),
        (axes[1], 0, 2, "x (A)", "z (A)"),
    ]
    for ax, ix, iy, xl, yl in panels:
        if s0_xyz.size > 0:
            ax.scatter(
                s0_xyz[:, ix], s0_xyz[:, iy],
                s=6, color="#5DADE2", alpha=0.45, linewidths=0.0, zorder=1,
                label="Stage-1 S0 GCMC waters (r <= 10 A)",
            )
        ax.scatter(
            lig_xyz[:, ix], lig_xyz[:, iy],
            s=10, color="#7F8C8D", alpha=0.55, linewidths=0.0, zorder=2,
            label="11 ligands heavy atoms",
        )
        ax.scatter(
            restored_xyz[:, ix], restored_xyz[:, iy],
            s=65, marker="*", color="#C0392B", edgecolors="black", linewidths=0.5, zorder=4,
            label="Restored 3RLP waters (W901-W903)",
        )
        circ = Circle(
            (centre[ix], centre[iy]), 10.0,
            fill=False, linestyle="--", edgecolor="#222222", linewidth=0.6, zorder=3,
            label="10.0 A GCMC sphere",
        )
        ax.add_patch(circ)
        ax.set_xlim(centre[ix] - 11.5, centre[ix] + 11.5)
        ax.set_ylim(centre[iy] - 11.5, centre[iy] + 14.5)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)

    axes[1].legend(frameon=False, loc="upper right", fontsize=6)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    opt = parse_args(argv)
    staged = opt.staged_dir.resolve()
    openfe_dir = opt.openfe_exp_dir.resolve()
    fig_dir = opt.out_figures_dir.resolve()

    with opt.ligands_csv.open(newline="", encoding="utf-8") as fh:
        lig_rows = list(csv.DictReader(fh))
    with opt.edges_csv.open(newline="", encoding="utf-8") as fh:
        edge_rows = list(csv.DictReader(fh))

    draw_clearance_scatter(
        lig_rows,
        fig_dir / "hsp90_water_and_protein_clearance.png",
        fig_dir / "hsp90_water_and_protein_clearance.commentary.md",
        opt.ligands_csv,
    )
    draw_ligands_2d_grid(
        staged / "inputs" / "ligands.sdf",
        lig_rows,
        fig_dir / "visual_inspect" / "hsp90_11_ligands_2d_grid.png",
    )
    draw_edges_network(
        edge_rows,
        fig_dir / "visual_inspect" / "hsp90_13_edges_network.png",
    )
    draw_pocket_waters_projection(
        staged / "inputs" / "ligands.sdf",
        staged / "inputs" / "hsp90_kung_3rlp_crystal.pdb",
        openfe_dir / "data" / "restored_buried_waters.json",
        staged / "s0_slice",
        fig_dir / "visual_inspect" / "hsp90_3rlp_pocket_waters_projection.png",
    )
    print(f"Wrote 4 visual audit figures under {fig_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
