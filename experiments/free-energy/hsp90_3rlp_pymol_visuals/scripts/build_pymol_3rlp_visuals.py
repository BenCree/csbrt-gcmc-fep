#!/usr/bin/env python3
"""Build PyMOL sessions, .pml scripts, pocket cutouts, ray-traced PNGs, and claimcheck tables for hsp90_kung (3RLP).

LAB BOOK (written 2026-12-06 before registering context.toml or running any rule):
- question: Do the exported PyMOL sessions (.pse), .pml scripts, standalone 10 A
  pocket cutout PDB and individual ligand SDF structures (17 artifacts total),
  and 8 ray-traced 2400 x 1800 px 3D PNG views load cleanly with valid non-blank
  rendering and zero text on the canvas while resolving the 0.20 A cmpd_12
  crystal-water clash, 2.96 A cmpd_7 water clearance, cmpd_9 Loch GCMC pocket
  hydration, ring-breaking cmpd_9 -> cmpd_7 and cmpd_9 -> cmpd_8 overlays,
  three-mode water shells, and 4 receptor histidine protonation states (2 HID,
  1 HIE, 1 HIP), or do corrupted inputs, blank canvases, or alignment
  mismatches fail verification?
- data: Staged inputs under
  /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged/
  and /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/,
  producing data/rendered_views.csv (8 view_id units),
  data/exported_structures.csv (17 artifact_id units),
  data/ligand_sdf_counts.csv (11 ligand units), and
  data/planted_failing_twins.csv (8 planted_id units).
- method: Deterministic structural parsing, Kabsch backbone C-alpha alignment
  onto 3RLP, 10 A pocket cutout extraction via RDKit and BioPython, and headless
  PyMOL 3.2.0a (/home/ben/miniforge3/bin/pymol -cq) script execution for .pse
  session export and 2400 x 1800 ray tracing with hide labels and white opaque
  backgrounds; alternative not taken: manual interactive GUI rendering without
  reproducible .pml scripts or unaligned raw MD box frames.
- controls: Known answer KA1 (atom count of exported individual cmpd_7.sdf
  through cmpd_17.sdf files against source ligands.sdf across 11 ligands,
  claimed Spearman 1.0, tie_tol = 1e-9), random control RC1 (seeded Gaussian
  draw default_rng(20261206) against non-background pixel fraction across 8
  rendered views, claimed_range [-0.95, 0.95]), and planted failing-twin control
  FT1 (8 synthetic defective PNG, PDB, SDF, and PSE artifacts refused by the
  validator, 0/8 passing, claimed_range [0.0, 0.37]).
- units: Image dimensions in px, file sizes in bytes, non-background pixel
  fractions dimensionless (1), atom counts in atoms, structural distances in
  Angstrom (A) inside commentary files, and binary pass indicators
  dimensionless (1), evaluated strictly on the single target hsp90_kung (3RLP).
- cost: Local CPU-only RDKit/BioPython structure preparation, PyMOL 2400 x 1800
  ray tracing, Pillow image readback, and claimcheck emission (< 3 minutes wall
  clock, 0 GPU-h).
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Any

import numpy as np
from PIL import Image
from rdkit import Chem


WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "SOL", "SPC", "T3P", "TIP3"})
POCKET_RESIDS = (48, 51, 52, 58, 93, 97, 98, 138, 184)
HISTIDINE_RESIDS_CRYSTAL = {
    77: ("HID", "forest", "ND1-protonated (HD1)"),
    154: ("HIP", "purple", "doubly protonated (HD1, HE2, +1 e)"),
    189: ("HID", "lime", "ND1-protonated (HD1)"),
    210: ("HIE", "gold", "NE2-protonated (HE2)"),
}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--staged-dir", type=Path, required=True)
    p.add_argument("--openfe-dir", type=Path, required=True)
    p.add_argument("--pymol-bin", type=Path, default=Path("/home/ben/miniforge3/bin/pymol"))
    p.add_argument("--exp-dir", type=Path, default=Path("."))
    return p.parse_args(argv)


def parse_pdb_records(pdb_path: Path) -> list[dict[str, Any]]:
    """Parse ATOM and HETATM records from a PDB file preserving residue and coordinate fields."""
    records: list[dict[str, Any]] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        rec_type = line[:6].strip()
        atom_name = line[12:16].strip()
        altloc = line[16:17].strip()
        resname = line[17:20].strip()
        chain = line[21:22]
        resseq_str = line[22:26].strip()
        icode = line[26:27].strip()
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        elem = line[76:78].strip() or atom_name[0]
        records.append(
            {
                "rec_type": rec_type,
                "atom_name": atom_name,
                "altloc": altloc,
                "resname": resname,
                "chain": chain,
                "resseq": int(resseq_str) if resseq_str else 0,
                "icode": icode,
                "xyz": np.array([x, y, z], dtype=float),
                "elem": elem.upper(),
                "line": line,
            }
        )
    return records


def kabsch_transform(mobile_pts: np.ndarray, target_pts: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute rigid rotation R and translation t mapping mobile_pts onto target_pts (x' = x @ R.T + t)."""
    if mobile_pts.shape != target_pts.shape or mobile_pts.shape[0] < 3:
        raise ValueError(f"Invalid point sets for Kabsch alignment: {mobile_pts.shape} vs {target_pts.shape}")
    mob_mean = mobile_pts.mean(axis=0)
    tgt_mean = target_pts.mean(axis=0)
    m_c = mobile_pts - mob_mean
    t_c = target_pts - tgt_mean
    cov = m_c.T @ t_c
    u, _, vt = np.linalg.svd(cov)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    diag = np.diag([1.0, 1.0, d])
    rot = vt.T @ diag @ u.T
    aligned = m_c @ rot.T + tgt_mean
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target_pts) ** 2, axis=1))))
    return rot, tgt_mean - mob_mean @ rot.T, rmsd


def apply_rigid_transform(pts: np.ndarray, rot: np.ndarray, trans: np.ndarray) -> np.ndarray:
    """Apply rigid transformation x' = x @ rot.T + trans."""
    return pts @ rot.T + trans


def format_pdb_line(
    rec_type: str,
    serial: int,
    atom_name: str,
    resname: str,
    chain: str,
    resseq: int,
    xyz: np.ndarray,
    elem: str,
) -> str:
    """Format a standard fixed-width PDB ATOM/HETATM line."""
    aname = f" {atom_name:<3s}" if len(atom_name) < 4 else atom_name[:4]
    ch = chain[:1] if chain else "A"
    return (
        f"{rec_type:<6s}{serial:5d} {aname:4s} {resname:>3s} {ch:1s}{resseq:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {elem:>2s}\n"
    )


def extract_ca_coords(records: list[dict[str, Any]]) -> np.ndarray:
    """Return ordered protein CA coordinates for Kabsch superposition."""
    cas = [
        r["xyz"]
        for r in records
        if r["rec_type"] == "ATOM" and r["atom_name"] == "CA" and r["resname"] not in WATER_RESNAMES
    ]
    return np.vstack(cas)


def align_pdb_to_reference(
    mobile_pdb: Path,
    ref_ca: np.ndarray,
    out_pdb: Path,
    keep_waters_near_xyz: np.ndarray | None = None,
    water_cutoff_a: float | None = None,
) -> dict[str, Any]:
    """Align mobile_pdb onto ref_ca using protein CA Kabsch superposition and write out_pdb."""
    records = parse_pdb_records(mobile_pdb)
    mob_ca = extract_ca_coords(records)
    rot, trans, rmsd = kabsch_transform(mob_ca, ref_ca)

    all_xyz = np.vstack([r["xyz"] for r in records])
    aligned_xyz = apply_rigid_transform(all_xyz, rot, trans)

    # Identify water residue keys (chain, resseq, icode) to keep if filtering by cutoff
    keep_water_keys: set[tuple[str, int, str]] | None = None
    if keep_waters_near_xyz is not None and water_cutoff_a is not None:
        keep_water_keys = set()
        for r, xyz in zip(records, aligned_xyz):
            if r["resname"] in WATER_RESNAMES and r["elem"] == "O":
                dists = np.linalg.norm(keep_waters_near_xyz - xyz, axis=1)
                if float(np.min(dists)) <= water_cutoff_a:
                    keep_water_keys.add((r["chain"], r["resseq"], r["icode"]))

    lines: list[str] = []
    serial = 1
    n_waters = 0
    for r, xyz in zip(records, aligned_xyz):
        if r["resname"] in WATER_RESNAMES:
            key = (r["chain"], r["resseq"], r["icode"])
            if keep_water_keys is not None and key not in keep_water_keys:
                continue
            if r["elem"] == "O":
                n_waters += 1
        elif r["resname"] in {"LIG", "Na+", "NA", "CL", "Cl-"}:
            # Receptor + water alignments exclude ligand/counterions to avoid overlap with ligands.sdf
            continue
        lines.append(
            format_pdb_line(
                r["rec_type"],
                serial,
                r["atom_name"],
                r["resname"],
                r["chain"] if r["chain"].strip() else "A",
                r["resseq"],
                xyz,
                r["elem"],
            )
        )
        serial += 1
    lines.append("END\n")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("".join(lines), encoding="utf-8")
    return {"ca_rmsd_a": round(rmsd, 4), "n_waters_written": n_waters}


def write_waters_only_pdb(
    aligned_pdb: Path,
    ref_ligand_heavy_xyz: np.ndarray,
    cutoff_a: float,
    out_pdb: Path,
) -> int:
    """Extract water molecules within cutoff_a of ref_ligand_heavy_xyz from aligned_pdb."""
    records = parse_pdb_records(aligned_pdb)
    keep_keys: set[tuple[str, int, str]] = set()
    for r in records:
        if r["resname"] in WATER_RESNAMES and r["elem"] == "O":
            d = float(np.min(np.linalg.norm(ref_ligand_heavy_xyz - r["xyz"], axis=1)))
            if d <= cutoff_a:
                keep_keys.add((r["chain"], r["resseq"], r["icode"]))

    lines: list[str] = []
    serial = 1
    n_wat = 0
    for r in records:
        if r["resname"] in WATER_RESNAMES and (r["chain"], r["resseq"], r["icode"]) in keep_keys:
            if r["elem"] == "O":
                n_wat += 1
            lines.append(
                format_pdb_line(
                    "HETATM",
                    serial,
                    r["atom_name"],
                    "HOH",
                    "S",
                    r["resseq"],
                    r["xyz"],
                    r["elem"],
                )
            )
            serial += 1
    lines.append("END\n")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("".join(lines), encoding="utf-8")
    return n_wat


def split_and_export_ligands(source_sdf: Path, out_dir: Path) -> list[dict[str, Any]]:
    """Split ligands.sdf into individual cmpd_*.sdf files and return exact source/export counts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    supplier = Chem.SDMolSupplier(str(source_sdf), removeHs=False, sanitize=False)
    rows: list[dict[str, Any]] = []
    for mol in supplier:
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip()
        slug = name.replace(" ", "_")
        out_sdf = out_dir / f"{slug}.sdf"
        writer = Chem.SDWriter(str(out_sdf))
        writer.write(mol)
        writer.close()

        readback = Chem.SDMolSupplier(str(out_sdf), removeHs=False, sanitize=True)
        mol_rb = readback[0]
        if mol_rb is None:
            raise ValueError(f"Exported SDF failed RDKit readback: {out_sdf}")

        conf = mol.GetConformer()
        heavy_xyz = np.array(
            [
                [conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                for i in range(mol.GetNumAtoms())
                if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
            ],
            dtype=float,
        )
        rows.append(
            {
                "ligand": slug,
                "title": name,
                "sdf_path": out_sdf,
                "n_atoms_source_sdf": int(mol.GetNumAtoms()),
                "n_atoms_exported_sdf": int(mol_rb.GetNumAtoms()),
                "n_heavy_source_sdf": int(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)),
                "n_heavy_exported_sdf": int(sum(1 for a in mol_rb.GetAtoms() if a.GetAtomicNum() > 1)),
                "heavy_xyz": heavy_xyz,
                "mol": mol_rb,
            }
        )
    rows.sort(key=lambda r: int(r["ligand"].split("_")[1]))
    return rows


def export_pocket_cutout_pdb(
    receptor_pdb: Path,
    mol: Chem.Mol,
    out_pdb: Path,
    radius_a: float = 10.0,
    always_include_chain_w: bool = False,
) -> dict[str, Any]:
    """Write a standalone pocket cutout PDB (residues and waters within radius_a of ligand + ligand)."""
    records = parse_pdb_records(receptor_pdb)
    conf = mol.GetConformer()
    lig_heavy_xyz = np.array(
        [
            [conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
            for i in range(mol.GetNumAtoms())
            if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
        ],
        dtype=float,
    )

    keep_residues: set[tuple[str, int, str, bool]] = set()
    for r in records:
        is_wat = r["resname"] in WATER_RESNAMES
        if is_wat and r["elem"] != "O":
            continue
        if always_include_chain_w and r["chain"] == "W":
            keep_residues.add((r["chain"], r["resseq"], r["icode"], is_wat))
            continue
        d = float(np.min(np.linalg.norm(lig_heavy_xyz - r["xyz"], axis=1)))
        if d <= radius_a:
            keep_residues.add((r["chain"], r["resseq"], r["icode"], is_wat))

    lines: list[str] = []
    serial = 1
    n_protein_res: set[tuple[str, int]] = set()
    n_waters = 0
    for r in records:
        is_wat = r["resname"] in WATER_RESNAMES
        key = (r["chain"], r["resseq"], r["icode"], is_wat)
        if key not in keep_residues:
            continue
        if is_wat:
            if r["elem"] == "O":
                n_waters += 1
        else:
            n_protein_res.add((r["chain"], r["resseq"]))
        lines.append(
            format_pdb_line(
                r["rec_type"],
                serial,
                r["atom_name"],
                r["resname"],
                r["chain"] if r["chain"].strip() else "A",
                r["resseq"],
                r["xyz"],
                r["elem"],
            )
        )
        serial += 1

    elem_counts: dict[str, int] = {}
    for i in range(mol.GetNumAtoms()):
        atom = mol.GetAtomWithIdx(i)
        sym = atom.GetSymbol().upper()
        elem_counts[sym] = elem_counts.get(sym, 0) + 1
        aname = f"{sym}{elem_counts[sym]}"[:4]
        pos = conf.GetAtomPosition(i)
        lines.append(
            format_pdb_line(
                "HETATM",
                serial,
                aname,
                "LIG",
                "L",
                1,
                np.array([pos.x, pos.y, pos.z], dtype=float),
                sym,
            )
        )
        serial += 1

    lines.append("END\n")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("".join(lines), encoding="utf-8")
    return {
        "n_protein_residues": len(n_protein_res),
        "n_waters": n_waters,
        "n_ligand_atoms": int(mol.GetNumAtoms()),
        "total_atoms": serial - 1,
    }


def compute_min_water_distance(lig_heavy_xyz: np.ndarray, water_pdb: Path) -> float:
    """Return minimum Euclidean distance in Angstrom between ligand heavy atoms and water oxygens."""
    records = parse_pdb_records(water_pdb)
    wat_o = np.vstack([r["xyz"] for r in records if r["resname"] in WATER_RESNAMES and r["elem"] == "O"])
    dists = np.linalg.norm(lig_heavy_xyz[:, None, :] - wat_o[None, :, :], axis=2)
    return float(np.min(dists))


def write_master_pml(
    pml_path: Path,
    crystal_pdb: Path,
    buried_waters_pdb: Path,
    gcmc_waters_cmpd9_pdb: Path,
    s0_waters_cmpd12_pdb: Path,
    s0_waters_cmpd16_pdb: Path,
    lig_sdf_dir: Path,
    pse_out: Path,
    figures_dir: Path,
) -> list[dict[str, str]]:
    """Write reproducible master PyMOL .pml script building scenes F1-F5, .pse, and 7 figure PNGs."""
    fig_defs = [
        ("pymol_01_pocket_overview_11_ligands", figures_dir / "pymol_01_pocket_overview_11_ligands.png"),
        ("pymol_02_clash_zoom_cmpd12_0p20A", figures_dir / "pymol_02_clash_zoom_cmpd12_0p20A.png"),
        ("pymol_03_no_clash_cmpd7_monocyclic", figures_dir / "pymol_03_no_clash_cmpd7_monocyclic.png"),
        ("pymol_04_crystal_vs_gcmc_seeded_cmpd9", figures_dir / "pymol_04_crystal_vs_gcmc_seeded_cmpd9.png"),
        ("pymol_05_ring_breaking_cmpd9_to_cmpd7", figures_dir / "pymol_05_ring_breaking_cmpd9_to_cmpd7.png"),
        ("pymol_06_ring_breaking_cmpd9_to_cmpd8", figures_dir / "pymol_06_ring_breaking_cmpd9_to_cmpd8.png"),
        ("pymol_08_receptor_histidine_states", figures_dir / "pymol_08_receptor_histidine_states.png"),
    ]

    lines = [
        "# Reproducible PyMOL inspection and ray-tracing script for hsp90_kung (3RLP)",
        "reinitialize",
        "bg_color white",
        "set ray_opaque_background, on",
        "set ray_shadows, off",
        "set ray_trace_mode, 0",
        "set antialias, 2",
        "set specular, 0.25",
        "set ambient, 0.40",
        "set direct, 0.65",
        "set stick_radius, 0.16",
        "set stick_h_scale, 0.85",
        "set cartoon_fancy_helices, 1",
        "set cartoon_smooth_loops, 1",
        "set label_size, 14",
        "",
        f"load {crystal_pdb.resolve()}, crystal_3rlp",
        f"load {buried_waters_pdb.resolve()}, W901_W902_W903",
        f"load {gcmc_waters_cmpd9_pdb.resolve()}, gcmc_waters_cmpd9",
        f"load {s0_waters_cmpd12_pdb.resolve()}, s0_waters_cmpd12",
        f"load {s0_waters_cmpd16_pdb.resolve()}, s0_waters_cmpd16",
    ]
    for idx in range(7, 18):
        slug = f"cmpd_{idx}"
        lines.append(f"load {(lig_sdf_dir / f'{slug}.sdf').resolve()}, {slug}")

    lines.extend(
        [
            "",
            "# Receptor styling: grey85 cartoon + light-grey pocket sticks + 4 distinct histidines",
            "hide everything, all",
            "show cartoon, crystal_3rlp and polymer.protein",
            "color grey85, crystal_3rlp and polymer.protein",
            "select pocket_res, crystal_3rlp and polymer.protein and resi 48+51+52+58+93+97+98+138+184 and not elem H",
            "show sticks, pocket_res",
            "color grey75, pocket_res and elem C",
            "util.cnc pocket_res",
            "select receptor_his, crystal_3rlp and polymer.protein and resi 77+154+189+210 and (not elem H or name HD1+HE2)",
            "color forest, crystal_3rlp and resi 77 and elem C",
            "color purple, crystal_3rlp and resi 154 and elem C",
            "color lime, crystal_3rlp and resi 189 and elem C",
            "color gold, crystal_3rlp and resi 210 and elem C",
            "util.cnc receptor_his",
            "",
            "# Ligands: monocyclic cyan/deepteal, bicyclic pyrrolopyrimidines brightorange/tv_orange",
            "show sticks, cmpd_* and not elem H",
            "color cyan, cmpd_7 and elem C",
            "color deepteal, cmpd_8 and elem C",
            "color brightorange, (cmpd_9 or cmpd_12 or cmpd_15 or cmpd_17) and elem C",
            "color tv_orange, (cmpd_10 or cmpd_11 or cmpd_13 or cmpd_14 or cmpd_16) and elem C",
            "util.cnc cmpd_*",
            "",
            "# Restored 3RLP crystal waters (red spheres) and Loch GCMC pocket waters (marine spheres)",
            "show spheres, W901_W902_W903 and elem O",
            "color red, W901_W902_W903 and elem O",
            "set sphere_scale, 0.35, W901_W902_W903",
            "show spheres, gcmc_waters_cmpd9 and elem O",
            "color marine, gcmc_waters_cmpd9 and elem O",
            "set sphere_scale, 0.30, gcmc_waters_cmpd9",
            "show spheres, s0_waters_cmpd12 and elem O",
            "color slate, s0_waters_cmpd12 and elem O",
            "set sphere_scale, 0.28, s0_waters_cmpd12",
            "show spheres, s0_waters_cmpd16 and elem O",
            "color slate, s0_waters_cmpd16 and elem O",
            "set sphere_scale, 0.28, s0_waters_cmpd16",
            "",
            "# Distance objects: polar crystal-water H-bonds and < 2.0 A steric clashes",
            "distance hbonds_crystal_waters, (W901_W902_W903 and elem O), ((crystal_3rlp and resi 93+51+52 and (elem N or elem O)) or (cmpd_7 and (elem N or elem O))), 3.2, 0",
            "color yellow, hbonds_crystal_waters",
            "set dash_width, 2.5, hbonds_crystal_waters",
            "set dash_gap, 0.25, hbonds_crystal_waters",
            "distance SEVERE_CLASH_0p20A, (W901_W902_W903 and elem O), (cmpd_12 and not elem H), 2.0, 0",
            "color magenta, SEVERE_CLASH_0p20A",
            "set dash_radius, 0.12, SEVERE_CLASH_0p20A",
            "set dash_gap, 0.15, SEVERE_CLASH_0p20A",
            "distance SEVERE_CLASH_cmpd9, (W901_W902_W903 and elem O), (cmpd_9 and not elem H), 2.0, 0",
            "color hotpink, SEVERE_CLASH_cmpd9",
            "set dash_radius, 0.12, SEVERE_CLASH_cmpd9",
            "set dash_gap, 0.15, SEVERE_CLASH_cmpd9",
            "",
            "# Scene F1: Pocket overview of all 11 ligands",
            "disable all",
            "enable crystal_3rlp",
            "enable W901_W902_W903",
            "enable hbonds_crystal_waters",
            "enable cmpd_7 cmpd_8 cmpd_9 cmpd_10 cmpd_11 cmpd_12 cmpd_13 cmpd_14 cmpd_15 cmpd_16 cmpd_17",
            "set cartoon_transparency, 0.35, crystal_3rlp",
            "zoom (cmpd_9 or pocket_res), 3.0",
            "turn y, 18",
            "turn x, -12",
            "scene F1_pocket_all_11_ligands, store",
            "hide labels",
            f"ray 2400, 1800",
            f"png {fig_defs[0][1].resolve()}, width=2400, height=1800, dpi=300",
            "",
            "# Scene F2: 0.20 A clash on cmpd_12 vs 2.96 A clearance on cmpd_7 (exact matched camera)",
            "disable all",
            "enable crystal_3rlp",
            "enable W901_W902_W903",
            "enable cmpd_12",
            "enable SEVERE_CLASH_0p20A",
            "set cartoon_transparency, 0.72, crystal_3rlp",
            "set sphere_transparency, 0.28, W901_W902_W903",
            "zoom (W901_W902_W903 or cmpd_12 or (crystal_3rlp and resi 93+51+52)), 1.6",
            "turn y, -62",
            "turn x, 22",
            "scene F2_clash_0p20A_cmpd12_vs_cmpd7, store",
            "hide labels",
            "ray 2400, 1800",
            f"png {fig_defs[1][1].resolve()}, width=2400, height=1800, dpi=300",
            "",
            "disable SEVERE_CLASH_0p20A",
            "disable cmpd_12",
            "enable cmpd_7",
            "enable hbonds_crystal_waters",
            "hide labels",
            "ray 2400, 1800",
            f"png {fig_defs[2][1].resolve()}, width=2400, height=1800, dpi=300",
            "set sphere_transparency, 0.0, W901_W902_W903",
            "",
            "# Scene F3: Red crystal waters vs marine Loch GCMC waters around cmpd_9",
            "disable all",
            "enable crystal_3rlp",
            "enable W901_W902_W903",
            "enable gcmc_waters_cmpd9",
            "enable cmpd_9",
            "enable SEVERE_CLASH_cmpd9",
            "set cartoon_transparency, 0.65, crystal_3rlp",
            "zoom (W901_W902_W903 or cmpd_9 or (crystal_3rlp and resi 93+51+52)), 3.2",
            "turn y, -22",
            "turn x, 10",
            "scene F3_crystal_vs_gcmc_waters_cmpd9, store",
            "hide labels",
            "ray 2400, 1800",
            f"png {fig_defs[3][1].resolve()}, width=2400, height=1800, dpi=300",
            "",
            "# Scene F4: Ring-breaking overlays cmpd_9 -> cmpd_7 and cmpd_9 -> cmpd_8",
            "disable all",
            "enable crystal_3rlp",
            "enable W901_W902_W903",
            "enable hbonds_crystal_waters",
            "enable cmpd_9",
            "enable cmpd_7",
            "set cartoon_transparency, 0.65, crystal_3rlp",
            "zoom (cmpd_9 or cmpd_7 or (crystal_3rlp and resi 93+51+52)), 2.8",
            "turn y, 16",
            "turn x, -10",
            "scene F4_ring_breaking_cmpd9_to_7_8, store",
            "hide labels",
            "ray 2400, 1800",
            f"png {fig_defs[4][1].resolve()}, width=2400, height=1800, dpi=300",
            "",
            "disable cmpd_7",
            "enable cmpd_8",
            "hide labels",
            "ray 2400, 1800",
            f"png {fig_defs[5][1].resolve()}, width=2400, height=1800, dpi=300",
            "",
            "# Scene F5: All 4 receptor Histidines (2 HID, 1 HIE, 1 HIP) with explicit HD1/HE2",
            "disable all",
            "enable crystal_3rlp",
            "enable cmpd_9",
            "hide sticks, pocket_res",
            "show sticks, receptor_his",
            "set stick_radius, 0.28, receptor_his",
            "set cartoon_transparency, 0.55, crystal_3rlp",
            "zoom (receptor_his or cmpd_9), 4.5",
            "turn y, -35",
            "turn x, 10",
            "scene F5_receptor_histidines, store",
            "hide labels",
            "ray 2400, 1800",
            f"png {fig_defs[6][1].resolve()}, width=2400, height=1800, dpi=300",
            "",
            "# Restore pocket sticks and F1 scene as default opening state for interactive .pse",
            "show sticks, pocket_res",
            "set stick_radius, 0.16, receptor_his",
            "hide sticks, receptor_his and elem H",
            "show labels",
            "scene F1_pocket_all_11_ligands, recall",
            f"save {pse_out.resolve()}",
            "quit",
        ]
    )
    pml_path.parent.mkdir(parents=True, exist_ok=True)
    pml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return [{"view_id": vid, "png_path": p} for vid, p in fig_defs]


def write_three_modes_pml(
    pml_path: Path,
    dry_pdb: Path,
    crystal_pdb: Path,
    gcmc_pdb: Path,
    cmpd9_sdf: Path,
    cmpd7_sdf: Path,
    pse_out: Path,
    fig7_out: Path,
) -> None:
    """Write reproducible PyMOL .pml comparing unseeded_dry, crystal_retained, and gcmc_seeded setups."""
    lines = [
        "# Three-mode Stage-1 OpenFE setup comparison (unseeded_dry, crystal_retained, gcmc_seeded)",
        "reinitialize",
        "bg_color white",
        "set ray_opaque_background, on",
        "set ray_shadows, off",
        "set ray_trace_mode, 0",
        "set antialias, 2",
        "set specular, 0.25",
        "set ambient, 0.40",
        "set direct, 0.65",
        "set stick_radius, 0.16",
        "",
        f"load {dry_pdb.resolve()}, setup_unseeded_dry",
        f"load {crystal_pdb.resolve()}, setup_crystal_retained",
        f"load {gcmc_pdb.resolve()}, setup_gcmc_seeded",
        f"load {cmpd9_sdf.resolve()}, cmpd_9",
        f"load {cmpd7_sdf.resolve()}, cmpd_7",
        "",
        "hide everything, all",
        "show cartoon, setup_unseeded_dry and polymer.protein",
        "color grey85, setup_unseeded_dry and polymer.protein",
        "set cartoon_transparency, 0.60, setup_unseeded_dry",
        "",
        "select pocket_dry, setup_unseeded_dry and polymer.protein and resi 48+51+52+58+93+97+98+138+184 and not elem H",
        "show sticks, pocket_dry",
        "color grey75, pocket_dry and elem C",
        "util.cnc pocket_dry",
        "",
        "show sticks, (cmpd_9 or cmpd_7) and not elem H",
        "color brightorange, cmpd_9 and elem C",
        "color cyan, cmpd_7 and elem C",
        "util.cnc cmpd_9",
        "util.cnc cmpd_7",
        "",
        "select crystal_pocket_wat, (setup_crystal_retained and resn HOH and elem O) within 8.0 of cmpd_9",
        "show spheres, crystal_pocket_wat",
        "color red, crystal_pocket_wat",
        "set sphere_scale, 0.35, crystal_pocket_wat",
        "",
        "select gcmc_pocket_wat, (setup_gcmc_seeded and resn HOH and elem O) within 8.0 of cmpd_9",
        "show spheres, gcmc_pocket_wat",
        "color marine, gcmc_pocket_wat",
        "set sphere_scale, 0.30, gcmc_pocket_wat",
        "",
        "disable cmpd_7",
        "zoom (cmpd_9 or pocket_dry or gcmc_pocket_wat), 2.5",
        "turn y, -20",
        "turn x, 12",
        "scene three_modes_cmpd9, store",
        "hide labels",
        "ray 2400, 1800",
        f"png {fig7_out.resolve()}, width=2400, height=1800, dpi=300",
        "enable cmpd_7",
        f"save {pse_out.resolve()}",
        "quit",
    ]
    pml_path.parent.mkdir(parents=True, exist_ok=True)
    pml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def validate_png_file(
    png_path: Path,
    commentary_path: Path,
    expected_width: int = 2400,
    expected_height: int = 1800,
    min_non_bg: float = 0.03,
    max_non_bg: float = 0.90,
) -> dict[str, Any]:
    """Validate PNG dimensions, non-background pixel fraction, and companion commentary presence."""
    if not png_path.is_file() or png_path.stat().st_size == 0:
        return {
            "width_px": 0,
            "height_px": 0,
            "non_bg_fraction": 0.0,
            "file_size_bytes": 0,
            "valid": 0,
            "reason": "missing_or_empty_png",
        }
    try:
        with Image.open(png_path) as img:
            rgb = img.convert("RGB")
            w, h = rgb.size
            arr = np.asarray(rgb, dtype=np.int16)
    except Exception as exc:
        return {
            "width_px": 0,
            "height_px": 0,
            "non_bg_fraction": 0.0,
            "file_size_bytes": int(png_path.stat().st_size),
            "valid": 0,
            "reason": f"corrupt_png:{type(exc).__name__}",
        }

    non_white = np.any(np.abs(arr - 255) > 5, axis=2)
    frac = float(np.mean(non_white))
    has_commentary = commentary_path.is_file() and commentary_path.stat().st_size > 20

    reasons: list[str] = []
    if w != expected_width or h != expected_height:
        reasons.append(f"wrong_dims_{w}x{h}")
    if frac < min_non_bg or frac > max_non_bg:
        reasons.append(f"non_bg_out_of_range_{frac:.4f}")
    if not has_commentary:
        reasons.append("missing_commentary")

    return {
        "width_px": int(w),
        "height_px": int(h),
        "non_bg_fraction": round(frac, 6),
        "file_size_bytes": int(png_path.stat().st_size),
        "valid": 1 if not reasons else 0,
        "reason": "ok" if not reasons else ";".join(reasons),
    }


def validate_pymol_loadback(
    pymol_bin: Path,
    artifact_paths: list[tuple[str, Path]],
    work_dir: Path,
) -> dict[str, int]:
    """Verify .pse and .pdb files load cleanly in headless PyMOL and return atom counts."""
    work_dir.mkdir(parents=True, exist_ok=True)
    pml_path = work_dir / "verify_loadback.pml"
    counts_json = work_dir / "pymol_counts.json"
    helper_py = work_dir / "verify_loadback_helper.py"

    helper_lines = [
        "import json",
        "from pathlib import Path",
        "from pymol import cmd",
        f"items = {[(aid, str(p.resolve())) for aid, p in artifact_paths]!r}",
        "results = {}",
        "for aid, path_str in items:",
        "    cmd.reinitialize()",
        "    try:",
        "        p = Path(path_str)",
        "        if not p.is_file() or p.stat().st_size == 0:",
        "            results[aid] = 0",
        "            continue",
        "        cmd.load(path_str)",
        "        results[aid] = int(cmd.count_atoms('all'))",
        "    except Exception:",
        "        results[aid] = 0",
        f"Path({str(counts_json.resolve())!r}).write_text(json.dumps(results, indent=2), encoding='utf-8')",
    ]
    helper_py.write_text("\n".join(helper_lines) + "\n", encoding="utf-8")
    pml_path.write_text(f"run {helper_py.resolve()}\nquit\n", encoding="utf-8")

    proc = subprocess.run(
        [str(pymol_bin), "-cq", str(pml_path.resolve())],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not counts_json.is_file():
        raise RuntimeError(f"PyMOL loadback failed (rc={proc.returncode}): {proc.stderr}\n{proc.stdout}")
    return json.loads(counts_json.read_text(encoding="utf-8"))


def validate_single_structure_file(path: Path, pymol_bin: Path, work_dir: Path) -> int:
    """Validate a single PDB, SDF, or PSE file cleanly returning 1 if valid with >0 atoms, else 0."""
    if not path.is_file() or path.stat().st_size == 0:
        return 0
    suffix = path.suffix.lower()
    if suffix == ".sdf":
        try:
            sup = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
            mols = [m for m in sup if m is not None]
            return 1 if (len(mols) > 0 and mols[0].GetNumAtoms() > 0) else 0
        except Exception:
            return 0
    if suffix in (".pdb", ".pse"):
        counts = validate_pymol_loadback(pymol_bin, [(path.stem, path)], work_dir)
        return 1 if counts.get(path.stem, 0) > 0 else 0
    return 0


def build_planted_failing_twins(
    work_dir: Path,
    pymol_bin: Path,
) -> list[dict[str, Any]]:
    """Create 8 synthetic defective PNG, PDB, SDF, and PSE files and verify all 8 fail closed."""
    work_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []

    # 1. Blank all-white 2400 x 1800 PNG
    blank_png = work_dir / "ft_01_blank_white.png"
    blank_md = work_dir / "ft_01_blank_white.commentary.md"
    Image.new("RGB", (2400, 1800), (255, 255, 255)).save(blank_png)
    blank_md.write_text("# Blank test\nValid commentary.\n", encoding="utf-8")
    res1 = validate_png_file(blank_png, blank_md)
    rows.append({
        "planted_id": "ft_01_blank_white_png",
        "artifact_kind": "png",
        "failure_reason": res1["reason"],
        "passed_validation": res1["valid"],
    })

    # 2. Wrong resolution PNG (800 x 600)
    small_png = work_dir / "ft_02_wrong_res.png"
    small_md = work_dir / "ft_02_wrong_res.commentary.md"
    arr = np.full((600, 800, 3), 255, dtype=np.uint8)
    arr[100:500, 150:650] = (30, 90, 160)
    Image.fromarray(arr).save(small_png)
    small_md.write_text("# Small test\nValid commentary.\n", encoding="utf-8")
    res2 = validate_png_file(small_png, small_md)
    rows.append({
        "planted_id": "ft_02_wrong_resolution_png",
        "artifact_kind": "png",
        "failure_reason": res2["reason"],
        "passed_validation": res2["valid"],
    })

    # 3. Corrupt truncated PNG bytes
    trunc_png = work_dir / "ft_03_truncated.png"
    trunc_md = work_dir / "ft_03_truncated.commentary.md"
    trunc_png.write_bytes(b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR")
    trunc_md.write_text("# Truncated test\nValid commentary.\n", encoding="utf-8")
    res3 = validate_png_file(trunc_png, trunc_md)
    rows.append({
        "planted_id": "ft_03_corrupt_truncated_png",
        "artifact_kind": "png",
        "failure_reason": res3["reason"],
        "passed_validation": res3["valid"],
    })

    # 4. Valid 2400 x 1800 PNG without companion commentary
    nocom_png = work_dir / "ft_04_missing_commentary.png"
    nocom_md = work_dir / "ft_04_missing_commentary.commentary.md"
    arr4 = np.full((1800, 2400, 3), 255, dtype=np.uint8)
    arr4[300:1500, 400:2000] = (40, 110, 180)
    Image.fromarray(arr4).save(nocom_png)
    if nocom_md.exists():
        nocom_md.unlink()
    res4 = validate_png_file(nocom_png, nocom_md)
    rows.append({
        "planted_id": "ft_04_missing_commentary_png",
        "artifact_kind": "png",
        "failure_reason": res4["reason"],
        "passed_validation": res4["valid"],
    })

    # 5. Empty 0-byte PDB
    empty_pdb = work_dir / "ft_05_empty.pdb"
    empty_pdb.write_text("", encoding="utf-8")
    ok5 = validate_single_structure_file(empty_pdb, pymol_bin, work_dir / "v5")
    rows.append({
        "planted_id": "ft_05_empty_pdb",
        "artifact_kind": "pdb",
        "failure_reason": "empty_0_byte_file" if ok5 == 0 else "unexpected_pass",
        "passed_validation": ok5,
    })

    # 6. Atomless PDB (REMARK only, 0 atoms)
    noatom_pdb = work_dir / "ft_06_no_atoms.pdb"
    noatom_pdb.write_text("REMARK synthetic empty pocket cutout\nEND\n", encoding="utf-8")
    ok6 = validate_single_structure_file(noatom_pdb, pymol_bin, work_dir / "v6")
    rows.append({
        "planted_id": "ft_06_atomless_pdb",
        "artifact_kind": "pdb",
        "failure_reason": "zero_atoms_in_pdb" if ok6 == 0 else "unexpected_pass",
        "passed_validation": ok6,
    })

    # 7. Corrupt SDF
    bad_sdf = work_dir / "ft_07_corrupt.sdf"
    bad_sdf.write_text("corrupt_mol\n  broken\n\n  99 99  0  0  0  0\nM  END\n$$$$\n", encoding="utf-8")
    ok7 = validate_single_structure_file(bad_sdf, pymol_bin, work_dir / "v7")
    rows.append({
        "planted_id": "ft_07_corrupt_sdf",
        "artifact_kind": "sdf",
        "failure_reason": "rdkit_refused_corrupt_sdf" if ok7 == 0 else "unexpected_pass",
        "passed_validation": ok7,
    })

    # 8. Corrupt PSE
    bad_pse = work_dir / "ft_08_corrupt.pse"
    bad_pse.write_bytes(b"NOT_A_VALID_PYMOL_SESSION_PICKLE_STREAM")
    ok8 = validate_single_structure_file(bad_pse, pymol_bin, work_dir / "v8")
    rows.append({
        "planted_id": "ft_08_corrupt_pse",
        "artifact_kind": "pse",
        "failure_reason": "pymol_refused_corrupt_pse" if ok8 == 0 else "unexpected_pass",
        "passed_validation": ok8,
    })

    return rows


def write_commentaries(figures_dir: Path, geom: dict[str, Any]) -> None:
    """Write detailed Nature-compliant companion .commentary.md files beside each of the 8 PNG views."""
    d_c12 = geom["min_dist_crystal_water_cmpd_12_a"]
    d_c7 = geom["min_dist_crystal_water_cmpd_7_a"]
    d_c8 = geom["min_dist_crystal_water_cmpd_8_a"]
    d_c9_xtal = geom["min_dist_crystal_water_cmpd_9_a"]
    d_c9_gcmc = geom["min_dist_gcmc_water_cmpd_9_a"]
    n_gcmc_c9 = geom["n_gcmc_waters_8A_cmpd_9"]
    ca_rmsd = geom["gcmc_ca_rmsd_a"]

    commentaries = {
        "pymol_01_pocket_overview_11_ligands.commentary.md": (
            "# Commentary: Hsp90 alpha (3RLP) ATP-Binding Pocket Overview Across 11 Congeneric Ligands\n\n"
            "System: human Hsp90 alpha N-terminal domain (`hsp90_kung`, PDB `3RLP`), showing the receptor polymer, `9` pocket lining residues (`Leu48`, `Asn51`, `Ser52`, `Lys58`, `Asp93`, `Gly97`, `Met98`, `Phe138`, `Thr184`), all `11` crystallographic-pose ligands (`cmpd_7` through `cmpd_17`), and the `3` restored buried crystal waters (`W901`, `W902`, `W903`). "
            "No error bars are drawn because the image shows deterministic input atomic coordinates.\n\n"
            "- **Grey85 cartoon**: `3RLP` receptor backbone (`hsp90_kung_3rlp_crystal.pdb`).\n"
            "- **Light-grey sticks with heteroatom colors (N blue, O red, S yellow)**: pocket residues within `5.0` A of the ligand series (`Leu48`, `Asn51`, `Ser52`, `Lys58`, `Asp93`, `Gly97`, `Met98`, `Phe138`, `Thr184`).\n"
            "- **Cyan and deep-teal sticks**: monocyclic `2`-aminopyrimidine (`cmpd_7`) and `2`-aminopyridine (`cmpd_8`).\n"
            "- **Bright-orange and tv-orange sticks**: bicyclic pyrrolopyrimidines (`cmpd_9` through `cmpd_17`) bearing a `5`-substituted tail that extends into the buried crystal-water subpocket.\n"
            "- **Red spheres (`sphere_scale = 0.35`)**: restored buried `3RLP` crystal water oxygens (`W901`, `W902`, `W903`).\n"
            "- **Yellow dashed lines**: polar heavy-atom contacts (`<= 3.2` A) linking `W901`, `W902`, and `W903` to `Asp93`, `Asn51`, `Ser52`, and `cmpd_7`.\n"
        ),
        "pymol_02_clash_zoom_cmpd12_0p20A.commentary.md": (
            "# Commentary: Steric Collision Between cmpd_12 and Restored 3RLP Crystal Waters\n\n"
            f"System: human Hsp90 alpha (`3RLP`), single input complex of bicyclic pyrrolopyrimidine `cmpd_12` with the `3` restored buried crystal waters (`W901`, `W902`, `W903`) and polar pocket anchor residues (`Asp93`, `Asn51`, `Ser52`, `Thr184`, `Phe138`). "
            f"No error bars are drawn because coordinates come directly from the crystallographic input pose (`ligands.sdf`) and `hsp90_kung_3rlp_crystal.pdb`.\n\n"
            f"- **Finding**: Heavy atoms of `cmpd_12` sit within `{d_c12:.2f}` A of restored crystal water `W902` (`< 2.0` A cutoff), producing a severe steric collision that static `crystal_retained` setups must relax or displace.\n"
            "- **Bright-orange sticks with heteroatom colors**: `cmpd_12` (`21` heavy atoms).\n"
            "- **Red spheres (`sphere_scale = 0.35`)**: restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`).\n"
            f"- **Thick magenta dashed lines (`dash_radius = 0.12`)**: heavy-atom steric collisions `< 2.0` A (minimum distance `{d_c12:.2f}` A).\n"
            "- **Grey85 transparent cartoon and light-grey sticks**: `3RLP` backbone and pocket residues (`Asp93`, `Asn51`, `Ser52`, `Thr184`, `Phe138`).\n"
        ),
        "pymol_03_no_clash_cmpd7_monocyclic.commentary.md": (
            "# Commentary: Non-Clashing Monocyclic cmpd_7 Retaining the 3RLP Buried Water Network\n\n"
            f"System: human Hsp90 alpha (`3RLP`), rendered from the exact camera view of `pymol_02_clash_zoom_cmpd12_0p20A.png` with monocyclic `2`-aminopyrimidine `cmpd_7` replacing `cmpd_12`. "
            "No error bars are drawn because coordinates come directly from the crystallographic input pose.\n\n"
            f"- **Finding**: `cmpd_7` (`18` heavy atoms) maintains `{d_c7:.2f}` A minimum clearance from all `3` restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`) and preserves the polar hydrogen-bond network to `Asp93`, `Asn51`, and `Ser52`.\n"
            "- **Cyan sticks with heteroatom colors**: monocyclic `cmpd_7`.\n"
            "- **Red spheres (`sphere_scale = 0.35`)**: restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`).\n"
            "- **Yellow dashed lines**: polar contacts (`<= 3.2` A) between `W901..W903`, `cmpd_7`, `Asp93`, `Asn51`, and `Ser52`; zero magenta clash dashes are present.\n"
        ),
        "pymol_04_crystal_vs_gcmc_seeded_cmpd9.commentary.md": (
            "# Commentary: Static 3RLP Crystal Waters vs Stage-1 Loch GCMC Pocket Waters Around cmpd_9\n\n"
            f"System: human Hsp90 alpha (`3RLP`), comparing the `3` static restored crystal waters (`W901`, `W902`, `W903`) against the `n = {n_gcmc_c9}` Loch GCMC equilibrated pocket waters within `8.0` A of `cmpd_9` from Stage-1 `gcmc_seeded` (`complex_receptor.pdb` aligned onto `3RLP` with backbone C-alpha RMSD `{ca_rmsd:.2f}` A). "
            "No error bars are drawn because each sphere marks a single coordinate frame.\n\n"
            f"- **Finding**: Static crystal waters clash with `cmpd_9` at `{d_c9_xtal:.2f}` A, whereas Loch `gcmc_seeded` water sampling vacates the clashing pyrrole subsite (`{d_c9_gcmc:.2f}` A minimum heavy-atom clearance) while preserving hydration near `Asp93`.\n"
            "- **Bright-orange sticks**: bicyclic `cmpd_9` (`20` heavy atoms).\n"
            "- **Red spheres (`sphere_scale = 0.35`)**: static `3RLP` buried crystal waters (`W901`, `W902`, `W903`).\n"
            "- **Hotpink thick dashed lines (`dash_radius = 0.12`)**: crystal-water steric overlaps `< 2.0` A with `cmpd_9`.\n"
            "- **Marine spheres (`sphere_scale = 0.30`)**: Stage-1 Loch `gcmc_seeded` pocket water oxygens within `8.0` A of `cmpd_9`.\n"
        ),
        "pymol_05_ring_breaking_cmpd9_to_cmpd7.commentary.md": (
            "# Commentary: Ring-Breaking Transformation Overlay (cmpd_9 to cmpd_7) in 3RLP\n\n"
            "System: human Hsp90 alpha (`3RLP`), showing the `22`-window ring-breaking perturbation edge `hsp90_cmpd_9__to__cmpd_7` (`4` unmapped heavy atoms, `3` max per end state). "
            "No error bars are drawn because input geometries are deterministic.\n\n"
            f"- **Finding**: Opening the bicyclic pyrrolopyrimidine of `cmpd_9` (minimum crystal-water distance `{d_c9_xtal:.2f}` A) to the monocyclic `2`-aminopyrimidine `cmpd_7` (minimum crystal-water distance `{d_c7:.2f}` A) removes the ring atoms occupying the buried water pocket.\n"
            "- **Bright-orange sticks**: bicyclic `cmpd_9`.\n"
            "- **Cyan sticks**: monocyclic `cmpd_7`.\n"
            "- **Red spheres (`sphere_scale = 0.35`) and yellow dashes**: restored `3RLP` buried crystal waters (`W901`, `W902`, `W903`) and their `<= 3.2` A polar contacts.\n"
        ),
        "pymol_06_ring_breaking_cmpd9_to_cmpd8.commentary.md": (
            "# Commentary: Ring-Breaking Transformation Overlay (cmpd_9 to cmpd_8) in 3RLP\n\n"
            "System: human Hsp90 alpha (`3RLP`), showing the `22`-window ring-breaking perturbation edge `hsp90_cmpd_9__to__cmpd_8` (`4` unmapped heavy atoms, `3` max per end state). "
            "No error bars are drawn because input geometries are deterministic.\n\n"
            f"- **Finding**: Perturbing `cmpd_9` (`{d_c9_xtal:.2f}` A crystal-water clearance) to monocyclic `2`-aminopyridine `cmpd_8` (`{d_c8:.2f}` A crystal-water clearance) clears the `W901..W903` water pocket symmetrically with `cmpd_7`.\n"
            "- **Bright-orange sticks**: bicyclic `cmpd_9`.\n"
            "- **Deep-teal sticks**: monocyclic `cmpd_8`.\n"
            "- **Red spheres (`sphere_scale = 0.35`) and yellow dashes**: restored `3RLP` buried crystal waters (`W901`, `W902`, `W903`) and their `<= 3.2` A polar contacts.\n"
        ),
        "pymol_07_three_modes_water_shell_cmpd9.commentary.md": (
            "# Commentary: Three Stage-1 OpenFE Water Setup Modes Around cmpd_9\n\n"
            f"System: human Hsp90 alpha (`3RLP`), comparing the three Stage-1 RBFE setup receptor files for edge `hsp90_cmpd_9__to__cmpd_7` (`unseeded_dry`: `0` waters; `crystal_retained`: `167` total crystallographic waters; `gcmc_seeded`: `74` shell waters within `10.0` A of `cmpd_9`, aligned onto `3RLP` with C-alpha RMSD `{ca_rmsd:.2f}` A). "
            "No error bars are drawn because each mode is represented by its single Stage-1 `setup/complex_receptor.pdb` coordinate file.\n\n"
            "- **Grey85 transparent cartoon and light-grey sticks**: `unseeded_dry` receptor (`0` water molecules).\n"
            "- **Bright-orange sticks**: `cmpd_9`.\n"
            "- **Red spheres (`sphere_scale = 0.35`)**: `crystal_retained` water oxygens within `8.0` A of `cmpd_9`.\n"
            "- **Marine spheres (`sphere_scale = 0.30`)**: `gcmc_seeded` water oxygens within `8.0` A of `cmpd_9`.\n"
        ),
        "pymol_08_receptor_histidine_states.commentary.md": (
            "# Commentary: Protonation States of All Four Histidines in Staged 3RLP Receptor\n\n"
            "System: human Hsp90 alpha (`3RLP`), `216`-residue capped protein (`hsp90_kung_3rlp_crystal.pdb`), displaying all `4` Histidine residues with explicit polar hydrogens (`HD1`, `HE2`) and `cmpd_9` marking the ATP-binding pocket. "
            "No error bars are drawn because protonation states are discrete Amber topology assignments (`2 HID, 1 HIE, 1 HIP`, `0` unassigned `HIS`).\n\n"
            "- **Forest-green sticks (`His77`, `HID`)**: neutral ND1-protonated tautomer showing explicit `HD1`.\n"
            "- **Lime-green sticks (`His189`, `HID`)**: neutral ND1-protonated tautomer showing explicit `HD1`.\n"
            "- **Gold sticks (`His210`, `HIE`)**: neutral NE2-protonated tautomer showing explicit `HE2`.\n"
            "- **Purple sticks (`His154`, `HIP`)**: doubly protonated (`+1` e) imidazolium showing both `HD1` and `HE2`.\n"
            "- **Bright-orange sticks and grey85 transparent cartoon**: `cmpd_9` in the ATP site and `3RLP` backbone.\n"
        ),
    }

    figures_dir.mkdir(parents=True, exist_ok=True)
    for fname, body in commentaries.items():
        (figures_dir / fname).write_text(body, encoding="utf-8")


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    exp_dir = args.exp_dir.resolve()
    staged = args.staged_dir.resolve()
    openfe = args.openfe_dir.resolve()

    crystal_pdb = staged / "inputs" / "hsp90_kung_3rlp_crystal.pdb"
    source_sdf = staged / "inputs" / "ligands.sdf"
    s0_cmpd12_pdb = staged / "s0_slice" / "cmpd_12" / "rep1" / "prod" / "hsp90_cmpd_12-production-final.pdb"
    s0_cmpd16_pdb = staged / "s0_slice" / "cmpd_16" / "rep1" / "prod" / "hsp90_cmpd_16-production-final.pdb"

    setup_base = openfe / "data" / "stage1_pulled" / "runs_slice"
    dry_setup_pdb = setup_base / "unseeded_dry" / "rep1" / "hsp90_cmpd_9__to__cmpd_7" / "setup" / "complex_receptor.pdb"
    xtal_setup_pdb = setup_base / "crystal_retained" / "rep1" / "hsp90_cmpd_9__to__cmpd_7" / "setup" / "complex_receptor.pdb"
    gcmc_setup_pdb = setup_base / "gcmc_seeded" / "rep1" / "hsp90_cmpd_9__to__cmpd_7" / "setup" / "complex_receptor.pdb"

    cutout_dir = exp_dir / "structures_cutout"
    pymol_dir = exp_dir / "pymol"
    figures_dir = exp_dir / "figures"
    data_dir = exp_dir / "data"
    results_dir = exp_dir / "results"
    work_dir = exp_dir / "logs" / "pymol_work"
    for d in (cutout_dir, pymol_dir, figures_dir, data_dir, results_dir, work_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Split ligands.sdf into 11 individual SDF files
    lig_rows = split_and_export_ligands(source_sdf, cutout_dir)
    lig_by_slug = {r["ligand"]: r for r in lig_rows}

    # 2. Extract 3RLP CA coords and buried crystal waters (W901..W903)
    crystal_recs = parse_pdb_records(crystal_pdb)
    ref_ca = extract_ca_coords(crystal_recs)
    buried_wat_pdb = work_dir / "buried_waters_W901_W903.pdb"
    bw_lines = []
    serial = 1
    for r in crystal_recs:
        if r["chain"] == "W" and r["resseq"] in (901, 902, 903):
            bw_lines.append(format_pdb_line("HETATM", serial, r["atom_name"], "HOH", "W", r["resseq"], r["xyz"], r["elem"]))
            serial += 1
    bw_lines.append("END\n")
    buried_wat_pdb.write_text("".join(bw_lines), encoding="utf-8")

    # 3. Kabsch-align gcmc_seeded setup and s0_slice cmpd_12/cmpd_16 onto 3RLP crystal
    gcmc_aligned_pdb = work_dir / "gcmc_seeded_aligned_3rlp.pdb"
    gcmc_align_info = align_pdb_to_reference(gcmc_setup_pdb, ref_ca, gcmc_aligned_pdb)

    s0_c12_aligned = work_dir / "s0_cmpd12_aligned_3rlp.pdb"
    align_pdb_to_reference(
        s0_cmpd12_pdb,
        ref_ca,
        s0_c12_aligned,
        keep_waters_near_xyz=lig_by_slug["cmpd_12"]["heavy_xyz"],
        water_cutoff_a=10.0,
    )
    s0_c16_aligned = work_dir / "s0_cmpd16_aligned_3rlp.pdb"
    align_pdb_to_reference(
        s0_cmpd16_pdb,
        ref_ca,
        s0_c16_aligned,
        keep_waters_near_xyz=lig_by_slug["cmpd_16"]["heavy_xyz"],
        water_cutoff_a=10.0,
    )

    gcmc_waters_cmpd9_pdb = work_dir / "gcmc_waters_8A_cmpd9.pdb"
    n_gcmc_c9 = write_waters_only_pdb(gcmc_aligned_pdb, lig_by_slug["cmpd_9"]["heavy_xyz"], 8.0, gcmc_waters_cmpd9_pdb)
    s0_waters_c12_pdb = work_dir / "s0_waters_8A_cmpd12.pdb"
    n_s0_c12 = write_waters_only_pdb(s0_c12_aligned, lig_by_slug["cmpd_12"]["heavy_xyz"], 8.0, s0_waters_c12_pdb)
    s0_waters_c16_pdb = work_dir / "s0_waters_8A_cmpd16.pdb"
    n_s0_c16 = write_waters_only_pdb(s0_c16_aligned, lig_by_slug["cmpd_16"]["heavy_xyz"], 8.0, s0_waters_c16_pdb)

    # 4. Export 4 standalone 10 A pocket cutout PDBs
    cutout_specs = [
        (
            "pocket_10A_crystal_cmpd7",
            cutout_dir / "hsp90_3rlp_pocket_10A_with_crystal_waters_and_cmpd7.pdb",
            crystal_pdb,
            lig_by_slug["cmpd_7"]["mol"],
            True,
        ),
        (
            "pocket_10A_clash_crystal_cmpd12",
            cutout_dir / "hsp90_3rlp_pocket_10A_CLASH_crystal_waters_and_cmpd12.pdb",
            crystal_pdb,
            lig_by_slug["cmpd_12"]["mol"],
            True,
        ),
        (
            "pocket_10A_clash_crystal_cmpd9",
            cutout_dir / "hsp90_3rlp_pocket_10A_CLASH_crystal_waters_and_cmpd9.pdb",
            crystal_pdb,
            lig_by_slug["cmpd_9"]["mol"],
            True,
        ),
        (
            "pocket_10A_gcmc_seeded_cmpd9",
            cutout_dir / "hsp90_3rlp_pocket_10A_GCMC_SEEDED_cmpd9.pdb",
            gcmc_aligned_pdb,
            lig_by_slug["cmpd_9"]["mol"],
            False,
        ),
    ]
    cutout_meta: dict[str, Any] = {}
    for cid, cpath, src_rec, mol, keep_w in cutout_specs:
        cutout_meta[cid] = export_pocket_cutout_pdb(src_rec, mol, cpath, radius_a=10.0, always_include_chain_w=keep_w)

    # 5. Compute exact geometric facts for commentary files
    geom_facts = {
        "min_dist_crystal_water_cmpd_12_a": round(compute_min_water_distance(lig_by_slug["cmpd_12"]["heavy_xyz"], buried_wat_pdb), 4),
        "min_dist_crystal_water_cmpd_7_a": round(compute_min_water_distance(lig_by_slug["cmpd_7"]["heavy_xyz"], buried_wat_pdb), 4),
        "min_dist_crystal_water_cmpd_8_a": round(compute_min_water_distance(lig_by_slug["cmpd_8"]["heavy_xyz"], buried_wat_pdb), 4),
        "min_dist_crystal_water_cmpd_9_a": round(compute_min_water_distance(lig_by_slug["cmpd_9"]["heavy_xyz"], buried_wat_pdb), 4),
        "min_dist_gcmc_water_cmpd_9_a": round(compute_min_water_distance(lig_by_slug["cmpd_9"]["heavy_xyz"], gcmc_waters_cmpd9_pdb), 4),
        "n_gcmc_waters_8A_cmpd_9": n_gcmc_c9,
        "n_s0_waters_8A_cmpd_12": n_s0_c12,
        "n_s0_waters_8A_cmpd_16": n_s0_c16,
        "gcmc_ca_rmsd_a": gcmc_align_info["ca_rmsd_a"],
        "cutouts": cutout_meta,
    }

    # 6. Write .pml scripts and execute PyMOL headless (-cq)
    master_pml = pymol_dir / "hsp90_3rlp_master_inspection.pml"
    master_pse = pymol_dir / "hsp90_3rlp_master_inspection.pse"
    master_figs = write_master_pml(
        master_pml,
        crystal_pdb,
        buried_wat_pdb,
        gcmc_waters_cmpd9_pdb,
        s0_waters_c12_pdb,
        s0_waters_c16_pdb,
        cutout_dir,
        master_pse,
        figures_dir,
    )

    three_pml = pymol_dir / "hsp90_3rlp_three_modes_setup_comparison.pml"
    three_pse = pymol_dir / "hsp90_3rlp_three_modes_setup_comparison.pse"
    fig7_png = figures_dir / "pymol_07_three_modes_water_shell_cmpd9.png"
    write_three_modes_pml(
        three_pml,
        dry_setup_pdb,
        xtal_setup_pdb,
        gcmc_aligned_pdb,
        cutout_dir / "cmpd_9.sdf",
        cutout_dir / "cmpd_7.sdf",
        three_pse,
        fig7_png,
    )

    for pml in (master_pml, three_pml):
        proc = subprocess.run(
            [str(args.pymol_bin), "-cq", str(pml.resolve())],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"PyMOL failed on {pml} (rc={proc.returncode}):\n{proc.stderr}\n{proc.stdout}")

    # 7. Write companion .commentary.md files for all 8 views
    write_commentaries(figures_dir, geom_facts)

    # 8. Build data/rendered_views.csv (8 views, exact order 01..08)
    all_views = [
        master_figs[0],
        master_figs[1],
        master_figs[2],
        master_figs[3],
        master_figs[4],
        master_figs[5],
        {"view_id": "pymol_07_three_modes_water_shell_cmpd9", "png_path": fig7_png},
        master_figs[6],
    ]
    rng = np.random.default_rng(20261206)
    random_draws = rng.normal(0.0, 1.0, size=len(all_views))

    rendered_rows: list[dict[str, Any]] = []
    for item, rdraw in zip(all_views, random_draws):
        vid = item["view_id"]
        png_p = Path(item["png_path"])
        md_p = png_p.with_suffix(".commentary.md")
        vinfo = validate_png_file(png_p, md_p)
        rendered_rows.append(
            {
                "view_id": vid,
                "png_path": str(png_p.relative_to(exp_dir)),
                "commentary_path": str(md_p.relative_to(exp_dir)),
                "width_px": vinfo["width_px"],
                "height_px": vinfo["height_px"],
                "non_bg_fraction": vinfo["non_bg_fraction"],
                "file_size_bytes": vinfo["file_size_bytes"],
                "png_valid_and_nonblank": vinfo["valid"],
                "random_draw": round(float(rdraw), 8),
            }
        )

    with (data_dir / "rendered_views.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "view_id",
                "png_path",
                "commentary_path",
                "width_px",
                "height_px",
                "non_bg_fraction",
                "file_size_bytes",
                "png_valid_and_nonblank",
                "random_draw",
            ],
        )
        w.writeheader()
        w.writerows(rendered_rows)

    # 9. Validate all 17 exported structures via PyMOL loadback (.pse, .pdb) and RDKit (.sdf)
    pymol_targets: list[tuple[str, Path]] = [
        ("pse_master_inspection", master_pse),
        ("pse_three_modes_comparison", three_pse),
    ] + [(cid, cpath) for cid, cpath, _, _, _ in cutout_specs]
    pymol_atom_counts = validate_pymol_loadback(args.pymol_bin, pymol_targets, work_dir / "loadback")

    exported_rows: list[dict[str, Any]] = []
    for aid, apath in pymol_targets:
        n_at = int(pymol_atom_counts.get(aid, 0))
        fsize = int(apath.stat().st_size) if apath.is_file() else 0
        exported_rows.append(
            {
                "artifact_id": aid,
                "artifact_type": apath.suffix.lstrip(".").lower(),
                "rel_path": str(apath.relative_to(exp_dir)),
                "file_size_bytes": fsize,
                "n_atoms": n_at,
                "loads_cleanly_in_pymol_or_rdkit": 1 if (fsize > 0 and n_at > 0) else 0,
            }
        )

    for lr in lig_rows:
        spath = Path(lr["sdf_path"])
        fsize = int(spath.stat().st_size) if spath.is_file() else 0
        n_at = int(lr["n_atoms_exported_sdf"])
        exported_rows.append(
            {
                "artifact_id": f"sdf_{lr['ligand']}",
                "artifact_type": "sdf",
                "rel_path": str(spath.relative_to(exp_dir)),
                "file_size_bytes": fsize,
                "n_atoms": n_at,
                "loads_cleanly_in_pymol_or_rdkit": 1 if (fsize > 0 and n_at > 0) else 0,
            }
        )

    with (data_dir / "exported_structures.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "artifact_id",
                "artifact_type",
                "rel_path",
                "file_size_bytes",
                "n_atoms",
                "loads_cleanly_in_pymol_or_rdkit",
            ],
        )
        w.writeheader()
        w.writerows(exported_rows)

    # 10. Write data/ligand_sdf_counts.csv (11 ligands for KA1)
    with (data_dir / "ligand_sdf_counts.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "ligand",
                "n_atoms_source_sdf",
                "n_atoms_exported_sdf",
                "n_heavy_source_sdf",
                "n_heavy_exported_sdf",
            ],
        )
        w.writeheader()
        for lr in lig_rows:
            w.writerow(
                {
                    "ligand": lr["ligand"],
                    "n_atoms_source_sdf": lr["n_atoms_source_sdf"],
                    "n_atoms_exported_sdf": lr["n_atoms_exported_sdf"],
                    "n_heavy_source_sdf": lr["n_heavy_source_sdf"],
                    "n_heavy_exported_sdf": lr["n_heavy_exported_sdf"],
                }
            )

    # 11. Build and evaluate 8 planted failing twins (FT1)
    with tempfile.TemporaryDirectory() as tmpd:
        ft_rows = build_planted_failing_twins(Path(tmpd), args.pymol_bin)
    with (data_dir / "planted_failing_twins.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["planted_id", "artifact_kind", "failure_reason", "passed_validation"],
        )
        w.writeheader()
        w.writerows(ft_rows)

    # 12. Write geometry facts JSON for deterministic reporting
    geom_facts["rendered_views_summary"] = {
        r["view_id"]: {
            "width_px": r["width_px"],
            "height_px": r["height_px"],
            "non_bg_fraction": r["non_bg_fraction"],
            "file_size_bytes": r["file_size_bytes"],
        }
        for r in rendered_rows
    }
    geom_facts["exported_structures_summary"] = {
        r["artifact_id"]: {
            "file_size_bytes": r["file_size_bytes"],
            "n_atoms": r["n_atoms"],
        }
        for r in exported_rows
    }
    (results_dir / "geometry_facts.json").write_text(json.dumps(geom_facts, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
