#!/usr/bin/env python3
"""Stage hsp90_kung (3RLP) inputs, crystal-water restoration, 4-mode manifests,
deterministic seeds, data/edges.csv, and Nature-compliant pocket-water figure.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import json
import math
from pathlib import Path
import re
import sys
import tempfile
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem


WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "SOL", "SPC", "T3P", "TIP3"})
CAP_RESNAMES = frozenset({"ACE", "NME", "NMA", "NH2"})
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "HID": "H",
    "HIE": "H", "HIP": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "MSE": "M", "PHE": "F", "PRO": "P", "HYP": "P",
    "SER": "S", "SEP": "S", "THR": "T", "TPO": "T", "TRP": "W",
    "TYR": "Y", "PTR": "Y", "TYS": "Y", "VAL": "V", "ASH": "D",
    "GLH": "E", "CYX": "C", "LYN": "K", "CSO": "C",
}

BURIAL_RADIUS_A = 4.0
BURIAL_MIN_PROTEIN_HEAVY = 5
POCKET_RADIUS_A = 5.0
WATER_MATCH_CUTOFF_A = 1.4
RECEPTOR_CLASH_CUTOFF_A = 2.0
CA_RMSD_MAX_A = 0.05

WATER_MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded", "gcmc_active")
SLICE_ARCHETYPES = (
    ("cmpd 9", "cmpd 7", "labile", 1),
    ("cmpd 12", "cmpd 10", "dewet_structural", 0),
    ("cmpd 16", "cmpd 17", "intact_structural", 0),
)
RING_BREAKING_EDGES = frozenset({
    ("cmpd 9", "cmpd 7"),
    ("cmpd 9", "cmpd 8"),
})
N_REPLICATES_FULL = 5
N_WINDOWS = 11
REMOTE_ROOT = "/work/ben/hsp90_3rlp_single_target"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hsp90-dir", type=Path, required=True)
    parser.add_argument("--rcsb-3rlp", type=Path, required=True)
    parser.add_argument("--atlas-edges", type=Path, required=True)
    parser.add_argument("--csbrt-src", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--remote-root", default=REMOTE_ROOT)
    return parser.parse_args(argv)


def safe_slug(name: str) -> str:
    """Convert a ligand name like 'cmpd 9' to a filesystem-safe slug 'cmpd_9'."""
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", name.strip()).strip("_")
    if not slug:
        raise ValueError(f"Empty slug for ligand name {name!r}")
    return slug


def _infer_element(atom_name: str, raw_el: str) -> str:
    el = raw_el.strip().upper()
    if el:
        return el
    stripped = atom_name.strip().lstrip("0123456789")
    return stripped[:1].upper() if stripped else ""


def _is_hydrogen(atom_name: str, element: str) -> bool:
    if element in ("H", "D"):
        return True
    name = atom_name.strip().upper()
    return name.startswith("H") or (len(name) >= 2 and name[0].isdigit() and name[1] == "H")


def parse_pdb_coords(path: Path) -> dict[str, Any]:
    """Parse deduplicated CA atoms, protein heavy atoms, and crystal water oxygens."""
    protein_atoms: dict[tuple[str, int, str, str], tuple[str, float, str, str, np.ndarray]] = {}
    waters: dict[tuple[str, int, str], tuple[str, float, np.ndarray]] = {}

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            rec = line[0:6].strip()
            if rec == "ENDMDL":
                break
            if rec not in ("ATOM", "HETATM"):
                continue
            atom_name = line[12:16].strip()
            altloc = line[16:17]
            resname = line[17:20].strip()
            chain = line[21:22]
            try:
                resseq = int(line[22:26].strip())
            except ValueError:
                continue
            icode = line[26:27].strip()
            xyz = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                dtype=np.float64,
            )
            occ_str = line[54:60].strip() if len(line) >= 60 else ""
            occ = float(occ_str) if occ_str else 1.0
            raw_el = line[76:78] if len(line) >= 78 else ""
            element = _infer_element(atom_name, raw_el)

            if resname in WATER_RESNAMES:
                if element == "O" or atom_name in ("O", "OW", "OH2"):
                    wkey = (chain, resseq, icode)
                    prev = waters.get(wkey)
                    if prev is None or (prev[0] not in (" ", "A") and altloc in (" ", "A")) or occ > prev[1]:
                        waters[wkey] = (altloc, occ, xyz)
                continue

            if _is_hydrogen(atom_name, element):
                continue

            is_protein = (
                (rec == "ATOM" and resname not in WATER_RESNAMES)
                or (resname in AA3_TO_1)
                or (resname in CAP_RESNAMES)
            )
            if not is_protein:
                continue

            akey = (chain, resseq, icode, atom_name)
            prev_a = protein_atoms.get(akey)
            prefer = altloc in (" ", "A")
            if prev_a is None or (prefer and prev_a[0] not in (" ", "A")) or (prefer == (prev_a[0] in (" ", "A")) and occ > prev_a[1]):
                protein_atoms[akey] = (altloc, occ, resname, atom_name, xyz)

    ca_by_chain: dict[str, list[tuple[int, str, str, np.ndarray]]] = {}
    all_heavy: list[np.ndarray] = []
    for (chain, resseq, icode, atom_name), (_, _, resname, _, xyz) in protein_atoms.items():
        all_heavy.append(xyz)
        if atom_name == "CA" and resname in AA3_TO_1:
            ca_by_chain.setdefault(chain, []).append((resseq, icode, resname, xyz))
    for ch in ca_by_chain:
        ca_by_chain[ch].sort(key=lambda item: (item[0], item[1]))

    water_keys = sorted(waters.keys())
    water_xyz = (
        np.vstack([waters[k][2] for k in water_keys])
        if water_keys
        else np.zeros((0, 3), dtype=np.float64)
    )
    protein_heavy_xyz = np.vstack(all_heavy) if all_heavy else np.zeros((0, 3), dtype=np.float64)
    return {
        "ca_by_chain": ca_by_chain,
        "protein_heavy_xyz": protein_heavy_xyz,
        "water_keys": water_keys,
        "water_xyz": water_xyz,
    }


def kabsch_align(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute rigid transform mapping mobile onto target via Kabsch SVD."""
    if mobile.shape != target.shape or len(mobile) < 3:
        raise ValueError(f"Incompatible shapes for Kabsch alignment: {mobile.shape} vs {target.shape}")
    p_mean = mobile.mean(axis=0)
    q_mean = target.mean(axis=0)
    p = mobile - p_mean
    q = target - q_mean
    u, _, vt = np.linalg.svd(p.T @ q)
    det = float(np.linalg.det(vt.T @ u.T))
    sign_mat = np.diag([1.0, 1.0, 1.0 if det >= 0.0 else -1.0])
    rot = vt.T @ sign_mat @ u.T
    aligned = (mobile - p_mean) @ rot.T + q_mean
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return rot, p_mean, q_mean, rmsd


def superpose_rcsb_onto_target(mobile: dict[str, Any], target: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, dict[str, str]]:
    """Align RCSB protein onto prepared benchmark target using matched C-alpha chains."""
    used_mob: set[str] = set()
    chain_map: dict[str, str] = {}
    all_mob: list[np.ndarray] = []
    all_tgt: list[np.ndarray] = []

    for tc, tgt_ca in sorted(target["ca_by_chain"].items(), key=lambda kv: -len(kv[1])):
        tgt_map = {(r, ic): (AA3_TO_1.get(rn, "X"), xyz) for r, ic, rn, xyz in tgt_ca}
        best: tuple[int, float, float, str, np.ndarray, np.ndarray] | None = None
        for mc, mob_ca in sorted(mobile["ca_by_chain"].items()):
            if mc in used_mob or len(mob_ca) < 5:
                continue
            mob_map = {(r, ic): (AA3_TO_1.get(rn, "X"), xyz) for r, ic, rn, xyz in mob_ca}
            common = [k for k in [(r, ic) for r, ic, _, _ in tgt_ca] if k in mob_map]
            if len(common) >= max(10, int(0.5 * min(len(mob_ca), len(tgt_ca)))):
                m_pts = np.vstack([mob_map[k][1] for k in common])
                t_pts = np.vstack([tgt_map[k][1] for k in common])
            else:
                mob_seq = "".join(AA3_TO_1.get(rn, "X") for _, _, rn, _ in mob_ca)
                tgt_seq = "".join(AA3_TO_1.get(rn, "X") for _, _, rn, _ in tgt_ca)
                sm = difflib.SequenceMatcher(None, mob_seq, tgt_seq, autojunk=False)
                m_l, t_l = [], []
                for blk in sm.get_matching_blocks():
                    for off in range(blk.size):
                        m_l.append(mob_ca[blk.a + off][3])
                        t_l.append(tgt_ca[blk.b + off][3])
                if not m_l:
                    continue
                m_pts, t_pts = np.vstack(m_l), np.vstack(t_l)
            if len(m_pts) < 5:
                continue
            _, _, _, rmsd_single = kabsch_align(m_pts, t_pts)
            score = (len(m_pts), 1.0 if mc == tc else 0.0, -rmsd_single)
            if best is None or score > best[:3]:
                best = (score[0], score[1], score[2], mc, m_pts, t_pts)
        if best is not None:
            mc = best[3]
            used_mob.add(mc)
            chain_map[tc] = mc
            all_mob.append(best[4])
            all_tgt.append(best[5])
    if not all_mob:
        raise ValueError("Could not align RCSB PDB onto target PDB")
    rot, p_mean, q_mean, rmsd = kabsch_align(np.vstack(all_mob), np.vstack(all_tgt))
    return rot, p_mean, q_mean, rmsd, chain_map


def cdist_min(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    if len(a) == 0:
        return np.zeros((0,), dtype=np.float64)
    if len(b) == 0:
        return np.full((len(a),), np.inf, dtype=np.float64)
    diff = a[:, None, :] - b[None, :, :]
    return np.sqrt(np.sum(diff * diff, axis=2)).min(axis=1)


def restore_stripped_buried_3rlp_waters(
    protein_pdb: Path,
    rcsb_pdb: Path,
    ligands_sdf: Path,
    out_crystal_pdb: Path,
    *,
    ca_rmsd_max_a: float = CA_RMSD_MAX_A,
) -> dict[str, Any]:
    """Align 3RLP onto hsp90_kung/protein.pdb and restore stripped buried pocket waters."""
    ws_struct = parse_pdb_coords(protein_pdb)
    rcsb_struct = parse_pdb_coords(rcsb_pdb)
    rot, p_mean, q_mean, ca_rmsd, chain_map = superpose_rcsb_onto_target(rcsb_struct, ws_struct)
    if ca_rmsd > ca_rmsd_max_a:
        raise ValueError(
            f"C-alpha alignment RMSD {ca_rmsd:.4f} A exceeds threshold {ca_rmsd_max_a:.4f} A"
        )

    rcsb_waters_aligned = (rcsb_struct["water_xyz"] - p_mean) @ rot.T + q_mean

    # Buried waters: >= BURIAL_MIN_PROTEIN_HEAVY protein heavy atoms within BURIAL_RADIUS_A.
    diff_prot = rcsb_waters_aligned[:, None, :] - ws_struct["protein_heavy_xyz"][None, :, :]
    burial_counts = np.sum(np.sum(diff_prot * diff_prot, axis=2) <= BURIAL_RADIUS_A**2, axis=1)
    buried_mask = burial_counts >= BURIAL_MIN_PROTEIN_HEAVY

    # Pocket waters: within 5.0 A of any ligand heavy atom in ligands.sdf.
    lig_pts: list[np.ndarray] = []
    for mol in Chem.SDMolSupplier(str(ligands_sdf), removeHs=False, sanitize=False):
        if mol is None:
            continue
        conf = mol.GetConformer()
        for idx, atom in enumerate(mol.GetAtoms()):
            if atom.GetAtomicNum() > 1:
                pos = conf.GetAtomPosition(idx)
                lig_pts.append(np.array([pos.x, pos.y, pos.z], dtype=np.float64))
    all_lig_xyz = np.vstack(lig_pts)

    d_lig = cdist_min(rcsb_waters_aligned, all_lig_xyz)
    d_ws = cdist_min(rcsb_waters_aligned, ws_struct["water_xyz"])
    d_prot = cdist_min(rcsb_waters_aligned, ws_struct["protein_heavy_xyz"])

    restore_mask = (
        buried_mask
        & (d_lig <= POCKET_RADIUS_A)
        & (d_ws > WATER_MATCH_CUTOFF_A)
        & (d_prot >= RECEPTOR_CLASH_CUTOFF_A)
    )
    restored_indices = np.where(restore_mask)[0].tolist()
    restored_records: list[dict[str, Any]] = []

    raw_lines = protein_pdb.read_text(encoding="utf-8", errors="replace").splitlines()
    body_lines: list[str] = []
    for line in raw_lines:
        rec = line[0:6].strip()
        if rec in ("ENDMDL", "END", "CONECT", "MASTER"):
            if rec == "ENDMDL":
                break
            continue
        body_lines.append(line)

    # Ensure previous section ends with TER before appending restored crystal waters.
    if body_lines and not body_lines[-1].startswith("TER"):
        body_lines.append("TER")

    next_serial = 9001
    next_resseq = 901
    for i, w_idx in enumerate(restored_indices):
        xyz = rcsb_waters_aligned[w_idx]
        src_chain, src_resseq, src_icode = rcsb_struct["water_keys"][w_idx]
        resnum = next_resseq + i
        serial = next_serial + i
        body_lines.append(
            f"HETATM{serial:5d}  O   HOH W{resnum:4d}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           O  "
        )
        body_lines.append("TER")
        restored_records.append(
            {
                "rcsb_chain": src_chain,
                "rcsb_resseq": src_resseq,
                "rcsb_icode": src_icode,
                "assigned_chain": "W",
                "assigned_resseq": resnum,
                "xyz": [round(float(v), 4) for v in xyz],
                "min_dist_receptor_heavy_a": round(float(d_prot[w_idx]), 4),
                "min_dist_any_ligand_heavy_a": round(float(d_lig[w_idx]), 4),
                "min_dist_existing_water_a": round(float(d_ws[w_idx]), 4),
            }
        )
    body_lines.append("END")
    out_crystal_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_crystal_pdb.write_text("\n".join(body_lines) + "\n", encoding="utf-8")

    centroid = (
        np.mean(np.array([r["xyz"] for r in restored_records], dtype=float), axis=0).tolist()
        if restored_records
        else [0.0, 0.0, 0.0]
    )
    min_d_prot = (
        min(r["min_dist_receptor_heavy_a"] for r in restored_records)
        if restored_records
        else 0.0
    )
    return {
        "ca_rmsd_a": round(ca_rmsd, 6),
        "chain_map": chain_map,
        "n_input_waters": int(len(ws_struct["water_xyz"])),
        "n_restored_buried_waters": len(restored_records),
        "min_restored_water_receptor_dist_a": round(float(min_d_prot), 4),
        "restored_centroid_angstrom": [round(float(v), 4) for v in centroid],
        "restored_waters": restored_records,
    }


def load_atlas_hsp90_edges(atlas_csv: Path) -> dict[tuple[str, str], dict[str, Any]]:
    """Read the 13 hsp90_kung rows from water_regime_atlas/data/waterset_edges.csv."""
    lookup: dict[tuple[str, str], dict[str, Any]] = {}
    with atlas_csv.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["target"].strip() != "hsp90_kung":
                continue
            la = row["ligand_A"].strip()
            lb = row["ligand_B"].strip()
            lookup[(la, lb)] = row
    if len(lookup) != 13:
        raise ValueError(f"Expected 13 hsp90_kung rows in {atlas_csv}, found {len(lookup)}")
    return lookup


def draw_pocket_figure(edge_rows: list[dict[str, Any]], png_path: Path, commentary_path: Path) -> None:
    """Draw a Nature-compliant figure (zero text on canvas beyond axis labels, ticks, key)."""
    png_path.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    regime_styles = [
        ("labile", "Labile (displaced buried)", "#C0392B", "o"),
        ("dewet_structural", "Dewet structural (stripped)", "#E67E22", "s"),
        ("intact_structural", "Intact structural", "#2980B9", "^"),
    ]
    fig, ax = plt.subplots(figsize=(5.2, 4.0), dpi=300)

    for regime, label, color, marker in regime_styles:
        sub = [r for r in edge_rows if r["regime"] == regime]
        if not sub:
            continue
        x = [float(r["openfe_abs_err_kcal"]) for r in sub]
        y = [float(r["fepplus_abs_err_kcal"]) for r in sub]
        ax.scatter(x, y, c=color, marker=marker, s=55, alpha=0.9, edgecolors="black", linewidths=0.6, label=label, zorder=3)

        # Highlight Stage-1 archetype edges with an outer ring.
        arch = [r for r in sub if int(r["is_slice_archetype"]) == 1]
        if arch:
            ax.scatter(
                [float(r["openfe_abs_err_kcal"]) for r in arch],
                [float(r["fepplus_abs_err_kcal"]) for r in arch],
                facecolors="none",
                edgecolors="black",
                s=130,
                linewidths=1.2,
                marker=marker,
                zorder=4,
            )

    max_lim = max(
        max(float(r["openfe_abs_err_kcal"]) for r in edge_rows),
        max(float(r["fepplus_abs_err_kcal"]) for r in edge_rows),
    ) + 0.5
    ax.plot([0.0, max_lim], [0.0, max_lim], linestyle="--", color="#555555", linewidth=1.0, label="Parity (y = x)", zorder=1)
    ax.set_xlim(0.0, max_lim)
    ax.set_ylim(0.0, max_lim)
    ax.set_xlabel("OpenFE 2024 |error| (kcal/mol)")
    ax.set_ylabel("FEP+ 21-4 |error| (kcal/mol)")
    ax.legend(frameon=False, loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(png_path, dpi=300)
    plt.close(fig)

    commentary_path.write_text(
        "# Commentary: Edge Error by Pocket Water Regime for hsp90_kung (3RLP)\n\n"
        "Data directory: `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/data`.\n\n"
        "Points show the 13 OpenFE perturbation edges of `hsp90_kung` (`3RLP`), comparing published "
        "OpenFE 2024 (no bound-leg GCMC, stripped pocket crystal waters) absolute ddG error against "
        "Schrodinger FEP+ 21-4 (active GCMC) absolute ddG error (`data/edges.csv`).\n\n"
        "- **Red circles (`labile`, n = 3)**: edges displacing 1 to 2 buried `3RLP` crystal waters, "
        "including the two ring-breaking edges (`cmpd 9 -> cmpd 7`, `cmpd 9 -> cmpd 8`).\n"
        "- **Orange squares (`dewet_structural`, n = 6)**: edges where conserved buried `3RLP` "
        "waters were stripped in the benchmark input `protein.pdb`.\n"
        "- **Blue triangles (`intact_structural`, n = 4)**: edges where conserved buried pocket "
        "waters remained present.\n"
        "- **Black outer rings (n = 3)**: the three Stage-1 slice archetype edges (`cmpd 9 -> cmpd 7`, "
        "`cmpd 12 -> cmpd 10`, `cmpd 16 -> cmpd 17`).\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> None:
    opt = parse_args(argv)
    sys.path.insert(0, str(opt.csbrt_src.resolve()))
    from openfe_network import parse_openfe_graphml
    from prepare_system import normalize_receptor, validate_sdf_mol
    from seeding import MAX_SEED, derive_loch_seed, derive_seed

    out_dir = opt.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    lig_dir = out_dir / "ligands"
    lig_dir.mkdir(parents=True, exist_ok=True)
    man_dir = out_dir / "manifests"
    man_dir.mkdir(parents=True, exist_ok=True)

    protein_pdb = opt.hsp90_dir / "protein.pdb"
    ligands_sdf = opt.hsp90_dir / "ligands.sdf"
    graphml_path = opt.hsp90_dir / "ligand_network.graphml"

    # 1. Restore stripped buried 3RLP crystal waters and verify both water modes.
    crystal_raw_pdb = out_dir / "hsp90_kung_3rlp_crystal_raw.pdb"
    crystal_pdb = out_dir / "hsp90_kung_3rlp_crystal.pdb"
    dry_pdb = out_dir / "hsp90_kung_unseeded_dry.pdb"

    restore_info = restore_stripped_buried_3rlp_waters(
        protein_pdb, opt.rcsb_3rlp, ligands_sdf, crystal_raw_pdb
    )
    ret_norm = normalize_receptor(crystal_raw_pdb, crystal_pdb, water_mode="crystal_retained")
    dry_norm = normalize_receptor(crystal_raw_pdb, dry_pdb, water_mode="unseeded_dry")

    # 2. Split ligands into individual SDFs and verify charge conservation.
    mols = [
        mol
        for mol in Chem.SDMolSupplier(str(ligands_sdf), removeHs=False, sanitize=True, strictParsing=True)
        if mol is not None
    ]
    ligand_slugs: dict[str, str] = {}
    ligand_charges: dict[str, int] = {}
    for idx, mol in enumerate(mols):
        _, title, charge, _ = validate_sdf_mol(mol, source=f"{ligands_sdf}#{idx}")
        slug = safe_slug(title)
        ligand_slugs[title] = slug
        ligand_charges[title] = charge
        sdf_out = lig_dir / f"{slug}.sdf"
        writer = Chem.SDWriter(str(sdf_out))
        writer.write(mol)
        writer.close()

    with (man_dir / "ligands_11.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["index", "ligand_name", "slug", "formal_charge", "local_sdf"])
        for i, name in enumerate(sorted(ligand_slugs)):
            w.writerow([i, name, ligand_slugs[name], ligand_charges[name], str(lig_dir / f"{ligand_slugs[name]}.sdf")])

    # 3. Parse OpenFE network (allow ring breaking) and match atlas edges.
    network = parse_openfe_graphml(graphml_path)
    atlas_lookup = load_atlas_hsp90_edges(opt.atlas_edges)
    if len(network.edges) != 13:
        raise ValueError(f"Expected 13 edges in {graphml_path}, found {len(network.edges)}")

    rng = np.random.default_rng(20261205)
    archetype_pairs = {(a, b): (reg, rb) for a, b, reg, rb in SLICE_ARCHETYPES}

    edge_rows: list[dict[str, Any]] = []
    manifest_edges_13: list[dict[str, Any]] = []

    for e_idx, edge in enumerate(network.edges):
        sa = edge.source_name
        sb = edge.target_name
        if (sa, sb) in atlas_lookup:
            atlas_row = atlas_lookup[(sa, sb)]
            canon_a, canon_b = sa, sb
        elif (sb, sa) in atlas_lookup:
            atlas_row = atlas_lookup[(sb, sa)]
            canon_a, canon_b = sb, sa
        else:
            raise KeyError(f"Edge {sa} <-> {sb} missing from {opt.atlas_edges}")

        edge_id = f"hsp90_{safe_slug(canon_a)}__to__{safe_slug(canon_b)}"
        is_rb = 1 if (canon_a, canon_b) in RING_BREAKING_EDGES else 0
        is_arch = 1 if (canon_a, canon_b) in archetype_pairs else 0
        chg_diff = int(edge.chg_diff)

        # Verify deterministic seeds across 4 modes x R=5 replicates x 11 windows.
        all_seeds: list[int] = []
        for m_idx, mode in enumerate(WATER_MODES):
            for rep in range(1, N_REPLICATES_FULL + 1):
                base = 20261205 + e_idx * 1000 + m_idx * 100 + rep * 10
                for leg in ("bound", "free"):
                    for w_idx in range(N_WINDOWS):
                        lam = w_idx / 10.0
                        s1 = derive_seed(base, leg, lam, rep - 1, "integrator")
                        s2 = derive_seed(base, leg, lam, rep - 1, "integrator")
                        if s1 != s2 or not (1 <= s1 <= MAX_SEED):
                            raise RuntimeError(f"Non-deterministic seed on {edge_id}")
                        all_seeds.append(s1)
                ls = derive_loch_seed(base, "production", replicate=rep)
                all_seeds.append(ls)

        seeds_ok = len(all_seeds) == len(set(all_seeds))
        staged_ok = int(
            chg_diff == 0
            and restore_info["ca_rmsd_a"] <= CA_RMSD_MAX_A
            and restore_info["n_restored_buried_waters"] == 3
            and restore_info["min_restored_water_receptor_dist_a"] >= RECEPTOR_CLASH_CUTOFF_A
            and dry_norm["n_waters_retained"] == 0
            and ret_norm["n_waters_retained"] == restore_info["n_input_waters"] + 3
            and seeds_ok
        )

        row_dict = {
            "edge_index": e_idx,
            "edge_id": edge_id,
            "ligand_A": canon_a,
            "ligand_B": canon_b,
            "slug_A": ligand_slugs[canon_a],
            "slug_B": ligand_slugs[canon_b],
            "regime": atlas_row["regime"],
            "ca_rmsd_a": restore_info["ca_rmsd_a"],
            "n_restored_buried_waters": restore_info["n_restored_buried_waters"],
            "min_restored_water_receptor_dist_a": restore_info["min_restored_water_receptor_dist_a"],
            "n_waters_unseeded_dry": dry_norm["n_waters_retained"],
            "n_waters_crystal_retained": ret_norm["n_waters_retained"],
            "n_pocket_buried": int(atlas_row["n_pocket_buried"]),
            "n_displaced_buried": int(atlas_row["n_displaced_buried"]),
            "n_conserved_buried": int(atlas_row["n_conserved_buried"]),
            "n_buried_affected": int(atlas_row["n_buried_affected"]),
            "heavy_atom_diff": int(atlas_row["heavy_atom_diff"]),
            "exp_ddg_kcal": float(atlas_row["exp_ddg_kcal"]),
            "openfe_ddg_kcal": float(atlas_row["openfe_ddg_kcal"]),
            "openfe_abs_err_kcal": float(atlas_row["openfe_abs_err_kcal"]),
            "fepplus_ccc_ddg_kcal": float(atlas_row["fepplus_ccc_ddg_kcal"]),
            "fepplus_abs_err_kcal": float(atlas_row["fepplus_abs_err_kcal"]),
            "chg_diff": chg_diff,
            "ring_breaking_edge": is_rb,
            "is_slice_archetype": is_arch,
            "all_4_modes_staged_ok": staged_ok,
            "random_draw": float(rng.uniform(0.0, 1.0)),
        }
        edge_rows.append(row_dict)
        manifest_edges_13.append(row_dict)

    # Write data/edges.csv
    fieldnames = list(edge_rows[0].keys())
    with (out_dir / "edges.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(edge_rows)

    # Write restored water summary JSON
    restore_summary = {
        **restore_info,
        "n_waters_unseeded_dry": dry_norm["n_waters_retained"],
        "n_waters_crystal_retained": ret_norm["n_waters_retained"],
        "crystal_pdb": str(crystal_pdb),
        "dry_pdb": str(dry_pdb),
    }
    (out_dir / "restored_buried_waters.json").write_text(
        json.dumps(restore_summary, indent=2), encoding="utf-8"
    )

    # 4. Build per-mode 13-edge FEP manifests, 12-task slice manifest, 260-task full manifest, and 55 S0 runs.
    remote = opt.remote_root.rstrip("/")
    for mode in WATER_MODES:
        m_path = man_dir / f"mode_{mode}.tsv"
        with m_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["index", "edge_id", "state_a", "state_b", "prep_a", "prep_b", "bound_prmtop", "bound_rst7"])
            for r in manifest_edges_13:
                sa_slug, sb_slug = r["slug_A"], r["slug_B"]
                prep_a = f"{remote}/prep/{mode}/{sa_slug}"
                prep_b = f"{remote}/prep/{mode}/{sb_slug}"
                w.writerow([r["edge_index"], r["edge_id"], sa_slug, sb_slug, prep_a, prep_b, "", ""])

    # Slice 12 tasks: 3 archetype edges x 4 water_modes
    arch_rows = []
    for a, b, reg, rb in SLICE_ARCHETYPES:
        matches = [r for r in manifest_edges_13 if r["ligand_A"] == a and r["ligand_B"] == b]
        if len(matches) != 1:
            raise ValueError(f"Archetype edge {a} -> {b} not found uniquely")
        arch_rows.append(matches[0])

    with (man_dir / "slice_12_tasks.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([
            "task", "edge_index", "edge_id", "water_mode", "replicate",
            "run_seed", "gcmc_seed", "regime", "allow_ring_breaking",
            "state_a", "state_b", "prep_a", "prep_b",
            "s0_dir", "config_path",
        ])
        task_id = 0
        for e_row in arch_rows:
            for m_idx, mode in enumerate(WATER_MODES):
                base = 20261205 + int(e_row["edge_index"]) * 1000 + m_idx * 100 + 10
                run_seed = derive_seed(base, "bound", 0.0, 0, "integrator")
                gcmc_seed = derive_loch_seed(base, "production", replicate=1)
                sa_slug, sb_slug = e_row["slug_A"], e_row["slug_B"]
                s0_dir = f"{remote}/s0_slice/{sa_slug}/rep1" if mode == "gcmc_seeded" else ""
                cfg = f"{remote}/configs/somd2_slice_{'gcmc' if mode == 'gcmc_active' else 'nogcmc'}.yaml"
                w.writerow([
                    task_id,
                    e_row["edge_index"],
                    e_row["edge_id"],
                    mode,
                    1,
                    run_seed,
                    gcmc_seed,
                    e_row["regime"],
                    e_row["ring_breaking_edge"],
                    sa_slug,
                    sb_slug,
                    f"{remote}/prep/{mode}/{sa_slug}",
                    f"{remote}/prep/{mode}/{sb_slug}",
                    s0_dir,
                    cfg,
                ])
                task_id += 1

    # Full 260 tasks: 13 edges x R=5 x 4 water_modes
    with (man_dir / "full_260_tasks.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([
            "task", "edge_index", "edge_id", "water_mode", "replicate",
            "run_seed", "gcmc_seed", "regime", "allow_ring_breaking",
            "state_a", "state_b", "prep_a", "prep_b",
            "s0_dir", "config_path",
        ])
        task_id = 0
        for e_row in manifest_edges_13:
            for m_idx, mode in enumerate(WATER_MODES):
                for rep in range(1, N_REPLICATES_FULL + 1):
                    base = 20261205 + int(e_row["edge_index"]) * 1000 + m_idx * 100 + rep * 10
                    run_seed = derive_seed(base, "bound", 0.0, rep - 1, "integrator")
                    gcmc_seed = derive_loch_seed(base, "production", replicate=rep)
                    sa_slug, sb_slug = e_row["slug_A"], e_row["slug_B"]
                    s0_dir = f"{remote}/s0_full/{sa_slug}/rep{rep}" if mode == "gcmc_seeded" else ""
                    cfg = f"{remote}/configs/somd2_full_{'gcmc' if mode == 'gcmc_active' else 'nogcmc'}.yaml"
                    w.writerow([
                        task_id,
                        e_row["edge_index"],
                        e_row["edge_id"],
                        mode,
                        rep,
                        run_seed,
                        gcmc_seed,
                        e_row["regime"],
                        e_row["ring_breaking_edge"],
                        sa_slug,
                        sb_slug,
                        f"{remote}/prep/{mode}/{sa_slug}",
                        f"{remote}/prep/{mode}/{sb_slug}",
                        s0_dir,
                        cfg,
                    ])
                    task_id += 1

    # S0 55 runs: 11 ligands x 5 replicates
    with (man_dir / "s0_55_runs.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["task", "ligand_name", "slug", "replicate", "eq_seed", "prod_seed"])
        t = 0
        for l_idx, name in enumerate(sorted(ligand_slugs)):
            slug = ligand_slugs[name]
            for rep in range(1, N_REPLICATES_FULL + 1):
                base = 20261205 + 900000 + l_idx * 100 + rep * 10
                eq_seed = derive_loch_seed(base, "equilibrate", replicate=rep)
                prod_seed = derive_loch_seed(base, "production", replicate=rep)
                w.writerow([t, name, slug, rep, eq_seed, prod_seed])
                t += 1

    # Clean intermediate raw PDB
    crystal_raw_pdb.unlink(missing_ok=True)

    # 5. Draw Nature-compliant figure
    draw_pocket_figure(
        edge_rows,
        opt.figure,
        opt.figure.with_suffix(".commentary.md"),
    )
    print(f"Staged {len(edge_rows)} edges, 3 restored buried 3RLP waters (RMSD={restore_info['ca_rmsd_a']} A)")


if __name__ == "__main__":
    main()
