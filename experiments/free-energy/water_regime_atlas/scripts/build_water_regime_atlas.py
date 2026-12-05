#!/usr/bin/env python3
"""Build water_regime_atlas tables, geometric water classifications, and scatter figure.

Implements the pre-registered crystallographic structural-versus-labile buried
water classification across all 8 Ross et al. water_set targets (89 OpenFE edges)
and EV-A71 2A (52 edges, 32 holo XChem structures), plus OpenFE 2024 (no-GCMC)
versus Schrodinger FEP+ 21-4 (active-GCMC) accuracy comparisons by water regime.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem


WATERSET_TARGET_PDB = {
    "brd4": "5I88",
    "chk1": "2E9V",
    "hsp90_kung": "3RLP",
    "hsp90_woodhead": "2XJJ",
    "scyt_dehyd": "3STD",
    "taf12": "5I1Q",
    "thrombin": "2ZFF",
    "urokinase": "1GJ7",
}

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
CLASH_CUTOFF_A = 2.0
CLEARANCE_CUTOFF_A = 2.4
WATER_MATCH_CUTOFF_A = 1.4
CA_RMSD_THRESHOLD_A = 1.0
PERMUTATION_SEED = 20261204


@dataclass
class PDBStructure:
    """Parsed PDB protein heavy atoms, C-alpha records, and crystal water oxygens."""

    ca_by_chain: dict[str, list[tuple[int, str, str, np.ndarray]]]
    protein_heavy_by_chain: dict[str, np.ndarray]
    protein_heavy_xyz: np.ndarray
    water_xyz: np.ndarray
    water_meta: list[tuple[str, int, str]]


def _infer_element(atom_name: str, raw_element: str) -> str:
    """Return uppercase element symbol from PDB columns 77-78 or atom name."""
    el = raw_element.strip().upper()
    if el:
        return el
    stripped = atom_name.strip().lstrip("0123456789")
    return stripped[:1].upper() if stripped else ""


def _is_hydrogen(atom_name: str, element: str) -> bool:
    """Return True if an atom record represents hydrogen or deuterium."""
    if element in ("H", "D"):
        return True
    name = atom_name.strip().upper()
    return name.startswith("H") or (len(name) >= 2 and name[0].isdigit() and name[1] == "H")


def parse_pdb(path: Path) -> PDBStructure:
    """Parse a PDB file into deduplicated CA atoms, protein heavy atoms, and water O."""
    protein_atoms: dict[tuple[str, int, str, str], tuple[str, float, str, str, np.ndarray]] = {}
    waters: dict[tuple[str, int, str], tuple[str, float, np.ndarray]] = {}

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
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
            try:
                xyz = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                    dtype=np.float64,
                )
            except ValueError:
                continue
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
            if prev_a is None:
                protein_atoms[akey] = (altloc, occ, resname, atom_name, xyz)
            else:
                prev_prefer = prev_a[0] in (" ", "A")
                if (prefer and not prev_prefer) or (prefer == prev_prefer and occ > prev_a[1]):
                    protein_atoms[akey] = (altloc, occ, resname, atom_name, xyz)

    ca_by_chain: dict[str, list[tuple[int, str, str, np.ndarray]]] = {}
    heavy_by_chain_list: dict[str, list[np.ndarray]] = {}
    all_heavy: list[np.ndarray] = []

    for (chain, resseq, icode, atom_name), (_, _, resname, _, xyz) in protein_atoms.items():
        heavy_by_chain_list.setdefault(chain, []).append(xyz)
        all_heavy.append(xyz)
        if atom_name == "CA" and resname in AA3_TO_1:
            ca_by_chain.setdefault(chain, []).append((resseq, icode, resname, xyz))

    for ch in ca_by_chain:
        ca_by_chain[ch].sort(key=lambda item: (item[0], item[1]))

    protein_heavy_by_chain = {
        ch: np.vstack(coords) for ch, coords in heavy_by_chain_list.items() if coords
    }
    protein_heavy_xyz = np.vstack(all_heavy) if all_heavy else np.zeros((0, 3), dtype=np.float64)

    water_meta = sorted(waters.keys())
    water_xyz = (
        np.vstack([waters[k][2] for k in water_meta])
        if water_meta
        else np.zeros((0, 3), dtype=np.float64)
    )
    return PDBStructure(
        ca_by_chain=ca_by_chain,
        protein_heavy_by_chain=protein_heavy_by_chain,
        protein_heavy_xyz=protein_heavy_xyz,
        water_xyz=water_xyz,
        water_meta=water_meta,
    )


def kabsch_align(
    mobile_coords: np.ndarray, target_coords: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute rigid transform mapping mobile_coords onto target_coords via Kabsch SVD."""
    if mobile_coords.shape != target_coords.shape or len(mobile_coords) < 3:
        raise ValueError(
            f"Kabsch alignment requires matching >=3x3 arrays, got {mobile_coords.shape} vs {target_coords.shape}"
        )
    p_mean = mobile_coords.mean(axis=0)
    q_mean = target_coords.mean(axis=0)
    p = mobile_coords - p_mean
    q = target_coords - q_mean
    h = p.T @ q
    u, _, vt = np.linalg.svd(h)
    d = float(np.linalg.det(vt.T @ u.T))
    sign_mat = np.diag([1.0, 1.0, 1.0 if d >= 0.0 else -1.0])
    rot = vt.T @ sign_mat @ u.T
    aligned = (mobile_coords - p_mean) @ rot.T + q_mean
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target_coords) ** 2, axis=1))))
    return rot, p_mean, q_mean, rmsd


def apply_transform(
    coords: np.ndarray, rot: np.ndarray, p_mean: np.ndarray, q_mean: np.ndarray
) -> np.ndarray:
    """Apply Kabsch rotation and translation to an (N, 3) coordinate array."""
    if len(coords) == 0:
        return coords.copy()
    return (coords - p_mean) @ rot.T + q_mean


def _match_chain_ca(
    mob_ca: list[tuple[int, str, str, np.ndarray]],
    tgt_ca: list[tuple[int, str, str, np.ndarray]],
) -> tuple[np.ndarray, np.ndarray]:
    """Match C-alpha atoms between two chains by (resseq, icode) then sequence alignment."""
    mob_map = {(r, ic): (AA3_TO_1.get(rn, "X"), xyz) for r, ic, rn, xyz in mob_ca}
    tgt_map = {(r, ic): (AA3_TO_1.get(rn, "X"), xyz) for r, ic, rn, xyz in tgt_ca}
    common_keys = [k for k in [(r, ic) for r, ic, _, _ in tgt_ca] if k in mob_map]
    if len(common_keys) >= max(10, int(0.5 * min(len(mob_ca), len(tgt_ca)))):
        same_aa = sum(1 for k in common_keys if mob_map[k][0] == tgt_map[k][0])
        if same_aa >= 0.8 * len(common_keys):
            m_pts = np.vstack([mob_map[k][1] for k in common_keys])
            t_pts = np.vstack([tgt_map[k][1] for k in common_keys])
            return m_pts, t_pts

    mob_seq = "".join(AA3_TO_1.get(rn, "X") for _, _, rn, _ in mob_ca)
    tgt_seq = "".join(AA3_TO_1.get(rn, "X") for _, _, rn, _ in tgt_ca)
    sm = difflib.SequenceMatcher(None, mob_seq, tgt_seq, autojunk=False)
    m_list: list[np.ndarray] = []
    t_list: list[np.ndarray] = []
    for block in sm.get_matching_blocks():
        for offset in range(block.size):
            m_list.append(mob_ca[block.a + offset][3])
            t_list.append(tgt_ca[block.b + offset][3])
    if not m_list:
        return np.zeros((0, 3), dtype=np.float64), np.zeros((0, 3), dtype=np.float64)
    return np.vstack(m_list), np.vstack(t_list)


def superpose_structures(
    mobile: PDBStructure,
    target: PDBStructure,
    restrict_target_chains: Sequence[str] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, dict[str, str]]:
    """Find best 1-to-1 chain pairing and Kabsch-align mobile onto target C-alphas."""
    target_chains = [
        ch for ch in (restrict_target_chains or sorted(target.ca_by_chain.keys()))
        if ch in target.ca_by_chain and len(target.ca_by_chain[ch]) >= 5
    ]
    used_mob: set[str] = set()
    chain_map: dict[str, str] = {}
    all_mob: list[np.ndarray] = []
    all_tgt: list[np.ndarray] = []

    for tc in sorted(target_chains, key=lambda c: -len(target.ca_by_chain[c])):
        tgt_ca = target.ca_by_chain[tc]
        best_choice: tuple[int, float, float, str, np.ndarray, np.ndarray] | None = None
        for mc, mob_ca in sorted(mobile.ca_by_chain.items()):
            if mc in used_mob or len(mob_ca) < 5:
                continue
            m_pts, t_pts = _match_chain_ca(mob_ca, tgt_ca)
            if len(m_pts) < 5:
                continue
            _, _, _, single_rmsd = kabsch_align(m_pts, t_pts)
            score = (len(m_pts), 1.0 if mc == tc else 0.0, -single_rmsd)
            if best_choice is None or score > best_choice[:3]:
                best_choice = (score[0], score[1], score[2], mc, m_pts, t_pts)
        if best_choice is not None:
            mc = best_choice[3]
            used_mob.add(mc)
            chain_map[tc] = mc
            all_mob.append(best_choice[4])
            all_tgt.append(best_choice[5])

    if not all_mob:
        raise ValueError("Could not match any C-alpha chains between mobile and target PDBs")

    mob_pts = np.vstack(all_mob)
    tgt_pts = np.vstack(all_tgt)
    rot, p_mean, q_mean, rmsd = kabsch_align(mob_pts, tgt_pts)
    return rot, p_mean, q_mean, rmsd, chain_map


def read_sdf_heavy_atoms(sdf_path: Path) -> dict[str, np.ndarray]:
    """Read heavy-atom (Z > 1) coordinates keyed by molecule title from an SDF."""
    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
    out: dict[str, np.ndarray] = {}
    for mol in suppl:
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip()
        conf = mol.GetConformer()
        pts = []
        for idx, atom in enumerate(mol.GetAtoms()):
            if atom.GetAtomicNum() > 1:
                pos = conf.GetAtomPosition(idx)
                pts.append([pos.x, pos.y, pos.z])
        out[name] = np.array(pts, dtype=np.float64) if pts else np.zeros((0, 3), dtype=np.float64)
    return out


def cdist_min(points_a: np.ndarray, points_b: np.ndarray) -> np.ndarray:
    """Return min Euclidean distance from each row of points_a to points_b."""
    if len(points_a) == 0:
        return np.zeros((0,), dtype=np.float64)
    if len(points_b) == 0:
        return np.full((len(points_a),), np.inf, dtype=np.float64)
    diff = points_a[:, None, :] - points_b[None, :, :]
    dists = np.sqrt(np.sum(diff * diff, axis=2))
    return dists.min(axis=1)


def buried_water_mask(
    water_xyz: np.ndarray,
    protein_heavy_xyz: np.ndarray,
    radius_a: float = BURIAL_RADIUS_A,
    min_heavy: int = BURIAL_MIN_PROTEIN_HEAVY,
) -> np.ndarray:
    """Return boolean mask: True when >= min_heavy protein heavy atoms lie within radius_a."""
    if len(water_xyz) == 0 or len(protein_heavy_xyz) == 0:
        return np.zeros((len(water_xyz),), dtype=bool)
    diff = water_xyz[:, None, :] - protein_heavy_xyz[None, :, :]
    d2 = np.sum(diff * diff, axis=2)
    counts = np.sum(d2 <= (radius_a * radius_a), axis=1)
    return counts >= min_heavy


def greedy_match_waters(
    waters_a: np.ndarray, waters_b: np.ndarray, cutoff_a: float = WATER_MATCH_CUTOFF_A
) -> tuple[list[tuple[int, int, float]], list[int], list[int]]:
    """Greedy 1-to-1 closest-pair matching of waters within cutoff_a."""
    if len(waters_a) == 0 or len(waters_b) == 0:
        return [], list(range(len(waters_a))), list(range(len(waters_b)))
    diff = waters_a[:, None, :] - waters_b[None, :, :]
    dists = np.sqrt(np.sum(diff * diff, axis=2))
    candidates: list[tuple[float, int, int]] = []
    for i in range(len(waters_a)):
        for j in range(len(waters_b)):
            if dists[i, j] <= cutoff_a:
                candidates.append((float(dists[i, j]), i, j))
    candidates.sort(key=lambda item: item[0])
    used_a: set[int] = set()
    used_b: set[int] = set()
    matched: list[tuple[int, int, float]] = []
    for d, i, j in candidates:
        if i not in used_a and j not in used_b:
            used_a.add(i)
            used_b.add(j)
            matched.append((i, j, d))
    unmatched_a = [i for i in range(len(waters_a)) if i not in used_a]
    unmatched_b = [j for j in range(len(waters_b)) if j not in used_b]
    return matched, unmatched_a, unmatched_b


def classify_edge_against_reference_waters(
    buried_waters_xyz: np.ndarray,
    lig_a_xyz: np.ndarray,
    lig_b_xyz: np.ndarray,
    input_waters_xyz: np.ndarray | None = None,
) -> dict[str, int | str]:
    """Apply Decision 3 rule using a single reference water set (e.g., RCSB or x7339a)."""
    if len(buried_waters_xyz) == 0:
        return {
            "n_pocket_buried": 0,
            "n_displaced_buried": 0,
            "n_conserved_buried": 0,
            "n_displaced_buried_stripped_in_input": 0,
            "n_conserved_buried_stripped_in_input": 0,
            "regime": "bulk_exposed",
            "regime_coarse": "bulk_exposed",
        }

    d_a = cdist_min(buried_waters_xyz, lig_a_xyz)
    d_b = cdist_min(buried_waters_xyz, lig_b_xyz)
    in_pocket = np.minimum(d_a, d_b) <= POCKET_RADIUS_A

    if input_waters_xyz is not None and len(input_waters_xyz) > 0:
        d_inp = cdist_min(buried_waters_xyz, input_waters_xyz)
        stripped = d_inp > WATER_MATCH_CUTOFF_A
    else:
        stripped = np.ones((len(buried_waters_xyz),), dtype=bool)

    disp_mask = in_pocket & (
        ((d_a >= CLEARANCE_CUTOFF_A) & (d_b < CLASH_CUTOFF_A))
        | ((d_b >= CLEARANCE_CUTOFF_A) & (d_a < CLASH_CUTOFF_A))
    )
    cons_mask = in_pocket & (d_a >= CLEARANCE_CUTOFF_A) & (d_b >= CLEARANCE_CUTOFF_A)

    n_pocket_buried = int(np.sum(in_pocket))
    n_disp = int(np.sum(disp_mask))
    n_cons = int(np.sum(cons_mask))
    n_disp_strip = int(np.sum(disp_mask & stripped))
    n_cons_strip = int(np.sum(cons_mask & stripped))

    if n_disp >= 1:
        regime = "labile"
        coarse = "labile"
    elif n_cons >= 1:
        coarse = "structural"
        regime = "dewet_structural" if n_cons_strip >= 1 else "intact_structural"
    else:
        regime = "bulk_exposed"
        coarse = "bulk_exposed"

    return {
        "n_pocket_buried": n_pocket_buried,
        "n_displaced_buried": n_disp,
        "n_conserved_buried": n_cons,
        "n_displaced_buried_stripped_in_input": n_disp_strip,
        "n_conserved_buried_stripped_in_input": n_cons_strip,
        "regime": regime,
        "regime_coarse": coarse,
    }


def classify_edge_xchem_pair(
    buried_waters_a: np.ndarray,
    buried_waters_b: np.ndarray,
    lig_a_xyz: np.ndarray,
    lig_b_xyz: np.ndarray,
) -> dict[str, int | str]:
    """Compare state A and state B holo XChem buried waters directly via 1.4 A matching."""
    da_wa = cdist_min(buried_waters_a, lig_a_xyz)
    db_wa = cdist_min(buried_waters_a, lig_b_xyz)
    pocket_a = buried_waters_a[np.minimum(da_wa, db_wa) <= POCKET_RADIUS_A]

    da_wb = cdist_min(buried_waters_b, lig_a_xyz)
    db_wb = cdist_min(buried_waters_b, lig_b_xyz)
    pocket_b = buried_waters_b[np.minimum(da_wb, db_wb) <= POCKET_RADIUS_A]

    matched, unmatched_a, unmatched_b = greedy_match_waters(pocket_a, pocket_b, WATER_MATCH_CUTOFF_A)

    n_conserved = 0
    for ia, ib, _ in matched:
        w_mid = 0.5 * (pocket_a[ia] + pocket_b[ib])
        d_a = float(cdist_min(w_mid[None, :], lig_a_xyz)[0])
        d_b = float(cdist_min(w_mid[None, :], lig_b_xyz)[0])
        if d_a >= CLEARANCE_CUTOFF_A and d_b >= CLEARANCE_CUTOFF_A:
            n_conserved += 1

    n_displaced = 0
    for ia in unmatched_a:
        w = pocket_a[ia : ia + 1]
        d_a = float(cdist_min(w, lig_a_xyz)[0])
        d_b = float(cdist_min(w, lig_b_xyz)[0])
        if d_a >= CLEARANCE_CUTOFF_A and d_b < CLASH_CUTOFF_A:
            n_displaced += 1

    for ib in unmatched_b:
        w = pocket_b[ib : ib + 1]
        d_a = float(cdist_min(w, lig_a_xyz)[0])
        d_b = float(cdist_min(w, lig_b_xyz)[0])
        if d_b >= CLEARANCE_CUTOFF_A and d_a < CLASH_CUTOFF_A:
            n_displaced += 1

    n_unmatched_buried = len(unmatched_a) + len(unmatched_b)
    if n_displaced >= 1:
        regime = "labile"
    elif n_conserved >= 1:
        regime = "structural"
    else:
        regime = "bulk_exposed"

    return {
        "xchem_n_matched_buried": len(matched),
        "xchem_n_unmatched_buried": n_unmatched_buried,
        "xchem_n_displaced_buried": n_displaced,
        "xchem_n_conserved_buried": n_conserved,
        "xchem_regime": regime,
    }


def compute_hydration_z(
    lig_a: str,
    lig_b: str,
    mean_profiles: pd.DataFrame,
    sd_profiles: pd.DataFrame,
    n_rep: int = 6,
) -> float:
    """Compute max_ng |mean_A - mean_B| / (sqrt(sd_A^2 + sd_B^2) / sqrt(n_rep))."""
    ng_cols = [c for c in mean_profiles.columns if c.startswith("NG")]
    ma = mean_profiles.loc[lig_a, ng_cols].to_numpy(dtype=np.float64)
    mb = mean_profiles.loc[lig_b, ng_cols].to_numpy(dtype=np.float64)
    sa = sd_profiles.loc[lig_a, ng_cols].to_numpy(dtype=np.float64)
    sb = sd_profiles.loc[lig_b, ng_cols].to_numpy(dtype=np.float64)
    denom = np.sqrt(sa * sa + sb * sb) / math.sqrt(n_rep)
    with np.errstate(divide="ignore", invalid="ignore"):
        zs = np.where(denom > 0.0, np.abs(ma - mb) / denom, 0.0)
    return float(np.max(zs))


def _resolve_complex_ref_path(openbind_structures: Path, rel_entry: str) -> Path:
    """Resolve the primary (*a) complex_ref.pdb path under OpenBind_EV-A71_2A/structures."""
    first = rel_entry.split(";")[0].strip()
    marker = "structures/"
    if marker in first:
        rel_sub = first.split(marker, 1)[1]
    else:
        rel_sub = first
    cand = openbind_structures / rel_sub
    if cand.exists():
        return cand
    raise FileNotFoundError(f"Missing OpenBind structure {cand}")


def build_waterset_tables(rcsb_dir: Path, ib24_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Classify all 8 Ross et al. water_set targets and 89 OpenFE edges."""
    prep_root = ib24_dir / "input_structures" / "prepared_structures" / "water_set"
    openfe_edges_df = pd.read_csv(ib24_dir / "analysis" / "processed_results" / "combined_pymbar3_edge_data.csv")
    openfe_edges_df = openfe_edges_df[openfe_edges_df["system group"] == "water_set"].copy()

    openfe_dg_df = pd.read_csv(ib24_dir / "analysis" / "processed_results" / "combined_pymbar3_calculated_dg_data.csv")
    openfe_dg_df = openfe_dg_df[openfe_dg_df["system group"] == "water_set"].copy()

    fepplus_dg_df = pd.read_csv(ib24_dir / "analysis" / "schrodinger_21_4_results" / "combined_schrodinger_dg.csv")
    fepplus_dg_df = fepplus_dg_df[fepplus_dg_df["system group"] == "water_set"].copy()

    fepplus_ddg_df = pd.read_csv(ib24_dir / "analysis" / "schrodinger_21_4_results" / "combined_schrodinger_ddg.csv")
    fepplus_ddg_df = fepplus_ddg_df[fepplus_ddg_df["system group"] == "water_set"].copy()

    direct_lookup: dict[tuple[str, str, str], tuple[float, float]] = {}
    for _, r in fepplus_ddg_df.iterrows():
        tgt = str(r["system name"]).strip()
        l1 = str(r["Lig 1"]).strip()
        l2 = str(r["Lig 2"]).strip()
        b_ddg = float(r["Bennett ddG (kcal/mol)"])
        c_ddg = float(r["CCC ddG (kcal/mol)"])
        direct_lookup[(tgt, l1, l2)] = (b_ddg, c_ddg)
        direct_lookup[(tgt, l2, l1)] = (-b_ddg, -c_ddg)

    fep_dg_lookup = {
        (str(r["system name"]).strip(), str(r["Ligand name"]).strip()): (
            float(r["Pred. dG (kcal/mol)"]),
            float(r["Exp. dG (kcal/mol)"]),
        )
        for _, r in fepplus_dg_df.iterrows()
    }
    ofe_dg_lookup = {
        (str(r["system name"]).strip(), str(r["ligand name"]).strip()): (
            float(r["DG (kcal/mol)"]),
            float(r["Exp DG (kcal/mol)"]),
        )
        for _, r in openfe_dg_df.iterrows()
    }

    target_rows: list[dict] = []
    edge_rows: list[dict] = []

    for target in sorted(WATERSET_TARGET_PDB.keys()):
        pdb_id = WATERSET_TARGET_PDB[target]
        ws_pdb_path = prep_root / target / "protein.pdb"
        rcsb_pdb_path = rcsb_dir / f"{pdb_id}.pdb"
        lig_sdf_path = prep_root / target / "ligands.sdf"

        ws_struct = parse_pdb(ws_pdb_path)
        rcsb_struct = parse_pdb(rcsb_pdb_path)
        rot, p_mean, q_mean, ca_rmsd, chain_map = superpose_structures(rcsb_struct, ws_struct)

        rcsb_waters_aligned = apply_transform(rcsb_struct.water_xyz, rot, p_mean, q_mean)
        buried_mask = buried_water_mask(rcsb_waters_aligned, ws_struct.protein_heavy_xyz)
        rcsb_buried_xyz = rcsb_waters_aligned[buried_mask]

        lig_heavy = read_sdf_heavy_atoms(lig_sdf_path)
        all_lig_xyz = np.vstack(list(lig_heavy.values()))

        # Self-edge known-answer check across every ligand in target.
        max_self_disp = 0
        for lname, lxyz in lig_heavy.items():
            res_self = classify_edge_against_reference_waters(
                rcsb_buried_xyz, lxyz, lxyz, ws_struct.water_xyz
            )
            max_self_disp = max(max_self_disp, int(res_self["n_displaced_buried"]))

        # Target-level pocket water stripping counts (within 5 A of any ligand in target).
        if len(rcsb_waters_aligned) > 0:
            d_all_lig = cdist_min(rcsb_waters_aligned, all_lig_xyz)
            pocket_all_mask = d_all_lig <= POCKET_RADIUS_A
            if len(ws_struct.water_xyz) > 0:
                stripped_all = cdist_min(rcsb_waters_aligned, ws_struct.water_xyz) > WATER_MATCH_CUTOFF_A
            else:
                stripped_all = np.ones((len(rcsb_waters_aligned),), dtype=bool)
            n_pocket_stripped = int(np.sum(pocket_all_mask & stripped_all))
            n_buried_pocket_stripped = int(np.sum(pocket_all_mask & buried_mask & stripped_all))
        else:
            n_pocket_stripped = 0
            n_buried_pocket_stripped = 0

        # Per-ligand dG RMSE / MAE across matched ligands of this target.
        tgt_ofe_dgs = openfe_dg_df[openfe_dg_df["system name"] == target]
        ofe_errs = []
        fep_errs = []
        for _, lr in tgt_ofe_dgs.iterrows():
            lname = str(lr["ligand name"]).strip()
            ofe_pred, ofe_exp = ofe_dg_lookup[(target, lname)]
            fep_pred, fep_exp = fep_dg_lookup[(target, lname)]
            ofe_errs.append(ofe_pred - ofe_exp)
            fep_errs.append(fep_pred - fep_exp)
        ofe_errs_arr = np.array(ofe_errs, dtype=np.float64)
        fep_errs_arr = np.array(fep_errs, dtype=np.float64)
        openfe_dg_rmse = float(np.sqrt(np.mean(ofe_errs_arr ** 2)))
        fepplus_dg_rmse = float(np.sqrt(np.mean(fep_errs_arr ** 2)))
        openfe_dg_mae = float(np.mean(np.abs(ofe_errs_arr)))
        fepplus_dg_mae = float(np.mean(np.abs(fep_errs_arr)))

        # Per-edge classification and error comparison.
        tgt_edges = openfe_edges_df[openfe_edges_df["system name"] == target]
        tgt_edge_rows: list[dict] = []
        for _, er in tgt_edges.iterrows():
            la = str(er["ligand_A"]).strip()
            lb = str(er["ligand_B"]).strip()
            if la not in lig_heavy or lb not in lig_heavy:
                raise KeyError(f"Ligand {la} or {lb} missing from {lig_sdf_path}")
            res = classify_edge_against_reference_waters(
                rcsb_buried_xyz, lig_heavy[la], lig_heavy[lb], ws_struct.water_xyz
            )
            exp_ddg = float(er["exp DDG (kcal/mol)"])
            ofe_ddg = float(er["DDG_bind (kcal/mol)"])
            fep_ccc_ddg = fep_dg_lookup[(target, lb)][0] - fep_dg_lookup[(target, la)][0]
            direct_pair = direct_lookup.get((target, la, lb))
            fep_dir_bennett = direct_pair[0] if direct_pair is not None else float("nan")
            fep_dir_ccc = direct_pair[1] if direct_pair is not None else float("nan")

            ofe_abs_err = abs(ofe_ddg - exp_ddg)
            fep_abs_err = abs(fep_ccc_ddg - exp_ddg)
            err_gap = fep_abs_err - ofe_abs_err
            heavy_diff = abs(len(lig_heavy[lb]) - len(lig_heavy[la]))
            n_buried_affected = int(res["n_displaced_buried"]) + int(
                res["n_conserved_buried_stripped_in_input"]
            )

            erow = {
                "edge_id": f"{target}__{la}__to__{lb}",
                "target": target,
                "pdb_id": pdb_id,
                "ligand_A": la,
                "ligand_B": lb,
                "exp_ddg_kcal": round(exp_ddg, 6),
                "openfe_ddg_kcal": round(ofe_ddg, 6),
                "openfe_abs_err_kcal": round(ofe_abs_err, 6),
                "fepplus_ccc_ddg_kcal": round(fep_ccc_ddg, 6),
                "fepplus_direct_ddg_kcal": (
                    "" if math.isnan(fep_dir_bennett) else round(fep_dir_bennett, 6)
                ),
                "fepplus_direct_ccc_ddg_kcal": (
                    "" if math.isnan(fep_dir_ccc) else round(fep_dir_ccc, 6)
                ),
                "fepplus_abs_err_kcal": round(fep_abs_err, 6),
                "fepplus_minus_openfe_abs_err_kcal": round(err_gap, 6),
                "heavy_atom_diff": int(heavy_diff),
                "n_pocket_buried": int(res["n_pocket_buried"]),
                "n_displaced_buried": int(res["n_displaced_buried"]),
                "n_conserved_buried": int(res["n_conserved_buried"]),
                "n_displaced_buried_stripped_in_input": int(
                    res["n_displaced_buried_stripped_in_input"]
                ),
                "n_conserved_buried_stripped_in_input": int(
                    res["n_conserved_buried_stripped_in_input"]
                ),
                "n_buried_affected": n_buried_affected,
                "regime": str(res["regime"]),
                "regime_coarse": str(res["regime_coarse"]),
            }
            tgt_edge_rows.append(erow)
            edge_rows.append(erow)

        tdf = pd.DataFrame(tgt_edge_rows)
        ofe_ddg_errs = tdf["openfe_ddg_kcal"] - tdf["exp_ddg_kcal"]
        fep_ddg_errs = tdf["fepplus_ccc_ddg_kcal"] - tdf["exp_ddg_kcal"]
        buried_aff = tdf[tdf["regime"].isin(["labile", "dewet_structural"])]
        mean_gap_buried = (
            float(buried_aff["fepplus_minus_openfe_abs_err_kcal"].mean())
            if len(buried_aff) > 0
            else float("nan")
        )

        n_labile = int((tdf["regime"] == "labile").sum())
        n_dewet = int((tdf["regime"] == "dewet_structural").sum())
        n_intact = int((tdf["regime"] == "intact_structural").sum())
        n_bulk = int((tdf["regime"] == "bulk_exposed").sum())

        target_rows.append(
            {
                "target": target,
                "pdb_id": pdb_id,
                "matched_chains": ";".join(f"{k}->{v}" for k, v in sorted(chain_map.items())),
                "ca_rmsd_A": round(ca_rmsd, 6),
                "alignment_ok": int(ca_rmsd <= CA_RMSD_THRESHOLD_A),
                "self_edge_displaced": int(max_self_disp),
                "n_ligands": int(len(tgt_ofe_dgs)),
                "n_edges": int(len(tdf)),
                "n_rcsb_waters": int(len(rcsb_waters_aligned)),
                "n_rcsb_buried_waters": int(len(rcsb_buried_xyz)),
                "n_input_waters": int(len(ws_struct.water_xyz)),
                "n_pocket_waters_stripped_in_input": n_pocket_stripped,
                "n_buried_pocket_waters_stripped_in_input": n_buried_pocket_stripped,
                "n_labile": n_labile,
                "n_dewet_structural": n_dewet,
                "n_intact_structural": n_intact,
                "n_structural": n_dewet + n_intact,
                "n_bulk_exposed": n_bulk,
                "openfe_dg_rmse_kcal": round(openfe_dg_rmse, 6),
                "fepplus_dg_rmse_kcal": round(fepplus_dg_rmse, 6),
                "openfe_minus_fepplus_dg_rmse": round(openfe_dg_rmse - fepplus_dg_rmse, 6),
                "openfe_dg_mae_kcal": round(openfe_dg_mae, 6),
                "fepplus_dg_mae_kcal": round(fepplus_dg_mae, 6),
                "openfe_ddg_rmse_kcal": round(float(np.sqrt(np.mean(ofe_ddg_errs ** 2))), 6),
                "fepplus_ccc_ddg_rmse_kcal": round(float(np.sqrt(np.mean(fep_ddg_errs ** 2))), 6),
                "openfe_ddg_mae_kcal": round(float(np.mean(np.abs(ofe_ddg_errs))), 6),
                "fepplus_ccc_ddg_mae_kcal": round(float(np.mean(np.abs(fep_ddg_errs))), 6),
                "mean_fepplus_minus_openfe_abs_err_buried": (
                    "" if math.isnan(mean_gap_buried) else round(mean_gap_buried, 6)
                ),
            }
        )

    edges_df = pd.DataFrame(edge_rows)
    rng = np.random.default_rng(PERMUTATION_SEED)
    perm_idx = rng.permutation(len(edges_df))
    edges_df["n_buried_affected_permuted"] = edges_df["n_buried_affected"].to_numpy()[perm_idx]

    buried_df = edges_df[edges_df["regime"].isin(["labile", "dewet_structural"])].copy()
    targets_df = pd.DataFrame(target_rows)
    return targets_df, edges_df, buried_df


def build_ev71_table(
    openbind_structures: Path,
    rowan_dir: Path,
    ev71_report_dir: Path,
    ev71_wn_csv: Path,
) -> pd.DataFrame:
    """Classify all 52 EV-A71 2A xtal RBFE edges against x7339a and direct A-vs-B XChem waters."""
    subset_df = pd.read_csv(rowan_dir / "subset" / "pyrrolidine_32_subset.csv")
    edges_wide_df = pd.read_csv(rowan_dir / "results" / "rowan_results_per_edge_wide.csv")
    xtal_edges_df = edges_wide_df[edges_wide_df["edge_in_xtal_graph"] == True].copy()  # noqa: E712

    template_pdb = parse_pdb(rowan_dir / "receptor" / "ev71_2a_x7339a_template_prepared.pdb")
    x7339a_pdb = parse_pdb(
        openbind_structures / "x7339a" / "A71EV2A-x7339a" / "A71EV2A-x7339a_complex_ref.pdb"
    )
    rot_ref, pm_ref, qm_ref, ref_ca_rmsd, _ = superpose_structures(
        x7339a_pdb, template_pdb, restrict_target_chains=["A"]
    )
    x7339a_heavy = apply_transform(x7339a_pdb.protein_heavy_xyz, rot_ref, pm_ref, qm_ref)
    x7339a_waters = apply_transform(x7339a_pdb.water_xyz, rot_ref, pm_ref, qm_ref)
    x7339a_buried_mask = buried_water_mask(x7339a_waters, x7339a_heavy)
    x7339a_buried = x7339a_waters[x7339a_buried_mask]

    mean_prof = pd.read_csv(
        ev71_report_dir / "replicate_average_report" / "ligand_mean_profiles.csv"
    ).set_index("ligand")
    sd_prof = pd.read_csv(
        ev71_report_dir / "replicate_average_report" / "ligand_profile_replica_sd.csv"
    ).set_index("ligand")
    site_stats = pd.read_csv(ev71_report_dir / "report" / "site_statistics.csv")
    wn_dyn = pd.read_csv(ev71_wn_csv)
    sites_merged = site_stats.merge(wn_dyn, on="site_id", how="inner")
    struct_sites = sites_merged[sites_merged["structural"] == 1].copy()
    struct_coords = struct_sites[["x_angstrom", "y_angstrom", "z_angstrom"]].to_numpy(dtype=np.float64)
    struct_ids = struct_sites["site_id"].tolist()
    all_site_coords = sites_merged[["x_angstrom", "y_angstrom", "z_angstrom"]].to_numpy(dtype=np.float64)
    all_site_res = sites_merged["median_residence_frames"].to_numpy(dtype=np.float64)

    lig_data: dict[str, dict] = {}
    for _, row in subset_df.iterrows():
        lname = str(row["ligand_name"]).strip()
        pdb_path = _resolve_complex_ref_path(openbind_structures, str(row["extracted_complex_ref_pdbs"]))
        sdf_path = _resolve_complex_ref_path(openbind_structures, str(row["extracted_ligand_ref_sdfs"]))
        cstruct = parse_pdb(pdb_path)
        lig_dict = read_sdf_heavy_atoms(sdf_path)
        if not lig_dict:
            raise ValueError(f"Empty SDF {sdf_path}")
        lig_xyz_raw = next(iter(lig_dict.values()))

        # Choose the protein chain closest to ligand_ref.sdf (chain A for *a entries).
        best_chain = min(
            cstruct.protein_heavy_by_chain.keys(),
            key=lambda ch: float(np.min(cdist_min(lig_xyz_raw, cstruct.protein_heavy_by_chain[ch]))),
        )
        # Build single-chain PDBStructure view for Kabsch superposition onto template chain A.
        single_chain = PDBStructure(
            ca_by_chain={best_chain: cstruct.ca_by_chain[best_chain]},
            protein_heavy_by_chain={best_chain: cstruct.protein_heavy_by_chain[best_chain]},
            protein_heavy_xyz=cstruct.protein_heavy_by_chain[best_chain],
            water_xyz=cstruct.water_xyz,
            water_meta=cstruct.water_meta,
        )
        rot, p_mean, q_mean, ca_rmsd, _ = superpose_structures(
            single_chain, template_pdb, restrict_target_chains=["A"]
        )
        prot_aligned = apply_transform(cstruct.protein_heavy_by_chain[best_chain], rot, p_mean, q_mean)
        waters_aligned = apply_transform(cstruct.water_xyz, rot, p_mean, q_mean)
        lig_aligned = apply_transform(lig_xyz_raw, rot, p_mean, q_mean)
        b_mask = buried_water_mask(waters_aligned, prot_aligned)
        lig_data[lname] = {
            "ca_rmsd": ca_rmsd,
            "prot": prot_aligned,
            "waters": waters_aligned,
            "buried": waters_aligned[b_mask],
            "lig": lig_aligned,
        }

    ev_rows: list[dict] = []
    for _, er in xtal_edges_df.iterrows():
        la = str(er["reference_ligand_a"]).strip()
        lb = str(er["reference_ligand_b"]).strip()
        da = lig_data[la]
        db = lig_data[lb]

        # Against x7339a reference crystal waters.
        ref_res = classify_edge_against_reference_waters(
            x7339a_buried, da["lig"], db["lig"], template_pdb.water_xyz
        )
        # Direct state A vs state B holo XChem crystal waters (1.4 A matching).
        xchem_res = classify_edge_xchem_pair(da["buried"], db["buried"], da["lig"], db["lig"])

        # All crystal waters within 5.0 A of either ligand A or ligand B.
        n_pw_a = int(
            np.sum(np.minimum(cdist_min(da["waters"], da["lig"]), cdist_min(da["waters"], db["lig"])) <= POCKET_RADIUS_A)
        )
        n_pw_b = int(
            np.sum(np.minimum(cdist_min(db["waters"], da["lig"]), cdist_min(db["waters"], db["lig"])) <= POCKET_RADIUS_A)
        )
        pw_diff = abs(n_pw_a - n_pw_b)

        hyd_z = compute_hydration_z(la, lb, mean_prof, sd_prof, n_rep=6)

        # Cross-reference pocket buried waters with GCMC structural sites (HS004, HS009) & residence.
        union_buried = (
            np.vstack([da["buried"], db["buried"]])
            if len(da["buried"]) + len(db["buried"]) > 0
            else np.zeros((0, 3), dtype=np.float64)
        )
        if len(union_buried) > 0:
            in_pocket = (
                np.minimum(cdist_min(union_buried, da["lig"]), cdist_min(union_buried, db["lig"]))
                <= POCKET_RADIUS_A
            )
            pocket_buried = union_buried[in_pocket]
        else:
            pocket_buried = np.zeros((0, 3), dtype=np.float64)

        if len(pocket_buried) > 0 and len(struct_coords) > 0:
            d_struct = cdist_min(struct_coords, pocket_buried)
            min_idx = int(np.argmin(d_struct))
            nearest_struct_site = struct_ids[min_idx]
            nearest_struct_dist = float(d_struct[min_idx])
            n_struct_near = int(np.sum(d_struct <= WATER_MATCH_CUTOFF_A))
        else:
            nearest_struct_site = ""
            nearest_struct_dist = float("nan")
            n_struct_near = 0

        if len(pocket_buried) > 0 and len(all_site_coords) > 0:
            d_all_sites = cdist_min(all_site_coords, pocket_buried)
            near_mask = d_all_sites <= 2.0
            max_res_near = float(np.max(all_site_res[near_mask])) if np.any(near_mask) else 0.0
        else:
            max_res_near = 0.0

        ev_rows.append(
            {
                "edge_id": f"{la}_to_{lb}",
                "state_a": la,
                "state_b": lb,
                "x7339a_ref_ca_rmsd_A": round(ref_ca_rmsd, 6),
                "ca_rmsd_a_A": round(da["ca_rmsd"], 6),
                "ca_rmsd_b_A": round(db["ca_rmsd"], 6),
                "x7339a_n_displaced_buried": int(ref_res["n_displaced_buried"]),
                "x7339a_n_conserved_buried": int(ref_res["n_conserved_buried"]),
                "x7339a_regime": str(ref_res["regime_coarse"]),
                "xchem_n_matched_buried": int(xchem_res["xchem_n_matched_buried"]),
                "xchem_n_unmatched_buried": int(xchem_res["xchem_n_unmatched_buried"]),
                "xchem_n_displaced_buried": int(xchem_res["xchem_n_displaced_buried"]),
                "xchem_n_conserved_buried": int(xchem_res["xchem_n_conserved_buried"]),
                "xchem_regime": str(xchem_res["xchem_regime"]),
                "xchem_n_pocket_waters_a": n_pw_a,
                "xchem_n_pocket_waters_b": n_pw_b,
                "xchem_pocket_water_count_diff": pw_diff,
                "hydration_z": round(hyd_z, 6),
                "n_structural_gcmc_sites_near_buried_waters": n_struct_near,
                "nearest_structural_gcmc_site": nearest_struct_site,
                "nearest_structural_gcmc_dist_A": (
                    "" if math.isnan(nearest_struct_dist) else round(nearest_struct_dist, 6)
                ),
                "max_gcmc_site_residence_near_pocket": round(max_res_near, 3),
                "xtal_nagl_ddg_kcal_mol": er["xtal_nagl_ddg_kcal_mol"],
            }
        )

    return pd.DataFrame(ev_rows)


def draw_scatter_figure(edges_df: pd.DataFrame, targets_df: pd.DataFrame, fig_path: Path, commentary_path: Path) -> None:
    """Render Nature-compliant OpenFE vs FEP+ edge absolute error scatter figure and commentary."""
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    commentary_path.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "axes.labelsize": 7,
            "legend.fontsize": 6.5,
        }
    )

    width_in = 183.0 / 25.4
    height_in = 120.0 / 25.4
    fig, ax = plt.subplots(figsize=(width_in, height_in), dpi=300)

    series = [
        ("labile", "labile", "#D55E00", "o"),
        ("dewet_structural", "dewet_structural", "#E69F00", "s"),
        ("intact_structural", "intact_structural", "#0072B2", "^"),
        ("bulk_exposed", "bulk_exposed", "#7F7F7F", "D"),
    ]
    max_val = float(
        max(
            edges_df["openfe_abs_err_kcal"].max(),
            edges_df["fepplus_abs_err_kcal"].max(),
        )
    )
    lim = max(1.0, math.ceil(max_val * 2.0) / 2.0)

    ax.plot([0.0, lim], [0.0, lim], linestyle="--", color="#333333", linewidth=0.6, zorder=1)
    for regime_key, label, color, marker in series:
        sub = edges_df[edges_df["regime"] == regime_key]
        if len(sub) == 0:
            continue
        ax.scatter(
            sub["openfe_abs_err_kcal"],
            sub["fepplus_abs_err_kcal"],
            s=18,
            c=color,
            marker=marker,
            alpha=0.85,
            edgecolors="none",
            label=f"{label} (n={len(sub)})",
            zorder=2,
        )

    ax.set_xlim(0.0, lim)
    ax.set_ylim(0.0, lim)
    ax.set_xlabel("OpenFE 2024 (no-GCMC) |ddG error| (kcal/mol)")
    ax.set_ylabel("FEP+ 21-4 (active-GCMC) |ddG error| (kcal/mol)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.grid(False)
    ax.legend(loc="upper left", frameon=False, handletextpad=0.4)

    fig.tight_layout()
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)

    lines = [
        "# OpenFE 2024 (no-GCMC) versus Schrodinger FEP+ 21-4 (active-GCMC) edge error by crystallographic water regime",
        "",
        "Caption: Ross et al. water_set benchmark across 8 protein targets and 89 OpenFE perturbation edges. "
        "Each point is one perturbation edge comparing OpenFE 2024 (no-GCMC) absolute ddG error (x-axis, kcal/mol) "
        "against Schrodinger FEP+ 21-4 (active-GCMC) cycle-closed CCC absolute ddG error (y-axis, kcal/mol). "
        "Points below the dashed y = x reference line (0.6 pt) indicate lower edge error under active-GCMC FEP+ 21-4. "
        "Colour and marker denote the Decision 3 crystallographic water classification: vermilion circles for labile "
        "(sterically displaced buried water), orange squares for dewet_structural (conserved buried water stripped "
        "from input protein.pdb), blue triangles for intact_structural (conserved buried water retained in input "
        "protein.pdb), and grey diamonds for bulk_exposed. No individual edge error bars are drawn.",
        "",
        "## Per-target edge regime counts and RMSE summary",
        "",
        "| target | pdb_id | ca_rmsd_A | n_edges | labile | dewet_structural | intact_structural | bulk_exposed | openfe_dg_rmse_kcal | fepplus_dg_rmse_kcal |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in targets_df.iterrows():
        lines.append(
            f"| {r['target']} | {r['pdb_id']} | {r['ca_rmsd_A']:.4f} | {int(r['n_edges'])} | "
            f"{int(r['n_labile'])} | {int(r['n_dewet_structural'])} | {int(r['n_intact_structural'])} | "
            f"{int(r['n_bulk_exposed'])} | {r['openfe_dg_rmse_kcal']:.3f} | {r['fepplus_dg_rmse_kcal']:.3f} |"
        )
    commentary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rcsb-dir", type=Path, required=True)
    parser.add_argument("--ib24-dir", type=Path, required=True)
    parser.add_argument("--openbind-structures", type=Path, required=True)
    parser.add_argument("--rowan-dir", type=Path, required=True)
    parser.add_argument("--ev71-report-dir", type=Path, required=True)
    parser.add_argument("--ev71-wn-csv", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--fig", type=Path, required=True)
    parser.add_argument("--commentary", type=Path, required=True)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    targets_dir = args.outdir / "targets"
    targets_dir.mkdir(parents=True, exist_ok=True)

    targets_df, edges_df, buried_df = build_waterset_tables(args.rcsb_dir, args.ib24_dir)
    ev71_df = build_ev71_table(
        args.openbind_structures, args.rowan_dir, args.ev71_report_dir, args.ev71_wn_csv
    )

    targets_df.to_csv(args.outdir / "waterset_targets.csv", index=False)
    edges_df.to_csv(args.outdir / "waterset_edges.csv", index=False)
    buried_df.to_csv(args.outdir / "waterset_buried_edges.csv", index=False)
    ev71_df.to_csv(args.outdir / "ev71_edges.csv", index=False)

    for tgt in sorted(WATERSET_TARGET_PDB.keys()):
        edges_df[edges_df["target"] == tgt].to_csv(targets_dir / f"{tgt}_edges.csv", index=False)

    draw_scatter_figure(edges_df, targets_df, args.fig, args.commentary)


if __name__ == "__main__":
    main()
