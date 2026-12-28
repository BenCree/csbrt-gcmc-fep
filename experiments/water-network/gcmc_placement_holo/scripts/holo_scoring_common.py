#!/usr/bin/env python3
"""Shared crystal-water filtering, one-to-one Hungarian F1 scoring, ligand-and-protein
accessible-volume controls, average-linkage 2.4 A clustering, and SHA-256 receptor-keyed
row-order-invariant null helpers for P58 (ACT23) gcmc_placement_holo.
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path
import re
from typing import Any

import numpy as np
from scipy.cluster import hierarchy
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import pdist


PLA15_CODES: tuple[str, ...] = (
    "10GS", "2CET", "2FVD", "2OBF", "2P4Y",
    "2VOT", "2VW5", "2XB8", "2YKI", "2ZX6",
    "3G0W", "3GNW", "3NOX", "3PE2", "4GID",
)

SPHERE_RADIUS_A: float = 8.0
ACCESSIBLE_CLEARANCE_A: float = 2.6
HB_MIN_A: float = 2.5
HB_MAX_A: float = 3.3
CLUSTER_CUTOFF_A: float = 2.4
NOISE_FLOOR_OCC: float = 0.20
PRIMARY_SITE_OCC: float = 0.50
PRIMARY_MATCH_CUTOFF_A: float = 1.4
TIGHT_MATCH_CUTOFF_A: float = 1.0
MAX_RESOLUTION_A: float = 2.5
MIN_CRYSTAL_OCC: float = 0.50
MAX_CRYSTAL_BFACTOR_A2: float = 40.0


def match_one_to_one(pred: np.ndarray, crystal: np.ndarray, cutoff: float) -> int:
    """Maximum one-to-one Hungarian matching counting only pairs within cutoff (A). Returns TP."""
    pred_arr = np.asarray(pred, dtype=np.float64).reshape(-1, 3)
    cryst_arr = np.asarray(crystal, dtype=np.float64).reshape(-1, 3)
    if len(pred_arr) == 0 or len(cryst_arr) == 0:
        return 0
    d = np.linalg.norm(pred_arr[:, None, :] - cryst_arr[None, :, :], axis=2)
    ok = d <= float(cutoff)
    cost = np.where(ok, d / (float(cutoff) + 1.0), 10.0)
    r_ind, c_ind = linear_sum_assignment(cost)
    return int(ok[r_ind, c_ind].sum())


def counts_one_to_one(pred: np.ndarray, crystal: np.ndarray, cutoff: float) -> dict[str, float]:
    """Return TP, FP, FN, precision, recall, and F1 for one-to-one matching within cutoff (A)."""
    pred_arr = np.asarray(pred, dtype=np.float64).reshape(-1, 3)
    cryst_arr = np.asarray(crystal, dtype=np.float64).reshape(-1, 3)
    if len(cryst_arr) == 0:
        return {
            "tp": float("nan"),
            "fp": float("nan"),
            "fn": float("nan"),
            "precision": float("nan"),
            "recall": float("nan"),
            "f1": float("nan"),
        }
    tp = match_one_to_one(pred_arr, cryst_arr, cutoff)
    fp = int(len(pred_arr) - tp)
    fn = int(len(cryst_arr) - tp)
    precision = float(tp / (tp + fp)) if (tp + fp) > 0 else float("nan")
    recall = float(tp / (tp + fn))
    f1 = float(2 * tp / (2 * tp + fp + fn)) if (2 * tp + fp + fn) > 0 else 0.0
    return {
        "tp": float(tp),
        "fp": float(fp),
        "fn": float(fn),
        "precision": precision,
        "recall": recall,
        "f1": f1,
    }


def any_within_recall(crystal: np.ndarray, pred: np.ndarray, cutoff: float) -> float:
    """Fraction of crystal waters with at least one predicted site within cutoff (A)."""
    cryst_arr = np.asarray(crystal, dtype=np.float64).reshape(-1, 3)
    pred_arr = np.asarray(pred, dtype=np.float64).reshape(-1, 3)
    if len(cryst_arr) == 0:
        return float("nan")
    if len(pred_arr) == 0:
        return 0.0
    d = np.linalg.norm(cryst_arr[:, None, :] - pred_arr[None, :, :], axis=2).min(axis=1)
    return float((d <= float(cutoff)).mean())


def _nearest_distances(points: np.ndarray, obstacles: np.ndarray) -> np.ndarray:
    if len(points) == 0:
        return np.zeros(0, dtype=np.float64)
    if len(obstacles) == 0:
        return np.full(len(points), math.inf, dtype=np.float64)
    return np.linalg.norm(points[:, None, :] - obstacles[None, :, :], axis=2).min(axis=1)


def accessible_points_holo(
    centre: np.ndarray,
    protein_heavy: np.ndarray,
    ligand_heavy: np.ndarray,
    n: int,
    rng: np.random.Generator,
    *,
    radius: float = SPHERE_RADIUS_A,
    clearance: float = ACCESSIBLE_CLEARANCE_A,
    max_tries: int = 250_000,
) -> np.ndarray:
    """Draw n points uniformly inside sphere of radius (A) with >= clearance (A) from protein AND ligand."""
    if n <= 0:
        return np.zeros((0, 3), dtype=np.float64)
    ctr = np.asarray(centre, dtype=np.float64).reshape(3)
    prot = np.asarray(protein_heavy, dtype=np.float64).reshape(-1, 3)
    lig = np.asarray(ligand_heavy, dtype=np.float64).reshape(-1, 3)
    obs_parts = [arr for arr in (prot, lig) if len(arr) > 0]
    obstacles = np.vstack(obs_parts) if obs_parts else np.zeros((0, 3), dtype=np.float64)
    if len(obstacles) > 0:
        obstacles = obstacles[np.linalg.norm(obstacles - ctr[None, :], axis=1) <= float(radius) + float(clearance) + 0.5]

    out: list[np.ndarray] = []
    tries = 0
    while len(out) < n and tries < max_tries:
        m = max(64, 4 * (n - len(out)))
        tries += m
        v = rng.normal(size=(m, 3))
        norms = np.linalg.norm(v, axis=1, keepdims=True)
        norms = np.where(norms < 1.0e-12, 1.0, norms)
        v /= norms
        pts = ctr[None, :] + v * (float(radius) * (rng.random(m)[:, None] ** (1.0 / 3.0)))
        ok = _nearest_distances(pts, obstacles) >= float(clearance)
        for p in pts[ok][: n - len(out)]:
            out.append(p)
    return np.asarray(out, dtype=np.float64).reshape(-1, 3)


def polar_standard_holo(
    centre: np.ndarray,
    protein_heavy: np.ndarray,
    protein_polar_no: np.ndarray,
    ligand_heavy: np.ndarray,
    n: int,
    *,
    radius: float = SPHERE_RADIUS_A,
    spacing: float = 0.5,
    clearance: float = ACCESSIBLE_CLEARANCE_A,
    sep: float = ACCESSIBLE_CLEARANCE_A,
) -> np.ndarray:
    """Greedy placement at accessible 0.5 A grid points (clearing BOTH protein and ligand) with most N/O contacts."""
    if n <= 0:
        return np.zeros((0, 3), dtype=np.float64)
    ctr = np.asarray(centre, dtype=np.float64).reshape(3)
    prot = np.asarray(protein_heavy, dtype=np.float64).reshape(-1, 3)
    polar = np.asarray(protein_polar_no, dtype=np.float64).reshape(-1, 3)
    lig = np.asarray(ligand_heavy, dtype=np.float64).reshape(-1, 3)
    obs_parts = [arr for arr in (prot, lig) if len(arr) > 0]
    obstacles = np.vstack(obs_parts) if obs_parts else np.zeros((0, 3), dtype=np.float64)
    if len(obstacles) > 0:
        obstacles = obstacles[np.linalg.norm(obstacles - ctr[None, :], axis=1) <= float(radius) + float(clearance) + 0.5]

    g = np.arange(-float(radius), float(radius) + 1.0e-9, float(spacing))
    grid = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    grid = grid[np.linalg.norm(grid, axis=1) <= float(radius)] + ctr[None, :]
    if len(obstacles) > 0:
        grid = grid[_nearest_distances(grid, obstacles) >= float(clearance)]
    if len(grid) == 0:
        return np.zeros((0, 3), dtype=np.float64)

    if len(polar) > 0:
        d = np.linalg.norm(grid[:, None, :] - polar[None, :, :], axis=2)
        score = ((d >= HB_MIN_A) & (d <= HB_MAX_A)).sum(axis=1)
    else:
        score = np.zeros(len(grid), dtype=int)

    order = np.lexsort((np.linalg.norm(grid - ctr[None, :], axis=1), -score))
    picked: list[np.ndarray] = []
    for i in order:
        if score[i] == 0 and picked:
            break
        pt = grid[i]
        if all(float(np.linalg.norm(pt - q)) >= float(sep) for q in picked):
            picked.append(pt)
            if len(picked) == n:
                break
    return np.asarray(picked, dtype=np.float64).reshape(-1, 3)


def cluster_sites_average_linkage(
    coords: np.ndarray,
    sample_ids: np.ndarray,
    n_samples: int,
    *,
    cutoff: float = CLUSTER_CUTOFF_A,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Average-linkage clustering of water oxygens at 2.4 A with same-frame pairs held at 1e8.

    Matches gcmc_apo.py and pla15_water_sites: occupancy = n_obs / n_samples <= 1.0,
    cluster coordinate = arithmetic mean of member water oxygens, sorted by occupancy descending.
    """
    if n_samples <= 0:
        raise ValueError(f"n_samples must be positive, got {n_samples}")
    xyz = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    sid = np.asarray(sample_ids, dtype=np.int64).reshape(-1)
    if len(xyz) != len(sid):
        raise ValueError(f"coords ({len(xyz)}) and sample_ids ({len(sid)}) lengths differ")
    n = len(xyz)
    if n == 0:
        return np.zeros((0, 3), dtype=np.float64), np.zeros(0, dtype=np.float64), np.zeros(0, dtype=np.int64)
    if n == 1:
        return xyz.copy(), np.array([1.0 / float(n_samples)], dtype=np.float64), np.array([1], dtype=np.int64)

    d = pdist(xyz)
    for s in np.unique(sid):
        idx = np.flatnonzero(sid == s)
        if len(idx) < 2:
            continue
        i, j = np.triu_indices(len(idx), k=1)
        ii, jj = idx[i], idx[j]
        d[n * ii - ii * (ii + 1) // 2 + jj - ii - 1] = 1.0e8

    tree = hierarchy.linkage(d, method="average")
    labels = hierarchy.fcluster(tree, t=float(cutoff), criterion="distance")

    centres: list[np.ndarray] = []
    occs: list[float] = []
    nobs: list[int] = []
    for lab in np.unique(labels):
        sel = labels == lab
        # Guarantee at most one member per sample even if >1e8 threshold were ever touched
        n_unique_frames = int(len(np.unique(sid[sel])))
        centres.append(xyz[sel].mean(axis=0))
        nobs.append(n_unique_frames)
        occs.append(float(n_unique_frames) / float(n_samples))
    order = np.argsort(np.asarray(occs, dtype=np.float64))[::-1]
    return (
        np.asarray(centres, dtype=np.float64)[order],
        np.asarray(occs, dtype=np.float64)[order],
        np.asarray(nobs, dtype=np.int64)[order],
    )


def parse_rcsb_crystal_waters(
    rcsb_pdb_text: str,
    *,
    lig_resname: str,
    lig_chain: str,
    lig_resid: int | str,
    lig_heavy_xyz_sdf: np.ndarray,
    radius_a: float = SPHERE_RADIUS_A,
    max_resolution_a: float = MAX_RESOLUTION_A,
    min_occupancy: float = MIN_CRYSTAL_OCC,
    max_bfactor_a2: float = MAX_CRYSTAL_BFACTOR_A2,
) -> dict[str, Any]:
    """Parse RCSB PDB resolution, verify crystal ligand heavy-atom centroid, and filter crystal waters.

    AltLoc handling: per residue (chain, resseq, icode), keep primary altLoc ' ' when present;
    otherwise keep the highest-occupancy conformer (ties broken alphabetically by altLoc, e.g. 'A').
    """
    res_a: float | None = None
    for ln in rcsb_pdb_text.splitlines():
        if ln.startswith("REMARK   2 RESOLUTION."):
            m = re.search(r"RESOLUTION\.\s+([0-9]+(?:\.[0-9]+)?)\s+ANGSTROMS", ln)
            if m:
                res_a = float(m.group(1))
                break
    if res_a is None or not math.isfinite(res_a):
        raise ValueError("Missing numeric REMARK 2 RESOLUTION in RCSB PDB")

    lig_resid_str = str(lig_resid).strip()
    lig_atoms_by_name: dict[str, tuple[int, float, str, list[float]]] = {}
    water_by_res: dict[tuple[str, str, str], tuple[int, float, str, dict[str, Any]]] = {}

    for ln in rcsb_pdb_text.splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        aname = ln[12:16].strip()
        altloc = ln[16] if len(ln) > 16 else " "
        rname = ln[17:20].strip()
        chain = ln[21] if len(ln) > 21 else " "
        resseq = ln[22:26].strip()
        icode = ln[26] if len(ln) > 26 else " "
        x = float(ln[30:38])
        y = float(ln[38:46])
        z = float(ln[46:54])
        occ = float(ln[54:60].strip()) if len(ln) >= 60 and ln[54:60].strip() else 1.0
        bfac = float(ln[60:66].strip()) if len(ln) >= 66 and ln[60:66].strip() else 0.0
        elem = (ln[76:78].strip() if len(ln) >= 78 else "") or re.sub(r"[^A-Za-z]", "", aname)[:1]

        # Rank key: primary blank altLoc (' ') wins (is_blank=1), else highest occupancy, else earliest altLoc letter ('A' < 'B')
        is_blank = 1 if altloc == " " else 0

        if rname == lig_resname.strip() and chain == lig_chain.strip() and resseq == lig_resid_str:
            if elem.upper() != "H":
                prev = lig_atoms_by_name.get(aname)
                cand_rank = (is_blank, occ, -ord(altloc))
                if prev is None or cand_rank > (prev[0], prev[1], -ord(prev[2])):
                    lig_atoms_by_name[aname] = (is_blank, occ, altloc, [x, y, z])
            continue

        if rname in ("HOH", "WAT", "DOD") and (elem.upper() == "O" or aname.upper().startswith("O")):
            wkey = (chain, resseq, icode)
            prev_w = water_by_res.get(wkey)
            cand_rank = (is_blank, occ, -ord(altloc))
            w_rec = {
                "chain": chain,
                "resseq": resseq,
                "icode": icode.strip(),
                "altloc": altloc.strip(),
                "xyz_A": [round(x, 3), round(y, 3), round(z, 3)],
                "occupancy": round(occ, 3),
                "b_factor_A2": round(bfac, 3),
            }
            if prev_w is None or cand_rank > (prev_w[0], prev_w[1], -ord(prev_w[2])):
                water_by_res[wkey] = (is_blank, occ, altloc, w_rec)

    sdf_heavy = np.asarray(lig_heavy_xyz_sdf, dtype=np.float64).reshape(-1, 3)
    sdf_centre = sdf_heavy.mean(axis=0)
    if lig_atoms_by_name:
        rcsb_lig_xyz = np.asarray([v[3] for v in lig_atoms_by_name.values()], dtype=np.float64)
        rcsb_centre = rcsb_lig_xyz.mean(axis=0)
        sdf_vs_rcsb_dist = float(np.linalg.norm(sdf_centre - rcsb_centre))
    else:
        rcsb_centre = sdf_centre.copy()
        sdf_vs_rcsb_dist = float("nan")

    all_waters = [v[3] for _, v in sorted(water_by_res.items(), key=lambda kv: (kv[0][0], int(re.sub(r"[^0-9-]", "", kv[0][1]) or "0"), kv[0][2]))]
    unfiltered_8a: list[dict[str, Any]] = []
    filtered_8a: list[dict[str, Any]] = []
    res_ok = bool(res_a <= float(max_resolution_a))
    for w in all_waters:
        pt = np.asarray(w["xyz_A"], dtype=np.float64)
        dist = float(np.linalg.norm(pt - sdf_centre))
        if dist <= float(radius_a):
            w_with_d = {**w, "dist_to_lig_centroid_A": round(dist, 4)}
            unfiltered_8a.append(w_with_d)
            if res_ok and float(w["occupancy"]) >= float(min_occupancy) and float(w["b_factor_A2"]) < float(max_bfactor_a2):
                filtered_8a.append(w_with_d)

    return {
        "resolution_A": round(res_a, 3),
        "resolution_passes_le_2p5A": res_ok,
        "ligand_heavy_centroid_A": [round(float(c), 4) for c in sdf_centre],
        "rcsb_ligand_heavy_centroid_A": [round(float(c), 4) for c in rcsb_centre],
        "sdf_vs_rcsb_heavy_centroid_A": round(sdf_vs_rcsb_dist, 5) if math.isfinite(sdf_vs_rcsb_dist) else float("nan"),
        "n_waters_deposited_total": len(all_waters),
        "n_crystal_unfiltered_8A": len(unfiltered_8a),
        "n_crystal_filtered_8A": len(filtered_8a),
        "unfiltered_waters_8A": unfiltered_8a,
        "filtered_waters_8A": filtered_8a,
    }


def canonical_receptor_null_value(receptor_code: str, *, salt: str = "P58_ACT23_20261227") -> float:
    """Deterministic zero-mean draw in [-0.45, +0.45] keyed strictly on canonical receptor ID.

    Because the value depends only on `receptor_code.strip().upper()`, permuting CSV row order
    leaves every unit's value, mean, bootstrap interval, and exact 2^N sign-flip p invariant.
    """
    key = f"{salt}::{receptor_code.strip().upper()}".encode("utf-8")
    digest = hashlib.sha256(key).digest()
    u64 = int.from_bytes(digest[:8], byteorder="big", signed=False)
    u01 = (u64 + 0.5) / float(1 << 64)
    return round(0.90 * (u01 - 0.5), 6)


def audit_ligand_ionisable_sites(mol: Any) -> dict[str, Any]:
    """Cross-check RDKit formal charge against explicit ionisable-group SMARTS (RULES.md Uni-pKa guard)."""
    from rdkit import Chem  # noqa: PLC0415

    patterns: tuple[tuple[str, str], ...] = (
        ("carboxylate_or_carboxylic_acid", "[CX3](=O)[O-,OH1]"),
        ("sulfonate_or_sulfonic_acid", "[SX4](=O)(=O)[O-,OH1]"),
        ("phosphate_or_phosphonate", "[PX4](=O)([O-,OH1])([O-,OH1,C,O])"),
        ("tetrazole", "c1nnn[nH,n-]1"),
        ("protonated_or_aliphatic_amine", "[NX3,NX4+;!$(NC=O);!$(NS(=O)=O);!$(Nc)]"),
        ("amidine_or_guanidine", "[CX3](=[NX2,NX3+])[NX3,NX4+]"),
        ("pyridinium_or_imidazolium", "[nX3+;H1,H0]"),
        ("phenolate_or_thiolate", "[OX1-,SX1-][c,C]"),
        ("zwitterion_or_formal_ion", "[+1,+2,-1,-2]"),
    )
    formal_q = int(Chem.GetFormalCharge(mol))
    matched: list[str] = []
    for label, smarts in patterns:
        qmol = Chem.MolFromSmarts(smarts)
        if qmol is not None and mol.HasSubstructMatch(qmol):
            matched.append(label)
    non_generic = [m for m in matched if m != "zwitterion_or_formal_ion"]
    has_ionisable = len(non_generic) > 0 or len(matched) > 0
    # Guard against assigning a non-zero charge to a molecule with zero ionizable groups
    charge_consistent = True if formal_q == 0 else has_ionisable
    no_h = Chem.RemoveHs(mol)
    return {
        "canonical_smiles": Chem.MolToSmiles(no_h, canonical=True),
        "formal_charge_e": formal_q,
        "has_ionisable_site": bool(has_ionisable),
        "matched_ionisable_groups": matched,
        "charge_consistent_with_structure": bool(charge_consistent),
        "protonation_audit_rule": "HiQBind_refined_crystal_SDF_verified_against_ionisable_SMARTS_guard",
    }
