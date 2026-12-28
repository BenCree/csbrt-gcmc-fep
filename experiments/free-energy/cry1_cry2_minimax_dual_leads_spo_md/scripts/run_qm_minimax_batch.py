#!/usr/bin/env python3
"""Execute one ACT21 GPU quantum pocket cutout batch (task 0 = qm_mace_polar float64, task 1 = qm_uma FP32).

Scores 5.0 A valence-complete hydrogen-capped pocket cutouts across all 6 minimax dual complexes
(ITBM_13188, ITBM_15966, ITBM_18453 in CRY1 cry1_7dli and CRY2 cry2_7v8z) plus 2 crystal positive
controls (KL001 in cry1_7dli, SHP656 in cry2_7v8z) using exact 500.0 A / 505.0 A supermolecular
half-cell non-PBC referencing and LOWO 3-body water bridging Delta^(3)(P, L, W_i).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
import time
from typing import Any

import numpy as np

EV_TO_KCAL_MOL: float = 23.06054783061903
AMBER_CHARGE_SCALE: float = 18.2223
COULOMB_KCAL_A_PER_E2: float = 332.063713
ASYMPTOTIC_R1_A: float = 500.0
ASYMPTOTIC_R2_A: float = 505.0

ATOMIC_NUM_TO_SYMBOL: dict[int, str] = {
    1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg",
    14: "Si", 15: "P", 16: "S", 17: "Cl", 19: "K", 20: "Ca", 26: "Fe",
    29: "Cu", 30: "Zn", 34: "Se", 35: "Br", 53: "I",
}
SYMBOL_TO_ATOMIC_NUM: dict[str, int] = {sym: z for z, sym in ATOMIC_NUM_TO_SYMBOL.items()}


def sum_atomic_numbers(symbols: list[str]) -> int:
    total = 0
    for sym in symbols:
        clean = sym.strip()
        if clean not in SYMBOL_TO_ATOMIC_NUM:
            clean = clean.capitalize()
        total += SYMBOL_TO_ATOMIC_NUM[clean]
    return total


def read_amber_dry_prmtop_rst7(prmtop_path: Path, rst7_path: Path) -> dict[str, Any]:
    """Pure-Python AMBER prmtop and rst7 reader for dry closed-shell receptor cutouts."""
    wanted = {
        "POINTERS",
        "ATOM_NAME",
        "CHARGE",
        "ATOMIC_NUMBER",
        "RESIDUE_LABEL",
        "RESIDUE_POINTER",
        "BONDS_INC_HYDROGEN",
        "BONDS_WITHOUT_HYDROGEN",
    }
    raw_sections: dict[str, list[str]] = {}
    cur_flag: str | None = None
    for ln in prmtop_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("%FLAG "):
            flag = ln[6:].strip()
            cur_flag = flag if flag in wanted else None
            if cur_flag is not None:
                raw_sections[cur_flag] = []
        elif ln.startswith("%"):
            continue
        elif cur_flag is not None:
            raw_sections[cur_flag].append(ln)

    pointers = [int(x) for ln in raw_sections["POINTERS"] for x in ln.split()]
    n_atoms = int(pointers[0])
    n_residues = int(pointers[11])

    def _parse_a4(lines: list[str], count: int) -> list[str]:
        out: list[str] = []
        for line in lines:
            for k in range(0, len(line), 4):
                if len(out) >= count:
                    break
                chunk = line[k : k + 4]
                if chunk:
                    out.append(chunk.strip())
            if len(out) >= count:
                break
        return out[:count]

    atom_names = _parse_a4(raw_sections["ATOM_NAME"], n_atoms)
    res_labels = _parse_a4(raw_sections["RESIDUE_LABEL"], n_residues)
    charges_e = [float(x) / AMBER_CHARGE_SCALE for ln in raw_sections["CHARGE"] for x in ln.split()][:n_atoms]
    atomic_nums = [int(x) for ln in raw_sections["ATOMIC_NUMBER"] for x in ln.split()][:n_atoms]
    res_ptrs = [int(x) - 1 for ln in raw_sections["RESIDUE_POINTER"] for x in ln.split()][:n_residues]

    atom_symbols: list[str] = []
    for idx, z_num in enumerate(atomic_nums):
        sym = ATOMIC_NUM_TO_SYMBOL.get(z_num)
        if sym is None:
            an = atom_names[idx].lstrip("0123456789")
            sym = an[:1].upper() if an else "C"
        atom_symbols.append(sym)

    residues: list[dict[str, Any]] = []
    atom_res_index = [0] * n_atoms
    for r_idx in range(n_residues):
        start = res_ptrs[r_idx]
        end = res_ptrs[r_idx + 1] if (r_idx + 1) < n_residues else n_atoms
        a_indices = list(range(start, end))
        for a_i in a_indices:
            atom_res_index[a_i] = r_idx
        residues.append({"index": r_idx, "name": res_labels[r_idx], "atom_indices": a_indices})

    bonds_by_atom: dict[int, list[int]] = {i: [] for i in range(n_atoms)}
    for bflag in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        ints = [int(x) for ln in raw_sections.get(bflag, []) for x in ln.split()]
        for k in range(0, len(ints) - 2, 3):
            a1 = ints[k] // 3
            a2 = ints[k + 1] // 3
            bonds_by_atom[a1].append(a2)
            bonds_by_atom[a2].append(a1)

    rst_lines = rst7_path.read_text(encoding="utf-8", errors="replace").splitlines()
    n_rst = int(rst_lines[1].split()[0])
    if n_rst != n_atoms:
        raise ValueError(f"Atom count mismatch: prmtop={n_atoms} vs rst7={n_rst}")
    coords_flat: list[float] = []
    need = 3 * n_atoms
    for line in rst_lines[2:]:
        for k in range(0, len(line), 12):
            if len(coords_flat) >= need:
                break
            field = line[k : k + 12].strip()
            if field:
                coords_flat.append(float(field))
        if len(coords_flat) >= need:
            break
    pos_a = np.asarray(coords_flat[:need], dtype=float).reshape((n_atoms, 3))

    return {
        "n_atoms": n_atoms,
        "atom_names": atom_names,
        "atom_symbols": atom_symbols,
        "charges_e": charges_e,
        "atom_res_index": atom_res_index,
        "residues": residues,
        "bonds_by_atom": bonds_by_atom,
        "pos_a": pos_a,
    }


def build_capped_pocket_cutout(
    sdir: Path,
    lig_symbols: list[str],
    lig_xyz: np.ndarray,
    lig_charge: int,
    *,
    cutoff_a: float = 5.0,
    hydrated_pdb_override: Path | None = None,
) -> dict[str, Any]:
    """Build a 5.0 A valence-complete hydrogen-capped pocket cutout and proper-Kabsch-aligned 3-atom pocket waters."""
    sid = sdir.name
    prot_receipt = json.loads((sdir / "protonation_receipt.json").read_text(encoding="utf-8"))
    seq_map = prot_receipt["receptor_protonation"]["residue_number_map"]

    top_data = read_amber_dry_prmtop_rst7(
        sdir / "dry" / f"{sid}_dry.prmtop",
        sdir / "dry" / f"{sid}_dry.rst7",
    )
    atom_names = top_data["atom_names"]
    atom_symbols = top_data["atom_symbols"]
    charges_e = top_data["charges_e"]
    atom_res_index = top_data["atom_res_index"]
    residues = top_data["residues"]
    bonds_by_atom = top_data["bonds_by_atom"]
    dry_pos_a = top_data["pos_a"]

    lig_heavy_xyz = lig_xyz[np.array([s != "H" for s in lig_symbols], dtype=bool)]

    prot_residues = [r for r in residues if r["name"] != "LIG"]
    non_cap = [r for r in prot_residues if r["name"] not in ("ACE", "NME")]
    orig_seq_by_res_idx: dict[int, int] = {}
    for r_md, m_info in zip(non_cap, seq_map):
        orig_seq_by_res_idx[r_md["index"]] = int(m_info["orig_seq"])

    selected_res_indices: set[int] = set()
    for r in prot_residues:
        if r["name"] in ("ACE", "NME"):
            continue
        r_heavy = np.array([dry_pos_a[a_i] for a_i in r["atom_indices"] if atom_symbols[a_i] != "H"], dtype=float)
        if len(r_heavy) == 0:
            continue
        d_min = float(np.linalg.norm(r_heavy[:, None, :] - lig_heavy_xyz[None, :, :], axis=2).min())
        if d_min <= cutoff_a:
            selected_res_indices.add(r["index"])

    for r in prot_residues:
        if r["index"] in selected_res_indices and r["name"] == "CYX":
            sg_idx = next((a_i for a_i in r["atom_indices"] if atom_names[a_i] == "SG"), None)
            if sg_idx is not None:
                for nb_idx in bonds_by_atom[sg_idx]:
                    nb_res_idx = atom_res_index[nb_idx]
                    if nb_res_idx != r["index"]:
                        selected_res_indices.add(nb_res_idx)

    selected_atom_indices: set[int] = set()
    prot_charge = 0
    for r in prot_residues:
        if r["index"] not in selected_res_indices:
            continue
        q_res = sum(charges_e[a_i] for a_i in r["atom_indices"])
        selected_atom_indices.update(r["atom_indices"])
        prot_charge += int(round(q_res))

    prot_symbols: list[str] = []
    prot_coords: list[np.ndarray] = []
    for a_idx in sorted(selected_atom_indices):
        prot_symbols.append(atom_symbols[a_idx])
        prot_coords.append(dry_pos_a[a_idx])

    for a_idx in sorted(selected_atom_indices):
        for b_idx in bonds_by_atom[a_idx]:
            if b_idx not in selected_atom_indices:
                p_in = dry_pos_a[a_idx]
                p_out = dry_pos_a[b_idx]
                vec = p_out - p_in
                norm = max(1e-8, float(np.linalg.norm(vec)))
                bond_len = 1.01 if atom_symbols[a_idx] == "N" else 1.09
                prot_symbols.append("H")
                prot_coords.append(p_in + (bond_len / norm) * vec)

    hyd_pdb = hydrated_pdb_override if (hydrated_pdb_override and hydrated_pdb_override.is_file()) else (
        sdir / "equilibrated" / f"{sid}_npt1ns.pdb"
    )
    dry_ca = np.array(
        [dry_pos_a[a_i] for r in prot_residues for a_i in r["atom_indices"] if atom_names[a_i] == "CA"],
        dtype=float,
    )
    cell_mat: np.ndarray | None = None
    eq_ca: list[list[float]] = []
    eq_waters: list[list[tuple[str, np.ndarray]]] = []
    cur_w_key: tuple[str, str] | None = None
    for ln in hyd_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("CRYST1") and len(ln) >= 54:
            try:
                ca_l = float(ln[6:15])
                cb_l = float(ln[15:24])
                cc_l = float(ln[24:33])
                calp = float(ln[33:40])
                cbet = float(ln[40:47])
                cgam = float(ln[47:54])
                if min(ca_l, cb_l, cc_l) > 10.0:
                    ar, br, gr = math.radians(calp), math.radians(cbet), math.radians(cgam)
                    va = np.array([ca_l, 0.0, 0.0], dtype=np.float64)
                    vb = np.array([cb_l * math.cos(gr), cb_l * math.sin(gr), 0.0], dtype=np.float64)
                    cx = cc_l * math.cos(br)
                    cy = cc_l * (math.cos(ar) - math.cos(br) * math.cos(gr)) / max(1.0e-12, math.sin(gr))
                    cz = math.sqrt(max(0.0, cc_l * cc_l - cx * cx - cy * cy))
                    vc = np.array([cx, cy, cz], dtype=np.float64)
                    cell_mat = np.vstack([va, vb, vc])
            except ValueError:
                cell_mat = None
            continue
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        aname = ln[12:16].strip()
        rname = ln[17:20].strip()
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=float)
        if aname == "CA" and rname not in ("HOH", "WAT", "LIG", "Na+", "Cl-", "NA", "CL"):
            eq_ca.append(xyz.tolist())
        elif rname in ("HOH", "WAT"):
            wk = (ln[21], ln[22:27])
            if wk != cur_w_key or (eq_waters and len(eq_waters[-1]) == 3):
                cur_w_key = wk
                eq_waters.append([])
            el = "O" if aname.startswith("O") else "H"
            eq_waters[-1].append((el, xyz))

    n_ca_m = min(len(dry_ca), len(eq_ca))
    eq_ca_arr = np.asarray(eq_ca[:n_ca_m], dtype=float)
    inv_cell = np.linalg.inv(cell_mat) if cell_mat is not None else None
    if cell_mat is not None and inv_cell is not None and n_ca_m >= 2:
        for idx_c in range(1, n_ca_m):
            df = (eq_ca_arr[idx_c] - eq_ca_arr[idx_c - 1]) @ inv_cell
            eq_ca_arr[idx_c] -= np.round(df) @ cell_mat

    c_m = eq_ca_arr.mean(axis=0)
    c_t = dry_ca[:n_ca_m].mean(axis=0)
    u, _, vt = np.linalg.svd((eq_ca_arr - c_m).T @ (dry_ca[:n_ca_m] - c_t))
    d_det = 1.0 if float(np.linalg.det(u @ vt)) >= 0.0 else -1.0
    rot = u @ np.diag([1.0, 1.0, d_det]) @ vt

    lig_ctr_dry = lig_heavy_xyz.mean(axis=0)
    lig_ctr_box = (lig_ctr_dry - c_t) @ rot.T + c_m

    prot_heavy_cut = np.array([c for s, c in zip(prot_symbols, prot_coords) if s != "H"], dtype=float)
    aligned_water_pool: list[tuple[float, float, list[tuple[str, np.ndarray]], np.ndarray]] = []
    for w_atoms in eq_waters:
        if len(w_atoms) != 3:
            continue
        ox_raw = next((pt for el, pt in w_atoms if el == "O"), None)
        if ox_raw is None:
            continue
        if cell_mat is not None and inv_cell is not None:
            ox_shift = -np.round((ox_raw - lig_ctr_box) @ inv_cell) @ cell_mat
            ox_box = ox_raw + ox_shift
            unwrapped_atoms: list[tuple[str, np.ndarray]] = []
            for el, pt in w_atoms:
                if el == "O":
                    unwrapped_atoms.append((el, ox_box))
                else:
                    h_box = pt + ox_shift
                    h_box -= np.round((h_box - ox_box) @ inv_cell) @ cell_mat
                    unwrapped_atoms.append((el, h_box))
        else:
            unwrapped_atoms = w_atoms
        aln_atoms = [(el, (pt - c_m) @ rot + c_t) for el, pt in unwrapped_atoms]
        ox = next(pt for el, pt in aln_atoms if el == "O")
        d_lig = float(np.linalg.norm(lig_heavy_xyz - ox[None, :], axis=1).min())
        d_prot = float(np.linalg.norm(prot_heavy_cut - ox[None, :], axis=1).min()) if len(prot_heavy_cut) else 3.0
        if d_lig >= 2.35 and d_prot >= 2.25:
            aligned_water_pool.append((d_lig, d_prot, aln_atoms, ox))

    pocket_waters: list[dict[str, Any]] = []
    max_d_lig = 4.80
    if not any(d_l <= 4.80 for d_l, _, _, _ in aligned_water_pool):
        max_d_lig = 5.80
    for d_lig, d_prot, aln_atoms, ox in aligned_water_pool:
        if d_lig <= max_d_lig and (d_lig <= 4.80 or d_prot <= 3.80):
            pocket_waters.append({
                "d_lig_A": round(d_lig, 3),
                "ox_A": [round(float(v), 3) for v in ox],
                "symbols": [el for el, _ in aln_atoms],
                "xyz": np.array([pt for _, pt in aln_atoms], dtype=float),
            })
    pocket_waters.sort(key=lambda w: w["d_lig_A"])
    pocket_waters = pocket_waters[:6]

    return {
        "prot_symbols": prot_symbols,
        "prot_xyz": np.array(prot_coords, dtype=float),
        "prot_charge": int(prot_charge),
        "lig_symbols": lig_symbols,
        "lig_xyz": lig_xyz,
        "lig_charge": int(lig_charge),
        "waters": pocket_waters,
        "selected_atom_key": tuple(sorted(selected_atom_indices)),
    }


def exact_nonpbc_get_neighborhood(
    positions: np.ndarray,
    cutoff: float,
    true_self_interaction: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """O(N^2) non-periodic neighbor list avoiding matscipy's cell-bin RAM explosion at 500 A."""
    pos64 = np.asarray(positions, dtype=np.float64)
    diff = pos64[None, :, :] - pos64[:, None, :]
    dist2 = np.einsum("ijk,ijk->ij", diff, diff)
    mask = dist2 < (float(cutoff) * float(cutoff))
    if not true_self_interaction:
        np.fill_diagonal(mask, False)
    sender, receiver = np.nonzero(mask)
    edge_index = np.stack((sender.astype(np.int64), receiver.astype(np.int64)), axis=0)
    unit_shifts = np.zeros((len(sender), 3), dtype=np.int64)
    shifts = np.zeros((len(sender), 3), dtype=np.float64)
    dummy_cell = np.identity(3, dtype=np.float64) * 10.0
    return edge_index, shifts, unit_shifts, dummy_cell


def install_polarmace_large_nonpbc_neighborhood_guard() -> None:
    """Guard mace.data.atomic_data.get_neighborhood against large matscipy cell-bin grids when pbc=False and span > 60 A."""
    import mace.data.atomic_data as mace_atomic_data  # noqa: PLC0415
    import mace.data.neighborhood as mace_neighborhood  # noqa: PLC0415

    if getattr(mace_atomic_data.get_neighborhood, "_act21_nonpbc_guarded", False):
        return
    orig_fn = mace_neighborhood.get_neighborhood

    def _guarded_get_neighborhood(
        positions: np.ndarray,
        cutoff: float,
        pbc: tuple[bool, bool, bool] | None = None,
        cell: np.ndarray | None = None,
        true_self_interaction: bool = False,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        is_nonpbc = pbc is None or not any(bool(x) for x in pbc)
        if is_nonpbc and len(positions) <= 4096 and (float(np.max(np.abs(positions))) + 1.0) > 60.0:
            return exact_nonpbc_get_neighborhood(positions, cutoff=cutoff, true_self_interaction=bool(true_self_interaction))
        return orig_fn(positions=positions, cutoff=cutoff, pbc=pbc, cell=cell, true_self_interaction=true_self_interaction)

    _guarded_get_neighborhood._act21_nonpbc_guarded = True  # type: ignore[attr-defined]
    mace_neighborhood.get_neighborhood = _guarded_get_neighborhood
    mace_atomic_data.get_neighborhood = _guarded_get_neighborhood


def _displaced_supermolecule_xyz(a_xyz: np.ndarray, b_xyz: np.ndarray, shift_x_a: float) -> tuple[np.ndarray, float]:
    a_arr = np.asarray(a_xyz, dtype=np.float64)
    b_shifted = np.asarray(b_xyz, dtype=np.float64) + np.array([float(shift_x_a), 0.0, 0.0], dtype=np.float64)
    a_mean = np.mean(a_arr, axis=0, keepdims=True)
    b_mean = np.mean(b_shifted, axis=0, keepdims=True)
    midpoint = 0.5 * (a_mean + b_mean)
    d_cent = float(np.linalg.norm(b_mean[0] - a_mean[0]))
    return np.vstack([a_arr - midpoint, b_shifted - midpoint]), d_cent


def eval_supermolecular_asymptote_kcal(
    eval_fn: Any,
    a_sym: list[str],
    a_xyz: np.ndarray,
    a_q: int,
    b_sym: list[str],
    b_xyz: np.ndarray,
    b_q: int,
    *,
    r_asym_a: float = ASYMPTOTIC_R1_A,
    has_long_range_coulomb: bool = True,
) -> tuple[float, float]:
    disp_xyz, d_cent = _displaced_supermolecule_xyz(a_xyz, b_xyz, r_asym_a)
    e_raw = float(eval_fn(a_sym + b_sym, disp_xyz, int(a_q) + int(b_q)))
    coul_tail = (
        COULOMB_KCAL_A_PER_E2 * float(int(a_q) * int(b_q)) / d_cent
        if (has_long_range_coulomb and int(a_q) != 0 and int(b_q) != 0)
        else 0.0
    )
    return e_raw - coul_tail, e_raw


def compute_nonpbc_halfcell_leakage_kcal(
    eval_fn: Any,
    pw_sym: list[str],
    pw_xyz: np.ndarray,
    p_q: int,
    lig_sym: list[str],
    lig_xyz: np.ndarray,
    lig_q: int,
    *,
    r1_a: float = ASYMPTOTIC_R1_A,
    r2_a: float = ASYMPTOTIC_R2_A,
    has_long_range_coulomb: bool = True,
) -> dict[str, float]:
    xyz_r1, d1 = _displaced_supermolecule_xyz(pw_xyz, lig_xyz, r1_a)
    xyz_r2, d2 = _displaced_supermolecule_xyz(pw_xyz, lig_xyz, r2_a)
    q_tot = int(p_q) + int(lig_q)
    comb_sym = pw_sym + lig_sym
    e_r1 = float(eval_fn(comb_sym, xyz_r1, q_tot))
    e_r2 = float(eval_fn(comb_sym, xyz_r2, q_tot))
    if has_long_range_coulomb and int(p_q) != 0 and int(lig_q) != 0:
        coul_r1 = COULOMB_KCAL_A_PER_E2 * float(int(p_q) * int(lig_q)) / d1
        coul_r2 = COULOMB_KCAL_A_PER_E2 * float(int(p_q) * int(lig_q)) / d2
    else:
        coul_r1 = 0.0
        coul_r2 = 0.0
    delta_coul = coul_r2 - coul_r1
    halfcell_leak = (e_r2 - e_r1) - delta_coul
    return {
        "r1_displaced_A": float(r1_a),
        "r2_displaced_A": float(r2_a),
        "e_pwl_500A_kcal": e_r1,
        "e_pwl_505A_kcal": e_r2,
        "e_pwl_inf_kcal": e_r1 - coul_r1,
        "delta_coulomb_formal_kcal": delta_coul,
        "halfcell_leak_kcal": halfcell_leak,
    }


def prepare_polarmace_nonpbc_batch_dict(batch: Any, dt: Any) -> dict[str, Any]:
    import torch  # noqa: PLC0415

    data = batch.to_dict()
    for k, v in list(data.items()):
        if torch.is_tensor(v) and torch.is_floating_point(v):
            data[k] = v.to(dt)
    pbc_t = data.get("pbc")
    if pbc_t is not None and not bool(torch.any(pbc_t)):
        dev = data["positions"].device
        n_graphs = max(1, int(data["ptr"].numel() - 1)) if "ptr" in data else 1
        eye_cell = (torch.eye(3, dtype=dt, device=dev) * 10.0).repeat(n_graphs, 1)
        eye_rcell = (torch.eye(3, dtype=dt, device=dev) * (2.0 * math.pi / 10.0)).repeat(n_graphs, 1)
        data["cell"] = eye_cell
        data["rcell"] = eye_rcell
        data["volume"] = torch.full((n_graphs,), 1000.0, dtype=dt, device=dev)
    return data


def load_qm_evaluator(kind: str, *, device: str = "cuda"):
    """Load charge-aware MACE-POLAR-1M (float64) or UMA uma-s-1p2p1 (batch FP32) evaluator."""
    if kind == "qm_mace_polar":
        import torch  # noqa: PLC0415
        from mace.calculators import MACECalculator  # noqa: PLC0415

        install_polarmace_large_nonpbc_neighborhood_guard()
        calc = MACECalculator(
            model_paths="/home/ben/.cache/mace/MACEPOLAR1Mmodel",
            device=device,
            default_dtype="float64",
            model_type="PolarMACE",
        )
        model = calc.models[0]
        for p in model.parameters():
            p.requires_grad_(False)
        dt = next(model.parameters()).dtype
        if dt != torch.float64:
            raise RuntimeError(f"MACE-POLAR-1M loaded in {dt}, expected torch.float64")

        def eval_kcal(symbols: list[str], xyz: np.ndarray, charge: int) -> float:
            from ase import Atoms  # noqa: PLC0415

            centered = np.asarray(xyz, dtype=np.float64) - np.mean(xyz, axis=0, keepdims=True)
            atoms = Atoms(symbols=list(symbols), positions=centered, pbc=False)
            atoms.info = {"charge": int(charge), "spin": 1}
            z_sum = int(np.sum(atoms.get_atomic_numbers()))
            if (z_sum - int(charge)) % 2 != 0:
                raise ValueError(f"Odd electron count z_sum={z_sum} charge={charge} on {len(symbols)} atoms")
            batch = calc._atoms_to_batch(atoms)
            data = prepare_polarmace_nonpbc_batch_dict(batch, dt)
            with torch.no_grad():
                out = model(data, compute_force=False, compute_stress=False, training=False)
            ev = float(out["energy"].item())
            if device == "cuda":
                torch.cuda.empty_cache()
            return ev * EV_TO_KCAL_MOL

        return eval_kcal, "MACE-POLAR-1M", "float64"

    if kind == "qm_uma":
        os.environ["HF_HUB_OFFLINE"] = "1"
        import torch  # noqa: PLC0415
        from fairchem.core import FAIRChemCalculator, pretrained_mlip  # noqa: PLC0415

        ckpt = "/home/ben/.cache/fairchem/models--facebook--UMA/snapshots/c5107e43d5e811dd7cb56f57533dc0eb550dee6b/checkpoints/uma-s-1p2p1.pt"
        pred_unit = pretrained_mlip.get_predict_unit(ckpt, inference_settings="batch", device=device)
        calc = FAIRChemCalculator(pred_unit, task_name="omol")

        def eval_kcal(symbols: list[str], xyz: np.ndarray, charge: int) -> float:
            from ase import Atoms  # noqa: PLC0415

            atoms = Atoms(symbols=list(symbols), positions=np.asarray(xyz, dtype=np.float64), pbc=False)
            atoms.info = {"charge": int(charge), "spin": 1}
            z_sum = int(np.sum(atoms.get_atomic_numbers()))
            if (z_sum - int(charge)) % 2 != 0:
                raise ValueError(f"Odd electron count z_sum={z_sum} charge={charge} on {len(symbols)} atoms")
            atoms.calc = calc
            ev = float(atoms.get_potential_energy())
            if device == "cuda":
                torch.cuda.empty_cache()
            return ev * EV_TO_KCAL_MOL

        return eval_kcal, "UMA-uma-s-1p2p1", "float32"

    raise ValueError(f"Unsupported QM kind: {kind!r}")


def execute_minimax_qm_batch(
    *,
    task_id: int,
    kind: str,
    poses_payload: list[dict[str, Any]],
    verified_root: Path,
    work_root: Path,
    device: str = "cuda",
) -> dict[str, Any]:
    """Score all 8 minimax + crystal control cutouts with 500/505 A supermolecular referencing and LOWO Delta^(3)."""
    has_lr_coulomb = kind == "qm_mace_polar"
    eval_kcal, model_label, dtype_str = load_qm_evaluator(kind, device=device)

    displaced_controls: list[dict[str, Any]] = []
    lowo_profiles: list[dict[str, Any]] = []
    pose_rows: list[dict[str, Any]] = []
    dry_prot_energy_cache: dict[tuple[str, tuple[int, ...]], float] = {}

    for p_rec in poses_payload:
        cx_id = str(p_rec["complex_id"])
        cid = str(p_rec["compound_id"])
        isoform = str(p_rec["isoform"])
        sid = str(p_rec["structure_id"])
        sdir = verified_root / "structures" / sid

        lig_sym = list(p_rec["symbols"])
        lig_xyz = np.asarray(p_rec["xyz_native_A"], dtype=float)
        lig_q = int(p_rec["ligand_charge_e"])

        hyd_rel = str(p_rec.get("hydrated_pdb_rel") or "")
        hyd_override = (work_root / hyd_rel) if hyd_rel else None
        if hyd_override is not None and not hyd_override.is_file():
            alt = work_root / "data" / hyd_rel
            hyd_override = alt if alt.is_file() else None

        cut = build_capped_pocket_cutout(
            sdir, lig_sym, lig_xyz, lig_q, cutoff_a=5.0, hydrated_pdb_override=hyd_override
        )
        p_sym, p_xyz, p_q = cut["prot_symbols"], cut["prot_xyz"], cut["prot_charge"]
        w_all_sym = [s for w in cut["waters"] for s in w["symbols"]]
        w_xyz = np.vstack([w["xyz"] for w in cut["waters"]]) if cut["waters"] else np.zeros((0, 3), dtype=float)
        pw_sym = p_sym + w_all_sym
        pw_xyz = np.vstack([p_xyz, w_xyz]) if len(w_xyz) else p_xyz

        e_lig = eval_kcal(lig_sym, lig_xyz, lig_q)
        p_cache_key = (sid, cut["selected_atom_key"])
        if p_cache_key not in dry_prot_energy_cache:
            dry_prot_energy_cache[p_cache_key] = eval_kcal(p_sym, p_xyz, p_q)
        e_p = dry_prot_energy_cache[p_cache_key]

        e_pl = eval_kcal(p_sym + lig_sym, np.vstack([p_xyz, lig_xyz]), p_q + lig_q)
        e_pl_inf, e_pl_500_raw = eval_supermolecular_asymptote_kcal(
            eval_kcal, p_sym, p_xyz, p_q, lig_sym, lig_xyz, lig_q,
            r_asym_a=ASYMPTOTIC_R1_A, has_long_range_coulomb=has_lr_coulomb,
        )
        eint_dry = e_pl - e_pl_inf
        eint_dry_frag = e_pl - e_p - e_lig

        leak_info = compute_nonpbc_halfcell_leakage_kcal(
            eval_kcal, pw_sym, pw_xyz, p_q, lig_sym, lig_xyz, lig_q,
            r1_a=ASYMPTOTIC_R1_A, r2_a=ASYMPTOTIC_R2_A, has_long_range_coulomb=has_lr_coulomb,
        )
        if len(w_xyz):
            e_pw = eval_kcal(pw_sym, pw_xyz, p_q)
            e_pwl = eval_kcal(pw_sym + lig_sym, np.vstack([pw_xyz, lig_xyz]), p_q + lig_q)
            eint_wet = e_pwl - leak_info["e_pwl_inf_kcal"]
            eint_wet_frag = e_pwl - e_pw - e_lig
            raw_qeq_offset_500a = leak_info["e_pwl_500A_kcal"] - e_pw - e_lig
        else:
            eint_wet = eint_dry
            eint_wet_frag = eint_dry_frag
            raw_qeq_offset_500a = e_pl_500_raw - e_p - e_lig

        eint_disp = leak_info["halfcell_leak_kcal"]
        displaced_controls.append({
            "qm_control_id": f"{kind}_{cx_id}",
            "task_id": task_id,
            "model": kind,
            "dtype": dtype_str,
            "complex_id": cx_id,
            "compound_id": cid,
            "structure_id": sid,
            "isoform": isoform,
            "r1_displaced_A": ASYMPTOTIC_R1_A,
            "r2_displaced_A": ASYMPTOTIC_R2_A,
            "eint_displaced_100A_kcal": round(eint_disp, 6),
            "raw_fragment_qeq_offset_500A_kcal": round(raw_qeq_offset_500a, 6),
            "displaced_zero_ok": int(abs(eint_disp) <= 0.05),
        })

        # LOWO and exact 3-body water bridging Delta^(3)(P, L, W_i) for every pocket water in this cutout
        pose_lowo_sum = 0.0
        pose_delta3_vals: list[float] = []
        for w_i, w_rec in enumerate(cut["waters"]):
            rem_sym = [s for w_j, wo in enumerate(cut["waters"]) if w_j != w_i for s in wo["symbols"]]
            rem_xyz_l = [wo["xyz"] for w_j, wo in enumerate(cut["waters"]) if w_j != w_i]
            pw_no_i_sym = p_sym + rem_sym
            pw_no_i_xyz = np.vstack([p_xyz, *rem_xyz_l]) if rem_xyz_l else p_xyz
            e_pwl_no_i = eval_kcal(pw_no_i_sym + lig_sym, np.vstack([pw_no_i_xyz, lig_xyz]), p_q + lig_q)
            e_pwl_no_i_inf, _ = eval_supermolecular_asymptote_kcal(
                eval_kcal, pw_no_i_sym, pw_no_i_xyz, p_q, lig_sym, lig_xyz, lig_q,
                r_asym_a=ASYMPTOTIC_R1_A, has_long_range_coulomb=has_lr_coulomb,
            )
            eint_no_i = e_pwl_no_i - e_pwl_no_i_inf
            lowo_contrib = eint_wet - eint_no_i

            wi_sym = w_rec["symbols"]
            wi_xyz = w_rec["xyz"]
            e_lwi = eval_kcal(lig_sym + wi_sym, np.vstack([lig_xyz, wi_xyz]), lig_q)
            e_lwi_inf, _ = eval_supermolecular_asymptote_kcal(
                eval_kcal, wi_sym, wi_xyz, 0, lig_sym, lig_xyz, lig_q,
                r_asym_a=ASYMPTOTIC_R1_A, has_long_range_coulomb=has_lr_coulomb,
            )
            delta2_lw = e_lwi - e_lwi_inf
            delta3_plw = lowo_contrib - delta2_lw

            pose_lowo_sum += lowo_contrib
            pose_delta3_vals.append(delta3_plw)
            lowo_profiles.append({
                "complex_id": cx_id,
                "compound_id": cid,
                "structure_id": sid,
                "isoform": isoform,
                "is_crystal": int(p_rec["is_crystal"]),
                "n_heavy": int(p_rec["n_heavy"]),
                "water_index": w_i,
                "ox_A": w_rec["ox_A"],
                "d_lig_A": w_rec["d_lig_A"],
                "lowo_kcal": round(lowo_contrib, 4),
                "delta2_lig_water_kcal": round(delta2_lw, 4),
                "delta3_kcal": round(delta3_plw, 4),
            })

        z_total_pose = sum_atomic_numbers(pw_sym + lig_sym)
        pose_rows.append({
            "complex_id": cx_id,
            "compound_id": cid,
            "isoform": isoform,
            "structure_id": sid,
            "is_crystal": int(p_rec["is_crystal"]),
            "pareto_rank": int(p_rec["pareto_rank"]),
            "butina_cluster_id": str(p_rec["butina_cluster_id"]),
            "n_heavy": int(p_rec["n_heavy"]),
            "packing_fraction": float(p_rec["packing_fraction"]),
            "prot_charge_e": int(p_q),
            "lig_charge_e": int(lig_q),
            "total_charge_e": int(p_q + lig_q),
            "total_z_sum": int(z_total_pose),
            "n_waters_cutout": len(cut["waters"]),
            "eint_wet_kcal": round(eint_wet, 4),
            "eint_dry_kcal": round(eint_dry, 4),
            "water_stabilization_kcal": round(eint_wet - eint_dry, 4),
            "sum_lowo_kcal": round(pose_lowo_sum, 4),
            "sum_delta3_kcal": round(float(sum(pose_delta3_vals)) if pose_delta3_vals else 0.0, 4),
            "min_delta3_kcal": round(float(min(pose_delta3_vals)) if pose_delta3_vals else 0.0, 4),
            "eint_wet_frag_kcal": round(eint_wet_frag, 4),
            "eint_dry_frag_kcal": round(eint_dry_frag, 4),
            "raw_fragment_qeq_offset_500A_kcal": round(raw_qeq_offset_500a, 4),
        })

    return {
        "task_id": task_id,
        "kind": kind,
        "model_label": model_label,
        "dtype": dtype_str,
        "displaced_controls": displaced_controls,
        "lowo_profiles": lowo_profiles,
        "pose_energies": pose_rows,
    }


def main(argv: list[str] | None = None) -> int:
    t0 = time.monotonic()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--poses-json", type=Path, required=True)
    ap.add_argument("--verified-root", type=Path, default=Path("/work/ben/cry1_cry2_verified_structures"))
    ap.add_argument("--work-root", type=Path, default=Path("/work/ben/cry1_cry2_minimax_dual_leads_spo_md"))
    ap.add_argument("--cpus-requested", type=int, default=1)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--out-receipt", type=Path, required=True)
    args = ap.parse_args(argv)

    rows = list(csv.DictReader(args.tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    t_row = next((r for r in rows if int(r["task_id"]) == int(args.task_id)), None)
    if t_row is None:
        raise ValueError(f"No task_id={args.task_id} in {args.tasks_tsv}")

    poses_doc = json.loads(args.poses_json.read_text(encoding="utf-8"))
    payload = execute_minimax_qm_batch(
        task_id=int(t_row["task_id"]),
        kind=str(t_row["kind"]),
        poses_payload=list(poses_doc["poses"]),
        verified_root=args.verified_root.resolve(),
        work_root=args.work_root.resolve(),
        device=args.device,
    )
    wall_s = max(0.001, time.monotonic() - t0)
    gres_gpu = 1 if args.device == "cuda" else 0
    receipt = {
        "status": "completed",
        **payload,
        "host": os.uname().nodename,
        "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
        "cpus_requested": int(args.cpus_requested),
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        "wall_seconds": round(wall_s, 3),
        "gres_gpu": gres_gpu,
        "gpu_hours": round(wall_s / 3600.0, 6) if gres_gpu == 1 else 0.0,
    }
    args.out_receipt.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = args.out_receipt.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    tmp_p.replace(args.out_receipt)
    print(f"Completed ACT21 QM task {args.task_id} ({t_row['kind']}) in {wall_s:.1f}s -> {args.out_receipt}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
