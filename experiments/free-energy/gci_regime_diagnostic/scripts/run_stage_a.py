#!/usr/bin/env python3
"""Stage A of gci_regime_diagnostic: analytical isotherms, archived sweep audit,
and 9-receptor crystallographic pocket enclosure profiling.

Writes:
  - data/toy_isotherms.csv
  - data/toy_inverted.csv
  - data/archived_sweeps.csv
  - data/receptor_sites.csv
  - figures/receptor_enclosure_vs_archived_diagnostic.png
  - figures/receptor_enclosure_vs_archived_diagnostic.commentary.md
"""

from __future__ import annotations

import argparse
import csv
import difflib
import json
import math
import sys
from pathlib import Path
from typing import Any, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem

CSBRT_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
if str(CSBRT_DIR) not in sys.path:
    sys.path.insert(0, str(CSBRT_DIR))

from gci_analyse import (  # noqa: E402
    compute_df_bind,
    isotonic_non_decreasing,
    monotonicity_violations,
)

LADDER = np.array(
    [
        -30.0, -28.5, -27.0, -25.5, -24.0, -22.5, -22.0, -21.5, -21.0, -20.5,
        -20.0, -19.5, -19.0, -18.5, -18.0, -17.75, -17.5, -17.25, -17.125, -17.0,
        -16.75, -16.5, -16.25, -16.0, -15.5, -15.0, -14.5, -14.0, -13.5, -13.0,
        -11.5, -10.0, -8.5, -7.0, -5.5, -4.0,
    ],
    dtype=float,
)

KT_300K = 0.5961619502868069
MU_HYD = -6.09
DROP_TOL = 0.10
LEAK_MAX_N = 0.10
MIN_GHOST_POOL = 20
MONOTONE_MIN_FRAC = 0.90
DG_GAP_MAX_KCAL = 0.50
LOW_B_TARGETS = (-30.0, -28.5, -27.0)

WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "SOL", "SPC", "T3P", "TIP3"})
ION_RESNAMES = frozenset({"NA", "CL", "K", "MG", "CA", "ZN", "BR", "I", "F", "NA+", "CL-", "K+"})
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

COHORT_SPEC = [
    ("thrombin", "2ZFF", "enclosed_single", "waterset"),
    ("scyt_dehyd", "3STD", "enclosed_single", "waterset"),
    ("urokinase", "1GJ7", "enclosed_single", "waterset"),
    ("hsp90_kung", "3RLP", "enclosed_multi", "waterset"),
    ("ev71_2a", "x7259a", "enclosed_multi", "ev71"),
    ("chk1", "2E9V", "enclosed_multi", "waterset"),
    ("cry1", "6KX6", "enclosed_multi", "cry1"),
    ("taf12", "5I1Q", "open_groove", "waterset"),
    ("brd4", "5I88", "open_groove", "waterset"),
]

EV71_HS001_TEMPLATE_XYZ = np.array([7.239813, 20.149172, 19.344786], dtype=float)


# ---------------------------------------------------------------------------
# Analytical Grand-Canonical Isotherms (Stage A Known Answers)
# ---------------------------------------------------------------------------
def _xi_and_n_1site_plus_weak(b: float, b_site: float, b_weak: float) -> tuple[float, float]:
    """Exact grand-canonical partition function and <N(B)> for 1 tight site + 1 weak site."""
    z1 = math.exp(b - b_site)
    z2 = math.exp(b - b_weak)
    xi = (1.0 + z1) * (1.0 + z2)
    n_avg = z1 / (1.0 + z1) + z2 / (1.0 + z2)
    return xi, n_avg


def _xi_and_n_2site_coop_plus_weak(
    b: float, b_mid: float, b_coop: float, b_weak: float
) -> tuple[float, float]:
    """Exact grand-canonical partition function and <N(B)> for cooperative 2-site + 1 weak site."""
    w1 = math.exp(b - b_mid)
    w2 = math.exp(2.0 * (b - b_coop))
    z3 = math.exp(b - b_weak)
    xi_coop = 1.0 + w1 + w2
    n_coop = (w1 + 2.0 * w2) / xi_coop
    xi = xi_coop * (1.0 + z3)
    n_avg = n_coop + z3 / (1.0 + z3)
    return xi, n_avg


def _solve_b_for_n(n_target: float, n_func) -> float:
    """Solve <N(B)> = n_target by bisection on [-40, 20]."""
    lo, hi = -40.0, 20.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if n_func(mid) < n_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def build_toy_isotherms() -> list[dict[str, Any]]:
    """Build 8 exact analytical isotherms (4 1-site, 4 cooperative 2-site) and test compute_df_bind."""
    specs = [
        ("iso_1site_a", "1site", 1, -18.5, -7.0, None),
        ("iso_1site_b", "1site", 1, -17.0, -7.0, None),
        ("iso_1site_c", "1site", 1, -15.5, -6.5, None),
        ("iso_1site_d", "1site", 1, -14.0, -6.5, None),
        ("iso_2site_coop_a", "2site_coop", 2, -16.5, -6.5, -18.0),
        ("iso_2site_coop_b", "2site_coop", 2, -15.5, -6.5, -17.0),
        ("iso_2site_coop_c", "2site_coop", 2, -14.5, -6.0, -16.0),
        ("iso_2site_coop_d", "2site_coop", 2, -13.5, -6.0, -15.0),
    ]
    rows: list[dict[str, Any]] = []
    for cid, mtype, n_star, b_a, b_weak, b_coop in specs:
        if mtype == "1site":
            fn = lambda b, ba=b_a, bw=b_weak: _xi_and_n_1site_plus_weak(b, ba, bw)
        else:
            fn = lambda b, ba=b_a, bc=b_coop, bw=b_weak: _xi_and_n_2site_coop_plus_weak(b, ba, bc, bw)

        n_vals = np.array([fn(float(b))[1] for b in LADDER], dtype=float)
        b_n_exact = _solve_b_for_n(float(n_star), lambda b, f=fn: f(b)[1])
        xi_bn, _ = fn(b_n_exact)
        dg_exact = KT_300K * (n_star * b_n_exact - math.lgamma(n_star + 1) - math.log(xi_bn)) - n_star * MU_HYD

        dg_gci, extrapolated = compute_df_bind(n_star, LADDER, n_vals, KT_300K, MU_HYD)
        if extrapolated:
            raise RuntimeError(f"Analytical isotherm {cid} unexpectedly extrapolated")
        abs_err = abs(dg_gci - dg_exact)
        rows.append(
            {
                "curve_id": cid,
                "model_type": mtype,
                "n_star_true": n_star,
                "dg_exact_kcal": f"{dg_exact:.6f}",
                "dg_gci_kcal": f"{dg_gci:.6f}",
                "abs_err_kcal": f"{abs_err:.6f}",
                "abs_err_le_0p05": 1 if abs_err <= 0.05 else 0,
            }
        )
    return rows


def raw_trapezoid_df_bind(
    n_star: int, b_points: np.ndarray, n_points: np.ndarray, kt: float, mu_hyd: float
) -> float:
    """Compute raw trapezoid GCI dF_bind(N*) without isotonic projection.

    Uses first-crossing linear interpolation for B(N*) along the raw curve.
    """
    if n_star == 0:
        return 0.0
    b_n = None
    for i in range(len(n_points) - 1):
        n0, n1 = float(n_points[i]), float(n_points[i + 1])
        if (n0 <= n_star <= n1) or (n1 <= n_star <= n0):
            if abs(n1 - n0) > 1e-12:
                frac = (n_star - n0) / (n1 - n0)
                b_n = float(b_points[i] + frac * (b_points[i + 1] - b_points[i]))
            else:
                b_n = float(b_points[i])
            break
    if b_n is None:
        df_val, _ = compute_df_bind(n_star, b_points, n_points, kt, mu_hyd)
        return float(df_val)
    mask = b_points < b_n
    b_int = np.concatenate([b_points[mask], [b_n]])
    n_at = float(np.interp(b_n, b_points, n_points)) if b_n <= b_points[-1] else float(n_points[-1])
    n_int = np.concatenate([n_points[mask], [n_at]])
    integral = float(np.trapezoid(np.clip(n_int, 0.0, None), b_int))
    return float(kt * (n_star * b_n - math.lgamma(n_star + 1) - integral) - n_star * mu_hyd)


def build_toy_inverted() -> list[dict[str, Any]]:
    """Build 8 synthetic titration curves with planted inversions > 0.10 waters."""
    drops = [0.15, 0.25, 0.35, 0.50, 0.65, 0.80, 1.00, 1.25]
    base_n = np.array([_xi_and_n_1site_plus_weak(float(b), -17.0, -7.0)[1] for b in LADDER], dtype=float)
    rows: list[dict[str, Any]] = []
    for idx, drop in enumerate(drops):
        curve = base_n.copy()
        # Plant an upward spike at window 18 (B=-17.125) and drop at window 19 (B=-17.0)
        curve[18] = curve[17] + 0.5 * drop
        curve[19] = curve[18] - drop
        violations = monotonicity_violations(LADDER, curve)
        strict_refused = 1 if len(violations) > 0 else 0
        iso_curve = isotonic_non_decreasing(curve)
        dg_raw = raw_trapezoid_df_bind(1, LADDER, curve, KT_300K, MU_HYD)
        dg_iso, _ = compute_df_bind(1, LADDER, iso_curve, KT_300K, MU_HYD)
        gap = abs(dg_raw - dg_iso)
        rows.append(
            {
                "curve_id": f"inv_{idx + 1}",
                "planted_drop_waters": f"{drop:.3f}",
                "n_inversions": len(violations),
                "strict_refused": strict_refused,
                "dg_raw_kcal": f"{dg_raw:.6f}",
                "dg_isotonic_kcal": f"{dg_iso:.6f}",
                "abs_dg_raw_minus_isotonic_kcal": f"{gap:.6f}",
            }
        )
    return rows


# ---------------------------------------------------------------------------
# Archived 5 ns Sweep Audit (Stage A)
# ---------------------------------------------------------------------------
def audit_one_sweep(
    sweep_id: str,
    receptor_id: str,
    sweep_dir: Path,
    source_label: str,
    equilibrated_fraction: float = 0.5,
) -> dict[str, Any]:
    """Audit one completed 36-window GCI sweep directory."""
    if not sweep_dir.is_dir():
        raise FileNotFoundError(f"Sweep directory missing: {sweep_dir}")

    win_dirs = sorted(p for p in sweep_dir.iterdir() if p.is_dir() and p.name.startswith("window_"))
    if len(win_dirs) != 36:
        raise RuntimeError(f"{sweep_id} at {sweep_dir}: expected 36 window_* dirs, found {len(win_dirs)}")

    points: list[dict[str, Any]] = []
    for wdir in win_dirs:
        jsons = list(wdir.glob("*_titration.json"))
        csvs = list(wdir.glob("*_titration.csv"))
        if len(jsons) != 1 or len(csvs) != 1:
            raise RuntimeError(f"Missing titration csv/json in {wdir}")
        meta = json.loads(jsons[0].read_text())
        with csvs[0].open(newline="") as fh:
            occ = [float(r["sphere_waters"]) for r in csv.DictReader(fh)]
        if not occ:
            raise RuntimeError(f"Empty titration CSV in {wdir}")
        n_tail = max(1, int(round(len(occ) * equilibrated_fraction)))
        tail_mean = float(np.mean(occ[-n_tail:]))
        points.append(
            {
                "target_b": float(meta["target_b"]),
                "mean_n": tail_mean,
                "min_ghost": int(meta.get("minimum_ghost_pool", -1)),
                "kt": float(meta.get("kt_kcal_per_mol", KT_300K)),
                "mu_hyd": float(meta.get("mu_hydration_kcal_per_mol", MU_HYD)),
                "radius": float(meta.get("radius_angstrom", 4.0)),
                "standard_volume": float(meta.get("standard_volume_angstrom3", 30.345)),
            }
        )

    points.sort(key=lambda d: d["target_b"])
    b_pts = np.array([p["target_b"] for p in points], dtype=float)
    n_pts = np.array([p["mean_n"] for p in points], dtype=float)

    # 1. Leak check: 3 lowest-B windows (-30, -28.5, -27)
    low_b_vals = [
        p["mean_n"]
        for p in points
        if any(abs(p["target_b"] - lb) < 0.05 for lb in LOW_B_TARGETS)
    ]
    if len(low_b_vals) != 3:
        raise RuntimeError(f"{sweep_id}: expected 3 low-B windows, found {len(low_b_vals)}")
    low_b_mean = float(np.mean(low_b_vals))
    leak_ok = 1 if low_b_mean <= LEAK_MAX_N else 0

    # 2. Ghost pool check
    min_ghost = min(p["min_ghost"] for p in points)
    ghost_ok = 1 if min_ghost >= MIN_GHOST_POOL else 0

    # 3. Monotonicity check
    pair_ok = [1 if (n_pts[i + 1] - n_pts[i]) >= -DROP_TOL else 0 for i in range(len(n_pts) - 1)]
    monotone_pair_frac = float(np.mean(pair_ok))
    monotone_ok = 1 if monotone_pair_frac >= MONOTONE_MIN_FRAC else 0
    strict_violations = monotonicity_violations(b_pts, n_pts)
    n_inversions_any = len(strict_violations)
    n_inversions_gt_0p10 = len(pair_ok) - sum(pair_ok)
    has_inversions = 1 if n_inversions_any > 0 else 0

    # 4. Raw trapezoid vs isotonic dF_bind gap at N*
    kt = points[0]["kt"]
    mu_hyd = points[0]["mu_hyd"]
    r_a = points[0]["radius"]
    v0 = points[0]["standard_volume"]
    b_equil = mu_hyd / kt + math.log((4.0 * math.pi * r_a**3 / 3.0) / v0)
    iso_n = isotonic_non_decreasing(n_pts)
    n_at_equil = float(np.interp(b_equil, b_pts, iso_n))
    max_n = max(1, int(round(n_at_equil))) + 1
    iso_dfs = [compute_df_bind(n, b_pts, iso_n, kt, mu_hyd)[0] for n in range(0, max_n + 1)]
    n_star = int(np.argmin(iso_dfs))
    dg_iso = float(iso_dfs[n_star])
    if n_star == 0:
        n_star = max(1, min(int(round(n_at_equil)), int(math.floor(iso_n[-1]))))
        dg_iso = float(compute_df_bind(n_star, b_pts, iso_n, kt, mu_hyd)[0])
    dg_raw = raw_trapezoid_df_bind(n_star, b_pts, n_pts, kt, mu_hyd)
    dg_gap = abs(dg_raw - dg_iso)
    dg_gap_ok = 1 if dg_gap <= DG_GAP_MAX_KCAL else 0

    return {
        "sweep_id": sweep_id,
        "receptor_id": receptor_id,
        "source_dir": source_label,
        "n_windows": len(points),
        "low_b_mean_n": f"{low_b_mean:.6f}",
        "leak_ok": leak_ok,
        "min_ghost_pool": min_ghost,
        "ghost_ok": ghost_ok,
        "monotone_pair_frac": f"{monotone_pair_frac:.6f}",
        "monotone_ok": monotone_ok,
        "n_inversions_gt_0p10": n_inversions_gt_0p10,
        "n_inversions_any": n_inversions_any,
        "has_inversions": has_inversions,
        "n_star_isotonic": n_star,
        "dg_raw_trapezoid_kcal": f"{dg_raw:.6f}",
        "dg_isotonic_kcal": f"{dg_iso:.6f}",
        "abs_dg_raw_minus_isotonic_kcal": f"{dg_gap:.6f}",
        "dg_gap_ok": dg_gap_ok,
    }


# ---------------------------------------------------------------------------
# 9-Receptor Pocket Profiling (Stage A)
# ---------------------------------------------------------------------------
def _infer_element(atom_name: str, raw_element: str) -> str:
    el = raw_element.strip().upper()
    if el:
        return el
    stripped = atom_name.strip().lstrip("0123456789")
    return stripped[:1].upper() if stripped else ""


def _is_hydrogen(atom_name: str, element: str) -> bool:
    if element in ("H", "D"):
        return True
    name = atom_name.strip().upper()
    return name.startswith("H") or (len(name) >= 2 and name[0].isdigit() and name[1] == "H")


def parse_pdb_all(path: Path) -> dict[str, Any]:
    """Parse C-alphas, protein heavy atoms, HETATM organic ligand heavy atoms, and crystal waters."""
    protein_atoms: dict[tuple[str, int, str, str], tuple[str, float, str, str, np.ndarray]] = {}
    waters: dict[tuple[str, int, str], tuple[str, float, np.ndarray]] = {}
    het_groups: dict[tuple[str, str, int, str], list[np.ndarray]] = {}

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
                    dtype=float,
                )
            except ValueError:
                continue
            occ_str = line[54:60].strip() if len(line) >= 60 else ""
            occ = float(occ_str) if occ_str else 1.0
            raw_el = line[76:78] if len(line) >= 78 else ""
            el = _infer_element(atom_name, raw_el)

            if resname in WATER_RESNAMES:
                if el == "O" or atom_name in ("O", "OW", "OH2"):
                    wkey = (chain, resseq, icode)
                    prev = waters.get(wkey)
                    if prev is None or (prev[0] not in (" ", "A") and altloc in (" ", "A")) or occ > prev[1]:
                        waters[wkey] = (altloc, occ, xyz)
                continue

            if _is_hydrogen(atom_name, el):
                continue

            is_prot = (rec == "ATOM") or (resname in AA3_TO_1) or (resname in CAP_RESNAMES)
            if is_prot:
                akey = (chain, resseq, icode, atom_name)
                prev_a = protein_atoms.get(akey)
                prefer = altloc in (" ", "A")
                if prev_a is None or (prefer and prev_a[0] not in (" ", "A")) or (
                    prefer == (prev_a[0] in (" ", "A")) and occ > prev_a[1]
                ):
                    protein_atoms[akey] = (altloc, occ, resname, atom_name, xyz)
            elif resname not in ION_RESNAMES:
                if altloc in (" ", "A"):
                    het_groups.setdefault((chain, resname, resseq, icode), []).append(xyz)

    ca_by_chain: dict[str, list[tuple[int, str, str, np.ndarray]]] = {}
    prot_heavy: list[np.ndarray] = []
    for (chain, resseq, icode, atom_name), (_, _, resname, _, xyz) in protein_atoms.items():
        prot_heavy.append(xyz)
        if atom_name == "CA" and resname in AA3_TO_1:
            ca_by_chain.setdefault(chain, []).append((resseq, icode, resname, xyz))
    for ch in ca_by_chain:
        ca_by_chain[ch].sort(key=lambda t: (t[0], t[1]))

    water_meta = sorted(waters.keys())
    water_xyz = np.vstack([waters[k][2] for k in water_meta]) if water_meta else np.zeros((0, 3))
    het_arrays = {k: np.vstack(v) for k, v in het_groups.items() if v}
    return {
        "ca_by_chain": ca_by_chain,
        "protein_heavy_xyz": np.vstack(prot_heavy) if prot_heavy else np.zeros((0, 3)),
        "water_xyz": water_xyz,
        "water_meta": water_meta,
        "het_groups": het_arrays,
    }


def kabsch_align(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Kabsch rigid-body superposition of mobile onto target."""
    p_mean = mobile.mean(axis=0)
    q_mean = target.mean(axis=0)
    p = mobile - p_mean
    q = target - q_mean
    u, _, vt = np.linalg.svd(p.T @ q)
    d = float(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0.0 else -1.0]) @ u.T
    aligned = (mobile - p_mean) @ rot.T + q_mean
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return rot, p_mean, q_mean, rmsd


def apply_transform(coords: np.ndarray, rot: np.ndarray, p_mean: np.ndarray, q_mean: np.ndarray) -> np.ndarray:
    """Apply Kabsch rotation and translation."""
    if len(coords) == 0:
        return coords.copy()
    return (coords - p_mean) @ rot.T + q_mean


def _match_chain_ca(mob_ca, tgt_ca):
    mob_map = {(r, ic): (AA3_TO_1.get(rn, "X"), xyz) for r, ic, rn, xyz in mob_ca}
    tgt_map = {(r, ic): (AA3_TO_1.get(rn, "X"), xyz) for r, ic, rn, xyz in tgt_ca}
    common = [k for k in [(r, ic) for r, ic, _, _ in tgt_ca] if k in mob_map]
    if len(common) >= max(10, int(0.5 * min(len(mob_ca), len(tgt_ca)))):
        if sum(1 for k in common if mob_map[k][0] == tgt_map[k][0]) >= 0.8 * len(common):
            return np.vstack([mob_map[k][1] for k in common]), np.vstack([tgt_map[k][1] for k in common])
    mob_seq = "".join(AA3_TO_1.get(rn, "X") for _, _, rn, _ in mob_ca)
    tgt_seq = "".join(AA3_TO_1.get(rn, "X") for _, _, rn, _ in tgt_ca)
    sm = difflib.SequenceMatcher(None, mob_seq, tgt_seq, autojunk=False)
    m_l, t_l = [], []
    for blk in sm.get_matching_blocks():
        for off in range(blk.size):
            m_l.append(mob_ca[blk.a + off][3])
            t_l.append(tgt_ca[blk.b + off][3])
    if not m_l:
        return np.zeros((0, 3)), np.zeros((0, 3))
    return np.vstack(m_l), np.vstack(t_l)


def superpose_ca(mobile_ca_by_chain: dict, target_ca_by_chain: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Superpose mobile C-alphas onto target C-alphas across matched chains."""
    tgt_chains = [c for c in sorted(target_ca_by_chain) if len(target_ca_by_chain[c]) >= 5]
    used = set()
    all_m, all_t = [], []
    for tc in sorted(tgt_chains, key=lambda c: -len(target_ca_by_chain[c])):
        best = None
        for mc in sorted(mobile_ca_by_chain):
            if mc in used or len(mobile_ca_by_chain[mc]) < 5:
                continue
            m_pts, t_pts = _match_chain_ca(mobile_ca_by_chain[mc], target_ca_by_chain[tc])
            if len(m_pts) < 10:
                continue
            _, _, _, rmsd = kabsch_align(m_pts, t_pts)
            cand = (len(m_pts), -rmsd, mc, m_pts, t_pts)
            if best is None or (cand[0], cand[1]) > (best[0], best[1]):
                best = cand
        if best is not None:
            used.add(best[2])
            all_m.append(best[3])
            all_t.append(best[4])
    m_all = np.vstack(all_m)
    t_all = np.vstack(all_t)
    return kabsch_align(m_all, t_all)


def fibonacci_sphere_directions(n_rays: int = 256) -> np.ndarray:
    """Return n_rays approximately uniform unit vectors on the sphere."""
    idx = np.arange(0, n_rays, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_rays)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.column_stack([x, y, z])


def compute_open_solid_angle_frac(
    centre: np.ndarray,
    solute_heavy_xyz: np.ndarray,
    *,
    max_dist: float = 6.0,
    cylinder_radius: float = 1.8,
    n_rays: int = 256,
) -> float:
    """Return fraction of 256 unit rays unobstructed by solute heavy atoms within max_dist."""
    dirs = fibonacci_sphere_directions(n_rays)
    vecs = solute_heavy_xyz - centre[None, :]
    dists = np.linalg.norm(vecs, axis=1)
    near = vecs[(dists > 1e-6) & (dists <= max_dist)]
    if len(near) == 0:
        return 1.0
    # proj: (N_near, N_rays)
    proj = near @ dirs.T
    # squared norm of near minus proj^2 gives perpendicular distance^2 to ray
    near_sq = np.sum(near**2, axis=1)[:, None]
    perp_sq = np.maximum(0.0, near_sq - proj**2)
    blocked = np.any((proj > 0.0) & (perp_sq <= cylinder_radius**2), axis=0)
    return float(1.0 - np.mean(blocked))


def first_sdf_heavy_coords(sdf_path: Path) -> np.ndarray:
    """Return heavy-atom coordinates (N, 3) of the first valid molecule in an SDF."""
    supp = Chem.SDMolSupplier(str(sdf_path), removeHs=True, sanitize=True)
    for mol in supp:
        if mol is not None:
            conf = mol.GetConformer()
            pts = []
            for a in mol.GetAtoms():
                if a.GetAtomicNum() > 1:
                    pos = conf.GetAtomPosition(a.GetIdx())
                    pts.append([pos.x, pos.y, pos.z])
            return np.asarray(pts, dtype=float)
    raise ValueError(f"No valid molecule found in {sdf_path}")


def profile_pocket_site(
    centre: np.ndarray,
    solute_heavy_xyz: np.ndarray,
    crystal_waters_xyz: np.ndarray,
) -> dict[str, Any]:
    """Compute geometric enclosure, open solid angle, and crystal water count at centre."""
    d_sol = np.linalg.norm(solute_heavy_xyz - centre[None, :], axis=1)
    nearest_sol = float(np.min(d_sol))
    sol_4a = int(np.sum(d_sol < 4.0))
    open_frac = compute_open_solid_angle_frac(centre, solute_heavy_xyz)
    d_wat = np.linalg.norm(crystal_waters_xyz - centre[None, :], axis=1) if len(crystal_waters_xyz) else np.array([])
    wat_4a = int(np.sum(d_wat < 4.0))
    valid_ok = 1 if (2.0 <= nearest_sol <= 8.0 and wat_4a >= 1) else 0
    return {
        "nearest_solute_heavy_A": nearest_sol,
        "solute_heavy_atoms_4a": sol_4a,
        "open_solid_angle_frac": open_frac,
        "crystal_waters_in_4a": wat_4a,
        "site_valid_ok": valid_ok,
    }


def select_waterset_site(
    regime: str,
    rcsb_pdb: Path,
    protein_pdb: Path,
    lig_sdf: Path,
) -> dict[str, Any]:
    """Select one crystallographic pocket water site for a water_set target."""
    rcsb = parse_pdb_all(rcsb_pdb)
    prot = parse_pdb_all(protein_pdb)
    lig_xyz = first_sdf_heavy_coords(lig_sdf)
    rot, p_mean, q_mean, rmsd = superpose_ca(rcsb["ca_by_chain"], prot["ca_by_chain"])
    wat_aligned = apply_transform(rcsb["water_xyz"], rot, p_mean, q_mean)
    solute_xyz = np.vstack([prot["protein_heavy_xyz"], lig_xyz])

    cands: list[tuple[tuple, np.ndarray, str, dict[str, Any]]] = []
    for idx, wxyz in enumerate(wat_aligned):
        d_lig = float(np.min(np.linalg.norm(lig_xyz - wxyz[None, :], axis=1)))
        if d_lig > 5.0:
            continue
        prof = profile_pocket_site(wxyz, solute_xyz, wat_aligned)
        if prof["nearest_solute_heavy_A"] < 2.0:
            continue
        ch, rnum, ic = rcsb["water_meta"][idx]
        wid = f"HOH_{ch.strip() or 'X'}{rnum}{ic}"
        if regime == "enclosed_single":
            key = (
                0 if prof["crystal_waters_in_4a"] == 1 else 1,
                prof["crystal_waters_in_4a"],
                -prof["solute_heavy_atoms_4a"],
                prof["open_solid_angle_frac"],
                d_lig,
            )
        elif regime == "enclosed_multi":
            key = (
                0 if prof["crystal_waters_in_4a"] >= 2 else 1,
                -prof["solute_heavy_atoms_4a"],
                -prof["crystal_waters_in_4a"],
                prof["open_solid_angle_frac"],
                d_lig,
            )
        else:  # open_groove
            key = (
                -prof["open_solid_angle_frac"],
                prof["solute_heavy_atoms_4a"],
                d_lig,
            )
        cands.append((key, wxyz, wid, prof))
    if not cands:
        raise RuntimeError(f"No valid pocket crystal water candidate for {protein_pdb}")
    cands.sort(key=lambda item: item[0])
    _, best_xyz, best_id, best_prof = cands[0]
    return {"site_id": best_id, "xyz": best_xyz, "ca_rmsd": rmsd, **best_prof}


def select_ev71_site(template_pdb: Path, x7259a_complex_pdb: Path) -> dict[str, Any]:
    """Map HS001 from template frame into x7259a complex frame and profile."""
    tmpl = parse_pdb_all(template_pdb)
    comp = parse_pdb_all(x7259a_complex_pdb)
    rot, p_mean, q_mean, rmsd = superpose_ca(tmpl["ca_by_chain"], comp["ca_by_chain"])
    hs001_xyz = apply_transform(EV71_HS001_TEMPLATE_XYZ[None, :], rot, p_mean, q_mean)[0]
    het_all = [arr for arr in comp["het_groups"].values()]
    solute_xyz = np.vstack([comp["protein_heavy_xyz"]] + het_all) if het_all else comp["protein_heavy_xyz"]
    prof = profile_pocket_site(hs001_xyz, solute_xyz, comp["water_xyz"])
    return {"site_id": "HS001", "xyz": hs001_xyz, "ca_rmsd": rmsd, **prof}


def select_cry1_site(rcsb_6kx6_pdb: Path) -> dict[str, Any]:
    """Select enclosed multi-water pocket site in CRY1 6KX6 chain A near bound ligand."""
    parsed = parse_pdb_all(rcsb_6kx6_pdb)
    # Chain A organic ligand (largest non-ion HETATM group on chain A, excluding small buffer molecules)
    chain_a_hets = [
        (k, arr)
        for k, arr in parsed["het_groups"].items()
        if k[0] == "A" and len(arr) >= 15
    ]
    if not chain_a_hets:
        raise RuntimeError(f"No chain-A organic ligand found in {rcsb_6kx6_pdb}")
    chain_a_hets.sort(key=lambda kv: -len(kv[1]))
    lig_key, lig_xyz = chain_a_hets[0]
    solute_xyz = np.vstack([parsed["protein_heavy_xyz"], lig_xyz])
    cands = []
    for idx, wxyz in enumerate(parsed["water_xyz"]):
        if parsed["water_meta"][idx][0] != "A":
            continue
        d_lig = float(np.min(np.linalg.norm(lig_xyz - wxyz[None, :], axis=1)))
        if d_lig > 5.5:
            continue
        prof = profile_pocket_site(wxyz, solute_xyz, parsed["water_xyz"])
        if prof["nearest_solute_heavy_A"] < 2.0:
            continue
        ch, rnum, ic = parsed["water_meta"][idx]
        wid = f"HOH_{ch}{rnum}{ic}"
        key = (
            0 if prof["crystal_waters_in_4a"] >= 2 else 1,
            -prof["solute_heavy_atoms_4a"],
            -prof["crystal_waters_in_4a"],
            prof["open_solid_angle_frac"],
            d_lig,
        )
        cands.append((key, wxyz, wid, prof))
    if not cands:
        raise RuntimeError(f"No valid pocket crystal water near {lig_key} in {rcsb_6kx6_pdb}")
    cands.sort(key=lambda item: item[0])
    _, best_xyz, best_id, best_prof = cands[0]
    return {"site_id": best_id, "xyz": best_xyz, "ca_rmsd": 0.0, **best_prof}


def build_receptor_sites(
    waterset_dir: Path,
    rcsb_waterset_dir: Path,
    rcsb_6kx6: Path,
    ev71_template: Path,
    ev71_complex: Path,
) -> list[dict[str, Any]]:
    """Profile all 9 independent protein families."""
    rng = np.random.default_rng(20261205)
    rows: list[dict[str, Any]] = []
    for receptor_id, pdb_id, regime_class, source_kind in COHORT_SPEC:
        if source_kind == "waterset":
            res = select_waterset_site(
                regime_class,
                rcsb_waterset_dir / f"{pdb_id}.pdb",
                waterset_dir / receptor_id / "protein.pdb",
                waterset_dir / receptor_id / "ligands.sdf",
            )
        elif source_kind == "ev71":
            res = select_ev71_site(ev71_template, ev71_complex)
        else:
            res = select_cry1_site(rcsb_6kx6)

        xyz = res["xyz"]
        rows.append(
            {
                "receptor_id": receptor_id,
                "pdb_id": pdb_id,
                "regime_class": regime_class,
                "site_id": res["site_id"],
                "site_x_angstrom": f"{xyz[0]:.4f}",
                "site_y_angstrom": f"{xyz[1]:.4f}",
                "site_z_angstrom": f"{xyz[2]:.4f}",
                "nearest_solute_heavy_A": f"{res['nearest_solute_heavy_A']:.4f}",
                "solute_heavy_atoms_4a": int(res["solute_heavy_atoms_4a"]),
                "open_solid_angle_frac": f"{res['open_solid_angle_frac']:.4f}",
                "crystal_waters_in_4a": int(res["crystal_waters_in_4a"]),
                "site_valid_ok": int(res["site_valid_ok"]),
                "rand_score": f"{float(rng.uniform(0.0, 1.0)):.6f}",
            }
        )
    return rows


# ---------------------------------------------------------------------------
# Figure (Nature-compliant: 183 mm, 7 pt sans-serif, zero clutter)
# ---------------------------------------------------------------------------
def draw_stage_a_figure(
    receptor_rows: list[dict[str, Any]],
    out_png: Path,
    out_md: Path,
) -> None:
    """Plot solute heavy atoms inside 4 A sphere vs open solid angle fraction across 9 receptors."""
    mm = 1.0 / 25.4
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 7,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
        }
    )
    fig, ax = plt.subplots(figsize=(183 * mm, 105 * mm), dpi=300)

    palette = {
        "enclosed_single": ("#1b7837", "o", "Enclosed single-water (N* = 1)"),
        "enclosed_multi": ("#2166ac", "s", "Enclosed multi-water (N* >= 2)"),
        "open_groove": ("#b2182b", "^", "Solvent-connected groove"),
    }
    for rclass, (color, marker, label) in palette.items():
        sub = [r for r in receptor_rows if r["regime_class"] == rclass]
        xs = [float(r["solute_heavy_atoms_4a"]) for r in sub]
        ys = [float(r["open_solid_angle_frac"]) for r in sub]
        ax.scatter(xs, ys, c=color, marker=marker, s=38, linewidths=0.6, edgecolors="black", label=label)

    ax.set_xlabel("Solute heavy atoms within 4 A sphere (atoms)")
    ax.set_ylabel("Unobstructed boundary solid angle fraction (dimensionless)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.legend(frameon=False, fontsize=7, loc="upper right")

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    out_md.write_text(
        "# Pocket enclosure versus boundary open solid angle across 9 protein families\n\n"
        "Cohort: 9 independent protein families (`thrombin` 2ZFF, `scyt_dehyd` 3STD, "
        "`urokinase` 1GJ7, `hsp90_kung` 3RLP, `ev71_2a` x7259a, `chk1` 2E9V, `cry1` 6KX6, "
        "`taf12` 5I1Q, `brd4` 5I88). Each point represents one selected crystallographic pocket "
        "water site (4.0 A sphere). Green circles denote enclosed single-water cavities, blue "
        "squares denote enclosed multi-water networks, and red triangles denote solvent-connected "
        "open grooves. No error bars are drawn because each point is a deterministic single-frame "
        "geometric measurement.\n"
    )


def write_csv(path: Path, fieldnames: Sequence[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ev71-runs-dir", type=Path, required=True)
    ap.add_argument("--archived-dir", type=Path, required=True)
    ap.add_argument("--waterset-dir", type=Path, required=True)
    ap.add_argument("--rcsb-waterset-dir", type=Path, required=True)
    ap.add_argument("--rcsb-6kx6", type=Path, required=True)
    ap.add_argument("--ev71-template", type=Path, required=True)
    ap.add_argument("--ev71-complex", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--fig", type=Path, required=True)
    ap.add_argument("--commentary", type=Path, required=True)
    args = ap.parse_args(argv)

    toy_iso = build_toy_isotherms()
    write_csv(
        args.outdir / "toy_isotherms.csv",
        ["curve_id", "model_type", "n_star_true", "dg_exact_kcal", "dg_gci_kcal", "abs_err_kcal", "abs_err_le_0p05"],
        toy_iso,
    )

    toy_inv = build_toy_inverted()
    write_csv(
        args.outdir / "toy_inverted.csv",
        ["curve_id", "planted_drop_waters", "n_inversions", "strict_refused", "dg_raw_kcal", "dg_isotonic_kcal", "abs_dg_raw_minus_isotonic_kcal"],
        toy_inv,
    )

    sweep_specs = [
        ("ev71_seed1", "ev71_2a", args.ev71_runs_dir, str(args.ev71_runs_dir)),
        ("ev71_seed2", "ev71_2a", args.ev71_runs_dir / "seed2", str(args.ev71_runs_dir / "seed2")),
        ("cry1_an139", "cry1", args.archived_dir / "cry1_an139", "thira:/work/aldo/CRY1_project/02_an139_grand_vs_loch/04_gci_analysis_validation/files/converted"),
    ] + [
        (
            f"cry1_kl101_rep{i}",
            "cry1",
            args.archived_dir / f"cry1_kl101_rep{i}",
            f"thira:/home/aldo/gci_kl101_6rep/replicas/rep{i}",
        )
        for i in range(1, 7)
    ]
    sweeps = [audit_one_sweep(sid, rid, sdir, slabel) for sid, rid, sdir, slabel in sweep_specs]
    write_csv(
        args.outdir / "archived_sweeps.csv",
        [
            "sweep_id", "receptor_id", "source_dir", "n_windows", "low_b_mean_n", "leak_ok",
            "min_ghost_pool", "ghost_ok", "monotone_pair_frac", "monotone_ok",
            "n_inversions_gt_0p10", "n_inversions_any", "has_inversions", "n_star_isotonic",
            "dg_raw_trapezoid_kcal", "dg_isotonic_kcal", "abs_dg_raw_minus_isotonic_kcal", "dg_gap_ok",
        ],
        sweeps,
    )

    receptors = build_receptor_sites(
        args.waterset_dir,
        args.rcsb_waterset_dir,
        args.rcsb_6kx6,
        args.ev71_template,
        args.ev71_complex,
    )
    write_csv(
        args.outdir / "receptor_sites.csv",
        [
            "receptor_id", "pdb_id", "regime_class", "site_id",
            "site_x_angstrom", "site_y_angstrom", "site_z_angstrom",
            "nearest_solute_heavy_A", "solute_heavy_atoms_4a",
            "open_solid_angle_frac", "crystal_waters_in_4a",
            "site_valid_ok", "rand_score",
        ],
        receptors,
    )

    draw_stage_a_figure(receptors, args.fig, args.commentary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
