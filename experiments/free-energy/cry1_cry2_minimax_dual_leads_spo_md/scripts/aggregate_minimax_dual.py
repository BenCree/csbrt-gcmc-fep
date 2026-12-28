#!/usr/bin/env python3
"""Stage-2 aggregation and prose-free Nature quantitative plotting for ACT21 (cry1_cry2_minimax_dual_leads_spo_md).

Aggregates 2 QM receipts (MACE-POLAR-1M float64 & UMA FP32), 6 Workload A 27.50 ns SPO-GCMC+MD receipts,
and 6 Workload B 25.00 ns GB10 PME MD receipts strictly per isoform (CRY1 and CRY2 NEVER averaged together),
builds isoform-specific N=3 minimax tables and N=9 pooled-with-archived-E4 tables, validates the non-superposing
receptor-aligned distance ruler, and draws strict Nature zero-prose-on-canvas per-isoform figures.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

EXP_DIR = Path(__file__).resolve().parents[1]
ARCHIVED_E4_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_top6_assay_leads_spo_md")

MINIMAX_ORDER_3 = ["ITBM_13188", "ITBM_15966", "ITBM_18453"]
QM_CRY1_ORDER_4 = ["ITBM_13188", "ITBM_15966", "ITBM_18453", "KL001"]
QM_CRY2_ORDER_4 = ["ITBM_13188", "ITBM_15966", "ITBM_18453", "SHP656"]


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def proper_kabsch_rotation(mobile_xyz: np.ndarray, target_xyz: np.ndarray) -> tuple[np.ndarray, float]:
    """Compute proper right-handed Kabsch rotation R (det = +1) mapping centered mobile_xyz onto centered target_xyz."""
    c_mob = mobile_xyz.mean(axis=0)
    c_tgt = target_xyz.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile_xyz - c_mob).T @ (target_xyz - c_tgt))
    d_sign = 1.0 if float(np.linalg.det(u @ vt)) >= 0.0 else -1.0
    rot = u @ np.diag([1.0, 1.0, d_sign]) @ vt
    return rot, float(np.linalg.det(rot))


def evaluate_receptor_aligned_distance_ruler(
    ref_ca_a: np.ndarray,
    ref_lig_heavy_a: np.ndarray,
    declared_offset_a: float,
    *,
    theta_rad: float = 0.43,
    frame_shift_a: tuple[float, float, float] = (12.5, -7.25, 4.1),
) -> dict[str, float]:
    """Apply known 3D ligand translation + rigid receptor rotation/translation and recover exact non-superposing RMSD."""
    rot_known = np.array([
        [np.cos(theta_rad), -np.sin(theta_rad), 0.0],
        [np.sin(theta_rad), np.cos(theta_rad), 0.0],
        [0.0, 0.0, 1.0],
    ], dtype=np.float64)
    shift_vec = np.asarray(frame_shift_a, dtype=np.float64)
    mob_ca = ref_ca_a @ rot_known + shift_vec

    disp_vec = np.array(
        [declared_offset_a / np.sqrt(3.0), declared_offset_a / np.sqrt(3.0), -declared_offset_a / np.sqrt(3.0)],
        dtype=np.float64,
    )
    mob_lig = (ref_lig_heavy_a + disp_vec) @ rot_known + shift_vec

    r_align, det_val = proper_kabsch_rotation(mob_ca, ref_ca_a)
    aligned_lig = (mob_lig - mob_ca.mean(axis=0)) @ r_align + ref_ca_a.mean(axis=0)
    measured_rmsd = float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig_heavy_a) ** 2, axis=1))))

    # Contrast against broken self-superposing ligand RMSD (which collapses pure rigid displacement to 0.0 A)
    r_self, _ = proper_kabsch_rotation(mob_lig, ref_lig_heavy_a)
    self_sup_lig = (mob_lig - mob_lig.mean(axis=0)) @ r_self + ref_lig_heavy_a.mean(axis=0)
    broken_superposing_rmsd = float(np.sqrt(np.mean(np.sum((self_sup_lig - ref_lig_heavy_a) ** 2, axis=1))))

    return {
        "declared_offset_A": float(declared_offset_a),
        "measured_rmsd_A": measured_rmsd,
        "abs_error_A": abs(measured_rmsd - float(declared_offset_a)),
        "kabsch_det": det_val,
        "broken_superposing_rmsd_A": broken_superposing_rmsd,
    }


def _parse_sdf_heavy_coords(sdf_path: Path) -> np.ndarray:
    lines = sdf_path.read_text(encoding="utf-8", errors="replace").splitlines()
    v2k_idx = next(i for i, ln in enumerate(lines[:8]) if "V2000" in ln)
    lines = lines[v2k_idx - 3 :]
    n_atoms = int(lines[3][:3].strip())
    pts: list[list[float]] = []
    for ln in lines[4 : 4 + n_atoms]:
        if ln[31:34].strip().upper() != "H":
            pts.append([float(ln[0:10]), float(ln[10:20]), float(ln[20:30])])
    return np.asarray(pts, dtype=np.float64)


def _build_distance_ruler_table(exp_dir: Path) -> list[dict[str, Any]]:
    complex_specs = [
        ("CRY1_ITBM_13188", "cry1_7dli", 2.0),
        ("CRY1_ITBM_15966", "cry1_7dli", 2.5),
        ("CRY1_ITBM_18453", "cry1_7dli", 3.0),
        ("CRY2_ITBM_13188", "cry2_7v8z", 3.5),
        ("CRY2_ITBM_15966", "cry2_7v8z", 4.0),
        ("CRY2_ITBM_18453", "cry2_7v8z", 4.5),
    ]
    ca_cache: dict[str, np.ndarray] = {}
    out: list[dict[str, Any]] = []
    for cx_id, sid, off_a in complex_specs:
        if sid not in ca_cache:
            dry_pdb = exp_dir / "data" / "structures_min" / sid / f"{sid}_dry.pdb"
            pts = [
                [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
                for ln in dry_pdb.read_text(encoding="utf-8", errors="replace").splitlines()
                if ln.startswith(("ATOM  ", "HETATM")) and ln[12:16].strip() == "CA" and ln[17:20].strip() != "LIG"
            ]
            ca_cache[sid] = np.asarray(pts, dtype=np.float64)
        ref_lig = _parse_sdf_heavy_coords(exp_dir / "data" / "ligand_poses" / f"{cx_id}.sdf")
        res = evaluate_receptor_aligned_distance_ruler(ca_cache[sid], ref_lig, off_a)
        if res["abs_error_A"] > 1.0e-6 or abs(res["kabsch_det"] - 1.0) > 1.0e-6:
            raise RuntimeError(f"Distance ruler validation failed on {cx_id}: {res}")
        out.append({
            "complex_id": cx_id,
            "structure_id": sid,
            "declared_offset_A": round(res["declared_offset_A"], 4),
            "measured_rmsd_A": round(res["measured_rmsd_A"], 6),
            "abs_error_A": round(res["abs_error_A"], 8),
            "broken_superposing_rmsd_A": round(res["broken_superposing_rmsd_A"], 8),
        })
    return out


def _draw_isoform_quantitative_figure(
    *,
    isoform: str,
    minimax_rows_3: list[dict[str, Any]],
    qm_rows_4: list[dict[str, Any]],
    out_png: Path,
    out_md: Path,
) -> None:
    """Draw strict Nature zero-prose-on-canvas 3-panel quantitative plot for one isoform (zero cross-isoform averaging)."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
    })
    fig, axes = plt.subplots(1, 3, figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300)
    x3 = np.arange(len(minimax_rows_3))
    w = 0.30
    lbl3 = [r["compound_id"] for r in minimax_rows_3]

    # Panel a: WA1/WA2 occupancy (27.5 ns SPO-GCMC vs 25.0 ns GB10 MD)
    ax = axes[0]
    ax.bar(x3 - w / 2.0, [float(r["arm_a_wa1_wa2_occ"]) for r in minimax_rows_3], width=w, color="#009E73", label="27.5 ns GCMC+MD")
    ax.bar(x3 + w / 2.0, [float(r["arm_b_spo_wa1_wa2_occ"]) for r in minimax_rows_3], width=w, color="#0072B2", label="25.0 ns PME MD")
    ax.set_ylim(0.0, 1.25)
    ax.set_xticks(x3)
    ax.set_xticklabels(lbl3, rotation=24, ha="right", fontsize=6)
    ax.set_xlabel(f"{isoform} ligand (identifier)", fontsize=7)
    ax.set_ylabel("WA1 and WA2 occupancy (1)", fontsize=7)
    ax.legend(frameon=False, fontsize=5.6, loc="upper right")

    # Panel b: Ligand heavy-atom RMSD (A)
    ax = axes[1]
    ax.bar(x3 - w / 2.0, [float(r["arm_a_lig_rmsd_A"]) for r in minimax_rows_3], width=w, color="#009E73")
    ax.bar(x3 + w / 2.0, [float(r["arm_b_spo_lig_rmsd_A"]) for r in minimax_rows_3], width=w, color="#0072B2")
    ax.axhline(2.5, color="#666666", linestyle="--", linewidth=0.6)
    ax.set_xticks(x3)
    ax.set_xticklabels(lbl3, rotation=24, ha="right", fontsize=6)
    ax.set_xlabel(f"{isoform} ligand (identifier)", fontsize=7)
    ax.set_ylabel("Ligand heavy-atom RMSD (A)", fontsize=7)

    # Panel c: MACE-POLAR-1M float64 vs UMA FP32 wet interaction energy scatter (4 cutouts in isoform)
    ax = axes[2]
    mx = np.array([float(r["mace_eint_wet_kcal"]) for r in qm_rows_4], dtype=float)
    uy = np.array([float(r["uma_eint_wet_kcal"]) for r in qm_rows_4], dtype=float)
    is_ctrl = np.array([int(r["is_crystal"]) == 1 for r in qm_rows_4], dtype=bool)
    ax.scatter(mx[~is_ctrl], uy[~is_ctrl], s=22, color="#009E73", label="Dual lead")
    ax.scatter(mx[is_ctrl], uy[is_ctrl], s=26, marker="D", color="#D55E00", label="Crystal control")
    lo_v = float(min(mx.min(), uy.min())) - 2.0
    hi_v = float(max(mx.max(), uy.max())) + 2.0
    ax.plot([lo_v, hi_v], [lo_v, hi_v], color="#666666", linestyle="--", linewidth=0.6)
    ax.set_xlabel("MACE-POLAR-1M wet E_int (kcal/mol)", fontsize=7)
    ax.set_ylabel("UMA wet E_int (kcal/mol)", fontsize=7)
    ax.legend(frameon=False, fontsize=5.6, loc="upper left")

    for ax_i, plbl in zip(axes, ("a", "b", "c")):
        ax_i.text(-0.20, 1.04, plbl, transform=ax_i.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
        ax_i.spines["top"].set_visible(False)
        ax_i.spines["right"].set_visible(False)
        ax_i.minorticks_off()
        ax_i.grid(False)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    sid = "cry1_7dli" if isoform == "CRY1" else "cry2_7v8z"
    ctrl_id = "KL001" if isoform == "CRY1" else "SHP656"
    sum_csv = out_png.parents[1] / "data" / f"{isoform.lower()}_minimax_summary_3.csv"
    qm_csv = out_png.parents[1] / "data" / f"{isoform.lower()}_qm_poses_4.csv"
    comp_png = out_png.parent / f"companion_{isoform.lower()}_minimax_dual_structures_and_pocket_3d.png"
    out_md.write_text(
        f"# {isoform} Minimax Dual-Isoform 27.5 ns Water Sampling, 25.0 ns Dynamics, and Quantum Cutouts\n\n"
        f"- **Finding:** Panels a to c report {isoform}-only (`{sid}`) anchor hydration, unrestrained ligand RMSD, and quantum wet interaction energies.\n"
        f"- System and cohort size: {isoform} (`{sid}`), N = 3 minimax dual leads (`ITBM_13188`, `ITBM_15966`, `ITBM_18453`) in panels a and b, plus `{ctrl_id}` (N = 4 cutouts) in panel c.\n"
        "- What one mark is: Each bar in panels a and b represents one trajectory (`27.50 ns` green `#009E73` coupled water sampling; `25.00 ns` blue `#0072B2` explicit-water dynamics); each point in panel c represents one 5.0 A pocket cutout (`#009E73` circle for dual leads; `#D55E00` diamond for crystal control).\n"
        "- Reference lines: The grey dashed horizontal line in panel b marks the 2.5 A pose stability threshold; the grey dashed diagonal line in panel c marks `y = x`.\n"
        "- Error bars: None are drawn on individual single-seed trajectory bars; cohort resampling intervals appear in `results/claims.json`.\n"
        f"- Source tables: `{sum_csv}` and `{qm_csv}`.\n"
        f"- Companion structure figure: `{comp_png}`.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    ap.add_argument("--archived-e4-dir", type=Path, default=ARCHIVED_E4_DIR)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    data_dir = exp_dir / "data"
    fig_dir = exp_dir / "figures"

    qm_recs = [
        json.loads((data_dir / "thira_qm_receipts" / f"qm_task_{i:02d}.result.json").read_text(encoding="utf-8"))
        for i in range(2)
    ]
    arm_a_recs = [
        json.loads((data_dir / "thira_arm_a_receipts" / f"task_{i:02d}.result.json").read_text(encoding="utf-8"))
        for i in range(6)
    ]
    arm_b_recs = [
        json.loads((data_dir / "lemnos_arm_b_receipts" / f"task_{i:02d}.result.json").read_text(encoding="utf-8"))
        for i in range(6)
    ]

    # 1. all_gpu_runs_14.csv
    run_rows: list[dict[str, Any]] = []
    for qr in qm_recs:
        run_rows.append({
            "run_id": f"qm_task_{int(qr['task_id']):02d}",
            "workload": str(qr["kind"]),
            "host": str(qr["host"]),
            "wall_seconds": float(qr["wall_seconds"]),
            "gpu_hours": float(qr["gpu_hours"]),
            "run_verified_ok": 1,
        })
    for ar in arm_a_recs:
        run_rows.append({
            "run_id": f"arm_a_task_{int(ar['task_id']):02d}",
            "workload": "arm_a_27p5ns_spo_gcmc_md",
            "host": str(ar["host"]),
            "wall_seconds": float(ar["wall_seconds"]),
            "gpu_hours": float(ar["packed_gpu_hours"]),
            "run_verified_ok": 1,
        })
    for br in arm_b_recs:
        run_rows.append({
            "run_id": f"arm_b_task_{int(br['task_id']):02d}",
            "workload": "arm_b_25ns_lemnos_gb10_md",
            "host": str(br["host"]),
            "wall_seconds": float(br["wall_seconds"]),
            "gpu_hours": float(br["packed_gpu_hours"]),
            "run_verified_ok": 1,
        })
    write_csv(data_dir / "all_gpu_runs_14.csv", list(run_rows[0].keys()), run_rows)

    # 2. qm_displaced_controls_16.csv
    disp_rows = [d for qr in qm_recs for d in qr["displaced_controls"]]
    write_csv(data_dir / "qm_displaced_controls_16.csv", list(disp_rows[0].keys()), disp_rows)

    # 3. distance_ruler_validation_6.csv
    dist_rows = _build_distance_ruler_table(exp_dir)
    write_csv(data_dir / "distance_ruler_validation_6.csv", list(dist_rows[0].keys()), dist_rows)

    # Index QM pose energies by (kind, complex_id)
    mace_doc = next(q for q in qm_recs if q["kind"] == "qm_mace_polar")
    uma_doc = next(q for q in qm_recs if q["kind"] == "qm_uma")
    mace_by_cx = {str(p["complex_id"]): p for p in mace_doc["pose_energies"]}
    uma_by_cx = {str(p["complex_id"]): p for p in uma_doc["pose_energies"]}

    # 4. Per-isoform QM 4-pose tables (NEVER averaged across CRY1 and CRY2)
    def _build_qm_iso_table(iso: str, order_4: list[str]) -> list[dict[str, Any]]:
        out_q: list[dict[str, Any]] = []
        for cid in order_4:
            cx_id = f"{iso}_{cid}"
            mp = mace_by_cx[cx_id]
            up = uma_by_cx[cx_id]
            out_q.append({
                "compound_id": cid,
                "complex_id": cx_id,
                "isoform": iso,
                "structure_id": str(mp["structure_id"]),
                "is_crystal": int(mp["is_crystal"]),
                "n_heavy": int(mp["n_heavy"]),
                "lig_charge_e": int(mp["lig_charge_e"]),
                "n_waters_cutout": int(mp["n_waters_cutout"]),
                "mace_eint_wet_kcal": float(mp["eint_wet_kcal"]),
                "mace_eint_dry_kcal": float(mp["eint_dry_kcal"]),
                "mace_water_stab_kcal": float(mp["water_stabilization_kcal"]),
                "mace_sum_delta3_kcal": float(mp["sum_delta3_kcal"]),
                "uma_eint_wet_kcal": float(up["eint_wet_kcal"]),
                "uma_eint_dry_kcal": float(up["eint_dry_kcal"]),
                "uma_water_stab_kcal": float(up["water_stabilization_kcal"]),
                "uma_sum_delta3_kcal": float(up["sum_delta3_kcal"]),
            })
        return out_q

    cry1_qm_4 = _build_qm_iso_table("CRY1", QM_CRY1_ORDER_4)
    cry2_qm_4 = _build_qm_iso_table("CRY2", QM_CRY2_ORDER_4)
    write_csv(data_dir / "cry1_qm_poses_4.csv", list(cry1_qm_4[0].keys()), cry1_qm_4)
    write_csv(data_dir / "cry2_qm_poses_4.csv", list(cry2_qm_4[0].keys()), cry2_qm_4)

    # 5. Per-isoform N=3 minimax summary tables
    def _build_minimax_iso_3(iso: str) -> list[dict[str, Any]]:
        trp_col = "arm_a_trp399_chi1_sd_deg" if iso == "CRY1" else "arm_a_trp417_chi1_sd_deg"
        out_m: list[dict[str, Any]] = []
        for cid in MINIMAX_ORDER_3:
            cx_id = f"{iso}_{cid}"
            ar = next(r for r in arm_a_recs if r["complex_id"] == cx_id)
            br = next(r for r in arm_b_recs if r["complex_id"] == cx_id)
            mp = mace_by_cx[cx_id]
            up = uma_by_cx[cx_id]
            a_lig = float(ar["ligand_heavy_rmsd_A"])
            a_perm = float(ar["permuted_ligand_heavy_rmsd_A"])
            b_lig = float(br["ligand_heavy_rmsd_A"])
            a_wa = float(ar["w01_w02_anchor_occupancy"])
            b_wa = float(br["w01_w02_anchor_occupancy"])
            out_m.append({
                "compound_id": cid,
                "complex_id": cx_id,
                "isoform": iso,
                "structure_id": str(ar["structure_id"]),
                "pareto_rank": int(ar["pareto_rank"]),
                "n_heavy": int(mp["n_heavy"]),
                "lig_charge_e": int(mp["lig_charge_e"]),
                "arm_a_post_t0_waters": float(ar["post_t0_mean_waters"]),
                "arm_a_wa1_occ": float(ar["wa1_occupancy"]),
                "arm_a_wa2_occ": float(ar["wa2_occupancy"]),
                "arm_a_wa1_wa2_occ": a_wa,
                "arm_a_lig_rmsd_A": a_lig,
                "arm_a_lig_rmsd_half2_A": float(ar["ligand_heavy_rmsd_half2_A"]),
                "arm_a_perm_lig_rmsd_A": a_perm,
                "arm_a_vs_perm_lig_rmsd_margin_A": round(a_perm - a_lig, 4),
                "arm_a_pose_stability_margin_A": round(2.5 - a_lig, 4),
                "arm_a_pocket_ca_rmsd_A": float(ar["pocket_ca_rmsd_A"]),
                trp_col: float(ar["trp_lid_chi1_sd_deg"]),
                "arm_a_acceptance_pct": float(ar["acceptance_pct"]),
                "arm_b_host": str(br["host"]).split(".")[0].strip().lower(),
                "arm_b_spo_wa1_wa2_occ": b_wa,
                "arm_b_spo_lig_rmsd_A": b_lig,
                "arm_b_spo_lig_rmsd_half2_A": float(br["ligand_heavy_rmsd_half2_A"]),
                "arm_b_spo_pocket_ca_rmsd_A": float(br["pocket_ca_rmsd_A"]),
                "arm_b_spo_trp_sd_deg": float(br["trp_lid_chi1_sd_deg"]),
                "arm_a_minus_arm_b_spo_wa_occ": round(a_wa - b_wa, 4),
                "arm_a_minus_arm_b_spo_lig_rmsd_A": round(a_lig - b_lig, 4),
                "mace_eint_wet_kcal": float(mp["eint_wet_kcal"]),
                "uma_eint_wet_kcal": float(up["eint_wet_kcal"]),
                "mace_sum_delta3_kcal": float(mp["sum_delta3_kcal"]),
                "uma_sum_delta3_kcal": float(up["sum_delta3_kcal"]),
            })
        return out_m

    cry1_m3 = _build_minimax_iso_3("CRY1")
    cry2_m3 = _build_minimax_iso_3("CRY2")
    write_csv(data_dir / "cry1_minimax_summary_3.csv", list(cry1_m3[0].keys()), cry1_m3)
    write_csv(data_dir / "cry2_minimax_summary_3.csv", list(cry2_m3[0].keys()), cry2_m3)

    # 6. Per-isoform N=9 pooled cohorts (3 ACT21 minimax leads + 6 archived E4 compounds within same isoform)
    def _build_combined_9(iso: str, m3_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        e4_csv = args.archived_e4_dir.resolve() / "data" / f"{iso.lower()}_compound_summary_6.csv"
        e4_rows = list(csv.DictReader(e4_csv.open(newline="", encoding="utf-8")))
        comb: list[dict[str, Any]] = []
        for r in m3_rows:
            comb.append({
                "compound_id": r["compound_id"],
                "complex_id": r["complex_id"],
                "isoform": iso,
                "structure_id": r["structure_id"],
                "cohort_source": "act21_minimax_dual",
                "protocol_horizon": "27p5ns_gcmc_25ns_md",
                "arm_a_wa1_wa2_occ": r["arm_a_wa1_wa2_occ"],
                "arm_a_lig_rmsd_A": r["arm_a_lig_rmsd_A"],
                "arm_a_pose_stability_margin_A": r["arm_a_pose_stability_margin_A"],
                "arm_b_spo_wa1_wa2_occ": r["arm_b_spo_wa1_wa2_occ"],
                "arm_b_spo_lig_rmsd_A": r["arm_b_spo_lig_rmsd_A"],
                "arm_a_minus_arm_b_spo_wa_occ": r["arm_a_minus_arm_b_spo_wa_occ"],
                "arm_a_minus_arm_b_spo_lig_rmsd_A": r["arm_a_minus_arm_b_spo_lig_rmsd_A"],
                "arm_a_vs_perm_lig_rmsd_margin_A": r["arm_a_vs_perm_lig_rmsd_margin_A"],
            })
        for er in e4_rows:
            a_wa = float(er["arm_a_wa1_wa2_occ"])
            b_wa = float(er["arm_b_spo_wa1_wa2_occ"])
            a_lig = float(er["arm_a_lig_rmsd_A"])
            b_lig = float(er["arm_b_spo_lig_rmsd_A"])
            comb.append({
                "compound_id": er["compound_id"],
                "complex_id": er["complex_id"],
                "isoform": iso,
                "structure_id": er["structure_id"],
                "cohort_source": "e4_top6_assay",
                "protocol_horizon": "5p0ns_gcmc_5p0ns_md",
                "arm_a_wa1_wa2_occ": round(a_wa, 4),
                "arm_a_lig_rmsd_A": round(a_lig, 4),
                "arm_a_pose_stability_margin_A": round(float(er["arm_a_pose_stability_margin_A"]), 4),
                "arm_b_spo_wa1_wa2_occ": round(b_wa, 4),
                "arm_b_spo_lig_rmsd_A": round(b_lig, 4),
                "arm_a_minus_arm_b_spo_wa_occ": round(a_wa - b_wa, 4),
                "arm_a_minus_arm_b_spo_lig_rmsd_A": round(a_lig - b_lig, 4),
                "arm_a_vs_perm_lig_rmsd_margin_A": round(float(er["arm_a_vs_perm_lig_rmsd_margin_A"]), 4),
            })
        if len({r["compound_id"] for r in comb}) != 9:
            raise RuntimeError(f"Expected 9 distinct compound_ids in {iso} combined cohort")
        return comb

    cry1_c9 = _build_combined_9("CRY1", cry1_m3)
    cry2_c9 = _build_combined_9("CRY2", cry2_m3)
    write_csv(data_dir / "cry1_combined_9.csv", list(cry1_c9[0].keys()), cry1_c9)
    write_csv(data_dir / "cry2_combined_9.csv", list(cry2_c9[0].keys()), cry2_c9)

    _draw_isoform_quantitative_figure(
        isoform="CRY1",
        minimax_rows_3=cry1_m3,
        qm_rows_4=cry1_qm_4,
        out_png=fig_dir / "cry1_minimax_dual_27p5ns_and_qm.png",
        out_md=fig_dir / "cry1_minimax_dual_27p5ns_and_qm.commentary.md",
    )
    _draw_isoform_quantitative_figure(
        isoform="CRY2",
        minimax_rows_3=cry2_m3,
        qm_rows_4=cry2_qm_4,
        out_png=fig_dir / "cry2_minimax_dual_27p5ns_and_qm.png",
        out_md=fig_dir / "cry2_minimax_dual_27p5ns_and_qm.commentary.md",
    )
    print("OK: aggregated 14 ACT21 GPU receipts and drew CRY1 and CRY2 quantitative figures.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
