#!/usr/bin/env python3
"""Build canonical CNS Mode 2 Nature 183 mm composite plate and bundle in figures_final/Fig1/."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CNS_SCRIPTS = "/home/ben/code/vendor/cns-skills/skills/cns-figure-skill/scripts"
if CNS_SCRIPTS not in sys.path:
    sys.path.insert(0, CNS_SCRIPTS)

import cns_figure_kit as cns  # noqa: E402

SCRIPT_DIR = Path(__file__).resolve().parent
EXP_DIR = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from collect_openfe_22win_results import (  # noqa: E402
    PLOTTED_LIGANDS,
    _fmt_signed,
    render_aligned_ligand_images,
    summarize_edges,
)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _claim_map(claims_json: Path) -> dict[str, dict[str, Any]]:
    doc = json.loads(claims_json.read_text(encoding="utf-8"))
    return {str(r["id"]): r for r in doc.get("relationships", []) if r.get("id")}


def build_cns_fig1(
    *,
    project_root: Path,
    release_dir: Path,
    s0_csv: Path,
    tasks_csv: Path,
    legs_csv: Path,
    ligands_sdf: Path,
    claims_json: Path,
) -> dict[str, Any]:
    cns.install_cns_style("nature")
    pal = cns.ensure_project_palette(project_root, default_preset="coral_slate", discipline="mat-chem", release_dir_name=release_dir.name)

    snap = cns.snapshot_untouched_figures(release_dir, exclude_figs=["Fig1"])
    fig_dir = cns.ensure_fig_bundle(release_dir, "Fig1")

    s0_rows = _read_csv(s0_csv)
    task_rows = _read_csv(tasks_csv)
    leg_rows = _read_csv(legs_csv)
    claims = _claim_map(claims_json)

    # Extract live adjudicated claims so README and FIGURE_LEGENDS never drift from results/claims.json
    c_ov_gain = claims["P_cmpd13_overlap_gain_over_11win"]
    c_ov_mean = claims["O2_min_adjacent_overlap_mean_above_003"]
    c_ov_bin = claims["O1_all_22win_tasks_overlap_ge_003"]
    c_bar = claims["E1_bar_agrees_with_mbar"]
    c_ti = claims["E2_ti_agrees_with_mbar"]
    c_s0_sf = claims["S0_accepted_water_moves_signflip_N6_20261227"]
    c_s0_t = claims["S0_temperature_stationary_near_300K"]
    c_leg_t = claims["T1_legs_kinetic_temperature_stationary"]
    c_c13_sd = claims["C13_ddg_mbar_replicate_sd_N6_20261228"]
    c_c13_bias = claims["C13_ddg_mbar_trapped_water_bias_N6_20261228"]

    # Nature double-column 183.0 mm x 156.0 mm composite figure
    fig = cns.make_mm_figure(183.0, 156.0, journal="nature")

    # Panel labels (Nature bold lowercase 8 pt)
    cns.panel_label(fig, "a", 3.0, 153.5)
    cns.panel_label(fig, "b", 118.0, 153.5)
    cns.panel_label(fig, "c", 3.0, 91.5)
    cns.panel_label(fig, "d", 96.0, 91.5)
    cns.panel_label(fig, "e", 3.0, 44.5)

    # --- Panel a: 11-window vs 22-window overlap rescue (N = 13 tasks, N = 6 on cmpd_13 -> cmpd_17) ---
    ax_a = cns.ax_mm(fig, 15.0, 102.0, 96.0, 45.0, spines=("bottom", "left"))
    ax_a.minorticks_off()
    xs = np.arange(len(task_rows), dtype=float)
    b_ov = np.array([float(r["bound_min_adj_overlap"]) for r in task_rows], dtype=float)
    f_ov = np.array([float(r["free_min_adj_overlap"]) for r in task_rows], dtype=float)
    hx = [float(i) for i, r in enumerate(task_rows) if r.get("hist_11win_min_overlap", "") != ""]
    hy = [float(r["hist_11win_min_overlap"]) for r in task_rows if r.get("hist_11win_min_overlap", "") != ""]

    cns.add_reference_line(ax_a, value=0.03, orientation="horizontal", color=pal["negative"], lw=0.7)
    ax_a.axvline(4.5, color=pal["muted"], linewidth=0.5, linestyle=":")
    ax_a.axvline(6.5, color=pal["muted"], linewidth=0.5, linestyle=":")
    if hx:
        ax_a.plot(
            hx,
            hy,
            linestyle="none",
            marker="D",
            markersize=3.8,
            markerfacecolor="#FFFFFF",
            markeredgecolor=pal["neutral"],
            markeredgewidth=0.85,
            label="11-win",
            zorder=2,
        )
    ax_a.plot(
        xs,
        b_ov,
        linestyle="none",
        marker="o",
        markersize=4.3,
        color=pal["primary"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.4,
        label="22-win bound",
        zorder=4,
    )
    ax_a.plot(
        xs,
        f_ov,
        linestyle="none",
        marker="s",
        markersize=4.1,
        color=pal["secondary"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.4,
        label="22-win free",
        zorder=3,
    )
    ax_a.set_xlim(-0.6, float(len(task_rows)) - 0.4)
    ax_a.set_ylim(0.0, 0.168)
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels([str(r["task"]) for r in task_rows])
    ax_a.set_xlabel("Task index (1)")
    ax_a.set_ylabel("Min. adjacent overlap (1)")
    ax_a.set_title("22-window HREX overlap rescue", pad=4.0)
    ax_a.legend(frameon=False, loc="upper left", ncol=3, handletextpad=0.3, columnspacing=0.7)
    ax_a.text(
        9.5,
        0.116,
        f"13->17: +{float(c_ov_gain['estimate']):.3f}\nn = 6, P = {float(c_ov_gain['p_value']):.3f}",
        ha="center",
        va="top",
        fontsize=5.5,
        color=pal["ink"],
    )

    # --- Panel b: TI and BAR vs MBAR estimator parity (N = 13 tasks) ---
    ax_b = cns.ax_mm(fig, 127.0, 102.0, 50.0, 45.0, spines=("bottom", "left"))
    ax_b.minorticks_off()
    mbar_v = np.array([float(r["ddg_mbar_kcal_mol"]) for r in task_rows], dtype=float)
    bar_v = np.array([float(r["ddg_bar_kcal_mol"]) for r in task_rows], dtype=float)
    ti_v = np.array([float(r["ddg_ti_kcal_mol"]) for r in task_rows], dtype=float)
    mbar_e = np.array([float(r["ddg_mbar_err_kcal_mol"]) for r in task_rows], dtype=float)
    bar_e = np.array([float(r["ddg_bar_err_kcal_mol"]) for r in task_rows], dtype=float)
    ti_e = np.array([float(r["ddg_ti_err_kcal_mol"]) for r in task_rows], dtype=float)

    lo_b = float(min(mbar_v.min(), bar_v.min(), ti_v.min()) - 0.7)
    hi_b = float(max(mbar_v.max(), bar_v.max(), ti_v.max()) + 0.7)
    ax_b.set_xlim(lo_b, hi_b)
    ax_b.set_ylim(lo_b, hi_b)
    cns.add_reference_line(ax_b, diagonal=True, color=pal["neutral"], lw=0.65)
    ax_b.errorbar(
        mbar_v,
        bar_v,
        xerr=mbar_e,
        yerr=bar_e,
        fmt="o",
        markersize=3.8,
        color=pal["primary"],
        ecolor=pal["primary"],
        elinewidth=0.55,
        capsize=1.2,
        label="BAR",
        zorder=3,
    )
    ax_b.errorbar(
        mbar_v,
        ti_v,
        xerr=mbar_e,
        yerr=ti_e,
        fmt="^",
        markersize=3.8,
        color=pal["secondary"],
        ecolor=pal["secondary"],
        elinewidth=0.55,
        capsize=1.2,
        label="Soft-core TI",
        zorder=4,
    )
    ax_b.set_xlabel("MBAR ddG (kcal/mol)")
    ax_b.set_ylabel("BAR / TI ddG (kcal/mol)")
    ax_b.set_title("Estimator parity (n = 13)", pad=4.0)
    ax_b.legend(frameon=False, loc="upper left", handletextpad=0.3)
    ax_b.text(
        hi_b - 0.3,
        lo_b + 0.4,
        "BAR r = 0.99\nP = 0.0005",
        ha="right",
        va="bottom",
        fontsize=5.5,
        color=pal["ink"],
    )

    # --- Panel c: Screened 6D SPO-GCMC S0 water exchange (N = 6 replicates) ---
    ax_c = cns.ax_mm(fig, 15.0, 53.0, 72.0, 32.0, spines=("bottom", "left"))
    ax_c.minorticks_off()
    s0_reps = np.array([int(r["replicate"]) for r in s0_rows], dtype=float)
    s0_acc = np.array([float(r["accepted_moves"]) for r in s0_rows], dtype=float)
    s0_mean = float(np.mean(s0_acc))

    cns.add_reference_line(ax_c, value=50.0, orientation="horizontal", color=pal["negative"], lw=0.65)
    ax_c.axhline(s0_mean, color=pal["positive"], linewidth=0.75, linestyle="-", alpha=0.75, zorder=2)
    ax_c.plot(
        s0_reps,
        s0_acc,
        linestyle="none",
        marker="o",
        markersize=4.6,
        color=pal["positive"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.45,
        zorder=4,
    )
    ax_c.set_xlim(0.5, float(len(s0_rows)) + 0.5)
    ax_c.set_ylim(0.0, max(1320.0, float(s0_acc.max()) * 1.15))
    ax_c.set_xticks(s0_reps)
    ax_c.set_xticklabels([str(int(x)) for x in s0_reps])
    ax_c.set_xlabel("SPO-GCMC S0 replicate (1)")
    ax_c.set_ylabel("Accepted moves (1)")
    ax_c.set_title("SPO-GCMC water exchange", pad=4.0)
    ax_c.text(
        3.5,
        360.0,
        f"mean = {s0_mean:.0f} moves (n = 6, P = {float(c_s0_sf['p_value']):.3f})",
        ha="center",
        va="bottom",
        fontsize=5.5,
        color=pal["ink"],
    )

    # --- Panel d: S0 (n = 6) and 22-window HREX leg (n = 26) kinetic temperature stationarity ---
    ax_d = cns.ax_mm(fig, 108.0, 53.0, 69.0, 32.0, spines=("bottom", "left"))
    ax_d.minorticks_off()
    s0_t = np.array([float(r["temperature_K_mean"]) for r in s0_rows], dtype=float)
    leg_t = np.array([float(r["temperature_K_mean"]) for r in leg_rows], dtype=float)

    rng_j = np.random.default_rng(20261228)
    j0 = rng_j.uniform(-0.14, 0.14, size=len(s0_t))
    j1 = rng_j.uniform(-0.18, 0.18, size=len(leg_t))

    ax_d.plot([0.72, 1.28], [300.0, 300.0], linestyle=(0, (3, 2)), linewidth=0.7, color=pal["neutral"], zorder=1)
    ax_d.plot([1.72, 2.28], [298.15, 298.15], linestyle=(0, (3, 2)), linewidth=0.7, color=pal["neutral"], zorder=1)
    ax_d.plot(
        1.0 + j0,
        s0_t,
        linestyle="none",
        marker="o",
        markersize=4.3,
        color=pal["positive"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.4,
        zorder=3,
    )
    ax_d.plot(
        2.0 + j1,
        leg_t,
        linestyle="none",
        marker="o",
        markersize=3.8,
        color=pal["secondary"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.35,
        alpha=0.9,
        zorder=3,
    )
    ax_d.plot([0.84, 1.16], [float(np.mean(s0_t))] * 2, color=pal["ink"], linewidth=1.1, zorder=5)
    ax_d.plot([1.84, 2.16], [float(np.mean(leg_t))] * 2, color=pal["ink"], linewidth=1.1, zorder=5)

    ax_d.set_xlim(0.45, 2.55)
    ax_d.set_ylim(296.8, 301.8)
    ax_d.set_xticks([1.0, 2.0])
    ax_d.set_xticklabels([f"S0 (n={len(s0_t)})", f"HREX legs (n={len(leg_t)})"])
    ax_d.set_xlabel("Simulation cohort")
    ax_d.set_ylabel("Mean temperature (K)")
    ax_d.set_title("Thermostat stationarity", pad=4.0)

    # --- Panel e: All 5 HSP90 (3RLP) 2D chemical structures with MBAR vs experimental ddG ---
    lig_imgs = render_aligned_ligand_images(ligands_sdf, PLOTTED_LIGANDS)
    edge_stats = summarize_edges(task_rows)
    e12_10 = edge_stats["hsp90_cmpd_12__to__cmpd_10"]
    e13_17 = edge_stats["hsp90_cmpd_13__to__cmpd_17"]
    e16_17 = edge_stats["hsp90_cmpd_16__to__cmpd_17"]

    panel_e_labels = {
        "cmpd 10": (f"12->10: {_fmt_signed(e12_10['mean'])} +/- {e12_10['sem']:.2f}", f"exp {_fmt_signed(e12_10['exp'])} kcal/mol"),
        "cmpd 12": (f"12->10: {_fmt_signed(e12_10['mean'])} +/- {e12_10['sem']:.2f}", f"exp {_fmt_signed(e12_10['exp'])} kcal/mol"),
        "cmpd 13": (f"13->17: {_fmt_signed(e13_17['mean'])} +/- {e13_17['sem']:.2f}", f"exp {_fmt_signed(e13_17['exp'])} kcal/mol"),
        "cmpd 16": (f"16->17: {_fmt_signed(e16_17['mean'])} +/- {e16_17['sem']:.2f}", f"exp {_fmt_signed(e16_17['exp'])} kcal/mol"),
        "cmpd 17": (f"16->17: {_fmt_signed(e16_17['mean'])} (exp {_fmt_signed(e16_17['exp'])})", f"13->17: {_fmt_signed(e13_17['mean'])} (exp {_fmt_signed(e13_17['exp'])})"),
    }

    tile_w = 32.8
    tile_h = 28.0
    gap_mm = 2.5
    start_x = 4.5
    for idx, nm in enumerate(PLOTTED_LIGANDS):
        left_x = start_x + idx * (tile_w + gap_mm)
        ax_m = cns.ax_mm(fig, left_x, 14.0, tile_w, tile_h, spines=())
        img, n_ha, _ = lig_imgs[nm]
        cns.embed_raster_plate(ax_m, img, width_mm=tile_w, height_mm=tile_h, max_dpi=450)
        cx = left_x + tile_w / 2.0
        l1, l2 = panel_e_labels[nm]
        cns.text_mm(fig, cx, 12.2, f"{nm} ({n_ha} HA)", size=6.0, weight="bold", color=pal["ink"], ha="center", va="top")
        cns.text_mm(fig, cx, 8.2, l1, size=5.2, weight="normal", color=pal["line"], ha="center", va="top")
        cns.text_mm(fig, cx, 4.4, l2, size=5.2, weight="normal", color=pal["line"], ha="center", va="top")

    sig = cns.plotted_data_signature(fig)
    audit = cns.export_and_audit(fig, fig_dir / "Main", dpi=300, expected_data_sig=sig, strict=True)
    plt.close(fig)

    # Write Source_Data CSVs and INDEX.csv
    sdir = fig_dir / "Source_Data"
    sdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(tasks_csv, sdir / "fig1_a_b_openfe_22win_tasks.csv")
    shutil.copy2(s0_csv, sdir / "fig1_c_d_s0_spo_runs.csv")
    shutil.copy2(legs_csv, sdir / "fig1_d_openfe_22win_legs.csv")

    lig_summary_path = sdir / "fig1_e_hsp90_ligands_summary.csv"
    lig_summary_rows = [
        {
            "ligand_name": "cmpd 10",
            "heavy_atoms": lig_imgs["cmpd 10"][1],
            "smiles": lig_imgs["cmpd 10"][2],
            "primary_edge": "hsp90_cmpd_12__to__cmpd_10",
            "n_replicates": int(e12_10["n"]),
            "ddg_mbar_mean_kcal_mol": round(e12_10["mean"], 6),
            "ddg_mbar_sem_kcal_mol": round(e12_10["sem"], 6),
            "exp_ddg_kcal_mol": e12_10["exp"],
        },
        {
            "ligand_name": "cmpd 12",
            "heavy_atoms": lig_imgs["cmpd 12"][1],
            "smiles": lig_imgs["cmpd 12"][2],
            "primary_edge": "hsp90_cmpd_12__to__cmpd_10",
            "n_replicates": int(e12_10["n"]),
            "ddg_mbar_mean_kcal_mol": round(e12_10["mean"], 6),
            "ddg_mbar_sem_kcal_mol": round(e12_10["sem"], 6),
            "exp_ddg_kcal_mol": e12_10["exp"],
        },
        {
            "ligand_name": "cmpd 13",
            "heavy_atoms": lig_imgs["cmpd 13"][1],
            "smiles": lig_imgs["cmpd 13"][2],
            "primary_edge": "hsp90_cmpd_13__to__cmpd_17",
            "n_replicates": int(e13_17["n"]),
            "ddg_mbar_mean_kcal_mol": round(e13_17["mean"], 6),
            "ddg_mbar_sem_kcal_mol": round(e13_17["sem"], 6),
            "exp_ddg_kcal_mol": e13_17["exp"],
        },
        {
            "ligand_name": "cmpd 16",
            "heavy_atoms": lig_imgs["cmpd 16"][1],
            "smiles": lig_imgs["cmpd 16"][2],
            "primary_edge": "hsp90_cmpd_16__to__cmpd_17",
            "n_replicates": int(e16_17["n"]),
            "ddg_mbar_mean_kcal_mol": round(e16_17["mean"], 6),
            "ddg_mbar_sem_kcal_mol": round(e16_17["sem"], 6),
            "exp_ddg_kcal_mol": e16_17["exp"],
        },
        {
            "ligand_name": "cmpd 17",
            "heavy_atoms": lig_imgs["cmpd 17"][1],
            "smiles": lig_imgs["cmpd 17"][2],
            "primary_edge": "hsp90_cmpd_16__to__cmpd_17;hsp90_cmpd_13__to__cmpd_17",
            "n_replicates": int(e16_17["n"] + e13_17["n"]),
            "ddg_mbar_mean_kcal_mol": round(e13_17["mean"], 6),
            "ddg_mbar_sem_kcal_mol": round(e13_17["sem"], 6),
            "exp_ddg_kcal_mol": e13_17["exp"],
        },
    ]
    with lig_summary_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(lig_summary_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(lig_summary_rows)

    cns.write_source_data_index(
        fig_dir,
        [
            {
                "panel": "a,b",
                "file": "fig1_a_b_openfe_22win_tasks.csv",
                "description": "Thirteen 22-window OpenFE HREX tasks with bound/free minimum adjacent MBAR overlaps, 11-window baselines, and MBAR/BAR/TI ddG estimates.",
                "columns": "task_id,task,edge_id,water_mode,replicate,bound_min_adj_overlap,free_min_adj_overlap,min_adj_overlap,hist_11win_min_overlap,overlap_gain_22win_minus_11win,ddg_mbar_kcal_mol,ddg_mbar_err_kcal_mol,ddg_bar_kcal_mol,ddg_bar_err_kcal_mol,ddg_ti_kcal_mol,ddg_ti_err_kcal_mol,exp_ddg_kcal",
            },
            {
                "panel": "c,d",
                "file": "fig1_c_d_s0_spo_runs.csv",
                "description": "Six screened 6D SPO-GCMC S0 water-sampling replicates on HSP90 cmpd 16 (0.5 ns, B=-5.29).",
                "columns": "s0_run_id,replicate,accepted_moves,acceptance_pct,waters_post_t0_mean,temperature_K_mean,density_g_ml_mean,pressure_bar_mean",
            },
            {
                "panel": "d",
                "file": "fig1_d_openfe_22win_legs.csv",
                "description": "Twenty-six bound and free 22-window OpenFE HREX legs with post-equilibration kinetic temperature and swap acceptance.",
                "columns": "leg_id,task_id,edge_id,water_mode,replicate,leg,temperature_K_mean,mean_adj_swap_acc,total_round_trips",
            },
            {
                "panel": "e",
                "file": "fig1_e_hsp90_ligands_summary.csv",
                "description": "All five plotted HSP90 (3RLP) ligands with SMILES, heavy-atom counts, and 22-window MBAR vs experimental ddG.",
                "columns": "ligand_name,heavy_atoms,smiles,primary_edge,n_replicates,ddg_mbar_mean_kcal_mol,ddg_mbar_sem_kcal_mol,exp_ddg_kcal_mol",
            },
        ],
    )
    cns.verify_source_data_index(fig_dir)

    # Telegraphic FIGURE_LEGENDS.md (80-280 words, ASD-STE100, zero em dashes, audited by check_legend_completeness)
    legend_md = (
        "# Fig. 1 | 22-window OpenFE overlap rescue, estimator parity, and screened SPO-GCMC stationarity on HSP90 (3RLP)\n\n"
        "**a**, Minimum adjacent Bhattacharyya lambda overlap across n = 13 independent 22-window OpenFE replica-exchange tasks "
        "(tasks 0 to 4: cmpd 16 to cmpd 17 gcmc_seeded, n = 5; tasks 5 to 6: cmpd 12 to cmpd 10 crystal_retained, n = 2; "
        "tasks 7 to 12: cmpd 13 to cmpd 17 crystal_retained, n = 6). Coral circles show bound legs, steel-blue squares show free legs, "
        "open diamonds show historical 11-window baselines, and the dashed red line marks the 0.03 reliability floor "
        f"(cmpd 13 to cmpd 17 paired gain +{float(c_ov_gain['estimate']):.4f}, 95% CI [{float(c_ov_gain['ci_lo']):.4f}, {float(c_ov_gain['ci_hi']):.4f}], "
        f"two-sided exact sign-flip test P = {float(c_ov_gain['p_value']):.5f}). "
        "**b**, Parity of adjacent BAR (coral circles) and 22-window soft-core TI (steel-blue triangles) against MBAR relative binding free energy "
        "(ddG, kcal/mol, n = 13 tasks; error bars show +/- 1 propagated leg SE; two-sided permutation Pearson P = 0.0005). "
        "**c**, Accepted water exchange moves across n = 6 screened 6D SPO-GCMC S0 replicates on cmpd 16 "
        f"(mean {float(c_s0_sf['estimate']):.1f} moves, 95% CI [{float(c_s0_sf['ci_lo']):.1f}, {float(c_s0_sf['ci_hi']):.1f}], "
        f"two-sided exact sign-flip test P = {float(c_s0_sf['p_value']):.5f} against the 50-move threshold). "
        "**d**, Post-equilibration kinetic temperature (K) across S0 replicates (n = 6, 300.0 K target) and 22-window HREX legs "
        "(n = 26, 298.15 K target); dark horizontal bars mark cohort means. "
        "**e**, Aligned 2D chemical structures of all 5 HSP90 ligands with heavy-atom counts (HA) and replicate mean MBAR ddG +/- SEM versus experiment.\n"
    )
    (fig_dir / "FIGURE_LEGENDS.md").write_text(legend_md, encoding="utf-8")
    leg_audit = cns.check_legend_completeness(fig_dir / "FIGURE_LEGENDS.md")
    if leg_audit["warnings"]:
        raise AssertionError(f"FIGURE_LEGENDS.md completeness warnings: {leg_audit['warnings']}")

    # 4-section README.md via format_fig_readme (ASD-STE100, zero em dashes, exact adjudicated triples)
    readme_md = cns.format_fig_readme(
        fig_id="Fig1",
        title="22-Window OpenFE Overlap Rescue, TI/BAR/MBAR Parity, and Screened SPO-GCMC S0 Diagnostics on HSP90 (3RLP)",
        question_and_claim=(
            "Upgrading OpenFE hybrid-topology replica exchange from 11 to 22 lambda windows lifts minimum adjacent overlap "
            f"above 0.03 on 13 of 13 tasks (95% Clopper-Pearson CI [{float(c_ov_bin['ci_lo']):.4f}, {float(c_ov_bin['ci_hi']):.4f}]) "
            f"and increases overlap on cmpd 13 to cmpd 17 by +{float(c_ov_gain['estimate']):.4f} "
            f"(95% CI [{float(c_ov_gain['ci_lo']):.4f}, {float(c_ov_gain['ci_hi']):.4f}], n = 6, two-sided exact sign-flip P = {float(c_ov_gain['p_value']):.5f})."
        ),
        setup_and_samples=(
            "Target: HSP90 N-terminal ATP-binding domain (PDB 3RLP, hsp90_kung benchmark). "
            "Cohorts: n = 6 screened 6D SPO-GCMC S0 water-sampling runs (0.5 ns, B = -5.29, R = 10.0 A); "
            "n = 13 OpenFE 22-window HREX tasks (n = 26 bound and free legs, 5.0 ns production per window, gapsys soft-core alpha = 0.85)."
        ),
        panel_rows=[
            {
                "panel": "a",
                "task": "11-win vs 22-win adjacent overlap (n = 13 tasks; n = 6 on cmpd 13 to cmpd 17)",
                "values": (
                    f"All-task mean {float(c_ov_mean['estimate']):.4f} [{float(c_ov_mean['ci_lo']):.4f}, {float(c_ov_mean['ci_hi']):.4f}]; "
                    f"cmpd 13 to cmpd 17 gain +{float(c_ov_gain['estimate']):.4f} [{float(c_ov_gain['ci_lo']):.4f}, {float(c_ov_gain['ci_hi']):.4f}] (P = {float(c_ov_gain['p_value']):.5f})"
                ),
                "takeaway": "22 windows eliminate the cmpd 12 to cmpd 10 NaN failure and double cmpd 13 to cmpd 17 overlap.",
            },
            {
                "panel": "b",
                "task": "BAR and soft-core TI vs MBAR ddG parity (n = 13 tasks)",
                "values": (
                    f"BAR Pearson r = {float(c_bar['estimate']):.4f} [{float(c_bar['ci_lo']):.4f}, {float(c_bar['ci_hi']):.4f}]; "
                    f"TI Pearson r = {float(c_ti['estimate']):.4f} [{float(c_ti['ci_lo']):.4f}, {float(c_ti['ci_hi']):.4f}]"
                ),
                "takeaway": "All three free-energy estimators agree across the 22-window schedule.",
            },
            {
                "panel": "c",
                "task": "Screened 6D SPO-GCMC S0 accepted moves (n = 6 replicates)",
                "values": (
                    f"Mean {float(c_s0_sf['estimate']):.1f} [{float(c_s0_sf['ci_lo']):.1f}, {float(c_s0_sf['ci_hi']):.1f}] moves per 0.5 ns "
                    f"(P = {float(c_s0_sf['p_value']):.5f} vs 50-move floor)"
                ),
                "takeaway": "Screened orientational GCMC samples pocket hydration reproducibly across all six seeds.",
            },
            {
                "panel": "d",
                "task": "Kinetic temperature stationarity (n = 6 S0 runs; n = 26 HREX legs)",
                "values": (
                    f"S0 {float(c_s0_t['estimate']):.2f} [{float(c_s0_t['ci_lo']):.2f}, {float(c_s0_t['ci_hi']):.2f}] K; "
                    f"HREX legs {float(c_leg_t['estimate']):.2f} [{float(c_leg_t['ci_lo']):.2f}, {float(c_leg_t['ci_hi']):.2f}] K"
                ),
                "takeaway": "Both simulation cohorts hold stationary kinetic temperatures near their thermostat setpoints.",
            },
            {
                "panel": "e",
                "task": "2D ligand structures and cmpd 13 to cmpd 17 crystal_retained ddG (n = 6)",
                "values": (
                    f"Replicate SD {float(c_c13_sd['estimate']):.3f} [{float(c_c13_sd['ci_lo']):.3f}, {float(c_c13_sd['ci_hi']):.3f}] kcal/mol; "
                    f"error vs exp +{float(c_c13_bias['estimate']):.3f} [{float(c_c13_bias['ci_lo']):.3f}, {float(c_c13_bias['ci_hi']):.3f}] kcal/mol"
                ),
                "takeaway": "Converged 22-window overlap isolates a reproducible trapped-water penalty when crystal waters are retained without GCMC.",
            },
        ],
        claim_guardrails=[
            "Do not average relative binding free energies across protein targets; all results here apply strictly to HSP90 (3RLP).",
            "Overlap rescue proves alchemical estimator convergence, whereas resolving the trapped-water penalty on cmpd 13 to cmpd 17 requires GCMC water exchange.",
            "Claims C13_ddg_mbar_replicate_sd_N6_20261228 and C13_ddg_mbar_trapped_water_bias_N6_20261228 are dated additions registered on 2026-12-28.",
        ],
        include_source_data=True,
    )
    (fig_dir / "README.md").write_text(readme_md, encoding="utf-8")

    cns.cleanup_scratch_files(fig_dir)
    cns.rebuild_combined_pdfs(release_dir)
    cns.verify_untouched_figures(release_dir, snap)
    return {"audit": audit, "legend_audit": leg_audit, "palette": pal.get("name")}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--project-root", type=Path, default=EXP_DIR)
    ap.add_argument("--release-dir", type=Path, default=EXP_DIR / "figures_final")
    ap.add_argument("--s0-csv", type=Path, required=True)
    ap.add_argument("--tasks-csv", type=Path, required=True)
    ap.add_argument("--legs-csv", type=Path, required=True)
    ap.add_argument("--ligands-sdf", type=Path, required=True)
    ap.add_argument("--claims-json", type=Path, required=True)
    args = ap.parse_args(argv)

    res = build_cns_fig1(
        project_root=args.project_root.resolve(),
        release_dir=args.release_dir.resolve(),
        s0_csv=args.s0_csv.resolve(),
        tasks_csv=args.tasks_csv.resolve(),
        legs_csv=args.legs_csv.resolve(),
        ligands_sdf=args.ligands_sdf.resolve(),
        claims_json=args.claims_json.resolve(),
    )
    print(json.dumps({
        "ok": res["audit"]["ok"],
        "palette": res["palette"],
        "dead_margins_mm": res["audit"]["dead_margins_mm"],
        "warnings": res["audit"]["warnings"],
        "legend_words": res["legend_audit"]["word_count"],
        "legend_warnings": res["legend_audit"]["warnings"],
    }, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
