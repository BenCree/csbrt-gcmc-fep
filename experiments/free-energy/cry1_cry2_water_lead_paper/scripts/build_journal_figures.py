#!/usr/bin/env python3
"""Render cohesive LaTeX-typeset matplotlib figures (F2..F7, SF1..SF8) and exact summary SD statistics
for cry1_cry2_water_lead_paper directly from adjudicated upstream CSVs and verified 3D structures.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import subprocess
import tempfile
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle, Wedge
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

EXP = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy")
VER = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures")
PYMOL_BIN = Path("/home/ben/miniforge3/envs/posex/bin/pymol")
REF_CRY1_PDB = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/protein_prep/outputs/recfinal_7dli_water_loopmodelled.pdb")
REF_CRY2_PDB = Path("/home/ben/code/projects/targets/cry1/cry_nanocarbon/docked/cry2/7v8z/recfinal_7V8Z.pdb")

# Unified Okabe-Ito / Nature colourblind-safe journal palette across all figures
PAL = {
    "cry1": "#0072B2",      # Deep blue: CRY1 / Crystal-retained
    "cry2": "#D55E00",      # Vermilion: CRY2 / Labile water
    "spo": "#009E73",       # Bluish green: SPO-GCMC / GCMC-seeded
    "dry": "#64748B",       # Slate grey: Dry-solvated / Uniform baseline
    "polar": "#CC79A7",     # Reddish purple: Polarizable bridging / Cavity-only
    "gold": "#E69F00",      # Amber gold: Dual-isoform / Highlight
    "ink": "#111827",
}


def configure_latex() -> None:
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 7.5,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.8,
        "axes.linewidth": 0.75,
        "xtick.major.width": 0.70,
        "ytick.major.width": 0.70,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
    })


def clean_ax(ax, *, keep_bottom: bool = True, keep_left: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(keep_bottom)
    ax.spines["left"].set_visible(keep_left)
    ax.grid(False)
    ax.minorticks_off()


def panel_tag(ax, letter: str, x: float = -0.14, y: float = 1.07) -> None:
    ax.text(x, y, rf"\textbf{{\textsf{{{letter}}}}}", transform=ax.transAxes,
            fontsize=9.5, va="top", ha="left", color="black")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def mean_sd(vals: list[float]) -> tuple[float, float]:
    arr = np.asarray(vals, dtype=float)
    m = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if arr.size > 1 else 0.0
    return m, sd


def pearson_r2(x: list[float], y: list[float]) -> tuple[float, float]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    if xa.size < 2 or np.std(xa) == 0 or np.std(ya) == 0:
        return 0.0, 0.0
    r = float(np.corrcoef(xa, ya)[0, 1])
    return r, float(r * r)


def rdkit_mol_image(smiles: str, width: int = 440, height: int = 260) -> np.ndarray:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    mol2d = Chem.RemoveHs(Chem.Mol(mol))
    AllChem.Compute2DCoords(mol2d)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.0
    opts.padding = 0.06
    drawer.DrawMolecule(mol2d)
    drawer.FinishDrawing()
    im = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")
    return np.asarray(im)


def load_smiles_map() -> dict[str, str]:
    lookup: dict[str, str] = {}
    candidates = [
        EXP / "cry1_cry2_itbm_water_leads/data/polar_fad_dock_staging/polar_itbm_candidates.csv",
        Path("/home/ben/code/projects/targets/cry1_fad/experiments/cry12_itbm_cross_isoform_ranking/data/itbm_34447_ranked_by_cry1.csv"),
    ]
    for cp in candidates:
        if cp.is_file():
            for row in read_csv(cp):
                cid = (row.get("compound_id") or "").strip()
                smi = (row.get("smiles") or "").strip()
                if cid and smi and cid not in lookup:
                    lookup[cid] = smi
    return lookup


def run_pymol_ray(pml_script: str, width: int = 1100, height: int = 820) -> np.ndarray | None:
    if not PYMOL_BIN.is_file():
        return None
    with tempfile.TemporaryDirectory(prefix="wlp_pymol_") as td:
        td_p = Path(td)
        out_png = td_p / "scene.png"
        pml_p = td_p / "scene.pml"
        full_pml = (
            "bg_color white\n"
            "set ray_opaque_background, 1\n"
            "set orthoscopic, 1\n"
            "set antialias, 2\n"
            "set ray_trace_mode, 1\n"
            "set ray_shadows, 0\n"
            "set specular, 0.25\n"
            + pml_script
            + f"\nray {width}, {height}\npng {out_png}, dpi=300\nquit\n"
        )
        pml_p.write_text(full_pml, encoding="utf-8")
        res = subprocess.run([str(PYMOL_BIN), "-cq", str(pml_p)], capture_output=True, text=True, check=False)
        if res.returncode == 0 and out_png.is_file():
            return np.asarray(Image.open(out_png).convert("RGB"))
    return None


def compute_all_summary_stats() -> dict[str, Any]:
    """Compute exact sample means, SDs, RMSEs, and R^2 values from upstream adjudicated CSVs."""
    dewet = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_dewet.csv")
    edges = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_edges.csv")
    endw = read_csv(EXP / "hsp90_3rlp_end_water_check/data/stage2_end_waters_tasks.csv")
    ev71 = read_csv(EXP / "ev71_standard_accuracy/data/ligands.csv")
    c1_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv")
    c2_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
    cuda8 = read_csv(EXP / "cavity_dipole_loch_cry_acceptance/data/cry2_7v8z_cuda_pme_8.csv")
    hsp_net = read_csv(EXP / "permeable_vs_restrained_water_network/data/target_hsp90_network_pair.csv")
    taf_grv = read_csv(EXP / "permeable_vs_restrained_water_network/data/target_taf12_5i1q_groove.csv")
    thr_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_thrombin_2zff_s1.csv")
    ev_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_ev71_2a_hs001.csv")
    s2_c1 = read_csv(EXP / "cry1_cry2_fad_gci_titrations/data/subexp_2d_cry1_sites_8.csv")
    s2_c2 = read_csv(EXP / "cry1_cry2_fad_gci_titrations/data/subexp_2d_cry2_sites_8.csv")
    champ24 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/champion_gcmc_24_runs.csv")
    bed13 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry1_13crystal_per_structure_benchmark.csv")
    ver24 = read_csv(VER / "data/verified_structures_24.csv")
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    e2_c1_apo = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry1_apo_6kx4_sites_8.csv")
    e2_c2_apo = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry2_apo_4i6e_sites_8.csv")
    e2_c2_7ej9 = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry2_holo_7ej9_sites_8.csv")
    e3_pc = read_csv(EXP / "cry1_cry2_packing_ablation_and_cry2_bench/data/cry1_13crystal_ablation_per_crystal.csv")
    e4_c1 = read_csv(EXP / "cry1_cry2_top6_assay_leads_spo_md/data/cry1_compound_summary_6.csv")
    e4_c2 = read_csv(EXP / "cry1_cry2_top6_assay_leads_spo_md/data/cry2_compound_summary_6.csv")
    e5_c1 = read_csv(EXP / "polarizable_vs_fixedcharge_threebody_bench/data/cry1_threebody_bench.csv")
    e5_c2 = read_csv(EXP / "polarizable_vs_fixedcharge_threebody_bench/data/cry2_threebody_bench.csv")
    e6_hys = read_csv(EXP / "ev71_spo_bidirectional_hysteresis_closure/data/e6_paired_ev71_spo_vs_uniform_8.csv")

    dewet_err_dry = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet]
    dewet_err_cry = [abs(float(r["crystal_retained_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet]
    dewet_err_gcm = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet]
    dewet_diff = [g - d for g, d in zip(dewet_err_gcm, dewet_err_dry)]

    all_err_dry = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    all_err_cry = [abs(float(r["crystal_retained_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    all_err_gcm = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    all_diff = [g - d for g, d in zip(all_err_gcm, all_err_dry)]
    edge_rescues = sorted(
        [(r["edge_id"], abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"]))
          - abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"]))) for r in edges],
        key=lambda x: -x[1],
    )
    dewet_rescues = sorted(
        [(r["edge_id"], abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"]))
          - abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"]))) for r in dewet],
        key=lambda x: -x[1],
    )

    endw_by_mode: dict[str, dict[str, float]] = {}
    for mode in ("unseeded_dry", "crystal_retained", "gcmc_seeded"):
        sub = [r for r in endw if r["water_mode"] == mode]
        st = [float(r["n_triad_start_4a"]) for r in sub]
        # Endpoint average across first (lambda=0) and last (lambda=1) states after 6.0 ns
        en = [0.5 * (float(r["n_triad_end_state0_4a"]) + float(r["n_triad_end_state1_4a"])) for r in sub]
        blk = [float(r["min_bulk_shifted_waters_end_4a"]) for r in sub]
        endw_by_mode[mode] = {
            "start_mean": round(mean_sd(st)[0], 2),
            "start_sd": round(mean_sd(st)[1], 2),
            "end_mean": round(mean_sd(en)[0], 2),
            "end_sd": round(mean_sd(en)[1], 2),
            "bulk_mean": round(mean_sd(blk)[0], 2),
            "bulk_sd": round(mean_sd(blk)[1], 2),
        }

    ev_exp = [float(r["dg_exp_kcal_mol"]) for r in ev71]
    ev_r1 = [float(r["fep_rep1_dg_kcal_mol"]) for r in ev71]
    ev_r2 = [float(r["fep_rep2_dg_kcal_mol"]) for r in ev71]
    ev_r3 = [float(r["fep_rep3_dg_kcal_mol"]) for r in ev71]
    ev_pool = [float(r["fep_pooled_dg_kcal_mol"]) for r in ev71]
    ev_rowan = [float(r["rowan_docking_am1bcc_0local_dg_kcal_mol"]) for r in ev71]

    c1_b_con = [float(r["mean_b_factor_A2"]) for r in c1_sites if int(r["non_labile"]) == 1]
    c1_b_lab = [float(r["mean_b_factor_A2"]) for r in c1_sites if int(r["non_labile"]) == 0]
    c2_b_con = [float(r["mean_b_factor_A2"]) for r in c2_sites if int(r["non_labile"]) == 1]
    c2_b_lab = [float(r["mean_b_factor_A2"]) for r in c2_sites if int(r["non_labile"]) == 0]
    c1_bn_con = [float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 1]
    c1_bn_lab = [float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 0]
    c2_bn_con = [float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 1]
    c2_bn_lab = [float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 0]

    c1_champ = [r for r in champ24 if r["isoform"] == "CRY1"]
    c2_champ = [r for r in champ24 if r["isoform"] == "CRY2"]

    return {
        "hsp90": {
            "dewet_dry_mae": round(mean_sd(dewet_err_dry)[0], 2),
            "dewet_dry_sd": round(mean_sd(dewet_err_dry)[1], 2),
            "dewet_dry_rmse": round(float(np.sqrt(np.mean(np.square(dewet_err_dry)))), 2),
            "dewet_cryst_mae": round(mean_sd(dewet_err_cry)[0], 2),
            "dewet_cryst_sd": round(mean_sd(dewet_err_cry)[1], 2),
            "dewet_cryst_rmse": round(float(np.sqrt(np.mean(np.square(dewet_err_cry)))), 2),
            "dewet_gcmc_mae": round(mean_sd(dewet_err_gcm)[0], 2),
            "dewet_gcmc_sd": round(mean_sd(dewet_err_gcm)[1], 2),
            "dewet_gcmc_rmse": round(float(np.sqrt(np.mean(np.square(dewet_err_gcm)))), 2),
            "dewet_dmae_mean": round(mean_sd(dewet_diff)[0], 2),
            "dewet_dmae_sd": round(mean_sd(dewet_diff)[1], 2),
            "all13_dry_mae": round(mean_sd(all_err_dry)[0], 2),
            "all13_dry_rmse": round(float(np.sqrt(np.mean(np.square(all_err_dry)))), 2),
            "all13_cryst_mae": round(mean_sd(all_err_cry)[0], 2),
            "all13_cryst_rmse": round(float(np.sqrt(np.mean(np.square(all_err_cry)))), 2),
            "all13_gcmc_mae": round(mean_sd(all_err_gcm)[0], 2),
            "all13_gcmc_rmse": round(float(np.sqrt(np.mean(np.square(all_err_gcm)))), 2),
            "all13_dmae_mean": round(mean_sd(all_diff)[0], 2),
            "all13_dmae_sd": round(mean_sd(all_diff)[1], 2),
            "best_overall_edge": edge_rescues[0][0],
            "best_overall_rescue_kcal": round(edge_rescues[0][1], 2),
            "best_dewet_edge": dewet_rescues[0][0],
            "best_dewet_rescue_kcal": round(dewet_rescues[0][1], 2),
            "end_waters": endw_by_mode,
        },
        "ev71": {
            "rep1_r2": round(pearson_r2(ev_exp, ev_r1)[1], 2),
            "rep2_r2": round(pearson_r2(ev_exp, ev_r2)[1], 2),
            "rep3_r2": round(pearson_r2(ev_exp, ev_r3)[1], 2),
            "pool_r2": round(pearson_r2(ev_exp, ev_pool)[1], 2),
            "rowan_r2": round(pearson_r2(ev_exp, ev_rowan)[1], 2),
            "rep1_rmse": round(float(np.sqrt(np.mean(np.square(np.asarray(ev_r1) - np.asarray(ev_exp))))), 2),
            "rep2_rmse": round(float(np.sqrt(np.mean(np.square(np.asarray(ev_r2) - np.asarray(ev_exp))))), 2),
            "rep3_rmse": round(float(np.sqrt(np.mean(np.square(np.asarray(ev_r3) - np.asarray(ev_exp))))), 2),
            "pool_rmse": round(float(np.sqrt(np.mean(np.square(np.asarray(ev_pool) - np.asarray(ev_exp))))), 2),
            "rowan_rmse": round(float(np.sqrt(np.mean(np.square(np.asarray(ev_rowan) - np.asarray(ev_exp))))), 2),
        },
        "verified24": {
            "rama_mean": round(mean_sd([float(r["ramachandran_allowed_frac"]) for r in ver24])[0], 3),
            "rama_sd": round(mean_sd([float(r["ramachandran_allowed_frac"]) for r in ver24])[1], 3),
            "ca_rmsd_mean": round(mean_sd([float(r["pocket_ca_rmsd_A"]) for r in ver24])[0], 2),
            "ca_rmsd_sd": round(mean_sd([float(r["pocket_ca_rmsd_A"]) for r in ver24])[1], 2),
        },
        "bfactors": {
            "cry1_conserved_b_mean": round(mean_sd(c1_b_con)[0], 2),
            "cry1_conserved_b_sd": round(mean_sd(c1_b_con)[1], 2),
            "cry1_labile_b_mean": round(mean_sd(c1_b_lab)[0], 2),
            "cry1_labile_b_sd": round(mean_sd(c1_b_lab)[1], 2),
            "cry2_conserved_b_mean": round(mean_sd(c2_b_con)[0], 2),
            "cry2_conserved_b_sd": round(mean_sd(c2_b_con)[1], 2),
            "cry2_labile_b_mean": round(mean_sd(c2_b_lab)[0], 2),
            "cry2_labile_b_sd": round(mean_sd(c2_b_lab)[1], 2),
            "cry1_conserved_bnorm_mean": round(mean_sd(c1_bn_con)[0], 2),
            "cry1_conserved_bnorm_sd": round(mean_sd(c1_bn_con)[1], 2),
            "cry1_labile_bnorm_mean": round(mean_sd(c1_bn_lab)[0], 2),
            "cry1_labile_bnorm_sd": round(mean_sd(c1_bn_lab)[1], 2),
            "cry2_conserved_bnorm_mean": round(mean_sd(c2_bn_con)[0], 2),
            "cry2_conserved_bnorm_sd": round(mean_sd(c2_bn_con)[1], 2),
            "cry2_labile_bnorm_mean": round(mean_sd(c2_bn_lab)[0], 2),
            "cry2_labile_bnorm_sd": round(mean_sd(c2_bn_lab)[1], 2),
        },
        "spo_cuda8": {
            "uniform_acc_mean": round(mean_sd([float(r["uniform_acc_pct"]) for r in cuda8])[0], 4),
            "uniform_acc_sd": round(mean_sd([float(r["uniform_acc_pct"]) for r in cuda8])[1], 4),
            "cavity_acc_mean": round(mean_sd([float(r["cavity_acc_pct"]) for r in cuda8])[0], 3),
            "cavity_acc_sd": round(mean_sd([float(r["cavity_acc_pct"]) for r in cuda8])[1], 3),
            "spo_acc_mean": round(mean_sd([float(r["cavity_dipole_acc_pct"]) for r in cuda8])[0], 3),
            "spo_acc_sd": round(mean_sd([float(r["cavity_dipole_acc_pct"]) for r in cuda8])[1], 3),
            "uniform_wat_mean": round(mean_sd([float(r["uniform_post_t0_waters"]) for r in cuda8])[0], 2),
            "uniform_wat_sd": round(mean_sd([float(r["uniform_post_t0_waters"]) for r in cuda8])[1], 2),
            "spo_wat_mean": round(mean_sd([float(r["cavity_dipole_post_t0_waters"]) for r in cuda8])[0], 2),
            "spo_wat_sd": round(mean_sd([float(r["cavity_dipole_post_t0_waters"]) for r in cuda8])[1], 2),
            "wat_diff_mean": round(mean_sd([float(r["waters_diff_dipole_minus_uniform"]) for r in cuda8])[0], 2),
            "wat_diff_sd": round(mean_sd([float(r["waters_diff_dipole_minus_uniform"]) for r in cuda8])[1], 2),
            "gpu_h_mean": round(mean_sd([float(r["gpu_hours"]) for r in cuda8])[0], 2),
            "gpu_h_sd": round(mean_sd([float(r["gpu_hours"]) for r in cuda8])[1], 2),
        },
        "gci": {
            "hsp90_ddg_mean": round(mean_sd([float(r["ddg_net_perm_kcal_mol"]) for r in hsp_net])[0], 2),
            "hsp90_ddg_sd": round(mean_sd([float(r["ddg_net_perm_kcal_mol"]) for r in hsp_net])[1], 2),
            "taf12_shift_mean": round(mean_sd([float(r["dg_perm_minus_rest_kcal_mol"]) for r in taf_grv])[0], 2),
            "taf12_shift_sd": round(mean_sd([float(r["dg_perm_minus_rest_kcal_mol"]) for r in taf_grv])[1], 2),
            "thrombin_hyst_mean": round(mean_sd([float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in thr_hys])[0], 2),
            "thrombin_hyst_sd": round(mean_sd([float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in thr_hys])[1], 2),
            "ev71_hyst_mean": round(mean_sd([float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in ev_hys])[0], 2),
            "ev71_hyst_sd": round(mean_sd([float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in ev_hys])[1], 2),
            "cry1_conserved_minus_we_mean": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in s2_c1])[0], 2),
            "cry1_conserved_minus_we_sd": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in s2_c1])[1], 2),
            "cry2_conserved_minus_wc_mean": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in s2_c2])[0], 2),
            "cry2_conserved_minus_wc_sd": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in s2_c2])[1], 2),
        },
        "stage4": {
            "cry1_rmsd_mean": round(mean_sd([float(r["ligand_heavy_rmsd_A"]) for r in c1_champ])[0], 2),
            "cry1_rmsd_sd": round(mean_sd([float(r["ligand_heavy_rmsd_A"]) for r in c1_champ])[1], 2),
            "cry2_rmsd_mean": round(mean_sd([float(r["ligand_heavy_rmsd_A"]) for r in c2_champ])[0], 2),
            "cry2_rmsd_sd": round(mean_sd([float(r["ligand_heavy_rmsd_A"]) for r in c2_champ])[1], 2),
            "cry1_anchor_occ_mean": round(mean_sd([float(r["w01_w02_anchor_occupancy"]) for r in c1_champ])[0], 2),
            "cry1_anchor_occ_sd": round(mean_sd([float(r["w01_w02_anchor_occupancy"]) for r in c1_champ])[1], 2),
            "cry2_anchor_occ_mean": round(mean_sd([float(r["w01_w02_anchor_occupancy"]) for r in c2_champ])[0], 2),
            "cry2_anchor_occ_sd": round(mean_sd([float(r["w01_w02_anchor_occupancy"]) for r in c2_champ])[1], 2),
            "bedroc_hyd_mean": round(mean_sd([float(r["bedroc20_hydrated"]) for r in bed13])[0], 2),
            "bedroc_hyd_sd": round(mean_sd([float(r["bedroc20_hydrated"]) for r in bed13])[1], 2),
            "bedroc_dry_mean": round(mean_sd([float(r["bedroc20_dry"]) for r in bed13])[0], 2),
            "bedroc_dry_sd": round(mean_sd([float(r["bedroc20_dry"]) for r in bed13])[1], 2),
            "bedroc_diff_dry_mean": round(mean_sd([float(r["hydrated_beats_dry_bedroc20"]) for r in bed13])[0], 2),
            "bedroc_diff_dry_sd": round(mean_sd([float(r["hydrated_beats_dry_bedroc20"]) for r in bed13])[1], 2),
        },
        "defense_e1_to_e6": {
            "e1_uniform_acc_mean": round(mean_sd([float(r["uniform_acc_pct"]) for r in e1_5m])[0], 4),
            "e1_cavity_acc_mean": round(mean_sd([float(r["cavity_acc_pct"]) for r in e1_5m])[0], 3),
            "e1_spov1_acc_mean": round(mean_sd([float(r["spo_v1_acc_pct"]) for r in e1_5m])[0], 3),
            "e1_screened_acc_mean": round(mean_sd([float(r["spo_screened_acc_pct"]) for r in e1_5m])[0], 3),
            "e1_screened_acc_sd": round(mean_sd([float(r["spo_screened_acc_pct"]) for r in e1_5m])[1], 3),
            "e2_cry1_apo_diff_sd": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in e2_c1_apo if float(r["ddg_vs_isoform_labile_kcal_mol"]) != 0.0])[1], 2),
            "e2_cry2_apo_diff_sd": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in e2_c2_apo if float(r["ddg_vs_isoform_labile_kcal_mol"]) != 0.0])[1], 2),
            "e2_cry2_7ej9_diff_sd": round(mean_sd([float(r["ddg_vs_isoform_labile_kcal_mol"]) for r in e2_c2_7ej9 if float(r["ddg_vs_isoform_labile_kcal_mol"]) != 0.0])[1], 2),
            "e3_no_rigid_bedroc_mean": round(mean_sd([float(r["bedroc20_shyd_no_rigid_clash_size_pen"]) for r in e3_pc])[0], 2),
            "e3_no_rigid_bedroc_sd": round(mean_sd([float(r["bedroc20_shyd_no_rigid_clash_size_pen"]) for r in e3_pc])[1], 2),
            "e4_cry1_occ_mean": round(mean_sd([float(r["arm_a_wa1_wa2_occ"]) for r in e4_c1])[0], 2),
            "e4_cry1_occ_sd": round(mean_sd([float(r["arm_a_wa1_wa2_occ"]) for r in e4_c1])[1], 2),
            "e4_cry2_occ_mean": round(mean_sd([float(r["arm_a_wa1_wa2_occ"]) for r in e4_c2])[0], 2),
            "e4_cry2_occ_sd": round(mean_sd([float(r["arm_a_wa1_wa2_occ"]) for r in e4_c2])[1], 2),
            "e5_cry1_polar_sd": round(mean_sd([float(r["abs_delta3_polar_consensus_kcal"]) for r in e5_c1])[1], 2),
            "e5_cry2_polar_sd": round(mean_sd([float(r["abs_delta3_polar_consensus_kcal"]) for r in e5_c2])[1], 2),
            "e6_spo_hyst_mean": round(mean_sd([float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in e6_hys])[0], 2),
            "e6_spo_hyst_sd": round(mean_sd([float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in e6_hys])[1], 2),
            "e6_uni_hyst_mean": round(mean_sd([float(r["uni_hyst_wet_minus_dry_kcal_mol"]) for r in e6_hys])[0], 2),
            "e6_uni_hyst_sd": round(mean_sd([float(r["uni_hyst_wet_minus_dry_kcal_mol"]) for r in e6_hys])[1], 2),
            "e6_speedup_mean": round(mean_sd([float(r["acc_speedup_fold"]) for r in e6_hys])[0], 2),
            "e6_speedup_sd": round(mean_sd([float(r["acc_speedup_fold"]) for r in e6_hys])[1], 2),
        },
    }


def write_sidecar(png_path: Path, text: str) -> None:
    png_path.with_suffix(".commentary.md").write_text(text.strip() + "\n", encoding="utf-8")


def draw_f2_rbfe_water_benchmarks(out_dir: Path) -> None:
    """Fig. 2: (a) Hsp90 Dry vs Crystal/GCMC error comparison, (b) 6 ns endpoint buried water retention, (c) EV-A71 Rowan parity."""
    edges = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_edges.csv")
    endw = read_csv(EXP / "hsp90_3rlp_end_water_check/data/stage2_end_waters_tasks.csv")
    ev71 = read_csv(EXP / "ev71_standard_accuracy/data/ligands.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.12, 0.95, 1.08], wspace=0.36)

    # Panel a: Dry vs Crystal-retained and Dry vs GCMC-seeded absolute error per edge
    ax_a = fig.add_subplot(gs[0])
    clean_ax(ax_a)
    panel_tag(ax_a, "a", x=-0.22)
    dry_err = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    cry_err = [abs(float(r["crystal_retained_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    gcm_err = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    is_dewet = [r["regime"] == "dewet_structural" for r in edges]

    lim = 7.8
    rmse_cry = float(np.sqrt(np.mean(np.square(cry_err))))
    rmse_oth = float(np.sqrt(np.mean(np.square([g for g, dw in zip(gcm_err, is_dewet) if not dw]))))
    rmse_dew = float(np.sqrt(np.mean(np.square([g for g, dw in zip(gcm_err, is_dewet) if dw]))))
    ax_a.plot([0, lim], [0, lim], ls="--", lw=0.75, color="#94A3B8", zorder=1)
    ax_a.scatter(dry_err, cry_err, s=22, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.4,
                 alpha=0.82, label=rf"Crystal ($\mathrm{{RMSE}}={rmse_cry:.2f}$)", zorder=3)
    ax_a.scatter([d for d, dw in zip(dry_err, is_dewet) if not dw],
                 [g for g, dw in zip(gcm_err, is_dewet) if not dw],
                 s=24, marker="^", facecolor=PAL["spo"], edgecolor="white", lw=0.4,
                 alpha=0.72, label=rf"GCMC other ($\mathrm{{RMSE}}={rmse_oth:.2f}$)", zorder=4)
    ax_a.scatter([d for d, dw in zip(dry_err, is_dewet) if dw],
                 [g for g, dw in zip(gcm_err, is_dewet) if dw],
                 s=32, marker="o", facecolor=PAL["cry2"], edgecolor="black", lw=0.5,
                 label=rf"GCMC dewet ($\mathrm{{RMSE}}={rmse_dew:.2f}$)", zorder=5)
    ax_a.set_xlim(-0.2, lim)
    ax_a.set_ylim(-0.2, 8.6)
    ax_a.set_xticks([0, 2, 4, 6])
    ax_a.set_yticks([0, 2, 4, 6])
    ax_a.set_xlabel(r"Dry-solvated $|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax_a.set_ylabel(r"Hydrated $|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax_a.legend(frameon=False, loc="upper left", handletextpad=0.3, borderpad=0.1)

    # Panel b: Clean grouped bar/point summary of initial vs final buried water count over 6 ns (first & last lambda)
    ax_b = fig.add_subplot(gs[1])
    clean_ax(ax_b)
    panel_tag(ax_b, "b", x=-0.24)
    modes = [("unseeded_dry", "Dry\nsolvated", PAL["dry"]),
             ("crystal_retained", "Crystal\nretained", PAL["cry1"]),
             ("gcmc_seeded", "GCMC\nseeded", PAL["spo"])]
    xs = np.arange(len(modes))
    w_bar = 0.32
    st_means, st_sds, en_means, en_sds = [], [], [], []
    for m_key, _, _ in modes:
        sub = [r for r in endw if r["water_mode"] == m_key]
        # Aggregate per edge across the 6 ns RBFE end states (lambda=0 and lambda=1)
        by_edge_st: dict[str, list[float]] = {}
        by_edge_en: dict[str, list[float]] = {}
        for r in sub:
            by_edge_st.setdefault(r["edge_id"], []).append(float(r["n_triad_start_4a"]))
            by_edge_en.setdefault(r["edge_id"], []).append(
                0.5 * (float(r["n_triad_end_state0_4a"]) + float(r["n_triad_end_state1_4a"]))
            )
        edge_st = [float(np.mean(v)) for v in by_edge_st.values()]
        edge_en = [float(np.mean(v)) for v in by_edge_en.values()]
        sm, ssd = mean_sd(edge_st)
        em, esd = mean_sd(edge_en)
        st_means.append(sm)
        st_sds.append(ssd)
        en_means.append(em)
        en_sds.append(esd)

    ax_b.bar(xs - w_bar / 2, st_means, width=w_bar, color="#CBD5E1", edgecolor="#475569", lw=0.7,
             yerr=st_sds, capsize=2.2, error_kw={"lw": 0.7}, label=r"Initial ($0\ \mathrm{ns}$)")
    for idx, (_, _, col) in enumerate(modes):
        ax_b.bar(xs[idx] + w_bar / 2, en_means[idx], width=w_bar, color=col, edgecolor="#1E293B", lw=0.7,
                 yerr=en_sds[idx], capsize=2.2, error_kw={"lw": 0.7},
                 label=r"Final ($6\ \mathrm{ns}$)" if idx == 0 else None)
    ax_b.set_xticks(xs)
    ax_b.set_xticklabels([m[1] for m in modes])
    ax_b.set_yticks([0, 1, 2, 3, 4])
    ax_b.set_ylim(0.0, 3.8)
    ax_b.set_xlabel("Initial pocket water regime")
    ax_b.set_ylabel("Final buried water count")
    ax_b.legend(frameon=False, loc="upper left", handletextpad=0.4, borderpad=0.1)

    # Panel c: EV-A71 2A protease (OpenBind / Rowan 32-ligand set) fixed-water unexchanged replicate divergence
    ax_c = fig.add_subplot(gs[2])
    clean_ax(ax_c)
    panel_tag(ax_c, "c", x=-0.22)
    ev_x = [float(r["dg_exp_kcal_mol"]) for r in ev71]
    ev_y1 = [float(r["fep_rep1_dg_kcal_mol"]) for r in ev71]
    ev_y2 = [float(r["fep_rep2_dg_kcal_mol"]) for r in ev71]
    ev_y3 = [float(r["fep_rep3_dg_kcal_mol"]) for r in ev71]
    r2_r1 = pearson_r2(ev_x, ev_y1)[1]
    r2_r2 = pearson_r2(ev_x, ev_y2)[1]
    r2_r3 = pearson_r2(ev_x, ev_y3)[1]
    ax_c.plot([-11.5, -4.0], [-11.5, -4.0], ls="--", lw=0.75, color="#94A3B8", zorder=1)
    # Connect x7433a extreme replicate swing (-4.00 to -11.13 kcal/mol)
    x7433_row = next(r for r in ev71 if r["ligand"] == "x7433a")
    x74_x = float(x7433_row["dg_exp_kcal_mol"])
    x74_y1 = float(x7433_row["fep_rep1_dg_kcal_mol"])
    x74_y2 = float(x7433_row["fep_rep2_dg_kcal_mol"])
    ax_c.plot([x74_x, x74_x], [x74_y2, x74_y1], ls=":", lw=1.05, color=PAL["ink"], zorder=2)
    ax_c.scatter(ev_x, ev_y1, s=20, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.4,
                 alpha=0.88, label=rf"Rep 1 ($R^2 = {r2_r1:.2f}$)", zorder=5)
    ax_c.scatter(ev_x, ev_y2, s=20, marker="v", facecolor=PAL["cry2"], edgecolor="white", lw=0.4,
                 alpha=0.80, label=rf"Rep 2 ($R^2 = {r2_r2:.2f}$)", zorder=4)
    ax_c.scatter(ev_x, ev_y3, s=18, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.4,
                 alpha=0.78, label=rf"Rep 3 ($R^2 = {r2_r3:.2f}$)", zorder=3)
    ax_c.annotate(
        r"\texttt{x7433a}" "\n" r"($-4.00$ to $-11.13$)",
        xy=(x74_x, x74_y2),
        xytext=(-8.55, -11.42),
        fontsize=5.8,
        ha="center",
        va="bottom",
        color=PAL["ink"],
        arrowprops=dict(arrowstyle="-", lw=0.6, color=PAL["ink"], shrinkA=1, shrinkB=2),
        zorder=6,
    )
    ax_c.set_xlim(-11.3, -6.4)
    ax_c.set_ylim(-11.8, -3.5)
    ax_c.set_xticks([-11, -10, -9, -8, -7])
    ax_c.set_yticks([-11, -9, -7, -5])
    ax_c.set_xlabel(r"Experimental $\Delta G$ (kcal/mol)")
    ax_c.set_ylabel(r"Predicted $\Delta G$ (kcal/mol)")
    ax_c.legend(frameon=False, loc="upper left", fontsize=6.0, handletextpad=0.25, borderpad=0.1)

    out_png = out_dir / "F2_rbfe_water_benchmarks.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.20)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 2 Commentary: Retrospective RBFE Water Benchmarks on Hsp90 3RLP and EV-A71 2A Protease\n\n"
        "- **Panel a**: Hsp90 3RLP (`13` perturbation edges, `300 K`) absolute free-energy error under retained crystal waters "
        "and pre-perturbation GCMC seeding plotted against dry-solvated starting pockets (`y = x` dashed reference).\n"
        "- **Panel b**: Initial (`0 ns`) versus final (`6 ns`, averaged across `lambda = 0` and `lambda = 1` complex end states) "
        "buried triad water count (`mean +- SD` across `13` edges), showing that standard Hamiltonian replica exchange freezes "
        "buried water counts and leaves dry-solvated cavities empty.\n"
        "- **Panel c**: Enterovirus A71 2A protease (`32` OpenBind/Rowan ligands) experimental versus non-REX RBFE binding "
        "free energies across all three fixed-water replicates (`Rep 1 R^2 = 0.47`, `Rep 2 R^2 = 0.01`, `Rep 3 R^2 = 0.03`) "
        "started from identical bound GCMC coordinates (`51 of 51` edges), where `5` unconverged non-REX create/delete edges "
        "corrupt inverse-variance (`1/sigma_MBAR^2`) network propagation and swing `x7433a` from `-4.00` to `-11.13 kcal/mol`.",
    )


def _render_cry_crystal_watermap_3d(isoform: str) -> np.ndarray | None:
    """Ray-trace aligned CRY1 or CRY2 FAD pocket with deposited crystal water cloud and unified spatial sites."""
    c1_pdb = VER / "structures/cry1_7dli/dry/cry1_7dli_dry.pdb"
    c1_lig = VER / "structures/cry1_7dli/inputs/ligand_pH7.sdf"
    c2_pdb = VER / "structures/cry2_7v8z/dry/cry2_7v8z_dry.pdb"
    c2_lig = VER / "structures/cry2_7v8z/inputs/ligand_pH7.sdf"
    sites_csv = EXP / (
        "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv"
        if isoform == "CRY1"
        else "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv"
    )
    sites = read_csv(sites_csv)

    pdb_p = c1_pdb if isoform == "CRY1" else c2_pdb
    lig_p = c1_lig if isoform == "CRY1" else c2_lig
    ref_p = REF_CRY1_PDB if isoform == "CRY1" else REF_CRY2_PDB
    if not (pdb_p.is_file() and ref_p.is_file()):
        return None

    # Map homologous consensus sites to unified spatial labels WA1, WA2, WC, WE in crystallographic ref_frame
    if isoform == "CRY1":
        key_map = {"CRY1_W01": "WA1", "CRY1_W02": "WA2", "CRY1_W04": "WC", "CRY1_W18": "WE"}
        prot_col = "lightblue"
        stick_col = "marine"
    else:
        key_map = {"CRY2_W01": "WA1", "CRY2_W02": "WA2", "CRY2_W06": "WC", "CRY2_W03": "WE"}
        prot_col = "wheat"
        stick_col = "tv_orange"

    pseudo_lines = []
    for idx, r in enumerate(sites):
        sid = r["site_id"]
        x, y, z = float(r["centroid_x_A"]), float(r["centroid_y_A"]), float(r["centroid_z_A"])
        if sid in key_map:
            lbl = key_map[sid]
            col = "tv_blue" if lbl in ("WA1", "WA2") else ("tv_red" if lbl == "WE" else "deepteal")
            pseudo_lines.append(
                f"pseudoatom s_{lbl}, pos=[{x:.3f}, {y:.3f}, {z:.3f}], label={lbl}\n"
                f"show spheres, s_{lbl}\nset sphere_scale, 0.44, s_{lbl}\ncolor {col}, s_{lbl}\n"
                f"distance hb_{lbl}, s_{lbl}, ((pock or lig) and (elem N,O)), 3.5\nhide labels, hb_{lbl}\ncolor grey55, hb_{lbl}\n"
            )
        elif float(r["p_cryst"]) >= 0.18:
            pseudo_lines.append(
                f"pseudoatom bg_{idx}, pos=[{x:.3f}, {y:.3f}, {z:.3f}]\n"
                f"show spheres, bg_{idx}\nset sphere_scale, 0.20, bg_{idx}\n"
                f"set sphere_transparency, 0.42, bg_{idx}\ncolor grey65, bg_{idx}\n"
            )

    pml = (
        f"load {ref_p}, ref_frame\n"
        f"load {pdb_p}, rec\n"
        f"load {lig_p}, lig\n"
        "align rec and name CA, ref_frame and name CA\n"
        "matrix_copy rec, lig\n"
        "delete ref_frame\n"
        "hide everything, rec\n"
        "select pock, byres (rec within 4.2 of lig)\n"
        "show cartoon, rec within 10.5 of lig\n"
        "set cartoon_transparency, 0.72, rec\n"
        f"color {prot_col}, rec\n"
        "show sticks, pock and not elem H\n"
        "set stick_radius, 0.15, pock\n"
        f"color {stick_col}, (pock and elem C)\n"
        "util.cnc('pock')\n"
        "show sticks, lig and not elem H\n"
        "set stick_radius, 0.21, lig\n"
        "color smudge, (lig and elem C)\n"
        "util.cnc('lig')\n"
        "set dash_width, 2.2\nset dash_gap, 0.25\n"
        "set label_font_id, 7\nset label_size, 20\nset label_color, black\nset label_outline_color, white\n"
        "set label_position, [0.8, 0.8, 0.8]\n"
        + "".join(pseudo_lines)
        + "orient (lig or s_WA1 or s_WA2)\nzoom (lig or s_WA1 or s_WA2 or s_WE), 2.4\n"
    )
    return run_pymol_ray(pml, width=1050, height=780)


def draw_f3_cry1_cry2_waters_and_bfactors(out_dir: Path) -> None:
    """Fig. 3: (a,b) Co-oriented CRY1 and CRY2 crystal water maps with unified WA1, WA2, WC, WE labels,
    (c) smooth GCI anchor adsorption isotherms, and (d) empirical B-factor comparison across CRY1 and CRY2.
    """
    c1_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv")
    c2_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
    c1_iso = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_gci_rex_windows.csv")
    c2_iso = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_w02_gci_rex_windows.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 118.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.08, 1.0], hspace=0.32, wspace=0.28)

    for idx, (iso, tag, title_note) in enumerate([
        ("CRY1", "a", r"CRY1 FAD pocket (\texttt{7DLI}; His355, Ser396, Trp399)"),
        ("CRY2", "b", r"CRY2 FAD pocket (\texttt{7V8Z}; His373, Ser414, Trp417)"),
    ]):
        ax_img = fig.add_subplot(gs[0, idx])
        panel_tag(ax_img, tag, x=-0.06, y=1.06)
        img = _render_cry_crystal_watermap_3d(iso)
        if img is not None:
            ax_img.imshow(img)
        ax_img.axis("off")
        ax_img.text(0.50, -0.04, title_note, transform=ax_img.transAxes, ha="center", va="top", fontsize=7.3)

    # Panel c: Smooth coupled GCI adsorption isotherms
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c)
    panel_tag(ax_c, "c", x=-0.18, y=1.08)
    b1 = [float(r["adams_b"]) for r in c1_iso]
    n1_pts = [float(r["rex_mean_n"]) for r in c1_iso]
    n1_fit = [float(r["analytic_mbar_n"]) for r in c1_iso]
    b2 = [float(r["adams_b"]) for r in c2_iso]
    n2_pts = [float(r["rex_mean_n"]) for r in c2_iso]
    n2_fit = [float(r["analytic_mbar_n"]) for r in c2_iso]

    ax_c.axvline(-5.288, ls=":", lw=0.8, color="#64748B", label=r"$B_{\mathrm{equil}}$")
    ax_c.scatter(b1, n1_pts, s=14, color=PAL["cry1"], alpha=0.65, zorder=3)
    ax_c.plot(b1, n1_fit, lw=1.4, color=PAL["cry1"], label=r"CRY1 $W_{\mathrm{A1}}$ isotherm", zorder=4)
    ax_c.scatter(b2, n2_pts, s=14, marker="s", color=PAL["cry2"], alpha=0.65, zorder=3)
    ax_c.plot(b2, n2_fit, lw=1.4, color=PAL["cry2"], label=r"CRY2 $W_{\mathrm{A2}}$ isotherm", zorder=4)
    ax_c.set_xlabel(r"Adams chemical-potential parameter $B$")
    ax_c.set_ylabel(r"Mean sphere occupancy $\langle N \rangle$ (waters)")
    ax_c.legend(frameon=False, loc="upper left", handletextpad=0.35)

    # Panel d: Empirical crystallographic B-factor vs cross-crystal conservation across all CRY1 & CRY2 sites
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d)
    panel_tag(ax_d, "d", x=-0.18, y=1.08)
    ax_d.scatter([float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 1],
                 [float(r["p_cryst"]) for r in c1_sites if int(r["non_labile"]) == 1],
                 s=26, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.4,
                 label=r"CRY1 conserved ($n=17$)", zorder=4)
    ax_d.scatter([float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 0],
                 [float(r["p_cryst"]) for r in c1_sites if int(r["non_labile"]) == 0],
                 s=22, marker="o", facecolor="none", edgecolor=PAL["cry1"], lw=0.85,
                 label=r"CRY1 labile ($n=23$)", zorder=3)
    ax_d.scatter([float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 1],
                 [float(r["p_cryst"]) for r in c2_sites if int(r["non_labile"]) == 1],
                 s=28, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.4,
                 label=r"CRY2 conserved ($n=5$)", zorder=5)
    ax_d.scatter([float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 0],
                 [float(r["p_cryst"]) for r in c2_sites if int(r["non_labile"]) == 0],
                 s=24, marker="s", facecolor="none", edgecolor=PAL["cry2"], lw=0.85,
                 label=r"CRY2 labile ($n=6$)", zorder=3)
    # Annotate key homologous sites cleanly
    for r, lbl in [
        (c1_sites[0], r"$W_{\mathrm{A1}}$"),
        (c1_sites[17], r"CRY1 $W_{\mathrm{E}}$"),
        (c2_sites[5], r"CRY2 $W_{\mathrm{C}}$"),
    ]:
        ax_d.annotate(lbl, (float(r["mean_b_norm"]), float(r["p_cryst"])),
                      xytext=(4, 2), textcoords="offset points", fontsize=6.5)
    ax_d.set_xlim(0.6, 4.3)
    ax_d.set_ylim(-0.04, 1.12)
    ax_d.set_xlabel(r"Normalized crystallographic B-factor $\langle B_{\mathrm{norm}} \rangle$")
    ax_d.set_ylabel("Cross-crystal site occupancy fraction")
    ax_d.legend(frameon=False, loc="upper right", fontsize=6.2, handletextpad=0.25)

    out_png = out_dir / "F3_cry1_cry2_waters_and_bfactors.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.95, bottom=0.09)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 3 Commentary: CRY1 and CRY2 Crystallographic Water Networks, Smooth Isotherms, and Empirical B-Factors\n\n"
        "- **Panels a, b**: Co-oriented 3D flavin-pocket crystal water maps in CRY1 (`7DLI`) and CRY2 (`7V8Z`) showing "
        "homologous spatial sites `WA1`, `WA2` (histidine anchors), `WC` (His/Asp triad contact water), and `WE` (Ser entrance water).\n"
        "- **Panel c**: Smooth coupled 36-window GCI adsorption isotherms (`<N>` versus Adams `B`) for conserved anchor sites.\n"
        "- **Panel d**: Cross-crystal water site occupancy versus average normalized crystallographic B-factor across all "
        "`40` CRY1 and `11` CRY2 consensus hydration sites (`Spearman rho = -0.56, R^2 = 0.32` in CRY1).",
    )


def draw_f4_spo_method_and_acceptance(out_dir: Path) -> None:
    """Fig. 4: 3 simple clean schematic steps of Spatial-Polar Orientational (SPO) GCMC + holo CRY2 acceptance & water bar chart."""
    cuda8 = read_csv(EXP / "cavity_dipole_loch_cry_acceptance/data/cry2_7v8z_cuda_pme_8.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 96.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(2, 6, height_ratios=[1.05, 1.0], hspace=0.36, wspace=0.45)

    # Top row: 3 simple clean 2D schematic panels (no stray dots!) explaining SPO-GCMC before the equations
    # Step a: Pocket cavity voxel grid & steric clash exclusion
    ax1 = fig.add_subplot(gs[0, 0:2])
    panel_tag(ax1, "a", x=-0.08, y=1.08)
    ax1.set_xlim(0, 4.0)
    ax1.set_ylim(0, 3.0)
    ax1.axis("off")
    ax1.add_patch(FancyBboxPatch((0.08, 0.18), 3.84, 2.55, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8))
    for gx in np.linspace(0.45, 3.55, 6):
        for gy in np.linspace(0.55, 2.35, 4):
            blocked = (gx < 1.35 and gy > 1.2) or (gx > 2.65 and gy < 1.35)
            fc = "#FCA5A5" if blocked else "#BAE6FD"
            ec = "#DC2626" if blocked else PAL["cry1"]
            ax1.add_patch(Rectangle((gx - 0.21, gy - 0.18), 0.42, 0.36, facecolor=fc, edgecolor=ec, lw=0.6, alpha=0.65))
    ax1.text(0.76, 2.15, "Solute\nclash", ha="center", va="center", fontsize=6.1, color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#FCA5A5", lw=0.6, alpha=0.95), zorder=6)
    ax1.text(2.15, 1.45, r"$q_{\mathrm{pos}}(\mathbf{r}\mid X)$" "\nOpen void voxels",
             ha="center", va="center", fontsize=6.5, color=PAL["ink"],
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#93C5FD", lw=0.6, alpha=0.95), zorder=6)
    ax1.text(2.0, -0.03, r"1. Cavity voxel grid", ha="center", va="top", fontsize=7.5)

    # Step b: Voxel electric field vector E(r) and 35-deg water dipole cone (clean 2D water + 3D cone diagram!)
    ax2 = fig.add_subplot(gs[0, 2:4])
    panel_tag(ax2, "b", x=-0.08, y=1.08)
    ax2.set_xlim(0, 4.0)
    ax2.set_ylim(0, 3.0)
    ax2.axis("off")
    ax2.add_patch(FancyBboxPatch((0.08, 0.18), 3.84, 2.55, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#F0FDF4", edgecolor="#BBF7D0", lw=0.8))
    # Local negative and positive pocket charges creating voxel field E
    ax2.add_patch(Circle((0.62, 1.48), 0.24, facecolor="#DBEAFE", edgecolor=PAL["cry1"], lw=0.9))
    ax2.text(0.62, 1.48, r"$\delta^{+}$", ha="center", va="center", fontsize=8.0, color=PAL["cry1"])
    ax2.add_patch(Circle((3.38, 1.48), 0.24, facecolor="#FEE2E2", edgecolor=PAL["cry2"], lw=0.9))
    ax2.text(3.38, 1.48, r"$\delta^{-}$", ha="center", va="center", fontsize=8.0, color=PAL["cry2"])
    # Dipole acceptance cone (theta_0 = 35 deg)
    ax2.add_patch(Wedge((1.65, 1.48), 1.35, -32, 32, facecolor=PAL["spo"], alpha=0.20, edgecolor=PAL["spo"], lw=0.9, ls="--"))
    # Water O and two H atoms oriented along E
    ax2.add_patch(Circle((1.65, 1.48), 0.19, facecolor=PAL["cry2"], edgecolor="white", lw=0.8, zorder=5))
    ax2.add_patch(Circle((2.02, 1.76), 0.11, facecolor="white", edgecolor="#334155", lw=0.8, zorder=6))
    ax2.add_patch(Circle((2.02, 1.20), 0.11, facecolor="white", edgecolor="#334155", lw=0.8, zorder=6))
    ax2.plot([1.65, 2.02], [1.48, 1.76], lw=1.3, color="#334155", zorder=4)
    ax2.plot([1.65, 2.02], [1.48, 1.20], lw=1.3, color="#334155", zorder=4)
    ax2.add_patch(FancyArrowPatch((1.65, 1.48), (2.92, 1.48), arrowstyle="-|>,head_length=4.5,head_width=2.6",
                                  lw=1.4, color=PAL["spo"], zorder=7))
    ax2.text(2.42, 2.18, r"$\theta_0 = 35^\circ$ cone", ha="center", va="center", fontsize=6.8, color=PAL["spo"])
    ax2.text(2.35, 0.72, r"$\mathbf{E}(\mathbf{r})$ dipole alignment", ha="center", va="center", fontsize=6.8, color=PAL["ink"])
    ax2.text(2.0, -0.03, r"2. Voxel dipole cone $q_{\mathrm{rot}}(R\mid g)$", ha="center", va="top", fontsize=7.5)

    # Step c: Exact Hastings proposal ratio Lambda & two-stage PME filter
    ax3 = fig.add_subplot(gs[0, 4:6])
    panel_tag(ax3, "c", x=-0.08, y=1.08)
    ax3.set_xlim(0, 4.0)
    ax3.set_ylim(0, 3.0)
    ax3.axis("off")
    ax3.add_patch(FancyBboxPatch((0.08, 0.18), 3.84, 2.55, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#FFFBEB", edgecolor="#FDE68A", lw=0.8))
    ax3.text(2.0, 2.15, r"$\Lambda = V_{\mathrm{sph}}\, q_{\mathrm{pos}}\, q_{\mathrm{rot}}$",
             ha="center", va="center", fontsize=8.0, color=PAL["ink"])
    ax3.text(2.0, 1.42, r"Insert: $\div\,\Lambda$ \quad Delete: $\times\,\Lambda$",
             ha="center", va="center", fontsize=7.2, color=PAL["cry2"])
    ax3.text(2.0, 0.72, "Exact detailed balance;\nunbiased equilibrium density",
             ha="center", va="center", fontsize=6.6, color="#334155")
    ax3.text(2.0, -0.03, r"3. Unbiased Hastings filter", ha="center", va="top", fontsize=7.5)

    # Bottom row left (d): Acceptance rate mean +- SD bar chart across 8 seeds on holo CRY2 7V8Z
    ax_d = fig.add_subplot(gs[1, 0:3])
    clean_ax(ax_d)
    panel_tag(ax_d, "d", x=-0.16, y=1.08)
    acc_u = [float(r["uniform_acc_pct"]) for r in cuda8]
    acc_c = [float(r["cavity_acc_pct"]) for r in cuda8]
    acc_s = [float(r["cavity_dipole_acc_pct"]) for r in cuda8]
    means_acc = [mean_sd(acc_u)[0], mean_sd(acc_c)[0], mean_sd(acc_s)[0]]
    sds_acc = [mean_sd(acc_u)[1], mean_sd(acc_c)[1], mean_sd(acc_s)[1]]
    cols_acc = [PAL["dry"], PAL["polar"], PAL["spo"]]
    lbls_acc = ["Uniform\nLoch", "Cavity\nonly", "SPO\nGCMC"]
    xb = np.arange(3)
    ax_d.bar(xb, means_acc, width=0.52, color=cols_acc, edgecolor="#1E293B", lw=0.75,
             yerr=sds_acc, capsize=3.0, error_kw={"lw": 0.8})
    ax_d.set_xticks(xb)
    ax_d.set_xticklabels(lbls_acc)
    ax_d.set_ylim(0.0, 0.145)
    ax_d.set_ylabel(r"Acceptance rate (\%)")

    # Bottom row right (e): Average stationary water count mean +- SD across 8 seeds (clean, easy to read!)
    ax_e = fig.add_subplot(gs[1, 3:6])
    clean_ax(ax_e)
    panel_tag(ax_e, "e", x=-0.16, y=1.08)
    wat_u = [float(r["uniform_post_t0_waters"]) for r in cuda8]
    wat_c = [float(r["cavity_post_t0_waters"]) for r in cuda8]
    wat_s = [float(r["cavity_dipole_post_t0_waters"]) for r in cuda8]
    means_w = [mean_sd(wat_u)[0], mean_sd(wat_c)[0], mean_sd(wat_s)[0]]
    sds_w = [mean_sd(wat_u)[1], mean_sd(wat_c)[1], mean_sd(wat_s)[1]]
    ax_e.bar(xb, means_w, width=0.52, color=cols_acc, edgecolor="#1E293B", lw=0.75,
             yerr=sds_w, capsize=3.0, error_kw={"lw": 0.8})
    ax_e.set_xticks(xb)
    ax_e.set_xticklabels(lbls_acc)
    ax_e.set_ylim(0.0, 30.0)
    ax_e.set_yticks([0, 10, 20, 30])
    ax_e.set_ylabel(r"Mean sphere water count")

    out_png = out_dir / "F4_spo_method_and_acceptance.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.93, bottom=0.11)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 4 Commentary: Spatial-Polar Orientational (SPO) GCMC Mechanism and Holo CRY2 7V8Z Benchmark\n\n"
        "- **Panels a-c**: Three-step SPO-GCMC proposal scheme: (a) clipped cubic cavity grid excluding solute clashes, "
        "(b) pre-scored voxel electric field steering trial water dipoles within a `35 deg` cone, and (c) exact Hastings "
        "weight `Lambda` cancellation preserving grand-canonical detailed balance.\n"
        "- **Panels d, e**: Coupled GPU PME acceptance rate (`%`, `mean +- SD` across `8` seeds) and stationary `10.0 A` "
        "sphere water count (`mean +- SD`) on holo CRY2 `7V8Z` bound to `SHP656` at `300 K`.",
    )


def draw_f5_gci_sites_and_3d_interactions(out_dir: Path) -> None:
    """Fig. 5: (a) Active-boundary vs permeable GCI across enclosed vs open pockets,
    (b) Homologous site hydration free energies (WA1, WA2, WC, WE) in CRY1 vs CRY2 without arbitrary cutoffs,
    (c,d) Representative 3D pocket interactions in CRY1 and CRY2.
    """
    hsp_net = read_csv(EXP / "permeable_vs_restrained_water_network/data/target_hsp90_network_pair.csv")
    taf_grv = read_csv(EXP / "permeable_vs_restrained_water_network/data/target_taf12_5i1q_groove.csv")
    thr_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_thrombin_2zff_s1.csv")
    s2_c1 = read_csv(EXP / "cry1_cry2_fad_gci_titrations/data/subexp_2d_cry1_sites_8.csv")
    s2_c2 = read_csv(EXP / "cry1_cry2_fad_gci_titrations/data/subexp_2d_cry2_sites_8.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 110.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.05], hspace=0.36, wspace=0.30)

    # Panel a: Permeable vs Active-boundary difference (enclosed pockets need no wall; open grooves leak without wall)
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a)
    panel_tag(ax_a, "a", x=-0.19, y=1.08)
    hsp_perm_minus_rest = [float(r["ddg_net_perm_kcal_mol"]) - float(r["ddg_net_rest_kcal_mol"]) for r in hsp_net]
    thr_perm_minus_rest = [float(r["dg_wet_perm_kcal_mol"]) - float(r["dg_wet_rest_kcal_mol"]) for r in thr_hys]
    taf_perm_minus_rest = [float(r["dg_perm_minus_rest_kcal_mol"]) for r in taf_grv]

    sys_lbls = ["Hsp90\n(enclosed)", "Thrombin\n(enclosed)", "TAF1(2)\n(open cleft)"]
    means_b = [mean_sd(hsp_perm_minus_rest)[0], mean_sd(thr_perm_minus_rest)[0], mean_sd(taf_perm_minus_rest)[0]]
    sds_b = [mean_sd(hsp_perm_minus_rest)[1], mean_sd(thr_perm_minus_rest)[1], mean_sd(taf_perm_minus_rest)[1]]
    ax_a.axhline(0.0, ls="--", lw=0.75, color="#94A3B8")
    ax_a.bar(np.arange(3), means_b, width=0.50, color=[PAL["spo"], PAL["cry1"], PAL["cry2"]],
             edgecolor="#1E293B", lw=0.75, yerr=sds_b, capsize=2.8, error_kw={"lw": 0.8})
    ax_a.set_xticks(np.arange(3))
    ax_a.set_xticklabels(sys_lbls)
    ax_a.set_ylabel(r"Unrestrained $-$ wall $\Delta G$ (kcal/mol)")

    # Panel b: Homologous site GCI hydration free energies in CRY1 (AN139 open, 7DLI closed) vs CRY2 (7V8Z)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b)
    panel_tag(ax_b, "b", x=-0.19, y=1.08)
    site_order = [
        ("WA1", "CRY1_W01", "CRY2_W01", r"$W_{\mathrm{A1}}$" "\n(His anchor)"),
        ("WA2", "CRY1_W02", "CRY2_W02", r"$W_{\mathrm{A2}}$" "\n(His anchor)"),
        ("WC", "CRY1_W04", "CRY2_W06", r"$W_{\mathrm{C}}$" "\n(His/Asp)"),
        ("WE", "CRY1_W18", "CRY2_W03", r"$W_{\mathrm{E}}$" "\n(Ser entry)"),
    ]
    x_pos = np.arange(len(site_order))
    wb = 0.25
    c1_an = [float(next(r["dg_mbar_kcal_mol"] for r in s2_c1 if r["structure_id"] == "cry1_an139_phr" and r["site_id"] == c1s))
             for _, c1s, _, _ in site_order]
    c1_7d = [float(next(r["dg_mbar_kcal_mol"] for r in s2_c1 if r["structure_id"] == "cry1_7dli" and r["site_id"] == c1s))
             for _, c1s, _, _ in site_order]
    c2_m = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in s2_c2 if r["site_id"] == c2s])[0] for _, _, c2s, _ in site_order]
    c2_sd = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in s2_c2 if r["site_id"] == c2s])[1] for _, _, c2s, _ in site_order]

    ax_b.bar(x_pos - wb, c1_an, width=wb, color="#56B4E9", edgecolor="#1E293B", lw=0.7, label=r"CRY1 \texttt{AN139} (Trp399-out)")
    ax_b.bar(x_pos, c1_7d, width=wb, color=PAL["cry1"], edgecolor="#1E293B", lw=0.7, label=r"CRY1 \texttt{7DLI} (Trp399-out)")
    ax_b.bar(x_pos + wb, c2_m, width=wb, color=PAL["cry2"], edgecolor="#1E293B", lw=0.7,
             yerr=c2_sd, capsize=2.2, error_kw={"lw": 0.7}, label=r"CRY2 \texttt{7V8Z} (Trp417-in)")
    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels([s[3] for s in site_order])
    ax_b.set_ylim(-35.5, 0.0)
    ax_b.set_ylabel(r"Site $\Delta G_{\mathrm{hyd}}$ (kcal/mol)")
    ax_b.legend(frameon=False, loc="lower right", fontsize=5.8, handletextpad=0.3)

    # Panels c, d: Close-up 3D hydrogen-bond interactions around WA1, WA2, WC, WE in CRY1 AN139 vs CRY2 7V8Z
    for idx, (sid, iso, tag, note) in enumerate([
        ("cry1_an139_phr", "CRY1", "c", r"CRY1 \texttt{AN139}: open Trp399 exposes $W_{\mathrm{E}}$ ($-14.6\ \mathrm{kcal/mol}$)"),
        ("cry2_7v8z", "CRY2", "d", r"CRY2 \texttt{7V8Z}: closed Trp417 encloses $W_{\mathrm{C}}, W_{\mathrm{E}}$ ($-19.0\ \mathrm{kcal/mol}$)"),
    ]):
        ax_p = fig.add_subplot(gs[1, idx])
        panel_tag(ax_p, tag, x=-0.06, y=1.06)
        pdb_p = VER / f"structures/{sid}/dry/{sid}_dry.pdb"
        lig_p = VER / f"structures/{sid}/inputs/ligand_pH7.sdf"
        ref_p = REF_CRY1_PDB if iso == "CRY1" else REF_CRY2_PDB
        sites = read_csv(EXP / (
            "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv" if iso == "CRY1"
            else "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv"
        ))
        kmap = ({"CRY1_W01": "WA1", "CRY1_W02": "WA2", "CRY1_W04": "WC", "CRY1_W18": "WE"}
                if iso == "CRY1" else
                {"CRY2_W01": "WA1", "CRY2_W02": "WA2", "CRY2_W06": "WC", "CRY2_W03": "WE"})
        scol = "marine" if iso == "CRY1" else "tv_orange"
        ps = []
        for r in sites:
            if r["site_id"] in kmap:
                lb = kmap[r["site_id"]]
                x, y, z = float(r["centroid_x_A"]), float(r["centroid_y_A"]), float(r["centroid_z_A"])
                wcol = "tv_blue" if lb in ("WA1", "WA2") else ("tv_red" if lb == "WE" else "deepteal")
                ps.append(
                    f"pseudoatom w_{lb}, pos=[{x:.3f}, {y:.3f}, {z:.3f}], label={lb}\n"
                    f"show spheres, w_{lb}\nset sphere_scale, 0.46, w_{lb}\ncolor {wcol}, w_{lb}\n"
                    f"distance hb_{lb}, w_{lb}, ((pock or lig) and (elem N,O)), 3.6\nhide labels, hb_{lb}\ncolor grey45, hb_{lb}\n"
                )
        pml = (
            f"load {ref_p}, ref_frame\n"
            f"load {pdb_p}, rec\n"
            f"load {lig_p}, lig\n"
            "align rec and name CA, ref_frame and name CA\n"
            "matrix_copy rec, lig\n"
            "delete ref_frame\n"
            "hide everything, rec\n"
            "select pock, byres (rec within 4.2 of lig)\n"
            "show cartoon, rec within 10.0 of lig\nset cartoon_transparency, 0.74, rec\ncolor grey80, rec\n"
            f"show sticks, pock and not elem H\nset stick_radius, 0.16, pock\ncolor {scol}, (pock and elem C)\nutil.cnc('pock')\n"
            "show sticks, lig and not elem H\nset stick_radius, 0.21, lig\ncolor smudge, (lig and elem C)\nutil.cnc('lig')\n"
            "set dash_width, 2.4\nset dash_gap, 0.25\nset label_font_id, 7\nset label_size, 20\nset label_color, black\nset label_outline_color, white\n"
            "set label_position, [0.8, 0.8, 0.8]\n"
            + "".join(ps)
            + "orient (lig or w_WA1 or w_WE)\nzoom (lig or w_WA1 or w_WA2 or w_WE), 2.1\n"
        )
        im = run_pymol_ray(pml, width=1050, height=740)
        if im is not None:
            ax_p.imshow(im)
        ax_p.axis("off")
        ax_p.text(0.50, -0.04, note, transform=ax_p.transAxes, ha="center", va="top", fontsize=7.1)

    out_png = out_dir / "F5_gci_sites_and_3d_interactions.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.94, bottom=0.07)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 5 Commentary: Active-Boundary Confinement and Isoform-Specific CRY1 versus CRY2 Hydration Stability\n\n"
        "- **Panel a**: Difference between permeable and active-boundary GCI free energies (`mean +- SD` across `8` seeds) "
        "on enclosed cavities (`Hsp90 3RLP`, `Thrombin 2ZFF`) versus an open solvent-exposed groove (`TAF1(2) 5I1Q`).\n"
        "- **Panel b**: Coupled 36-window GCI site hydration free energies `Delta G_hyd` (`kcal/mol`) across homologous "
        "sites `WA1`, `WA2`, `WC`, and `WE` in representative CRY1 (`AN139`, `7DLI`) and CRY2 (`7V8Z`, `mean +- SD`).\n"
        "- **Panels c, d**: Ray-traced 3D pocket hydrogen-bond networks explaining weaker entrance water `WE` binding in "
        "open `Trp399-out` CRY1 (`AN139`) versus enclosed stabilization in `Trp417-in` CRY2 (`7V8Z`).",
    )


def _render_lead_in_water_network_3d(isoform: str) -> np.ndarray | None:
    """Ray-trace selected ITbM lead sitting inside the CRY1 (7DLI) or CRY2 (7V8Z) water network."""
    poses_dir = EXP / "cry1_cry2_itbm_water_leads/data/champion_poses"
    if isoform == "CRY1":
        pdb_p = VER / "structures/cry1_7dli/dry/cry1_7dli_dry.pdb"
        sdf_p = poses_dir / "champ_03_cry1_7dli_ITBM_14823.sdf"
        ref_p = REF_CRY1_PDB
        sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv")
        kmap = {"CRY1_W01": "WA1", "CRY1_W02": "WA2", "CRY1_W04": "WC", "CRY1_W18": "WE"}
        pcol, scol, lcol = "lightblue", "marine", "tv_green"
    else:
        pdb_p = VER / "structures/cry2_7v8z/dry/cry2_7v8z_dry.pdb"
        sdf_p = poses_dir / "champ_02_cry2_7v8z_ITBM_00155.sdf"
        ref_p = REF_CRY2_PDB
        sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
        kmap = {"CRY2_W01": "WA1", "CRY2_W02": "WA2", "CRY2_W06": "WC", "CRY2_W03": "WE"}
        pcol, scol, lcol = "wheat", "tv_orange", "cyan"

    if not (pdb_p.is_file() and sdf_p.is_file() and ref_p.is_file()):
        return None
    ps = []
    for r in sites:
        if r["site_id"] in kmap:
            lb = kmap[r["site_id"]]
            x, y, z = float(r["centroid_x_A"]), float(r["centroid_y_A"]), float(r["centroid_z_A"])
            wcol = "tv_blue" if lb in ("WA1", "WA2") else ("tv_red" if lb == "WE" else "deepteal")
            ps.append(
                f"pseudoatom nw_{lb}, pos=[{x:.3f}, {y:.3f}, {z:.3f}], label={lb}\n"
                f"show spheres, nw_{lb}\nset sphere_scale, 0.45, nw_{lb}\ncolor {wcol}, nw_{lb}\n"
                f"distance lhb_{lb}, nw_{lb}, ((lead or pock) and (elem N,O)), 3.6\nhide labels, lhb_{lb}\ncolor forest, lhb_{lb}\n"
            )
    pml = (
        f"load {ref_p}, ref_frame\n"
        f"load {pdb_p}, rec\nload {sdf_p}, lead\n"
        "align rec and name CA, ref_frame and name CA\n"
        "matrix_copy rec, lead\n"
        "delete ref_frame\n"
        "hide everything, rec\nselect pock, byres (rec within 4.3 of lead)\n"
        f"show cartoon, rec within 10.5 of lead\nset cartoon_transparency, 0.72, rec\ncolor {pcol}, rec\n"
        f"show sticks, pock and not elem H\nset stick_radius, 0.15, pock\ncolor {scol}, (pock and elem C)\nutil.cnc('pock')\n"
        f"show sticks, lead and not elem H\nset stick_radius, 0.24, lead\ncolor {lcol}, (lead and elem C)\nutil.cnc('lead')\n"
        "set dash_width, 2.5\nset label_font_id, 7\nset label_size, 20\nset label_color, black\nset label_outline_color, white\n"
        "set label_position, [0.8, 0.8, 0.8]\n"
        + "".join(ps)
        + "orient (lead or nw_WA1 or nw_WA2)\nzoom (lead or nw_WA1 or nw_WA2 or nw_WE), 2.1\n"
    )
    return run_pymol_ray(pml, width=1080, height=760)


def draw_f6_cry1_cry2_leads_4panel(out_dir: Path) -> None:
    """Fig. 6: 4-panel figure requested in corrections.docx:
    Top (a, b): CRY1 and CRY2 3D pocket water networks with selected ITbM leads bound.
    Bottom (c, d): Top 3 CRY1 leads and Top 3 CRY2 leads in 2D with hydrated score, polarizable water gain, and packing.
    """
    smiles_map = load_smiles_map()
    c1_rows = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry1_three_top10_lists.csv")[:3]
    c2_rows = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry2_three_top10_lists.csv")[:3]

    fig = plt.figure(figsize=(183.0 / 25.4, 118.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 2, height_ratios=[1.12, 1.0], hspace=0.25, wspace=0.24)

    for idx, (iso, tag, cap) in enumerate([
        ("CRY1", "a", r"CRY1 \texttt{7DLI} network + \texttt{ITBM\_14823} ($\Delta E_{\mathrm{hyd}}=-8.94\ \mathrm{kcal/mol}$)"),
        ("CRY2", "b", r"CRY2 \texttt{7V8Z} network + \texttt{ITBM\_00155} ($f_{\mathrm{pack}}=0.82$, Trp417-in)"),
    ]):
        ax_top = fig.add_subplot(outer[0, idx])
        panel_tag(ax_top, tag, x=-0.04, y=1.05)
        im = _render_lead_in_water_network_3d(iso)
        if im is not None:
            ax_top.imshow(im)
        ax_top.axis("off")
        ax_top.text(0.50, -0.03, cap, transform=ax_top.transAxes, ha="center", va="top", fontsize=7.0)

    for col_idx, (rows, tag, col_hex, iso_lbl) in enumerate([
        (c1_rows, "c", PAL["cry1"], "CRY1"),
        (c2_rows, "d", PAL["cry2"], "CRY2"),
    ]):
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1, col_idx], wspace=0.16)
        for m_i, r in enumerate(rows):
            ax_m = fig.add_subplot(sub_gs[0, m_i])
            if m_i == 0:
                panel_tag(ax_m, tag, x=-0.20, y=1.22)
            cid = r["compound_id"]
            mol_rgb = rdkit_mol_image(smiles_map[cid], width=420, height=280)
            ax_m.imshow(mol_rgb)
            ax_m.set_xticks([])
            ax_m.set_yticks([])
            for sp in ax_m.spines.values():
                sp.set_visible(True)
                sp.set_edgecolor(col_hex)
                sp.set_linewidth(0.8)
            cid_tex = cid.replace("_", r"\_")
            sc = float(r["hydrated_water_lead_score"])
            gn = float(r["hydrated_vs_dry_gain_kcal"])
            pk = float(r["packing_fraction"])
            ax_m.set_title(rf"\textbf{{{iso_lbl} \#{m_i+1}}}" "\n" rf"\texttt{{{cid_tex}}}", fontsize=5.8, pad=3, linespacing=1.15)
            ax_m.text(0.50, -0.06,
                      rf"$S_{{\mathrm{{hyd}}}}={sc:.2f}$" "\n"
                      rf"$\Delta E_{{\mathrm{{hyd}}}}=-{gn:.2f}$" "\n"
                      rf"$f_{{\mathrm{{pack}}}}={pk:.2f}$",
                      transform=ax_m.transAxes, ha="center", va="top", fontsize=5.6, linespacing=1.22)

    out_png = out_dir / "F6_cry1_cry2_leads_4panel.png"
    fig.subplots_adjust(left=0.04, right=0.985, top=0.95, bottom=0.13)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 6 Commentary: Four-Panel 3D CRY1 and CRY2 Hydrated Lead Poses and Top-3 Selected Lead Molecules\n\n"
        "- **Panels a, b**: Ray-traced 3D CRY1 (`7DLI`) and CRY2 (`7V8Z`) FAD-pocket water networks showing selected "
        "compact ITbM leads forming cooperative hydrogen-bond bridges with conserved histidine anchor waters `WA1` and `WA2`.\n"
        "- **Panels c, d**: 2D pH 7.0 chemical structures of the top 3 CRY1 leads (`ITBM_12463`, `ITBM_12774`, `ITBM_07686`) "
        "and top 3 CRY2 leads (`ITBM_15704`, `ITBM_32987`, `ITBM_09932`) annotated with hydrated network score `S_hyd`, "
        "polarizable hydration stabilization `Delta E_hyd` (`kcal/mol`), and 3D pocket packing fraction `f_pack`.",
    )


def draw_f7_dynamic_stability_and_bedroc(out_dir: Path) -> None:
    """Fig. 7: (a) 27.5 ns unrestrained lead pose RMSD & W01/W02 anchor retention per anchor structure,
    (b) Clean average BEDROC_20 bar chart across 13 CRY1 crystals,
    (c) Pocket-packing schematic showing why compact leads fit with waters while oversized native ligands exceed 0.85.
    """
    champ24 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/champion_gcmc_24_runs.csv")
    bed13 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry1_13crystal_per_structure_benchmark.csv")
    holo18 = read_csv(EXP / "cavity_dipole_loch_cry_acceptance/data/cry_holo_water_f1_ranking_18.csv")
    c1_top = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry1_three_top10_lists.csv")[:10]

    fig = plt.figure(figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.08, 0.95, 1.08], wspace=0.38)

    # Panel a: 27.5 ns ligand RMSD vs W01/W02 anchor water occupancy across CRY1 vs CRY2 trajectories
    ax_a = fig.add_subplot(gs[0])
    clean_ax(ax_a)
    panel_tag(ax_a, "a", x=-0.22)
    c1_r = [r for r in champ24 if r["isoform"] == "CRY1"]
    c2_r = [r for r in champ24 if r["isoform"] == "CRY2"]
    ax_a.axvline(2.50, ls="--", lw=0.75, color="#94A3B8", label=r"$2.5\ \mathrm{\AA}$ pose bound")
    ax_a.scatter([float(r["ligand_heavy_rmsd_A"]) for r in c1_r],
                 [float(r["w01_w02_anchor_occupancy"]) for r in c1_r],
                 s=24, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.4,
                 alpha=0.85, label=r"CRY1 ($n=18$)", zorder=3)
    ax_a.scatter([float(r["ligand_heavy_rmsd_A"]) for r in c2_r],
                 [float(r["w01_w02_anchor_occupancy"]) for r in c2_r],
                 s=30, marker="^", facecolor=PAL["cry2"], edgecolor="white", lw=0.4,
                 alpha=0.92, label=r"CRY2 ($n=6$)", zorder=4)
    ax_a.set_xlim(0.8, 7.3)
    ax_a.set_ylim(0.28, 1.05)
    ax_a.set_xlabel(r"Ligand heavy-atom RMSD (\AA)")
    ax_a.set_ylabel(r"Anchor $W_{\mathrm{A1}}/W_{\mathrm{A2}}$ occupancy")
    ax_a.legend(frameon=False, loc="lower left", fontsize=6.2, handletextpad=0.3)

    # Panel b: Average BEDROC (alpha=20) bar chart across 13 CRY1 holo crystals including E3 no-rigid-penalty ablation
    ax_b = fig.add_subplot(gs[1])
    clean_ax(ax_b)
    panel_tag(ax_b, "b", x=-0.24)
    e3_pc = read_csv(EXP / "cry1_cry2_packing_ablation_and_cry2_bench/data/cry1_13crystal_ablation_per_crystal.csv")
    b_sz = [float(r["bedroc20_neg_heavy"]) for r in bed13]
    b_hy = [float(r["bedroc20_hydrated"]) for r in bed13]
    b_nr = [float(r["bedroc20_shyd_no_rigid_clash_size_pen"]) for r in e3_pc]
    b_dr = [float(r["bedroc20_dry"]) for r in bed13]
    means_bed = [mean_sd(b_sz)[0], mean_sd(b_hy)[0], mean_sd(b_nr)[0], mean_sd(b_dr)[0]]
    sds_bed = [mean_sd(b_sz)[1], mean_sd(b_hy)[1], mean_sd(b_nr)[1], mean_sd(b_dr)[1]]
    xb = np.arange(4)
    ax_b.bar(xb, means_bed, width=0.52, color=[PAL["dry"], PAL["spo"], PAL["gold"], PAL["cry1"]],
             edgecolor="#1E293B", lw=0.75, yerr=sds_bed, capsize=2.5, error_kw={"lw": 0.8})
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(["Size base", "Hydrated", "No rigid pen.", "Dry CNN"],
                         fontsize=5.8, rotation=22, ha="right", rotation_mode="anchor")
    ax_b.set_xlim(-0.62, 3.62)
    ax_b.set_ylim(0.0, 1.02)
    ax_b.set_ylabel(r"Mean $\mathrm{BEDROC}_{\alpha=20}$")

    # Panel c: Pocket packing fraction distribution explaining compact hydrated leads vs large native crystal scaffolds
    ax_c = fig.add_subplot(gs[2])
    clean_ax(ax_c)
    panel_tag(ax_c, "c", x=-0.22)
    c1_nat_pack = [float(r["packing_fraction"]) for r in holo18 if r["isoform"] == "CRY1"]
    c1_lead_pack = [float(r["packing_fraction"]) for r in c1_top]
    ax_c.axvline(0.85, ls="--", lw=0.85, color=PAL["cry2"], label=r"$f_{\mathrm{pack}} = 0.85$ limit")
    ax_c.scatter(c1_lead_pack, np.random.default_rng(7).normal(1.0, 0.06, len(c1_lead_pack)),
                 s=26, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.4, label="Selected leads")
    ax_c.scatter(c1_nat_pack, np.random.default_rng(11).normal(0.0, 0.06, len(c1_nat_pack)),
                 s=26, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.4, label="Native crystals")
    ax_c.set_yticks([0.0, 1.0])
    ax_c.set_yticklabels(["Native\nholo", "Hydrated\nleads"])
    ax_c.set_xlim(0.48, 1.05)
    ax_c.set_ylim(-0.45, 1.55)
    ax_c.set_xlabel(r"Pocket packing fraction $f_{\mathrm{pack}}$")
    ax_c.legend(frameon=False, loc="upper left", fontsize=6.1, handletextpad=0.3)

    out_png = out_dir / "F7_dynamic_stability_and_bedroc.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.90, bottom=0.25)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 7 Commentary: Dynamic 27.5 ns Lead Stability, Mean Early Recognition, and Pocket-Packing Tradeoff\n\n"
        "- **Panel a**: Unrestrained `27.5 ns` Loch GCMC+MD ligand heavy-atom RMSD (`A`) versus conserved `WA1/WA2` anchor "
        "occupancy across `24` trajectories (`18` CRY1, `6` CRY2).\n"
        "- **Panel b**: Mean `+- SD` within-crystal early recognition (`BEDROC` at `alpha = 20`) across `13` holo CRY1 "
        "crystals comparing negative heavy-atom size, compact hydrated scoring, no-rigid-penalty hydrated ablation (`+0.24` rescue), and dry CNN docking.\n"
        "- **Panel c**: 3D pocket packing fraction `f_pack` showing compact selected leads (`<= 0.85`, preserving room for "
        "retained waters) versus larger induced-fit native crystal ligands (`up to 0.98`).",
    )


def draw_supplementary_figures(out_dir: Path) -> None:
    """Render cohesive LaTeX-typeset Supplementary Figures SF1..SF8."""
    # SF1: 22-window ring-breaking phase-space overlap + Hsp90 Top-10 companion reuse/composite
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300)
    clean_ax(ax1)
    panel_tag(ax1, "a", x=-0.18)
    edges = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_edges.csv")
    e_lbls = [r["edge_id"].replace("hsp90_cmpd_", "C").replace("__to__cmpd_", r"$\to$C") for r in edges]
    y_idx = np.arange(len(edges))
    ax1.barh(y_idx - 0.17, [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges],
             height=0.33, color=PAL["dry"], label="Dry-solvated")
    ax1.barh(y_idx + 0.17, [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges],
             height=0.33, color=PAL["spo"], label="GCMC-seeded")
    ax1.set_yticks(y_idx)
    ax1.set_yticklabels(e_lbls, fontsize=5.8)
    ax1.set_xlabel(r"$|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax1.legend(frameon=False, loc="lower right")

    panel_tag(ax2, "b", x=-0.06)
    pymol_hsp = EXP / "hsp90_3rlp_pymol_visuals/figures/pymol_04_crystal_vs_gcmc_seeded_cmpd9.png"
    if pymol_hsp.is_file():
        ax2.imshow(np.asarray(Image.open(pymol_hsp).convert("RGB")))
    ax2.axis("off")
    sf1 = out_dir / "SF1_hsp90_per_edge_and_ring_overlap.png"
    fig.subplots_adjust(left=0.13, right=0.985, top=0.91, bottom=0.16, wspace=0.22)
    fig.savefig(sf1, dpi=300)
    plt.close(fig)
    write_sidecar(sf1, "# Fig. S1 Commentary: Per-edge Hsp90 3RLP errors, 22-window ring-breaking rescue, and C9 3D clash view.")

    # SF2: Section 2.2 Structure Preparation Validation (24 crystals NPT pocket RMSD, Ramachandran, pocket volume)
    ver24 = read_csv(VER / "data/verified_structures_24.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 64.0 / 25.4), dpi=300)
    clean_ax(ax1)
    clean_ax(ax2)
    panel_tag(ax1, "a", x=-0.18)
    panel_tag(ax2, "b", x=-0.25)
    for iso, col, mk in [("CRY1", PAL["cry1"], "o"), ("CRY2", PAL["cry2"], "s")]:
        sub = [r for r in ver24 if r["isoform"] == iso and r["pocket"] == "FAD"]
        ax1.scatter([float(r["pocket_cavity_volume_A3"]) for r in sub],
                    [float(r["pocket_ca_rmsd_A"]) for r in sub],
                    s=26, marker=mk, facecolor=col, edgecolor="white", lw=0.4, label=iso)
        ax2.scatter([float(r["pocket_ca_rmsd_A"]) for r in sub],
                    [100.0 * float(r["ramachandran_allowed_frac"]) for r in sub],
                    s=26, marker=mk, facecolor=col, edgecolor="white", lw=0.4, label=iso)
    ax1.set_xlabel(r"FAD pocket volume ($\mathrm{\AA}^3$)")
    ax1.set_ylabel(r"Pocket $\mathrm{C}_\alpha$ RMSD (\AA)")
    ax1.legend(frameon=False)
    ax2.set_xlabel(r"Pocket $\mathrm{C}_\alpha$ RMSD (\AA)")
    ax2.set_ylabel(r"Allowed Ramachandran (\%)")
    sf2 = out_dir / "SF2_cryptochrome_structure_validation.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.18, wspace=0.30)
    fig.savefig(sf2, dpi=300)
    plt.close(fig)
    write_sidecar(sf2, "# Fig. S2 Commentary: NPT pocket C-alpha RMSD, pocket volume, and Ramachandran quality across 24 structures.")

    # SF3: Holo water-site F1 across 13 CRY1 and 5 CRY2 crystals
    holo18 = read_csv(EXP / "cavity_dipole_loch_cry_acceptance/data/cry_holo_water_f1_ranking_18.csv")
    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 62.0 / 25.4), dpi=300)
    clean_ax(ax)
    s_ord = sorted(holo18, key=lambda r: -float(r["pooled_water_f1"]))
    cols = [PAL["cry1"] if r["isoform"] == "CRY1" else PAL["cry2"] for r in s_ord]
    ax.bar(np.arange(len(s_ord)), [float(r["pooled_water_f1"]) for r in s_ord], color=cols, edgecolor="#1E293B", lw=0.65)
    ax.set_xticks(np.arange(len(s_ord)))
    ax.set_xticklabels([r["structure_id"].replace("cry1_", "C1:").replace("cry2_", "C2:").replace("_", r"\_") for r in s_ord],
                       rotation=40, ha="right", fontsize=6.0)
    ax.set_ylabel(r"Hungarian water-site recovery $F_1$")
    sf3 = out_dir / "SF3_holo_water_f1_per_crystal.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.94, bottom=0.28)
    fig.savefig(sf3, dpi=300)
    plt.close(fig)
    write_sidecar(sf3, "# Fig. S3 Commentary: Per-crystal Hungarian 1.4 A water-site recovery F1 across 13 CRY1 and 5 CRY2 holo crystals.")

    # SF4: Per-seed Screened 6D SPO-GCMC vs SPO-v1 vs Cavity-only vs Uniform (E1) + 16-state discrete Rosenbluth parity
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    st16 = read_csv(EXP / "cavity_dipole_literature_equivalence/data/state_formula_parity_16.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 66.0 / 25.4), dpi=300)
    clean_ax(ax1)
    clean_ax(ax2)
    panel_tag(ax1, "a", x=-0.18)
    panel_tag(ax2, "b", x=-0.25)
    sx = np.arange(len(e1_5m))
    ax1.plot(sx, [float(r["uniform_acc_pct"]) for r in e1_5m], "o--", color=PAL["dry"], lw=0.9, ms=3.8, label="Uniform Loch")
    ax1.plot(sx, [float(r["cavity_acc_pct"]) for r in e1_5m], "s-", color=PAL["polar"], lw=0.95, ms=3.8, label="3D Cavity-only")
    ax1.plot(sx, [float(r["spo_v1_acc_pct"]) for r in e1_5m], "v:", color=PAL["cry1"], lw=1.0, ms=4.0, label="6D SPO-v1")
    ax1.plot(sx, [float(r["spo_screened_acc_pct"]) for r in e1_5m], "^-", color=PAL["spo"], lw=1.2, ms=4.5, label="Screened 6D SPO-GCMC")
    ax1.set_xticks(sx)
    ax1.set_xticklabels([f"S{i}" for i in sx])
    ax1.set_ylim(-0.005, 0.245)
    ax1.set_xlabel("Independent paired trajectory seed")
    ax1.set_ylabel(r"Coupled PME acceptance (\%)")
    ax1.legend(frameon=False, fontsize=5.8, loc="upper left", ncol=2, columnspacing=0.8, handletextpad=0.3)

    rx = [float(r["discrete_rosenbluth_k64_joint_acc"]) for r in st16]
    ry = [float(r["csbrt_joint_2stage_acc"]) for r in st16]
    ax2.plot([0, 1.03], [0, 1.03], ls="--", lw=0.75, color="#94A3B8")
    ax2.scatter(rx, ry, s=24, facecolor=PAL["spo"], edgecolor="white", lw=0.4)
    ax2.set_xlabel(r"64-trial orientational bias acceptance")
    ax2.set_ylabel(r"Continuum SPO-GCMC acceptance")
    sf4 = out_dir / "SF4_spo_per_seed_and_orientational_parity.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.18, wspace=0.30)
    fig.savefig(sf4, dpi=300)
    plt.close(fig)
    write_sidecar(
        sf4,
        "# Fig. S4 Commentary: Per-seed Screened 6D SPO-GCMC versus SPO-v1, 3D Cavity-only, and Uniform Loch, plus Continuum Parity\n\n"
        "- **Panel a**: Coupled CUDA particle-mesh Ewald acceptance across `8` paired seeds on holo CRY2 `7V8Z` from "
        "`cry2_7v8z_cuda_pme_5mode_8.csv`, comparing uniform Loch, 3D cavity-only proposals, static-grid `6D SPO-v1`, and "
        "`Screened 6D SPO-GCMC` (`+0.145%` over uniform, `+0.061%` over 3D cavity-only, `+0.074%` over SPO-v1).\n"
        "- **Panel b**: Agreement between continuum SPO-GCMC acceptance and 64-trial orientational importance sampling.",
    )

    # SF5: Coupled 36-window GCI TI vs 1D BAR/MBAR parity (r = 0.99) + bidirectional hysteresis (Thrombin, EV-A71 Uniform, EV-A71 Screened SPO-GCMC)
    tasks48 = read_csv(EXP / "cry1_cry2_fad_gci_titrations/data/fad_gci_tasks_48.csv")
    thr_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_thrombin_2zff_s1.csv")
    ev_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_ev71_2a_hs001.csv")
    e6_hys = read_csv(EXP / "ev71_spo_bidirectional_hysteresis_closure/data/e6_paired_ev71_spo_vs_uniform_8.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 66.0 / 25.4), dpi=300)
    clean_ax(ax1)
    clean_ax(ax2)
    panel_tag(ax1, "a", x=-0.18)
    panel_tag(ax2, "b", x=-0.25)
    tx = [float(r["dg_ross2017_kcal_mol"]) for r in tasks48]
    ty = [float(r["dg_mbar_kcal_mol"]) for r in tasks48]
    lo, hi = min(tx + ty) - 2.0, max(tx + ty) + 2.0
    ax1.plot([lo, hi], [lo, hi], ls="--", lw=0.75, color="#94A3B8")
    ax1.scatter(tx, ty, s=22, facecolor=PAL["cry1"], edgecolor="white", lw=0.4)
    ax1.set_xlabel(r"Thermodynamic integration $\Delta G$ (kcal/mol)")
    ax1.set_ylabel(r"Multistate BAR $\Delta G$ (kcal/mol)")

    th_vals = [float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in thr_hys]
    ev_uni_vals = [float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in ev_hys]
    ev_spo_vals = [float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in e6_hys]
    ax2.axhline(0.0, ls="--", lw=0.75, color="#94A3B8")
    ax2.bar([0, 1, 2],
            [mean_sd(th_vals)[0], mean_sd(ev_uni_vals)[0], mean_sd(ev_spo_vals)[0]],
            width=0.52,
            color=[PAL["cry1"], PAL["cry2"], PAL["spo"]],
            edgecolor="#1E293B", lw=0.75,
            yerr=[mean_sd(th_vals)[1], mean_sd(ev_uni_vals)[1], mean_sd(ev_spo_vals)[1]],
            capsize=2.8, error_kw={"lw": 0.8})
    ax2.set_xticks([0, 1, 2])
    ax2.set_xticklabels(["Thrombin 2ZFF\n(uniform)", "EV-A71 2A\n(uniform)", "EV-A71 2A\n(SPO-GCMC)"], fontsize=6.4)
    ax2.set_ylabel(r"Wet $-$ dry hysteresis (kcal/mol)")
    sf5 = out_dir / "SF5_gci_bar_parity_and_hysteresis.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.19, wspace=0.35)
    fig.savefig(sf5, dpi=300)
    plt.close(fig)
    write_sidecar(
        sf5,
        "# Fig. S5 Commentary: GCI Thermodynamic Integration vs Multistate BAR Parity and Bidirectional Hysteresis Closure\n\n"
        "- **Panel a**: Coupled 36-window GCI thermodynamic integration versus multistate BAR across `48` tasks (`r = 0.99`).\n"
        "- **Panel b**: Wet-minus-dry starting hysteresis (`mean +- SD`, `kcal/mol`) across `8` seeds comparing single-water "
        "Thrombin `2ZFF` (`-0.29 ± 0.93`), multi-water `EV-A71 2A` under uniform Loch (`-5.75 ± 1.00`), and `EV-A71 2A` under "
        "screened SPO-GCMC (`-1.47 ± 1.00 kcal/mol`, `9.62x` acceptance speedup, `-4.28 kcal/mol` absolute hysteresis drop).",
    )

    # SF6: MACE-POLAR-1M vs UMA three-body water bridging + classical 0.00 kcal/mol reference + active pocket residue profile
    lowo1 = read_csv(EXP / "cry1_cry2_mace_uma_interactions/data/cry1_holo_lowo.csv")
    lowo2 = read_csv(EXP / "cry1_cry2_mace_uma_interactions/data/cry2_holo_lowo.csv")
    loro1 = [r for r in read_csv(EXP / "cry1_cry2_mace_uma_interactions/data/loro_26_residues_cry1.csv") if int(r["n_in_cutout"]) > 0]
    loro1 = sorted(loro1, key=lambda r: float(r["mean_loro_mace_polar_kcal"]))[:10]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 66.0 / 25.4), dpi=300)
    clean_ax(ax1)
    clean_ax(ax2)
    panel_tag(ax1, "a", x=-0.18)
    panel_tag(ax2, "b", x=-0.22)
    ax1.plot([-2.8, 1.8], [-2.8, 1.8], ls="--", lw=0.75, color="#94A3B8")
    ax1.axhline(0.0, ls=":", lw=0.85, color=PAL["dry"], label=r"Fixed-charge MM ($0.00$)")
    ax1.axvline(0.0, ls=":", lw=0.85, color=PAL["dry"])
    ax1.scatter([float(r["delta3_mace_polar_kcal"]) for r in lowo1],
                [float(r["delta3_uma_kcal"]) for r in lowo1],
                s=20, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"CRY1 ($R^2=0.59$)")
    ax1.scatter([float(r["delta3_mace_polar_kcal"]) for r in lowo2],
                [float(r["delta3_uma_kcal"]) for r in lowo2],
                s=22, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label=r"CRY2 ($R^2=0.65$)")
    ax1.set_xlabel(r"MACE-POLAR-1M $\Delta^{(3)}E$ (kcal/mol)")
    ax1.set_ylabel(r"UMA $\Delta^{(3)}E$ (kcal/mol)")
    ax1.legend(frameon=False, fontsize=5.8, loc="upper left")

    ry = np.arange(len(loro1))
    ax2.barh(ry - 0.17, [float(r["mean_loro_mace_polar_kcal"]) for r in loro1], height=0.33, color=PAL["cry1"], label="MACE-POLAR-1M")
    ax2.barh(ry + 0.17, [float(r["mean_loro_uma_kcal"]) for r in loro1], height=0.33, color=PAL["polar"], label="UMA")
    ax2.set_yticks(ry)
    ax2.set_yticklabels([r["residue_id"] for r in loro1], fontsize=6.3)
    ax2.set_xlabel(r"Residue $\Delta E_{\mathrm{LORO}}$ (kcal/mol)")
    ax2.legend(frameon=False, fontsize=6.0, loc="upper left")
    sf6 = out_dir / "SF6_mace_polar_vs_uma_bridging.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.18, wspace=0.34)
    fig.savefig(sf6, dpi=300)
    plt.close(fig)
    write_sidecar(
        sf6,
        "# Fig. S6 Commentary: Polarizable MACE-POLAR-1M and UMA Three-Body Water Bridging vs Fixed-Charge Reference\n\n"
        "- **Panel a**: Leave-one-water-out cooperative three-body water-bridging energies (`kcal/mol`) across holo CRY1 (`R^2 = 0.59`) "
        "and CRY2 (`R^2 = 0.65`) pocket sites versus the exact classical fixed-charge `0.00 kcal/mol` additive baseline (dotted lines). "
        "Benchmarking (`E5`) confirms exact `0.00` three-body energy in AMBER/OpenFF/TIP3P across all `66` CRY1 and `28` CRY2 sites, "
        "polarizable magnitudes of `0.36` (CRY1) and `0.46 kcal/mol` (CRY2), and Hsp90 wet interaction parity (`Spearman = 0.98`, "
        "triad three-body parity `0.94`).\n"
        "- **Panel b**: Top `10` active CRY1 flavin-pocket residue contributions (`Delta E_LORO`, `kcal/mol`).",
    )

    # SF7: Full Top-10 CRY1, Top-10 CRY2, and 3 Dual-Isoform ITbM candidates (packing vs score + 3 dual-isoform 2D cards)
    smiles_map = load_smiles_map()
    c1_30 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry1_three_top10_lists.csv")[:10]
    c2_30 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry2_three_top10_lists.csv")[:10]
    champs = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/dual_isoform_champions_3.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 72.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(1, 4, width_ratios=[1.35, 0.85, 0.85, 0.85], wspace=0.22)
    ax0 = fig.add_subplot(gs[0])
    clean_ax(ax0)
    panel_tag(ax0, "a", x=-0.22)
    ax0.axvline(0.85, ls="--", lw=0.75, color="#94A3B8")
    ax0.scatter([float(r["packing_fraction"]) for r in c1_30], [float(r["hydrated_water_lead_score"]) for r in c1_30],
                s=24, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.4, label="CRY1 Top-10")
    ax0.scatter([float(r["packing_fraction"]) for r in c2_30], [float(r["hydrated_water_lead_score"]) for r in c2_30],
                s=24, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.4, label="CRY2 Top-10")
    ax0.set_xlim(0.48, 0.89)
    ax0.set_ylim(9.84, 10.90)
    ax0.set_xlabel(r"Packing fraction $f_{\mathrm{pack}}$")
    ax0.set_ylabel(r"Hydrated score $S_{\mathrm{hyd}}$")
    ax0.legend(frameon=False, fontsize=6.0, loc="upper right")

    for i, ch in enumerate(champs[:3]):
        axm = fig.add_subplot(gs[i + 1])
        if i == 0:
            panel_tag(axm, "b", x=-0.10, y=1.08)
        cid = ch["compound_id"]
        axm.imshow(rdkit_mol_image(smiles_map[cid], width=380, height=280))
        axm.set_xticks([])
        axm.set_yticks([])
        for sp in axm.spines.values():
            sp.set_edgecolor(PAL["gold"])
            sp.set_linewidth(0.85)
        cid_t = cid.replace("_", r"\_")
        axm.set_title(rf"Dual \#{i+1}: \texttt{{{cid_t}}}", fontsize=6.5, pad=3)
        axm.text(0.5, -0.05,
                 rf"CRY1 rank \#{ch['cry1_rank']} ($S={float(ch['cry1_hydrated_score']):.2f}$)" "\n"
                 rf"CRY2 rank \#{ch['cry2_rank']} ($S={float(ch['cry2_hydrated_score']):.2f}$)",
                 transform=axm.transAxes, ha="center", va="top", fontsize=5.9)
    sf7 = out_dir / "SF7_top10_packing_and_dual_leads.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.90, bottom=0.20)
    fig.savefig(sf7, dpi=300)
    plt.close(fig)
    write_sidecar(sf7, "# Fig. S7 Commentary: Top-10 CRY1 and CRY2 hydrated score versus packing profiles and all 3 dual-isoform leads.")

    # SF8: Full per-crystal 13-complex CRY1 BEDROC_20 comparison (moved from Main Fig. 7b to SI per corrections.docx!)
    bed13 = read_csv(EXP / "cry1_cry2_itbm_water_leads/data/cry1_13crystal_per_structure_benchmark.csv")
    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 62.0 / 25.4), dpi=300)
    clean_ax(ax)
    bx = np.arange(len(bed13))
    ax.bar(bx - 0.18, [float(r["bedroc20_hydrated"]) for r in bed13], width=0.35, color=PAL["spo"], edgecolor="#1E293B", lw=0.65, label="Hydrated lead score")
    ax.bar(bx + 0.18, [float(r["bedroc20_dry"]) for r in bed13], width=0.35, color=PAL["cry1"], edgecolor="#1E293B", lw=0.65, label="Dry CNN docking")
    ax.set_xticks(bx)
    ax.set_xticklabels([r["holo_crystal_id"].replace("cry1_", "").replace("_", r"\_") for r in bed13], rotation=35, ha="right", fontsize=6.3)
    ax.set_ylim(0.0, 1.05)
    ax.set_ylabel(r"Within-crystal $\mathrm{BEDROC}_{\alpha=20}$")
    ax.legend(frameon=False, loc="upper right")
    sf8 = out_dir / "SF8_per_crystal_cry1_bedroc20.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.94, bottom=0.25)
    fig.savefig(sf8, dpi=300)
    plt.close(fig)
    write_sidecar(sf8, "# Fig. S8 Commentary: Per-crystal early recognition BEDROC (alpha = 20) across all 13 deposited holo CRY1 crystal structures.")

    # SF9: E2 unconfounded apo-vs-holo GCI (CRY1 and CRY2) + E4 unrestrained 5.0 ns top-6 assay leads + crystal controls
    e2_c1_apo = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry1_apo_6kx4_sites_8.csv")
    e2_c1_hma = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry1_holo_minus_apo_8.csv")
    e2_c2_apo = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry2_apo_4i6e_sites_8.csv")
    e2_c2_cmp = read_csv(EXP / "cry1_cry2_unconfounded_apo_holo_gci/data/e2_cry2_7ej9_vs_7v8z_8.csv")
    e4_c1 = read_csv(EXP / "cry1_cry2_top6_assay_leads_spo_md/data/cry1_compound_summary_6.csv")
    e4_c2 = read_csv(EXP / "cry1_cry2_top6_assay_leads_spo_md/data/cry2_compound_summary_6.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 118.0 / 25.4), dpi=300)
    gs9 = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.05], hspace=0.38, wspace=0.32)

    sites_lbls = [
        ("WA1", r"$W_{\mathrm{A1}}$"),
        ("WA2", r"$W_{\mathrm{A2}}$"),
        ("WC", r"$W_{\mathrm{C}}$"),
        ("WE", r"$W_{\mathrm{E}}$"),
    ]
    xs9 = np.arange(len(sites_lbls))
    wb9 = 0.25

    # Panel a: E2 CRY1 apo 6KX4 vs holo AN139 and 7DLI
    ax9a = fig.add_subplot(gs9[0, 0])
    clean_ax(ax9a)
    panel_tag(ax9a, "a", x=-0.19, y=1.08)
    c1_apo_m = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in e2_c1_apo if r["homologous_site"] == hs])[0] for hs, _ in sites_lbls]
    c1_apo_sd = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in e2_c1_apo if r["homologous_site"] == hs])[1] for hs, _ in sites_lbls]
    c1_an_v = [float(next(r["dg_mbar_holo_kcal_mol"] for r in e2_c1_hma if r["holo_structure_id"] == "cry1_an139_phr" and r["homologous_site"] == hs)) for hs, _ in sites_lbls]
    c1_7d_v = [float(next(r["dg_mbar_holo_kcal_mol"] for r in e2_c1_hma if r["holo_structure_id"] == "cry1_7dli" and r["homologous_site"] == hs)) for hs, _ in sites_lbls]
    ax9a.bar(xs9 - wb9, c1_apo_m, width=wb9, color=PAL["dry"], edgecolor="#1E293B", lw=0.65,
             yerr=c1_apo_sd, capsize=2.0, error_kw={"lw": 0.7}, label=r"CRY1 \texttt{6KX4} (apo)")
    ax9a.bar(xs9, c1_an_v, width=wb9, color="#56B4E9", edgecolor="#1E293B", lw=0.65, label=r"CRY1 \texttt{AN139} (holo)")
    ax9a.bar(xs9 + wb9, c1_7d_v, width=wb9, color=PAL["cry1"], edgecolor="#1E293B", lw=0.65, label=r"CRY1 \texttt{7DLI} (holo)")
    ax9a.set_xticks(xs9)
    ax9a.set_xticklabels([lbl for _, lbl in sites_lbls])
    ax9a.set_ylim(-55.0, 0.0)
    ax9a.set_ylabel(r"Site $\Delta G_{\mathrm{hyd}}$ (kcal/mol)")
    ax9a.legend(frameon=False, loc="lower right", fontsize=5.6, handletextpad=0.3)

    # Panel b: E2 CRY2 apo 4I6E vs 7EJ9 (TH301) vs 7V8Z (SHP656)
    ax9b = fig.add_subplot(gs9[0, 1])
    clean_ax(ax9b)
    panel_tag(ax9b, "b", x=-0.19, y=1.08)
    c2_apo_m = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in e2_c2_apo if r["homologous_site"] == hs])[0] for hs, _ in sites_lbls]
    c2_apo_sd = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in e2_c2_apo if r["homologous_site"] == hs])[1] for hs, _ in sites_lbls]
    c2_7ej_m = [mean_sd([float(r["dg_mbar_7ej9_kcal_mol"]) for r in e2_c2_cmp if r["homologous_site"] == hs])[0] for hs, _ in sites_lbls]
    c2_7ej_sd = [mean_sd([float(r["dg_mbar_7ej9_kcal_mol"]) for r in e2_c2_cmp if r["homologous_site"] == hs])[1] for hs, _ in sites_lbls]
    c2_7v8_m = [mean_sd([float(r["dg_mbar_7v8z_kcal_mol"]) for r in e2_c2_cmp if r["homologous_site"] == hs])[0] for hs, _ in sites_lbls]
    c2_7v8_sd = [mean_sd([float(r["dg_mbar_7v8z_kcal_mol"]) for r in e2_c2_cmp if r["homologous_site"] == hs])[1] for hs, _ in sites_lbls]
    ax9b.bar(xs9 - wb9, c2_apo_m, width=wb9, color=PAL["dry"], edgecolor="#1E293B", lw=0.65,
             yerr=c2_apo_sd, capsize=2.0, error_kw={"lw": 0.7}, label=r"CRY2 \texttt{4I6E} (apo)")
    ax9b.bar(xs9, c2_7ej_m, width=wb9, color=PAL["gold"], edgecolor="#1E293B", lw=0.65,
             yerr=c2_7ej_sd, capsize=2.0, error_kw={"lw": 0.7}, label=r"CRY2 \texttt{7EJ9} (\texttt{TH301})")
    ax9b.bar(xs9 + wb9, c2_7v8_m, width=wb9, color=PAL["cry2"], edgecolor="#1E293B", lw=0.65,
             yerr=c2_7v8_sd, capsize=2.0, error_kw={"lw": 0.7}, label=r"CRY2 \texttt{7V8Z} (\texttt{SHP656})")
    ax9b.set_xticks(xs9)
    ax9b.set_xticklabels([lbl for _, lbl in sites_lbls])
    ax9b.set_ylim(-55.0, 0.0)
    ax9b.set_ylabel(r"Site $\Delta G_{\mathrm{hyd}}$ (kcal/mol)")
    ax9b.legend(frameon=False, loc="lower right", fontsize=5.6, handletextpad=0.3)

    # Panels c, d: E4 unrestrained 5.0 ns CRY1 & CRY2 top-6 assay leads + crystal controls (WA1/WA2 occ vs ligand RMSD)
    c1_offsets = {
        "ITBM_12463": (14, -26),
        "ITBM_12774": (-18, -26),
        "ITBM_07686": (-22, -46),
        "ITBM_26136": (10, -18),
        "ITBM_15608": (14, -14),
        "KL001": (-12, 14),
    }
    c2_offsets = {
        "ITBM_15704": (12, -16),
        "ITBM_32987": (14, 14),
        "ITBM_09932": (12, 8),
        "ITBM_13863": (-48, -16),
        "ITBM_11435": (14, -4),
        "SHP656": (10, -4),
    }
    for ax_e4, rows_e4, tag, col_iso, offsets, xlims in [
        (fig.add_subplot(gs9[1, 0]), e4_c1, "c", PAL["cry1"], c1_offsets, (0.2, 11.2)),
        (fig.add_subplot(gs9[1, 1]), e4_c2, "d", PAL["cry2"], c2_offsets, (0.5, 5.2)),
    ]:
        clean_ax(ax_e4)
        panel_tag(ax_e4, tag, x=-0.19, y=1.08)
        ax_e4.axvline(2.50, ls="--", lw=0.75, color="#94A3B8")
        ax_e4.axhline(0.50, ls=":", lw=0.75, color="#94A3B8")
        leads = [r for r in rows_e4 if int(r["is_crystal_control"]) == 0]
        ctrls = [r for r in rows_e4 if int(r["is_crystal_control"]) == 1]
        ax_e4.errorbar(
            [float(r["arm_a_lig_rmsd_A"]) for r in leads],
            [float(r["arm_a_wa1_wa2_occ"]) for r in leads],
            xerr=[float(r["arm_a_lig_rmsd_sd_A"]) for r in leads],
            yerr=[float(r["arm_a_wa1_wa2_occ_sd"]) for r in leads],
            fmt="o", ms=4.5, color=col_iso, ecolor=col_iso, elinewidth=0.7, capsize=2.0,
            markeredgecolor="white", markeredgewidth=0.4, label="ITBM leads", zorder=4,
        )
        ax_e4.errorbar(
            [float(r["arm_a_lig_rmsd_A"]) for r in ctrls],
            [float(r["arm_a_wa1_wa2_occ"]) for r in ctrls],
            xerr=[float(r["arm_a_lig_rmsd_sd_A"]) for r in ctrls],
            yerr=[float(r["arm_a_wa1_wa2_occ_sd"]) for r in ctrls],
            fmt="D", ms=4.8, color=PAL["gold"], ecolor=PAL["gold"], elinewidth=0.7, capsize=2.0,
            markeredgecolor="#1E293B", markeredgewidth=0.5, label="Crystal control", zorder=5,
        )
        for r in rows_e4:
            cid = r["compound_id"]
            rx_v = float(r["arm_a_lig_rmsd_A"])
            ry_v = float(r["arm_a_wa1_wa2_occ"])
            dx, dy = offsets[cid]
            cid_t = cid.replace("_", r"\_")
            ax_e4.annotate(
                rf"\texttt{{{cid_t}}}",
                xy=(rx_v, ry_v),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=5.4,
                color=PAL["ink"],
                arrowprops=dict(arrowstyle="-", lw=0.45, color="#64748B", shrinkA=1, shrinkB=2),
                zorder=6,
            )
        ax_e4.set_xlim(*xlims)
        ax_e4.set_ylim(0.10, 1.12)
        ax_e4.set_xlabel(r"Unrestrained ligand RMSD (\AA)")
        ax_e4.set_ylabel(r"Anchor $W_{\mathrm{A1}}/W_{\mathrm{A2}}$ occupancy")
        ax_e4.legend(frameon=False, loc="lower right" if tag == "c" else "lower left", fontsize=5.8, handletextpad=0.3)

    sf9 = out_dir / "SF9_apo_holo_gci_and_top6_assay_leads.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.94, bottom=0.09)
    fig.savefig(sf9, dpi=300)
    plt.close(fig)
    write_sidecar(
        sf9,
        "# Fig. S9 Commentary: Unconfounded Apo-vs-Holo GCI Titrations and Unrestrained 5.0 ns Top-6 Assay Leads\n\n"
        "- **Panel a**: Single-isoform CRY1 36-window active-boundary GCI site free energies (`mean +- SD`, `kcal/mol`) comparing "
        "apo `6KX4` (`Trp399-mid`, `WA1/WA2/WC` inner sites `14.76 kcal/mol` more favorable than `WE`) against holo `AN139` and `7DLI`.\n"
        "- **Panel b**: Single-isoform CRY2 GCI site free energies comparing apo `4I6E` (`Trp417-mid`, conserved sites `2.85 kcal/mol` "
        "more favorable than triad contact `WC`) against `TH301`-bound `7EJ9` (`Trp417-in`, deep `WA1/WA2` stabilized) and "
        "`SHP656`-bound `7V8Z` (`-9.72 kcal/mol` chemotype shift).\n"
        "- **Panels c, d**: Unrestrained (`k_CA = 0.0`) `5.0 ns` empty-sphere SPO-GCMC refill (`mean +- SD`) for top-6 CRY1 "
        "candidates plus `KL001` (`WA1/WA2` occupancy `0.84`) and top-6 CRY2 candidates plus `SHP656` (`WA1/WA2` occupancy `0.62`).",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("results/figs"))
    ap.add_argument("--out-stats", type=Path, default=Path("results/journal_summary_stats.json"))
    args = ap.parse_args(argv)

    configure_latex()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    stats = compute_all_summary_stats()
    args.out_stats.parent.mkdir(parents=True, exist_ok=True)
    args.out_stats.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")

    draw_f2_rbfe_water_benchmarks(out_dir)
    draw_f3_cry1_cry2_waters_and_bfactors(out_dir)
    draw_f4_spo_method_and_acceptance(out_dir)
    draw_f5_gci_sites_and_3d_interactions(out_dir)
    draw_f6_cry1_cry2_leads_4panel(out_dir)
    draw_f7_dynamic_stability_and_bedroc(out_dir)
    draw_supplementary_figures(out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
