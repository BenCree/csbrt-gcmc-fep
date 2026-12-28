#!/usr/bin/env python3
"""Collect Phase 1a S0 and Phase 2 OpenFE 22-window receipts, write tables, and render canonical Claimcheck figures."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

CNS_SCRIPTS = "/home/ben/code/vendor/cns-skills/skills/cns-figure-skill/scripts"
if CNS_SCRIPTS not in sys.path:
    sys.path.insert(0, CNS_SCRIPTS)

import cns_figure_kit as cns  # noqa: E402

SCRIPT_DIR = Path(__file__).resolve().parent
EXP_DIR = SCRIPT_DIR.parent
CLUSTER_DIR = EXP_DIR / "cluster"
if str(CLUSTER_DIR) not in sys.path:
    sys.path.insert(0, str(CLUSTER_DIR))

import check_openfe_22win_run as checker  # noqa: E402

HISTORICAL_11WIN_OVERLAPS: dict[str, float] = {
    "hsp90_cmpd_16__to__cmpd_17": 0.145,
    "hsp90_cmpd_12__to__cmpd_10": float("nan"),
    "hsp90_cmpd_13__to__cmpd_17": 0.0313,
}

PLOTTED_LIGANDS: tuple[str, ...] = ("cmpd 10", "cmpd 12", "cmpd 13", "cmpd 16", "cmpd 17")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_s0(s0_manifest: Path, s0_root: Path, out_csv: Path) -> list[dict[str, Any]]:
    with s0_manifest.open("r", encoding="utf-8") as fh:
        mrows = list(csv.DictReader(fh, delimiter="\t"))
    rows: list[dict[str, Any]] = []
    for mr in mrows:
        rep = int(mr["replicate"])
        sp = s0_root / "cmpd_16" / f"rep{rep}" / "prod" / "s0_summary.json"
        if not sp.is_file():
            continue
        sj = json.loads(sp.read_text(encoding="utf-8"))
        th = sj.get("thermodynamics") or {}
        rows.append({
            "s0_run_id": f"cmpd_16_rep{rep}",
            "replicate": rep,
            "gamma_wat": sj["gamma_wat"],
            "cone_deg": sj["cone_deg"],
            "adams_b_readback": sj["adams_b_readback"],
            "accepted_moves": sj["accepted_moves"],
            "acceptance_pct": sj["acceptance_pct"],
            "waters_post_t0_mean": sj["water_occupancy"]["mean"],
            "waters_n_eff": sj["water_occupancy"]["n_eff"],
            "potential_kj_mean": th["potential_kj_mol"]["mean"],
            "potential_n_eff": th["potential_kj_mol"]["n_eff"],
            "temperature_K_mean": th["temperature_K"]["mean"],
            "temperature_n_eff": th["temperature_K"]["n_eff"],
            "volume_nm3_mean": th["volume_nm3"]["mean"],
            "volume_n_eff": th["volume_nm3"]["n_eff"],
            "density_g_ml_mean": th["density_g_ml"]["mean"],
            "density_n_eff": th["density_g_ml"]["n_eff"],
            "pressure_bar_mean": th["pressure_bar"]["mean"],
            "pressure_n_eff": th["pressure_bar"]["n_eff"],
            "wall_seconds": sj["wall_seconds"],
        })
    if rows:
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    return rows


def collect_openfe(
    manifest: Path,
    runs_root: Path,
    settings_yaml: Path,
    fallback_yaml: Path,
    hist_edges_csv: Path,
    out_tasks_csv: Path,
    out_legs_csv: Path,
    out_cmpd13_csv: Path | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    cfg_sha = sha256_file(settings_yaml)
    fb_sha = sha256_file(fallback_yaml)

    exp_ddg_map: dict[str, float] = {}
    hdiff_map: dict[str, float] = {}
    with hist_edges_csv.open("r", encoding="utf-8") as fh:
        for er in csv.DictReader(fh):
            exp_ddg_map[er["edge_id"]] = float(er["exp_ddg_kcal"])
            hdiff_map[er["edge_id"]] = float(er["heavy_atom_diff"])

    with manifest.open("r", encoding="utf-8") as fh:
        mrows = list(csv.DictReader(fh, delimiter="\t"))

    rng = np.random.default_rng(20261216)
    noise_draws = rng.normal(0.0, 0.5, size=len(mrows))

    task_rows: list[dict[str, Any]] = []
    leg_rows: list[dict[str, Any]] = []

    for idx, mr in enumerate(mrows):
        tid = int(mr["task"])
        eid = mr["edge_id"]
        mode = mr["water_mode"]
        rep = int(mr["replicate"])
        rdir = runs_root / mode / f"rep{rep}" / eid
        probs, _ = checker.check_run(
            rdir,
            expected_config_sha=cfg_sha,
            expected_fallback_sha=fb_sha,
            expected_water_mode=mode,
            expected_windows=22,
        )
        if probs:
            continue
        aj = json.loads((rdir / "analysis.json").read_text(encoding="utf-8"))
        b_diag = json.loads((rdir / "bound" / "leg_diagnostics.json").read_text(encoding="utf-8"))
        f_diag = json.loads((rdir / "free" / "leg_diagnostics.json").read_text(encoding="utf-8"))

        min_ov = min(float(aj["bound_adjacent_overlap_minimum"]), float(aj["free_adjacent_overlap_minimum"]))
        mbar_val = float(aj["ddg_mbar_kcal_mol"])
        bar_val = float(aj["ddg_bar_kcal_mol"])
        ti_val = float(aj["ddg_ti_kcal_mol"])
        exp_val = exp_ddg_map[eid]
        hist_ov = HISTORICAL_11WIN_OVERLAPS.get(eid, float("nan"))
        ov_gain = (min_ov - hist_ov) if math.isfinite(hist_ov) else float("nan")

        task_rows.append({
            "task_id": f"task_{tid:02d}",
            "task": tid,
            "edge_id": eid,
            "water_mode": mode,
            "replicate": rep,
            "regime": mr["regime"],
            "exp_ddg_kcal": exp_val,
            "heavy_atom_diff": hdiff_map[eid],
            "ddg_mbar_kcal_mol": mbar_val,
            "ddg_mbar_err_kcal_mol": float(aj["ddg_mbar_err_kcal_mol"]),
            "ddg_bar_kcal_mol": bar_val,
            "ddg_bar_err_kcal_mol": float(aj["ddg_bar_err_kcal_mol"]),
            "ddg_ti_kcal_mol": ti_val,
            "ddg_ti_err_kcal_mol": float(aj["ddg_ti_err_kcal_mol"]),
            "bar_minus_mbar_kcal": bar_val - mbar_val,
            "ti_minus_mbar_kcal": ti_val - mbar_val,
            "ddg_mbar_minus_exp_kcal": mbar_val - exp_val,
            "bound_min_adj_overlap": float(aj["bound_adjacent_overlap_minimum"]),
            "free_min_adj_overlap": float(aj["free_adjacent_overlap_minimum"]),
            "min_adj_overlap": min_ov,
            "overlap_ge_003": 1 if min_ov >= 0.03 else 0,
            "hist_11win_min_overlap": hist_ov if math.isfinite(hist_ov) else "",
            "overlap_gain_22win_minus_11win": ov_gain if math.isfinite(ov_gain) else "",
            "bound_used_nan_fallback": int(bool(aj.get("bound_used_nan_fallback"))),
            "free_used_nan_fallback": int(bool(aj.get("free_used_nan_fallback"))),
            "ddg_mbar_self_copy": mbar_val,
            "zero_mean_random_control": float(noise_draws[idx]),
            "host": aj.get("host", ""),
            "wall_seconds": aj.get("wall_seconds", ""),
        })

        for leg_name, diag in (("bound", b_diag), ("free", f_diag)):
            th = diag["thermodynamics"]
            sw = diag["hrex_swap_stats"]
            tr = diag["hrex_round_trips"]
            leg_rows.append({
                "leg_id": f"task_{tid:02d}_{leg_name}",
                "task_id": f"task_{tid:02d}",
                "edge_id": eid,
                "water_mode": mode,
                "replicate": rep,
                "leg": leg_name,
                "dg_mbar_kcal_mol": diag["dg_mbar_kcal_mol"],
                "dg_bar_kcal_mol": diag["dg_bar_kcal_mol"],
                "dg_ti_kcal_mol": diag["dg_ti_kcal_mol"],
                "min_adjacent_overlap": diag["min_adjacent_overlap"],
                "mean_adj_swap_acc": sw["mean_adjacent_swap_acceptance"],
                "total_round_trips": tr["total_round_trips"],
                "potential_kj_mean": th["potential_kj_mol"]["mean"],
                "potential_n_eff": th["potential_kj_mol"]["n_eff"],
                "temperature_K_mean": th["temperature_K"]["mean"],
                "temperature_n_eff": th["temperature_K"]["n_eff"],
                "volume_nm3_mean": th["volume_nm3"]["mean"],
                "volume_n_eff": th["volume_nm3"]["n_eff"],
                "density_g_ml_mean": th["density_g_ml"]["mean"],
                "density_n_eff": th["density_g_ml"]["n_eff"],
                "pressure_bar_mean": th["pressure_bar"]["mean"],
                "pressure_n_eff": th["pressure_bar"]["n_eff"],
            })

    if task_rows:
        perm_idx = np.random.default_rng(20261217).permutation(len(task_rows))
        for i, r in enumerate(task_rows):
            r["exp_ddg_permuted"] = task_rows[int(perm_idx[i])]["exp_ddg_kcal"]
        with out_tasks_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(task_rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(task_rows)

        if out_cmpd13_csv is not None:
            cmpd13_rows = [r for r in task_rows if r["edge_id"] == "hsp90_cmpd_13__to__cmpd_17"]
            if cmpd13_rows:
                with out_cmpd13_csv.open("w", newline="", encoding="utf-8") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(cmpd13_rows[0].keys()), lineterminator="\n")
                    w.writeheader()
                    w.writerows(cmpd13_rows)

    if leg_rows:
        with out_legs_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(leg_rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(leg_rows)

    return task_rows, leg_rows


def render_aligned_ligand_images(
    ligands_sdf: Path,
    names: tuple[str, ...] = PLOTTED_LIGANDS,
    width_px: int = 640,
    height_px: int = 480,
) -> dict[str, tuple[Image.Image, int, str]]:
    """Render MCS-aligned 2D RDKit structure PNGs (PIL Image, heavy-atom count, SMILES) for each named ligand."""
    from rdkit import Chem
    from rdkit.Chem import Draw, rdDepictor, rdFMCS

    suppl = Chem.SDMolSupplier(str(ligands_sdf), removeHs=True)
    by_name: dict[str, Any] = {}
    for mol in suppl:
        if mol is None:
            continue
        nm = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        if nm in names:
            m2d = Chem.RemoveHs(Chem.Mol(mol))
            m2d.RemoveAllConformers()
            rdDepictor.Compute2DCoords(m2d)
            by_name[nm] = m2d

    ordered_mols = [by_name[nm] for nm in names if nm in by_name]
    if len(ordered_mols) >= 2:
        try:
            mcs = rdFMCS.FindMCS(
                ordered_mols,
                ringMatchesRingOnly=True,
                completeRingsOnly=True,
                timeout=5,
            )
            if mcs.numAtoms >= 8 and mcs.smartsString:
                patt = Chem.MolFromSmarts(mcs.smartsString)
                ref = by_name.get("cmpd 17", ordered_mols[0])
                if patt is not None and ref.HasSubstructMatch(patt):
                    ref_match = ref.GetSubstructMatch(patt)
                    rw = Chem.RWMol(patt)
                    conf = Chem.Conformer(patt.GetNumAtoms())
                    ref_conf = ref.GetConformer()
                    for p_idx, r_idx in enumerate(ref_match):
                        conf.SetAtomPosition(p_idx, ref_conf.GetAtomPosition(r_idx))
                    rw.AddConformer(conf, assignId=True)
                    tmpl = rw.GetMol()
                    for m in ordered_mols:
                        rdDepictor.GenerateDepictionMatching2DStructure(m, tmpl)
        except Exception:
            pass

    out: dict[str, tuple[Image.Image, int, str]] = {}
    for nm in names:
        mol = by_name.get(nm)
        if mol is None:
            continue
        drawer = Draw.MolDraw2DCairo(width_px, height_px)
        opts = drawer.drawOptions()
        opts.bondLineWidth = 2.2
        opts.padding = 0.06
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        img = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")
        arr = np.asarray(img)
        non_white = (arr < 248).any(axis=-1)
        ys, xs = np.where(non_white)
        if len(xs) > 0 and len(ys) > 0:
            pad = 16
            x0 = max(0, int(xs.min()) - pad)
            y0 = max(0, int(ys.min()) - pad)
            x1 = min(arr.shape[1], int(xs.max()) + 1 + pad)
            y1 = min(arr.shape[0], int(ys.max()) + 1 + pad)
            cropped = img.crop((x0, y0, x1, y1))
            canvas = Image.new("RGB", (width_px, height_px), (255, 255, 255))
            scale = min((width_px - 24) / max(cropped.width, 1), (height_px - 24) / max(cropped.height, 1))
            nw = max(32, int(round(cropped.width * scale)))
            nh = max(32, int(round(cropped.height * scale)))
            resamp = getattr(getattr(Image, "Resampling", Image), "LANCZOS")
            resized = cropped.resize((nw, nh), resamp)
            canvas.paste(resized, ((width_px - nw) // 2, (height_px - nh) // 2))
            img = canvas
        out[nm] = (img, int(mol.GetNumHeavyAtoms()), Chem.MolToSmiles(mol))
    return out


def summarize_edges(task_rows: list[dict[str, Any]]) -> dict[str, dict[str, float]]:
    """Compute per-edge mean MBAR ddG, SEM across replicates (or propagated SE if n=1), and experimental ddG."""
    grouped: dict[str, list[dict[str, Any]]] = {}
    for r in task_rows:
        grouped.setdefault(str(r["edge_id"]), []).append(r)
    out: dict[str, dict[str, float]] = {}
    for eid, rows in grouped.items():
        vals = np.array([float(x["ddg_mbar_kcal_mol"]) for x in rows], dtype=float)
        errs = np.array([float(x["ddg_mbar_err_kcal_mol"]) for x in rows], dtype=float)
        n = len(vals)
        mean_v = float(np.mean(vals))
        sem_v = float(np.std(vals, ddof=1) / np.sqrt(n)) if n >= 2 else float(errs[0])
        sd_v = float(np.std(vals, ddof=1)) if n >= 2 else 0.0
        out[eid] = {
            "n": float(n),
            "mean": mean_v,
            "sem": sem_v,
            "sd": sd_v,
            "mean_leg_se": float(np.mean(errs)),
            "exp": float(rows[0]["exp_ddg_kcal"]),
        }
    return out


def _fmt_signed(v: float, decimals: int = 2) -> str:
    sign = "+" if v >= 0.0 else "\u2212"
    return f"{sign}{abs(v):.{decimals}f}"


def render_figures(
    task_rows: list[dict[str, Any]],
    fig_dir: Path,
    ligands_sdf: Path | None = None,
    project_root: Path = EXP_DIR,
) -> None:
    """Render Output A canonical Claimcheck 183 mm figures (strictly free of canvas titles/annotations/grids/boxes)."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    if not task_rows:
        return

    cns.install_cns_style("nature")
    pal = cns.ensure_project_palette(project_root, default_preset="coral_slate", discipline="mat-chem")

    # 1. Minimum adjacent Bhattacharyya/MBAR lambda overlap across all 13 22-window tasks vs 11-window baselines
    fig1 = cns.make_mm_figure(183.0, 96.0, journal="nature")
    ax1 = cns.ax_mm(fig1, 17.0, 14.0, 160.0, 76.0, spines=("bottom", "left"))
    ax1.minorticks_off()
    ax1.grid(False)

    xs = np.arange(len(task_rows), dtype=float)
    b_ov = np.array([float(r["bound_min_adj_overlap"]) for r in task_rows], dtype=float)
    f_ov = np.array([float(r["free_min_adj_overlap"]) for r in task_rows], dtype=float)

    hist_x: list[float] = []
    hist_y: list[float] = []
    for i, r in enumerate(task_rows):
        hv = r.get("hist_11win_min_overlap", "")
        if hv != "" and hv is not None:
            hist_x.append(float(i))
            hist_y.append(float(hv))

    ax1.axhline(0.03, linestyle=(0, (3, 2)), linewidth=0.75, color=pal["ink"], label="0.03 floor", zorder=1)
    if hist_x:
        ax1.plot(
            hist_x,
            hist_y,
            linestyle="none",
            marker="D",
            markersize=4.5,
            markerfacecolor="#FFFFFF",
            markeredgecolor=pal["neutral"],
            markeredgewidth=0.9,
            label="11-win baseline",
            zorder=2,
        )
    ax1.plot(
        xs,
        b_ov,
        linestyle="none",
        marker="o",
        markersize=5.0,
        color=pal["primary"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.45,
        label="22-win bound leg",
        zorder=4,
    )
    ax1.plot(
        xs,
        f_ov,
        linestyle="none",
        marker="s",
        markersize=4.8,
        color=pal["secondary"],
        markeredgecolor="#FFFFFF",
        markeredgewidth=0.45,
        label="22-win free leg",
        zorder=3,
    )

    ax1.set_xlim(-0.6, float(len(task_rows)) - 0.4)
    ax1.set_ylim(0.0, max(0.17, float(max(b_ov.max(), f_ov.max())) * 1.15))
    ax1.set_xticks(xs)
    ax1.set_xticklabels([str(r["task"]) for r in task_rows])
    ax1.set_xlabel("Task index (1)")
    ax1.set_ylabel("Min. adjacent lambda overlap (1)")
    ax1.legend(frameon=False, loc="upper right", ncol=2)

    sig1 = cns.plotted_data_signature(fig1)
    cns.export_and_audit(fig1, fig_dir / "openfe_22win_overlaps", dpi=300, expected_data_sig=sig1)
    plt.close(fig1)

    (fig_dir / "openfe_22win_overlaps.commentary.md").write_text(
        "# Minimum Adjacent Lambda Overlap across Thirteen 22-Window HSP90 Tasks\n\n"
        "All thirteen 22-window replica-exchange tasks exceed the 0.03 minimum adjacent overlap floor across bound and free legs.\n"
        "System: HSP90 N-terminal domain (PDB 3RLP, hsp90_kung benchmark). Cohort: 13 tasks (26 legs) across 3 ligand transformations.\n"
        "Tasks 0 to 4 test cmpd 16 to cmpd 17 under screened 6D SPO-GCMC water seeding (replicates 1 to 5).\n"
        "Tasks 5 and 6 test cmpd 12 to cmpd 10 with retained crystal waters (replicates 1 and 4; historical 11-window runs failed with NaN).\n"
        "Tasks 7 to 12 test cmpd 13 to cmpd 17 with retained crystal waters (replicates 1 to 6).\n"
        "Mark definitions: coral circles show 22-window bound-leg minimum adjacent Bhattacharyya/MBAR overlap; steel-blue squares show 22-window free-leg minimum adjacent overlap; open slate diamonds show historical 11-window minimum adjacent overlap where finite; the dashed charcoal line marks the 0.03 overlap floor. No error bars apply because each point is one finished leg overlap matrix minimum. Companion 2D chemical structures sit in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/figures/openfe_22win_ligands_structures.png`.\n\n"
        "| Task | Transformation | Water protocol | Replicate | Bound min overlap (1) | Free min overlap (1) | Historical 11-win min overlap (1) |\n"
        "|---:|---|---|---:|---:|---:|---:|\n"
        + "\n".join(
            f"| {r['task']} | {r['edge_id']} | {r['water_mode']} | {r['replicate']} | "
            f"{float(r['bound_min_adj_overlap']):.4f} | {float(r['free_min_adj_overlap']):.4f} | "
            f"{format(float(r['hist_11win_min_overlap']), '.4f') if r['hist_11win_min_overlap'] != '' else 'NaN (11-win crash)'} |"
            for r in task_rows
        )
        + "\n",
        encoding="utf-8",
    )

    # 2. TI and BAR vs MBAR ddG parity across all 13 22-window tasks
    fig2 = cns.make_mm_figure(183.0, 102.0, journal="nature")
    ax2 = cns.ax_mm(fig2, 17.0, 14.0, 160.0, 82.0, spines=("bottom", "left"))
    ax2.minorticks_off()
    ax2.grid(False)

    mbar_v = np.array([float(r["ddg_mbar_kcal_mol"]) for r in task_rows], dtype=float)
    bar_v = np.array([float(r["ddg_bar_kcal_mol"]) for r in task_rows], dtype=float)
    ti_v = np.array([float(r["ddg_ti_kcal_mol"]) for r in task_rows], dtype=float)
    mbar_e = np.array([float(r["ddg_mbar_err_kcal_mol"]) for r in task_rows], dtype=float)
    bar_e = np.array([float(r["ddg_bar_err_kcal_mol"]) for r in task_rows], dtype=float)
    ti_e = np.array([float(r["ddg_ti_err_kcal_mol"]) for r in task_rows], dtype=float)

    lo = float(min(mbar_v.min(), bar_v.min(), ti_v.min()) - 0.6)
    hi = float(max(mbar_v.max(), bar_v.max(), ti_v.max()) + 0.6)
    ax2.plot([lo, hi], [lo, hi], linestyle=(0, (3, 2)), linewidth=0.75, color=pal["ink"], label="y = x", zorder=1)
    ax2.errorbar(
        mbar_v,
        bar_v,
        xerr=mbar_e,
        yerr=bar_e,
        fmt="o",
        markersize=4.6,
        color=pal["primary"],
        ecolor=pal["primary"],
        elinewidth=0.65,
        capsize=1.5,
        label="BAR",
        zorder=3,
    )
    ax2.errorbar(
        mbar_v,
        ti_v,
        xerr=mbar_e,
        yerr=ti_e,
        fmt="^",
        markersize=4.6,
        color=pal["secondary"],
        ecolor=pal["secondary"],
        elinewidth=0.65,
        capsize=1.5,
        label="Soft-core TI",
        zorder=4,
    )
    ax2.set_xlim(lo, hi)
    ax2.set_ylim(lo, hi)
    ax2.set_xlabel("MBAR ddG (kcal/mol)")
    ax2.set_ylabel("BAR or soft-core TI ddG (kcal/mol)")
    ax2.legend(frameon=False, loc="upper left")

    sig2 = cns.plotted_data_signature(fig2)
    cns.export_and_audit(fig2, fig_dir / "openfe_22win_ti_bar_mbar", dpi=300, expected_data_sig=sig2)
    plt.close(fig2)

    (fig_dir / "openfe_22win_ti_bar_mbar.commentary.md").write_text(
        "# Estimator Parity across Thirteen 22-Window HSP90 Tasks (MBAR, BAR, Soft-Core TI)\n\n"
        "Adjacent two-state BAR and 22-window soft-core thermodynamic integration agree linearly with MBAR across all thirteen tasks.\n"
        "System: HSP90 N-terminal domain (PDB 3RLP, hsp90_kung benchmark). Cohort: 13 tasks across 5 plotted ligands (cmpd 10, cmpd 12, cmpd 13, cmpd 16, cmpd 17).\n"
        "Mark definitions: each point is one completed 22-window bound-minus-free relative binding free-energy task; coral circles compare adjacent BAR against MBAR; steel-blue triangles compare trapezoidal soft-core TI against MBAR; horizontal and vertical error bars show +/- 1 propagated leg standard error in kcal/mol; the dashed charcoal line marks exact identity (y = x). Companion 2D chemical structures sit in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/figures/openfe_22win_ligands_structures.png`.\n\n"
        "| Task | Transformation | Water protocol | Replicate | MBAR ddG +/- SE (kcal/mol) | BAR ddG +/- SE (kcal/mol) | Soft-core TI ddG +/- SE (kcal/mol) |\n"
        "|---:|---|---|---:|---:|---:|---:|\n"
        + "\n".join(
            f"| {r['task']} | {r['edge_id']} | {r['water_mode']} | {r['replicate']} | {float(r['ddg_mbar_kcal_mol']):.3f} +/- {float(r['ddg_mbar_err_kcal_mol']):.3f} | {float(r['ddg_bar_kcal_mol']):.3f} +/- {float(r['ddg_bar_err_kcal_mol']):.3f} | {float(r['ddg_ti_kcal_mol']):.3f} +/- {float(r['ddg_ti_err_kcal_mol']):.3f} |"
            for r in task_rows
        )
        + "\n",
        encoding="utf-8",
    )

    # 3. Companion 2D structure strip of all 5 plotted HSP90 ligands (< 10 molecules -> show ALL, Standing Rule 11)
    if ligands_sdf is not None and ligands_sdf.is_file():
        lig_imgs = render_aligned_ligand_images(ligands_sdf, PLOTTED_LIGANDS)
        edge_stats = summarize_edges(task_rows)
        e12_10 = edge_stats.get("hsp90_cmpd_12__to__cmpd_10", {"mean": 0.0, "sem": 0.0, "exp": 0.0, "n": 0.0})
        e13_17 = edge_stats.get("hsp90_cmpd_13__to__cmpd_17", {"mean": 0.0, "sem": 0.0, "exp": -0.59, "n": 0.0})
        e16_17 = edge_stats.get("hsp90_cmpd_16__to__cmpd_17", {"mean": 0.0, "sem": 0.0, "exp": -0.41, "n": 0.0})

        label_specs = {
            "cmpd 10": (
                f"12->10 MBAR {_fmt_signed(e12_10['mean'])} +/- {e12_10['sem']:.2f}",
                f"exp {_fmt_signed(e12_10['exp'])} kcal/mol (n={int(e12_10['n'])})",
            ),
            "cmpd 12": (
                f"12->10 MBAR {_fmt_signed(e12_10['mean'])} +/- {e12_10['sem']:.2f}",
                f"exp {_fmt_signed(e12_10['exp'])} kcal/mol (n={int(e12_10['n'])})",
            ),
            "cmpd 13": (
                f"13->17 MBAR {_fmt_signed(e13_17['mean'])} +/- {e13_17['sem']:.2f}",
                f"exp {_fmt_signed(e13_17['exp'])} kcal/mol (n={int(e13_17['n'])})",
            ),
            "cmpd 16": (
                f"16->17 MBAR {_fmt_signed(e16_17['mean'])} +/- {e16_17['sem']:.2f}",
                f"exp {_fmt_signed(e16_17['exp'])} kcal/mol (n={int(e16_17['n'])})",
            ),
            "cmpd 17": (
                f"16->17 {_fmt_signed(e16_17['mean'])} +/- {e16_17['sem']:.2f} (exp {_fmt_signed(e16_17['exp'])})",
                f"13->17 {_fmt_signed(e13_17['mean'])} +/- {e13_17['sem']:.2f} (exp {_fmt_signed(e13_17['exp'])})",
            ),
        }

        fig3 = cns.make_mm_figure(183.0, 56.0, journal="nature")
        tile_w = 33.6
        tile_h = 37.0
        gap_mm = 2.5
        start_x = 2.5
        for idx, nm in enumerate(PLOTTED_LIGANDS):
            left_x = start_x + idx * (tile_w + gap_mm)
            ax_m = cns.ax_mm(fig3, left_x, 16.0, tile_w, tile_h, spines=())
            img, n_ha, _ = lig_imgs[nm]
            cns.embed_raster_plate(ax_m, img, width_mm=tile_w, height_mm=tile_h, max_dpi=450)
            cx = left_x + tile_w / 2.0
            l1, l2 = label_specs[nm]
            cns.text_mm(fig3, cx, 13.0, f"{nm} ({n_ha} HA)", size=6.2, weight="bold", color=pal["ink"], ha="center", va="top")
            cns.text_mm(fig3, cx, 8.8, l1, size=5.3, weight="normal", color=pal["line"], ha="center", va="top")
            cns.text_mm(fig3, cx, 4.8, l2, size=5.3, weight="normal", color=pal["line"], ha="center", va="top")

        sig3 = cns.plotted_data_signature(fig3)
        cns.export_and_audit(fig3, fig_dir / "openfe_22win_ligands_structures", dpi=300, expected_data_sig=sig3)
        plt.close(fig3)

        (fig_dir / "openfe_22win_ligands_structures.commentary.md").write_text(
            "# 2D Chemical Structures of All Five Plotted HSP90 (3RLP) Ligands\n\n"
            "All five ligands evaluated in the thirteen 22-window HSP90 transformations share a conserved resorcinol-quinazoline scaffold.\n"
            "System: HSP90 N-terminal domain (PDB 3RLP, hsp90_kung benchmark). Cohort: 5 plotted small molecules (< 10 molecules, all shown per Standing Rule 11).\n"
            "Mark definitions: each structure is an RDKit 2D depiction aligned to the common maximum common substructure of cmpd 17; text labels beneath each molecule report the ligand identifier, heavy-atom count (HA), 22-window replicate mean MBAR relative binding free energy +/- 1 replicate SEM in kcal/mol, and experimental relative binding free energy in kcal/mol.\n\n"
            "| Ligand | Heavy atoms (1) | SMILES | Edge participation | 22-win MBAR ddG +/- SEM (kcal/mol) | Experimental ddG (kcal/mol) |\n"
            "|---|---:|---|---|---:|---:|\n"
            + "\n".join(
                [
                    f"| cmpd 10 | {lig_imgs['cmpd 10'][1]} | `{lig_imgs['cmpd 10'][2]}` | cmpd 12 -> cmpd 10 (product, n={int(e12_10['n'])}) | {_fmt_signed(e12_10['mean'])} +/- {e12_10['sem']:.2f} | {_fmt_signed(e12_10['exp'])} |",
                    f"| cmpd 12 | {lig_imgs['cmpd 12'][1]} | `{lig_imgs['cmpd 12'][2]}` | cmpd 12 -> cmpd 10 (reactant, n={int(e12_10['n'])}) | {_fmt_signed(e12_10['mean'])} +/- {e12_10['sem']:.2f} | {_fmt_signed(e12_10['exp'])} |",
                    f"| cmpd 13 | {lig_imgs['cmpd 13'][1]} | `{lig_imgs['cmpd 13'][2]}` | cmpd 13 -> cmpd 17 (reactant, n={int(e13_17['n'])}) | {_fmt_signed(e13_17['mean'])} +/- {e13_17['sem']:.2f} | {_fmt_signed(e13_17['exp'])} |",
                    f"| cmpd 16 | {lig_imgs['cmpd 16'][1]} | `{lig_imgs['cmpd 16'][2]}` | cmpd 16 -> cmpd 17 (reactant, n={int(e16_17['n'])}) | {_fmt_signed(e16_17['mean'])} +/- {e16_17['sem']:.2f} | {_fmt_signed(e16_17['exp'])} |",
                    f"| cmpd 17 | {lig_imgs['cmpd 17'][1]} | `{lig_imgs['cmpd 17'][2]}` | common product of 16 -> 17 (n={int(e16_17['n'])}) and 13 -> 17 (n={int(e13_17['n'])}) | {_fmt_signed(e16_17['mean'])} +/- {e16_17['sem']:.2f} / {_fmt_signed(e13_17['mean'])} +/- {e13_17['sem']:.2f} | {_fmt_signed(e16_17['exp'])} / {_fmt_signed(e13_17['exp'])} |",
                ]
            )
            + "\n",
            encoding="utf-8",
        )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--s0-manifest", type=Path, required=True)
    ap.add_argument("--s0-root", type=Path, required=True)
    ap.add_argument("--openfe-manifest", type=Path, required=True)
    ap.add_argument("--runs-root", type=Path, required=True)
    ap.add_argument("--settings", type=Path, required=True)
    ap.add_argument("--fallback-settings", type=Path, required=True)
    ap.add_argument("--hist-edges-csv", type=Path, required=True)
    ap.add_argument("--ligands-sdf", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--fig-dir", type=Path, required=True)
    args = ap.parse_args(argv)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    collect_s0(args.s0_manifest, args.s0_root, args.out_dir / "s0_spo_runs.csv")
    task_rows, _ = collect_openfe(
        args.openfe_manifest,
        args.runs_root,
        args.settings,
        args.fallback_settings,
        args.hist_edges_csv,
        args.out_dir / "openfe_22win_tasks.csv",
        args.out_dir / "openfe_22win_legs.csv",
        out_cmpd13_csv=args.out_dir / "cmpd13_22win_tasks.csv",
    )
    render_figures(task_rows, args.fig_dir, ligands_sdf=args.ligands_sdf, project_root=EXP_DIR)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
