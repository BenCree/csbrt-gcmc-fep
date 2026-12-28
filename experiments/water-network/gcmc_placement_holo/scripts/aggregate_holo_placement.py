#!/usr/bin/env python3
"""Stage-2 per-receptor F1 aggregation, quarantine reporting, and canonical Claimcheck
Nature figures (via cns-figure-skill) for P58 (ACT23) gcmc_placement_holo.

Six-line experiment contract:
1. Question: Does holo grand-canonical water sampling classify filtered crystal waters within 8.0 A
   better than matched plain NPT molecular dynamics and accessible-volume baselines per receptor?
2. Files, rows, and units: Writes data/holo_runs_90.csv (90 rows, unit task_id),
   data/holo_f1_per_receptor.csv (scored receptors with >= 1 filtered crystal water, unit receptor),
   data/md_seed_pair_null.csv (2 rows per scored receptor, unit receptor), and data/f1_excluded.csv.
3. Method: One-to-one Hungarian matching at 1.4 A primary and 1.0 A tight-radius cutoffs on 2.4 A
   average-linkage clustered water sites (occupancy >= 0.50) over post-equilibration frames.
4. Controls: Crystal self-match known answer (F1 = 1.0), 90/90 >= 100-move receipt floor, plain MD
   seed_00 vs seed_01 empirical null, 200 uniform accessible draws, greedy polar-contact standard,
   and SHA-256 receptor-keyed row-order-invariant sign-flip null.
5. Units: Water counts carry waters, compute costs carry GPU-h, and F1 scores carry dimensionless 1.
6. Cost: Deterministic local CPU post-processing (0.00 GPU-h).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CNS_SKILL_SCRIPTS = "/home/ben/code/vendor/cns-skills/skills/cns-figure-skill/scripts"
if CNS_SKILL_SCRIPTS not in sys.path:
    sys.path.insert(0, CNS_SKILL_SCRIPTS)
import cns_figure_kit as cns  # noqa: E402

EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
CLUSTER_DIR = EXP_DIR / "cluster"
for p in (str(SCRIPTS_DIR), str(CLUSTER_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from check_holo_placement import evaluate_holo_placement_receipt  # noqa: E402
from holo_scoring_common import (  # noqa: E402
    PLA15_CODES,
    PRIMARY_MATCH_CUTOFF_A,
    PRIMARY_SITE_OCC,
    TIGHT_MATCH_CUTOFF_A,
    accessible_points_holo,
    canonical_receptor_null_value,
    counts_one_to_one,
    polar_standard_holo,
)


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def _sites_ge_occ(doc: dict[str, Any], occ_cut: float = PRIMARY_SITE_OCC) -> np.ndarray:
    pts = [
        c["xyz_A"]
        for c in doc.get("clusters_ge_0p20", [])
        if float(c.get("occupancy", 0.0)) >= float(occ_cut)
    ]
    return np.asarray(pts, dtype=np.float64).reshape(-1, 3)


def consensus_3seed_sites(docs_3: list[dict[str, Any]], occ_cut: float = PRIMARY_SITE_OCC) -> np.ndarray:
    """Build 3-seed consensus sites at 2.4 A average-linkage cutoff weighted by mean occupancy across 3 seeds."""
    coords: list[list[float]] = []
    seed_ids: list[int] = []
    weights: list[float] = []
    for s_idx, doc in enumerate(docs_3):
        for cl in doc.get("clusters_ge_0p20", []):
            coords.append(list(cl["xyz_A"]))
            seed_ids.append(s_idx)
            weights.append(float(cl["occupancy"]))
    if not coords:
        return np.zeros((0, 3), dtype=np.float64)
    xyz = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    sid = np.asarray(seed_ids, dtype=np.int64)
    w_arr = np.asarray(weights, dtype=np.float64)
    if len(xyz) == 1:
        return xyz if (w_arr[0] / 3.0) >= occ_cut else np.zeros((0, 3), dtype=np.float64)

    from scipy.cluster import hierarchy  # noqa: PLC0415
    from scipy.spatial.distance import pdist  # noqa: PLC0415

    n = len(xyz)
    d = pdist(xyz)
    for s in np.unique(sid):
        idx = np.flatnonzero(sid == s)
        if len(idx) >= 2:
            i, j = np.triu_indices(len(idx), k=1)
            ii, jj = idx[i], idx[j]
            d[n * ii - ii * (ii + 1) // 2 + jj - ii - 1] = 1.0e8
    labels = hierarchy.fcluster(hierarchy.linkage(d, method="average"), t=2.4, criterion="distance")
    kept: list[np.ndarray] = []
    for lab in np.unique(labels):
        sel = labels == lab
        mean_occ = float(np.sum(w_arr[sel])) / float(len(docs_3))
        if mean_occ >= float(occ_cut):
            w_sub = w_arr[sel]
            kept.append(np.average(xyz[sel], axis=0, weights=w_sub if np.sum(w_sub) > 0 else None))
    return np.asarray(kept, dtype=np.float64).reshape(-1, 3)


def lock_emerald_teal_palette(exp_dir: Path) -> dict[str, Any]:
    """Ensure figures_final/palette.json locks emerald_teal once and returns the active CNS palette."""
    palette_file = exp_dir / "figures_final" / "palette.json"
    if not palette_file.is_file():
        cns.save_project_palette(exp_dir, "emerald_teal")
    return cns.ensure_project_palette(exp_dir, default_preset="emerald_teal", discipline="bio-med")


def pocket_residue_Geometry(doc: dict[str, Any], proj_mat: np.ndarray, centre: np.ndarray) -> tuple[list[tuple[np.ndarray, np.ndarray]], np.ndarray]:
    """Extract 2D projected covalent side-chain segments (<= 1.95 A within residue) and polar N/O coordinates."""
    segments: list[tuple[np.ndarray, np.ndarray]] = []
    polar_pts: list[np.ndarray] = []
    for res in doc.get("pocket_residues_6A", []):
        atoms = res.get("atoms", {})
        if not atoms:
            continue
        names = list(atoms.keys())
        xyz3 = np.asarray([atoms[k] for k in names], dtype=np.float64).reshape(-1, 3)
        xyz2 = (xyz3 - centre[None, :]) @ proj_mat
        for idx, nm in enumerate(names):
            if nm.upper().startswith(("N", "O")):
                polar_pts.append(xyz2[idx])
        if len(xyz3) >= 2:
            dmat = np.linalg.norm(xyz3[:, None, :] - xyz3[None, :, :], axis=2)
            ii, jj = np.where(np.triu((dmat > 0.4) & (dmat <= 1.95), k=1))
            for i_a, j_a in zip(ii, jj):
                segments.append((xyz2[int(i_a)], xyz2[int(j_a)]))
    polar_arr = np.asarray(polar_pts, dtype=np.float64).reshape(-1, 2) if polar_pts else np.zeros((0, 2), dtype=np.float64)
    return segments, polar_arr


def draw_stage2_f1_scatter(
    rows: list[dict[str, Any]],
    pal: dict[str, Any],
    out_png: Path,
    out_md: Path,
) -> dict[str, Any]:
    """Canonical Claimcheck 183 mm 2-panel plot (strictly zero prose/titles/annotations/grid/box on canvas)."""
    cns.install_cns_style("nature")
    fig = cns.make_mm_figure(183.0, 88.0, journal="nature")

    c_gcmc = str(pal["primary"])      # #1E847F rich teal
    c_rand = str(pal["secondary"])    # #C95D3F terracotta
    c_pol = str(pal["accent"])        # #446D9C steel indigo
    c_ref = str(pal["neutral"])       # #8A969C slate

    # Left panel: 1.4 A Hungarian F1 parity scatter (exact 68 x 68 mm square)
    ax1 = cns.ax_mm(fig, 13.5, 13.5, 68.0, 68.0)
    ax1.set_xlim(-0.04, 1.04)
    ax1.set_ylim(-0.04, 1.04)
    ticks_01 = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    ax1.set_xticks(ticks_01)
    ax1.set_yticks(ticks_01)

    diag = cns.add_reference_line(ax1, diagonal=True, color=c_ref, lw=0.65)
    diag.set_label("y = x")

    x_md = np.asarray([float(r["f1_md_1p4A"]) for r in rows], dtype=np.float64)
    x_md_sd = np.asarray([float(r["f1_md_sd_1p4A"]) for r in rows], dtype=np.float64)
    y_gc = np.asarray([float(r["f1_gcmc_1p4A"]) for r in rows], dtype=np.float64)
    y_gc_sd = np.asarray([float(r["f1_gcmc_sd_1p4A"]) for r in rows], dtype=np.float64)
    x_pol = np.asarray([float(r["f1_polar_std_1p4A"]) for r in rows], dtype=np.float64)
    x_rd = np.asarray([float(r["f1_random_1p4A"]) for r in rows], dtype=np.float64)

    ax1.scatter(
        x_rd,
        y_gc,
        s=18.0,
        marker="^",
        color=c_rand,
        edgecolors="#FFFFFF",
        linewidths=0.35,
        alpha=0.88,
        zorder=2,
        label="Accessible random",
    )
    ax1.scatter(
        x_pol,
        y_gc,
        s=17.0,
        marker="s",
        color=c_pol,
        edgecolors="#FFFFFF",
        linewidths=0.35,
        alpha=0.88,
        zorder=3,
        label="Polar standard",
    )
    ax1.errorbar(
        x_md,
        y_gc,
        xerr=x_md_sd,
        yerr=y_gc_sd,
        fmt="o",
        ms=4.6,
        color=c_gcmc,
        mec="#FFFFFF",
        mew=0.45,
        elinewidth=0.55,
        capsize=1.6,
        zorder=4,
        label="Plain NPT MD",
    )

    ax1.set_xlabel("Comparator water F1 at 1.4 A (1)")
    ax1.set_ylabel("Holo GCMC water F1 at 1.4 A (1)")
    ax1.minorticks_off()
    ax1.grid(False)
    ax1.legend(
        frameon=False,
        loc="upper left",
        fontsize=5.6,
        handletextpad=0.35,
        borderpad=0.2,
        labelspacing=0.25,
    )

    # Right panel: paired F1_GCMC - F1_comparator contrast per receptor
    ax2 = cns.ax_mm(fig, 99.0, 13.5, 80.5, 68.0)
    ordered = sorted(rows, key=lambda r: (float(r["d_gcmc_minus_md_1p4A"]), str(r["receptor"])))
    y_pos = np.arange(len(ordered), dtype=np.float64)
    codes = [str(r["receptor"]) for r in ordered]
    d_md = np.asarray([float(r["d_gcmc_minus_md_1p4A"]) for r in ordered], dtype=np.float64)
    d_md_sd = np.asarray([float(r.get("d_gcmc_minus_md_sd_1p4A", 0.0)) for r in ordered], dtype=np.float64)
    d_pol = np.asarray([float(r["d_gcmc_minus_polar_std_1p4A"]) for r in ordered], dtype=np.float64)
    d_rd = np.asarray([float(r["d_gcmc_minus_random_1p4A"]) for r in ordered], dtype=np.float64)

    zero_ln = cns.add_reference_line(ax2, value=0.0, orientation="vertical", color=c_ref, lw=0.65)
    zero_ln.set_label("Zero difference")

    ax2.scatter(
        d_rd,
        y_pos - 0.16,
        s=17.0,
        marker="^",
        color=c_rand,
        edgecolors="#FFFFFF",
        linewidths=0.35,
        alpha=0.88,
        zorder=2,
        label="GCMC - random",
    )
    ax2.scatter(
        d_pol,
        y_pos + 0.16,
        s=16.0,
        marker="s",
        color=c_pol,
        edgecolors="#FFFFFF",
        linewidths=0.35,
        alpha=0.88,
        zorder=3,
        label="GCMC - polar std",
    )
    ax2.errorbar(
        d_md,
        y_pos,
        xerr=d_md_sd,
        fmt="o",
        ms=4.5,
        color=c_gcmc,
        mec="#FFFFFF",
        mew=0.45,
        elinewidth=0.55,
        capsize=1.5,
        zorder=4,
        label="GCMC - plain MD",
    )

    all_x = np.concatenate([d_md - d_md_sd, d_md + d_md_sd, d_pol, d_rd, np.array([-0.15, 0.25])])
    x_lo = min(-0.20, float(np.min(all_x)) - 0.06)
    x_hi = max(0.40, float(np.max(all_x)) + 0.06)
    ax2.set_xlim(x_lo, x_hi)
    ax2.set_ylim(-0.7, max(len(ordered) - 0.3, 0.7))
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(codes)
    ax2.set_xlabel("Paired F1 difference at 1.4 A (1)")
    ax2.set_ylabel("Scored PLA15 receptor (PDB ID)")
    ax2.minorticks_off()
    ax2.grid(False)
    ax2.legend(
        frameon=False,
        loc="lower right",
        fontsize=5.5,
        handletextpad=0.35,
        borderpad=0.2,
        labelspacing=0.25,
    )

    sig = cns.plotted_data_signature(fig)
    audit = cns.export_and_audit(
        fig,
        out_png.with_suffix(""),
        dpi=300,
        expected_data_sig=sig,
        strict=True,
    )
    plt.close(fig)

    out_md.write_text(
        "# Holo Grand-Canonical Water Placement F1 Against Matched Plain Molecular Dynamics and Baselines\n\n"
        "**Paired per-receptor panels compare holo grand-canonical water placement F1 against plain molecular dynamics, polar contacts, and random points.**\n\n"
        "- System: Water-stripped `PLA15` holo crystal complexes (`R = 8.0 A`; crystal waters at resolution `<= 2.5 A`, occupancy `>= 0.50`, `B < 40.0 A^2`).\n"
        f"- Cohort size: `{len(rows)}` scored receptors (`3` paired seeds per receptor; `0`-water receptors sit in `data/f1_excluded.csv`).\n"
        "- One point: One independent `PLA15` receptor (`3`-seed mean one-to-one Hungarian `F1` within `1.4 A` at site occupancy `>= 0.50`).\n"
        f"- Left panel marks and lines: Filled teal circles (`{c_gcmc}`) plot holo grand-canonical `F1` against matched `0.50 ns` plain NPT molecular dynamics `F1`. Filled indigo squares (`{c_pol}`) plot holo grand-canonical `F1` against the greedy polar-contact standard (`2.5` to `3.3 A` protein `N`/`O` contacts). Filled terracotta triangles (`{c_rand}`) plot holo grand-canonical `F1` against `200` uniform accessible-volume draws (`>= 2.6 A` protein and ligand clearance). The dashed slate line (`{c_ref}`, `0.65 pt`) marks `y = x` parity.\n"
        f"- Right panel marks and lines: Filled teal circles (`{c_gcmc}`), indigo squares (`{c_pol}`), and terracotta triangles (`{c_rand}`) show paired per-receptor differences (`F1_GCMC - F1_comparator`) ordered by `F1_GCMC - F1_MD`. The vertical dashed slate line (`{c_ref}`, `0.65 pt`) marks zero difference.\n"
        "- Error bars: Left-panel horizontal and vertical bars show standard deviation across `3` seeds per receptor; right-panel horizontal bars show standard deviation of paired seed differences (`F1_GCMC - F1_MD`) across the `3` shared-start seeds.\n",
        encoding="utf-8",
    )
    return audit


def draw_companion_stage2_pocket_overlays(
    scored_rows: list[dict[str, Any]],
    gcmc_by_code: dict[str, list[dict[str, Any]]],
    md_by_code: dict[str, list[dict[str, Any]]],
    crystal_refs_dir: Path,
    pal: dict[str, Any],
    out_png: Path,
    out_md: Path,
) -> dict[str, Any]:
    """Companion 3D pocket side-chain, bound-ligand, crystal-water, GCMC-water, and plain-MD-water overlays."""
    cns.install_cns_style("nature")
    ordered_rows = sorted(
        scored_rows,
        key=lambda r: (-float(r["d_gcmc_minus_md_1p4A"]), str(r["receptor"])),
    )
    n_pan = len(ordered_rows)
    ncol = 4 if n_pan <= 12 else 5
    nrow = max(1, math.ceil(n_pan / ncol))

    tile_w = 37.5 if ncol == 4 else 29.5
    tile_h = 35.5
    gap_x = 5.0 if ncol == 4 else 4.2
    gap_y = 9.5
    left0 = 12.5
    bottom0 = 10.5
    h_mm = bottom0 + nrow * tile_h + (nrow - 1) * gap_y + 11.5

    fig = cns.make_mm_figure(183.0, h_mm, journal="nature")

    c_gcmc = str(pal["primary"])      # #1E847F teal
    c_cryst = str(pal["secondary"])   # #C95D3F terracotta
    c_md = str(pal["accent"])         # #446D9C steel indigo
    c_lig = str(pal["ink"])           # #1B2528 charcoal
    c_prot = "#B7C3C7"
    c_pol = "#7B8C94"

    first_ax = None
    for idx, row in enumerate(ordered_rows):
        r_i = idx // ncol
        c_i = idx % ncol
        x_mm = left0 + c_i * (tile_w + gap_x)
        y_mm = bottom0 + (nrow - 1 - r_i) * (tile_h + gap_y)
        ax = cns.ax_mm(fig, x_mm, y_mm, tile_w, tile_h)
        if first_ax is None:
            first_ax = ax

        code = str(row["receptor"])
        doc = json.loads((crystal_refs_dir / f"{code}_crystal_ref.json").read_text(encoding="utf-8"))
        centre = np.asarray(doc["ligand_heavy_centroid_A"], dtype=np.float64)
        lig_xyz = np.asarray(doc["ligand_heavy_xyz_A"], dtype=np.float64).reshape(-1, 3)
        cryst_xyz = np.asarray([w["xyz_A"] for w in doc["filtered_waters_8A"]], dtype=np.float64).reshape(-1, 3)
        gcmc_pts = consensus_3seed_sites(gcmc_by_code[code], PRIMARY_SITE_OCC)
        md_pts = consensus_3seed_sites(md_by_code[code], PRIMARY_SITE_OCC)

        basis_src = np.vstack([p for p in (lig_xyz, cryst_xyz) if len(p) > 0]) - centre[None, :]
        if len(basis_src) >= 3:
            _, _, vt = np.linalg.svd(basis_src - basis_src.mean(axis=0), full_matrices=False)
            proj_mat = vt[:2].T
        else:
            proj_mat = np.eye(3, 2, dtype=np.float64)

        def _proj(pts: np.ndarray) -> np.ndarray:
            arr = np.asarray(pts, dtype=np.float64).reshape(-1, 3)
            return (arr - centre[None, :]) @ proj_mat if len(arr) else np.zeros((0, 2), dtype=np.float64)

        res_segs, pol_xy = pocket_residue_Geometry(doc, proj_mat, centre)
        for p0, p1 in res_segs:
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=c_prot, lw=0.45, alpha=0.75, zorder=1)
        if len(pol_xy) > 0:
            ax.scatter(
                pol_xy[:, 0],
                pol_xy[:, 1],
                s=4.5,
                color=c_pol,
                alpha=0.65,
                linewidths=0,
                zorder=2,
            )

        lq = _proj(lig_xyz)
        for bi, bj in doc.get("ligand_heavy_bonds", []):
            ax.plot([lq[bi, 0], lq[bj, 0]], [lq[bi, 1], lq[bj, 1]], color=c_lig, lw=0.85, zorder=3)
        if len(lq) > 0:
            ax.scatter(lq[:, 0], lq[:, 1], s=6.5, color=c_lig, linewidths=0, zorder=4)

        if len(cryst_xyz) > 0:
            cq = _proj(cryst_xyz)
            ax.scatter(
                cq[:, 0],
                cq[:, 1],
                s=34.0,
                facecolors="none",
                edgecolors=c_cryst,
                linewidths=0.95,
                zorder=5,
            )
        if len(md_pts) > 0:
            mq = _proj(md_pts)
            ax.scatter(
                mq[:, 0],
                mq[:, 1],
                s=15.0,
                marker="s",
                color=c_md,
                edgecolors="#FFFFFF",
                linewidths=0.3,
                alpha=0.88,
                zorder=6,
            )
        if len(gcmc_pts) > 0:
            gq = _proj(gcmc_pts)
            ax.scatter(
                gq[:, 0],
                gq[:, 1],
                s=19.0,
                marker="o",
                color=c_gcmc,
                edgecolors="#FFFFFF",
                linewidths=0.35,
                alpha=0.90,
                zorder=7,
            )

        ax.set_xlim(-8.8, 8.8)
        ax.set_ylim(-8.8, 8.8)
        ax.set_xticks([-6, 0, 6])
        ax.set_yticks([-6, 0, 6])
        ax.minorticks_off()
        ax.grid(False)
        ax.set_xlabel(f"{code} PC1 (A)", fontsize=5.8, labelpad=1.2)
        if c_i == 0:
            ax.set_ylabel("PC2 (A)", fontsize=5.8, labelpad=1.2)
        else:
            ax.set_yticklabels([])

    # Shared borderless key at top of figure using proxy handles so every series appears even if panel 0 lacks one
    from matplotlib.lines import Line2D  # noqa: PLC0415

    key_handles = [
        Line2D([0], [0], color=c_prot, lw=0.8, marker="o", ms=2.4, mfc=c_pol, mec="none", label="Pocket side chains & N/O"),
        Line2D([0], [0], color=c_lig, lw=0.95, marker="o", ms=2.8, mfc=c_lig, mec="none", label="Bound crystal ligand"),
        Line2D([0], [0], ls="none", marker="o", ms=4.8, mfc="none", mec=c_cryst, mew=0.95, label="Filtered crystal water"),
        Line2D([0], [0], ls="none", marker="s", ms=3.8, mfc=c_md, mec="#FFFFFF", mew=0.3, label="Plain NPT MD site"),
        Line2D([0], [0], ls="none", marker="o", ms=4.2, mfc=c_gcmc, mec="#FFFFFF", mew=0.35, label="Holo GCMC site"),
    ]
    fig.legend(
        handles=key_handles,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.992),
        ncol=3,
        fontsize=5.6,
        handletextpad=0.35,
        columnspacing=1.1,
    )

    sig = cns.plotted_data_signature(fig)
    audit = cns.export_and_audit(
        fig,
        out_png.with_suffix(""),
        dpi=300,
        expected_data_sig=sig,
        strict=True,
    )
    plt.close(fig)

    listed = ", ".join(
        f"`{r['receptor']}` (`F1_GCMC = {float(r['f1_gcmc_1p4A']):.3f}`, `F1_MD = {float(r['f1_md_1p4A']):.3f}`)"
        for r in ordered_rows
    )
    out_md.write_text(
        "# Companion 3D Pocket Side-Chain, Bound-Ligand, and Water-Site Overlays\n\n"
        "**Principal-plane 3D pocket projections show pocket side chains, bound ligands, crystal waters, grand-canonical sites, and plain molecular dynamics sites.**\n\n"
        f"- System: All `{len(ordered_rows)}` scored `PLA15` holo crystal pockets ordered by paired `F1_GCMC - F1_MD` ({listed}).\n"
        "- Cohort size: One panel per scored `PLA15` receptor (`R = 8.0 A` around the bound crystal ligand heavy-atom centroid).\n"
        f"- Marks, lines, and colors: Cool grey segments (`{c_prot}`) and slate-grey dots (`{c_pol}`) show `6.0 A` pocket residue side-chain bonds and polar `N`/`O` atoms. Charcoal segments and dots (`{c_lig}`) show bound crystal ligand heavy-atom bonds. Open terracotta circles (`{c_cryst}`) show filtered crystal waters (`B < 40.0 A^2`, occupancy `>= 0.50`). Filled indigo squares (`{c_md}`) show `3`-seed consensus plain NPT molecular dynamics water sites (`occupancy >= 0.50`). Filled teal circles (`{c_gcmc}`) show `3`-seed consensus holo grand-canonical water sites (`occupancy >= 0.50`).\n"
        "- Error bars: None. Each panel projects 3D crystal-frame coordinates onto the pocket's two principal inertia axes (`PC1`, `PC2` in `A`).\n",
        encoding="utf-8",
    )
    return audit


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    ap.add_argument("--receipts-dir", type=Path, default=None)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    data_dir = exp_dir / "data"
    fig_dir = exp_dir / "figures"
    crystal_refs_dir = data_dir / "crystal_refs"
    tasks_tsv = exp_dir / "cluster" / "holo_placement_90_tasks.tsv"
    receipts_dir = (args.receipts_dir or (data_dir / "thira_receipts")).resolve()

    task_rows = list(csv.DictReader(tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    if len(task_rows) != 90:
        raise RuntimeError(f"Expected 90 tasks in {tasks_tsv}, found {len(task_rows)}")

    run_rows: list[dict[str, Any]] = []
    gcmc_by_code: dict[str, list[dict[str, Any]]] = {c: [] for c in PLA15_CODES}
    md_by_code: dict[str, list[dict[str, Any]]] = {c: [] for c in PLA15_CODES}

    for trow in task_rows:
        tid = int(trow["task_id"])
        rp = receipts_dir / f"task_{tid:02d}.result.json"
        if not rp.is_file():
            raise FileNotFoundError(f"Missing required receipt: {rp}")
        doc = json.loads(rp.read_text(encoding="utf-8"))
        ok, reasons = evaluate_holo_placement_receipt(
            doc,
            expected_task_id=tid,
            expected_arm=trow["arm"],
            expected_receptor=trow["receptor"],
            expected_start_prmtop_sha256=trow["start_prmtop_sha256"],
            expected_start_rst7_sha256=trow["start_rst7_sha256"],
            expected_shared_npt_seed=int(trow["shared_npt_seed"]),
        )
        if not ok:
            raise RuntimeError(f"Receipt task_{tid:02d} failed verification: {reasons}")
        code = str(doc["receptor"]).upper()
        if doc["arm"] == "holo_loch_gcmc":
            gcmc_by_code[code].append(doc)
        else:
            md_by_code[code].append(doc)
        run_rows.append({
            "task_id": f"task_{tid:02d}",
            "receptor": code,
            "arm": doc["arm"],
            "seed_label": doc["seed_label"],
            "accepted_moves": int(doc["accepted_moves"]),
            "accepted_insertions": int(doc["accepted_insertions"]),
            "accepted_deletions": int(doc["accepted_deletions"]),
            "post_t0_mean_waters": float(doc["post_t0_mean_waters"]),
            "half_split_water_drift": float(doc["half_split_water_drift"]),
            "n_sites_ge_0p50": int(doc["n_sites_ge_0p50"]),
            "ligand_heavy_rmsd_A": float(doc["ligand_heavy_rmsd_A"]),
            "ca_rmsd_to_crystal_A": float(doc["ca_rmsd_to_crystal_A"]),
            "packed_gpu_hours": float(doc["packed_gpu_hours"]),
            "run_verified_ok": int(ok),
        })

    for code in PLA15_CODES:
        gcmc_by_code[code].sort(key=lambda d: int(d["seed_idx"]))
        md_by_code[code].sort(key=lambda d: int(d["seed_idx"]))

    rng = np.random.default_rng(20261228)
    f1_rows: list[dict[str, Any]] = []
    excluded_rows: list[dict[str, Any]] = []
    md_pair_null_rows: list[dict[str, Any]] = []

    for code in PLA15_CODES:
        cryst_doc = json.loads((crystal_refs_dir / f"{code}_crystal_ref.json").read_text(encoding="utf-8"))
        n_filt = int(cryst_doc["n_crystal_filtered_8A"])
        n_unfilt = int(cryst_doc["n_crystal_unfiltered_8A"])
        g_docs = gcmc_by_code[code]
        m_docs = md_by_code[code]
        g_mean_acc = float(np.mean([int(d["accepted_moves"]) for d in g_docs]))
        g_mean_sites = float(np.mean([int(d["n_sites_ge_0p50"]) for d in g_docs]))
        m_mean_sites = float(np.mean([int(d["n_sites_ge_0p50"]) for d in m_docs]))

        if n_filt == 0:
            reason = (
                "0 deposited crystal waters within 8.0 A of bound ligand heavy-atom centroid"
                if n_unfilt == 0
                else f"all {n_unfilt} crystal water(s) within 8.0 A have occupancy < 0.50 or B >= 40.0 A^2"
            )
            excluded_rows.append({
                "receptor": code,
                "n_crystal_unfiltered_8A": n_unfilt,
                "n_crystal_filtered_8A": 0,
                "gcmc_mean_accepted_moves": round(g_mean_acc, 2),
                "gcmc_mean_sites_ge_0p50": round(g_mean_sites, 2),
                "md_mean_sites_ge_0p50": round(m_mean_sites, 2),
                "reason": reason,
            })
            continue

        filt_xyz = np.asarray([w["xyz_A"] for w in cryst_doc["filtered_waters_8A"]], dtype=np.float64).reshape(-1, 3)
        unfilt_xyz = np.asarray([w["xyz_A"] for w in cryst_doc["unfiltered_waters_8A"]], dtype=np.float64).reshape(-1, 3)
        centre_a = np.asarray(cryst_doc["ligand_heavy_centroid_A"], dtype=np.float64)
        prot_heavy = np.asarray(cryst_doc["protein_pocket_heavy_xyz_A"], dtype=np.float64).reshape(-1, 3)
        prot_polar = np.asarray(cryst_doc["protein_pocket_polar_xyz_A"], dtype=np.float64).reshape(-1, 3)
        lig_heavy = np.asarray(cryst_doc["ligand_heavy_xyz_A"], dtype=np.float64).reshape(-1, 3)

        g_f1_1p4_seeds: list[float] = []
        m_f1_1p4_seeds: list[float] = []
        g_f1_1p0_seeds: list[float] = []
        m_f1_1p0_seeds: list[float] = []
        g_f1_unfilt_seeds: list[float] = []
        r_f1_1p4_seeds: list[float] = []
        r_f1_1p0_seeds: list[float] = []
        s_f1_1p4_seeds: list[float] = []
        s_f1_1p0_seeds: list[float] = []

        for gd, md_d in zip(g_docs, m_docs):
            g_pts = _sites_ge_occ(gd, PRIMARY_SITE_OCC)
            m_pts = _sites_ge_occ(md_d, PRIMARY_SITE_OCC)
            g_f1_1p4_seeds.append(counts_one_to_one(g_pts, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"])
            m_f1_1p4_seeds.append(counts_one_to_one(m_pts, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"])
            g_f1_1p0_seeds.append(counts_one_to_one(g_pts, filt_xyz, TIGHT_MATCH_CUTOFF_A)["f1"])
            m_f1_1p0_seeds.append(counts_one_to_one(m_pts, filt_xyz, TIGHT_MATCH_CUTOFF_A)["f1"])
            g_f1_unfilt_seeds.append(counts_one_to_one(g_pts, unfilt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"])

            n_pred = len(g_pts)
            std_pts = polar_standard_holo(centre_a, prot_heavy, prot_polar, lig_heavy, n_pred)
            s_f1_1p4_seeds.append(counts_one_to_one(std_pts, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"])
            s_f1_1p0_seeds.append(counts_one_to_one(std_pts, filt_xyz, TIGHT_MATCH_CUTOFF_A)["f1"])

            rf_1p4: list[float] = []
            rf_1p0: list[float] = []
            for _ in range(200):
                r_pts = accessible_points_holo(centre_a, prot_heavy, lig_heavy, n_pred, rng)
                rf_1p4.append(counts_one_to_one(r_pts, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"])
                rf_1p0.append(counts_one_to_one(r_pts, filt_xyz, TIGHT_MATCH_CUTOFF_A)["f1"])
            r_f1_1p4_seeds.append(float(np.mean(rf_1p4)))
            r_f1_1p0_seeds.append(float(np.mean(rf_1p0)))

        g_cons_pts = consensus_3seed_sites(g_docs, PRIMARY_SITE_OCC)
        m_cons_pts = consensus_3seed_sites(m_docs, PRIMARY_SITE_OCC)
        f1_g_cons = counts_one_to_one(g_cons_pts, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"]
        f1_m_cons = counts_one_to_one(m_cons_pts, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"]
        f1_known = counts_one_to_one(filt_xyz, filt_xyz, PRIMARY_MATCH_CUTOFF_A)["f1"]

        f1_g_1p4 = float(np.mean(g_f1_1p4_seeds))
        f1_m_1p4 = float(np.mean(m_f1_1p4_seeds))
        f1_r_1p4 = float(np.mean(r_f1_1p4_seeds))
        f1_s_1p4 = float(np.mean(s_f1_1p4_seeds))
        f1_g_1p0 = float(np.mean(g_f1_1p0_seeds))
        f1_m_1p0 = float(np.mean(m_f1_1p0_seeds))
        f1_r_1p0 = float(np.mean(r_f1_1p0_seeds))
        f1_s_1p0 = float(np.mean(s_f1_1p0_seeds))
        paired_d_1p4 = np.asarray(g_f1_1p4_seeds, dtype=np.float64) - np.asarray(m_f1_1p4_seeds, dtype=np.float64)
        paired_d_1p0 = np.asarray(g_f1_1p0_seeds, dtype=np.float64) - np.asarray(m_f1_1p0_seeds, dtype=np.float64)

        f1_rows.append({
            "receptor": code,
            "n_crystal_filtered_8A": n_filt,
            "n_crystal_unfiltered_8A": n_unfilt,
            "gcmc_mean_accepted_moves": round(g_mean_acc, 2),
            "gcmc_mean_sites_ge_0p50": round(g_mean_sites, 2),
            "md_mean_sites_ge_0p50": round(m_mean_sites, 2),
            "f1_gcmc_1p4A": round(f1_g_1p4, 6),
            "f1_gcmc_sd_1p4A": round(float(np.std(g_f1_1p4_seeds, ddof=1)), 6),
            "f1_md_1p4A": round(f1_m_1p4, 6),
            "f1_md_sd_1p4A": round(float(np.std(m_f1_1p4_seeds, ddof=1)), 6),
            "f1_random_1p4A": round(f1_r_1p4, 6),
            "f1_polar_std_1p4A": round(f1_s_1p4, 6),
            "f1_known_self_1p4A": round(f1_known, 6),
            "f1_gcmc_unfiltered_1p4A": round(float(np.mean(g_f1_unfilt_seeds)), 6),
            "f1_gcmc_consensus_1p4A": round(f1_g_cons, 6),
            "f1_md_consensus_1p4A": round(f1_m_cons, 6),
            "f1_gcmc_1p0A": round(f1_g_1p0, 6),
            "f1_gcmc_sd_1p0A": round(float(np.std(g_f1_1p0_seeds, ddof=1)), 6),
            "f1_md_1p0A": round(f1_m_1p0, 6),
            "f1_md_sd_1p0A": round(float(np.std(m_f1_1p0_seeds, ddof=1)), 6),
            "f1_random_1p0A": round(f1_r_1p0, 6),
            "f1_polar_std_1p0A": round(f1_s_1p0, 6),
            "d_gcmc_minus_md_1p4A": round(f1_g_1p4 - f1_m_1p4, 6),
            "d_gcmc_minus_md_sd_1p4A": round(float(np.std(paired_d_1p4, ddof=1)), 6),
            "d_gcmc_minus_random_1p4A": round(f1_g_1p4 - f1_r_1p4, 6),
            "d_gcmc_minus_polar_std_1p4A": round(f1_g_1p4 - f1_s_1p4, 6),
            "d_gcmc_minus_md_1p0A": round(f1_g_1p0 - f1_m_1p0, 6),
            "d_gcmc_minus_md_sd_1p0A": round(float(np.std(paired_d_1p0, ddof=1)), 6),
            "canonical_receptor_null": canonical_receptor_null_value(code, salt="P58_STAGE2_20261227"),
        })

        md_pair_null_rows.append({
            "receptor": code,
            "seed_label": "seed_00",
            "group_is_seed1": 0,
            "f1_md_seed_1p4A": round(float(m_f1_1p4_seeds[0]), 6),
        })
        md_pair_null_rows.append({
            "receptor": code,
            "seed_label": "seed_01",
            "group_is_seed1": 1,
            "f1_md_seed_1p4A": round(float(m_f1_1p4_seeds[1]), 6),
        })

    write_csv(data_dir / "holo_runs_90.csv", list(run_rows[0].keys()), run_rows)
    write_csv(data_dir / "holo_f1_per_receptor.csv", list(f1_rows[0].keys()), f1_rows)
    write_csv(data_dir / "md_seed_pair_null.csv", list(md_pair_null_rows[0].keys()), md_pair_null_rows)
    write_csv(
        data_dir / "f1_excluded.csv",
        [
            "receptor",
            "n_crystal_unfiltered_8A",
            "n_crystal_filtered_8A",
            "gcmc_mean_accepted_moves",
            "gcmc_mean_sites_ge_0p50",
            "md_mean_sites_ge_0p50",
            "reason",
        ],
        excluded_rows,
    )

    pal = lock_emerald_teal_palette(exp_dir)
    draw_stage2_f1_scatter(
        f1_rows,
        pal,
        fig_dir / "holo_f1_gcmc_vs_md_scatter.png",
        fig_dir / "holo_f1_gcmc_vs_md_scatter.commentary.md",
    )
    draw_companion_stage2_pocket_overlays(
        f1_rows,
        gcmc_by_code,
        md_by_code,
        crystal_refs_dir,
        pal,
        fig_dir / "companion_holo_pocket_waters_3d.png",
        fig_dir / "companion_holo_pocket_waters_3d.commentary.md",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
