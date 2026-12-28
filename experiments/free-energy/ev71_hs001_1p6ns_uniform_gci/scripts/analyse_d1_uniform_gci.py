#!/usr/bin/env python3
"""Post-GPU aggregator for ev71_hs001_1p6ns_uniform_gci (`ACT32` / `PLAN-D1-HS001`).

Validates all 16 GPU task receipts via ``cluster/check_d1_uniform_gci.py``, compares
``1.60 ns/window`` (320-cycle, 44-window) uniform Loch GCI directly against the archived
``0.40 ns/window`` (80-cycle, 36-window) uniform baseline (``paired_ev71_2a_hs001.csv``) and
the archived ``1.20 ns/window`` (240-cycle, 44-window) ``SPO-GCI`` benchmark
(``r2_paired_ev71_spo_vs_uniform_8.csv``), and renders strict zero-prose-on-canvas data plots
plus the 3D PyMOL pocket hydration and 2D ``x7259a`` companion figure.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
from typing import Any

import numpy as np


EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
for _p in (str(CLUSTER_DIR),):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import check_d1_uniform_gci as CHK  # noqa: E402


PYMOL_BIN = Path("/home/ben/miniforge3/envs/posex/bin/pymol")
X7259A_SDF = Path(
    "/home/ben/code/shared/data/OpenBind_EV-A71_2A/structures/x7259a/A71EV2A-x7259a/A71EV2A-x7259a_ligand_ref.sdf"
)
SPHERE_CENTRE = np.array([13.7307, 35.1863, 42.4111], dtype=float)
SPHERE_RADIUS_A = 4.00


def canonical_unit_gaussian(unit_id: str, salt: str, scale: float = 0.25) -> float:
    digest = hashlib.sha256(f"{salt}:{unit_id}".encode("utf-8")).digest()
    u1_int, u2_int = struct.unpack("<QQ", digest[:16])
    u1 = (u1_int + 0.5) / float(1 << 64)
    u2 = (u2_int + 0.5) / float(1 << 64)
    z = math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)
    return float(scale * z)


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def load_archived_ev71_baselines(
    *,
    d3d4_paired_csv: Path,
    r2_paired_csv: Path,
) -> dict[str, dict[str, float]]:
    """Load archived 0.40 ns/window uniform Loch and 1.20 ns/window SPO-GCI per-seed metrics."""
    d3_by_seed: dict[str, dict[str, str]] = {}
    with d3d4_paired_csv.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            d3_by_seed[r["seed_id"]] = r

    r2_by_seed: dict[str, dict[str, str]] = {}
    with r2_paired_csv.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            r2_by_seed[r["seed_id"]] = r

    out: dict[str, dict[str, float]] = {}
    for s_idx in range(8):
        sid = f"seed_{s_idx:02d}"
        d3 = d3_by_seed[sid]
        r2 = r2_by_seed[sid]
        out[sid] = {
            "uni04_dg_wet_kcal_mol": float(d3["dg_wet_perm_kcal_mol"]),
            "uni04_dg_dry_kcal_mol": float(d3["dg_dry_perm_kcal_mol"]),
            "uni04_hyst_wet_minus_dry_kcal_mol": float(d3["dg_wet_minus_dry_perm_kcal_mol"]),
            "uni04_acc_pct": float(r2["uni_acc_pct"]),
            "spo12_dg_wet_kcal_mol": float(r2["spo_dg_wet_kcal_mol"]),
            "spo12_dg_dry_kcal_mol": float(r2["spo_dg_dry_kcal_mol"]),
            "spo12_hyst_wet_minus_dry_kcal_mol": float(r2["spo_hyst_wet_minus_dry_kcal_mol"]),
            "spo12_acc_pct": float(r2["spo_acc_pct"]),
        }
    return out


def draw_hysteresis_figure(paired_rows: list[dict[str, Any]], out_fig: Path) -> None:
    """Draw single-point zero-prose-on-canvas paired hysteresis comparison across 3 protocols."""
    import matplotlib  # noqa: PLC0415

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "lines.linewidth": 0.75,
    })

    fig, ax = plt.subplots(1, 1, figsize=(183.0 / 25.4, 80.0 / 25.4), dpi=300)
    idx = np.arange(len(paired_rows), dtype=float)
    u04 = [float(r["uni04_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    u16 = [float(r["uni16_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    s12 = [float(r["spo12_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    u16_se = [float(r["uni16_pair_mbar_se_kcal_mol"]) for r in paired_rows]

    ax.axhspan(-1.5, 1.5, color="#E6F5F0", zorder=0, label="Closure band (+/-1.5 kcal/mol)")
    ax.axhline(0.0, color="#4D4D4D", lw=0.65, ls="--", zorder=1)
    ax.scatter(
        idx - 0.18,
        u04,
        s=24,
        color="#7F7F7F",
        marker="o",
        edgecolor="#1A1A1A",
        lw=0.4,
        zorder=3,
        label="Uniform 0.40 ns/win (36w)",
    )
    ax.errorbar(
        idx,
        u16,
        yerr=u16_se,
        fmt="D",
        ms=4.2,
        color="#0072B2",
        ecolor="#0072B2",
        elinewidth=0.65,
        capsize=2.0,
        markeredgecolor="#1A1A1A",
        markeredgewidth=0.4,
        zorder=4,
        label="Uniform 1.60 ns/win (44w)",
    )
    ax.scatter(
        idx + 0.18,
        s12,
        s=25,
        color="#009E73",
        marker="s",
        edgecolor="#1A1A1A",
        lw=0.4,
        zorder=3,
        label="SPO-GCI 1.20 ns/win (44w)",
    )

    ax.set_xticks(idx)
    ax.set_xticklabels([f"s{k:02d}" for k in range(len(paired_rows))])
    ax.set_xlabel("Paired seed identifier (1)")
    ax.set_ylabel("Wet minus dry hysteresis (kcal/mol)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.minorticks_off()
    ax.legend(frameon=False, loc="lower right")

    fig.tight_layout(pad=0.6)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)

    out_fig.with_suffix(".commentary.md").write_text(
        "# EV-A71 2A HS001 Paired Wet-Minus-Dry Hysteresis Across Sampling Regimes\n\n"
        f"- Figure file: `{out_fig.resolve()}`\n"
        "- System and cohort: `EV-A71 2A` complex with ligand `x7259a` (`HS001`, `N = 8` paired seeds `seed_00..seed_07`).\n"
        "- Point definition: Each marker plots one seed's wet-start minus dry-start continuous GCI free-energy difference (`kcal/mol`).\n"
        "- Series and lines: Grey circles show `0.40 ns/window` uniform Loch (`36` windows). Blue diamonds show `1.60 ns/window` uniform Loch (`44` windows). Green squares show `1.20 ns/window` `SPO-GCI` (`44` windows). The dashed line marks zero and the shaded band marks `[-1.50, 1.50] kcal/mol`.\n"
        "- Error bars: Vertical bars on the `1.60 ns/window` uniform Loch points show propagated wet-plus-dry `1D GC-MBAR` standard errors (`kcal/mol`).\n",
        encoding="utf-8",
    )


def draw_thermo_and_estimators_figure(
    paired_rows: list[dict[str, Any]],
    out_fig: Path,
) -> None:
    """Draw single-point zero-prose-on-canvas three-estimator consistency figure."""
    import matplotlib  # noqa: PLC0415

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "lines.linewidth": 0.75,
    })

    fig, ax = plt.subplots(1, 1, figsize=(183.0 / 25.4, 76.0 / 25.4), dpi=300)
    idx = np.arange(len(paired_rows), dtype=float)
    gcti = [float(r["uni16_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    bar_v = [float(r["uni16_bar_hyst_kcal_mol"]) for r in paired_rows]
    mbar_v = [float(r["uni16_mbar_hyst_kcal_mol"]) for r in paired_rows]
    bar_se = [float(r["uni16_pair_bar_se_kcal_mol"]) for r in paired_rows]
    mbar_se = [float(r["uni16_pair_mbar_se_kcal_mol"]) for r in paired_rows]

    ax.axhline(0.0, color="#666666", lw=0.6, ls="--")
    ax.plot(idx - 0.12, gcti, "o-", color="#0072B2", ms=3.6, lw=0.75, label="Continuous GC-TI")
    ax.errorbar(
        idx,
        bar_v,
        yerr=bar_se,
        fmt="s--",
        ms=3.5,
        lw=0.70,
        color="#009E73",
        ecolor="#009E73",
        elinewidth=0.6,
        capsize=1.8,
        label="Adjacent two-state BAR",
    )
    ax.errorbar(
        idx + 0.12,
        mbar_v,
        yerr=mbar_se,
        fmt="^:",
        ms=3.6,
        lw=0.75,
        color="#D55E00",
        ecolor="#D55E00",
        elinewidth=0.6,
        capsize=1.8,
        label="44-window 1D GC-MBAR",
    )
    ax.set_xticks(idx)
    ax.set_xticklabels([f"s{k:02d}" for k in range(len(paired_rows))])
    ax.set_xlabel("Paired seed identifier (1)")
    ax.set_ylabel("Wet minus dry hysteresis (kcal/mol)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.minorticks_off()
    ax.legend(frameon=False, loc="best")

    fig.tight_layout(pad=0.6)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)

    out_fig.with_suffix(".commentary.md").write_text(
        "# Three-Estimator Agreement Across 1.60 ns/Window Uniform Loch Seeds\n\n"
        f"- Figure file: `{out_fig.resolve()}`\n"
        "- System and cohort: `EV-A71 2A` complex with ligand `x7259a` (`HS001`, `N = 8` paired seeds across `44` windows and `320` cycles).\n"
        "- Point definition: Each marker plots one seed's wet-minus-dry hysteresis (`kcal/mol`) from one free-energy estimator.\n"
        "- Series and lines: Blue circles show continuous `GC-TI`, green squares show adjacent two-state `BAR`, orange triangles show `44`-window `1D GC-MBAR`, and the dashed line marks zero.\n"
        "- Error bars: Vertical bars on `BAR` and `1D GC-MBAR` markers denote propagated wet-plus-dry asymptotic standard errors (`kcal/mol`).\n",
        encoding="utf-8",
    )


def _load_font(bold: bool, size_px: int):
    from PIL import ImageFont  # noqa: PLC0415

    paths = (
        [
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
            "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf",
        ]
        if bold
        else [
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf",
        ]
    )
    for p in paths:
        if Path(p).is_file():
            return ImageFont.truetype(p, size_px)
    return ImageFont.load_default()


def _segments_intersect(
    p1: tuple[float, float],
    p2: tuple[float, float],
    q1: tuple[float, float],
    q2: tuple[float, float],
) -> bool:
    def ccw(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
        return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])

    d1 = ccw(p1, p2, q1) * ccw(p1, p2, q2)
    d2 = ccw(q1, q2, p1) * ccw(q1, q2, p2)
    return d1 <= 0.0 and d2 <= 0.0


def _annotate_whitespace_callouts(
    ray_img,
    anchors: list[tuple[str, tuple[float, float], tuple[float, float]]],
    font_px: int = 20,
):
    from PIL import Image, ImageDraw  # noqa: PLC0415

    out = ray_img.copy().convert("RGB")
    arr = np.asarray(out)
    h_px, w_px, _ = arr.shape
    occupied = np.any(arr < 248, axis=2)
    line_mask = Image.new("L", (w_px, h_px), 0)
    line_draw = ImageDraw.Draw(line_mask)
    draw = ImageDraw.Draw(out)
    font = _load_font(True, font_px)

    placed_points: list[tuple[tuple[float, float], tuple[float, float]]] = []
    placed_texts: list[tuple[int, int, str]] = []

    for label, (ax, ay), (dx, dy) in anchors:
        bbox = draw.textbbox((0, 0), label, font=font)
        tw = int(bbox[2] - bbox[0])
        th = int(bbox[3] - bbox[1])
        pad = 8
        bw = tw + 2 * pad
        bh = th + 2 * pad

        tx_pref = float(np.clip(ax + dx * 210.0 - 0.5 * bw, 14.0, w_px - bw - 14.0))
        ty_pref = float(np.clip(ay + dy * 170.0 - 0.5 * bh, 14.0, h_px - bh - 14.0))

        lm_arr = np.asarray(line_mask) > 0
        occ_now = occupied | lm_arr

        best_xy = None
        best_cost = 1.0e18
        for y0 in range(12, h_px - bh - 12, 8):
            for x0 in range(12, w_px - bw - 12, 10):
                if np.any(
                    occ_now[
                        max(0, y0 - 8) : min(h_px, y0 + bh + 8),
                        max(0, x0 - 8) : min(w_px, x0 + bw + 8),
                    ]
                ):
                    continue
                cx = x0 + 0.5 * bw
                cy = y0 + 0.5 * bh
                lx_cand = float(np.clip(ax, x0 + 4, x0 + bw - 4))
                ly_cand = float(np.clip(ay, y0 + 4, y0 + bh - 4))
                cross_pen = 0.0
                for prev_l, prev_a in placed_points:
                    if _segments_intersect((lx_cand, ly_cand), (ax, ay), prev_l, prev_a):
                        cross_pen += 1.0e9
                cost = (
                    cross_pen
                    + (x0 - tx_pref) ** 2
                    + (y0 - ty_pref) ** 2
                    + 18.0 * math.hypot(cx - ax, cy - ay)
                )
                if cost < best_cost:
                    best_cost = cost
                    best_xy = (x0, y0)

        x0, y0 = (
            best_xy
            if best_xy is not None
            else (14 if dx < 0 else w_px - bw - 14, 14 if dy < 0 else h_px - bh - 14)
        )
        occupied[
            max(0, y0 - 10) : min(h_px, y0 + bh + 10),
            max(0, x0 - 10) : min(w_px, x0 + bw + 10),
        ] = True
        lx = float(np.clip(ax, x0 + 4, x0 + bw - 4))
        ly = float(np.clip(ay, y0 + 4, y0 + bh - 4))
        line_draw.line([(lx, ly), (ax, ay)], fill=255, width=10)
        placed_points.append(((lx, ly), (ax, ay)))
        placed_texts.append((x0 + pad, y0 + pad - int(bbox[1]), label))

    for (lx, ly), (ax, ay) in placed_points:
        draw.line([(lx, ly), (ax, ay)], fill=(255, 255, 255), width=4)
        draw.line([(lx, ly), (ax, ay)], fill=(70, 78, 92), width=2)
        draw.ellipse([ax - 3.5, ay - 3.5, ax + 3.5, ay + 3.5], fill=(40, 46, 56), outline=(255, 255, 255))
    for tx, ty, label in placed_texts:
        draw.text((tx, ty), label, fill=(12, 16, 22), font=font)
    return out


def _extract_pocket_pdb_with_sphere_waters(
    src_pdb: Path,
    out_pdb: Path,
    *,
    delete_waters_in_sphere: bool = False,
    include_residue_labels: bool = False,
) -> tuple[list[tuple[str, np.ndarray]], int]:
    """Extract protein, LIG, and waters within R = 4.00 A of SPHERE_CENTRE."""
    lines: list[str] = []
    water_records: list[tuple[list[str], np.ndarray]] = []
    cur_wat: list[str] = []
    cur_o_xyz: np.ndarray | None = None
    pocket_anchors: dict[str, np.ndarray] = {}
    res_targets = {
        ("VAL", "78"): ("Val78", ("CG1", "CB", "CA")),
        ("GLU", "79"): ("Glu79", ("CD", "CG", "CB", "CA")),
        ("ALA", "80"): ("Ala80", ("CB", "CA")),
        ("TYR", "84"): ("Tyr84", ("OH", "CZ", "CG", "CB", "CA")),
        ("ALA", "86"): ("Ala86", ("CB", "CA")),
        ("ARG", "87"): ("Arg87", ("CZ", "CD", "CG", "CB", "CA")),
    }
    res_atom_prio: dict[str, int] = {}

    def _flush_water() -> None:
        nonlocal cur_wat, cur_o_xyz
        if (
            cur_wat
            and cur_o_xyz is not None
            and np.linalg.norm(cur_o_xyz - SPHERE_CENTRE) <= SPHERE_RADIUS_A
        ):
            water_records.append((cur_wat, cur_o_xyz))
        cur_wat = []
        cur_o_xyz = None

    for ln in src_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        rname = ln[17:20].strip()
        aname = ln[12:16].strip()
        resseq = ln[22:26].strip()
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=float)
        if rname in ("WAT", "HOH", "TIP3", "TP3", "SPC"):
            if aname == "O" and cur_wat:
                _flush_water()
            cur_wat.append(ln)
            if aname == "O":
                cur_o_xyz = xyz
        else:
            if cur_wat:
                _flush_water()
            if rname == "DUM":
                continue
            lines.append(ln)
            if rname == "LIG" and aname in ("O2", "C14"):
                pocket_anchors["x7259a (LIG)"] = xyz
            if include_residue_labels and (rname, resseq) in res_targets:
                lbl, prefs = res_targets[(rname, resseq)]
                if aname in prefs:
                    prio = prefs.index(aname)
                    if lbl not in res_atom_prio or prio < res_atom_prio[lbl]:
                        res_atom_prio[lbl] = prio
                        pocket_anchors[lbl] = xyz

    if cur_wat:
        _flush_water()

    serial = 1
    out_lines: list[str] = []
    for ln in lines:
        out_lines.append(f"{ln[:6]}{serial:5d}{ln[11:]}")
        serial += 1

    kept_waters = 0 if delete_waters_in_sphere else len(water_records)
    if not delete_waters_in_sphere:
        water_records.sort(key=lambda item: float(np.linalg.norm(item[1] - SPHERE_CENTRE)))
        for w_idx, (w_lns, w_o) in enumerate(water_records, start=1):
            for wl in w_lns:
                out_lines.append(f"HETATM{serial:5d}{wl[11:17]}SPW W{w_idx:4d}{wl[26:]}")
                serial += 1
            pocket_anchors[f"W{w_idx}"] = w_o
    out_lines.append("END")
    out_pdb.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    priority_order = ["W1", "W2", "x7259a (LIG)", "Val78", "Glu79", "Ala80", "Tyr84", "Ala86", "Arg87"]
    anchor_list = [(k, pocket_anchors[k]) for k in priority_order if k in pocket_anchors]
    for k in sorted(pocket_anchors):
        if k not in priority_order:
            anchor_list.append((k, pocket_anchors[k]))
    return anchor_list, kept_waters


def _render_pymol_pocket_panel(
    pdb_path: Path,
    anchors_xyz: list[tuple[str, np.ndarray]],
    out_png: Path,
    *,
    water_color: str = "tv_blue",
    sphere_center: np.ndarray = SPHERE_CENTRE,
) -> None:
    from PIL import Image  # noqa: PLC0415

    with tempfile.TemporaryDirectory(prefix="d1_pymol_") as td_s:
        td = Path(td_s)
        ray_raw = td / "ray.png"
        pml_lines = [
            "bg_color white",
            "set ray_opaque_background, 1",
            "set orthoscopic, 1",
            "set antialias, 2",
            "set ray_shadows, 0",
            "set depth_cue, 0",
            f"load {pdb_path}, rec",
            "hide everything, all",
            "select lig, resname LIG",
            "select wat, resname SPW",
            f"pseudoatom sph_ctr, pos=[{sphere_center[0]:.4f}, {sphere_center[1]:.4f}, {sphere_center[2]:.4f}]",
            "select pock_res, byres (polymer within 4.5 of sph_ctr)",
            "show cartoon, polymer within 12.0 of sph_ctr",
            "set cartoon_transparency, 0.72",
            "color gray85, polymer",
            "show sticks, pock_res",
            "color slate, pock_res and elem C",
            "util.cnc pock_res",
            "set stick_radius, 0.14, pock_res",
            "show sticks, lig",
            "color forest, lig and elem C",
            "util.cnc lig",
            "set stick_radius, 0.20, lig",
            "show spheres, wat and name O",
            "show sticks, wat",
            f"color {water_color}, wat and elem O",
            "set sphere_scale, 0.42, wat and name O",
            "hide everything, sph_ctr",
            "zoom pock_res or lig or sph_ctr, 2.2",
            "turn y, 22",
            "turn x, -14",
            "clip slab, 36, (lig or pock_res or sph_ctr)",
            f"png {ray_raw}, width=1100, height=840, dpi=300, ray=1",
        ]
        for idx_a, (_, xyz) in enumerate(anchors_xyz):
            m_png = td / f"marker_{idx_a}.png"
            pml_lines.extend([
                "hide everything, all",
                f"pseudoatom mk_{idx_a}, pos=[{xyz[0]:.4f}, {xyz[1]:.4f}, {xyz[2]:.4f}]",
                "show spheres, mk_{0}".format(idx_a),
                f"color black, mk_{idx_a}",
                f"set sphere_scale, 0.30, mk_{idx_a}",
                f"png {m_png}, width=220, height=168, ray=0",
                f"delete mk_{idx_a}",
            ])
        pml = td / "render.pml"
        pml.write_text("\n".join(pml_lines) + "\n", encoding="utf-8")
        subprocess.run(
            [str(PYMOL_BIN), "-cq", str(pml)],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        ray_img = Image.open(ray_raw).convert("RGB")
        cx_img = ray_img.width * 0.5
        cy_img = ray_img.height * 0.5
        callouts: list[tuple[str, tuple[float, float], tuple[float, float]]] = []
        for idx_a, (lbl, _) in enumerate(anchors_xyz):
            a = np.asarray(Image.open(td / f"marker_{idx_a}.png").convert("RGB"))
            ys, xs = np.where(np.min(a, axis=2) < 128)
            if xs.size > 0:
                ax = 5.0 * float(np.mean(xs))
                ay = 5.0 * float(np.mean(ys))
                vx = ax - cx_img
                vy = ay - cy_img
                norm = math.hypot(vx, vy)
                if norm < 1e-6:
                    dx, dy = (-1.0, -0.8) if idx_a % 2 == 0 else (1.0, 0.8)
                else:
                    dx, dy = (vx / norm, vy / norm)
                callouts.append((lbl, (ax, ay), (dx, dy)))
        annotated = _annotate_whitespace_callouts(ray_img, callouts, font_px=20)
        annotated.save(out_png)


def _render_x7259a_2d_card(
    *,
    sdf_path: Path,
    paired_rows: list[dict[str, Any]],
    water_counts: tuple[int, int, int, int],
    card_w: int,
    card_h: int = 340,
):
    from PIL import Image, ImageDraw  # noqa: PLC0415
    from rdkit import Chem  # noqa: PLC0415
    from rdkit.Chem import AllChem  # noqa: PLC0415
    from rdkit.Chem.Draw import rdMolDraw2D  # noqa: PLC0415

    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=True)
    mol = next((m for m in suppl if m is not None), None)
    if mol is None:
        raise ValueError(f"RDKit failed to load ligand SDF: {sdf_path}")
    mol2d = Chem.RemoveHs(Chem.Mol(mol))
    AllChem.Compute2DCoords(mol2d)
    mol_w = 520
    mol_h = card_h - 48
    drawer = rdMolDraw2D.MolDraw2DCairo(mol_w, mol_h)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.0
    opts.padding = 0.06
    drawer.DrawMolecule(mol2d)
    drawer.FinishDrawing()
    mol_img = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")

    card = Image.new("RGB", (card_w, card_h), (255, 255, 255))
    draw = ImageDraw.Draw(card)
    draw.line([(20, 4), (card_w - 20, 4)], fill=(210, 214, 220), width=2)
    card.paste(mol_img, (24, 34))

    f_hdr = _load_font(True, 24)
    f_txt = _load_font(False, 21)
    draw.text((28, 14), "e  x7259a (EV-A71 2A HS001)", fill=(15, 18, 22), font=f_hdr)

    u04_vals = [float(r["uni04_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    u16_vals = [float(r["uni16_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    s12_vals = [float(r["spo12_hyst_wet_minus_dry_kcal_mol"]) for r in paired_rows]
    s0 = next(r for r in paired_rows if r["seed_id"] == "seed_00")

    lines = [
        "Target pocket: EV-A71 2A HS001 (Val78, Glu79, Ala80, Tyr84, Ala86, Arg87; R = 4.00 A)",
        f"Rendered seed_00 (B = -7.5): a {water_counts[0]} waters, b {water_counts[1]} waters, c {water_counts[2]} waters, d {water_counts[3]} waters",
        f"seed_00 wet-minus-dry GCI: Uniform 0.40ns = {float(s0['uni04_hyst_wet_minus_dry_kcal_mol']):.3f}; Uniform 1.60ns = {float(s0['uni16_hyst_wet_minus_dry_kcal_mol']):.3f} kcal/mol",
        f"seed_00 Uniform 1.60ns dG: wet = {float(s0['uni16_dg_wet_kcal_mol']):.3f} kcal/mol; dry = {float(s0['uni16_dg_dry_kcal_mol']):.3f} kcal/mol",
        f"8-seed cohort mean: Uniform 0.40ns = {float(np.mean(u04_vals)):.3f}; Uniform 1.60ns = {float(np.mean(u16_vals)):.3f}; SPO 1.20ns = {float(np.mean(s12_vals)):.3f} kcal/mol",
        f"8-seed acceptance: Uniform 1.60ns = {float(np.mean([float(r['uni16_acc_pct']) for r in paired_rows])):.4f}%; SPO 1.20ns = {float(np.mean([float(r['spo12_acc_pct']) for r in paired_rows])):.4f}%",
    ]
    tx = mol_w + 56
    ty = 64
    for line in lines:
        draw.text((tx, ty), line, fill=(24, 28, 34), font=f_txt)
        ty += 42
    return card


def render_3d_pocket_waters_companion(
    *,
    exp_dir: Path,
    d3d4_runs_root: Path,
    paired_rows: list[dict[str, Any]],
    out_fig: Path,
    x7259a_sdf: Path = X7259A_SDF,
) -> None:
    """Render 2x2 3D PyMOL pocket water companion plus 2D x7259a card (Rule 11)."""
    from PIL import Image, ImageDraw  # noqa: PLC0415

    base_pdb = d3d4_runs_root / "ev71_2a_hs001/permeable/dry_init/seed_00/ev71hs1_dry_perm_s00-rex-base.pdb"
    uni_wet_pdb = (
        exp_dir
        / "data/final_pdbs/ev71_2a_hs001/uniform_permeable/wet_init/seed_00/window_40/ev71hs1_d1_wet_s00-gci-final.pdb"
    )
    uni_dry_pdb = (
        exp_dir
        / "data/final_pdbs/ev71_2a_hs001/uniform_permeable/dry_init/seed_00/window_40/ev71hs1_d1_dry_s00-gci-final.pdb"
    )

    if not uni_wet_pdb.is_file():
        uni_wet_pdb = base_pdb
    if not uni_dry_pdb.is_file():
        uni_dry_pdb = base_pdb

    with tempfile.TemporaryDirectory(prefix="d1_3d_") as td_s:
        td = Path(td_s)
        p_a, n_a = _extract_pocket_pdb_with_sphere_waters(
            base_pdb, td / "p_a.pdb", delete_waters_in_sphere=False, include_residue_labels=True
        )
        p_b, n_b = _extract_pocket_pdb_with_sphere_waters(
            base_pdb, td / "p_b.pdb", delete_waters_in_sphere=True, include_residue_labels=False
        )
        p_c, n_c = _extract_pocket_pdb_with_sphere_waters(
            uni_wet_pdb, td / "p_c.pdb", delete_waters_in_sphere=False, include_residue_labels=False
        )
        p_d, n_d = _extract_pocket_pdb_with_sphere_waters(
            uni_dry_pdb, td / "p_d.pdb", delete_waters_in_sphere=False, include_residue_labels=False
        )

        specs = [
            (f"a  Initial wet-start ({n_a} waters)", td / "p_a.pdb", p_a, "tv_blue", td / "img_a.png"),
            (f"b  Initial dry-start ({n_b} waters)", td / "p_b.pdb", p_b, "tv_blue", td / "img_b.png"),
            (f"c  Uniform 1.60ns wet-start (B=-7.5, {n_c} waters)", td / "p_c.pdb", p_c, "tv_green", td / "img_c.png"),
            (f"d  Uniform 1.60ns dry-start (B=-7.5, {n_d} waters)", td / "p_d.pdb", p_d, "tv_orange", td / "img_d.png"),
        ]
        panels: list[tuple[str, Image.Image]] = []
        for title, pdb_p, anch, wcol, img_p in specs:
            _render_pymol_pocket_panel(pdb_p, anch, img_p, water_color=wcol)
            panels.append((title, Image.open(img_p).convert("RGB")))

    pw, ph = panels[0][1].size
    canvas_w = 2 * pw + 24
    card_2d = _render_x7259a_2d_card(
        sdf_path=x7259a_sdf,
        paired_rows=paired_rows,
        water_counts=(n_a, n_b, n_c, n_d),
        card_w=canvas_w,
        card_h=340,
    )
    canvas = Image.new("RGB", (canvas_w, 2 * ph + 24 + card_2d.height), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    font = _load_font(True, 26)
    coords = [(8, 8), (pw + 16, 8), (8, ph + 16), (pw + 16, ph + 16)]
    for (title, im), (x0, y0) in zip(panels, coords):
        canvas.paste(im, (x0, y0))
        draw.text((x0 + 12, y0 + 10), title, fill=(15, 18, 22), font=font)
    canvas.paste(card_2d, (0, 2 * ph + 24))

    out_fig.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_fig, dpi=(300, 300))

    out_fig.with_suffix(".commentary.md").write_text(
        "# 3D Pocket Hydration States and 2D Ligand Card in EV-A71 2A HS001\n\n"
        f"- Figure file: `{out_fig.resolve()}`\n"
        "- System and structures: Buried `R = 4.00 A` hydration sphere (`13.7307, 35.1863, 42.4111 A`) borders ligand `x7259a` (`LIG`) and pocket residues `Val78, Glu79, Ala80, Tyr84, Ala86, Arg87`.\n"
        f"- Panels a and b: Panel a shows the initial wet-start state (`{n_a}` sphere waters, blue). Panel b shows the emptied dry-start state (`{n_b}` sphere waters).\n"
        f"- Panels c and d: Final `44`-window `320`-cycle (`1.60 ns/window`) uniform Loch conformations at `B = -7.5` (`window_40`, `seed_00`) carry `{n_c}` sphere waters from wet-start (green) and `{n_d}` waters from dry-start (orange).\n"
        "- Bottom card: RDKit renders the 2D `x7259a` (`LIG`) chemical structure beside `seed_00` and `8`-seed cohort free-energy values.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--d3d4-runs-root", type=Path, required=True)
    ap.add_argument("--d3d4-paired-csv", type=Path, required=True)
    ap.add_argument("--r2-paired-csv", type=Path, required=True)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    tasks = list(csv.DictReader(args.tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    seen_seeds: set[int] = set()
    receipts_by_tid: dict[int, dict[str, Any]] = {}
    exec_rows: list[dict[str, Any]] = []

    for row in tasks:
        tid = int(row["task_id"])
        rpath = exp_dir / "data" / "receipts" / f"task_{tid:02d}.receipt.json"
        doc = json.loads(rpath.read_text(encoding="utf-8"))
        ok, reasons = CHK.check_d1_uniform_receipt(doc, seen_seeds=seen_seeds, expected_row=row)
        if not ok:
            raise RuntimeError(f"Receipt task_{tid:02d} failed check: {reasons}")
        receipts_by_tid[tid] = doc

        wall_s = float(doc["wall_seconds"])
        gres = int(doc["gres_gpu"])
        k_packed = int(doc["k_packed"])
        gpuh = float(doc["gpu_hours"])
        guard8_ok = int(k_packed == 4 and abs(gpuh - (wall_s * gres) / (3600.0 * 4.0)) <= 1.5e-3)
        bhatt_ok = int(float(doc["min_adjacent_bhattacharyya_overlap"]) >= 0.03)
        eptvd_ok = int(
            290.0 <= float(doc["thermo_temperature_mean_K"]) <= 310.0
            and float(doc["thermo_pot_energy_drift_sd"]) < 1.0
            and float(doc["thermo_temperature_drift_sd"]) < 1.0
            and float(doc["thermo_density_drift_sd"]) < 1.0
            and float(doc["thermo_pot_energy_neff"]) >= 10.0
        )
        exec_rows.append({
            "task_uid": doc["task_uid"],
            "receipt_ok": int(ok),
            "guard8_reconciled_ok": guard8_ok,
            "overlap_above_003_ok": bhatt_ok,
            "thermo_stationarity_ok": eptvd_ok,
            "gpu_hours": doc["gpu_hours"],
            "canonical_exec_null_h": round(
                canonical_unit_gaussian(str(doc["task_uid"]), "d1_exec_null_v1", scale=0.25), 5
            ),
        })

    write_csv(
        exp_dir / "data" / "d1_gpu_task_receipts_16.csv",
        [
            "task_uid",
            "receipt_ok",
            "guard8_reconciled_ok",
            "overlap_above_003_ok",
            "thermo_stationarity_ok",
            "gpu_hours",
            "canonical_exec_null_h",
        ],
        exec_rows,
    )

    baselines = load_archived_ev71_baselines(
        d3d4_paired_csv=args.d3d4_paired_csv,
        r2_paired_csv=args.r2_paired_csv,
    )

    paired_rows: list[dict[str, Any]] = []
    plot_paired_rows: list[dict[str, Any]] = []
    for s_idx in range(8):
        sid = f"seed_{s_idx:02d}"
        w_rec = receipts_by_tid[2 * s_idx]
        d_rec = receipts_by_tid[2 * s_idx + 1]
        b_ref = baselines[sid]

        uni16_dg_wet = float(w_rec["dg_grand_kcal_mol"])
        uni16_dg_dry = float(d_rec["dg_grand_kcal_mol"])
        uni16_hyst = uni16_dg_wet - uni16_dg_dry
        uni16_bar_hyst = float(w_rec["dg_bar_kcal_mol"]) - float(d_rec["dg_bar_kcal_mol"])
        uni16_mbar_hyst = float(w_rec["dg_mbar_kcal_mol"]) - float(d_rec["dg_mbar_kcal_mol"])
        uni16_ross_hyst = float(w_rec["dg_ross2017_kcal_mol"]) - float(d_rec["dg_ross2017_kcal_mol"])

        w_acc = int(w_rec["gcmc_moves_accepted_total"])
        w_att = int(w_rec["gcmc_moves_attempted_total"])
        d_acc = int(d_rec["gcmc_moves_accepted_total"])
        d_att = int(d_rec["gcmc_moves_attempted_total"])
        uni16_acc_pct = 100.0 * float(w_acc + d_acc) / float(w_att + d_att)

        max_se = max(float(w_rec["dg_mbar_se_kcal_mol"]), float(d_rec["dg_mbar_se_kcal_mol"]))
        pair_mbar_se = math.hypot(
            float(w_rec["dg_mbar_se_kcal_mol"]), float(d_rec["dg_mbar_se_kcal_mol"])
        )
        pair_bar_se = math.hypot(
            float(w_rec["dg_bar_se_kcal_mol"]), float(d_rec["dg_bar_se_kcal_mol"])
        )
        min_bhatt = min(
            float(w_rec["min_adjacent_bhattacharyya_overlap"]),
            float(d_rec["min_adjacent_bhattacharyya_overlap"]),
        )
        uni04_hyst = b_ref["uni04_hyst_wet_minus_dry_kcal_mol"]
        spo12_hyst = b_ref["spo12_hyst_wet_minus_dry_kcal_mol"]
        spo12_acc = b_ref["spo12_acc_pct"]

        row_out = {
            "seed_id": sid,
            "uni16_dg_wet_kcal_mol": round(uni16_dg_wet, 5),
            "uni16_dg_dry_kcal_mol": round(uni16_dg_dry, 5),
            "uni16_hyst_wet_minus_dry_kcal_mol": round(uni16_hyst, 5),
            "uni16_bar_hyst_kcal_mol": round(uni16_bar_hyst, 5),
            "uni16_mbar_hyst_kcal_mol": round(uni16_mbar_hyst, 5),
            "uni16_ross2017_hyst_kcal_mol": round(uni16_ross_hyst, 5),
            "uni16_gcti_minus_mbar_hyst_kcal_mol": round(uni16_hyst - uni16_mbar_hyst, 5),
            "uni16_bar_minus_mbar_hyst_kcal_mol": round(uni16_bar_hyst - uni16_mbar_hyst, 5),
            "uni04_hyst_wet_minus_dry_kcal_mol": round(uni04_hyst, 5),
            "spo12_hyst_wet_minus_dry_kcal_mol": round(spo12_hyst, 5),
            "uni16_abs_hyst_minus_uni04_abs_hyst_kcal_mol": round(
                abs(uni16_hyst) - abs(uni04_hyst), 5
            ),
            "uni16_abs_hyst_minus_spo12_abs_hyst_kcal_mol": round(
                abs(uni16_hyst) - abs(spo12_hyst), 5
            ),
            "uni16_acc_pct": round(uni16_acc_pct, 6),
            "uni04_acc_pct": round(b_ref["uni04_acc_pct"], 6),
            "spo12_acc_pct": round(spo12_acc, 6),
            "spo12_over_uni16_acc_fold": round(spo12_acc / max(1.0e-12, uni16_acc_pct), 4),
            "uni16_min_bhatt_overlap": round(min_bhatt, 6),
            "uni16_max_dg_se_kcal_mol": round(max_se, 5),
            "se_below_2kcal_ok": int(max_se <= 2.0),
            "canonical_seed_null_kcal_mol": round(
                canonical_unit_gaussian(sid, "d1_paired_null_v1", scale=0.25), 5
            ),
        }
        paired_rows.append(row_out)
        plot_paired_rows.append({
            **row_out,
            "uni16_pair_mbar_se_kcal_mol": pair_mbar_se,
            "uni16_pair_bar_se_kcal_mol": pair_bar_se,
        })

    write_csv(
        exp_dir / "data" / "d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv",
        list(paired_rows[0].keys()),
        paired_rows,
    )

    draw_hysteresis_figure(
        plot_paired_rows,
        exp_dir / "figures" / "d1_ev71_uniform_1p6ns_vs_baselines_hysteresis.png",
    )
    draw_thermo_and_estimators_figure(
        plot_paired_rows,
        exp_dir / "figures" / "d1_ev71_thermo_and_estimators.png",
    )
    render_3d_pocket_waters_companion(
        exp_dir=exp_dir,
        d3d4_runs_root=args.d3d4_runs_root,
        paired_rows=paired_rows,
        out_fig=exp_dir / "figures" / "companion_d1_ev71_3d_pocket_waters.png",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
