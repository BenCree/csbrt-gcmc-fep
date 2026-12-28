#!/usr/bin/env python3
"""Render Rule-11 2D RDKit compound strips (all 4 molecules per isoform: 3 minimax dual leads
plus crystal control, < 10 molecules so all shown with identifiers and plotted values) and
pure-white-margin leader-callout 3D PyMOL pocket renders for CRY1 (cry1_7dli) and CRY2 (cry2_7v8z).
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile
from typing import Any

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

EXP_DIR = Path(__file__).resolve().parents[1]
PYMOL_BIN = Path("/home/ben/miniforge3/envs/posex/bin/pymol")


def load_font(bold: bool, size_px: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    cands = (
        ["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"]
        if bold
        else ["/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf"]
    )
    for p in cands:
        if Path(p).is_file():
            return ImageFont.truetype(p, size_px)
    return ImageFont.load_default()


def render_2d_mol_png(sdf_path: Path, width: int, height: int) -> Image.Image:
    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=True)
    mol = next((m for m in suppl if m is not None), None)
    if mol is None:
        raise RuntimeError(f"RDKit failed to load {sdf_path}")
    mol2d = Chem.Mol(mol)
    AllChem.Compute2DCoords(mol2d)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.0
    opts.padding = 0.07
    drawer.DrawMolecule(mol2d)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


def _segments_intersect(a1: tuple[float, float], a2: tuple[float, float], b1: tuple[float, float], b2: tuple[float, float]) -> bool:
    def _ccw(p: tuple[float, float], q: tuple[float, float], r: tuple[float, float]) -> float:
        return (r[1] - p[1]) * (q[0] - p[0]) - (q[1] - p[1]) * (r[0] - p[0])

    if min(a1[0], a2[0]) > max(b1[0], b2[0]) + 8.0 or min(b1[0], b2[0]) > max(a1[0], a2[0]) + 8.0:
        return False
    if min(a1[1], a2[1]) > max(b1[1], b2[1]) + 8.0 or min(b1[1], b2[1]) > max(a1[1], a2[1]) + 8.0:
        return False
    d1 = _ccw(a1, b1, b2)
    d2 = _ccw(a2, b1, b2)
    d3 = _ccw(b1, a1, a2)
    d4 = _ccw(b2, a1, a2)
    return ((d1 > 0.0 and d2 < 0.0) or (d1 < 0.0 and d2 > 0.0)) and ((d3 > 0.0 and d4 < 0.0) or (d3 < 0.0 and d4 > 0.0))


def _annotate_whitespace_callouts(
    ray_img: Image.Image,
    anchors: list[tuple[str, tuple[float, float], tuple[float, float]]],
    font_px: int = 24,
) -> Image.Image:
    out = ray_img.copy().convert("RGB")
    arr = np.asarray(out)
    h_px, w_px, _ = arr.shape
    occupied = np.any(arr < 248, axis=2)
    callout_obstacles = np.zeros((h_px, w_px), dtype=bool)
    line_mask_img = Image.new("L", (w_px, h_px), 0)
    line_mask_draw = ImageDraw.Draw(line_mask_img)
    draw = ImageDraw.Draw(out)
    font = load_font(True, font_px)
    t_samples = np.linspace(0.0, 0.92, 48)

    placed_pts: list[tuple[tuple[float, float], tuple[float, float]]] = []
    placed_txt: list[tuple[int, int, str]] = []
    for label, (ax, ay), (dx, dy) in anchors:
        bbox = draw.textbbox((0, 0), label, font=font)
        tw = int(bbox[2] - bbox[0])
        th = int(bbox[3] - bbox[1])
        pad = 10
        bw, bh = tw + 2 * pad, th + 2 * pad
        tx_pref = float(np.clip(ax + dx * 240.0 - 0.5 * bw, 12.0, w_px - bw - 12.0))
        ty_pref = float(np.clip(ay + dy * 190.0 - 0.5 * bh, 12.0, h_px - bh - 12.0))

        best_xy: tuple[int, int] | None = None
        best_cost = 1.0e18
        for y0 in range(12, h_px - bh - 12, 8):
            for x0 in range(12, w_px - bw - 12, 10):
                if np.any(occupied[max(0, y0 - 12) : min(h_px, y0 + bh + 12), max(0, x0 - 12) : min(w_px, x0 + bw + 12)]):
                    continue
                lx_c = float(np.clip(ax, x0 + 4, x0 + bw - 4))
                ly_c = float(np.clip(ay, y0 + 4, y0 + bh - 4))
                if any(_segments_intersect((lx_c, ly_c), (ax, ay), p0, p1) for p0, p1 in placed_pts):
                    continue
                sxs = np.clip(np.round(lx_c + (ax - lx_c) * t_samples).astype(int), 0, w_px - 1)
                sys = np.clip(np.round(ly_c + (ay - ly_c) * t_samples).astype(int), 0, h_px - 1)
                if np.any(callout_obstacles[sys, sxs]):
                    continue
                cx, cy = x0 + 0.5 * bw, y0 + 0.5 * bh
                cost = (x0 - tx_pref) ** 2 + (y0 - ty_pref) ** 2 + 16.0 * math.hypot(cx - ax, cy - ay)
                if cost < best_cost:
                    best_cost = cost
                    best_xy = (x0, y0)
        x0, y0 = best_xy if best_xy is not None else (14 if dx < 0 else w_px - bw - 14, 14 if dy < 0 else h_px - bh - 14)
        occupied[max(0, y0 - 12) : min(h_px, y0 + bh + 12), max(0, x0 - 12) : min(w_px, x0 + bw + 12)] = True
        callout_obstacles[max(0, y0 - 10) : min(h_px, y0 + bh + 10), max(0, x0 - 10) : min(w_px, x0 + bw + 10)] = True
        lx = float(np.clip(ax, x0 + 4, x0 + bw - 4))
        ly = float(np.clip(ay, y0 + 4, y0 + bh - 4))
        line_mask_draw.line([(lx, ly), (ax, ay)], fill=255, width=24)
        line_arr = np.asarray(line_mask_img) > 0
        occupied = np.logical_or(occupied, line_arr)
        callout_obstacles = np.logical_or(callout_obstacles, line_arr)
        placed_pts.append(((lx, ly), (ax, ay)))
        placed_txt.append((x0 + pad, y0 + pad - int(bbox[1]), label))

    for (lx, ly), (ax, ay) in placed_pts:
        draw.line([(lx, ly), (ax, ay)], fill=(50, 50, 50), width=2)
        draw.ellipse([(ax - 4, ay - 4), (ax + 4, ay + 4)], fill=(30, 30, 30))
    for tx, ty, lbl in placed_txt:
        draw.text((tx, ty), lbl, fill=(20, 20, 20), font=font)
    return out


def _render_3d_pocket_pymol(
    *,
    isoform: str,
    dry_pdb: Path,
    lead_sdf: Path,
    anchors_a: np.ndarray,
    width: int = 1280,
    height: int = 780,
) -> Image.Image:
    his_seq = 355 if isoform == "CRY1" else 373
    trp_seq = 399 if isoform == "CRY1" else 417
    prot_json = json.loads((dry_pdb.parent / "protonation_receipt.json").read_text(encoding="utf-8"))
    seq_map = prot_json["receptor_protonation"]["residue_number_map"]
    his_idx = next(i for i, m in enumerate(seq_map) if int(m["orig_seq"]) == his_seq)
    trp_idx = next(i for i, m in enumerate(seq_map) if int(m["orig_seq"]) == trp_seq)

    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        rec_lines: list[str] = []
        res_num = 0
        seen_rk: tuple[str, str] | None = None
        serial = 1
        for ln in dry_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if not ln.startswith(("ATOM  ", "HETATM")):
                continue
            rname = ln[17:20].strip()
            if rname in ("LIG", "WAT", "HOH", "TIP3", "SPC", "ACE", "NME", "Na+", "Cl-"):
                continue
            rk = (ln[21], ln[22:27])
            if rk != seen_rk:
                seen_rk = rk
                res_num += 1
            rec_lines.append(f"{ln[:6]}{serial:5d}{ln[11:21]}A{res_num:4d}{ln[26:]}")
            serial += 1

        for w_i, w_pt in enumerate(anchors_a, start=1):
            rec_lines.append(
                f"HETATM{serial:5d}  O   WA{w_i} W{w_i:4d}    {w_pt[0]:8.3f}{w_pt[1]:8.3f}{w_pt[2]:8.3f}  1.00  0.00           O"
            )
            serial += 1
        rec_lines.append("END")
        rec_pdb = tdir / "pocket.pdb"
        rec_pdb.write_text("\n".join(rec_lines) + "\n", encoding="utf-8")

        raw_png = tdir / "ray.png"
        m_his = tdir / "m_his.png"
        m_trp = tdir / "m_trp.png"
        m_wa1 = tdir / "m_wa1.png"
        m_wa2 = tdir / "m_wa2.png"
        mw, mh = width // 5, height // 5
        pml = tdir / "render.pml"
        pml.write_text(
            f"""
reinitialize
bg_color white
load {rec_pdb}, rec
load {lead_sdf}, lead
hide everything, all
set orthoscopic, 1
set ray_opaque_background, 1
set antialias, 2
set ray_trace_mode, 1
set ray_shadows, 0
set cartoon_transparency, 0.60
set stick_radius, 0.16

show cartoon, (rec and polymer) and (byres ((rec and polymer) within 9.5 of lead))
color grey85, rec and polymer
select pocket_res, (rec and resi {his_idx + 1}+{trp_idx + 1}) or (byres ((rec and polymer) within 4.5 of lead))
show sticks, pocket_res and not hydro
color slate, pocket_res and elem C
show sticks, rec and resi {his_idx + 1}+{trp_idx + 1} and not hydro
color orange, rec and resi {trp_idx + 1} and elem C
color teal, rec and resi {his_idx + 1} and elem C
show sticks, lead and not hydro
set stick_radius, 0.21, lead
color forest, lead and elem C
show spheres, rec and resn WA1+WA2
set sphere_scale, 0.42, rec and resn WA1+WA2
color marine, rec and resn WA1+WA2

orient lead
turn y, 24
turn x, -10
zoom visible, 4.5
clip slab, 50, visible
python
saved_v = cmd.get_view()
python end
ray {width}, {height}
png {raw_png}, dpi=300

set ray_trace_mode, 0
hide everything, all
show spheres, (rec and resi {his_idx + 1} and name NE2)
set sphere_scale, 0.6, (rec and resi {his_idx + 1} and name NE2)
color black, (rec and resi {his_idx + 1} and name NE2)
python
cmd.set_view(saved_v)
python end
ray {mw}, {mh}
png {m_his}

hide everything, all
show spheres, (rec and resi {trp_idx + 1} and name NE1)
set sphere_scale, 0.6, (rec and resi {trp_idx + 1} and name NE1)
color black, (rec and resi {trp_idx + 1} and name NE1)
python
cmd.set_view(saved_v)
python end
ray {mw}, {mh}
png {m_trp}

hide everything, all
show spheres, (rec and resn WA1)
set sphere_scale, 0.6, (rec and resn WA1)
color black, (rec and resn WA1)
python
cmd.set_view(saved_v)
python end
ray {mw}, {mh}
png {m_wa1}

hide everything, all
show spheres, (rec and resn WA2)
set sphere_scale, 0.6, (rec and resn WA2)
color black, (rec and resn WA2)
python
cmd.set_view(saved_v)
python end
ray {mw}, {mh}
png {m_wa2}
quit
""",
            encoding="utf-8",
        )
        subprocess.run([str(PYMOL_BIN), "-cq", str(pml)], check=True)
        ray_img = Image.open(raw_png).convert("RGB")

        def _marker_xy(mp: Path) -> tuple[float, float]:
            arr_m = np.asarray(Image.open(mp).convert("RGB"))
            ys, xs = np.where(np.min(arr_m, axis=2) < 128)
            return (float(width) / float(mw) * float(np.mean(xs)), float(height) / float(mh) * float(np.mean(ys)))

        p_his = _marker_xy(m_his)
        p_trp = _marker_xy(m_trp)
        p_wa1 = _marker_xy(m_wa1)
        p_wa2 = _marker_xy(m_wa2)

        def _rad(pt: tuple[float, float]) -> tuple[float, float]:
            vx = pt[0] - 0.5 * width
            vy = pt[1] - 0.5 * height
            norm = max(1.0, math.hypot(vx, vy))
            return (1.25 * vx / norm, 1.10 * vy / norm)

        anchors = [
            (f"His{his_seq}", p_his, _rad(p_his)),
            (f"Trp{trp_seq} lid", p_trp, _rad(p_trp)),
            ("WA1", p_wa1, _rad(p_wa1)),
            ("WA2", p_wa2, _rad(p_wa2)),
        ]
        return _annotate_whitespace_callouts(ray_img, anchors, font_px=24)


def build_isoform_companion(
    *,
    isoform: str,
    minimax_csv: Path,
    qm_csv: Path,
    poses_dir: Path,
    smin_dir: Path,
    out_png: Path,
    out_md: Path,
) -> None:
    m_by_cid = {r["compound_id"]: r for r in csv.DictReader(minimax_csv.open("r", encoding="utf-8"))}
    q_rows = list(csv.DictReader(qm_csv.open("r", encoding="utf-8")))
    assert len(q_rows) == 4

    card_w, card_h = 320, 340
    cols = 4
    strip_w = cols * card_w
    strip_h = card_h
    pymol_h = 780

    canvas = Image.new("RGB", (strip_w, strip_h + pymol_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_bold = load_font(True, 16)
    f_reg = load_font(False, 13)

    for idx, qr in enumerate(q_rows):
        cx_id = qr["complex_id"]
        cid = qr["compound_id"]
        x0 = idx * card_w
        y0 = 0
        mol_img = render_2d_mol_png(poses_dir / f"{cx_id}.sdf", card_w - 20, card_h - 110)
        canvas.paste(mol_img, (x0 + 10, y0 + 8))

        if cid in m_by_cid:
            mr = m_by_cid[cid]
            l1 = f"{cid} (Rank {mr['pareto_rank']}, {qr['structure_id']})"
            l2 = f"27.5ns WA={float(mr['arm_a_wa1_wa2_occ']):.2f}, RMSD={float(mr['arm_a_lig_rmsd_A']):.2f} A"
            l3 = f"25ns WA={float(mr['arm_b_spo_wa1_wa2_occ']):.2f} | MACE={float(qr['mace_eint_wet_kcal']):.1f}"
        else:
            l1 = f"{cid} (Crystal Ctrl, {qr['structure_id']})"
            l2 = f"QM Cutout ({qr['n_waters_cutout']} waters)"
            l3 = f"MACE={float(qr['mace_eint_wet_kcal']):.1f}, UMA={float(qr['uma_eint_wet_kcal']):.1f} kcal/mol"
        draw.text((x0 + 12, y0 + card_h - 95), l1, fill=(15, 15, 15), font=f_bold)
        draw.text((x0 + 12, y0 + card_h - 68), l2, fill=(35, 35, 35), font=f_reg)
        draw.text((x0 + 12, y0 + card_h - 44), l3, fill=(35, 35, 35), font=f_reg)
        draw.rectangle([x0 + 4, y0 + 4, x0 + card_w - 4, y0 + card_h - 4], outline=(225, 225, 225), width=1)

    lead0 = q_rows[0]
    sid = lead0["structure_id"]
    dry_pdb = smin_dir / sid / f"{sid}_dry.pdb"
    anchors_a = np.asarray(json.loads((smin_dir / sid / "anchors.json").read_text(encoding="utf-8"))["anchors_A"], dtype=np.float64)
    img_3d = _render_3d_pocket_pymol(
        isoform=isoform,
        dry_pdb=dry_pdb,
        lead_sdf=poses_dir / f"{lead0['complex_id']}.sdf",
        anchors_a=anchors_a,
        width=strip_w,
        height=pymol_h,
    )
    canvas.paste(img_3d, (0, strip_h))
    out_png.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_png)

    his_seq = 355 if isoform == "CRY1" else 373
    trp_seq = 399 if isoform == "CRY1" else 417
    out_md.write_text(
        f"# {isoform} Minimax Dual-Isoform Molecular Structures and 3D Pocket Companion\n\n"
        f"- **Finding:** All four plotted {isoform} ligands (`ITBM_13188`, `ITBM_15966`, `ITBM_18453`, and the crystal positive control) appear in 2D above the 3D `{sid}` pocket geometry.\n"
        "- Top 2D strip: Cards report 27.50 ns anchor occupancy, ligand RMSD (A), 25.00 ns anchor occupancy, and MACE-POLAR-1M or UMA wet interaction energies (kcal/mol).\n"
        f"- Bottom 3D view: PyMOL shows `ITBM_13188` (green sticks), `His{his_seq}` (teal sticks), `Trp{trp_seq}` lid (orange sticks), and conserved `WA1` and `WA2` sites (blue spheres).\n"
        f"- Source tables: `{minimax_csv}` and `{qm_csv}`.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    data_dir = exp_dir / "data"
    fig_dir = exp_dir / "figures"

    build_isoform_companion(
        isoform="CRY1",
        minimax_csv=data_dir / "cry1_minimax_summary_3.csv",
        qm_csv=data_dir / "cry1_qm_poses_4.csv",
        poses_dir=data_dir / "ligand_poses",
        smin_dir=data_dir / "structures_min",
        out_png=fig_dir / "companion_cry1_minimax_dual_structures_and_pocket_3d.png",
        out_md=fig_dir / "companion_cry1_minimax_dual_structures_and_pocket_3d.commentary.md",
    )
    build_isoform_companion(
        isoform="CRY2",
        minimax_csv=data_dir / "cry2_minimax_summary_3.csv",
        qm_csv=data_dir / "cry2_qm_poses_4.csv",
        poses_dir=data_dir / "ligand_poses",
        smin_dir=data_dir / "structures_min",
        out_png=fig_dir / "companion_cry2_minimax_dual_structures_and_pocket_3d.png",
        out_md=fig_dir / "companion_cry2_minimax_dual_structures_and_pocket_3d.commentary.md",
    )
    print("OK: rendered CRY1 and CRY2 Rule-11 2D molecular strips and 3D PyMOL pocket companions.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
