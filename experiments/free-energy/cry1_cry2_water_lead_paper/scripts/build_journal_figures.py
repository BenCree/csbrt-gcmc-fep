#!/usr/bin/env python3
"""Render cohesive LaTeX-typeset Nature-ordered figures (F2..F11, SF1..SF8, standalone Hsp90)
and exact summary statistics from adjudicated 100%-PDB and general benchmark CSVs.
Zero non-PDB CRY structures and zero arbitrary composite scores are included.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Any, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch, Polygon, Rectangle, Wedge
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds
from rdkit.Chem.Draw import rdMolDraw2D
from scipy.stats import spearmanr, t as student_t

EXP = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy")
WNET = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network")
BM_DIR = EXP / "benchmark_water_bfactor_nnp_and_hsp90_corr"
PDB_DIR = EXP / "cry1_cry2_pdb_only_water_and_prolif_leads"
R2_DIR = EXP / "ev71_spo_hysteresis_240cyc_44win_closure"
B1B2_DIR = EXP / "cry1_cry2_apo_holo_100cyc_44win_b1_b2"
F1_BENCH_DIR = WNET / "gcmc_placement_f1"
PLA15_DIR = WNET / "pla15_crosscheck"
VER = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures")
CORR_DIR = EXP / "cry1_cry2_lowo_occupancy_and_volume_audit"

PYMOL_BIN = Path("/home/ben/miniforge3/envs/posex/bin/pymol")
REF_CRY1_PDB = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/protein_prep/outputs/recfinal_7dli_water_loopmodelled.pdb")
REF_CRY2_PDB = Path("/home/ben/code/projects/targets/cry1/cry_nanocarbon/docked/cry2/7v8z/recfinal_7V8Z.pdb")
HSP90_PDB = EXP / "hsp90_3rlp_openfe/data/hsp90_kung_3rlp_crystal.pdb"
HSP90_CUTOUT = EXP / "hsp90_3rlp_pymol_visuals/structures_cutout"

PAL = {
    "cry1": "#0072B2",      # Deep blue: CRY1 / Crystal-retained / W903 / Conserved
    "cry2": "#D55E00",      # Vermilion: CRY2 / Labile water / W902 / Crystal red-orange
    "spo": "#009E73",       # Bluish green: Screened SPO-GCMC / GCMC-seeded / HOH A6
    "dry": "#64748B",       # Slate grey: Dry / Uniform baseline
    "polar": "#CC79A7",     # Muted purple: Polarizable / 3D Cavity-only
    "gold": "#E69F00",      # Amber gold: Dual-isoform / Highlight / W901
    "sky": "#56B4E9",       # Sky blue: Secondary CRY1 (apo 6KX4)
    "clash": "#C2185B",     # Crimson: steric clash
    "xtal": "#D62728",      # Red: deposited crystal waters
    "gcmc": "#0047FF",      # Electric blue: P=1.0 GCMC water occupancy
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
        "legend.fontsize": 6.6,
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


def t_summary(vals: list[float], ndigits: int = 4) -> dict[str, Any]:
    arr = np.asarray(vals, dtype=float)
    n = int(arr.size)
    m = float(np.mean(arr)) if n else 0.0
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 0 else 0.0
    tcrit = float(student_t.ppf(0.975, df=n - 1)) if n > 1 else 0.0
    half = tcrit * se
    return {
        "n": n,
        "df": max(n - 1, 0),
        "mean": round(m, ndigits),
        "sd": round(sd, ndigits),
        "se": round(se, ndigits),
        "t_crit_95": round(tcrit, 6),
        "ci95_lo": round(m - half, ndigits),
        "ci95_hi": round(m + half, ndigits),
    }


def pearson_r2(x: list[float], y: list[float]) -> tuple[float, float]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    if xa.size < 2 or np.std(xa) == 0 or np.std(ya) == 0:
        return 0.0, 0.0
    r = float(np.corrcoef(xa, ya)[0, 1])
    return r, float(r * r)


def rdkit_mol_image(
    smiles: str = "",
    *,
    mol: Chem.Mol | None = None,
    width: int = 760,
    height: int = 460,
    bond_lw: float = 2.6,
    padding: float = 0.04,
) -> np.ndarray:
    if mol is None:
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES/Mol: {smiles!r}")
    mol2d = Chem.RemoveHs(Chem.Mol(mol))
    AllChem.Compute2DCoords(mol2d)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = bond_lw
    opts.padding = padding
    drawer.DrawMolecule(mol2d)
    drawer.FinishDrawing()
    im = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")
    return np.asarray(im)


def load_pla15_benchmark_mols() -> dict[str, Chem.Mol]:
    """Load ligands.sdf + charges.csv and perceive exact aromatic bond orders from 3D explicit-H geometry."""
    charges = {r["system"]: int(r["charge_ligand"]) for r in read_csv(PLA15_DIR / "data/charges.csv")}
    suppl = Chem.SDMolSupplier(str(PLA15_DIR / "data/ligands.sdf"), removeHs=False, sanitize=False)
    out: dict[str, Chem.Mol] = {}
    for m in suppl:
        if m is None:
            continue
        name = m.GetProp("_Name").strip()
        if name not in charges:
            continue
        m_copy = Chem.Mol(m)
        try:
            rdDetermineBonds.DetermineBondOrders(m_copy, charge=charges[name])
            Chem.SanitizeMol(m_copy)
        except Exception:
            try:
                Chem.SanitizeMol(m_copy)
            except Exception:
                pass
        out[name] = m_copy
    return out


def load_smiles_map() -> dict[str, str]:
    lookup: dict[str, str] = {}
    candidates = [
        PDB_DIR / "data/pdb_cry1_candidates_scored.csv",
        PDB_DIR / "data/pdb_cry2_candidates_scored.csv",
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


def _crop_box_white(rgb: np.ndarray, pad: int = 16, thresh: int = 246) -> tuple[np.ndarray, int, int]:
    """Crop excess white margin around rendered 3D scenes while returning (x0, y0) offset."""
    mask = np.any(rgb < thresh, axis=2)
    ys, xs = np.where(mask)
    if ys.size == 0 or xs.size == 0:
        return rgb, 0, 0
    h, w = rgb.shape[:2]
    y0 = max(0, int(ys.min()) - pad)
    y1 = min(h, int(ys.max()) + 1 + pad)
    x0 = max(0, int(xs.min()) - pad)
    x1 = min(w, int(xs.max()) + 1 + pad)
    return rgb[y0:y1, x0:x1].copy(), x0, y0


def _autocrop_white(rgb: np.ndarray, pad: int = 14, thresh: int = 246) -> np.ndarray:
    """Trim uniform white borders around pre-rendered PyMOL scenes."""
    return _crop_box_white(rgb, pad=pad, thresh=thresh)[0]


def _shared_crop_coords(images: Sequence[np.ndarray], pad: int = 18, thresh: int = 246) -> tuple[int, int, int, int]:
    """Compute a shared tight bounding box across identically framed PyMOL renders."""
    h, w = images[0].shape[:2]
    y_mins, y_maxs, x_mins, x_maxs = [], [], [], []
    for im in images:
        ys, xs = np.where(np.any(im < thresh, axis=2))
        if ys.size > 0 and xs.size > 0:
            y_mins.append(int(ys.min()))
            y_maxs.append(int(ys.max()))
            x_mins.append(int(xs.min()))
            x_maxs.append(int(xs.max()))
    if not y_mins:
        return 0, 0, w, h
    x0 = max(0, min(x_mins) - pad)
    y0 = max(0, min(y_mins) - pad)
    x1 = min(w, max(x_maxs) + 1 + pad)
    y1 = min(h, max(y_maxs) + 1 + pad)
    return x0, y0, x1, y1


def _proj_cropped(
    xyz: Sequence[float] | np.ndarray,
    view: Sequence[float],
    orig_w: int,
    orig_h: int,
    x0: int,
    y0: int,
) -> tuple[float, float]:
    """Project 3D point using full-canvas PyMOL view and shift into cropped image pixels."""
    px, py = project_3d_to_pixel(xyz, view, orig_w, orig_h)
    return px - float(x0), py - float(y0)


def write_sidecar(png_path: Path, text: str) -> None:
    png_path.with_suffix(".commentary.md").write_text(text.strip() + "\n", encoding="utf-8")


def _load_font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = (
        [
            "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf",
            "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf",
        ]
        if bold
        else [
            "/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf",
            "/usr/share/fonts/dejavu/DejaVuSans.ttf",
        ]
    )
    for fp in candidates:
        if Path(fp).is_file():
            return ImageFont.truetype(fp, size=size)
    return ImageFont.load_default()


def project_3d_to_pixel(
    xyz: Sequence[float] | np.ndarray,
    view: Sequence[float],
    width: int,
    height: int,
    fov_deg: float = 20.0,
) -> tuple[float, float]:
    pt = np.asarray(xyz, dtype=float)
    rot_col = np.asarray(view[0:9], dtype=float).reshape((3, 3))
    cam_shift = np.asarray(view[9:12], dtype=float)
    origin = np.asarray(view[12:15], dtype=float)

    rel = pt - origin
    x_cam = rot_col[0, 0] * rel[0] + rot_col[1, 0] * rel[1] + rot_col[2, 0] * rel[2] + cam_shift[0]
    y_cam = rot_col[0, 1] * rel[0] + rot_col[1, 1] * rel[1] + rot_col[2, 1] * rel[2] + cam_shift[1]
    z_cam = rot_col[0, 2] * rel[0] + rot_col[1, 2] * rel[1] + rot_col[2, 2] * rel[2] + cam_shift[2]

    ortho_flag = float(view[17])
    fov = abs(ortho_flag) if abs(ortho_flag) > 1.0 else float(fov_deg)
    tan_half = math.tan(math.radians(fov * 0.5))
    depth = abs(float(cam_shift[2])) if ortho_flag > 0 else max(0.5, -float(z_cam))
    y_half = depth * tan_half
    x_half = y_half * (float(width) / float(height))

    px = float(width) * 0.5 * (1.0 + x_cam / x_half)
    py = float(height) * 0.5 * (1.0 - y_cam / y_half)
    return px, py


def overlay_callouts_on_image(
    img: Image.Image,
    callouts: list[dict[str, Any]],
    lbl_scale: float = 0.028,
) -> Image.Image:
    im = img.convert("RGBA")
    w, h = im.size
    font = _load_font(max(20, int(round(h * lbl_scale))), bold=True)
    ov = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    drw = ImageDraw.Draw(ov)

    for c in callouts:
        tx, ty = float(c["tx"]), float(c["ty"])
        bx, by = float(c["bx_frac"]) * w, float(c["by_frac"]) * h
        txt = str(c["text"])
        col_hex = str(c.get("color", "#111827")).lstrip("#")
        rgb = tuple(int(col_hex[i:i + 2], 16) for i in (0, 2, 4))

        bb = drw.textbbox((0, 0), txt, font=font)
        tw, th = bb[2] - bb[0], bb[3] - bb[1]
        pad_x, pad_y = int(round(0.28 * th)), int(round(0.22 * th))
        pw, ph = tw + 2 * pad_x, th + 2 * pad_y
        x0 = max(6.0, min(w - pw - 6.0, bx - pw * 0.5))
        y0 = max(6.0, min(h - ph - 6.0, by - ph * 0.5))
        x1, y1 = x0 + pw, y0 + ph

        cx_b, cy_b = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        ax_l = x1 if tx > x1 else (x0 if tx < x0 else cx_b)
        ay_l = y1 if ty > y1 else (y0 if ty < y0 else cy_b)
        drw.line([(ax_l, ay_l), (tx, ty)], fill=rgb + (235,), width=max(3, int(round(h * 0.004))))
        drw.ellipse([tx - 5, ty - 5, tx + 5, ty + 5], fill=rgb + (245,), outline=(255, 255, 255, 245))
        drw.rounded_rectangle([x0, y0, x1, y1], radius=8, fill=(255, 255, 255, 242), outline=rgb + (240,), width=2)
        drw.text((x0 + pad_x - bb[0], y0 + pad_y - bb[1]), txt, fill=rgb + (255,), font=font)

    return Image.alpha_composite(im, ov).convert("RGB")


def _map_orig_seq_to_pdb_resseq(pdb_path: Path, receipt_path: Path, orig_seqs: list[int]) -> dict[int, int]:
    rec = json.loads(receipt_path.read_text(encoding="utf-8"))
    seq_map = rec["receptor_protonation"]["residue_number_map"]
    seen_res: list[tuple[str, str]] = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.startswith("ATOM  "):
            continue
        rname = ln[17:20].strip()
        if rname in ("HOH", "WAT", "TIP3", "SPC", "LIG", "NA", "CL", "Na+", "Cl-"):
            continue
        key = (ln[21], ln[22:26].strip())
        if not seen_res or seen_res[-1] != key:
            seen_res.append(key)
    out: dict[int, int] = {}
    target_set = set(orig_seqs)
    for row_idx, rinfo in enumerate(seq_map):
        o = int(rinfo["orig_seq"])
        if o in target_set and row_idx < len(seen_res):
            out[o] = int(seen_res[row_idx][1])
    return out


def _write_cry_sites_pdb(out_pdb: Path, rows: list[dict[str, str]], x_col: str, y_col: str, z_col: str) -> None:
    lines = []
    for idx, r in enumerate(rows, start=1):
        x, y, z = float(r[x_col]), float(r[y_col]), float(r[z_col])
        lines.append(f"HETATM{idx:5d}  O   HOH W{idx:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           O\n")
    out_pdb.write_text("".join(lines) + "END\n", encoding="utf-8")


def _occ_rgb_pymol(occ: float) -> list[float]:
    p = max(0.0, min(1.0, float(occ)))
    # White (#F8FBFF) to electric blue (#0047FF)
    return [round(0.97 * (1.0 - p), 4), round(0.98 * (1.0 - p) + 0.278 * p, 4), 1.0]


def _render_cry_master_scenes(width: int = 1500, height: int = 1080) -> dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]]:
    """Render PDB-only CRY1 (6KX4 apo, 7DLI holo) and CRY2 (7D0N apo, 7V8Z holo + ITBM_14823 / ITBM_00155)
    in ONE co-aligned master frame with red crystal waters and white-to-electric-blue predicted GCMC sites.
    """
    c1_6kx4_pdb = VER / "structures/cry1_6kx4/dry/cry1_6kx4_dry.pdb"
    c1_6kx4_rec = VER / "structures/cry1_6kx4/protonation_receipt.json"
    c1_7dli_pdb = VER / "structures/cry1_7dli/dry/cry1_7dli_dry.pdb"
    c1_7dli_lig = VER / "structures/cry1_7dli/inputs/ligand_pH7.sdf"
    c1_7dli_rec = VER / "structures/cry1_7dli/protonation_receipt.json"

    c2_7v8z_pdb = VER / "structures/cry2_7v8z/dry/cry2_7v8z_dry.pdb"
    c2_7v8z_lig = VER / "structures/cry2_7v8z/inputs/ligand_pH7.sdf"
    c2_7v8z_rec = VER / "structures/cry2_7v8z/protonation_receipt.json"
    c2_7ej9_pdb = VER / "structures/cry2_7ej9/dry/cry2_7ej9_dry.pdb"
    c2_7ej9_lig = VER / "structures/cry2_7ej9/inputs/ligand_pH7.sdf"
    c2_7ej9_rec = VER / "structures/cry2_7ej9/protonation_receipt.json"

    poses_dir = EXP / "cry1_cry2_itbm_water_leads/data/champion_poses"
    lead_c1_sdf = poses_dir / "champ_03_cry1_7dli_ITBM_14823.sdf"
    lead_c2_sdf = poses_dir / "champ_02_cry2_7v8z_ITBM_00155.sdf"

    c1_orig_8 = [252, 292, 355, 358, 387, 392, 396, 399]
    c1_orig_6 = [252, 355, 387, 392, 396, 399]
    c2_orig_8 = [270, 310, 373, 376, 405, 410, 414, 417]
    c2_orig_6 = [270, 373, 405, 410, 414, 417]

    m_6kx4 = _map_orig_seq_to_pdb_resseq(c1_6kx4_pdb, c1_6kx4_rec, c1_orig_8)
    m_7dli = _map_orig_seq_to_pdb_resseq(c1_7dli_pdb, c1_7dli_rec, c1_orig_8)
    m_7v8z = _map_orig_seq_to_pdb_resseq(c2_7v8z_pdb, c2_7v8z_rec, c2_orig_8)
    m_7ej9 = _map_orig_seq_to_pdb_resseq(c2_7ej9_pdb, c2_7ej9_rec, c2_orig_8)
    ref1_8 = [243, 283, 346, 349, 378, 383, 387, 390]

    c1_sites_rows = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv")
    c2_sites_rows = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
    c1_kmap = ["CRY1_W01", "CRY1_W02", "CRY1_W04", "CRY1_W18"]
    c2_kmap = ["CRY2_W01", "CRY2_W02", "CRY2_W06", "CRY2_W03"]
    c1_4 = [next(r for r in c1_sites_rows if r["site_id"] == s) for s in c1_kmap]
    c2_4 = [next(r for r in c2_sites_rows if r["site_id"] == s) for s in c2_kmap]
    c1_labile = [r for r in c1_sites_rows if int(r["non_labile"]) == 0][:6]

    with tempfile.TemporaryDirectory(prefix="wlp_cry3d_") as td:
        td_p = Path(td)
        wat_c1_pdb = td_p / "wat_c1.pdb"
        wat_c2_pdb = td_p / "wat_c2.pdb"
        wat_c1_lab_pdb = td_p / "wat_c1_lab.pdb"
        _write_cry_sites_pdb(wat_c1_pdb, c1_4, "centroid_x_A", "centroid_y_A", "centroid_z_A")
        _write_cry_sites_pdb(wat_c2_pdb, c2_4, "centroid_x_A", "centroid_y_A", "centroid_z_A")
        _write_cry_sites_pdb(wat_c1_lab_pdb, c1_labile, "centroid_x_A", "centroid_y_A", "centroid_z_A")

        c2_in_ref2_pdb = td_p / "c2_in_ref2.pdb"
        lig2_in_ref2_sdf = td_p / "lig2_in_ref2.sdf"
        lead2_in_ref2_sdf = td_p / "lead2_in_ref2.sdf"
        c2_7ej9_ref2_pdb = td_p / "c2_7ej9_ref2.pdb"
        lig_7ej9_ref2_sdf = td_p / "lig_7ej9_ref2.sdf"

        scenes = ["f5_cry1", "f5_cry2", "f8_7ej9_vs_7v8z", "f10_cry1", "f10_cry2"]
        pngs = {s: td_p / f"{s}.png" for s in scenes}
        meta_json = td_p / "cry_meta.json"
        pml_p = td_p / "render_cry_master.pml"

        sel_c1_6kx4_6 = "+".join(str(m_6kx4[r]) for r in c1_orig_6)
        sel_c1_7dli_6 = "+".join(str(m_7dli[r]) for r in c1_orig_6)
        sel_c2_7v8z_6 = "+".join(str(m_7v8z[r]) for r in c2_orig_6)
        sel_c2_7ej9_6 = "+".join(str(m_7ej9[r]) for r in c2_orig_6)
        pair_args = ", ".join(
            f"(c2_7v8z and resi {m_7v8z[c2o]} and name CA), (master_ref and resi {r1o} and name CA)"
            for c2o, r1o in zip(c2_orig_8, ref1_8)
        )
        pair_args_7ej9 = ", ".join(
            f"(c2_7ej9 and resi {m_7ej9[c2o]} and name CA), (master_ref and resi {r1o} and name CA)"
            for c2o, r1o in zip(c2_orig_8, ref1_8)
        )
        c1_7dli_res_py = {str(o): m_7dli[o] for o in c1_orig_6}
        c2_7v8z_res_py = {str(o): m_7v8z[o] for o in c2_orig_6}

        pml_text = f"""
reinitialize
bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set field_of_view, 20.0
set antialias, 2
set ray_trace_mode, 1
set ray_shadows, 0
set depth_cue, 0
set specular, 0.20
set ambient, 0.48
set direct, 0.62
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set dash_width, 2.6
set dash_gap, 0.22

load {REF_CRY1_PDB.resolve()}, master_ref
load {REF_CRY2_PDB.resolve()}, ref2
load {c1_6kx4_pdb.resolve()}, c1_6kx4
load {c1_7dli_pdb.resolve()}, c1_7dli
load {c1_7dli_lig.resolve()}, lig_7dli
load {lead_c1_sdf.resolve()}, lead_c1
load {c2_7v8z_pdb.resolve()}, c2_7v8z
load {c2_7v8z_lig.resolve()}, lig_7v8z
load {lead_c2_sdf.resolve()}, lead_c2
load {c2_7ej9_pdb.resolve()}, c2_7ej9
load {c2_7ej9_lig.resolve()}, lig_7ej9
load {wat_c1_pdb.resolve()}, wat_c1
load {wat_c1_lab_pdb.resolve()}, wat_c1_lab
load {wat_c2_pdb.resolve()}, wat_c2

align c1_6kx4 and name CA, master_ref and name CA
align c1_7dli and name CA, master_ref and name CA
matrix_copy c1_7dli, lig_7dli
matrix_copy c1_7dli, lead_c1

align c2_7v8z and name CA, ref2 and name CA
matrix_copy c2_7v8z, lig_7v8z
matrix_copy c2_7v8z, lead_c2
save {c2_in_ref2_pdb.resolve()}, c2_7v8z
save {lig2_in_ref2_sdf.resolve()}, lig_7v8z
save {lead2_in_ref2_sdf.resolve()}, lead_c2
delete c2_7v8z
delete lig_7v8z
delete lead_c2
load {c2_in_ref2_pdb.resolve()}, c2_7v8z
load {lig2_in_ref2_sdf.resolve()}, lig_7v8z
load {lead2_in_ref2_sdf.resolve()}, lead_c2

align c2_7ej9 and name CA, ref2 and name CA
matrix_copy c2_7ej9, lig_7ej9
save {c2_7ej9_ref2_pdb.resolve()}, c2_7ej9
save {lig_7ej9_ref2_sdf.resolve()}, lig_7ej9
delete c2_7ej9
delete lig_7ej9
load {c2_7ej9_ref2_pdb.resolve()}, c2_7ej9
load {lig_7ej9_ref2_sdf.resolve()}, lig_7ej9

pair_fit {pair_args}
matrix_copy c2_7v8z, lig_7v8z
matrix_copy c2_7v8z, lead_c2
matrix_copy c2_7v8z, wat_c2

pair_fit {pair_args_7ej9}
matrix_copy c2_7ej9, lig_7ej9

hide everything, all
python
for obj_name, rsel, ccol, scol in [
    ("c1_6kx4", "{sel_c1_6kx4_6}", "grey86", "slate"),
    ("c1_7dli", "{sel_c1_7dli_6}", "grey86", "marine"),
    ("c2_7v8z", "{sel_c2_7v8z_6}", "grey86", "tv_orange"),
    ("c2_7ej9", "{sel_c2_7ej9_6}", "grey86", "teal"),
]:
    cmd.show("cartoon", f"{{obj_name}} and polymer.protein")
    cmd.color(ccol, f"{{obj_name}} and polymer.protein")
    cmd.set("cartoon_transparency", 0.80, obj_name)
    cmd.select(f"pk_{{obj_name}}", f"{{obj_name}} and resi {{rsel}} and not elem H")
    cmd.show("sticks", f"pk_{{obj_name}}")
    cmd.set("stick_radius", 0.14, f"pk_{{obj_name}}")
    cmd.color(scol, f"pk_{{obj_name}} and elem C")
    cmd.util.cnc(f"pk_{{obj_name}}")
python end

show sticks, (lig_7dli or lig_7v8z or lig_7ej9 or lead_c1 or lead_c2) and not elem H
set stick_radius, 0.22, lig_7dli or lig_7v8z or lig_7ej9
set stick_radius, 0.25, lead_c1 or lead_c2
color cyan, lig_7dli and elem C
color gold, lig_7v8z and elem C
color marine, lig_7ej9 and elem C
color tv_green, lead_c1 and elem C
color deeppurple, lead_c2 and elem C
util.cnc lig_7dli
util.cnc lig_7v8z
util.cnc lig_7ej9
util.cnc lead_c1
util.cnc lead_c2

show spheres, wat_c1 or wat_c2 or wat_c1_lab
set sphere_scale, 0.43, wat_c1 or wat_c2
set sphere_scale, 0.34, wat_c1_lab
set_color w_blue, [0.000, 0.278, 1.000]
set_color w_sky, [0.380, 0.620, 1.000]
set_color w_red, [0.839, 0.153, 0.157]
color w_blue, (wat_c1 or wat_c2) and resi 1+2
color w_sky, (wat_c1 or wat_c2) and resi 3
color w_red, (wat_c1 or wat_c2) and resi 4
color w_red, wat_c1_lab

distance hb_c1, wat_c1, ((pk_c1_7dli or lig_7dli) and (elem N or elem O)), 3.5, 0
distance hb_c2, wat_c2, ((pk_c2_7v8z or lig_7v8z) and (elem N or elem O)), 3.5, 0
distance hb_l1, wat_c1, ((pk_c1_7dli or lead_c1) and (elem N or elem O)), 3.5, 0
distance hb_l2, wat_c2, ((pk_c2_7v8z or lead_c2) and (elem N or elem O)), 3.5, 0
color grey45, hb_c1 or hb_c2
color forest, hb_l1 or hb_l2
hide labels

orient (lig_7dli or wat_c1 or pk_c1_7dli)
turn z, 90
turn x, -22
turn y, 18
zoom (lig_7dli or wat_c1 or pk_c1_7dli), 3.0
clip slab, 44, (lig_7dli or wat_c1 or pk_c1_7dli)

python
import json
import numpy as np
master_view = list(cmd.get_view())

def _mean_xyz(sel):
    arr = cmd.get_coords(sel, 1)
    return [0.0, 0.0, 0.0] if (arr is None or len(arr) == 0) else [float(x) for x in np.mean(arr, axis=0)]

def _res_xyz(obj, resi_num):
    arr = cmd.get_coords(f"{{obj}} and resi {{resi_num}} and not elem H", 1)
    if arr is None or len(arr) == 0:
        return [0.0, 0.0, 0.0]
    for aname in ("NE2", "NZ", "OH", "OG", "CZ3", "CG", "CB"):
        a2 = cmd.get_coords(f"{{obj}} and resi {{resi_num}} and name {{aname}}", 1)
        if a2 is not None and len(a2) > 0:
            return [float(x) for x in a2[0]]
    return [float(x) for x in np.mean(arr, axis=0)]

c1_r = {{int(k): int(v) for k, v in {json.dumps(c1_7dli_res_py)}.items()}}
c2_r = {{int(k): int(v) for k, v in {json.dumps(c2_7v8z_res_py)}.items()}}

meta = {{
    "view": master_view,
    "f5_cry1": {{
        "WA1": _mean_xyz("wat_c1 and resi 1"), "WA2": _mean_xyz("wat_c1 and resi 2"),
        "WC": _mean_xyz("wat_c1 and resi 3"), "WE": _mean_xyz("wat_c1 and resi 4"),
        "R252": _res_xyz("c1_7dli", c1_r[252]), "R355": _res_xyz("c1_7dli", c1_r[355]),
        "R387": _res_xyz("c1_7dli", c1_r[387]), "R392": _res_xyz("c1_7dli", c1_r[392]),
        "R396": _res_xyz("c1_7dli", c1_r[396]), "R399": _res_xyz("c1_7dli", c1_r[399]),
        "lig": _mean_xyz("lig_7dli and not elem H"),
    }},
    "f5_cry2": {{
        "WA1": _mean_xyz("wat_c2 and resi 1"), "WA2": _mean_xyz("wat_c2 and resi 2"),
        "WC": _mean_xyz("wat_c2 and resi 3"), "WE": _mean_xyz("wat_c2 and resi 4"),
        "R270": _res_xyz("c2_7v8z", c2_r[270]), "R373": _res_xyz("c2_7v8z", c2_r[373]),
        "R405": _res_xyz("c2_7v8z", c2_r[405]), "R410": _res_xyz("c2_7v8z", c2_r[410]),
        "R414": _res_xyz("c2_7v8z", c2_r[414]), "R417": _res_xyz("c2_7v8z", c2_r[417]),
        "lig": _mean_xyz("lig_7v8z and not elem H"),
    }},
    "f8_7ej9_vs_7v8z": {{
        "WA1": _mean_xyz("wat_c2 and resi 1"), "WA2": _mean_xyz("wat_c2 and resi 2"),
        "WC": _mean_xyz("wat_c2 and resi 3"), "WE": _mean_xyz("wat_c2 and resi 4"),
        "R373": _res_xyz("c2_7v8z", c2_r[373]), "R414": _res_xyz("c2_7v8z", c2_r[414]),
        "R417": _res_xyz("c2_7v8z", c2_r[417]),
        "TH301": _mean_xyz("lig_7ej9 and not elem H"),
        "SHP656": _mean_xyz("lig_7v8z and not elem H"),
    }},
    "f10_cry1": {{
        "WA1": _mean_xyz("wat_c1 and resi 1"), "WA2": _mean_xyz("wat_c1 and resi 2"),
        "WC": _mean_xyz("wat_c1 and resi 3"), "WE": _mean_xyz("wat_c1 and resi 4"),
        "R355": _res_xyz("c1_7dli", c1_r[355]), "R392": _res_xyz("c1_7dli", c1_r[392]),
        "R399": _res_xyz("c1_7dli", c1_r[399]),
        "KL001": _mean_xyz("lig_7dli and not elem H"),
        "lig": _mean_xyz("lead_c1 and not elem H"),
    }},
    "f10_cry2": {{
        "WA1": _mean_xyz("wat_c2 and resi 1"), "WA2": _mean_xyz("wat_c2 and resi 2"),
        "WC": _mean_xyz("wat_c2 and resi 3"), "WE": _mean_xyz("wat_c2 and resi 4"),
        "R373": _res_xyz("c2_7v8z", c2_r[373]), "R410": _res_xyz("c2_7v8z", c2_r[410]),
        "R417": _res_xyz("c2_7v8z", c2_r[417]),
        "SHP656": _mean_xyz("lig_7v8z and not elem H"),
        "lig": _mean_xyz("lead_c2 and not elem H"),
    }},
}}
with open(r"{meta_json}", "w") as mf:
    json.dump(meta, mf)
python end

disable all
enable c1_7dli or lig_7dli or wat_c1 or wat_c1_lab or hb_c1
set_view, `master_view`
ray {width}, {height}
png {pngs['f5_cry1'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable c2_7v8z or lig_7v8z or wat_c2 or hb_c2
set_view, `master_view`
ray {width}, {height}
png {pngs['f5_cry2'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable c2_7v8z or lig_7v8z or lig_7ej9 or wat_c2 or hb_c2
set_view, `master_view`
ray {width}, {height}
png {pngs['f8_7ej9_vs_7v8z'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable c1_7dli or lig_7dli or lead_c1 or wat_c1 or wat_c1_lab or hb_l1
set stick_radius, 0.14, lig_7dli
set_view, `master_view`
ray {width}, {height}
png {pngs['f10_cry1'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable c2_7v8z or lig_7v8z or lead_c2 or wat_c2 or hb_l2
set stick_radius, 0.14, lig_7v8z
set_view, `master_view`
ray {width}, {height}
png {pngs['f10_cry2'].resolve()}, width={width}, height={height}, dpi=300
quit
"""
        pml_p.write_text(pml_text, encoding="utf-8")
        res = subprocess.run([str(PYMOL_BIN), "-cq", str(pml_p)], capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"PyMOL CRY render failed: {res.stderr}\n{res.stdout}")
        meta = json.loads(meta_json.read_text(encoding="utf-8"))
        out: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]] = {}
        for s in scenes:
            out[s] = (np.asarray(Image.open(pngs[s]).convert("RGB")), meta["view"], meta[s])
        return out


def _sdf_closest_atom(sdf_path: Path, target_xyz: np.ndarray) -> tuple[np.ndarray, float]:
    mol = next(m for m in Chem.SDMolSupplier(str(sdf_path), removeHs=True, sanitize=True) if m is not None)
    conf = mol.GetConformer()
    pts = np.asarray([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())], dtype=float)
    dists = np.linalg.norm(pts - target_xyz[None, :], axis=1)
    idx = int(np.argmin(dists))
    return pts[idx], float(dists[idx])


def _sdf_centroid(sdf_path: Path) -> np.ndarray:
    mol = next(m for m in Chem.SDMolSupplier(str(sdf_path), removeHs=True, sanitize=True) if m is not None)
    conf = mol.GetConformer()
    pts = np.asarray([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())], dtype=float)
    return np.mean(pts, axis=0)


def _render_hsp90_master_scenes(width: int = 1500, height: int = 1080) -> dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]]:
    """Render Hsp90 3RLP 3D scenes in ONE locked camera frame."""
    hsp_json = EXP / "hsp90_3rlp_openfe/data/restored_buried_waters.json"
    restored = json.loads(hsp_json.read_text(encoding="utf-8"))
    s0_map = {r["ligand"]: r for r in read_csv(EXP / "gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv")}

    def _wcol(occ: float) -> list[float]:
        return _occ_rgb_pymol(occ)

    curve_colors = {
        902: [0.835, 0.369, 0.000],  # W902 orange (#D55E00)
        901: [0.902, 0.624, 0.000],  # W901 gold/yellow (#E69F00)
        903: [0.000, 0.447, 0.698],  # W903 deep blue (#0072B2)
        6:   [0.000, 0.620, 0.451],  # HOH A6 bluish green (#009E73)
    }

    with tempfile.TemporaryDirectory(prefix="wlp_hsp3d_") as td:
        td_p = Path(td)
        xtal_pdb = td_p / "xtal_4wat.pdb"
        lines = []
        for rw in restored["restored_waters"]:
            x, y, z = rw["xyz"]
            rs = int(rw["assigned_resseq"])
            lines.append(f"HETATM{rs:5d}  O   HOH A{rs:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           O\n")
        hoh_a6 = np.array([11.881, 1.306, 55.693])
        lines.append(f"HETATM{6:5d}  O   HOH A{6:4d}    {hoh_a6[0]:8.3f}{hoh_a6[1]:8.3f}{hoh_a6[2]:8.3f}  1.00 20.00           O\n")
        xtal_pdb.write_text("".join(lines) + "END\n", encoding="utf-8")

        scenes = ["s_r1_c7", "s_r2_c9_c12", "s_r3_c16", "s_r4_c17", "s_c13_c17_clash"]
        pngs = {s: td_p / f"{s}.png" for s in scenes}
        meta_json = td_p / "hsp_meta.json"
        pml_p = td_p / "render_hsp.pml"

        def _regime_water_cmd(active_res: list[int], ghost_res: list[int]) -> str:
            cmds = [
                "hide spheres, xtal_w",
                "hide spheres, xtal_ghost",
            ]
            if active_res:
                sel = "+".join(str(r) for r in active_res)
                cmds.append(f"show spheres, xtal_w and resi {sel}")
            if ghost_res:
                gsel = "+".join(str(r) for r in ghost_res)
                cmds.append(f"show spheres, xtal_ghost and resi {gsel}")
            return "\n".join(cmds)

        pml_text = f"""
reinitialize
bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set field_of_view, 20.0
set antialias, 2
set ray_trace_mode, 1
set ray_shadows, 0
set depth_cue, 0
set specular, 0.20
set ambient, 0.48
set direct, 0.62
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set dash_gap, 0.22
set dash_radius, 0.06
set dash_length, 0.16

load {HSP90_PDB.resolve()}, prot
remove prot and resname HOH
load {xtal_pdb.resolve()}, xtal_w
load {xtal_pdb.resolve()}, xtal_ghost
load {(HSP90_CUTOUT / 'cmpd_7.sdf').resolve()}, l_c7
load {(HSP90_CUTOUT / 'cmpd_9.sdf').resolve()}, l_c9
load {(HSP90_CUTOUT / 'cmpd_12.sdf').resolve()}, l_c12
load {(HSP90_CUTOUT / 'cmpd_13.sdf').resolve()}, l_c13
load {(HSP90_CUTOUT / 'cmpd_16.sdf').resolve()}, l_c16
load {(HSP90_CUTOUT / 'cmpd_17.sdf').resolve()}, l_c17

hide everything, all
show cartoon, prot and polymer.protein
color grey86, prot and polymer.protein
set cartoon_transparency, 0.80, prot

select pk_hsp, prot and resi 48+51+52+93+184 and not elem H
show sticks, pk_hsp
set stick_radius, 0.14, pk_hsp
color marine, pk_hsp and elem C
util.cnc pk_hsp

show sticks, (l_c7 or l_c9 or l_c12 or l_c13 or l_c16 or l_c17) and not elem H
set stick_radius, 0.23, l_c7 or l_c9 or l_c12 or l_c13 or l_c16 or l_c17
color cyan, l_c7 and elem C
color tv_orange, l_c9 and elem C
color magenta, l_c12 and elem C
color cyan, l_c13 and elem C
color tv_green, l_c16 and elem C
color orange, l_c17 and elem C
python
for lo in ["l_c7", "l_c9", "l_c12", "l_c13", "l_c16", "l_c17"]:
    cmd.util.cnc(lo)
python end

set_color cc_902, {curve_colors[902]}
set_color cc_901, {curve_colors[901]}
set_color cc_903, {curve_colors[903]}
set_color cc_6, {curve_colors[6]}
for obj in xtal_w xtal_ghost:
    pass
color cc_902, (xtal_w or xtal_ghost) and resi 902
color cc_901, (xtal_w or xtal_ghost) and resi 901
color cc_903, (xtal_w or xtal_ghost) and resi 903
color cc_6, (xtal_w or xtal_ghost) and resi 6
set sphere_scale, 0.48, xtal_w
set sphere_scale, 0.34, xtal_ghost
set sphere_transparency, 0.72, xtal_ghost

orient (xtal_w or l_c16 or pk_hsp)
turn y, 16
turn x, -12
zoom (xtal_w or l_c16 or pk_hsp), 1.6
clip slab, 40, (xtal_w or l_c16 or pk_hsp)

python
import json
import numpy as np
hv = list(cmd.get_view())

def _xyz(sel):
    arr = cmd.get_coords(sel, 1)
    return [float(x) for x in np.mean(arr, axis=0)]

hmeta = {{
    "view": hv,
    "coords": {{
        "W901": _xyz("xtal_w and resi 901"),
        "W902": _xyz("xtal_w and resi 902"),
        "W903": _xyz("xtal_w and resi 903"),
        "HOHA6": _xyz("xtal_w and resi 6"),
        "Leu48": _xyz("prot and resi 48 and name CB"),
        "Asn51": _xyz("prot and resi 51 and name CG"),
        "Ser52": _xyz("prot and resi 52 and name OG"),
        "Asp93": _xyz("prot and resi 93 and name CG"),
        "Thr184": _xyz("prot and resi 184 and name OG1"),
        "cmpd7": _xyz("l_c7 and not elem H"),
        "cmpd9": _xyz("l_c9 and not elem H"),
        "cmpd12": _xyz("l_c12 and not elem H"),
        "cmpd13": _xyz("l_c13 and not elem H"),
        "cmpd16": _xyz("l_c16 and not elem H"),
        "cmpd17": _xyz("l_c17 and not elem H"),
    }},
}}
with open(r"{meta_json}", "w") as mf:
    json.dump(hmeta, mf)
python end

disable all
enable prot or pk_hsp or xtal_w or l_c7
{_regime_water_cmd([902, 901, 903, 6], [])}
set_view, `hv`
ray {width}, {height}
png {pngs['s_r1_c7'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable prot or pk_hsp or xtal_w or xtal_ghost or l_c9 or l_c12
{_regime_water_cmd([901, 903, 6], [902])}
set_view, `hv`
ray {width}, {height}
png {pngs['s_r2_c9_c12'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable prot or pk_hsp or xtal_w or xtal_ghost or l_c16
{_regime_water_cmd([903, 6], [902, 901])}
set_view, `hv`
ray {width}, {height}
png {pngs['s_r3_c16'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable prot or pk_hsp or xtal_w or xtal_ghost or l_c17
{_regime_water_cmd([6], [902, 901, 903])}
set_view, `hv`
ray {width}, {height}
png {pngs['s_r4_c17'].resolve()}, width={width}, height={height}, dpi=300

disable all
enable prot or pk_hsp or xtal_w or l_c13 or l_c17
hide spheres, xtal_w
show spheres, xtal_w and (resi 903 or resi 6)
set_color clash_red, [0.839, 0.153, 0.157]
color clash_red, xtal_w and resi 903
color cc_6, xtal_w and resi 6
set stick_radius, 0.17, l_c13
set stick_radius, 0.25, l_c17
distance w903_clash, (xtal_w and resi 903), (l_c17 and not elem H), 2.1, 0
distance hb_w903_prot, (xtal_w and resi 903), (prot and ((resi 52 and name OG) or (resi 184 and name OG1))), 3.8, 0
distance hb_a6_asp93, (xtal_w and resi 6), (prot and resi 93 and name OD1+OD2), 3.6, 0
distance hb_a6_lig, (xtal_w and resi 6), (l_c17 and name N*+O*), 3.8, 0
color clash_red, w903_clash
color cc_903, hb_w903_prot
color cc_6, hb_a6_asp93
color cc_6, hb_a6_lig
hide labels, w903_clash
hide labels, hb_w903_prot
hide labels, hb_a6_asp93
hide labels, hb_a6_lig
set_view, `hv`
ray {width}, {height}
png {pngs['s_c13_c17_clash'].resolve()}, width={width}, height={height}, dpi=300
quit
"""
        pml_p.write_text(pml_text, encoding="utf-8")
        res = subprocess.run([str(PYMOL_BIN), "-cq", str(pml_p)], capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"PyMOL Hsp90 render failed: {res.stderr}\n{res.stdout}")
        hmeta = json.loads(meta_json.read_text(encoding="utf-8"))
        out = {}
        for s in scenes:
            out[s] = (np.asarray(Image.open(pngs[s]).convert("RGB")), hmeta["view"], hmeta["coords"])
        return out


# ---------------------------------------------------------------------------
# Summary statistics computed cleanly from adjudicated upstream CSVs
# ---------------------------------------------------------------------------

def compute_all_summary_stats() -> dict[str, Any]:
    dewet = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_dewet.csv")
    edges = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_edges.csv")
    ev71 = read_csv(EXP / "ev71_standard_accuracy/data/ligands.csv")
    bm_hsp_f1 = read_csv(BM_DIR / "data/hsp90_3rlp_water_f1_8lig.csv")
    bm_ev_f1 = read_csv(BM_DIR / "data/ev71_xchem32_water_f1.csv")
    bm_wset = read_csv(BM_DIR / "data/waterset_8target_rmse.csv")
    bm_hsp_p = read_csv(BM_DIR / "data/hsp90_polar_11ligands.csv")
    c2_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
    cuda8 = read_csv(EXP / "cavity_dipole_loch_cry_acceptance/data/cry2_7v8z_cuda_pme_8.csv")
    hsp_net = read_csv(EXP / "permeable_vs_restrained_water_network/data/target_hsp90_network_pair.csv")
    taf_grv = read_csv(EXP / "permeable_vs_restrained_water_network/data/target_taf12_5i1q_groove.csv")
    thr_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_thrombin_2zff_s1.csv")
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    r2_hys = read_csv(R2_DIR / "data/r2_paired_ev71_spo_vs_uniform_8.csv")
    b1b2_c1 = read_csv(B1B2_DIR / "data/b1b2_cry1_6kx4_sites_24.csv")
    b1b2_c2 = read_csv(B1B2_DIR / "data/b1b2_cry2_sites_48.csv")
    e4_c1 = read_csv(EXP / "cry1_cry2_top6_assay_leads_spo_md/data/cry1_compound_summary_6.csv")
    e4_c2 = read_csv(EXP / "cry1_cry2_top6_assay_leads_spo_md/data/cry2_compound_summary_6.csv")
    pdb_bed8 = read_csv(PDB_DIR / "data/pdb_cry1_8crystal_per_structure_benchmark.csv")
    traj_c1 = read_csv(PDB_DIR / "data/pdb_traj_cry1_30.csv")
    traj_c2 = read_csv(PDB_DIR / "data/pdb_traj_cry2_28.csv")
    pdb_c1_lowo = read_csv(PDB_DIR / "data/pdb_cry1_lowo_sites.csv")
    pdb_c2_lowo = read_csv(PDB_DIR / "data/pdb_cry2_lowo_sites.csv")
    sim_c1 = read_csv(PDB_DIR / "data/pdb_cry1_leads_vs_crystal_modulators.csv")
    sim_c2 = read_csv(PDB_DIR / "data/pdb_cry2_leads_vs_crystal_modulators.csv")

    dewet_err_dry = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet]
    dewet_err_gcm = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet]
    all_err_dry = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]
    all_err_gcm = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in edges]

    ev_exp = [float(r["dg_exp_kcal_mol"]) for r in ev71]
    ev_r1 = [float(r["fep_rep1_dg_kcal_mol"]) for r in ev71]
    ev_r2 = [float(r["fep_rep2_dg_kcal_mol"]) for r in ev71]
    ev_r3 = [float(r["fep_rep3_dg_kcal_mol"]) for r in ev71]
    ev_pool = [float(r["fep_pooled_dg_kcal_mol"]) for r in ev71]

    c1_b_con = [float(r["mean_b_norm"]) for r in pdb_c1_lowo if int(r["non_labile"]) == 1]
    c1_b_lab = [float(r["mean_b_norm"]) for r in pdb_c1_lowo if int(r["non_labile"]) == 0]
    c2_b_con = [float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 1]
    c2_b_lab = [float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 0]

    return {
        "hsp90": {
            "dewet_dry_mae": round(mean_sd(dewet_err_dry)[0], 2),
            "dewet_dry_sd": round(mean_sd(dewet_err_dry)[1], 2),
            "dewet_gcmc_mae": round(mean_sd(dewet_err_gcm)[0], 2),
            "dewet_gcmc_sd": round(mean_sd(dewet_err_gcm)[1], 2),
            "all13_dry_mae": round(mean_sd(all_err_dry)[0], 2),
            "all13_dry_sd": round(mean_sd(all_err_dry)[1], 2),
            "all13_gcmc_mae": round(mean_sd(all_err_gcm)[0], 2),
            "all13_gcmc_sd": round(mean_sd(all_err_gcm)[1], 2),
            "f1_mean": round(mean_sd([float(r["f1_gcmc_1p4a"]) for r in bm_hsp_f1])[0], 3),
            "f1_rand_mean": round(mean_sd([float(r["f1_random_mean"]) for r in bm_hsp_f1])[0], 3),
            "uma_exp_r2": round(pearson_r2([float(r["uma_obc2_hydrated_kcal"]) for r in bm_hsp_p], [float(r["exp_dg_kcal"]) for r in bm_hsp_p])[1], 3),
        },
        "ev71": {
            "rep1_r2": round(pearson_r2(ev_exp, ev_r1)[1], 2),
            "rep2_r2": round(pearson_r2(ev_exp, ev_r2)[1], 2),
            "rep3_r2": round(pearson_r2(ev_exp, ev_r3)[1], 2),
            "pool_r2": round(pearson_r2(ev_exp, ev_pool)[1], 2),
            "f1_mean": round(mean_sd([float(r["f1_gcmc_1p4a"]) for r in bm_ev_f1])[0], 3),
            "f1_rand_mean": round(mean_sd([float(r["f1_random_mean"]) for r in bm_ev_f1])[0], 3),
            "r2_spo_hyst_mean": round(mean_sd([float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in r2_hys])[0], 2),
            "r2_spo_hyst_sd": round(mean_sd([float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in r2_hys])[1], 2),
            "r2_uni_hyst_mean": round(mean_sd([float(r["uni_hyst_wet_minus_dry_kcal_mol"]) for r in r2_hys])[0], 2),
            "r2_uni_hyst_sd": round(mean_sd([float(r["uni_hyst_wet_minus_dry_kcal_mol"]) for r in r2_hys])[1], 2),
            "r2_speedup_mean": round(mean_sd([float(r["acc_speedup_fold"]) for r in r2_hys])[0], 2),
            "r2_speedup_sd": round(mean_sd([float(r["acc_speedup_fold"]) for r in r2_hys])[1], 2),
        },
        "waterset": {
            "n_improved": sum(int(r["rmse_improved_ok"]) for r in bm_wset),
            "n_targets": len(bm_wset),
        },
        "gci": {
            "taf12_shift_mean": round(mean_sd([float(r["dg_perm_minus_rest_kcal_mol"]) for r in taf_grv])[0], 2),
            "taf12_shift_sd": round(mean_sd([float(r["dg_perm_minus_rest_kcal_mol"]) for r in taf_grv])[1], 2),
            "thrombin_hyst_mean": round(mean_sd([float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in thr_hys])[0], 2),
            "thrombin_hyst_sd": round(mean_sd([float(r["dg_wet_minus_dry_perm_kcal_mol"]) for r in thr_hys])[1], 2),
            "hsp90_shift_mean": round(mean_sd([float(r["ddg_net_perm_kcal_mol"]) - float(r["ddg_net_rest_kcal_mol"]) for r in hsp_net])[0], 2),
            "hsp90_shift_sd": round(mean_sd([float(r["ddg_net_perm_kcal_mol"]) - float(r["ddg_net_rest_kcal_mol"]) for r in hsp_net])[1], 2),
            "b1b2_cry1_pw_mean": round(mean_sd([float(r["dg_per_water_mbar_kcal_mol"]) for r in b1b2_c1])[0], 2),
            "b1b2_cry1_pw_sd": round(mean_sd([float(r["dg_per_water_mbar_kcal_mol"]) for r in b1b2_c1])[1], 2),
            "b1b2_cry2_pw_mean": round(mean_sd([float(r["dg_per_water_mbar_kcal_mol"]) for r in b1b2_c2])[0], 2),
            "b1b2_cry2_pw_sd": round(mean_sd([float(r["dg_per_water_mbar_kcal_mol"]) for r in b1b2_c2])[1], 2),
        },
        "spo_pme": {
            "e1_uniform_mean": round(mean_sd([float(r["uniform_acc_pct"]) for r in e1_5m])[0], 4),
            "e1_cavity_mean": round(mean_sd([float(r["cavity_acc_pct"]) for r in e1_5m])[0], 3),
            "e1_spov1_mean": round(mean_sd([float(r["spo_v1_acc_pct"]) for r in e1_5m])[0], 3),
            "e1_screened_mean": round(mean_sd([float(r["spo_screened_acc_pct"]) for r in e1_5m])[0], 3),
            "e1_screened_sd": round(mean_sd([float(r["spo_screened_acc_pct"]) for r in e1_5m])[1], 3),
            "cd_uniform_mean": round(mean_sd([float(r["uniform_acc_pct"]) for r in cuda8])[0], 4),
            "cd_dipole_mean": round(mean_sd([float(r["cavity_dipole_acc_pct"]) for r in cuda8])[0], 3),
        },
        "pdb_cry": {
            "cry1_conserved_bnorm_mean": round(mean_sd(c1_b_con)[0], 2),
            "cry1_labile_bnorm_mean": round(mean_sd(c1_b_lab)[0], 2),
            "cry2_conserved_bnorm_mean": round(mean_sd(c2_b_con)[0], 2),
            "cry2_labile_bnorm_mean": round(mean_sd(c2_b_lab)[0], 2),
            "bedroc8_hyd_mean": round(mean_sd([float(r["bedroc20_hydrated_gain"]) for r in pdb_bed8])[0], 2),
            "bedroc8_hyd_sd": round(mean_sd([float(r["bedroc20_hydrated_gain"]) for r in pdb_bed8])[1], 2),
            "bedroc8_dry_mean": round(mean_sd([float(r["bedroc20_dry"]) for r in pdb_bed8])[0], 2),
            "bedroc8_dry_sd": round(mean_sd([float(r["bedroc20_dry"]) for r in pdb_bed8])[1], 2),
            "traj_cry1_occ_sd": round(mean_sd([float(r["wa1_wa2_mean_occ"]) for r in traj_c1])[1], 2),
            "traj_cry2_occ_sd": round(mean_sd([float(r["wa1_wa2_mean_occ"]) for r in traj_c2])[1], 2),
            "traj_cry1_prolif_sd": round(mean_sd([float(r["prolif_retention_vs_t0"]) for r in traj_c1])[1], 2),
            "traj_cry2_prolif_sd": round(mean_sd([float(r["prolif_retention_vs_t0"]) for r in traj_c2])[1], 2),
            "e4_cry1_occ_mean": round(mean_sd([float(r["arm_a_wa1_wa2_occ"]) for r in e4_c1])[0], 2),
            "e4_cry2_occ_mean": round(mean_sd([float(r["arm_a_wa1_wa2_occ"]) for r in e4_c2])[0], 2),
            "lowo_cry1_delta3_sd": round(mean_sd([float(r["abs_delta3_polar_consensus_kcal"]) for r in pdb_c1_lowo])[1], 2),
            "lowo_cry2_delta3_sd": round(mean_sd([float(r["abs_delta3_polar_consensus_kcal"]) for r in pdb_c2_lowo])[1], 2),
            "cry1_leads_ifp_mean": round(mean_sd([float(r["prolif_ifp_tanimoto"]) for r in sim_c1])[0], 3),
            "cry2_leads_ifp_mean": round(mean_sd([float(r["prolif_ifp_tanimoto"]) for r in sim_c2])[0], 3),
        },
    }


# ---------------------------------------------------------------------------
# Figure 2 (Methods): Screened 6D SPO-GCMC & Active-Boundary GCI Explainer
# ---------------------------------------------------------------------------

def draw_f2_spo_gcmc_and_active_gci_explainer(out_dir: Path) -> None:
    """Fig. 2 (Methods Sec. 2): Restored clean 5-panel first-version SPO-GCMC mechanism explainer:
    (a) clipped cavity voxel grid, (b) 35-deg E(r) dipole steering cone, (c) unbiased Hastings filter,
    (d) coupled CUDA PME acceptance rate (%) across 8 seeds on holo CRY2 7V8Z, and
    (e) unbiased stationary 10.0 A sphere water count across 8 seeds on holo CRY2 7V8Z.
    """
    cuda8 = read_csv(EXP / "cavity_dipole_loch_cry_acceptance/data/cry2_7v8z_cuda_pme_8.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 98.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(2, 6, height_ratios=[1.06, 1.0], hspace=0.38, wspace=0.45)

    # Panel a: Cubic cavity voxel grid & steric clash exclusion (clean, zero stray dots or green circles)
    ax1 = fig.add_subplot(gs[0, 0:2])
    panel_tag(ax1, "a", x=-0.08, y=1.08)
    ax1.set_xlim(0, 4.0); ax1.set_ylim(0, 3.0); ax1.axis("off")
    ax1.add_patch(FancyBboxPatch((0.08, 0.22), 3.84, 2.52, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8))
    for gx in np.linspace(0.45, 3.55, 6):
        for gy in np.linspace(0.58, 2.38, 4):
            blocked = (gx < 1.35 and gy > 1.2) or (gx > 2.65 and gy < 1.35)
            fc = "#FCA5A5" if blocked else "#BAE6FD"
            ec = "#DC2626" if blocked else PAL["cry1"]
            ax1.add_patch(Rectangle((gx - 0.21, gy - 0.18), 0.42, 0.36, facecolor=fc, edgecolor=ec, lw=0.6, alpha=0.65))
    ax1.text(0.76, 2.16, "Solute\nclash", ha="center", va="center", fontsize=6.0, color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#FCA5A5", lw=0.6, alpha=0.95), zorder=6)
    ax1.text(2.15, 1.48, r"$q_{\mathrm{pos}}(\mathbf{r}\mid X)$" "\nOpen void voxels",
             ha="center", va="center", fontsize=6.3, color=PAL["ink"],
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#93C5FD", lw=0.6, alpha=0.95), zorder=6)
    ax1.text(2.0, 0.04, "1. Cavity voxel grid", ha="center", va="top", fontsize=7.1)

    # Panel b: Voxel electric field vector E(r) and 35-deg water dipole cone (matches cavity_dipole_loch.py)
    ax2 = fig.add_subplot(gs[0, 2:4])
    panel_tag(ax2, "b", x=-0.08, y=1.08)
    ax2.set_xlim(0, 4.0); ax2.set_ylim(0, 3.0); ax2.axis("off")
    ax2.add_patch(FancyBboxPatch((0.08, 0.22), 3.84, 2.52, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#F0FDF4", edgecolor="#BBF7D0", lw=0.8))
    ax2.add_patch(Circle((0.62, 1.50), 0.24, facecolor="#DBEAFE", edgecolor=PAL["cry1"], lw=0.9))
    ax2.text(0.62, 1.50, r"$\delta^{+}$", ha="center", va="center", fontsize=7.8, color=PAL["cry1"])
    ax2.add_patch(Circle((3.38, 1.50), 0.24, facecolor="#FEE2E2", edgecolor=PAL["cry2"], lw=0.9))
    ax2.text(3.38, 1.50, r"$\delta^{-}$", ha="center", va="center", fontsize=7.8, color=PAL["cry2"])
    ax2.add_patch(Wedge((1.65, 1.50), 1.35, -35, 35, facecolor=PAL["spo"], alpha=0.20, edgecolor=PAL["spo"], lw=0.9, ls="--"))
    ax2.add_patch(Circle((1.65, 1.50), 0.19, facecolor=PAL["cry2"], edgecolor="white", lw=0.8, zorder=5))
    ax2.add_patch(Circle((2.02, 1.78), 0.11, facecolor="white", edgecolor="#334155", lw=0.8, zorder=6))
    ax2.add_patch(Circle((2.02, 1.22), 0.11, facecolor="white", edgecolor="#334155", lw=0.8, zorder=6))
    ax2.plot([1.65, 2.02], [1.50, 1.78], lw=1.3, color="#334155", zorder=4)
    ax2.plot([1.65, 2.02], [1.50, 1.22], lw=1.3, color="#334155", zorder=4)
    ax2.add_patch(FancyArrowPatch((1.65, 1.50), (2.92, 1.50), arrowstyle="-|>,head_length=4.5,head_width=2.6",
                                  lw=1.4, color=PAL["spo"], zorder=7))
    ax2.text(2.42, 2.20, r"$\theta_0 = 35^\circ$ cone", ha="center", va="center", fontsize=6.6, color=PAL["spo"])
    ax2.text(2.35, 0.74, r"$\mathbf{E}(\mathbf{r})$ dipole alignment", ha="center", va="center", fontsize=6.5, color=PAL["ink"])
    ax2.text(2.0, 0.04, r"2. Voxel dipole cone $q_{\mathrm{rot}}(R\mid g)$", ha="center", va="top", fontsize=7.1)

    # Panel c: Exact Hastings proposal ratio Lambda & two-stage PME filter
    ax3 = fig.add_subplot(gs[0, 4:6])
    panel_tag(ax3, "c", x=-0.08, y=1.08)
    ax3.set_xlim(0, 4.0); ax3.set_ylim(0, 3.0); ax3.axis("off")
    ax3.add_patch(FancyBboxPatch((0.08, 0.22), 3.84, 2.52, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#FFFBEB", edgecolor="#FDE68A", lw=0.8))
    ax3.text(2.0, 2.15, r"$\Lambda = V_{\mathrm{sph}}\, q_{\mathrm{pos}}\, q_{\mathrm{rot}}$",
             ha="center", va="center", fontsize=7.8, color=PAL["ink"])
    ax3.text(2.0, 1.44, r"Insert: $\div\,\Lambda$ \quad Delete: $\times\,\Lambda$",
             ha="center", va="center", fontsize=7.0, color=PAL["cry2"])
    ax3.text(2.0, 0.76, "Exact detailed balance;\nunbiased equilibrium density",
             ha="center", va="center", fontsize=6.4, color="#334155")
    ax3.text(2.0, 0.04, "3. Unbiased Hastings filter", ha="center", va="top", fontsize=7.1)

    # Panel d: Coupled CUDA PME acceptance rate (%) across 8 seeds on holo CRY2 7V8Z
    ax_d = fig.add_subplot(gs[1, 0:3]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.16, y=1.08)
    acc_u = [float(r["uniform_acc_pct"]) for r in cuda8]
    acc_c = [float(r["cavity_acc_pct"]) for r in cuda8]
    acc_s = [float(r["cavity_dipole_acc_pct"]) for r in cuda8]
    cols_acc = [PAL["dry"], PAL["polar"], PAL["spo"]]
    lbls_acc = ["Uniform\nLoch", "Cavity\nonly", "6D SPO\nGCMC"]
    xb = np.arange(3)
    ax_d.bar(xb, [mean_sd(acc_u)[0], mean_sd(acc_c)[0], mean_sd(acc_s)[0]], width=0.50,
             color=cols_acc, edgecolor="#1E293B", lw=0.75,
             yerr=[mean_sd(acc_u)[1], mean_sd(acc_c)[1], mean_sd(acc_s)[1]], capsize=3.0, error_kw={"lw": 0.8})
    ax_d.set_xticks(xb); ax_d.set_xticklabels(lbls_acc)
    ax_d.set_ylim(0.0, 0.145); ax_d.set_ylabel(r"Acceptance rate (\%)")

    # Panel e: Stationary 10.0 A sphere water count across 8 seeds (proving zero density bias)
    ax_e = fig.add_subplot(gs[1, 3:6]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.16, y=1.08)
    wat_u = [float(r["uniform_post_t0_waters"]) for r in cuda8]
    wat_c = [float(r["cavity_post_t0_waters"]) for r in cuda8]
    wat_s = [float(r["cavity_dipole_post_t0_waters"]) for r in cuda8]
    ax_e.bar(xb, [mean_sd(wat_u)[0], mean_sd(wat_c)[0], mean_sd(wat_s)[0]], width=0.50,
             color=cols_acc, edgecolor="#1E293B", lw=0.75,
             yerr=[mean_sd(wat_u)[1], mean_sd(wat_c)[1], mean_sd(wat_s)[1]], capsize=3.0, error_kw={"lw": 0.8})
    ax_e.set_xticks(xb); ax_e.set_xticklabels(lbls_acc)
    ax_e.set_ylim(0.0, 30.0); ax_e.set_yticks([0, 10, 20, 30]); ax_e.set_ylabel("Mean sphere water count")

    out_png = out_dir / "F2_spo_gcmc_and_active_gci_explainer.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.93, bottom=0.11)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 2 Commentary: Spatial-Polar Orientational (SPO) 6D GCMC Mechanism and Holo CRY2 7V8Z Benchmark\n\n"
        "- **Panels a-c**: Three-step SPO-GCMC proposal scheme: (a) clipped cubic cavity grid excluding solute clashes, "
        "(b) voxel electric-field dipole steering inside a `35 deg` cone (`cavity_dipole_loch.py`), and (c) exact Hastings "
        "ratio `Lambda` cancellation under particle-mesh Ewald electrostatics.\n"
        "- **Panels d, e**: Coupled GPU PME acceptance rate (`%`, `mean +- SD` across `8` seeds) and unbiased stationary `10.0 A` "
        "sphere water count (`~24.4-24.9` waters) on holo CRY2 `7V8Z` bound to `SHP656` at `300 K`.",
    )


# ---------------------------------------------------------------------------
# Figure 3: Benchmark Hsp90 3RLP & EV-A71 2A Water F1, 3D Views & UMA / B-Factor
# ---------------------------------------------------------------------------

def draw_f3_benchmark_hsp90_ev71_f1_3d_nnp_bfactor(out_dir: Path) -> None:
    """Fig. 3: (a) Hsp90 3RLP water F1 (8 ligands) and (b) EV-A71 2A water F1 (n = 32 ranked complexes),
    (c, d) Enlarged PyMOL 3D + RDKit 2D views of Hsp90 3RLP C7 and EV-A71 x6832a (F1 = 0.73),
    (e) EV-A71 persistent-site UMA interaction energy vs crystal thermal order (-z_B, r = -0.55)
    defining HS004/HS009 persistent sites (<=1.2 waters, 494-699 frames) vs dynamic sites (>100 waters, 1-5 frames).
    Old panel 3e (power-limited Hsp90 scatter) is removed cleanly.
    """
    hsp_f1 = sorted(read_csv(BM_DIR / "data/hsp90_3rlp_water_f1_8lig.csv"), key=lambda r: int(r["ligand"].split("_")[1]))
    ev_f1 = sorted(read_csv(BM_DIR / "data/ev71_xchem32_water_f1.csv"), key=lambda r: -float(r["f1_gcmc_1p4a"]))
    ev_sites = read_csv(BM_DIR / "data/ev71_xchem32_sites_long.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 174.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[0.78, 1.65, 0.72], hspace=0.34)

    # Row 0 (a, b): Water recovery F1 across Hsp90 3RLP (8 lig) and EV-A71 2A (32 lig)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[0.92, 1.38], wspace=0.28)
    ax_a1 = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a1); panel_tag(ax_a1, "a", x=-0.20, y=1.08)
    x_h = np.arange(len(hsp_f1))
    h_vals = [float(r["f1_gcmc_1p4a"]) for r in hsp_f1]
    ax_a1.bar(x_h - 0.18, h_vals, width=0.35, color=PAL["cry1"], edgecolor="#1E293B", lw=0.6, label=r"GCMC $F_1$ ($1.4\ \mathrm{\AA}$)")
    ax_a1.bar(x_h + 0.18, [float(r["f1_random_mean"]) for r in hsp_f1], width=0.35, color=PAL["dry"], edgecolor="#1E293B", lw=0.6, label="Matched random")
    ax_a1.axhline(float(np.mean(h_vals)), ls=":", lw=0.9, color=PAL["cry1"])
    ax_a1.set_xticks(x_h); ax_a1.set_xticklabels([r["ligand"].replace("cmpd_", "C") for r in hsp_f1], fontsize=5.8)
    ax_a1.set_ylim(0.0, 0.44); ax_a1.set_xlabel(r"Hsp90 \texttt{3RLP} congeneric ligand"); ax_a1.set_ylabel(r"Water recovery $F_1$")
    ax_a1.legend(frameon=False, loc="upper right", fontsize=5.3)

    ax_a2 = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_a2); panel_tag(ax_a2, "b", x=-0.16, y=1.08)
    ev_ranks = np.arange(1, len(ev_f1) + 1)
    ev_vals = [float(r["f1_gcmc_1p4a"]) for r in ev_f1]
    ev_mean = float(np.mean(ev_vals))
    ax_a2.bar(ev_ranks, ev_vals, width=0.64, color=PAL["spo"], edgecolor="#1E293B", lw=0.45, label=r"EV-A71 2A GCMC ($n=32$)")
    ax_a2.plot(ev_ranks, [float(r["f1_random_mean"]) for r in ev_f1], lw=1.1, ls="--", color=PAL["dry"], label="Matched random")
    ax_a2.axhline(ev_mean, ls=":", lw=1.0, color=PAL["cry1"], label=rf"Cohort mean ($F_1={ev_mean:.2f}$)")
    ax_a2.scatter([1], [ev_vals[0]], s=26, facecolor=PAL["gold"], edgecolor="#1E293B", lw=0.6, zorder=5)
    ax_a2.text(1.9, ev_vals[0] + 0.03, r"\texttt{x6832a} ($0.73$)", fontsize=5.5, color="#92400E")
    ax_a2.set_xticks([1, 4, 8, 12, 16, 20, 24, 28, 32])
    ax_a2.set_xlim(0.2, 32.8); ax_a2.set_ylim(0.0, 0.90)
    ax_a2.set_xlabel(r"Sorted EV-A71 2A crystal rank (1 to 32)")
    ax_a2.set_ylabel(r"Water recovery $F_1$")
    ax_a2.legend(frameon=False, loc="upper right", fontsize=5.2)

    # Row 1 (c, d): Large auto-cropped PyMOL 3D pocket renders with compact corner 2D ligand insets
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.06)
    for idx, (tag_l, pymol_name, mol2d_name, cap_lbl) in enumerate([
        ("c", "pymol_bm_hsp90_3rlp_cmpd7.png", "mol2d_bm_hsp90_3rlp_cmpd7.png",
         r"Hsp90 \texttt{3RLP} \texttt{C7} (crystal red vs GCMC electric blue)"),
        ("d", "pymol_bm_ev71_x6832a.png", "mol2d_bm_ev71_x6832a.png",
         r"EV-A71 2A \texttt{x6832a} ($F_1=0.73$; crystal red vs GCMC blue)"),
    ]):
        ax3 = fig.add_subplot(gs_mid[0, idx]); panel_tag(ax3, tag_l, x=-0.03, y=1.05)
        with Image.open(BM_DIR / f"figures/{pymol_name}") as pim:
            crop3 = _autocrop_white(np.asarray(pim.crop((0, 0, 1200, 900)).convert("RGB")), pad=6)
        ax3.imshow(crop3); ax3.axis("off")
        ax3.text(0.50, -0.025, cap_lbl, transform=ax3.transAxes, ha="center", va="top", fontsize=5.9)

        ax2 = ax3.inset_axes([0.71, 0.04, 0.28, 0.37])
        with Image.open(BM_DIR / f"figures/{mol2d_name}") as mim:
            ax2.imshow(_autocrop_white(np.asarray(mim.convert("RGB")), pad=6))
        ax2.set_xticks([]); ax2.set_yticks([])
        for sp in ax2.spines.values():
            sp.set_visible(True); sp.set_edgecolor("#94A3B8"); sp.set_linewidth(0.75)

    # Row 2 (e): Single spacious panel — EV-A71 UMA vs crystal thermal order -z_B (3e deleted cleanly)
    ax_d = fig.add_subplot(outer[2]); clean_ax(ax_d); panel_tag(ax_d, "e", x=-0.09, y=1.08)
    tr_s = [r for r in ev_sites if int(r["is_persistent_site"]) == 0]
    pr_s = [r for r in ev_sites if int(r["is_persistent_site"]) == 1]
    ax_d.scatter([float(r["neg_b_z"]) for r in tr_s], [float(r["mean_e_int_kcal"]) for r in tr_s],
                 s=16, marker="o", facecolor=PAL["dry"], edgecolor="white", lw=0.25, alpha=0.58,
                 label=r"Dynamic exchanging sites ($>100$ bulk waters/run; 1--5 frame median)")
    ax_d.scatter([float(r["neg_b_z"]) for r in pr_s], [float(r["mean_e_int_kcal"]) for r in pr_s],
                 s=34, marker="^", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, zorder=5,
                 label=r"Persistent structural sites \texttt{HS004}/\texttt{HS009} ($\le 1.2$ waters/run, 494--699 frames; $r=-0.55$)")
    px_all = np.array([float(r["neg_b_z"]) for r in pr_s], dtype=float)
    py_all = np.array([float(r["mean_e_int_kcal"]) for r in pr_s], dtype=float)
    if len(px_all) > 2:
        sl, ic = np.polyfit(px_all, py_all, 1)
        gx = np.linspace(float(px_all.min()), float(px_all.max()), 40)
        ax_d.plot(gx, sl * gx + ic, lw=1.2, ls="--", color=PAL["cry2"])
    ax_d.set_xlabel(r"Crystal thermal order $-z_B$ (higher means lower crystallographic B-factor)")
    ax_d.set_ylabel(r"UMA single-water $\Delta E_{\mathrm{int}}$ (kcal/mol)")
    ax_d.legend(frameon=False, loc="lower left", fontsize=5.8)

    out_png = out_dir / "F3_benchmark_hsp90_ev71_f1_3d_nnp_bfactor.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.955, bottom=0.065)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 3 Commentary: Benchmark Hsp90 3RLP and EV-A71 2A Water Prediction F1, 3D Pockets, and Persistent-Site UMA Coupling\n\n"
        "- **Panels a, b**: Optimal 1-to-1 water placement F1 (`1.4 A`) across `8` Hsp90 `3RLP` ligands (`mean 0.17`) and `32` EV-A71 `2A` complexes (`mean 0.52`, rank 1 `x6832a = 0.73`).\n"
        "- **Panels c, d**: Enlarged ray-traced PyMOL 3D pockets (crystal waters in red, GCMC occupancy white-to-electric-blue) paired with 2D chemical ligands.\n"
        "- **Panel e**: Persistent EV-A71 structural sites (`HS004` and `HS009`: `0.99` and `1.19` distinct waters per run, `494` to `699` median residence frames out of `2,500`) track normalized crystal thermal order `-z_B` (`r = -0.551, p = 0.0005`), separated from dynamic exchanging sites (`>100` bulk waters, `1` to `5` frames).",
    )


# ---------------------------------------------------------------------------
# Figure 4: 8-Target Water-Set RMSE, CHK1/BRD4 Error Forensics & EV-A71 RBFE
# ---------------------------------------------------------------------------

def draw_f4_rbfe_waterset_chk1_brd4_and_ev71(
    out_dir: Path,
    hsp_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]] | None = None,
) -> None:
    """Fig. 4: FEP error reduction and single-outlier physical explanation:
    (a) Promoted Fig. S3b 8-target Water-Set Edge MAE reduction (Dry OpenFE vs Water-aware FEP+),
    (b) Promoted Fig. S2a all-13 Hsp90 3RLP per-edge absolute error rescue (highlighting C13 -> C17 outlier),
    (c) Restored first-version Fig. 4b 0 ns vs 6 ns buried triad water trapping over HREX windows,
    (d) Enlarged 3D PyMOL + 2D chemical explanation of why C13 -> C17 has higher GCMC error (W903 1.33 A clash).
    """
    ws_rmse = read_csv(BM_DIR / "data/waterset_8target_rmse.csv")
    edges = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_edges.csv")
    endw = read_csv(EXP / "hsp90_3rlp_end_water_check/data/stage2_end_waters_tasks.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 140.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[0.96, 1.04], hspace=0.40)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.05, 1.15], wspace=0.38)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[0.85, 1.35], wspace=0.18)

    # Panel a: Promoted Fig. S3b — 8-target Water-Set Edge MAE |ddG| (kcal/mol)
    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.20, y=1.08)
    ws_ord = sorted(ws_rmse, key=lambda r: float(r["openfe_ddg_mae_kcal"]) - float(r["fepplus_ccc_ddg_mae_kcal"]), reverse=True)
    xa = np.arange(len(ws_ord)); wb = 0.36
    ax_a.bar(xa - wb / 2, [float(r["openfe_ddg_mae_kcal"]) for r in ws_ord], width=wb, color=PAL["dry"], edgecolor="#1E293B", lw=0.6, label="Dry OpenFE")
    ax_a.bar(xa + wb / 2, [float(r["fepplus_ccc_ddg_mae_kcal"]) for r in ws_ord], width=wb, color=PAL["spo"], edgecolor="#1E293B", lw=0.6, label="Water-aware FEP+")
    t_lbl = {
        "hsp90_kung": "Hsp90-K", "hsp90_woodhead": "Hsp90-W", "scyt_dehyd": "Scytalone",
        "urokinase": "Urokinase", "thrombin": "Thrombin", "taf12": "TAF1(2)", "chk1": "CHK1", "brd4": "BRD4",
    }
    ax_a.set_xticks(xa); ax_a.set_xticklabels([t_lbl.get(r["target"], r["target"]) for r in ws_ord], rotation=32, ha="right", fontsize=5.8)
    ax_a.set_ylim(0.0, 2.55); ax_a.set_ylabel(r"Edge MAE $|\Delta\Delta G|$ (kcal/mol)")
    ax_a.legend(frameon=False, loc="upper right", fontsize=5.5)

    # Panel b: Promoted Fig. S2a — All-13 Hsp90 per-edge error reduction (dry vs GCMC)
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.26, y=1.08)
    ed_ord = sorted(edges, key=lambda r: abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])))
    yi = np.arange(len(ed_ord))
    dry_e = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in ed_ord]
    gcm_e = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in ed_ord]
    e_lbls = [r["edge_id"].replace("hsp90_cmpd_", "C").replace("__to__cmpd_", r"$\to$C") for r in ed_ord]
    ax_b.barh(yi - 0.17, dry_e, height=0.33, color=PAL["dry"], edgecolor="#1E293B", lw=0.4, label="Dry-solvated")
    ax_b.barh(yi + 0.17, gcm_e, height=0.33, color=PAL["spo"], edgecolor="#1E293B", lw=0.4, label="GCMC-seeded")
    for idx_r, r in enumerate(ed_ord):
        if r["edge_id"] == "hsp90_cmpd_13__to__cmpd_17":
            ax_b.text(gcm_e[idx_r] + 0.12, idx_r + 0.17, r"Outlier ($W_{\mathrm{903}}$ clash)", va="center", ha="left", fontsize=5.2, color=PAL["clash"])
    ax_b.set_yticks(yi); ax_b.set_yticklabels(e_lbls, fontsize=5.4)
    ax_b.set_xlim(0.0, 8.6); ax_b.set_xlabel(r"$|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax_b.legend(frameon=False, loc="lower right", fontsize=5.5)

    # Panel c: Restored first-version Fig. 4b — Initial (0 ns) vs Final (6 ns) buried triad waters
    ax_c = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.24, y=1.08)
    modes = [("unseeded_dry", "Dry\nsolvated", PAL["dry"]),
             ("crystal_retained", "Crystal\nretained", PAL["cry1"]),
             ("gcmc_seeded", "GCMC\nseeded", PAL["spo"])]
    xs = np.arange(len(modes)); w_bar = 0.32
    st_m, st_s, en_m, en_s = [], [], [], []
    for m_key, _, _ in modes:
        sub = [r for r in endw if r["water_mode"] == m_key]
        by_e_st, by_e_en = {}, {}
        for r in sub:
            by_e_st.setdefault(r["edge_id"], []).append(float(r["n_triad_start_4a"]))
            by_e_en.setdefault(r["edge_id"], []).append(0.5 * (float(r["n_triad_end_state0_4a"]) + float(r["n_triad_end_state1_4a"])))
        sm, ssd = mean_sd([float(np.mean(v)) for v in by_e_st.values()])
        em, esd = mean_sd([float(np.mean(v)) for v in by_e_en.values()])
        st_m.append(sm); st_s.append(ssd); en_m.append(em); en_s.append(esd)
    ax_c.bar(xs - w_bar / 2, st_m, width=w_bar, color="#CBD5E1", edgecolor="#475569", lw=0.7, yerr=st_s, capsize=2.2, error_kw={"lw": 0.7}, label=r"Initial ($0\ \mathrm{ns}$)")
    for idx_m, (_, _, col) in enumerate(modes):
        ax_c.bar(xs[idx_m] + w_bar / 2, en_m[idx_m], width=w_bar, color=col, edgecolor="#1E293B", lw=0.7, yerr=en_s[idx_m], capsize=2.2, error_kw={"lw": 0.7}, label=r"Final ($6\ \mathrm{ns}$)" if idx_m == 0 else None)
    ax_c.set_xticks(xs); ax_c.set_xticklabels([m[1] for m in modes], fontsize=6.0)
    ax_c.set_yticks([0, 1, 2, 3, 4]); ax_c.set_ylim(0.0, 3.8)
    ax_c.set_xlabel("Initial pocket water regime"); ax_c.set_ylabel("Buried triad water count")
    ax_c.legend(frameon=False, loc="upper left", fontsize=5.3)

    # Panel d: Enlarged 3D PyMOL + 2D explanation of C13 -> C17 W903 steric trap
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_bot[0, 1], width_ratios=[1.65, 0.72], wspace=0.04)
    ax_d3 = fig.add_subplot(gs_d[0, 0]); panel_tag(ax_d3, "d", x=-0.06, y=1.08)
    if hsp_scenes is not None and "s_c13_c17_clash" in hsp_scenes:
        im_orig, vh, coh = hsp_scenes["s_c13_c17_clash"]
        ow, oh = im_orig.shape[1], im_orig.shape[0]
        im_c, x0, y0 = _crop_box_white(im_orig, pad=12)
        clist = [
            {"tx": _proj_cropped(coh["W903"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["W903"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.78, "by_frac": 0.13, "text": "W903 clash (1.33 A)", "color": PAL["clash"]},
            {"tx": _proj_cropped(coh["Thr184"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["Thr184"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.80, "by_frac": 0.42, "text": "Thr184/Ser52", "color": "#334155"},
            {"tx": _proj_cropped(coh["HOHA6"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["HOHA6"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.22, "by_frac": 0.87, "text": "HOH A6 (Asp93 bridge)", "color": PAL["spo"]},
            {"tx": _proj_cropped(coh["Asp93"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["Asp93"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.20, "by_frac": 0.56, "text": "Asp93", "color": "#334155"},
            {"tx": _proj_cropped(coh["cmpd13"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["cmpd13"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.22, "by_frac": 0.14, "text": "C13 (retains W903)", "color": PAL["cry1"]},
            {"tx": _proj_cropped(coh["cmpd17"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["cmpd17"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.78, "by_frac": 0.87, "text": "C17 (nitrile clashes)", "color": PAL["cry2"]},
        ]
        ax_d3.imshow(overlay_callouts_on_image(Image.fromarray(im_c), clist, lbl_scale=0.033))
    ax_d3.axis("off")
    ax_d3.text(0.50, -0.02, r"\texttt{C13} $\to$ \texttt{C17}: trapped \textit{W903} ($P=0.93$) clashes at $1.33\ \mathrm{\AA}$", transform=ax_d3.transAxes, ha="center", va="top", fontsize=5.8)

    gs_d2d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_d[0, 1], hspace=0.14)
    for r_i, (slug, lbl_2d, col_b) in enumerate([
        ("cmpd_13", r"\texttt{C13} ($W_{\mathrm{903}}\ P=0.93$)", PAL["cry1"]),
        ("cmpd_17", r"\texttt{C17} ($W_{\mathrm{903}}\ P=0.00$)", PAL["cry2"]),
    ]):
        ax_m = fig.add_subplot(gs_d2d[r_i, 0])
        with Image.open(BM_DIR / f"figures/mol2d_{slug}.png") as mim:
            ax_m.imshow(_autocrop_white(np.asarray(mim.convert("RGB")), pad=8))
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(col_b); sp.set_linewidth(0.85)
        ax_m.set_title(lbl_2d, fontsize=5.2, pad=2)

    out_png = out_dir / "F4_rbfe_waterset_chk1_brd4_and_ev71.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.945, bottom=0.085)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 4 Commentary: Water-Set Edge Error Reduction, Hsp90 Per-Edge Rescue, Kinetic Trapping, and C13 to C17 Clash Forensics\n\n"
        "- **Panel a**: Published `8`-target Water-Set edge `MAE |ddG|` reduction (`Dry OpenFE` vs `Water-aware FEP+`, promoted from former `Fig. S3b`).\n"
        "- **Panel b**: Complete `13`-edge `Hsp90 3RLP` absolute error profile (`Dry` vs `GCMC-seeded`, promoted from former `Fig. S2a`) highlighting the single trapped outlier `C13 -> C17` (`0.68 -> 6.19 kcal/mol`).\n"
        "- **Panel c**: Initial (`0 ns`) versus final (`6 ns`) buried triad water counts (`mean +- SD` over `13` edges), proving HREX freezes initial solvent counts.\n"
        "- **Panel d**: `3D` PyMOL overlay and `2D` drawings showing why pre-seeded `W903` in `C13` (`P = 0.93`) clashes at `1.33 A` with `C17`'s ethyl-nitrile arm (`P = 0.00`) when no intermediate insertion/deletion is permitted.",
    )


# ---------------------------------------------------------------------------
# Figure 5: Hsp90 3RLP Uncluttered Network, Stationary Occupancy (old 5c), Parity & 3D
# ---------------------------------------------------------------------------

def draw_f5_hsp90_network_occupancy_rescue_and_3d(
    out_dir: Path,
    hsp_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]] | None = None,
) -> None:
    """Fig. 5: (a) Clean 11-ligand 13-edge Hsp90 3RLP graph, (b) Stepwise regime-divided GCMC water
    occupancies across C7..C17 with connecting lines, (c-f) Large 2x2 auto-cropped 3D PyMOL views across
    Regimes I-IV clearly showing stepwise loss of W902, W901, and W903 with HOH A6 retained.
    """
    hsp_all = read_csv(BM_DIR / "data/hsp90_all13_corr.csv")
    lig_rows = sorted(
        read_csv(EXP / "gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv"),
        key=lambda r: (int(r["is_bicyclic"]), int(r["ligand"].split("_")[1])),
    )

    fig = plt.figure(figsize=(183.0 / 25.4, 188.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(4, 1, height_ratios=[0.92, 0.74, 1.14, 1.14], hspace=0.30)

    # Row 0 (a): Full-width uncluttered 11-ligand 13-edge perturbation graph
    ax_a = fig.add_subplot(outer[0]); panel_tag(ax_a, "a", x=-0.04, y=1.06)
    pos = {
        "cmpd_7": (-1.45, 0.65), "cmpd_8": (-1.45, -0.65), "cmpd_9": (-0.82, 0.00),
        "cmpd_10": (-0.65, 0.85), "cmpd_11": (-0.12, -0.78), "cmpd_12": (0.45, -0.58),
        "cmpd_13": (0.12, 0.25), "cmpd_14": (1.42, -0.75), "cmpd_15": (1.02, -0.05),
        "cmpd_16": (1.38, 0.72), "cmpd_17": (0.58, 0.88),
    }
    reg_col = {"dewet_structural": PAL["spo"], "intact_structural": PAL["cry1"], "labile": PAL["gold"]}
    ax_a.set_xlim(-1.80, 1.80); ax_a.set_ylim(-1.12, 1.42); ax_a.axis("off")
    for r in hsp_all:
        la, lb = r["ligand_A"], r["ligand_B"]
        col = reg_col[r["regime"]]
        x1, y1 = pos[la]; x2, y2 = pos[lb]
        rad = -0.34 if (la, lb) == ("cmpd_16", "cmpd_14") else (0.28 if (la, lb) == ("cmpd_12", "cmpd_10") else (0.15 if (la, lb) in {("cmpd_9", "cmpd_7"), ("cmpd_9", "cmpd_8")} else 0.06))
        ax_a.annotate("", xy=(x2, y2), xytext=(x1, y1),
                      arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.28", color=col, lw=1.45,
                                      shrinkA=22, shrinkB=22, connectionstyle=f"arc3,rad={rad}", alpha=0.92), zorder=2)
    for idx in range(7, 18):
        slug = f"cmpd_{idx}"
        with Image.open(BM_DIR / f"figures/mol2d_{slug}.png") as mim:
            arr = _autocrop_white(np.asarray(mim.convert("RGB")), pad=6)
        ab = AnnotationBbox(OffsetImage(arr, zoom=0.092), pos[slug], frameon=True, pad=0.12,
                            bboxprops=dict(edgecolor="#333A45", facecolor="#F8FAFC", linewidth=0.8), zorder=3)
        ax_a.add_artist(ab)
        ax_a.text(pos[slug][0], pos[slug][1] - 0.19, f"C{idx}", ha="center", va="top", fontsize=5.6,
                  bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.92), zorder=4)
    handles = [Line2D([0], [0], color=reg_col[k], lw=1.8, label=lbl) for k, lbl in
               [("dewet_structural", r"Dewetting rescued (6 edges; MAE $3.72 \to 0.87$)"),
                ("intact_structural", "Intact triad (4 edges)"), ("labile", "Labile site (3 edges)")]]
    ax_a.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.01, 1.10), ncol=3, frameon=False, fontsize=5.3, handlelength=1.5)

    # Row 1 (b, full width): Stepwise GCMC site occupancy traces with regime dividers
    ax_b = fig.add_subplot(outer[1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.095, y=1.12)
    x_idx = np.arange(len(lig_rows), dtype=float)
    ax_b.axvspan(-0.45, 1.5, facecolor="#EFF6FF", alpha=0.60, zorder=0)
    ax_b.axvspan(1.5, 6.5, facecolor="#FEF3C7", alpha=0.40, zorder=0)
    ax_b.axvspan(6.5, 9.5, facecolor="#ECFDF5", alpha=0.55, zorder=0)
    ax_b.axvspan(9.5, 10.45, facecolor="#FEE2E2", alpha=0.45, zorder=0)
    for xv in (1.5, 6.5, 9.5):
        ax_b.axvline(xv, ls="--", lw=0.75, color="#64748B", zorder=1)
    for s_lbl, mc, sdc, col, mk, dx in [
        ("W902", "pocc_w902_mean", "pocc_w902_sd", PAL["cry2"], "o", -0.14),
        ("W901", "pocc_w901_mean", "pocc_w901_sd", PAL["gold"], "^", -0.05),
        ("W903", "pocc_w903_mean", "pocc_w903_sd", PAL["cry1"], "s", 0.05),
        ("HOH A6", "pocc_hoh_a6_mean", "pocc_hoh_a6_sd", PAL["spo"], "D", 0.14),
    ]:
        ms = np.array([float(r[mc]) for r in lig_rows], dtype=float)
        sds = np.array([float(r[sdc]) for r in lig_rows], dtype=float)
        ax_b.errorbar(x_idx + dx, ms, yerr=[np.minimum(ms, sds), np.minimum(1.0 - ms, sds)],
                      fmt=f"{mk}-", color=col, lw=1.25, markersize=3.8, elinewidth=0.65, capsize=1.5, label=s_lbl, zorder=4)
    for rx, rtxt in [
        (0.5, r"I: All 4 waters"),
        (4.0, r"II: $W_{\mathrm{902}}$ displaced"),
        (8.0, r"III: $W_{\mathrm{901}}$ lost"),
        (10.0, r"IV: $W_{\mathrm{903}}$ out"),
    ]:
        ax_b.text(rx, 1.07, rtxt, ha="center", va="bottom", fontsize=5.6, color=PAL["ink"])
    ax_b.set_xticks(x_idx); ax_b.set_xticklabels([r["ligand"].replace("cmpd_", "C") for r in lig_rows], fontsize=6.0)
    ax_b.set_xlim(-0.45, 10.45); ax_b.set_ylim(-0.04, 1.18)
    ax_b.set_xlabel(r"Hsp90 \texttt{3RLP} congeneric series"); ax_b.set_ylabel("GCMC water occupancy")
    ax_b.legend(frameon=False, loc="center", bbox_to_anchor=(0.45, 0.56), ncol=2, fontsize=5.4)

    # Rows 2-3 (c-f): Large 2x2 shared-crop 3D PyMOL scenes across Regimes I-IV
    gs_3d_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.06)
    gs_3d_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[3], wspace=0.06)
    if hsp_scenes is not None:
        reg_keys = ["s_r1_c7", "s_r2_c9_c12", "s_r3_c16", "s_r4_c17"]
        sx0, sy0, sx1, sy1 = _shared_crop_coords([hsp_scenes[k][0] for k in reg_keys], pad=10)
        for sp_ax, skey, tag_l, cap in [
            (fig.add_subplot(gs_3d_top[0, 0]), "s_r1_c7", "c", r"Regime I (\texttt{C7}): all 4 waters intact"),
            (fig.add_subplot(gs_3d_top[0, 1]), "s_r2_c9_c12", "d", r"Regime II (\texttt{C9}/\texttt{C12}): $W_{\mathrm{902}}$ displaced"),
            (fig.add_subplot(gs_3d_bot[0, 0]), "s_r3_c16", "e", r"Regime III (\texttt{C16}): $W_{\mathrm{901}}$ lost, $W_{\mathrm{903}}$ labile"),
            (fig.add_subplot(gs_3d_bot[0, 1]), "s_r4_c17", "f", r"Regime IV (\texttt{C17}): $W_{\mathrm{903}}$ expelled, \textit{HOH A6} kept"),
        ]:
            im_full, vh, coh = hsp_scenes[skey]
            ow, oh = im_full.shape[1], im_full.shape[0]
            im_c = im_full[sy0:sy1, sx0:sx1]
            c_list = [
                {"tx": _proj_cropped(coh["W902"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["W902"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.16, "by_frac": 0.14, "text": "W902", "color": PAL["cry2"]},
                {"tx": _proj_cropped(coh["W901"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["W901"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.50, "by_frac": 0.10, "text": "W901", "color": PAL["gold"]},
                {"tx": _proj_cropped(coh["W903"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["W903"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.84, "by_frac": 0.14, "text": "W903", "color": PAL["cry1"]},
                {"tx": _proj_cropped(coh["HOHA6"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["HOHA6"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.18, "by_frac": 0.86, "text": "HOH A6", "color": PAL["spo"]},
            ]
            if skey == "s_r1_c7":
                c_list.extend([
                    {"tx": _proj_cropped(coh["Asp93"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["Asp93"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.84, "by_frac": 0.52, "text": "Asp93", "color": "#334155"},
                    {"tx": _proj_cropped(coh["Ser52"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["Ser52"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.84, "by_frac": 0.84, "text": "Ser52", "color": "#334155"},
                ])
            panel_tag(sp_ax, tag_l, x=-0.04, y=1.05)
            sp_ax.imshow(overlay_callouts_on_image(Image.fromarray(im_c), c_list, lbl_scale=0.036))
            sp_ax.axis("off")
            sp_ax.text(0.50, -0.02, cap, transform=sp_ax.transAxes, ha="center", va="top", fontsize=6.0)

    out_png = out_dir / "F5_hsp90_network_occupancy_rescue_and_3d.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.955, bottom=0.035)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 5 Commentary: Hsp90 3RLP 13-Edge Perturbation Graph, Stepwise Water Occupancy Regimes, and Enlarged 3D Structures\n\n"
        "- **Panel a**: Uncluttered `11`-ligand `13`-edge `Hsp90 3RLP` perturbation graph colored by displacement regime.\n"
        "- **Panel b**: Connected stationary GCMC water occupancies across `C7` to `C17` (`W902`, `W901`, `W903`, `HOH A6`) divided cleanly into Regimes I-IV.\n"
        "- **Panels c-f**: Enlarged auto-cropped locked-camera 3D PyMOL renders showing stepwise expulsion of `W902`, `W901`, and `W903` while `HOH A6` remains anchored (`Asp93`/`Ser52`).",
    )


# ---------------------------------------------------------------------------
# Figure 6: GCI Titration Isotherms, Screened SPO PME Acceptance & Hysteresis
# ---------------------------------------------------------------------------

def draw_f6_gci_isotherms_spo_acceptance_and_hysteresis(out_dir: Path) -> None:
    """Fig. 6: (a) TAF1(2) permeable leak vs Hsp90 sealed active-wall <N(B)> isotherms (with legend),
    (b) PDB CRY1 36-win leak + 44-win CRY1/CRY2 coupled isotherms,
    (c) 5-mode CUDA PME coupled acceptance on CRY2 7V8Z,
    (d) 240-cycle 44-window EV-A71 hysteresis closure & enclosed GCI shifts.
    """
    taf_iso = read_csv(EXP / "permeable_vs_restrained_water_network/data/slice0_taf12_seed00_windows.csv")
    hsp_iso = read_csv(EXP / "permeable_vs_restrained_water_network/data/slice0_hsp90_seed00_windows.csv")
    w36 = read_csv(PDB_DIR / "data/pdb_fad_gci_36win_pdb_windows_long.csv")
    w44 = read_csv(PDB_DIR / "data/pdb_b1b2_44win_windows_long.csv")
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    r2_hys = read_csv(R2_DIR / "data/r2_paired_ev71_spo_vs_uniform_8.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 120.0 / 25.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.34)

    # Panel a: TAF1(2) vs Hsp90 permeable-vs-restrained isotherms WITH EXPLICIT LEGEND
    ax_a = fig.add_subplot(gs[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.18, y=1.08)
    bt = [float(r["adams_b"]) for r in taf_iso]
    bh = [float(r["adams_b"]) for r in hsp_iso]
    ax_a.plot(bt, [float(r["n_taf12_perm"]) for r in taf_iso], lw=1.4, ls="--", color=PAL["cry2"], label="TAF1(2) permeable (leak)")
    ax_a.plot(bt, [float(r["n_taf12_rest"]) for r in taf_iso], lw=1.4, color=PAL["gold"], label="TAF1(2) restrained wall")
    ax_a.plot(bh, [float(r["n_cmpd7_perm"]) for r in hsp_iso], lw=1.3, ls=":", color=PAL["cry1"], label="Hsp90 C7 permeable")
    ax_a.plot(bh, [float(r["n_cmpd7_rest"]) for r in hsp_iso], lw=1.3, color=PAL["spo"], label="Hsp90 C7 active wall")
    ax_a.set_xlabel(r"Adams chemical potential $B$"); ax_a.set_ylabel(r"Mean waters $\langle N(B) \rangle$")
    ax_a.legend(frameon=False, loc="upper left", fontsize=5.1)

    # Panel b: Strictly-PDB 36-win CRY1 leak + 44-win B1/B2 CRY1/CRY2 isotherms
    ax_b = fig.add_subplot(gs[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.18, y=1.08)
    def _avg_curve(rows, b_col, n_col):
        by_b: dict[float, list[float]] = {}
        for r in rows:
            by_b.setdefault(round(float(r[b_col]), 3), []).append(float(r[n_col]))
        bs = sorted(by_b)
        return bs, [float(np.mean(by_b[b])) for b in bs]
    bs_p, nv_p = _avg_curve([r for r in w36 if r["mode_label"] == "rest_perm"], "b_adams", "mean_n")
    bs_w, nv_w = _avg_curve([r for r in w36 if r["mode_label"] == "rest_nonperm"], "b_adams", "mean_n")
    bs_4c1, nv_4c1 = _avg_curve([r for r in w44 if r["isoform"] == "CRY1"], "b_adams", "mean_n")
    bs_4c2, nv_4c2 = _avg_curve([r for r in w44 if r["isoform"] == "CRY2"], "b_adams", "mean_n")
    ax_b.plot(bs_p, nv_p, lw=1.3, ls="--", color=PAL["cry2"], label=r"36-win CRY1 perm ($+2.43$ low-$B$)")
    ax_b.plot(bs_w, nv_w, lw=1.3, color=PAL["dry"], label="36-win CRY1 active wall")
    ax_b.plot(bs_4c1, nv_4c1, lw=1.4, color=PAL["cry1"], label="44-win CRY1 coupled (B1/B2)")
    ax_b.plot(bs_4c2, nv_4c2, lw=1.4, color=PAL["spo"], label="44-win CRY2 coupled (B1/B2)")
    ax_b.set_ylim(-0.2, 8.6)
    ax_b.set_xlabel(r"Adams chemical potential $B$"); ax_b.set_ylabel(r"Mean waters $\langle N(B) \rangle$")
    ax_b.legend(frameon=False, loc="upper left", fontsize=5.0)

    # Panel c: 5-mode coupled CUDA PME acceptance on CRY2 7V8Z
    ax_c = fig.add_subplot(gs[1, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.18, y=1.08)
    m5 = [
        ("Uniform", [float(r["uniform_acc_pct"]) for r in e1_5m], PAL["dry"]),
        ("6D SPO-v1", [float(r["spo_v1_acc_pct"]) for r in e1_5m], PAL["cry1"]),
        ("3D Cavity", [float(r["cavity_acc_pct"]) for r in e1_5m], PAL["polar"]),
        ("Screened\nSPO", [float(r["spo_screened_acc_pct"]) for r in e1_5m], PAL["spo"]),
        ("Full-wat\nSPO", [float(r["spo_watdom_acc_pct"]) for r in e1_5m], PAL["gold"]),
    ]
    xc = np.arange(len(m5))
    ax_c.bar(xc, [mean_sd(v)[0] for _, v, _ in m5], width=0.54, color=[c for _, _, c in m5],
             edgecolor="#1E293B", lw=0.75, yerr=[mean_sd(v)[1] for _, v, _ in m5], capsize=2.5, error_kw={"lw": 0.75})
    ax_c.set_xticks(xc); ax_c.set_xticklabels([l for l, _, _ in m5], fontsize=5.6)
    ax_c.set_ylim(0.0, 0.34); ax_c.set_ylabel(r"Coupled PME acceptance (\%)")

    # Panel d: 240-cycle 44-window EV-A71 2A hysteresis closure
    ax_d = fig.add_subplot(gs[1, 1]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.18, y=1.08)
    ax_d.axhline(0.0, ls="--", lw=0.75, color="#94A3B8")
    xd = np.arange(len(r2_hys))
    for i, r in enumerate(r2_hys):
        uv = float(r["uni_hyst_wet_minus_dry_kcal_mol"]); sv = float(r["spo_hyst_wet_minus_dry_kcal_mol"])
        ax_d.annotate("", xy=(i, sv), xytext=(i, uv),
                      arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.25", lw=0.9, color="#475569"), zorder=2)
        ax_d.scatter([i], [uv], s=24, marker="o", facecolor=PAL["cry2"], edgecolor="white", lw=0.4, zorder=3,
                     label=r"Uniform Loch ($-5.75$)" if i == 0 else None)
        ax_d.scatter([i], [sv], s=26, marker="^", facecolor=PAL["spo"], edgecolor="white", lw=0.4, zorder=4,
                     label=r"Screened SPO 240 cyc ($-0.78$)" if i == 0 else None)
    ax_d.set_xticks(xd); ax_d.set_xticklabels([f"S{i}" for i in xd], fontsize=6.2)
    ax_d.set_ylim(-8.0, 0.9); ax_d.set_xlabel("Paired EV-A71 2A trajectory seed"); ax_d.set_ylabel(r"Wet $-$ dry hysteresis (kcal/mol)")
    ax_d.legend(frameon=False, loc="lower right", fontsize=5.3)

    out_png = out_dir / "F6_gci_isotherms_spo_acceptance_and_hysteresis.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.94, bottom=0.11)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 6 Commentary: Active-Boundary GCI Titration Isotherms, Coupled PME Acceptance, and Hysteresis Closure\n\n"
        "- **Panel a**: Permeable versus restrained `<N(B)>` isotherms in open-groove `TAF1(2) 5I1Q` (`-31.32 kcal/mol` shift) vs enclosed `Hsp90 3RLP`.\n"
        "- **Panel b**: Strictly-PDB `36`-window `CRY1` boundary leak (`+2.43` low-`B` waters) versus sealed `44`-window `B1/B2` isotherms.\n"
        "- **Panel c**: Screened `SPO-GCMC` boosts coupled CUDA PME acceptance `26.8x` over uniform proposals and `+0.053 pp` over cavity bias.\n"
        "- **Panel d**: `240`-cycle `44`-window `EV-A71 2A` wet-minus-dry hysteresis drops from `-5.75` to `-0.78 kcal/mol`.",
    )


# ---------------------------------------------------------------------------
# Figure 7: PDB-Only CRY1 & CRY2 3D Pockets, Volumes & Holo Crystal F1
# ---------------------------------------------------------------------------

def draw_f7_pdb_cry1_cry2_volumes_f1_lowo_and_3d(
    out_dir: Path,
    cry_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 7 (100% PDB-only): (a, b) Enlarged shared-crop co-aligned CRY1 7DLI & CRY2 7V8Z 3D pockets,
    (c) State-resolved pocket cavity volume comparison (Apo, Matched KL001, All non-cofactor PDBs,
    separating 4I6G giant 758.6 A^3 endogenous FAD dinucleotide cleft),
    (d) Per-structure holo GCMC water recovery F1 (8 CRY1, 5 CRY2) with explicit 3-series legend.
    """
    pdb18 = read_csv(PDB_DIR / "data/pdb_only_structures_18.csv")
    c1_cand = read_csv(PDB_DIR / "data/pdb_cry1_holo_candidate_sites.csv")
    c2_cand = read_csv(PDB_DIR / "data/pdb_cry2_holo_candidate_sites.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 140.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.26, 0.90], hspace=0.34)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.06)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.34)

    sx0, sy0, sx1, sy1 = _shared_crop_coords([cry_scenes["f5_cry1"][0], cry_scenes["f5_cry2"][0]], pad=18)

    im1, v1, co1 = cry_scenes["f5_cry1"]
    w1, h1 = im1.shape[1], im1.shape[0]
    im1_c = im1[sy0:sy1, sx0:sx1]
    ax_a = fig.add_subplot(gs_top[0, 0]); panel_tag(ax_a, "a", x=-0.04, y=1.05)
    callouts_a = [
        {"tx": _proj_cropped(co1["WA1"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WA1"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.14, "text": "WA1", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co1["WA2"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WA2"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.38, "by_frac": 0.10, "text": "WA2", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co1["WC"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WC"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.62, "by_frac": 0.10, "text": "WC", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co1["WE"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WE"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.87, "by_frac": 0.16, "text": "WE (labile)", "color": PAL["xtal"]},
        {"tx": _proj_cropped(co1["R355"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R355"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.13, "by_frac": 0.44, "text": "His355", "color": "#334155"},
        {"tx": _proj_cropped(co1["R392"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R392"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.86, "by_frac": 0.70, "text": "Ile392", "color": "#334155"},
        {"tx": _proj_cropped(co1["R396"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R396"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.34, "by_frac": 0.89, "text": "Ser396", "color": "#334155"},
        {"tx": _proj_cropped(co1["R399"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R399"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.68, "by_frac": 0.89, "text": "Trp399-out", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co1["lig"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["lig"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.70, "text": "KL001", "color": "#0284C7"},
    ]
    ax_a.imshow(overlay_callouts_on_image(Image.fromarray(im1_c), callouts_a, lbl_scale=0.035)); ax_a.axis("off")
    ax_a.text(0.50, -0.02, r"CRY1 \texttt{7DLI} (\textit{Trp399-out}; electric-blue $W_{\mathrm{A1}}/W_{\mathrm{A2}}$)", transform=ax_a.transAxes, ha="center", va="top", fontsize=6.4)

    im2, v2, co2 = cry_scenes["f5_cry2"]
    w2, h2 = im2.shape[1], im2.shape[0]
    im2_c = im2[sy0:sy1, sx0:sx1]
    ax_b = fig.add_subplot(gs_top[0, 1]); panel_tag(ax_b, "b", x=-0.04, y=1.05)
    callouts_b = [
        {"tx": _proj_cropped(co2["WA1"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WA1"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.14, "text": "WA1", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co2["WA2"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WA2"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.38, "by_frac": 0.10, "text": "WA2", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co2["WC"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WC"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.62, "by_frac": 0.10, "text": "WC", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co2["WE"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WE"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.87, "by_frac": 0.16, "text": "WE", "color": PAL["xtal"]},
        {"tx": _proj_cropped(co2["R373"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R373"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.13, "by_frac": 0.44, "text": "His373", "color": "#334155"},
        {"tx": _proj_cropped(co2["R410"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R410"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.86, "by_frac": 0.70, "text": "Val410", "color": "#334155"},
        {"tx": _proj_cropped(co2["R414"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R414"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.34, "by_frac": 0.89, "text": "Ser414", "color": "#334155"},
        {"tx": _proj_cropped(co2["R417"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R417"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.68, "by_frac": 0.89, "text": "Trp417-in", "color": PAL["cry2"]},
        {"tx": _proj_cropped(co2["lig"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["lig"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.70, "text": "SHP656", "color": "#B45309"},
    ]
    ax_b.imshow(overlay_callouts_on_image(Image.fromarray(im2_c), callouts_b, lbl_scale=0.035)); ax_b.axis("off")
    ax_b.text(0.50, -0.02, r"CRY2 \texttt{7V8Z} (\textit{Trp417-in}; \texttt{SHP656} crowds $W_{\mathrm{A1}}$)", transform=ax_b.transAxes, ha="center", va="top", fontsize=6.4)

    # Panel c: Physical pocket cavity volume vs equilibrium GCMC pocket waters per isoform (replaces mesh identity)
    ax_c = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.18, y=1.08)
    c1_v = read_csv(PDB_DIR / "data/pdb_cry1_holo_volume_waters_8.csv")
    c2_v = read_csv(PDB_DIR / "data/pdb_cry2_holo_volume_waters_5.csv")
    v1 = np.array([float(r["pocket_cavity_volume_A3"]) for r in c1_v], dtype=float)
    w1 = np.array([float(r["gcmc_post_t0_mean_waters"]) for r in c1_v], dtype=float)
    v2 = np.array([float(r["pocket_cavity_volume_A3"]) for r in c2_v], dtype=float)
    w2 = np.array([float(r["gcmc_post_t0_mean_waters"]) for r in c2_v], dtype=float)
    rho1 = float(spearmanr(v1, w1)[0]); rho2 = float(spearmanr(v2, w2)[0])
    ax_c.scatter(v1, w1, s=30, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.45,
                 label=rf"CRY1 holo ($n=8$, $\rho={rho1:+.2f}$, unv.)", zorder=4)
    ax_c.scatter(v2, w2, s=32, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.45,
                 label=rf"CRY2 holo ($n=5$, $\rho={rho2:.2f}$, ref.)", zorder=4)
    s1, i1 = np.polyfit(v1, w1, 1); gx1 = np.linspace(v1.min() - 10, v1.max() + 10, 25)
    s2, i2 = np.polyfit(v2, w2, 1); gx2 = np.linspace(v2.min() - 10, v2.max() + 10, 25)
    ax_c.plot(gx1, s1 * gx1 + i1, ls="--", lw=1.05, color=PAL["cry1"])
    ax_c.plot(gx2, s2 * gx2 + i2, ls=":", lw=1.15, color=PAL["cry2"])
    v_offs = {"cry1_7dli": (6, 0.30), "cry1_7d1c": (-34, 0.45), "cry1_6kx5": (6, -0.65),
              "cry2_7ej9": (6, -0.60), "cry2_7v8y": (6, 0.35), "cry2_4mlp": (-30, 0.45)}
    for r in c1_v + c2_v:
        if r["structure_id"] in v_offs:
            dx, dy = v_offs[r["structure_id"]]
            col = PAL["cry1"] if r["isoform"] == "CRY1" else PAL["cry2"]
            ax_c.text(float(r["pocket_cavity_volume_A3"]) + dx, float(r["gcmc_post_t0_mean_waters"]) + dy,
                      r["structure_id"].split("_")[1].upper(), fontsize=4.8, color=col)
    ax_c.set_xlim(290.0, 595.0); ax_c.set_ylim(20.6, 30.8)
    ax_c.set_xlabel(r"Pocket cavity volume ($\mathrm{\AA}^3$)")
    ax_c.set_ylabel("GCMC pocket waters")
    ax_c.legend(frameon=False, loc="upper right", fontsize=5.0)

    # Panel d: Holo PDB water-recovery F1 (8 CRY1, 5 CRY2 vs matched random) WITH 3-COLOR LEGEND
    ax_d = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.18, y=1.08)
    def _f1_by_sid(rows):
        by_s: dict[str, list[dict[str, str]]] = {}
        for r in rows:
            by_s.setdefault(r["structure_id"], []).append(r)
        out = []
        for sid in sorted(by_s):
            rs = by_s[sid]
            tp = sum(1 for r in rs if int(r["predicted_gcmc"]) == 1 and int(r["truth_crystal"]) == 1)
            fp = sum(1 for r in rs if int(r["predicted_gcmc"]) == 1 and int(r["truth_crystal"]) == 0)
            fn = sum(1 for r in rs if int(r["predicted_gcmc"]) == 0 and int(r["truth_crystal"]) == 1)
            rtp = sum(1 for r in rs if int(r["random_perm_pred"]) == 1 and int(r["truth_crystal"]) == 1)
            rfp = sum(1 for r in rs if int(r["random_perm_pred"]) == 1 and int(r["truth_crystal"]) == 0)
            rfn = sum(1 for r in rs if int(r["random_perm_pred"]) == 0 and int(r["truth_crystal"]) == 1)
            f1 = (2 * tp / (2 * tp + fp + fn)) if (2 * tp + fp + fn) else 0.0
            rf1 = (2 * rtp / (2 * rtp + rfp + rfn)) if (2 * rtp + rfp + rfn) else 0.0
            out.append((sid, f1, rf1))
        return out
    f1_1 = _f1_by_sid(c1_cand); f1_2 = _f1_by_sid(c2_cand)
    all_f1 = f1_1 + f1_2; xd = np.arange(len(all_f1))
    cols = [PAL["cry1"]] * len(f1_1) + [PAL["cry2"]] * len(f1_2)
    ax_d.bar(xd - 0.16, [v[1] for v in all_f1], width=0.32, color=cols, edgecolor="#1E293B", lw=0.55)
    ax_d.bar(xd + 0.16, [v[2] for v in all_f1], width=0.32, color=PAL["dry"], edgecolor="#1E293B", lw=0.55)
    leg_d = [
        Patch(facecolor=PAL["cry1"], edgecolor="#1E293B", lw=0.55, label=r"CRY1 GCMC $F_1$ (8 PDBs)"),
        Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.55, label=r"CRY2 GCMC $F_1$ (5 PDBs)"),
        Patch(facecolor=PAL["dry"], edgecolor="#1E293B", lw=0.55, label="Random permutation"),
    ]
    ax_d.set_xticks(xd); ax_d.set_xticklabels([v[0].split("_")[1].upper() for v in all_f1], rotation=42, ha="right", fontsize=5.5)
    ax_d.set_ylim(0.0, 1.08); ax_d.set_ylabel(r"Crystal water recovery $F_1$")
    ax_d.legend(handles=leg_d, frameon=False, loc="upper left", fontsize=5.2)

    out_png = out_dir / "F7_pdb_cry1_cry2_volumes_f1_lowo_and_3d.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.95, bottom=0.09)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 7 Commentary: Deposited PDB CRY1 and CRY2 Hydration Networks, Cavity Volume vs GCMC Waters, and Water Recovery F1\n\n"
        "- **Panels a, b**: Enlarged co-aligned 3D pocket renders of `CRY1 7DLI` (`KL001`) and `CRY2 7V8Z` (`SHP656`) showing conserved electric-blue `WA1/WA2` anchors beside red labile entrance `WE` and gatekeeper residues.\n"
        f"- **Panel c**: Physical pocket cavity volume versus equilibrium GCMC pocket waters (`gcmc_post_t0_mean_waters`) replacing the arithmetic sub-volume identity (`CRY1 holo n=8, Spearman rho={rho1:+.2f}, unverifiable`; `CRY2 holo n=5, Spearman rho={rho2:.2f}, refuted`).\n"
        "- **Panel d**: Holo crystal water placement F1 across `8` CRY1 (blue) and `5` CRY2 (vermilion) PDBs versus matched random permutations (slate grey).",
    )


# ---------------------------------------------------------------------------
# Figure 8: CRY Site-Resolved GCI, 3D Network, Labile vs Conserved B-Factors & LORO
# ---------------------------------------------------------------------------

def draw_f8_cry_four_condition_gci_and_loro(
    out_dir: Path,
    cry_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 8 (2x2): (a) 44-window CRY1/CRY2 WA1/WA2/WC/WE GCI site stability labeled by water class,
    (b) Auto-cropped 3D pocket overlay of TH301 (7EJ9) vs SHP656 (7V8Z) labeling WA1, WA2, WC & labile WE,
    (c) Cross-crystal site occupancy vs normalized B-factor distinguishing anchors/conserved vs labile entrance waters,
    (d) MACE-POLAR-1M LORO key residue profile matched to water classes.
    """
    b1b2_c1 = read_csv(B1B2_DIR / "data/b1b2_cry1_6kx4_sites_24.csv")
    b1b2_c2 = read_csv(B1B2_DIR / "data/b1b2_cry2_sites_48.csv")
    c1_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv")
    c2_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
    lr1 = {r["residue_id"]: r for r in read_csv(PDB_DIR / "data/pdb_cry1_26_residues.csv")}
    lr2 = {r["residue_id"]: r for r in read_csv(PDB_DIR / "data/pdb_cry2_26_residues.csv")}

    fig = plt.figure(figsize=(183.0 / 25.4, 156.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.08, 0.94], hspace=0.38)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.02, 1.18], wspace=0.14)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[0.95, 1.25], wspace=0.30)

    # Panel a: 44-window B1+B2 GCI WA1, WA2, WC, WE stability labeled by water class
    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.18, y=1.06)
    hs_order = [
        ("WA1", r"$W_{\mathrm{A1}}$" "\n(Anchor)"),
        ("WA2", r"$W_{\mathrm{A2}}$" "\n(Anchor)"),
        ("WC", r"$W_{\mathrm{C}}$" "\n(Conserved)"),
        ("WE", r"$W_{\mathrm{E}}$" "\n(Labile)"),
    ]
    xd = np.arange(4); wb = 0.25
    m_c1 = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in b1b2_c1 if r["homologous_site"] == h])[0] for h, _ in hs_order]
    s_c1 = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in b1b2_c1 if r["homologous_site"] == h])[1] for h, _ in hs_order]
    m_c2a = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in b1b2_c2 if r["structure_id"] == "cry2_4i6e" and r["homologous_site"] == h])[0] for h, _ in hs_order]
    s_c2a = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in b1b2_c2 if r["structure_id"] == "cry2_4i6e" and r["homologous_site"] == h])[1] for h, _ in hs_order]
    m_c2h = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in b1b2_c2 if r["structure_id"] == "cry2_7ej9" and r["homologous_site"] == h])[0] for h, _ in hs_order]
    s_c2h = [mean_sd([float(r["dg_mbar_kcal_mol"]) for r in b1b2_c2 if r["structure_id"] == "cry2_7ej9" and r["homologous_site"] == h])[1] for h, _ in hs_order]
    ax_a.bar(xd - wb, m_c1, width=wb, color=PAL["cry1"], edgecolor="#1E293B", lw=0.6, yerr=s_c1, capsize=2.0, error_kw={"lw": 0.65}, label=r"CRY1 \texttt{6KX4} (apo)")
    ax_a.bar(xd, m_c2a, width=wb, color=PAL["dry"], edgecolor="#1E293B", lw=0.6, yerr=s_c2a, capsize=2.0, error_kw={"lw": 0.65}, label=r"CRY2 \texttt{4I6E} (apo)")
    ax_a.bar(xd + wb, m_c2h, width=wb, color=PAL["cry2"], edgecolor="#1E293B", lw=0.6, yerr=s_c2h, capsize=2.0, error_kw={"lw": 0.65}, label=r"CRY2 \texttt{7EJ9} (\texttt{TH301})")
    ax_a.set_xticks(xd); ax_a.set_xticklabels([l for _, l in hs_order], fontsize=6.1)
    ax_a.set_ylim(-31.5, 1.0); ax_a.set_ylabel(r"44-window GCI $\Delta G_{\mathrm{hyd}}$ (kcal/mol)")
    ax_a.legend(frameon=False, loc="lower right", fontsize=5.2)

    # Panel b: TH301 (7EJ9) vs SHP656 (7V8Z) 3D overlay highlighting WA1/WA2 anchors, WC conserved & WE labile entrance
    ax_b = fig.add_subplot(gs_top[0, 1]); panel_tag(ax_b, "b", x=-0.04, y=1.06)
    im8, v8, co8 = cry_scenes["f8_7ej9_vs_7v8z"]; w8, h8 = im8.shape[1], im8.shape[0]
    im8_c, x0_8, y0_8 = _crop_box_white(im8, pad=16)
    cs8 = [
        {"tx": _proj_cropped(co8["WA1"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WA1"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.16, "by_frac": 0.13, "text": "WA1 (Anchor, crowded)", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co8["WA2"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WA2"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.48, "by_frac": 0.10, "text": "WA2 (Anchor)", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co8["WC"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WC"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.77, "by_frac": 0.13, "text": "WC (Conserved)", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co8["WE"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WE"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.85, "by_frac": 0.36, "text": "WE (Labile entrance)", "color": PAL["xtal"]},
        {"tx": _proj_cropped(co8["R373"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["R373"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.14, "by_frac": 0.46, "text": "His373", "color": "#334155"},
        {"tx": _proj_cropped(co8["R417"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["R417"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.78, "by_frac": 0.89, "text": "Trp417", "color": PAL["cry2"]},
        {"tx": _proj_cropped(co8["TH301"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["TH301"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.16, "by_frac": 0.86, "text": "TH301", "color": PAL["spo"]},
        {"tx": _proj_cropped(co8["SHP656"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["SHP656"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.84, "by_frac": 0.62, "text": "SHP656", "color": "#B45309"},
    ]
    ax_b.imshow(overlay_callouts_on_image(Image.fromarray(im8_c), cs8, lbl_scale=0.034)); ax_b.axis("off")
    ax_b.text(0.50, -0.02, r"\texttt{SHP656} (\texttt{7V8Z}, gold) crowds $W_{\mathrm{A1}}$ vs \texttt{TH301} (\texttt{7EJ9}, blue); $W_{\mathrm{E}}$ near \textit{Trp417}", transform=ax_b.transAxes, ha="center", va="top", fontsize=6.0)

    # Panel c: Labile entrance vs conserved/anchor hydration sites (occupancy vs B_norm across consensus sites)
    ax_c = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.19, y=1.08)
    ax_c.scatter([float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 1],
                 [float(r["p_cryst"]) for r in c1_sites if int(r["non_labile"]) == 1],
                 s=26, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.4, label=r"CRY1 anchors/conserved", zorder=4)
    ax_c.scatter([float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 0],
                 [float(r["p_cryst"]) for r in c1_sites if int(r["non_labile"]) == 0],
                 s=22, marker="o", facecolor="none", edgecolor=PAL["cry1"], lw=0.9, label=r"CRY1 labile/entrance", zorder=3)
    ax_c.scatter([float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 1],
                 [float(r["p_cryst"]) for r in c2_sites if int(r["non_labile"]) == 1],
                 s=28, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.4, label=r"CRY2 anchors/conserved", zorder=5)
    ax_c.scatter([float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 0],
                 [float(r["p_cryst"]) for r in c2_sites if int(r["non_labile"]) == 0],
                 s=24, marker="s", facecolor="none", edgecolor=PAL["cry2"], lw=0.9, label=r"CRY2 labile/entrance", zorder=3)
    for r, lbl, dx, dy in [
        (c1_sites[0], r"CRY1 $W_{\mathrm{A1}}/W_{\mathrm{A2}}$", 0.10, -0.09),
        (next(x for x in c1_sites if x["site_id"] == "CRY1_W18"), r"CRY1 $W_{\mathrm{E}}$ (labile)", 0.12, -0.02),
        (next(x for x in c2_sites if x["site_id"] == "CRY2_W06"), r"CRY2 $W_{\mathrm{C}}$", 0.12, 0.04),
    ]:
        ax_c.annotate(lbl, (float(r["mean_b_norm"]), float(r["p_cryst"])),
                      xytext=(float(r["mean_b_norm"]) + dx, float(r["p_cryst"]) + dy),
                      fontsize=5.4, arrowprops=dict(arrowstyle="-", lw=0.5, color="#475569"))
    ax_c.set_xlim(0.7, 4.3); ax_c.set_ylim(-0.04, 1.15)
    ax_c.set_xlabel(r"Normalized crystal B-factor $\langle B_{\mathrm{norm}} \rangle$")
    ax_c.set_ylabel("Cross-crystal site occupancy fraction")
    ax_c.legend(frameon=False, loc="upper right", fontsize=5.1)

    # Panel d: 26-residue MACE-POLAR-1M LORO matched to water classes
    ax_d = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.15, y=1.08)
    hom_pairs = [
        ("ARG358", "ARG376", "Arg358/376\n(Core)"),
        ("SER396", "SER414", "Ser396/414\n($W_{\\mathrm{A1}}/W_{\\mathrm{A2}}$)"),
        ("TRP292", "TRP310", "Trp292/310\n(Core)"),
        ("HID355", "HID373", "His355/373\n($W_{\\mathrm{A1}}/W_{\\mathrm{C}}$)"),
        ("ILE392", "VAL410", "Ile392/Val410\n(Wall)"),
        ("TRP399", "TRP417", "Trp399/417\n($W_{\\mathrm{E}}$ lid)"),
    ]
    xc = np.arange(len(hom_pairs)); he = 0.34
    ax_d.axhline(0.0, ls="--", lw=0.75, color="#94A3B8")
    ax_d.bar(xc - he / 2, [float(lr1[c1]["mean_loro_mace_polar_kcal"]) for c1, _, _ in hom_pairs],
             yerr=[float(lr1[c1]["sd_loro_mace_polar_kcal"]) for c1, _, _ in hom_pairs],
             width=he, color=PAL["cry1"], edgecolor="#1E293B", lw=0.6, capsize=2.0, error_kw={"lw": 0.65}, label="CRY1 (PDB MACE-POLAR-1M)")
    ax_d.bar(xc + he / 2, [float(lr2[c2]["mean_loro_mace_polar_kcal"]) for _, c2, _ in hom_pairs],
             yerr=[float(lr2[c2]["sd_loro_mace_polar_kcal"]) for _, c2, _ in hom_pairs],
             width=he, color=PAL["cry2"], edgecolor="#1E293B", lw=0.6, capsize=2.0, error_kw={"lw": 0.65}, label="CRY2 (PDB MACE-POLAR-1M)")
    ax_d.set_xticks(xc); ax_d.set_xticklabels([l for _, _, l in hom_pairs], fontsize=4.8)
    ax_d.set_ylim(-16.0, 1.0); ax_d.set_ylabel(r"Residue $\Delta E_{\mathrm{LORO}}$ (kcal/mol)")
    ax_d.legend(frameon=False, loc="lower right", fontsize=5.4)

    out_png = out_dir / "F8_cry_four_condition_gci_and_loro.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.08)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 8 Commentary: Site-Resolved GCI Stability, 3D Anchor vs Entrance Architecture, Consensus B-Factor Profile, and Matched LORO Energetics\n\n"
        "- **Panel a**: `44`-window `B1+B2` active-boundary GCI free energies across `WA1/WA2` anchors, conserved `WC`, and labile entrance `WE` (`6KX4` inner minus `WE`: `-11.33 kcal/mol`).\n"
        "- **Panel b**: Auto-cropped `3D` overlay inside `CRY2` showing `SHP656` (`7V8Z`) crowding `WA1` anchor beside `WA2`, `WC`, and labile entrance `WE` near `Trp417`.\n"
        "- **Panel c**: Cross-crystal consensus occupancy versus normalized B-factor distinguishing conserved anchors (`WA1, WA2, WC`) from labile entrance/displaceable waters (`WE` and outer cleft).\n"
        "- **Panel d**: `MACE-POLAR-1M` leave-one-residue-out (`LORO`) pocket comparison matching key side chains directly to `WA1/WA2`, `WC`, and `WE` water classes.",
    )


# ---------------------------------------------------------------------------
# Figure 9: Clean Quantitative Holo Displacement, ITbM Mechanism Map & Crystal Similarity
# ---------------------------------------------------------------------------

def draw_f9_itbm_mechanism_space_and_crystal_similarity(out_dir: Path) -> None:
    """Fig. 9 (Clean replacement of messy 9a and chessboard 9c):
    (a) Holo-onto-apo crystal modulator water displacement across all 13 holo PDBs (0 WA1/WA2 vs labile entrance waters),
    (b) Clean linear-axis mechanism map (ProLIF IFP vs Hydrated stabilization gain) across nominated CRY1, CRY2, and Dual Pareto leads,
    (c) Experimental crystal modulator IFP and 3D shape similarity vs 100 A shifted control.
    """
    disp_rows = read_csv(PDB_DIR / "data/pdb_holo_vs_apo_water_displacement.csv")
    c1_t10 = read_csv(PDB_DIR / "data/pdb_cry1_three_top10_lists.csv")
    c2_t10 = read_csv(PDB_DIR / "data/pdb_cry2_three_top10_lists.csv")
    dual10 = read_csv(PDB_DIR / "data/pdb_dual_isoform_minimax_pareto_shortlist.csv")
    sim_c1 = read_csv(PDB_DIR / "data/pdb_cry1_leads_vs_crystal_modulators.csv")
    sim_c2 = read_csv(PDB_DIR / "data/pdb_cry2_leads_vs_crystal_modulators.csv")

    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(183.0 / 25.4, 72.0 / 25.4), dpi=300,
                                           gridspec_kw={"width_ratios": [1.05, 1.18, 0.92], "wspace": 0.36})
    for ax, tl in [(ax_a, "a"), (ax_b, "b"), (ax_c, "c")]:
        clean_ax(ax); panel_tag(ax, tl, x=(-0.26 if tl == "b" else -0.20), y=1.10)

    # Panel a: Holo-onto-apo crystal modulator displacement per deposited holo crystal (0 WA1/WA2 vs apo-labile)
    by_holo: dict[str, dict[str, Any]] = {}
    for r in disp_rows:
        if r["apo_structure_id"] == "cry2_4i6e":
            continue  # 4I6E has 0 pocket crystal waters; CRY2 apo crystal ref is 7D0N
        sid = r["holo_structure_id"]
        entry = by_holo.setdefault(sid, {"iso": r["isoform"], "lbl": f"{sid.split('_')[1].upper()} {r['holo_ligand']}", "wa": [], "lab": []})
        entry["wa"].append(float(r["n_displaced_wa1_wa2_1p8A"]))
        entry["lab"].append(float(r["n_displaced_apo_labile_1p8A"]))
    h_ord = sorted(by_holo.items(), key=lambda kv: (0 if kv[1]["iso"] == "CRY1" else 1, kv[0]))
    xh = np.arange(len(h_ord))
    lab_m = [float(np.mean(v["lab"])) for _, v in h_ord]
    wa_m = [float(np.mean(v["wa"])) for _, v in h_ord]
    cols_h = [PAL["cry1"] if v["iso"] == "CRY1" else PAL["cry2"] for _, v in h_ord]
    ax_a.bar(xh, lab_m, width=0.58, color=cols_h, edgecolor="#1E293B", lw=0.55)
    ax_a.plot(xh, wa_m, "o--", color="#0F172A", markersize=3.2, lw=0.9, label=r"Displaced $W_{\mathrm{A1}}/W_{\mathrm{A2}}$ (= 0)")
    leg_a = [
        Patch(facecolor=PAL["cry1"], edgecolor="#1E293B", lw=0.55, label="CRY1 labile displaced"),
        Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.55, label=r"CRY2 labile (\texttt{7D0N})"),
        Line2D([0], [0], color="#0F172A", marker="o", ms=3.2, ls="--", lw=0.9, label=r"$W_{\mathrm{A1}}/W_{\mathrm{A2}}$ (= 0 across 13)"),
    ]
    ax_a.set_xticks(xh); ax_a.set_xticklabels([v["lbl"] for _, v in h_ord], rotation=52, ha="right", fontsize=4.5)
    ax_a.set_ylim(-0.3, 7.6); ax_a.set_ylabel(r"Displaced waters ($1.8\ \mathrm{\AA}$)")
    ax_a.legend(handles=leg_a, frameon=False, loc="upper right", fontsize=4.6)

    # Panel b: Clean linear-axis mechanism map of top nominated ITbM leads (zero symlog clutter)
    kind_style = [
        ("network", "Network stabilizers", PAL["spo"], "s"),
        ("prolif_mimic", "IFP mimics", PAL["cry1"], "o"),
        ("labile_replacement", "Labile replacers", PAL["cry2"], "^"),
    ]
    seen_ids = {}
    for row in c1_t10 + c2_t10:
        seen_ids[(row["compound_id"], row["list_kind"])] = (
            float(row["prolif_ifp_tanimoto"]),
            float(row["hydrated_vs_dry_gain_kcal"]),
        )
    for lk, lbl, col, mk in kind_style:
        pts = [xy for (cid, k), xy in seen_ids.items() if k == lk]
        ax_b.scatter([p[0] for p in pts], [p[1] for p in pts], s=22, marker=mk, facecolor=col, edgecolor="white", lw=0.35, alpha=0.88, label=lbl, zorder=3)
    ax_b.scatter([max(float(r["cry1_prolif_ifp_tanimoto"]), float(r["cry2_prolif_ifp_tanimoto"])) for r in dual10],
                 [max(float(r["cry1_hydrated_gain_kcal"]), float(r["cry2_hydrated_gain_kcal"])) for r in dual10],
                 s=26, marker="D", facecolor=PAL["gold"], edgecolor="#1E293B", lw=0.45, label="Dual Pareto (top 10)", zorder=4)
    ax_b.axhline(0.0, ls=":", lw=0.75, color="#94A3B8")
    callouts_9b = [
        ("ITBM-05169 (+43.2)", 0.375, 43.153, (8, -2)),
        ("ITBM-12687 (+35.2)", 0.364, 35.163, (8, -2)),
        ("ITBM-07761 (+0.60)", 0.667, 0.600, (-56, 12)),
        ("ITBM-06939 (-5.65)", 0.650, -5.650, (-72, -1)),
        ("ITBM-31109 (+0.60)", 0.261, 0.600, (-34, -20)),
        ("ITBM-13188 (unsim.)", 0.438, 1.992, (-18, 28)),
    ]
    for txt, px, py, off in callouts_9b:
        ax_b.annotate(txt, (px, py), xytext=off, textcoords="offset points", fontsize=4.8, color=PAL["ink"],
                      arrowprops=dict(arrowstyle="-", lw=0.45, color="#64748B"))
    ax_b.set_xlim(0.06, 0.72); ax_b.set_ylim(-9.5, 51.0)
    ax_b.set_xlabel(r"ProLIF IFP Tanimoto vs crystal")
    ax_b.set_ylabel(r"Hydrated stabilization gain (kcal/mol)")
    ax_b.legend(frameon=False, loc="upper left", fontsize=4.6)

    # Panel c: Paired ProLIF IFP & 3D shape similarity vs 100 A shifted null
    c1_ifp = [float(r["prolif_ifp_tanimoto"]) for r in sim_c1]
    c2_ifp = [float(r["prolif_ifp_tanimoto"]) for r in sim_c2]
    c1_shp = [float(r["shape_3d_overlap"]) for r in sim_c1]
    c2_shp = [float(r["shape_3d_overlap"]) for r in sim_c2]
    c1_sft = [float(r["shifted_ifp_tanimoto"]) for r in sim_c1]
    xs = np.arange(5)
    ax_c.bar(xs, [mean_sd(c1_ifp)[0], mean_sd(c2_ifp)[0], mean_sd(c1_shp)[0], mean_sd(c2_shp)[0], mean_sd(c1_sft)[0]],
             yerr=[mean_sd(c1_ifp)[1], mean_sd(c2_ifp)[1], mean_sd(c1_shp)[1], mean_sd(c2_shp)[1], mean_sd(c1_sft)[1]],
             width=0.52, color=[PAL["cry1"], PAL["cry2"], PAL["sky"], PAL["gold"], PAL["dry"]], edgecolor="#1E293B", lw=0.65, capsize=2.2)
    ax_c.set_xticks(xs); ax_c.set_xticklabels(["CRY1\nIFP", "CRY2\nIFP", "CRY1\n3D shp", "CRY2\n3D shp", "100 A\nshift"], fontsize=5.2)
    ax_c.set_ylim(0.0, 0.62); ax_c.set_ylabel("Tanimoto similarity vs crystal")

    out_png = out_dir / "F9_itbm_mechanism_space_and_crystal_similarity.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.28)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 9 Commentary: Holo Crystal Water Displacement, Linear ITbM Mechanism Separation, and Modulator Similarity\n\n"
        "- **Panel a**: Across all `13` holo PDB crystal complexes (`8` CRY1 onto `6KX4/7D0M`, `5` CRY2 onto `7D0N`), modulators preserve `WA1` and `WA2` (`0` displaced) while displacing `2` to `6` apo-labile entrance waters (`1.8 A`).\n"
        "- **Panel b**: Linear-axis mechanism map of strict 18-PDB multi-mechanism prospective `ITbM` nominations (`ProLIF` crystal IFP vs hydrated stabilization gain; `ITBM-06939` shows `-5.65 kcal/mol`, `ITBM-13188` is unsimulated Pareto rank 1).\n"
        "- **Panel c**: Paired `ProLIF` IFP (`0.382` CRY1, `0.395` CRY2) and 3D voxel shape similarity (`0.305`, `0.371`) relative to shifted `100 A` negative controls (`0.000`).",
    )


# ---------------------------------------------------------------------------
# Figure 10: Restored old Fig. 8 Style 3D Lead Overlays + Large 2D Lead Gallery
# ---------------------------------------------------------------------------

def draw_f10_selected_leads_3d_overlays_and_2d_gallery(
    out_dir: Path,
    cry_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 10: (a, b) Co-aligned 3D pocket renders of nominated dual leads vs crystal modulators
    (CRY1 7DLI + ITBM_14823 vs KL001; CRY2 7V8Z + ITBM_00155 vs SHP656),
    (c) High-DPI 2D chemical structures of top mechanism-specific & dual leads alongside KL001 and SHP656.
    """
    smiles_map = load_smiles_map()
    m_7dli = Chem.SDMolSupplier(str(VER / "structures/cry1_7dli/inputs/ligand_pH7.sdf"), removeHs=False)[0]
    m_7v8z = Chem.SDMolSupplier(str(VER / "structures/cry2_7v8z/inputs/ligand_pH7.sdf"), removeHs=False)[0]

    fig = plt.figure(figsize=(183.0 / 25.4, 174.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[1.12, 0.86, 0.86], hspace=0.36)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.08)
    gs_r1 = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[1], wspace=0.12)
    gs_r2 = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[2], wspace=0.12)

    for ci, (skey, tag_l, lcid, xname, ccol, cap) in enumerate([
        ("f10_cry1", "a", "ITBM_14823", "KL001", PAL["spo"], r"Legacy 27.5 ns MD (\texttt{7DLI}): \texttt{ITBM\_14823} vs \texttt{KL001}"),
        ("f10_cry2", "b", "ITBM_00155", "SHP656", "#0284C7", r"Legacy 27.5 ns MD (\texttt{7V8Z}): \texttt{ITBM\_00155} vs \texttt{SHP656}"),
    ]):
        im, v, co = cry_scenes[skey]; hh, ww = im.shape[:2]
        ax3 = fig.add_subplot(gs_top[0, ci]); panel_tag(ax3, tag_l, x=-0.04, y=1.05)
        cs = [
            {"tx": project_3d_to_pixel(co["WA1"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WA1"], v, ww, hh)[1], "bx_frac": 0.14, "by_frac": 0.14, "text": "WA1", "color": PAL["gcmc"]},
            {"tx": project_3d_to_pixel(co["WA2"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WA2"], v, ww, hh)[1], "bx_frac": 0.38, "by_frac": 0.10, "text": "WA2", "color": PAL["gcmc"]},
            {"tx": project_3d_to_pixel(co["WC"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WC"], v, ww, hh)[1], "bx_frac": 0.62, "by_frac": 0.10, "text": "WC", "color": PAL["cry1"]},
            {"tx": project_3d_to_pixel(co["WE"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WE"], v, ww, hh)[1], "bx_frac": 0.87, "by_frac": 0.16, "text": "WE", "color": PAL["xtal"]},
            {"tx": project_3d_to_pixel(co["lig"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["lig"], v, ww, hh)[1], "bx_frac": 0.15, "by_frac": 0.72, "text": lcid, "color": ccol},
            {"tx": project_3d_to_pixel(co[xname], v, ww, hh)[0], "ty": project_3d_to_pixel(co[xname], v, ww, hh)[1], "bx_frac": 0.84, "by_frac": 0.74, "text": xname, "color": "#475569"},
        ]
        ax3.imshow(overlay_callouts_on_image(Image.fromarray(im), cs, lbl_scale=0.031)); ax3.axis("off")
        ax3.text(0.50, -0.02, cap, transform=ax3.transAxes, ha="center", va="top", fontsize=6.2)

    row1 = [
        (m_7dli, None, r"\textbf{CRY1 Ref}: \texttt{KL001}", "PDB 7DLI", "#334155"),
        (None, "ITBM_05169", r"\textbf{18-PDB Net}: \texttt{05169}", "+43.15 kcal", PAL["cry1"]),
        (None, "ITBM_07761", r"\textbf{18-PDB IFP}: \texttt{07761}", "IFP 0.67 (+0.60)", PAL["cry1"]),
        (None, "ITBM_31109", r"\textbf{18-PDB Lab.}: \texttt{31109}", "8 labile wat", PAL["cry1"]),
        (None, "ITBM_13188", r"\textbf{Pareto \#1}: \texttt{13188}", "unsimulated", PAL["gold"]),
    ]
    row2 = [
        (m_7v8z, None, r"\textbf{CRY2 Ref}: \texttt{SHP656}", "PDB 7V8Z", "#334155"),
        (None, "ITBM_12687", r"\textbf{18-PDB Net}: \texttt{12687}", "+35.16 kcal", PAL["cry2"]),
        (None, "ITBM_06939", r"\textbf{18-PDB IFP}: \texttt{06939}", r"IFP 0.65 ($-5.65$)", PAL["cry2"]),
        (None, "ITBM_12395", r"\textbf{Pareto \#2}: \texttt{12395}", "unsimulated", PAL["gold"]),
        (None, "ITBM_14823", r"\textbf{Legacy MD}: \texttt{14823}", "27.5 ns probe", PAL["spo"]),
    ]
    for rgrid, plist, rtag in [(gs_r1, row1, "c"), (gs_r2, row2, None)]:
        for mi, (mol_obj, cid, ttl, sub, col_hex) in enumerate(plist):
            axm = fig.add_subplot(rgrid[0, mi])
            if rtag and mi == 0:
                panel_tag(axm, rtag, x=-0.12, y=1.18)
            img2d = rdkit_mol_image(mol=mol_obj, width=640, height=400, bond_lw=2.6, padding=0.05) if mol_obj is not None else rdkit_mol_image(smiles_map[cid], width=640, height=400, bond_lw=2.6, padding=0.05)
            axm.imshow(img2d); axm.set_xticks([]); axm.set_yticks([])
            for sp in axm.spines.values():
                sp.set_visible(True); sp.set_edgecolor(col_hex); sp.set_linewidth(0.9)
            axm.set_title(ttl, fontsize=5.2, pad=2)
            axm.text(0.50, -0.05, sub, transform=axm.transAxes, ha="center", va="top", fontsize=5.0)

    out_png = out_dir / "F10_selected_leads_3d_overlays_and_2d_gallery.png"
    fig.subplots_adjust(left=0.04, right=0.985, top=0.955, bottom=0.045)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 10 Commentary: Multi-Mechanism Prospective Candidate Gallery and Legacy 27.5 ns MD Overlays\n\n"
        "- **Panels a, b**: Co-aligned `3D` overlays of the legacy `27.5 ns` MD probes inside `CRY1 7DLI` (`ITBM_14823` vs `KL001`) and `CRY2 7V8Z` (`ITBM_00155` vs `SHP656`).\n"
        "- **Panel c**: `2D` chemical gallery separating strict unsimulated `18`-PDB nominations (`ITBM-05169`, `ITBM-07761`, `ITBM-31109`, `ITBM-12687`, `ITBM-06939` with `-5.65 kcal/mol` gain, and unsimulated Pareto ranks 1 and 2 `ITBM-13188`, `ITBM-12395`) from the legacy `27.5 ns` MD probe (`ITBM-14823`).",
    )


# ---------------------------------------------------------------------------
# Figure 11: Explicit-Water Trajectories, Steric Packing & 8-PDB BEDROC20
# ---------------------------------------------------------------------------

def draw_f11_md_trajectories_packing_and_bedroc(out_dir: Path) -> None:
    """Fig. 11 (100% PDB-only): (a, b) Raw ligand_heavy_rmsd_A vs ProLIF retention across 58 PDB runs,
    (c) Arm B 5 ns SPO-minus-Dry ProLIF retention with exact zero-crossing 95% CIs,
    (d) 3D packing fraction f_pack vs 18 PDB crystal ligands,
    (e) 8-PDB CRY1 BEDROC20 including pos_heavy_atoms (0.942) and shuffled control (0.107).
    """
    tc1 = read_csv(PDB_DIR / "data/pdb_traj_cry1_30.csv")
    tc2 = read_csv(PDB_DIR / "data/pdb_traj_cry2_28.csv")
    pdb18 = read_csv(PDB_DIR / "data/pdb_only_structures_18.csv")
    c1_top = read_csv(PDB_DIR / "data/pdb_cry1_three_top10_lists.csv")[:10]
    bed8 = read_csv(PDB_DIR / "data/pdb_cry1_8crystal_per_structure_benchmark.csv")
    pdb_claims = {
        r["id"]: r
        for r in json.loads((PDB_DIR / "results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }

    fig = plt.figure(figsize=(183.0 / 25.4, 122.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.02, 1.00], hspace=0.40)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.05, 1.05, 0.80], wspace=0.33)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[0.92, 1.20], wspace=0.32)

    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.22, y=1.09)
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.22, y=1.09)
    ax_c = fig.add_subplot(gs_top[0, 2]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.25, y=1.09)
    ax_d = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.20, y=1.09)
    ax_e = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.16, y=1.09)

    styles = [
        ("arm_a_spo_gcmc_md", "spo_gcmc", r"Arm A SPO+MD (5 ns)", PAL["spo"], "o"),
        ("arm_b_explicit_md", "spo_hydrated", r"Arm B SPO (5 ns)", PAL["cry1"], "s"),
        ("arm_b_explicit_md", "dry_emptied", r"Arm B Dry (5 ns)", PAL["cry2"], "^"),
        ("itbm_27p5ns_gcmc_md", "gcmc_27p5ns", r"Legacy 27.5 ns MD", PAL["polar"], "D"),
    ]
    for ax, rows, iso_lbl in [(ax_a, tc1, "CRY1"), (ax_b, tc2, "CRY2")]:
        raw_vals = [float(r["ligand_heavy_rmsd_A"]) for r in rows]
        raw_mean = float(np.mean(raw_vals))
        ax.axvline(raw_mean, ls="--", lw=0.85, color="#475569")
        for arm, hstate, lbl, col, mk in styles:
            sub = [r for r in rows if r["arm"] == arm and r["hydration_state"] == hstate]
            if not sub:
                continue
            ax.scatter([float(r["ligand_heavy_rmsd_A"]) for r in sub],
                       [float(r["prolif_retention_vs_t0"]) for r in sub],
                       s=21, marker=mk, facecolor=col, edgecolor="white", lw=0.35, label=lbl)
        if iso_lbl == "CRY1":
            m27 = float(np.mean([float(r["ligand_heavy_rmsd_A"]) for r in rows if r["arm"] == "itbm_27p5ns_gcmc_md"]))
            ax.axvline(m27, ls=":", lw=0.85, color=PAL["polar"])
            ax.text(m27 + 0.12, 0.48, rf"27.5 ns: {m27:.2f} \AA", fontsize=4.6, color=PAL["polar"], rotation=90, va="center")
            ax.text(raw_mean + 0.12, 0.66, rf"{iso_lbl} mean {raw_mean:.2f} \AA", fontsize=4.6, color="#334155", va="top")
        else:
            ax.text(raw_mean + 0.16, 0.08, rf"{iso_lbl} mean {raw_mean:.2f} \AA", fontsize=4.6, color="#334155", va="bottom")
        ax.set_xlabel(r"Raw ligand heavy-atom RMSD (\AA)")
        ax.set_ylabel(r"ProLIF contact retention")
        ax.set_xlim(0.4, 8.1); ax.set_ylim(-0.02, 0.72)
        if iso_lbl == "CRY2":
            ax.legend(frameon=False, loc="upper right", fontsize=4.7, handletextpad=0.25)

    # Panel c: Arm B 5 ns SPO minus Dry ProLIF with exact zero-crossing 95% CIs
    ab1 = pdb_claims["TRAJ_ARMB_CRY1_P1_spo_vs_dry_prolif_retention"]
    ab2 = pdb_claims["TRAJ_ARMB_CRY2_P1_spo_vs_dry_prolif_retention"]
    ax_c.axhline(0.0, ls="--", lw=0.8, color="#64748B")
    for xi, (rec, col, lbl) in enumerate([(ab1, PAL["cry1"], "CRY1\n(n=6)"), (ab2, PAL["cry2"], "CRY2\n(n=6)")]):
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax_c.bar([xi], [est], width=0.46, color=col, alpha=0.80, edgecolor="#1E293B", lw=0.65)
        ax_c.errorbar([xi], [est], yerr=[[est - lo_c], [hi_c - est]], fmt="none", ecolor="#0F172A", elinewidth=1.0, capsize=3.0, zorder=5)
        tx = xi + 0.08 if xi == 0 else xi
        ax_c.text(tx, hi_c + 0.015, rf"[{lo_c:+.3f}, {hi_c:+.3f}]", ha="center", va="bottom", fontsize=4.0, color="#1E293B")
    ax_c.set_xticks([0, 1]); ax_c.set_xticklabels(["CRY1\n(n=6)", "CRY2\n(n=6)"], fontsize=5.8)
    ax_c.set_xlim(-0.56, 1.56)
    ax_c.set_ylim(-0.11, 0.25)
    ax_c.set_ylabel(r"Arm B SPO $-$ Dry ProLIF")

    # Panel d: 3D pocket packing fraction f_pack
    nat_c1 = [float(r["packing_fraction"]) for r in pdb18 if r["isoform"] == "CRY1" and r["state"] == "holo"]
    nat_c2 = [float(r["packing_fraction"]) for r in pdb18 if r["isoform"] == "CRY2" and r["state"] == "holo"]
    lead_c1 = [float(r["packing_fraction"]) for r in c1_top]
    ax_d.axvline(0.85, ls="--", lw=0.85, color=PAL["xtal"], label=r"$f_{\mathrm{pack}} = 0.85$")
    ax_d.scatter(lead_c1, np.random.default_rng(7).normal(2.0, 0.06, len(lead_c1)), s=24, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.35, label="18-PDB leads")
    ax_d.scatter(nat_c1, np.random.default_rng(11).normal(1.0, 0.06, len(nat_c1)), s=26, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label="CRY1 PDBs (8)")
    ax_d.scatter(nat_c2, np.random.default_rng(13).normal(0.0, 0.06, len(nat_c2)), s=26, marker="^", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label="CRY2 PDBs (5)")
    ax_d.set_yticks([0.0, 1.0, 2.0]); ax_d.set_yticklabels(["CRY2 PDBs", "CRY1 PDBs", "ITbM leads"], fontsize=5.6)
    ax_d.set_xlim(0.48, 1.05); ax_d.set_ylim(-0.55, 3.25)
    ax_d.set_xlabel(r"3D pocket packing fraction $f_{\mathrm{pack}}$")
    ax_d.legend(frameon=False, loc="upper left", ncol=2, fontsize=4.8)

    # Panel e: 8-PDB CRY1 BEDROC20 size-confound disclosure (exact claim estimates + 95% CIs)
    bed_specs = [
        ("PDB_BENCH8_STD2_neg_heavy_bedroc20", "Size\n($-$heavy)", PAL["dry"]),
        ("PDB_BENCH8_RC1_cluster_shuffled_bedroc20_CONTROL", "Shuffled\ncontrol", "#94A3B8"),
        ("PDB_BENCH8_P1_hydrated_gain_bedroc20", "Hydrated\nGCI gain", PAL["spo"]),
        ("PDB_BENCH8_STD1_dry_docking_bedroc20", "Dry GNINA\nCNN", PAL["cry1"]),
        ("PDB_BENCH8_STD3_pos_heavy_bedroc20", "Heavy atoms\n($+$large 1st)", PAL["gold"]),
    ]
    xe = np.arange(len(bed_specs))
    for i, (cid, _, col) in enumerate(bed_specs):
        rec = pdb_claims[cid]
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax_e.bar([i], [est], width=0.56, color=col, edgecolor="#1E293B", lw=0.65)
        ax_e.errorbar([i], [est], yerr=[[max(0.0, est - lo_c)], [max(0.0, hi_c - est)]],
                      fmt="none", ecolor="#0F172A", elinewidth=0.95, capsize=2.4, zorder=5)
        ax_e.text(i, max(hi_c, est) + 0.025, f"{est:.3f}", ha="center", va="bottom", fontsize=5.1, color="#0F172A")
    ax_e.axhline(float(pdb_claims["PDB_BENCH8_P1_hydrated_gain_bedroc20"]["random_expectation"]), ls=":", lw=0.8, color="#475569")
    ax_e.set_xticks(xe); ax_e.set_xticklabels([s[1] for s in bed_specs], fontsize=5.4)
    ax_e.set_ylim(0.0, 1.14); ax_e.set_ylabel(r"8-PDB CRY1 $\mathrm{BEDROC}_{\alpha=20}$")

    out_png = out_dir / "F11_md_trajectories_packing_and_bedroc.png"
    fig.subplots_adjust(left=0.108, right=0.985, top=0.94, bottom=0.10)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    c1_raw_m = float(np.mean([float(r["ligand_heavy_rmsd_A"]) for r in tc1]))
    c2_raw_m = float(np.mean([float(r["ligand_heavy_rmsd_A"]) for r in tc2]))
    c1_27_m = float(np.mean([float(r["ligand_heavy_rmsd_A"]) for r in tc1 if r["arm"] == "itbm_27p5ns_gcmc_md"]))
    write_sidecar(
        out_png,
        "# Figure 11 Commentary: Raw Ligand RMSD Trajectories, Zero-Crossing Arm B CIs, Packing, and Size-Confounded BEDROC20\n\n"
        f"- **Panels a, b**: Raw `ligand_heavy_rmsd_A` (distinct from `perm_minus_lig_rmsd_A`) versus `ProLIF` contact retention across `58` PDB trajectories (`CRY1` mean `{c1_raw_m:.2f} A`, legacy `27.5 ns` mean `{c1_27_m:.2f} A`; `CRY2` mean `{c2_raw_m:.2f} A`).\n"
        f"- **Panel c**: Paired Arm B `5 ns` `SPO minus Dry` `ProLIF` retention with exact `95%` CIs crossing zero (`CRY1` `{float(ab1['estimate']):+.3f} [{float(ab1['ci_lo']):+.3f}, {float(ab1['ci_hi']):+.3f}]`; `CRY2` `{float(ab2['estimate']):+.3f} [{float(ab2['ci_lo']):+.3f}, {float(ab2['ci_hi']):+.3f}]`).\n"
        "- **Panel d**: Compact `0.85`-capped `18`-PDB `ITbM` nominations versus larger native holo crystal ligands across `8` CRY1 and `5` CRY2 PDBs.\n"
        "- **Panel e**: Retrospective `8`-PDB `CRY1` `BEDROC20` showing positive heavy-atom count (`0.942`, large-first) beating dry GNINA CNN (`0.620`) in `8/8` crystals (`-0.322`, refuted), while hydrated GCI gain (`0.109`) matches cluster-shuffled control (`0.107`).",
    )


# ---------------------------------------------------------------------------
# Hsp90 4-Regime Standalone Figure + Packet (keep for zip bundle verification!)
# ---------------------------------------------------------------------------

def draw_standalone_hsp90_4regime_and_packet(
    out_dir: Path,
    hsp_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    lig_rows = sorted(
        read_csv(EXP / "gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv"),
        key=lambda r: (int(r["is_bicyclic"]), int(r["ligand"].split("_")[1])),
    )
    pair_rows = read_csv(EXP / "gcmc_occupancy_and_gci_atlas/data/s0_hsp90_site_pairs.csv")
    fig = plt.figure(figsize=(183.0 / 25.4, 178.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[0.78, 1.0, 1.0], hspace=0.24)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.42, 1.0], wspace=0.30)
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.08)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.08)

    ax1 = fig.add_subplot(gs_top[0, 0]); clean_ax(ax1); panel_tag(ax1, "a", x=-0.14, y=1.08)
    x_idx = np.arange(len(lig_rows), dtype=float)
    for s_lbl, mc, sdc, col, mk, dx in [
        ("W902", "pocc_w902_mean", "pocc_w902_sd", PAL["cry2"], "o", -0.18),
        ("W901", "pocc_w901_mean", "pocc_w901_sd", PAL["gold"], "^", -0.06),
        ("W903", "pocc_w903_mean", "pocc_w903_sd", PAL["cry1"], "s", 0.06),
        ("HOH A6", "pocc_hoh_a6_mean", "pocc_hoh_a6_sd", PAL["spo"], "D", 0.18),
    ]:
        ms = np.array([float(r[mc]) for r in lig_rows], dtype=float)
        sds = np.array([float(r[sdc]) for r in lig_rows], dtype=float)
        ax1.errorbar(x_idx + dx, ms, yerr=[np.minimum(ms, sds), np.minimum(1.0 - ms, sds)],
                     fmt=mk, color=col, markersize=3.2, elinewidth=0.6, capsize=1.3, label=s_lbl)
    ax1.set_xticks(x_idx); ax1.set_xticklabels([r["ligand"].replace("cmpd_", "C") for r in lig_rows], fontsize=5.3)
    ax1.set_xlabel("Hsp90 congeneric ligand"); ax1.set_ylabel("GCMC water occupancy")
    ax1.legend(frameon=False, loc="center", bbox_to_anchor=(0.45, 0.56), ncol=2, fontsize=5.3)

    ax2 = fig.add_subplot(gs_top[0, 1]); clean_ax(ax2); panel_tag(ax2, "b", x=-0.20, y=1.08)
    for s_lbl, col, mk in [("W902", PAL["cry2"], "o"), ("W901", PAL["gold"], "^"), ("W903", PAL["cry1"], "s"), ("HOH_A6", PAL["spo"], "D")]:
        sub = [r for r in pair_rows if r["site_id"] == s_lbl]
        sx = np.array([float(r["steric_dist_A"]) for r in sub], dtype=float)
        sy = np.array([float(r["pocc_1p4a"]) for r in sub], dtype=float)
        ax2.scatter(sx, sy, marker=mk, color=col, s=18, alpha=0.9, label=s_lbl.replace("_", " "))
    ax2.axvline(2.0, color=PAL["dry"], ls="--", lw=0.7)
    ax2.set_xlabel(r"Ligand-to-site clearance (\AA)"); ax2.set_ylabel("GCMC water occupancy")

    for sp_ax, skey, tag_l, cap in [
        (fig.add_subplot(gs_mid[0, 0]), "s_r1_c7", "c", r"Regime I (\texttt{C7}): intact 4-water network"),
        (fig.add_subplot(gs_mid[0, 1]), "s_r2_c9_c12", "d", r"Regime II (\texttt{C9}/\texttt{C12}): \textit{W902} displaced"),
        (fig.add_subplot(gs_bot[0, 0]), "s_r3_c16", "e", r"Regime III (\texttt{C16}): \textit{W901} replaced"),
        (fig.add_subplot(gs_bot[0, 1]), "s_r4_c17", "f", r"Regime IV (\texttt{C17}): \textit{W903} expelled, \textit{HOH A6} intact"),
    ]:
        im, vh, coh = hsp_scenes[skey]
        w, h = im.shape[1], im.shape[0]
        c_list = [
            {"tx": project_3d_to_pixel(coh["W902"], vh, w, h)[0], "ty": project_3d_to_pixel(coh["W902"], vh, w, h)[1], "bx_frac": 0.16, "by_frac": 0.14, "text": "W902", "color": PAL["cry2"]},
            {"tx": project_3d_to_pixel(coh["W901"], vh, w, h)[0], "ty": project_3d_to_pixel(coh["W901"], vh, w, h)[1], "bx_frac": 0.52, "by_frac": 0.10, "text": "W901", "color": PAL["gold"]},
            {"tx": project_3d_to_pixel(coh["W903"], vh, w, h)[0], "ty": project_3d_to_pixel(coh["W903"], vh, w, h)[1], "bx_frac": 0.85, "by_frac": 0.15, "text": "W903", "color": PAL["cry1"]},
            {"tx": project_3d_to_pixel(coh["HOHA6"], vh, w, h)[0], "ty": project_3d_to_pixel(coh["HOHA6"], vh, w, h)[1], "bx_frac": 0.16, "by_frac": 0.84, "text": "HOH A6", "color": PAL["spo"]},
        ]
        panel_tag(sp_ax, tag_l, x=-0.04, y=1.05)
        sp_ax.imshow(overlay_callouts_on_image(Image.fromarray(im), c_list, lbl_scale=0.029))
        sp_ax.axis("off")
        sp_ax.text(0.50, -0.02, cap, transform=sp_ax.transAxes, ha="center", va="top", fontsize=6.5)

    out_png = out_dir / "hsp90_3rlp_4regime_3d_water_displacement.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.04)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    write_sidecar(
        out_png,
        "# Hsp90 3RLP Four-Regime Sequential Water Displacement and Steric Clearance\n\n"
        "- **Panels a, b**: GCMC water occupancy probability across `C7` to `C17` (`5` replicates) and `2.0 A` steric clearance.\n"
        "- **Panels c-f**: Locked-camera 3D PyMOL views across Regimes I-IV (`W902`, `W901`, `W903`, `HOH A6`).",
    )


# ---------------------------------------------------------------------------
# Supplementary Figures SF1..SF8 (100% PDB-only + Moved PLA15, Zero S_hyd)
# ---------------------------------------------------------------------------

def draw_supplementary_figures(out_dir: Path) -> None:
    """Render cohesive LaTeX-typeset Supplementary Figures SF1..SF8."""
    # SF1: Moved PLA15 14-complex F1, 2VOT/2CET/10GS 3D+2D, MACE-vs-QM/UMA & 14-receptor B-factor
    f1_rows = sorted(read_csv(F1_BENCH_DIR / "data/f1_free.csv"), key=lambda r: -float(r["f1_gcmc"]))
    bm_mace = read_csv(BM_DIR / "data/pla15_mace_uma_15sys.csv")
    bm_wat = read_csv(BM_DIR / "data/benchmark_water_bfactor_14rec.csv")
    pla_mols = load_pla15_benchmark_mols()
    fig = plt.figure(figsize=(183.0 / 25.4, 150.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[0.90, 1.15, 0.90], hspace=0.40)
    ax_a = fig.add_subplot(outer[0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.08, y=1.08)
    xr = np.arange(len(f1_rows))
    ax_a.bar(xr - 0.19, [float(r["f1_gcmc"]) for r in f1_rows], width=0.36, color=PAL["cry1"], edgecolor="#1E293B", lw=0.6, label=r"GCMC all-site $F_1$")
    ax_a.bar(xr + 0.19, [float(r["f1_random_mean"]) for r in f1_rows], width=0.36, color=PAL["dry"], edgecolor="#1E293B", lw=0.6, label="Matched random null")
    for idx, r in enumerate(f1_rows):
        if r["receptor"] == "2CET":
            ax_a.scatter([idx - 0.19], [float(r["f1_gcmc_la"])], s=26, marker="^", facecolor=PAL["spo"], edgecolor="#1E293B", lw=0.5, zorder=5, label=r"Ligand-aware $F_1$ (\texttt{2CET})")
    ax_a.set_xticks(xr); ax_a.set_xticklabels([r["receptor"] for r in f1_rows], fontsize=6.4); ax_a.set_ylim(0.0, 0.92)
    ax_a.set_ylabel(r"Water-site recovery $F_1$"); ax_a.legend(frameon=False, loc="upper right", ncol=3, fontsize=5.8)

    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.14)
    for idx, (code, tag_l, f1_txt) in enumerate([
        ("2VOT", "b", r"\texttt{2VOT} ($F_1=0.53$, LA $0.80$)"),
        ("2CET", "c", r"\texttt{2CET} ($F_1=0.26$, LA $0.67$)"),
        ("10GS", "d", r"\texttt{10GS} ($F_1=0.43$, 8 waters)"),
    ]):
        sub_gs = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_mid[0, idx], height_ratios=[1.35, 0.65], hspace=0.06)
        ax3 = fig.add_subplot(sub_gs[0]); panel_tag(ax3, tag_l, x=-0.04, y=1.08)
        with Image.open(BM_DIR / f"figures/pymol_bm_{code.lower()}.png") as pim:
            crop3 = np.asarray(pim.crop((0, 0, 1200, 900)).convert("RGB"))
        ax3.imshow(crop3); ax3.axis("off")
        ax2d = fig.add_subplot(sub_gs[1]); ax2d.imshow(rdkit_mol_image(mol=pla_mols[code], width=620, height=280, bond_lw=2.5, padding=0.05))
        ax2d.set_xticks([]); ax2d.set_yticks([])
        for sp in ax2d.spines.values():
            sp.set_visible(True); sp.set_edgecolor("#CBD5E1"); sp.set_linewidth(0.75)
        ax2d.text(0.50, -0.08, f1_txt, transform=ax2d.transAxes, ha="center", va="top", fontsize=6.0)

    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.36)
    ax_e = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.24, y=1.08)
    mx = [float(r["mace_asis_kcal_mol"]) for r in bm_mace]; mq = [float(r["reference_energy_kcal_mol"]) for r in bm_mace]; mu = [float(r["uma_charged_kcal_mol"]) for r in bm_mace]
    lo, hi = min(mx + mq + mu) - 18.0, max(mx + mq + mu) + 18.0
    ax_e.plot([lo, hi], [lo, hi], ls="--", lw=0.75, color="#94A3B8")
    ax_e.scatter(mx, mq, s=24, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"Reference QM ($\rho=0.84$)")
    ax_e.scatter(mx, mu, s=22, marker="s", facecolor=PAL["polar"], edgecolor="white", lw=0.35, label=r"UMA parity ($\rho=0.84$)")
    ax_e.set_xlabel(r"MACE-POLAR-1M $\Delta E_{\mathrm{int}}$ (kcal/mol)"); ax_e.set_ylabel(r"Reference / UMA $\Delta E_{\mathrm{int}}$ (kcal/mol)")
    ax_e.legend(frameon=False, loc="upper left", fontsize=5.8)

    ax_f = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_f); panel_tag(ax_f, "f", x=-0.18, y=1.08)
    hits = [r for r in bm_wat if float(r["found_gcmc"]) >= 0.5]; miss = [r for r in bm_wat if float(r["found_gcmc"]) < 0.5]
    ax_f.scatter([-float(r["b_z"]) for r in hits], [float(r["gcmc_nearest_occ"]) for r in hits], s=20, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.3, alpha=0.85, label="Recovered water site")
    ax_f.scatter([-float(r["b_z"]) for r in miss], [float(r["gcmc_nearest_occ"]) for r in miss], s=16, marker="o", facecolor="none", edgecolor=PAL["dry"], lw=0.6, alpha=0.7, label="Unmatched crystal site")
    ax_f.set_xlabel(r"Thermal order $-z_{B}$ (SD units)"); ax_f.set_ylabel("Nearest GCMC site occupancy"); ax_f.legend(frameon=False, loc="upper right", fontsize=5.8)
    sf1 = out_dir / "SF1_pla15_benchmark_f1_3d_mace_bfactor.png"
    fig.subplots_adjust(left=0.095, right=0.985, top=0.955, bottom=0.065); fig.savefig(sf1, dpi=300); plt.close(fig)
    write_sidecar(sf1, "# Fig. S1 Commentary: PLA15 14-Complex Benchmark F1, 2VOT/2CET/10GS 3D+2D Views, MACE vs UMA, and 100 K B-Factors.")

    # SF2: Restored Hsp90 Dry vs GCMC ddG correlation (moved from old F5c) + EV-A71 Rep 1..3 collapse
    hsp_all = read_csv(BM_DIR / "data/hsp90_all13_corr.csv")
    ev71 = read_csv(EXP / "ev71_standard_accuracy/data/ligands.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 72.0 / 25.4), dpi=300)
    clean_ax(ax1); clean_ax(ax2); panel_tag(ax1, "a", x=-0.19); panel_tag(ax2, "b", x=-0.19)
    ex_h = [float(r["exp_ddg_kcal"]) for r in hsp_all]
    dry_y = [float(r["unseeded_dry_ddg_kcal"]) for r in hsp_all]
    gcm_y = [float(r["gcmc_seeded_ddg_kcal"]) for r in hsp_all]
    dw_x = [float(r["exp_ddg_kcal"]) for r in hsp_all if r["regime"] == "dewet_structural"]
    dw_y = [float(r["gcmc_seeded_ddg_kcal"]) for r in hsp_all if r["regime"] == "dewet_structural"]
    ax1.plot([-3.8, 6.4], [-3.8, 6.4], ls="--", lw=0.75, color="#94A3B8")
    ax1.scatter(ex_h, dry_y, s=20, marker="s", facecolor=PAL["dry"], edgecolor="white", lw=0.35, label=r"Dry all 13 ($R^2=0.21$)")
    ax1.scatter(ex_h, gcm_y, s=22, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.35, label=r"GCMC all 13 ($R^2=0.41$)")
    ax1.scatter(dw_x, dw_y, s=28, marker="^", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"GCMC dewet 6 ($R^2=0.82$)")
    ax1.set_ylim(-5.2, 9.2); ax1.set_xlabel(r"Experimental $\Delta\Delta G$ (kcal/mol)"); ax1.set_ylabel(r"Predicted $\Delta\Delta G$ (kcal/mol)")
    ax1.legend(frameon=False, loc="upper left", fontsize=5.3)

    evx = [float(r["dg_exp_kcal_mol"]) for r in ev71]; ev1 = [float(r["fep_rep1_dg_kcal_mol"]) for r in ev71]; ev2 = [float(r["fep_rep2_dg_kcal_mol"]) for r in ev71]; ev3 = [float(r["fep_rep3_dg_kcal_mol"]) for r in ev71]
    r2_1, r2_2, r2_3 = pearson_r2(evx, ev1)[1], pearson_r2(evx, ev2)[1], pearson_r2(evx, ev3)[1]
    x7433_r = next(r for r in ev71 if r["ligand"] == "x7433a")
    x74_x, x74_1, x74_2 = float(x7433_r["dg_exp_kcal_mol"]), float(x7433_r["fep_rep1_dg_kcal_mol"]), float(x7433_r["fep_rep2_dg_kcal_mol"])
    ax2.plot([-11.5, -4.0], [-11.5, -4.0], ls="--", lw=0.75, color="#94A3B8")
    ax2.plot([x74_x, x74_x], [x74_2, x74_1], ls=":", lw=1.0, color=PAL["ink"], zorder=2)
    ax2.scatter(evx, ev1, s=16, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.3, label=rf"Rep 1 ($R^2={r2_1:.2f}$)")
    ax2.scatter(evx, ev2, s=16, marker="v", facecolor=PAL["cry2"], edgecolor="white", lw=0.3, label=rf"Rep 2 ($R^2={r2_2:.2f}$)")
    ax2.scatter(evx, ev3, s=15, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.3, label=rf"Rep 3 ($R^2={r2_3:.2f}$)")
    ax2.annotate(r"\texttt{x7433a}", (x74_x, x74_2), xytext=(-8.5, -11.4), fontsize=5.3,
                 arrowprops=dict(arrowstyle="-", lw=0.55, color=PAL["ink"]))
    ax2.set_xlim(-11.4, -6.3); ax2.set_ylim(-11.8, -3.6)
    ax2.set_xlabel(r"Experimental $\Delta G$ (kcal/mol)"); ax2.set_ylabel(r"Predicted $\Delta G$ (kcal/mol)"); ax2.legend(frameon=False, loc="upper left", fontsize=5.4)
    sf2 = out_dir / "SF2_ev71_replicate_collapse_and_hsp90_edges.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.18, wspace=0.32); fig.savefig(sf2, dpi=300); plt.close(fig)
    write_sidecar(sf2, "# Fig. S2 Commentary: Hsp90 3RLP Dry vs GCMC ddG Parity (Dewetting R^2 = 0.82) and Fixed-Water EV-A71 2A Three-Replicate Divergence.")

    # SF3: 8-target Water-Set Ligand RMSE (7 of 8 improved) + Per-edge CHK1 & BRD4 forensic breakdown
    chk_brd = read_csv(BM_DIR / "data/waterset_chk1_brd4_edges.csv")
    ws_rmse = read_csv(BM_DIR / "data/waterset_8target_rmse.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183.0 / 25.4, 88.0 / 25.4), dpi=300)
    clean_ax(ax1); clean_ax(ax2); panel_tag(ax1, "a", x=-0.20); panel_tag(ax2, "b", x=-0.26)
    ws_ord = sorted(ws_rmse, key=lambda r: float(r["rmse_reduction_kcal"]), reverse=True)
    xa1 = np.arange(len(ws_ord))
    ax1.bar(xa1 - 0.18, [float(r["openfe_dg_rmse_kcal"]) for r in ws_ord], width=0.35, color=PAL["dry"], label="Dry OpenFE")
    ax1.bar(xa1 + 0.18, [float(r["fepplus_dg_rmse_kcal"]) for r in ws_ord], width=0.35, color=PAL["spo"], label="Water-aware FEP+")
    t_lbl_s3 = {"hsp90_kung": "Hsp90-K", "hsp90_woodhead": "Hsp90-W", "scyt_dehyd": "Scytalone", "urokinase": "Urokinase", "thrombin": "Thrombin", "taf12": "TAF1(2)", "chk1": "CHK1", "brd4": "BRD4"}
    ax1.set_xticks(xa1); ax1.set_xticklabels([t_lbl_s3.get(r["target"], r["target"]) for r in ws_ord], rotation=35, ha="right", fontsize=5.5)
    ax1.set_ylabel(r"Ligand $\Delta G$ RMSE (kcal/mol)"); ax1.legend(frameon=False, loc="upper right", fontsize=5.4)
    cb_ord = sorted(chk_brd, key=lambda r: float(r["fepplus_minus_openfe_abs_err_kcal"]), reverse=True)
    yc = np.arange(len(cb_ord))
    ax2.barh(yc - 0.17, [float(r["openfe_abs_err_kcal"]) for r in cb_ord], height=0.33, color=PAL["dry"], label="Dry OpenFE")
    ax2.barh(yc + 0.17, [float(r["fepplus_abs_err_kcal"]) for r in cb_ord], height=0.33, color=PAL["cry2"], label="Water-aware FEP+")
    short_e = [f"{r['target'].upper()} {r['edge_id'].split('__', 1)[1].replace(' docked', '').replace('cmpd ', 'C').replace(' pose 2', '').replace(' torsion adjust', '').replace(' (Xtal)', '').replace('__to__', '->')[:18]}" for r in cb_ord]
    ax2.set_yticks(yc); ax2.set_yticklabels(short_e, fontsize=4.8); ax2.set_xlabel(r"$|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax2.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.50, 1.11), ncol=2, fontsize=5.2)
    sf3 = out_dir / "SF3_waterset_8target_and_chk1_brd4_edges.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.88, bottom=0.22, wspace=0.58); fig.savefig(sf3, dpi=300); plt.close(fig)
    write_sidecar(sf3, "# Fig. S3 Commentary: 8-Target Water-Set Ligand RMSE (7 of 8 Improved) and Per-Edge CHK1 vs BRD4 Error Forensics.")

    # SF4: MACE-POLAR-1M vs UMA parity (a, b) + Hsp90 11-ligand baseline comparison (c)
    c1_lowo = read_csv(PDB_DIR / "data/pdb_cry1_lowo_sites.csv"); c2_lowo = read_csv(PDB_DIR / "data/pdb_cry2_lowo_sites.csv")
    hsp_p = read_csv(EXP / "polarizable_vs_fixedcharge_threebody_bench/data/hsp90_3rlp_polar_obc2_bench.csv")
    e5_claims = {
        r["id"]: r
        for r in json.loads((EXP / "polarizable_vs_fixedcharge_threebody_bench/results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    bm_claims = {
        r["id"]: r
        for r in json.loads((BM_DIR / "results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(183.0 / 25.4, 66.0 / 25.4), dpi=300)
    clean_ax(ax1); clean_ax(ax2); clean_ax(ax3)
    panel_tag(ax1, "a", x=-0.22); panel_tag(ax2, "b", x=-0.24); panel_tag(ax3, "c", x=-0.22)
    l1x = [float(r["lowo_mace_polar_kcal"]) for r in c1_lowo]; l1y = [float(r["lowo_uma_kcal"]) for r in c1_lowo]
    l2x = [float(r["lowo_mace_polar_kcal"]) for r in c2_lowo]; l2y = [float(r["lowo_uma_kcal"]) for r in c2_lowo]
    lo, hi = min(l1x + l1y + l2x + l2y) - 1.5, max(l1x + l1y + l2x + l2y) + 1.5
    ax1.plot([lo, hi], [lo, hi], ls="--", lw=0.75, color="#94A3B8")
    ax1.scatter(l1x, l1y, s=16, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.3, label=r"CRY1 ($n=40$)")
    ax1.scatter(l2x, l2y, s=16, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.3, label=r"CRY2 ($n=28$)")
    ax1.set_xlabel("MACE-POLAR LOWO (kcal/mol)"); ax1.set_ylabel("UMA LOWO (kcal/mol)"); ax1.legend(frameon=False, loc="upper left", fontsize=5.0)
    hx = [float(r["eint_wet_mace_polar_kcal"]) for r in hsp_p]; hy = [float(r["eint_wet_uma_kcal"]) for r in hsp_p]
    hlo, hhi = min(hx + hy) - 3.0, max(hx + hy) + 3.0
    ax2.plot([hlo, hhi], [hlo, hhi], ls="--", lw=0.75, color="#94A3B8")
    ax2.scatter(hx, hy, s=22, facecolor=PAL["spo"], edgecolor="white", lw=0.35, label=r"Hsp90 $\Delta E_{\mathrm{int}}$")
    ax2.set_xlabel(r"MACE-POLAR wet $\Delta E_{\mathrm{int}}$"); ax2.set_ylabel(r"UMA wet $\Delta E_{\mathrm{int}}$")
    ax2.legend(frameon=False, loc="upper left", fontsize=5.0)
    hsp_bars = [
        (e5_claims["E5_STD2_hsp90_fixedcharge_mm_obc2_vs_exp_dg_STANDARD"], "MM\nOBC2\n" + r"($\rho$)", PAL["cry1"]),
        (e5_claims["E5_STD1_hsp90_neg_heavy_atoms_vs_exp_dg_STANDARD"], "$-N_{\\mathrm{hvy}}$\n\n" + r"($\rho$)", PAL["gold"]),
        (bm_claims["HSP_UMA_EXP_P1_uma_obc2_tracks_exp"], "UMA\nOBC2\n" + r"($r$)", PAL["polar"]),
        (e5_claims["E5_P4_hsp90_polar_obc2_hydrated_vs_exp_dg"], "MACE\nPOL.\n" + r"($\rho$)", PAL["spo"]),
        (bm_claims["HSP_UMA_RC1_permuted_null"], "Perm.\nnull\n" + r"($r$)", PAL["dry"]),
    ]
    ax3.axhline(0.0, ls="--", lw=0.75, color="#64748B")
    for hi_i, (rec, lbl, col) in enumerate(hsp_bars):
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax3.bar([hi_i], [est], width=0.56, color=col, edgecolor="#1E293B", lw=0.6)
        ax3.errorbar([hi_i], [est], yerr=[[max(0.0, est - lo_c)], [max(0.0, hi_c - est)]],
                     fmt="none", ecolor="#0F172A", elinewidth=0.9, capsize=2.2, zorder=5)
        ax3.text(hi_i, max(hi_c, est) + 0.03, f"{est:.2f}", ha="center", va="bottom", fontsize=4.6, color="#0F172A")
    ax3.set_xticks(np.arange(len(hsp_bars))); ax3.set_xticklabels([b[1] for b in hsp_bars], fontsize=4.6)
    ax3.set_ylim(-0.55, 1.18); ax3.set_ylabel(r"Corr. vs Hsp90 $\Delta G_{\mathrm{bind}}$")
    sf4 = out_dir / "SF4_mace_vs_uma_cross_potential_parity.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.20, wspace=0.38); fig.savefig(sf4, dpi=300); plt.close(fig)
    write_sidecar(
        sf4,
        "# Fig. S4 Commentary: UMA vs MACE-POLAR-1M Parity and Hsp90 11-Ligand Baseline Comparison\n\n"
        "- **Panels a, b**: Cross-potential parity across `40` CRY1 / `28` CRY2 PDB sites and `11` Hsp90 wet interaction energies.\n"
        "- **Panel c**: Correlation versus experimental Hsp90 `dG_bind` (`n=11`) with exact `95%` CIs: fixed-charge `MM/OBC2` (`rho=0.761, p=0.006`), negated heavy atoms (`rho=0.709`), `UMA-OBC2` (`r=0.609`, CI crosses zero), `MACE-POLAR-1M/OBC2` (`rho=0.486, p=0.140`, unverifiable), and permuted null (`r=0.230`).",
    )

    # SF5: Moved old 4c (GC-TI vs 1D MBAR parity) + B1/B2 cadence + 5-mode per-seed PME & Rosenbluth parity
    b1b2_c1 = read_csv(B1B2_DIR / "data/b1b2_cry1_6kx4_sites_24.csv"); b1b2_c2 = read_csv(B1B2_DIR / "data/b1b2_cry2_sites_48.csv")
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    st16 = read_csv(EXP / "cavity_dipole_literature_equivalence/data/state_formula_parity_16.csv")
    b12_c1_cad = read_csv(B1B2_DIR / "data/b1b2_cry1_b1_vs_b2_12.csv"); b12_c2_cad = read_csv(B1B2_DIR / "data/b1b2_cry2_b1_vs_b2_24.csv")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(183.0 / 25.4, 114.0 / 25.4), dpi=300)
    for ax, tl in [(ax1, "a"), (ax2, "b"), (ax3, "c"), (ax4, "d")]:
        clean_ax(ax); panel_tag(ax, tl, x=-0.19, y=1.08)
    b12_all = b1b2_c1 + b1b2_c2
    ti_v = [float(r["dg_ross2017_kcal_mol"]) for r in b12_all]; mb_v = [float(r["dg_mbar_kcal_mol"]) for r in b12_all]
    lo, hi = min(ti_v + mb_v) - 1.5, max(ti_v + mb_v) + 1.5; ax1.plot([lo, hi], [lo, hi], ls="--", lw=0.75, color="#94A3B8")
    ax1.scatter([float(r["dg_ross2017_kcal_mol"]) for r in b1b2_c1], [float(r["dg_mbar_kcal_mol"]) for r in b1b2_c1], s=20, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"CRY1 \texttt{6KX4} ($r=0.99$)")
    ax1.scatter([float(r["dg_ross2017_kcal_mol"]) for r in b1b2_c2], [float(r["dg_mbar_kcal_mol"]) for r in b1b2_c2], s=20, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label=r"CRY2 \texttt{4I6E}/\texttt{7EJ9} ($r=0.99$)")
    ax1.set_xlabel(r"Thermodynamic integration $\Delta G$ (kcal/mol)"); ax1.set_ylabel(r"1D GC-MBAR $\Delta G$ (kcal/mol)"); ax1.legend(frameon=False, loc="upper left", fontsize=5.3)

    c1_b1 = [float(r["dg_mbar_b1_kcal_mol"]) for r in b12_c1_cad]; c1_b2 = [float(r["dg_mbar_b2_kcal_mol"]) for r in b12_c1_cad]
    c2_b1 = [float(r["dg_mbar_b1_kcal_mol"]) for r in b12_c2_cad]; c2_b2 = [float(r["dg_mbar_b2_kcal_mol"]) for r in b12_c2_cad]
    clo, chi = min(c1_b1 + c1_b2 + c2_b1 + c2_b2) - 1.5, max(c1_b1 + c1_b2 + c2_b1 + c2_b2) + 1.5; ax2.plot([clo, chi], [clo, chi], ls="--", lw=0.75, color="#94A3B8")
    ax2.scatter(c1_b1, c1_b2, s=20, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"CRY1 $B_1$ vs $B_2$")
    ax2.scatter(c2_b1, c2_b2, s=20, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label=r"CRY2 $B_1$ vs $B_2$")
    ax2.set_xlabel(r"$B_1$ cadence $\Delta G_{\mathrm{hyd}}$ (kcal/mol)"); ax2.set_ylabel(r"$B_2$ cadence $\Delta G_{\mathrm{hyd}}$ (kcal/mol)"); ax2.legend(frameon=False, loc="upper left", fontsize=5.3)

    sx = np.arange(len(e1_5m))
    ax3.plot(sx, [float(r["uniform_acc_pct"]) for r in e1_5m], "o--", color=PAL["dry"], lw=0.9, ms=3.5, label="Uniform Loch")
    ax3.plot(sx, [float(r["spo_v1_acc_pct"]) for r in e1_5m], "v:", color=PAL["cry1"], lw=0.95, ms=3.8, label="6D SPO-v1")
    ax3.plot(sx, [float(r["cavity_acc_pct"]) for r in e1_5m], "s-", color=PAL["polar"], lw=0.95, ms=3.5, label="3D Cavity")
    ax3.plot(sx, [float(r["spo_screened_acc_pct"]) for r in e1_5m], "^-", color=PAL["spo"], lw=1.15, ms=4.2, label="Screened SPO")
    ax3.plot(sx, [float(r["spo_watdom_acc_pct"]) for r in e1_5m], "D-", color=PAL["gold"], lw=1.15, ms=3.8, label="Full-water SPO")
    ax3.set_xticks(sx); ax3.set_xticklabels([f"S{i}" for i in sx]); ax3.set_ylim(-0.01, 0.38)
    ax3.set_xlabel("Independent trajectory seed"); ax3.set_ylabel(r"Coupled PME acceptance (\%)"); ax3.legend(frameon=False, fontsize=5.0, loc="upper left", ncol=2)

    rx = [float(r["discrete_rosenbluth_k64_joint_acc"]) for r in st16]; ry = [float(r["csbrt_joint_2stage_acc"]) for r in st16]
    ax4.plot([0, 1.03], [0, 1.03], ls="--", lw=0.75, color="#94A3B8"); ax4.scatter(rx, ry, s=24, facecolor=PAL["spo"], edgecolor="white", lw=0.4)
    ax4.set_xlabel("64-trial orientational bias acceptance"); ax4.set_ylabel("Continuum SPO-GCMC acceptance")
    sf5 = out_dir / "SF5_gci_mbar_cadence_and_spo_rosenbluth.png"
    fig.subplots_adjust(left=0.095, right=0.985, top=0.94, bottom=0.11, hspace=0.38, wspace=0.32); fig.savefig(sf5, dpi=300); plt.close(fig)
    write_sidecar(sf5, "# Fig. S5 Commentary: GC-TI vs 1D MBAR Parity, 44-Window B1/B2 Cadence Consistency, Per-Seed 5-Mode PME Acceptance, and Rosenbluth Parity.")

    # SF6: 18 PDB volumes (a), inner crystal vs GCMC waters (b), cavity volume vs GCMC waters scatter (c)
    pdb18 = read_csv(PDB_DIR / "data/pdb_only_structures_18.csv")
    c1_v = read_csv(PDB_DIR / "data/pdb_cry1_holo_volume_waters_8.csv"); c2_v = read_csv(PDB_DIR / "data/pdb_cry2_holo_volume_waters_5.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300, gridspec_kw={"width_ratios": [1.18, 1.02, 0.95]})
    clean_ax(ax1); clean_ax(ax2); clean_ax(ax3)
    panel_tag(ax1, "a", x=-0.18); panel_tag(ax2, "b", x=-0.20); panel_tag(ax3, "c", x=-0.22)
    s18 = sorted(pdb18, key=lambda r: (r["isoform"], float(r["pocket_cavity_volume_A3"])))
    x18 = np.arange(len(s18))
    bar_cols18 = [PAL["gold"] if r["state"] == "cofactor" else (PAL["cry1"] if r["isoform"] == "CRY1" else PAL["cry2"]) for r in s18]
    ax1.bar(x18, [float(r["pocket_cavity_volume_A3"]) for r in s18], width=0.65, color=bar_cols18, edgecolor="#1E293B", lw=0.5)
    c1_nc_mean = float(np.mean([float(r["pocket_cavity_volume_A3"]) for r in s18 if r["isoform"] == "CRY1" and r["state"] != "cofactor"]))
    c2_nc_mean = float(np.mean([float(r["pocket_cavity_volume_A3"]) for r in s18 if r["isoform"] == "CRY2" and r["state"] != "cofactor"]))
    ax1.axhline(c1_nc_mean, ls="--", lw=0.8, color=PAL["cry1"], label=rf"CRY1 ({c1_nc_mean:.1f})")
    ax1.axhline(c2_nc_mean, ls=":", lw=0.9, color=PAL["cry2"], label=rf"CRY2 excl. 4I6G ({c2_nc_mean:.1f})")
    for i_r, r in enumerate(s18):
        if r["state"] == "cofactor":
            ax1.annotate(r"\texttt{4I6G}", (i_r, float(r["pocket_cavity_volume_A3"])), xytext=(i_r - 4.2, 800.0),
                         fontsize=4.8, color="#92400E", arrowprops=dict(arrowstyle="-", lw=0.5, color="#92400E"))
    ax1.set_xticks(x18); ax1.set_xticklabels([r["rcsb_pdb_code"] for r in s18], rotation=55, ha="right", fontsize=4.2)
    ax1.set_ylim(0.0, 860.0); ax1.set_ylabel(r"Pocket volume ($\mathrm{\AA}^3$)")
    ax1.legend(frameon=False, loc="upper left", fontsize=4.5)
    vc = c1_v + c2_v; xv = np.arange(len(vc))
    wat_cnts = [float(r["n_inner_pocket_waters"]) for r in vc]
    gcmc_cnts = [float(r["gcmc_post_t0_mean_waters"]) for r in vc]
    cols_v = [PAL["cry1"] if r["isoform"] == "CRY1" else PAL["cry2"] for r in vc]
    for xi, (wc, col_v) in enumerate(zip(wat_cnts, cols_v)):
        if wc > 0:
            ax2.bar(xi, wc, width=0.60, color=col_v, edgecolor="#1E293B", lw=0.5)
        else:
            ax2.bar(xi, 0.28, width=0.60, facecolor="#E2E8F0", edgecolor="#64748B", lw=0.55, hatch="///")
            ax2.text(xi, 0.36, "0", ha="center", va="bottom", fontsize=4.2, color="#475569")
    ax2_r = ax2.twinx(); ax2_r.spines["top"].set_visible(False); ax2_r.spines["left"].set_visible(False)
    ax2_r.minorticks_off()
    ax2_r.plot(xv, gcmc_cnts, "D--", color=PAL["ink"], ms=2.5, lw=0.7)
    ax2_r.set_ylim(0.0, 34.0); ax2_r.set_ylabel("GCMC waters", fontsize=6.0)
    ax2.set_ylim(0.0, 4.9)
    ax2.set_xticks(xv); ax2.set_xticklabels([r["structure_id"].split("_")[1].upper() for r in vc], rotation=52, ha="right", fontsize=4.3)
    ax2.set_ylabel("Crystal waters")
    ax2.legend(handles=[
        Patch(facecolor=PAL["cry1"], edgecolor="#1E293B", lw=0.4, label="CRY1"),
        Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.4, label="CRY2"),
        Line2D([0], [0], marker="D", ls="--", color=PAL["ink"], ms=2.5, lw=0.7, label="GCMC"),
    ], frameon=False, loc="upper left", ncol=3, fontsize=4.2, columnspacing=0.6, handletextpad=0.3)

    v1_s = np.array([float(r["pocket_cavity_volume_A3"]) for r in c1_v], dtype=float)
    w1_s = np.array([float(r["gcmc_post_t0_mean_waters"]) for r in c1_v], dtype=float)
    v2_s = np.array([float(r["pocket_cavity_volume_A3"]) for r in c2_v], dtype=float)
    w2_s = np.array([float(r["gcmc_post_t0_mean_waters"]) for r in c2_v], dtype=float)
    r1_s, r2_s = float(spearmanr(v1_s, w1_s)[0]), float(spearmanr(v2_s, w2_s)[0])
    ax3.scatter(v1_s, w1_s, s=22, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=rf"CRY1 ($\rho={r1_s:+.2f}$)")
    ax3.scatter(v2_s, w2_s, s=24, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label=rf"CRY2 ($\rho={r2_s:.2f}$)")
    p1_f = np.polyfit(v1_s, w1_s, 1); g1_x = np.linspace(v1_s.min() - 10, v1_s.max() + 10, 20)
    p2_f = np.polyfit(v2_s, w2_s, 1); g2_x = np.linspace(v2_s.min() - 10, v2_s.max() + 10, 20)
    ax3.plot(g1_x, p1_f[0] * g1_x + p1_f[1], ls="--", lw=1.0, color=PAL["cry1"])
    ax3.plot(g2_x, p2_f[0] * g2_x + p2_f[1], ls=":", lw=1.1, color=PAL["cry2"])
    ax3.set_xlim(290.0, 595.0); ax3.set_ylim(20.6, 30.8)
    ax3.set_xlabel(r"Cavity volume ($\mathrm{\AA}^3$)"); ax3.set_ylabel("GCMC waters")
    ax3.legend(frameon=False, loc="upper right", fontsize=4.6)

    sf6 = out_dir / "SF6_pdb18_volumes_and_water_counts.png"
    fig.subplots_adjust(left=0.068, right=0.985, top=0.90, bottom=0.23, wspace=0.56); fig.savefig(sf6, dpi=300); plt.close(fig)
    write_sidecar(
        sf6,
        "# Fig. S6 Commentary: Deposited 18-PDB CRY1 and CRY2 Pocket Cavity Volumes, Inner Waters, and GCMC Water Correlations\n\n"
        "- **Panel a**: Cavity volumes across all `18` deposited PDBs marking `4I6G` (`758.6 A^3` FAD cofactor cleft).\n"
        "- **Panel b**: Inner pocket crystal waters (`0` to `4`) versus equilibrium GCMC sphere waters (`22` to `29`).\n"
        f"- **Panel c**: Physical cavity volume versus `gcmc_post_t0_mean_waters` (`CRY1 rho={r1_s:+.2f}`, unverifiable; `CRY2 rho={r2_s:.2f}`, refuted).",
    )

    # SF7: Top-10 strict 18-PDB ITbM Leads 2D Gallery (copied cleanly without non-PDB entries)
    sf7 = out_dir / "SF7_top10_itbm_leads_2d_gallery.png"
    shutil.copy2(PDB_DIR / "figures/companion_top10_cry1_and_cry2_2d.png", sf7)
    write_sidecar(
        sf7,
        "# Fig. S7 Commentary: 2D Structures of Strict 18-PDB Multi-Mechanism Prospective CRY1 and CRY2 ITbM Nominations (ITBM-06939 carries -5.65 kcal/mol gain; separate from Arm B 5 ns MD and legacy 27.5 ns MD probes).",
    )

    # SF8: All Holo CRY1 PDB Crystal Ligands 2D + 8-PDB CRY1 BEDROC20 + 5-PDB CRY2 AUROC
    im_8lig = Image.open(PDB_DIR / "figures/companion_cry1_8crystal_holo_ligands_2d.png").convert("RGB")
    bed8 = read_csv(PDB_DIR / "data/pdb_cry1_8crystal_per_structure_benchmark.csv")
    e3_claims = {
        r["id"]: r
        for r in json.loads((EXP / "cry1_cry2_packing_ablation_and_cry2_bench/results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    c2_hyd_auc = float(e3_claims["E3_P4_cry2_5crystal_hydrated_auroc"]["estimate"])
    c2_dry_auc = float(e3_claims["E3_STD2_cry2_dry_cnn_auroc_STANDARD"]["estimate"])
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(183.0 / 25.4, 58.0 / 25.4), dpi=300, gridspec_kw={"width_ratios": [1.45, 0.65], "wspace": 0.28}
    )
    clean_ax(ax1); clean_ax(ax2)
    bx = np.arange(len(bed8))
    ax1.bar(bx - 0.25, [float(r["bedroc20_hydrated_gain"]) for r in bed8], width=0.24, color=PAL["spo"], edgecolor="#1E293B", lw=0.55, label="Hydrated GCI gain")
    ax1.bar(bx, [float(r["bedroc20_dry"]) for r in bed8], width=0.24, color=PAL["cry1"], edgecolor="#1E293B", lw=0.55, label="Dry GNINA CNN")
    ax1.bar(bx + 0.25, [float(r["bedroc20_pos_heavy"]) for r in bed8], width=0.24, color=PAL["gold"], edgecolor="#1E293B", lw=0.55, label="Heavy atoms ($+$)")
    ax1.set_xticks(bx); ax1.set_xticklabels([r["rcsb_pdb_code"] for r in bed8], fontsize=6.2); ax1.set_ylim(0.0, 1.15)
    ax1.set_ylabel(r"Within-crystal $\mathrm{BEDROC}_{\alpha=20}$"); ax1.legend(frameon=False, loc="upper left", ncol=3, fontsize=5.1, columnspacing=0.8)

    ax2.axhline(0.50, ls=":", lw=0.8, color="#94A3B8")
    ax2.bar([0, 1], [c2_hyd_auc, c2_dry_auc], width=0.48, color=[PAL["spo"], PAL["cry2"]], edgecolor="#1E293B", lw=0.65)
    ax2.text(0, c2_hyd_auc + 0.02, f"{c2_hyd_auc:.2f}", ha="center", va="bottom", fontsize=6.0, color="#065F46")
    ax2.text(1, c2_dry_auc + 0.02, f"{c2_dry_auc:.2f}", ha="center", va="bottom", fontsize=6.0, color=PAL["cry2"])
    ax2.set_xticks([0, 1]); ax2.set_xticklabels(["Hydrated gain\n(rigid CRY2)", "Dry CNN\ndocking"], fontsize=6.0)
    ax2.set_ylim(0.0, 1.08); ax2.set_ylabel("5-PDB CRY2 AUROC")
    buf = io.BytesIO()
    fig.subplots_adjust(left=0.085, right=0.985, top=0.92, bottom=0.22); fig.savefig(buf, format="png", dpi=300); plt.close(fig)
    im_bed = Image.open(buf).convert("RGB")
    w_m = 2400
    im_8_rs = im_8lig.resize((w_m, int(round(im_8lig.height * (w_m / im_8lig.width)))), Image.Resampling.LANCZOS)
    im_b_rs = im_bed.resize((w_m, int(round(im_bed.height * (w_m / im_bed.width)))), Image.Resampling.LANCZOS)
    sf8_im = Image.new("RGB", (w_m, im_8_rs.height + im_b_rs.height + 24), (255, 255, 255))
    sf8_im.paste(im_8_rs, (0, 0)); sf8_im.paste(im_b_rs, (0, im_8_rs.height + 24))
    sf8 = out_dir / "SF8_cry_pdb_modulators_2d_and_per_crystal_bedroc20.png"
    sf8_im.save(sf8, dpi=(300, 300))
    write_sidecar(sf8, "# Fig. S8 Commentary: All 8 Deposited Holo CRY1 Crystal Modulators, Per-Crystal CRY1 BEDROC20 Including Positive Heavy-Atom Size Baseline (0.942, beating Dry GNINA in 8/8 crystals), and 5-PDB CRY2 AUROC.")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("results/figs"))
    ap.add_argument("--out-stats", type=Path, default=Path("results/journal_summary_stats.json"))
    ap.add_argument("--only", nargs="*", default=None, help="Optional subset: F2 F3 F4 F5 F6 F7 F8 F9 F10 F11 SF HSP90")
    args = ap.parse_args(argv)

    configure_latex()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    targets = set(args.only) if args.only else {"F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "F10", "F11", "SF", "HSP90"}

    if not args.only or "STATS" in targets:
        stats = compute_all_summary_stats()
        args.out_stats.parent.mkdir(parents=True, exist_ok=True)
        args.out_stats.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")

    cry_scenes = None
    if targets & {"F7", "F8", "F10"}:
        cry_scenes = _render_cry_master_scenes()
    hsp_scenes = None
    if targets & {"F4", "F5", "HSP90"}:
        hsp_scenes = _render_hsp90_master_scenes()

    if "F2" in targets:
        draw_f2_spo_gcmc_and_active_gci_explainer(out_dir)
    if "F3" in targets:
        draw_f3_benchmark_hsp90_ev71_f1_3d_nnp_bfactor(out_dir)
    if "F4" in targets:
        draw_f4_rbfe_waterset_chk1_brd4_and_ev71(out_dir, hsp_scenes)
    if "F5" in targets:
        draw_f5_hsp90_network_occupancy_rescue_and_3d(out_dir, hsp_scenes)
    if "F6" in targets:
        draw_f6_gci_isotherms_spo_acceptance_and_hysteresis(out_dir)
    if "F7" in targets and cry_scenes is not None:
        draw_f7_pdb_cry1_cry2_volumes_f1_lowo_and_3d(out_dir, cry_scenes)
    if "F8" in targets and cry_scenes is not None:
        draw_f8_cry_four_condition_gci_and_loro(out_dir, cry_scenes)
    if "F9" in targets:
        draw_f9_itbm_mechanism_space_and_crystal_similarity(out_dir)
    if "F10" in targets and cry_scenes is not None:
        draw_f10_selected_leads_3d_overlays_and_2d_gallery(out_dir, cry_scenes)
    if "F11" in targets:
        draw_f11_md_trajectories_packing_and_bedroc(out_dir)
    if "SF" in targets:
        draw_supplementary_figures(out_dir)
    if "HSP90" in targets and hsp_scenes is not None:
        draw_standalone_hsp90_4regime_and_packet(out_dir, hsp_scenes)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
