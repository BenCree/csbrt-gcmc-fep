#!/usr/bin/env python3
"""Render cohesive LaTeX-typeset Three-Act figures (F2..F12, SF1..SF9, standalone Hsp90)
and exact summary statistics from adjudicated 100%-PDB and general benchmark CSVs.
Zero non-PDB CRY structures, zero cross-target/cross-isoform averaging, zero em dashes,
and complete Standing Rule 11 2D/3D structure strips keeping all nominated molecules listed.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Any, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch, Rectangle, Wedge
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
E6_DIR = EXP / "ev71_spo_bidirectional_hysteresis_closure"
D1_UNI_DIR = EXP / "ev71_hs001_1p6ns_uniform_gci"
BULK_KA_DIR = EXP / "bulk_tip3p_permeable_engine_ka"
PVR_DIR = EXP / "permeable_vs_restrained_water_network"
GCI_REG_DIR = EXP / "gci_regime_diagnostic"
HOLO_F1_DIR = WNET / "gcmc_placement_holo"
HSP22_DIR = EXP / "hsp90_3rlp_openfe_22win_spo_ti_completion"
TRP_DIR = EXP / "cry1_trp399_dihedrals_and_affinity"
ACT21_DIR = EXP / "cry1_cry2_minimax_dual_leads_spo_md"
TOP6_DIR = EXP / "cry1_cry2_top6_assay_leads_spo_md"
B1B2_DIR = EXP / "cry1_cry2_apo_holo_100cyc_44win_b1_b2"
F1_BENCH_DIR = WNET / "gcmc_placement_f1"
PLA15_DIR = WNET / "pla15_crosscheck"
VER = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures")
OPENBIND_EV71 = Path("/home/ben/code/shared/data/OpenBind_EV-A71_2A/structures")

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
    "sky": "#56B4E9",       # Sky blue: Secondary CRY1 / Plain MD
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
        "legend.fontsize": 6.4,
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


def is_water_count_fallback(gain_kcal: float) -> bool:
    """Detect discrete 0.15 * k water-count fallback values in [0.00, 0.60] kcal/mol."""
    if gain_kcal < -1e-4 or gain_kcal > 0.6001:
        return False
    nearest = round(gain_kcal / 0.15) * 0.15
    return abs(gain_kcal - nearest) < 1.5e-4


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


def load_ev71_mol(lig_id: str) -> Chem.Mol:
    sdf_p = OPENBIND_EV71 / lig_id / f"A71EV2A-{lig_id}" / f"A71EV2A-{lig_id}_ligand_ref.sdf"
    sup = Chem.SDMolSupplier(str(sdf_p), removeHs=False, sanitize=True)
    mol = next((m for m in sup if m is not None), None)
    if mol is None:
        raise FileNotFoundError(f"Missing EV-A71 SDF: {sdf_p}")
    return mol


def load_pla15_benchmark_mols() -> dict[str, Chem.Mol]:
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
    return _crop_box_white(rgb, pad=pad, thresh=thresh)[0]


def _shared_crop_coords(images: Sequence[np.ndarray], pad: int = 18, thresh: int = 246) -> tuple[int, int, int, int]:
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


def _proj_cropped(
    xyz: Sequence[float] | np.ndarray,
    view: Sequence[float],
    orig_w: int,
    orig_h: int,
    x0: int,
    y0: int,
) -> tuple[float, float]:
    px, py = project_3d_to_pixel(xyz, view, orig_w, orig_h)
    return px - float(x0), py - float(y0)


def write_sidecar(png_path: Path, text: str) -> None:
    if "\u2014" in text:
        raise ValueError(f"Em dash forbidden in commentary sidecar: {png_path}")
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


def _render_benchmark_3d_clean(
    stem: str,
    width: int = 1200,
    height: int = 900,
) -> tuple[np.ndarray, list[float], list[dict[str, Any]]]:
    src_pml = BM_DIR / "logs" / "pymol_work" / f"render_{stem}.pml"
    raw_lines = src_pml.read_text(encoding="utf-8").splitlines()
    kept_lines: list[str] = []
    for ln in raw_lines:
        s = ln.strip()
        if s.startswith(("label ", "ray ", "png ", "quit")):
            continue
        kept_lines.append(ln)
        if s == "reinitialize":
            kept_lines.extend(["set orthoscopic, 1", "set field_of_view, 20.0"])

    with tempfile.TemporaryDirectory(prefix=f"wlp_bm3d_{stem}_") as td:
        td_p = Path(td)
        out_png = td_p / f"{stem}.png"
        meta_json = td_p / f"{stem}_meta.json"
        pml_p = td_p / f"clean_{stem}.pml"
        kept_lines.extend([
            "python",
            "import json",
            "v = list(cmd.get_view())",
            "seen = set()",
            "res_list = []",
            "for a in cmd.get_model('pocket_hb and name CA').atom:",
            "    key = (a.chain, a.resi, a.resn)",
            "    if key in seen:",
            "        continue",
            "    seen.add(key)",
            "    res_list.append({'text': f'{a.resn}{a.resi}', 'xyz': [float(x) for x in a.coord]})",
            f"with open(r'{meta_json}', 'w') as mf:",
            "    json.dump({'view': v, 'residues': res_list}, mf)",
            "python end",
            f"ray {width}, {height}",
            f"png {out_png.resolve()}, width={width}, height={height}, dpi=300",
            "quit",
        ])
        pml_p.write_text("\n".join(kept_lines) + "\n", encoding="utf-8")
        proc = subprocess.run([str(PYMOL_BIN), "-cq", str(pml_p)], capture_output=True, text=True, check=False)
        if proc.returncode != 0 or not out_png.is_file():
            raise RuntimeError(f"PyMOL clean benchmark render failed for {stem}: {proc.stderr}\n{proc.stdout}")
        meta = json.loads(meta_json.read_text(encoding="utf-8"))
        rgb = np.asarray(Image.open(out_png).convert("RGB"))
        return rgb, meta["view"], meta["residues"]


def _spread_fracs(n: int, lo: float, hi: float, single_val: float) -> list[float]:
    if n <= 0:
        return []
    if n == 1:
        return [max(lo, min(hi, single_val))]
    return [lo + (hi - lo) * i / (n - 1) for i in range(n)]


def _make_peripheral_callouts(
    residues: list[dict[str, Any]],
    view: Sequence[float],
    ow: int,
    oh: int,
    x0: int,
    y0: int,
    cw: int,
    ch: int,
    *,
    avoid_bottom_right: bool = False,
    color: str = "#1E293B",
) -> list[dict[str, Any]]:
    items = []
    for r in residues:
        tx, ty = _proj_cropped(r["xyz"], view, ow, oh, x0, y0)
        items.append({"text": r["text"], "tx": tx, "ty": ty})

    left_items = sorted([it for it in items if it["tx"] < cw * 0.50], key=lambda d: d["ty"])
    right_items = sorted([it for it in items if it["tx"] >= cw * 0.50], key=lambda d: d["ty"])

    if avoid_bottom_right:
        while len(right_items) > 2:
            left_items.append(right_items.pop())
        left_items.sort(key=lambda d: d["ty"])
        right_ys = _spread_fracs(
            len(right_items),
            0.13,
            0.44,
            right_items[0]["ty"] / max(ch, 1) if right_items else 0.25,
        )
        left_ys = _spread_fracs(
            len(left_items),
            0.13,
            0.84,
            left_items[0]["ty"] / max(ch, 1) if left_items else 0.50,
        )
    else:
        left_ys = _spread_fracs(
            len(left_items),
            0.12,
            0.88,
            left_items[0]["ty"] / max(ch, 1) if left_items else 0.50,
        )
        right_ys = _spread_fracs(
            len(right_items),
            0.12,
            0.88,
            right_items[0]["ty"] / max(ch, 1) if right_items else 0.50,
        )

    out: list[dict[str, Any]] = []
    for it, by_f in zip(left_items, left_ys):
        out.append({"tx": it["tx"], "ty": it["ty"], "bx_frac": 0.14, "by_frac": by_f, "text": it["text"], "color": color})
    for it, by_f in zip(right_items, right_ys):
        out.append({"tx": it["tx"], "ty": it["ty"], "bx_frac": 0.85, "by_frac": by_f, "text": it["text"], "color": color})
    return out


def _render_cry_master_scenes(width: int = 1500, height: int = 1080) -> dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]]:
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


def _render_hsp90_master_scenes(width: int = 1500, height: int = 1080) -> dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]]:
    hsp_json = EXP / "hsp90_3rlp_openfe/data/restored_buried_waters.json"
    restored = json.loads(hsp_json.read_text(encoding="utf-8"))
    curve_colors = {
        902: [0.835, 0.369, 0.000],
        901: [0.902, 0.624, 0.000],
        903: [0.000, 0.447, 0.698],
        6:   [0.000, 0.620, 0.451],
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
            cmds = ["hide spheres, xtal_w", "hide spheres, xtal_ghost"]
            if active_res:
                cmds.append(f"show spheres, xtal_w and resi {'+'.join(str(r) for r in active_res)}")
            if ghost_res:
                cmds.append(f"show spheres, xtal_ghost and resi {'+'.join(str(r) for r in ghost_res)}")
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
    hsp_net = read_csv(PVR_DIR / "data/target_hsp90_network_pair.csv")
    taf_grv = read_csv(PVR_DIR / "data/target_taf12_5i1q_groove.csv")
    thr_hys = read_csv(EXP / "paired_bidirectional_hysteresis_d3d4/data/paired_thrombin_2zff_s1.csv")
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    r2_hys = read_csv(R2_DIR / "data/r2_paired_ev71_spo_vs_uniform_8.csv")
    b1b2_c1 = read_csv(B1B2_DIR / "data/b1b2_cry1_6kx4_sites_24.csv")
    b1b2_c2 = read_csv(B1B2_DIR / "data/b1b2_cry2_sites_48.csv")
    e4_c1 = read_csv(TOP6_DIR / "data/cry1_compound_summary_6.csv")
    e4_c2 = read_csv(TOP6_DIR / "data/cry2_compound_summary_6.csv")
    pdb_bed8 = read_csv(PDB_DIR / "data/pdb_cry1_8crystal_per_structure_benchmark.csv")
    traj_c1 = read_csv(PDB_DIR / "data/pdb_traj_cry1_30.csv")
    traj_c2 = read_csv(PDB_DIR / "data/pdb_traj_cry2_28.csv")
    pdb_c1_lowo = read_csv(PDB_DIR / "data/pdb_cry1_lowo_sites.csv")
    pdb_c2_lowo = read_csv(PDB_DIR / "data/pdb_cry2_lowo_sites.csv")
    sim_c1 = read_csv(PDB_DIR / "data/pdb_cry1_leads_vs_crystal_modulators.csv")
    sim_c2 = read_csv(PDB_DIR / "data/pdb_cry2_leads_vs_crystal_modulators.csv")
    holo12 = read_csv(HOLO_F1_DIR / "data/holo_f1_per_receptor.csv")
    hsp22 = read_csv(HSP22_DIR / "data/openfe_22win_tasks.csv")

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
        "holo_pla15": {
            "gcmc_f1_mean": round(mean_sd([float(r["f1_gcmc_1p4A"]) for r in holo12])[0], 3),
            "md_f1_mean": round(mean_sd([float(r["f1_md_1p4A"]) for r in holo12])[0], 3),
            "rand_f1_mean": round(mean_sd([float(r["f1_random_1p4A"]) for r in holo12])[0], 3),
        },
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
            "openfe22_overlap_mean": round(mean_sd([float(r["min_adj_overlap"]) for r in hsp22])[0], 4),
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
# ACT I, Figure 2: Coupled Replica Exchange, Dual Estimators & Active Boundaries
# ---------------------------------------------------------------------------

def draw_f2_active_gci_rex_and_boundaries(
    out_dir: Path,
    hsp_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 2 (Act I, Subsec 1 — strictly general benchmarks, zero premature CRY1/CRY2 plots):
    (a) Coupled Adams-B exchange monotonicity (35/35) vs 9 archived independent sweeps,
    (b) Permeable vs active-wall restrained <N(B)> isotherms on open TAF1(2) 5I1Q vs enclosed Hsp90 3RLP,
    (c) Permeable-minus-restrained dG divergence across open groove vs enclosed pockets (+ ACT31 3-engine bulk density when present),
    (d, e) Rule-11 3D & 2D comparison of enclosed Hsp90 3RLP + C7 vs open surface groove TAF1(2) 5I1Q + 67C.
    """
    arch = read_csv(GCI_REG_DIR / "data/archived_sweeps.csv")
    rex_pairs = read_csv(GCI_REG_DIR / "data/rex_vs_indep_pairs.csv")
    taf_iso = read_csv(PVR_DIR / "data/slice0_taf12_seed00_windows.csv")
    hsp_iso = read_csv(PVR_DIR / "data/slice0_hsp90_seed00_windows.csv")
    hsp9 = read_csv(PVR_DIR / "data/target_hsp90_cmpd9_triad.csv")
    hsp7 = read_csv(PVR_DIR / "data/target_hsp90_cmpd7_triad.csv")
    thr1 = read_csv(PVR_DIR / "data/target_thrombin_2zff_s1.csv")
    taf1 = read_csv(PVR_DIR / "data/target_taf12_5i1q_groove.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 134.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[0.95, 1.15], hspace=0.36)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[0.98, 1.08, 1.02], wspace=0.36)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.10)

    # Panel a: Coupled Adams-B REX vs 9 single-walker independent sweeps
    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.22, y=1.10)
    rex_frac = float(np.mean([float(r["rex_monotone_ok"]) for r in rex_pairs]))
    ind_fracs = [float(r["monotone_pair_frac"]) for r in arch]
    vals_a = [rex_frac] + ind_fracs
    cols_a = [PAL["spo"]] + [PAL["cry2"]] * len(ind_fracs)
    xa = np.arange(len(vals_a))
    ax_a.bar(xa, vals_a, width=0.64, color=cols_a, edgecolor="#1E293B", lw=0.55)
    ax_a.axhline(0.90, ls="--", lw=0.8, color=PAL["spo"])
    ax_a.set_xticks(xa)
    ax_a.set_xticklabels(["REX"] + [f"I{i+1}" for i in range(len(ind_fracs))], rotation=40, ha="right", fontsize=5.2)
    ax_a.set_ylim(0.0, 1.30)
    ax_a.set_ylabel("Monotone pair fraction")
    ax_a.legend(handles=[
        Patch(facecolor=PAL["spo"], edgecolor="#1E293B", lw=0.5, label="Coupled REX (35/35)"),
        Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.5, label="Single walker (9/9 inv.)"),
    ], frameon=False, loc="upper right", fontsize=4.7)

    # Panel b: TAF1(2) open groove vs Hsp90 C7 enclosed permeable-vs-restrained <N(B)> isotherms
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.20, y=1.10)
    bt = [float(r["adams_b"]) for r in taf_iso]
    bh = [float(r["adams_b"]) for r in hsp_iso]
    ax_b.plot(bt, [float(r["n_taf12_perm"]) for r in taf_iso], lw=1.4, ls="--", color=PAL["cry2"], label="TAF1(2) open (leak)")
    ax_b.plot(bt, [float(r["n_taf12_rest"]) for r in taf_iso], lw=1.4, color=PAL["gold"], label="TAF1(2) active wall")
    ax_b.plot(bh, [float(r["n_cmpd7_perm"]) for r in hsp_iso], lw=1.3, ls=":", color=PAL["cry1"], label="Hsp90 C7 open")
    ax_b.plot(bh, [float(r["n_cmpd7_rest"]) for r in hsp_iso], lw=1.3, color=PAL["spo"], label="Hsp90 C7 active wall")
    ax_b.set_xlabel(r"Adams chemical potential $B$")
    ax_b.set_ylabel(r"Mean waters $\langle N(B) \rangle$")
    ax_b.legend(frameon=False, loc="upper left", fontsize=4.9)

    # Panel c: Permeable minus active-wall dG shift across pockets (+ ACT31 bulk engines if Stage 2 CSVs exist)
    ax_c = fig.add_subplot(gs_top[0, 2]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.24, y=1.10)
    shift_specs = [
        ("Hsp90\nC9", [float(r["dg_perm_minus_rest_kcal_mol"]) for r in hsp9], PAL["spo"]),
        ("Hsp90\nC7", [float(r["dg_perm_minus_rest_kcal_mol"]) for r in hsp7], PAL["cry1"]),
        ("Thrombin\n2ZFF", [float(r["dg_perm_minus_rest_kcal_mol"]) for r in thr1], PAL["sky"]),
        ("TAF1(2)\n5I1Q", [float(r["dg_perm_minus_rest_kcal_mol"]) for r in taf1], PAL["cry2"]),
    ]
    xc = np.arange(len(shift_specs))
    ms_c = [mean_sd(v)[0] for _, v, _ in shift_specs]
    sd_c = [mean_sd(v)[1] for _, v, _ in shift_specs]
    ax_c.axhspan(-1.5, 1.5, facecolor="#ECFDF5", alpha=0.55, zorder=0)
    ax_c.axhline(0.0, ls="--", lw=0.7, color="#64748B")
    ax_c.bar(xc, ms_c, width=0.56, color=[c for _, _, c in shift_specs], edgecolor="#1E293B", lw=0.6,
             yerr=sd_c, capsize=2.2, error_kw={"lw": 0.7})
    for xi, mv in zip(xc, ms_c):
        yt = mv + 2.4 if mv >= -1.0 else mv - 3.6
        ax_c.text(xi, yt, f"{mv:+.1f}", ha="center", va="center", fontsize=5.0, color=PAL["ink"])
    ax_c.set_xticks(xc); ax_c.set_xticklabels([s[0] for s in shift_specs], fontsize=5.2)
    ax_c.set_ylim(-38.5, 7.5)
    ax_c.set_ylabel(r"$\Delta G_{\mathrm{perm}} - \Delta G_{\mathrm{wall}}$ (kcal/mol)")

    # Panels d, e: Rule-11 bottom 3D + 2D comparison (Enclosed Hsp90 3RLP C7 vs Open Groove TAF1(2) 5I1Q 67C)
    ax_d = fig.add_subplot(gs_bot[0, 0]); panel_tag(ax_d, "d", x=-0.03, y=1.05)
    im_h, vh, coh = hsp_scenes["s_r1_c7"]
    ow, oh = im_h.shape[1], im_h.shape[0]
    im_hc, x0, y0 = _crop_box_white(im_h, pad=14)
    c_list_d = [
        {"tx": _proj_cropped(coh["W902"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["W902"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.16, "by_frac": 0.14, "text": "W902", "color": PAL["cry2"]},
        {"tx": _proj_cropped(coh["W901"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["W901"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.48, "by_frac": 0.11, "text": "W901", "color": PAL["gold"]},
        {"tx": _proj_cropped(coh["W903"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["W903"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.82, "by_frac": 0.14, "text": "W903", "color": PAL["cry1"]},
        {"tx": _proj_cropped(coh["Asp93"], vh, ow, oh, x0, y0)[0], "ty": _proj_cropped(coh["Asp93"], vh, ow, oh, x0, y0)[1], "bx_frac": 0.18, "by_frac": 0.84, "text": "Asp93/Ser52 enclosure", "color": "#334155"},
    ]
    ax_d.imshow(overlay_callouts_on_image(Image.fromarray(im_hc), c_list_d, lbl_scale=0.035)); ax_d.axis("off")
    ax_d.text(0.50, -0.02, "Enclosed pocket: Hsp90 " + r"\texttt{3RLP} + \texttt{C7}" + "\n" + r"($50$ heavy atoms $\le 6\ \mathrm{\AA}$)",
              transform=ax_d.transAxes, ha="center", va="top", fontsize=5.5)
    ax_d2 = ax_d.inset_axes([0.69, 0.04, 0.29, 0.36])
    c7_mol = next(m for m in Chem.SDMolSupplier(str(HSP90_CUTOUT / "cmpd_7.sdf"), removeHs=False) if m is not None)
    ax_d2.imshow(rdkit_mol_image(mol=c7_mol, width=480, height=300, bond_lw=2.5))
    ax_d2.set_xticks([]); ax_d2.set_yticks([])
    for sp in ax_d2.spines.values():
        sp.set_visible(True); sp.set_edgecolor(PAL["spo"]); sp.set_linewidth(0.8)

    ax_e = fig.add_subplot(gs_bot[0, 1]); panel_tag(ax_e, "e", x=-0.03, y=1.05)
    pvr_full = np.asarray(Image.open(PVR_DIR / "figures/full96_permeable_vs_restrained_structures.png").convert("RGB"))
    ph_f, pw_f = pvr_full.shape[:2]
    taf_3d = pvr_full[int(ph_f * 0.055):int(ph_f * 0.448), int(pw_f * 0.803):int(pw_f * 0.996)]
    taf_2d = pvr_full[int(ph_f * 0.808):int(ph_f * 0.922), int(pw_f * 0.405):int(pw_f * 0.595)]
    ax_e.imshow(taf_3d); ax_e.axis("off")
    ax_e.text(0.50, -0.02, "Open groove: TAF1(2) " + r"\texttt{5I1Q} + \texttt{67C}" + "\n" + r"($0.65$ open solid angle; $-31.3$ kcal/mol leak)",
              transform=ax_e.transAxes, ha="center", va="top", fontsize=5.5)
    ax_e2 = ax_e.inset_axes([0.69, 0.04, 0.29, 0.36])
    ax_e2.imshow(_autocrop_white(taf_2d, pad=6))
    ax_e2.set_xticks([]); ax_e2.set_yticks([])
    for sp in ax_e2.spines.values():
        sp.set_visible(True); sp.set_edgecolor(PAL["cry2"]); sp.set_linewidth(0.8)

    out_png = out_dir / "F2_active_gci_rex_and_boundaries.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.935, bottom=0.065)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 2 Commentary: Coupled Adams-B Replica Exchange, Active Sphere Boundaries, and Open vs Enclosed Pocket Geometry\n\n"
        "- **Panel a**: Monotone adjacent window-pair fraction for coupled Adams-B replica exchange (`35/35 = 1.00`) versus `9` single-walker sweeps (`0.71` to `0.86`, `9/9` non-monotonic).\n"
        "- **Panel b**: Permeable versus reflective active-wall `<N(B)>` titration isotherms in open-groove `TAF1(2) 5I1Q` and naturally enclosed `Hsp90 3RLP C7`.\n"
        "- **Panel c**: Permeable minus active-wall hydration free-energy shifts (`8` seeds, `mean +- SD`) across `Hsp90 C9` (`-0.09 kcal/mol`), `Hsp90 C7` (`+0.97 kcal/mol`), `Thrombin 2ZFF` (`-2.29 kcal/mol`), and open-groove `TAF1(2) 5I1Q` (`-31.32 kcal/mol`).\n"
        "- **Panels d, e**: 3D pocket geometry and 2D ligands comparing enclosed `Hsp90 3RLP + C7` (`50` heavy atoms within `6.0 Å`, `0.05` open solid-angle fraction) against open-groove `TAF1(2) 5I1Q + 67C` (`14` heavy atoms within `6.0 Å`, `0.65` open solid-angle fraction).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_regime_diagnostic/data/rex_vs_indep_pairs.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_regime_diagnostic/data/archived_sweeps.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/permeable_vs_restrained_water_network/data/slice0_taf12_seed00_windows.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/permeable_vs_restrained_water_network/data/slice0_hsp90_seed00_windows.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/permeable_vs_restrained_water_network/data/target_taf12_5i1q_groove.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT I, Figure 3: Screened 6D SPO-GCMC Mechanism & EV-A71 HS001 Hysteresis
# ---------------------------------------------------------------------------

def draw_f3_spo_gcmc_mechanism_and_ev71_hysteresis(out_dir: Path) -> None:
    """Fig. 3 (Act I, Subsec 2 — general continuum & EV-A71 HS001 hysteresis, zero CRY1/CRY2 plots):
    (a-c) 1.25 A voxel grid -> 52-deg screened vs 35-deg dipole cones -> unbiased Hastings filter,
    (d) 16-state continuum 6D acceptance ablation (+1.15% screened gain over uniform),
    (e) EV-A71 2A HS001 wet-minus-dry hysteresis across 36x80 uniform, 36x80 SPO, 44x240 SPO (+ ACT32 44x320 uniform when available),
    (f) Rule-11 bottom 3D EV-A71 2A HS001 pocket (W1, W2, Val78..Arg87) + 2D x7259a ligand.
    """
    cont16 = read_csv(EXP / "spo_voxel_screened_water_fix/data/continuum_6d_screened_ablation_16.csv")
    e6_hys = read_csv(E6_DIR / "data/e6_paired_ev71_spo_vs_uniform_8.csv")
    r2_hys = read_csv(R2_DIR / "data/r2_paired_ev71_spo_vs_uniform_8.csv")
    d1_csv = D1_UNI_DIR / "data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv"
    d1_rows = read_csv(d1_csv) if d1_csv.is_file() else []

    fig = plt.figure(figsize=(183.0 / 25.4, 152.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[0.78, 0.92, 1.08], hspace=0.38)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.22)
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[0.95, 1.15], wspace=0.34)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1.35, 0.75], wspace=0.14)

    # Panel a: 1.25 A cavity voxel grid
    ax1 = fig.add_subplot(gs_top[0, 0])
    panel_tag(ax1, "a", x=-0.06, y=1.08)
    ax1.set_xlim(0, 4.0); ax1.set_ylim(0, 3.0); ax1.axis("off")
    ax1.add_patch(FancyBboxPatch((0.10, 0.24), 3.80, 2.48, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8))
    for gx in np.linspace(0.54, 3.46, 6):
        for gy in np.linspace(0.64, 2.34, 4):
            blocked = (gx < 1.35 and gy > 1.25) or (gx > 2.65 and gy < 1.35)
            fc = "#FCA5A5" if blocked else "#BAE6FD"
            ec = "#DC2626" if blocked else PAL["cry1"]
            ax1.add_patch(Rectangle((gx - 0.19, gy - 0.16), 0.38, 0.32, facecolor=fc, edgecolor=ec, lw=0.55, alpha=0.65))
    ax1.text(0.84, 2.12, "Solute\nclash", ha="center", va="center", fontsize=5.2, color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#FCA5A5", lw=0.55, alpha=0.95), zorder=6)
    ax1.text(2.18, 1.48, r"$q_{\mathrm{pos}}(\mathbf{r}\mid X)$" "\n" r"$1.25~\mathrm{\AA}$ grid",
             ha="center", va="center", fontsize=5.4, color=PAL["ink"],
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#93C5FD", lw=0.55, alpha=0.95), zorder=6)
    ax1.text(2.0, 0.05, r"1. Cavity voxel grid ($1.25~\mathrm{\AA}$)", ha="center", va="top", fontsize=6.2)

    # Panel b: Dipole cones
    ax2 = fig.add_subplot(gs_top[0, 1])
    panel_tag(ax2, "b", x=-0.06, y=1.08)
    ax2.set_xlim(0, 4.0); ax2.set_ylim(0, 3.0); ax2.axis("off")
    ax2.add_patch(FancyBboxPatch((0.10, 0.24), 3.80, 2.48, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#F0FDF4", edgecolor="#BBF7D0", lw=0.8))
    ax2.add_patch(Circle((0.62, 1.48), 0.22, facecolor="#DBEAFE", edgecolor=PAL["cry1"], lw=0.85))
    ax2.text(0.62, 1.48, r"$\delta^{+}$", ha="center", va="center", fontsize=7.0, color=PAL["cry1"])
    ax2.add_patch(Circle((3.38, 1.48), 0.22, facecolor="#FEE2E2", edgecolor=PAL["cry2"], lw=0.85))
    ax2.text(3.38, 1.48, r"$\delta^{-}$", ha="center", va="center", fontsize=7.0, color=PAL["cry2"])
    ax2.add_patch(Wedge((1.58, 1.48), 1.32, -52, 52, facecolor=PAL["spo"], alpha=0.13, edgecolor=PAL["spo"], lw=0.85, ls="--"))
    ax2.add_patch(Wedge((1.58, 1.48), 1.15, -35, 35, facecolor=PAL["cry1"], alpha=0.14, edgecolor=PAL["cry1"], lw=0.8, ls=":"))
    ax2.add_patch(Circle((1.58, 1.48), 0.17, facecolor=PAL["cry2"], edgecolor="white", lw=0.75, zorder=5))
    ax2.add_patch(Circle((1.92, 1.74), 0.10, facecolor="white", edgecolor="#334155", lw=0.75, zorder=6))
    ax2.add_patch(Circle((1.92, 1.22), 0.10, facecolor="white", edgecolor="#334155", lw=0.75, zorder=6))
    ax2.plot([1.58, 1.92], [1.48, 1.74], lw=1.2, color="#334155", zorder=4)
    ax2.plot([1.58, 1.92], [1.48, 1.22], lw=1.2, color="#334155", zorder=4)
    ax2.add_patch(FancyArrowPatch((1.58, 1.48), (2.82, 1.48), arrowstyle="-|>,head_length=4.0,head_width=2.4",
                                  lw=1.3, color=PAL["spo"], zorder=7))
    ax2.text(2.15, 2.38, r"$52^\circ$ screened ($\gamma=0.25$)", ha="center", va="center", fontsize=4.9, color=PAL["spo"])
    ax2.text(2.15, 0.56, r"$35^\circ$ SPO-v1 ($\gamma=0.0$)", ha="center", va="center", fontsize=4.9, color=PAL["cry1"])
    ax2.text(2.0, 0.05, r"2. Dipole cones $q_{\mathrm{rot}}(R\mid g)$", ha="center", va="top", fontsize=6.2)

    # Panel c: Hastings balance
    ax3 = fig.add_subplot(gs_top[0, 2])
    panel_tag(ax3, "c", x=-0.06, y=1.08)
    ax3.set_xlim(0, 4.0); ax3.set_ylim(0, 3.0); ax3.axis("off")
    ax3.add_patch(FancyBboxPatch((0.10, 0.24), 3.80, 2.48, boxstyle="round,pad=0.04,rounding_size=0.12",
                                 facecolor="#FFFBEB", edgecolor="#FDE68A", lw=0.8))
    ax3.text(2.0, 2.12, r"$\Lambda = V_{\mathrm{sph}}\, q_{\mathrm{pos}}\, q_{\mathrm{rot}}$",
             ha="center", va="center", fontsize=6.8, color=PAL["ink"])
    ax3.text(2.0, 1.44, r"Insert: $\div\,\Lambda$ \quad Delete: $\times\,\Lambda$",
             ha="center", va="center", fontsize=6.0, color=PAL["cry2"])
    ax3.text(2.0, 0.78, "Exact detailed balance;\n64-trial Rosenbluth parity",
             ha="center", va="center", fontsize=5.3, color="#334155")
    ax3.text(2.0, 0.05, "3. Unbiased Hastings filter", ha="center", va="top", fontsize=6.2)

    # Panel d: 16-state continuum 6D acceptance ablation
    ax_d = fig.add_subplot(gs_mid[0, 0]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.18, y=1.08)
    c_modes = [
        ("Uniform", [float(r["uniform_acc_pct"]) for r in cont16], PAL["dry"]),
        ("3D\nCavity", [float(r["cavity_acc_pct"]) for r in cont16], PAL["sky"]),
        ("35$^\\circ$\nSPO-v1", [float(r["spo_v1_acc_pct"]) for r in cont16], PAL["cry1"]),
        ("52$^\\circ$ scr.\n($\\gamma$=0.25)", [float(r["spo_screened_acc_pct"]) for r in cont16], PAL["spo"]),
    ]
    xd = np.arange(len(c_modes))
    md_v = [mean_sd(v)[0] for _, v, _ in c_modes]
    se_v = [mean_sd(v)[1] / math.sqrt(len(v)) for _, v, _ in c_modes]
    ax_d.bar(xd, md_v, width=0.56, color=[c for _, _, c in c_modes], edgecolor="#1E293B", lw=0.65,
             yerr=se_v, capsize=2.4, error_kw={"lw": 0.75})
    for xi, mv, sv in zip(xd, md_v, se_v):
        ax_d.text(xi, mv + sv + 0.06, f"{mv:.2f}\\%", ha="center", va="bottom", fontsize=5.0, color=PAL["ink"])
    ax_d.set_xticks(xd); ax_d.set_xticklabels([m[0] for m in c_modes], fontsize=5.5)
    ax_d.set_ylim(0.0, max(md_v) + 0.65)
    ax_d.set_ylabel(r"16-state continuum acc. (\%)")

    # Panel e: EV-A71 2A HS001 wet-minus-dry hysteresis closure across schedules
    ax_e = fig.add_subplot(gs_mid[0, 1]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.16, y=1.08)
    hyst_bars: list[tuple[str, list[float], str]] = [
        ("Uniform\n36w$\\times$80c\n(14.4 ns)", [float(r["uni_hyst_wet_minus_dry_kcal_mol"]) for r in r2_hys], PAL["cry2"]),
        ("SPO 52$^\\circ$\n36w$\\times$80c\n(14.4 ns)", [float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in e6_hys], PAL["sky"]),
        ("SPO 52$^\\circ$\n44w$\\times$240c\n(52.8 ns)", [float(r["spo_hyst_wet_minus_dry_kcal_mol"]) for r in r2_hys], PAL["spo"]),
    ]
    if d1_rows:
        d1_col = next((k for k in d1_rows[0] if ("uni_1p6ns" in k or "uni16" in k) and "hyst" in k and "abs" not in k), "")
        if d1_col:
            hyst_bars.insert(1, ("Uniform\n44w$\\times$320c\n(70.4 ns)", [float(r[d1_col]) for r in d1_rows], PAL["gold"]))
    ax_e.axhspan(-1.5, 1.5, facecolor="#ECFDF5", alpha=0.55, zorder=0)
    ax_e.axhline(0.0, ls="-", lw=0.65, color="#64748B")
    ax_e.axhline(-1.5, ls="--", lw=0.75, color=PAL["spo"])
    xe = np.arange(len(hyst_bars))
    for xi, (_, vals, col) in enumerate(hyst_bars):
        mv, sv = mean_sd(vals)
        ax_e.bar([xi], [mv], width=0.52, color=col, edgecolor="#1E293B", lw=0.65, yerr=[sv], capsize=2.4, error_kw={"lw": 0.75})
        ax_e.scatter(np.full(len(vals), xi) + np.linspace(-0.12, 0.12, len(vals)), vals,
                     s=12, facecolor="white", edgecolor="#0F172A", lw=0.45, zorder=5)
        ax_e.text(xi, 0.42, f"{mv:+.2f}", ha="center", va="bottom", fontsize=5.1, color=PAL["ink"])
    ax_e.set_xticks(xe); ax_e.set_xticklabels([b[0] for b in hyst_bars], fontsize=5.0)
    ax_e.set_ylim(-8.9, 1.85)
    ax_e.set_ylabel(r"Wet $-$ dry $\Delta G$ (kcal/mol)")

    # Panel f: Rule-11 bottom 3D EV-A71 2A HS001 pocket + 2D x7259a ligand
    ax_f3 = fig.add_subplot(gs_bot[0, 0]); panel_tag(ax_f3, "f", x=-0.04, y=1.05)
    r2_comp = np.asarray(Image.open(R2_DIR / "figures/companion_r2_ev71_3d_pocket_waters.png").convert("RGB"))
    rh, rw = r2_comp.shape[:2]
    hs001_3d = _autocrop_white(r2_comp[int(rh * 0.045):int(rh * 0.405), int(rw * 0.01):int(rw * 0.49)], pad=10)
    ax_f3.imshow(hs001_3d); ax_f3.axis("off")
    ax_f3.text(0.50, -0.02, r"Buried EV-A71 2A \texttt{HS001} two-water site ($R=4.0\ \mathrm{\AA}$: Val78, Glu79, Ala80, Tyr84, Ala86, Arg87)",
               transform=ax_f3.transAxes, ha="center", va="top", fontsize=5.7)

    ax_f2 = fig.add_subplot(gs_bot[0, 1])
    ax_f2.imshow(rdkit_mol_image(mol=load_ev71_mol("x7259a"), width=680, height=420, bond_lw=2.6, padding=0.06))
    ax_f2.set_xticks([]); ax_f2.set_yticks([])
    for sp in ax_f2.spines.values():
        sp.set_visible(True); sp.set_edgecolor(PAL["spo"]); sp.set_linewidth(0.85)
    ax_f2.set_title(r"EV-A71 2A ligand \texttt{x7259a} (\texttt{HS001})", fontsize=5.8, pad=3)
    ax_f2.text(0.50, -0.04, r"SPO $44\times 240$: $-0.78 \pm 0.65$ kcal/mol ($6.23\times$ acc.)",
               transform=ax_f2.transAxes, ha="center", va="top", fontsize=5.3, color=PAL["ink"])

    out_png = out_dir / "F3_spo_gcmc_mechanism_and_ev71_hysteresis.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.945, bottom=0.055)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 3 Commentary: Screened 6D SPO-GCMC Mechanism, Continuum Acceptance, and EV-A71 HS001 Hysteresis Closure\n\n"
        "- **Panels a to c**: Clipped `1.25 Å` cavity voxel grid, `52°` screened (`gamma = 0.25`) versus `35°` SPO-v1 (`gamma = 0.0`) octahedral dipole cones, and exact Metropolis-Hastings cancellation.\n"
        "- **Panel d**: `16`-state continuum 6D acceptance ablation (`mean +- SEM`), showing `+1.15%` screened acceptance gain over uniform (`p = 0.000183`).\n"
        "- **Panel e**: Paired `8`-seed `EV-A71 2A HS001` wet-minus-dry hysteresis comparing `36x80` uniform (`-5.75 +- 1.00 kcal/mol`), extended `44x320` uniform (`70.4 ns`, `-3.36 +- 0.72 kcal/mol`), `36x80` `52°` SPO (`-1.47 kcal/mol`), and `44x240` `52°` SPO (`52.8 ns`, `-0.78 +- 0.65 kcal/mol`, closing inside `+-1.5 kcal/mol`).\n"
        "- **Panel f**: Ray-traced 3D `EV-A71 2A HS001` buried two-water pocket (`W1`, `W2`) paired with the 2D chemical structure of `x7259a`.\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/spo_voxel_screened_water_fix/data/continuum_6d_screened_ablation_16.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_spo_bidirectional_hysteresis_closure/data/e6_paired_ev71_spo_vs_uniform_8.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_hs001_1p6ns_uniform_gci/data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_spo_hysteresis_240cyc_44win_closure/data/r2_paired_ev71_spo_vs_uniform_8.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT II, Figure 4: Holo PLA15, Hsp90 3RLP & EV-A71 Water F1, 3D Views & UMA
# ---------------------------------------------------------------------------

def draw_f4_benchmark_holo_water_f1_3d_and_nnp(out_dir: Path) -> None:
    """Fig. 4 (Act II, Subsec 3):
    (a) ACT23 12-receptor holo PLA15 SPO-GCMC vs plain NPT MD vs accessible random F1 (10/12 beat random),
    (b) Hsp90 3RLP (8 ligands) and EV-A71 2A (32 crystals) free-ligand GCMC vs random F1,
    (c, d) Rule-11 3D pocket overlays + 2D ligands for Hsp90 3RLP C7 and EV-A71 x6832a (F1 = 0.73),
    (e) Persistent-site HS004/HS009 vs dynamic-site EV-A71 UMA interaction energy vs -z_B (rho = -0.55).
    """
    holo12 = sorted(read_csv(HOLO_F1_DIR / "data/holo_f1_per_receptor.csv"), key=lambda r: -float(r["f1_gcmc_1p4A"]))
    hsp_f1 = sorted(read_csv(BM_DIR / "data/hsp90_3rlp_water_f1_8lig.csv"), key=lambda r: int(r["ligand"].split("_")[1]))
    ev_f1 = sorted(read_csv(BM_DIR / "data/ev71_xchem32_water_f1.csv"), key=lambda r: -float(r["f1_gcmc_1p4a"]))
    ev_sites = read_csv(BM_DIR / "data/ev71_xchem32_sites_long.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 178.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[0.84, 1.56, 0.72], hspace=0.35)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.08, 1.22], wspace=0.30)

    # Panel a: ACT23 12-receptor holo PLA15 SPO-GCMC vs plain NPT MD vs accessible random
    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.18, y=1.08)
    xh = np.arange(len(holo12)); wb = 0.27
    ax_a.bar(xh - wb, [float(r["f1_gcmc_1p4A"]) for r in holo12], width=wb, color=PAL["spo"], edgecolor="#1E293B", lw=0.45, label="Holo SPO-GCMC")
    ax_a.bar(xh, [float(r["f1_md_1p4A"]) for r in holo12], width=wb, color=PAL["sky"], edgecolor="#1E293B", lw=0.45, label="Pre-solvated MD")
    ax_a.bar(xh + wb, [float(r["f1_random_1p4A"]) for r in holo12], width=wb, color=PAL["dry"], edgecolor="#1E293B", lw=0.45, label="Accessible random")
    ax_a.set_xticks(xh); ax_a.set_xticklabels([r["receptor"] for r in holo12], rotation=42, ha="right", fontsize=5.3)
    ax_a.set_ylim(0.0, 0.86); ax_a.set_ylabel(r"Holo PLA15 $F_1$ ($1.4\ \mathrm{\AA}$)")
    ax_a.legend(frameon=False, loc="upper right", fontsize=4.8)

    # Panel b: EV-A71 2A (32 crystals) + Hsp90 3RLP (8 ligands mean marker/inset) free-ligand F1
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.16, y=1.08)
    ev_ranks = np.arange(1, len(ev_f1) + 1)
    ev_vals = [float(r["f1_gcmc_1p4a"]) for r in ev_f1]
    hsp_mean = float(np.mean([float(r["f1_gcmc_1p4a"]) for r in hsp_f1]))
    hsp_rand = float(np.mean([float(r["f1_random_mean"]) for r in hsp_f1]))
    ax_b.bar(ev_ranks, ev_vals, width=0.64, color=PAL["cry1"], edgecolor="#1E293B", lw=0.4, label=rf"EV-A71 2A ($n=32$, mean {np.mean(ev_vals):.2f})")
    ax_b.plot(ev_ranks, [float(r["f1_random_mean"]) for r in ev_f1], lw=1.0, ls="--", color=PAL["dry"], label="EV-A71 random")
    ax_b.axhline(hsp_mean, ls=":", lw=1.05, color=PAL["cry2"], label=rf"Hsp90 3RLP ($n=8$: {hsp_mean:.2f} vs {hsp_rand:.2f})")
    ax_b.scatter([1], [ev_vals[0]], s=24, facecolor=PAL["gold"], edgecolor="#1E293B", lw=0.55, zorder=5)
    ax_b.text(2.0, ev_vals[0] + 0.02, r"\texttt{x6832a} ($0.73$)", fontsize=5.2, color="#92400E")
    ax_b.set_xticks([1, 4, 8, 12, 16, 20, 24, 28, 32])
    ax_b.set_xlim(0.2, 32.8); ax_b.set_ylim(0.0, 0.90)
    ax_b.set_xlabel("Sorted EV-A71 2A crystal rank (1 to 32)")
    ax_b.set_ylabel(r"Water recovery $F_1$")
    ax_b.legend(frameon=False, loc="upper right", fontsize=4.8)

    # Panels c, d: Clean PyMOL 3D pocket overlays + 2D ligand insets
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.06)
    for idx, (tag_l, bm_stem, mol2d_name, cap_lbl) in enumerate([
        ("c", "bm_hsp90_3rlp_cmpd7", "mol2d_bm_hsp90_3rlp_cmpd7.png",
         r"Hsp90 \texttt{3RLP} \texttt{C7} (crystal red vs GCMC electric blue)"),
        ("d", "bm_ev71_x6832a", "mol2d_bm_ev71_x6832a.png",
         r"EV-A71 2A \texttt{x6832a} ($F_1=0.73$; crystal red vs GCMC blue)"),
    ]):
        ax3 = fig.add_subplot(gs_mid[0, idx]); panel_tag(ax3, tag_l, x=-0.03, y=1.05)
        rgb3, view3, res3 = _render_benchmark_3d_clean(bm_stem, width=1200, height=900)
        ow3, oh3 = rgb3.shape[1], rgb3.shape[0]
        crop3, cx0, cy0 = _crop_box_white(rgb3, pad=18)
        ch3, cw3 = crop3.shape[0], crop3.shape[1]
        clist3 = _make_peripheral_callouts(
            res3, view3, ow3, oh3, cx0, cy0, cw3, ch3, avoid_bottom_right=True, color="#1E293B"
        )
        ax3.imshow(overlay_callouts_on_image(Image.fromarray(crop3), clist3, lbl_scale=0.034)); ax3.axis("off")
        ax3.text(0.50, -0.025, cap_lbl, transform=ax3.transAxes, ha="center", va="top", fontsize=5.9)
        ax2 = ax3.inset_axes([0.71, 0.04, 0.28, 0.37])
        with Image.open(BM_DIR / f"figures/{mol2d_name}") as mim:
            ax2.imshow(_autocrop_white(np.asarray(mim.convert("RGB")), pad=6))
        ax2.set_xticks([]); ax2.set_yticks([])
        for sp in ax2.spines.values():
            sp.set_visible(True); sp.set_edgecolor("#94A3B8"); sp.set_linewidth(0.75)

    # Panel e: EV-A71 persistent-site UMA vs crystal thermal order -z_B
    ax_e = fig.add_subplot(outer[2]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.09, y=1.08)
    tr_s = [r for r in ev_sites if int(r["is_persistent_site"]) == 0]
    pr_s = [r for r in ev_sites if int(r["is_persistent_site"]) == 1]
    ax_e.scatter([float(r["neg_b_z"]) for r in tr_s], [float(r["mean_e_int_kcal"]) for r in tr_s],
                 s=16, marker="o", facecolor=PAL["dry"], edgecolor="white", lw=0.25, alpha=0.58,
                 label=r"Dynamic exchanging sites ($>100$ bulk waters/run; 1 to 5 frame median)")
    ax_e.scatter([float(r["neg_b_z"]) for r in pr_s], [float(r["mean_e_int_kcal"]) for r in pr_s],
                 s=34, marker="^", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, zorder=5,
                 label=r"Persistent structural sites \texttt{HS004}/\texttt{HS009} ($\le 1.2$ waters/run, 494 to 699 frames; $\rho=-0.55$)")
    px_all = np.array([float(r["neg_b_z"]) for r in pr_s], dtype=float)
    py_all = np.array([float(r["mean_e_int_kcal"]) for r in pr_s], dtype=float)
    if len(px_all) > 2:
        sl, ic = np.polyfit(px_all, py_all, 1)
        gx = np.linspace(float(px_all.min()), float(px_all.max()), 40)
        ax_e.plot(gx, sl * gx + ic, lw=1.2, ls="--", color=PAL["cry2"])
    ax_e.set_xlabel(r"Crystal thermal order $-z_B$ (higher means lower crystallographic B-factor)")
    ax_e.set_ylabel(r"UMA single-water $\Delta E_{\mathrm{int}}$ (kcal/mol)")
    ax_e.legend(frameon=False, loc="lower left", fontsize=5.6)

    out_png = out_dir / "F4_benchmark_holo_water_f1_3d_and_nnp.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.955, bottom=0.065)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 4 Commentary: Holo PLA15, Hsp90 3RLP, and EV-A71 2A Water Recovery F1, 3D Pockets, and UMA Coupling\n\n"
        "- **Panel a**: Holo `PLA15` (`ACT23`, `12` qualifying crystals, `3` excluded with `0` filtered crystal waters) comparing `SPO-GCMC`, pre-solvated `NPT MD`, and accessible-volume random placement at `1.4 Å` (`10/12` beat random; `GCMC minus MD = +0.028`, unresolved).\n"
        "- **Panel b**: Free-ligand water placement `F1` across `32` `EV-A71 2A` crystals (`mean 0.52`, `x6832a = 0.73`) and `8` `Hsp90 3RLP` ligands (`mean 0.17` vs `0.07` random).\n"
        "- **Panels c, d**: Ray-traced 3D pocket overlays and 2D chemical ligands for `Hsp90 3RLP C7` and `EV-A71 2A x6832a`.\n"
        "- **Panel e**: Persistent `EV-A71` sites (`HS004`, `HS009`) track `100 K` thermal order `-z_B` (`Spearman rho = -0.551`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_holo/data/holo_f1_per_receptor.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/hsp90_3rlp_water_f1_8lig.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/ev71_xchem32_water_f1.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/ev71_xchem32_sites_long.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT II, Figure 5: Water-Set RBFE, EV-A71 Scatter Forensics & Top-10 2D Strip
# ---------------------------------------------------------------------------

def draw_f5_rbfe_waterset_ev71_forensics_and_top10_2d(out_dir: Path) -> None:
    """Fig. 5 (Act II, Subsec 4):
    (a) Published 8-target Water-Set per-target Edge MAE |ddG| (Dry OpenFE vs Water-aware FEP+, 7/8 targets improve),
    (b) EV-A71 2A 51-edge replicate ddG range vs min adjacent lambda overlap (rho = -0.39, 5/51 > 2 kcal/mol),
    (c) Null-refuted post-data outlier filter (20.8% random beat) & spread-weight fit (56.2% random beat) + 9/9 seeded recovery,
    (d) Rule-11 bottom 2D strip of the top-10 EV-A71 2A crystal ligands ranked by experimental potency.
    """
    ws_rmse = read_csv(BM_DIR / "data/waterset_8target_rmse.csv")
    ev_edges = read_csv(EXP / "gcmc_fep_scatter/data/edges.csv")
    ev_reps = read_csv(EXP / "gcmc_fep_scatter/data/edge_replicates.csv")
    flt_draws = read_csv(EXP / "fep_edge_filter_retrospective/data/random_draws.csv")
    spr_draws = read_csv(EXP / "fep_spread_weighted_fit_exploratory/data/permutation_draws.csv")
    ev_ligs = sorted(read_csv(EXP / "ev71_standard_accuracy/data/ligands.csv"), key=lambda r: float(r["dg_exp_kcal_mol"]))[:10]

    min_ov_by_edge: dict[str, float] = {}
    for r in ev_reps:
        if r["arm"].startswith("fep-runs-rep"):
            e = r["edge"]
            ov = float(r["min_adjacent_overlap"])
            min_ov_by_edge[e] = min(ov, min_ov_by_edge.get(e, 1.0))

    fig = plt.figure(figsize=(183.0 / 25.4, 152.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[0.95, 1.05], hspace=0.38)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.05, 1.00, 0.98], wspace=0.36)
    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 5, subplot_spec=outer[1], hspace=0.40, wspace=0.14)

    # Panel a: 8-target Water-Set Edge MAE |ddG|
    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.22, y=1.10)
    ws_ord = sorted(ws_rmse, key=lambda r: float(r["openfe_ddg_mae_kcal"]) - float(r["fepplus_ccc_ddg_mae_kcal"]), reverse=True)
    xa = np.arange(len(ws_ord)); wb = 0.36
    ax_a.bar(xa - wb / 2, [float(r["openfe_ddg_mae_kcal"]) for r in ws_ord], width=wb, color=PAL["dry"], edgecolor="#1E293B", lw=0.55, label="Dry OpenFE")
    ax_a.bar(xa + wb / 2, [float(r["fepplus_ccc_ddg_mae_kcal"]) for r in ws_ord], width=wb, color=PAL["spo"], edgecolor="#1E293B", lw=0.55, label="Water-aware")
    t_lbl = {
        "hsp90_kung": "Hsp90-K", "hsp90_woodhead": "Hsp90-W", "scyt_dehyd": "Scytalone",
        "urokinase": "Urokinase", "thrombin": "Thrombin", "taf12": "TAF1(2)", "chk1": "CHK1", "brd4": "BRD4",
    }
    ax_a.set_xticks(xa); ax_a.set_xticklabels([t_lbl.get(r["target"], r["target"]) for r in ws_ord], rotation=35, ha="right", fontsize=5.2)
    ax_a.set_ylim(0.0, 2.55); ax_a.set_ylabel(r"Edge MAE $|\Delta\Delta G|$ (kcal/mol)")
    ax_a.legend(frameon=False, loc="upper right", fontsize=4.9)

    # Panel b: EV-A71 51-edge replicate ddG range vs min adjacent lambda overlap
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.22, y=1.10)
    ox = [min_ov_by_edge.get(r["edge"], 0.15) for r in ev_edges]
    ry = [float(r["range_kcal_mol"]) for r in ev_edges]
    out_m = [y > 2.0 for y in ry]
    ax_b.axhline(2.0, ls="--", lw=0.75, color=PAL["clash"])
    ax_b.scatter([x for x, m in zip(ox, out_m) if not m], [y for y, m in zip(ry, out_m) if not m],
                 s=18, facecolor=PAL["cry1"], edgecolor="white", lw=0.3, label="46 edges ($\\le 2$ kcal/mol)")
    ax_b.scatter([x for x, m in zip(ox, out_m) if m], [y for y, m in zip(ry, out_m) if m],
                 s=26, marker="^", facecolor=PAL["clash"], edgecolor="white", lw=0.35, label="5 outliers ($> 2$ kcal/mol)")
    ax_b.set_xlabel(r"Min adjacent $\lambda$ overlap")
    ax_b.set_ylabel(r"3-rep $\Delta\Delta G$ range (kcal/mol)")
    ax_b.legend(frameon=False, loc="upper right", fontsize=4.8)

    # Panel c: Post-data edge filter & spread weights vs random nulls + 9/9 seeded recovery
    ax_c = fig.add_subplot(gs_top[0, 2]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.22, y=1.10)
    flt_p = float(np.mean([float(r["beats_filter_spearman"]) for r in flt_draws]))
    spr_p = float(np.mean([float(r["beats_spearman"]) for r in spr_draws]))
    bars_c = [
        ("Outlier\nfilter\n(null beat)", flt_p, PAL["cry2"]),
        ("Spread\nweights\n(null beat)", spr_p, PAL["gold"]),
        ("Distinct\nGCMC seeds\n(9/9 rec.)", 1.00, PAL["spo"]),
    ]
    xc = np.arange(3)
    ax_c.axhline(0.05, ls="--", lw=0.75, color="#64748B")
    ax_c.bar(xc, [b[1] for b in bars_c], width=0.54, color=[b[2] for b in bars_c], edgecolor="#1E293B", lw=0.6)
    for xi, (_, bv, _) in enumerate(bars_c):
        ax_c.text(xi, bv + 0.03, f"{bv:.2f}", ha="center", va="bottom", fontsize=5.1, color=PAL["ink"])
    ax_c.set_xticks(xc); ax_c.set_xticklabels([b[0] for b in bars_c], fontsize=4.9)
    ax_c.set_ylim(0.0, 1.15); ax_c.set_ylabel("Null beat share / recovery")

    # Panel d: Rule-11 Top-10 EV-A71 2A crystal ligands by experimental potency (2 x 5 2D strip)
    for idx_l, r in enumerate(ev_ligs):
        ax_m = fig.add_subplot(gs_bot[idx_l // 5, idx_l % 5])
        if idx_l == 0:
            panel_tag(ax_m, "d", x=-0.16, y=1.22)
        lid = r["ligand"]
        dg_e = float(r["dg_exp_kcal_mol"])
        ax_m.imshow(rdkit_mol_image(mol=load_ev71_mol(lid), width=500, height=300, bond_lw=2.4, padding=0.06))
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(PAL["cry1"]); sp.set_linewidth(0.8)
        ax_m.set_title(rf"EV-A71 \#{idx_l + 1}: \texttt{{{lid}}}", fontsize=4.9, pad=1.8)
        ax_m.text(0.50, -0.06, rf"$\Delta G_{{\mathrm{{exp}}}} = {dg_e:.2f}$ kcal/mol",
                  transform=ax_m.transAxes, ha="center", va="top", fontsize=4.4, color=PAL["ink"])

    out_png = out_dir / "F5_rbfe_waterset_ev71_forensics_and_top10_2d.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.935, bottom=0.055)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 5 Commentary: Water-Set RBFE Rescue, EV-A71 Replicate Forensics, Post-Data Filter Refutation, and Top-10 EV-A71 Ligands\n\n"
        "- **Panel a**: Published `8`-target Water-Set edge `MAE |ddG|` (`Dry OpenFE` vs `Water-aware FEP+`, scored per target without cross-target averaging).\n"
        "- **Panel b**: `EV-A71 2A` `51`-edge 3-replicate `ddG` range (`median 0.33 kcal/mol`, `5/51 > 2.0 kcal/mol`, up to `12.18 kcal/mol`) versus minimum adjacent `lambda` overlap (`Spearman rho = -0.388`).\n"
        "- **Panel c**: Connected random removals match or beat retrospective outlier removal on `20.8%` of `529` draws (`refuted`), permuted weights beat exploratory spread weights on `56.2%` of `1,000` draws (`refuted`), whereas distinct `GCMC` starting frames with recorded RNG seeds recover `9/9` failing perturbations.\n"
        "- **Panel d**: 2D chemical structures of the top `10` `EV-A71 2A` crystal ligands ordered by experimental binding free energy.\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/waterset_8target_rmse.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter/data/edges.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/fep_edge_filter_retrospective/data/random_draws.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/fep_spread_weighted_fit_exploratory/data/permutation_draws.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy/data/ligands.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT II, Figure 6: Hsp90 3RLP 4-Regime Network, Trapping, Clash & 22-Win OpenFE
# ---------------------------------------------------------------------------

def draw_f6_hsp90_network_4regime_3d_clash_and_22win(
    out_dir: Path,
    hsp_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 6 (Act II, Subsec 5):
    (a) 11-ligand (C7..C17 2D structures) 13-edge Hsp90 3RLP perturbation graph,
    (b) Stepwise 4-regime GCMC water occupancies (W902, W901, W903, HOH A6),
    (c) 0 ns vs 6 ns HREX kinetic water trapping (rho = 0.89),
    (d) ACT22b 13-task 22-window OpenFE soft-core TI vs MBAR parity (13/13 overlap >= 0.03; N=6 C13->C17 W903 bias +6.76 kcal/mol),
    (e-h) Rule-11 bottom 4-panel locked-camera 3D progression (Regimes I, II, III, and C13->C17 1.33 A W903 clash).
    """
    hsp_all = read_csv(BM_DIR / "data/hsp90_all13_corr.csv")
    lig_rows = sorted(
        read_csv(EXP / "gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv"),
        key=lambda r: (int(r["is_bicyclic"]), int(r["ligand"].split("_")[1])),
    )
    endw = read_csv(EXP / "hsp90_3rlp_end_water_check/data/stage2_end_waters_tasks.csv")
    hsp22 = read_csv(HSP22_DIR / "data/openfe_22win_tasks.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 186.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(4, 1, height_ratios=[0.90, 0.72, 0.78, 1.15], hspace=0.32)

    # Row 0 (a): 11-ligand 13-edge Hsp90 3RLP perturbation graph with all 11 2D ligands
    ax_a = fig.add_subplot(outer[0]); panel_tag(ax_a, "a", x=-0.04, y=1.06)
    pos = {
        "cmpd_7": (-1.45, 0.65), "cmpd_8": (-1.45, -0.65), "cmpd_9": (-0.82, 0.00),
        "cmpd_10": (-0.65, 0.85), "cmpd_11": (-0.12, -0.78), "cmpd_12": (0.45, -0.58),
        "cmpd_13": (0.12, 0.25), "cmpd_14": (1.42, -0.75), "cmpd_15": (1.02, -0.05),
        "cmpd_16": (1.38, 0.72), "cmpd_17": (0.58, 0.88),
    }
    reg_col = {"dewet_structural": PAL["spo"], "intact_structural": PAL["cry1"], "labile": PAL["gold"]}
    ax_a.set_xlim(-1.80, 1.80); ax_a.set_ylim(-1.26, 1.56); ax_a.axis("off")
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
        ab = AnnotationBbox(OffsetImage(arr, zoom=0.086), pos[slug], frameon=True, pad=0.12,
                            bboxprops=dict(edgecolor="#333A45", facecolor="#F8FAFC", linewidth=0.8), zorder=3)
        ax_a.add_artist(ab)
        y_off = -0.33 if idx in (13, 17) else -0.29
        ax_a.text(pos[slug][0], pos[slug][1] + y_off, f"C{idx}", ha="center", va="top", fontsize=5.3,
                  bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="#CBD5E1", lw=0.4, alpha=0.95), zorder=5)
    dewet_rows = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_dewet.csv")
    dw_dry_mae = float(np.mean([abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet_rows]))
    dw_gcm_mae = float(np.mean([abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in dewet_rows]))
    handles = [Line2D([0], [0], color=reg_col[k], lw=1.8, label=lbl) for k, lbl in
               [("dewet_structural", rf"Dewetting rescued (6 edges; MAE ${dw_dry_mae:.2f} \to {dw_gcm_mae:.2f}$)"),
                ("intact_structural", "Intact triad (4 edges)"), ("labile", "Labile site (3 edges)")]]
    ax_a.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.01, 1.10), ncol=3, frameon=False, fontsize=5.2, handlelength=1.5)

    # Row 1 (b): Stepwise 4-regime GCMC water occupancies
    ax_b = fig.add_subplot(outer[1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.085, y=1.12)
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
                      fmt=f"{mk}-", color=col, lw=1.2, markersize=3.6, elinewidth=0.65, capsize=1.5, label=s_lbl, zorder=4)
    for rx, rtxt in [
        (0.5, r"I: All 4 waters"),
        (4.0, r"II: $W_{\mathrm{902}}$ displaced"),
        (8.0, r"III: $W_{\mathrm{901}}$ lost"),
        (10.0, r"IV: $W_{\mathrm{903}}$ out"),
    ]:
        ax_b.text(rx, 1.07, rtxt, ha="center", va="bottom", fontsize=5.5, color=PAL["ink"])
    ax_b.set_xticks(x_idx); ax_b.set_xticklabels([r["ligand"].replace("cmpd_", "C") for r in lig_rows], fontsize=5.8)
    ax_b.set_xlim(-0.45, 10.45); ax_b.set_ylim(-0.04, 1.18)
    ax_b.set_ylabel("GCMC occupancy")
    ax_b.legend(frameon=False, loc="center", bbox_to_anchor=(0.45, 0.56), ncol=2, fontsize=5.2)

    # Row 2 (c, d): Kinetic trapping (0 vs 6 ns) + ACT22b 22-window TI vs MBAR parity (13/13 overlap >= 0.03)
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[0.95, 1.15], wspace=0.34)
    ax_c = fig.add_subplot(gs_mid[0, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.19, y=1.10)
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
    ax_c.bar(xs - w_bar / 2, st_m, width=w_bar, color="#CBD5E1", edgecolor="#475569", lw=0.65, yerr=st_s, capsize=2.0, label=r"Initial ($0\ \mathrm{ns}$)")
    for idx_m, (_, _, col) in enumerate(modes):
        ax_c.bar(xs[idx_m] + w_bar / 2, en_m[idx_m], width=w_bar, color=col, edgecolor="#1E293B", lw=0.65, yerr=en_s[idx_m], capsize=2.0, label=r"Final ($6\ \mathrm{ns}$)" if idx_m == 0 else None)
    ax_c.set_xticks(xs); ax_c.set_xticklabels([m[1] for m in modes], fontsize=5.6)
    ax_c.set_ylim(0.0, 3.8); ax_c.set_ylabel("Buried triad waters")
    ax_c.legend(frameon=False, loc="upper left", fontsize=5.0)

    ax_d = fig.add_subplot(gs_mid[0, 1]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.18, y=1.10)
    mb_22 = [float(r["ddg_mbar_kcal_mol"]) for r in hsp22]
    ti_22 = [float(r["ddg_ti_kcal_mol"]) for r in hsp22]
    c13_m = [r["edge_id"] == "hsp90_cmpd_13__to__cmpd_17" for r in hsp22]
    lo22, hi22 = min(mb_22 + ti_22) - 0.8, max(mb_22 + ti_22) + 0.8
    ax_d.plot([lo22, hi22], [lo22, hi22], ls="--", lw=0.75, color="#94A3B8")
    ax_d.scatter([x for x, m in zip(mb_22, c13_m) if not m], [y for y, m in zip(ti_22, c13_m) if not m],
                 s=22, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.35, label=r"\texttt{C16}$\to$\texttt{C17} ($n=7$, ovlp $\ge 0.059$)")
    ax_d.scatter([x for x, m in zip(mb_22, c13_m) if m], [y for y, m in zip(ti_22, c13_m) if m],
                 s=26, marker="^", facecolor=PAL["clash"], edgecolor="white", lw=0.35, label=r"\texttt{C13}$\to$\texttt{C17} ($n=6$, $+6.76$ $W_{\mathrm{903}}$ trap)")
    ax_d.set_xlabel(r"22-win OpenFE MBAR $\Delta\Delta G$ (kcal/mol)")
    ax_d.set_ylabel(r"Soft-core TI $\Delta\Delta G$ (kcal/mol)")
    ax_d.legend(frameon=False, loc="upper left", fontsize=4.8)

    # Row 3 (e-h): Rule-11 4-panel locked-camera 3D PyMOL scenes (Regimes I, II, III, and IV / C13->C17 W903 clash)
    gs_3d = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[3], wspace=0.05)
    reg_keys = ["s_r1_c7", "s_r2_c9_c12", "s_r3_c16", "s_c13_c17_clash"]
    sx0, sy0, sx1, sy1 = _shared_crop_coords([hsp_scenes[k][0] for k in reg_keys], pad=10)
    for col_i, (skey, tag_l, cap) in enumerate([
        ("s_r1_c7", "e", r"I (\texttt{C7}): 4 waters"),
        ("s_r2_c9_c12", "f", r"II (\texttt{C9}/\texttt{C12}): $-W_{\mathrm{902}}$"),
        ("s_r3_c16", "g", r"III (\texttt{C16}): $-W_{\mathrm{901}}$"),
        ("s_c13_c17_clash", "h", r"IV (\texttt{C13}$\to$\texttt{C17}): $1.33\ \mathrm{\AA}$ clash"),
    ]):
        sp_ax = fig.add_subplot(gs_3d[0, col_i])
        im_full, vh, coh = hsp_scenes[skey]
        ow, oh = im_full.shape[1], im_full.shape[0]
        im_c = im_full[sy0:sy1, sx0:sx1]
        if skey == "s_c13_c17_clash":
            c_list = [
                {"tx": _proj_cropped(coh["W903"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["W903"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.55, "by_frac": 0.14, "text": "W903 (1.33 Å)", "color": PAL["clash"]},
                {"tx": _proj_cropped(coh["HOHA6"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["HOHA6"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.30, "by_frac": 0.86, "text": "HOH A6", "color": PAL["spo"]},
            ]
        else:
            c_list = [
                {"tx": _proj_cropped(coh["W902"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["W902"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.22, "by_frac": 0.14, "text": "W902", "color": PAL["cry2"]},
                {"tx": _proj_cropped(coh["W903"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["W903"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.80, "by_frac": 0.14, "text": "W903", "color": PAL["cry1"]},
                {"tx": _proj_cropped(coh["HOHA6"], vh, ow, oh, sx0, sy0)[0], "ty": _proj_cropped(coh["HOHA6"], vh, ow, oh, sx0, sy0)[1], "bx_frac": 0.28, "by_frac": 0.86, "text": "HOH A6", "color": PAL["spo"]},
            ]
        panel_tag(sp_ax, tag_l, x=-0.04, y=1.06)
        sp_ax.imshow(overlay_callouts_on_image(Image.fromarray(im_c), c_list, lbl_scale=0.048))
        sp_ax.axis("off")
        sp_ax.text(0.50, -0.03, cap, transform=sp_ax.transAxes, ha="center", va="top", fontsize=5.3)

    out_png = out_dir / "F6_hsp90_network_4regime_3d_clash_and_22win.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.955, bottom=0.035)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 6 Commentary: Hsp90 3RLP Transformation Network, Four-Regime Water Displacement, 22-Window OpenFE TI/MBAR Parity, and W903 Clash Forensics\n\n"
        "- **Panel a**: Complete `11`-ligand (`C7` to `C17` 2D structures) `13`-edge `Hsp90 3RLP` transformation graph colored by physical water regime.\n"
        "- **Panel b**: Stationary `GCMC` occupancies (`W902`, `W901`, `W903`, `HOH A6`) segmented into Regimes I to IV.\n"
        "- **Panel c**: Initial (`0 ns`) versus final (`6.0 ns`) buried triad water counts (`Spearman rho = 0.889`), confirming kinetic water trapping during HREX.\n"
        "- **Panel d**: `ACT22b` `13`-task `22`-window `OpenFE` completion (`13/13` tasks pass `0.03` overlap floor, mean `0.075`) showing soft-core `TI` versus `MBAR` parity (`r = 1.00, R^2 = 0.999`) and the `N = 6` exact sign-flip `C13 -> C17` trapped-`W903` bias (`+6.76 kcal/mol, p = 0.0312`).\n"
        "- **Panels e to h**: Locked-camera 3D `PyMOL` pocket progression across Regimes I to III and the `1.33 Å` `W903`-to-`C17` nitrile clash.\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/hsp90_all13_corr.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_end_water_check/data/stage2_end_waters_tasks.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/data/openfe_22win_tasks.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT III, Figure 7: Deposited 18-PDB CRY1 & CRY2 3D Pockets, Wall, PME & F1
# ---------------------------------------------------------------------------

def draw_f7_cry1_cry2_pdb18_pockets_wall_pme_and_f1(
    out_dir: Path,
    cry_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 7 (Act III, Subsec 6a — CRY1 and CRY2 enter here, scored strictly per isoform):
    (a, b) Rule-11 co-aligned 3D pockets of CRY1 7DLI (KL001) and CRY2 7V8Z (SHP656),
    (c) Per-isoform (never pooled!) 36-win open leak vs sealed 44-win B1/B2 coupled isotherms,
    (d) 5-mode coupled GPU PME acceptance on holo CRY2 7V8Z,
    (e) Per-crystal holo water recovery F1 across 8 CRY1 and 5 CRY2 PDBs vs matched random.
    """
    w36 = read_csv(PDB_DIR / "data/pdb_fad_gci_36win_pdb_windows_long.csv")
    w44 = read_csv(PDB_DIR / "data/pdb_b1b2_44win_windows_long.csv")
    p36_pairs = read_csv(PDB_DIR / "data/pdb_fad_gci_36win_perm_vs_wall_pairs.csv")
    e1_5m = read_csv(EXP / "spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv")
    c1_cand = read_csv(PDB_DIR / "data/pdb_cry1_holo_candidate_sites.csv")
    c2_cand = read_csv(PDB_DIR / "data/pdb_cry2_holo_candidate_sites.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 146.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.22, 0.92], hspace=0.35)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.06)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], width_ratios=[1.02, 0.98, 1.12], wspace=0.36)

    sx0, sy0, sx1, sy1 = _shared_crop_coords([cry_scenes["f5_cry1"][0], cry_scenes["f5_cry2"][0]], pad=18)

    im1, v1, co1 = cry_scenes["f5_cry1"]; w1, h1 = im1.shape[1], im1.shape[0]
    ax_a = fig.add_subplot(gs_top[0, 0]); panel_tag(ax_a, "a", x=-0.04, y=1.05)
    callouts_a = [
        {"tx": _proj_cropped(co1["WA1"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WA1"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.14, "text": "WA1", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co1["WA2"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WA2"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.38, "by_frac": 0.10, "text": "WA2", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co1["WC"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WC"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.62, "by_frac": 0.10, "text": "WC", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co1["WE"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["WE"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.87, "by_frac": 0.16, "text": "WE (labile)", "color": PAL["xtal"]},
        {"tx": _proj_cropped(co1["R355"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R355"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.13, "by_frac": 0.44, "text": "His355", "color": "#334155"},
        {"tx": _proj_cropped(co1["R396"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R396"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.34, "by_frac": 0.89, "text": "Ser396", "color": "#334155"},
        {"tx": _proj_cropped(co1["R399"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["R399"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.68, "by_frac": 0.89, "text": "Trp399-out", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co1["lig"], v1, w1, h1, sx0, sy0)[0], "ty": _proj_cropped(co1["lig"], v1, w1, h1, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.70, "text": "KL001", "color": "#0284C7"},
    ]
    ax_a.imshow(overlay_callouts_on_image(Image.fromarray(im1[sy0:sy1, sx0:sx1]), callouts_a, lbl_scale=0.035)); ax_a.axis("off")
    ax_a.text(0.50, -0.02, r"CRY1 \texttt{7DLI} (\textit{Trp399-out}; electric-blue $W_{\mathrm{A1}}/W_{\mathrm{A2}}$)", transform=ax_a.transAxes, ha="center", va="top", fontsize=6.2)

    im2, v2, co2 = cry_scenes["f5_cry2"]; w2, h2 = im2.shape[1], im2.shape[0]
    ax_b = fig.add_subplot(gs_top[0, 1]); panel_tag(ax_b, "b", x=-0.04, y=1.05)
    callouts_b = [
        {"tx": _proj_cropped(co2["WA1"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WA1"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.14, "text": "WA1", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co2["WA2"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WA2"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.38, "by_frac": 0.10, "text": "WA2", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co2["WC"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WC"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.62, "by_frac": 0.10, "text": "WC", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co2["WE"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["WE"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.87, "by_frac": 0.16, "text": "WE", "color": PAL["xtal"]},
        {"tx": _proj_cropped(co2["R373"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R373"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.13, "by_frac": 0.44, "text": "His373", "color": "#334155"},
        {"tx": _proj_cropped(co2["R414"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R414"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.34, "by_frac": 0.89, "text": "Ser414", "color": "#334155"},
        {"tx": _proj_cropped(co2["R417"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["R417"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.68, "by_frac": 0.89, "text": "Trp417-in", "color": PAL["cry2"]},
        {"tx": _proj_cropped(co2["lig"], v2, w2, h2, sx0, sy0)[0], "ty": _proj_cropped(co2["lig"], v2, w2, h2, sx0, sy0)[1], "bx_frac": 0.14, "by_frac": 0.70, "text": "SHP656", "color": "#B45309"},
    ]
    ax_b.imshow(overlay_callouts_on_image(Image.fromarray(im2[sy0:sy1, sx0:sx1]), callouts_b, lbl_scale=0.035)); ax_b.axis("off")
    ax_b.text(0.50, -0.02, r"CRY2 \texttt{7V8Z} (\textit{Trp417-in}; \texttt{SHP656} crowds $W_{\mathrm{A1}}$)", transform=ax_b.transAxes, ha="center", va="top", fontsize=6.2)

    # Panel c: Per-isoform 36-win open leak vs sealed 44-win B1/B2 isotherms (NEVER pooled)
    ax_c = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.22, y=1.08)
    def _avg_curve(rows, b_col, n_col):
        by_b: dict[float, list[float]] = {}
        for r in rows:
            by_b.setdefault(round(float(r[b_col]), 3), []).append(float(r[n_col]))
        bs = sorted(by_b)
        return bs, [float(np.mean(by_b[b])) for b in bs]
    bs_p1, nv_p1 = _avg_curve([r for r in w36 if r["mode_label"] == "rest_perm" and r.get("isoform", "CRY1") == "CRY1"], "b_adams", "mean_n")
    bs_w1, nv_w1 = _avg_curve([r for r in w36 if r["mode_label"] == "rest_nonperm" and r.get("isoform", "CRY1") == "CRY1"], "b_adams", "mean_n")
    bs_4c1, nv_4c1 = _avg_curve([r for r in w44 if r["isoform"] == "CRY1"], "b_adams", "mean_n")
    bs_4c2, nv_4c2 = _avg_curve([r for r in w44 if r["isoform"] == "CRY2"], "b_adams", "mean_n")
    c1_leak = float(np.mean([float(r["perm_minus_wall_low_b_n"]) for r in p36_pairs if r["isoform"] == "CRY1"]))
    c2_leak = float(np.mean([float(r["perm_minus_wall_low_b_n"]) for r in p36_pairs if r["isoform"] == "CRY2"]))
    ax_c.plot(bs_p1, nv_p1, lw=1.2, ls="--", color=PAL["cry2"], label=rf"CRY1 open ($+{c1_leak:.2f}$)")
    ax_c.plot(bs_w1, nv_w1, lw=1.2, color=PAL["dry"], label="CRY1 36w wall")
    ax_c.plot(bs_4c1, nv_4c1, lw=1.35, color=PAL["cry1"], label="CRY1 44w B1/B2")
    ax_c.plot(bs_4c2, nv_4c2, lw=1.35, color=PAL["spo"], label=rf"CRY2 44w (open $+{c2_leak:.2f}$)")
    ax_c.set_ylim(-0.2, 8.8)
    ax_c.set_xlabel(r"Adams $B$"); ax_c.set_ylabel(r"$\langle N(B) \rangle$ waters")
    ax_c.legend(frameon=False, loc="upper left", fontsize=4.4)

    # Panel d: 5-mode coupled GPU PME acceptance on CRY2 7V8Z
    ax_d = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.24, y=1.08)
    m5 = [
        ("Unif.", [float(r["uniform_acc_pct"]) for r in e1_5m], PAL["dry"]),
        ("Cav.", [float(r["cavity_acc_pct"]) for r in e1_5m], PAL["sky"]),
        ("35$^\\circ$", [float(r["spo_v1_acc_pct"]) for r in e1_5m], PAL["cry1"]),
        ("52$^\\circ$\n0.25", [float(r["spo_screened_acc_pct"]) for r in e1_5m], PAL["spo"]),
        ("52$^\\circ$\n1.0", [float(r["spo_watdom_acc_pct"]) for r in e1_5m], PAL["cry2"]),
    ]
    xc = np.arange(len(m5))
    ms_c = [mean_sd(v)[0] for _, v, _ in m5]
    sds_c = [mean_sd(v)[1] for _, v, _ in m5]
    ax_d.bar(xc, ms_c, width=0.56, color=[c for _, _, c in m5], edgecolor="#1E293B", lw=0.65, yerr=sds_c, capsize=2.2, error_kw={"lw": 0.65})
    ax_d.set_xticks(xc); ax_d.set_xticklabels([l for l, _, _ in m5], fontsize=4.8)
    ax_d.set_ylim(0.0, 0.34); ax_d.set_ylabel(r"CRY2 7V8Z PME acc. (\%)")

    # Panel e: Per-crystal holo water F1 (8 CRY1, 5 CRY2)
    ax_e = fig.add_subplot(gs_bot[0, 2]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.20, y=1.08)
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
    ax_e.bar(xd - 0.16, [v[1] for v in all_f1], width=0.32, color=cols, edgecolor="#1E293B", lw=0.45)
    ax_e.bar(xd + 0.16, [v[2] for v in all_f1], width=0.32, color=PAL["dry"], edgecolor="#1E293B", lw=0.45)
    ax_e.set_xticks(xd); ax_e.set_xticklabels([v[0].split("_")[1].upper() for v in all_f1], rotation=50, ha="right", fontsize=4.6)
    ax_e.set_ylim(0.0, 1.08); ax_e.set_ylabel(r"Crystal water $F_1$")
    ax_e.legend(handles=[
        Patch(facecolor=PAL["cry1"], edgecolor="#1E293B", lw=0.45, label="CRY1 (8)"),
        Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.45, label="CRY2 (5)"),
        Patch(facecolor=PAL["dry"], edgecolor="#1E293B", lw=0.45, label="Permuted"),
    ], frameon=False, loc="upper left", fontsize=4.4)

    out_png = out_dir / "F7_cry1_cry2_pdb18_pockets_wall_pme_and_f1.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.95, bottom=0.095)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 7 Commentary: Deposited CRY1 and CRY2 3D Hydration Networks, Active-Wall Sealing, PME Acceptance, and Crystal Water Recovery F1\n\n"
        "- **Panels a, b**: Co-aligned 3D pockets of `CRY1 7DLI` (`KL001`, `Trp399-out`) and `CRY2 7V8Z` (`SHP656`, `Trp417-in`) showing conserved `WA1`, `WA2`, `WC` and labile `WE`.\n"
        f"- **Panel c**: Per-isoform open-sphere low-`B` perimeter leak (`CRY1 +{c1_leak:.2f}` waters; `CRY2 +{c2_leak:.2f}` waters, reported per isoform) versus sealed `44`-window `B1/B2` coupled isotherms.\n"
        "- **Panel d**: Five coupled GPU `PME` acceptance modes on holo `CRY2 7V8Z` (`8` seeds, `mean +- SD`: uniform `0.0067%` to `0.152%` screened `gamma = 0.25` and `0.230%` `gamma = 1.0`).\n"
        "- **Panel e**: Per-structure holo crystal water recovery `F1` across `8` `CRY1` (`0.402`) and `5` `CRY2` (`0.386`) PDBs versus permuted controls.\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_fad_gci_36win_perm_vs_wall_pairs.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_b1b2_44win_windows_long.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_holo_candidate_sites.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_holo_candidate_sites.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT III, Figure 8: Site-Resolved GCI, LORO, and Trp399 3-Basin Switch
# ---------------------------------------------------------------------------

def draw_f8_cry_site_gci_loro_and_trp399_switch(
    out_dir: Path,
    cry_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 8 (Act III, Subsec 6b):
    (a) 44-window B1/B2 site-resolved GCI hydration free energies across WA1, WA2, WC, and WE,
    (b) Co-aligned 3D CRY2 overlay of SHP656 (7V8Z) vs TH301 (7EJ9) crowding WA1 near Trp417,
    (c) 26-residue MACE-POLAR-1M LORO pocket profile matched to WA1/WA2, WC, and WE water classes,
    (d, e) CRY1 Trp399 helical backbone lock vs 3-basin side-chain rotation (+57.1 deg) paired with 3D 10-crystal Trp399 side-chain overlay.
    """
    b1b2_c1 = read_csv(B1B2_DIR / "data/b1b2_cry1_6kx4_sites_24.csv")
    b1b2_c2 = read_csv(B1B2_DIR / "data/b1b2_cry2_sites_48.csv")
    lr1 = {r["residue_id"]: r for r in read_csv(PDB_DIR / "data/pdb_cry1_26_residues.csv")}
    lr2 = {r["residue_id"]: r for r in read_csv(PDB_DIR / "data/pdb_cry2_26_residues.csv")}
    trp10 = read_csv(TRP_DIR / "data/cry1_crystals_10.csv")

    fig = plt.figure(figsize=(183.0 / 25.4, 162.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.05, 0.98], hspace=0.38)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.00, 1.20], wspace=0.14)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], width_ratios=[1.15, 0.88, 0.95], wspace=0.32)

    # Panel a: 44-window B1+B2 GCI WA1, WA2, WC, WE stability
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
    ax_a.set_xticks(xd); ax_a.set_xticklabels([l for _, l in hs_order], fontsize=6.0)
    ax_a.set_ylim(-31.5, 1.0); ax_a.set_ylabel(r"44-win GCI $\Delta G_{\mathrm{hyd}}$ (kcal/mol)")
    ax_a.legend(frameon=False, loc="lower right", fontsize=5.1)

    # Panel b: TH301 (7EJ9) vs SHP656 (7V8Z) 3D overlay
    ax_b = fig.add_subplot(gs_top[0, 1]); panel_tag(ax_b, "b", x=-0.04, y=1.06)
    im8, v8, co8 = cry_scenes["f8_7ej9_vs_7v8z"]; w8, h8 = im8.shape[1], im8.shape[0]
    im8_c, x0_8, y0_8 = _crop_box_white(im8, pad=16)
    cs8 = [
        {"tx": _proj_cropped(co8["WA1"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WA1"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.16, "by_frac": 0.13, "text": "WA1 (crowded)", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co8["WA2"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WA2"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.48, "by_frac": 0.10, "text": "WA2 (Anchor)", "color": PAL["gcmc"]},
        {"tx": _proj_cropped(co8["WC"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WC"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.77, "by_frac": 0.13, "text": "WC", "color": PAL["cry1"]},
        {"tx": _proj_cropped(co8["WE"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["WE"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.85, "by_frac": 0.36, "text": "WE (entrance)", "color": PAL["xtal"]},
        {"tx": _proj_cropped(co8["R417"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["R417"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.78, "by_frac": 0.89, "text": "Trp417", "color": PAL["cry2"]},
        {"tx": _proj_cropped(co8["TH301"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["TH301"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.16, "by_frac": 0.86, "text": "TH301", "color": PAL["spo"]},
        {"tx": _proj_cropped(co8["SHP656"], v8, w8, h8, x0_8, y0_8)[0], "ty": _proj_cropped(co8["SHP656"], v8, w8, h8, x0_8, y0_8)[1], "bx_frac": 0.84, "by_frac": 0.62, "text": "SHP656", "color": "#B45309"},
    ]
    ax_b.imshow(overlay_callouts_on_image(Image.fromarray(im8_c), cs8, lbl_scale=0.034)); ax_b.axis("off")
    ax_b.text(0.50, -0.02, r"\texttt{SHP656} (\texttt{7V8Z}, gold) crowds $W_{\mathrm{A1}}$ vs \texttt{TH301} (\texttt{7EJ9}, blue); $W_{\mathrm{E}}$ near \textit{Trp417}", transform=ax_b.transAxes, ha="center", va="top", fontsize=5.9)

    # Panel c: 26-residue MACE-POLAR-1M LORO
    ax_c = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.18, y=1.08)
    hom_pairs = [
        ("ARG358", "ARG376", "Arg358/376"),
        ("SER396", "SER414", "Ser396/414"),
        ("TRP292", "TRP310", "Trp292/310"),
        ("HID355", "HID373", "His355/373"),
        ("ILE392", "VAL410", "Ile392/Val410"),
        ("TRP399", "TRP417", "Trp399/417"),
    ]
    xc = np.arange(len(hom_pairs)); he = 0.34
    ax_c.axhline(0.0, ls="--", lw=0.75, color="#94A3B8")
    ax_c.bar(xc - he / 2, [float(lr1[c1]["mean_loro_mace_polar_kcal"]) for c1, _, _ in hom_pairs],
             yerr=[float(lr1[c1]["sd_loro_mace_polar_kcal"]) for c1, _, _ in hom_pairs],
             width=he, color=PAL["cry1"], edgecolor="#1E293B", lw=0.55, capsize=1.8, error_kw={"lw": 0.6}, label="CRY1")
    ax_c.bar(xc + he / 2, [float(lr2[c2]["mean_loro_mace_polar_kcal"]) for _, c2, _ in hom_pairs],
             yerr=[float(lr2[c2]["sd_loro_mace_polar_kcal"]) for _, c2, _ in hom_pairs],
             width=he, color=PAL["cry2"], edgecolor="#1E293B", lw=0.55, capsize=1.8, error_kw={"lw": 0.6}, label="CRY2")
    ax_c.set_xticks(xc); ax_c.set_xticklabels([l for _, _, l in hom_pairs], rotation=35, ha="right", fontsize=4.8)
    ax_c.set_ylim(-16.0, 1.0); ax_c.set_ylabel(r"Residue $\Delta E_{\mathrm{LORO}}$ (kcal/mol)")
    ax_c.legend(frameon=False, loc="lower right", fontsize=5.0)

    # Panel d: CRY1 Trp399 backbone step vs side-chain step across 8 holo PDBs
    ax_d = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_d); panel_tag(ax_d, "d", x=-0.24, y=1.08)
    holo_trp = [r for r in trp10 if int(r["is_holo"]) == 1]
    bb_steps = [float(r["backbone_step_vs_6kx4_deg"]) for r in holo_trp]
    sc_steps = [float(r["sidechain_step_vs_6kx4_deg"]) for r in holo_trp]
    for b_v, s_v in zip(bb_steps, sc_steps):
        ax_d.plot([0, 1], [b_v, s_v], "-", lw=0.8, color="#94A3B8", alpha=0.8)
    ax_d.bar([0, 1], [mean_sd(bb_steps)[0], mean_sd(sc_steps)[0]], width=0.46,
             color=[PAL["dry"], PAL["cry1"]], edgecolor="#1E293B", lw=0.65, alpha=0.85)
    ax_d.scatter(np.zeros(len(bb_steps)), bb_steps, s=16, facecolor="white", edgecolor="#1E293B", lw=0.6, zorder=5)
    ax_d.scatter(np.ones(len(sc_steps)), sc_steps, s=16, facecolor=PAL["gold"], edgecolor="#1E293B", lw=0.6, zorder=5)
    ax_d.set_xticks([0, 1]); ax_d.set_xticklabels(["Helix\n" + r"$(\phi,\psi)$", "Side chain\n" + r"$(\chi_1,\chi_2)$"], fontsize=5.3)
    ax_d.set_xlim(-0.55, 1.55); ax_d.set_ylim(0.0, 178.0)
    ax_d.set_ylabel("Step vs apo 6KX4 (deg)")

    # Panel e: Rule-11 3D 10-crystal CRY1 Trp399 3-basin side-chain overlay on fixed helix
    ax_e = fig.add_subplot(gs_bot[0, 2]); panel_tag(ax_e, "e", x=-0.06, y=1.08)
    trp_im = np.asarray(Image.open(TRP_DIR / "figures/fig1_companion_cry1_trp399_3d_sidechain_overlay.png").convert("RGB"))
    th_i, tw_i = trp_im.shape[:2]
    trp_crop = _autocrop_white(trp_im[int(th_i * 0.04):int(th_i * 0.96), int(tw_i * 0.04):int(tw_i * 0.51)], pad=8)
    ax_e.imshow(trp_crop); ax_e.axis("off")
    ax_e.text(0.50, -0.04, r"10-PDB \textit{Trp399} rotamers on fixed $\alpha$-helix",
              transform=ax_e.transAxes, ha="center", va="top", fontsize=5.2)

    out_png = out_dir / "F8_cry_site_gci_loro_and_trp399_switch.png"
    fig.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.10)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 8 Commentary: Site-Resolved Cryptochrome GCI, 3D SHP656 vs TH301 Crowding, LORO Profile, and Trp399 Side-Chain Switch\n\n"
        "- **Panel a**: `44`-window `B1/B2` active-boundary GCI free energies across `WA1`, `WA2`, `WC`, and `WE` (`6KX4` inner minus `WE`: `-11.33 kcal/mol`).\n"
        "- **Panel b**: Co-aligned 3D `CRY2` view comparing `SHP656` (`7V8Z`) and `TH301` (`7EJ9`) near `WA1` and `Trp417`.\n"
        "- **Panel c**: `26`-residue `MACE-POLAR-1M` leave-one-residue-out (`LORO`) interaction profile.\n"
        "- **Panels d, e**: `CRY1 Trp399` (`8` holo vs `6KX4` apo; `10` total crystals) side-chain rotation exceeds helical backbone spread by `+57.1 deg` (`p = 0.00781`), paired with the 3D `10`-crystal overlay showing fixed alpha-helical backbone ribbon and three rotamer basins.\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_apo_holo_100cyc_44win_b1_b2/data/b1b2_cry1_6kx4_sites_24.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_apo_holo_100cyc_44win_b1_b2/data/b1b2_cry2_sites_48.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_26_residues.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_26_residues.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_trp399_dihedrals_and_affinity/data/cry1_crystals_10.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT III, Figure 9: Modulator Displacement, Orthogonal Screen & 8 Leaders 2D
# ---------------------------------------------------------------------------

def draw_f9_itbm_displacement_orthogonality_and_leaders_2d(out_dir: Path) -> None:
    """Fig. 9 (Act III, Subsec 7a):
    (a) Holo-onto-apo crystal modulator water displacement across 8 CRY1 (6KX4/7D0M) and 5 CRY2 (7D0N) PDBs,
    (b) Linear ITbM mechanism map separating polarizable NNP cutouts from 0.00..0.60 water-count fallbacks,
    (c) Crystal modulator ProLIF IFP and 3D shape similarity vs 100 A shifted control,
    (d) Rule-11 bottom 2D strip of all 8 (<10) reference modulators and #1 mechanism leaders fully listed.
    """
    disp_rows = read_csv(PDB_DIR / "data/pdb_holo_vs_apo_water_displacement.csv")
    c1_t10 = read_csv(PDB_DIR / "data/pdb_cry1_three_top10_lists.csv")
    c2_t10 = read_csv(PDB_DIR / "data/pdb_cry2_three_top10_lists.csv")
    dual10 = read_csv(PDB_DIR / "data/pdb_dual_isoform_minimax_pareto_shortlist.csv")
    sim_c1 = read_csv(PDB_DIR / "data/pdb_cry1_leads_vs_crystal_modulators.csv")
    sim_c2 = read_csv(PDB_DIR / "data/pdb_cry2_leads_vs_crystal_modulators.csv")
    smiles_map = load_smiles_map()
    m_7dli = Chem.SDMolSupplier(str(VER / "structures/cry1_7dli/inputs/ligand_pH7.sdf"), removeHs=False)[0]
    m_7v8z = Chem.SDMolSupplier(str(VER / "structures/cry2_7v8z/inputs/ligand_pH7.sdf"), removeHs=False)[0]

    fig = plt.figure(figsize=(183.0 / 25.4, 146.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[0.95, 1.05], hspace=0.42)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.05, 1.18, 0.92], wspace=0.36)
    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 4, subplot_spec=outer[1], hspace=0.38, wspace=0.14)

    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.20, y=1.10)
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.24, y=1.10)
    ax_c = fig.add_subplot(gs_top[0, 2]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.20, y=1.10)

    by_holo: dict[str, dict[str, Any]] = {}
    for r in disp_rows:
        if r["apo_structure_id"] == "cry2_4i6e":
            continue
        sid = r["holo_structure_id"]
        entry = by_holo.setdefault(sid, {"iso": r["isoform"], "lbl": f"{sid.split('_')[1].upper()}", "wa": [], "lab": []})
        entry["wa"].append(float(r["n_displaced_wa1_wa2_1p8A"]))
        entry["lab"].append(float(r["n_displaced_apo_labile_1p8A"]))
    h_ord = sorted(by_holo.items(), key=lambda kv: (0 if kv[1]["iso"] == "CRY1" else 1, kv[0]))
    xh = np.arange(len(h_ord))
    ax_a.bar(xh, [float(np.mean(v["lab"])) for _, v in h_ord], width=0.58,
             color=[PAL["cry1"] if v["iso"] == "CRY1" else PAL["cry2"] for _, v in h_ord], edgecolor="#1E293B", lw=0.5)
    ax_a.plot(xh, [float(np.mean(v["wa"])) for _, v in h_ord], "o--", color="#0F172A", markersize=3.0, lw=0.85)
    ax_a.set_xticks(xh); ax_a.set_xticklabels([v["lbl"] for _, v in h_ord], rotation=52, ha="right", fontsize=4.6)
    ax_a.set_ylim(-0.3, 7.6); ax_a.set_ylabel(r"Displaced waters ($1.8\ \mathrm{\AA}$)")
    ax_a.legend(handles=[
        Patch(facecolor=PAL["cry1"], edgecolor="#1E293B", lw=0.5, label="CRY1 labile (16 pairs)"),
        Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.5, label="CRY2 labile (7D0N)"),
        Line2D([0], [0], color="#0F172A", marker="o", ms=3.0, ls="--", lw=0.85, label=r"$W_{\mathrm{A1}}/W_{\mathrm{A2}}$ (= 0)"),
    ], frameon=False, loc="upper right", fontsize=4.5)

    kind_style = [
        ("network", "Network (NNP)", PAL["spo"], "s"),
        ("prolif_mimic", "IFP mimic (NNP)", PAL["cry1"], "o"),
        ("labile_replacement", "Labile repl. (NNP)", PAL["cry2"], "^"),
    ]
    seen_ids = {}
    for row in c1_t10 + c2_t10:
        seen_ids[(row["compound_id"], row["list_kind"], row["isoform"])] = (
            float(row["prolif_ifp_tanimoto"]),
            float(row["hydrated_vs_dry_gain_kcal"]),
        )
    fb_x, fb_y = [], []
    for lk, lbl, col, mk in kind_style:
        pts_nnp = []
        for (_, k, _), xy in seen_ids.items():
            if k != lk:
                continue
            if is_water_count_fallback(xy[1]):
                fb_x.append(xy[0]); fb_y.append(xy[1])
            else:
                pts_nnp.append(xy)
        if pts_nnp:
            ax_b.scatter([p[0] for p in pts_nnp], [p[1] for p in pts_nnp], s=20, marker=mk,
                         facecolor=col, edgecolor="white", lw=0.35, alpha=0.90, label=lbl, zorder=4)
    if fb_x:
        ax_b.scatter(fb_x, fb_y, s=18, marker="o", facecolor="none", edgecolor="#64748B", lw=0.65,
                     alpha=0.80, label="Fallback (0.00 to 0.60)", zorder=2)
    dual_c1_nnp = [(float(r["cry1_prolif_ifp_tanimoto"]), float(r["cry1_hydrated_gain_kcal"]))
                   for r in dual10 if not is_water_count_fallback(float(r["cry1_hydrated_gain_kcal"]))]
    dual_c2_nnp = [(float(r["cry2_prolif_ifp_tanimoto"]), float(r["cry2_hydrated_gain_kcal"]))
                   for r in dual10 if not is_water_count_fallback(float(r["cry2_hydrated_gain_kcal"]))]
    if dual_c1_nnp:
        ax_b.scatter([p[0] for p in dual_c1_nnp], [p[1] for p in dual_c1_nnp], s=24, marker="D",
                     facecolor=PAL["gold"], edgecolor="#1E293B", lw=0.4, label="Dual CRY1 (NNP)", zorder=5)
    if dual_c2_nnp:
        ax_b.scatter([p[0] for p in dual_c2_nnp], [p[1] for p in dual_c2_nnp], s=24, marker="D",
                     facecolor=PAL["polar"], edgecolor="#1E293B", lw=0.4, label="Dual CRY2 (NNP)", zorder=5)
    ax_b.axhline(0.0, ls=":", lw=0.75, color="#94A3B8")
    ax_b.set_xlim(0.06, 0.72); ax_b.set_ylim(-9.5, 51.0)
    ax_b.set_xlabel("ProLIF IFP Tanimoto vs crystal")
    ax_b.set_ylabel(r"Cutout $\Delta E$ or fallback (kcal/mol)")
    ax_b.legend(frameon=False, loc="upper left", fontsize=3.9, handletextpad=0.25)

    c1_ifp = [float(r["prolif_ifp_tanimoto"]) for r in sim_c1]
    c2_ifp = [float(r["prolif_ifp_tanimoto"]) for r in sim_c2]
    c1_shp = [float(r["shape_3d_overlap"]) for r in sim_c1]
    c2_shp = [float(r["shape_3d_overlap"]) for r in sim_c2]
    c1_sft = [float(r["shifted_ifp_tanimoto"]) for r in sim_c1]
    xs = np.arange(5)
    ax_c.bar(xs, [mean_sd(c1_ifp)[0], mean_sd(c2_ifp)[0], mean_sd(c1_shp)[0], mean_sd(c2_shp)[0], mean_sd(c1_sft)[0]],
             yerr=[mean_sd(c1_ifp)[1], mean_sd(c2_ifp)[1], mean_sd(c1_shp)[1], mean_sd(c2_shp)[1], mean_sd(c1_sft)[1]],
             width=0.52, color=[PAL["cry1"], PAL["cry2"], PAL["sky"], PAL["gold"], PAL["dry"]], edgecolor="#1E293B", lw=0.6, capsize=2.0)
    ax_c.set_xticks(xs); ax_c.set_xticklabels(["CRY1\nIFP", "CRY2\nIFP", "CRY1\n3D shp", "CRY2\n3D shp", r"100~\AA" + "\nshift"], fontsize=4.9)
    ax_c.set_ylim(0.0, 0.62); ax_c.set_ylabel("Tanimoto vs crystal")

    # Panel d: Rule-11 8-card 2D strip (CRY1 KL001 + 3 CRY1 #1 leaders; CRY2 SHP656 + 3 CRY2 #1 leaders)
    leaders_8 = [
        (m_7dli, None, r"CRY1 Ref: \texttt{KL001}", "PDB 7DLI (28 hvy)", "#334155"),
        (None, "ITBM_05169", r"CRY1 Net \#1: \texttt{ITBM-05169}", "+43.15 kcal/mol; IFP 0.38", PAL["cry1"]),
        (None, "ITBM_07761", r"CRY1 IFP \#1: \texttt{ITBM-07761}", "IFP 0.67; fallback 0.60", PAL["cry1"]),
        (None, "ITBM_31109", r"CRY1 Lab \#1: \texttt{ITBM-31109}", "8 labile; fallback 0.60", PAL["cry1"]),
        (m_7v8z, None, r"CRY2 Ref: \texttt{SHP656}", "PDB 7V8Z (25 hvy)", "#334155"),
        (None, "ITBM_12687", r"CRY2 Net \#1: \texttt{ITBM-12687}", "+35.16 kcal/mol; IFP 0.36", PAL["cry2"]),
        (None, "ITBM_06939", r"CRY2 IFP \#1: \texttt{ITBM-06939}", r"IFP 0.65; cutout $-5.65$", PAL["cry2"]),
        (None, "ITBM_33046", r"CRY2 Net/Lab \#2: \texttt{ITBM-33046}", "+17.22 kcal/mol; 2 labile", PAL["cry2"]),
    ]
    for idx_m, (m_obj, cid, ttl, sub, col_h) in enumerate(leaders_8):
        ax_m = fig.add_subplot(gs_bot[idx_m // 4, idx_m % 4])
        if idx_m == 0:
            panel_tag(ax_m, "d", x=-0.14, y=1.22)
        im2 = rdkit_mol_image(mol=m_obj, width=540, height=320, bond_lw=2.5, padding=0.05) if m_obj is not None else rdkit_mol_image(smiles_map[cid], width=540, height=320, bond_lw=2.5, padding=0.05)
        ax_m.imshow(im2); ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(col_h); sp.set_linewidth(0.85)
        ax_m.set_title(ttl, fontsize=4.8, pad=1.8)
        ax_m.text(0.50, -0.06, sub, transform=ax_m.transAxes, ha="center", va="top", fontsize=4.4, color=PAL["ink"])

    out_png = out_dir / "F9_itbm_displacement_orthogonality_and_leaders_2d.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.935, bottom=0.055)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 9 Commentary: Holo Crystal Water Displacement, Orthogonal ITbM Screening Space, and Top Mechanism Leaders\n\n"
        "- **Panel a**: Holo crystal modulators across `8` `CRY1` (`16` solvated pairs on `6KX4/7D0M`) and `5` `CRY2` (`7D0N`) PDBs preserve `WA1` and `WA2` (`0` displaced) while displacing `2` to `6` labile entrance waters.\n"
        "- **Panel b**: Linear mechanism map separating polarizable `5.0 Å` cutout poses from `0.00` to `0.60 kcal/mol` water-count fallbacks.\n"
        "- **Panel c**: `ProLIF` IFP (`0.382` `CRY1`; `0.395` `CRY2`) and 3D shape similarity (`0.305`; `0.371`) relative to `100 Å` shifted negative controls (`0.000`).\n"
        "- **Panel d**: 2D chemical structures for `KL001`, `SHP656`, and top single-isoform `ITbM` mechanism leaders (`ITBM-05169`, `ITBM-07761`, `ITBM-31109`, `ITBM-12687`, `ITBM-06939`, `ITBM-33046`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_holo_vs_apo_water_displacement.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_three_top10_lists.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_three_top10_lists.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_dual_isoform_minimax_pareto_shortlist.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT III, Figure 10: 3D Lead Overlays, ACT21 QM Clash Audit & All 10 Dual Leads
# ---------------------------------------------------------------------------

def draw_f10_dual_leads_3d_qm_cutout_audit_and_2d_gallery(
    out_dir: Path,
    cry_scenes: dict[str, tuple[np.ndarray, list[float], dict[str, list[float]]]],
) -> None:
    """Fig. 10 (Act III, Subsec 7b):
    (a, b) Co-aligned 3D docked overlays in CRY1 7DLI (ITBM-14823 vs KL001) and CRY2 7V8Z (ITBM-00155 vs SHP656),
    (c) ACT21 float64 MACE-POLAR-1M and UMA 5.0 A wet cutout energies per isoform exposing unrelaxed cross-isoform clashes,
    (d) Rule-11 complete 10-compound 2D gallery of all 10 dual-isoform minimax Pareto leads fully listed.
    """
    smiles_map = load_smiles_map()
    dual10 = sorted(read_csv(PDB_DIR / "data/pdb_dual_isoform_minimax_pareto_shortlist.csv"), key=lambda r: int(r["pareto_rank"]))
    qm0 = json.loads((ACT21_DIR / "data/thira_qm_receipts/qm_task_00.result.json").read_text(encoding="utf-8"))
    qm1 = json.loads((ACT21_DIR / "data/thira_qm_receipts/qm_task_01.result.json").read_text(encoding="utf-8"))
    mace_by_cx = {p["complex_id"]: float(p["eint_wet_kcal"]) for p in qm0["pose_energies"]}
    uma_by_cx = {p["complex_id"]: float(p["eint_wet_kcal"]) for p in qm1["pose_energies"]}

    fig = plt.figure(figsize=(183.0 / 25.4, 184.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(3, 1, height_ratios=[1.05, 0.72, 1.32], hspace=0.38)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.08)
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.32)
    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 5, subplot_spec=outer[2], hspace=0.42, wspace=0.12)

    for ci, (skey, tag_l, lcid, xname, ccol, cap) in enumerate([
        ("f10_cry1", "a", "ITBM-14823", "KL001", PAL["spo"], r"Docked start (\texttt{7DLI}): \texttt{ITBM-14823} vs \texttt{KL001}"),
        ("f10_cry2", "b", "ITBM-00155", "SHP656", "#0284C7", r"Docked start (\texttt{7V8Z}): \texttt{ITBM-00155} vs \texttt{SHP656}"),
    ]):
        im, v, co = cry_scenes[skey]; hh, ww = im.shape[:2]
        ax3 = fig.add_subplot(gs_top[0, ci]); panel_tag(ax3, tag_l, x=-0.04, y=1.05)
        cs = [
            {"tx": project_3d_to_pixel(co["WA1"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WA1"], v, ww, hh)[1], "bx_frac": 0.14, "by_frac": 0.14, "text": "WA1", "color": PAL["gcmc"]},
            {"tx": project_3d_to_pixel(co["WA2"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WA2"], v, ww, hh)[1], "bx_frac": 0.38, "by_frac": 0.10, "text": "WA2", "color": PAL["gcmc"]},
            {"tx": project_3d_to_pixel(co["WC"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WC"], v, ww, hh)[1], "bx_frac": 0.62, "by_frac": 0.10, "text": "WC", "color": PAL["cry1"]},
            {"tx": project_3d_to_pixel(co["WE"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["WE"], v, ww, hh)[1], "bx_frac": 0.87, "by_frac": 0.16, "text": "WE", "color": PAL["xtal"]},
            {"tx": project_3d_to_pixel(co["lig"], v, ww, hh)[0], "ty": project_3d_to_pixel(co["lig"], v, ww, hh)[1], "bx_frac": 0.16, "by_frac": 0.72, "text": lcid, "color": ccol},
            {"tx": project_3d_to_pixel(co[xname], v, ww, hh)[0], "ty": project_3d_to_pixel(co[xname], v, ww, hh)[1], "bx_frac": 0.84, "by_frac": 0.74, "text": xname, "color": "#475569"},
        ]
        ax3.imshow(overlay_callouts_on_image(Image.fromarray(im), cs, lbl_scale=0.031)); ax3.axis("off")
        ax3.text(0.50, -0.02, cap, transform=ax3.transAxes, ha="center", va="top", fontsize=6.0)

    # Panel c (split per isoform, NEVER averaged across CRY1 and CRY2): ACT21 unrelaxed 5.0 A QM wet cutout audit
    for iso_i, (iso, sid_lbl, ids_4, tag_c) in enumerate([
        ("CRY1", "7DLI", ["ITBM_13188", "ITBM_15966", "ITBM_18453", "KL001"], "c"),
        ("CRY2", "7V8Z", ["ITBM_13188", "ITBM_15966", "ITBM_18453", "SHP656"], "d"),
    ]):
        ax_q = fig.add_subplot(gs_mid[0, iso_i]); clean_ax(ax_q); panel_tag(ax_q, tag_c, x=-0.23, y=1.10)
        xq = np.arange(len(ids_4)); wb = 0.34
        mv = [mace_by_cx[f"{iso}_{cid}"] for cid in ids_4]
        uv = [uma_by_cx[f"{iso}_{cid}"] for cid in ids_4]
        ax_q.axhline(0.0, ls="--", lw=0.7, color="#64748B")
        ax_q.set_yscale("symlog", linthresh=80.0)
        ax_q.bar(xq - wb / 2, mv, width=wb, color=PAL["cry1"] if iso == "CRY1" else PAL["cry2"],
                 edgecolor="#1E293B", lw=0.55, label="MACE-POLAR-1M (FP64)")
        ax_q.bar(xq + wb / 2, uv, width=wb, color=PAL["polar"],
                 edgecolor="#1E293B", lw=0.55, label="UMA (FP32)")
        for xi, m_val in zip(xq, mv):
            yt = m_val * 1.45 if m_val > 80 else (m_val - 22.0 if m_val < 0 else m_val + 18.0)
            ax_q.text(xi - wb / 2, yt, f"{m_val:+.0f}", ha="center", va="center", fontsize=4.5,
                      color=PAL["clash"] if m_val > 200 else PAL["ink"])
        ax_q.set_xticks(xq)
        ax_q.set_xticklabels([cid.replace("ITBM_", "ITBM-") for cid in ids_4], rotation=18, ha="right", fontsize=5.2)
        ax_q.set_ylim(-240.0, 9500.0)
        ax_q.set_yticks([-100.0, 0.0, 100.0, 1000.0])
        ax_q.set_ylabel(rf"Rigid {iso} \texttt{{{sid_lbl}}} $\Delta E_{{\mathrm{{wet}}}}$ (kcal/mol)", fontsize=6.2)
        if iso_i == 0:
            ax_q.legend(frameon=False, loc="upper left", fontsize=4.8)

    # Panel e: Rule-11 complete 10-compound 2D gallery of ALL 10 dual-isoform minimax Pareto compounds
    for idx_d, r in enumerate(dual10):
        ax_m = fig.add_subplot(gs_bot[idx_d // 5, idx_d % 5])
        if idx_d == 0:
            panel_tag(ax_m, "e", x=-0.16, y=1.22)
        cid = r["compound_id"]
        rk = int(r["pareto_rank"])
        g1 = float(r["cry1_hydrated_gain_kcal"]); g2 = float(r["cry2_hydrated_gain_kcal"])
        c2_pdb = r["cry2_structure_id"].split("_")[1].upper()
        ec = PAL["clash"] if cid in ("ITBM_13188", "ITBM_18453") else (PAL["spo"] if cid == "ITBM_15966" else PAL["gold"])
        ax_m.imshow(rdkit_mol_image(smiles_map[cid], width=520, height=310, bond_lw=2.4, padding=0.06))
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(ec); sp.set_linewidth(0.85)
        ax_m.set_title(rf"Dual \#{rk}: \texttt{{{cid.replace('_', '-')}}}", fontsize=4.8, pad=1.8)
        s1 = "fb" if is_water_count_fallback(g1) else f"{g1:+.1f}"
        s2 = "fb" if is_water_count_fallback(g2) else f"{g2:+.1f}"
        ax_m.text(0.50, -0.06, f"C1 {s1}; C2({c2_pdb}) {s2}", transform=ax_m.transAxes, ha="center", va="top", fontsize=4.2, color=PAL["ink"])

    out_png = out_dir / "F10_dual_leads_3d_qm_cutout_audit_and_2d_gallery.png"
    fig.subplots_adjust(left=0.095, right=0.985, top=0.955, bottom=0.04)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 10 Commentary: Co-Aligned 3D Lead Poses, Polarizable Quantum Dual-Lead Cutout Audit, and Complete 10-Compound Dual Minimax Gallery\n\n"
        "- **Panels a, b**: Co-aligned 3D starting poses inside `CRY1 7DLI` (`ITBM-14823` vs `KL001`) and `CRY2 7V8Z` (`ITBM-00155` vs `SHP656`) preserving `WA1`, `WA2`, and `WC`.\n"
        "- **Panels c, d**: `ACT21` float64 `MACE-POLAR-1M` and FP32 `UMA` rigid `5.0 Å` wet cutout interaction energies plotted separately for `CRY1 7DLI` and `CRY2 7V8Z`. Polarizable cutouts expose rigid cross-isoform steric overlaps (`ITBM-13188` `+2545 kcal/mol` when transferred from `7EJ9` into compact `7V8Z`; `ITBM-18453` `+763 kcal/mol` in `7V8Z`; `ITBM-15966` `+1222 kcal/mol` fallback-masked overlap in rigid `7DLI` versus `-51.8 kcal/mol` in `7V8Z`).\n"
        "- **Panel e**: Complete 2D chemical structure gallery of all `10` dual-isoform minimax Pareto shortlist compounds (`ITBM-13188` through `ITBM-18453`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_dual_isoform_minimax_pareto_shortlist.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/thira_qm_receipts/qm_task_00.result.json`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/thira_qm_receipts/qm_task_01.result.json`.",
    )


# ---------------------------------------------------------------------------
# ACT III, Figure 11: Explicit-Water Trajectories, Refill & All 10 MD Leads 2D
# ---------------------------------------------------------------------------

def draw_f11_explicit_md_trajectories_refill_and_leads_2d(out_dir: Path) -> None:
    """Fig. 11 (Act III, Subsec 8a):
    (a, b) Per-isoform raw ligand heavy-atom RMSD vs ProLIF contact retention across 58 trajectories (+ ACT21 dual runs when adjudicated),
    (c) Blind empty-sphere WA1/WA2 refilling and paired SPO-minus-dry ProLIF retention with exact 95% CIs,
    (d) Rule-11 complete 10-compound 2D gallery of all 10 unrestrained paired-trajectory ITBM-* assay leads fully listed.
    """
    tc1 = read_csv(PDB_DIR / "data/pdb_traj_cry1_30.csv")
    tc2 = read_csv(PDB_DIR / "data/pdb_traj_cry2_28.csv")
    e4_c1 = [r for r in read_csv(TOP6_DIR / "data/cry1_compound_summary_6.csv") if int(r["is_crystal_control"]) == 0]
    e4_c2 = [r for r in read_csv(TOP6_DIR / "data/cry2_compound_summary_6.csv") if int(r["is_crystal_control"]) == 0]
    pdb_claims = {
        r["id"]: r
        for r in json.loads((PDB_DIR / "results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    top6_claims = {
        r["id"]: r
        for r in json.loads((TOP6_DIR / "results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    act21_c1_p = ACT21_DIR / "data/cry1_minimax_summary_3.csv"
    act21_c2_p = ACT21_DIR / "data/cry2_minimax_summary_3.csv"
    act21_c1 = read_csv(act21_c1_p) if act21_c1_p.is_file() else []
    act21_c2 = read_csv(act21_c2_p) if act21_c2_p.is_file() else []
    smiles_map = load_smiles_map()

    fig = plt.figure(figsize=(183.0 / 25.4, 152.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[0.95, 1.08], hspace=0.40)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.04, 1.04, 0.92], wspace=0.34)
    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 5, subplot_spec=outer[1], hspace=0.42, wspace=0.14)

    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.20, y=1.09)
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.20, y=1.09)
    ax_c = fig.add_subplot(gs_top[0, 2]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.24, y=1.09)

    styles = [
        ("arm_a_spo_gcmc_md", "spo_gcmc", "SPO+MD (5 ns)", PAL["spo"], "o"),
        ("arm_b_explicit_md", "spo_hydrated", "Paired SPO (5 ns)", PAL["cry1"], "s"),
        ("arm_b_explicit_md", "dry_emptied", "Paired Dry (5 ns)", PAL["cry2"], "^"),
        ("itbm_27p5ns_gcmc_md", "gcmc_27p5ns", r"C$\alpha$-restr. (27.5 ns)", PAL["polar"], "D"),
    ]
    for ax, rows, a21_rows, iso_lbl in [(ax_a, tc1, act21_c1, "CRY1"), (ax_b, tc2, act21_c2, "CRY2")]:
        raw_vals = [float(r["ligand_heavy_rmsd_A"]) for r in rows]
        raw_mean = float(np.mean(raw_vals))
        ax.axvline(raw_mean, ls="--", lw=0.8, color="#475569")
        for arm, hstate, lbl, col, mk in styles:
            sub = [r for r in rows if r["arm"] == arm and r["hydration_state"] == hstate]
            if sub:
                ax.scatter([float(r["ligand_heavy_rmsd_A"]) for r in sub],
                           [float(r["prolif_retention_vs_t0"]) for r in sub],
                           s=20, marker=mk, facecolor=col, edgecolor="white", lw=0.35, label=lbl)
        if a21_rows and "arm_a_lig_rmsd_A" in a21_rows[0] and "arm_a_prolif_ret" in a21_rows[0]:
            ax.scatter([float(r["arm_a_lig_rmsd_A"]) for r in a21_rows],
                       [float(r["arm_a_prolif_ret"]) for r in a21_rows],
                       s=28, marker="*", facecolor=PAL["gold"], edgecolor="#1E293B", lw=0.4, label="Dual 27.5 ns SPO")
        y_lbl = 0.06 if iso_lbl == "CRY2" else 0.66
        va_lbl = "bottom" if iso_lbl == "CRY2" else "top"
        ax.text(raw_mean + 0.14, y_lbl, rf"{iso_lbl} mean {raw_mean:.2f} \AA", fontsize=4.6, color="#334155", va=va_lbl)
        ax.set_xlabel(r"Ligand heavy-atom RMSD (\AA)")
        ax.set_ylabel("ProLIF contact retention")
        ax.set_xlim(0.4, 8.1); ax.set_ylim(-0.02, 0.72)
        if iso_lbl == "CRY2":
            ax.legend(frameon=False, loc="upper right", fontsize=4.4, handletextpad=0.25)

    # Panel c: Blind WA1/WA2 refilling + Paired SPO-minus-dry ProLIF retention (per isoform)
    act21_claims_p = ACT21_DIR / "results/claims.json"
    act21_claims = (
        {r["id"]: r for r in json.loads(act21_claims_p.read_text(encoding="utf-8")).get("relationships", [])}
        if act21_claims_p.is_file()
        else {}
    )
    c_recs = [
        (top6_claims["E4_CRY1_P1_arm_a_empty_sphere_refills_and_preserves_wa1_wa2_cry1"], "CRY1\n5 ns", PAL["spo"]),
        (top6_claims["E4_CRY2_P1_arm_a_empty_sphere_refills_and_preserves_wa1_wa2_cry2"], "CRY2\n5 ns", PAL["sky"]),
    ]
    if (
        "ACT21_CRY1_P1_combined9_arm_a_refills_and_preserves_wa1_wa2_cry1" in act21_claims
        and "ACT21_CRY2_P1_combined9_arm_a_refills_and_preserves_wa1_wa2_cry2" in act21_claims
    ):
        c_recs.extend([
            (act21_claims["ACT21_CRY1_P1_combined9_arm_a_refills_and_preserves_wa1_wa2_cry1"], "CRY1\nN=9", PAL["gold"]),
            (act21_claims["ACT21_CRY2_P1_combined9_arm_a_refills_and_preserves_wa1_wa2_cry2"], "CRY2\nN=9", PAL["polar"]),
        ])
    c_recs.extend([
        (pdb_claims["TRAJ_ARMB_CRY1_P1_spo_vs_dry_prolif_retention"], "CRY1\n$\\Delta$IFP", PAL["cry1"]),
        (pdb_claims["TRAJ_ARMB_CRY2_P1_spo_vs_dry_prolif_retention"], "CRY2\n$\\Delta$IFP", PAL["cry2"]),
    ])
    ax_c.axhline(0.0, ls="--", lw=0.75, color="#64748B")
    n_crecs = len(c_recs)
    for xi, (rec, _, col) in enumerate(c_recs):
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax_c.bar([xi], [est], width=0.52, color=col, alpha=0.85, edgecolor="#1E293B", lw=0.6)
        ax_c.errorbar([xi], [est], yerr=[[max(0.0, est - lo_c)], [max(0.0, hi_c - est)]],
                      fmt="none", ecolor="#0F172A", elinewidth=0.9, capsize=2.4, zorder=5)
        ax_c.text(xi, max(hi_c, est) + 0.03, f"{est:+.2f}" if xi >= n_crecs - 2 else f"{est:.2f}",
                  ha="center", va="bottom", fontsize=4.5 if n_crecs > 4 else 4.7, color=PAL["ink"])
    ax_c.set_xticks(np.arange(n_crecs)); ax_c.set_xticklabels([r[1] for r in c_recs], fontsize=4.6 if n_crecs > 4 else 5.0)
    ax_c.set_ylim(-0.14, 1.12); ax_c.set_ylabel(r"$W_{\mathrm{A1}}/W_{\mathrm{A2}}$ occ. or $\Delta$ProLIF")

    # Panel d: Rule-11 complete 10-compound 2D gallery of all 10 unrestrained paired-trajectory ITBM-* assay leads
    for row_i, (rows_5, iso_tag, ec_col) in enumerate([(e4_c1[:5], "CRY1", PAL["cry1"]), (e4_c2[:5], "CRY2", PAL["cry2"])]):
        for col_i, r in enumerate(rows_5):
            ax_m = fig.add_subplot(gs_bot[row_i, col_i])
            if row_i == 0 and col_i == 0:
                panel_tag(ax_m, "d", x=-0.16, y=1.22)
            cid = r["compound_id"]
            occ = float(r["arm_a_wa1_wa2_occ"])
            rmsd = float(r["arm_a_lig_rmsd_A"])
            sid_s = r["structure_id"].split("_")[1].upper()
            ax_m.imshow(rdkit_mol_image(smiles_map[cid], width=520, height=310, bond_lw=2.4, padding=0.06))
            ax_m.set_xticks([]); ax_m.set_yticks([])
            for sp in ax_m.spines.values():
                sp.set_visible(True); sp.set_edgecolor(ec_col); sp.set_linewidth(0.85)
            ax_m.set_title(rf"{iso_tag} ({sid_s}): \texttt{{{cid.replace('_', '-')}}}", fontsize=4.7, pad=1.8)
            ax_m.text(0.50, -0.06, rf"$W_{{\mathrm{{A}}}}$ {occ:.2f}; RMSD {rmsd:.2f} \AA",
                      transform=ax_m.transAxes, ha="center", va="top", fontsize=4.2, color=PAL["ink"])

    out_png = out_dir / "F11_explicit_md_trajectories_refill_and_leads_2d.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.94, bottom=0.05)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 11 Commentary: Explicit-Water CRY1 and CRY2 Trajectories, Blind WA1/WA2 Refilling, and All 10 Paired-Trajectory ITbM Leads\n\n"
        "- **Panels a, b**: Raw ligand heavy-atom RMSD versus `ProLIF` contact retention across `30` `CRY1` and `28` `CRY2` explicit-water trajectories (reported per isoform without cross-isoform averaging).\n"
        "- **Panel c**: Blind empty-sphere `WA1/WA2` refilling across primary (`0.84` `CRY1`, `0.62` `CRY2`, `p = 0.0312`) and combined `N = 9` (`0.87` `CRY1`, `0.73` `CRY2`, `p = 0.00391`) cohorts alongside paired `5.0 ns` `SPO-hydrated minus dry` `ProLIF` contact retention (`+0.073` `CRY1`, `+0.052` `CRY2`, zero-crossing `95%` intervals).\n"
        "- **Panel d**: 2D chemical structures of all `10` unrestrained paired-trajectory `ITbM` assay leads (`5` `CRY1` in `7DLI`, `5` `CRY2` in `7EJ9/7V8Z`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_traj_cry1_30.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_traj_cry2_28.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/cry1_combined_9.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/cry2_combined_9.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_top6_assay_leads_spo_md/data/cry1_compound_summary_6.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_top6_assay_leads_spo_md/data/cry2_compound_summary_6.csv`.",
    )


# ---------------------------------------------------------------------------
# ACT III, Figure 12: Packing Ceiling, CRY1 BEDROC20, CRY2 AUROC & All 8 Modulators
# ---------------------------------------------------------------------------

def draw_f12_packing_bedroc20_cry2_auroc_and_modulators_2d(out_dir: Path) -> None:
    """Fig. 12 (Act III, Subsec 8b):
    (a) 3D pocket packing fraction f_pack (0.85 cap vs larger native crystal activators),
    (b) 8-PDB CRY1 BEDROC20 contrasting positive heavy-atom count (0.942), dry GNINA (0.620), cutout/fallback (0.109), and shuffled null (0.107),
    (c) 5-PDB CRY2 AUROC (0.893 dry GNINA vs 0.577 cutout/fallback),
    (d) Rule-11 bottom 2D strip showing all 8 (<10) deposited holo CRY1 crystal modulators (6KX5..7WVA).
    """
    pdb18 = read_csv(PDB_DIR / "data/pdb_only_structures_18.csv")
    c1_top = read_csv(PDB_DIR / "data/pdb_cry1_three_top10_lists.csv")[:10]
    pdb_claims = {
        r["id"]: r
        for r in json.loads((PDB_DIR / "results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    e3_claims = {
        r["id"]: r
        for r in json.loads((EXP / "cry1_cry2_packing_ablation_and_cry2_bench/results/claims.json").read_text(encoding="utf-8")).get("relationships", [])
    }
    holo_c1_8 = sorted([r for r in pdb18 if r["isoform"] == "CRY1" and r["state"] == "holo"], key=lambda r: r["rcsb_pdb_code"])

    fig = plt.figure(figsize=(183.0 / 25.4, 142.0 / 25.4), dpi=300)
    outer = gridspec.GridSpec(2, 1, height_ratios=[0.92, 1.08], hspace=0.40)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[0.95, 1.25, 0.72], wspace=0.34)
    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 4, subplot_spec=outer[1], hspace=0.38, wspace=0.14)

    ax_a = fig.add_subplot(gs_top[0, 0]); clean_ax(ax_a); panel_tag(ax_a, "a", x=-0.22, y=1.10)
    ax_b = fig.add_subplot(gs_top[0, 1]); clean_ax(ax_b); panel_tag(ax_b, "b", x=-0.16, y=1.10)
    ax_c = fig.add_subplot(gs_top[0, 2]); clean_ax(ax_c); panel_tag(ax_c, "c", x=-0.26, y=1.10)

    nat_c1 = [float(r["packing_fraction"]) for r in pdb18 if r["isoform"] == "CRY1" and r["state"] == "holo"]
    nat_c2 = [float(r["packing_fraction"]) for r in pdb18 if r["isoform"] == "CRY2" and r["state"] == "holo"]
    lead_c1 = [float(r["packing_fraction"]) for r in c1_top]
    ax_a.axvline(0.85, ls="--", lw=0.85, color=PAL["xtal"], label=r"$f_{\mathrm{pack}} = 0.85$")
    ax_a.scatter(lead_c1, np.random.default_rng(7).normal(2.0, 0.06, len(lead_c1)), s=22, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.35, label="ITbM leads")
    ax_a.scatter(nat_c1, np.random.default_rng(11).normal(1.0, 0.06, len(nat_c1)), s=24, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label="CRY1 PDBs (8)")
    ax_a.scatter(nat_c2, np.random.default_rng(13).normal(0.0, 0.06, len(nat_c2)), s=24, marker="^", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label="CRY2 PDBs (5)")
    ax_a.set_yticks([0.0, 1.0, 2.0]); ax_a.set_yticklabels(["CRY2\nPDBs", "CRY1\nPDBs", "ITbM\nleads"], fontsize=5.0)
    ax_a.set_xlim(0.48, 1.05); ax_a.set_ylim(-0.55, 3.55)
    ax_a.set_xlabel(r"Packing fraction $f_{\mathrm{pack}}$")
    ax_a.legend(frameon=False, loc="upper left", fontsize=4.5)

    bed_specs = [
        ("PDB_BENCH8_STD2_neg_heavy_bedroc20", "Size\n($-$hvy)", PAL["dry"]),
        ("PDB_BENCH8_RC1_cluster_shuffled_bedroc20_CONTROL", "Shuffled\nnull", "#94A3B8"),
        ("PDB_BENCH8_P1_hydrated_gain_bedroc20", "Cutout\n/ fb", PAL["spo"]),
        ("PDB_BENCH8_STD1_dry_docking_bedroc20", "Dry\nGNINA", PAL["cry1"]),
        ("PDB_BENCH8_STD3_pos_heavy_bedroc20", "Heavy\n($+$large)", PAL["gold"]),
    ]
    xe = np.arange(len(bed_specs))
    for i, (cid, _, col) in enumerate(bed_specs):
        rec = pdb_claims[cid]
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax_b.bar([i], [est], width=0.56, color=col, edgecolor="#1E293B", lw=0.6)
        ax_b.errorbar([i], [est], yerr=[[max(0.0, est - lo_c)], [max(0.0, hi_c - est)]],
                      fmt="none", ecolor="#0F172A", elinewidth=0.9, capsize=2.2, zorder=5)
        ax_b.text(i, max(hi_c, est) + 0.025, f"{est:.2f}", ha="center", va="bottom", fontsize=4.9, color="#0F172A")
    ax_b.axhline(float(pdb_claims["PDB_BENCH8_P1_hydrated_gain_bedroc20"]["random_expectation"]), ls=":", lw=0.8, color="#475569")
    ax_b.set_xticks(xe); ax_b.set_xticklabels([s[1] for s in bed_specs], fontsize=5.0)
    ax_b.set_ylim(0.0, 1.15); ax_b.set_ylabel(r"8-PDB CRY1 $\mathrm{BEDROC}_{\alpha=20}$")

    for xi, (rec, col) in enumerate([
        (e3_claims["E3_P4_cry2_5crystal_hydrated_auroc"], PAL["spo"]),
        (e3_claims["E3_STD2_cry2_dry_cnn_auroc_STANDARD"], PAL["cry2"]),
    ]):
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax_c.bar([xi], [est], width=0.48, color=col, edgecolor="#1E293B", lw=0.6)
        ax_c.errorbar([xi], [est], yerr=[[max(0.0, est - lo_c)], [max(0.0, hi_c - est)]],
                      fmt="none", ecolor="#0F172A", elinewidth=0.9, capsize=2.2, zorder=5)
        ax_c.text(xi, max(hi_c, est) + 0.025, f"{est:.2f}", ha="center", va="bottom", fontsize=5.0, color="#0F172A")
    ax_c.axhline(0.50, ls=":", lw=0.8, color="#64748B")
    ax_c.set_xticks([0, 1]); ax_c.set_xticklabels(["Cutout\n/ fb", "Dry\nGNINA"], fontsize=5.0)
    ax_c.set_xlim(-0.55, 1.55); ax_c.set_ylim(0.0, 1.15); ax_c.set_ylabel("5-PDB CRY2 AUROC")

    # Panel d: Rule-11 bottom 2D strip of all 8 deposited holo CRY1 crystal modulators
    for idx_m, r in enumerate(holo_c1_8):
        ax_m = fig.add_subplot(gs_bot[idx_m // 4, idx_m % 4])
        if idx_m == 0:
            panel_tag(ax_m, "d", x=-0.14, y=1.22)
        sid = r["structure_id"]
        pdb_c = r["rcsb_pdb_code"]
        lig_n = r["ligand"]
        fpk = float(r["packing_fraction"])
        sdf_p = VER / f"structures/{sid}/inputs/ligand_pH7.sdf"
        mol_x = next(m for m in Chem.SDMolSupplier(str(sdf_p), removeHs=False) if m is not None)
        n_hvy = sum(1 for a in mol_x.GetAtoms() if a.GetAtomicNum() > 1)
        ax_m.imshow(rdkit_mol_image(mol=mol_x, width=540, height=320, bond_lw=2.5, padding=0.05))
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(PAL["cry1"]); sp.set_linewidth(0.85)
        ax_m.set_title(rf"\texttt{{{pdb_c}}}: \texttt{{{lig_n}}}", fontsize=4.9, pad=1.8)
        ax_m.text(0.50, -0.06, rf"{n_hvy} heavy atoms; $f_{{\mathrm{{pack}}}}={fpk:.2f}$",
                  transform=ax_m.transAxes, ha="center", va="top", fontsize=4.3, color=PAL["ink"])

    out_png = out_dir / "F12_packing_bedroc20_cry2_auroc_and_modulators_2d.png"
    fig.subplots_adjust(left=0.08, right=0.985, top=0.935, bottom=0.055)
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Figure 12 Commentary: Steric Packing Ceiling, CRY1 BEDROC20 Size-Confound Disclosure, CRY2 AUROC, and All 8 Holo CRY1 Crystal Modulators\n\n"
        "- **Panel a**: 3D pocket packing fraction `f_pack` comparing `0.85`-capped prospective `ITbM` leads against larger induced-fit holo crystal activators across `8` `CRY1` and `5` `CRY2` PDBs.\n"
        "- **Panel b**: `8`-PDB `CRY1` `BEDROC` (`alpha = 20`) comparing positive heavy-atom count (`0.942`, registered after initial screening), dry `GNINA CNN` (`0.620`), unrelaxed cutout/fallback (`0.109`), shuffled null (`0.107`), and negative heavy-atom count (`0.000`).\n"
        "- **Panel c**: `5`-PDB `CRY2` `AUROC` comparing dry `GNINA CNN` (`0.893`) against rigid cutout/fallback (`0.577`).\n"
        "- **Panel d**: 2D chemical structures, heavy-atom counts, and packing fractions for all `8` deposited holo `CRY1` crystal modulators (`6KX5`, `6KX6`, `6KX7`, `6LUE`, `7D19`, `7D1C`, `7DLI`, `7WVA`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_only_structures_18.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/results/claims.json`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_packing_ablation_and_cry2_bench/results/claims.json`.",
    )


# ---------------------------------------------------------------------------
# Hsp90 4-Regime Standalone Figure (kept for release_zip compatibility)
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
        ax2.scatter([float(r["steric_dist_A"]) for r in sub], [float(r["pocc_1p4a"]) for r in sub],
                    marker=mk, color=col, s=18, alpha=0.9, label=s_lbl.replace("_", " "))
    ax2.axvline(2.0, color=PAL["dry"], ls="--", lw=0.7)
    ax2.set_xlabel(r"Ligand-to-site clearance (\AA)"); ax2.set_ylabel("GCMC water occupancy")

    for sp_ax, skey, tag_l, cap in [
        (fig.add_subplot(gs_mid[0, 0]), "s_r1_c7", "c", r"Regime I (\texttt{C7}): intact 4-water network"),
        (fig.add_subplot(gs_mid[0, 1]), "s_r2_c9_c12", "d", r"Regime II (\texttt{C9}/\texttt{C12}): \textit{W902} displaced"),
        (fig.add_subplot(gs_bot[0, 0]), "s_r3_c16", "e", r"Regime III (\texttt{C16}): \textit{W901} replaced"),
        (fig.add_subplot(gs_bot[0, 1]), "s_r4_c17", "f", r"Regime IV (\texttt{C17}): \textit{W903} expelled, \textit{HOH A6} intact"),
    ]:
        im, vh, coh = hsp_scenes[skey]; w, h = im.shape[1], im.shape[0]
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
    fig.savefig(out_png, dpi=300); plt.close(fig)
    write_sidecar(
        out_png,
        "# Hsp90 3RLP Four-Regime Sequential Water Displacement and Steric Clearance\n\n"
        "- **Panels a, b**: GCMC water occupancy probability across `C7` to `C17` (`5` replicates) and `2.0 Å` steric clearance.\n"
        "- **Panels c to f**: Locked-camera 3D PyMOL views across Regimes I to IV (`W902`, `W901`, `W903`, `HOH A6`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_occupancy_and_gci_atlas/data/s0_hsp90_site_pairs.csv`.",
    )


# ---------------------------------------------------------------------------
# Supplementary Figures SF1..SF9 (Strict 3-Act Order, Every Molecule Listed)
# ---------------------------------------------------------------------------

def draw_supplementary_figures(out_dir: Path) -> None:
    """Render cohesive LaTeX-typeset Supplementary Figures SF1..SF9 in 3-Act order."""
    # SF1 (Act I/III estimators): GC-TI vs 1D MBAR parity, B1/B2 cadence, per-seed PME, 64-trial Rosenbluth parity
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
    ax1.set_xlabel(r"Thermodynamic integration $\Delta G$ (kcal/mol)"); ax1.set_ylabel(r"1D GC-MBAR $\Delta G$ (kcal/mol)"); ax1.legend(frameon=False, loc="upper left", fontsize=5.2)

    c1_b1 = [float(r["dg_mbar_b1_kcal_mol"]) for r in b12_c1_cad]; c1_b2 = [float(r["dg_mbar_b2_kcal_mol"]) for r in b12_c1_cad]
    c2_b1 = [float(r["dg_mbar_b1_kcal_mol"]) for r in b12_c2_cad]; c2_b2 = [float(r["dg_mbar_b2_kcal_mol"]) for r in b12_c2_cad]
    clo, chi = min(c1_b1 + c1_b2 + c2_b1 + c2_b2) - 1.5, max(c1_b1 + c1_b2 + c2_b1 + c2_b2) + 1.5; ax2.plot([clo, chi], [clo, chi], ls="--", lw=0.75, color="#94A3B8")
    ax2.scatter(c1_b1, c1_b2, s=20, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"CRY1 $B_1$ vs $B_2$")
    ax2.scatter(c2_b1, c2_b2, s=20, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label=r"CRY2 $B_1$ vs $B_2$")
    ax2.set_xlabel(r"$B_1$ cadence $\Delta G_{\mathrm{hyd}}$ (kcal/mol)"); ax2.set_ylabel(r"$B_2$ cadence $\Delta G_{\mathrm{hyd}}$ (kcal/mol)"); ax2.legend(frameon=False, loc="upper left", fontsize=5.2)

    sx = np.arange(len(e1_5m))
    ax3.plot(sx, [float(r["uniform_acc_pct"]) for r in e1_5m], "o--", color=PAL["dry"], lw=0.9, ms=3.5, label="Uniform Loch")
    ax3.plot(sx, [float(r["spo_v1_acc_pct"]) for r in e1_5m], "v:", color=PAL["cry1"], lw=0.95, ms=3.8, label="6D SPO-v1")
    ax3.plot(sx, [float(r["cavity_acc_pct"]) for r in e1_5m], "s-", color=PAL["polar"], lw=0.95, ms=3.5, label="3D Cavity")
    ax3.plot(sx, [float(r["spo_screened_acc_pct"]) for r in e1_5m], "^-", color=PAL["spo"], lw=1.15, ms=4.2, label=r"52$^\circ$ scr. ($\gamma$=0.25)")
    ax3.plot(sx, [float(r["spo_watdom_acc_pct"]) for r in e1_5m], "D-", color=PAL["gold"], lw=1.15, ms=3.8, label=r"52$^\circ$ unscr. ($\gamma$=1.0)")
    ax3.set_xticks(sx); ax3.set_xticklabels([f"S{i}" for i in sx]); ax3.set_ylim(-0.01, 0.45)
    ax3.set_xlabel("Independent trajectory seed"); ax3.set_ylabel(r"Coupled PME acceptance (\%)"); ax3.legend(frameon=False, fontsize=4.8, loc="upper left", ncol=2)

    rx = [float(r["discrete_rosenbluth_k64_joint_acc"]) for r in st16]; ry = [float(r["csbrt_joint_2stage_acc"]) for r in st16]
    ax4.plot([0, 1.03], [0, 1.03], ls="--", lw=0.75, color="#94A3B8"); ax4.scatter(rx, ry, s=24, facecolor=PAL["spo"], edgecolor="white", lw=0.4)
    ax4.set_xlabel("64-trial orientational bias acceptance"); ax4.set_ylabel("Continuum SPO-GCMC acceptance")
    sf1 = out_dir / "SF1_gci_mbar_cadence_and_spo_rosenbluth.png"
    fig.subplots_adjust(left=0.095, right=0.985, top=0.94, bottom=0.11, hspace=0.38, wspace=0.32); fig.savefig(sf1, dpi=300); plt.close(fig)
    write_sidecar(
        sf1,
        "# Fig. S1 Commentary: GC-TI vs 1D MBAR Parity, 44-Window B1/B2 Cadence Reproducibility, Per-Seed PME Acceptance, and Rosenbluth Parity\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_apo_holo_100cyc_44win_b1_b2/data/b1b2_cry1_6kx4_sites_24.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_apo_holo_100cyc_44win_b1_b2/data/b1b2_cry2_sites_48.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/spo_voxel_screened_water_fix/data/cry2_7v8z_cuda_pme_5mode_8.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cavity_dipole_literature_equivalence/data/state_formula_parity_16.csv`.",
    )

    # SF2 (Act II Subsec 3): 14 benchmark crystals F1, 2VOT/2CET/10GS 3D+2D, 15 PLA15 QM complexes, 14-receptor B-factor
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
    ax_a.set_ylabel(r"Water-site recovery $F_1$"); ax_a.legend(frameon=False, loc="upper right", ncol=3, fontsize=5.6)

    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.14)
    for idx, (code, tag_l, f1_txt) in enumerate([
        ("2VOT", "b", r"\texttt{2VOT} ($F_1=0.53$, LA $0.80$)"),
        ("2CET", "c", r"\texttt{2CET} ($F_1=0.26$, LA $0.67$)"),
        ("10GS", "d", r"\texttt{10GS} ($F_1=0.43$, 8 waters)"),
    ]):
        sub_gs = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_mid[0, idx], height_ratios=[1.35, 0.65], hspace=0.06)
        ax3 = fig.add_subplot(sub_gs[0]); panel_tag(ax3, tag_l, x=-0.04, y=1.08)
        rgb3, view3, res3 = _render_benchmark_3d_clean(f"bm_{code.lower()}", width=1200, height=900)
        ow3, oh3 = rgb3.shape[1], rgb3.shape[0]
        crop3, cx0, cy0 = _crop_box_white(rgb3, pad=18)
        ch3, cw3 = crop3.shape[0], crop3.shape[1]
        clist3 = _make_peripheral_callouts(res3, view3, ow3, oh3, cx0, cy0, cw3, ch3, avoid_bottom_right=False, color="#1E293B")
        ax3.imshow(overlay_callouts_on_image(Image.fromarray(crop3), clist3, lbl_scale=0.042)); ax3.axis("off")
        ax2d = fig.add_subplot(sub_gs[1]); ax2d.imshow(rdkit_mol_image(mol=pla_mols[code], width=620, height=280, bond_lw=2.5, padding=0.05))
        ax2d.set_xticks([]); ax2d.set_yticks([])
        for sp in ax2d.spines.values():
            sp.set_visible(True); sp.set_edgecolor("#CBD5E1"); sp.set_linewidth(0.75)
        ax2d.text(0.50, -0.08, f1_txt, transform=ax2d.transAxes, ha="center", va="top", fontsize=6.0)

    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.36)
    ax_e = fig.add_subplot(gs_bot[0, 0]); clean_ax(ax_e); panel_tag(ax_e, "e", x=-0.24, y=1.08)
    mx = [float(r["mace_asis_kcal_mol"]) for r in bm_mace]; mq = [float(r["reference_energy_kcal_mol"]) for r in bm_mace]
    mo = [float(r["orb_energy_kcal_mol"]) for r in bm_mace]; mu = [float(r["uma_charged_kcal_mol"]) for r in bm_mace]
    rho_qm, rho_orb, rho_uma = float(spearmanr(mx, mq)[0]), float(spearmanr(mx, mo)[0]), float(spearmanr(mx, mu)[0])
    lo, hi = min(mx + mq + mo + mu) - 18.0, max(mx + mq + mo + mu) + 18.0
    ax_e.plot([lo, hi], [lo, hi], ls="--", lw=0.75, color="#94A3B8")
    ax_e.scatter(mx, mq, s=24, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=rf"PLA15 QM ref. ($\rho={rho_qm:.2f}$)")
    ax_e.scatter(mx, mo, s=22, marker="^", facecolor=PAL["spo"], edgecolor="white", lw=0.35, label=rf"OrbMol-v2 ($\rho={rho_orb:.2f}$)")
    ax_e.scatter(mx, mu, s=22, marker="s", facecolor=PAL["polar"], edgecolor="white", lw=0.35, label=rf"UMA formal chg. ($\rho={rho_uma:.2f}$)")
    ax_e.set_xlabel(r"MACE-OFF23 medium $\Delta E_{\mathrm{int}}$ (kcal/mol)"); ax_e.set_ylabel(r"Reference / MLP $\Delta E_{\mathrm{int}}$ (kcal/mol)")
    ax_e.legend(frameon=False, loc="upper left", fontsize=5.0)

    ax_f = fig.add_subplot(gs_bot[0, 1]); clean_ax(ax_f); panel_tag(ax_f, "f", x=-0.18, y=1.08)
    hits = [r for r in bm_wat if float(r["found_gcmc"]) >= 0.5]; miss = [r for r in bm_wat if float(r["found_gcmc"]) < 0.5]
    ax_f.scatter([-float(r["b_z"]) for r in hits], [float(r["gcmc_nearest_occ"]) for r in hits], s=20, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.3, alpha=0.85, label="Recovered water site")
    ax_f.scatter([-float(r["b_z"]) for r in miss], [float(r["gcmc_nearest_occ"]) for r in miss], s=16, marker="o", facecolor="none", edgecolor=PAL["dry"], lw=0.6, alpha=0.7, label="Unmatched crystal site")
    ax_f.set_ylim(-0.08, 1.15); ax_f.set_xlabel(r"Thermal order $-z_{B}$ (SD units)"); ax_f.set_ylabel("Nearest GCMC site occupancy"); ax_f.legend(frameon=False, loc="upper left", fontsize=5.6)
    sf2 = out_dir / "SF2_pla15_benchmark_f1_3d_mace_bfactor.png"
    fig.subplots_adjust(left=0.095, right=0.985, top=0.955, bottom=0.065); fig.savefig(sf2, dpi=300); plt.close(fig)
    write_sidecar(
        sf2,
        "# Fig. S2 Commentary: 14 Benchmark Crystals Water F1, 2VOT/2CET/10GS 3D+2D Views, 15 PLA15 QM Complexes, and 100 K B-Factors\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_f1/data/f1_free.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/pla15_mace_uma_15sys.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/benchmark_water_bfactor_14rec.csv`.",
    )

    # SF3 (Act II/III NNPs): MACE-POLAR-1M vs UMA cross-potential parity + Hsp90 OBC2 baseline comparison
    c1_lowo = read_csv(PDB_DIR / "data/pdb_cry1_lowo_sites.csv"); c2_lowo = read_csv(PDB_DIR / "data/pdb_cry2_lowo_sites.csv")
    hsp_p = read_csv(EXP / "polarizable_vs_fixedcharge_threebody_bench/data/hsp90_3rlp_polar_obc2_bench.csv")
    e5_claims = {r["id"]: r for r in json.loads((EXP / "polarizable_vs_fixedcharge_threebody_bench/results/claims.json").read_text(encoding="utf-8")).get("relationships", [])}
    bm_claims = {r["id"]: r for r in json.loads((BM_DIR / "results/claims.json").read_text(encoding="utf-8")).get("relationships", [])}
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
    ax2.set_xlabel(r"MACE-POLAR wet $\Delta E_{\mathrm{int}}$ (kcal/mol)"); ax2.set_ylabel(r"UMA wet $\Delta E_{\mathrm{int}}$ (kcal/mol)")
    ax2.legend(frameon=False, loc="upper left", fontsize=5.0)
    hsp_bars = [
        (e5_claims["E5_STD2_hsp90_fixedcharge_mm_obc2_vs_exp_dg_STANDARD"], "MM\nOBC2\n" + r"($\rho$)", PAL["cry1"]),
        (e5_claims["E5_STD1_hsp90_neg_heavy_atoms_vs_exp_dg_STANDARD"], "$-N_{\\mathrm{hvy}}$\n\n" + r"($\rho$)", PAL["gold"]),
        (bm_claims["HSP_UMA_EXP_P1_uma_obc2_tracks_exp"], "UMA\nOBC2\n" + r"($r$)", PAL["polar"]),
        (e5_claims["E5_P4_hsp90_polar_obc2_hydrated_vs_exp_dg"], "M+U\nOBC2\n" + r"($\rho$)", PAL["spo"]),
        (bm_claims["HSP_UMA_RC1_permuted_null"], "Null\n\n" + r"($r$)", PAL["dry"]),
    ]
    ax3.axhline(0.0, ls="--", lw=0.75, color="#64748B")
    for hi_i, (rec, _, col) in enumerate(hsp_bars):
        est, lo_c, hi_c = float(rec["estimate"]), float(rec["ci_lo"]), float(rec["ci_hi"])
        ax3.bar([hi_i], [est], width=0.56, color=col, edgecolor="#1E293B", lw=0.6)
        ax3.errorbar([hi_i], [est], yerr=[[max(0.0, est - lo_c)], [max(0.0, hi_c - est)]],
                     fmt="none", ecolor="#0F172A", elinewidth=0.9, capsize=2.2, zorder=5)
        ax3.text(hi_i, max(hi_c, est) + 0.03, f"{est:.2f}", ha="center", va="bottom", fontsize=4.6, color="#0F172A")
    ax3.set_xticks(np.arange(len(hsp_bars))); ax3.set_xticklabels([b[1] for b in hsp_bars], fontsize=4.3)
    ax3.set_ylim(-0.55, 1.18); ax3.set_ylabel(r"Corr. vs Hsp90 $\Delta G_{\mathrm{bind}}$")
    sf3 = out_dir / "SF3_mace_vs_uma_cross_potential_parity.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.22, wspace=0.44); fig.savefig(sf3, dpi=300); plt.close(fig)
    write_sidecar(
        sf3,
        "# Fig. S3 Commentary: MACE-POLAR-1M vs UMA Cross-Potential Parity and Hsp90 11-Ligand OBC2 Baseline Comparison\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_lowo_sites.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_lowo_sites.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/polarizable_vs_fixedcharge_threebody_bench/data/hsp90_3rlp_polar_obc2_bench.csv`.",
    )

    # SF4 (Act II Subsec 4): 8-target Water-Set Ligand RMSE, CHK1 vs BRD4 edges, and EV-A71 Rep 1..3 divergence
    chk_brd = read_csv(BM_DIR / "data/waterset_chk1_brd4_edges.csv")
    ws_rmse = read_csv(BM_DIR / "data/waterset_8target_rmse.csv")
    ev71 = read_csv(EXP / "ev71_standard_accuracy/data/ligands.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(183.0 / 25.4, 82.0 / 25.4), dpi=300,
                                         gridspec_kw={"width_ratios": [0.95, 1.15, 0.95], "wspace": 0.50})
    for ax, tl in [(ax1, "a"), (ax2, "b"), (ax3, "c")]:
        clean_ax(ax); panel_tag(ax, tl, x=(-0.34 if tl == "b" else -0.22), y=1.08)
    ws_ord = sorted(ws_rmse, key=lambda r: float(r["rmse_reduction_kcal"]), reverse=True)
    xa1 = np.arange(len(ws_ord))
    ax1.bar(xa1 - 0.18, [float(r["openfe_dg_rmse_kcal"]) for r in ws_ord], width=0.35, color=PAL["dry"], label="Dry OpenFE")
    ax1.bar(xa1 + 0.18, [float(r["fepplus_dg_rmse_kcal"]) for r in ws_ord], width=0.35, color=PAL["spo"], label="Water-aware")
    t_lbl_s3 = {"hsp90_kung": "Hsp90-K", "hsp90_woodhead": "Hsp90-W", "scyt_dehyd": "Scytalone", "urokinase": "Urokinase", "thrombin": "Thrombin", "taf12": "TAF1(2)", "chk1": "CHK1", "brd4": "BRD4"}
    ax1.set_xticks(xa1); ax1.set_xticklabels([t_lbl_s3.get(r["target"], r["target"]) for r in ws_ord], rotation=38, ha="right", fontsize=4.8)
    ax1.set_ylabel(r"Ligand $\Delta G$ RMSE (kcal/mol)"); ax1.legend(frameon=False, loc="upper right", fontsize=4.8)
    cb_ord = sorted(chk_brd, key=lambda r: float(r["fepplus_minus_openfe_abs_err_kcal"]), reverse=True)
    yc = np.arange(len(cb_ord))
    ax2.barh(yc - 0.17, [float(r["openfe_abs_err_kcal"]) for r in cb_ord], height=0.33, color=PAL["dry"], label="Dry")
    ax2.barh(yc + 0.17, [float(r["fepplus_abs_err_kcal"]) for r in cb_ord], height=0.33, color=PAL["cry2"], label="Water-aware")
    short_e = [f"{r['target'].upper()} " + re.sub(r"\s*\([^)]*\)", "", r["edge_id"].split("__", 1)[1]).replace(" docked", "").replace("cmpd ", "C").replace(" pose 2", "").replace(" torsion adjust", "").replace("__to__", r"$\to$") for r in cb_ord]
    ax2.set_yticks(yc); ax2.set_yticklabels(short_e, fontsize=4.1); ax2.set_xlabel(r"$|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax2.legend(frameon=False, loc="upper right", fontsize=4.6)
    evx = [float(r["dg_exp_kcal_mol"]) for r in ev71]; ev1 = [float(r["fep_rep1_dg_kcal_mol"]) for r in ev71]; ev2 = [float(r["fep_rep2_dg_kcal_mol"]) for r in ev71]; ev3 = [float(r["fep_rep3_dg_kcal_mol"]) for r in ev71]
    r2_1, r2_2, r2_3 = pearson_r2(evx, ev1)[1], pearson_r2(evx, ev2)[1], pearson_r2(evx, ev3)[1]
    ax3.plot([-11.5, -4.0], [-11.5, -4.0], ls="--", lw=0.75, color="#94A3B8")
    ax3.scatter(evx, ev1, s=14, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.3, label=rf"Rep 1 ($R^2={r2_1:.2f}$)")
    ax3.scatter(evx, ev2, s=14, marker="v", facecolor=PAL["cry2"], edgecolor="white", lw=0.3, label=rf"Rep 2 ($R^2={r2_2:.2f}$)")
    ax3.scatter(evx, ev3, s=13, marker="s", facecolor=PAL["cry1"], edgecolor="white", lw=0.3, label=rf"Rep 3 ($R^2={r2_3:.2f}$)")
    ax3.set_xlim(-11.4, -6.3); ax3.set_ylim(-11.8, -3.6)
    ax3.set_xlabel(r"Exp. $\Delta G$ (kcal/mol)"); ax3.set_ylabel(r"Pred. $\Delta G$ (kcal/mol)"); ax3.legend(frameon=False, loc="upper left", fontsize=4.8)
    sf4 = out_dir / "SF4_waterset_8target_and_chk1_brd4_edges.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.89, bottom=0.22); fig.savefig(sf4, dpi=300); plt.close(fig)
    write_sidecar(
        sf4,
        "# Fig. S4 Commentary: 8-Target Water-Set Ligand RMSE, Per-Edge CHK1 vs BRD4 Forensics, and EV-A71 Three-Replicate Divergence\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/waterset_8target_rmse.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/waterset_chk1_brd4_edges.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy/data/ligands.csv`.",
    )

    # SF5 (Act II Subsec 5): Hsp90 all-13 per-edge error bars, ddG parity, and ACT22b 22-window overlap gain
    edges = read_csv(EXP / "hsp90_3rlp_openfe/data/full_campaign_edges.csv")
    hsp_all = read_csv(BM_DIR / "data/hsp90_all13_corr.csv")
    hsp22 = read_csv(HSP22_DIR / "data/openfe_22win_tasks.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(183.0 / 25.4, 78.0 / 25.4), dpi=300,
                                         gridspec_kw={"width_ratios": [1.15, 0.95, 0.92], "wspace": 0.42})
    for ax, tl in [(ax1, "a"), (ax2, "b"), (ax3, "c")]:
        clean_ax(ax); panel_tag(ax, tl, x=(-0.28 if tl == "a" else -0.22), y=1.08)
    ed_ord = sorted(edges, key=lambda r: abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])))
    yi = np.arange(len(ed_ord))
    dry_e = [abs(float(r["unseeded_dry_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in ed_ord]
    gcm_e = [abs(float(r["gcmc_seeded_ddg_kcal"]) - float(r["exp_ddg_kcal"])) for r in ed_ord]
    e_lbls = [r["edge_id"].replace("hsp90_cmpd_", "C").replace("__to__cmpd_", r"$\to$C") for r in ed_ord]
    ax1.barh(yi - 0.17, dry_e, height=0.33, color=PAL["dry"], edgecolor="#1E293B", lw=0.4, label="Dry")
    ax1.barh(yi + 0.17, gcm_e, height=0.33, color=PAL["spo"], edgecolor="#1E293B", lw=0.4, label="GCMC")
    ax1.set_yticks(yi); ax1.set_yticklabels(e_lbls, fontsize=4.8); ax1.set_xlabel(r"$|\Delta\Delta G - \Delta\Delta G_{\mathrm{exp}}|$ (kcal/mol)")
    ax1.legend(frameon=False, loc="lower right", fontsize=4.8)

    ex_h = [float(r["exp_ddg_kcal"]) for r in hsp_all]
    ax2.plot([-3.8, 6.4], [-3.8, 6.4], ls="--", lw=0.75, color="#94A3B8")
    ax2.scatter(ex_h, [float(r["unseeded_dry_ddg_kcal"]) for r in hsp_all], s=18, marker="s", facecolor=PAL["dry"], edgecolor="white", lw=0.35, label=r"Dry ($R^2=0.21$)")
    ax2.scatter(ex_h, [float(r["gcmc_seeded_ddg_kcal"]) for r in hsp_all], s=20, marker="o", facecolor=PAL["spo"], edgecolor="white", lw=0.35, label=r"GCMC ($R^2=0.41$)")
    ax2.scatter([float(r["exp_ddg_kcal"]) for r in hsp_all if r["regime"] == "dewet_structural"],
                [float(r["gcmc_seeded_ddg_kcal"]) for r in hsp_all if r["regime"] == "dewet_structural"],
                s=26, marker="^", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=r"Dewet 6 ($R^2=0.82$)")
    ax2.set_ylim(-5.2, 11.2); ax2.set_xlabel(r"Exp. $\Delta\Delta G$ (kcal/mol)"); ax2.set_ylabel(r"Pred. $\Delta\Delta G$ (kcal/mol)")
    ax2.legend(frameon=False, loc="upper left", fontsize=4.6)

    x22 = np.arange(len(hsp22))
    ax3.axhline(0.03, ls="--", lw=0.8, color=PAL["clash"], label="0.03 floor")
    ax3.bar(x22, [float(r["min_adj_overlap"]) for r in hsp22], width=0.64,
            color=[PAL["cry2"] if "cmpd_13" in r["edge_id"] else PAL["spo"] for r in hsp22], edgecolor="#1E293B", lw=0.45)
    ax3.set_xticks(x22); ax3.set_xticklabels([f"T{r['task']}" for r in hsp22], rotation=45, ha="right", fontsize=4.5)
    ax3.set_ylim(0.0, 0.14); ax3.set_ylabel(r"22-win min $\lambda$ overlap"); ax3.legend(frameon=False, loc="upper right", fontsize=4.8)
    sf5 = out_dir / "SF5_hsp90_edges_ddg_parity_and_22win.png"
    fig.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.20); fig.savefig(sf5, dpi=300); plt.close(fig)
    write_sidecar(
        sf5,
        "# Fig. S5 Commentary: Hsp90 3RLP Per-Edge Errors, Dewetting ddG Parity, and 22-Window OpenFE Overlap Verification\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/full_campaign_edges.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/hsp90_all13_corr.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/data/openfe_22win_tasks.csv`.",
    )

    # SF6 (Act III Subsec 6): 18-PDB CRY1 & CRY2 pocket volumes, GCMC vs X-ray waters, and cavity-vs-water scatters
    pdb18 = read_csv(PDB_DIR / "data/pdb_only_structures_18.csv")
    c1_v = read_csv(PDB_DIR / "data/pdb_cry1_holo_volume_waters_8.csv"); c2_v = read_csv(PDB_DIR / "data/pdb_cry2_holo_volume_waters_5.csv")
    fig = plt.figure(figsize=(183.0 / 25.4, 74.0 / 25.4), dpi=300)
    outer6 = gridspec.GridSpec(1, 3, width_ratios=[1.16, 1.12, 0.96], wspace=0.40)
    ax1 = fig.add_subplot(outer6[0, 0]); clean_ax(ax1); panel_tag(ax1, "a", x=-0.18, y=1.08)
    gs_b6 = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer6[0, 1], height_ratios=[1.0, 1.0], hspace=0.22)
    ax2_top = fig.add_subplot(gs_b6[0, 0]); clean_ax(ax2_top); panel_tag(ax2_top, "b", x=-0.20, y=1.18)
    ax2_bot = fig.add_subplot(gs_b6[1, 0]); clean_ax(ax2_bot)
    ax3 = fig.add_subplot(outer6[0, 2]); clean_ax(ax3); panel_tag(ax3, "c", x=-0.22, y=1.08)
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
    ax1.set_ylim(0.0, 860.0); ax1.set_ylabel(r"Pocket volume ($\mathrm{\AA}^3$)"); ax1.legend(frameon=False, loc="upper left", fontsize=4.5)

    vc = c1_v + c2_v; xv = np.arange(len(vc))
    wat_cnts = [float(r["n_inner_pocket_waters"]) for r in vc]; gcmc_cnts = [float(r["gcmc_post_t0_mean_waters"]) for r in vc]
    cols_v = [PAL["cry1"] if r["isoform"] == "CRY1" else PAL["cry2"] for r in vc]
    ax2_top.bar(xv, gcmc_cnts, width=0.62, color=cols_v, edgecolor="#1E293B", lw=0.5)
    ax2_top.set_xticks(xv); ax2_top.set_xticklabels([]); ax2_top.set_ylim(0.0, 34.0); ax2_top.set_yticks([0, 10, 20, 30]); ax2_top.set_ylabel("GCMC waters", fontsize=5.6)
    ax2_top.legend(handles=[Patch(facecolor=PAL["cry1"], edgecolor="#1E293B", lw=0.4, label="CRY1 (8)"), Patch(facecolor=PAL["cry2"], edgecolor="#1E293B", lw=0.4, label="CRY2 (5)")],
                   frameon=False, loc="upper right", ncol=2, fontsize=4.2)
    ax2_bot.bar(xv, wat_cnts, width=0.62, color=cols_v, edgecolor="#1E293B", lw=0.5)
    for xi, wc in zip(xv, wat_cnts):
        if wc == 0.0:
            ax2_bot.text(xi, 0.14, "0", ha="center", va="bottom", fontsize=4.0, color="#475569")
    ax2_bot.set_ylim(0.0, 4.9); ax2_bot.set_yticks([0, 2, 4])
    ax2_bot.set_xticks(xv); ax2_bot.set_xticklabels([r["structure_id"].split("_")[1].upper() for r in vc], rotation=52, ha="right", fontsize=4.3); ax2_bot.set_ylabel("X-ray waters", fontsize=5.6)

    v1_s = np.array([float(r["pocket_cavity_volume_A3"]) for r in c1_v], dtype=float); w1_s = np.array([float(r["gcmc_post_t0_mean_waters"]) for r in c1_v], dtype=float)
    v2_s = np.array([float(r["pocket_cavity_volume_A3"]) for r in c2_v], dtype=float); w2_s = np.array([float(r["gcmc_post_t0_mean_waters"]) for r in c2_v], dtype=float)
    r1_s, r2_s = float(spearmanr(v1_s, w1_s)[0]), float(spearmanr(v2_s, w2_s)[0])
    ax3.scatter(v1_s, w1_s, s=22, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label=rf"CRY1 ($\rho={r1_s:+.2f}$)")
    ax3.scatter(v2_s, w2_s, s=24, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label=rf"CRY2 ($\rho={r2_s:.2f}$)")
    ax3.set_xlim(290.0, 595.0); ax3.set_ylim(20.6, 30.8); ax3.set_xlabel(r"Cavity volume ($\mathrm{\AA}^3$)"); ax3.set_ylabel("GCMC waters"); ax3.legend(frameon=False, loc="upper right", fontsize=4.6)
    sf6 = out_dir / "SF6_pdb18_volumes_and_water_counts.png"
    fig.subplots_adjust(left=0.068, right=0.985, top=0.90, bottom=0.22); fig.savefig(sf6, dpi=300); plt.close(fig)
    write_sidecar(
        sf6,
        "# Fig. S6 Commentary: Deposited 18-PDB CRY1 and CRY2 Pocket Cavity Volumes, Inner Crystal Waters, and GCMC Water Counts\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_only_structures_18.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_holo_volume_waters_8.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_holo_volume_waters_5.csv`.",
    )

    # SF7 (Act III Subsec 6): CRY1 Trp399 & CRY2 Trp417 Ramachandran (phi, psi) vs (chi1, chi2) + consensus B-factor
    trp1 = read_csv(TRP_DIR / "data/cry1_crystals_10.csv")
    trp2 = read_csv(TRP_DIR / "data/cry2_crystals_8.csv")
    c1_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv")
    c2_sites = read_csv(EXP / "cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300)
    for ax, tl in [(ax1, "a"), (ax2, "b"), (ax3, "c")]:
        clean_ax(ax); panel_tag(ax, tl, x=-0.22, y=1.08)
    ax1.scatter([float(r["phi_crystal_deg"]) for r in trp1], [float(r["psi_crystal_deg"]) for r in trp1],
                s=22, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label="CRY1 Trp399 (10)")
    ax1.scatter([float(r["phi_crystal_deg"]) for r in trp2], [float(r["psi_crystal_deg"]) for r in trp2],
                s=22, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label="CRY2 Trp417 (8)")
    ax1.set_xlim(-82.0, -45.0); ax1.set_ylim(-68.0, -35.0)
    ax1.set_xlabel(r"Backbone $\phi$ (deg)"); ax1.set_ylabel(r"Backbone $\psi$ (deg)"); ax1.legend(frameon=False, loc="upper left", fontsize=4.8)

    ax2.scatter([float(r["chi1_crystal_deg"]) for r in trp1], [float(r["chi2_crystal_deg"]) for r in trp1],
                s=22, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label="CRY1 Trp399")
    ax2.scatter([float(r["chi1_crystal_deg"]) for r in trp2], [float(r["chi2_crystal_deg"]) for r in trp2],
                s=22, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label="CRY2 Trp417")
    ax2.set_xlabel(r"Side-chain $\chi_1$ (deg)"); ax2.set_ylabel(r"Side-chain $\chi_2$ (deg)"); ax2.legend(frameon=False, loc="lower left", fontsize=4.8)

    ax3.scatter([float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 1], [float(r["p_cryst"]) for r in c1_sites if int(r["non_labile"]) == 1],
                s=22, marker="o", facecolor=PAL["cry1"], edgecolor="white", lw=0.35, label="CRY1 conserved")
    ax3.scatter([float(r["mean_b_norm"]) for r in c1_sites if int(r["non_labile"]) == 0], [float(r["p_cryst"]) for r in c1_sites if int(r["non_labile"]) == 0],
                s=20, marker="o", facecolor="none", edgecolor=PAL["cry1"], lw=0.85, label="CRY1 labile")
    ax3.scatter([float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 1], [float(r["p_cryst"]) for r in c2_sites if int(r["non_labile"]) == 1],
                s=22, marker="s", facecolor=PAL["cry2"], edgecolor="white", lw=0.35, label="CRY2 conserved")
    ax3.scatter([float(r["mean_b_norm"]) for r in c2_sites if int(r["non_labile"]) == 0], [float(r["p_cryst"]) for r in c2_sites if int(r["non_labile"]) == 0],
                s=20, marker="s", facecolor="none", edgecolor=PAL["cry2"], lw=0.85, label="CRY2 labile")
    ax3.set_xlim(0.7, 4.3); ax3.set_ylim(-0.05, 1.15)
    ax3.set_xlabel(r"Normalized B-factor $\langle B_{\mathrm{norm}} \rangle$"); ax3.set_ylabel("Cross-crystal site occupancy"); ax3.legend(frameon=False, loc="upper right", fontsize=4.5)
    sf7 = out_dir / "SF7_trp399_trp417_rotamers_and_dihedrals.png"
    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.22, wspace=0.40); fig.savefig(sf7, dpi=300); plt.close(fig)
    write_sidecar(
        sf7,
        "# Fig. S7 Commentary: CRY1 Trp399 and CRY2 Trp417 Helical Backbone Dihedrals, Side-Chain Rotamers, and Consensus Water B-Factors\n\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_trp399_dihedrals_and_affinity/data/cry1_crystals_10.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_trp399_dihedrals_and_affinity/data/cry2_crystals_8.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_nonlabile_water_gci/data/cry1_consensus_sites.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_nonlabile_water_gci/data/cry2_consensus_sites.csv`.",
    )

    # SF8 (Act III Subsec 7/8): Complete 25-card 2D Gallery (Top-10 CRY1 network + Top-10 CRY2 network + 5 27.5-ns C-alpha-restrained MD leads)
    sf8 = out_dir / "SF8_all_nominated_itbm_leads_2d_gallery.png"
    sm_map = load_smiles_map()
    c1_net = [r for r in read_csv(PDB_DIR / "data/pdb_cry1_three_top10_lists.csv") if r["list_kind"] == "network"][:10]
    c2_net = [r for r in read_csv(PDB_DIR / "data/pdb_cry2_three_top10_lists.csv") if r["list_kind"] == "network"][:10]
    fig8, axes8 = plt.subplots(5, 5, figsize=(183.0 / 25.4, 162.0 / 25.4), dpi=300)
    for row_grp, rows_10, iso_tag, ec_col in [
        (0, c1_net, "CRY1", PAL["cry1"]),
        (2, c2_net, "CRY2", PAL["cry2"]),
    ]:
        for idx_l, r in enumerate(rows_10):
            ax_m = axes8[row_grp + (idx_l // 5), idx_l % 5]
            cid = r["compound_id"]
            g_val = float(r["hydrated_vs_dry_gain_kcal"])
            ifp_val = float(r["prolif_ifp_tanimoto"])
            ax_m.imshow(rdkit_mol_image(sm_map[cid], width=520, height=310, bond_lw=2.4, padding=0.06))
            ax_m.set_xticks([]); ax_m.set_yticks([])
            for sp in ax_m.spines.values():
                sp.set_visible(True); sp.set_edgecolor(ec_col); sp.set_linewidth(0.85)
            lbl_g = f"fallback {g_val:.2f}" if is_water_count_fallback(g_val) else f"cutout {g_val:+.2f}"
            ax_m.set_title(rf"{iso_tag} \#{idx_l + 1}: \texttt{{{cid.replace('_', '-')}}}", fontsize=4.7, pad=1.8)
            ax_m.text(0.50, -0.06, f"{lbl_g}; IFP {ifp_val:.2f}", transform=ax_m.transAxes, ha="center", va="top", fontsize=4.1, color=PAL["ink"])
    md27_5 = [
        ("ITBM_14823", "MD CRY1 7DLI", "27.5 ns C-alpha MD"),
        ("ITBM_00155", "MD CRY1/CRY2", "27.5 ns C-alpha MD"),
        ("ITBM_14400", "MD CRY1/CRY2", "27.5 ns C-alpha MD"),
        ("ITBM_07761", r"CRY1 IFP \#1", "IFP 0.67; fb 0.60"),
        ("ITBM_31109", r"CRY1 Lab \#1", "8 labile; fb 0.60"),
    ]
    for col_i, (cid, rec_lbl, sub_lbl) in enumerate(md27_5):
        ax_m = axes8[4, col_i]
        ax_m.imshow(rdkit_mol_image(sm_map[cid], width=520, height=310, bond_lw=2.4, padding=0.06))
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(PAL["polar"]); sp.set_linewidth(0.85)
        ax_m.set_title(rf"{rec_lbl}: \texttt{{{cid.replace('_', '-')}}}", fontsize=4.7, pad=1.8)
        ax_m.text(0.50, -0.06, sub_lbl, transform=ax_m.transAxes, ha="center", va="top", fontsize=4.1, color=PAL["ink"])
    fig8.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.04, wspace=0.14, hspace=0.42)
    fig8.savefig(sf8, dpi=300); plt.close(fig8)
    write_sidecar(
        sf8,
        "# Fig. S8 Commentary: Complete 25-Compound 2D Gallery of Top-10 CRY1 Network, Top-10 CRY2 Network, 27.5 ns MD, and Top IFP/Labile ITbM Leads\n\n"
        "- **Overview**: Freshly rendered 2D chemical structures for all `10` `CRY1` network nominations (`ITBM-05169` to `ITBM-31979`), all `10` `CRY2` network nominations (`ITBM-12687` to `ITBM-12398`), all `3` `27.5 ns` `C-alpha`-restrained `MD` leads (`ITBM-14823`, `ITBM-00155`, `ITBM-14400`), and `CRY1` rank-1 `IFP` and labile leaders (`ITBM-07761`, `ITBM-31109`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_three_top10_lists.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_three_top10_lists.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_traj_cry1_30.csv`.",
    )

    # SF9 (Act III Subsec 8): Per-crystal 8-PDB CRY1 BEDROC20, 5-PDB CRY2 AUROC, and all 5 holo CRY2 crystal modulators 2D strip
    bed8 = read_csv(PDB_DIR / "data/pdb_cry1_8crystal_per_structure_benchmark.csv")
    holo_c2_5 = sorted([r for r in pdb18 if r["isoform"] == "CRY2" and r["state"] == "holo"], key=lambda r: r["rcsb_pdb_code"])
    e3_claims = {r["id"]: r for r in json.loads((EXP / "cry1_cry2_packing_ablation_and_cry2_bench/results/claims.json").read_text(encoding="utf-8")).get("relationships", [])}
    c2_hyd_auc = float(e3_claims["E3_P4_cry2_5crystal_hydrated_auroc"]["estimate"])
    c2_dry_auc = float(e3_claims["E3_STD2_cry2_dry_cnn_auroc_STANDARD"]["estimate"])

    fig9 = plt.figure(figsize=(183.0 / 25.4, 108.0 / 25.4), dpi=300)
    outer9 = gridspec.GridSpec(2, 1, height_ratios=[1.05, 0.85], hspace=0.42)
    gs9_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer9[0], width_ratios=[1.45, 0.65], wspace=0.28)
    gs9_bot = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer9[1], wspace=0.14)

    ax1 = fig9.add_subplot(gs9_top[0, 0]); clean_ax(ax1); panel_tag(ax1, "a", x=-0.12, y=1.10)
    ax2 = fig9.add_subplot(gs9_top[0, 1]); clean_ax(ax2); panel_tag(ax2, "b", x=-0.24, y=1.10)
    bx = np.arange(len(bed8))
    ax1.bar(bx - 0.25, [float(r["bedroc20_hydrated_gain"]) for r in bed8], width=0.24, color=PAL["spo"], edgecolor="#1E293B", lw=0.55, label=r"Cutout $\Delta E$ / fb")
    ax1.bar(bx, [float(r["bedroc20_dry"]) for r in bed8], width=0.24, color=PAL["cry1"], edgecolor="#1E293B", lw=0.55, label="Dry GNINA CNN")
    ax1.bar(bx + 0.25, [float(r["bedroc20_pos_heavy"]) for r in bed8], width=0.24, color=PAL["gold"], edgecolor="#1E293B", lw=0.55, label="Heavy atoms ($+$)")
    ax1.set_xticks(bx); ax1.set_xticklabels([r["rcsb_pdb_code"] for r in bed8], fontsize=6.0); ax1.set_ylim(0.0, 1.15)
    ax1.set_ylabel(r"Within-crystal $\mathrm{BEDROC}_{\alpha=20}$"); ax1.legend(frameon=False, loc="upper left", ncol=3, fontsize=5.0, columnspacing=0.8)

    ax2.axhline(0.50, ls=":", lw=0.8, color="#94A3B8")
    ax2.bar([0, 1], [c2_hyd_auc, c2_dry_auc], width=0.48, color=[PAL["spo"], PAL["cry2"]], edgecolor="#1E293B", lw=0.65)
    ax2.text(0, c2_hyd_auc + 0.02, f"{c2_hyd_auc:.2f}", ha="center", va="bottom", fontsize=5.8, color="#065F46")
    ax2.text(1, c2_dry_auc + 0.02, f"{c2_dry_auc:.2f}", ha="center", va="bottom", fontsize=5.8, color=PAL["cry2"])
    ax2.set_xticks([0, 1]); ax2.set_xticklabels(["Cutout / fb\n(rigid CRY2)", "Dry CNN\ndocking"], fontsize=5.6)
    ax2.set_ylim(0.0, 1.08); ax2.set_ylabel("5-PDB CRY2 AUROC")

    for idx_m, r in enumerate(holo_c2_5):
        ax_m = fig9.add_subplot(gs9_bot[0, idx_m])
        if idx_m == 0:
            panel_tag(ax_m, "c", x=-0.16, y=1.22)
        sid = r["structure_id"]; pdb_c = r["rcsb_pdb_code"]; lig_n = r["ligand"]; fpk = float(r["packing_fraction"])
        sdf_p = VER / f"structures/{sid}/inputs/ligand_pH7.sdf"
        mol_x = next(m for m in Chem.SDMolSupplier(str(sdf_p), removeHs=False) if m is not None)
        n_hvy = sum(1 for a in mol_x.GetAtoms() if a.GetAtomicNum() > 1)
        ax_m.imshow(rdkit_mol_image(mol=mol_x, width=520, height=310, bond_lw=2.4, padding=0.06))
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True); sp.set_edgecolor(PAL["cry2"]); sp.set_linewidth(0.85)
        ax_m.set_title(rf"\texttt{{{pdb_c}}}: \texttt{{{lig_n}}}", fontsize=4.8, pad=1.8)
        ax_m.text(0.50, -0.06, rf"{n_hvy} hvy; $f_{{\mathrm{{pack}}}}={fpk:.2f}$", transform=ax_m.transAxes, ha="center", va="top", fontsize=4.2, color=PAL["ink"])

    sf9 = out_dir / "SF9_per_crystal_cry1_bedroc20_and_cry2_auroc.png"
    fig9.subplots_adjust(left=0.08, right=0.985, top=0.92, bottom=0.07); fig9.savefig(sf9, dpi=300); plt.close(fig9)
    write_sidecar(
        sf9,
        "# Fig. S9 Commentary: Per-Crystal 8-PDB CRY1 BEDROC20, 5-PDB CRY2 AUROC, and All 5 Deposited Holo CRY2 Crystal Modulators\n\n"
        "- **Overview**: Within-crystal `BEDROC20` across all `8` holo `CRY1` PDBs (`8/8` topped by positive heavy-atom count `0.942` vs `0.620` dry `GNINA`), `5`-PDB `CRY2` `AUROC`, and 2D structures for all `5` deposited holo `CRY2` crystal modulators (`4MLP`, `6KX8`, `7EJ9`, `7V8Y`, `7V8Z`).\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_8crystal_per_structure_benchmark.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_only_structures_18.csv`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_packing_ablation_and_cry2_bench/results/claims.json`.",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("results/figs"))
    ap.add_argument("--out-stats", type=Path, default=Path("results/journal_summary_stats.json"))
    ap.add_argument("--only", nargs="*", default=None, help="Optional subset: F2 F3 F4 F5 F6 F7 F8 F9 F10 F11 F12 SF HSP90")
    args = ap.parse_args(argv)

    configure_latex()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    targets = set(args.only) if args.only else {"F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "F10", "F11", "F12", "SF", "HSP90"}

    if not args.only or "STATS" in targets:
        stats = compute_all_summary_stats()
        args.out_stats.parent.mkdir(parents=True, exist_ok=True)
        args.out_stats.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")

    cry_scenes = None
    if targets & {"F7", "F8", "F10"}:
        cry_scenes = _render_cry_master_scenes()
    hsp_scenes = None
    if targets & {"F2", "F6", "HSP90"}:
        hsp_scenes = _render_hsp90_master_scenes()

    if "F2" in targets and hsp_scenes is not None:
        draw_f2_active_gci_rex_and_boundaries(out_dir, hsp_scenes)
    if "F3" in targets:
        draw_f3_spo_gcmc_mechanism_and_ev71_hysteresis(out_dir)
    if "F4" in targets:
        draw_f4_benchmark_holo_water_f1_3d_and_nnp(out_dir)
    if "F5" in targets:
        draw_f5_rbfe_waterset_ev71_forensics_and_top10_2d(out_dir)
    if "F6" in targets and hsp_scenes is not None:
        draw_f6_hsp90_network_4regime_3d_clash_and_22win(out_dir, hsp_scenes)
    if "F7" in targets and cry_scenes is not None:
        draw_f7_cry1_cry2_pdb18_pockets_wall_pme_and_f1(out_dir, cry_scenes)
    if "F8" in targets and cry_scenes is not None:
        draw_f8_cry_site_gci_loro_and_trp399_switch(out_dir, cry_scenes)
    if "F9" in targets:
        draw_f9_itbm_displacement_orthogonality_and_leaders_2d(out_dir)
    if "F10" in targets and cry_scenes is not None:
        draw_f10_dual_leads_3d_qm_cutout_audit_and_2d_gallery(out_dir, cry_scenes)
    if "F11" in targets:
        draw_f11_explicit_md_trajectories_refill_and_leads_2d(out_dir)
    if "F12" in targets:
        draw_f12_packing_bedroc20_cry2_auroc_and_modulators_2d(out_dir)
    if "SF" in targets:
        draw_supplementary_figures(out_dir)
    if "HSP90" in targets and hsp_scenes is not None:
        draw_standalone_hsp90_4regime_and_packet(out_dir, hsp_scenes)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
