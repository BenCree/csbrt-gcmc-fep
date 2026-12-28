#!/usr/bin/env python3
"""Build a self-contained deliverable data packet for EV-A71 2A HS001 1.60 ns/window uniform Loch GCI."""

from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import zipfile

from PIL import Image, ImageDraw, ImageFont

FONT_REG = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
FONT_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"


def _load_font(size_px: int, *, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = (
        [FONT_BOLD, "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"]
        if bold
        else [FONT_REG, "/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf"]
    )
    for p in candidates:
        if Path(p).is_file():
            return ImageFont.truetype(p, size_px)
    return ImageFont.load_default()


def _parse_commentary(commentary_md: Path) -> tuple[str, list[str], str]:
    lines = [
        ln.strip() for ln in commentary_md.read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    title = lines[0].lstrip("# ").strip() if lines else commentary_md.stem
    bullets: list[str] = []
    source_line = f"Source: {commentary_md.resolve()}"
    for ln in lines[1:]:
        clean = ln.lstrip("- ").replace("**", "").replace("`", "").strip()
        if clean.lower().startswith("figure file:"):
            source_line = clean
            continue
        bullets.append(clean)
    return title, bullets[:5], source_line


def append_explanation_strip_to_png(
    src_png: Path,
    dst_png: Path,
    title: str,
    bullets: list[str],
    source_line: str,
) -> None:
    """Append a bottom explanation strip only to deliverable packet PNG copies."""
    with Image.open(src_png) as im_in:
        base = im_in.convert("RGB")
    w, h0 = base.size
    scale = max(0.85, w / 2200.0)
    f_title = _load_font(int(round(27 * scale)), bold=True)
    f_body = _load_font(int(round(21 * scale)), bold=False)
    f_src = _load_font(int(round(18 * scale)), bold=False)

    pad_x = int(round(36 * scale))
    pad_top = int(round(24 * scale))
    pad_bot = int(round(26 * scale))
    line_gap = int(round(8 * scale))
    bullet_gap = int(round(11 * scale))
    probe = ImageDraw.Draw(Image.new("RGB", (w, 100)))
    max_text_w = w - 2 * pad_x

    def _wrap_pixel(text: str, font: object, prefix: str = "") -> list[str]:
        words = text.split()
        out_lines: list[str] = []
        cur = prefix
        for word in words:
            cand = (cur + " " + word).strip() if cur.strip() else (cur + word)
            tb = probe.textbbox((0, 0), cand, font=font)
            if (tb[2] - tb[0]) <= max_text_w or not cur.strip():
                cur = cand
            else:
                out_lines.append(cur)
                cur = "    " + word
        if cur.strip():
            out_lines.append(cur)
        return out_lines

    def _line_h(font: object) -> int:
        tb = probe.textbbox((0, 0), "Ag|", font=font)
        return int(tb[3] - tb[1])

    title_lines = _wrap_pixel(title, f_title)
    bullet_blocks = [_wrap_pixel(b, f_body, prefix="* ") for b in bullets]
    src_lines = _wrap_pixel(source_line, f_src)

    lh_t, lh_b, lh_s = _line_h(f_title), _line_h(f_body), _line_h(f_src)
    strip_h = pad_top + len(title_lines) * (lh_t + line_gap) + int(round(10 * scale))
    for blk in bullet_blocks:
        strip_h += len(blk) * (lh_b + line_gap) + bullet_gap
    strip_h += int(round(8 * scale)) + len(src_lines) * (lh_s + line_gap) + pad_bot
    strip_h = max(strip_h, 240)

    combined = Image.new("RGB", (w, h0 + strip_h), (248, 250, 252))
    combined.paste(base, (0, 0))
    draw = ImageDraw.Draw(combined)
    draw.rectangle([0, h0, w, h0 + 5], fill=(15, 23, 42))
    draw.rectangle([0, h0 + 5, int(round(10 * scale)), h0 + strip_h], fill=(3, 105, 161))

    y = h0 + pad_top
    for tl in title_lines:
        draw.text((pad_x, y), tl, fill=(15, 23, 42), font=f_title)
        y += lh_t + line_gap
    y += int(round(8 * scale))
    for blk in bullet_blocks:
        for bl in blk:
            draw.text((pad_x, y), bl, fill=(30, 41, 59), font=f_body)
            y += lh_b + line_gap
        y += bullet_gap - line_gap
    y += int(round(6 * scale))
    for sl in src_lines:
        draw.text((pad_x, y), sl, fill=(71, 85, 105), font=f_src)
        y += lh_s + line_gap

    dst_png.parent.mkdir(parents=True, exist_ok=True)
    combined.save(dst_png, dpi=(300, 300))


def build_packet(exp_dir: Path) -> None:
    pkt_dir = exp_dir / "results" / "ev71_hs001_1p6ns_uniform_gci_packet"
    fig_out = pkt_dir / "figures"
    data_out = pkt_dir / "data"
    str_out = pkt_dir / "structures"
    for d in (fig_out, data_out, str_out):
        d.mkdir(parents=True, exist_ok=True)

    fig_stems = [
        "d1_ev71_uniform_1p6ns_vs_baselines_hysteresis",
        "d1_ev71_thermo_and_estimators",
        "companion_d1_ev71_3d_pocket_waters",
        "d1_uniform_1p6ns_staging_audit",
    ]
    for stem in fig_stems:
        src_png = exp_dir / "figures" / f"{stem}.png"
        src_md = exp_dir / "figures" / f"{stem}.commentary.md"
        title, bullets, src_line = _parse_commentary(src_md)
        append_explanation_strip_to_png(
            src_png, fig_out / f"{stem}_explained.png", title, bullets, src_line
        )
        shutil.copy2(src_md, fig_out / f"{stem}.commentary.md")

    for rel in (
        "data/d1_gpu_task_receipts_16.csv",
        "data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv",
        "results/claims.json",
        "cluster/d1_uniform_16_tasks.tsv",
    ):
        src = exp_dir / rel
        if src.is_file():
            shutil.copy2(src, data_out / src.name)

    for pdb in (
        exp_dir
        / "data/final_pdbs/ev71_2a_hs001/uniform_permeable/wet_init/seed_00/window_40/ev71hs1_d1_wet_s00-gci-final.pdb",
        exp_dir
        / "data/final_pdbs/ev71_2a_hs001/uniform_permeable/dry_init/seed_00/window_40/ev71hs1_d1_dry_s00-gci-final.pdb",
    ):
        if pdb.is_file():
            shutil.copy2(pdb, str_out / pdb.name)

    readme = pkt_dir / "README.md"
    readme.write_text(
        "# EV-A71 2A HS001 1.60 ns/Window 44-Window Uniform Loch GCI Deliverable Packet\n\n"
        "- `figures/*_explained.png`: Plain-English footer copies of all Stage-1 and Stage-2 figures.\n"
        "- `data/`: Source CSV tables (`d1_gpu_task_receipts_16.csv`, `d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv`), task manifest, and `claims.json`.\n"
        "- `structures/`: Final `B = -7.5` (`window_40`) `seed_00` wet-start and dry-start PDB snapshots.\n",
        encoding="utf-8",
    )

    zip_final = exp_dir / "results" / "ev71_hs001_1p6ns_uniform_gci_packet.zip"
    zip_tmp = exp_dir / "results" / "ev71_hs001_1p6ns_uniform_gci_packet.zip.tmp"
    with zipfile.ZipFile(zip_tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fpath in sorted(pkt_dir.rglob("*")):
            if fpath.is_file():
                zf.write(fpath, arcname=str(fpath.relative_to(exp_dir / "results")))
    with zipfile.ZipFile(zip_tmp, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"Zip integrity check failed on member {bad}")
    zip_tmp.chmod(0o644)
    zip_tmp.replace(zip_final)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=Path("."))
    args = ap.parse_args()
    build_packet(args.exp_dir.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
