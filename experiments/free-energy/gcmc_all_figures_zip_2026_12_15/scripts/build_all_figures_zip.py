"""Build and verify the master all-figures zip across 18 GCMC paper and defense experiments."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import shutil
import struct
import sys
import tempfile
import zipfile
import zlib
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

CLAIMCHECK_ROOT = Path("/home/ben/code/claimcheck")
if str(CLAIMCHECK_ROOT) not in sys.path:
    sys.path.insert(0, str(CLAIMCHECK_ROOT))

from claimcheck import figures_zip  # noqa: E402

MM = 1.0 / 25.4
FIG_W_IN = 183 * MM
FIG_H_IN = 120 * MM
DPI = 300

EXPERIMENTS: list[tuple[str, Path]] = [
    (
        "defense",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/spo_voxel_screened_water_fix"),
    ),
    (
        "defense",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_unconfounded_apo_holo_gci"),
    ),
    (
        "defense",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_packing_ablation_and_cry2_bench"),
    ),
    (
        "defense",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_top6_assay_leads_spo_md"),
    ),
    (
        "defense",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/polarizable_vs_fixedcharge_threebody_bench"),
    ),
    (
        "defense",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_spo_bidirectional_hysteresis_closure"),
    ),
    (
        "paper_audit",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_paper"),
    ),
    (
        "paper_audit",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_paper_gpu_cost"),
    ),
    (
        "upstream",
        Path("/home/ben/code/shared/data/cry1_cry2_verified_structures"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_holo_water_f1"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cavity_dipole_loch_cry_acceptance"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_fad_gci_titrations"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_mace_uma_interactions"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_itbm_water_leads"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/paired_bidirectional_hysteresis_d3d4"),
    ),
    (
        "upstream",
        Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_recent_figures_structure_companions"),
    ),
]


def make_png_bytes(width: int = 32, height: int = 24, rgb: tuple[int, int, int] = (20, 90, 50)) -> bytes:
    """Create a valid minimal RGB PNG for synthetic verification fixtures."""
    def _chunk(ctype: bytes, payload: bytes) -> bytes:
        crc = zlib.crc32(ctype + payload) & 0xFFFFFFFF
        return struct.pack(">I", len(payload)) + ctype + payload + struct.pack(">I", crc)

    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    row = b"\x00" + bytes(rgb) * width
    idat = zlib.compress(row * height)
    return (
        b"\x89PNG\r\n\x1a\n"
        + _chunk(b"IHDR", ihdr)
        + _chunk(b"IDAT", idat)
        + _chunk(b"IEND", b"")
    )


def _write_fixture_context(proj: Path, name: str, declared_fig: str | None = None) -> None:
    fig_line = f'figure = "{declared_fig}"\n' if declared_fig else ""
    ctx = (
        f'[project]\nname = "{name}"\n\n'
        '[[datasets]]\nid = "d"\norigin = "computed"\nfiles = ["data/rows.csv"]\n\n'
        '[[variables]]\ndataset = "d"\nname = "a"\nunit = "1"\n\n'
        '[[variables]]\ndataset = "d"\nname = "b"\nunit = "1"\n\n'
        '[[relationships]]\nid = "R1"\nx = "d.a"\ny = "d.b"\nkind = "correlation"\n'
        f'method = "spearman"\nclaimed = 1.0\n{fig_line}'
    )
    (proj / "context.toml").write_text(ctx, encoding="utf-8")


def run_clean_and_defect_fixtures() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Execute 10 clean and 10 planted-defect checks against `claimcheck.figures_zip`."""
    clean_rows: list[dict[str, Any]] = []
    defect_rows: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="gcmc_figzip_fixtures_") as tmp:
        root = Path(tmp)

        for idx in range(1, 11):
            fid = f"clean_{idx:02d}"
            proj = root / fid
            (proj / "figures" / "claims").mkdir(parents=True)
            _write_fixture_context(
                proj,
                fid,
                declared_fig="figures/main.png" if idx % 2 == 0 else None,
            )
            (proj / "README.md").write_text(f"# {fid}\n", encoding="utf-8")
            (proj / "figures" / "main.png").write_bytes(make_png_bytes(64 + idx * 8, 48 + idx * 4))
            (proj / "figures" / "main.commentary.md").write_text(
                f"# {fid}\nPlain caption for {fid}.\n", encoding="utf-8"
            )
            if idx % 3 == 0:
                (proj / "figures" / "extra.pdf").write_bytes(b"%PDF-1.4\n%fixture\n")
            if idx % 4 == 0:
                (proj / "figures" / "extra.svg").write_text("<svg></svg>\n", encoding="utf-8")
            (proj / "figures" / "claims" / "R1.png").write_bytes(make_png_bytes(40, 30))

            out_zip = root / f"{fid}.zip"
            accepted = 0
            detail = "ok"
            try:
                info = figures_zip.build_figures_zip(
                    [proj],
                    out_zip,
                    annotated_copies=(idx >= 6),
                )
                with zipfile.ZipFile(out_zip, "r") as zf:
                    if zf.testzip() is None and info["n_figures"] >= 1:
                        accepted = 1
            except Exception as exc:  # noqa: BLE001
                detail = str(exc)
            clean_rows.append({"fixture_id": fid, "accepted": accepted, "detail": detail})

        defect_specs = [
            ("defect_01_zero_figures", "zero_figures"),
            ("defect_02_commentary_only", "commentary_only"),
            ("defect_03_missing_declared_fig", "missing_declared"),
            ("defect_04_bad_png_signature", "bad_sig"),
            ("defect_05_truncated_png", "truncated_png"),
            ("defect_06_zero_width_ihdr", "zero_width"),
            ("defect_07_zero_height_ihdr", "zero_height"),
            ("defect_08_zero_byte_pdf", "zero_pdf"),
            ("defect_09_zero_byte_svg", "zero_svg"),
            ("defect_10_corrupt_zip_crc", "corrupt_zip"),
        ]
        for did, mode in defect_specs:
            proj = root / did
            (proj / "figures").mkdir(parents=True)
            _write_fixture_context(
                proj,
                did,
                declared_fig="figures/missing.png" if mode == "missing_declared" else None,
            )
            if mode == "commentary_only":
                (proj / "figures" / "note.commentary.md").write_text("# No figure\n", encoding="utf-8")
            elif mode == "missing_declared":
                (proj / "figures" / "other.png").write_bytes(make_png_bytes(32, 24))
            elif mode == "bad_sig":
                (proj / "figures" / "bad.png").write_bytes(b"NOTAPNG_12345678901234567890")
            elif mode == "truncated_png":
                (proj / "figures" / "short.png").write_bytes(b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR")
            elif mode == "zero_width":
                hdr = b"\x89PNG\r\n\x1a\n" + struct.pack(">I", 13) + b"IHDR" + struct.pack(">IIBBBBB", 0, 20, 8, 2, 0, 0, 0)
                (proj / "figures" / "zw.png").write_bytes(hdr)
            elif mode == "zero_height":
                hdr = b"\x89PNG\r\n\x1a\n" + struct.pack(">I", 13) + b"IHDR" + struct.pack(">IIBBBBB", 20, 0, 8, 2, 0, 0, 0)
                (proj / "figures" / "zh.png").write_bytes(hdr)
            elif mode == "zero_pdf":
                (proj / "figures" / "empty.pdf").write_bytes(b"")
            elif mode == "zero_svg":
                (proj / "figures" / "empty.svg").write_bytes(b"")
            elif mode == "corrupt_zip":
                (proj / "figures" / "ok.png").write_bytes(make_png_bytes(32, 24))

            out_zip = root / f"{did}.zip"
            accepted = 0
            detail = "refused"
            if mode == "corrupt_zip":
                figures_zip.build_figures_zip([proj], out_zip)
                raw = bytearray(out_zip.read_bytes())
                raw[len(raw) // 2] ^= 0xFF
                out_zip.write_bytes(bytes(raw))
                try:
                    with zipfile.ZipFile(out_zip, "r") as zf:
                        if zf.testzip() is None:
                            accepted = 1
                except Exception as exc:  # noqa: BLE001
                    detail = f"refused:{type(exc).__name__}"
            else:
                try:
                    figures_zip.build_figures_zip([proj], out_zip)
                    accepted = 1
                    detail = "unexpected_pass"
                except figures_zip.FigureZipError as exc:
                    detail = str(exc)
            defect_rows.append({"defect_id": did, "accepted": accepted, "detail": detail})

    return clean_rows, defect_rows


def _snapshot_source_pngs(exp_dirs: list[Path]) -> dict[Path, tuple[str, float]]:
    snap: dict[Path, tuple[str, float]] = {}
    for exp in exp_dirs:
        for rel_dir in ("figures", "results/figs", "results/latex/figures"):
            base = exp / rel_dir
            if not base.is_dir():
                continue
            for p in sorted(base.rglob("*.png")):
                if p.is_file():
                    snap[p] = (
                        hashlib.sha256(p.read_bytes()).hexdigest(),
                        p.stat().st_mtime,
                    )
    return snap


def _draw_inventory_figure(
    inv_rows: list[dict[str, Any]],
    out_png: Path,
    out_md: Path,
) -> None:
    plt.rcParams.update({"font.size": 7.0, "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"]})
    fig, ax = plt.subplots(figsize=(FIG_W_IN, FIG_H_IN), dpi=DPI)

    groups = [("defense", "#1f77b4", "Defense (E1..E6)"), ("paper_audit", "#d62728", "Paper and cost audit"), ("upstream", "#2ca02c", "Upstream campaign")]
    xs = [r["canonical_bytes"] / (1024.0 * 1024.0) for r in inv_rows]
    ys = [r["archived_bytes"] / (1024.0 * 1024.0) for r in inv_rows]
    max_mb = max(max(xs), max(ys)) * 1.08

    ax.plot([0.0, max_mb], [0.0, max_mb], linestyle="--", color="#555555", linewidth=0.6, label="y = x identity")
    for gtag, color, label in groups:
        sub = [r for r in inv_rows if r["group_tag"] == gtag]
        ax.scatter(
            [r["canonical_bytes"] / (1024.0 * 1024.0) for r in sub],
            [r["archived_bytes"] / (1024.0 * 1024.0) for r in sub],
            s=36,
            color=color,
            edgecolors="#111111",
            linewidths=0.4,
            label=label,
            zorder=3,
        )

    ax.set_xlabel("Canonical figure bytes on disk (MiB)")
    ax.set_ylabel("Archived canonical bytes in zip (MiB)")
    ax.set_xlim(0.0, max_mb)
    ax.set_ylim(0.0, max_mb)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout(pad=0.4)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=DPI)
    plt.close(fig)

    out_md.write_text(
        "# Canonical vs Archived Figure Bytes Across 18 GCMC Experiments\n\n"
        "Each point shows one experiment (`experiment_id` resampling unit) across 18 directories.\n"
        "The x axis plots canonical figure bytes on disk (MiB) before packaging.\n"
        "The y axis plots uncompressed canonical bytes read back from "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/exports/gcmc_all_figures_2026-12-15.zip` (MiB).\n"
        "Blue points mark defense experiments, red points mark paper audits, and green points mark upstream experiments.\n"
        "The dashed grey line marks `y = x` byte identity.\n"
        "This plot omits error bars because byte totals measure exact file sizes.\n",
        encoding="utf-8",
    )


def _wrap_panel_label(name: str, max_chars: int = 18) -> str:
    """Wrap an underscore-delimited identifier so every line is at most `max_chars`."""
    lines: list[str] = []
    cur = ""
    for part in name.split("_"):
        token = part if not cur else f"_{part}"
        if len(cur) + len(token) <= max_chars:
            cur += token
        else:
            if cur:
                lines.append(cur)
            while len(part) > max_chars:
                lines.append(part[:max_chars])
                part = part[max_chars:]
            cur = part
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def _draw_companion_top10_strip(
    inv_rows: list[dict[str, Any]],
    exp_map: dict[str, Path],
    out_png: Path,
    out_md: Path,
) -> None:
    top10 = sorted(inv_rows, key=lambda r: (-r["n_figures"], -r["canonical_bytes"], r["experiment_id"]))[:10]
    plt.rcParams.update({"font.size": 7.0, "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"]})
    fig, axes = plt.subplots(2, 5, figsize=(FIG_W_IN, 125 * MM), dpi=DPI)
    companion_entries: list[tuple[dict[str, Any], str]] = []

    for ax, row in zip(axes.ravel(), top10, strict=True):
        exp_dir = exp_map[row["experiment_id"]]
        cand_pngs = sorted((exp_dir / "figures").glob("*.png"))
        if not cand_pngs:
            cand_pngs = sorted((exp_dir / "results" / "figs").glob("*.png"))
        if not cand_pngs:
            cand_pngs = sorted((exp_dir / "figures" / "claims").glob("*.png"))
        lead_png = cand_pngs[0]
        with Image.open(lead_png) as img:
            ax.imshow(img.convert("RGB"))
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_linewidth(0.5)
            sp.set_color("#444444")
        short_id = _wrap_panel_label(row["experiment_id"].replace("cry1_cry2_", ""), max_chars=18)
        ax.set_xlabel(f"{short_id}\n{row['n_figures']} figs ({row['n_annotated']} ann)", fontsize=5.0)
        companion_entries.append((row, str(lead_png)))

    fig.subplots_adjust(left=0.05, right=0.98, top=0.98, bottom=0.14, wspace=0.28, hspace=0.45)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=DPI)
    plt.close(fig)

    table_rows = "\n".join(
        f"| `{row['experiment_id']}` | `{lead_path}` | `{row['n_figures']}` | `{row['n_annotated']}` |"
        for row, lead_path in companion_entries
    )
    out_md.write_text(
        "# Companion Top-10 Experiment Lead-Figure Strip\n\n"
        "The 10 panels show lead figure thumbnails for the top 10 of 18 experiments ranked by canonical figure count.\n"
        "Each panel label lists the short experiment name, canonical figure count, and annotated copy count.\n"
        "This figure omits error bars because counts come directly from disk and zip manifests.\n\n"
        "| Experiment | Lead Figure | Canonical Figures | Annotated Copies |\n"
        "| :--- | :--- | :---: | :---: |\n"
        f"{table_rows}\n",
        encoding="utf-8",
    )


def build_bundle(
    *,
    zip_out: Path,
    manifest_out: Path,
    sha256_out: Path,
    deliverable_zip_out: Path,
    out_data_dir: Path,
    out_fig_dir: Path,
) -> None:
    exp_dirs = [p for _, p in EXPERIMENTS]
    group_by_name = {p.name: tag for tag, p in EXPERIMENTS}
    exp_map = {p.name: p for p in exp_dirs}

    before_snap = _snapshot_source_pngs(exp_dirs)
    info = figures_zip.build_figures_zip(
        exp_dirs,
        zip_out,
        manifest_out=manifest_out,
        sha256_out=sha256_out,
        annotated_copies=True,
    )
    after_snap = _snapshot_source_pngs(exp_dirs)

    deliverable_zip_out.parent.mkdir(parents=True, exist_ok=True)
    tmp_deliv = deliverable_zip_out.with_suffix(".zip.tmp")
    shutil.copy2(zip_out, tmp_deliv)
    tmp_deliv.replace(deliverable_zip_out)

    # Read back zip and verify every member SHA-256 and PNG header.
    disk_canonical_bytes: dict[str, int] = {p.name: 0 for p in exp_dirs}
    for exp_dir in exp_dirs:
        discovered, validated_figs = figures_zip._collect_experiment_files(exp_dir)  # noqa: SLF001
        disk_canonical_bytes[exp_dir.name] = sum(len(v[2]) for v in validated_figs.values())

    rng = np.random.default_rng(20261215)
    inv_acc: dict[str, dict[str, int]] = {
        p.name: {"n_figures": 0, "n_pngs": 0, "n_annotated": 0, "n_companions": 0, "archived_bytes": 0}
        for p in exp_dirs
    }
    png_rows: list[dict[str, Any]] = []

    with zipfile.ZipFile(zip_out, "r") as zf:
        if zf.testzip() is not None:
            raise RuntimeError("ZipFile.testzip() failed on master zip")
        manifest_rows = list(
            csv.DictReader(io.StringIO(zf.read("MANIFEST.tsv").decode("utf-8")), delimiter="\t")
        )
        for m in manifest_rows:
            exp_id = m["experiment"]
            arc_path = m["archive_path"]
            kind = m["kind"]
            payload = zf.read(arc_path)
            if hashlib.sha256(payload).hexdigest() != m["sha256"] or len(payload) != int(m["bytes"]):
                raise RuntimeError(f"Readback mismatch on {arc_path}")
            if kind == "figure":
                inv_acc[exp_id]["n_figures"] += 1
                inv_acc[exp_id]["archived_bytes"] += len(payload)
                if arc_path.lower().endswith(".png"):
                    inv_acc[exp_id]["n_pngs"] += 1
            elif kind == "annotated_figure":
                inv_acc[exp_id]["n_annotated"] += 1
            elif kind in ("commentary", "index"):
                inv_acc[exp_id]["n_companions"] += 1

            if arc_path.lower().endswith(".png"):
                w_px, h_px = figures_zip.validate_png_bytes(payload, label=arc_path)
                ihdr_ok = 1 if (w_px > 0 and h_px > 0 and w_px == int(m["width_px"]) and h_px == int(m["height_px"])) else 0
                png_rows.append(
                    {
                        "png_id": arc_path,
                        "experiment_id": exp_id,
                        "kind": kind,
                        "width_px": w_px,
                        "height_px": h_px,
                        "bytes": len(payload),
                        "ihdr_valid": ihdr_ok,
                        "random_gaussian": float(rng.normal(0.0, 1.0)),
                    }
                )

    inv_rows: list[dict[str, Any]] = []
    for exp_dir in exp_dirs:
        exp_id = exp_dir.name
        acc = inv_acc[exp_id]
        unchanged = int(
            all(
                before_snap[p] == after_snap[p]
                for p in before_snap
                if p.is_relative_to(exp_dir)
            )
        )
        verified_ok = int(
            acc["n_figures"] >= 1
            and acc["archived_bytes"] == disk_canonical_bytes[exp_id]
            and unchanged == 1
        )
        inv_rows.append(
            {
                "experiment_id": exp_id,
                "group_tag": group_by_name[exp_id],
                "n_figures": acc["n_figures"],
                "n_pngs": acc["n_pngs"],
                "n_annotated": acc["n_annotated"],
                "n_companions": acc["n_companions"],
                "canonical_bytes": disk_canonical_bytes[exp_id],
                "archived_bytes": acc["archived_bytes"],
                "source_bytes_unchanged": unchanged,
                "zip_verified_ok": verified_ok,
                "random_gaussian": float(rng.normal(0.0, 1.0)),
            }
        )

    clean_rows, defect_rows = run_clean_and_defect_fixtures()

    out_data_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(
        out_data_dir / "experiment_inventory.csv",
        [
            "experiment_id",
            "group_tag",
            "n_figures",
            "n_pngs",
            "n_annotated",
            "n_companions",
            "canonical_bytes",
            "archived_bytes",
            "source_bytes_unchanged",
            "zip_verified_ok",
            "random_gaussian",
        ],
        inv_rows,
    )
    _write_csv(
        out_data_dir / "png_members_audit.csv",
        ["png_id", "experiment_id", "kind", "width_px", "height_px", "bytes", "ihdr_valid", "random_gaussian"],
        png_rows,
    )
    _write_csv(out_data_dir / "clean_fixtures_10.csv", ["fixture_id", "accepted", "detail"], clean_rows)
    _write_csv(out_data_dir / "planted_corrupt_10.csv", ["defect_id", "accepted", "detail"], defect_rows)

    _draw_inventory_figure(
        inv_rows,
        out_fig_dir / "experiment_figure_inventory.png",
        out_fig_dir / "experiment_figure_inventory.commentary.md",
    )
    _draw_companion_top10_strip(
        inv_rows,
        exp_map,
        out_fig_dir / "companion_experiment_figure_inventory.png",
        out_fig_dir / "companion_experiment_figure_inventory.commentary.md",
    )
    print(json.dumps(info, indent=2, sort_keys=True))


def _write_csv(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in columns})


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build and verify master GCMC figures zip.")
    ap.add_argument("--zip-out", required=True)
    ap.add_argument("--manifest-out", required=True)
    ap.add_argument("--sha256-out", required=True)
    ap.add_argument("--deliverable-zip-out", required=True)
    ap.add_argument("--out-data-dir", required=True)
    ap.add_argument("--out-fig-dir", required=True)
    args = ap.parse_args(argv)
    build_bundle(
        zip_out=Path(args.zip_out),
        manifest_out=Path(args.manifest_out),
        sha256_out=Path(args.sha256_out),
        deliverable_zip_out=Path(args.deliverable_zip_out),
        out_data_dir=Path(args.out_data_dir),
        out_fig_dir=Path(args.out_fig_dir),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
