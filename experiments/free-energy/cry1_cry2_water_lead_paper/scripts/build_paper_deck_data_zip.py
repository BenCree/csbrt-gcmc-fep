#!/usr/bin/env python3
"""Build a self-contained, CRC-verified ZIP archive of the CRY1 and CRY2 water-lead paper,
the 22-slide RIKEN presentation deck, all 300-dpi figures and commentaries, all 35 adjudicated
upstream Claimcheck CSV and JSON data tables, and the 18 deposited RCSB PDB structure inputs.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import tempfile
import zipfile


FORBIDDEN_STRUCTURE_TOKENS = ("an139", "an174", "tboc", "h08")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _collect_upstream_claim_files(paper_dir: Path, deck_dir: Path, atoms_dir: Path) -> list[Path]:
    paths: set[Path] = set()
    for tsv_path in (
        atoms_dir / "results" / "atom_claims.tsv",
        deck_dir / "build" / "atoms" / "results" / "atom_claims.tsv",
    ):
        if not tsv_path.is_file():
            continue
        with tsv_path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                cf = Path(row["claims_file"])
                if cf.is_file():
                    paths.add(cf.resolve())
    dig_tsv = paper_dir / "results" / "digests.tsv"
    if dig_tsv.is_file():
        with dig_tsv.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                cf = Path(row["claims_file"])
                if cf.is_file():
                    paths.add(cf.resolve())
    return sorted(paths)


def build_archive(
    *,
    paper_dir: Path,
    deck_dir: Path,
    atoms_dir: Path,
    out_zip: Path,
    out_manifest: Path,
    out_sha256: Path,
) -> dict[str, int]:
    paper_dir = paper_dir.resolve()
    deck_dir = deck_dir.resolve()
    atoms_dir = atoms_dir.resolve()

    entries: dict[str, Path] = {}

    def _add(arcname: str, src: Path) -> None:
        if not src.is_file():
            raise FileNotFoundError(f"Missing required bundle input: {src}")
        entries[arcname] = src

    # 1. Manuscript files, configs, Claimcheck verdicts, and 300-dpi journal figures
    for rel in (
        "results/cry1_cry2_water_lead_paper.pdf",
        "results/cry1_cry2_water_lead_paper.md",
        "results/cry1_cry2_water_lead_paper.tex",
        "results/cry1_cry2_water_lead_paper_latex.tar.gz",
        "results/journal_summary_stats.json",
        "results/claims.json",
        "results/graph.ttl",
        "results/croissant.json",
        "results/dcat.ttl",
        "results/belief.json",
        "results/tokens.tsv",
        "results/digests.tsv",
        "results/words.tsv",
        "REVISION_LOG_2026-12-15.md",
        "context.toml",
        "Snakefile",
    ):
        src = paper_dir / rel
        if src.is_file():
            dst_name = src.name if rel.startswith("results/cry1_cry2_water_lead_paper") else rel
            _add(f"paper/{dst_name}", src)
    for p in sorted((paper_dir / "config").glob("*")):
        if p.is_file():
            _add(f"paper/config/{p.name}", p)
    for p in sorted((paper_dir / "data").glob("*.csv")):
        _add(f"paper/data/{p.name}", p)
    for p in sorted((paper_dir / "results" / "figs").glob("*")):
        if p.is_file() and p.suffix in (".png", ".md"):
            _add(f"paper/figs/{p.name}", p)

    # 2. 22-slide RIKEN deck files, configs, Claimcheck verdicts, and 300-dpi slide figures + plot CSVs
    for rel in (
        "results/cry1_cry2_water_lead_deck.pdf",
        "results/cry1_cry2_water_lead_deck.pptx",
        "results/claims.json",
        "results/graph.ttl",
        "results/croissant.json",
        "results/dcat.ttl",
        "results/belief.json",
        "results/tokens.tsv",
        "results/slides_audit.tsv",
        "context.toml",
        "Snakefile",
    ):
        src = deck_dir / rel
        if src.is_file():
            dst_name = src.name if rel.startswith("results/cry1_cry2_water_lead_deck") else rel
            _add(f"deck/{dst_name}", src)
    for p in sorted((deck_dir / "config").glob("*.toml")):
        _add(f"deck/config/{p.name}", p)
    for p in sorted((deck_dir / "data").glob("*.csv")):
        _add(f"deck/data/{p.name}", p)
    for p in sorted((deck_dir / "results" / "slide_figs").glob("*")):
        if p.is_file() and p.suffix in (".png", ".md", ".csv"):
            _add(f"deck/slide_figs/{p.name}", p)

    # 3. Stage-1 atomic claim ledger
    for rel in (
        "context.toml",
        "Snakefile",
        "results/atoms.md",
        "results/atoms.tsv",
        "results/atom_claims.tsv",
        "results/budget.md",
        "results/claims.json",
        "results/graph.ttl",
    ):
        src = atoms_dir / rel
        if src.is_file():
            _add(f"atoms/{rel}", src)
    for p in sorted((atoms_dir / "config").glob("*.toml")):
        _add(f"atoms/config/{p.name}", p)
    for p in sorted((atoms_dir / "data").glob("*.csv")):
        _add(f"atoms/data/{p.name}", p)

    # 4. All adjudicated upstream Claimcheck data tables (CSV, claims.json, context.toml)
    upstream_claims = _collect_upstream_claim_files(paper_dir, deck_dir, atoms_dir)
    for cf in upstream_claims:
        exp_dir = cf.parent.parent
        exp_slug = exp_dir.name
        _add(f"data/experiments/{exp_slug}/results/claims.json", cf)
        ctx_p = exp_dir / "context.toml"
        if ctx_p.is_file():
            _add(f"data/experiments/{exp_slug}/context.toml", ctx_p)
        g_p = exp_dir / "results" / "graph.ttl"
        if g_p.is_file() and g_p.stat().st_size <= 2_000_000:
            _add(f"data/experiments/{exp_slug}/results/graph.ttl", g_p)
        data_sub = exp_dir / "data"
        if data_sub.is_dir():
            for csv_p in sorted(data_sub.glob("*.csv")):
                if any(tok in csv_p.name.lower() for tok in FORBIDDEN_STRUCTURE_TOKENS):
                    continue
                if csv_p.is_file() and csv_p.stat().st_size <= 5_000_000:
                    _add(f"data/experiments/{exp_slug}/data/{csv_p.name}", csv_p)

    # 5. Deposited 18 RCSB PDB cryptochrome structures, Hsp90 3RLP cutouts, EV-A71 2A ligands, and nominated ITbM lead poses
    exp_root = paper_dir.parent
    pdb18_csv = exp_root / "cry1_cry2_pdb_only_water_and_prolif_leads" / "data" / "pdb_only_structures_18.csv"
    ver_root = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures/structures")
    if pdb18_csv.is_file() and ver_root.is_dir():
        with pdb18_csv.open(newline="", encoding="utf-8") as fh:
            pdb18_ids = sorted({r["structure_id"].strip() for r in csv.DictReader(fh)})
        for sid in pdb18_ids:
            if any(tok in sid.lower() for tok in FORBIDDEN_STRUCTURE_TOKENS):
                raise ValueError(f"Forbidden non-PDB structure_id in pdb_only_structures_18.csv: {sid}")
            sdir = ver_root / sid
            for rel_s in (
                f"dry/{sid}_dry.pdb",
                "inputs/ligand_pH7.sdf",
                "protonation_receipt.json",
            ):
                sp = sdir / rel_s
                if sp.is_file():
                    _add(f"data/structures/pdb18/{sid}/{rel_s}", sp)

    hsp_cut = exp_root / "hsp90_3rlp_pymol_visuals" / "structures_cutout"
    if hsp_cut.is_dir():
        for sp in sorted(hsp_cut.glob("cmpd_*.sdf")):
            _add(f"data/structures/hsp90_3rlp/{sp.name}", sp)
    hsp_restored = exp_root / "hsp90_3rlp_openfe" / "data" / "restored_buried_waters.json"
    if hsp_restored.is_file():
        _add("data/structures/hsp90_3rlp/restored_buried_waters.json", hsp_restored)

    openbind_ev71 = Path("/home/ben/code/shared/data/OpenBind_EV-A71_2A/structures")
    for lid in ("x6832a", "x7011a", "x7433a"):
        sp = openbind_ev71 / lid / f"A71EV2A-{lid}" / f"A71EV2A-{lid}_ligand_ref.sdf"
        if sp.is_file():
            _add(f"data/structures/ev71_2a/{sp.name}", sp)

    for pose_dir, tag in (
        (exp_root / "cry1_cry2_top6_assay_leads_spo_md" / "data" / "ligand_poses", "top6_spo_md"),
        (exp_root / "cry1_cry2_itbm_water_leads" / "data" / "champion_poses", "itbm_champions"),
    ):
        if pose_dir.is_dir():
            for sp in sorted(pose_dir.glob("*.sdf")):
                if any(tok in sp.name.lower() for tok in FORBIDDEN_STRUCTURE_TOKENS):
                    continue
                _add(f"data/structures/{tag}/{sp.name}", sp)

    readme_text = (
        "# CRY1 and CRY2 Pocket Hydration Paper, 22-Slide RIKEN Deck, and Adjudicated Data Bundle\n\n"
        "- `paper/`: Compiled 32-page PDF, token-resolved Markdown, journal LaTeX tarball, Claimcheck verdicts, and 300-dpi figures.\n"
        "- `deck/`: Compiled 22-slide RIKEN presentation PDF and PowerPoint deck (including Slide 7 Hsp90 3RLP and EV-A71 2A RBFE vs experiment), Claimcheck verdicts, and 300-dpi slide figures.\n"
        "- `atoms/`: Stage-1 atomic claim index and section word-budget audit tables.\n"
        "- `data/experiments/`: Adjudicated `results/claims.json`, `context.toml`, and `data/*.csv` tables across all 35 upstream Claimcheck experiments.\n"
        "- `data/structures/`: Deposited 18 RCSB PDB cryptochrome structures, Hsp90 3RLP ligands, EV-A71 2A crystal ligands, and nominated ITbM lead poses.\n"
        "- `MANIFEST.sha256.tsv`: Byte sizes and SHA-256 digests for every file in this archive.\n"
    )
    readme_bytes = readme_text.encode("utf-8")

    manifest_rows: list[tuple[str, int, str]] = [
        ("README.md", len(readme_bytes), _sha256_bytes(readme_bytes)),
    ]
    for arc in sorted(entries):
        raw = entries[arc].read_bytes()
        manifest_rows.append((arc, len(raw), _sha256_bytes(raw)))

    manifest_lines = ["zip_path\tsize_bytes\tsha256"] + [
        f"{arc}\t{sz}\t{dg}" for arc, sz, dg in manifest_rows
    ]
    manifest_bytes = ("\n".join(manifest_lines) + "\n").encode("utf-8")

    out_zip.parent.mkdir(parents=True, exist_ok=True)
    out_manifest.parent.mkdir(parents=True, exist_ok=True)
    out_sha256.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.NamedTemporaryFile(
        prefix=".paper_deck_data_",
        suffix=".zip",
        dir=str(out_zip.parent),
        delete=False,
    ) as tf:
        tmp_zip = Path(tf.name)

    try:
        with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            zf.writestr("README.md", readme_bytes)
            zf.writestr("MANIFEST.sha256.tsv", manifest_bytes)
            for arc in sorted(entries):
                zf.write(entries[arc], arcname=arc)
        with zipfile.ZipFile(tmp_zip, "r") as zf_check:
            bad = zf_check.testzip()
            if bad is not None:
                raise RuntimeError(f"CRC mismatch in generated ZIP member: {bad}")
        tmp_zip.chmod(0o644)
        shutil.move(str(tmp_zip), str(out_zip))
    finally:
        if tmp_zip.exists():
            tmp_zip.unlink()

    out_manifest.write_bytes(manifest_bytes)
    zip_sha = _sha256_bytes(out_zip.read_bytes())
    out_sha256.write_text(f"{zip_sha}  {out_zip.name}\n", encoding="utf-8")
    return {
        "n_members": len(manifest_rows) + 1,
        "n_upstream_experiments": len(upstream_claims),
        "zip_bytes": out_zip.stat().st_size,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paper-dir", type=Path, default=Path("."))
    ap.add_argument("--deck-dir", type=Path, required=True)
    ap.add_argument("--atoms-dir", type=Path, required=True)
    ap.add_argument("--out-zip", type=Path, required=True)
    ap.add_argument("--out-manifest", type=Path, required=True)
    ap.add_argument("--out-sha256", type=Path, required=True)
    args = ap.parse_args(argv)

    summary = build_archive(
        paper_dir=args.paper_dir,
        deck_dir=args.deck_dir,
        atoms_dir=args.atoms_dir,
        out_zip=args.out_zip,
        out_manifest=args.out_manifest,
        out_sha256=args.out_sha256,
    )
    print(
        f"Built {args.out_zip} ({summary['zip_bytes'] / (1024 * 1024):.2f} MB, "
        f"{summary['n_members']} files across {summary['n_upstream_experiments']} upstream experiments).",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
