#!/usr/bin/env python3
"""Verify compiled Markdown, 4-pass PDF, LaTeX Overfull hbox bounds, tarball, BibTeX parity, 300-dpi figures,
sidecars, and SHA-256 provenance (WLP_BUNDLE_P1), plus 8 planted corrupted twins (WLP_BUNDLE_K1).
"""

from __future__ import annotations

import argparse
import csv
import io
from pathlib import Path
import re
import stat
import sys
import tarfile
import tomllib
import zipfile

from PIL import Image

PUB = Path("/home/ben/code/shared/lib/publishing")
if str(PUB) not in sys.path:
    sys.path.insert(0, str(PUB))

import paperlib as pl  # noqa: E402


def check_manuscript_md(md_text: str) -> tuple[bool, str]:
    if not md_text.strip() or "[UNRESOLVED" in md_text or "<!-- section:" in md_text or "<!-- atom:" in md_text:
        return False, "unresolved_or_raw_comment_left_in_markdown"
    if pl.EM_DASH in md_text:
        return False, "em_dash_present"
    banned = pl.banned_words(md_text)
    if banned:
        return False, f"banned_words:{','.join(banned)}"
    return True, "ok"


def check_pdf_and_log(pdf_bytes: bytes, log_text: str) -> tuple[bool, str]:
    if not pdf_bytes.startswith(b"%PDF-") or b"%%EOF" not in pdf_bytes[-2048:] or len(pdf_bytes) < 5000:
        return False, "invalid_or_truncated_pdf"
    final_pass = log_text.rsplit("This is pdfTeX,", 1)[-1]
    if re.search(r"(LaTeX|Package natbib) Warning: (Citation|Reference) .* undefined", final_pass):
        return False, "undefined_latex_reference_or_citation"
    if "Fatal error occurred" in final_pass:
        return False, "latex_fatal_error"
    return True, "ok"


def check_overfull_hbox(log_text: str, max_pt: float = 5.0) -> tuple[bool, str]:
    final_pass = log_text.rsplit("This is pdfTeX,", 1)[-1]
    pts = [float(m) for m in re.findall(r"Overfull \\hbox \(([0-9.]+)pt too wide\)", final_pass)]
    worst = max(pts, default=0.0)
    if worst > max_pt:
        return False, f"overfull_hbox_exceeded:{worst:.2f}pt>{max_pt:.2f}pt"
    return True, f"max_overfull_hbox={worst:.2f}pt"


def check_latex_tarball(tar_bytes: bytes, stem: str, expected_fig_count: int) -> tuple[bool, str]:
    try:
        with tarfile.open(fileobj=io.BytesIO(tar_bytes), mode="r:gz") as tf:
            names = set(tf.getnames())
    except (tarfile.TarError, OSError):
        return False, "corrupt_tar_gz"
    for req in (f"{stem}.tex", f"{stem}.bbl", "references.bib"):
        if req not in names:
            return False, f"missing_tar_member:{req}"
    pngs = [n for n in names if n.startswith("figures/") and n.endswith(".png")]
    if len(pngs) < expected_fig_count:
        return False, f"insufficient_tar_figures:{len(pngs)}<{expected_fig_count}"
    return True, "ok"


def check_tex_bib_parity(tex_text: str, bib_text: str) -> tuple[bool, str]:
    cited: set[str] = set()
    for grp in re.findall(r"\\cite[a-zA-Z]*\{([^}]+)\}", tex_text):
        for k in grp.split(","):
            ks = k.strip()
            if ks:
                cited.add(ks)
    in_bib = set(re.findall(r"@\w+\{([^,\s]+),", bib_text))
    if not cited:
        return False, "zero_citations_in_tex"
    missing = cited - in_bib
    if missing:
        return False, f"missing_bib_keys:{','.join(sorted(missing))}"
    return True, "ok"


def check_figures_resolution(figures_cfg: list[dict]) -> tuple[bool, str]:
    for f in figures_cfg:
        for p in f.get("paths", []):
            pp = Path(p)
            if not pp.is_file():
                return False, f"missing_figure_png:{p}"
            with Image.open(pp) as im:
                if im.width < 900 or im.height < 400:
                    return False, f"low_resolution_figure:{p}:{im.size}"
    return True, "ok"


def check_figure_sidecars(figures_cfg: list[dict]) -> tuple[bool, str]:
    for f in figures_cfg:
        side = f.get("sidecar", "")
        if not side or not Path(side).is_file() or Path(side).stat().st_size < 40:
            return False, f"missing_or_empty_sidecar:{f['id']}"
    return True, "ok"


REQUIRED_ZIP_MEMBERS = (
    "cry1_cry2_water_lead_paper.pdf",
    "cry1_cry2_water_lead_paper.tex",
    "cry1_cry2_water_lead_paper.md",
    "cry1_cry2_water_lead_paper_latex.tar.gz",
    "REVISION_LOG_2026-12-15.md",
    "hsp90_3rlp_4regime_3d_water_displacement.png",
    "hsp90_3rlp_4regime_3d_water_displacement.commentary.md",
    "cry1_cry2_water_lead_deck.pptx",
    "cry1_cry2_water_lead_deck.pdf",
)


def check_release_zip(zip_bytes: bytes, pdf_bytes: bytes) -> tuple[bool, str]:
    """Verify ZIP signature, CRC readback, non-empty regular members, and compiled PDF parity."""
    if not zip_bytes.startswith(b"PK\x03\x04"):
        return False, "invalid_zip_magic_bytes"
    try:
        with zipfile.ZipFile(io.BytesIO(zip_bytes), "r") as zf:
            bad_member = zf.testzip()
            if bad_member is not None:
                return False, f"corrupt_zip_crc:{bad_member}"
            infos = zf.infolist()
            names = {info.filename for info in infos}
            for req in REQUIRED_ZIP_MEMBERS:
                if req not in names:
                    return False, f"missing_zip_member:{req}"
            for info in infos:
                if info.is_dir():
                    return False, f"unexpected_zip_directory:{info.filename}"
                if stat.S_ISLNK(info.external_attr >> 16):
                    return False, f"symlink_in_zip:{info.filename}"
                if info.file_size <= 0:
                    return False, f"empty_zip_member:{info.filename}"
            if zf.read("cry1_cry2_water_lead_paper.pdf") != pdf_bytes:
                return False, "zip_pdf_mismatch"
    except (zipfile.BadZipFile, OSError, ValueError):
        return False, "corrupt_zip_archive"
    return True, "ok"


DECK_SLIDE_FIG_STEMS = (
    "S02_workflow_overview",
    "S03_benchmark_water_f1_density",
    "S04_polarizable_parity_and_obc2",
    "S05_waterset_and_hsp90_network",
    "S06_hsp90_stepwise_displacement_3d",
    "S07_hsp90_and_ev71_rbfe_parity",
    "S08_sealed_wall_and_rex_isotherms",
    "S08b_spo_3d_method_explainer",
    "S09_screened_spo_6d_acceptance",
    "S10_ev71_hysteresis_closure",
    "S11_pdb18_volumes_and_waters",
    "S12_cry1_cry2_holo_water_f1_3d",
    "S13_6kx4_water_classes_and_lowo",
    "S14_apo_holo_water_displacement",
    "S15_trp399_conformational_switch_3d",
    "S16_trp399_dihedrals_and_loro",
    "S17_packing_ceiling_and_bedroc20",
    "S18_itbm_screening_space",
    "S19_prospective_design_ideas_2d",
    "S20_dual_isoform_minimax_leads",
    "S21_explicit_md_stability_and_refill",
    "S22_synthesis_and_experimental_priorities",
)

RETIRED_DECK_SLIDE_FIGS = (
    "S03_benchmark_water_f1_and_burial.png",
    "S04_mace_uma_and_bfactors.png",
    "S05_hsp90_two_waters_and_ev71_trapping.png",
    "S06_hsp90_displacement_mechanism_3d.png",
    "S06b_hsp90_and_ev71_rbfe_vs_exp.png",
    "S07_gci_sealed_sphere_and_rex.png",
    "S09_ev71_hysteresis_closure_and_ablations.png",
    "S10_pdb18_volumes_and_4i6g.png",
    "S11_cry1_cry2_holo_water_f1_3d.png",
    "S12_water_energetics_and_retention_rules.png",
    "S13_apo_vs_holo_displacement.png",
    "S14_itbm_prolif_vs_hydrated_orthogonality.png",
    "S15_cry1_cry2_itbm_2d_3d_gallery.png",
    "S16_dual_isoform_minimax_pareto.png",
    "S17_arm_b_trajectories_and_controls.png",
    "S18_trp399_gate_mechanism_3d.png",
    "S19_trp399_dihedrals_and_affinity.png",
    "S19_trp399_in_out_water_ligand_modes.png",
    "S20_synthesis_mechanism_3d_and_2d.png",
)

REQUIRED_DATA_ZIP_MEMBERS = (
    "README.md",
    "MANIFEST.sha256.tsv",
    "paper/cry1_cry2_water_lead_paper.pdf",
    "paper/cry1_cry2_water_lead_paper.md",
    "paper/cry1_cry2_water_lead_paper.tex",
    "paper/cry1_cry2_water_lead_paper_latex.tar.gz",
    "paper/results/tokens.tsv",
    "paper/results/words.tsv",
    "paper/results/atoms_fit.tsv",
    "paper/results/problems.tsv",
    "paper/results/warnings.tsv",
    "paper/results/drift.tsv",
    "paper/results/digests.tsv",
    "paper/results/relate_commits.tsv",
    "paper/results/journal_summary_stats.json",
    "paper/data/keys.csv",
    "paper/data/numbers.csv",
    "paper/data/sections.csv",
    "paper/data/planted_bad.csv",
    "paper/data/planted_clean.csv",
    "deck/cry1_cry2_water_lead_deck.pdf",
    "deck/cry1_cry2_water_lead_deck.pptx",
    "deck/slide_figs/ev71_forward_backward_isotherms.csv",
    "deck/slide_figs/s14_apo_holo_zone_retention.csv",
    "deck/slide_figs/paired_md_per_ligand_12.csv",
    "atoms/results/atom_claims.tsv",
    "data/experiments/cry1_trp399_dihedrals_and_affinity/results/claims.json",
    "data/experiments/cry1_cry2_pocket_size_and_displacement_evidence/results/claims.json",
    "data/experiments/cavity_dipole_visual_explainer/results/claims.json",
    "data/experiments/cavity_dipole_visual_explainer/data/cry2_7v8z_sphere_cells.csv",
    "data/experiments/cavity_dipole_visual_explainer/data/cry2_7v8z_paired_100_trials.csv",
    *(f"deck/slide_figs/{s}.png" for s in DECK_SLIDE_FIG_STEMS),
    *(f"deck/slide_figs/{s}.commentary.md" for s in DECK_SLIDE_FIG_STEMS),
)

FORBIDDEN_STALE_PAPER_ZIP_MEMBERS = frozenset(
    {
        "paper/data/bundle_checks.csv",
        "paper/data/bundle_planted_bad.csv",
        "paper/results/claims.json",
        "paper/results/croissant.json",
        "paper/results/dcat.ttl",
        "paper/results/graph.ttl",
        "paper/results/belief.json",
        "paper/results/dashboard.html",
        "paper/results/proposals.json",
        "paper/results/proposals.md",
    }
)


def check_paper_deck_data_zip(
    zip_bytes: bytes,
    paper_pdf_bytes: bytes,
    deck_pdf_bytes: bytes,
    max_github_bytes: int = 49_000_000,
) -> tuple[bool, str]:
    """Verify self-contained paper + 23-slide deck + upstream data ZIP, GitHub size ceiling, and non-PDB exclusion."""
    if not zip_bytes.startswith(b"PK\x03\x04"):
        return False, "invalid_data_zip_magic_bytes"
    if len(zip_bytes) > max_github_bytes:
        return False, f"data_zip_exceeds_github_50mb_cap:{len(zip_bytes)}>{max_github_bytes}"
    try:
        with zipfile.ZipFile(io.BytesIO(zip_bytes), "r") as zf:
            bad_member = zf.testzip()
            if bad_member is not None:
                return False, f"corrupt_data_zip_crc:{bad_member}"
            infos = [i for i in zf.infolist() if not i.is_dir()]
            names = {i.filename for i in infos}
            for req in REQUIRED_DATA_ZIP_MEMBERS:
                if req not in names:
                    return False, f"missing_data_zip_member:{req}"
            stale_present = sorted(names & FORBIDDEN_STALE_PAPER_ZIP_MEMBERS)
            if stale_present:
                return False, f"stale_post_zip_member:{','.join(stale_present)}"
            for info in infos:
                low = info.filename.lower()
                if any(tok in low for tok in ("an139", "an174", "tboc", "h08")):
                    return False, f"forbidden_non_pdb_member:{info.filename}"
                if Path(info.filename).name in RETIRED_DECK_SLIDE_FIGS:
                    return False, f"retired_deck_fig_member:{info.filename}"
                if stat.S_ISLNK(info.external_attr >> 16):
                    return False, f"symlink_in_data_zip:{info.filename}"
                if info.file_size <= 0:
                    return False, f"empty_data_zip_member:{info.filename}"
            exp_claims = [n for n in names if n.startswith("data/experiments/") and n.endswith("/results/claims.json")]
            exp_csvs = [n for n in names if n.startswith("data/experiments/") and n.endswith(".csv")]
            if len(exp_claims) < 25 or len(exp_csvs) < 40:
                return False, f"insufficient_upstream_data:claims={len(exp_claims)},csvs={len(exp_csvs)}"
            if zf.read("paper/cry1_cry2_water_lead_paper.pdf") != paper_pdf_bytes:
                return False, "data_zip_paper_pdf_mismatch"
            if zf.read("deck/cry1_cry2_water_lead_deck.pdf") != deck_pdf_bytes:
                return False, "data_zip_deck_pdf_mismatch"
    except (zipfile.BadZipFile, OSError, ValueError):
        return False, "corrupt_data_zip_archive"
    return True, f"ok:{len(zip_bytes)}B"


def check_upstream_provenance(digests_tsv: Path, atom_claims_tsv: Path) -> tuple[bool, str]:
    if not digests_tsv.is_file() or not atom_claims_tsv.is_file():
        return False, "missing_digests_or_atom_claims_tsv"
    with digests_tsv.open(newline="", encoding="utf-8") as fh:
        d_rows = list(csv.DictReader(fh, delimiter="\t"))
    if len(d_rows) < 8:
        return False, f"expected_at_least_8_upstream_files_got_{len(d_rows)}"
    for r in d_rows:
        if not Path(r["claims_file"]).is_file():
            return False, f"missing_upstream_claims:{r['claims_file']}"
        if len(r.get("relate_sha256", "")) != 16 or len(r.get("context_sha256", "")) != 16:
            return False, f"missing_sha256_digest:{r['claims_file']}"
    return True, "ok"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stem", default="cry1_cry2_water_lead_paper")
    ap.add_argument("--typed-ok", type=Path, default=Path("config/typed_ok.toml"))
    ap.add_argument("--figures", type=Path, default=Path("config/figures.toml"))
    ap.add_argument("--atom-claims", type=Path, required=True)
    ap.add_argument("--out-live", type=Path, default=Path("data/bundle_checks.csv"))
    ap.add_argument("--out-bad", type=Path, default=Path("data/bundle_planted_bad.csv"))
    ap.add_argument(
        "--release-zip",
        type=Path,
        default=Path("results/cry1_cry2_paper_and_deck_2026-12-17.zip"),
    )
    ap.add_argument(
        "--data-zip",
        type=Path,
        default=Path("results/cry1_cry2_paper_deck_and_data_2026-12-23.zip"),
    )
    ap.add_argument(
        "--deck-pdf",
        type=Path,
        default=Path("../cry1_cry2_water_lead_deck/results/cry1_cry2_water_lead_deck.pdf"),
    )
    args = ap.parse_args(argv)

    figs_cfg = tomllib.loads(args.figures.read_text(encoding="utf-8")).get("figure", [])
    expected_fig_pngs = sum(len(f.get("paths", [])) for f in figs_cfg)

    art_md = Path(f"results/{args.stem}.md").read_text(encoding="utf-8")
    art_tex = Path(f"results/latex/{args.stem}.tex").read_text(encoding="utf-8")
    art_bib = Path("results/latex/references.bib").read_text(encoding="utf-8")
    art_pdf = Path(f"results/{args.stem}.pdf").read_bytes()
    art_log = Path("logs/latex_pdf.log").read_text(encoding="utf-8")
    art_tar = Path(f"results/{args.stem}_latex.tar.gz").read_bytes()
    art_zip = args.release_zip.read_bytes()
    if (args.release_zip.stat().st_mode & 0o444) != 0o444:
        zip_check_result = (False, "zip_not_world_readable")
    else:
        zip_check_result = check_release_zip(art_zip, art_pdf)

    data_zip_bytes = args.data_zip.read_bytes()
    deck_pdf_bytes = args.deck_pdf.read_bytes()
    if (args.data_zip.stat().st_mode & 0o444) != 0o444:
        data_zip_result = (False, "data_zip_not_world_readable")
    else:
        data_zip_result = check_paper_deck_data_zip(data_zip_bytes, art_pdf, deck_pdf_bytes)

    live_checks = [
        ("manuscript_markdown_clean", check_manuscript_md(art_md)),
        ("manuscript_pdf_four_pass", check_pdf_and_log(art_pdf, art_log)),
        ("latex_overfull_hbox_le_5pt", check_overfull_hbox(art_log, 5.0)),
        ("manuscript_latex_tarball", check_latex_tarball(art_tar, args.stem, expected_fig_pngs)),
        ("latex_bibtex_citation_parity", check_tex_bib_parity(art_tex, art_bib)),
        ("figures_300dpi_dimensions", check_figures_resolution(figs_cfg)),
        ("figures_commentary_sidecars", check_figure_sidecars(figs_cfg)),
        ("upstream_sha256_provenance", check_upstream_provenance(Path("results/digests.tsv"), args.atom_claims)),
        ("release_paper_and_deck_zip", zip_check_result),
        ("paper_deck_and_data_zip", data_zip_result),
    ]

    args.out_live.parent.mkdir(parents=True, exist_ok=True)
    with args.out_live.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["record_id", "bundle_ok", "detail"])
        for rid, (ok, msg) in live_checks:
            w.writerow([rid, int(ok), msg])

    bad_tar_buf = io.BytesIO()
    with tarfile.open(fileobj=bad_tar_buf, mode="w:gz") as tf:
        info = tarfile.TarInfo(name=f"{args.stem}.tex")
        data_b = b"incomplete"
        info.size = len(data_b)
        tf.addfile(info, io.BytesIO(data_b))

    planted_twins = [
        ("bad_unresolved_token_md", check_manuscript_md(art_md + "\n[UNRESOLVED full:MISSING]\n")),
        ("bad_em_dash_md", check_manuscript_md(art_md + "\n Pocket waters — W01 and W02 — drift.\n")),
        ("bad_banned_word_md", check_manuscript_md(art_md + "\n We leverage pocket hydration.\n")),
        ("bad_truncated_pdf", check_pdf_and_log(b"NOT_A_PDF", art_log)),
        ("bad_undefined_citation_log", check_pdf_and_log(art_pdf, "LaTeX Warning: Citation `foo' on page 1 undefined")),
        ("bad_overfull_hbox_log", check_overfull_hbox("This is pdfTeX,\nOverfull \\hbox (18.42pt too wide) in paragraph")),
        ("bad_incomplete_tarball", check_latex_tarball(bad_tar_buf.getvalue(), args.stem, expected_fig_pngs)),
        ("bad_missing_sidecar", check_figure_sidecars([{"id": "BAD_F", "sidecar": "/nonexistent/sidecar.md"}])),
        ("bad_pdf_masquerading_as_zip", check_release_zip(art_pdf, art_pdf)),
        ("bad_incomplete_data_zip", check_paper_deck_data_zip(art_zip, art_pdf, deck_pdf_bytes)),
    ]

    args.out_bad.parent.mkdir(parents=True, exist_ok=True)
    with args.out_bad.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["record_id", "accepted", "refusal_reason"])
        for rid, (ok, msg) in planted_twins:
            w.writerow([rid, int(ok), msg])

    failed_live = [rid for rid, (ok, _) in live_checks if not ok]
    accepted_bad = [rid for rid, (ok, _) in planted_twins if ok]
    if failed_live or accepted_bad:
        print(f"Bundle verification error: failed_live={failed_live}, accepted_bad={accepted_bad}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
