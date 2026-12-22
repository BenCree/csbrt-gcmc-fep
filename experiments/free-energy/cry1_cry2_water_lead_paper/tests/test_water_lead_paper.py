"""Two-sided unit tests for cry1_cry2_water_lead_paper template, token bindings, schematic, bundle verifier, and context.toml."""

from __future__ import annotations

from pathlib import Path
import io
import re
import tomllib
import zipfile

import atomlib as al
from claimcheck.validate import validate as claimcheck_validate
from make_schematic import draw_workflow_schematic
import paperlib as pl
from verify_bundle import (
    REQUIRED_DATA_ZIP_MEMBERS,
    REQUIRED_ZIP_MEMBERS,
    check_manuscript_md,
    check_overfull_hbox,
    check_paper_deck_data_zip,
    check_pdf_and_log,
    check_release_zip,
    check_tex_bib_parity,
)

HERE = Path(__file__).resolve().parents[1]
ATOMS_DIR = HERE.parent / "cry1_cry2_water_lead_atoms"
ATOMS = al.load_atoms(ATOMS_DIR / "config" / "atoms.toml")
KEYS = pl.load_keys(HERE / "config" / "claims.toml")
CONSTS = {
    k
    for k, v in tomllib.loads((HERE / "config" / "constants.toml").read_text(encoding="utf-8")).items()
    if isinstance(v, dict) and "value" in v
}
FIGS = tomllib.loads((HERE / "config" / "figures.toml").read_text(encoding="utf-8"))["figure"]
BUDGET = tomllib.loads((HERE / "config" / "budget.toml").read_text(encoding="utf-8"))
REQ = tomllib.loads((HERE / "config" / "required.toml").read_text(encoding="utf-8"))
PHRASES = tomllib.loads((HERE / "config" / "typed_ok.toml").read_text(encoding="utf-8"))["phrases"]
BIB_TEXT = (HERE / "config" / "references_master.bib").read_text(encoding="utf-8")
TMPL_TEXT = (HERE / "templates" / "cry1_cry2_water_lead_paper.md.tmpl").read_text(encoding="utf-8")


def test_every_claim_key_maps_to_stage1_atoms_and_required_keys_exist():
    atom_cids = {c["id"] for a in ATOMS for c in a["claims"]}
    for k, spec in KEYS.items():
        assert spec["id"] in atom_cids, (k, spec["id"])
    for rk in REQ["keys"] + REQ["closing_keys"] + REQ["closing_must_agree"]:
        assert rk in KEYS, rk


def test_template_sections_atoms_citations_figures_and_tokens_resolve():
    # Every section in budget.order appears in exact Nature order (Methods after Closing)
    sec_Order = re.findall(r"<!-- section:(\w+) -->", TMPL_TEXT)
    assert sec_Order == BUDGET["order"]
    assert sec_Order[:7] == ["front", "abstract", "introduction", "results", "discussion", "closing", "methods"]
    assert [f["id"] for f in FIGS] == [
        "F1", "F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "F10", "F11",
        "SF1", "SF2", "SF3", "SF4", "SF5", "SF6", "SF7", "SF8",
    ]
    fig_paths = {f["id"]: f["paths"][0] for f in FIGS}
    assert fig_paths["F1"].endswith("F1_open_source_water_workflow.png")
    assert fig_paths["F2"].endswith("F2_spo_gcmc_and_active_gci_explainer.png")
    assert fig_paths["F3"].endswith("F3_benchmark_hsp90_ev71_f1_3d_nnp_bfactor.png")
    assert fig_paths["F4"].endswith("F4_rbfe_waterset_chk1_brd4_and_ev71.png")
    assert fig_paths["F5"].endswith("F5_hsp90_network_occupancy_rescue_and_3d.png")
    assert fig_paths["F6"].endswith("F6_gci_isotherms_spo_acceptance_and_hysteresis.png")
    assert fig_paths["F7"].endswith("F7_pdb_cry1_cry2_volumes_f1_lowo_and_3d.png")
    assert fig_paths["F8"].endswith("F8_cry_four_condition_gci_and_loro.png")
    assert fig_paths["F9"].endswith("F9_itbm_mechanism_space_and_crystal_similarity.png")
    assert fig_paths["F10"].endswith("F10_selected_leads_3d_overlays_and_2d_gallery.png")
    assert fig_paths["F11"].endswith("F11_md_trajectories_packing_and_bedroc.png")
    assert fig_paths["SF1"].endswith("SF1_pla15_benchmark_f1_3d_mace_bfactor.png")
    assert fig_paths["SF3"].endswith("SF3_waterset_8target_and_chk1_brd4_edges.png")
    assert not re.search(r"AN139|AN174|TBOC|H08|S_\\{?\\\\text\\{?hyd\\}?\\}?", TMPL_TEXT, re.IGNORECASE)

    # Every tier-1 and tier-2 atom appears exactly once
    placed_atoms = re.findall(r"<!-- atom:(\w+) -->", TMPL_TEXT)
    expected_atoms = [a["id"] for a in ATOMS if a["tier"] in (1, 2)]
    assert sorted(placed_atoms) == sorted(expected_atoms)

    # Every citation key exists in references_master.bib
    bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", BIB_TEXT))
    for grp in re.findall(r"\{\{cite:([^{}]+)\}\}", TMPL_TEXT):
        for ck in grp.split(";"):
            cks = ck.strip()
            assert cks in bib_keys, f"Missing BibTeX key: {cks}"

    # Every figure and token in template + figure legends resolves
    fig_ids = {f["id"] for f in FIGS}
    all_texts = [TMPL_TEXT] + [f["title"] + " " + f["legend"] for f in FIGS]
    valid_token_kinds = {
        "est", "est2", "ci", "n", "p", "r2", "r2_2", "v", "reg", "k", "kn", "kbr", "full", "fullk", "br", "cell", "jcell",
        "tp", "fp", "fn", "tn", "prec", "rec", "unit", "date", "ph", "c", "vw",
        "cite", "fig", "tab", "figure", "table", "repro", "references",
    }
    for txt in all_texts:
        for kind, arg in pl.TOKEN.findall(txt):
            assert kind in valid_token_kinds, (kind, arg)
            arg = arg.strip()
            if kind == "c":
                assert arg in CONSTS, arg
            elif kind in ("fig", "figure"):
                assert arg in fig_ids, arg
            elif kind in ("tab", "table", "cite", "vw", "repro", "references"):
                continue
            else:
                assert arg in KEYS, (kind, arg)


def test_counted_template_prose_has_zero_typed_digits_number_words_verdicts_or_banned_words():
    # Strip uncounted sections (front, statements, references), inline math $...$, and replace {{...}} tokens with safe marker
    parts = re.split(r"<!-- section:(\w+) -->", TMPL_TEXT)
    not_counted = set(BUDGET["limits"]["not_counted"])
    for idx in range(1, len(parts), 2):
        sec_name = parts[idx]
        if sec_name in not_counted:
            continue
        sec_body = parts[idx + 1]
        # Replace valid tokens with MARK_OPEN..MARK_CLOSE and strip $...$ math expressions
        masked = pl.TOKEN.sub(f"{pl.MARK_OPEN}TOK{pl.MARK_CLOSE}", sec_body)
        masked = re.sub(r"\$\$[\s\S]+?\$\$|\$[^$\n]+\$", " mathspan ", masked)
        masked = re.sub(r"<!--.*?-->", " ", masked)
        probs = pl.check_text(masked, PHRASES)
        assert probs == [], (sec_name, probs)

    for f in FIGS:
        for fld in ("title", "legend"):
            masked_f = pl.TOKEN.sub(f"{pl.MARK_OPEN}TOK{pl.MARK_CLOSE}", f[fld])
            masked_f = re.sub(r"\$\$[\s\S]+?\$\$|\$[^$\n]+\$", " mathspan ", masked_f)
            probs_f = pl.check_text(masked_f, PHRASES)
            assert probs_f == [], (f["id"], fld, probs_f)


def test_schematic_and_two_sided_bundle_verifiers(tmp_path: Path):
    png = tmp_path / "F1.png"
    side = tmp_path / "F1.commentary.md"
    draw_workflow_schematic(png, side)
    assert png.is_file() and png.stat().st_size > 15_000
    assert side.is_file() and side.stat().st_size > 80

    assert check_manuscript_md("Clean prose without unresolved markers.")[0] is True
    assert check_manuscript_md("Broken [UNRESOLVED full:X] marker.")[0] is False
    assert check_manuscript_md("Em dash — forbidden.")[0] is False
    assert check_manuscript_md("We leverage water networks.")[0] is False

    fake_pdf = b"%PDF-1.5\n" + (b"0" * 6000) + b"\n%%EOF\n"
    assert check_pdf_and_log(fake_pdf, "This is pdfTeX,\nOutput written on out.pdf")[0] is True
    assert check_pdf_and_log(b"bad", "This is pdfTeX,")[0] is False
    assert check_pdf_and_log(fake_pdf, "This is pdfTeX,\nLaTeX Warning: Citation `x' undefined")[0] is False

    assert check_overfull_hbox("This is pdfTeX,\nOverfull \\hbox (3.20pt too wide)")[0] is True
    assert check_overfull_hbox("This is pdfTeX,\nOverfull \\hbox (8.50pt too wide)")[0] is False

    assert check_tex_bib_parity(r"\cite{miller2021structural,ross2017replica}", BIB_TEXT)[0] is True
    assert check_tex_bib_parity(r"\cite{nonexistent2099}", BIB_TEXT)[0] is False

    clean_zip_buf = io.BytesIO()
    with zipfile.ZipFile(clean_zip_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name in REQUIRED_ZIP_MEMBERS:
            payload = fake_pdf if name == "cry1_cry2_water_lead_paper.pdf" else b"member-bytes"
            zf.writestr(name, payload)
    clean_zip_bytes = clean_zip_buf.getvalue()
    assert check_release_zip(clean_zip_bytes, fake_pdf)[0] is True
    assert check_release_zip(fake_pdf, fake_pdf)[0] is False
    assert check_release_zip(clean_zip_bytes[:-16], fake_pdf)[0] is False

    missing_zip_buf = io.BytesIO()
    with zipfile.ZipFile(missing_zip_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name in REQUIRED_ZIP_MEMBERS[:-1]:
            payload = fake_pdf if name == "cry1_cry2_water_lead_paper.pdf" else b"member-bytes"
            zf.writestr(name, payload)
    assert check_release_zip(missing_zip_buf.getvalue(), fake_pdf)[0] is False

    fake_deck_pdf = b"%PDF-1.5\nDECK22\n" + (b"1" * 4000) + b"\n%%EOF\n"
    data_zip_buf = io.BytesIO()
    with zipfile.ZipFile(data_zip_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name in REQUIRED_DATA_ZIP_MEMBERS:
            if name == "paper/cry1_cry2_water_lead_paper.pdf":
                zf.writestr(name, fake_pdf)
            elif name == "deck/cry1_cry2_water_lead_deck.pdf":
                zf.writestr(name, fake_deck_pdf)
            else:
                zf.writestr(name, b"bundle-content")
        for i in range(26):
            zf.writestr(f"data/experiments/exp_{i:02d}/results/claims.json", b'{"relationships":[]}')
        for i in range(42):
            zf.writestr(f"data/experiments/exp_{i % 26:02d}/data/table_{i:02d}.csv", b"col\n1\n")
    valid_data_zip = data_zip_buf.getvalue()
    assert check_paper_deck_data_zip(valid_data_zip, fake_pdf, fake_deck_pdf)[0] is True
    assert check_paper_deck_data_zip(clean_zip_bytes, fake_pdf, fake_deck_pdf)[0] is False
    assert check_paper_deck_data_zip(valid_data_zip, fake_pdf, fake_deck_pdf, max_github_bytes=100)[0] is False


def test_context_toml_passes_claimcheck_validate(tmp_path: Path):
    rep = claimcheck_validate(HERE)
    assert rep["n_errors"] == 0, rep["problems"]
    assert rep["n_warnings"] == 0, rep["problems"]
    bad_toml = (HERE / "context.toml").read_text(encoding="utf-8") + (
        '\n[[relationships]]\nid = "BAD"\nx = "missing.c"\ny = "missing.c"\n'
        'kind = "value"\nmethod = "fraction"\nclaimed = 1.0\nresampling_unit = "c"\n'
    )
    assert claimcheck_validate(tmp_path, context_text=bad_toml)["n_errors"] >= 1
