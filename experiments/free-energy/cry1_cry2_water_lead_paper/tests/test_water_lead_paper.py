"""Two-sided unit tests for cry1_cry2_water_lead_paper template, token bindings, schematic, bundle verifier, and context.toml."""

from __future__ import annotations

from pathlib import Path
import re
import tomllib

import atomlib as al
from claimcheck.validate import validate as claimcheck_validate
from make_schematic import draw_workflow_schematic
import paperlib as pl
from verify_bundle import (
    check_manuscript_md,
    check_overfull_hbox,
    check_pdf_and_log,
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
    # Every section in budget.order appears in exact order
    sec_Order = re.findall(r"<!-- section:(\w+) -->", TMPL_TEXT)
    assert sec_Order == BUDGET["order"]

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


def test_context_toml_passes_claimcheck_validate(tmp_path: Path):
    rep = claimcheck_validate(HERE)
    assert rep["n_errors"] == 0, rep["problems"]
    assert rep["n_warnings"] == 0, rep["problems"]
    bad_toml = (HERE / "context.toml").read_text(encoding="utf-8") + (
        '\n[[relationships]]\nid = "BAD"\nx = "missing.c"\ny = "missing.c"\n'
        'kind = "value"\nmethod = "fraction"\nclaimed = 1.0\nresampling_unit = "c"\n'
    )
    assert claimcheck_validate(tmp_path, context_text=bad_toml)["n_errors"] >= 1
