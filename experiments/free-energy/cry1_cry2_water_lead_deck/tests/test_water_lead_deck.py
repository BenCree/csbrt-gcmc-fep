"""Two-sided unit tests for the Stage 5 16-slide RIKEN ASD-STE100 water lead deck blueprint and 8+8 planted controls."""

from __future__ import annotations

import csv
from pathlib import Path
import tomllib

import atomlib as al
from claimcheck.validate import validate as claimcheck_validate
import decklib as dl
from verify_deck_blueprint import (
    EXPECTED_TEMPLATE_SHA256,
    REQUIRED_PHASE2_CLAIMS_FILES,
    main as verify_cli_main,
    verify_blueprint,
)

HERE = Path(__file__).resolve().parents[1]
SLIDES_DOC = tomllib.loads((HERE / "config" / "slides_blueprint_16.toml").read_text(encoding="utf-8"))
SLIDES = SLIDES_DOC["slide"]
ATOMS = al.load_atoms(HERE / "config" / "atoms.toml")
KEYS = dl.load_keys(HERE / "config" / "claims.toml")
CONSTS = {
    k
    for k, v in tomllib.loads((HERE / "config" / "constants.toml").read_text(encoding="utf-8")).items()
    if isinstance(v, dict) and "value" in v
}
PHRASES = tomllib.loads((HERE / "config" / "typed_ok.toml").read_text(encoding="utf-8")).get("phrases", [])
REQUIRED_CONTENT_FIELDS = ("banner", "title", "bullets", "figure", "caption", "conclusion")


def _strings_of(slide: dict) -> list[str]:
    if slide["kind"] == "title":
        return [slide["title"], slide["subtitle"]] + list(slide["agenda"])
    return [slide["banner"], slide["title"], slide["caption"], slide["conclusion"]] + list(slide["bullets"])


def test_blueprint_has_22_slides_with_riken_template_and_contract_fields():
    assert len(SLIDES) == 22
    assert SLIDES[0]["kind"] == "title"
    content = [s for s in SLIDES if s["kind"] == "content"]
    assert len(content) == 21
    assert [s["id"] for s in SLIDES] == [f"s{i:02d}" for i in range(1, 23)]
    for s in content:
        missing = [f for f in REQUIRED_CONTENT_FIELDS if not s.get(f)]
        assert missing == [], (s["id"], missing)


def test_atoms_pass_schema_and_planted_bad_role_is_refused():
    assert al.check_atom_fields(ATOMS) == []
    for a in ATOMS:
        assert al.lint_statement(a["statement"], PHRASES) == [], a["id"]
    bad = [dict(ATOMS[0], role="invented_role")]
    assert any(p[1] == "role" for p in al.check_atom_fields(bad))


def test_phase2_gpu_tables_and_claims_are_wired_and_rendered_pptx_stays_unbuilt():
    snake_txt = (HERE / "Snakefile").read_text(encoding="utf-8")
    for rel_dep in (
        "../cry1_cry2_holo_water_f1/results/claims.json",
        "../cry1_cry2_fad_gci_titrations/results/claims.json",
        "../cry1_cry2_mace_uma_interactions/results/claims.json",
        "../cry1_cry2_itbm_water_leads/results/claims.json",
        "../cry1_cry2_holo_water_f1/data/holo_sim_tasks_50.csv",
        "../cry1_cry2_fad_gci_titrations/data/fad_gci_tasks_48.csv",
        "../cry1_cry2_mace_uma_interactions/data/cry1_poses_mace_vs_uma.csv",
        "../cry1_cry2_itbm_water_leads/data/champion_gcmc_24_runs.csv",
    ):
        assert rel_dep in snake_txt
    atom_files = {c["file"] for a in ATOMS for c in a["claims"]}
    for abs_dep in REQUIRED_PHASE2_CLAIMS_FILES:
        assert abs_dep in atom_files
    gpu_table_rels = (
        "../cry1_cry2_holo_water_f1/data/holo_sim_tasks_50.csv",
        "../cry1_cry2_fad_gci_titrations/data/fad_gci_tasks_48.csv",
        "../cry1_cry2_mace_uma_interactions/data/cry1_poses_mace_vs_uma.csv",
        "../cry1_cry2_itbm_water_leads/data/champion_gcmc_24_runs.csv",
    )
    all_gpu_tables_exist = all((HERE / rel_p).is_file() for rel_p in gpu_table_rels)
    if not all_gpu_tables_exist:
        pending_doc = tomllib.loads((HERE / "context.pending.toml").read_text(encoding="utf-8"))
        assert len(pending_doc["datasets"]) == 5
        assert len(pending_doc["relationships"]) == 5
        assert not (HERE / "results" / "cry1_cry2_water_lead_deck.pptx").exists()
    else:
        ctx_doc = tomllib.loads((HERE / "context.toml").read_text(encoding="utf-8"))
        assert len(ctx_doc["datasets"]) >= 8 or len(
            tomllib.loads((HERE / "context.pending.toml").read_text(encoding="utf-8")).get("datasets", [])
        ) == 5


def test_every_token_resolves_to_declared_claim_or_constant_and_unknown_token_fails():
    atom_claim_ids = {c["id"] for a in ATOMS for c in a["claims"]}
    for k, spec in KEYS.items():
        assert spec["id"] in atom_claim_ids, (k, spec["id"])
    slide_ids = {s["id"] for s in SLIDES}
    for s in SLIDES:
        for txt in _strings_of(s):
            for kind, arg in dl.TOKEN.findall(txt):
                arg = arg.strip()
                if kind == "c":
                    assert arg in CONSTS, (s["id"], arg)
                elif kind in ("idx", "snum"):
                    assert arg in slide_ids, (s["id"], arg)
                else:
                    assert arg in KEYS, (s["id"], kind, arg)


def test_full_blueprint_riken_layout_ste_25word_cap_8_plus_8_controls_and_figure(tmp_path: Path):
    out_j = tmp_path / "verified.json"
    out_slides = tmp_path / "blueprint_slides_16.csv"
    out_bad = tmp_path / "blueprint_planted_bad_8.csv"
    out_clean = tmp_path / "blueprint_planted_clean_8.csv"
    out_fig = tmp_path / "stage5_blueprint_token_budget.png"
    out_md = tmp_path / "stage5_blueprint_token_budget.commentary.md"
    assert (
        verify_cli_main([
            "verify",
            "--work-dir",
            str(HERE),
            "--out-json",
            str(out_j),
            "--out-slides-csv",
            str(out_slides),
            "--out-bad-csv",
            str(out_bad),
            "--out-clean-csv",
            str(out_clean),
            "--out-fig-png",
            str(out_fig),
            "--out-fig-commentary",
            str(out_md),
        ])
        == 0
    )
    for p in (out_j, out_slides, out_bad, out_clean, out_fig, out_md):
        assert p.is_file() and p.stat().st_size > 0

    with out_slides.open(newline="", encoding="utf-8") as fh:
        s_rows = list(csv.DictReader(fh))
    assert len(s_rows) == 22
    assert all(int(r["blueprint_and_ste_ok"]) == 1 for r in s_rows)
    assert all(int(r["max_sentence_prose_words"]) <= 25 for r in s_rows)
    assert all(int(r["token_count"]) >= 1 for r in s_rows)

    with out_bad.open(newline="", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh))
    assert len(b_rows) == 8 and all(int(r["detected"]) == 1 for r in b_rows)

    with out_clean.open(newline="", encoding="utf-8") as fh:
        c_rows = list(csv.DictReader(fh))
    assert len(c_rows) == 8 and all(int(r["flagged"]) == 0 for r in c_rows)

    summary = verify_blueprint(HERE)
    assert summary["template_sha256"] == EXPECTED_TEMPLATE_SHA256
    assert summary["n_slides"] == 22
    assert summary["n_content_slides"] == 21
    assert summary["planted_bad_detected"] == "8/8"
    assert summary["planted_clean_flagged"] == "0/8"

    # Two-sided negative checks on decklib STE and number rules
    over_long = " ".join(["word"] * 28) + "."
    probs_long, _ = dl.check_marked_strings("planted", [over_long], PHRASES)
    assert any(p[1] == "long_sentence" for p in probs_long)

    typed_num = "Pocket hydration recovered 14 crystal sites."
    probs_num, _ = dl.check_marked_strings("planted", [typed_num], PHRASES)
    assert any(p[1] == "typed_number" for p in probs_num)


def test_context_toml_passes_claimcheck_validate_with_zero_errors(tmp_path: Path):
    rep = claimcheck_validate(HERE)
    assert rep["n_errors"] == 0, rep["problems"]
    assert rep["n_warnings"] == 0, rep["problems"]

    # Two-sided check: a claim naming a missing dataset in context.toml must report an error
    bad_toml = (HERE / "context.toml").read_text(encoding="utf-8") + (
        '\n[[relationships]]\n'
        'id = "BAD_CLAIM"\n'
        'x = "nonexistent_ds.col"\n'
        'y = "nonexistent_ds.col"\n'
        'kind = "value"\n'
        'method = "fraction"\n'
        'claimed = 1.0\n'
        'resampling_unit = "col"\n'
    )
    bad_rep = claimcheck_validate(tmp_path, context_text=bad_toml)
    assert bad_rep["n_errors"] >= 1


def test_blueprint_contains_no_unpublished_or_composite_shyd():
    raw_slides = (HERE / "config" / "slides_blueprint_16.toml").read_text(encoding="utf-8")
    for forbidden in ("an139", "an174", "tboc", "h08", "s_hyd", "s_{\\text{hyd}}"):
        assert forbidden not in raw_slides.lower(), forbidden
