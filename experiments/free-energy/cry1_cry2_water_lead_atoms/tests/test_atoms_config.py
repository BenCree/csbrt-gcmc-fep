"""Two-sided tests for the PDB-only CRY1 and CRY2 water-lead story structure (cry1_cry2_water_lead_atoms)."""
from collections import Counter
import copy
from pathlib import Path
import tomllib

import atomlib as L
from claimcheck.validate import validate as claimcheck_validate

HERE = Path(__file__).resolve().parent.parent
ATOMS = L.load_atoms(HERE / "config" / "atoms.toml")
BUDGET = tomllib.loads((HERE / "config" / "budget.toml").read_text(encoding="utf-8"))
PHRASES = L.load_phrases(HERE / "config" / "typed_ok.toml")


def test_atom_fields_pass_and_refuse_planted_defects():
    assert L.check_atom_fields(ATOMS) == []
    bad = copy.deepcopy(ATOMS)
    bad[0]["role"] = "not a role"
    bad.append(copy.deepcopy(bad[1]))
    kinds = {p[1] for p in L.check_atom_fields(bad)}
    assert {"role", "duplicate_atom"} <= kinds


def test_statements_carry_no_typed_numbers_or_banned_words():
    for a in ATOMS:
        assert L.lint_statement(a["statement"], PHRASES) == [], a["id"]
        assert L.lint_statement(a.get("would_be", ""), PHRASES) == [], a["id"]
    assert L.lint_statement("The range exceeded 2 kcal/mol.", PHRASES)
    assert L.lint_statement("Five edges failed.", PHRASES)
    assert L.lint_statement("CRY2 7V8Z uses TIP3P and His373.", PHRASES) == []


def test_no_claim_is_carried_by_two_atoms_and_paths_are_absolute():
    pairs = Counter((c["id"], c["file"]) for a in ATOMS for c in a["claims"])
    assert [k for k, n in pairs.items() if n > 1] == []
    for a in ATOMS:
        for c in a["claims"]:
            assert c["file"].startswith("/home/ben/code/"), (a["id"], c["file"])
            assert "AN139" not in c["id"].upper(), (a["id"], c["id"])
            assert c["id"] != "WF1_P1_cry1_cluster_occupancy_tracks_crystal_match", a["id"]
    assert "AN139" not in (HERE / "context.toml").read_text(encoding="utf-8").upper()
    assert "AN139" not in (HERE / "README.md").read_text(encoding="utf-8").upper()


def test_budget_fits_and_refuses_inflated_section():
    _, probs = L.budget_rows(ATOMS, BUDGET)
    assert probs == []
    inflated = copy.deepcopy(ATOMS)
    next(a for a in inflated if a["section"] == "introduction")["words"] = 99999
    _, probs = L.budget_rows(inflated, BUDGET)
    assert any(p[1] == "section_budget" for p in probs)


def test_closing_candidates_refuse_non_agreeing_primary_claim():
    cands = [a for a in ATOMS if a["closing_candidate"]]
    assert len(cands) >= 5
    ok = {(c["id"], c["file"]): "agrees" for a in cands for c in a["claims"]}
    assert L.closing_problems(ATOMS, ok) == []
    first_cand = cands[0]
    first_primary = (first_cand["claims"][0]["id"], first_cand["claims"][0]["file"])
    ok[first_primary] = "unverifiable"
    assert L.closing_problems(ATOMS, ok)


def test_context_toml_passes_claimcheck_validate(tmp_path: Path):
    rep = claimcheck_validate(HERE)
    assert rep["n_errors"] == 0, rep["problems"]
    assert rep["n_warnings"] == 0, rep["problems"]
    bad_toml = (HERE / "context.toml").read_text(encoding="utf-8") + (
        '\n[[relationships]]\nid = "BAD"\nx = "missing.c"\ny = "missing.c"\n'
        'kind = "value"\nmethod = "fraction"\nclaimed = 1.0\nresampling_unit = "c"\n'
    )
    assert claimcheck_validate(tmp_path, context_text=bad_toml)["n_errors"] >= 1
