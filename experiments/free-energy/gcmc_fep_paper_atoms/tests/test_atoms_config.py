"""Two-sided tests of the EV-A71 2A GCMC-FEP atom configuration against the shared atomlib."""
import copy
import tomllib
from collections import Counter
from pathlib import Path

import atomlib as L

HERE = Path(__file__).resolve().parent.parent
ATOMS = L.load_atoms(HERE / "config" / "atoms.toml")
BUDGET = tomllib.loads((HERE / "config" / "budget.toml").read_text())
PHRASES = L.load_phrases(HERE / "config" / "typed_ok.toml")


def test_atom_fields_pass_on_the_real_configuration():
    assert L.check_atom_fields(ATOMS) == []


def test_atom_fields_refuse_planted_defects():
    bad = copy.deepcopy(ATOMS)
    bad[0]["role"] = "not a role"
    bad.append(copy.deepcopy(bad[1]))
    kinds = {p[1] for p in L.check_atom_fields(bad)}
    assert {"role", "duplicate_atom"} <= kinds


def test_statements_carry_no_typed_numbers():
    for a in ATOMS:
        assert L.lint_statement(a["statement"], PHRASES) == [], a["id"]
        assert L.lint_statement(a["would_be"], PHRASES) == [], a["id"]


def test_lint_refuses_a_typed_number_and_a_number_word_and_passes_a_listed_code():
    assert L.lint_statement("The range exceeded 2 kcal/mol.", PHRASES)
    assert L.lint_statement("Five edges failed.", PHRASES)
    assert L.lint_statement("EV-A71 2A uses AM1-BCC and TIP3P.", PHRASES) == []


def test_no_claim_is_carried_by_two_atoms():
    pairs = Counter((c["id"], c["file"]) for a in ATOMS for c in a["claims"])
    assert [k for k, n in pairs.items() if n > 1] == []


def test_every_claims_file_is_an_absolute_path():
    for a in ATOMS:
        for c in a["claims"]:
            assert c["file"].startswith("/home/ben/code/projects/"), (a["id"], c["file"])


def test_budget_fits_the_real_configuration_and_refuses_an_inflated_atom():
    _, probs = L.budget_rows(ATOMS, BUDGET)
    assert probs == []
    inflated = copy.deepcopy(ATOMS)
    next(a for a in inflated if a["section"] == "introduction")["words"] = 99999
    _, probs = L.budget_rows(inflated, BUDGET)
    assert any(p[1] == "section_budget" for p in probs)


def test_closing_candidates_refuse_a_claim_that_does_not_agree():
    cands = [a for a in ATOMS if a["closing_candidate"]]
    assert cands
    ok = {(c["id"], c["file"]): "agrees" for a in cands for c in a["claims"]}
    assert L.closing_problems(ATOMS, ok) == []
    k = next(iter(ok))
    ok[k] = "unverifiable"
    assert L.closing_problems(ATOMS, ok)


def test_pending_atoms_carry_a_would_be_and_no_claims():
    pend = [a for a in ATOMS if a["status"] == "PENDING"]
    assert pend
    for a in pend:
        assert a["would_be"] and a["claims"] == []
