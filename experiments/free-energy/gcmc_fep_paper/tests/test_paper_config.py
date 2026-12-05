"""Two-sided tests of the EV-A71 2A GCMC-FEP paper configuration against the shared paperlib."""
import re
import tomllib
from pathlib import Path

import paperlib as pl

HERE = Path(__file__).resolve().parent.parent
KEYS = pl.load_keys(HERE / "config" / "claims.toml")
CONSTS = {k: v for k, v in tomllib.loads((HERE / "config" / "constants.toml").read_text()).items() if isinstance(v, dict) and "value" in v}
FIGS = {f["id"]: f for f in tomllib.loads((HERE / "config" / "figures.toml").read_text()).get("figure", [])}
PHRASES = tomllib.loads((HERE / "config" / "typed_ok.toml").read_text())["phrases"]
TEMPLATE = (HERE / "templates" / "gcmc_fep_paper.md.tmpl").read_text()
CLAIM_KINDS = {"est", "ci", "n", "p", "r2", "v", "reg", "k", "kn", "full", "fullk", "br", "cell", "unit", "date", "ph"}


def test_every_declared_key_pins_a_verdict():
    assert KEYS
    for k, spec in KEYS.items():
        assert spec.get("expect") in pl.VERDICTS, k


def test_every_printed_token_is_declared():
    for kind, arg in pl.TOKEN.findall(TEMPLATE):
        arg = arg.strip()
        if kind in CLAIM_KINDS:
            assert arg in KEYS, (kind, arg)
        elif kind == "c":
            assert arg in CONSTS, arg
        elif kind in ("figure", "fig"):
            assert arg in FIGS, arg


def test_constants_name_their_source():
    for k, c in CONSTS.items():
        assert c["source"], k


def test_a_planted_unknown_key_is_refused():
    recs, probs = [], []
    ctx = {"keys": KEYS, "index": {}, "claims": pl.Claims(), "constants": CONSTS, "figures": FIGS, "bib": {}, "labels": {}, "repro": ""}
    pl.render("The range was {{full:NOT_A_KEY}}.", ctx, recs, probs)
    assert probs and probs[0][0] == "token"


def test_planted_typed_defects_are_refused_and_a_clean_sentence_passes():
    kinds = {p[0] for p in pl.check_text("The median range was 0.33 kcal/mol.", PHRASES)}
    assert "typed_number" in kinds
    assert "typed_verdict" in {p[0] for p in pl.check_text("The claim agrees with the range.", PHRASES)}
    assert "number_word" in {p[0] for p in pl.check_text("It found five outlier edges.", PHRASES)}
    assert pl.check_text("The EV-A71 2A series uses AM1-BCC and TIP3P.", PHRASES) == []


# Key prefixes whose claims files python -m claimcheck.grading refuses. 2026-12-01: ("EF_", "SW_", "AB_") (stale, stale, no
# Snakemake record). 2026-12-02: empty, after the owner-authorised rebuilds graded all three 9 of 9, 9 of 9 and 13 of 13 quotable.
# A key listed here may print only inside a section headed NOT_QUOTABLE_HEADING or a legend titled NOT_QUOTABLE_TITLE; when the
# set is empty, no such label may remain, because a label on a quotable result misstates its status.
NOT_QUOTABLE_PREFIXES: tuple[str, ...] = ()
NOT_QUOTABLE_HEADING = "### NOT YET QUOTABLE"
NOT_QUOTABLE_TITLE = "NOT YET QUOTABLE"


def misplaced_unquotable_tokens(template: str, figures: dict, prefixes: tuple[str, ...]) -> list[str]:
    """Return every result token of a refused claims file printed outside the labelled section or a labelled legend."""
    bad = []
    if not prefixes:
        return bad
    start = template.find(NOT_QUOTABLE_HEADING)
    end = template.find("<!-- section:discussion -->")
    for m in pl.TOKEN.finditer(template):
        kind, key = m.group(1), m.group(2).strip()
        if kind in CLAIM_KINDS and key.startswith(prefixes) and not (0 <= start < m.start() < end):
            bad.append(f"template:{kind}:{key}")
    for fid, f in figures.items():
        for kind, key in pl.TOKEN.findall(f.get("legend", "")):
            if kind in CLAIM_KINDS and key.strip().startswith(prefixes) and not f["title"].startswith(NOT_QUOTABLE_TITLE):
                bad.append(f"figure {fid}:{kind}:{key.strip()}")
    return bad


def stale_unquotable_labels(template: str, figures: dict, prefixes: tuple[str, ...]) -> list[str]:
    """Return every NOT YET QUOTABLE label left in the draft when no claims file is refused."""
    if prefixes:
        return []
    out = ["template"] if NOT_QUOTABLE_TITLE in template else []
    return out + [fid for fid, f in figures.items() if NOT_QUOTABLE_TITLE in f.get("title", "") + f.get("legend", "")]


def test_unquotable_results_print_only_in_the_labelled_section_and_no_stale_label_remains():
    assert misplaced_unquotable_tokens(TEMPLATE, FIGS, NOT_QUOTABLE_PREFIXES) == []
    assert stale_unquotable_labels(TEMPLATE, FIGS, NOT_QUOTABLE_PREFIXES) == []


def test_an_unquotable_token_outside_its_label_and_a_stale_label_are_both_refused():
    planted = TEMPLATE.replace("## Abstract\n", "## Abstract\n\nGCMC reorders edges ({{est:AB_G1}}).\n", 1)
    assert "template:est:AB_G1" in misplaced_unquotable_tokens(planted, FIGS, ("AB_",))
    figs = {"X": {"title": "An unlabelled figure.", "legend": "The share is {{est:EF_M1}}."}}
    assert "figure X:est:EF_M1" in misplaced_unquotable_tokens(TEMPLATE, figs, ("EF_",))
    labelled_fig = {"Z": {"title": "NOT YET QUOTABLE. A labelled figure.", "legend": "The share is {{est:EF_M1}}."}}
    assert not [b for b in misplaced_unquotable_tokens(TEMPLATE, labelled_fig, ("EF_",)) if b.startswith("figure")]
    labelled = TEMPLATE + "\n### NOT YET QUOTABLE: a planted label\n"
    assert stale_unquotable_labels(labelled, FIGS, ()) == ["template"]
    assert stale_unquotable_labels(TEMPLATE, {"Y": {"title": "NOT YET QUOTABLE. Planted.", "legend": ""}}, ()) == ["Y"]


VERDICT_KINDS = {"v", "full", "fullk", "br", "cell"}


def verdicts_without_registration(text: str) -> list[str]:
    """Return every verdict-bearing token whose key has no {{reg:KEY}} in the same paragraph (lead 8, 2026-12-01)."""
    bad = []
    for para in re.split(r"\n\s*\n", text):
        toks = [(k, a.strip()) for k, a in pl.TOKEN.findall(para)]
        regs = {a for k, a in toks if k == "reg"}
        bad += [f"{k}:{a}" for k, a in toks if k in VERDICT_KINDS and a not in regs]
    return bad


def test_every_verdict_prints_beside_its_registered_value():
    assert verdicts_without_registration(TEMPLATE) == []
    for fid, f in FIGS.items():
        assert verdicts_without_registration(f.get("legend", "")) == [], fid


def test_a_bare_verdict_is_refused_and_a_registered_one_passes():
    assert verdicts_without_registration("The range is {{full:SC_C1}}.") == ["full:SC_C1"]
    assert verdicts_without_registration("The range is {{full:SC_C1}}.\n\nIt was registered at {{reg:SC_C1}}.") == ["full:SC_C1"]
    assert verdicts_without_registration("The range is {{full:SC_C1}}, registered at {{reg:SC_C1}}.") == []


# Edge names printed in the "Edges that did not produce a result" table are read from upstream run records, not typed from
# memory (2026-12-02). Each must appear in one of these files, which the upstream rules wrote.
EDGE_RECORD_FILES = (
    "/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/data/s1_failed_edges.csv",
    "/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/data/s2_failed_edges.csv",
    "/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/data/quarantine.csv",
    "/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/data/ab_topology.csv",
)
EDGE_NAME = re.compile(r"\bx\d{4}[a-z]_to_x\d{4}[a-z]\b")


def unrecorded_edge_names(template: str) -> list[str]:
    """Return every edge name printed in the template that no upstream record file holds."""
    recorded = set()
    for p in EDGE_RECORD_FILES:
        try:
            recorded |= set(EDGE_NAME.findall(Path(p).read_text()))
        except OSError:
            continue
    return sorted({e for e in EDGE_NAME.findall(template) if e not in recorded})


def test_every_printed_edge_name_comes_from_a_run_record():
    assert EDGE_NAME.search(TEMPLATE), "the failed-edge table prints no edge name"
    assert unrecorded_edge_names(TEMPLATE) == []


def test_an_invented_edge_name_is_refused():
    assert unrecorded_edge_names("The edge x9999z_to_x9998z lost its estimate.") == ["x9999z_to_x9998z"]


def test_template_sections_follow_the_registered_order():
    order = pl.section_order(TEMPLATE)
    want = tomllib.loads((HERE / "config" / "budget.toml").read_text())["order"]
    assert [s for s in order if s in want] == [w for w in want if w in order]
    assert re.search(r"<!-- section:closing -->", TEMPLATE)
