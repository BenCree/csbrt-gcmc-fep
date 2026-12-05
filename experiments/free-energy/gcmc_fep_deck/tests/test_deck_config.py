"""Two-sided tests of the EV-A71 2A GCMC-FEP deck configuration against the shared decklib."""
import tomllib
from pathlib import Path

import decklib as dl

HERE = Path(__file__).resolve().parent.parent
CFG = tomllib.loads((HERE / "config" / "slides.toml").read_text())
SLIDES = CFG["slide"]
PAPER = HERE.parent / "gcmc_fep_paper"
KEYS = dl.load_keys(PAPER / "config" / "claims.toml")
CONSTS = {k for k, v in tomllib.loads((PAPER / "config" / "constants.toml").read_text()).items() if isinstance(v, dict) and "value" in v}
REQUIRED = ("banner", "title", "bullets", "figure", "caption", "conclusion")


def missing_fields(slide: dict) -> list[str]:
    return [f for f in REQUIRED if not slide.get(f)]


def strings_of(slide: dict) -> list[str]:
    out = [slide["banner"], slide["title"], slide["caption"], slide["conclusion"]]
    return out + list(slide["bullets"])


def test_every_content_slide_has_the_contract_fields():
    for s in SLIDES:
        if s["kind"] == "content":
            assert missing_fields(s) == [], s["id"]


def test_a_planted_slide_missing_its_figure_is_refused():
    bad = {k: "x" for k in REQUIRED if k != "figure"}
    bad["bullets"] = ["x"]
    assert missing_fields(bad) == ["figure"]


def test_the_deck_has_at_least_eight_content_slides_and_unique_ids():
    content = [s for s in SLIDES if s["kind"] == "content"]
    assert len(content) >= 8
    ids = [s["id"] for s in SLIDES]
    assert len(ids) == len(set(ids))
    assert SLIDES[0]["kind"] == "title"


def test_every_figure_file_exists_and_is_a_png():
    for s in SLIDES:
        if s["kind"] == "content":
            p = Path(s["figure"])
            assert p.suffix == ".png" and p.is_file(), (s["id"], s["figure"])


def test_every_printed_token_is_declared():
    for s in SLIDES:
        texts = strings_of(s) if s["kind"] == "content" else [s["title"], s["subtitle"]] + list(s["agenda"])
        for t in texts:
            for kind, arg in dl.TOKEN.findall(t):
                arg = arg.strip()
                if kind == "c":
                    assert arg in CONSTS, (s["id"], arg)
                elif kind in ("idx", "snum"):
                    assert arg in {x["id"] for x in SLIDES}, (s["id"], arg)
                else:
                    assert arg in KEYS, (s["id"], kind, arg)


def test_no_sentence_of_a_slide_exceeds_the_ste_cap_and_a_planted_one_does():
    for s in SLIDES:
        if s["kind"] == "content":
            probs, _ = dl.check_marked_strings(s["id"], [dl.clean_plain(x) for x in s["bullets"]], [])
            assert not any(p[1] == "long_sentence" for p in probs), s["id"]
    long = " ".join(["word"] * 30) + "."
    probs, _ = dl.check_marked_strings("planted", [long], [])
    assert any(p[1] == "long_sentence" for p in probs)
