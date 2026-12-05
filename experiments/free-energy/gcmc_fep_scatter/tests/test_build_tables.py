"""Two-sided tests for the gcmc_fep_scatter tables.

Every estimator and every control gets a fixture that must pass and a fixture
that must fail, because a check that only ever sees good data is not a check.
Synthetic throughout, with known answers: seconds to run, no network, no staged
records.

    pytest /home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/tests -q
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))

import build_tables as bt  # noqa: E402


# --------------------------------------------------------------- numeric

def test_numeric_reads_a_biosimspace_quantity():
    assert bt.numeric("-1669.1386 kcal/mol") == pytest.approx(-1669.1386)


def test_numeric_returns_none_for_blank_and_never_zero():
    """A BLANK FREE ENERGY IS NOT ZERO. The failing side of the same fixture."""
    assert bt.numeric("") is None
    assert bt.numeric(None) is None
    assert bt.numeric("   ") is None
    assert bt.numeric("nan") is None
    assert bt.numeric("inf") is None
    assert bt.numeric("not a number") is None
    # And the passing side: a real zero is a zero.
    assert bt.numeric("0.0") == 0.0


# --------------------------------------------------------------- edge range

def test_edge_range_known_answer():
    """The document's worst edge: -4.79, +7.39, +1.34 has a range of 12.18."""
    assert bt.edge_range([-4.79, 7.39, 1.34]) == pytest.approx(12.18)


def test_edge_range_is_zero_for_a_perfectly_reproducing_edge():
    assert bt.edge_range([1.5, 1.5, 1.5]) == 0.0


def test_edge_range_excludes_an_edge_missing_a_replicate():
    """An edge in two of three replicates is EXCLUDED, not averaged over two.

    The failing side: if the range were taken over the two present values it
    would be 2.0 here, and the median would silently report how many runs each
    edge happened to finish.
    """
    assert bt.edge_range([1.0, 3.0, None]) is None
    assert bt.edge_range([None, None, None]) is None


def test_edge_range_excludes_a_blank_free_energy_read_through_numeric():
    values = [bt.numeric("1.0"), bt.numeric("3.0"), bt.numeric("")]
    assert bt.edge_range(values) is None


# --------------------------------------------------------------- identity pair

def test_all_equal_and_all_distinct_are_opposites_on_the_same_fixture():
    """B1 and its failing twin B2, on one fixture each way."""
    same = ["sha_a", "sha_a", "sha_a"]
    different = ["sha_a", "sha_b", "sha_c"]
    assert bt.all_equal(same) and not bt.all_distinct(same)
    assert bt.all_distinct(different) and not bt.all_equal(different)


def test_two_of_three_identical_is_neither():
    """The case that would pass a naive 'are any two the same' test."""
    partial = ["sha_a", "sha_a", "sha_b"]
    assert not bt.all_equal(partial)
    assert not bt.all_distinct(partial)


def test_a_missing_value_makes_both_false_rather_than_true():
    assert not bt.all_equal(["sha_a", "sha_a", None])
    assert not bt.all_distinct(["sha_a", "sha_b", None])


# --------------------------------------------------------------- the control

def test_rotate_one_is_a_derangement():
    """The random control pairs every element with a different partner."""
    values = [1.0, 2.0, 3.0, 4.0]
    rotated = bt.rotate_one(values)
    assert rotated == [2.0, 3.0, 4.0, 1.0]
    assert all(a != b for a, b in zip(values, rotated))


def test_rotate_one_is_deterministic_and_needs_no_seed():
    values = [1.0, 2.0, 3.0]
    assert bt.rotate_one(values) == bt.rotate_one(values)


def test_rotate_one_on_a_constant_list_does_not_derange_it():
    """The known limitation, stated as a test: a rotation cannot derange ties.

    If every computed value were the same, the shuffled control would match too
    and C6 would not be a control. It is a control here because the fifteen
    quoted values span -6.96 to +8.09.
    """
    assert bt.rotate_one([2.0, 2.0, 2.0]) == [2.0, 2.0, 2.0]


# --------------------------------------------------------------- indicator

def test_indicator_distinguishes_not_measured_from_measured_false():
    """binomial_count DROPS a blank and COUNTS a 0. They must not be confused."""
    assert bt.indicator(True) == "1"
    assert bt.indicator(False) == "0"
    assert bt.indicator(None) == ""


# --------------------------------------------------------------- quantile

def test_quantile_known_answers():
    values = [0.0, 1.0, 2.0, 3.0, 4.0]
    assert bt.quantile(values, 0.5) == 2.0
    assert bt.quantile(values, 0.0) == 0.0
    assert bt.quantile(values, 1.0) == 4.0
    assert bt.quantile(values, 0.9) == pytest.approx(3.6)


def test_quantile_of_nothing_is_none():
    assert bt.quantile([], 0.9) is None


# --------------------------------------------------------------- min overlap

def test_prep_coord_sha_is_read_from_the_signature_not_the_top_level():
    """The bug the first run caught: the sha is nested under `signature`."""
    assert bt._prep_coord_sha({"signature": {"bound_input_coordinates_sha256": "abc"}}) == "abc"
    # The fallback, for a record that moves it back to the top.
    assert bt._prep_coord_sha({"bound_input_coordinates_sha256": "abc"}) == "abc"
    # And the failing side: a record with the path but no sha reads as absent,
    # which binomial_count drops rather than counting as a failure.
    assert bt._prep_coord_sha({"bound_input_coordinates": "/x/y.rst7"}) is None
    assert bt._prep_coord_sha({"signature": {}}) is None
    assert bt._prep_coord_sha(None) is None


def test_min_overlap_takes_the_worse_leg():
    row = {"bound_adjacent_overlap_minimum": "0.12",
           "free_adjacent_overlap_minimum": "0.22"}
    assert bt._min_overlap(row) == pytest.approx(0.12)


def test_min_overlap_survives_one_absent_leg():
    assert bt._min_overlap({"bound_adjacent_overlap_minimum": "0.12",
                            "free_adjacent_overlap_minimum": ""}) == pytest.approx(0.12)
    assert bt._min_overlap({"bound_adjacent_overlap_minimum": "",
                            "free_adjacent_overlap_minimum": ""}) is None


# --------------------------------------------------------------- fixture tree

def _leg(path: Path, gcmc: bool, stream: str, outputs: dict) -> None:
    path.mkdir(parents=True, exist_ok=True)
    (path / "fep_leg.complete.json").write_text(json.dumps({
        "status": "completed",
        "stream_sha256": stream,
        "output_sha256": outputs,
        "signature": {"gcmc": gcmc, "stream_sha256": stream},
    }))


def _prep(path: Path, coord_path: str, coord_sha: str) -> None:
    """The real nesting: the PATH is top level, its SHA256 is under `signature`.

    The fixture mirrors thira:.../setup/fep_preparation.complete.json exactly.
    An earlier version of this fixture put the sha at the top level, which made
    the tests pass against code that could not read a real record, so the
    nesting is part of what is being tested.
    """
    path.mkdir(parents=True, exist_ok=True)
    (path / "fep_preparation.complete.json").write_text(json.dumps({
        "bound_input_coordinates": coord_path,
        "signature": {"bound_input_coordinates_sha256": coord_sha},
    }))


def _network(path: Path, rows: list[dict]) -> None:
    path.mkdir(parents=True, exist_ok=True)
    cols = ["edge_id", "state_a", "state_b", "ddg_kcal_mol", "uncertainty_kcal_mol",
            "bound_adjacent_overlap_minimum", "free_adjacent_overlap_minimum",
            "standardised_residual"]
    with (path / "fep_network_edges.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _tree(root: Path, *, ddgs: dict[str, list[float]], gcmc: bool = False,
          seeded: bool = True, shared_coords: bool = True,
          shared_outputs: bool = False, drop: tuple[str, str] | None = None) -> Path:
    """A miniature three-replicate campaign with a known answer in every column.

    `drop` removes one edge from one replicate, which is the exclusion case.
    """
    raw = root / "raw"
    series = ("/home/x/runs/ev71-density-series/LIG/rep5/production/f.rst7"
              if seeded else "/home/x/runs/docked/LIG/pose.rst7")
    for i, arm in enumerate(bt.SCATTER_ARMS, start=1):
        arm_dir = raw / "runs" / arm
        rows = []
        for edge, values in ddgs.items():
            if drop == (arm, edge):
                continue
            a, b = edge.split("_to_")
            rows.append({"edge_id": edge, "state_a": a, "state_b": b,
                         "ddg_kcal_mol": f"{values[i - 1]:.4f}",
                         "uncertainty_kcal_mol": "0.0690",
                         "bound_adjacent_overlap_minimum": "0.1450",
                         "free_adjacent_overlap_minimum": "0.2000",
                         "standardised_residual": f"{values[i - 1] * 10:.4f}"})
            _prep(arm_dir / edge / "setup", series,
                  "coord_sha" if shared_coords else f"coord_sha_{arm}")
            _leg(arm_dir / edge / "bound", gcmc,
                 "stream_sha",
                 {"energy.parquet": "out_sha" if shared_outputs else f"out_sha_{arm}"})
            (arm_dir / edge / "analysis.json").write_text(json.dumps({
                "relative_binding_free_energy": [f"{values[i - 1]:.4f} kcal/mol",
                                                 "0.0690 kcal/mol"]}))
        _network(arm_dir / "network_analysis", rows)
    return raw


# --------------------------------------------------------------- end to end

def test_edges_table_known_answer(tmp_path):
    """A perfect edge, a noisy edge and the document's worst edge."""
    raw = _tree(tmp_path, ddgs={
        "x1a_to_x2a": [1.00, 1.00, 1.00],       # range 0.00
        "x1a_to_x3a": [1.00, 1.30, 1.10],       # range 0.30
        "x4a_to_x5a": [-4.79, 7.39, 1.34],      # range 12.18, above 2
    })
    q: list[dict] = []
    edges, reps = bt.build_edges(raw, q)

    assert [r["edge"] for r in edges] == ["x1a_to_x2a", "x1a_to_x3a", "x4a_to_x5a"]
    assert len(reps) == 9, "one row per edge AND replicate"
    by_edge = {r["edge"]: r for r in edges}
    assert float(by_edge["x1a_to_x2a"]["range_kcal_mol"]) == pytest.approx(0.0)
    assert float(by_edge["x1a_to_x3a"]["range_kcal_mol"]) == pytest.approx(0.30)
    assert float(by_edge["x4a_to_x5a"]["range_kcal_mol"]) == pytest.approx(12.18)
    assert [r["range_above_2"] for r in edges] == ["0", "0", "1"]
    # B1 holds, its twin B2 holds, and the known answer C7 holds.
    assert all(r["bound_coord_sha_identical"] == "1" for r in edges)
    assert all(r["bound_output_differs"] == "1" for r in edges)
    assert all(r["network_matches_analysis"] == "1" for r in edges)
    # The bit-identical edge is caught: its three ddG are equal.
    assert by_edge["x1a_to_x2a"]["ddg_differs"] == "0"
    assert by_edge["x1a_to_x3a"]["ddg_differs"] == "1"
    assert not q


def test_the_manifest_comparison_detects_a_genuine_coordinate_difference(tmp_path):
    """THE FAILING SIDE OF B1. Replicates that do NOT share coordinates.

    Without this fixture, a comparison that read the wrong field would look
    exactly like a campaign that genuinely holds water placement fixed.
    """
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]}, shared_coords=False)
    edges, _ = bt.build_edges(raw, [])
    assert edges[0]["bound_coord_sha_identical"] == "0"


def test_identical_outputs_refute_the_failing_twin(tmp_path):
    """THE FAILING SIDE OF B2. One computation reported three times."""
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]}, shared_outputs=True)
    edges, _ = bt.build_edges(raw, [])
    assert edges[0]["bound_output_differs"] == "0"


def test_an_edge_in_two_of_three_replicates_is_excluded_and_counted(tmp_path):
    """Excluded from the table, present in the quarantine with its reason."""
    raw = _tree(tmp_path, ddgs={
        "x1a_to_x2a": [1.0, 1.2, 1.1],
        "x9a_to_x9b": [5.0, 5.1, 5.2],
    }, drop=("fep-runs-rep3", "x9a_to_x9b"))
    q: list[dict] = []
    edges, reps = bt.build_edges(raw, q)
    assert [r["edge"] for r in edges] == ["x1a_to_x2a"]
    assert len(reps) == 3, "no replicate rows for the excluded edge"
    reasons = [r for r in q if r["item"] == "x9a_to_x9b"]
    assert reasons and "fep-runs-rep3" in reasons[0]["reason"]


def test_a_blank_free_energy_excludes_the_edge_and_is_never_read_as_zero(tmp_path):
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]})
    table = raw / "runs" / "fep-runs-rep2" / "network_analysis" / "fep_network_edges.csv"
    text = table.read_text().replace("1.2000", "")
    table.write_text(text)
    q: list[dict] = []
    edges, reps = bt.build_edges(raw, q)
    assert edges == [] and reps == []
    assert any("blank" in r["reason"] for r in q)


def test_network_table_disagreeing_with_the_raw_analysis_is_caught(tmp_path):
    """THE FAILING SIDE OF C7: the known answer must be able to fail."""
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]})
    bad = raw / "runs" / "fep-runs-rep1" / "x1a_to_x2a" / "analysis.json"
    bad.write_text(json.dumps({
        "relative_binding_free_energy": ["99.0000 kcal/mol", "0.0690 kcal/mol"]}))
    edges, _ = bt.build_edges(raw, [])
    assert edges[0]["network_matches_analysis"] == "0"


def test_a_missing_file_is_one_quarantine_row_and_the_rest_still_runs(tmp_path):
    raw = _tree(tmp_path, ddgs={
        "x1a_to_x2a": [1.0, 1.2, 1.1],
        "x3a_to_x4a": [2.0, 2.2, 2.1],
    })
    (raw / "runs" / "fep-runs-rep1" / "x1a_to_x2a" / "analysis.json").unlink()
    q: list[dict] = []
    edges, _ = bt.build_edges(raw, q)
    assert len(edges) == 2, "the other edge is still tabulated"
    assert any(r["reason"] == "absent" for r in q)
    assert {r["edge"]: r["network_matches_analysis"] for r in edges}["x1a_to_x2a"] == ""


# --------------------------------------------------------------- arms

def test_arms_table_gcmc_off_and_seeded(tmp_path):
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]}, gcmc=False, seeded=True)
    q: list[dict] = []
    rows = bt.build_arms(raw, q)
    staged = {r["arm"]: r for r in rows if r["arm"] in bt.SCATTER_ARMS}
    assert all(r["bound_gcmc_off"] == "1" for r in staged.values())
    assert all(r["seeds_from_density_series"] == "1" for r in staged.values())
    assert all(r["completed_without_gcmc_seed"] == "0" for r in staged.values())


def test_arms_table_detects_gcmc_left_on_and_an_unseeded_arm(tmp_path):
    """THE FAILING SIDE OF A1 AND A2, and A3 going non-zero with them."""
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]}, gcmc=True, seeded=False)
    rows = bt.build_arms(raw, [])
    staged = {r["arm"]: r for r in rows if r["arm"] in bt.SCATTER_ARMS}
    assert all(r["bound_gcmc_off"] == "0" for r in staged.values())
    assert all(r["seeds_from_density_series"] == "0" for r in staged.values())
    assert all(r["completed_without_gcmc_seed"] == "1" for r in staged.values())


def test_an_arm_with_no_records_is_blank_not_a_failure(tmp_path):
    """A1 and A2 must drop an unmeasured arm, not count it against the claim."""
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]})
    q: list[dict] = []
    rows = bt.build_arms(raw, q)
    absent = [r for r in rows if r["arm"] == "_nogcmc_smoke"][0]
    assert absent["bound_gcmc_off"] == ""
    assert absent["seeds_from_density_series"] == ""
    assert absent["completed_without_gcmc_seed"] == "0", "no analyses, so nothing completed"
    assert any(r["item"] == "_nogcmc_smoke" for r in q)


# --------------------------------------------------------------- ligands

def _affinity(path: Path, rows: list[tuple[str, str]]) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["ligand_name", "experimental_pKD"])
        writer.writerows(rows)
    return path


def test_ligands_span_and_bounds_known_answer(tmp_path):
    """The document's bounds, with both attained and nothing outside."""
    path = _affinity(tmp_path / "aff.csv",
                     [("a", "5.029"), ("b", "6.500"), ("c", "7.938")])
    rows = bt.build_ligands(path, [])
    assert [r["pkd_within_doc_bounds"] for r in rows] == ["1", "1", "1"]
    assert [r["pkd_at_doc_bound"] for r in rows] == ["1", "0", "1"]
    span = max(float(r["dg_exp_kcal_mol"]) for r in rows) - \
        min(float(r["dg_exp_kcal_mol"]) for r in rows)
    assert span == pytest.approx(3.97, abs=0.005), "the document's 3.97 at 298.15 K"


def test_a_compound_outside_the_bounds_is_caught(tmp_path):
    """THE FAILING SIDE OF C3."""
    path = _affinity(tmp_path / "aff.csv", [("a", "4.000"), ("b", "7.938")])
    rows = bt.build_ligands(path, [])
    # Rows come back sorted by ligand, so "a" at pK_D 4.000 is the one outside.
    assert [(r["ligand"], r["pkd_within_doc_bounds"]) for r in rows] == [("a", "0"), ("b", "1")]


def test_a_blank_pkd_is_quarantined_not_read_as_zero(tmp_path):
    path = _affinity(tmp_path / "aff.csv", [("a", ""), ("b", "7.938")])
    q: list[dict] = []
    rows = bt.build_ligands(path, q)
    assert [r["ligand"] for r in rows] == ["b"]
    assert any(r["item"] == "a" for r in q)


# --------------------------------------------------------------- document join

def _document(path: Path, rows: list[tuple[str, str, str]]) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["doc_value", "edge_id", "replicate", "doc_ddg_kcal_mol",
                         "doc_range_kcal_mol"])
        for edge, rep, value in rows:
            writer.writerow([f"{edge}_rep{rep}", edge, rep, value, ""])
    return path


def test_document_join_matches_and_its_shuffled_control_does_not(tmp_path):
    """C5 and C6 on one fixture: the right pairing matches, the rotated one does not."""
    raw = _tree(tmp_path, ddgs={
        "x1a_to_x2a": [-4.7861, 7.3912, 1.3433],
        "x3a_to_x4a": [-5.7574, -3.2266, 1.7701],
    })
    _, reps = bt.build_edges(raw, [])
    doc = _document(tmp_path / "doc.csv", [
        ("x1a_to_x2a", "1", "-4.79"), ("x1a_to_x2a", "2", "7.39"),
        ("x1a_to_x2a", "3", "1.34"),
        ("x3a_to_x4a", "1", "-5.76"), ("x3a_to_x4a", "2", "-3.23"),
        ("x3a_to_x4a", "3", "1.77"),
    ])
    rows = bt.build_doc_check(doc, reps, [])
    assert len(rows) == 6
    assert all(r["matches_doc"] == "1" for r in rows), "C5: every quoted value reproduces"
    assert all(r["matches_doc_shuffled"] == "0" for r in rows), "C6: a wrong pairing fails"


def test_document_join_fails_on_a_wrong_replicate_order(tmp_path):
    """The failing side of C5: the rep1/rep2/rep3 order is an ASSUMPTION."""
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [-4.7861, 7.3912, 1.3433]})
    _, reps = bt.build_edges(raw, [])
    doc = _document(tmp_path / "doc.csv", [
        ("x1a_to_x2a", "1", "7.39"), ("x1a_to_x2a", "2", "-4.79"),
        ("x1a_to_x2a", "3", "1.34"),
    ])
    rows = bt.build_doc_check(doc, reps, [])
    assert [r["matches_doc"] for r in rows] == ["0", "0", "1"]


def test_a_quoted_edge_the_records_lack_is_quarantined(tmp_path):
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1]})
    _, reps = bt.build_edges(raw, [])
    doc = _document(tmp_path / "doc.csv", [("x9z_to_x9y", "1", "1.00")])
    q: list[dict] = []
    rows = bt.build_doc_check(doc, reps, q)
    assert rows == []
    assert any("the records do not have" in r["reason"] for r in q)


# --------------------------------------------------------------- the unit

def test_every_table_has_one_row_per_declared_resampling_unit(tmp_path):
    """THE PER-EDGE UNIT IS RESPECTED, which is what lets the bootstrap resample
    edges and not rows. binomial_count refuses a table with two rows under one
    unit, so this is the property that keeps the claims adjudicable."""
    raw = _tree(tmp_path, ddgs={
        "x1a_to_x2a": [1.0, 1.2, 1.1],
        "x3a_to_x4a": [2.0, 2.2, 2.1],
    })
    edges, reps = bt.build_edges(raw, [])
    arms = bt.build_arms(raw, [])
    assert len({r["edge"] for r in edges}) == len(edges) == 2
    assert len({r["edge_replicate"] for r in reps}) == len(reps) == 6
    assert len({r["arm"] for r in arms}) == len(arms) == len(bt.ARMS)


def test_the_constant_control_column_is_constant(tmp_path):
    """B4 needs a column with no ordering at all, or it is not degenerate."""
    raw = _tree(tmp_path, ddgs={"x1a_to_x2a": [1.0, 1.2, 1.1],
                                "x3a_to_x4a": [2.0, 2.2, 2.1]})
    edges, _ = bt.build_edges(raw, [])
    assert {r["const_one"] for r in edges} == {"1"}
