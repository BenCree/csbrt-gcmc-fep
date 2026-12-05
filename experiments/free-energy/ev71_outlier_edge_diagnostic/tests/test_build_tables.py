"""Two-sided fixtures for the log parser and the table builder.

Each test is a known answer on synthetic input: a failure that was retried
cleanly must count in `any` and not in `final`; a PTX failure must not count as
a constraint failure; a restart must not double the rotamer anchors; a range
over two of three replicates must be blank; the controls must be fixed and
neutral by construction.
"""
from __future__ import annotations

import io
import json
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import build_tables as bt  # noqa: E402

HEAD = "2026-07-27 22:32:51.769 | INFO | somd2.runner._base:__init__:105 - somd2 version: 2026.1.0"
ROT0 = ("2026-07-27 22:32:51.911 | WARNING | ghostly._ghostly:_check_rotamer_anchors:2812 - "
        "Potential rotamer anchor at λ = 0: bond 8-30 is a rotatable sp3 bond. Surviving")
ROT1 = ("2026-07-27 22:32:51.926 | WARNING | ghostly._ghostly:_check_rotamer_anchors:2812 - "
        "Potential rotamer anchor at λ = 1: bond 10-11 is a rotatable sp3 bond. Surviving")


def run(lam):
    return f"2026 | INFO | somd2.runner._runner:run_window:395 - Running λ = {lam} on GPU 0"


def cfail(lam):
    return (f"2026 | WARNING | somd2.runner._runner:_run:581 - Minimisation failed for λ = {lam:.5f}: "
            "SireError::invalid_state: Despite repeated attempts, the minimiser could not minimise "
            "the system while simultaneously satisfying the constraints.")


def pfail(lam):
    return (f"2026 | WARNING | somd2.runner._runner:_run:581 - Minimisation failed for λ = {lam:.5f}: "
            "There was a problem creating the OpenMM context. Perhaps the platform")


def test_constraint_failure_retried_cleanly_counts_any_not_final():
    log = [HEAD, ROT0, ROT1, run(0.7), cfail(0.7), HEAD, ROT0, ROT1, run(0.7)]
    p = bt.parse_log(log)
    assert p["n_attempts"] == 2
    assert p["constraint_lines"] == 1
    assert p["constraint_windows_any"] == 1
    assert p["constraint_windows_final"] == 0


def test_constraint_failure_in_final_attempt_counts_final():
    log = [HEAD, run(0.0), HEAD, run(0.4), cfail(0.4)]
    p = bt.parse_log(log)
    assert p["constraint_windows_final"] == 1
    # lambda 0.0 was not re-run in attempt 2, and it did not fail, so nothing else counts
    assert p["constraint_windows_any"] == 1


def test_failure_in_attempt_one_of_window_not_rerun_is_final():
    # attempt 2 resumes at 0.5: the window 0.2 output is from attempt 1, where it failed
    log = [HEAD, run(0.2), cfail(0.2), HEAD, run(0.5)]
    assert bt.parse_log(log)["constraint_windows_final"] == 1


def test_ptx_failure_is_not_a_constraint_failure():
    p = bt.parse_log([HEAD, run(0.0), pfail(0.0)])
    assert p["context_lines"] == 1
    assert p["constraint_lines"] == 0
    assert p["constraint_windows_any"] == 0


def test_rotamer_anchors_are_not_doubled_by_a_restart():
    p = bt.parse_log([HEAD, ROT0, ROT1, run(0.0), HEAD, ROT0, ROT1, run(0.1)])
    assert p["rotamer_anchor_bonds"] == 2


def test_rotamer_line_does_not_move_a_window_to_the_last_attempt():
    # the header's "at λ = 0" must not make window 0.0 belong to attempt 2
    log = [HEAD, run(0.0), cfail(0.0), HEAD, ROT0, run(0.5)]
    assert bt.parse_log(log)["constraint_windows_final"] == 1


def test_clean_log_has_no_failures():
    p = bt.parse_log([HEAD, ROT0, run(0.0), run(0.1)])
    assert (p["constraint_lines"], p["context_lines"], p["other_lines"]) == (0, 0, 0)


def test_spread_needs_every_replicate():
    assert bt.spread([1.0, None, 3.0]) is None
    assert bt.spread([1.0, 2.5, -0.5]) == 3.0


def test_numeric_reads_units_and_refuses_blank():
    assert bt.numeric("-0.5978 kcal/mol") == -0.5978
    assert bt.numeric("") is None
    assert bt.numeric("nan kcal/mol") is None


def test_rotation_is_a_permutation_and_moves_every_positive_here():
    v = [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    r = bt.rotate(v, len(v) // 2)
    assert sorted(r) == sorted(v)
    assert r == [0, 0, 0, 0, 0, 1, 1, 0, 0, 0]
    assert not any(a == 1 and b == 1 for a, b in zip(v, r))


def test_alternate_sign_is_fixed_and_keeps_blanks():
    assert bt.alternate_sign([1.0, 2.0, None, 4.0]) == [1.0, -2.0, None, -4.0]


def _archive(tmp: Path, series: str, logs: dict[tuple[str, str], list[str]]) -> None:
    with tarfile.open(tmp / f"{series}.tar.gz", "w:gz") as tar:
        for (edge, leg), lines in logs.items():
            data = ("\n".join(lines) + "\n").encode()
            info = tarfile.TarInfo(f"{series}/{edge}/{leg}/log.txt")
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def _analysis(root: Path, series: str, edge: str, ddg: float, dg_b: float, ov: float) -> None:
    d = root / series / edge
    d.mkdir(parents=True)
    d.joinpath("analysis.json").write_text(json.dumps({
        "definition": "delta_delta_g_binding = delta_g_bound - delta_g_free",
        "relative_binding_free_energy": [f"{ddg} kcal/mol", "0.05 kcal/mol"],
        "bound_pmf": [[0.0, "0 kcal/mol", "0 kcal/mol"], [1.0, f"{dg_b} kcal/mol", "0.1 kcal/mol"]],
        "free_pmf": [[0.0, "0 kcal/mol", "0 kcal/mol"], [1.0, f"{dg_b - ddg} kcal/mol", "0.1 kcal/mol"]],
        "bound_adjacent_overlap_minimum": ov,
        "free_adjacent_overlap_minimum": ov + 0.01,
    }))


def test_end_to_end_family_table(tmp_path):
    logs, ana = tmp_path / "logs", tmp_path / "ana"
    logs.mkdir()
    clean = [HEAD, run(0.0)]
    failed = [HEAD, run(0.3), cfail(0.3)]
    for i, s in enumerate(bt.FAMILIES["fep-runs"]):
        _archive(logs, s, {("eA", "bound"): clean, ("eA", "free"): failed if i == 0 else clean,
                           ("eB", "bound"): clean, ("eB", "free"): clean})
        _analysis(ana, s, "eA", [0.1, 0.2, 3.0][i], -5.0 - i, 0.2)
        if i < 2:
            _analysis(ana, s, "eB", 1.0, -4.0, 0.1)
    q: list[dict] = []
    parsed = bt.read_archives(logs, q)
    rows = {r["edge"]: r for r in bt.family_edges("fep-runs", parsed, ana, {"eA": 2.9}, q)}
    a, b = rows["eA"], rows["eB"]
    assert abs(a["range_kcal_mol"] - 2.9) < 1e-9 and a["range_above_2"] == 1
    assert a["free_fail_any"] == 1 and a["free_fail_final"] == 1 and a["n_free_fail_replicates"] == 1
    assert a["bound_fail_any"] == 0
    assert abs(a["dg_bound_range"] - 2.0) < 1e-9
    assert abs(a["min_overlap"] - 0.2) < 1e-9
    assert a["scatter_range_kcal_mol"] == 2.9
    # eB has two of three replicates: no range, counted as lost, and quarantined
    assert b["range_kcal_mol"] is None and b["range_above_2"] is None and b["estimate_lost"] == 1
    assert b["free_fail_any"] == 0
    assert any(r["item"].endswith("/eB") for r in q)
    # the missing rex, rex2 and lambda21 archives are quarantined, not fatal
    assert sum(r["kind"] == "series" for r in q) == 9
