"""Two-sided tests for the sampler-log parser and the known-answer join.

Each estimator gets a known-good fixture it must read correctly and a known-bad one it must
refuse. The bad cases are the failures that would otherwise produce a plausible wrong number
rather than an error: a truncated run read as a complete one, a resumed log read as one chain,
a stage label matched loosely so UVT1 and production lines mix, and a join trimmed to the
shorter of two files.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent / "scripts"
PARSER = SCRIPTS / "sampler_log_trace.py"
JOIN = SCRIPTS / "join_traces.py"


def sampler_line(stage: str, cycle: int, total: int, waters: int, accepted: int, ins: int, dels: int) -> str:
    return (
        f"{stage} {cycle}/{total}: sphere_waters={waters} move_calls={cycle} "
        f"accepted_transitions={accepted} insertions={ins} deletions={dels}"
    )


def write_log(path: Path, rows, stage="Production", total=None, noise=True) -> Path:
    total = total if total is not None else len(rows)
    lines = []
    if noise:
        lines += ["=== h08_gcmc arm=drop ===", "MD=1.00s Loch=0.20s"]
    for index, (waters, accepted, ins, dels) in enumerate(rows, start=1):
        lines.append(sampler_line(stage, index, total, waters, accepted, ins, dels))
        if noise:
            lines.append(f"MD=1.00s Loch=0.2{index % 10}s")
    path.write_text("\n".join(lines) + "\n")
    return path


def run_parser(log: Path, out: Path, summary: Path, *, stage="Production", cycles=3, attempts=200):
    return subprocess.run(
        [
            sys.executable, "-I", str(PARSER),
            "--log", str(log), "--stage", stage, "--arm", "h08_drop",
            "--expect-cycles", str(cycles), "--attempts-per-cycle", str(attempts),
            "--ps-per-frame", "4.0", "--seed", "1",
            "--trace", str(out), "--summary", str(summary),
        ],
        capture_output=True, text=True,
    )


# ------------------------------------------------------------------ known good


def test_a_complete_log_is_read_and_every_value_is_kept(tmp_path):
    """The known answer: four cycles in, four rows out, with the counters differenced."""
    rows = [(50, 10, 6, 4), (52, 21, 13, 8), (51, 33, 19, 14), (53, 44, 26, 18)]
    log = write_log(tmp_path / "p.log", rows)
    out = tmp_path / "trace.csv"
    result = run_parser(log, out, tmp_path / "s.json", cycles=4)
    assert result.returncode == 0, result.stderr

    table = list(csv.DictReader(out.open()))
    assert [int(r["n_sphere_loch"]) for r in table] == [50, 52, 51, 53]
    assert [int(r["frame"]) for r in table] == [0, 1, 2, 3]
    assert [float(r["time_ps"]) for r in table] == [0.0, 4.0, 8.0, 12.0]
    # Accepted insertions and deletions are cumulative in the log and differenced here.
    assert [int(r["n_gcmc_exchange"]) for r in table] == [10, 11, 12, 11]
    # mc-04: the acceptance rate is against the DECLARED attempts, never an inferred count.
    # NOT an acceptance rate: print_sampler emits num_accepted_moves(), while Loch's own rate
    # (loch/_sampler.py:1031) uses num_accepted_attempts(). The denominator is the declared
    # attempt count either way, which is what is checked here.
    assert float(table[-1]["accepted_transitions_per_attempt"]) == pytest.approx(44 / (4 * 200))

    summary = json.loads((tmp_path / "s.json").read_text())
    assert summary["accepted_insertions_total"] == 26
    assert summary["accepted_deletions_total"] == 18
    assert summary["total_attempts"] == 800


def test_the_stage_label_is_matched_exactly_so_uvt1_and_production_never_mix(tmp_path):
    """A frozen UVT1 pasted into a production log must not be read as production."""
    lines = [sampler_line("UVT1", i, 3, 5, 0, 0, 0) for i in (1, 2, 3)]
    lines += [sampler_line("Production", i, 2, 50 + i, 10 * i, 6 * i, 4 * i) for i in (1, 2)]
    log = tmp_path / "mixed.log"
    log.write_text("\n".join(lines) + "\n")

    out = tmp_path / "t.csv"
    assert run_parser(log, out, tmp_path / "s.json", cycles=2).returncode == 0
    table = list(csv.DictReader(out.open()))
    assert [int(r["n_sphere_loch"]) for r in table] == [51, 52]

    uvt1 = tmp_path / "u.csv"
    assert run_parser(log, uvt1, tmp_path / "su.json", stage="UVT1", cycles=3).returncode == 0
    assert [int(r["n_sphere_loch"]) for r in csv.DictReader(uvt1.open())] == [5, 5, 5]


def test_a_frozen_sampler_is_read_as_frozen_and_not_as_an_error(tmp_path):
    """The failing case the whole experiment exists to catch must come through as numbers.

    A sampler that accepts nothing gives a flat count and zero exchange. That is a result, not
    a malfunction, and the parser must report it rather than refuse it: the verdict on whether
    it is acceptable belongs to the claim.
    """
    rows = [(45, 0, 0, 0)] * 5
    out = tmp_path / "frozen.csv"
    result = run_parser(write_log(tmp_path / "f.log", rows), out, tmp_path / "s.json", cycles=5)
    assert result.returncode == 0, result.stderr
    table = list(csv.DictReader(out.open()))
    assert {int(r["n_gcmc_exchange"]) for r in table} == {0}
    summary = json.loads((tmp_path / "s.json").read_text())
    assert float(summary["accepted_transitions_per_attempt"]) == 0.0
    # mc-04 stays open and the summary must say so rather than offering a lookalike number.
    assert summary["mc_04_acceptance_rate"] is None


# ------------------------------------------------------------------ known bad


def test_a_truncated_run_is_refused_rather_than_trimmed_to_fit(tmp_path):
    rows = [(50, 10, 6, 4)] * 3
    result = run_parser(write_log(tmp_path / "p.log", rows, total=10), tmp_path / "t.csv",
                        tmp_path / "s.json", cycles=10)
    assert result.returncode != 0
    assert "truncated" in (result.stderr + result.stdout)


def test_a_resumed_or_concatenated_log_is_refused(tmp_path):
    """Cycle numbers restarting at 1 mean two chains, which must not be read as one."""
    lines = [sampler_line("Production", i, 2, 50, 1, 1, 0) for i in (1, 2)]
    lines += [sampler_line("Production", i, 2, 60, 1, 1, 0) for i in (1, 2)]
    log = tmp_path / "resumed.log"
    log.write_text("\n".join(lines) + "\n")
    result = run_parser(log, tmp_path / "t.csv", tmp_path / "s.json", cycles=4)
    assert result.returncode != 0
    assert "not 1..n" in (result.stderr + result.stdout)


def test_a_log_with_no_sampler_lines_is_refused(tmp_path):
    log = tmp_path / "empty.log"
    log.write_text("STAGE production: starting\nMD=1.00s Loch=0.20s\n")
    result = run_parser(log, tmp_path / "t.csv", tmp_path / "s.json", cycles=3)
    assert result.returncode != 0
    assert "No Production sampler lines" in (result.stderr + result.stdout)


# ------------------------------------------------------------------ the join


def geometric_trace(path: Path, counts, changes) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["arm", "frame", "time_ps", "n_sphere", "n_sphere_changes"])
        for index, (count, change) in enumerate(zip(counts, changes)):
            writer.writerow(["h08_drop", index, f"{index * 4.0:.4f}", count, change])
    return path


def run_join(sampler: Path, geometric: Path, out: Path, report: Path, blocks: int = 3):
    return subprocess.run(
        [
            sys.executable, "-I", str(JOIN),
            "--sampler-trace", str(sampler), "--geometric-trace", str(geometric),
            "--geometric-column", "n_sphere", "--geometric-change-column", "n_sphere_changes",
            "--arm", "h08_drop", "--blocks", str(blocks),
            "--out", str(out), "--report", str(report),
        ],
        capture_output=True, text=True,
    )


def test_the_known_answer_join_agrees_when_both_counts_are_the_same(tmp_path):
    rows = [(50, 10, 6, 4), (52, 21, 13, 8), (51, 33, 19, 14)]
    sampler = tmp_path / "s.csv"
    run_parser(write_log(tmp_path / "p.log", rows), sampler, tmp_path / "ss.json", cycles=3)
    geometric = geometric_trace(tmp_path / "g.csv", [50, 52, 51], [0, 3, 2])
    out = tmp_path / "paired.csv"
    assert run_join(sampler, geometric, out, tmp_path / "r.json").returncode == 0
    report = json.loads((tmp_path / "r.json").read_text())
    assert report["frames_where_the_two_counts_differ"] == 0
    assert report["largest_absolute_difference"] == 0


def test_the_known_answer_join_records_a_disagreement_rather_than_hiding_it(tmp_path):
    """A geometric count that counts ghosts as water must show up, not be silently accepted."""
    rows = [(50, 10, 6, 4), (52, 21, 13, 8), (51, 33, 19, 14)]
    sampler = tmp_path / "s.csv"
    run_parser(write_log(tmp_path / "p.log", rows), sampler, tmp_path / "ss.json", cycles=3)
    geometric = geometric_trace(tmp_path / "g.csv", [95, 97, 96], [0, 3, 2])
    out = tmp_path / "paired.csv"
    assert run_join(sampler, geometric, out, tmp_path / "r.json").returncode == 0
    report = json.loads((tmp_path / "r.json").read_text())
    assert report["frames_where_the_two_counts_differ"] == 3
    assert report["largest_absolute_difference"] == 45
    # The rows are still written: the verdict is the claim's, not this script's.
    assert len(list(csv.DictReader(out.open()))) == 3


def test_the_join_refuses_two_files_of_different_length(tmp_path):
    rows = [(50, 10, 6, 4), (52, 21, 13, 8), (51, 33, 19, 14)]
    sampler = tmp_path / "s.csv"
    run_parser(write_log(tmp_path / "p.log", rows), sampler, tmp_path / "ss.json", cycles=3)
    geometric = geometric_trace(tmp_path / "g.csv", [50, 52], [0, 3])
    result = run_join(sampler, geometric, tmp_path / "paired.csv", tmp_path / "r.json")
    assert result.returncode != 0
    assert "truncated file" in (result.stderr + result.stdout)
