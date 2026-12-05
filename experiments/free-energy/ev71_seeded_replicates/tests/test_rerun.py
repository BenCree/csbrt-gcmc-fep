"""The failed-edge rerun: an appended edge leaves every existing index and seed
alone, a run that died is a refused row (not a missing one), and the free-leg
failure discriminator counts the S1/S2 lines and not the PTX error."""

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "tests"))
import build_run_tables as brt  # noqa: E402
import select_frames as sf  # noqa: E402
from test_acceptance import make_run  # noqa: E402
from test_select_frames import make_raw  # noqa: E402


def test_appended_edge_keeps_existing_indices_and_seeds(tmp_path):
    raw, edges = make_raw(tmp_path)
    base = sf.build(raw, edges, tmp_path / "a")
    more = sf.build(raw, edges, tmp_path / "b", extra_edges=["xA_to_xC", "xZ_to_xC"])
    # xZ has no density series, so it is dropped with its ligand; add a valid one:
    with (raw / "old" / "fep-runs-rep1_manifest.tsv").open("a", newline="") as handle:
        csv.writer(handle, delimiter="\t").writerow(
            [4, "xB_to_xD", "xB", "xD", "/p/xB", "/p/xD", "", ""])
    more = sf.build(raw, edges, tmp_path / "c", extra_edges=["xB_to_xD"])
    old = [(r["task"], r["edge_id"], r["run_seed"]) for r in base["replicates"]]
    new = [(r["task"], r["edge_id"], r["run_seed"]) for r in more["replicates"]]
    assert new[: len(old)] == old
    assert [r["edge_id"] for r in more["replicates"][len(old):]] == ["xB_to_xD"] * 3


def test_failure_lines_count_minimisation_not_ptx(tmp_path):
    log = tmp_path / "log.txt"
    log.write_text("ok\nMinimisation failed: x\nCUDA_ERROR_UNSUPPORTED_PTX_VERSION (222) "
                   "Minimisation failed\nno particle positions satisfying the constraints\n")
    assert brt.failure_lines(log) == 2
    assert brt.pattern_lines(log, brt.PTX) == 1
    assert brt.failure_lines(tmp_path / "absent.txt") == 0


def write_reps(root, edge, rows):
    reps = []
    for r, kind in enumerate(rows, start=1):
        run = root / f"rep{r}" / edge
        if kind == "good":
            make_run(run, seed=100 + r, frame=str(r) * 64, prep_frame=str(r) * 64)
        else:
            run.mkdir(parents=True)
            (run / "receipt.json").write_text(json.dumps({"run_seed": 100 + r}))
            (run / "ended.json").write_text(json.dumps({"exit": 1}))
        reps.append({"edge_id": edge, "replicate": r, "run_seed": 100 + r,
                     "frame_density_rep": f"rep{r}", "bound_rst7_sha256": str(r) * 64})
    return reps


def test_died_run_is_a_refused_row_and_fails_the_edge(tmp_path):
    reps = write_reps(tmp_path, "e1", ["good", "good", "died"])
    runs = brt.run_rows(tmp_path, reps)
    assert len(runs) == 3 and [r["accepted"] for r in runs] == [1, 1, 0]
    out = brt.rerun_rows(runs, [{"edge": "e1", "failure_classes": "x"}])
    assert out[0]["all_three_accepted"] == 0 and out[0]["n_accepted"] == 2


def test_three_good_runs_pass_the_edge(tmp_path):
    reps = write_reps(tmp_path, "e2", ["good", "good", "good"])
    runs = brt.run_rows(tmp_path, reps)
    out = brt.rerun_rows(runs, [{"edge": "e2", "failure_classes": "x"}])
    assert out[0]["all_three_accepted"] == 1 and out[0]["free_leg_clean"] == 1
    assert out[0]["distinct_seeds_and_frames"] == 1


def test_unfinished_edge_has_no_row(tmp_path):
    reps = write_reps(tmp_path, "e3", ["good"])
    runs = brt.run_rows(tmp_path, reps)
    assert brt.rerun_rows(runs, [{"edge": "e3", "failure_classes": "x"}]) == []
