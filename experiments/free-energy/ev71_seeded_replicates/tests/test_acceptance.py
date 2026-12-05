"""The acceptance check and the leg runner's ledger verification refuse every
defect they name, and accept a run that has none (two-sided fixtures)."""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cluster"))
sys.path.insert(0, str(ROOT / "cluster" / "pipeline"))
import check_seeded_run as chk  # noqa: E402

PIN = chk.CONFIG_SHA
FRAME = "f" * 64


def write_ledger(path: Path, n_lambda=11, mismatch=False, zero=False):
    lines = []
    for i in range(n_lambda):
        seed = 0 if zero else 1000 + i
        row = {"event": "context", "lambda": f"{i / 10:.6f}", "ordinal": 0,
               "requested": {"integrator": seed}, "readback": {"integrator": seed},
               "match": not (mismatch and i == 3)}
        lines.append(json.dumps(row))
    path.write_text("\n".join(lines) + "\n")


def make_run(run_dir: Path, seed=42, gcmc=False, config=PIN, frame=FRAME, prep_frame=FRAME,
             leg_seed=None, ledger_kwargs=None, receipt_extra=None, ddg="0.25 kcal/mol"):
    (run_dir / "setup").mkdir(parents=True)
    receipt = {"run_seed": seed, "frame_rule": "medoid_rank:rank1", "frame_density_rep": "rep5",
               "bound_rst7_sha256": frame, "fep_gcmc": 0, "config_sha256": config}
    receipt.update(receipt_extra or {})
    (run_dir / "receipt.json").write_text(json.dumps(receipt))
    (run_dir / "setup" / "fep_preparation.complete.json").write_text(json.dumps(
        {"status": "completed", "signature": {"bound_input_coordinates_sha256": prep_frame}}))
    for leg in ("bound", "free"):
        (run_dir / leg).mkdir()
        sig = {"gcmc": gcmc if leg == "bound" else False, "config_sha256": config,
               "seed": seed if leg_seed is None else leg_seed}
        (run_dir / leg / "fep_leg.complete.json").write_text(
            json.dumps({"status": "completed", "signature": sig}))
        write_ledger(run_dir / leg / "seed_ledger.jsonl", **(ledger_kwargs or {}))
    (run_dir / "analysis.json").write_text(json.dumps(
        {"status": "completed", "relative_binding_free_energy": [ddg, "0.07 kcal/mol"]}))


def test_good_run_is_accepted(tmp_path):
    make_run(tmp_path / "run")
    problems, facts = chk.check_run(tmp_path / "run")
    assert problems == []
    assert facts["seed"] == 42 and facts["ddg"] == pytest.approx(0.25)


@pytest.mark.parametrize("kwargs, fragment", [
    ({"seed": 0}, "run seed"),
    ({"receipt_extra": {"frame_rule": ""}}, "frame_rule"),
    ({"receipt_extra": {"frame_density_rep": None}}, "frame_density_rep"),
    ({"gcmc": True}, "signature.gcmc"),
    ({"config": "0" * 64}, "pin"),
    ({"prep_frame": "e" * 64}, "bound frame other"),
    ({"leg_seed": 43}, "signature.seed"),
    ({"ledger_kwargs": {"mismatch": True}}, "differs from the seed set"),
    ({"ledger_kwargs": {"n_lambda": 10}}, "10 lambda values"),
    ({"ledger_kwargs": {"zero": True}}, "0 lambda values"),
    ({"ddg": "nan kcal/mol"}, "finite ddG"),
])
def test_each_defect_is_refused(tmp_path, kwargs, fragment):
    make_run(tmp_path / "run", **kwargs)
    problems, _ = chk.check_run(tmp_path / "run")
    assert any(fragment in p for p in problems), problems


def test_missing_receipt_is_refused(tmp_path):
    (tmp_path / "run").mkdir()
    problems, _ = chk.check_run(tmp_path / "run")
    assert problems and "receipt" in problems[0]


def write_replicates(root: Path, frames):
    (root / "manifests").mkdir(parents=True)
    with (root / "manifests" / "replicates.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["task", "edge_index", "edge_id", "replicate"])
        for r in (1, 2, 3):
            writer.writerow([r - 1, 0, "a_to_b", r])
    for r, (seed, frame) in enumerate(frames, start=1):
        make_run(root / "runs" / f"rep{r}" / "a_to_b", seed=seed, frame=frame,
                 prep_frame=frame)


def run_cli(root):
    return subprocess.run([sys.executable, str(ROOT / "cluster" / "check_seeded_run.py"),
                           "--root", str(root), "--tasks", "0,1,2"],
                          capture_output=True, text=True)


def test_cli_accepts_three_distinct_replicates(tmp_path):
    write_replicates(tmp_path, [(1, "a" * 64), (2, "b" * 64), (3, "c" * 64)])
    result = run_cli(tmp_path)
    assert result.returncode == 0, result.stdout


def test_cli_refuses_a_shared_frame(tmp_path):
    write_replicates(tmp_path, [(1, "a" * 64), (2, "a" * 64), (3, "c" * 64)])
    result = run_cli(tmp_path)
    assert result.returncode == 1 and "share a bound frame" in result.stdout


def test_cli_refuses_a_shared_seed(tmp_path):
    write_replicates(tmp_path, [(1, "a" * 64), (1, "b" * 64), (3, "c" * 64)])
    result = run_cli(tmp_path)
    assert result.returncode == 1 and "share a seed" in result.stdout


def test_leg_runner_ledger_verification_two_sided(tmp_path):
    pytest.importorskip("yaml")
    import run_fep_leg

    good = tmp_path / "good.jsonl"
    write_ledger(good)
    assert run_fep_leg.verify_seed_ledger(good, 11)["seeded_lambda_values"] == 11
    bad = tmp_path / "bad.jsonl"
    write_ledger(bad, mismatch=True)
    with pytest.raises(RuntimeError):
        run_fep_leg.verify_seed_ledger(bad, 11)
    short = tmp_path / "short.jsonl"
    write_ledger(short, n_lambda=5)
    with pytest.raises(RuntimeError):
        run_fep_leg.verify_seed_ledger(short, 11)
    with pytest.raises(RuntimeError):
        run_fep_leg.verify_seed_ledger(tmp_path / "absent.jsonl", 11)


def test_leg_runner_default_has_no_seed(monkeypatch):
    """Without --seed the parsed options carry none, so the signature gains no key."""
    pytest.importorskip("yaml")
    import run_fep_leg

    monkeypatch.setattr(sys, "argv", ["run_fep_leg.py", "--stream", "s", "--config", "c",
                                      "--output-dir", "o", "--leg", "bound"])
    opt = run_fep_leg.options()
    assert opt.seed is None and opt.seed_shim is None
    source = (ROOT / "cluster" / "pipeline" / "run_fep_leg.py").read_text()
    assert 'if opt.seed is not None:\n        # Keys added only for a seeded leg' in source
