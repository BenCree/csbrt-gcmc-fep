"""Two-sided tests for OpenFE run_fep_leg, analyse_fep, and audit_fep_network."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
import openmm
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import analyse_fep as AF  # noqa: E402
import audit_fep_network as AUD  # noqa: E402
import run_fep_leg as RFL  # noqa: E402
from pipeline_utils import complete_checkpoint  # noqa: E402


def test_normalize_platform_and_inspect_hybrid_system():
    assert RFL._normalize_platform("cuda") == "CUDA"
    assert RFL._normalize_platform("CPU") == "CPU"
    assert RFL._normalize_platform(None) is None

    sys_mm = openmm.System()
    sys_mm.addParticle(12.0)
    sys_mm.addParticle(12.0)
    nb = openmm.NonbondedForce()
    nb.addParticle(0.25, 0.3, 0.1)
    nb.addParticle(-0.25, 0.3, 0.1)
    sys_mm.addForce(nb)
    stats = RFL._inspect_hybrid_system(sys_mm)
    assert stats["n_particles"] == 2
    assert stats["built_system_net_charge_e"] == pytest.approx(0.0)

    # Missing NonbondedForce fails loudly.
    with pytest.raises(ValueError, match="NonbondedForce"):
        RFL._inspect_hybrid_system(openmm.System())


def _write_fake_leg(leg_dir: Path, leg: str, estimate: float, err: float, ovlp: list[list[float]], net_q: float = 0.0) -> None:
    leg_dir.mkdir(parents=True, exist_ok=True)
    log = leg_dir / "runner.stdout.log"
    log.write_text("[pipeline] ok\n")
    dag_res = leg_dir / "dag_result.json"
    dag_res.write_text("{}\n")
    result = leg_dir / "result.json"
    result.write_text(
        json.dumps(
            {
                "status": "completed",
                "leg": leg,
                "n_lambda_windows": len(ovlp),
                "n_particles": 1000,
                "built_system_net_charge_e": net_q,
                "unit_estimate_kcal_mol": estimate,
                "unit_estimate_error_kcal_mol": err,
                "overlap_matrices": [{"matrix": ovlp}],
                "min_adjacent_overlap": min(
                    min(ovlp[i][i + 1], ovlp[i + 1][i]) for i in range(len(ovlp) - 1)
                ),
                "replica_exchange_statistics": {"eigenvalues": [1.0, 0.8]},
            }
        )
    )
    complete_checkpoint(
        leg_dir / "fep_leg.complete.json",
        signature={"leg": leg},
        outputs=[log, result, dag_res],
        details={"leg": leg},
    )


def test_analyse_fep_and_audit_network_two_sided(tmp_path: Path):
    rep1 = tmp_path / "fep-runs-rep1"
    edge1 = rep1 / "cmpd_a_to_cmpd_b"
    ov_b = [[0.7, 0.3, 0.0], [0.3, 0.5, 0.2], [0.0, 0.2, 0.8]]
    ov_f = [[0.6, 0.4, 0.0], [0.4, 0.4, 0.25], [0.0, 0.25, 0.75]]
    _write_fake_leg(edge1 / "bound", "bound", -10.5, 0.3, ov_b)
    _write_fake_leg(edge1 / "free", "free", -8.0, 0.4, ov_f)

    analysis_out = edge1 / "analysis.json"
    AF.main([
        "--bound-output", str(edge1 / "bound"),
        "--free-output", str(edge1 / "free"),
        "--edge-id", "cmpd_a_to_cmpd_b",
        "--output", str(analysis_out),
    ])
    payload = json.loads(analysis_out.read_text())
    assert payload["ddg_kcal_mol"] == pytest.approx(-2.5)
    assert payload["ddg_uncertainty_kcal_mol"] == pytest.approx(math.hypot(0.3, 0.4))
    assert payload["bound_adjacent_overlap_minimum"] == pytest.approx(0.2)
    assert payload["free_adjacent_overlap_minimum"] == pytest.approx(0.25)
    assert payload["relative_binding_free_energy"][0].startswith("-2.500000 kcal/mol")

    # Audit collects OpenFE completion and overlap cleanly.
    rec = AUD.collect_edge(edge1)
    assert rec["complete"] is True
    assert rec["ddg"] == pytest.approx(-2.5)
    assert rec["ovlp"] == pytest.approx(0.2)

    # Negative fixture: corrupted result.json breaks checkpoint hash verification.
    (edge1 / "bound" / "result.json").write_text('{"corrupted": true}\n')
    with pytest.raises(ValueError, match="hash mismatch"):
        AF.main([
            "--bound-output", str(edge1 / "bound"),
            "--free-output", str(edge1 / "free"),
            "--edge-id", "cmpd_a_to_cmpd_b",
            "--output", str(tmp_path / "should_fail.json"),
        ])


def test_run_fep_leg_accepts_gufe_json_list_transformation(tmp_path: Path, monkeypatch):
    """run_fep_leg.main must accept gufe.Transformation.to_json() keyed list format."""
    pytest.importorskip("openfe")
    tx_path = tmp_path / "complex_transformation.json"
    tx_path.write_text(json.dumps([["Transformation-abc", {"name": "demo"}]]))
    out_dir = tmp_path / "bound"

    def fake_run(cmd, stdout=None, stderr=None, check=True, text=True, env=None):
        _write_fake_leg(
            out_dir,
            "bound",
            -4.2,
            0.2,
            [[0.8, 0.2], [0.2, 0.8]],
        )
        (out_dir / "result.json").write_text(
            json.dumps({
                "status": "completed",
                "leg": "bound",
                "n_lambda_windows": 11,
                "n_particles": 500,
                "built_system_net_charge_e": 0.0,
                "unit_estimate_kcal_mol": -4.2,
                "unit_estimate_error_kcal_mol": 0.2,
                "min_adjacent_overlap": 0.25,
            })
        )
        (out_dir / "seed_ledger.jsonl").write_text(
            json.dumps({"event": "host_rng", "requested": 123}) + "\n"
            + json.dumps({"event": "context", "lambda": "0.000000", "match": True, "readback": {"integrator": 456}}) + "\n"
        )
        if stdout is not None:
            stdout.write("[mock] ok\n")

    monkeypatch.setattr(RFL.subprocess, "run", fake_run)
    RFL.main([
        "--transformation", str(tx_path),
        "--leg", "bound",
        "--output-dir", str(out_dir),
        "--platform", "CUDA",
        "--seed", "42",
    ])
    marker = json.loads((out_dir / "fep_leg.complete.json").read_text())
    assert marker["status"] == "completed"
    assert marker["signature"]["seed"] == 42

