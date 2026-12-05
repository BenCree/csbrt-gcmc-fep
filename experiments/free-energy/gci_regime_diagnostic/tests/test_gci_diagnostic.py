"""Two-sided unit tests for gci_regime_diagnostic/scripts/run_stage_a.py."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import run_stage_a as rsa  # noqa: E402


def test_analytical_isotherms_known_answer_two_sided():
    rows = rsa.build_toy_isotherms()
    assert len(rows) == 8
    assert all(r["abs_err_le_0p05"] == 1 for r in rows)

    # Known-bad: perturbing exact dF by 0.5 kcal/mol must exceed 0.05 tolerance
    bad_err = abs(float(rows[0]["dg_gci_kcal"]) - (float(rows[0]["dg_exact_kcal"]) + 0.5))
    assert bad_err > 0.05


def test_inverted_isotherms_strict_refusal_two_sided():
    inv_rows = rsa.build_toy_inverted()
    assert len(inv_rows) == 8
    assert all(r["strict_refused"] == 1 for r in inv_rows)

    # Known-good monotone curve must produce zero violations
    clean_n = np.array([rsa._xi_and_n_1site_plus_weak(float(b), -17.0, -7.0)[1] for b in rsa.LADDER])
    assert len(rsa.monotonicity_violations(rsa.LADDER, clean_n)) == 0


def _write_synth_sweep(root: Path, occ_by_win: list[float], ghost_by_win: list[int]) -> None:
    root.mkdir(parents=True, exist_ok=True)
    for i, b in enumerate(rsa.LADDER):
        wdir = root / f"window_{i:02d}"
        wdir.mkdir(parents=True, exist_ok=True)
        (wdir / "SYNTH_titration.json").write_text(
            json.dumps(
                {
                    "target_b": float(b),
                    "minimum_ghost_pool": int(ghost_by_win[i]),
                    "kt_kcal_per_mol": rsa.KT_300K,
                    "mu_hydration_kcal_per_mol": rsa.MU_HYD,
                    "radius_angstrom": 4.0,
                    "standard_volume_angstrom3": 30.345,
                }
            )
        )
        with (wdir / "SYNTH_titration.csv").open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["step", "cycle", "md_steps_completed", "sphere_waters", "ghost_pool"])
            for c in range(1, 21):
                w.writerow([c * 400, c, c * 4000, occ_by_win[i], ghost_by_win[i]])


def test_audit_one_sweep_two_sided(tmp_path: Path):
    clean_occ = [rsa._xi_and_n_1site_plus_weak(float(b), -17.0, -7.0)[1] for b in rsa.LADDER]
    clean_ghosts = [100] * 36
    good_dir = tmp_path / "good_sweep"
    _write_synth_sweep(good_dir, clean_occ, clean_ghosts)
    res_good = rsa.audit_one_sweep("good", "synth", good_dir, "tmp")
    assert res_good["leak_ok"] == 1
    assert res_good["ghost_ok"] == 1
    assert res_good["monotone_ok"] == 1
    assert res_good["has_inversions"] == 0
    assert res_good["dg_gap_ok"] == 1

    bad_occ = list(clean_occ)
    bad_occ[0] = 0.50
    bad_occ[1] = 0.50
    bad_occ[2] = 0.50
    bad_occ[19] = bad_occ[18] - 0.80
    bad_ghosts = [10] * 36
    bad_dir = tmp_path / "bad_sweep"
    _write_synth_sweep(bad_dir, bad_occ, bad_ghosts)
    res_bad = rsa.audit_one_sweep("bad", "synth", bad_dir, "tmp")
    assert res_bad["leak_ok"] == 0
    assert res_bad["ghost_ok"] == 0
    assert res_bad["has_inversions"] == 1


def test_open_solid_angle_and_site_validity_two_sided():
    centre = np.zeros(3)
    # Full surrounding shell at radius 3.5 A -> enclosed
    dirs = rsa.fibonacci_sphere_directions(256)
    shell = dirs * 3.5
    wat = np.array([[0.0, 0.0, 0.0]])
    enclosed_prof = rsa.profile_pocket_site(centre, shell, wat)
    assert enclosed_prof["open_solid_angle_frac"] == 0.0
    assert enclosed_prof["site_valid_ok"] == 1

    # Half-shell (z < 0 only) -> open groove (upper cap unobstructed, lower blocked)
    half_shell = shell[shell[:, 2] < 0.0]
    open_prof = rsa.profile_pocket_site(centre, half_shell, wat)
    assert 0.20 <= open_prof["open_solid_angle_frac"] <= 0.65
    assert open_prof["site_valid_ok"] == 1

    # Clashing atom at 1.0 A -> invalid site
    clash_shell = np.vstack([shell, np.array([[1.0, 0.0, 0.0]])])
    clash_prof = rsa.profile_pocket_site(centre, clash_shell, wat)
    assert clash_prof["site_valid_ok"] == 0


def test_check_gci_slice_two_sided(tmp_path: Path):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "cluster"))
    import check_gci_slice as cgs  # noqa: E402

    wdir = tmp_path / "window_00"
    wdir.mkdir(parents=True)
    valid = {
        "status": "completed",
        "details": {
            "handoff": {"zero_interaction_waters": 0},
            "window": {
                "target_b": -17.0,
                "adams_value_from_loch": -17.0000001,
                "minimum_ghost_pool": 42,
            },
        },
    }
    (wdir / "gci_window.complete.json").write_text(json.dumps(valid))
    ok, _ = cgs.check_window_dir(wdir)
    assert ok is True

    # Planted zero-interaction water failure
    bad1 = json.loads(json.dumps(valid))
    bad1["details"]["handoff"]["zero_interaction_waters"] = 2
    (wdir / "gci_window.complete.json").write_text(json.dumps(bad1))
    ok, msg = cgs.check_window_dir(wdir)
    assert ok is False and "zero_interaction_waters" in msg

    # Planted exhausted ghost pool
    bad2 = json.loads(json.dumps(valid))
    bad2["details"]["window"]["minimum_ghost_pool"] = 0
    (wdir / "gci_window.complete.json").write_text(json.dumps(bad2))
    ok, msg = cgs.check_window_dir(wdir)
    assert ok is False and "minimum_ghost_pool" in msg

    # Planted Adams mismatch
    bad3 = json.loads(json.dumps(valid))
    bad3["details"]["window"]["adams_value_from_loch"] = -16.9
    (wdir / "gci_window.complete.json").write_text(json.dumps(bad3))
    ok, msg = cgs.check_window_dir(wdir)
    assert ok is False and "adams_value_from_loch" in msg

    # Top-level schema (matching real gci_window.complete.json output)
    top_valid = {
        "status": "completed",
        "handoff": {"zero_interaction_waters": 0},
        "window": {
            "target_b": -17.0,
            "adams_value_from_loch": -17.0000001,
            "minimum_ghost_pool": 42,
        },
        "signature": {"window_index": 0},
    }
    (wdir / "gci_window.complete.json").write_text(json.dumps(top_valid))
    ok, _ = cgs.check_window_dir(wdir)
    assert ok is True

    top_bad = json.loads(json.dumps(top_valid))
    top_bad["handoff"]["zero_interaction_waters"] = 1
    (wdir / "gci_window.complete.json").write_text(json.dumps(top_bad))
    ok, msg = cgs.check_window_dir(wdir)
    assert ok is False and "zero_interaction_waters" in msg


def _write_stage_b_synth_runs(
    root: Path,
    wrapped: bool,
    zero_wat_win0: int = 0,
) -> None:
    root.mkdir(parents=True, exist_ok=True)
    for i, b in enumerate(rsa.LADDER):
        wdir = root / f"window_{i:02d}"
        wdir.mkdir(parents=True, exist_ok=True)
        payload = {
            "handoff": {"zero_interaction_waters": zero_wat_win0 if i == 0 else 0},
            "window": {
                "target_b": float(b),
                "adams_value_from_loch": float(b),
                "minimum_ghost_pool": 100,
            },
        }
        if wrapped:
            comp = {
                "status": "completed",
                "details": payload,
                "signature": {"window_index": i},
            }
        else:
            comp = {
                "status": "completed",
                "signature": {"window_index": i},
                **payload,
            }
        (wdir / "gci_window.complete.json").write_text(json.dumps(comp))
        with (wdir / "SYNTH_titration.csv").open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["step", "cycle", "md_steps_completed", "sphere_waters", "ghost_pool"])
            for c in range(1, 21):
                w.writerow([c * 400, c, c * 4000, 0.05 * i, 100])


def test_build_stage_b_tables_schemas_two_sided(tmp_path: Path):
    import build_stage_b_tables as bsbt  # noqa: E402

    for label, wrapped in (("top_level", False), ("details_wrapped", True)):
        good_dir = tmp_path / f"{label}_good"
        _write_stage_b_synth_runs(good_dir, wrapped=wrapped, zero_wat_win0=0)
        wins, low_b, pairs, summary = bsbt.summarise_sweep_windows(
            good_dir, "SYNTH", "synth_rec", 0
        )
        assert len(wins) == 36
        assert len(low_b) == 3
        assert len(pairs) == 35
        assert summary["all_36_valid_ok"] == 1
        assert all(int(r["window_valid_ok"]) == 1 for r in wins)

        bad_dir = tmp_path / f"{label}_bad"
        _write_stage_b_synth_runs(bad_dir, wrapped=wrapped, zero_wat_win0=3)
        wins_bad, _, _, summary_bad = bsbt.summarise_sweep_windows(
            bad_dir, "SYNTH", "synth_rec", 0
        )
        assert summary_bad["all_36_valid_ok"] == 0
        assert wins_bad[0]["window_valid_ok"] == 0
        assert all(int(r["window_valid_ok"]) == 1 for r in wins_bad[1:])
