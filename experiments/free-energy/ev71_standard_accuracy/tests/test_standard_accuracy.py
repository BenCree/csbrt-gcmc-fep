"""Two-sided tests for ev71_standard_accuracy network solve, pooling, residuals, and parity figure."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from build_standard_accuracy import (  # noqa: E402
    draw_parity_figure,
    heavy_atom_count,
    mid_ranks,
    pool_edges_inverse_variance,
    rank_residuals,
    shift_to_target_mean,
    solve_wls_network,
)


def test_wls_network_solve_exact_planted_graph():
    ligands = ["A", "B", "C", "D"]
    truth = {"A": -2.0, "B": -0.5, "C": 1.0, "D": 1.5}
    edges = [
        ("A", "B", truth["B"] - truth["A"], 0.05),
        ("B", "C", truth["C"] - truth["B"], 0.05),
        ("C", "D", truth["D"] - truth["C"], 0.05),
        ("A", "C", truth["C"] - truth["A"], 0.10),
        ("B", "D", truth["D"] - truth["B"], 0.10),
    ]
    solved = solve_wls_network(ligands, edges)
    assert math.isclose(sum(solved.values()), 0.0, abs_tol=1e-9)
    for lig in ligands:
        assert solved[lig] == pytest.approx(truth[lig], abs=1e-7)


def test_wls_rejects_invalid_sigma_or_empty_inputs():
    with pytest.raises(ValueError):
        solve_wls_network(["A", "B"], [("A", "B", 1.0, 0.0)])
    with pytest.raises(ValueError):
        solve_wls_network([], [])


def test_inverse_variance_pooling_favours_tighter_uncertainty():
    ends = {"e1": ("A", "B")}
    rep_data = {
        1: {"e1": (1.0, 0.1)},
        2: {"e1": (10.0, 1.0)},
        3: {"e1": (10.0, 1.0)},
    }
    pooled = pool_edges_inverse_variance(ends, rep_data)
    assert len(pooled) == 1
    _, _, ddg, sigma = pooled[0]
    w1, w2 = 1.0 / 0.01, 1.0 / 1.0
    expected_ddg = (w1 * 1.0 + w2 * 10.0 + w2 * 10.0) / (w1 + 2 * w2)
    assert ddg == pytest.approx(expected_ddg, abs=1e-12)
    assert sigma == pytest.approx(math.sqrt(1.0 / (w1 + 2 * w2)), abs=1e-12)
    # Missing edge in a replicate raises rather than silently dropping
    with pytest.raises(ValueError):
        pool_edges_inverse_variance(ends, {1: {"e1": (1.0, 0.1)}, 2: {}})


def test_shift_to_target_mean_preserves_differences():
    pred = {"A": -1.0, "B": 0.0, "C": 1.0}
    target = {"A": -10.0, "B": -8.0, "C": -6.0}
    shifted = shift_to_target_mean(pred, target)
    assert sum(shifted.values()) / 3.0 == pytest.approx(-8.0, abs=1e-12)
    assert shifted["B"] - shifted["A"] == pytest.approx(1.0, abs=1e-12)


def test_heavy_atom_count_and_rank_residuals():
    assert heavy_atom_count("CCO") == 3
    assert heavy_atom_count("c1ccccc1") == 6
    with pytest.raises(ValueError):
        heavy_atom_count("not_a_smiles")

    # A variable purely linear in covariate ranks has zero residual
    z = [1.0, 2.0, 3.0, 4.0, 5.0]
    y_confounded = [10.0, 20.0, 30.0, 40.0, 50.0]
    res = rank_residuals(y_confounded, z)
    assert np.allclose(res, 0.0, atol=1e-12)

    # Orthogonal signal survives rank residualisation
    assert mid_ranks([5.0, 1.0, 5.0]) == [2.5, 1.0, 2.5]
    y_osc = [1.0, 5.0, 2.0, 6.0, 3.0]
    res_osc = rank_residuals(y_osc, z)
    assert np.linalg.norm(res_osc) > 1.0


def test_draw_parity_figure_has_zero_extra_words_on_canvas(tmp_path: Path):
    rows = [
        {"dg_exp_kcal_mol": -9.0 + i * 0.5, "fep_pooled_dg_kcal_mol": -9.1 + i * 0.5,
         "rowan_docking_am1bcc_0local_dg_kcal_mol": -8.9 + i * 0.5}
        for i in range(6)
    ]
    out_png = tmp_path / "standard_vs_exp.png"
    commentary = draw_parity_figure(rows, out_png)
    assert out_png.is_file() and out_png.stat().st_size > 0
    assert commentary.is_file()
    txt = commentary.read_text(encoding="utf-8")
    assert "32 EV-A71 2A pyrrolidines" in txt
    assert "y = x" in txt
    assert "\u2014" not in txt
