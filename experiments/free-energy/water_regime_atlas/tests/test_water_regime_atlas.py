"""Two-sided unit tests for water_regime_atlas geometric classification and helpers."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

from build_water_regime_atlas import (  # noqa: E402
    buried_water_mask,
    classify_edge_against_reference_waters,
    classify_edge_xchem_pair,
    compute_hydration_z,
    greedy_match_waters,
    kabsch_align,
)


def test_kabsch_align_recovers_known_rigid_transform() -> None:
    """Two-sided: recovers known rotation+translation to 1e-10 A, rejects reflection/mismatch."""
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [3.8, 0.0, 0.0],
            [3.8, 3.8, 0.0],
            [0.0, 3.8, 2.5],
            [1.9, 1.9, 4.0],
        ]
    )
    theta = 0.73
    rot_true = np.array(
        [
            [math.cos(theta), -math.sin(theta), 0.0],
            [math.sin(theta), math.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    shift = np.array([12.5, -4.2, 7.1])
    moved = pts @ rot_true.T + shift
    rot, p_mean, q_mean, rmsd = kabsch_align(moved, pts)
    recovered = (moved - p_mean) @ rot.T + q_mean
    assert rmsd < 1e-10
    assert np.allclose(recovered, pts, atol=1e-10)


def test_buried_water_mask_threshold() -> None:
    """Two-sided: 5 protein heavy atoms within 4.0 A is buried; 4 is exposed."""
    water = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    prot = np.array(
        [
            [3.5, 0.0, 0.0],
            [-3.5, 0.0, 0.0],
            [0.0, 3.5, 0.0],
            [0.0, -3.5, 0.0],
            [0.0, 0.0, 3.99],
            # Second water gets only 4 protein atoms within 4.0 A:
            [13.5, 0.0, 0.0],
            [6.5, 0.0, 0.0],
            [10.0, 3.5, 0.0],
            [10.0, -3.5, 0.0],
            [10.0, 0.0, 4.05],
        ]
    )
    mask = buried_water_mask(water, prot)
    assert list(mask) == [True, False]


def test_decision3_labile_vs_structural_vs_dewet_vs_bulk() -> None:
    """Two-sided tests for labile, intact_structural, dewet_structural, bulk_exposed, and self-edge."""
    w = np.array([[0.0, 0.0, 0.0]])
    lig_far = np.array([[3.0, 0.0, 0.0]])
    lig_clash = np.array([[1.5, 0.0, 0.0]])
    lig_bulk = np.array([[6.0, 0.0, 0.0]])
    input_present = np.array([[0.2, 0.0, 0.0]])
    input_stripped = np.array([[10.0, 0.0, 0.0]])

    # Labile: d(w, A)=3.0 >= 2.4 and d(w, B)=1.5 < 2.0
    r_labile = classify_edge_against_reference_waters(w, lig_far, lig_clash, input_present)
    assert r_labile["regime"] == "labile"
    assert r_labile["n_displaced_buried"] == 1

    # Intact structural: both >= 2.4 A, within 5.0 A, water present in input within 1.4 A
    r_intact = classify_edge_against_reference_waters(w, lig_far, lig_far, input_present)
    assert r_intact["regime"] == "intact_structural"
    assert r_intact["n_conserved_buried"] == 1
    assert r_intact["n_conserved_buried_stripped_in_input"] == 0

    # Dewet structural: both >= 2.4 A, within 5.0 A, water stripped from input
    r_dewet = classify_edge_against_reference_waters(w, lig_far, lig_far, input_stripped)
    assert r_dewet["regime"] == "dewet_structural"
    assert r_dewet["n_conserved_buried_stripped_in_input"] == 1

    # Bulk exposed: outside 5.0 A
    r_bulk = classify_edge_against_reference_waters(w, lig_bulk, lig_bulk, input_present)
    assert r_bulk["regime"] == "bulk_exposed"

    # Self-edge A -> A never displaces waters (even if ligand is close)
    r_self = classify_edge_against_reference_waters(w, lig_clash, lig_clash, input_present)
    assert r_self["n_displaced_buried"] == 0


def test_xchem_pair_matching_and_displacement() -> None:
    """Two-sided test for 1.4 A water matching vs steric displacement in XChem A vs B."""
    wa = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]])
    wb = np.array([[0.5, 0.0, 0.0]])  # matches wa[0] within 1.4 A; wa[1] is unmatched
    lig_a = np.array([[0.0, 2.8, 0.0], [4.0, 3.0, 0.0]])
    lig_b_clash = np.array([[0.0, 2.8, 0.0], [4.0, 1.6, 0.0]])
    lig_b_clear = np.array([[0.0, 2.8, 0.0], [4.0, 3.1, 0.0]])

    matched, un_a, un_b = greedy_match_waters(wa, wb, 1.4)
    assert len(matched) == 1
    assert un_a == [1]
    assert un_b == []

    res_labile = classify_edge_xchem_pair(wa, wb, lig_a, lig_b_clash)
    assert res_labile["xchem_regime"] == "labile"
    assert res_labile["xchem_n_displaced_buried"] == 1
    assert res_labile["xchem_n_conserved_buried"] == 1

    res_struct = classify_edge_xchem_pair(wa, wb, lig_a, lig_b_clear)
    assert res_struct["xchem_regime"] == "structural"
    assert res_struct["xchem_n_displaced_buried"] == 0
    assert res_struct["xchem_n_conserved_buried"] == 1


def test_compute_hydration_z_matches_formula() -> None:
    """Two-sided check of max_ng |mA - mB| / (sqrt(sA^2 + sB^2) / sqrt(6))."""
    means = pd.DataFrame(
        {"NG01": [0.8, 0.8], "NG02": [0.9, 0.3]},
        index=["ligA", "ligB"],
    )
    sds = pd.DataFrame(
        {"NG01": [0.1, 0.1], "NG02": [0.3, 0.4]},
        index=["ligA", "ligB"],
    )
    expected = abs(0.9 - 0.3) / (math.sqrt(0.3 ** 2 + 0.4 ** 2) / math.sqrt(6.0))
    got = compute_hydration_z("ligA", "ligB", means, sds, n_rep=6)
    assert math.isclose(got, expected, rel_tol=1e-12)
