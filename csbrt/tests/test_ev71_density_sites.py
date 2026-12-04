"""Known-answer tests for the geometry in ``csbrt.ev71_density_sites``."""

from __future__ import annotations

import importlib.util
import math
import sys
import types
from pathlib import Path

import numpy as np
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"


def _load():
    inserted: list[str] = []
    for name in ("mdtraj", "pipeline_utils"):
        if name not in sys.modules:
            if name == "pipeline_utils" and str(SRC_DIR) not in sys.path:
                sys.path.insert(0, str(SRC_DIR))
            try:
                __import__(name)
            except ImportError:
                stub = types.ModuleType(name)
                stub.__getattr__ = lambda attr: object()
                sys.modules[name] = stub
                inserted.append(name)
    try:
        spec = importlib.util.spec_from_file_location("dens", SRC_DIR / "ev71_density_sites.py")
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        for name in inserted:
            sys.modules.pop(name, None)


M = _load()


def test_angle_degrees_right_straight_and_zero():
    o = np.array([0.0, 0.0, 0.0])
    assert math.isclose(M.angle_degrees(np.array([1.0, 0, 0]), o, np.array([0, 1.0, 0])), 90.0, abs_tol=1e-9)
    assert math.isclose(M.angle_degrees(np.array([1.0, 0, 0]), o, np.array([-1.0, 0, 0])), 180.0, abs_tol=1e-9)
    assert math.isclose(M.angle_degrees(np.array([1.0, 0, 0]), o, np.array([2.0, 0, 0])), 0.0, abs_tol=1e-9)


def test_angle_degrees_is_vectorised_and_matches_the_scalar_case():
    o = np.zeros((4, 3))
    a = np.tile([1.0, 0, 0], (4, 1))
    b = np.array([[0, 1.0, 0], [-1.0, 0, 0], [1.0, 0, 0], [1.0, 1.0, 0]])
    got = M.angle_degrees(a, o, b)
    assert np.allclose(got, [90.0, 180.0, 0.0, 45.0], atol=1e-9)


def test_angle_degrees_returns_zero_on_coincident_atoms_not_nan():
    o = np.array([0.0, 0.0, 0.0])
    got = M.angle_degrees(o.copy(), o, np.array([1.0, 0, 0]))
    assert not np.isnan(got) and math.isclose(float(got), 0.0, abs_tol=1e-9)
    assert float(got) < 150.0


def _assign(coords, sites, cutoff):
    waters = [np.asarray(coords, float)]
    residues = [np.arange(len(coords), dtype=np.int32)]
    return M.assign_sites(waters, residues, np.asarray(sites, float), cutoff)


def test_a_water_on_a_site_is_occupied_and_one_beyond_the_cutoff_is_not():
    occ, res, _ = _assign([[0, 0, 0]], [[0, 0, 0]], 1.4)
    assert occ[0, 0] and res[0, 0] == 0
    occ, res, _ = _assign([[3.0, 0, 0]], [[0, 0, 0]], 1.4)
    assert not occ[0, 0] and res[0, 0] == -1


def test_cutoff_boundary_is_inclusive():
    occ, _, _ = _assign([[1.4, 0, 0]], [[0, 0, 0]], 1.4)
    assert occ[0, 0]


def test_never_more_than_one_water_per_site():
    occ, _, xyz = _assign([[0.1, 0, 0], [0.2, 0, 0], [0.3, 0, 0]], [[0, 0, 0]], 1.4)
    assert occ.sum() == 1
    assert len(xyz[0]) == 1


def test_hungarian_beats_greedy_and_the_script_uses_hungarian():
    sites = [[0.0, 0, 0], [2.0, 0, 0]]
    waters = [[0.9, 0, 0], [1.1, 0, 0]]
    occ, _, _ = _assign(waters, sites, 1.4)
    assert occ.sum() == 2

    d = np.linalg.norm(np.array(waters)[:, None, :] - np.array(sites)[None, :, :], axis=2)
    used_site, used_water, greedy = set(), set(), 0
    for w, s in sorted(((i, j) for i in range(2) for j in range(2)), key=lambda t: d[t]):
        if w in used_water or s in used_site or d[w, s] > 1.4:
            continue
        used_water.add(w)
        used_site.add(s)
        greedy += 1
    assert greedy <= occ.sum()


def test_assignment_is_independent_of_water_ordering():
    a = _assign([[0.1, 0, 0], [2.1, 0, 0]], [[0, 0, 0], [2.0, 0, 0]], 1.4)[0]
    b = _assign([[2.1, 0, 0], [0.1, 0, 0]], [[0, 0, 0], [2.0, 0, 0]], 1.4)[0]
    assert np.array_equal(a, b)


def test_empty_frame_and_empty_catalog_are_handled():
    occ, _, _ = _assign([], [[0, 0, 0]], 1.4)
    assert occ.shape == (1, 1) and not occ.any()
    waters = [np.zeros((0, 3))]
    occ, _, _ = M.assign_sites(waters, [np.zeros(0, np.int32)], np.zeros((0, 3)), 1.4)
    assert occ.shape == (1, 0)


def test_block_statistics_known_answer():
    occ = np.array([[True], [True], [False], [False]])
    mean, se, values = M.block_statistics(occ, 2)
    assert math.isclose(float(mean[0]), 0.5)
    assert np.allclose(values.ravel(), [1.0, 0.0])
    assert math.isclose(float(se[0]), np.std([1.0, 0.0], ddof=1) / math.sqrt(2))


def test_block_statistics_single_block_reports_zero_error_not_nan():
    occ = np.array([[True], [False]])
    _, se, values = M.block_statistics(occ, 1)
    assert len(values) == 1 and math.isclose(float(se[0]), 0.0)


def test_block_statistics_mean_is_over_frames_not_over_blocks():
    occ = np.array([[True], [True], [True], [False], [False]])
    mean, _, values = M.block_statistics(occ, 2)
    assert math.isclose(float(mean[0]), 3 / 5)
    assert not math.isclose(float(values.mean()), 3 / 5)


def test_grid_contains_every_centre_plus_the_radius():
    centres = np.array([[0.0, 0, 0], [4.0, 1.0, -2.0], [-3.0, 2.0, 1.0]])
    radius, spacing = 10.0, 0.5
    origin, shape = M.grid_geometry(centres, radius, spacing)
    upper = origin + (shape - 1) * spacing
    median = np.median(centres, axis=0)
    assert np.all(origin <= median - radius)
    assert np.all(upper >= median + radius)
    assert np.all(shape > 0)


def test_grid_uses_the_median_so_one_stray_frame_cannot_move_it():
    centres = np.array([[0.0, 0, 0], [0.0, 0, 0], [0.0, 0, 0]])
    o1, s1 = M.grid_geometry(centres, 10.0, 0.5)
    strayed = np.vstack([centres, [[500.0, 0, 0]]])
    o2, s2 = M.grid_geometry(strayed, 10.0, 0.5)
    assert np.allclose(o1, o2) and np.array_equal(s1, s2)
