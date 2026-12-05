"""Two-sided tests for the crystal-water recovery, the controls and the exchange diagnostic.

A recovery test that cannot fail says nothing, so both sides are pinned for every quantity the
claims are adjudicated on: a site placed on a deposited water must read as recovered and a site
placed away from it must not; the random control must respect its clearance and must recover a
water at the chance rate and not more; the exchange criterion must pass when the accepted moves
cover the movement of the water count and fail when they do not; the frame check must pass on a
consistent site table and fail on a translated one.

The functions under test are mostly not ours: they are water_placement/placement.py,
gcmc_placement_f1/scripts/compute_f1.py, gcmc_apo.py and gcmc_quarantine.py, called by
scripts/water_tables.py. Testing them here is deliberate. These tests are what says that the
versions on the path today still do what this experiment's claims assume, which a test living in
the package they came from cannot say about this experiment.

    pytest tests -q        (seconds, CPU)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT / "scripts"))

import water_tables as wt  # noqa: E402
from water_tables import compute_f1, gcmc_apo, gcmc_quarantine, placement  # noqa: E402


def pdb_line(serial, resname, x, y, z, element="O", resseq=1, name=" O  "):
    return (f"HETATM{serial:5d} {name} {resname:>3s} A{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}\n")


# --------------------------------------------------------------- reading the deposited waters
def test_only_water_oxygens_are_read(tmp_path):
    """placement.water_oxygens, the package's parser, in place of a second one here."""
    p = tmp_path / "protein.pdb"
    p.write_text(pdb_line(1, "HOH", 1.0, 2.0, 3.0)
                 + pdb_line(2, "HOH", 4.0, 5.0, 6.0, element="H", name=" H1 ")
                 + pdb_line(3, "SO4", 7.0, 8.0, 9.0, element="S", name=" S  ")
                 + "ATOM      4  CA  ALA A   2       1.000   1.000   1.000  1.00  0.00           C\n")
    waters = placement.water_oxygens(p)
    assert waters.shape == (1, 3)
    assert np.allclose(waters[0], [1.0, 2.0, 3.0])


def test_the_real_source_files_hold_waters_and_the_prepared_receptors_do_not():
    """W2's whole premise: the deposited waters were never shown to the simulation.

    Not a fixture. If funnel_pilot's prepared receptor ever gains a water, every recovery claim in
    this experiment stops being a held-out answer, and this is the test that would say so.
    """
    for t in ("p38", "tyk2", "thrombin"):
        src = Path(f"/home/ben/code/shared/data/fepbench/plbenchmark/data/{t}/01_protein/crd/protein.pdb")
        prepared = EXPERIMENT / "data" / "prepared" / t / "receptor.pdb"
        if not src.exists() or not prepared.exists():
            pytest.skip(f"{t}: inputs not staged")
        assert len(placement.water_oxygens(src)) > 0, f"{t}: no deposited water in the source"
        assert len(placement.water_oxygens(prepared)) == 0, f"{t}: the prepared receptor carries water"


# --------------------------------------------------------------- the recovery criterion
def test_a_site_on_the_water_is_recovered():
    """KNOWN ANSWER. A site 0.5 A from the water is inside the 1.5 A cutoff."""
    water = np.zeros((1, 3))
    d = placement.nearest(water, np.array([[0.5, 0.0, 0.0]]))
    assert d[0] == pytest.approx(0.5)
    assert d[0] <= wt.RECOVERY_A


def test_a_site_away_from_the_water_is_not():
    """THE OTHER SIDE. Without this the recovery test could not fail and W11 would mean nothing."""
    d = placement.nearest(np.zeros((1, 3)), np.array([[5.0, 0.0, 0.0]]))
    assert d[0] > wt.RECOVERY_A


def test_the_criterion_is_closed_at_the_cutoff():
    """A site at exactly 1.5 A counts, one at 1.51 A does not. The boundary is a choice and it is
    stated: `<=`."""
    on = placement.nearest(np.zeros((1, 3)), np.array([[wt.RECOVERY_A, 0.0, 0.0]]))[0]
    off = placement.nearest(np.zeros((1, 3)), np.array([[wt.RECOVERY_A + 0.01, 0.0, 0.0]]))[0]
    assert on <= wt.RECOVERY_A < off


def test_no_sites_at_all_recovers_nothing_rather_than_raising():
    """A run that placed nothing must read as recovering nothing."""
    d = placement.nearest(np.zeros((1, 3)), np.zeros((0, 3)))
    assert np.isnan(d[0])
    assert not (d[0] <= wt.RECOVERY_A)
    assert placement.recall(np.zeros((1, 3)), np.zeros((0, 3)), wt.RECOVERY_A) == 0.0


def test_the_per_water_indicator_is_the_same_quantity_as_the_packages_recall():
    """KNOWN ANSWER, the same number two ways. The claim tables need one row per water, and
    placement.recall and compute_f1.any_within_recall return a target's mean, so the indicator is
    formed in water_tables.recovery_rows. Its mean must reproduce both exactly, or the adjudicated
    fraction is not the recall the sibling experiments report."""
    rng = np.random.default_rng(7)
    crystal = rng.normal(size=(9, 3)) * 2.0
    sites = np.vstack([crystal[:4] + 0.3, rng.normal(size=(5, 3)) * 6.0])
    arms = {"all": sites, "occ50": sites, "occ20": sites, "random_all": sites,
            "random50": sites, "standard": sites}
    rows = wt.recovery_rows("fixture", crystal, arms, np.zeros(len(crystal)),
                            np.zeros((1, 3)), [f"W{i}" for i in range(len(crystal))])
    mine = float(np.mean([r["recovered_occ50"] for r in rows]))
    assert mine == pytest.approx(placement.recall(crystal, sites, wt.RECOVERY_A))
    assert mine == pytest.approx(compute_f1.any_within_recall(crystal, sites, wt.RECOVERY_A))
    assert mine == pytest.approx(4 / 9)


def test_a_perfect_placement_scores_one_and_a_displaced_one_scores_zero():
    """KNOWN ANSWER both ways, through compute_f1.counts and its one-to-one Hungarian matching:
    the deposited waters used as their own prediction give F1 = 1, and the same points moved 3 A
    give F1 = 0. This is gcmc_placement_f1's K1 applied to this experiment's cutoff."""
    # A grid 8 A apart, not random points: a 3 A displacement must then put every predicted point
    # beyond 1.5 A of EVERY water, including its neighbours'. With random points at this density a
    # displaced point can land on a different water, which is a fact about the fixture and not
    # about the matching.
    crystal = np.array([[0.0, 0.0, 0.0], [8.0, 0.0, 0.0], [16.0, 0.0, 0.0],
                        [0.0, 8.0, 0.0], [0.0, 16.0, 0.0], [8.0, 8.0, 0.0]])
    perfect = compute_f1.counts(crystal, crystal, wt.RECOVERY_A)
    assert perfect["f1"] == pytest.approx(1.0)
    assert perfect["tp"] == 6 and perfect["fp"] == 0 and perfect["fn"] == 0
    displaced = compute_f1.counts(crystal + np.array([3.0, 0.0, 0.0]), crystal, wt.RECOVERY_A)
    assert displaced["f1"] == pytest.approx(0.0)
    assert displaced["tp"] == 0 and displaced["fn"] == 6


def test_one_site_cannot_recover_two_waters_in_the_one_to_one_count():
    """The difference between the any-within recall the claims use and the F1 the summary
    reports. Two waters 1 A apart and one site between them: any-within recovers both, one-to-one
    recovers one. Both are in the tables and they are not the same number."""
    crystal = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    site = np.array([[0.5, 0.0, 0.0]])
    assert placement.recall(crystal, site, wt.RECOVERY_A) == pytest.approx(1.0)
    assert compute_f1.match_one_to_one(site, crystal, wt.RECOVERY_A) == 1


# --------------------------------------------------------------- the controls
def test_the_accessible_control_respects_its_clearance_and_the_sphere():
    """THE RANDOM CONTROL OF W12 AND W13. A point inside the protein could never have held a
    water, so the control must not place one there; and a point outside the sphere is not a
    control for a sphere."""
    centre = np.array([3.0, -2.0, 1.0])
    protein = centre + np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 0.0]])
    pts = placement.accessible_points(centre, protein, 150, np.random.default_rng(5), radius=8.0)
    assert len(pts) == 150
    assert np.all(np.linalg.norm(pts - centre, axis=1) <= 8.0 + 1e-9)
    assert np.all(placement.nearest(pts, protein) > placement.ACCESSIBLE)


def test_the_control_is_reproducible_from_its_seed_and_differs_between_seeds():
    centre, protein = np.zeros(3), np.zeros((0, 3))
    a = placement.accessible_points(centre, protein, 50, np.random.default_rng(1), radius=8.0)
    b = placement.accessible_points(centre, protein, 50, np.random.default_rng(1), radius=8.0)
    c = placement.accessible_points(centre, protein, 50, np.random.default_rng(2), radius=8.0)
    assert np.allclose(a, b)
    assert not np.allclose(a, c)


def test_the_control_fills_the_volume_rather_than_the_centre():
    """A control clustered at the centre would recover a buried water by construction. Half the
    volume of a ball lies outside r / 2^(1/3)."""
    pts = placement.accessible_points(np.zeros(3), np.zeros((0, 3)), 2000,
                                      np.random.default_rng(3), radius=8.0)
    outer = (np.linalg.norm(pts, axis=1) > 8.0 / 2 ** (1 / 3)).mean()
    assert 0.45 < outer < 0.55


def test_the_control_recovers_a_water_at_the_chance_rate_and_not_more():
    """THE CONTROL MUST BE NEUTRAL, and this is the test of it. One point in an 8 A sphere lands
    within 1.5 A of a given interior position with probability (1.5/8)^3, so n points cover it
    with probability 1 - (1 - (1.5/8)^3)^n. Measured over 400 draws of 9 points, which is the
    shape W12 uses, the control's recovery must sit near that and not at 1.0: a control that
    recovers everything would make W11 agree whatever the placement did, which is precisely
    W3's registered weakness."""
    centre = np.zeros(3)
    water = np.array([[2.0, 1.0, 0.0]])
    rng = np.random.default_rng(13)
    n = 9
    hits = [float(placement.recall(water, placement.accessible_points(centre, np.zeros((0, 3)), n, rng,
                                                                      radius=8.0), wt.RECOVERY_A))
            for _ in range(400)]
    expected = 1 - (1 - (wt.RECOVERY_A / 8.0) ** 3) ** n
    assert expected == pytest.approx(0.0578, abs=0.002)
    assert abs(np.mean(hits) - expected) < 0.05


def test_the_polar_standard_is_deterministic_and_accessible():
    """THE STANDARD OF W14. It takes no seed, so two calls must agree exactly, and its points
    must be placeable: accessible, inside the sphere, and no two closer than 2.6 A."""
    centre = np.zeros(3)
    rng = np.random.default_rng(17)
    protein = rng.normal(size=(60, 3)) * 4.0
    polar = protein[:20]
    a = placement.polar_standard(centre, protein, polar, 6, radius=8.0)
    b = placement.polar_standard(centre, protein, polar, 6, radius=8.0)
    assert np.allclose(a, b)
    assert len(a) <= 6
    if len(a):
        assert np.all(np.linalg.norm(a - centre, axis=1) <= 8.0 + 1e-9)
        assert np.all(placement.nearest(a, protein) > placement.ACCESSIBLE)
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            assert np.linalg.norm(a[i] - a[j]) >= placement.ACCESSIBLE - 1e-9


# --------------------------------------------------------------- the joins and the frame
def test_the_frame_check_passes_on_a_consistent_table_and_fails_on_a_translated_one():
    """K3. placement.frame_ok recomputes every site's distance to the sphere centre from its
    coordinates and compares it with the column gcmc_apo.py wrote. A site table read against
    another run's centre, or a receptor in another frame, fails here and nowhere else: the
    occupancies would still be finite numbers in [0, 1]."""
    pd = pytest.importorskip("pandas")
    centre = np.array([1.0, 2.0, 3.0])
    xyz = centre + np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]])
    good = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2],
                         "dist_to_centre": np.linalg.norm(xyz - centre, axis=1)})
    ok, worst = placement.frame_ok(good, centre, placement.FRAME_TOL)
    assert ok and worst < 1e-9
    bad = good.copy()
    bad[["x", "y", "z"]] = bad[["x", "y", "z"]] + 10.0
    ok2, worst2 = placement.frame_ok(bad, centre, placement.FRAME_TOL)
    assert not ok2 and worst2 > 1.0


def test_the_sphere_centre_comes_from_the_sdf_the_run_was_given(tmp_path):
    """The other half of K3, with the run's own function: gcmc_apo.sdf_heavy_xyz, so the centre
    the analysis checks against is computed exactly as the centre the run used."""
    sdf = tmp_path / "site.sdf"
    sdf.write_text("fixture\n  prog\n\n  3  0  0  0  0  0  0  0  0  0999 V2000\n"
                   "    0.0000    0.0000    0.0000 C   0  0\n"
                   "    2.0000    0.0000    0.0000 C   0  0\n"
                   "    9.0000    9.0000    9.0000 H   0  0\nM  END\n$$$$\n")
    xyz = gcmc_apo.sdf_heavy_xyz(sdf)
    assert xyz.shape == (2, 3), "hydrogens are not part of the centroid"
    assert np.allclose(xyz.mean(axis=0), [1.0, 0.0, 0.0])


# --------------------------------------------------------------- occupancy and the clustering
def test_cluster_sites_gives_occupancy_one_to_a_water_that_is_always_there():
    """KNOWN ANSWER for the quantity every occupancy claim rests on, through the run's own
    clustering function. A water at one position in every one of 10 samples is one site at
    occupancy 1.0; a water present in 3 of 10 is one site at 0.3."""
    coords = [[0.0, 0.0, 0.0]] * 10 + [[6.0, 0.0, 0.0]] * 3
    ids = list(range(10)) + [0, 1, 2]
    centres, occs, nobs = gcmc_apo.cluster_sites(coords, ids, 10)
    assert len(occs) == 2
    assert occs[0] == pytest.approx(1.0)
    assert occs[1] == pytest.approx(0.3)
    assert list(nobs) == [10, 3]
    assert np.allclose(centres[0], [0.0, 0.0, 0.0])


def test_two_waters_in_the_same_sample_are_never_one_site():
    """Which is what makes occupancy a fraction and not a count: grand's rule, held at infinite
    distance in the condensed matrix. Two waters 0.1 A apart in the SAME sample must stay two
    sites, so neither can read above 1.0."""
    centres, occs, _ = gcmc_apo.cluster_sites([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]], [0, 0], 1)
    assert len(occs) == 2
    assert max(occs) <= 1.0


def test_occupancy_equals_n_obs_over_cycles_in_the_site_table():
    """K2 as the table is written: the column and the join back to the receipt must agree."""
    pd = pytest.importorskip("pandas")
    sites = pd.DataFrame({"site_id": ["HS001", "HS002"], "x": [0.0, 1.0], "y": [0.0, 0.0],
                          "z": [0.0, 0.0], "occupancy": [0.872, 0.004], "n_obs": [436, 2],
                          "dist_to_centre": [0.0, 1.0]})
    out = wt.site_rows("fixture", sites, np.zeros((1, 3)), np.zeros((1, 3)), 500,
                       np.random.default_rng(1))
    assert np.allclose(out.occupancy_from_receipt, out.occupancy)
    assert list(out.top_occupancy) == [1, 0]
    assert sorted(out.top_occupancy_permuted) == [0, 1], "the permuted control keeps the count"


def test_a_target_with_no_deposited_water_leaves_the_label_missing_not_zero():
    """DEGENERATE CASE, and it must come back unverifiable rather than as a result. With no
    deposited water inside the sphere there is no label, so `near_crystal` is written empty and
    relate's topn_recovery reports no active and returns unverifiable. A zero would assert that
    no site sits on a water, which is a different and false statement."""
    pd = pytest.importorskip("pandas")
    sites = pd.DataFrame({"site_id": ["HS001"], "x": [0.0], "y": [0.0], "z": [0.0],
                          "occupancy": [0.9], "n_obs": [450], "dist_to_centre": [0.0]})
    out = wt.site_rows("fixture", sites, np.zeros((0, 3)), np.zeros((1, 3)), 500,
                       np.random.default_rng(1))
    assert out.near_crystal.isna().all()
    assert np.isnan(compute_f1.counts(np.zeros((1, 3)), np.zeros((0, 3)), wt.RECOVERY_A)["f1"])


def test_a_constant_column_is_not_a_correlation():
    """DEGENERATE CASE. `constant_control` is in the recovery tables on purpose: a checker that
    returns a number for a constant column cannot tell a broken join from an honest null. The
    estimator these claims are adjudicated with must return no estimate here, which relate
    reports as unverifiable."""
    relate = pytest.importorskip("claimcheck.relate")
    assert relate.spearman([1.0, 1.0, 1.0, 1.0], [1.0, 2.0, 3.0, 4.0]) is None
    assert relate.spearman([1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 3.0, 4.0]) == pytest.approx(1.0)


# --------------------------------------------------------------- the run diagnostics
def test_total_variation_counts_the_movement_of_the_water_count():
    """W10's measurement, on a trace whose answer is arithmetic: 1 -> 3 -> 2 -> 2 moves 3 waters
    in total, and the equilibration rows must not be counted."""
    pd = pytest.importorskip("pandas")
    trace = pd.DataFrame({"phase": ["equil", "equil", "prod", "prod", "prod", "prod"],
                          "cycle": [0, 1, 0, 1, 2, 3],
                          "n_waters_in_sphere": [50, 90, 1, 3, 2, 2],
                          "ps_per_cycle": [2.0, 2.0, 0.8, 0.8, 0.8, 0.8]})
    tv, n, peak = wt.total_variation(trace)
    assert tv == pytest.approx(3.0)
    assert n == 4
    assert peak == pytest.approx(3.0)


def test_the_exchange_criterion_passes_one_way_and_fails_the_other():
    """W10 both ways, through the function the table is written with. 40 accepted moves cover a
    total variation of 3; 2 do not; and a run with no measurable total variation must not pass by
    default, because a sampler that produced no movement to explain has explained nothing."""
    assert wt.exchange_covers_fluctuation(40, 3.0) == 1
    assert wt.exchange_covers_fluctuation(2, 3.0) == 0
    assert wt.exchange_covers_fluctuation(3, 3.0) == 1
    assert wt.exchange_covers_fluctuation(10 ** 6, float("nan")) == 0


def test_the_control_rate_is_the_share_of_draws_that_recover_each_water():
    """W15's column, two-sided and by construction: a water sitting on a point of every draw has
    a rate of 1, a water 5 A from every point has 0, and a water recovered by half the draws has
    0.5. The mean over waters is what W15 adjudicates, so a column that silently returned 0 would
    make the control look perfect and W11 look meaningful."""
    crystal = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    on, off = np.array([[0.0, 0.0, 0.0]]), np.array([[20.0, 0.0, 0.0]])
    draws = [np.vstack([on, np.array([[10.0, 0.0, 0.0]])])] * 5 + [on] * 5
    p = wt.control_recovery_probability(crystal, draws, wt.RECOVERY_A)
    assert list(np.round(p, 6)) == [1.0, 0.0, 0.5]
    assert list(wt.control_recovery_probability(crystal, [off], wt.RECOVERY_A)) == [0.0, 0.0, 0.0]
    assert len(wt.control_recovery_probability(np.zeros((0, 3)), draws, wt.RECOVERY_A)) == 0


def test_a_short_trace_gives_no_total_variation_rather_than_zero():
    """DEGENERATE CASE: one production cycle has no movement to measure, and reporting 0 would
    make W10 agree on a run that sampled nothing."""
    pd = pytest.importorskip("pandas")
    trace = pd.DataFrame({"phase": ["prod"], "cycle": [0], "n_waters_in_sphere": [5],
                          "ps_per_cycle": [0.8]})
    tv, n, peak = wt.total_variation(trace)
    assert np.isnan(tv) and n == 1


def test_the_quarantine_classifier_names_both_reasons_and_neither():
    """The package's own classify(), two-sided. Zero accepted moves is a different method, not a
    low acceptance rate; a drift beyond the tolerance is a pocket still filling."""
    assert gcmc_quarantine.classify(0, 0.0, wt.DRIFT_TOL) == "zero_accepted_moves"
    assert gcmc_quarantine.classify(18, 0.648, wt.DRIFT_TOL) == "equilibration_drift"
    assert gcmc_quarantine.classify(18, 0.648, wt.QUARANTINE_DRIFT_TOL) == ""
    assert gcmc_quarantine.classify(0, 9.0, wt.DRIFT_TOL) == "zero_accepted_moves;equilibration_drift"
    assert gcmc_quarantine.classify(500, 0.1, wt.DRIFT_TOL) == ""


def test_the_acceptance_check_reads_the_content_and_fails_on_an_empty_site_file(tmp_path):
    """A run is quarantined on this experiment's own acceptance check, and that check must
    complain about a well-formed file with nothing in it: a sites.csv with three rows at
    zero occupancy is what a sampler that never accepted an insertion produces."""
    from water_tables import check_gcmc_targets as chk
    d = tmp_path / "run"
    d.mkdir()
    (d / "sites.csv").write_text("site_id,x,y,z,occupancy,n_obs,dist_to_centre\n"
                                 "HS001,0,0,0,0.0,0,0\nHS002,1,0,0,0.0,0,1\nHS003,2,0,0,0.0,0,2\n")
    (d / "timing.json").write_text(json.dumps({"seconds_total": 10.0}))
    assert chk.check_target(str(d), 3, 0.1), "all-zero occupancies must be complained about"
    (d / "sites.csv").write_text("site_id,x,y,z,occupancy,n_obs,dist_to_centre\n"
                                 "HS001,0,0,0,0.9,450,0\nHS002,1,0,0,0.5,250,1\n"
                                 "HS003,2,0,0,0.2,100,2\n")
    assert chk.check_target(str(d), 3, 0.1) == []


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
