"""Two-sided fixtures for every estimator and every control in the held-out test.

A test written knowing the answer tests the answer, so each of these states what
the right answer is from the construction rather than from a previous run. Every
estimator gets a case it must pass AND a case it must fail: a checker that cannot
fail is the failure mode this project has hit four separate times.

The four defects that reached committed results here in one night are each
represented: a random baseline drawn once and bootstrapped over the wrong axis
(`test_random_control_is_neutral`, `test_bootstrap_matches_claimcheck`), a tie
scored as a wrong answer (`test_ties_tie`), a recovery metric whose target set
moved with the removal (`test_removing_sites_recomputes_ranks`), and a single
draw compared against a deterministic ranker and reported as a mean
(`test_permutation_envelope_is_a_distribution`).

    /home/ben/miniforge3/envs/al_mace/bin/python -m pytest test_heldout.py -q
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/home/ben/code/claimcheck")

from analyse_heldout import (permutation_envelope,  # noqa: E402
                             permutation_p_fast, rankdata)
from stats_heldout import (cluster_bootstrap_ci, pearson,  # noqa: E402
                           per_group_rho, permutation_p, permute_within_group,
                           r_squared, ranks, sign_test, spearman,
                           within_group_rank_residual)

PY = sys.executable

#: Where the synthetic site waters sit along z, and therefore how buried each is.
#: DELIBERATELY NOT MONOTONE IN THE SITE INDEX. An earlier version placed them at
#: 3n, which made the burial ranks exactly anti-monotone with the planted energy
#: ranks; the least-squares fit was then exact, every residual was zero, and
#: `test_removing_sites_recomputes_ranks` could not tell a recomputed column from
#: an inherited one. The fixture was degenerate, not the code, and a fixture that
#: cannot fail is the thing these tests exist to avoid.
SITE_Z = [0.0, 6.0, 3.0, 9.0, 1.5, 7.5, 4.5, 10.5, 2.25, 8.25]


# ----------------------------------------------------------------- estimators

def test_perfect_ranker_recovers_everything():
    """A monotone relation must come back at exactly 1, and its reverse at -1."""
    x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    y = [10.0, 20.0, 31.0, 44.0, 60.0, 99.0]
    assert spearman(x, y) == pytest.approx(1.0)
    assert spearman(x, list(reversed(y))) == pytest.approx(-1.0)
    # and the known-bad side: an exactly non-monotone pairing is NOT 1
    assert abs(spearman(x, [1.0, 6.0, 2.0, 5.0, 3.0, 4.0])) < 0.5


def test_ties_tie():
    """A constant column has no correlation defined on it, and must not be 0.0.

    Returning zero would read as "no relationship", which is a conclusion that
    has not been earned, and it is how a tie became a wrong answer here before.
    """
    assert spearman([1.0, 2.0, 3.0, 4.0], [7.0, 7.0, 7.0, 7.0]) is None
    assert pearson([1.0, 1.0, 1.0], [1.0, 2.0, 3.0]) is None
    # a fully tied block must take the average rank, not an arbitrary order
    assert ranks([5.0, 5.0, 5.0, 9.0]) == [2.0, 2.0, 2.0, 4.0]
    # half tied: the tie contributes no ordering, so rho is strictly below 1
    r = spearman([1.0, 2.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0])
    assert r is not None and 0.8 < r < 1.0


def test_spearman_is_not_pearson():
    """A monotone curve is 1 by Spearman and less than 1 by Pearson.

    `method` was written into claimcheck's output and never dispatched on, so
    `spearman` computed Pearson. This is the case that tells them apart.
    """
    x = [1.0, 2.0, 3.0, 4.0, 5.0]
    y = [1.0, 4.0, 9.0, 16.0, 400.0]
    assert spearman(x, y) == pytest.approx(1.0)
    assert pearson(x, y) < 0.9


def test_rankdata_matches_ranks():
    """The vectorised ranker in the analysis must equal the plain one exactly."""
    rng = np.random.default_rng(3)
    for _ in range(20):
        v = rng.integers(0, 5, size=40).astype(float)   # many ties on purpose
        assert list(rankdata(v)) == pytest.approx(ranks(list(v)))


def test_r_squared_is_rho_squared_and_none_survives():
    assert r_squared(-0.5) == pytest.approx(0.25)
    assert r_squared(None) is None


# -------------------------------------------------------------- the controls

def test_random_control_is_neutral():
    """THE RANDOM BASELINE BEING NEUTRAL IS A CLAIM, so it is tested.

    On data with a strong real signal, permuting the predictor within group must
    destroy it. If this ever fails, no other number in the experiment means
    anything.
    """
    rng = np.random.default_rng(7)
    g, x, y = [], [], []
    for lig in range(20):
        for site in range(25):
            g.append(f"L{lig}")
            v = rng.normal()
            x.append(v)
            y.append(-2.0 * v + rng.normal(0, 0.3))     # a real, strong relation
    assert spearman(x, y) < -0.85                        # the signal is there
    p = permute_within_group(x, g, seed=1)
    assert abs(spearman(p, y)) < 0.15                    # and permuting kills it


def test_permutation_preserves_the_within_group_multiset():
    """Only the pairing is destroyed, never the distribution or the ties."""
    g = ["a", "a", "a", "b", "b", "c"]
    x = [1.0, 1.0, 3.0, 7.0, 8.0, 5.0]
    p = permute_within_group(x, g, seed=42)
    for k in ("a", "b", "c"):
        before = sorted(v for v, c in zip(x, g) if c == k)
        after = sorted(v for v, c in zip(p, g) if c == k)
        assert before == after
    # and a whole-column shuffle would NOT preserve it, which is the point
    assert sorted(x) == sorted(p)


def test_permutation_envelope_is_a_distribution():
    """One draw is not a null. The envelope must contain zero and have width."""
    rng = np.random.default_rng(9)
    g = [f"L{i // 20}" for i in range(200)]
    x = list(rng.normal(size=200))
    y = [-1.5 * v + rng.normal(0, 0.4) for v in x]
    m, lo, hi = permutation_envelope(x, y, g, n=400, seed=5)
    assert lo < 0.0 < hi
    assert abs(m) < 0.08
    assert hi - lo > 0.02          # a zero-width "envelope" is not a control


def test_burial_partial_removes_an_injected_confound():
    """When residence is driven ENTIRELY by burial, the partial must vanish.

    This is the two-sided fixture for P6. The first case builds an energy that
    only looks predictive because it tracks burial; the partial must not see it.
    The second adds an independent component; the partial must.
    """
    rng = np.random.default_rng(11)
    g, b, e_conf, e_real, res = [], [], [], [], []
    for lig in range(25):
        for site in range(20):
            g.append(f"L{lig}")
            burial = rng.normal()
            extra = rng.normal()
            b.append(burial)
            res.append(burial + rng.normal(0, 0.15))
            e_conf.append(-burial + rng.normal(0, 0.15))
            e_real.append(-burial - 0.9 * extra + rng.normal(0, 0.15))
            res[-1] += 0.9 * extra
    # the raw correlation is strong in BOTH cases, which is the precondition:
    # without it the partial vanishing would say nothing
    assert spearman(e_conf, res) < -0.6
    assert spearman(e_real, res) < -0.6
    rr = within_group_rank_residual(res, b, g)
    p_conf = spearman(within_group_rank_residual(e_conf, b, g), rr)
    p_real = spearman(within_group_rank_residual(e_real, b, g), rr)
    assert abs(p_conf) < 0.25          # confound removed: nothing survives
    assert p_real < -0.5               # real signal survives, and keeps its sign


def test_residual_of_a_constant_covariate_is_the_centred_rank():
    """No fit exists, so removing nothing is the right answer, not an error."""
    g = ["a"] * 5
    v = [5.0, 1.0, 3.0, 2.0, 4.0]
    out = within_group_rank_residual(v, [1.0] * 5, g)
    assert sum(out) == pytest.approx(0.0)
    assert out == pytest.approx([2.0, -2.0, 0.0, -1.0, 1.0])


# --------------------------------------------------------------- the refusals

def test_a_thin_ligand_returns_unverifiable_not_a_number():
    """A ligand below the declared minimum must return None, never 0.0.

    `unverifiable` is a third outcome and is never a pass. Folding a thin ligand
    in as a zero would count "could not tell" as "no effect"; dropping it
    silently would let the threshold be chosen after seeing which side of it
    each ligand fell on.
    """
    g = ["big"] * 12 + ["thin"] * 3
    x = list(range(12)) + [1.0, 2.0, 3.0]
    y = [-v for v in range(12)] + [3.0, 2.0, 1.0]
    out = per_group_rho([float(v) for v in x], [float(v) for v in y], g, min_n=8)
    assert out["big"][0] == pytest.approx(-1.0)
    assert out["big"][1] == 12
    assert out["thin"][0] is None          # NOT -1.0, though it would have been
    assert out["thin"][1] == 3


def test_bootstrap_refuses_fewer_than_three_units():
    g = ["a"] * 5 + ["b"] * 5
    x = [float(i) for i in range(10)]
    assert cluster_bootstrap_ci(x, x, g) is None


def test_bootstrap_matches_claimcheck_exactly():
    """The table's interval and the published verdict's interval are one number.

    A disagreement here means the analysis and `check_claims` are describing
    different data, which is a defect and not a rounding difference.
    """
    from claimcheck.relate import bootstrap_ci as cc_ci
    from claimcheck.relate import spearman as cc_spearman
    rng = np.random.default_rng(13)
    g = [f"L{i // 9}" for i in range(90)]
    x = list(rng.normal(size=90))
    y = [-0.8 * v + rng.normal(0, 0.5) for v in x]
    mine = cluster_bootstrap_ci(x, y, g)
    theirs = cc_ci(list(zip(x, y)), g, estimate=cc_spearman)
    assert mine == pytest.approx(theirs)


def test_permutation_p_fast_agrees_with_the_plain_one():
    """The vectorised p and the plain-Python p must be the same p."""
    rng = np.random.default_rng(17)
    g = [f"L{i // 8}" for i in range(48)]
    x = list(rng.normal(size=48))
    y = [-1.2 * v + rng.normal(0, 0.6) for v in x]
    fast, obs = permutation_p_fast(x, y, g, n_perm=2000, seed=99)
    slow = permutation_p(x, y, g, n_perm=2000, seed=99)
    assert obs == pytest.approx(spearman(x, y))
    assert fast == pytest.approx(slow, abs=0.03)
    assert fast > 0.0                        # never exactly zero


def test_permutation_p_is_small_for_signal_and_large_for_noise():
    rng = np.random.default_rng(19)
    g = [f"L{i // 10}" for i in range(120)]
    x = list(rng.normal(size=120))
    strong = [-1.5 * v + rng.normal(0, 0.3) for v in x]
    noise = list(rng.normal(size=120))
    assert permutation_p_fast(x, strong, g, n_perm=1000)[0] < 0.01
    assert permutation_p_fast(x, noise, g, n_perm=1000)[0] > 0.05


def test_sign_test_against_a_hand_computed_binomial():
    """13 negative of 14 is p = 2 * (14 + 1) / 2^14 = 0.001831..."""
    neg, n, p = sign_test([-1.0] * 13 + [1.0])
    assert (neg, n) == (13, 14)
    assert p == pytest.approx(2 * (1 + 14) / 2 ** 14)
    # a tie is not a vote and must not be counted as one
    neg, n, p = sign_test([-1.0] * 13 + [1.0] + [0.0] * 5 + [None])
    assert (neg, n) == (13, 14)
    # and an even split is not evidence
    assert sign_test([-1.0] * 5 + [1.0] * 5)[2] == pytest.approx(1.0)


# ------------------------------------------------------------- the pipeline

def _synthetic_run(tmp, lig, rep, sites, e_by_site, seed):
    """A prepared npz, an energy table and a report, with a KNOWN burial answer.

    The pocket is a cube of atoms on a 1 A grid centred on the origin, so the
    number within a radius of a water placed at the origin can be counted by
    hand and does not depend on the code being tested.
    """
    rng = np.random.default_rng(seed)
    grid = np.array([[i, j, k] for i in range(-4, 5) for j in range(-4, 5)
                     for k in range(-4, 5)], float)
    Pz = np.full(len(grid), 6)          # all carbon: every atom is non-hydrogen
    Lz = np.array([6] * 12)
    lx = rng.normal(0, 1.0, size=(12, 3)) + np.array([12.0, 0, 0])
    wz, wx, ds = [], [], []
    for n, sid in enumerate(sites):
        centre = np.array([0.0, 0.0, SITE_Z[n % len(SITE_Z)]])
        wz.append([8, 1, 1])
        wx.append([centre, centre + [0.96, 0, 0], centre + [-0.24, 0.93, 0]])
        ds.append(1.0 + 0.1 * n)
    d = tmp / "data" / "prepared"
    d.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(d / f"{lig}__{rep}.npz", Pz=Pz, Px=grid, Lz=Lz, lx=lx,
                        site_ids=np.array(sites),
                        wz=np.array(wz, dtype=object),
                        wx=np.array(wx, dtype=object),
                        dsite=np.array(ds), frame=0)
    ecsv = tmp / "data" / f"site_energies_{lig}__{rep}.csv"
    with open(ecsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["label", "method", "site_id", "term",
                                           "e_int_kcal", "d_site_to_water_A",
                                           "failed", "reason"])
        w.writeheader()
        w.writerow({"label": f"{lig}_{rep}", "method": "uma", "site_id": "",
                    "term": "ligand_pocket", "e_int_kcal": -60.0,
                    "d_site_to_water_A": "", "failed": False, "reason": ""})
        for sid in sites:
            v = e_by_site.get(sid)
            w.writerow({"label": f"{lig}_{rep}", "method": "uma", "site_id": sid,
                        "term": "water",
                        "e_int_kcal": "" if v is None else v,
                        "d_site_to_water_A": 1.0,
                        "failed": v is None,
                        "reason": "" if v is not None else "deliberate failure"})
    rep_txt = tmp / "logs" / f"prepare_{lig}__{rep}.txt"
    rep_txt.parent.mkdir(parents=True, exist_ok=True)
    rep_txt.write_text(f"frame 0: ligand LIG {len(Lz)} atoms; pocket "
                       f"{len(Pz)} atoms; {len(sites)} of 33 sites occupied\n")
    return d / f"{lig}__{rep}.npz", ecsv, rep_txt


def test_site_features_burial_has_a_known_answer(tmp_path):
    """A 1 A cubic grid: the count within R is countable without running this.

    And a deliberately failed energy must arrive as `failed`, with its reason, in
    the quarantine table. A well-formed file full of failures exits 0 and
    satisfies any check that counts rows.
    """
    npz, ecsv, rpt = _synthetic_run(tmp_path, "lig1", "rep1",
                                    ["S1", "S2"], {"S1": -9.0, "S2": None}, 1)
    out = tmp_path / "long.csv"
    q = tmp_path / "q.csv"
    r = subprocess.run([PY, str(HERE / "site_features.py"),
                        "--prepared", str(npz), "--energies", str(ecsv),
                        "--reports", str(rpt), "--out", str(out),
                        "--out-quarantine", str(q)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    rows = {x["site_id"]: x for x in csv.DictReader(open(out))}
    grid = np.array([[i, j, k] for i in range(-4, 5) for j in range(-4, 5)
                     for k in range(-4, 5)], float)
    for sid, centre in (("S1", np.array([0.0, 0.0, SITE_Z[0]])),
                        ("S2", np.array([0.0, 0.0, SITE_Z[1]]))):
        d = np.linalg.norm(grid - centre, axis=1)
        expect = int((d <= 5.0).sum())          # the ligand sits 12 A away
        assert int(rows[sid]["burial_5A"]) == expect, sid
        assert int(rows[sid]["burial_3p5A"]) == int((d <= 3.5).sum())
    assert rows["S1"]["energy_failed"] == "False"
    assert rows["S2"]["energy_failed"] == "True"
    qq = list(csv.DictReader(open(q)))
    assert any(x["site_id"] == "S2" and "deliberate" in x["reason"] for x in qq)


def test_build_heldout_end_to_end_recovers_a_planted_answer(tmp_path):
    """A planted perfect ranker must come back at rho = -1, and a thin ligand
    must be quarantined rather than quietly included."""
    sites = [f"HS{i:03d}" for i in range(1, 11)]
    prepared, energies, reports = [], [], []
    # Residence RISES with the site index and energy FALLS with it, so the true
    # answer is rho = -1 exactly on every ligand. The signs are the experiment's
    # own convention: more negative energy, longer residence.
    for k, lig in enumerate(["ligA", "ligB", "ligC", "ligD"]):
        for rep in ("rep1", "rep2"):
            e = {s: -5.0 - 1.5 * i for i, s in enumerate(sites)}
            n, c, rt = _synthetic_run(tmp_path, lig, rep, sites, e, 10 + k)
            prepared.append(str(n))
            energies.append(str(c))
            reports.append(str(rt))
    # a fifth ligand with only two sites: below the declared minimum
    n, c, rt = _synthetic_run(tmp_path, "ligThin", "rep1", sites[:2],
                              {sites[0]: -3.0, sites[1]: -1.0}, 99)
    prepared.append(str(n))
    energies.append(str(c))
    reports.append(str(rt))

    runs = tmp_path / "runs.csv"
    with open(runs, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "site_id", "ligand", "replicate", "occupancy",
            "exchanges_per_1000_frames", "n_distinct_waters",
            "median_residence_frames", "p90_residence_frames", "bridge_fraction"])
        w.writeheader()
        for lig in ("ligA", "ligB", "ligC", "ligD", "ligThin"):
            for rep in ("rep1", "rep2"):
                for i, s in enumerate(sites):
                    w.writerow({"site_id": s, "ligand": lig, "replicate": rep,
                                "occupancy": 0.5, "exchanges_per_1000_frames": 1.0,
                                "n_distinct_waters": 100 - i,
                                "median_residence_frames": 1.0 + i,
                                "p90_residence_frames": 2.0 + i,
                                "bridge_fraction": 0.001})

    long = tmp_path / "long.csv"
    q1 = tmp_path / "q1.csv"
    r = subprocess.run([PY, str(HERE / "site_features.py"),
                        "--prepared", *prepared, "--energies", *energies,
                        "--reports", *reports, "--out", str(long),
                        "--out-quarantine", str(q1)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr

    outs = {k: tmp_path / f"{k}.csv" for k in
            ("all", "held", "nop", "q2")}
    r = subprocess.run([PY, str(HERE / "build_heldout.py"),
                        "--features", str(long), "--runs", str(runs),
                        "--exclude", "ligA", "--persistent", "HS010",
                        "--min-sites-pooled", "6",
                        "--out-all", str(outs["all"]),
                        "--out-heldout", str(outs["held"]),
                        "--out-nopersist", str(outs["nop"]),
                        "--out-quarantine", str(outs["q2"])],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr

    held = list(csv.DictReader(open(outs["held"])))
    assert {x["ligand"] for x in held} == {"ligB", "ligC", "ligD"}
    assert "ligA" not in {x["ligand"] for x in held}
    rho = spearman([float(x["mean_e_int_kcal"]) for x in held],
                   [float(x["median_residence_frames"]) for x in held])
    assert rho == pytest.approx(-1.0)            # the planted perfect ranker
    # the thin ligand is REFUSED, with its count and its reason on the record
    qq = list(csv.DictReader(open(outs["q2"])))
    thin = [x for x in qq if x["ligand"] == "ligThin"]
    assert thin and thin[0]["stage"] == "coverage" and thin[0]["n_rows"] == "2"
    # and the random control on the same table is neutral
    assert abs(spearman([float(x["e_int_permuted_within_ligand"]) for x in held],
                        [float(x["median_residence_frames"]) for x in held])) < 0.6


def test_removing_sites_recomputes_ranks(tmp_path):
    """The no-persistent table must RECOMPUTE its ranks, not inherit them.

    A recovery metric whose target set moved with the removal is one of the four
    defects that reached committed results here. A rank residual computed with
    the two extreme sites present and then filtered still carries them.
    """
    sites = [f"HS{i:03d}" for i in range(1, 11)]
    prepared, energies, reports = [], [], []
    for k, lig in enumerate(["ligA", "ligB", "ligC", "ligD"]):
        e = {s: -5.0 - 1.5 * i for i, s in enumerate(sites)}
        n, c, rt = _synthetic_run(tmp_path, lig, "rep1", sites, e, 20 + k)
        prepared.append(str(n))
        energies.append(str(c))
        reports.append(str(rt))
    runs = tmp_path / "runs.csv"
    with open(runs, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "site_id", "ligand", "replicate", "occupancy",
            "exchanges_per_1000_frames", "n_distinct_waters",
            "median_residence_frames", "p90_residence_frames", "bridge_fraction"])
        w.writeheader()
        for lig in ("ligA", "ligB", "ligC", "ligD"):
            for i, s in enumerate(sites):
                w.writerow({"site_id": s, "ligand": lig, "replicate": "rep1",
                            "occupancy": 0.5, "exchanges_per_1000_frames": 1.0,
                            "n_distinct_waters": 100 - i,
                            "median_residence_frames": 1.0 + i,
                            "p90_residence_frames": 2.0 + i,
                            "bridge_fraction": 0.001})
    long = tmp_path / "long.csv"
    subprocess.run([PY, str(HERE / "site_features.py"),
                    "--prepared", *prepared, "--energies", *energies,
                    "--reports", *reports, "--out", str(long),
                    "--out-quarantine", str(tmp_path / "q1.csv")], check=True)
    o = {k: tmp_path / f"{k}.csv" for k in ("all", "held", "nop", "q2")}
    subprocess.run([PY, str(HERE / "build_heldout.py"),
                    "--features", str(long), "--runs", str(runs),
                    "--exclude", "none", "--persistent", "HS001", "HS002",
                    "--out-all", str(o["all"]), "--out-heldout", str(o["held"]),
                    "--out-nopersist", str(o["nop"]),
                    "--out-quarantine", str(o["q2"])], check=True)
    held = list(csv.DictReader(open(o["held"])))
    nop = list(csv.DictReader(open(o["nop"])))
    assert len(nop) == len(held) - 4 * 2          # two sites, four ligands
    assert not any(x["site_id"] in ("HS001", "HS002") for x in nop)
    # THE CHECK THAT MATTERS: the reduced table's residuals sum to zero within
    # each ligand ON THE REDUCED SET, which an inherited column would not.
    by = {}
    for x in nop:
        by.setdefault(x["ligand"], []).append(
            float(x["rank_resid_residence_given_burial"]))
    for lig, v in by.items():
        assert sum(v) == pytest.approx(0.0, abs=1e-6), lig
    kept = {(x["ligand"], x["site_id"]): x for x in held}
    moved = sum(1 for x in nop
                if abs(float(x["rank_resid_energy_given_burial"])
                       - float(kept[(x["ligand"], x["site_id"])]
                               ["rank_resid_energy_given_burial"])) > 1e-9)
    assert moved > 0, "the ranks did not move, so they were inherited"


def test_claimcheck_reads_the_published_table(tmp_path):
    """VALIDATING IS NOT READING. The verdict must come back from the real file.

    A project whose context.toml is well formed and whose relate returns
    `unverifiable` for every claim has published nothing, and every check that
    exists would pass.
    """
    real = HERE / "data" / "heldout_31.csv"
    if not real.exists():
        pytest.skip("the held-out table has not been built yet")
    out = tmp_path / "claims.json"
    import os
    # The whole environment, with PYTHONPATH added. Replacing it outright drops
    # HOME and the library path, which fails for reasons that have nothing to do
    # with what this test is checking.
    env = dict(os.environ, PYTHONPATH="/home/ben/code/claimcheck")
    r = subprocess.run([PY, "-m", "claimcheck.relate", str(HERE), str(out)],
                       capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stdout + r.stderr
    d = json.loads(out.read_text())
    ids = {x["id"] for x in d["relationships"]}
    assert {"P1_energy_tracks_residence_heldout",
            "P4_random_control_heldout",
            "P6_energy_beyond_burial_heldout"} <= ids
    p1 = next(x for x in d["relationships"]
              if x["id"] == "P1_energy_tracks_residence_heldout")
    assert p1["resampling_unit"] == "ligand"
    assert p1.get("n_units", 0) >= 3, "the interval did not resample ligands"
    assert p1["verdict"] in ("agrees", "refuted", "unverifiable")
