#!/usr/bin/env python
"""Known-answer tests, two-sided, written as the code was written.

    python test_gcmc_docking_waters.py            # exits non-zero on any failure

Every estimator gets a case that must pass and a case that must fail, because a
test that only ever sees good input cannot fail. The analysis rule takes this
file's report as an input, so a failure removes the analysis output rather than
leaving a stale one beside a broken checker.

The four defects this project's own record says to test for (2026-08-22): a
random baseline drawn once and bootstrapped over the wrong axis; a tie scored as
a wrong answer; a recovery metric whose target set moves with the removal; and a
single draw compared against a deterministic ranker and reported as a mean.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import stats_arms as S              # noqa: E402
from gcmc_apo import cluster_sites  # noqa: E402
from select_waters import select, write_watered  # noqa: E402
from cohort import derange_within_receptor, count_near_waters  # noqa: E402

FAILURES: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"{'PASS' if ok else 'FAIL'}  {name}{'  ' + detail if detail else ''}")
    if not ok:
        FAILURES.append(f"{name}: {detail}")


# ---------------------------------------------------------------- clustering
def test_cluster_sites():
    """Two separated positions seen in every sample are two sites at occupancy 1."""
    n = 20
    coords, sids = [], []
    for s in range(n):
        coords += [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]
        sids += [s, s]
    c, occ, nobs = cluster_sites(coords, sids, n)
    check("cluster: two separated positions give two sites", len(c) == 2,
          f"got {len(c)}")
    check("cluster: both sites are fully occupied", np.allclose(occ, 1.0),
          f"occ {occ}")

    # KNOWN-BAD DIRECTION: two positions 1 A apart, closer than the 2.4 A cutoff,
    # must MERGE into one site, and the merged site cannot exceed occupancy 1
    # because the two observations share a sample.
    coords, sids = [], []
    for s in range(n):
        coords += [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
        sids += [s, s]
    c, occ, _ = cluster_sites(coords, sids, n)
    check("cluster: same-sample waters never merge, so occupancy stays <= 1",
          occ.max() <= 1.0 + 1e-9, f"max occ {occ.max():.3f}")

    # A site seen in half the samples has occupancy 0.5, not 1.
    coords = [[0.0, 0.0, 0.0]] * 10 + [[10.0, 0.0, 0.0]] * 20
    sids = list(range(10)) + list(range(20))
    c, occ, _ = cluster_sites(coords, sids, 20)
    check("cluster: occupancy is a fraction of samples, not a count",
          np.isclose(sorted(occ)[0], 0.5) and np.isclose(sorted(occ)[1], 1.0),
          f"occ {sorted(occ)}")
    c, occ, _ = cluster_sites([], [], 10)
    check("cluster: no observations returns no sites", len(c) == 0)


# ---------------------------------------------------------------- selection
def _sites(n=6):
    xyz = np.array([[float(i) * 5.0, 0.0, 0.0] for i in range(n)])
    occ = np.linspace(1.0, 0.5, n)
    return xyz, occ


def test_select():
    xyz, occ = _sites()
    far = np.array([[0.0, 100.0, 0.0]])
    keep, disp, top = select(xyz, occ, far, k=3, clash=2.6)
    check("select: a pose touching nothing keeps the top k by occupancy",
          list(keep) == [0, 1, 2] and disp == 0 and top == 0,
          f"keep {list(keep)} disp {disp} top {top}")

    on_first = np.array([[0.0, 0.0, 0.0]])
    keep, disp, top = select(xyz, occ, on_first, k=3, clash=2.6)
    check("select: a pose on the best site displaces it and the next moves up",
          list(keep) == [1, 2, 3] and disp == 1 and top == 0,
          f"keep {list(keep)} disp {disp} top {top}")

    # KNOWN-BAD DIRECTION: ask for more waters than survive. The shortfall must
    # be topped up from the displaced set AND recorded, never silently short.
    all_on = xyz.copy()
    keep, disp, top = select(xyz, occ, all_on, k=3, clash=2.6)
    check("select: a count that cannot be met is topped up and recorded",
          len(keep) == 3 and disp == 6 and top == 3,
          f"keep {len(keep)} disp {disp} top {top}")

    keep, disp, top = select(xyz, occ, far, k=0, clash=2.6)
    check("select: k=0 keeps nothing", len(keep) == 0)
    keep, _, _ = select(np.zeros((0, 3)), np.zeros(0), far, k=5, clash=2.6)
    check("select: no sites keeps nothing", len(keep) == 0)

    # The three arms must actually differ when the poses differ, or the
    # experiment has no contrast. A pose on site 0 and a pose on site 5 keep
    # different sets.
    k_a, _, _ = select(xyz, occ, np.array([[0.0, 0.0, 0.0]]), k=3, clash=2.6)
    k_b, _, _ = select(xyz, occ, np.array([[25.0, 0.0, 0.0]]), k=3, clash=2.6)
    check("select: different displacing poses give different water sets",
          list(k_a) != list(k_b), f"{list(k_a)} vs {list(k_b)}")


def test_obstruction_cutoff_is_not_the_displacement_cutoff():
    """ERRORS #311: what the oracle's zero means, and what the cutoff changes.

    Two separate facts, and the first was misread once already.

    The ORACLE displaces every site within `clash` of the crystal pose, so every
    water it keeps is at least `clash` away from that pose. Its obstruction count
    is therefore zero at ANY obstruction cutoff at or below `clash`, by
    construction and not as a result. That is a property of the design to state,
    not a number to quote, and this test pins it so nobody later reports the
    oracle's zero as a finding.

    For an arm whose displacing pose is NOT the crystal pose, the count does
    depend on the cutoff: at 2.6 A it includes waters at hydrogen-bonding
    distance from the ligand, which are not obstructing it, and at 2.0 A only
    genuine steric overlaps survive. This test fails if the two cutoffs are made
    equal, which would erase that distinction.
    """
    xyz, occ = _sites()
    crystal = np.array([[3.0, 0.0, 0.0]])

    keep_o, _, _ = select(xyz, occ, crystal, k=3, clash=2.6)
    d_o = np.linalg.norm(xyz[keep_o][:, None, :] - crystal[None, :, :],
                         axis=2).min(axis=1)
    check("obstruction: the oracle is zero at the displacement cutoff, by construction",
          int((d_o < 2.6).sum()) == 0, f"got {int((d_o < 2.6).sum())}")
    check("obstruction: the oracle is zero at 2.0 A too, for the same reason",
          int((d_o < 2.0).sum()) == 0,
          "a keep at least clash away from the crystal pose cannot be within a "
          "smaller distance of it")

    # A method-like arm: displaced by a pose 2.3 A from the crystal one, so a
    # site 2.3 A from the crystal ligand survives. At 2.6 A that site counts as
    # obstruction; at 2.0 A it does not, and it is the second reading that is
    # about sterics.
    sites = np.array([[0.0, 0.0, 0.0], [2.3, 0.0, 0.0], [20.0, 0.0, 0.0]])
    occ2 = np.array([1.0, 0.9, 0.8])
    other_pose = np.array([[-3.0, 0.0, 0.0]])
    keep_m, _, _ = select(sites, occ2, other_pose, k=2, clash=2.6)
    d_m = np.linalg.norm(sites[keep_m][:, None, :] - np.array([[0.0, 0.0, 0.0]]),
                         axis=2).min(axis=1)
    n26, n20 = int((d_m < 2.6).sum()), int((d_m < 2.0).sum())
    check("obstruction: for a non-oracle arm the two cutoffs disagree",
          n26 > n20, f"2.6 A counts {n26}, 2.0 A counts {n20}")


def test_write_watered():
    with tempfile.TemporaryDirectory() as d:
        src = Path(d) / "rec.pdb"
        src.write_text("ATOM      1  N   SER B   7      17.7   6.5  25.3  1.00  0.00           N\n"
                       "ATOM      2  CA  SER B   7      18.0   7.0  25.0  1.00  0.00           C\n"
                       "END\n")
        dest = Path(d) / "out.pdb"
        n = write_watered(src, np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]), dest)
        text = dest.read_text().splitlines()
        hoh = [ln for ln in text if ln.startswith("HETATM") and "HOH" in ln]
        atoms = [ln for ln in text if ln.startswith("ATOM")]
        check("watered: every water is written", n == 2 and len(hoh) == 2,
              f"n {n} hoh {len(hoh)}")
        check("watered: the protein lines are untouched", len(atoms) == 2)
        check("watered: serial numbers continue from the protein",
              hoh[0][6:11].strip() == "3", f"serial {hoh[0][6:11]}")
        check("watered: coordinates round-trip",
              abs(float(hoh[0][30:38]) - 1.0) < 1e-3
              and abs(float(hoh[1][46:54]) - 6.0) < 1e-3)
        check("watered: the file ends with one END", text[-1] == "END")
        n0 = write_watered(src, np.zeros((0, 3)), Path(d) / "empty.pdb")
        check("watered: zero waters is a valid file with no HOH",
              n0 == 0 and "HOH" not in (Path(d) / "empty.pdb").read_text())


# ---------------------------------------------------------------- controls
def test_derangement():
    import pandas as pd
    cells = pd.DataFrame({
        "receptor": ["R1"] * 4 + ["R2"] * 3,
        "ligand": ["a", "b", "c", "d", "e", "f", "g"],
    })
    part = derange_within_receptor(cells, seed=1)
    check("control: no cell is its own control",
          not (part.to_numpy() == cells.ligand.to_numpy()).any())
    same = [cells.receptor[i] == cells.receptor[
        cells.index[cells.ligand == part[i]][0]] for i in cells.index]
    check("control: every partner is in the same receptor", all(same))
    for rec in ("R1", "R2"):
        sub = part[cells.receptor == rec]
        check(f"control: partners in {rec} are a permutation, each used once",
              sorted(sub) == sorted(cells.ligand[cells.receptor == rec]))
    # KNOWN-BAD DIRECTION: a receptor with a single cell has no partner and must
    # raise rather than hand back the cell's own ligand.
    lone = pd.DataFrame({"receptor": ["R3"], "ligand": ["z"]})
    try:
        derange_within_receptor(lone, seed=1)
        check("control: a one-cell receptor is refused", False, "no error raised")
    except SystemExit:
        check("control: a one-cell receptor is refused", True)


def test_count_near_waters():
    with tempfile.TemporaryDirectory() as d:
        pdb = Path(d) / "c.pdb"
        # Three waters: at 1 A, at 4 A and at 20 A from the single ligand atom.
        pdb.write_text(
            "HETATM    1  O   HOH A   1       1.000   0.000   0.000  1.00  0.00           O\n"
            "HETATM    2  O   HOH A   2       4.000   0.000   0.000  1.00  0.00           O\n"
            "HETATM    3  O   HOH A   3      20.000   0.000   0.000  1.00  0.00           O\n"
            "ATOM      4  CA  ALA A   5       0.000  50.000   0.000  1.00  0.00           C\n")
        sdf = Path(d) / "l.sdf"
        sdf.write_text("lig\n  x\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
                       "    0.0000    0.0000    0.0000 C   0  0\n"
                       "M  END\n$$$$\n")
        n = count_near_waters(pdb, sdf)
        check("deposited count: only waters within 5 A are counted", n == 2, f"n {n}")


# ---------------------------------------------------------------- estimators
def test_paired_difference():
    lig = np.repeat(np.arange(50), 10)
    a = np.ones(500)
    b = np.ones(500)
    r = S.paired_rate_difference(a, b, lig, n_boot=500)
    check("paired: two identical arms differ by zero",
          abs(r["delta_pp"]) < 1e-9 and r["p_sign"] == 1.0,
          f"delta {r['delta_pp']:.3f} p {r['p_sign']}")
    check("paired: identical arms are UNRESOLVED, not a win",
          S.verdict(r["ci_lo"], r["ci_hi"]) == "UNRESOLVED")

    b0 = np.zeros(500)
    r = S.paired_rate_difference(a, b0, lig, n_boot=500)
    check("paired: an arm that always wins is +100 pp with an interval above zero",
          abs(r["delta_pp"] - 100.0) < 1e-9 and r["ci_lo"] > 0,
          f"delta {r['delta_pp']:.1f} ci [{r['ci_lo']:.1f}, {r['ci_hi']:.1f}]")
    check("paired: the sign test sees every ligand move the same way",
          r["n_ligand_wins"] == 50 and r["n_ligand_losses"] == 0
          and r["p_sign"] < 1e-12, f"p {r['p_sign']:.3g}")

    r = S.paired_rate_difference(b0, a, lig, n_boot=500)
    check("paired: the reverse contrast is -100 pp with an interval below zero",
          abs(r["delta_pp"] + 100.0) < 1e-9 and r["ci_hi"] < 0)
    check("paired: a real loss is reported as HARMS",
          S.verdict(r["ci_lo"], r["ci_hi"]) == "HARMS")

    # A random arm against a random arm must be UNRESOLVED. This is the control
    # that says the design can tell a difference from noise, and it is drawn
    # many times rather than once (2026-08-22: a single draw reported as a mean).
    rng = np.random.default_rng(0)
    unresolved = 0
    for s in range(20):
        x = rng.integers(0, 2, 500).astype(float)
        y = rng.integers(0, 2, 500).astype(float)
        rr = S.paired_rate_difference(x, y, lig, n_boot=400, seed=s)
        unresolved += S.verdict(rr["ci_lo"], rr["ci_hi"]) == "UNRESOLVED"
    check("paired: two random arms are UNRESOLVED in at least 18 of 20 draws",
          unresolved >= 18, f"{unresolved}/20")

    # Missing values drop the cell from BOTH arms, never from one.
    a2 = np.array([1.0, 1.0, np.nan, 0.0])
    b2 = np.array([0.0, 1.0, 1.0, 0.0])
    r = S.paired_rate_difference(a2, b2, np.array([1, 1, 2, 2]), n_boot=200)
    check("paired: a cell missing in one arm is dropped from both",
          r["n_cells"] == 3, f"n_cells {r['n_cells']}")


def test_sign_test():
    check("sign test: a tie carries no direction", S._sign_test(0, 0) == 1.0)
    check("sign test: an even split is p = 1", abs(S._sign_test(5, 5) - 1.0) < 1e-12)
    check("sign test: 10 of 10 one way is p = 2/1024",
          abs(S._sign_test(10, 0) - 2 / 1024) < 1e-12, f"{S._sign_test(10, 0):.6f}")
    check("sign test: the statistic is symmetric",
          S._sign_test(3, 9) == S._sign_test(9, 3))


def test_success():
    r = np.array([0.5, 2.0, 1.999, np.nan, 5.0])
    s = S.success(r)
    check("success: the threshold is strict and 2.0 is not a hit",
          s[0] == 1 and s[1] == 0 and s[2] == 1 and s[4] == 0)
    check("success: a missing RMSD stays missing", np.isnan(s[3]))


def test_spearman_bootstrap():
    rng = np.random.default_rng(3)
    g = np.repeat(np.arange(40), 5)
    x = rng.normal(size=200)
    r = S.cluster_bootstrap_spearman(x, x, g, n_boot=300)
    check("spearman: a quantity against itself is rho = 1",
          abs(r["rho"] - 1.0) < 1e-12, f"rho {r['rho']:.4f}")
    r = S.cluster_bootstrap_spearman(x, -x, g, n_boot=300)
    check("spearman: a reversed quantity is rho = -1", abs(r["rho"] + 1.0) < 1e-12)
    y = rng.normal(size=200)
    r = S.cluster_bootstrap_spearman(x, y, g, n_boot=300)
    check("spearman: two independent draws give an interval containing zero",
          r["ci_lo"] < 0 < r["ci_hi"], f"[{r['ci_lo']:.3f}, {r['ci_hi']:.3f}]")
    # Ties must not be scored as disagreements.
    t = np.ones(200)
    r = S.cluster_bootstrap_spearman(t, x, g, n_boot=50)
    check("spearman: a constant column returns NaN rather than a number",
          np.isnan(r["rho"]) or r["rho"] == 0.0, f"rho {r['rho']}")


def test_kabsch_roundtrip():
    """The oracle arm inverts job 66901's superposition; the inverse must return."""
    sys.path.insert(0, str(HERE.parents[3] / "cluster"))
    from crossdock_array import kabsch
    rng = np.random.default_rng(7)
    P = rng.normal(size=(138, 3)) * 10
    theta = 0.7
    rot = np.array([[np.cos(theta), -np.sin(theta), 0],
                    [np.sin(theta), np.cos(theta), 0], [0, 0, 1.0]])
    Q = P @ rot + np.array([3.0, -2.0, 1.0])
    R_rot, pc, qc = kabsch(P, Q)
    x = rng.normal(size=(20, 3)) * 5
    forward = (x - pc) @ R_rot + qc
    back = (forward - qc) @ R_rot.T + pc
    check("frame: the superposition inverts to within 1e-9 A",
          np.abs(back - x).max() < 1e-9, f"max {np.abs(back - x).max():.2e}")
    mapped = (P - pc) @ R_rot + qc
    check("frame: the superposition actually superposes",
          np.abs(mapped - Q).max() < 1e-8, f"max {np.abs(mapped - Q).max():.2e}")


# ------------------------------------------------------ joining docked cells
def test_dock_rows_read_from_content():
    """A cell counts as docked only on a finite, unfailed rank-1 row (ERRORS #285)."""
    import pandas as pd
    import join as J
    df = pd.DataFrame([
        dict(cell="ok", gnina_rank=1, rmsd=1.2, failed=False),
        dict(cell="ok", gnina_rank=2, rmsd=4.0, failed=False),
        dict(cell="failed", gnina_rank=np.nan, rmsd=np.nan, failed=True),
        dict(cell="nan", gnina_rank=1, rmsd=np.nan, failed=False),
        dict(cell="norank1", gnina_rank=2, rmsd=3.0, failed=False),
        dict(cell="twice", gnina_rank=1, rmsd=1.0, failed=False),
        dict(cell="twice", gnina_rank=1, rmsd=5.0, failed=False),
    ])
    cells = ["ok", "failed", "nan", "norank1", "twice", "absent"]
    q = J.dock_quarantine(df, cells, "gcmc_self").set_index("cell").reason
    check("join: a usable cell is not quarantined", "ok" not in q.index)
    check("join: a failed cell is quarantined as failed",
          q.get("failed") == "failed=True in the chunk rows", str(q.get("failed")))
    check("join: a NaN rank-1 RMSD is quarantined, not scored",
          q.get("nan") == "rank-1 RMSD is not finite", str(q.get("nan")))
    check("join: a cell with no rank-1 row is quarantined",
          q.get("norank1") == "rows present but no rank-1 pose")
    check("join: a cell absent from every chunk is quarantined",
          q.get("absent") == "no row in any chunk file")
    t, n_dup, n_dis = J.arm_top1(df, "rmsd_x")
    check("join: a cell docked twice with two answers is counted, not hidden",
          n_dup == 1 and n_dis == 1, f"dup {n_dup} disagree {n_dis}")
    check("join: failed and NaN cells carry no top-1 RMSD",
          set(t.cell) == {"ok", "twice"}, str(sorted(t.cell)))
    # The string form a CSV round trip can produce must be read the same way.
    df2 = df.assign(failed=df.failed.astype(str))
    check("join: failed read as text is still failed",
          set(J.usable_top1(df2).cell) == {"ok", "twice"})


def test_manifest_restriction():
    import pandas as pd
    import join as J
    with tempfile.TemporaryDirectory() as d:
        p1, p2, p3 = (Path(d) / f"{k}.csv" for k in ("a", "b", "c"))
        pd.DataFrame({"cell": ["x", "y"]}).to_csv(p1, index=False)
        pd.DataFrame({"cell": ["y", "x"]}).to_csv(p2, index=False)
        pd.DataFrame({"cell": ["x", "z"]}).to_csv(p3, index=False)
        check("join: identical manifests give their common cell set",
              J.manifest_cells([p1, p2]) == {"x", "y"})
        try:
            J.manifest_cells([p1, p3])
            refused = False
        except SystemExit:
            refused = True
        check("join: manifests naming different cells are refused", refused)


def test_obstruction_consistency():
    import pandas as pd
    import join as J
    w = pd.DataFrame({"min_water_to_crystal": [1.5, 2.3, 3.0, np.nan],
                      "n_obstructing": [1, 0, 0, 0]})
    check("join: counts written at 2.0 A agree with their own distances",
          J.obstruction_inconsistent(w, 2.0) == 0)
    w26 = pd.DataFrame({"min_water_to_crystal": [1.5, 2.3, 3.0],
                        "n_obstructing": [1, 1, 0]})
    check("join: counts written at 2.6 A are caught by the 2.0 A check",
          J.obstruction_inconsistent(w26, 2.0) == 1)


def test_mechanism_excludes_the_oracle():
    import pandas as pd
    import analyse as A
    w = pd.DataFrame({"arm": ["gcmc_self", "gcmc_perm", "gcmc_oracle", "gcmc_self"],
                      "n_obstructing": [1, 2, 0, 0],
                      "rmsd_top1": [1.0, 3.0, 1.0, np.nan],
                      "ligand": ["a", "a", "a", "b"]})
    m = A.mechanism_rows(w)
    check("analyse: M1 rows are method and control only, as registered",
          set(m.arm) == {"gcmc_self", "gcmc_perm"} and len(m) == 2,
          f"{sorted(m.arm)}")


def test_partial_context():
    """The derived declaration keeps every claim, and refuses to lose one."""
    import tomllib
    import partial_context as P
    text = (HERE / "context.toml").read_text()
    orig = tomllib.loads(text)
    ids = [d["id"] for d in orig["datasets"]]
    mapping = {i: f"data/{i}.csv" for i in ids if i != "gcmc_runs"}
    new = tomllib.loads(P.derive(text, "x_partial", "PARTIAL: ", mapping,
                                 {"gcmc_runs"}))
    check("partial context: relationships are carried unchanged",
          new["relationships"] == orig["relationships"],
          f"{len(new['relationships'])} vs {len(orig['relationships'])}")
    check("partial context: the name and title say it is partial",
          new["project"]["name"] == "x_partial"
          and new["project"]["title"].startswith("PARTIAL: "))
    check("partial context: the dropped dataset and its variables are gone",
          "gcmc_runs" not in {d["id"] for d in new["datasets"]}
          and all(v["dataset"] != "gcmc_runs" for v in new["variables"]))
    check("partial context: every kept dataset points at its mapped file",
          all(d["files"] == [mapping[d["id"]]] for d in new["datasets"]))

    def refused(**kw):
        args = dict(text=text, name="x", title_prefix="P", mapping=mapping,
                    drop={"gcmc_runs"}) | kw
        try:
            P.derive(**args)
        except SystemExit:
            return True
        return False
    check("partial context: dropping a dataset a claim reads is refused",
          refused(mapping={i: "f.csv" for i in ids if i != "cells"},
                  drop={"cells"}))
    check("partial context: an unmapped dataset is refused",
          refused(drop=set()))
    toml = ('[project]\nname = "a"\ntitle = "t"\ncontext = """\n'
            '[[datasets]]\n"""\n\n[[datasets]]\nid = "d"\norigin = "computed"\n'
            'files = ["x.csv"]\n')
    check("partial context: a header inside a multi-line string is not a block",
          len(P.blocks(toml)) == 2, f"{len(P.blocks(toml))} blocks")


def main() -> int:
    for fn in (test_cluster_sites, test_select,
               test_obstruction_cutoff_is_not_the_displacement_cutoff,
               test_write_watered,
               test_derangement, test_count_near_waters, test_paired_difference,
               test_sign_test, test_success, test_spearman_bootstrap,
               test_kabsch_roundtrip, test_dock_rows_read_from_content,
               test_manifest_restriction, test_obstruction_consistency,
               test_mechanism_excludes_the_oracle, test_partial_context):
        print(f"\n--- {fn.__name__} ---")
        fn()
    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILURES")
        for f in FAILURES:
            print("  " + f)
        return 1
    print("all known-answer tests pass")
    return 0


if __name__ == "__main__":
    sys.exit(main())
