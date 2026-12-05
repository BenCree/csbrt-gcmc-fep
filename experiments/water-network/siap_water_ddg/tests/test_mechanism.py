"""Two-sided fixtures for every estimator the mechanism analysis uses.

Each function gets a case whose right answer is known AND a case that the defect
the function exists to avoid would get wrong, because a suite that only checks
correct behaviour on correct input cannot fail. Written before the first energy
was computed: a test written knowing the answer tests the answer.

The analysis rule takes this report as an input and this script exits non-zero
on any failure, so Snakemake removes the report and no number can be emitted
from a broken estimator.

Run: `python tests/test_mechanism.py --report logs/tests_mechanism.txt`
"""
from __future__ import annotations

import argparse
import math
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from mechanism_build import (annotate, greedy_match, iso_pocket, min_dist,
                             stack, swap_hydrogens)
from mechanism_stats import (CONDITIONS, bootstrap_ci, decompose, envelope,
                             pearson, r_squared, rank, sign_test, spearman)

FAILURES: list[str] = []
CHECKS = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global CHECKS
    CHECKS += 1
    if not ok:
        FAILURES.append(f"{name}: {detail}")
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))


def close(a, b, tol=1e-9):
    return a is not None and b is not None and abs(a - b) <= tol


# --------------------------------------------------------------------------
# greedy_match: the water and heavy-atom matcher
# --------------------------------------------------------------------------
def test_greedy_match():
    a = np.array([[0.0, 0, 0], [3, 0, 0], [6, 0, 0]])
    # KNOWN GOOD: identical point sets match one to one, whatever the order.
    pairs, dmax = greedy_match(a, a[::-1].copy(), 0.25)
    check("greedy_match/identical sets match completely", len(pairs) == 3 and dmax == 0.0,
          f"{len(pairs)} pairs, dmax {dmax}")
    # KNOWN BAD: a set displaced past the tolerance must match NOTHING. A
    # matcher that takes the nearest neighbour without a tolerance returns 3.
    pairs, _ = greedy_match(a, a + 1.0, 0.25)
    check("greedy_match/beyond tolerance matches nothing", len(pairs) == 0,
          f"{len(pairs)} pairs")
    # Partial overlap, exact count: two shared points and one displaced.
    b = np.array([[0.0, 0, 0], [3, 0, 0], [9, 0, 0]])
    pairs, _ = greedy_match(a, b, 0.25)
    check("greedy_match/partial overlap counts exactly", len(pairs) == 2, f"{len(pairs)}")
    # One to one: two points of `a` near ONE point of `b` must not both match it.
    c = np.array([[0.0, 0, 0], [0.1, 0, 0]])
    d = np.array([[0.05, 0, 0]])
    pairs, _ = greedy_match(c, d, 0.25)
    check("greedy_match/matching is one to one", len(pairs) == 1, f"{len(pairs)}")
    # Order independence: the greedy pass is over globally sorted distances, so
    # shuffling the inputs cannot change how many match.
    rng = random.Random(1)
    n_same = set()
    for _ in range(8):
        p = list(range(3)); rng.shuffle(p)
        q = list(range(3)); rng.shuffle(q)
        pr, _ = greedy_match(a[p], b[q], 0.25)
        n_same.add(len(pr))
    check("greedy_match/order does not change the count", n_same == {2}, f"{n_same}")
    # Empty input is empty output, not an exception.
    check("greedy_match/empty input", greedy_match(np.zeros((0, 3)), a, 0.25)[0] == [])


# --------------------------------------------------------------------------
# iso_pocket: matched heavy atoms plus the hydrogens bonded to them
# --------------------------------------------------------------------------
def test_iso_pocket():
    # Two carbons 1.5 A apart, each with one hydrogen at 1.09 A on the far side.
    z = np.array([6, 1, 6, 1])
    x = np.array([[0.0, 0, 0], [-1.09, 0, 0], [1.5, 0, 0], [2.59, 0, 0]])
    take, orph = iso_pocket(z, x, [0, 2], 1.3)
    check("iso_pocket/keeping both heavy atoms keeps both hydrogens",
          list(take) == [0, 1, 2, 3] and orph == 0, f"{list(take)}, orphan {orph}")
    # KNOWN BAD: dropping one carbon must drop ITS hydrogen. A selection that
    # keeps every hydrogen within range of any kept heavy atom returns 3 here
    # and leaves a hydrogen bonded to nothing in the system.
    take, orph = iso_pocket(z, x, [0], 1.3)
    check("iso_pocket/dropping a heavy atom drops its hydrogen",
          list(take) == [0, 1], f"{list(take)}")
    # A hydrogen further than the bond radius from every heavy atom is an
    # orphan, counted rather than silently attached to the nearest thing.
    z2 = np.array([6, 1]); x2 = np.array([[0.0, 0, 0], [4.0, 0, 0]])
    take, orph = iso_pocket(z2, x2, [0], 1.3)
    check("iso_pocket/an unattachable hydrogen is counted, not attached",
          list(take) == [0] and orph == 1, f"{list(take)}, orphan {orph}")
    # No heavy atom kept means nothing kept.
    take, orph = iso_pocket(z, x, [], 1.3)
    check("iso_pocket/keeping no heavy atom keeps nothing", len(take) == 0, f"{len(take)}")


# --------------------------------------------------------------------------
# swap_hydrogens: the operation that changes hydrogen geometry and nothing else
# --------------------------------------------------------------------------
def test_swap_hydrogens():
    rec = [np.array([[0.0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]])]
    don = [np.array([[5.0, 5, 5], [5.0, 5.96, 5], [5.0, 4.76, 5.93]])]
    out = swap_hydrogens(rec, don)[0]
    check("swap_hydrogens/oxygen lands exactly on the recipient",
          np.array_equal(out[0], rec[0][0]), f"{out[0]}")
    # The donor's internal geometry must survive to the bit: O-H lengths and the
    # H-O-H angle. A rotation onto a common frame would change the orientation
    # relative to the pocket, which is the quantity under test.
    def geom(w):
        a, b = w[1] - w[0], w[2] - w[0]
        return (np.linalg.norm(a), np.linalg.norm(b),
                float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))))
    check("swap_hydrogens/donor internal geometry is preserved",
          all(abs(u - v) < 1e-12 for u, v in zip(geom(out), geom(don[0]))),
          f"{geom(out)} vs {geom(don[0])}")
    # KNOWN BAD: the result must NOT equal the recipient. A no-op swap would
    # make the water-hydrogen contrast identically zero and look like a null.
    check("swap_hydrogens/the hydrogens actually moved",
          not np.allclose(out[1:], rec[0][1:]), "swap was a no-op")
    # Applying the swap in both directions and back is the identity on the
    # recipient's hydrogens.
    back = swap_hydrogens(don, swap_hydrogens(rec, don))[0]
    check("swap_hydrogens/round trip returns the donor",
          np.allclose(back, don[0]), f"{back} vs {don[0]}")


# --------------------------------------------------------------------------
# min_dist and stack
# --------------------------------------------------------------------------
def test_min_dist():
    a = np.array([[0.0, 0, 0], [10, 0, 0]])
    b = np.array([[3.0, 4, 0]])
    check("min_dist/known answer", close(min_dist(a, b), 5.0, 1e-12), f"{min_dist(a, b)}")
    check("min_dist/empty is nan", math.isnan(min_dist(np.zeros((0, 3)), b)))
    z, x = stack([np.array([8, 1, 1])], [np.zeros((3, 3))])
    check("stack/one water is three atoms", len(z) == 3 and x.shape == (3, 3))
    z, x = stack([], [])
    check("stack/nothing stacks to nothing", len(z) == 0 and x.shape == (0, 3))


# --------------------------------------------------------------------------
# annotate: residue recovery from the deposited file
# --------------------------------------------------------------------------
def test_annotate(tmp: Path):
    pdb = tmp / "tiny.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A  11      10.000  10.000  10.000  1.00  0.00           C\n"
        "ATOM      2  CA BALA A  12      20.000  20.000  20.000  1.00  0.00           C\n"
        "ATOM      3  CA  ASP A  13      30.000  30.000  30.000  1.00  0.00           C\n")
    got = annotate(np.array([[10.0, 10, 10], [30.0, 30, 30], [99.0, 0, 0]]), pdb)
    check("annotate/reads residue name and number", got[0] == "A:ALA:11", f"{got[0]}")
    check("annotate/an added atom is unmatched", got[2] is None, f"{got[2]}")
    # KNOWN BAD: altloc B is excluded by `split_pdb`, so it must not be a
    # candidate here either, or an atom would be attributed to a residue that
    # was never scored.
    got = annotate(np.array([[20.0, 20, 20]]), pdb)
    check("annotate/altloc B is not a candidate", got[0] is None, f"{got[0]}")


# --------------------------------------------------------------------------
# correlation estimators
# --------------------------------------------------------------------------
def test_correlations():
    xs = [1.0, 2, 3, 4, 5]
    check("pearson/perfect", close(pearson(xs, [2.0, 4, 6, 8, 10]), 1.0))
    check("pearson/perfect negative", close(pearson(xs, [-1.0, -2, -3, -4, -5]), -1.0))
    check("pearson/a constant column has no correlation",
          pearson(xs, [1.0] * 5) is None)
    check("pearson/fewer than three points", pearson([1.0, 2], [1.0, 2]) is None)
    # KNOWN BAD for the defect this package was written after: `method` was
    # recorded and never dispatched on, so spearman computed pearson. A monotone
    # but curved relation separates them.
    mx = [float(i) for i in range(1, 11)]
    my = [1.0, 2, 3, 4, 5, 6, 7, 8, 9, 1000]
    check("spearman/monotone but curved is exactly 1", close(spearman(mx, my), 1.0),
          f"{spearman(mx, my)}")
    check("spearman/is not pearson under another name",
          pearson(mx, my) < 0.95, f"pearson {pearson(mx, my):.4f}")
    # Ties are ties, not a wrong answer. Two ranks averaged to 1.5.
    check("rank/ties take the average rank", rank([5.0, 5.0, 9.0]) == [1.5, 1.5, 3.0],
          f"{rank([5.0, 5.0, 9.0])}")
    check("spearman/an all-tie column is undefined rather than zero",
          spearman([1.0, 1, 1, 1], [1.0, 2, 3, 4]) is None)
    check("r_squared/perfect is one", close(r_squared(xs, [2.0, 4, 6, 8, 10]), 1.0))
    check("r_squared/is the square, so sign is gone",
          close(r_squared(xs, [-2.0, -4, -6, -8, -10]), 1.0))
    # A random control must come back near zero, and it is checked as an
    # interval over many draws rather than one, because a single draw compared
    # against a deterministic ranker and reported as a mean is one of the four
    # defects that reached a committed result on 2026-08-22.
    rng = random.Random(7)
    rs = []
    for _ in range(200):
        ys = [rng.gauss(0, 1) for _ in xs]
        v = spearman(xs, ys)
        if v is not None:
            rs.append(v)
    m = sum(rs) / len(rs)
    check("spearman/a random control averages to zero", abs(m) < 0.12, f"mean {m:.3f}")


# --------------------------------------------------------------------------
# bootstrap_ci: the interval, resampled over clusters
# --------------------------------------------------------------------------
def test_bootstrap():
    check("bootstrap/fewer than three clusters returns no interval",
          bootstrap_ci([1.0, 2, 3], [1.0, 2, 3], ["a", "a", "b"]) is None)
    rng = random.Random(3)
    xs, ys, cl = [], [], []
    for c in range(7):
        for _ in range(4):
            v = rng.gauss(0, 1)
            xs.append(v); ys.append(v + rng.gauss(0, 0.05)); cl.append(f"u{c}")
    got = bootstrap_ci(xs, ys, cl, n_boot=400)
    check("bootstrap/a strong relation gives an interval above zero",
          got is not None and got[0] > 0.5, f"{got}")
    check("bootstrap/reports the number of units, not the number of rows",
          got[2] == 7, f"n_units {got[2]} with {len(xs)} rows")
    # KNOWN BAD: resampling rows instead of clusters. Twenty copies of seven
    # structures must NOT produce a narrower interval than the seven do, and it
    # does if the unit is the row.
    xs2, ys2, cl2 = xs * 20, ys * 20, cl * 20
    wide = bootstrap_ci(xs2, ys2, cl2, n_boot=400)
    w0, w1 = got[1] - got[0], wide[1] - wide[0]
    check("bootstrap/duplicating rows does not narrow the interval",
          w1 >= w0 * 0.6, f"{w0:.4f} against {w1:.4f}")
    check("bootstrap/duplicating rows does not change the unit count",
          wide[2] == 7, f"{wide[2]}")
    # An interval that contains zero is UNRESOLVED and must be reported as an
    # interval, never as an absence.
    xs3 = [rng.gauss(0, 1) for _ in range(28)]
    ys3 = [rng.gauss(0, 1) for _ in range(28)]
    cl3 = [f"u{i % 7}" for i in range(28)]
    got3 = bootstrap_ci(xs3, ys3, cl3, n_boot=400)
    check("bootstrap/a null relation gives an interval spanning zero",
          got3 is not None and got3[0] < 0 < got3[1], f"{got3}")


# --------------------------------------------------------------------------
# sign_test
# --------------------------------------------------------------------------
def test_sign_test():
    check("sign_test/seven of seven", close(sign_test(7, 7), 2 / 128, 1e-12),
          f"{sign_test(7, 7)}")
    check("sign_test/zero of seven is the same p", close(sign_test(0, 7), 2 / 128, 1e-12))
    check("sign_test/four of seven is uninformative", close(sign_test(4, 7), 1.0, 1e-12),
          f"{sign_test(4, 7)}")
    check("sign_test/fourteen of fourteen", sign_test(14, 14) < 1e-3, f"{sign_test(14, 14)}")
    check("sign_test/no trials is p = 1", close(sign_test(0, 0), 1.0))
    check("sign_test/p never exceeds one", all(sign_test(k, n) <= 1.0
                                               for n in range(1, 15)
                                               for k in range(n + 1)))


# --------------------------------------------------------------------------
# decompose: the additive split of the swing
# --------------------------------------------------------------------------
def test_decompose():
    # KNOWN ANSWER, geometry only. The two routes select the same waters and the
    # same pocket, so every set term is zero and the whole swing is geometry.
    e = {c: 0.0 for c in CONDITIONS}
    e["A_full|wA_full"] = e["A_full|wA_iso"] = e["A_iso|wA_iso"] = -10.0
    e["B_full|wB_full"] = e["B_full|wB_iso"] = e["B_iso|wB_iso"] = +30.0
    e["A_iso|wA_iso_hB"] = +25.0
    e["B_iso|wB_iso_hA"] = -6.0
    got = decompose(e)
    check("decompose/pure geometry puts the whole swing in geometry",
          close(got["swing_total"], 40.0) and close(got["swing_geometry"], 40.0)
          and close(got["swing_set"], 0.0), f"{got['swing_geometry']}, {got['swing_set']}")
    check("decompose/the water hydrogens carry 35 of that 40",
          close(got["geo_waterH"], 35.0) and close(got["geo_pocket"], 5.0),
          f"{got['geo_waterH']}, {got['geo_pocket']}")
    check("decompose/the other order of the same swap gives the same total",
          close(got["geo_waterH_alt"] + got["geo_pocket_alt"], got["swing_geometry"]),
          f"{got['geo_waterH_alt']} + {got['geo_pocket_alt']}")

    # KNOWN ANSWER, set membership only: the matched-set conditions agree, so
    # geometry is zero and the whole swing is which atoms were kept.
    e = {c: 0.0 for c in CONDITIONS}
    e["A_full|wA_full"] = -10.0
    e["B_full|wB_full"] = +30.0
    got = decompose(e)
    check("decompose/pure set membership puts nothing in geometry",
          close(got["swing_total"], 40.0) and close(got["swing_geometry"], 0.0)
          and close(got["swing_set"], 40.0), f"{got}")

    # Additivity is exact by construction on arbitrary input, so a nonzero
    # residual means the conditions were mislabelled.
    rng = random.Random(11)
    worst = max(abs(decompose({c: rng.gauss(0, 50) for c in CONDITIONS})["residual"])
                for _ in range(200))
    check("decompose/the split is exact on arbitrary input", worst < 1e-9, f"{worst:g}")

    # KNOWN BAD: a missing condition must refuse rather than default to zero,
    # which would report a swing that was never computed.
    try:
        decompose({c: 0.0 for c in CONDITIONS[:-1]})
        check("decompose/a missing condition is refused", False, "no error raised")
    except KeyError:
        check("decompose/a missing condition is refused", True)


# --------------------------------------------------------------------------
# envelope: the random control
# --------------------------------------------------------------------------
def test_envelope():
    draws = [1.0, 2.0, 3.0, 4.0]
    check("envelope/an observation inside the draws is inside",
          envelope(2.5, draws)["inside"] is True)
    check("envelope/an observation outside the draws is outside",
          envelope(99.0, draws)["inside"] is False)
    # KNOWN BAD: a degenerate control, every draw identical, must report an
    # observation equal to it as INSIDE. Reporting it as an outlier is how a
    # zero-width envelope turns a no-op into a finding.
    check("envelope/a degenerate control cannot make a no-op an outlier",
          envelope(5.0, [5.0] * 8)["inside"] is True)
    check("envelope/no draws is no verdict", envelope(1.0, [])["inside"] is None)
    check("envelope/p is never zero", envelope(1e9, draws)["p_two_sided"] > 0,
          f"{envelope(1e9, draws)['p_two_sided']}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report")
    a = ap.parse_args()
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        test_greedy_match()
        test_iso_pocket()
        test_swap_hydrogens()
        test_min_dist()
        test_annotate(Path(td))
        test_correlations()
        test_bootstrap()
        test_sign_test()
        test_decompose()
        test_envelope()
    line = (f"{CHECKS - len(FAILURES)}/{CHECKS} checks passed"
            + ("" if not FAILURES else "\nFAILURES:\n  " + "\n  ".join(FAILURES)))
    print(line)
    if a.report and not FAILURES:
        Path(a.report).write_text(line + "\n")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
