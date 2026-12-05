"""Does adding desolvation to an interaction energy improve the ranking?

Five arms against measured pK_D, all on the same rows, all resampled over Butina
clusters because 494 congeneric-ish ligands are not 494 independent
observations.

    n_heavy          the standard baseline
    e_int_gas        what every scorer in this project currently computes
    e_int_solv       gas + desolvation, which is miel's dG_score and SQM2.20's
    ddG_solv         the desolvation term alone
    random           the control

THE HEADLINE IS THE PAIRED CONTRAST, NOT THE ARMS. `e_int_solv` correlating with
affinity is not the question; whether it correlates MORE than `e_int_gas` does,
on the same rows, is. The paired per-cluster difference and its interval are
computed here and reported beside the arms, because an arm table invites reading
two numbers that were never compared.

Sign convention: a more negative interaction energy means tighter binding, and a
larger pK_D also means tighter binding, so a working scorer gives a NEGATIVE
Spearman against pK_D. The sign is printed with every arm so a reader does not
have to remember which way round it goes.
"""

import argparse, csv, sys
from pathlib import Path

import numpy as np

ARMS = [
    ("n_heavy",         "standard baseline"),
    ("e_int_gas_kcal",  "what we compute now"),
    ("e_int_solv_kcal", "gas + desolvation (miel dG_score)"),
    ("ddG_solv_kcal",   "desolvation alone"),
    ("random_control",  "control"),
]
N_BOOT = 10000
SEED = 0


def rank(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    out = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def spearman(xs, ys):
    a = np.asarray(rank(xs), float); b = np.asarray(rank(ys), float)
    a -= a.mean(); b -= b.mean()
    d = float(np.sqrt((a @ a) * (b @ b)))
    return float(a @ b / d) if d > 1e-12 else float("nan")


def cluster_boot(rows, fn, seed=SEED, n=N_BOOT):
    """Percentile interval, resampling CLUSTERS with replacement.

    Resampling rows would treat two ligands from one Butina cluster as two
    independent observations, which is the assumption this whole project exists
    to refuse.
    """
    by = {}
    for r in rows:
        by.setdefault(r["butina_cluster"], []).append(r)
    groups = list(by.values())
    if len(groups) < 3:
        return None
    rng = np.random.default_rng(seed)
    stats = []
    for _ in range(n):
        drawn = []
        for g in rng.integers(0, len(groups), len(groups)):
            drawn.extend(groups[g])
        v = fn(drawn)
        if v == v:
            stats.append(v)
    if len(stats) < n // 2:
        return None
    stats.sort()
    return (float(np.percentile(stats, 2.5)), float(np.percentile(stats, 97.5)),
            len(groups))


def selftest() -> int:
    """Two-sided on the two things that carry a verdict: the estimator and the
    cluster bootstrap.

    The bad case for the bootstrap is the one that matters. If it resampled ROWS
    it would return a narrow interval for data where every cluster is one
    repeated ligand, and the interval would be a statement about a sample size
    that does not exist.
    """
    ok = True
    n = 200
    rng = np.random.default_rng(0)

    x = rng.normal(0, 1, n); y = -x + rng.normal(0, .05, n)
    r = spearman(list(x), list(y))
    print(f"  perfect anti-correlation      rho {r:+.3f}  (must be near -1)")
    if r > -0.9:
        print("    FAIL"); ok = False

    r = spearman(list(rng.normal(0, 1, n)), list(rng.normal(0, 1, n)))
    print(f"  independent noise             rho {r:+.3f}  (must be near 0)")
    if abs(r) > 0.25:
        print("    FAIL"); ok = False

    # Ten clusters, each one ligand's value repeated twenty times, with a
    # correlation planted BETWEEN clusters. The honest interval is the one over
    # ten units; a row bootstrap sees 200 and reports a narrower one.
    #
    # The assertion is the COMPARISON, not a width threshold. An absolute
    # threshold would be a number I chose, and a fixture that asserts a number I
    # chose tests nothing.
    rows = []
    for c in range(10):
        v = rng.normal()
        for _ in range(20):
            rows.append({"butina_cluster": f"c{c}", "a": v,
                         "b": -v + rng.normal(0, 0.3)})
    f = lambda rs: spearman([r["a"] for r in rs], [r["b"] for r in rs])
    by_cluster = cluster_boot(rows, f)
    # the same estimator resampling ROWS, which is the wrong thing to do
    rng2 = np.random.default_rng(SEED)
    stats = []
    for _ in range(N_BOOT):
        drawn = [rows[i] for i in rng2.integers(0, len(rows), len(rows))]
        v = f(drawn)
        if v == v:
            stats.append(v)
    stats.sort()
    row_w = float(np.percentile(stats, 97.5)) - float(np.percentile(stats, 2.5))
    cl_w = by_cluster[1] - by_cluster[0]
    print(f"  clustered data, 10x20         cluster CI width {cl_w:.3f} over "
          f"{by_cluster[2]} units vs row CI width {row_w:.3f} over {len(rows)} rows")
    if cl_w <= row_w:
        print("    FAIL: resampling clusters must give a WIDER interval than "
              "resampling rows, or it is not accounting for the clustering")
        ok = False
    print("selftest PASS" if ok else "selftest FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scored"); ap.add_argument("--arms")
    ap.add_argument("--report"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    lines = []
    def say(s):
        print(s); lines.append(s)

    rows = list(csv.DictReader(open(a.scored, newline="")))
    for r in rows:
        for k in ("experimental_pKD", "n_heavy", "e_int_gas_kcal",
                  "ddG_solv_kcal", "e_int_solv_kcal", "random_control"):
            r[k] = float(r[k])
    n_cl = len({r["butina_cluster"] for r in rows})
    say(f"{len(rows)} complexes over {n_cl} Butina clusters, one receptor "
        f"(A71EV2A). Intervals resample clusters.")
    say("")
    say("A working scorer gives a NEGATIVE rho: more negative energy, larger pK_D.")
    say("")
    say(f"{'arm':18} {'rho':>7} {'95% CI':>20} {'|rho|':>7}  what it is")

    y = [r["experimental_pKD"] for r in rows]
    out = []
    for col, what in ARMS:
        rho = spearman([r[col] for r in rows], y)
        ci = cluster_boot(rows, lambda rs, c=col: spearman(
            [r[c] for r in rs], [r["experimental_pKD"] for r in rs]))
        lo, hi = (ci[0], ci[1]) if ci else (float("nan"), float("nan"))
        say(f"{col:18} {rho:>+7.3f} {f'[{lo:+.3f}, {hi:+.3f}]':>20} "
            f"{abs(rho):>7.3f}  {what}")
        out.append({"arm": col, "rho": rho, "ci_lo": lo, "ci_hi": hi,
                    "abs_rho": abs(rho), "what": what, "n_rows": len(rows),
                    "n_clusters": n_cl})

    # ---- the headline: does adding desolvation change the ranking? ----------
    def gain(rs):
        yy = [r["experimental_pKD"] for r in rs]
        return (abs(spearman([r["e_int_solv_kcal"] for r in rs], yy))
                - abs(spearman([r["e_int_gas_kcal"] for r in rs], yy)))

    g = gain(rows)
    ci = cluster_boot(rows, gain)
    say("")
    say("THE EXPERIMENT: |rho| of gas+desolvation minus |rho| of gas alone, "
        "same rows.")
    say(f"  change in |rho| {g:+.3f}"
        + (f"   95% CI [{ci[0]:+.3f}, {ci[1]:+.3f}] over {ci[2]} clusters"
           if ci else ""))
    if ci and ci[0] > 0:
        say("  The interval excludes zero and is positive: desolvation IMPROVES "
            "the ranking on this cohort.")
    elif ci and ci[1] < 0:
        say("  The interval excludes zero and is negative: desolvation makes the "
            "ranking WORSE on this cohort.")
    elif ci:
        say("  The interval contains zero: on this cohort, adding six "
            "semi-empirical single points per complex does not measurably move "
            "the ranking.")
    out.append({"arm": "GAIN_solv_minus_gas", "rho": g,
                "ci_lo": ci[0] if ci else float("nan"),
                "ci_hi": ci[1] if ci else float("nan"),
                "abs_rho": abs(g), "what": "paired change in |rho|",
                "n_rows": len(rows), "n_clusters": n_cl})

    # desolvation is a buried-surface quantity, so it tracks size. Say so.
    r_size = spearman([r["ddG_solv_kcal"] for r in rows],
                      [r["n_heavy"] for r in rows])
    say("")
    say(f"  ddG_solv against heavy-atom count: rho {r_size:+.3f}. Desolvation "
        f"scales with buried surface, so any correlation it has with affinity "
        f"must be read against the size baseline above, not as a discovery.")

    with open(a.arms, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    say("")
    say(f"wrote {a.arms}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
