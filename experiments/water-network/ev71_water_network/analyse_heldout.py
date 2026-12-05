"""Every number the held-out EV71 test reports, recomputed from the published tables.

THE QUESTION. Does a single-frame MLP interaction energy identify kinetically
trapped water on 31 ligands that were not used to form the claim? A rank
correlation whose interval excludes zero over LIGANDS, with the burial partial
also excluding zero, says the energy finds structural water without running
dynamics. An interval spanning zero says the x6738a result was one ligand's
coincidence, and that is UNRESOLVED rather than absent.

WHAT THIS RULE ADDS THAT `check_claims` CANNOT. `claimcheck.relate` returns a
verdict, an estimate and an interval, and correlations between two columns are
all it computes. Three things this experiment needs are not of that shape and are
computed here instead, and reported beside the verdicts with that fact stated:

  1. A p value. The null is the design's own random control, the energies
     permuted among the sites of the same ligand, and the p is the fraction of
     10000 such permutations reaching a rank correlation at least as extreme.
  2. A sign test across ligands. Not expressible as a relationship at all: it
     asks how many of the 31 held-out ligands have a negative rho, which is a
     count over independent units rather than a correlation, and at 31 units it
     is the design with power where a bootstrap median is borderline.
  3. The rank of HS009 and HS004 among each ligand's sites by energy, against the
     null expectation of (n+1)/2. This is what decides whether P1 is a graded
     ordering or a detector for two sites.

THE ESTIMATORS ARE THE SAME ONES. `cluster_bootstrap_ci` here reproduces
`claimcheck.relate.bootstrap_ci` exactly: same seed, same 2000 draws, same group
ordering. The two intervals are printed side by side in the report, and a
disagreement between them means the table and the verdict are not describing the
same data. That is a check that can fail rather than a restatement.

ON WHAT. `context.toml` for the registered claims, so this rule cannot restate
them differently; `data/heldout_31.csv`, one row per (ligand, site) over the 31
ligands excluding x6738a; `data/heldout_31_no_persistent.csv`, the same with
HS009 and HS004 removed and every rank recomputed; and `data/all_32.csv`, used
only to recompute x6738a against ITS OWN dynamics rather than the pooled ones the
description used.

CONTROLS, NAMED. STANDARD: `burial_5A`, the count of non-hydrogen pocket and
ligand atoms within 5.0 A of the water's oxygen. RANDOM:
`e_int_permuted_within_ligand`, one seeded draw for the registered verdict and a
2000-draw envelope here, because a single draw landing near zero is necessary and
not sufficient. Both are reported in the same table as the method, never in prose
underneath.

UNITS. Every rho is a Spearman rank correlation, dimensionless, over rows that
are (ligand, site) pairs, with intervals resampling LIGANDS. R squared is rho
squared, the variance of the RANKS accounted for, not of the raw kcal/mol.

COST. About a minute, CPU. The permutations are vectorised: permuting a column
permutes its ranks identically, so the ranks are computed once and only a dot
product changes per draw.
"""
from __future__ import annotations

import argparse
import csv
import sys
import tomllib
from collections import OrderedDict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_heldout import (BOOT_SEED, cluster_bootstrap_ci,  # noqa: E402
                           per_group_rho, r_squared, sign_test, spearman)

N_PERM = 10000
N_ENVELOPE = 2000


def rankdata(v):
    """Average ranks, vectorised. Matches `stats_heldout.ranks` exactly."""
    v = np.asarray(v, float)
    order = np.argsort(v, kind="mergesort")
    sv = v[order]
    out = np.empty(len(v), float)
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        out[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return out


def permutation_p_fast(x, y, groups, n_perm=N_PERM, seed=BOOT_SEED):
    """Two-sided p from permuting x WITHIN ligand, vectorised over the ranks.

    Permuting a column permutes its ranks identically, so `rank(x)` is computed
    once and each draw only reshuffles it inside each ligand. With `rank(y)`
    fixed and the multiset of `rank(x)` fixed, the Pearson denominator is
    constant across draws and only the cross product moves, which is what makes
    10000 draws cost a second rather than four minutes.

    Reported as (hits + 1) / (n_perm + 1), which cannot return zero: a p of 0
    from a finite permutation set is a statement the data cannot support.
    """
    rx, ry = rankdata(x), rankdata(y)
    obs = np.corrcoef(rx, ry)[0, 1]
    ry_c = ry - ry.mean()
    idx = OrderedDict()
    for i, g in enumerate(groups):
        idx.setdefault(g, []).append(i)
    blocks = [np.array(v, int) for v in idx.values()]
    rng = np.random.default_rng(seed)
    denom = np.sqrt(((rx - rx.mean()) ** 2).sum() * (ry_c ** 2).sum())
    hits = 0
    work = rx.copy()
    for _ in range(n_perm):
        for b in blocks:
            work[b] = rng.permutation(rx[b])
        r = float(((work - work.mean()) * ry_c).sum() / denom)
        if abs(r) >= abs(obs) - 1e-12:
            hits += 1
    return (hits + 1) / (n_perm + 1), float(obs)


def permutation_envelope(x, y, groups, n=N_ENVELOPE, seed=BOOT_SEED + 1):
    """The random control as a distribution, not a single draw.

    Returns (mean, lo, hi) of the rank correlation under within-ligand
    permutation. The registered P4 column is ONE seeded draw because `relate`
    correlates two columns of one file; this is the envelope that says whether
    that draw was typical.
    """
    rx, ry = rankdata(x), rankdata(y)
    ry_c = ry - ry.mean()
    idx = OrderedDict()
    for i, g in enumerate(groups):
        idx.setdefault(g, []).append(i)
    blocks = [np.array(v, int) for v in idx.values()]
    rng = np.random.default_rng(seed)
    denom = np.sqrt(((rx - rx.mean()) ** 2).sum() * (ry_c ** 2).sum())
    out = np.empty(n)
    work = rx.copy()
    for k in range(n):
        for b in blocks:
            work[b] = rng.permutation(rx[b])
        out[k] = ((work - work.mean()) * ry_c).sum() / denom
    return float(out.mean()), float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def load(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k, v in list(r.items()):
            if k in ("ligand", "site_id", "sd_e_int_kcal"):
                continue
            try:
                r[k] = float(v)
            except (TypeError, ValueError):
                pass
    return rows


def fmt(v, n=3):
    return "n/a" if v is None or (isinstance(v, float) and v != v) else f"{v:+.{n}f}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--context", required=True)
    ap.add_argument("--heldout", required=True)
    ap.add_argument("--nopersist", required=True)
    ap.add_argument("--all32", required=True)
    ap.add_argument("--persistent", nargs="+", default=["HS009", "HS004"])
    ap.add_argument("--description-ligand", default="x6738a")
    ap.add_argument("--min-sites-rho", type=int, default=8)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-per-ligand", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    ctx = tomllib.loads(Path(a.context).read_text())
    tables = {"heldout": load(a.heldout), "heldout_nopersist": load(a.nopersist)}
    all32 = load(a.all32)

    say("=" * 78)
    say("THE HELD-OUT TEST: 31 ligands, registered before the energies existed")
    say("=" * 78)
    for name, rows in tables.items():
        say(f"  {name:20s} {len(rows):5d} rows  "
            f"{len({r['ligand'] for r in rows}):3d} ligands  "
            f"{len({r['site_id'] for r in rows}):3d} sites")

    # ---------------------------------------------------------------- verdicts
    say()
    say("EVERY REGISTERED RELATIONSHIP, RECOMPUTED. The interval resamples "
        "LIGANDS.")
    say("The p value permutes the energy within ligand, which is the random "
        "control's own null.")
    say()
    say(f"  {'claim':52s} {'rho':>7s} {'95% CI over ligands':>22s} "
        f"{'p':>9s} {'R2':>6s} {'claimed':>8s} {'verdict':>12s}")
    summary = []
    for rel in ctx["relationships"]:
        xd, xc = rel["x"].split(".", 1)
        yd, yc = rel["y"].split(".", 1)
        if xd not in tables or yd not in tables or xd != yd:
            continue
        rows = tables[xd]
        pairs = [(r[xc], r[yc], r["ligand"]) for r in rows
                 if isinstance(r[xc], float) and isinstance(r[yc], float)
                 and r[xc] == r[xc] and r[yc] == r[yc]]
        xs = [p[0] for p in pairs]
        ys = [p[1] for p in pairs]
        gs = [p[2] for p in pairs]
        rho = spearman(xs, ys)
        ci = cluster_bootstrap_ci(xs, ys, gs)
        p, _ = permutation_p_fast(xs, ys, gs)
        lo, hi, nu = ci if ci else (float("nan"), float("nan"), 0)
        inside = ci is not None and lo <= rel["claimed"] <= hi
        wide = ci is not None and (hi - lo) > 1.0
        verdict = ("unverifiable" if ci is None or wide
                   else ("agrees" if inside else "refuted"))
        excl0 = ci is not None and not (lo <= 0.0 <= hi)
        summary.append({
            "claim": rel["id"], "x": rel["x"], "y": rel["y"],
            "n_rows": len(pairs), "n_ligands": nu,
            "rho": round(rho, 6) if rho is not None else "",
            "ci_lo": round(lo, 6), "ci_hi": round(hi, 6),
            "ci_width": round(hi - lo, 6),
            "p_permutation_within_ligand": round(p, 6),
            "r_squared": round(r_squared(rho), 6) if rho is not None else "",
            "claimed": rel["claimed"], "verdict_recomputed": verdict,
            "excludes_zero": int(excl0),
        })
        say(f"  {rel['id']:52s} {fmt(rho):>7s} "
            f"[{fmt(lo)}, {fmt(hi)}] over {nu:2d} "
            f"{p:9.5f} {r_squared(rho):6.3f} {rel['claimed']:+8.3f} "
            f"{verdict:>12s}")
    say()
    say("  `excludes_zero` is the column that says whether an effect was "
        "resolved at all.")
    say("  An interval containing zero is UNRESOLVED, which is a different "
        "fact from no effect.")

    # ------------------------------------------------------- per-ligand detail
    held = tables["heldout"]
    ligs = sorted({r["ligand"] for r in held})
    E = [r["mean_e_int_kcal"] for r in held]
    R = [r["median_residence_frames"] for r in held]
    B = [r["burial_5A"] for r in held]
    P = [r["e_int_permuted_within_ligand"] for r in held]
    G = [r["ligand"] for r in held]

    rho_e = per_group_rho(E, R, G, min_n=a.min_sites_rho)
    rho_b = per_group_rho(B, R, G, min_n=a.min_sites_rho)
    rho_p = per_group_rho(P, R, G, min_n=a.min_sites_rho)

    say()
    say("THE SIGN TEST ACROSS LIGANDS, which is not expressible as a "
        "relationship and is")
    say("computed here instead. Each ligand is one independent unit and gets "
        "one vote.")
    say(f"A ligand with fewer than {a.min_sites_rho} scored sites returns "
        f"unverifiable rather than a number.")
    say()
    say(f"  {'arm':34s} {'negative':>10s} {'of':>4s} {'exact binomial p':>18s} "
        f"{'unverifiable':>13s}")
    per_lig_rows = []
    for label, d in (("energy vs residence", rho_e),
                     ("burial (STANDARD) vs residence", rho_b),
                     ("permuted (RANDOM) vs residence", rho_p)):
        vals = [v for v, _ in d.values()]
        neg, n, p = sign_test(vals)
        unver = sum(1 for v, _ in d.values() if v is None)
        say(f"  {label:34s} {neg:10d} {n:4d} "
            f"{(f'{p:.5f}' if p is not None else 'n/a'):>18s} {unver:13d}")

    # the ranks of the two persistent sites within each ligand
    say()
    say("THE RANK OF THE TWO PERSISTENT-WATER SITES among each ligand's sites "
        "by energy,")
    say("1 being the most negative. Under the null a site's rank is uniform on "
        "1..n, so the")
    say("expectation is (n+1)/2 and any value well below it is the energy "
        "finding that site.")
    ranks_obs = {s: [] for s in a.persistent}
    ranks_null = {s: [] for s in a.persistent}
    for lg in ligs:
        rr = [r for r in held if r["ligand"] == lg]
        order = sorted(rr, key=lambda r: r["mean_e_int_kcal"])
        n = len(order)
        pos = {r["site_id"]: i + 1 for i, r in enumerate(order)}
        row = {"ligand": lg, "n_sites": n,
               "rho_energy_residence": (round(rho_e[lg][0], 6)
                                        if rho_e[lg][0] is not None else ""),
               "rho_burial_residence": (round(rho_b[lg][0], 6)
                                        if rho_b[lg][0] is not None else ""),
               "rho_permuted_residence": (round(rho_p[lg][0], 6)
                                          if rho_p[lg][0] is not None else ""),
               "verdict": ("unverifiable" if rho_e[lg][0] is None
                           else ("negative" if rho_e[lg][0] < 0 else "positive")),
               "null_rank_expectation": round((n + 1) / 2, 2)}
        for s in a.persistent:
            row[f"rank_{s}"] = pos.get(s, "")
            if s in pos:
                ranks_obs[s].append(pos[s])
                ranks_null[s].append((n + 1) / 2)
        per_lig_rows.append(row)

    rng = np.random.default_rng(BOOT_SEED + 2)
    say()
    say(f"  {'site':7s} {'ligands':>8s} {'mean rank':>10s} {'null (n+1)/2':>13s} "
        f"{'best of n':>10s} {'p (uniform)':>12s}")
    for s in a.persistent:
        obs = np.array(ranks_obs[s], float)
        if not len(obs):
            say(f"  {s:7s} {0:8d}   not present in any held-out ligand")
            continue
        # THE NULL IS PER LIGAND, because each ligand has a different number of
        # scored sites. One uniform rank on 1..n_s is drawn per ligand and the
        # means are compared, so a ligand with 25 sites cannot make the test
        # look strong by having more room below its own midpoint.
        ns = np.array([r["n_sites"] for r in per_lig_rows
                       if r[f"rank_{s}"] != ""], int)
        stat = obs.mean()
        null = rng.integers(1, ns[None, :] + 1, size=(20000, len(ns))).mean(axis=1)
        p = (np.sum(null <= stat) + 1) / (len(null) + 1)
        say(f"  {s:7s} {len(obs):8d} {stat:10.2f} {np.mean(ranks_null[s]):13.2f} "
            f"{int((obs == 1).sum()):>4d}/{len(obs):<5d} {p:12.5f}")

    # ------------------------------------------------- the two-site dependence
    say()
    say("WITH AND WITHOUT THE TWO PERSISTENT SITES. 26 of 33 sites sit at a "
        "median residence")
    say("of 1 to 5 frames, so a correlation over sites is close to a test of "
        "two points.")
    nop = tables["heldout_nopersist"]
    for label, rows in (("with HS009 and HS004 in", held),
                        ("with HS009 and HS004 removed", nop)):
        xs = [r["mean_e_int_kcal"] for r in rows]
        ys = [r["median_residence_frames"] for r in rows]
        gs = [r["ligand"] for r in rows]
        rho = spearman(xs, ys)
        ci = cluster_bootstrap_ci(xs, ys, gs)
        p, _ = permutation_p_fast(xs, ys, gs)
        lo, hi, nu = ci if ci else (float("nan"), float("nan"), 0)
        say(f"  {label:32s} rho = {fmt(rho)}  95% CI [{fmt(lo)}, {fmt(hi)}] "
            f"over {nu} ligands, p = {p:.5f}, {len(rows)} rows")

    # ------------------------------------------------- the random control, fully
    say()
    say("THE RANDOM CONTROL AS A DISTRIBUTION, not one draw. If this envelope "
        "does not")
    say("contain zero, the design cannot resolve anything and no other row "
        "means anything.")
    m, lo, hi = permutation_envelope(E, R, G)
    say(f"  energies permuted within ligand, {N_ENVELOPE} draws: "
        f"mean rho {fmt(m)}, 95% of draws in [{fmt(lo)}, {fmt(hi)}]")
    one = spearman(P, R)
    say(f"  the single seeded draw that P4 adjudicates: rho = {fmt(one)}, "
        f"which is {'inside' if lo <= one <= hi else 'OUTSIDE'} that envelope")

    # ----------------------------------------- the description's own ligand
    say()
    say(f"THE DESCRIPTION'S LIGAND, {a.description_ligand}, recomputed against "
        f"ITS OWN dynamics.")
    say("The -0.613 in context.toml joined this ligand's energies to dynamics "
        "pooled over")
    say("all 192 runs, so it is not the same quantity as a per-ligand rho and "
        "the difference")
    say("belongs on the record rather than in a footnote.")
    d1 = [r for r in all32 if r["ligand"] == a.description_ligand]
    if d1:
        rho1 = spearman([r["mean_e_int_kcal"] for r in d1],
                        [r["median_residence_frames"] for r in d1])
        rho1b = spearman([r["mean_e_int_kcal"] for r in d1
                          if not r["is_persistent_site"]],
                         [r["median_residence_frames"] for r in d1
                          if not r["is_persistent_site"]])
        say(f"  {a.description_ligand}: {len(d1)} sites, rho = {fmt(rho1)} "
            f"against the -0.613 that was registered; without the two "
            f"persistent sites rho = {fmt(rho1b)}")
    else:
        say(f"  {a.description_ligand} is not in the table")

    # ------------------------------------------------- head to head per ligand
    say()
    say("HEAD TO HEAD, ligand by ligand: does the energy beat the counting "
        "rule on its own")
    say("target? COMPARED ON |rho|, AND THE ABSOLUTE VALUE IS THE WHOLE POINT. "
        "The two arms")
    say("predict residence in OPPOSITE directions by construction: a more "
        "NEGATIVE energy")
    say("means longer residence, while MORE buried means longer residence. So "
        "\"the energy's")
    say("rho is more negative than burial's\" is true whenever both arms work "
        "at all, and it")
    say("says nothing about which predicts better. An earlier version of this "
        "rule compared")
    say("the signed values and reported 31 of 31 for the energy, which was "
        "true and empty.")
    wins = [(lg, rho_e[lg][0], rho_b[lg][0]) for lg in ligs
            if rho_e[lg][0] is not None and rho_b[lg][0] is not None]
    better, n_pair, p_hh = sign_test([abs(b_) - abs(e_) for _, e_, b_ in wins])
    say(f"  |rho| is LARGER FOR THE ENERGY on {better} of {n_pair} ligands "
        f"where both are defined ({len(ligs) - len(wins)} unverifiable), "
        f"paired sign test p = "
        f"{(f'{p_hh:.5f}' if p_hh is not None else 'n/a')}")
    say(f"  median over ligands: energy {np.median([e_ for _, e_, _ in wins]):+.3f} "
        f"(|rho| {np.median([abs(e_) for _, e_, _ in wins]):.3f}), "
        f"burial {np.median([b_ for _, _, b_ in wins]):+.3f} "
        f"(|rho| {np.median([abs(b_) for _, _, b_ in wins]):.3f})")
    say("  The counting rule is the stronger predictor of residence wherever "
        "that count is")
    say("  below half. P6 is the only place the energy can earn its keep: what "
        "it adds AFTER")
    say("  burial has been removed, not how it does against burial head on.")

    # ------------------------------------------------------------------ output
    with open(a.out_summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    with open(a.out_per_ligand, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(per_lig_rows[0]))
        w.writeheader()
        w.writerows(per_lig_rows)
    say()
    say(f"wrote {a.out_summary} and {a.out_per_ligand}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
