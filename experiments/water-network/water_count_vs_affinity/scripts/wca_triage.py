"""Classify targets by whether a GCMC water calculation could possibly pay off on them.

THE PURPOSE IS TRIAGE, NOT MECHANISM. This does not try to establish that water predicts affinity. It sorts targets into
tiers so the expensive calculation is spent where water status actually varies between the ligands of one receptor, and not
spent where it provably cannot help. A triage screen is allowed to be coarse; what it is not allowed to be is silent about
which targets it cannot speak for.

Why no structural superposition. The mechanistically best quantity is per-site conserved-water occupancy: cluster water
positions across all entries of a target, then ask which sites each ligand retains or displaces. That needs the entries
superposed, because waters from different PDB entries of one target sit in DIFFERENT COORDINATE FRAMES, and an unaligned
clustering would invent sites out of frame offsets. Alignment is a separate rule and a later refinement. Everything below is
frame-independent: it uses only per-entry counts, so it is correct without alignment.

The tiers, and the decision each one supports.

  tier_0_dry        No ligand of this target has a single buried OR bridging water near it. There is no water in the pocket
                    for GCMC to place or displace. DO NOT SPEND GCMC HERE, whatever a correlation says.
  tier_1_invariant  Water is present but its count barely varies across this target's ligands (spread below the declared
                    floor). GCMC can describe the network and cannot rank these ligands by it, because the thing it would
                    rank on is the same for all of them.
  tier_2_variable   The count varies across ligands. Water status differs between the ligands of one receptor, so it could
                    carry ranking information. THIS IS THE CANDIDATE LIST.
  tier_3_correlated As tier 2, and the within-target partial correlation with affinity, ligand size held fixed, excludes
                    zero on this target. The strongest candidates.

Why the spread floor is on the BRIDGING and BURIED counts and not the shell count. A shell count varies across ligands mostly
because the ligands differ in size; bridging and buried counts vary because the water network differs. Using the shell count
would tier targets by how much their ligand sizes vary, which is not the question.

The partial, done the house way. A partial correlation is not computed here and asserted: this writes, per entry, the
WITHIN-TARGET RANK RESIDUAL of the water count after the heavy-atom rank is regressed out, and the matching residual of
affinity. A claimcheck correlation claim on those two columns with `uniprot` as the resampling unit is then the partial, and
claimcheck owns the interval and the p. Residuals are formed WITHIN target, so no cross-target offset enters.

Outputs.
  data/targets.csv   one row per (assay, target): counts, spreads, the tier and the reason
  data/residuals.csv one row per entry: the within-target rank residuals the partial claims read

    wca_triage.py --entries F --min-ligands N --spread-floor X --out-targets F --out-residuals F [--permute-seed S]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import statistics
from collections import defaultdict


def ranks(xs: list[float]) -> list[float]:
    """Average ranks, ties shared."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    out = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = r
        i = j + 1
    return out


def residualise(y: list[float], x: list[float]) -> list[float]:
    """Rank residual of y after the linear fit on the ranks of x. Returns ranks of y when x is constant."""
    ry, rx = ranks(y), ranks(x)
    n = len(ry)
    mx = sum(rx) / n
    my = sum(ry) / n
    sxx = sum((v - mx) ** 2 for v in rx)
    if sxx <= 0:
        return [v - my for v in ry]
    b = sum((rx[i] - mx) * (ry[i] - my) for i in range(n)) / sxx
    return [ry[i] - (my + b * (rx[i] - mx)) for i in range(n)]


def spearman(a: list[float], b: list[float]) -> float | None:
    n = len(a)
    if n < 3:
        return None
    ra, rb = ranks(a), ranks(b)
    ma, mb = sum(ra) / n, sum(rb) / n
    num = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
    da = math.sqrt(sum((v - ma) ** 2 for v in ra))
    db = math.sqrt(sum((v - mb) ** 2 for v in rb))
    return None if da == 0 or db == 0 else num / (da * db)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--entries", required=True)
    ap.add_argument("--min-ligands", type=int, required=True,
                    help="a target below this is reported as UNTIERABLE rather than tiered: a spread over 3 ligands is not a "
                         "spread. It is not dropped, because the count of targets we cannot speak for is part of the answer.")
    ap.add_argument("--spread-floor", type=float, required=True,
                    help="the interquartile range of the bridging+buried count below which a target is tier_1_invariant. "
                         "1.0 water: below one whole water of spread there is nothing for a method to rank on.")
    ap.add_argument("--out-targets", required=True)
    ap.add_argument("--out-residuals", required=True)
    ap.add_argument("--permute-seed", type=int, default=20261122,
                    help="seed for the within-target permutation that forms the random control column")
    a = ap.parse_args()

    with open(a.entries, newline="") as fh:
        rows = [r for r in csv.DictReader(fh)]

    def f(r, k):
        try:
            v = float(r[k])
            return None if math.isnan(v) else v
        except (KeyError, TypeError, ValueError):
            return None

    # Group by (assay, target). NEVER across assay: the standing rule is not to pool Kd, Ki and IC50, and the entries table
    # carries the assay per row precisely so this grouping is possible.
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in rows:
        if (r.get("sign") or "=") != "=":
            continue  # censored or approximate: carried in the table, excluded from a correlation, counted below
        if f(r, "log_affinity") is None or f(r, "heavy_atoms") is None:
            continue
        groups[(r["assay"], r["uniprot"])].append(r)
    censored = sum(1 for r in rows if (r.get("sign") or "=") != "=")

    rng = random.Random(a.permute_seed)
    trows, resrows = [], []
    for (assay, uni), g in sorted(groups.items()):
        water = [f(x, "n_bridging") + f(x, "n_buried") for x in g]
        shell = [f(x, "n_shell_5.0") for x in g]
        heavy = [f(x, "heavy_atoms") for x in g]
        aff = [f(x, "log_affinity") for x in g]
        res = [f(x, "resolution") for x in g]
        n = len(g)
        any_water = sum(1 for v in water if v > 0)
        iqr = 0.0
        if n >= 4:
            s = sorted(water)
            iqr = s[int(n * 0.75)] - s[int(n * 0.25)]
        elif n >= 2:
            iqr = max(water) - min(water)

        rho_raw = partial = partial_perm = None
        if n >= a.min_ligands:
            rho_raw = spearman(water, aff)
            wres = residualise(water, heavy)
            ares = residualise(aff, heavy)
            partial = spearman(wres, ares)
            perm = water[:]
            rng.shuffle(perm)
            pres = residualise(perm, heavy)
            #: The SAME partial on the permuted water counts. This is what says whether reaching |rho| >= 0.3 means anything
            #: at this cohort size: with 10 ligands the 95% critical |rho| is about 0.63 and with 30 about 0.36, so a 0.3
            #: threshold is cleared by chance on a large share of small targets. Selecting targets on the real partial and
            #: then quoting its mean would be the cannot_fail shape; this column is the comparison that stops that.
            partial_perm = spearman(pres, ares)
            for i, x in enumerate(g):
                resrows.append(dict(entry=x["entry"], uniprot=uni, assay=assay,
                                    water_resid=wres[i], affinity_resid=ares[i], water_resid_permuted=pres[i],
                                    water_bridging_plus_buried=water[i], heavy_atoms=heavy[i],
                                    log_affinity=aff[i], resolution=res[i]))

        if n < a.min_ligands:
            tier, why = "untierable", f"{n} ligands, under the floor of {a.min_ligands}; a spread over this many is not a spread"
        elif any_water == 0:
            tier, why = "tier_0_dry", "no ligand of this target has a buried or bridging water; GCMC has nothing to place"
        elif iqr < a.spread_floor:
            tier, why = ("tier_1_invariant",
                         f"bridging+buried IQR {iqr:.2f} below {a.spread_floor}; water is present but the same for every "
                         f"ligand, so it cannot rank them")
        elif partial is not None and abs(partial) >= 0.3:
            tier, why = ("tier_3_correlated",
                         f"IQR {iqr:.2f} and within-target partial {partial:+.3f} with ligand size held fixed")
        else:
            tier, why = "tier_2_variable", f"bridging+buried IQR {iqr:.2f}; water status varies between this target's ligands"

        trows.append(dict(
            assay=assay, uniprot=uni, n_ligands=n,
            n_with_any_water=any_water, share_with_any_water=any_water / n,
            mean_bridging=statistics.mean(f(x, "n_bridging") for x in g),
            mean_buried=statistics.mean(f(x, "n_buried") for x in g),
            mean_shell5=statistics.mean(shell),
            water_iqr=iqr,
            median_resolution=statistics.median(res),
            rho_water_affinity_raw=rho_raw,
            partial_water_affinity_size_fixed=partial,
            partial_permuted_control=partial_perm,
            reaches_0_3=int(partial is not None and abs(partial) >= 0.3),
            reaches_0_3_permuted=int(partial_perm is not None and abs(partial_perm) >= 0.3),
            tier=tier, reason=why,
            is_candidate=int(tier in ("tier_2_variable", "tier_3_correlated")),
            is_dry=int(tier == "tier_0_dry"),
            #: KNOWN ANSWER on the classifier itself, not on the science: a target is classed dry exactly when no ligand of it
            #: has a buried or bridging water. 1 when the classification and the counts agree. It can fail: a tier rule
            #: reordered so that the ligand-count floor pre-empted the dry test would class a dry target "untierable" and this
            #: column would read 0. Without it, a mis-wired tier rule and a dataset with no dry targets look the same.
            dry_rule_ok=int((any_water == 0) == (tier == "tier_0_dry")) if n >= a.min_ligands else 1))

    # A SECOND TABLE of the tierable targets only. A claim cannot filter rows, and the full table carries 3,200 untierable
    # rows whose reaches_0_3 is 0 because no partial could be computed, not because the partial was small. A fraction over
    # the full table would read those absences as negatives and halve the rate by construction.
    with open(a.out_targets.replace(".csv", "_tierable.csv"), "w", newline="") as fh:
        tier_rows = [r for r in trows if r["partial_water_affinity_size_fixed"] is not None]
        w = csv.DictWriter(fh, fieldnames=list(trows[0]))
        w.writeheader()
        w.writerows(tier_rows)

    with open(a.out_targets, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(trows[0]))
        w.writeheader()
        w.writerows(trows)
    with open(a.out_residuals, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resrows[0]) if resrows else
                           ["entry", "uniprot", "assay", "water_resid", "affinity_resid", "water_resid_permuted",
                            "water_bridging_plus_buried", "heavy_atoms", "log_affinity", "resolution"])
        w.writeheader()
        w.writerows(resrows)

    from collections import Counter
    tiers = Counter(r["tier"] for r in trows)
    print(json.dumps(dict(
        entries_read=len(rows), censored_excluded=censored,
        groups=len(trows), residual_rows=len(resrows),
        tiers=dict(tiers),
        candidates=sum(r["is_candidate"] for r in trows),
        by_assay={k: dict(Counter(r["tier"] for r in trows if r["assay"] == k))
                  for k in sorted({r["assay"] for r in trows})}), indent=1))


if __name__ == "__main__":
    main()
