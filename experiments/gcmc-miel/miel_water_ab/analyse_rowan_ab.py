"""Does a water network improve agreement with experimental affinity?

THE COHORT, AND WHAT IT CAN AND CANNOT RESOLVE. 32 A71EV2A compounds, one
crystal receptor each, experimental pK_D from 5.03 to 7.94. They fall in ONE
Butina cluster, so this is a congeneric series on a single target: it resolves a
within-series ranking and says nothing about breadth. `deeptime_md` measured
this cohort's own resolution limit with a dimension-matched random control and
found |rho| = 0.35, so anything smaller than that is not a result here.

THE THREE ARMS.
  dry        E_int against the bare receptor, which is what miel computes
  frozen     plus the water network from a GCMC run with the protein rigid
  restrained plus the network from the same run with C-alpha restrained at
             k = 100 kJ/mol/nm^2 and side chains free

The two water arms control each other: same receptors, same seed, same cycles,
one protocol difference. Whichever wins, the comparison between them is the
first measurement of whether a rigid-receptor water map is usable.

THE BAR IS HEAVY-ATOM COUNT, not zero. On three independent cohorts it
out-predicts every interaction energy tested here out of fold, +0.4732 against
+0.4498, so an arm that does not beat counting atoms has not earned anything.
Every arm is therefore reported twice: the plain Spearman against pK_D, and the
partial with heavy-atom count held fixed.

SIGN. A more negative interaction energy should mean tighter binding, so a
useful scorer gives a NEGATIVE correlation with pK_D. The sign is stated rather
than assumed because getting it backwards is a defect this project has shipped
before.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import numpy as np

OCC = [("090", "0.9"), ("070", "0.7"), ("050", "0.5"), ("030", "0.3")]


def rank(x):
    order = np.argsort(np.argsort(np.asarray(x, float)))
    return (order - order.mean()) / (order.std() or 1.0)


def spearman(x, y):
    from scipy.stats import spearmanr
    keep = np.isfinite(x) & np.isfinite(y)
    if keep.sum() < 5:
        return float("nan"), float("nan"), 0
    r = spearmanr(x[keep], y[keep])
    return float(r.statistic), float(r.pvalue), int(keep.sum())


def partial(x, y, z):
    """Spearman of x and y with z held fixed, on ranks. A size-free number."""
    keep = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    if keep.sum() < 6:
        return float("nan"), 0
    rx, ry, rz = rank(x[keep]), rank(y[keep]), rank(z[keep])
    ex = rx - rz * float(np.dot(rx, rz) / np.dot(rz, rz))
    ey = ry - rz * float(np.dot(ry, rz) / np.dot(rz, rz))
    from scipy.stats import spearmanr
    return float(spearmanr(ex, ey).statistic), int(keep.sum())


def boot(x, y, z=None, draws=6000, seed=0, groups=None):
    """Bootstrap, resampling GROUPS where they are given.

    WHY THE UNIT IS THE CLUSTER AND NOT THE COMPOUND. Resampling compounds treats
    two analogues differing by a methyl as two independent observations, which
    they are not, and the interval comes out too narrow by whatever the series
    structure is worth. The A71EV2A set is 493 compounds in 176 Butina clusters,
    so a cluster bootstrap draws whole clusters with replacement and the width it
    returns is the width the chemistry actually supports.

    The 32-compound subset is one cluster. That is exactly why it resolved
    nothing: every arm sat inside its own random control at an interval width of
    0.8 against a measured limit of 0.35, and a compound-level bootstrap there
    would have reported a narrower interval than the data can justify.
    """
    rng = np.random.default_rng(seed)
    keep = np.isfinite(x) & np.isfinite(y) & (np.isfinite(z) if z is not None else True)
    x, y = x[keep], y[keep]
    z = z[keep] if z is not None else None
    groups = np.asarray(groups)[keep] if groups is not None else None
    if len(x) < 6:
        return float("nan"), float("nan")
    index_of = None
    if groups is not None:
        unique = np.unique(groups)
        index_of = [np.flatnonzero(groups == g) for g in unique]
    out = []
    for _ in range(draws):
        if index_of is not None:
            picked = rng.integers(0, len(index_of), len(index_of))
            i = np.concatenate([index_of[k] for k in picked])
            if len(i) < 6:
                continue
        else:
            i = rng.integers(0, len(x), len(x))
        if z is None:
            v, _, _ = spearman(x[i], y[i])
        else:
            v, _ = partial(x[i], y[i], z[i])
        if np.isfinite(v):
            out.append(v)
    return (float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))) \
        if out else (float("nan"), float("nan"))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", default=None,
                        help="the frozen-pocket scored table. OMIT IT where no\n"
                             "frozen arm exists: passing the restrained table\n"
                             "under both names duplicates every column and reads\n"
                             "as a protocol comparison that was never run. The\n"
                             "A71EV2A 492 has only a restrained arm, because job\n"
                             "81047 was cancelled across all 492 tasks.")
    parser.add_argument("--restrained", required=True)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--joined", default=None,
                        help="one row per compound: the label, the size, the "
                             "cluster and every arm. This is the file a "
                             "registered claim points at, because "
                             "claimcheck.relate correlates two columns of ONE "
                             "file and the arms table has one row per ARM.")
    parser.add_argument("--seed", type=int, default=20260922)
    args = parser.parse_args()

    labels = {r["system"]: r for r in csv.DictReader(open(args.labels))}
    tables = {}
    for name, path in (("frozen", args.frozen), ("restrained", args.restrained)):
        if path and pathlib.Path(path).exists():
            tables[name] = {r["system"]: r for r in csv.DictReader(open(path))}
    if not tables:
        print("FAIL: neither scored table exists yet")
        return 1

    shared = sorted(set.intersection(*[set(t) for t in tables.values()]) & set(labels))
    rng = np.random.default_rng(args.seed)
    pkd = np.array([float(labels[s]["pkd"]) for s in shared])
    heavy = np.array([float(labels[s]["n_heavy"]) for s in shared])
    clusters = np.array([labels[s]["butina_cluster"] for s in shared])
    n_clusters = len(np.unique(clusters))
    # One cluster means the cluster bootstrap degenerates to resampling one
    # group, so fall back to the compound and say so in the report.
    groups = clusters if n_clusters > 1 else None
    random_control = rng.normal(size=len(shared))

    arms = {"heavy_atom_count": heavy, "random_control": random_control}
    any_table = next(iter(tables.values()))
    arms["dry"] = np.array([float(any_table[s]["mace_asis_kcal_mol"])
                            if any_table[s]["mace_asis_kcal_mol"] else np.nan
                            for s in shared])
    for name, table in tables.items():
        for tag, label in OCC:
            key = f"mace_asis_wet{tag}_kcal_mol"
            if any(table[s].get(key) for s in shared):
                arms[f"{name}_occ{label}"] = np.array(
                    [float(table[s][key]) if table[s].get(key) else np.nan
                     for s in shared])

    rows, lines = [], [
        f"{len(shared)} compounds, pK_D {pkd.min():.2f} to {pkd.max():.2f}, "
        f"heavy atoms {heavy.min():.0f} to {heavy.max():.0f}, "
        f"{n_clusters} Butina cluster" + ("s" if n_clusters != 1 else ""),
        f"resampling unit: {'Butina cluster' if groups is not None else 'compound'}"
        + ("" if groups is not None else
           " (only one cluster, so the cluster bootstrap cannot run and the "
           "interval below is NARROWER than the chemistry supports)"),
        "a useful scorer gives a NEGATIVE rho against pK_D; the bar is heavy-atom count",
        "",
        f"  {'arm':<22}{'rho':>8}{'95% CI':>20}{'p':>10}{'partial|heavy':>15}"
        f"{'95% CI':>20}{'n':>5}{'dry same rows':>15}{'lost':>6}"]
    for name, values in arms.items():
        r, p, n = spearman(values, pkd)
        lo, hi = boot(values, pkd, seed=args.seed, groups=groups)
        if name == "heavy_atom_count":
            pr, pn, plo, phi = float("nan"), n, float("nan"), float("nan")
        else:
            pr, pn = partial(values, pkd, heavy)
            plo, phi = boot(values, pkd, heavy, seed=args.seed, groups=groups)
        # THE BASELINE IS RESTRICTED TO THIS ARM'S OWN ROWS. An arm computed on
        # 105 of 489 compounds cannot be read against a dry arm on 489: the
        # difference would be partly the subset. Every water arm here loses rows
        # by construction, because a site clearing an occupancy threshold still
        # needs a real water within 1.5 A of it in the final frame
        # (`ledger/ERRORS.md` #316), so the loss is systematic and not random.
        same = np.isfinite(values) & np.isfinite(pkd)
        dry_same = float("nan")
        heavy_same = float("nan")
        if "dry" in arms and same.sum() >= 5:
            dry_same, _, _ = spearman(np.where(same, arms["dry"], np.nan), pkd)
            heavy_same, _, _ = spearman(np.where(same, heavy, np.nan), pkd)
        rows.append({"arm": name, "rho": r, "ci_low": lo, "ci_high": hi, "p": p,
                     "partial_heavy": pr, "partial_ci_low": plo,
                     "partial_ci_high": phi, "n": n,
                     "dry_same_rows": dry_same, "heavy_same_rows": heavy_same,
                     "rows_lost": int(len(pkd) - same.sum())})
        lines.append(f"  {name:<22}{r:>+8.3f}  [{lo:>+6.3f}, {hi:>+6.3f}]"
                     f"{p:>10.3f}{pr:>+15.3f}  [{plo:>+6.3f}, {phi:>+6.3f}]{n:>5}"
                     f"{dry_same:>+15.3f}{int(len(pkd) - same.sum()):>6}")

    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)

    if args.joined:
        joined = pathlib.Path(args.joined)
        joined.parent.mkdir(parents=True, exist_ok=True)
        fields = ["system", "pkd", "n_heavy", "butina_cluster"] + list(arms)
        with joined.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for k, system in enumerate(shared):
                record = {"system": system, "pkd": pkd[k], "n_heavy": heavy[k],
                          "butina_cluster": clusters[k]}
                record.update({name: values[k] for name, values in arms.items()})
                writer.writerow(record)
        lines.append(f"joined table: {len(shared)} rows, {len(fields)} columns, "
                     f"{joined}")

    lines.append("")
    lines.append("Read against deeptime_md's measured resolution limit on this same "
                 "cohort, |rho| = 0.35 from a dimension-matched random control.")
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
