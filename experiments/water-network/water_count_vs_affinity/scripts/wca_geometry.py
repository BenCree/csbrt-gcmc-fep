"""Does the geometry of a target's waters predict the SIGN of that target's water effect?

The question, and why it is the right one. The pooled partial is -0.025 [-0.064, +0.016] over 801 targets: no global effect.
But 44.4 percent of targets clear |rho| >= 0.3 against 27.9 percent by chance, so the effect is real on a subset and cancels
because its sign varies. That makes the useful question not "does water matter" but "what distinguishes a target where more
water goes with TIGHTER binding from one where it goes with WEAKER binding". A mechanism would predict the answer: if a
target's waters are buried and bridge to the protein, retaining them should help and the partial should be positive; if they
are loose and surface-exposed, displacing them should help and the partial should be negative.

The design. One row per target. The outcome is that target's own within-target partial, already computed. The features are
MEDIANS over that target's waters of the four geometric quantities the per-water table carries, plus its median resolution.
The unit is the target, because waters inside one receptor are not independent of one another and neither are its ligands.
Each feature is then a correlation claim against the partial over ~750 targets, which claimcheck adjudicates with an interval.

Why medians and not means: water counts are small and right-skewed, and one deeply buried water would drag a mean.

The confound that is NOT removed here and must travel with any result. Crystallographic resolution is a feature in this table,
not a covariate held fixed. A better-resolved structure models more surface waters, which moves every median in this table
and may move the partial as well. If median resolution turns out to predict the partial as strongly as the geometry does,
the geometry result is about crystallography rather than about water.

Outputs
  data/target_geometry.csv  one row per target: the partial, its permuted twin, and the median water geometry

    wca_geometry.py --waters F --tierable F --out F
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import defaultdict


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--waters", required=True)
    ap.add_argument("--tierable", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--shell", type=float, default=5.0,
                    help="waters beyond this from the ligand are not summarised. The table holds waters to 8 A; the medians "
                         "are taken over the pocket shell so they describe the waters the ligand could interact with, not "
                         "the bulk beyond it.")
    a = ap.parse_args()

    # per-target partials
    partials = {}
    with open(a.tierable, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                partials[(r["assay"], r["uniprot"])] = (
                    float(r["partial_water_affinity_size_fixed"]),
                    float(r["partial_permuted_control"]) if r.get("partial_permuted_control") not in ("", None) else None,
                    int(r["n_ligands"]), float(r["median_resolution"]))
            except (KeyError, TypeError, ValueError):
                continue

    feats = defaultdict(lambda: defaultdict(list))
    for_target_entries = defaultdict(set)
    with open(a.waters, newline="") as fh:
        for r in csv.DictReader(fh):
            if (r.get("sign") or "=") != "=":
                continue
            key = (r["assay"], r["uniprot"])
            if key not in partials:
                continue
            try:
                dl = float(r["d_ligand"])
            except (TypeError, ValueError):
                continue
            if dl > a.shell:
                continue
            for_target_entries[key].add(r["entry"])
            feats[key]["d_ligand"].append(dl)
            for col in ("d_ligand_polar", "d_protein_polar"):
                v = r.get(col)
                if v not in ("", None):
                    try:
                        feats[key][col].append(float(v))
                    except ValueError:
                        pass
            for col in ("n_protein_4_5", "n_protein_6_0"):
                try:
                    feats[key][col].append(float(r[col]))
                except (KeyError, TypeError, ValueError):
                    pass

    rows = []
    for key, (partial, perm, n_lig, med_res) in sorted(partials.items()):
        f = feats.get(key)
        if not f or not f.get("d_ligand"):
            continue
        med = {k: statistics.median(v) for k, v in f.items() if v}
        rows.append(dict(
            assay=key[0], uniprot=key[1], n_ligands=n_lig, n_waters=len(f["d_ligand"]),
            n_entries_with_water=len(for_target_entries[key]),
            partial=partial, partial_permuted=perm,
            partial_positive=int(partial > 0),
            median_resolution=med_res,
            median_d_ligand=med.get("d_ligand"),
            median_d_ligand_polar=med.get("d_ligand_polar"),
            median_d_protein_polar=med.get("d_protein_polar"),
            median_burial_4_5=med.get("n_protein_4_5"),
            median_burial_6_0=med.get("n_protein_6_0"),
            waters_per_entry=len(f["d_ligand"]) / max(1, len(for_target_entries[key]))))

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    def rho(xs, ys):
        n = len(xs)
        if n < 3:
            return None
        def rk(v):
            o = sorted(range(len(v)), key=lambda i: v[i])
            out = [0.0] * len(v)
            i = 0
            while i < len(o):
                j = i
                while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                    j += 1
                for k in range(i, j + 1):
                    out[o[k]] = (i + j) / 2.0 + 1
                i = j + 1
            return out
        ra, rb = rk(xs), rk(ys)
        ma, mb = sum(ra) / n, sum(rb) / n
        num = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
        da = sum((v - ma) ** 2 for v in ra) ** 0.5
        db = sum((v - mb) ** 2 for v in rb) ** 0.5
        return None if da == 0 or db == 0 else round(num / (da * db), 4)

    cols = ["median_burial_4_5", "median_burial_6_0", "median_d_protein_polar", "median_d_ligand_polar",
            "median_d_ligand", "median_resolution", "n_ligands", "waters_per_entry"]
    summary = {}
    for c in cols:
        pairs = [(r[c], r["partial"]) for r in rows if r.get(c) is not None]
        summary[c] = dict(n=len(pairs), rho_vs_partial=rho([p[0] for p in pairs], [p[1] for p in pairs]))
    print(json.dumps(dict(
        targets=len(rows), shell=a.shell,
        positive_partials=sum(r["partial_positive"] for r in rows),
        median_partial=round(statistics.median(r["partial"] for r in rows), 4),
        feature_vs_partial=summary), indent=1))


if __name__ == "__main__":
    main()
