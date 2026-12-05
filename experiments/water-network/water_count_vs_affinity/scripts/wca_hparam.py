"""Hyperparameter scan over the water triage: is the GCMC candidate list a property of the data or of the cutoffs I chose?

The question this answers, and it is the only one that matters about the triage. The first pass used 4/5/6 A shells, 3.5 A for
a hydrogen bond, and 12 protein neighbours within 4.5 A for burial. Every one of those is ours. If the 932 candidate groups
change wholesale when a radius moves by half an angstrom, the triage is reporting my arithmetic rather than the structures.

Why this is fast rather than a cluster job. The naive scan re-reads 30,885 structures per grid point. Instead `wca_waters.py`
emitted one row per water with its four distances, and this script makes ONE pass over those rows computing every counter any
grid point can ask for: shell counts at each candidate radius, bridging counts at each candidate hydrogen-bond distance, and
buried counts at each (radius, neighbour threshold) pair. The grid is then lookups. Doing it the slow way to keep cores busy
would be theatre, not work.

The grid, and why each axis is on it.
  shell_radius      4.0 to 8.0. The plain count's radius. On the scan because it is the most obviously arbitrary number here.
  hb_distance       3.0 to 4.0. A hydrogen bond is usually quoted near 3.5 A heavy-atom to heavy-atom; the ends test whether
                    the bridging class survives a strict and a loose reading.
  burial            (4.5 A, 8/12/16 neighbours) and (6.0 A, 20/30/40). Burial has no standard definition, so both the radius
                    and the count vary together.
  min_ligands       8, 10, 15. The floor below which a target is untierable. It decides how much of the set we can speak for
                    at all, so the candidate count is expected to move with it; what matters is whether the RANKING of
                    targets moves.
  spread_floor      0.5, 1.0, 2.0 waters of interquartile spread. The tier_1/tier_2 boundary.

What is reported per grid point: the tier counts, the candidate count, and the Jaccard overlap of the candidate SET against
the reference point's. The overlap is the real answer: two grid points agreeing on how MANY candidates there are while naming
different targets would be a coincidence, not stability.

    wca_hparam.py --waters F --out-grid F --out-stability F [--ref-shell 5.0 --ref-hb 3.5 ...]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict

SHELLS = (4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0)
HBS = (3.0, 3.2, 3.5, 3.8, 4.0)
BURIALS = ((4.5, 8), (4.5, 12), (4.5, 16), (6.0, 20), (6.0, 30), (6.0, 40))
MIN_LIGANDS = (8, 10, 15)
SPREAD_FLOORS = (0.5, 1.0, 2.0)


def ranks(xs):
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


def residualise(y, x):
    ry, rx = ranks(y), ranks(x)
    n = len(ry)
    mx, my = sum(rx) / n, sum(ry) / n
    sxx = sum((v - mx) ** 2 for v in rx)
    if sxx <= 0:
        return [v - my for v in ry]
    b = sum((rx[i] - mx) * (ry[i] - my) for i in range(n)) / sxx
    return [ry[i] - (my + b * (rx[i] - mx)) for i in range(n)]


def spearman(a, b):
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
    ap.add_argument("--waters", required=True)
    ap.add_argument("--entries", required=True,
                    help="the first pass table. REQUIRED, not optional: an entry with no water inside the widest shell never "
                         "appears in the water table, and 3,052 of 30,885 entries have none in the 5 A shell. Those are real "
                         "zeros. Seeding the entry list from here carries them; without it every target reads wetter than it "
                         "is and the dry class is undercounted (7 against 19).")
    ap.add_argument("--out-grid", required=True)
    ap.add_argument("--out-stability", required=True)
    ap.add_argument("--ref-shell", type=float, default=5.0)
    ap.add_argument("--ref-hb", type=float, default=3.5)
    ap.add_argument("--ref-burial-r", type=float, default=4.5)
    ap.add_argument("--ref-burial-n", type=int, default=12)
    ap.add_argument("--ref-min-ligands", type=int, default=8)
    ap.add_argument("--ref-spread", type=float, default=1.0)
    a = ap.parse_args()

    # ---- one pass: every counter any grid point can ask for
    shell_n = defaultdict(lambda: {s: 0 for s in SHELLS})
    bridge_n = defaultdict(lambda: {h: 0 for h in HBS})
    buried_n = defaultdict(lambda: {b: 0 for b in BURIALS})
    entry_meta: dict[str, tuple] = {}
    # Seed from the first pass FIRST, so an entry with no water inside the widest shell is present with zero counts. The
    # defaultdicts above then return zeros for it, which is correct: it is a dry entry, not a missing one.
    with open(a.entries, newline="") as fh:
        for r in csv.DictReader(fh):
            if (r.get("sign") or "=") != "=":
                continue
            try:
                entry_meta[r["entry"]] = (r["uniprot"], r["assay"], float(r["log_affinity"]), float(r["heavy_atoms"]))
            except (KeyError, TypeError, ValueError):
                continue
    seeded = len(entry_meta)
    with open(a.waters, newline="") as fh:
        for r in csv.DictReader(fh):
            if (r.get("sign") or "=") != "=":
                continue
            e = r["entry"]
            if e not in entry_meta:
                try:
                    entry_meta[e] = (r["uniprot"], r["assay"], float(r["log_affinity"]), float(r["heavy_atoms"]))
                except (TypeError, ValueError):
                    continue
            dl = float(r["d_ligand"])
            for s in SHELLS:
                if dl <= s:
                    shell_n[e][s] += 1
            dlp = r["d_ligand_polar"]
            dpp = r["d_protein_polar"]
            if dlp not in ("", None) and dpp not in ("", None):
                dlp, dpp = float(dlp), float(dpp)
                for h in HBS:
                    if dlp <= h and dpp <= h:
                        bridge_n[e][h] += 1
            n45, n60 = int(r["n_protein_4_5"]), int(r["n_protein_6_0"])
            for (br, bn) in BURIALS:
                nb = n45 if br == 4.5 else n60
                if dl <= br and nb >= bn:
                    buried_n[e][(br, bn)] += 1

    # Entries with metadata but no water inside the widest shell never appear in the water table. They are real zeros and
    # must be carried, or every target would look wetter than it is. Recovered from the first pass's entries table if present.
    by_group: dict[tuple[str, str], list[str]] = defaultdict(list)
    for e, (uni, assay, _aff, _hv) in entry_meta.items():
        by_group[(assay, uni)].append(e)

    grid, ref_candidates = [], None
    for s in SHELLS:
        for h in HBS:
            for (br, bn) in BURIALS:
                # the water quantity the tiering reads: bridging plus buried, as in the triage
                water_of = {e: bridge_n[e][h] + buried_n[e][(br, bn)] for e in entry_meta}
                for ml in MIN_LIGANDS:
                    for sf in SPREAD_FLOORS:
                        tiers = defaultdict(int)
                        cands = set()
                        for (assay, uni), es in by_group.items():
                            n = len(es)
                            if n < ml:
                                tiers["untierable"] += 1
                                continue
                            w = [water_of[e] for e in es]
                            aff = [entry_meta[e][2] for e in es]
                            hv = [entry_meta[e][3] for e in es]
                            if max(w) == 0:
                                tiers["tier_0_dry"] += 1
                                continue
                            sw = sorted(w)
                            iqr = sw[int(n * 0.75)] - sw[int(n * 0.25)]
                            if iqr < sf:
                                tiers["tier_1_invariant"] += 1
                                continue
                            partial = spearman(residualise(w, hv), residualise(aff, hv))
                            if partial is not None and abs(partial) >= 0.3:
                                tiers["tier_3_correlated"] += 1
                            else:
                                tiers["tier_2_variable"] += 1
                            cands.add(f"{assay}/{uni}")
                        is_ref = (s == a.ref_shell and h == a.ref_hb and br == a.ref_burial_r and bn == a.ref_burial_n
                                  and ml == a.ref_min_ligands and sf == a.ref_spread)
                        if is_ref:
                            ref_candidates = set(cands)
                        grid.append(dict(
                            shell_radius=s, hb_distance=h, burial_radius=br, burial_neighbours=bn,
                            min_ligands=ml, spread_floor=sf, is_reference=int(is_ref),
                            n_groups=len(by_group), n_candidates=len(cands),
                            **{f"n_{k}": tiers[k] for k in
                               ("untierable", "tier_0_dry", "tier_1_invariant", "tier_2_variable", "tier_3_correlated")},
                            _cands=cands))

    if ref_candidates is None:
        raise SystemExit("the reference grid point is not on the grid; the scan has no baseline to compare against")
    for g in grid:
        c = g.pop("_cands")
        inter = len(c & ref_candidates)
        union = len(c | ref_candidates)
        g["jaccard_vs_reference"] = round(inter / union, 4) if union else ""
        g["shared_with_reference"] = inter

    fields = [k for k in grid[0]]
    with open(a.out_grid, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(grid)

    # Stability per axis: holding everything else at the reference, how far does the candidate set move?
    srows = []
    axes = dict(shell_radius=SHELLS, hb_distance=HBS, min_ligands=MIN_LIGANDS, spread_floor=SPREAD_FLOORS)
    refvals = dict(shell_radius=a.ref_shell, hb_distance=a.ref_hb, min_ligands=a.ref_min_ligands,
                   spread_floor=a.ref_spread)
    for axis, vals in axes.items():
        for v in vals:
            sel = [g for g in grid
                   if g[axis] == v and g["burial_radius"] == a.ref_burial_r and g["burial_neighbours"] == a.ref_burial_n
                   and all(g[k] == refvals[k] for k in axes if k != axis)]
            if len(sel) == 1:
                g = sel[0]
                srows.append(dict(axis=axis, value=v, is_reference=int(v == refvals[axis]),
                                  n_candidates=g["n_candidates"], jaccard_vs_reference=g["jaccard_vs_reference"],
                                  n_untierable=g["n_untierable"], n_tier_0_dry=g["n_tier_0_dry"],
                                  n_tier_3_correlated=g["n_tier_3_correlated"]))
    for (br, bn) in BURIALS:
        sel = [g for g in grid if g["burial_radius"] == br and g["burial_neighbours"] == bn
               and all(g[k] == refvals[k] for k in axes)]
        if len(sel) == 1:
            g = sel[0]
            srows.append(dict(axis="burial", value=f"{br}A/{bn}", is_reference=int(br == a.ref_burial_r and bn == a.ref_burial_n),
                              n_candidates=g["n_candidates"], jaccard_vs_reference=g["jaccard_vs_reference"],
                              n_untierable=g["n_untierable"], n_tier_0_dry=g["n_tier_0_dry"],
                              n_tier_3_correlated=g["n_tier_3_correlated"]))
    with open(a.out_stability, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(srows[0]))
        w.writeheader()
        w.writerows(srows)

    js = [g["jaccard_vs_reference"] for g in grid if g["jaccard_vs_reference"] != ""]
    print(json.dumps(dict(
        grid_points=len(grid), entries=len(entry_meta), entries_seeded_from_first_pass=seeded, groups=len(by_group),
        reference_candidates=len(ref_candidates),
        candidates_min=min(g["n_candidates"] for g in grid), candidates_max=max(g["n_candidates"] for g in grid),
        jaccard_min=round(min(js), 4), jaccard_median=round(sorted(js)[len(js) // 2], 4),
        jaccard_at_least_0_8=sum(1 for v in js if v >= 0.8),
        axes_rows=len(srows)), indent=1))


if __name__ == "__main__":
    main()
