"""How stable is `ligand_sensitive`, and what does its null look like?

`ligand_sensitive` is three hand-set thresholds ANDed together: BH q < 0.05,
ICC(1,1) > 0.25, ligand mean range > 0.15, then a tier filter. Six of 33 sites
survive, and that call is being used to stratify a 51-edge GCMC campaign. None
of the three cut points has a stated derivation, so this measures what happens
when each is moved, and what the selection returns on permuted labels.

Takes its inputs as arguments; nothing about EV71 is contained here.
"""
from __future__ import annotations

import argparse, csv, sys
from pathlib import Path

import numpy as np
import pandas as pd


def selection(stats_df, q_cut, icc_cut, range_cut, drop_low_tier=True):
    m = ((stats_df.anova_q_bh < q_cut) & (stats_df.icc_1_1 > icc_cut)
         & (stats_df.ligand_mean_range > range_cut))
    if drop_low_tier:
        m &= stats_df.site_tier != "tentative_low_support"
    return set(stats_df.loc[m, "site_id"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--site-stats", required=True)
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--min-separation", type=float, default=2.8,
                    help="two waters in contact sit about this far apart, in A")
    a = ap.parse_args()

    s = pd.read_csv(a.site_stats)
    base = selection(s, 0.05, 0.25, 0.15)
    print(f"  sites: {len(s)}   baseline ligand_sensitive: {len(base)}")
    print(f"    {sorted(base)}")

    print("\n  THRESHOLD SENSITIVITY, one cut moved at a time")
    print(f"    {'cut':28s} {'n':>3s}  {'gained':>26s}  {'lost':>26s}")
    grid = ([("q", q, (q, 0.25, 0.15)) for q in (0.01, 0.05, 0.10, 0.20)]
            + [("icc", i, (0.05, i, 0.15)) for i in (0.10, 0.20, 0.25, 0.35, 0.50)]
            + [("range", r, (0.05, 0.25, r)) for r in (0.05, 0.10, 0.15, 0.25)])
    for name, val, (q, i, r) in grid:
        got = selection(s, q, i, r)
        print(f"    {name+' = '+format(val,'.2f'):28s} {len(got):3d}  "
              f"{','.join(sorted(got - base)) or '-':>26s}  {','.join(sorted(base - got)) or '-':>26s}")

    print("\n  WITHOUT THE TIER FILTER")
    print(f"    {len(selection(s, 0.05, 0.25, 0.15, drop_low_tier=False))} sites")

    # Redundancy: sites too close together cannot hold distinct waters.
    xyz = s[["x_angstrom", "y_angstrom", "z_angstrom"]].to_numpy()
    ids = s.site_id.tolist()
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    np.fill_diagonal(d, np.inf)
    print(f"\n  REDUNDANCY at a {a.min_separation} A minimum separation")
    print(f"    site pairs closer than that: "
          f"{int((np.triu(d) < a.min_separation).sum())}")
    # single-linkage merge of the selected sites
    sel_idx = [i for i, x in enumerate(ids) if x in base]
    merged, seen = [], set()
    for i in sel_idx:
        if i in seen:
            continue
        grp = {i}
        changed = True
        while changed:
            changed = False
            for j in sel_idx:
                if j not in grp and any(d[j, k] < a.min_separation for k in grp):
                    grp.add(j); changed = True
        seen |= grp
        merged.append(sorted(ids[k] for k in grp))
    print(f"    the {len(base)} selected sites merge into {len(merged)} independent regions:")
    for g in merged:
        print(f"      {g}")

    # The null: permute ligand labels, rerun the ANOVA, count survivors.
    m = pd.read_csv(a.metrics)
    rng = np.random.default_rng(0)
    from scipy import stats as sps
    counts = []
    for _ in range(a.draws):
        rows = []
        for sid, sdf in m.groupby("site_id", sort=False):
            lab = rng.permutation(sdf.ligand.to_numpy())
            arrays = [g["occupancy"].to_numpy()
                      for _, g in pd.DataFrame({"occupancy": sdf.occupancy.to_numpy(),
                                                "ligand": lab}).groupby("ligand")]
            f, p = sps.f_oneway(*arrays)
            means = np.array([x.mean() for x in arrays])
            grand = sdf.occupancy.mean()
            k = len(arrays[0])
            ssb = k * np.sum((means - grand) ** 2)
            ssw = sum(((x - x.mean()) ** 2).sum() for x in arrays)
            msb, msw = ssb / (len(arrays) - 1), ssw / (len(arrays) * (k - 1))
            den = msb + (k - 1) * msw
            rows.append({"site_id": sid, "anova_p": p,
                         "icc_1_1": (msb - msw) / den if den else np.nan,
                         "ligand_mean_range": means.max() - means.min(),
                         "site_tier": s.loc[s.site_id == sid, "site_tier"].iloc[0]})
        nd = pd.DataFrame(rows)
        p = nd.anova_p.to_numpy()
        order = np.argsort(p)
        q = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
        nd.loc[order, "anova_q_bh"] = np.minimum(q, 1.0)
        counts.append(len(selection(nd, 0.05, 0.25, 0.15)))
    counts = np.array(counts)
    print(f"\n  NULL, ligand labels permuted, {a.draws} draws")
    print(f"    sites selected: mean {counts.mean():.2f}, max {counts.max()}, "
          f"fraction of draws with >= {len(base)}: {(counts >= len(base)).mean():.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
