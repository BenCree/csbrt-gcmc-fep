"""Exchange, residence and coupling in the EV71 hydration network, from site series.

Three measures, none of which needs a trajectory or any new simulation, because
`*-frame-site-series.npz` already carries per frame which water occupies each
site:

  occupied               (frames, sites)  bool
  assigned_water_residue (frames, sites)  int32, the molecule's identity
  geometric_bridge       (frames, sites)  bool

1. EXCHANGE. A site whose assigned residue changes between consecutive occupied
   frames has swapped its water. Counted per site as exchanges per 1000 frames.
   A site that is always wet with the SAME molecule and a site that is always wet
   with a DIFFERENT one every frame have identical occupancy and completely
   different physics; occupancy alone cannot tell them apart.

2. RESIDENCE. Run lengths of constant identity while occupied, reported as the
   median and the 90th percentile in frames. The frame interval is not recorded
   in these arrays, so everything is in FRAMES and converting to time is left to
   whoever knows the stride.

3. COUPLING. The phi coefficient between the occupancy of every pair of sites,
   pooled over frames within a run and then averaged over runs. This is the
   network shape in its cheapest form: it asks whether 33 sites are 33
   independent things or a few coupled clusters, without a hydrogen-bond cutoff
   and therefore without the cutoff sensitivity that every graph measure has.

Takes the directory of runs as an argument.
"""
from __future__ import annotations
import argparse, csv, re, sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def run_key(path):
    m = re.search(r"/([^/]+)/(rep\d+)/", str(path))
    return (m.group(1), m.group(2)) if m else (path.stem, "rep?")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--analysis-dir", default="common_site_analysis")
    ap.add_argument("--out-sites", required=True); ap.add_argument("--out-pairs", required=True)
    # THE PER-RUN DETAIL, which this script always computed and then threw away.
    # `out-sites` pools all 192 runs into one row per site, so a ligand joined to
    # it is joined to every other ligand's dynamics as well. The unit of analysis
    # is the LIGAND, so the long table is what any per-ligand test has to read.
    ap.add_argument("--out-runs", help="one row per (ligand, replicate, site)")
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    files = sorted(Path(a.runs).glob(f"*/rep*/{a.analysis_dir}/*-frame-site-series.npz"))
    say(f"{len(files)} runs under {a.analysis_dir}")
    if not files:
        return 1

    per_site = defaultdict(list)      # site -> list of per-run dicts
    pair_sum, pair_n = None, 0
    site_ids = None
    for f in files:
        lig, rep = run_key(f)
        z = np.load(f)
        occ = z["occupied"].astype(bool)
        wid = z["assigned_water_residue"].astype(np.int64)
        brg = z["geometric_bridge"].astype(bool) if "geometric_bridge" in z.files else None
        ids = [str(s) for s in z["site_ids"]]
        if site_ids is None:
            site_ids = ids
        elif ids != site_ids:
            say(f"  SKIPPED {lig}/{rep}: site catalogue differs from the first run")
            continue
        nframes, nsites = occ.shape

        for j, sid in enumerate(ids):
            o, w = occ[:, j], wid[:, j]
            both = o[:-1] & o[1:]
            swaps = int((both & (w[:-1] != w[1:])).sum())
            # residence: runs of constant identity while occupied
            runs, cur, curid = [], 0, None
            for k in range(nframes):
                if o[k] and w[k] == curid:
                    cur += 1
                else:
                    if cur:
                        runs.append(cur)
                    cur, curid = (1, w[k]) if o[k] else (0, None)
            if cur:
                runs.append(cur)
            per_site[sid].append({
                "site_id": sid,
                "ligand": lig, "replicate": rep, "occupancy": float(o.mean()),
                "exchanges_per_1000_frames": 1000.0 * swaps / max(nframes - 1, 1),
                "n_distinct_waters": int(len(np.unique(w[o]))) if o.any() else 0,
                "median_residence_frames": float(np.median(runs)) if runs else 0.0,
                "p90_residence_frames": float(np.percentile(runs, 90)) if runs else 0.0,
                "bridge_fraction": float(brg[:, j].mean()) if brg is not None else float("nan"),
            })

        # phi coefficient between site occupancies within this run
        X = occ.astype(float)
        sd = X.std(axis=0)
        keep = sd > 0
        C = np.full((nsites, nsites), np.nan)
        if keep.sum() > 1:
            sub = np.corrcoef(X[:, keep].T)
            idx = np.flatnonzero(keep)
            C[np.ix_(idx, idx)] = sub
        pair_sum = C if pair_sum is None else np.nansum(np.dstack([pair_sum, C]), axis=2)
        pair_n += 1

    rows = []
    for sid, recs in per_site.items():
        arr = lambda k: np.array([r[k] for r in recs], float)
        rows.append({
            "site_id": sid, "n_runs": len(recs),
            "mean_occupancy": round(float(arr("occupancy").mean()), 4),
            "mean_exchanges_per_1000_frames": round(float(arr("exchanges_per_1000_frames").mean()), 3),
            "mean_n_distinct_waters": round(float(arr("n_distinct_waters").mean()), 2),
            "median_residence_frames": round(float(np.median(arr("median_residence_frames"))), 2),
            "median_p90_residence_frames": round(float(np.median(arr("p90_residence_frames"))), 2),
            "mean_bridge_fraction": round(float(np.nanmean(arr("bridge_fraction"))), 5),
        })
    rows.sort(key=lambda r: -r["mean_occupancy"])
    with open(a.out_sites, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    if a.out_runs:
        long = sorted((r for recs in per_site.values() for r in recs),
                      key=lambda r: (r["ligand"], r["replicate"], r["site_id"]))
        with open(a.out_runs, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(long[0]))
            w.writeheader(); w.writerows(long)
        say(f"  per-run detail: {len(long)} (ligand, replicate, site) rows over "
            f"{len({r['ligand'] for r in long})} ligands -> {a.out_runs}")

    C = pair_sum / max(pair_n, 1)
    with open(a.out_pairs, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["site_a", "site_b", "mean_phi"])
        for i in range(len(site_ids)):
            for j in range(i + 1, len(site_ids)):
                if np.isfinite(C[i, j]):
                    w.writerow([site_ids[i], site_ids[j], round(float(C[i, j]), 4)])

    off = C[np.triu_indices(len(site_ids), 1)]
    off = off[np.isfinite(off)]
    say(f"\n  sites {len(rows)}, runs pooled {pair_n}")
    say(f"  occupancy: median {np.median([r['mean_occupancy'] for r in rows]):.3f}")
    say(f"  exchanges per 1000 frames: median "
        f"{np.median([r['mean_exchanges_per_1000_frames'] for r in rows]):.2f}, "
        f"max {max(r['mean_exchanges_per_1000_frames'] for r in rows):.2f}")
    say(f"  distinct waters visiting a site: median "
        f"{np.median([r['mean_n_distinct_waters'] for r in rows]):.1f}")
    say(f"  median residence: {np.median([r['median_residence_frames'] for r in rows]):.1f} frames")
    say(f"  pairwise occupancy phi: median {np.median(off):+.3f}, "
        f"|phi| > 0.3 in {int((np.abs(off) > 0.3).sum())} of {len(off)} pairs, "
        f"max {off.max():+.3f}, min {off.min():+.3f}")
    say("\n  top sites by occupancy:")
    say(f"    {'site':7s} {'occ':>6s} {'exch/1k':>8s} {'n_waters':>9s} {'res(fr)':>8s} {'bridge':>8s}")
    for r in rows[:10]:
        say(f"    {r['site_id']:7s} {r['mean_occupancy']:6.3f} "
            f"{r['mean_exchanges_per_1000_frames']:8.2f} {r['mean_n_distinct_waters']:9.1f} "
            f"{r['median_residence_frames']:8.1f} {r['mean_bridge_fraction']:8.4f}")
    say(f"wrote {a.out_sites} and {a.out_pairs}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
