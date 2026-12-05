"""Does an MLP interaction energy recover what the dynamics know?

The dynamics separate the 33 EV71 hydration sites into two populations that
occupancy cannot distinguish: HS009 and HS004 hold ONE molecule for hundreds of
frames, while 26 of 33 see more than a hundred distinct molecules and are bulk
solvent passing through. This joins that classification to the per-site
interaction energy computed from single frames, which is all any scoring
function ever sees.

The question is whether energy alone finds the structural waters. If it does,
the trajectory was expensive confirmation. If it does not, the distinction lives
only in the dynamics, which is the strongest argument available for scoring
ensembles rather than poses.

COVERAGE IS DECLARED, NOT HIDDEN. A site is scored in a frame only if a water
oxygen sits within the catalogue's own 1.4 A assignment radius of the site
centre. A hydration site is a density maximum, and in any single frame the water
near it is typically displaced from it, so many site-frames have no water to
score. Every refusal is counted and reported beside the result.
"""
from __future__ import annotations
import argparse, csv, glob, math, sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def spearman(x, y):
    n = len(x)
    if n < 4:
        return float("nan")
    def rk(v):
        o = sorted(range(n), key=lambda i: v[i]); r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[o[j + 1]] == v[o[i]]:
                j += 1
            for t in range(i, j + 1):
                r[o[t]] = (i + j) / 2.0
            i = j + 1
        return r
    a, b = rk(x), rk(y)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((p - q) * (r - s) for p, q, r, s in zip(a, [ma] * n, b, [mb] * n))
    den = math.sqrt(sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b))
    return num / den if den else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sites", required=True, help="dynamics table from network_dynamics.py")
    ap.add_argument("--energies", nargs="+", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    dyn = {r["site_id"]: r for r in csv.DictReader(open(a.sites))}
    rows = [x for f in a.energies for x in csv.DictReader(open(f))]
    wat = [x for x in rows if x["term"] == "water"]
    ok = [x for x in wat if x["failed"] != "True"]
    say(f"{len(dyn)} sites with dynamics; {len(wat)} site-frames attempted, "
        f"{len(ok)} scored ({100*len(ok)/max(len(wat),1):.0f}% coverage)")

    byid = defaultdict(list)
    for x in ok:
        byid[x["site_id"]].append(float(x["e_int_kcal"]))

    out = []
    for sid, d in dyn.items():
        e = byid.get(sid, [])
        out.append({
            "site_id": sid,
            "n_frames_scored": len(e),
            "mean_e_int_kcal": round(float(np.mean(e)), 3) if e else "",
            "sd_e_int_kcal": round(float(np.std(e, ddof=1)), 3) if len(e) > 1 else "",
            "mean_occupancy": d["mean_occupancy"],
            "exchanges_per_1000_frames": d["mean_exchanges_per_1000_frames"],
            "n_distinct_waters": d["mean_n_distinct_waters"],
            "median_residence_frames": d["median_residence_frames"],
            "bridge_fraction": d["mean_bridge_fraction"],
            "structural": int(float(d["mean_n_distinct_waters"]) < 5),
        })
    out.sort(key=lambda r: (r["mean_e_int_kcal"] == "", r["mean_e_int_kcal"]))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)

    have = [r for r in out if r["mean_e_int_kcal"] != ""]
    E = [r["mean_e_int_kcal"] for r in have]
    say(f"  sites with an energy in at least one frame: {len(have)} of {len(dyn)}")
    for k, lab in (("n_distinct_waters", "distinct waters"),
                   ("median_residence_frames", "median residence"),
                   ("mean_occupancy", "occupancy"),
                   ("bridge_fraction", "bridge fraction")):
        v = [float(r[k]) for r in have]
        say(f"  energy vs {lab:18s} rho = {spearman(E, v):+.3f}")

    struct = [r for r in have if r["structural"]]
    bulk = [r for r in have if not r["structural"]]
    say(f"\n  STRUCTURAL sites (fewer than 5 distinct waters): {len(struct)}")
    for r in struct:
        rank = sorted(E).index(r["mean_e_int_kcal"]) + 1
        say(f"    {r['site_id']:7s} E {r['mean_e_int_kcal']:+8.2f} +- "
            f"{r['sd_e_int_kcal'] or 0:>6} kcal/mol  rank {rank} of {len(have)}  "
            f"waters {r['n_distinct_waters']}  bridge {r['bridge_fraction']}")
    if struct and bulk:
        sm = np.mean([r["mean_e_int_kcal"] for r in struct])
        bm = np.mean([r["mean_e_int_kcal"] for r in bulk])
        say(f"  mean energy: structural {sm:+.2f}, bulk {bm:+.2f}, difference {sm-bm:+.2f} kcal/mol")
    say(f"  strongest five by energy: "
        f"{[r['site_id'] for r in sorted(have, key=lambda r: r['mean_e_int_kcal'])[:5]]}")
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
