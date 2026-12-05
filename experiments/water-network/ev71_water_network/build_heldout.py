"""One row per ligand and site, each ligand joined to ITS OWN dynamics.

THE QUESTION THIS RULE ANSWERS. What are the columns the eight registered
predictions are adjudicated on? Nothing is decided here; this rule assembles the
table and constructs the two controls, and it is separate from the analysis so
that the controls are built once and read by both `check_claims` and the figures.

WHY THIS TABLE EXISTS AT ALL. The description in `data/energy_vs_dynamics.csv`
joined one ligand's energies to dynamics pooled over all 192 runs, so it had 33
sites and one ligand. Averaging 32 ligands into that same 33-row shape would give
a better-estimated energy and still n = 33 sites: the same claim with less noise
rather than a predictive test. Here each ligand is a row group, each ligand is
joined to the residence and occupancy measured in ITS OWN six replicates, and
`resampling_unit = "ligand"` is what every interval resamples.

ON WHAT. `data/site_features_long.csv`, one row per (ligand, replicate, site)
with burial and the single-frame energy; and `data/runs_sites.csv`, one row per
(ligand, replicate, site) with occupancy, residence, exchange and bridge fraction
from that run's own 2500 frames.

HOW THE AGGREGATION WORKS, AND WHAT IS MATCHED TO WHAT. `mean_e_int_kcal` is the
mean over the replicates of this ligand in which this site was occupied AND
scored. `burial_5A` is the mean over EXACTLY those same replicates, not over
every replicate in which the site was prepared: an unmatched burial would be
measured on a different set of frames from the energy it is controlling for, and
the partial would then be removing the wrong thing. The dynamics columns are
aggregated over all six replicates the way `network_dynamics.py` aggregates over
192, so a held-out number and the pooled description are the same kind of
quantity: mean over replicates for occupancy, distinct waters, exchanges and
bridge fraction, median over replicates for residence.

THE TWO CONTROLS, CONSTRUCTED HERE. The STANDARD is `burial_5A`, a count of
non-hydrogen pocket and ligand atoms within 5.0 A of the water's oxygen; it needs
no MLP and it is the arm the energy has to beat. The RANDOM control is
`e_int_permuted_within_ligand`, the same energies shuffled among the sites of the
same ligand at seed 20260910, which preserves each ligand's distribution and tie
structure exactly and destroys only the pairing with a site. Both were named in
context.toml before any held-out energy existed.

DECLARED REFUSALS, FIXED BEFORE THE DATA. A ligand contributes rows only if at
least `--min-sites-pooled` of its sites carry an energy. Below that it is a row in
the quarantine table with its count and its reason, not a silent absence. The
threshold is a property of the design and not of the result, which is why it is
an argument with a default written down rather than a number chosen once the
ligands were sorted.

WHY THERE IS A SEPARATE no_persistent TABLE. Twenty-six of the 33 sites sit at a
median residence of 1 to 5 frames and two sit at 494 and 699, so a rank
correlation over sites is close to a test of whether HS009 and HS004 hold the two
lowest energies. Removing them requires recomputing every within-ligand rank, the
residuals and the permutation on what is left, because a rank residual computed
with the two extremes present and then filtered still carries them. A filtered
column would answer a question nobody asked.

UNITS. `mean_e_int_kcal` kcal/mol, one number per (ligand, site).
`median_residence_frames` in FRAMES, not time: the frame interval is not recorded
in these arrays. `mean_occupancy`, `bridge_fraction`, `n_distinct_waters` and
every rank residual are dimensionless. `burial_*A` is a count of atoms.

COST. Under a second, CPU. Everything expensive already happened.
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_heldout import (PERM_SEED, permute_within_group,  # noqa: E402
                           within_group_rank_residual)

#: The dynamics columns, and how each is pooled over a ligand's replicates. The
#: choice mirrors `network_dynamics.py` exactly so a held-out number and the
#: pooled description are comparable by construction rather than by hope.
DYN = {
    "mean_occupancy": ("occupancy", "mean"),
    "exchanges_per_1000_frames": ("exchanges_per_1000_frames", "mean"),
    "n_distinct_waters": ("n_distinct_waters", "mean"),
    "median_residence_frames": ("median_residence_frames", "median"),
    "p90_residence_frames": ("p90_residence_frames", "median"),
    "bridge_fraction": ("bridge_fraction", "mean"),
}


def _write(path, rows, burial_col, say):
    """Write one table, with the permutation and the rank residuals computed ON IT.

    Recomputed per table rather than computed once and filtered: the residuals
    and the ranks are within-ligand quantities, so a table with sites removed has
    different ones, and reusing the parent table's columns would describe a
    population this file does not contain.
    """
    if not rows:
        say(f"  REFUSED to write {path}: no rows")
        return None
    ligs = [r["ligand"] for r in rows]
    e = [r["mean_e_int_kcal"] for r in rows]
    b = [r[burial_col] for r in rows]
    res = [r["median_residence_frames"] for r in rows]
    perm = permute_within_group(e, ligs, seed=PERM_SEED)
    rr_e = within_group_rank_residual(e, b, ligs)
    rr_r = within_group_rank_residual(res, b, ligs)
    rr_p = within_group_rank_residual(perm, b, ligs)
    for r, p_, a_, b_, c_ in zip(rows, perm, rr_e, rr_r, rr_p):
        r["e_int_permuted_within_ligand"] = round(float(p_), 4)
        r["rank_resid_energy_given_burial"] = round(float(a_), 6)
        r["rank_resid_residence_given_burial"] = round(float(b_), 6)
        r["rank_resid_permuted_given_burial"] = round(float(c_), 6)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    say(f"  wrote {path}: {len(rows)} rows over {len(set(ligs))} ligands, "
        f"{len({r['site_id'] for r in rows})} sites")
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--features", required=True)
    ap.add_argument("--runs", required=True, help="per-run dynamics long table")
    ap.add_argument("--exclude", default="x6738a",
                    help="the ligand the description was written on, held out of "
                         "the predictive test")
    ap.add_argument("--persistent", nargs="+", default=["HS009", "HS004"],
                    help="the sites that hold one water for hundreds of frames")
    ap.add_argument("--burial-col", default="burial_5A")
    ap.add_argument("--min-sites-pooled", type=int, default=6)
    ap.add_argument("--out-all", required=True)
    ap.add_argument("--out-heldout", required=True)
    ap.add_argument("--out-nopersist", required=True)
    ap.add_argument("--out-quarantine", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []

    def say(s):
        print(s, flush=True)
        lines.append(s)

    feat = list(csv.DictReader(open(a.features)))
    runs = list(csv.DictReader(open(a.runs)))
    say(f"{len(feat)} site-replicate rows with burial; {len(runs)} with dynamics")

    burial_cols = [c for c in feat[0] if c.startswith("burial_")]
    if a.burial_col not in burial_cols:
        say(f"REFUSED: --burial-col {a.burial_col} not among {burial_cols}")
        return 2

    # per-ligand dynamics, pooled over that ligand's replicates only
    dyn_runs = defaultdict(list)
    for r in runs:
        dyn_runs[(r["ligand"], r["site_id"])].append(r)
    dyn = {}
    for key, rr in dyn_runs.items():
        out = {"n_dyn_replicates": len(rr)}
        for name, (src, how) in DYN.items():
            v = np.array([float(x[src]) for x in rr], float)
            v = v[np.isfinite(v)]
            if not len(v):
                out[name] = float("nan")
            else:
                out[name] = float(np.mean(v)) if how == "mean" else float(np.median(v))
        dyn[key] = out

    # energies and burial, aggregated over the replicates that carry BOTH
    scored = defaultdict(list)
    prepared = defaultdict(list)
    for r in feat:
        prepared[(r["ligand"], r["site_id"])].append(r)
        if r["energy_failed"] == "False" and r["e_int_kcal"] != "":
            scored[(r["ligand"], r["site_id"])].append(r)

    quarantine, rows = [], []
    for (lig, sid), rr in sorted(scored.items()):
        d = dyn.get((lig, sid))
        if d is None:
            quarantine.append({"ligand": lig, "site_id": sid, "stage": "join",
                               "n_rows": len(rr),
                               "reason": "scored but no dynamics for this "
                                         "ligand and site"})
            continue
        e = np.array([float(x["e_int_kcal"]) for x in rr], float)
        row = {"ligand": lig, "site_id": sid, "n_reps_scored": len(rr),
               "n_reps_prepared": len(prepared[(lig, sid)]),
               "mean_e_int_kcal": round(float(e.mean()), 4),
               "sd_e_int_kcal": (round(float(e.std(ddof=1)), 4)
                                 if len(e) > 1 else "")}
        # MATCHED TO THE ENERGY, not to every prepared replicate.
        for c in burial_cols:
            row[c] = round(float(np.mean([float(x[c]) for x in rr])), 3)
        row["d_water_to_ligand_A"] = round(
            float(np.mean([float(x["d_water_to_ligand_A"]) for x in rr])), 3)
        row["n_dyn_replicates"] = d["n_dyn_replicates"]
        for name in DYN:
            row[name] = round(float(d[name]), 6)
        row["is_persistent_site"] = int(sid in set(a.persistent))
        row["is_structural_this_ligand"] = int(d["n_distinct_waters"] < 5)
        rows.append(row)

    # DECLARED REFUSAL. A ligand too thin to carry a within-ligand rank is a row
    # in the quarantine table with its count, never a silent absence.
    per_lig = defaultdict(list)
    for r in rows:
        per_lig[r["ligand"]].append(r)
    keep = []
    for lig, rr in per_lig.items():
        if len(rr) < a.min_sites_pooled:
            quarantine.append({"ligand": lig, "site_id": "", "stage": "coverage",
                               "n_rows": len(rr),
                               "reason": f"only {len(rr)} sites carry an energy, "
                                         f"below the declared minimum of "
                                         f"{a.min_sites_pooled}"})
            continue
        keep.extend(rr)
    for r in keep:
        r["n_sites_this_ligand"] = len(per_lig[r["ligand"]])

    ligs_all = sorted({r["ligand"] for r in keep})
    say(f"\n  {len(keep)} (ligand, site) rows over {len(ligs_all)} ligands "
        f"after the coverage refusal")
    say(f"  sites per ligand: median "
        f"{np.median([len(per_lig[l]) for l in ligs_all]):.0f}, "
        f"range {min(len(per_lig[l]) for l in ligs_all)} to "
        f"{max(len(per_lig[l]) for l in ligs_all)}")
    say(f"  replicates behind one energy: median "
        f"{np.median([r['n_reps_scored'] for r in keep]):.0f}, "
        f"1 replicate in {sum(1 for r in keep if r['n_reps_scored'] == 1)} of "
        f"{len(keep)} rows")

    def clone(rr):
        return [OrderedDict(r) for r in rr]

    say("\n  ALL 32 (the description's ligand included, for comparison only):")
    _write(a.out_all, clone(keep), a.burial_col, say)

    held = [r for r in keep if r["ligand"] != a.exclude]
    say(f"\n  HELD OUT ({a.exclude} removed, which is the predictive test):")
    if a.exclude not in ligs_all:
        say(f"    NOTE: {a.exclude} is not in the table, so nothing was removed")
    _write(a.out_heldout, clone(held), a.burial_col, say)

    nop = [r for r in held if not r["is_persistent_site"]]
    say(f"\n  HELD OUT WITHOUT {', '.join(a.persistent)} "
        f"(the near-degenerate residence test):")
    _write(a.out_nopersist, clone(nop), a.burial_col, say)

    with open(a.out_quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand", "site_id", "stage",
                                           "n_rows", "reason"])
        w.writeheader()
        w.writerows(quarantine)
    say(f"\n  quarantined at this stage: {len(quarantine)} -> {a.out_quarantine}")
    for q in quarantine[:12]:
        say(f"    {q['ligand']} {q['site_id']} [{q['stage']}] {q['reason']}")

    # The near-degeneracy, stated as a number rather than left to be discovered.
    res = [r["median_residence_frames"] for r in held]
    say(f"\n  residence over the held-out rows: median {np.median(res):.1f} frames, "
        f"{sum(1 for v in res if v <= 5)} of {len(res)} at 5 frames or fewer, "
        f"max {max(res):.0f}")
    for sid in a.persistent:
        v = [r["median_residence_frames"] for r in held if r["site_id"] == sid]
        say(f"  {sid}: present for {len(v)} held-out ligands, residence median "
            f"{np.median(v) if v else float('nan'):.0f} frames")
    say("wrote all three tables")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
