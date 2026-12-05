"""Is the route-to-route sign flip set membership or invented hydrogen geometry?

THE QUESTION, and what answers it either way. `data/pairs_wetdry.csv` records
the paired water term changing sign with the preparation route: Neu5Gc -14.73
kcal/mol under pdb2pqr and +29.36 under pdbfixer at 25 and 27 waters, KDN -19.94
and -6.06, only SLB agreeing. Either the two routes score different ATOMS
(candidate A) or the same atoms in different POSITIONS (candidate B). Both
routes invent the hydrogens of every crystal water, which are deposited as
oxygen only. `mechanism_build.py` matched the two routes atom for atom, so this
splits the observed swing exactly:

    swing_total = E_WL(route B) - E_WL(route A)
                = swing_set + swing_geometry
    swing_geometry = geo_waterH + geo_pocket

with `swing_geometry` measured on IDENTICAL heavy atoms and `geo_waterH` on
identical heavy atoms and identical water oxygens, differing only in where the
invented water hydrogens point.

THE UNIT, and what this design can resolve. Seven structures by two potentials
is fourteen conditions and the independent unit is the STRUCTURE, n = 7. Seven
units cannot carry a useful bootstrap: any interval here will be most of a
correlation wide, and it is reported anyway because an interval containing zero
is unresolved rather than absent. The design that resolves at n = 7 is the sign
test, computed here and reported beside every interval. `claimcheck.relate`
computes correlations between two columns of one file and nothing else, so the
sign test is not expressible as a registered claim and is stated here instead.

CONTROLS. STANDARD, the water count difference between routes, which the earlier
account claims contributes exactly zero; it is registered as a claim and read
here. RANDOM, a count-matched deletion: the same number of waters dropped from
the larger route's set at random over eight draws, so the effect of dropping the
waters the other route happens to lack can be read against the envelope of
dropping an arbitrary same-sized subset. REPRODUCIBILITY, the two conditions
that recompute the earlier `data/wetdry` numbers, which were produced outside
Snakemake and carry no recipe.

Three numbers are reported: a p value, an interval with its resampling unit
named, and R squared. Everything else is in the tables.
"""
from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanism_stats import (CONDITIONS, bootstrap_ci, decompose, envelope,
                             pearson, r_squared, sign_test, spearman)

LIGAND = {"6H76": "SLB", "6H75": "SLB", "2XA5": "SLB",
          "2WYK": "NGE", "2WX9": "NGE", "2V4C": "KDN", "2WYP": "KDN"}
#: WT structure -> A11N structure, on the same ligand and collection temperature.
PAIRS = {"SLB": ("6H76", "6H75"), "NGE": ("2WYK", "2WX9"), "KDN": ("2V4C", "2WYP")}


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def f(v):
    return float(v) if v not in ("", None) else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--contacts", required=True)
    ap.add_argument("--protonation", nargs="+", required=True)
    ap.add_argument("--wetdry", nargs="+", required=True,
                    help="the earlier per-cell files, for the reproducibility "
                         "control. They were produced outside Snakemake.")
    ap.add_argument("--tests", required=True,
                    help="the fixture report. Its presence is what permits a "
                         "number to be written.")
    ap.add_argument("--out-mechanism", required=True)
    ap.add_argument("--out-method", required=True)
    ap.add_argument("--out-random", required=True)
    ap.add_argument("--out-route-contacts", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines: list[str] = []

    def say(s=""):
        print(s, flush=True); lines.append(s)

    say(f"fixtures: {Path(a.tests).read_text().strip().splitlines()[0]}")

    cells = rows(a.cells)
    by = defaultdict(dict)
    for r in cells:
        by[(r["pdb"], r["method"])][r["condition"]] = f(r["e_wl_kcal"])
    contacts = {(r["pdb"], r["protonation"]): r for r in rows(a.contacts)}

    # ---- the decomposition, one row per structure and potential -------------
    mech = []
    for (pdb, method), e in sorted(by.items()):
        have = [c for c in CONDITIONS if e.get(c) is not None]
        if len(have) < len(CONDITIONS):
            say(f"  QUARANTINED {pdb} {method}: missing "
                f"{sorted(set(CONDITIONS) - set(have))}")
            continue
        d = decompose({c: e[c] for c in CONDITIONS})
        ca = contacts[(pdb, "pdb2pqr")]
        cb = contacts[(pdb, "pdbfixer")]
        d |= {
            "pdb": pdb, "method": method, "ligand": LIGAND[pdb],
            "res11": ca["res11"],
            "n_waters_a": int(ca["n_waters"]), "n_waters_b": int(cb["n_waters"]),
            "d_n_waters": int(cb["n_waters"]) - int(ca["n_waters"]),
            "n_pocket_a": int(ca["n_pocket_atoms"]),
            "n_pocket_b": int(cb["n_pocket_atoms"]),
            "d_n_pocket": int(cb["n_pocket_atoms"]) - int(ca["n_pocket_atoms"]),
            "abs_swing_total": abs(d["swing_total"]),
            "abs_swing_set": abs(d["swing_set"]),
            "abs_swing_geometry": abs(d["swing_geometry"]),
            "abs_geo_waterH": abs(d["geo_waterH"]),
            "geometry_share": (abs(d["swing_geometry"])
                               / max(abs(d["swing_geometry"]) + abs(d["swing_set"]), 1e-12)),
        }
        mech.append(d)

    order = ["pdb", "method", "ligand", "res11", "e_wl_route_a", "e_wl_route_b",
             "e_wl_iso_a", "e_wl_iso_b", "swing_total", "swing_set",
             "swing_geometry", "geo_waterH", "geo_pocket", "geo_waterH_alt",
             "geo_pocket_alt", "geo_interaction", "set_waters_a", "set_waters_b",
             "set_pocket_a", "set_pocket_b", "residual", "abs_swing_total",
             "abs_swing_set", "abs_swing_geometry", "abs_geo_waterH",
             "geometry_share", "n_waters_a", "n_waters_b", "d_n_waters",
             "n_pocket_a", "n_pocket_b", "d_n_pocket"]
    with open(a.out_mechanism, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=order)
        w.writeheader()
        for d in mech:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v)
                        for k, v in d.items() if k in order})
    say(f"wrote {a.out_mechanism}: {len(mech)} rows over "
        f"{len({d['pdb'] for d in mech})} structures")

    worst = max(abs(d["residual"]) for d in mech)
    say(f"  additivity residual, which is zero by construction: max {worst:.2e} kcal/mol")

    # ---- the per-structure table, which is the result ----------------------
    say()
    say("E_WL in kcal/mol, positive meaning the ligand-water interaction in the "
        "protein field is net repulsive. `swing` is pdbfixer minus pdb2pqr.")
    say(f"{'pdb':6s} {'lig':4s} {'r11':4s} {'method':9s} "
        f"{'route_a':>9s} {'route_b':>9s} {'swing':>9s} "
        f"{'set':>9s} {'geometry':>9s} {'waterH':>9s} {'pocketH':>9s} {'dn_wat':>7s}")
    for d in sorted(mech, key=lambda r: (r["ligand"], r["pdb"], r["method"])):
        say(f"{d['pdb']:6s} {d['ligand']:4s} {d['res11']:4s} {d['method']:9s} "
            f"{d['e_wl_route_a']:+9.2f} {d['e_wl_route_b']:+9.2f} "
            f"{d['swing_total']:+9.2f} {d['swing_set']:+9.2f} "
            f"{d['swing_geometry']:+9.2f} {d['geo_waterH']:+9.2f} "
            f"{d['geo_pocket']:+9.2f} {d['d_n_waters']:+7d}")

    # ---- THE FINDING: sign test, interval, R squared ------------------------
    say()
    n = len(mech)
    k_geo = sum(1 for d in mech if d["abs_swing_geometry"] > d["abs_swing_set"])
    k_wat = sum(1 for d in mech if d["abs_geo_waterH"] > d["abs_swing_set"])
    say(f"SIGN TEST over {n} conditions ({len({d['pdb'] for d in mech})} structures "
        f"x {len({d['method'] for d in mech})} potentials), which is the design "
        f"that resolves at this cohort size:")
    say(f"  geometry on matched atoms exceeds set membership in {k_geo} of {n}, "
        f"p = {sign_test(k_geo, n):.5f}")
    say(f"  the invented WATER HYDROGENS alone exceed set membership in "
        f"{k_wat} of {n}, p = {sign_test(k_wat, n):.5f}")

    xs = [d["swing_total"] for d in mech]
    gs = [d["swing_geometry"] for d in mech]
    ss = [d["swing_set"] for d in mech]
    ws = [d["geo_waterH"] for d in mech]
    cl = [d["pdb"] for d in mech]
    for label, ys in (("geometry", gs), ("set membership", ss),
                      ("water hydrogens alone", ws)):
        ci = bootstrap_ci(xs, ys, cl, estimate=pearson)
        r, r2 = pearson(xs, ys), r_squared(xs, ys)
        say(f"  swing_total against {label}: "
            + (f"r = {r:+.4f}, R2 = {r2:.4f}, " if r is not None
               else "a constant column, so no correlation, ")
            + "95% CI "
            + (f"[{ci[0]:+.4f}, {ci[1]:+.4f}] over {ci[2]} structures"
               if ci else "not estimable"))
    share = [d["geometry_share"] for d in mech]
    say(f"  share of |swing| carried by geometry: median {statistics.median(share):.3f}, "
        f"range {min(share):.3f} to {max(share):.3f}")

    # ---- STANDARD control: the water count difference ----------------------
    say()
    dn = [float(d["d_n_waters"]) for d in mech]
    ci = bootstrap_ci(dn, xs, cl, estimate=spearman)
    rho, r2 = spearman(dn, xs), r_squared(dn, xs)
    say("STANDARD control, the water count difference. The earlier account "
        "claims it contributes exactly zero.")
    say("  d_n_waters against swing_total: "
        + (f"rho = {rho:+.4f}, " if rho is not None
           else "the count difference is constant, so no correlation, ")
        + (f"R2 = {r2:.4f}, " if r2 is not None else "")
        + "95% CI "
        + (f"[{ci[0]:+.4f}, {ci[1]:+.4f}] over {ci[2]} structures"
           if ci else "not estimable"))
    eq = [d for d in mech if d["d_n_waters"] == 0]
    if eq:
        say(f"  conditions with IDENTICAL water counts either side: {len(eq)}; "
            f"|swing| there = "
            + ", ".join(f"{d['pdb']}/{d['method']} {abs(d['swing_total']):.1f}"
                        for d in eq))

    # ---- RANDOM control: count-matched deletion ----------------------------
    say()
    say("RANDOM control, count-matched deletion: the same number of waters "
        "dropped from pdbfixer's set at random, against dropping the ones "
        "pdb2pqr actually lacks.")
    rand_rows = []
    for (pdb, method), e in sorted(by.items()):
        draws = [v for c, v in e.items() if "rand" in c and v is not None]
        if not draws or e.get("B_full|wB_full") is None or e.get("B_full|wB_iso") is None:
            continue
        obs = e["B_full|wB_iso"]
        env = envelope(obs, draws)
        rand_rows.append({
            "pdb": pdb, "method": method,
            "e_wl_b_full": round(e["B_full|wB_full"], 4),
            "e_wl_b_iso_waters": round(obs, 4),
            "observed_drop_effect": round(e["B_full|wB_full"] - obs, 4),
            "n_draws": env["n_draws"],
            "random_lo": round(env["lo"], 4), "random_hi": round(env["hi"], 4),
            "inside_random_envelope": env["inside"],
            "p_two_sided": round(env["p_two_sided"], 4),
        })
        say(f"  {pdb} {method}: dropping the waters pdb2pqr lacks gives "
            f"E_WL {obs:+.2f}; {env['n_draws']} random same-sized deletions span "
            f"{env['lo']:+.2f} to {env['hi']:+.2f} kcal/mol; observed "
            f"{'INSIDE' if env['inside'] else 'OUTSIDE'} the envelope "
            f"(p = {env['p_two_sided']:.3f})")
    with open(a.out_random, "w", newline="") as fh:
        if rand_rows:
            w = csv.DictWriter(fh, fieldnames=list(rand_rows[0]))
            w.writeheader(); w.writerows(rand_rows)
        else:
            fh.write("pdb,method,e_wl_b_full,e_wl_b_iso_waters,observed_drop_effect,"
                     "n_draws,random_lo,random_hi,inside_random_envelope,p_two_sided\n")
    inside = sum(1 for r in rand_rows if r["inside_random_envelope"])
    say(f"  {inside} of {len(rand_rows)} observed drops lie inside their own "
        f"random envelope, so the identity of the dropped waters is "
        f"{'arbitrary' if inside == len(rand_rows) else 'not always arbitrary'}")
    say(f"wrote {a.out_random}: {len(rand_rows)} rows")

    # ---- method control: do the two potentials agree about the swing? ------
    say()
    meth = defaultdict(dict)
    for d in mech:
        meth[d["pdb"]][d["method"]] = d
    mrows = []
    for pdb, m in sorted(meth.items()):
        if "uma" in m and "mace_off" in m:
            mrows.append({
                "pdb": pdb, "ligand": LIGAND[pdb],
                "swing_uma": round(m["uma"]["swing_total"], 4),
                "swing_mace_off": round(m["mace_off"]["swing_total"], 4),
                "geometry_uma": round(m["uma"]["swing_geometry"], 4),
                "geometry_mace_off": round(m["mace_off"]["swing_geometry"], 4),
                "waterH_uma": round(m["uma"]["geo_waterH"], 4),
                "waterH_mace_off": round(m["mace_off"]["geo_waterH"], 4),
            })
    with open(a.out_method, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mrows[0])); w.writeheader(); w.writerows(mrows)
    u = [r["swing_uma"] for r in mrows]
    v = [r["swing_mace_off"] for r in mrows]
    rho, r, r2 = spearman(u, v), pearson(u, v), r_squared(u, v)
    say("METHOD control, two independent potentials on the same geometries: "
        + (f"rho(swing_uma, swing_mace_off) = {rho:+.4f}, r = {r:+.4f}, "
           f"R2 = {r2:.4f} " if rho is not None else "no correlation estimable ")
        + f"over {len(mrows)} structures; same sign in "
        + f"{sum(1 for x, y in zip(u, v) if x * y > 0)} of {len(mrows)}")
    say(f"wrote {a.out_method}: {len(mrows)} rows")

    # ---- REPRODUCIBILITY control against the unrecorded earlier run --------
    say()
    prev = {}
    for p in a.wetdry:
        for r in rows(p):
            prev[(r["pdb"], r["protonation"], r["method"])] = float(r["e_wl_kcal"])
    say("REPRODUCIBILITY against `data/wetdry/*.csv`, which was produced OUTSIDE "
        "Snakemake and carries no metadata record. Conditions 1 and 2 recompute it.")
    diffs = []
    for d in mech:
        for route, cond in (("pdb2pqr", "e_wl_route_a"), ("pdbfixer", "e_wl_route_b")):
            k = (d["pdb"], route, d["method"])
            if k in prev:
                diffs.append((k, prev[k], d[cond], d[cond] - prev[k]))
    big = [x for x in diffs if abs(x[3]) > 0.01]
    say(f"  {len(diffs)} conditions compared, {len(big)} differ by more than "
        f"0.01 kcal/mol; max |difference| "
        f"{max((abs(x[3]) for x in diffs), default=0.0):.4f} kcal/mol")
    for k, old, new, dd in sorted(big, key=lambda x: -abs(x[3]))[:8]:
        say(f"    {k[0]} {k[1]:9s} {k[2]:9s}  earlier {old:+10.3f}  "
            f"now {new:+10.3f}  difference {dd:+10.3f}")

    # ---- one row per structure, route and potential ------------------------
    # The contact geometry is a property of the structure and route; E_WL is a
    # property of all three. Joining them here is what lets a registered claim
    # ask whether the energy reads the INVENTED hydrogen geometry, since
    # `claimcheck.relate` correlates two columns of ONE file and nothing else.
    rc = []
    for d in mech:
        for route, col in (("pdb2pqr", "e_wl_route_a"), ("pdbfixer", "e_wl_route_b")):
            c = contacts[(d["pdb"], route)]
            rc.append({
                "pdb": d["pdb"], "protonation": route, "method": d["method"],
                "ligand": d["ligand"], "res11": d["res11"],
                "e_wl_kcal": round(d[col], 4),
                "abs_e_wl_kcal": round(abs(d[col]), 4),
                "n_waters": int(c["n_waters"]),
                "n_pocket_atoms": int(c["n_pocket_atoms"]),
                "n_pocket_h": int(c["n_pocket_h"]),
                "min_wO_ligheavy_A": float(c["min_wO_ligheavy_A"]),
                "min_wany_ligany_A": float(c["min_wany_ligany_A"]),
                "min_wH_ligany_A": float(c["min_wH_ligany_A"]),
                "min_wH_pocket_A": float(c["min_wH_pocket_A"]),
                "min_pocketH_ligany_A": float(c["min_pocketH_ligany_A"]),
                "n_wH_lig_below_1p8A": int(c["n_wH_lig_below_1p8A"]),
            })
    with open(a.out_route_contacts, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rc[0])); w.writeheader(); w.writerows(rc)
    say()
    say(f"wrote {a.out_route_contacts}: {len(rc)} rows over "
        f"{len({r['pdb'] for r in rc})} structures")
    d_wh = [r["min_wH_ligany_A"] for r in rc]
    e_wh = [r["e_wl_kcal"] for r in rc]
    cl_wh = [r["pdb"] for r in rc]
    ci = bootstrap_ci(d_wh, e_wh, cl_wh, estimate=spearman)
    rho, r2 = spearman(d_wh, e_wh), r_squared(d_wh, e_wh)
    say("  does E_WL read the invented hydrogen geometry? "
        + (f"rho(min_wH_to_ligand, E_WL) = {rho:+.4f}, R2 = {r2:.4f}, "
           if rho is not None else "no correlation estimable, ")
        + "95% CI "
        + (f"[{ci[0]:+.4f}, {ci[1]:+.4f}] over {ci[2]} structures"
           if ci else "not estimable"))

    # ---- contact geometry, the cheap half ----------------------------------
    say()
    say("CONTACT GEOMETRY, in angstrom. `wO` is the crystal oxygen, `wH` the "
        "INVENTED hydrogens, which no deposition contains.")
    say(f"{'pdb':6s} {'route':9s} {'nwat':>5s} {'pocket':>7s} {'pockH':>6s} "
        f"{'wO-ligheavy':>12s} {'wany-ligany':>12s} {'wH-lig':>8s} "
        f"{'wH<1.8':>7s} {'wH-pocket':>10s} {'pockH-lig':>10s}")
    for (pdb, route), r in sorted(contacts.items()):
        say(f"{pdb:6s} {route:9s} {r['n_waters']:>5s} {r['n_pocket_atoms']:>7s} "
            f"{r['n_pocket_h']:>6s} {float(r['min_wO_ligheavy_A']):>12.3f} "
            f"{float(r['min_wany_ligany_A']):>12.3f} "
            f"{float(r['min_wH_ligany_A']):>8.3f} {r['n_wH_lig_below_1p8A']:>7s} "
            f"{float(r['min_wH_pocket_A']):>10.3f} "
            f"{float(r['min_pocketH_ligany_A']):>10.3f}")

    # ---- the invented contact, counted rather than read off the table ------
    say()
    pairs_h = []
    for pdb in sorted({r["pdb"] for r in rc}):
        pairs_h.append((pdb,
                        float(contacts[(pdb, "pdb2pqr")]["min_wH_ligany_A"]),
                        float(contacts[(pdb, "pdbfixer")]["min_wH_ligany_A"])))
    k_closer = sum(1 for _, qa, qb in pairs_h if qb < qa)
    say(f"INVENTED CONTACTS. pdbfixer puts an invented water hydrogen CLOSER to "
        f"the ligand than pdb2pqr does in {k_closer} of {len(pairs_h)} "
        f"structures, p = {sign_test(k_closer, len(pairs_h)):.5f} by sign test.")
    say(f"  pdb2pqr range {min(q for _, q, _ in pairs_h):.3f} to "
        f"{max(q for _, q, _ in pairs_h):.3f} A; pdbfixer "
        f"{min(q for _, _, q in pairs_h):.3f} to "
        f"{max(q for _, _, q in pairs_h):.3f} A. An O-H bond is 0.96 A.")
    say(f"  pdbfixer values below 0.96 A, shorter than a covalent O-H bond: "
        f"{sum(1 for _, _, q in pairs_h if q < 0.96)} of {len(pairs_h)}")
    thru_h = sum(1 for r in rc
                 if abs(r["min_wany_ligany_A"] - r["min_wH_ligany_A"]) < 1e-6)
    say(f"  conditions whose CLOSEST water-to-ligand contact runs through an "
        f"invented hydrogen rather than the crystal oxygen: {thru_h} of {len(rc)}")
    k_wo = sum(1 for pdb in sorted({r["pdb"] for r in rc})
               if abs(float(contacts[(pdb, "pdb2pqr")]["min_wO_ligheavy_A"])
                      - float(contacts[(pdb, "pdbfixer")]["min_wO_ligheavy_A"])) < 1e-6)
    say(f"  structures where the two routes' crystal water OXYGEN geometry is "
        f"identical: {k_wo} of {len(pairs_h)}")
    k_pl = sum(1 for r in rc if r["min_pocketH_ligany_A"] < 0.96)
    say(f"  conditions where a POCKET hydrogen sits closer than 0.96 A to a "
        f"ligand atom, the ligand's own hydrogens being added by RDKit with no "
        f"awareness of the protein: {k_pl} of {len(rc)}")

    # ---- the identical-hydrogen-count statement, resolved -------------------
    say()
    say("WHOLE PROTEIN against POCKET. The routes place the same NUMBER of "
        "hydrogens and put them in different PLACES, and the 6.0 A pocket cutoff "
        "in `prepare_siap.py` is applied to every atom including those "
        "hydrogens, so a different hydrogen position moves a whole residue in or "
        "out of the pocket.")
    say(f"{'pdb':6s} {'res':>5s} {'H(fixer)':>9s} {'H(pqr)':>8s} {'dH_res':>7s} "
        f"{'HIS':>4s} {'HIS_diff':>9s} {'pocket_pqr':>11s} {'pocket_fixer':>13s} "
        f"{'d_pocket':>9s} {'d_waters':>9s}")
    for p in sorted(a.protonation):
        rr = rows(p)
        pdb = rr[0]["pdb"]
        hf = sum(int(r["n_h_pdbfixer"]) for r in rr)
        hq = sum(int(r["n_h_pdb2pqr"]) for r in rr)
        dh = sum(1 for r in rr if int(r["delta_h"]) != 0)
        his = [r for r in rr if r["his_pdb2pqr"]]
        hd = sum(1 for r in his if r["his_pdbfixer"] != r["his_pdb2pqr"])
        ca, cb = contacts[(pdb, "pdb2pqr")], contacts[(pdb, "pdbfixer")]
        say(f"{pdb:6s} {len(rr):>5d} {hf:>9d} {hq:>8d} {dh:>7d} {len(his):>4d} "
            f"{hd:>9d} {ca['n_pocket_atoms']:>11s} {cb['n_pocket_atoms']:>13s} "
            f"{int(cb['n_pocket_atoms']) - int(ca['n_pocket_atoms']):>+9d} "
            f"{int(cb['n_waters']) - int(ca['n_waters']):>+9d}")

    # ---- what this means for the three matched pairs -----------------------
    say()
    say("THE THREE MATCHED PAIRS. ddg_water is E_WL(WT) - E_WL(A11N), against the "
        "4.4 kcal/mol Darby et al. measured by ITC for SLB.")
    lookup = {(d["pdb"], d["method"]): d for d in mech}
    for lig, (wt, mut) in PAIRS.items():
        for method in sorted({d["method"] for d in mech}):
            if (wt, method) not in lookup or (mut, method) not in lookup:
                continue
            w, m = lookup[(wt, method)], lookup[(mut, method)]
            for route, col in (("pdb2pqr", "e_wl_route_a"), ("pdbfixer", "e_wl_route_b")):
                say(f"  {lig} {method:9s} {route:9s}: "
                    f"ddg_water {w[col] - m[col]:+9.2f} kcal/mol")
            say(f"  {lig} {method:9s} {'iso (matched)':9s}: "
                f"pdb2pqr geometry {w['e_wl_iso_a'] - m['e_wl_iso_a']:+9.2f}, "
                f"pdbfixer geometry {w['e_wl_iso_b'] - m['e_wl_iso_b']:+9.2f}")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
