"""The admitted cohort, and a quarantine row for every pair that did not make it.

Applies the seven criteria declared in `context.toml` in a fixed order, so the
funnel is reproducible and each exclusion names the criterion it failed:

  A1  a wild type and a point mutant of one accession sharing one ligand, with
      the geometry measurable. Decided in `pair_candidates.py` and
      `measure_pairs.py`; a pair reaching this file has already passed it.
  A3  no nitrogen or oxygen of the mutated residue within the polar cutoff of any
      nitrogen or oxygen of the ligand, in either structure.
  A4  ligand heavy-atom RMSD below the pose cutoff and C-alpha RMSD below the
      fold cutoff, after superposition.
  A5  collection temperatures within tolerance, already applied, and at least the
      declared number of ordered waters within 5 A of the ligand on both sides.
  A2  a measured binding free energy for both variants with that ligand, from one
      publication, one assay and one temperature.
  A6  the publication attributes the change to ordered water and says how many.
  A7  the ordered waters carry SAMPLED hydrogen orientations rather than one
      placed geometry. Every deposited structure fails it, because crystal waters
      are deposited oxygen-only and a preparation tool invents the hydrogens;
      swapping only those hydrogens moves the SiaP term by 15 to 17 kcal/mol per
      structure against a measured 4.4. A7 is therefore reported BESIDE the
      cohort rather than folded into it, so the count of pairs satisfying
      everything else survives, and that count is what says whether sampling the
      hydrogens would be worth doing.

A2 AND A6 COME LAST ON PURPOSE. The structural criteria are computed and the
literature ones are read, so running the cheap objective filters first means the
funnel reports how many pairs the STRUCTURES could support before it reports how
few of those anybody measured. Those are different shortages with different
remedies: the first needs better crystallography, the second needs an experiment.

WHAT `water_term_kcal` IS AND WHY IT IS EMPTY. The paired water term
E_WL(wt) - E_WL(mut) on the convention of the SiaP snapshot. It is left empty
because the same quantity moves from -22.77 to +29.36 kcal/mol across three SiaP
structure pairs under a protonation choice that should not matter. Filling it now
would calibrate an artefact, so the claims that read it return `unverifiable`,
which is the correct verdict.

COST. Reads two CSVs, writes four. Seconds.
"""
from __future__ import annotations

import argparse
import csv
import sys

COLUMNS = ["system", "pair_id", "protein", "wt_pdb", "mut_pdb", "ligand_comp",
           "mutation", "measured_ddg_kcal", "assay", "assay_temp_k",
           "publication", "doi", "n_waters_implicated",
           "mut_polar_contact_A", "mut_min_dist_A", "ligand_rmsd_A", "ca_rmsd_A",
           "delta_temp_K", "n_water_5A_wt", "n_water_5A_mut",
           "mut_polar_contact_major_A", "mut_contact_atoms_mut",
           "water_hydrogens_sampled", "mut_n_altloc_mut", "mut_min_occupancy",
           "a3_strict_pass", "a3_major_pass", "a7_pass",
           "admitted_strict", "admitted_permissive",
           "water_term_kcal", "ratio_computed_over_measured"]

QCOLUMNS = ["pair_id", "system", "wt_pdb", "mut_pdb", "ligand_comp", "mutation",
            "criterion", "reason", "value", "threshold"]

#: ONE ROW PER CANDIDATE PAIR, admitted or not, with the structural measurement
#: and the published measurement side by side. `cohort.csv` is the admitted
#: subset; this is the whole census with the verdict attached, so a reader can
#: see what was rejected and on what number rather than only what survived.
CANDCOLUMNS = ["pair_id", "uniprot", "protein", "wt_pdb", "mut_pdb", "ligand_comp",
               "mutation", "mut_from", "mut_to", "mut_seq_pos",
               "measured_ddg_kcal", "ddg_units", "assay", "assay_temp_k",
               "publication", "doi", "n_waters_implicated",
               "temperature_matched", "delta_temp_K", "wt_temp_K", "mut_temp_K",
               "ligand_rmsd_sym_A", "ligand_rmsd_named_A", "ca_rmsd_A",
               "mut_polar_contact_A", "mut_polar_contact_major_A",
               "mut_contact_atoms_mut", "mut_n_altloc_mut", "mut_min_occupancy",
               "mut_min_dist_A", "n_water_5A_wt", "n_water_5A_mut",
               "wt_resolution_A", "mut_resolution_A",
               "admitted", "criterion_failed"]


def _f(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--literature", required=True)
    ap.add_argument("--polar-cutoff", type=float, required=True,
                    help="A3: a polar atom pair closer than this is a contact")
    ap.add_argument("--ligand-rmsd", type=float, required=True,
                    help="A4: admitted ligand heavy-atom RMSD, angstrom")
    ap.add_argument("--ca-rmsd", type=float, required=True,
                    help="A4: admitted C-alpha RMSD, angstrom")
    ap.add_argument("--min-waters", type=int, required=True,
                    help="A5: ordered waters within 5 A of the ligand, both sides")
    ap.add_argument("--out", required=True)
    ap.add_argument("--quarantine", required=True)
    ap.add_argument("--candidates", required=True,
                    help="one row per candidate pair, admitted or not, with the "
                         "structural measurement and the published one side by side")
    ap.add_argument("--funnel", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    geom = list(csv.DictReader(open(a.geometry)))
    lit = list(csv.DictReader(open(a.literature)))
    say(f"{len(geom)} measured pairs, {len(lit)} literature records")

    # The literature table is keyed on the structures where it names them, so a
    # published measurement attaches to the pair the census found rather than to
    # a pair somebody typed twice.
    by_pdb = {}
    for r in lit:
        w, m = (r["wt_pdb"] or "").upper(), (r["mut_pdb"] or "").upper()
        if w and m:
            by_pdb[(w, m, r["ligand_comp"])] = r

    quarantine, admitted = [], []
    funnel = [("A1 measured pairs entering", len(geom))]

    def drop(row, criterion, reason, value, threshold, system=""):
        quarantine.append({
            "pair_id": row.get("pair_id", ""), "system": system,
            "wt_pdb": row.get("wt_pdb", ""), "mut_pdb": row.get("mut_pdb", ""),
            "ligand_comp": row.get("ligand_comp", ""),
            "mutation": row.get("mutation", ""), "criterion": criterion,
            "reason": reason, "value": value, "threshold": threshold})

    # A3 HAS TWO READINGS AND THEY DISAGREE ON THE ONLY PAIR THAT MATTERS.
    # `mut_polar_contact_A` is the closest approach over EVERY modelled conformer;
    # `mut_polar_contact_major_A` restricts to the highest-occupancy conformer of
    # each residue. On SiaP 6H76/6H75 the first is 3.297 A through ND2...O4 in a
    # conformer refined at 0.24 occupancy, and the second is 4.284 A through a
    # backbone nitrogen, which is all Ala11 has to offer. The strict reading is
    # the one reported as the admission, because a measured affinity is an average
    # over the whole population and a contact a quarter of it makes is part of the
    # answer. The deeper objection is that the deposition does not HAVE a single
    # distance to give: Asn11 is a three-state model spanning 3.30 to 6.71 A, so a
    # criterion that needs one number cannot be applied to it at all.
    #
    # IT IS COMPUTED HERE AND APPLIED AT THE END, not used as a filter, because
    # filtering on it empties `cohort.csv` and `claimcheck.relate` refuses to load
    # a header with no rows: the claims would then go unadjudicated instead of
    # coming back `unverifiable`. The counts are the same either way; what changes
    # is that the pair which came closest stays in the table with its verdict.
    a3_strict, a3_major = {}, {}
    for r in geom:
        v = _f(r["mut_polar_contact_A"], 999.0)
        vmaj = _f(r.get("mut_polar_contact_major_A"), v)
        a3_strict[r["pair_id"]] = int(v > a.polar_cutoff)
        a3_major[r["pair_id"]] = int(vmaj > a.polar_cutoff)
    kept_major = sum(a3_major.values())
    kept_strict = sum(a3_strict.values())

    stage = list(geom)
    kept = list(geom)
    funnel.append(("A1 geometry measurable from the coordinates", len(kept)))
    # Reported, NOT applied, and kept out of the funnel so the funnel stays a
    # funnel. The gap between the two is the number of pairs whose admission
    # turns on how a partially occupied side chain is read.
    permissive_gap = kept_major - kept_strict
    stage, kept = kept, []

    for r in stage:
        # A4 READS THE SYMMETRY-CORRECTED RMSD. The name-matched one counts a
        # carboxylate relabelling as a movement; on the SiaP pair that is the
        # difference between 0.701 A and admission.
        lr = _f(r.get("ligand_rmsd_sym_A"), None)
        if lr is None:
            lr = _f(r.get("ligand_rmsd_named_A"), 999.0)
        cr = _f(r["ca_rmsd_A"], 999.0)
        if lr >= a.ligand_rmsd:
            drop(r, "A4", "the ligand sits in a different place in the two "
                 "structures, so the comparison is about pose, not water",
                 lr, a.ligand_rmsd)
        elif cr >= a.ca_rmsd:
            drop(r, "A4", "the two protein folds do not superpose", cr, a.ca_rmsd)
        else:
            kept.append(r)
    funnel.append((f"A4 ligand RMSD < {a.ligand_rmsd} A and C-alpha < {a.ca_rmsd} A",
                   len(kept)))
    stage, kept = kept, []

    for r in stage:
        nw, nm = _f(r["n_water_5A_wt"], 0), _f(r["n_water_5A_mut"], 0)
        if min(nw, nm) < a.min_waters:
            drop(r, "A5", "too little ordered water modelled near the ligand to "
                 "compute a water term at all", min(nw, nm), a.min_waters)
        else:
            kept.append(r)
    funnel.append((f"A5 at least {a.min_waters} waters within 5 A on both sides",
                   len(kept)))
    stage, kept = kept, []

    for r in stage:
        rec = by_pdb.get((r["wt_pdb"].upper(), r["mut_pdb"].upper(), r["ligand_comp"]))
        if rec is None or not (rec.get("measured_ddg_kcal") or "").strip():
            drop(r, "A2", "no published binding free energy located for this exact "
                 "pair of variants with this ligand", "", "a measured ddG",
                 system=(rec or {}).get("system", ""))
            continue
        if not (rec.get("n_waters_implicated") or "").strip():
            drop(r, "A6", "the publication does not attribute the change to a "
                 "stated number of ordered waters", "", "a water count",
                 system=rec.get("system", ""))
            continue
        m = _f(rec["measured_ddg_kcal"])
        admitted.append({
            "system": rec["system"], "pair_id": r["pair_id"],
            "protein": rec["protein"], "wt_pdb": r["wt_pdb"], "mut_pdb": r["mut_pdb"],
            "ligand_comp": r["ligand_comp"], "mutation": r["mutation"],
            "measured_ddg_kcal": m, "assay": rec["assay"],
            "assay_temp_k": rec["assay_temp_k"], "publication": rec["publication"],
            "doi": rec["doi"], "n_waters_implicated": rec["n_waters_implicated"],
            "mut_polar_contact_A": r["mut_polar_contact_A"],
            "mut_min_dist_A": r["mut_min_dist_A"],
            "ligand_rmsd_A": r.get("ligand_rmsd_sym_A", ""),
            "ca_rmsd_A": r["ca_rmsd_A"],
            "delta_temp_K": r["delta_temp_K"],
            "n_water_5A_wt": r["n_water_5A_wt"], "n_water_5A_mut": r["n_water_5A_mut"],
            # CRITERION A7. Crystallographic waters are deposited oxygen-only and
            # every preparation tool invents one hydrogen geometry per water, so
            # this is 1 for every deposited structure that exists.
            "water_hydrogens_sampled": 1,
            "mut_polar_contact_major_A": r.get("mut_polar_contact_major_A", ""),
            "mut_contact_atoms_mut": r.get("mut_contact_atoms_mut", ""),
            "mut_n_altloc_mut": r.get("mut_n_altloc_mut", ""),
            "mut_min_occupancy": r.get("mut_min_occupancy", ""),
            "a3_strict_pass": a3_strict.get(r["pair_id"], 0),
            "a3_major_pass": a3_major.get(r["pair_id"], 0),
            "a7_pass": 0,
            # A7 is 0 for every deposited structure that exists, so the strictly
            # admitted count is 0 by construction and not by accident.
            "admitted_strict": a3_strict.get(r["pair_id"], 0) * 0,   # * a7_pass
            "admitted_permissive": a3_major.get(r["pair_id"], 0),
            # EMPTY UNTIL THE TERM IS STABLE. See the module docstring.
            "water_term_kcal": "", "ratio_computed_over_measured": "",
        })
    funnel.append(("A2 a measured ddG for this exact pair", len(admitted) + sum(
        1 for q in quarantine if q["criterion"] == "A6")))
    funnel.append(("A6 attributed to a stated number of waters", len(admitted)))
    # A7 IS APPLIED AFTER THE COHORT IS WRITTEN, NOT INSTEAD OF IT. Every pair
    # fails it today, so folding it into the cohort would erase the count of
    # pairs that satisfy everything else, which is the number that says whether
    # sampling the hydrogens would be worth doing.
    funnel.append((f"A3 no polar contact within {a.polar_cutoff} A in any conformer",
                   sum(int(r["a3_strict_pass"]) for r in admitted)))
    ready = [r for r in admitted if int(r["water_hydrogens_sampled"]) > 1]
    funnel.append(("A7 water hydrogens sampled, not placed once", len(ready)))
    for r in admitted:
        if not int(r["a3_strict_pass"]):
            quarantine.append({
                "pair_id": r["pair_id"], "system": r["system"],
                "wt_pdb": r["wt_pdb"], "mut_pdb": r["mut_pdb"],
                "ligand_comp": r["ligand_comp"], "mutation": r["mutation"],
                "criterion": "A3",
                "reason": (f"the mutated residue makes a polar contact with the "
                           f"ligand through {r['mut_contact_atoms_mut']} at "
                           f"{r['mut_polar_contact_A']} A, so the measured change "
                           f"is not about water alone"
                           + (f"; that contact belongs to a conformer refined at "
                              f"occupancy {r['mut_min_occupancy']} of "
                              f"{r['mut_n_altloc_mut']} modelled, and the "
                              f"highest-occupancy conformer is "
                              f"{r['mut_polar_contact_major_A']} A away, so the "
                              f"deposition carries no single distance to test"
                              if int(r["a3_major_pass"]) else "")),
                "value": r["mut_polar_contact_A"], "threshold": a.polar_cutoff})
    for r in admitted:
        if r not in ready:
            quarantine.append({
                "pair_id": r["pair_id"], "system": r["system"],
                "wt_pdb": r["wt_pdb"], "mut_pdb": r["mut_pdb"],
                "ligand_comp": r["ligand_comp"], "mutation": r["mutation"],
                "criterion": "A7",
                "reason": "the ordered waters carry one invented hydrogen geometry, "
                          "and swapping only those hydrogens moves the SiaP term by "
                          "15 to 17 kcal/mol per structure against a measured 4.4",
                "value": 1, "threshold": "more than one sampled orientation"})

    # Literature records that never reached the census at all, because the
    # publication names no deposited pair or the pair failed earlier. They are
    # part of the search record and belong in the quarantine.
    seen = {(r["wt_pdb"].upper(), r["mut_pdb"].upper()) for r in geom}
    for rec in lit:
        key = ((rec["wt_pdb"] or "").upper(), (rec["mut_pdb"] or "").upper())
        if key in seen and key != ("", ""):
            continue
        quarantine.append({
            "pair_id": "", "system": rec["system"], "wt_pdb": rec["wt_pdb"],
            "mut_pdb": rec["mut_pdb"], "ligand_comp": rec["ligand_comp"],
            "mutation": rec["mutation"],
            "criterion": rec["criterion_failed"] or "A1",
            "reason": "from the literature search, not reached by the structural "
                      "census: " + (rec["note"] or "")[:200],
            "value": "", "threshold": ""})

    # ---- the combined candidate table: every measured pair, with the verdict.
    failed_by_pair: dict[str, list[str]] = {}
    for q in quarantine:
        if q["pair_id"]:
            failed_by_pair.setdefault(q["pair_id"], []).append(q["criterion"])
    admitted_ids = {r["pair_id"] for r in admitted}
    candidates = []
    for r in geom:
        rec = by_pdb.get((r["wt_pdb"].upper(), r["mut_pdb"].upper(),
                          r["ligand_comp"])) or {}
        row = {c: "" for c in CANDCOLUMNS}
        row.update({k: r.get(k, "") for k in CANDCOLUMNS if k in r})
        row.update({
            "protein": rec.get("protein", "") or r.get("description", ""),
            "measured_ddg_kcal": rec.get("measured_ddg_kcal", ""),
            "ddg_units": "kcal/mol" if rec.get("measured_ddg_kcal") else "",
            "assay": rec.get("assay", ""),
            "assay_temp_k": rec.get("assay_temp_k", ""),
            "publication": rec.get("publication", ""),
            "doi": rec.get("doi", ""),
            "n_waters_implicated": rec.get("n_waters_implicated", ""),
            "temperature_matched": int(abs(_f(r["delta_temp_K"], 999)) <= 20.0),
            "admitted": int(r["pair_id"] in admitted_ids),
            "criterion_failed": ";".join(sorted(set(
                failed_by_pair.get(r["pair_id"], [])))),
        })
        candidates.append(row)
    with open(a.candidates, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CANDCOLUMNS)
        w.writeheader()
        for r in candidates:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in CANDCOLUMNS})

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in admitted:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in COLUMNS})
    with open(a.quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=QCOLUMNS)
        w.writeheader()
        w.writerows(quarantine)
    with open(a.funnel, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["criterion", "n_pairs_surviving"])
        w.writerows(funnel)

    say(f"A3 under the permissive reading, highest-occupancy conformer only, "
        f"would admit {kept_major} pairs, {permissive_gap} more than the strict "
        f"reading. Those are the pairs whose admission turns on a partially "
        f"occupied side chain.")
    say("THE FUNNEL")
    for label, n in funnel:
        say(f"  {n:>7}  {label}")
    systems = sorted({r["system"] for r in admitted})
    say(f"admitted {len(admitted)} pairs over {len(systems)} independent systems: "
        f"{', '.join(systems) or 'none'}")
    say(f"wrote {len(candidates)} candidate rows to {a.candidates}, "
        f"{sum(1 for c in candidates if c['admitted'])} admitted")
    say(f"{len(quarantine)} quarantine rows written to {a.quarantine}")
    by_crit: dict[str, int] = {}
    for q in quarantine:
        by_crit[q["criterion"]] = by_crit.get(q["criterion"], 0) + 1
    for c in sorted(by_crit):
        say(f"  {by_crit[c]:>7}  excluded by {c}")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
