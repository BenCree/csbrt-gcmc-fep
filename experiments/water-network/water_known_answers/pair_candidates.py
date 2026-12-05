"""Every wild-type against point-mutant pair sharing a ligand, and why the rest went.

WHAT ONE ROW IS. One candidate pair: a wild-type entity and a point-mutant entity
of the same UniProt accession, both holding the same ligand chemical component.
This is criterion A1, and it is the criterion that separates a water question
from a chemistry question. In a ligand series the compared molecules differ, so
the measured difference in affinity contains the new substituent's own contacts
and no arithmetic recovers the water term from it. Holding the ligand fixed and
changing one residue is the only design in which the difference can be about
water.

THE FILTERS, in the order applied, each producing quarantine rows with counts:

  P1  the entity is a wild type (no mutation against its UniProt reference) or a
      SINGLE point mutant. Two mutations change two things.
  P2  the two entities have equal sequence length, so one is not a truncation of
      the other.
  P3  both entries record a collection temperature, and they agree to within the
      declared tolerance. This is half of criterion A5 and it is applied here,
      before any download, because it is free at this stage and it is the filter
      that removes the most pairs.
  P4  at most one pair per (accession, ligand, mutation), keeping the pair whose
      worse structure has the best resolution. Without this cap a protein with
      forty depositions of one mutant contributes eight hundred near-identical
      pairs and the download becomes the experiment.

WHAT IS NOT DECIDED HERE. Criteria A3 and A4, the ones about contact and pose,
need coordinates and are measured in `measure_pairs.py`. A2 and A6 are literature
judgements and are applied in `build_cohort.py`. A pair leaving this file is a
candidate, not an admission.

COST. Reads one CSV, writes two. Seconds.
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

COLUMNS = ["pair_id", "uniprot", "ligand_comp", "mutation", "wt_entity", "mut_entity",
           "wt_pdb", "mut_pdb", "wt_resolution_A", "mut_resolution_A",
           "wt_temp_K", "mut_temp_K", "delta_temp_K",
           "wt_n_solvent_atoms", "mut_n_solvent_atoms", "seq_len", "description"]

QCOLUMNS = ["stage", "reason", "criterion", "uniprot", "ligand_comp", "detail", "n_rows"]


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _i(v):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--entities", required=True)
    ap.add_argument("--max-mutations", type=int, default=1,
                    help="a mutant entity may differ from its reference at at most "
                         "this many positions; 1 is a point mutant")
    ap.add_argument("--temp-tolerance", type=float, default=20.0,
                    help="criterion A5: the two collection temperatures must agree "
                         "to within this many kelvin")
    ap.add_argument("--out", required=True)
    ap.add_argument("--quarantine", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    rows = list(csv.DictReader(open(a.entities)))
    say(f"read {len(rows)} entities from {a.entities}")

    quarantine: list[dict] = []

    def drop(stage, reason, criterion, uniprot, ligand, detail, n):
        quarantine.append({"stage": stage, "reason": reason, "criterion": criterion,
                           "uniprot": uniprot, "ligand_comp": ligand,
                           "detail": detail, "n_rows": n})

    # ---- one row per (entity, ligand): an entry with three ligands is three
    # chances at a pair, and they are independent questions.
    by_key: dict[tuple[str, str], list[dict]] = defaultdict(list)
    n_no_ligand = 0
    for r in rows:
        ligs = [x for x in (r["ligands"] or "").split(";") if x]
        if not ligs:
            n_no_ligand += 1
            continue
        for lig in ligs:
            by_key[(r["uniprot"], lig)].append(r)
    drop("group", "entity carries no ligand above the mass threshold", "A1",
         "", "", "no non-polymer component survived the mass filter", n_no_ligand)
    say(f"{n_no_ligand} entities carry no ligand above the mass threshold")
    say(f"{len(by_key)} distinct (accession, ligand) groups")

    pairs: list[dict] = []
    n_no_wt = n_no_mut = n_seqlen = n_temp_missing = n_temp_far = 0

    for (uniprot, lig), members in sorted(by_key.items()):
        wts, muts = [], []
        for r in members:
            mc = _i(r["mutation_count"])
            if mc == 0:
                wts.append(r)
            elif mc is not None and 1 <= mc <= a.max_mutations:
                muts.append(r)
        if not wts:
            n_no_mut += 0
            n_no_wt += 1
            drop("pair", "no wild-type structure with this ligand", "A1",
                 uniprot, lig, f"{len(members)} entities, none unmutated", len(members))
            continue
        if not muts:
            n_no_mut += 1
            drop("pair", f"no mutant with at most {a.max_mutations} substitution(s) "
                 "and this ligand", "A1", uniprot, lig,
                 f"{len(members)} entities, none a point mutant", len(members))
            continue

        # P4: one pair per distinct mutation string, best resolution first.
        best: dict[str, dict] = {}
        for m in muts:
            for w in wts:
                if _i(m["seq_len"]) != _i(w["seq_len"]):
                    n_seqlen += 1
                    continue
                tw, tm = _f(w["ambient_temp_K"]), _f(m["ambient_temp_K"])
                if tw is None or tm is None:
                    n_temp_missing += 1
                    drop("pair", "collection temperature not recorded for one or "
                         "both structures", "A5", uniprot, lig,
                         f"{w['entry_id']} {tw} K / {m['entry_id']} {tm} K", 1)
                    continue
                if abs(tw - tm) > a.temp_tolerance:
                    n_temp_far += 1
                    drop("pair", "collection temperatures differ by more than the "
                         "tolerance, so the mutation is confounded with temperature",
                         "A5", uniprot, lig,
                         f"{w['entry_id']} {tw:.0f} K / {m['entry_id']} {tm:.0f} K "
                         f"= {abs(tw - tm):.0f} K apart", 1)
                    continue
                rw, rm = _f(w["resolution_A"]), _f(m["resolution_A"])
                worst = max(rw or 99, rm or 99)
                key = m["mutation"] or m["entity_id"]
                cand = {
                    "pair_id": f"{w['entry_id']}_{m['entry_id']}_{lig}",
                    "uniprot": uniprot, "ligand_comp": lig,
                    "mutation": m["mutation"], "wt_entity": w["entity_id"],
                    "mut_entity": m["entity_id"], "wt_pdb": w["entry_id"],
                    "mut_pdb": m["entry_id"], "wt_resolution_A": rw,
                    "mut_resolution_A": rm, "wt_temp_K": tw, "mut_temp_K": tm,
                    "delta_temp_K": round(abs(tw - tm), 1),
                    "wt_n_solvent_atoms": w["n_solvent_atoms"],
                    "mut_n_solvent_atoms": m["n_solvent_atoms"],
                    "seq_len": w["seq_len"], "description": w["description"],
                    "_worst": worst,
                }
                if key not in best or worst < best[key]["_worst"]:
                    best[key] = cand
        for cand in best.values():
            cand.pop("_worst")
            pairs.append(cand)

    say(f"{n_no_wt} groups had no wild type, {n_no_mut} had no point mutant")
    say(f"{n_seqlen} candidate pairs rejected on unequal sequence length (P2)")
    say(f"{n_temp_missing} rejected because a collection temperature is missing (A5)")
    say(f"{n_temp_far} rejected on a temperature difference above "
        f"{a.temp_tolerance:.0f} K (A5)")
    say(f"{len(pairs)} candidate pairs survive to measurement")

    pairs.sort(key=lambda p: (p["uniprot"], p["ligand_comp"], p["mutation"]))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for p in pairs:
            w.writerow({k: ("" if p.get(k) is None else p[k]) for k in COLUMNS})
    with open(a.quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=QCOLUMNS)
        w.writeheader()
        w.writerows(quarantine)

    say(f"wrote {len(pairs)} pairs to {a.out} and "
        f"{len(quarantine)} quarantine rows to {a.quarantine}")
    say(f"distinct structures to download: "
        f"{len({p['wt_pdb'] for p in pairs} | {p['mut_pdb'] for p in pairs})}")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
