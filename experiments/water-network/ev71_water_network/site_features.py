"""Burial, geometry and energy for every prepared site water, as one long table.

THE QUESTION THIS RULE ANSWERS. For each (ligand, replicate, hydration site) that
had a water to score, how many non-hydrogen atoms of the pocket and the ligand
sit within a stated radius of that water's oxygen, and what interaction energy
did the MLP give it? Nothing is correlated here. This rule only builds the
columns the correlations are computed from, and it exists separately so that
burial costs no GPU time and can be recomputed without rescoring anything.

ON WHAT. The 192 prepared arrays `data/prepared/<ligand>__<rep>.npz`, each
carrying the pocket (Pz, Px), the ligand (Lz, lx) and each selected site water
(wz, wx) at frame 0; the 192 scored tables `data/site_energies_<ligand>__<rep>.csv`;
and the 192 preparation reports, read for the ligand's residue name so the
heuristic that chose it can be checked rather than trusted.

HOW BURIAL IS DEFINED, AND WHY THIS WAY. Burial is the count of atoms with Z > 1
in the union of the pocket and the ligand lying within R Angstrom of the site
water's OXYGEN. Four radii travel in the table, 3.5, 4.5, 5.0 and 6.0 A, and 5.0
is the one registered in context.toml as primary before any held-out energy
existed. The atom set is exactly the atom set the MLP was given: the pocket is
the protein residues within 6 A of the ligand, so a water at the pocket rim is
counted against the same neighbours the energy was computed from. That is what
makes burial a matched control rather than a different measurement. Other waters
are excluded from the count for the same reason: the energy does not see them
either.

A CHOICE THAT COULD HAVE GONE DIFFERENTLY. Burial could have been computed
against the whole protein rather than the pocket subset, which would count a rim
water as more buried than this does. The pocket subset was chosen because the
control has to be a cheaper answer to the SAME question the MLP was asked, and
the MLP was asked about the pocket. Both are reported at four radii, so a reader
who prefers the other convention can see how much it moves.

CONTROLS. None at this level, deliberately. The random control and the standard
are constructed one rule later, on the aggregated table, because both are defined
per ligand and this table is per replicate.

UNITS. `burial_*A` is a count of atoms, dimensionless. `e_int_kcal` is kcal/mol,
one frame, one replicate, more negative being more strongly bound.
`d_water_to_pocket_A` and `d_water_to_ligand_A` are Angstrom, minimum
heavy-atom-to-water distances, and they exist to catch the coordinate-frame
defect that once put every assigned water a median 24.3 A from the ligand and
returned a tidy null.

COST. Seconds, CPU only. 192 files, about 550 atoms each.

FAIL SOFT PER ITEM. A run whose water has no oxygen, or whose energy file
disagrees with its prepared file about which sites exist, becomes a row in the
quarantine table with its reason. It does not stop the other 191.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np

#: Registered in context.toml before the data existed. 5.0 is primary; the others
#: are sensitivity and are written so the choice can be seen to matter or not.
RADII = (3.5, 4.5, 5.0, 6.0)


def _col(r):
    """`burial_5A`, `burial_3p5A`. A dot in a column name is a dataset separator
    in claimcheck's `dataset.column` references, so it cannot appear here."""
    return "burial_" + (f"{r:g}".replace(".", "p")) + "A"


def run_key(path):
    """`x6738a__rep1.npz` -> `('x6738a', 'rep1')`."""
    m = re.match(r"(.+?)__(rep\d+)$", Path(path).stem)
    if not m:
        return Path(path).stem, "rep?"
    return m.group(1), m.group(2)


def _atoms(entry):
    """One water's array, whether numpy stored it ragged or rectangular.

    `np.array(list_of_3x3, dtype=object)` gives a rectangular object array when
    every water has three atoms and a ragged one when any does not, and the two
    index differently. Handling both here rather than assuming the common case
    is what stops a four-site water model from raising an IndexError in the
    middle of a 192-run sweep.
    """
    return np.asarray(entry.tolist() if isinstance(entry, np.ndarray) else entry)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared", nargs="+", required=True)
    ap.add_argument("--energies", nargs="+", required=True)
    ap.add_argument("--reports", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-quarantine", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []

    def say(s):
        print(s, flush=True)
        lines.append(s)

    # the ligand's residue name, as the preparation heuristic chose it
    ligname = {}
    for p in a.reports:
        lig, rep = run_key(Path(p).name.replace("prepare_", ""))
        m = re.search(r"ligand (\S+) (\d+) atoms; pocket (\d+) atoms; "
                      r"(\d+) of (\d+) sites occupied", Path(p).read_text())
        if m:
            ligname[(lig, rep)] = (m.group(1), int(m.group(2)), int(m.group(3)),
                                   int(m.group(4)), int(m.group(5)))

    # PREPARATION-STAGE REFUSALS. A site that was occupied in frame 0 but whose
    # water was refused never reaches the prepared npz, so it cannot appear in
    # any table built from one and would be invisible to every count downstream.
    # The NUMBER is exact, from occupied minus selected. The REASONS are only as
    # complete as the report, which prints at most eight REFUSED lines and lists
    # the harmless "site empty in this frame" ones first, so a refusal that
    # matters can be pushed off the end by refusals that do not. Where the two
    # disagree the row says so rather than reporting the visible reasons as if
    # they were all of them.
    prep = {}
    for p_ in a.reports:
        lig, rep = run_key(Path(p_).name.replace("prepare_", ""))
        txt = Path(p_).read_text()
        m_occ = re.search(r"(\d+) of (\d+) sites occupied", txt)
        m_sel = re.search(r"selected (\d+) site waters, refused (\d+)", txt)
        why = [ln.split("REFUSED ", 1)[1].strip() for ln in txt.splitlines()
               if "REFUSED" in ln and "site empty in this frame" not in ln]
        if m_occ and m_sel:
            prep[(lig, rep)] = (int(m_occ.group(1)), int(m_sel.group(1)), why)

    energies = {}
    for p in a.energies:
        for r in csv.DictReader(open(p)):
            if r["term"] != "water":
                continue
            lig, rep = run_key(Path(p).name.replace("site_energies_", ""))
            energies[(lig, rep, r["site_id"])] = r

    rows, quarantine = [], []
    for p in sorted(a.prepared):
        lig, rep = run_key(p)
        try:
            d = np.load(p, allow_pickle=True)
        except Exception as exc:
            quarantine.append({"ligand": lig, "replicate": rep, "site_id": "",
                               "stage": "prepared", "n_rows": 0,
                               "reason": f"{type(exc).__name__}: {str(exc)[:80]}"})
            continue
        ids = [str(x) for x in d["site_ids"]]
        Pz, Px, Lz, lx = d["Pz"], d["Px"], d["Lz"], d["lx"]
        # The atom set the MLP was given, restricted to non-hydrogen.
        az = np.concatenate([np.asarray(Pz, int), np.asarray(Lz, int)])
        ax = np.vstack([np.asarray(Px, float), np.asarray(lx, float)])
        heavy = ax[az > 1]
        lig_heavy = np.asarray(lx, float)[np.asarray(Lz, int) > 1]

        name, natom, npock, nocc, nsite = ligname.get((lig, rep),
                                                      ("?", len(Lz), len(Pz), -1, -1))
        if natom != len(Lz):
            quarantine.append({"ligand": lig, "replicate": rep, "site_id": "",
                               "stage": "ligand_identity", "n_rows": 0,
                               "reason": f"report says {natom} ligand atoms, npz "
                                         f"carries {len(Lz)}"})

        for k, sid in enumerate(ids):
            wz = np.asarray(_atoms(d["wz"][k]), int)
            wx = np.asarray(_atoms(d["wx"][k]), float)
            ox = np.flatnonzero(wz == 8)
            if len(ox) != 1:
                quarantine.append({"ligand": lig, "replicate": rep, "site_id": sid,
                                   "stage": "burial", "n_rows": 0,
                                   "reason": f"water has {len(ox)} oxygens, expected 1"})
                continue
            o = wx[ox[0]]
            dd = np.linalg.norm(heavy - o[None, :], axis=1)
            row = {
                "ligand": lig, "replicate": rep, "site_id": sid,
                "ligand_resname": name, "n_ligand_atoms": len(Lz),
                "n_pocket_atoms": len(Pz),
                "d_water_to_pocket_A": round(float(d["dsite"][k]), 3),
                "d_water_to_ligand_A": round(
                    float(np.linalg.norm(lig_heavy - o[None, :], axis=1).min()), 3),
            }
            for r_ in RADII:
                row[_col(r_)] = int((dd <= r_).sum())
            e = energies.get((lig, rep, sid))
            if e is None:
                row["e_int_kcal"] = ""
                row["energy_failed"] = True
                row["reason"] = "prepared but absent from the energy table"
                quarantine.append({"ligand": lig, "replicate": rep, "site_id": sid,
                                   "stage": "energy", "n_rows": 0,
                                   "reason": "prepared but absent from the energy table"})
            elif e["failed"] == "True" or e["e_int_kcal"] == "":
                row["e_int_kcal"] = ""
                row["energy_failed"] = True
                row["reason"] = e["reason"]
                quarantine.append({"ligand": lig, "replicate": rep, "site_id": sid,
                                   "stage": "energy", "n_rows": 0,
                                   "reason": e["reason"] or "failed with no reason given"})
            else:
                row["e_int_kcal"] = round(float(e["e_int_kcal"]), 4)
                row["energy_failed"] = False
                row["reason"] = ""
            rows.append(row)

    if not rows:
        say("no prepared site waters at all")
        return 1
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if not r["energy_failed"]]
    ligs = sorted({r["ligand"] for r in rows})
    say(f"{len(a.prepared)} prepared runs, {len(rows)} site-replicate rows, "
        f"{len(ok)} with an energy, {len(rows) - len(ok)} without")
    say(f"{len(ligs)} ligands: {', '.join(ligs)}")

    # THE LIGAND HEURISTIC, CHECKED RATHER THAN TRUSTED. `prepare_sites_v2.py`
    # takes "the largest non-water non-ion residue with more than 10 atoms",
    # which is a guess about the topology and not a fact about it.
    say("\n  detected ligand per ligand directory (resname, atoms, pocket atoms):")
    say(f"    {'ligand':9s} {'resname':8s} {'atoms':>6s} {'pocket':>7s} "
        f"{'runs':>5s} {'sites/run':>10s}")
    names = {}
    for lg in ligs:
        rr = [r for r in rows if r["ligand"] == lg]
        nm = sorted({r["ligand_resname"] for r in rr})
        na = sorted({r["n_ligand_atoms"] for r in rr})
        npk = sorted({r["n_pocket_atoms"] for r in rr})
        nrep = len({r["replicate"] for r in rr})
        names[lg] = (nm, na)
        say(f"    {lg:9s} {'/'.join(nm):8s} {'/'.join(map(str, na)):>6s} "
            f"{npk[0] if len(npk) == 1 else '/'.join(map(str, npk)):>7} "
            f"{nrep:5d} {len(rr) / max(nrep, 1):10.1f}")
        if len(nm) > 1 or len(na) > 1:
            quarantine.append({"ligand": lg, "replicate": "", "site_id": "",
                               "stage": "ligand_identity", "n_rows": len(rr),
                               "reason": f"ligand differs between replicates: "
                                         f"{nm} {na}"})
    odd = [lg for lg, (nm, na) in names.items()
           if nm != ["LIG"] or len(na) != 1 or na[0] < 15 or na[0] > 200]
    say(f"  ligands whose detected residue looks wrong: "
        f"{odd if odd else 'none'}")

    b = [r[_col(5.0)] for r in rows]
    dl = [r["d_water_to_ligand_A"] for r in rows]
    dp = [r["d_water_to_pocket_A"] for r in rows]
    say(f"\n  burial_5A: median {np.median(b):.0f} atoms, range {min(b)} to {max(b)}")
    say(f"  water to nearest ligand heavy atom: median {np.median(dl):.2f} A, "
        f"max {max(dl):.2f} A")
    say(f"  water to pocket: median {np.median(dp):.2f} A, max {max(dp):.2f} A")
    if ok:
        e = [r["e_int_kcal"] for r in ok]
        say(f"  e_int: median {np.median(e):+.2f}, min {min(e):+.2f}, "
            f"max {max(e):+.2f} kcal/mol")
        near_zero = sum(1 for v in e if abs(v - 0.16) < 0.05)
        say(f"  energies within 0.05 of +0.16 kcal/mol (the coordinate-frame "
            f"defect's signature): {near_zero} of {len(e)}")
    # Preparation refusals, added before the write for the same reason the
    # ligand-identity checks are.
    n_prep_ref = 0
    for (lig, rep), (occ_, sel_, why) in sorted(prep.items()):
        n_ref = occ_ - sel_
        if n_ref <= 0:
            continue
        n_prep_ref += n_ref
        if len(why) == n_ref:
            reason = "; ".join(why)
        else:
            reason = (f"{n_ref} occupied site(s) refused before scoring; the "
                      f"report shows {len(why)}"
                      + (f" ({'; '.join(why)})" if why else "")
                      + ", the rest were truncated out of the log by the "
                        "eight-line cap")
        quarantine.append({"ligand": lig, "replicate": rep, "site_id": "",
                           "stage": "prepare", "n_rows": n_ref,
                           "reason": reason})
    say(f"\n  refused at PREPARATION (occupied in frame 0, no usable water): "
        f"{n_prep_ref} site-replicates over "
        f"{sum(1 for v in prep.values() if v[0] > v[1])} runs")

    # WRITTEN LAST, because the ligand-identity checks above add to it. An
    # earlier draft wrote this file before those checks ran, so a ligand that
    # changed residue between replicates was named in the log and absent from
    # the table that the report points at.
    with open(a.out_quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand", "replicate", "site_id",
                                           "stage", "n_rows", "reason"])
        w.writeheader()
        w.writerows(quarantine)

    say(f"\n  quarantined: {len(quarantine)} rows -> {a.out_quarantine}")
    by_stage = {}
    for q in quarantine:
        by_stage[q["stage"]] = by_stage.get(q["stage"], 0) + 1
    say(f"  by stage: {by_stage if by_stage else 'nothing quarantined'}")
    for q in quarantine[:12]:
        say(f"    {q['ligand']} {q['replicate']} {q['site_id']} [{q['stage']}] "
            f"{q['reason']}")
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
