"""Count and classify the crystallographic waters near each HiQBind ligand, and join the two confounds onto every row.

Question. Within one target, does the number or the kind of crystallographic water near the ligand predict binding affinity
once ligand size and crystallographic resolution are held fixed?

Why the two confounds are not optional. A larger ligand touches more waters simply by being larger, and a better-resolved
structure has more waters MODELLED rather than more waters present. Both track affinity for reasons that have nothing to do
with the water network, and the prior positives this experiment exists to test were measured without either held fixed:
crystallographic occupancy predicts affinity at rho +0.359 and water count at +0.403 on the A71EV2A cohort. HiQBind records
`Resolution` and `Ligand NumHeavyAtoms` per entry, so both can be held fixed here rather than argued about.

Why within-target. Affinity is comparable only within a receptor. Across targets, water count varies with pocket shape and
affinity varies with target tractability, and a pooled correlation measures the relationship between those two things. The
target is the resampling unit and the across-target statement is a SIGN TEST over targets, which is what this lab's own cohort
table prescribes at this size, not a pooled median.

Why one assay type at a time. HiQBind records the assay per entry: ic50 11,592, ki 9,891, kd 9,653, ec50 436. The standing rule
is never to pool Kd, Ki and IC50, and the newly adopted bioactivity_curation checklist's first criterion is the same. The
`assay` column is carried on every row and the per-target tables are built per assay, so no claim ever mixes them.

Geometry. Waters come from `<entry>_hetatm.pdb`, which carries HOH; `<entry>_protein.pdb` is water-free, so reading the wrong
file would silently give zero waters everywhere and a perfect null. The ligand comes from `<entry>_ligand.pdb`. Distances are
plain Euclidean on deposited coordinates: these are crystal structures in one asymmetric unit, not a periodic MD box, so no
minimum-image convention applies and applying one would be wrong.

Water classes, chosen before any data were read:
  n_shell_4.0 / 5.0 / 6.0   HOH oxygens within that distance of ANY ligand heavy atom. The plain count, at three cutoffs, so
                            the answer cannot rest on one arbitrary shell.
  n_bridging                within 3.5 A of a ligand polar atom (N, O, S, F) AND within 3.5 A of a protein polar atom. The
                            mechanistically interesting class: a water mediating a protein-ligand hydrogen bond.
  n_ligand_only             within 3.5 A of a ligand polar atom but of no protein polar atom.
  n_buried                  in the 5.0 A shell with at least 12 protein heavy atoms within 4.5 A of the water. A buried water
                            costs more to displace than a surface one.
  water_per_heavy_atom      n_shell_5.0 divided by ligand heavy atoms: the simplest possible size correction, reported beside
                            the partial rather than instead of it.

Outputs.
  data/entries.csv   one row per HiQBind entry: the counts, the classes, the affinity, the assay, the resolution, the heavy
                     atom count, and why an entry was dropped if it was
  data/quarantine.csv one row per dropped entry with its reason. Fail soft per item, loud in the report.

    wca_scan.py --root DIR --metadata CSV --out-entries F --out-quarantine F [--limit N] [--seed S]
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os


POLAR = {"N", "O", "S", "F"}
HB = 3.5          # hydrogen-bond distance, water oxygen to polar heavy atom
BURIED_R = 4.5    # radius for counting protein neighbours around a water
BURIED_N = 12     # protein heavy atoms within BURIED_R for a water to count as buried
SHELLS = (4.0, 5.0, 6.0)


def read_pdb_atoms(path: str) -> list[tuple[str, str, float, float, float]]:
    """(resname, element, x, y, z) for ATOM and HETATM records. Element from columns 77-78 where present, else the atom name.

    Hydrogens are dropped: crystal structures at these resolutions do not place them, and a structure that did would make the
    counts incomparable with the rest of the set.
    """
    out = []
    with open(path, errors="replace") as fh:
        for ln in fh:
            if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
                continue
            el = ln[76:78].strip().upper()
            if not el:
                el = ln[12:16].strip().lstrip("0123456789")[:1].upper()
            if el == "H" or el == "D":
                continue
            try:
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            except ValueError:
                continue
            out.append((ln[17:20].strip().upper(), el, x, y, z))
    return out


def d2(a, b) -> float:
    return (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2 + (a[4] - b[4]) ** 2


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, help="raw_data_hiq_sm")
    ap.add_argument("--metadata", required=True, help="hiqbind_sm_metadata.csv")
    ap.add_argument("--out-entries", required=True)
    ap.add_argument("--out-quarantine", required=True)
    ap.add_argument("--limit", type=int, default=0, help="first N entry directories only, for validating on a slice")
    a = ap.parse_args()

    with open(a.metadata, newline="") as fh:
        meta = {}
        for r in csv.DictReader(fh):
            meta.setdefault(r["PDBID"].lower(), []).append(r)

    dirs = sorted(d for d in glob.glob(os.path.join(a.root, "*", "*")) if os.path.isdir(d))
    if a.limit:
        dirs = dirs[: a.limit]

    rows, quarantine = [], []
    for d in dirs:
        name = os.path.basename(d)
        pdbid = name.split("_")[0].lower()
        lig_f = os.path.join(d, f"{name}_ligand.pdb")
        het_f = os.path.join(d, f"{name}_hetatm.pdb")
        pro_f = os.path.join(d, f"{name}_protein.pdb")
        if not (os.path.exists(lig_f) and os.path.exists(het_f) and os.path.exists(pro_f)):
            quarantine.append(dict(entry=name, pdbid=pdbid, reason="one of ligand/hetatm/protein pdb is absent"))
            continue
        lig = [t for t in read_pdb_atoms(lig_f)]
        het = read_pdb_atoms(het_f)
        pro = read_pdb_atoms(pro_f)
        if not lig:
            quarantine.append(dict(entry=name, pdbid=pdbid, reason="ligand pdb has no heavy atoms"))
            continue
        if not pro:
            quarantine.append(dict(entry=name, pdbid=pdbid, reason="protein pdb has no heavy atoms"))
            continue
        waters = [t for t in het if t[0] == "HOH"]
        lig_polar = [t for t in lig if t[1] in POLAR]
        pro_polar = [t for t in pro if t[1] in POLAR]

        shells = {s: 0 for s in SHELLS}
        n_bridge = n_ligonly = n_buried = 0
        maxs2 = max(SHELLS) ** 2
        for w in waters:
            dmin2 = min((d2(w, l) for l in lig), default=float("inf"))
            if dmin2 > maxs2:
                continue
            for s in SHELLS:
                if dmin2 <= s * s:
                    shells[s] += 1
            near_lig_polar = any(d2(w, l) <= HB * HB for l in lig_polar)
            if near_lig_polar:
                near_pro_polar = any(d2(w, p) <= HB * HB for p in pro_polar)
                if near_pro_polar:
                    n_bridge += 1
                else:
                    n_ligonly += 1
            if dmin2 <= 5.0 * 5.0:
                if sum(1 for p in pro if d2(w, p) <= BURIED_R * BURIED_R) >= BURIED_N:
                    n_buried += 1

        mrows = meta.get(pdbid, [])
        m = mrows[0] if mrows else {}
        def fnum(key):
            try:
                v = float(m.get(key, ""))
                return None if math.isnan(v) else v
            except (TypeError, ValueError):
                return None
        heavy = fnum("Ligand NumHeavyAtoms")
        logaff = fnum("Log Binding Affinity")
        res = fnum("Resolution")
        assay = (m.get("Binding Affinity Measurement") or "").strip().lower()
        sign = (m.get("Binding Affinity Sign") or "").strip()
        uni = (m.get("Protein UniProtID") or "").strip()
        if not m:
            quarantine.append(dict(entry=name, pdbid=pdbid, reason="no metadata row for this PDBID"))
            continue
        if logaff is None or heavy is None or res is None or not uni or not assay:
            quarantine.append(dict(entry=name, pdbid=pdbid,
                                   reason="metadata incomplete: needs log affinity, heavy atoms, resolution, UniProtID, assay"))
            continue
        rows.append(dict(
            entry=name, pdbid=pdbid, uniprot=uni, assay=assay, sign=sign,
            log_affinity=logaff, resolution=res, heavy_atoms=heavy,
            n_waters_total=len(waters),
            **{f"n_shell_{s}": shells[s] for s in SHELLS},
            n_bridging=n_bridge, n_ligand_only=n_ligonly, n_buried=n_buried,
            water_per_heavy_atom=(shells[5.0] / heavy) if heavy else None,
            ligand_heavy_from_pdb=len(lig)))

    with open(a.out_entries, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(a.out_quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["entry", "pdbid", "reason"])
        w.writeheader()
        w.writerows(quarantine)

    import collections
    byassay = collections.Counter(r["assay"] for r in rows)
    print(json.dumps(dict(
        dirs_seen=len(dirs), entries_kept=len(rows), quarantined=len(quarantine),
        quarantine_reasons=dict(collections.Counter(q["reason"] for q in quarantine)),
        by_assay=dict(byassay),
        targets=len({r["uniprot"] for r in rows}),
        zero_water_entries=sum(1 for r in rows if r["n_shell_5.0"] == 0),
        median_shell5=sorted(r["n_shell_5.0"] for r in rows)[len(rows) // 2] if rows else None,
        median_bridging=sorted(r["n_bridging"] for r in rows)[len(rows) // 2] if rows else None), indent=1))


if __name__ == "__main__":
    main()
