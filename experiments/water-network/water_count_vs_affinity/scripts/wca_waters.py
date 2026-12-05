"""Emit ONE ROW PER WATER with its four geometric measurements, so every cutoff choice becomes a cheap re-derivation.

Why this exists. The first pass hard-coded its cutoffs: 4/5/6 A shells, 3.5 A for a hydrogen bond, 12 protein neighbours
within 4.5 A for burial. Those are our choices, and a triage built on them is only worth having if the tiering is a property
of the data rather than of the numbers chosen. Testing that by re-running the structural pass per combination would re-read
30,885 structures every time. Emitting each water's distances once makes the whole hyperparameter scan a groupby.

One row per (entry, water) for every water within the widest shell considered. Nothing is thresholded here: thresholding is
what the scan varies, so a threshold applied at this stage would be a parameter the scan could not reach.

  d_ligand          distance to the nearest ligand heavy atom
  d_ligand_polar    distance to the nearest ligand N, O, S or F
  d_protein_polar   distance to the nearest protein N, O, S or F
  n_protein_4.5     protein heavy atoms within 4.5 A of the water, the burial measure
  n_protein_6.0     the same at 6.0 A, so the burial radius is a scannable parameter too

Sharded with --shard and --nshards so the pass runs across cores. Shards partition the sorted directory list by index, which
is deterministic and needs no coordination; each writes its own file and they are concatenated by the rule.

Sign conventions: all distances in angstrom, all counts non-negative. Hydrogens are dropped, as in the first pass, because
structures at these resolutions do not place them.

    wca_waters.py --root DIR --metadata CSV --max-shell X --out F [--shard I --nshards N]
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os

POLAR = {"N", "O", "S", "F"}


def read_pdb_atoms(path: str):
    out = []
    with open(path, errors="replace") as fh:
        for ln in fh:
            if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
                continue
            el = ln[76:78].strip().upper()
            if not el:
                el = ln[12:16].strip().lstrip("0123456789")[:1].upper()
            if el in ("H", "D"):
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
    ap.add_argument("--root", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--max-shell", type=float, required=True,
                    help="widest shell any scan point may use. A water beyond it is not emitted, which bounds the table; set "
                         "it above every radius the scan will try or the scan silently cannot reach them.")
    ap.add_argument("--out", required=True)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1)
    a = ap.parse_args()

    with open(a.metadata, newline="") as fh:
        meta = {}
        for r in csv.DictReader(fh):
            meta.setdefault(r["PDBID"].lower(), r)

    dirs = sorted(d for d in glob.glob(os.path.join(a.root, "*", "*")) if os.path.isdir(d))
    mine = [d for i, d in enumerate(dirs) if i % a.nshards == a.shard]

    def fnum(m, k):
        try:
            v = float(m.get(k, ""))
            return None if math.isnan(v) else v
        except (TypeError, ValueError):
            return None

    rows = []
    n_entries = 0
    maxs2 = a.max_shell ** 2
    for d in mine:
        name = os.path.basename(d)
        pdbid = name.split("_")[0].lower()
        lig_f = os.path.join(d, f"{name}_ligand.pdb")
        het_f = os.path.join(d, f"{name}_hetatm.pdb")
        pro_f = os.path.join(d, f"{name}_protein.pdb")
        if not (os.path.exists(lig_f) and os.path.exists(het_f) and os.path.exists(pro_f)):
            continue
        m = meta.get(pdbid)
        if not m:
            continue
        heavy, logaff, res = fnum(m, "Ligand NumHeavyAtoms"), fnum(m, "Log Binding Affinity"), fnum(m, "Resolution")
        uni = (m.get("Protein UniProtID") or "").strip()
        assay = (m.get("Binding Affinity Measurement") or "").strip().lower()
        if heavy is None or logaff is None or res is None or not uni or not assay:
            continue
        lig = read_pdb_atoms(lig_f)
        if not lig:
            continue
        pro = read_pdb_atoms(pro_f)
        if not pro:
            continue
        lig_polar = [t for t in lig if t[1] in POLAR]
        pro_polar = [t for t in pro if t[1] in POLAR]
        n_entries += 1
        for w in (t for t in read_pdb_atoms(het_f) if t[0] == "HOH"):
            dl2 = min((d2(w, l) for l in lig), default=float("inf"))
            if dl2 > maxs2:
                continue
            rows.append(dict(
                entry=name, uniprot=uni, assay=assay,
                sign=(m.get("Binding Affinity Sign") or "").strip(),
                log_affinity=logaff, heavy_atoms=heavy, resolution=res,
                d_ligand=round(math.sqrt(dl2), 3),
                d_ligand_polar=round(math.sqrt(min((d2(w, l) for l in lig_polar), default=float("inf"))), 3)
                if lig_polar else "",
                d_protein_polar=round(math.sqrt(min((d2(w, p) for p in pro_polar), default=float("inf"))), 3)
                if pro_polar else "",
                n_protein_4_5=sum(1 for p in pro if d2(w, p) <= 20.25),
                n_protein_6_0=sum(1 for p in pro if d2(w, p) <= 36.0)))

    fields = ["entry", "uniprot", "assay", "sign", "log_affinity", "heavy_atoms", "resolution",
              "d_ligand", "d_ligand_polar", "d_protein_polar", "n_protein_4_5", "n_protein_6_0"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(dict(shard=a.shard, nshards=a.nshards, dirs_in_shard=len(mine),
                          entries_with_metadata=n_entries, water_rows=len(rows)), indent=1))


if __name__ == "__main__":
    main()
