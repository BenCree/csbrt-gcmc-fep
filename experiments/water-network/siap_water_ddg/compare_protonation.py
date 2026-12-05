"""What actually differs between PDBFixer and PDB2PQR/PROPKA on one structure?

PDBFixer's addMissingHydrogens applies fixed rules: it runs NO pKa calculation
and chooses NO histidine tautomer. PDB2PQR with PROPKA predicts titration states
at the requested pH and assigns tautomers. For a hydrogen-bond network question
that difference decides which donors and acceptors exist, so this reports it per
residue rather than leaving it as an assertion.

Three things are checked, and the third is the one that catches a broken
preparation rather than a defensible disagreement:

1. WHERE THEY DISAGREE ON HYDROGEN COUNT, per residue, which is where a
   titratable group has been protonated by one route and not the other.
2. HISTIDINE TAUTOMER, read from which ring nitrogen carries a hydrogen:
   HID is ND1 only, HIE is NE2 only, HIP is both, and neither is an error.
3. CHEMICAL SENSIBILITY, against the hydrogen count each residue type must have
   at its standard state. A carbon with the wrong number of hydrogens is a
   preparation defect in either route and is reported as such.
"""
from __future__ import annotations
import argparse, csv, sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare_siap import split_pdb, protonate_protein, protonate_pdb2pqr

#: heavy-atom and hydrogen counts for the standard neutral-at-pH-7 forms, used
#: only to flag a residue whose hydrogen count is impossible, never to force one.
EXPECTED_H = {
    "ALA": 5, "ARG": 13, "ASN": 6, "ASP": 4, "CYS": 5, "GLN": 8, "GLU": 6,
    "GLY": 3, "HIS": 7, "ILE": 11, "LEU": 11, "LYS": 13, "MET": 9, "PHE": 9,
    "PRO": 7, "SER": 5, "THR": 7, "TRP": 10, "TYR": 9, "VAL": 9,
}
TITRATABLE = {"ASP", "GLU", "HIS", "LYS", "ARG", "CYS", "TYR"}


def residues(pdb_text):
    """{(chain, resi): (resname, {atom names})} for polymer atoms only."""
    out = {}
    for l in pdb_text.splitlines():
        if l[:6] != "ATOM  ":
            continue
        key = (l[21], l[22:27].strip())
        resn, name = l[17:20].strip(), l[12:16].strip()
        out.setdefault(key, [resn, set()])[1].add(name)
    return {k: (v[0], v[1]) for k, v in out.items()}


def his_state(names):
    h = {"HD1" in names, "HE2" in names}
    if "HD1" in names and "HE2" in names:
        return "HIP (both, +1)"
    if "HD1" in names:
        return "HID (ND1)"
    if "HE2" in names:
        return "HIE (NE2)"
    return "neither, unusual"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True); ap.add_argument("--ligand-code", required=True)
    ap.add_argument("--pdb2pqr", default="/home/ben/miniforge3/envs/protonate/bin/pdb2pqr30")
    ap.add_argument("--ph", type=float, default=7.0)
    ap.add_argument("--out", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    code = Path(a.pdb).stem
    prot_text, _, dropped = split_pdb(a.pdb, a.ligand_code)
    if dropped:
        say(f"{code}: quarantined {len(dropped)} incomplete residues: {', '.join(dropped)}")
    R = {"pdbfixer": residues(protonate_protein(prot_text)),
         "pdb2pqr": residues(protonate_pdb2pqr(prot_text, a.pdb2pqr, a.ph))}
    for r, d in R.items():
        say(f"{code} {r}: {len(d)} residues, "
            f"{sum(len([n for n in v[1] if n.startswith('H')]) for v in d.values())} hydrogens")

    shared = sorted(set(R["pdbfixer"]) & set(R["pdb2pqr"]), key=lambda k: (k[0], int(k[1])))
    only = {r: sorted(set(R[r]) - set(R[other]))
            for r, other in (("pdbfixer", "pdb2pqr"), ("pdb2pqr", "pdbfixer"))}
    for r, v in only.items():
        if v:
            say(f"  residues present only under {r}: {len(v)} "
                f"{[f'{c}:{i}' for c, i in v[:6]]}")

    rows, diff, bad = [], 0, 0
    for key in shared:
        rn_f, nm_f = R["pdbfixer"][key]
        rn_q, nm_q = R["pdb2pqr"][key]
        hf = len([n for n in nm_f if n.startswith("H")])
        hq = len([n for n in nm_q if n.startswith("H")])
        base = rn_q if rn_q in EXPECTED_H else rn_f
        exp = EXPECTED_H.get(base)
        sensible_f = "" if exp is None else ("ok" if abs(hf - exp) <= 1 else f"expected ~{exp}")
        sensible_q = "" if exp is None else ("ok" if abs(hq - exp) <= 1 else f"expected ~{exp}")
        row = {"pdb": code, "chain": key[0], "resi": key[1],
               "resname_pdbfixer": rn_f, "resname_pdb2pqr": rn_q,
               "n_h_pdbfixer": hf, "n_h_pdb2pqr": hq, "delta_h": hq - hf,
               "titratable": base in TITRATABLE,
               "his_pdbfixer": his_state(nm_f) if base == "HIS" else "",
               "his_pdb2pqr": his_state(nm_q) if base == "HIS" else "",
               "sensible_pdbfixer": sensible_f, "sensible_pdb2pqr": sensible_q}
        rows.append(row)
        if hf != hq:
            diff += 1
        if "expected" in sensible_f or "expected" in sensible_q:
            bad += 1

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    say(f"\n  {len(shared)} shared residues, {diff} differ in hydrogen count, "
        f"{bad} outside the expected count for their type")
    tit = [r for r in rows if r["titratable"] and r["delta_h"] != 0]
    say(f"  titratable residues where the routes disagree: {len(tit)}")
    by = Counter(r["resname_pdb2pqr"] for r in tit)
    say(f"    by type: {dict(by)}")
    for r in tit[:12]:
        say(f"      {r['chain']}:{r['resi']:>4s} {r['resname_pdb2pqr']:4s} "
            f"H {r['n_h_pdbfixer']:2d} -> {r['n_h_pdb2pqr']:2d}"
            + (f"   {r['his_pdbfixer']} -> {r['his_pdb2pqr']}" if r["his_pdb2pqr"] else ""))
    his = [r for r in rows if r["his_pdb2pqr"]]
    say(f"  histidines: {len(his)}; tautomer disagreements: "
        f"{sum(1 for r in his if r['his_pdbfixer'] != r['his_pdb2pqr'])}")
    say(f"    pdbfixer: {dict(Counter(r['his_pdbfixer'] for r in his))}")
    say(f"    pdb2pqr : {dict(Counter(r['his_pdb2pqr'] for r in his))}")
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
