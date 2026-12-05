"""Pair WT against A11N, and ask whether the expelled water is picked out.

TWO QUESTIONS, and only the first has a measured answer.

1. THE PAIRED DIFFERENCE. For each ligand, protonation route and potential,
   ddG = E_int(WT) - E_int(A11N), computed twice: water blind, from the
   ligand_protein term with every water removed, and water aware, adding the sum
   of the per-water terms. Darby et al. measured 4.4 kcal/mol for the Neu5Ac
   pair by ITC, and report that a water-blind interaction energy scores it at
   about 1 kcal/mol with a sign that depends on the asparagine amide. The Neu5Gc
   and KDN pairs carry the same mutation, so they are three estimates of the same
   water effect, but only the Neu5Ac pair has a number here to be right or wrong
   about, and that is stated rather than glossed.

2. IS THE EXPELLED WATER PICKED OUT? The water the mutation removes is
   identified GEOMETRICALLY, not from a label in the paper: a water in the WT
   structure, close to residue 11, with no counterpart within a tolerance in the
   matched mutant structure. Its rank among that pocket's waters by interaction
   energy is then reported. Rank 1 of about 25 would mean the per-water term
   finds it; a middling rank would mean it does not, whatever the paired
   difference says.
"""
from __future__ import annotations
import argparse, csv, sys
from collections import defaultdict
from pathlib import Path

MEASURED = {"SLB": 4.4}          # kcal/mol, ITC, Darby 2019 Table 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--waters", required=True)
    ap.add_argument("--pairs", required=True, help="TSV: ligand,wt_pdb,mut_pdb,note")
    ap.add_argument("--out-pairs", required=True); ap.add_argument("--out-displaced", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    rows = list(csv.DictReader(open(a.waters)))
    pairs = [r for r in csv.DictReader(open(a.pairs), delimiter="\t")]
    by = defaultdict(list)
    for r in rows:
        by[(r["pdb"], r["protonation"])].append(r)

    out, disp = [], []
    for p in pairs:
        for prot in sorted({r["protonation"] for r in rows}):
            for meth in ("uma", "mace_off"):
                col = f"e_int_{meth}"
                def terms(code):
                    rs = by.get((code, prot), [])
                    lp = [float(r[col]) for r in rs if r["term"] == "ligand_protein"]
                    ws = [float(r[col]) for r in rs if r["term"] == "water"]
                    return (lp[0] if lp else None), sum(ws), len(ws)
                lw, ww, nw = terms(p["wt_pdb"])
                lm, wm, nm = terms(p["mut_pdb"])
                if lw is None or lm is None:
                    continue
                out.append({
                    "ligand": p["ligand"], "wt_pdb": p["wt_pdb"], "mut_pdb": p["mut_pdb"],
                    "protonation": prot, "method": meth,
                    "n_waters_wt": nw, "n_waters_mut": nm,
                    "ddg_water_blind": round(lw - lm, 3),
                    "ddg_water_aware": round((lw + ww) - (lm + wm), 3),
                    "measured_ddg": MEASURED.get(p["ligand"], ""),
                    "note": p["note"],
                })

    # The expelled water, found geometrically.
    for p in pairs:
        for prot in sorted({r["protonation"] for r in rows}):
            wt = [r for r in by.get((p["wt_pdb"], prot), []) if r["term"] == "water"]
            mu = [r for r in by.get((p["mut_pdb"], prot), []) if r["term"] == "water"]
            if not wt or not mu:
                continue
            mu_d11 = [float(r["d_to_res11_A"]) for r in mu if r["d_to_res11_A"] not in ("", "nan")]
            cand = sorted((r for r in wt if r["d_to_res11_A"] not in ("", "nan")),
                          key=lambda r: float(r["d_to_res11_A"]))
            if not cand:
                continue
            w = cand[0]
            near_mut = min((abs(float(w["d_to_res11_A"]) - d) for d in mu_d11), default=float("nan"))
            for meth in ("uma", "mace_off"):
                col = f"e_int_{meth}"
                order = sorted(wt, key=lambda r: float(r[col]))
                rank = [r["water_key"] for r in order].index(w["water_key"]) + 1
                disp.append({
                    "ligand": p["ligand"], "wt_pdb": p["wt_pdb"], "protonation": prot,
                    "method": meth, "water_key": w["water_key"],
                    "d_to_res11_A": w["d_to_res11_A"], "d_to_ligand_A": w["d_to_ligand_A"],
                    "e_int_kcal": w[col], "rank_of_n": f"{rank} of {len(wt)}",
                    "closest_mutant_water_d11_gap_A": round(near_mut, 3),
                })

    for path, data in ((a.out_pairs, out), (a.out_displaced, disp)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0])) if data else None
            if w: w.writeheader(); w.writerows(data)
        say(f"wrote {path}: {len(data)} rows")

    say("\npaired difference, WT minus A11N, kcal/mol")
    say(f"  {'ligand':7s} {'prot':9s} {'method':9s} {'blind':>8s} {'aware':>8s} {'measured':>9s}")
    for r in out:
        say(f"  {r['ligand']:7s} {r['protonation']:9s} {r['method']:9s} "
            f"{r['ddg_water_blind']:>8.2f} {r['ddg_water_aware']:>8.2f} "
            f"{str(r['measured_ddg']):>9s}")
    say("\nthe water nearest residue 11 in the WT structure, and its rank by interaction energy")
    for r in disp:
        say(f"  {r['ligand']:7s} {r['protonation']:9s} {r['method']:9s} {r['water_key']:14s} "
            f"d11 {r['d_to_res11_A']:>6s} A  E {float(r['e_int_kcal']):+8.2f}  rank {r['rank_of_n']}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
