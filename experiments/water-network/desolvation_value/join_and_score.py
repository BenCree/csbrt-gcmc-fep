"""Join the desolvation table to its labels and add the two controls.

The MOPAC table carries `compound_group` and `experimental_pKD`; the cluster
assignment and heavy-atom count live in `prefilter_audit/data/eint.csv`, keyed on
the same column. The join is 494 of 494 and the pK_D columns agree exactly, which
is checked here rather than assumed: two tables agreeing on a label is the
cheapest possible test that they describe the same rows.

No row is dropped. Where a compound has more than one structure both are kept, as
two measurements of the same compound, and the Butina cluster is what makes them
non-independent rather than something to collapse.
"""

import argparse, csv, random, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--desolvation"); ap.add_argument("--labels")
    ap.add_argument("--out"); ap.add_argument("--report"); ap.add_argument("--quarantine")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s); lines.append(s)

    d = list(csv.DictReader(open(a.desolvation, newline="")))
    lab = {r["compound_group"]: r for r in csv.DictReader(open(a.labels, newline=""))}
    say(f"desolvation rows: {len(d)}   label rows: {len(lab)}")

    rng = random.Random(a.seed)
    out, missing, disagree, quar = [], 0, 0, []
    for r in d:
        # A blank energy is a failed MOPAC cell. It is quarantined with its reason, never read as a number.
        blank = [k for k in ("e_int_gas_kcal", "e_int_solv_kcal", "ddG_solv_kcal") if not r[k].strip()]
        if blank:
            quar.append({"complex_name": r["complex_name"], "compound_group": r["compound_group"],
                         "reason": "blank in mopac_desolvation.csv: " + ",".join(blank)})
            continue
        g = r["compound_group"]
        L = lab.get(g)
        if L is None:
            missing += 1
            continue
        # The two tables carry pK_D independently. If they disagree the join is
        # wrong, and a silent join on a mismatched key is exactly how a label
        # ends up describing a different row.
        if abs(float(L["pkd"]) - float(r["experimental_pKD"])) > 1e-6:
            disagree += 1
            quar.append({"complex_name": r["complex_name"], "compound_group": g,
                         "reason": f"pK_D disagrees: mopac table {r['experimental_pKD']} vs labels {L['pkd']}"})
            continue
        out.append({
            "complex_name": r["complex_name"],
            "compound_group": g,
            "butina_cluster": L["butina_cluster"],
            "experimental_pKD": float(r["experimental_pKD"]),
            "n_heavy": int(float(L["n_heavy"])),
            "e_int_gas_kcal": float(r["e_int_gas_kcal"]),
            "ddG_solv_kcal": float(r["ddG_solv_kcal"]),
            "e_int_solv_kcal": float(r["e_int_solv_kcal"]),
            "n_pocket_atoms": int(r["n_pocket_atoms"]),
            "n_caps": int(r["n_caps"]),
            "q_pocket": int(r["q_pocket"]),
            "q_ligand": int(r["q_ligand"]),
            "random_control": rng.uniform(0, 1),
        })

    say(f"  joined {len(out)}; {missing} with no label; {disagree} where the two "
        f"tables disagreed on pK_D and were REFUSED rather than joined")
    say(f"  {len(quar)} quarantined for a blank MOPAC energy (see --quarantine): "
        + ", ".join(q["complex_name"] for q in quar))
    if a.quarantine and quar:
        with open(a.quarantine, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(quar[0])); w.writeheader(); w.writerows(quar)
    if not out:
        say("nothing joined"); return 1

    clusters = {r["butina_cluster"] for r in out}
    say(f"  {len(clusters)} Butina clusters over {len(out)} rows: the resampling "
        f"unit, and the number that sets every interval below")
    say(f"  e_int_gas  range {min(r['e_int_gas_kcal'] for r in out):+.1f} to "
        f"{max(r['e_int_gas_kcal'] for r in out):+.1f} kcal/mol")
    say(f"  ddG_solv   range {min(r['ddG_solv_kcal'] for r in out):+.1f} to "
        f"{max(r['ddG_solv_kcal'] for r in out):+.1f} kcal/mol")
    say(f"  pK_D       range {min(r['experimental_pKD'] for r in out):.2f} to "
        f"{max(r['experimental_pKD'] for r in out):.2f}")

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
