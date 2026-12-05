"""One row per (structure, protonation, water), with both potentials as columns.

`relate` correlates two columns of ONE file, so the method-agreement claim S1
needs UMA and MACE-OFF side by side rather than stacked in a `method` column.
A water present for one potential and not the other is REFUSED into the
quarantine rather than dropped, because a silently shorter table would make the
two potentials look more alike than they are.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", nargs="+", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--quarantine", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    wide, meta = {}, {}
    for f in a.cells:
        prot = Path(f).stem.split("__")[1]
        for r in csv.DictReader(open(f)):
            if r["failed"] == "True" or r["e_int_kcal"] in ("", None):
                continue
            key = (r["pdb"], prot, r["term"], r["water_key"])
            wide.setdefault(key, {})[r["method"]] = float(r["e_int_kcal"])
            meta[key] = {"res11": r["res11"], "n_atoms": r["n_atoms"],
                         "d_to_ligand_A": r["d_to_ligand_A"],
                         "d_to_res11_A": r["d_to_res11_A"]}
    rows, bad = [], []
    for key, vals in sorted(wide.items()):
        pdb, prot, term, wk = key
        if not {"uma", "mace_off"} <= set(vals):
            bad.append({"pdb": pdb, "protonation": prot, "term": term, "water_key": wk,
                        "reason": f"present for {sorted(vals)} only"})
            continue
        rows.append({"pdb": pdb, "protonation": prot, "term": term, "water_key": wk,
                     **meta[key],
                     "e_int_uma": vals["uma"], "e_int_mace_off": vals["mace_off"]})
    for path, data, name in ((a.out, rows, "rows"), (a.quarantine, bad, "refused")):
        with open(path, "w", newline="") as fh:
            cols = list(data[0]) if data else ["pdb", "protonation", "term", "water_key", "reason"]
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(data)
        say(f"wrote {path}: {len(data)} {name}")
    say(f"structures {len({r['pdb'] for r in rows})}, protonations "
        f"{sorted({r['protonation'] for r in rows})}, "
        f"waters {sum(1 for r in rows if r['term']=='water')}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
