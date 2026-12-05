"""Join the MACE and UMA tables on `system`.

They ran in different environments, so nothing guarantees they saw the same
systems. The join refuses rather than assumes: a system present in one and not
the other is reported, and the shared columns are checked for agreement, because
two tables that disagree about the reference energy are not describing the same
rows.
"""

import argparse, csv, sys
from pathlib import Path

SHARED = ["reference_energy_kcal_mol", "orb_energy_kcal_mol",
          "n_receptor_atoms", "n_ligand_atoms", "charge_receptor",
          "charge_ligand", "charge_complex", "random_control",
          "n_pocket_atoms_cut6"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mace"); ap.add_argument("--uma")
    ap.add_argument("--out"); ap.add_argument("--report")
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s); lines.append(s)

    m = {r["system"]: r for r in csv.DictReader(open(a.mace, newline=""))}
    u = {r["system"]: r for r in csv.DictReader(open(a.uma, newline=""))}
    say(f"mace {len(m)} systems, uma {len(u)} systems")
    only_m, only_u = sorted(set(m) - set(u)), sorted(set(u) - set(m))
    if only_m:
        say(f"  only in mace, dropped: {', '.join(only_m)}")
    if only_u:
        say(f"  only in uma, dropped: {', '.join(only_u)}")

    rows, mismatched = [], 0
    for s in sorted(set(m) & set(u)):
        bad = [c for c in SHARED
               if c in m[s] and c in u[s] and m[s][c] and u[s][c]
               and abs(float(m[s][c]) - float(u[s][c])) > 1e-6]
        if bad:
            say(f"  REFUSED {s}: the two tables disagree on {', '.join(bad)}")
            mismatched += 1
            continue
        r = dict(m[s]); r.update({k: v for k, v in u[s].items() if k not in r})
        rows.append(r)
    say(f"  joined {len(rows)}, refused {mismatched}")
    if not rows:
        return 1
    cols = sorted({k for r in rows for k in r}, key=lambda c: (c != "system", c))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
