"""Join MACE and UMA water rescoring tables on system."""

import argparse
import csv
import sys
from pathlib import Path

SHARED = [
    "reference_energy_kcal_mol",
    "orb_energy_kcal_mol",
    "k_waters",
    "n_gcmc_placed",
    "random_control",
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mace", required=True)
    ap.add_argument("--uma", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines = []

    def say(s):
        print(s)
        lines.append(s)

    m = {r["system"]: r for r in csv.DictReader(open(a.mace, newline=""))}
    u = {r["system"]: r for r in csv.DictReader(open(a.uma, newline=""))}
    say(f"mace {len(m)} systems, uma {len(u)} systems")

    rows, mismatched = [], 0
    for s in sorted(set(m) & set(u)):
        bad = [
            c
            for c in SHARED
            if c in m[s]
            and c in u[s]
            and m[s][c]
            and u[s][c]
            and abs(float(m[s][c]) - float(u[s][c])) > 1e-4
        ]
        if bad:
            say(f"  REFUSED {s}: tables disagree on {', '.join(bad)}")
            mismatched += 1
            continue
        r = dict(m[s])
        r.update({k: v for k, v in u[s].items() if k not in r})
        rows.append(r)

    say(f"  joined {len(rows)}, refused {mismatched}")
    if not rows:
        return 1

    cols = sorted({k for r in rows for k in r}, key=lambda c: (c != "system", c))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
