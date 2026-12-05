"""Concatenate the per-structure mechanism cells and contact tables.

Two files out, one row per condition and one row per structure and route. A
condition the scorer refused is QUARANTINED with its reason rather than dropped
silently, because a table that is short by two rows and says nothing about it is
how a failed cell reaches a mean.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def read(paths):
    rows, fields = [], None
    for p in paths:
        with open(p, newline="") as fh:
            r = csv.DictReader(fh)
            fields = fields or r.fieldnames
            rows.extend(r)
    return rows, fields


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", nargs="+", required=True)
    ap.add_argument("--contacts", nargs="+", required=True)
    ap.add_argument("--out-cells", required=True)
    ap.add_argument("--out-contacts", required=True)
    ap.add_argument("--quarantine", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines: list[str] = []

    def say(s=""):
        print(s, flush=True); lines.append(s)

    cells, cfields = read(a.cells)
    good = [r for r in cells if r["failed"].lower() in ("false", "0", "")]
    bad = [r for r in cells if r not in good]
    with open(a.out_cells, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cfields); w.writeheader(); w.writerows(good)
    with open(a.quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cfields); w.writeheader(); w.writerows(bad)

    contacts, tfields = read(a.contacts)
    with open(a.out_contacts, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tfields); w.writeheader(); w.writerows(contacts)

    say(f"wrote {a.out_cells}: {len(good)} scored conditions over "
        f"{len({r['pdb'] for r in good})} structures and "
        f"{len({r['method'] for r in good})} potentials")
    say(f"wrote {a.quarantine}: {len(bad)} refused")
    for r in bad:
        say(f"  QUARANTINED {r['pdb']} {r['method']} {r['condition']}: {r['reason']}")
    say(f"wrote {a.out_contacts}: {len(contacts)} rows")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
