"""Merge sharded scoring output into one table, quarantining impossible energies.

WHY A QUARANTINE AND NOT A FILTER. A large finite interaction energy is a result
to examine; a value of order 1e7 kcal/mol is a failed calculation wearing the
same column name. The band is one-sided in neither direction because both signs
occur, and every excluded row is written to its own table with its value, so the
exclusion is a row a reader can audit rather than a silence.

The default band is the one `cluster/check_a71_score.py` already applies when it
reports the dry energy range, so the acceptance check and the merge agree about
what is impossible rather than each having a private opinion.
"""

from __future__ import annotations

import argparse
import csv
import glob
import pathlib
import sys


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--quarantine", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--key", default="mace_asis_kcal_mol")
    parser.add_argument("--low", type=float, default=-2000.0)
    parser.add_argument("--high", type=float, default=200.0)
    args = parser.parse_args()

    paths = sorted(glob.glob(f"{args.shards}/shard*.csv"))
    rows, fields = [], None
    for path in paths:
        with open(path) as handle:
            block = list(csv.DictReader(handle))
        if block:
            fields = fields or list(block[0])
            rows.extend(block)
    if not rows:
        print(f"FAIL: no rows under {args.shards}")
        return 1

    kept, dropped = [], []
    for row in rows:
        try:
            value = float(row[args.key])
        except (TypeError, ValueError):
            dropped.append({**row, "reason": f"{args.key} is not a number"})
            continue
        if not (args.low <= value <= args.high):
            dropped.append({**row, "reason": f"{args.key} = {value:.1f} kcal/mol "
                                             f"outside [{args.low}, {args.high}], "
                                             f"a failed calculation not a result"})
            continue
        kept.append(row)

    for path, block, extra in ((args.out, kept, []),
                               (args.quarantine, dropped, ["reason"])):
        out = pathlib.Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=(fields or []) + extra)
            writer.writeheader()
            writer.writerows(block)

    lines = [f"{len(rows)} rows merged from {len(paths)} shards",
             f"{len(kept)} kept to {args.out}",
             f"{len(dropped)} quarantined to {args.quarantine}"]
    lines.extend(f"  {d['system']}: {d['reason']}" for d in dropped)
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
