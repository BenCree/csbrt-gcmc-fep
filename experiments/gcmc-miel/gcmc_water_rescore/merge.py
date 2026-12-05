"""One table from the per-compound JSONs, with the failures kept as failures.

A task can exit 0 having written a well-formed file full of failures, which is
recorded in this repository as ERRORS #285. So the merge reads the `failed` flag
of every record and writes the failures to a quarantine table with their reason
rather than letting a short table look like a complete one.

The label, the cluster and the heavy-atom count travel INTO this table rather
than being joined later, because `claimcheck.relate` reads both columns of a
relationship from one file, and a verdict that depended on a join done somewhere
else would be a verdict nobody could recompute from the declared inputs.

THE RANDOM SCORE IS DRAWN HERE AND SEEDED. It is a dimension-matched Gaussian,
one per compound, and it is the design's own null: whatever correlation it
reaches is what this cohort produces from nothing.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np


def main() -> int:
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indir", required=True)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--quarantine", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--seed", type=int, default=20260919)
    args = parser.parse_args()

    cohort = pd.read_csv(args.cohort)
    records = [json.loads(p.read_text())
               for p in sorted(pathlib.Path(args.indir).glob("*.json"))]
    if not records:
        print(f"no records in {args.indir}")
        return 1

    frame = pd.DataFrame(records)
    failed = frame[frame.failed]
    frame = frame[~frame.failed].drop(columns=["failed", "reason"])

    rng = np.random.default_rng(args.seed)
    frame["random_score"] = rng.normal(size=len(frame))

    # THE ERROR AGAINST THE DEPOSITED WATERS, which is the primary quantity.
    # Every arm is scored by the same model on the same pocket and pose, so the
    # scorer's own error is common to all of them and cancels here; what is left
    # is the effect of where the waters are. The signed difference travels too,
    # because an arm that is uniformly too negative is a different failure from
    # one that scatters, and an absolute value hides which.
    if "e_int_crystal" in frame:
        for arm in [c[len("e_int_"):] for c in frame.columns
                    if c.startswith("e_int_") and c != "e_int_crystal"]:
            delta = frame[f"e_int_{arm}"] - frame.e_int_crystal
            frame[f"err_{arm}"] = delta
            frame[f"abs_err_{arm}"] = delta.abs()

    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False)

    quarantine = pathlib.Path(args.quarantine)
    quarantine.parent.mkdir(parents=True, exist_ok=True)
    with quarantine.open("w") as handle:
        handle.write("compound_group,reason\n")
        for row in failed.itertuples():
            handle.write(f'"{row.compound_group}","{row.reason}"\n')

    arms = [c[len("e_int_"):] for c in frame.columns if c.startswith("e_int_")]
    lines = [
        f"{len(records)} records read, {len(frame)} scored, {len(failed)} failed",
        f"cohort declared {len(cohort)}, so {len(cohort) - len(records)} not yet run",
        f"{frame.butina_cluster.nunique()} Butina clusters",
        f"arms: {', '.join(arms)}",
    ]
    for arm in arms:
        values = frame[f"e_int_{arm}"]
        waters = frame.get(f"n_waters_{arm}")
        lines.append(
            f"  {arm:8s} median {values.median():8.2f} kcal/mol, "
            f"{int((values > 0).sum())} positive, "
            f"waters median {waters.median():.0f}" if waters is not None else
            f"  {arm:8s} median {values.median():8.2f} kcal/mol")
    # Every water arm must have placed the same count as every other, or the
    # comparison is confounded by number and not only by position.
    counts = [c for c in frame.columns if c.startswith("n_waters_") and c != "n_waters_dry"]
    if len(counts) > 1:
        same = frame[counts].nunique(axis=1).eq(1).mean()
        lines.append(f"water counts match across the water arms on "
                     f"{100 * same:.1f}% of compounds")

    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
