#!/usr/bin/env python
"""Which grand canonical runs are a different method from the rest, with a reason each.

    python gcmc_quarantine.py --timings data/gcmc/*/timing.json \
        --max-drift 2.0 --out data/gcmc_quarantine.csv --report logs/gcmc_quarantine.txt

NOTHING IS DROPPED HERE. Every receptor gets a row and a `quarantined` flag with
a stated reason, and the analysis reports the headline difference with and
without them. A quarantine table is a record, not a decision: dropping a run
silently is how a cohort becomes whatever survived a filter nobody wrote down.

TWO REASONS, both declared before the campaign finished.

`zero_accepted_moves`. Candidate insertions and deletions are accepted a median
5 times in 8,000 across this campaign, which is low but not nothing. A run that
accepted ZERO is not a low-acceptance grand canonical simulation, it is
molecular dynamics with a grand canonical move that never fired, and its
hydration map was produced by a different method from the other receptors'.
That distinction cannot be read off the site file without this column.

`equilibration_drift`. The mean waters in the sphere over the second half of
production minus the first half. A pocket still filling biases every
late-filling site's occupancy low, and occupancy is what the selection ranks on.
At 40 ps of relaxation one pilot receptor drifted +3.9 waters; at the shipped
120 ps the campaign median is about +0.2, and this flags the tail.

WHAT ONE ROW MEANS. One receptor's grand canonical run: whether it is
quarantined, why, and the two numbers the reasons are read from.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--timings", nargs="+", required=True, type=Path)
    p.add_argument("--max-drift", type=float, default=2.0)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    return p.parse_args(argv)


def classify(n_accepted: int, drift: float, max_drift: float) -> str:
    """The reasons, in a fixed order so a row's label does not depend on ordering."""
    reasons = []
    if n_accepted == 0:
        reasons.append("zero_accepted_moves")
    if abs(drift) > max_drift:
        # The reason is CATEGORICAL and the magnitude lives in its own column.
        # Folding the value into the label gives every row its own category and
        # makes a count of reasons a count of rows.
        reasons.append("equilibration_drift")
    return ";".join(reasons)


def main(argv=None) -> int:
    a = parse_args(argv)
    rows = []
    for t in a.timings:
        d = json.loads(Path(t).read_text())
        drift = d["mean_waters_second_half"] - d["mean_waters_first_half"]
        reason = classify(int(d["gcmc_moves_accepted"]), drift, a.max_drift)
        rows.append(dict(
            receptor=Path(t).parent.name,
            quarantined=bool(reason),
            reason=reason,
            gcmc_moves_accepted=int(d["gcmc_moves_accepted"]),
            gcmc_moves_attempted=int(d["gcmc_moves_attempted"]),
            acceptance_rate=float(d["acceptance_rate"]),
            drift_waters=float(drift),
            mean_waters_in_sphere=float(d["mean_waters_in_sphere"]),
            n_sites=int(d["n_sites"]),
            seconds_total=float(d["seconds_total"])))
    df = pd.DataFrame(rows).sort_values("receptor")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)

    q = df[df.quarantined]
    lines = [f"{len(df)} receptors, {len(q)} quarantined "
             f"({100*len(q)/max(len(df),1):.1f}%)", ""]
    for reason, g in q.groupby(q.reason.str.split(";").str[0]):
        lines.append(f"  {reason}: {len(g)} receptors")
        for _, r in g.head(12).iterrows():
            lines.append(f"    {r.receptor}  accepted {r.gcmc_moves_accepted}"
                         f"/{r.gcmc_moves_attempted}  drift {r.drift_waters:+.2f}"
                         f"  sites {r.n_sites}")
        if len(g) > 12:
            lines.append(f"    ... {len(g)-12} more")
    lines += ["",
              f"acceptance over all runs: median {df.gcmc_moves_accepted.median():.0f} "
              f"of {df.gcmc_moves_attempted.median():.0f}, range "
              f"{df.gcmc_moves_accepted.min()} to {df.gcmc_moves_accepted.max()}",
              f"drift: median {df.drift_waters.median():+.2f} waters, "
              f"{int((df.drift_waters.abs() > a.max_drift).sum())} beyond "
              f"{a.max_drift}",
              "",
              "Nothing is dropped on this table. The analysis reports the "
              "headline difference with and without these receptors' cells, and "
              "the difference between those two numbers is the finding, not the "
              "quarantine itself."]
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
