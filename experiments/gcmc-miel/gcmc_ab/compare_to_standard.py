"""Put the GCMC arm's edges beside the standard's, one row per shared edge.

`relate` computes correlations between two columns of one file and nothing else,
so the question "does GCMC move the free energy" has to be MADE a correlation:
two columns, ddg under each protocol, one row per edge. A correlation of 1.0
means the sampler changed nothing.

The comparison is only readable against its own noise floor, which is why this
also writes the standard's replicate-against-replicate table. Three replicates of
the standard protocol on this network span Spearman -0.061 to +0.696 against
experiment, so a GCMC arm that differs from the standard by less than the
standard differs from itself has demonstrated nothing.

Both edge tables are arguments. The standard's lives in
`results/paros/rowanfep/edges.csv` and carries many arms; the arm to use is named
rather than guessed, because picking the first arm in a file is how a comparison
silently changes what it compares.
"""
from __future__ import annotations

import argparse, csv, statistics as st, sys
from collections import defaultdict
from pathlib import Path


def load(path, arms=None):
    """{edge_id: {arm: (ddg, unc)}} for rows that carry a usable free energy."""
    out = defaultdict(dict)
    with open(path) as fh:
        for r in csv.DictReader(fh):
            if arms and r["arm"] not in arms:
                continue
            try:
                ddg = float(r["ddg_kcal_mol"])
            except (TypeError, ValueError):
                continue
            try:
                unc = float(r.get("uncertainty_kcal_mol") or "nan")
            except ValueError:
                unc = float("nan")
            out[r["edge_id"]][r["arm"]] = (ddg, unc)
    return out


def mean_over_reps(byedge):
    """One number per edge, averaged over whatever replicates that edge has."""
    return {e: (st.mean(v[0] for v in arms.values()), len(arms))
            for e, arms in byedge.items() if arms}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gcmc-edges", required=True)
    ap.add_argument("--standard-edges", required=True)
    ap.add_argument("--standard-arms", required=True,
                    help="comma-separated arm names to take as the standard")
    ap.add_argument("--paired", required=True)
    ap.add_argument("--replicate-null", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    std_arms = [x.strip() for x in a.standard_arms.split(",") if x.strip()]
    gcmc = load(a.gcmc_edges)
    std = load(a.standard_edges, arms=set(std_arms))
    say(f"gcmc edges: {len(gcmc)}   standard edges: {len(std)} over arms {std_arms}")

    g, s = mean_over_reps(gcmc), mean_over_reps(std)
    shared = sorted(set(g) & set(s))
    say(f"shared edges: {len(shared)}")

    with open(a.paired, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["edge_id", "ddg_gcmc", "ddg_standard",
                                           "n_reps_gcmc", "n_reps_standard", "diff"])
        w.writeheader()
        for e in shared:
            w.writerow({"edge_id": e, "ddg_gcmc": g[e][0], "ddg_standard": s[e][0],
                        "n_reps_gcmc": g[e][1], "n_reps_standard": s[e][1],
                        "diff": g[e][0] - s[e][0]})

    # THE NOISE FLOOR. The same protocol against itself, replicate 1 vs 2, on the
    # same edges. Anything the GCMC comparison shows has to beat this to mean
    # something, and it is written as a separate table so a claim can be
    # registered against it in the same units.
    pairs = []
    for e, arms in std.items():
        got = sorted(arms)
        if len(got) >= 2:
            pairs.append({"edge_id": e, "ddg_rep_a": arms[got[0]][0],
                          "ddg_rep_b": arms[got[1]][0],
                          "arm_a": got[0], "arm_b": got[1],
                          "diff": arms[got[0]][0] - arms[got[1]][0]})
    with open(a.replicate_null, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["edge_id", "arm_a", "arm_b",
                                           "ddg_rep_a", "ddg_rep_b", "diff"])
        w.writeheader(); w.writerows(pairs)

    if shared:
        d = [g[e][0] - s[e][0] for e in shared]
        say(f"paired difference, GCMC minus standard: median {st.median(d):+.3f} kcal/mol, "
            f"median |diff| {st.median([abs(x) for x in d]):.3f}, n = {len(d)} edges")
    if pairs:
        dn = [p["diff"] for p in pairs]
        say(f"noise floor, standard rep vs rep:        median {st.median(dn):+.3f} kcal/mol, "
            f"median |diff| {st.median([abs(x) for x in dn]):.3f}, n = {len(dn)} edges")
    say(f"wrote {a.paired} and {a.replicate_null}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
