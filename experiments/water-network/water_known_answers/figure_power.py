"""The power statement as a figure: what N systems can and cannot resolve.

Drawn before any water term exists, because the cheapest way to learn that a
cohort cannot answer a question is to work it out in advance.

  left   The hard floor. The smallest two-sided p a PERFECT Spearman correlation
         can reach against the exact permutation null, against N. It crosses 0.05
         between four and five systems, so a cohort of four cannot reach
         significance however good the method is.
  right  The bootstrap interval width against N, simulated at a true rho of 0.8,
         with `claimcheck.relate`'s own threshold of 1.0 marked. Below that line
         a verdict is possible; above it every verdict is `unverifiable` by
         construction. The vertical line is the cohort this project assembled.
"""
from __future__ import annotations

import argparse
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--power", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--max-informative-width", type=float, default=1.0)
    ap.add_argument("--png", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    rows = list(csv.DictReader(open(a.power)))
    cohort = list(csv.DictReader(open(a.cohort)))
    n_have = len({r["system"] for r in cohort})

    n = [int(r["n_systems"]) for r in rows]
    p = [float(r["min_two_sided_p"]) for r in rows]
    w = [float(r["ci_width_median"]) for r in rows]

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6))

    ax = axes[0]
    ax.plot(n, p, "o-", color="#c0392b", ms=5)
    ax.axhline(0.05, color="#333333", ls="--", lw=1.2, label="p = 0.05")
    ax.set_yscale("log")
    ax.set_xlabel("independent systems N")
    ax.set_ylabel("smallest two-sided p a PERFECT ranking can reach")
    ax.set_title("A. the permutation floor", loc="left", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    if n_have:
        ax.axvline(n_have, color="#2e7d32", lw=1.4)
        ax.text(n_have + 0.2, max(p) * 0.5, f"this cohort, N = {n_have}",
                color="#2e7d32", fontsize=8, rotation=90, va="top")

    ax = axes[1]
    ax.plot(n, w, "o-", color="#4878a8", ms=5)
    ax.axhline(a.max_informative_width, color="#333333", ls="--", lw=1.2,
               label=f"claimcheck calls wider than {a.max_informative_width}\n"
                     "uninformative")
    ax.set_xlabel("independent systems N")
    ax.set_ylabel("median 95% bootstrap interval width on Spearman's rho")
    ax.set_title("B. what an interval would look like", loc="left", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    if n_have:
        ax.axvline(n_have, color="#2e7d32", lw=1.4)

    first_p = next((r["n_systems"] for r in rows
                    if float(r["min_two_sided_p"]) <= 0.05), "never")
    first_w = "never"
    for i, r in enumerate(rows):
        if all(int(x["interval_informative"]) for x in rows[i:]):
            first_w = r["n_systems"]
            break
    fig.suptitle(
        f"Power before the data. Simulated at true rho = 0.8, resampling systems. "
        f"A perfect ranking reaches p <= 0.05 at N = {first_p}; an interval becomes "
        f"informative at N = {first_w}. This cohort has N = {n_have}.", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(a.png, dpi=170)
    say(f"wrote {a.png}")
    say(f"p <= 0.05 first at N = {first_p}; width informative first at N = {first_w}; "
        f"cohort N = {n_have}")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
