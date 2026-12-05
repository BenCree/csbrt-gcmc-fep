"""pymser (MSER equilibration detection, Lopes et al.) on a GCMC water-count trace.

    python equil_pymser.py counts.txt [--min-uncorr 50] [--alpha 0.05]

Prints one JSON line: t0, n, the ADF statistic and p value on the data after
t0, the uncorrelated sample count, the autocorrelation time, the average and its
uSD uncertainty, and `settled`, which is true when t0 lies in the first half of
the trace, the ADF test calls the post-t0 series stationary at p < alpha, and at
least --min-uncorr uncorrelated samples follow t0. Run in its own environment
(mdwater), because pymser needs statsmodels and pandas and the grand
environment's pandas does not import on thira.
"""
import argparse
import json
import sys

import numpy as np


def judge(counts, min_uncorr=50, alpha=0.05) -> dict:
    import pymser
    x = np.asarray(counts, float)
    r = pymser.equilibrate(x, LLM=False, batch_size=1, ADF_test=True, uncertainty="uSD", print_results=False)
    t0 = int(np.asarray(r["t0"]).item())
    out = dict(n=len(x), t0=t0, adf=float(r["adf"]), pvalue=float(r["pvalue"]),
               uncorr_samples=float(r["uncorr_samples"]), ac_time=float(r["ac_time"]),
               average=float(r["average"]), uncertainty=float(np.asarray(r["uncertainty"]).item()))
    out["settled"] = bool(t0 <= len(x) / 2 and out["pvalue"] < alpha and out["uncorr_samples"] >= min_uncorr)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("counts")
    ap.add_argument("--min-uncorr", type=float, default=50)
    ap.add_argument("--alpha", type=float, default=0.05)
    a = ap.parse_args()
    print(json.dumps(judge(np.loadtxt(a.counts), a.min_uncorr, a.alpha)))
    sys.exit(0)
