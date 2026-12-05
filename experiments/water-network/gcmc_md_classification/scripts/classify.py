"""GCMC sites as a classifier of MD water occupancy: TP, FP, FN, TN, F1 and MCC per receptor.

Registered in ../context.toml on 2026-10-21 before this file existed; lab book in ../LOG.md.

Universe: rows of kind 'site' (GCMC occupancy >= 0.2) in gcmc_md_water/data/md_sites.csv.
Predicted positive: gcmc_occupancy >= `pred`; truth positive: md_occupancy >= `truth`.
Null: `perms` seeded permutations of the truth labels within the receptor.
UNITS: counts of sites; F1, MCC dimensionless.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def cells(pred: np.ndarray, truth: np.ndarray) -> dict:
    pred = np.asarray(pred, bool)
    truth = np.asarray(truth, bool)
    tp = int((pred & truth).sum()); fp = int((pred & ~truth).sum())
    fn = int((~pred & truth).sum()); tn = int((~pred & ~truth).sum())
    return dict(tp=tp, fp=fp, fn=fn, tn=tn)


def scores(c: dict) -> dict:
    tp, fp, fn, tn = c["tp"], c["fp"], c["fn"], c["tn"]
    den = 2 * tp + fp + fn
    f1 = 2 * tp / den if den else float("nan")
    precision = tp / (tp + fp) if (tp + fp) else float("nan")
    recall = tp / (tp + fn) if (tp + fn) else float("nan")
    m = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    mcc = (tp * tn - fp * fn) / np.sqrt(m) if m > 0 else 0.0
    return dict(f1=f1, precision=precision, recall=recall, mcc=float(mcc), accuracy=(tp + tn) / max(1, tp + fp + fn + tn))


def null_f1(pred: np.ndarray, truth: np.ndarray, perms: int, rng: np.random.Generator) -> float:
    out = []
    for _ in range(perms):
        out.append(scores(cells(pred, rng.permutation(truth)))["f1"])
    return float(np.nanmean(out))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--pred", type=float, default=0.5)
    ap.add_argument("--truth", type=float, default=0.5)
    ap.add_argument("--perms", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261021)
    a = ap.parse_args()
    d = pd.read_csv(a.sites)
    d = d[d.kind == "site"]
    rng = np.random.default_rng(a.seed)
    rows = []
    for code, g in d.groupby("receptor", sort=True):
        pred = g.gcmc_occupancy.to_numpy() >= a.pred
        truth = g.md_occupancy.to_numpy() >= a.truth
        c = cells(pred, truth)
        s = scores(c)
        prev = float(truth.mean())
        known = scores(cells(truth, truth))["f1"] if truth.any() else float("nan")
        row = dict(receptor=code, n_sites=len(g), n_pred=int(pred.sum()), n_md_occupied=int(truth.sum()), **c, **s,
                   f1_null=null_f1(pred, truth, a.perms, rng), base_rate=prev, f1_all_positive=(2 * prev / (1 + prev)),
                   f1_known=known, cells_sum_ok=float(sum(c.values()) == len(g)), constant_zero=0.0)
        row["f1_gcmc"] = row["f1"]
        row["d_f1_vs_null"] = row["f1"] - row["f1_null"]
        row["d_prec_vs_base"] = (row["precision"] - prev) if not np.isnan(row["precision"]) else float("nan")
        rows.append(row)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(f"{len(rows)} receptors scored")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
