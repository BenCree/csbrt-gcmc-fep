#!/usr/bin/env python3
"""Does weighting the network fit by between-replicate spread improve it?

EXPLORATORY, a dated and labelled REPLACEMENT for fep_edge_filter_retrospective,
whose hard edge filter was refuted (M1: 0.208 of random removals matched or beat
it). This design was chosen AFTER that result, so it carries no confirmatory
weight; it is the third check of FEP_SCATTER_DIAGNOSIS.md ("fit the network
weighted by the between-replicate spread rather than the formal MBAR
uncertainty") and has no free parameter.

Each replicate h is held out in turn. The two other replicates give, per edge,
d = ddG_a - ddG_b and a between-replicate variance d^2 / 2 (the sample variance
of two values). The held-out replicate supplies the ddG and its formal MBAR
sigma_h. Edge variance:

  baseline   sigma_h^2                      (the document's fit)
  spread     sigma_h^2 + d^2 / 2

Fit: weighted least squares, G(b) - G(a) = ddG, weight 1 / variance^0.5 on the
row, mean-centred, all 32 ligands. No edge is removed.

Random control: the d^2 / 2 values are permuted across edges (1000 draws), which
keeps their distribution and breaks which edge carries which. Null: zero
between-replicate variance, which must reproduce the baseline exactly.

Sign: ddG = G(state_b) - G(state_a), negative means state_b binds tighter.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

N_DRAWS = 1000
SEED = 20261128
REPLICATES = (1, 2, 3)


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def fit_network(ligands: list[str], edges: list[tuple[str, str, float, float]]) -> dict[str, float]:
    """Weighted least squares, mean-centred. `edges` are (a, b, ddg, sigma)."""
    index = {lig: i for i, lig in enumerate(ligands)}
    rows, rhs = [], []
    for a, b, ddg, sigma in edges:
        w = 1.0 / sigma
        row = np.zeros(len(ligands))
        row[index[b]], row[index[a]] = w, -w
        rows.append(row)
        rhs.append(w * ddg)
    rows.append(np.ones(len(ligands)))
    rhs.append(0.0)
    g, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
    return dict(zip(ligands, g))


def score(fit: dict[str, float], exp: dict[str, float]) -> tuple[float, float]:
    ligs = sorted(fit)
    pred = np.array([fit[x] for x in ligs])
    ref = np.array([exp[x] for x in ligs])
    pred, ref = pred - pred.mean(), ref - ref.mean()
    return float(spearmanr(pred, ref).statistic), float(np.sqrt(np.mean((pred - ref) ** 2)))


def weighted_score(ligs, exp, ends, ddg, sigma, extra_var):
    """Score the fit with variance sigma^2 + extra_var, edge by edge."""
    edges = [(ends[e][0], ends[e][1], ddg[e], float(np.sqrt(sigma[e] ** 2 + extra_var[e])))
             for e in sorted(ddg)]
    return score(fit_network(ligs, edges), exp)


def between_variance(ddg_a: dict[str, float], ddg_b: dict[str, float]) -> dict[str, float]:
    return {e: (ddg_a[e] - ddg_b[e]) ** 2 / 2.0 for e in ddg_a if e in ddg_b}


def run(args) -> int:
    base = Path(args.scatter_data)
    ends = {r["edge"]: (r["state_a"], r["state_b"]) for r in read_csv(base / "edges.csv")}
    exp = {r["ligand"]: float(r["dg_exp_kcal_mol"]) for r in read_csv(base / "ligands.csv")}
    doc = {int(k): float(v) for k, v in (p.split(":") for p in args.document_spearman.split(","))}
    by_rep: dict[int, dict] = {r: {"ddg": {}, "sigma": {}} for r in REPLICATES}
    quarantine = []
    for r in read_csv(base / "edge_replicates.csv"):
        rep = int(r["replicate"])
        if r["edge"] not in ends or rep not in by_rep:
            continue
        try:
            by_rep[rep]["ddg"][r["edge"]] = float(r["ddg_kcal_mol"])
            by_rep[rep]["sigma"][r["edge"]] = float(r["uncertainty_kcal_mol"])
        except ValueError:
            quarantine.append((rep, r["edge"], "non-numeric ddG or uncertainty"))
    ligs = sorted({x for e in ends.values() for x in e} & set(exp))
    rng = np.random.default_rng(SEED)
    folds, draws, ka = [], [], []

    for h in REPLICATES:
        train = [r for r in REPLICATES if r != h]
        ddg, sigma = by_rep[h]["ddg"], by_rep[h]["sigma"]
        vb_all = between_variance(by_rep[train[0]]["ddg"], by_rep[train[1]]["ddg"])
        edges_ok = sorted(set(ddg) & set(vb_all))
        ddg = {e: ddg[e] for e in edges_ok}
        vb = {e: vb_all[e] for e in edges_ok}
        zero = {e: 0.0 for e in edges_ok}
        rho_b, rmse_b = weighted_score(ligs, exp, ends, ddg, sigma, zero)
        rho_s, rmse_s = weighted_score(ligs, exp, ends, ddg, sigma, vb)
        rho_n, rmse_n = weighted_score(ligs, exp, ends, ddg, sigma, zero)
        folds.append({
            "fold": h, "n_edges": len(edges_ok), "n_ligands": len(ligs),
            "spearman_baseline": rho_b, "spearman_spread": rho_s,
            "delta_spearman": rho_s - rho_b, "spearman_improved": int(rho_s > rho_b),
            "rmse_baseline": rmse_b, "rmse_spread": rmse_s,
            "rmse_gain": rmse_b - rmse_s, "rmse_improved": int(rmse_s < rmse_b),
            "null_delta_spearman": rho_n - rho_b, "null_delta_rmse": rmse_n - rmse_b,
            "const_one": 1,
        })
        ka.append({"fold": h, "spearman_baseline": rho_b, "spearman_document": doc[h],
                   "abs_diff_to_document": abs(rho_b - doc[h])})
        values = np.array([vb[e] for e in edges_ok])
        for d in range(N_DRAWS):
            perm = dict(zip(edges_ok, rng.permutation(values)))
            rho_p, rmse_p = weighted_score(ligs, exp, ends, ddg, sigma, perm)
            draws.append({
                "draw": d, "fold": h, "delta_spearman": rho_p - rho_b,
                "beats_spearman": int(rho_p - rho_b >= rho_s - rho_b),
                "rmse_gain": rmse_b - rmse_p, "beats_rmse": int(rmse_b - rmse_p >= rmse_b - rmse_s),
            })

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("spread_folds.csv", folds), ("permutation_draws.csv", draws),
                       ("known_answer.csv", ka)):
        with open(out / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    with open(out / "quarantine.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["replicate", "item", "reason"])
        w.writerows(quarantine)
    with open(out / "receipt.json", "w") as fh:
        json.dump({"seed": SEED, "n_draws": N_DRAWS, "numpy": np.__version__,
                   "exploratory_replacement_for": "fep_edge_filter_retrospective"}, fh, indent=1)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scatter-data", required=True)
    ap.add_argument("--document-spearman", default="1:0.696,2:-0.061,3:0.042")
    ap.add_argument("--outdir", required=True)
    return run(ap.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
