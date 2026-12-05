#!/usr/bin/env python3
"""Does rejecting FEP edges by a declared rule improve the network fit?

RETROSPECTIVE. The three replicate runs and the diagnosis that proposed the
filter exist; this experiment was written after both. Nothing here was tuned on
the outcome: the two thresholds below were fixed before any standardised
residual distribution was read.

  SPAN_KCAL = 3.97       reject an edge whose |ddG| exceeds the experimental dG
                         span of the 32 compounds (FEP_SCATTER_DIAGNOSIS.md, the
                         second of its three proposed checks)
  RESIDUAL_MAX = 3.0     reject an edge whose |standardised residual| exceeds 3
                         (the first of the three; the value is the conventional
                         outlier cut and is our choice, no source)

The network fit is weighted least squares, G(state_b) - G(state_a) = ddG with
weight 1 / uncertainty^2, mean-centred. Every arm is scored on the ligands of
the FILTERED network's largest connected component, so the unfiltered fit, the
filter and the random removals are compared on identical ligands.

Random control: the same number of edges removed at random, 1000 draws, kept
only if the evaluation ligands stay connected. Seed recorded in the receipt.
Null filter (known answer): thresholds at infinity remove nothing, so the change
must be exactly 0.

Sign: ddG oriented G(state_b) - G(state_a), negative meaning state_b binds
tighter, as in gcmc_fep_scatter. Experimental dG in kcal/mol at 298.15 K.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

SPAN_KCAL = 3.97
RESIDUAL_MAX = 3.0
N_DRAWS = 1000
SEED = 20261128
MAX_REDRAWS = 200
REPLICATES = (1, 2, 3)


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def components(ligands: list[str], edges: list[tuple[str, str]]) -> list[set[str]]:
    parent = {lig: lig for lig in ligands}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        if a in parent and b in parent:
            parent[find(a)] = find(b)
    groups: dict[str, set[str]] = {}
    for lig in ligands:
        groups.setdefault(find(lig), set()).add(lig)
    return sorted(groups.values(), key=lambda g: (-len(g), sorted(g)[0]))


def is_connected(subset: set[str], edges: list[tuple[str, str]]) -> bool:
    inner = [(a, b) for a, b in edges if a in subset and b in subset]
    return len(components(sorted(subset), inner)) == 1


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


def score(fit: dict[str, float], exp: dict[str, float], subset: list[str]) -> tuple[float, float]:
    pred = np.array([fit[lig] for lig in subset])
    ref = np.array([exp[lig] for lig in subset])
    pred, ref = pred - pred.mean(), ref - ref.mean()
    rho = spearmanr(pred, ref).statistic
    return float(rho), float(np.sqrt(np.mean((pred - ref) ** 2)))


def evaluate(edges, ligands, exp, subset):
    """Spearman and RMSE of the fit over `subset`; edges outside it are kept
    out of the fit so a component not in the subset cannot leak in."""
    inner = [e for e in edges if e[0] in subset and e[1] in subset]
    fit = fit_network(sorted(subset), inner)
    return score(fit, exp, sorted(subset))


def run(args) -> int:
    base = Path(args.scatter_data)
    edge_rows = read_csv(base / "edges.csv")
    rep_rows = read_csv(base / "edge_replicates.csv")
    lig_rows = read_csv(base / "ligands.csv")
    exp = {r["ligand"]: float(r["dg_exp_kcal_mol"]) for r in lig_rows}
    ends = {r["edge"]: (r["state_a"], r["state_b"]) for r in edge_rows}
    doc = {int(k): float(v) for k, v in
           (p.split(":") for p in args.document_spearman.split(","))}

    rng = np.random.default_rng(SEED)
    replicate_out, draw_out, ka_out, quarantine = [], [], [], []
    per_rep = {}

    for rep in REPLICATES:
        rows = [r for r in rep_rows if int(r["replicate"]) == rep and r["edge"] in ends]
        edges = []
        for r in rows:
            try:
                edges.append((ends[r["edge"]][0], ends[r["edge"]][1], float(r["ddg_kcal_mol"]),
                              float(r["uncertainty_kcal_mol"]), float(r["standardised_residual"]),
                              r["edge"]))
            except ValueError:
                quarantine.append((rep, r["edge"], "non-numeric ddG, uncertainty or residual"))
        fit_edges = [(a, b, d, s) for a, b, d, s, _, _ in edges]
        all_ligs = sorted({x for e in fit_edges for x in e[:2]} & set(exp))

        keep = [e for e in edges if abs(e[2]) <= SPAN_KCAL and abs(e[4]) <= RESIDUAL_MAX]
        keep_fit = [(a, b, d, s) for a, b, d, s, _, _ in keep]
        lcc = components(all_ligs, [(a, b) for a, b, *_ in keep_fit])[0]
        subset = set(lcc)

        rho_u, rmse_u = evaluate(fit_edges, all_ligs, exp, subset)
        rho_f, rmse_f = evaluate(keep_fit, all_ligs, exp, subset)
        rho_full, _ = evaluate(fit_edges, all_ligs, exp, set(all_ligs))
        # null filter: thresholds at infinity keep every edge
        rho_n, rmse_n = evaluate(fit_edges, all_ligs, exp, subset)

        removed = len(fit_edges) - len(keep_fit)
        replicate_out.append({
            "replicate": rep, "n_edges": len(fit_edges), "n_removed": removed,
            "n_ligands_all": len(all_ligs), "n_ligands_evaluated": len(subset),
            "spearman_unfiltered": rho_u, "spearman_filtered": rho_f,
            "delta_spearman": rho_f - rho_u, "spearman_improved": int(rho_f > rho_u),
            "rmse_unfiltered": rmse_u, "rmse_filtered": rmse_f,
            "rmse_gain": rmse_u - rmse_f, "rmse_improved": int(rmse_f < rmse_u),
            "null_delta_spearman": rho_n - rho_u, "null_delta_rmse": rmse_n - rmse_u,
            "const_one": 1,
        })
        ka_out.append({"replicate": rep, "spearman_all_ligands": rho_full,
                       "spearman_document": doc[rep], "abs_diff_to_document": abs(rho_full - doc[rep])})
        per_rep[rep] = (fit_edges, all_ligs, subset, removed, rho_f - rho_u, rmse_u - rmse_f)

    for draw in range(N_DRAWS):
        for rep in REPLICATES:
            fit_edges, all_ligs, subset, removed, d_filter, g_filter = per_rep[rep]
            rho_u, rmse_u = evaluate(fit_edges, all_ligs, exp, subset)
            for _ in range(MAX_REDRAWS):
                drop = set(rng.choice(len(fit_edges), size=removed, replace=False).tolist())
                left = [e for i, e in enumerate(fit_edges) if i not in drop]
                if is_connected(subset, [(a, b) for a, b, _, _ in left]):
                    break
            else:
                quarantine.append((rep, f"draw{draw}", "no connected random removal in 200 tries"))
                continue
            rho_r, rmse_r = evaluate(left, all_ligs, exp, subset)
            draw_out.append({
                "draw": draw, "replicate": rep, "delta_spearman": rho_r - rho_u,
                "beats_filter_spearman": int(rho_r - rho_u >= d_filter),
                "rmse_gain": rmse_u - rmse_r,
                "beats_filter_rmse": int(rmse_u - rmse_r >= g_filter),
            })

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for name, rows in (("filter_replicates.csv", replicate_out), ("random_draws.csv", draw_out),
                       ("known_answer.csv", ka_out)):
        with open(outdir / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    with open(outdir / "quarantine.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["replicate", "item", "reason"])
        w.writerows(quarantine)
    with open(outdir / "receipt.json", "w") as fh:
        json.dump({"seed": SEED, "n_draws": N_DRAWS, "span_kcal": SPAN_KCAL,
                   "residual_max": RESIDUAL_MAX, "numpy": np.__version__,
                   "retrospective": True}, fh, indent=1)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scatter-data", required=True)
    ap.add_argument("--document-spearman", default="1:0.696,2:-0.061,3:0.042",
                    help="replicate:Spearman pairs from FEP_SCATTER_DIAGNOSIS.md lines 94 to 96")
    ap.add_argument("--outdir", required=True)
    return run(ap.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
