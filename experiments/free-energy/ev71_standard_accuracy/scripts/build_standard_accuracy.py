#!/usr/bin/env python3
"""Build data/ligands.csv and figures/standard_vs_exp.png for ev71_standard_accuracy."""
from __future__ import annotations

import argparse
import csv
import math
import random
from pathlib import Path

import numpy as np
from rdkit import Chem

SIGMA_FLOOR_KCAL = 0.01
PERM_SEED = 20261205


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def mid_ranks(values: list[float]) -> list[float]:
    """1-based average ranks with ties sharing their mean position."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def rank_residuals(values: list[float], covariate: list[float]) -> list[float]:
    """OLS residuals of mid_ranks(values) regressed on [1, mid_ranks(covariate)]."""
    ry = np.asarray(mid_ranks(values), dtype=float)
    rz = np.asarray(mid_ranks(covariate), dtype=float)
    design = np.column_stack([np.ones_like(rz), rz])
    beta, *_ = np.linalg.lstsq(design, ry, rcond=None)
    return (ry - design @ beta).tolist()


def solve_wls_network(
    ligands: list[str],
    edges: list[tuple[str, str, float, float]],
) -> dict[str, float]:
    """Weighted least-squares solve of G[b] - G[a] = ddg with weights 1/sigma^2 and zero-mean gauge."""
    if not ligands or not edges:
        raise ValueError("ligands and edges must be non-empty")
    index = {lig: i for i, lig in enumerate(ligands)}
    n = len(ligands)
    m = len(edges)
    a_mat = np.zeros((m, n), dtype=float)
    y_vec = np.zeros(m, dtype=float)
    w_vec = np.zeros(m, dtype=float)
    for k, (lig_a, lig_b, ddg, sigma) in enumerate(edges):
        if not (math.isfinite(ddg) and math.isfinite(sigma) and sigma > 0):
            raise ValueError(f"invalid edge ({lig_a}, {lig_b}): ddg={ddg}, sigma={sigma}")
        a_mat[k, index[lig_b]] += 1.0
        a_mat[k, index[lig_a]] -= 1.0
        y_vec[k] = ddg
        w_vec[k] = 1.0 / max(sigma, SIGMA_FLOOR_KCAL)
    aw = a_mat * w_vec[:, None]
    yw = y_vec * w_vec
    gauge = np.ones((1, n), dtype=float) * 1e3
    mat = np.vstack([aw, gauge])
    rhs = np.concatenate([yw, [0.0]])
    dg, *_ = np.linalg.lstsq(mat, rhs, rcond=None)
    dg = dg - float(np.mean(dg))
    return {lig: float(val) for lig, val in zip(ligands, dg, strict=True)}


def pool_edges_inverse_variance(
    ends: dict[str, tuple[str, str]],
    rep_data: dict[int, dict[str, tuple[float, float]]],
) -> list[tuple[str, str, float, float]]:
    """Combine replicate ddG estimates per edge by inverse-variance weighting (1/sigma^2)."""
    pooled: list[tuple[str, str, float, float]] = []
    for edge in sorted(ends):
        lig_a, lig_b = ends[edge]
        num = 0.0
        den = 0.0
        for rep in sorted(rep_data):
            if edge not in rep_data[rep]:
                raise ValueError(f"edge {edge!r} missing from replicate {rep}")
            ddg, sigma = rep_data[rep][edge]
            s_eff = max(sigma, SIGMA_FLOOR_KCAL)
            w = 1.0 / (s_eff * s_eff)
            num += w * ddg
            den += w
        pooled.append((lig_a, lig_b, num / den, math.sqrt(1.0 / den)))
    return pooled


def shift_to_target_mean(
    values: dict[str, float],
    target: dict[str, float],
) -> dict[str, float]:
    """Shift predicted dG so its mean over shared ligands equals mean(target)."""
    shared = sorted(set(values) & set(target))
    if not shared:
        raise ValueError("no shared ligands to align mean")
    mean_v = sum(values[k] for k in shared) / len(shared)
    mean_t = sum(target[k] for k in shared) / len(shared)
    offset = mean_t - mean_v
    return {k: values[k] + offset for k in values}


def heavy_atom_count(smiles: str) -> int:
    """Count heavy atoms from SMILES via RDKit."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparseable SMILES: {smiles!r}")
    return int(mol.GetNumHeavyAtoms())


def draw_parity_figure(
    rows: list[dict[str, object]],
    out_png: Path,
) -> Path:
    """Draw Nature-compliant two-series parity scatter with zero extra words on the canvas."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mm = 1.0 / 25.4
    fig_w, fig_h = 183 * mm, 120 * mm
    xs = [float(r["dg_exp_kcal_mol"]) for r in rows]
    y_fep = [float(r["fep_pooled_dg_kcal_mol"]) for r in rows]
    y_rowan = [float(r["rowan_docking_am1bcc_0local_dg_kcal_mol"]) for r in rows]

    with matplotlib.rc_context({"font.size": 7.0}):
        fig, ax = plt.subplots(figsize=(fig_w, fig_h))
        ax.plot(xs, y_fep, "o", ms=4.5, alpha=0.85, color="#333333", label="fep-runs pooled")
        ax.plot(xs, y_rowan, "^", ms=4.5, alpha=0.75, color="#8c8c8c", label="Rowan docking_am1bcc_0local")
        lo = min(min(xs), min(y_fep), min(y_rowan))
        hi = max(max(xs), max(y_fep), max(y_rowan))
        ax.plot([lo, hi], [lo, hi], "k-", lw=0.6, label="y = x")
        ax.set_xlabel("experimental dG (kcal/mol)")
        ax.set_ylabel("predicted dG (kcal/mol)")
        ax.grid(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.minorticks_off()
        ax.tick_params(which="both", top=False, right=False)
        ax.legend(loc="best", frameon=False)
        fig.tight_layout(pad=0.4)
        out_png.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_png, dpi=300)
        plt.close(fig)

    commentary = out_png.with_suffix(".commentary.md")
    commentary.write_text(
        "# standard_vs_exp\n\n"
        "Parity scatter of predicted binding free energy against experimental binding free energy "
        "across the 32 EV-A71 2A pyrrolidines.\n\n"
        "System: OpenBind EV-A71 2A pyrrolidine benchmark (32 ligands, 51 edges, 3 replicates). "
        "Each point is one ligand.\n\n"
        "Filled dark circles show the inverse-variance pooled fep-runs WLS network solve, "
        "mean-centred to experimental dG (kcal/mol). Grey triangles show Rowan Scientific's "
        "released docking_am1bcc_0local shifted predictions (kcal/mol). The solid black line "
        "is y = x (0.6 pt). No error bars, titles, grids, or annotations are drawn on the canvas; "
        "adjudicated estimates, 95% bootstrap intervals, p values, and R squared values live in "
        "results/claims.json.\n",
        encoding="utf-8",
    )
    return commentary


def build_table(edges_path: Path, edge_reps_path: Path, rowan_path: Path) -> list[dict[str, object]]:
    """Solve networks, merge with Rowan and heavy-atom count, and return 32 ligand rows."""
    edge_rows = read_csv(edges_path)
    rep_rows = read_csv(edge_reps_path)
    rowan_rows = read_csv(rowan_path)

    ends: dict[str, tuple[str, str]] = {}
    ddg_check: dict[tuple[str, int], float] = {}
    for r in edge_rows:
        e = r["edge"].strip()
        ends[e] = (r["state_a"].strip(), r["state_b"].strip())
        for rep in (1, 2, 3):
            ddg_check[(e, rep)] = float(r[f"ddg_rep{rep}"])

    rep_data: dict[int, dict[str, tuple[float, float]]] = {1: {}, 2: {}, 3: {}}
    for r in rep_rows:
        e = r["edge"].strip()
        rep = int(r["replicate"])
        ddg = float(r["ddg_kcal_mol"])
        sigma = float(r["uncertainty_kcal_mol"])
        if (e, rep) in ddg_check and abs(ddg - ddg_check[(e, rep)]) > 1e-4:
            raise ValueError(f"ddG mismatch on {e} rep{rep}: {ddg} vs {ddg_check[(e, rep)]}")
        rep_data[rep][e] = (ddg, sigma)

    rowan_by_lig: dict[str, dict[str, str]] = {r["ligand_name"].strip(): r for r in rowan_rows}
    ligands = sorted(rowan_by_lig)
    if len(ligands) != 32:
        raise ValueError(f"expected 32 ligands in Rowan table, got {len(ligands)}")

    dg_exp = {lig: float(rowan_by_lig[lig]["experimental_delta_g_kcal_mol"]) for lig in ligands}
    rowan_best = {lig: float(rowan_by_lig[lig]["docking_am1bcc_0local_shifted_delta_g_kcal_mol"]) for lig in ligands}
    n_heavy = {lig: heavy_atom_count(rowan_by_lig[lig]["smiles"]) for lig in ligands}
    neg_heavy = {lig: -float(n_heavy[lig]) for lig in ligands}

    rep_solves = {}
    for rep in (1, 2, 3):
        rep_edges = [(ends[e][0], ends[e][1], *rep_data[rep][e]) for e in sorted(ends)]
        rep_solves[rep] = shift_to_target_mean(solve_wls_network(ligands, rep_edges), dg_exp)

    pooled_edges = pool_edges_inverse_variance(ends, rep_data)
    pooled_solve = shift_to_target_mean(solve_wls_network(ligands, pooled_edges), dg_exp)

    exp_list = [dg_exp[lig] for lig in ligands]
    fep_list = [pooled_solve[lig] for lig in ligands]
    rowan_list = [rowan_best[lig] for lig in ligands]
    size_list = [neg_heavy[lig] for lig in ligands]

    res_exp = rank_residuals(exp_list, size_list)
    res_fep = rank_residuals(fep_list, size_list)
    res_rowan = rank_residuals(rowan_list, size_list)

    perm_exp = list(exp_list)
    random.Random(PERM_SEED).shuffle(perm_exp)

    rows: list[dict[str, object]] = []
    for i, lig in enumerate(ligands):
        rows.append({
            "ligand": lig,
            "experimental_pKD": f"{float(rowan_by_lig[lig]['experimental_pKD']):.6f}",
            "dg_exp_kcal_mol": f"{dg_exp[lig]:.6f}",
            "fep_pooled_dg_kcal_mol": f"{pooled_solve[lig]:.6f}",
            "fep_pooled_copy_dg_kcal_mol": f"{pooled_solve[lig]:.6f}",
            "fep_rep1_dg_kcal_mol": f"{rep_solves[1][lig]:.6f}",
            "fep_rep2_dg_kcal_mol": f"{rep_solves[2][lig]:.6f}",
            "fep_rep3_dg_kcal_mol": f"{rep_solves[3][lig]:.6f}",
            "rowan_docking_am1bcc_0local_dg_kcal_mol": f"{rowan_best[lig]:.6f}",
            "n_heavy": n_heavy[lig],
            "neg_heavy_atoms": f"{neg_heavy[lig]:.1f}",
            "resid_dg_exp_given_size": f"{res_exp[i]:.6f}",
            "resid_fep_pooled_given_size": f"{res_fep[i]:.6f}",
            "resid_rowan_given_size": f"{res_rowan[i]:.6f}",
            "dg_exp_permuted_kcal_mol": f"{perm_exp[i]:.6f}",
        })
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--edges", type=Path, required=True)
    ap.add_argument("--edge-reps", type=Path, required=True)
    ap.add_argument("--rowan", type=Path, required=True)
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--out-fig", type=Path, required=True)
    args = ap.parse_args()

    rows = build_table(args.edges, args.edge_reps, args.rowan)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    draw_parity_figure(rows, args.out_fig)
    print(f"wrote {len(rows)} rows to {args.out_csv} and figure to {args.out_fig}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
