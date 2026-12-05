"""F1 of GCMC water placement against deposited crystal waters, per receptor.

Registered in ../context.toml on 2026-10-21 before this file existed; the lab-book
entry is in ../LOG.md.

QUESTION. Counted as true positives, false positives and false negatives, does GCMC
placement beat a random control and the polar-contact standard? One number is one
receptor's F1 for one arm; nothing here is averaged across receptors.

DEFINITIONS. Predicted points are matched to deposited waters ONE TO ONE: a Hungarian
assignment on distance, only pairs within `cutoff` (1.4 A, inherited). TP is a matched
pair, FP an unmatched predicted point, FN an unmatched deposited water,
F1 = 2TP / (2TP + FP + FN). The stored recall (water_placement) counts a water as found
if ANY site is within the cutoff, so one site can cover several; one-to-one recall can
never exceed it (a known answer). True negatives do not exist for placement in
continuous space, so there is no accuracy and no MCC.

ARMS. GCMC: sites at occupancy >= 0.5. Standard: the polar-contact points stored with
the sites. Random: `draws` seeded draws of as many points as GCMC has, uniform in the
water-accessible volume, regenerated here (new seed) because the stored draws were not
kept. Ligand-aware: drop predicted points within `clearance` A of a ligand heavy atom,
for every arm alike. Known answer: the deposited waters used as predictions.

UNITS. Angstrom for distances; counts; F1 dimensionless. A receptor with no deposited
water has no F1 and goes to the exclusion table with its reason; a receptor whose
stored recall does not reproduce from the stored coordinates is quarantined the same
way, never silently dropped.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

PLACEMENT_DIR = "/home/ben/code/projects/water-network/gcmc-miel/water_placement"


def match_one_to_one(pred: np.ndarray, crystal: np.ndarray, cutoff: float) -> int:
    """Maximum one-to-one matching, counting only pairs within cutoff. Returns TP."""
    pred = np.asarray(pred, float).reshape(-1, 3)
    crystal = np.asarray(crystal, float).reshape(-1, 3)
    if len(pred) == 0 or len(crystal) == 0:
        return 0
    d = np.linalg.norm(pred[:, None, :] - crystal[None, :, :], axis=2)
    ok = d <= cutoff
    # maximise the number of admissible pairs, then prefer short ones: cost 1 - ok + small distance term
    cost = np.where(ok, d / (cutoff + 1.0), 10.0)
    r, c = linear_sum_assignment(cost)
    return int(ok[r, c].sum())


def counts(pred: np.ndarray, crystal: np.ndarray, cutoff: float) -> dict:
    """TP, FP, FN, precision, recall and F1. NaN for everything when there are no crystal waters."""
    pred = np.asarray(pred, float).reshape(-1, 3)
    crystal = np.asarray(crystal, float).reshape(-1, 3)
    if len(crystal) == 0:
        return dict(tp=np.nan, fp=np.nan, fn=np.nan, precision=np.nan, recall=np.nan, f1=np.nan)
    tp = match_one_to_one(pred, crystal, cutoff)
    fp = len(pred) - tp
    fn = len(crystal) - tp
    precision = tp / (tp + fp) if (tp + fp) else float("nan")
    recall = tp / (tp + fn)
    f1 = 2 * tp / (2 * tp + fp + fn)
    return dict(tp=tp, fp=fp, fn=fn, precision=precision, recall=recall, f1=f1)


def drop_near_ligand(points: np.ndarray, ligand: np.ndarray, clearance: float) -> np.ndarray:
    """Remove points with a ligand heavy atom closer than clearance."""
    points = np.asarray(points, float).reshape(-1, 3)
    if len(points) == 0 or len(ligand) == 0:
        return points
    d = np.linalg.norm(points[:, None, :] - ligand[None, :, :], axis=2).min(axis=1)
    return points[d >= clearance]


def any_within_recall(crystal: np.ndarray, pred: np.ndarray, cutoff: float) -> float:
    """The registered recall: fraction of crystal waters with any predicted point within cutoff."""
    crystal = np.asarray(crystal, float).reshape(-1, 3)
    pred = np.asarray(pred, float).reshape(-1, 3)
    if len(crystal) == 0:
        return float("nan")
    if len(pred) == 0:
        return 0.0
    d = np.linalg.norm(crystal[:, None, :] - pred[None, :, :], axis=2).min(axis=1)
    return float((d <= cutoff).mean())


def receptor_row(code: str, view: dict, rxyz: np.ndarray, rng: np.random.Generator, u: float, args, placement) -> dict:
    crystal = np.array([p[:3] for p in view["crystal"]], float).reshape(-1, 3)
    sites = np.array(view["sites"], float).reshape(-1, 4)
    ligand = np.array([p[:3] for p in view["ligand"]], float).reshape(-1, 3)
    centre = np.array(view["centre"], float)
    std = np.array(view["standard"], float).reshape(-1, 3)
    placed = sites[sites[:, 3] >= args.occupancy][:, :3]
    stored = view["recall"]

    g = counts(placed, crystal, args.cutoff)
    s = counts(std, crystal, args.cutoff)
    g_la = counts(drop_near_ligand(placed, ligand, args.clearance), crystal, args.cutoff)
    s_la = counts(drop_near_ligand(std, ligand, args.clearance), crystal, args.cutoff)
    known = counts(crystal, crystal, args.cutoff)

    n = len(placed)
    rf1, rf1_la, rrec_any = [], [], []
    for _ in range(args.draws):
        pts = placement.accessible_points(centre, rxyz, n, rng)
        rf1.append(counts(pts, crystal, args.cutoff)["f1"])
        rf1_la.append(counts(drop_near_ligand(pts, ligand, args.clearance), crystal, args.cutoff)["f1"])
        rrec_any.append(any_within_recall(crystal, pts, args.cutoff))
    rf1, rf1_la, rrec_any = map(np.asarray, (rf1, rf1_la, rrec_any))
    inside = bool(stored["recall_random_lo"] <= rrec_any.mean() <= stored["recall_random_hi"])
    any_gcmc = any_within_recall(crystal, placed, args.cutoff)

    return dict(
        receptor=code, n_crystal=len(crystal), n_pred=n, n_std=len(std), n_sites_occ_stored=int(stored["n_sites_occ"]),
        tp_gcmc=g["tp"], fp_gcmc=g["fp"], fn_gcmc=g["fn"], precision_gcmc=g["precision"], recall11_gcmc=g["recall"], f1_gcmc=g["f1"],
        recall_any_gcmc=any_gcmc, recall_any_stored=stored["recall_gcmc"],
        tp_std=s["tp"], fp_std=s["fp"], fn_std=s["fn"], precision_std=s["precision"], recall11_std=s["recall"], f1_std=s["f1"],
        f1_random_mean=float(np.nanmean(rf1)), f1_random_lo=float(np.nanpercentile(rf1, 2.5)), f1_random_hi=float(np.nanpercentile(rf1, 97.5)),
        recall_any_random_regen=float(rrec_any.mean()),
        f1_gcmc_la=g_la["f1"], f1_std_la=s_la["f1"], f1_random_la_mean=float(np.nanmean(rf1_la)),
        n_pred_la=len(drop_near_ligand(placed, ligand, args.clearance)),
        f1_known=known["f1"],
        d_gcmc_vs_random=g["f1"] - float(np.nanmean(rf1)), d_gcmc_vs_std=g["f1"] - s["f1"], d_la_vs_all=g_la["f1"] - g["f1"],
        recall11_le_any=float(g["recall"] <= any_gcmc + 1e-12),
        random_regen_inside_band=float(inside),
        random_u=u, constant_zero=0.0,
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--viewer", type=Path, required=True)
    ap.add_argument("--prepared", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="directory for f1_<run>.csv and f1_excluded.csv")
    ap.add_argument("--cutoff", type=float, default=1.4)
    ap.add_argument("--occupancy", type=float, default=0.5)
    ap.add_argument("--clearance", type=float, default=2.6)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261021)
    args = ap.parse_args()

    sys.path.insert(0, PLACEMENT_DIR)
    import placement  # the registered placement code: accessible_points, read_pdb_atoms, RADIUS

    views = json.loads(args.viewer.read_text())
    if abs(views["cutoff"] - args.cutoff) > 1e-9 or abs(views["occupancy"] - args.occupancy) > 1e-9:
        raise SystemExit(f"cutoff/occupancy differ from the registered ones: {views['cutoff']}, {views['occupancy']}")
    rng = np.random.default_rng(args.seed)
    u_rng = np.random.default_rng(args.seed + 1)
    excluded = []
    args.out.mkdir(parents=True, exist_ok=True)
    for run in ("free", "frozen"):
        rows = []
        for code, view in sorted(views["runs"][run].items()):
            if len(view["crystal"]) == 0:
                excluded.append(dict(run=run, receptor=code, reason="no deposited waters in the sphere"))
                continue
            pdb = args.prepared / code / "receptor_whole.pdb"
            if not pdb.exists():
                excluded.append(dict(run=run, receptor=code, reason=f"no {pdb}"))
                continue
            rec = placement.read_pdb_atoms(pdb)
            rec = rec[(rec.elem != "H") & ~rec.resn.isin(["HOH", "WAT"])]
            rxyz = rec[["x", "y", "z"]].to_numpy(float)
            centre = np.array(view["centre"], float)
            rxyz = rxyz[np.linalg.norm(rxyz - centre, axis=1) <= placement.RADIUS + 4]
            row = receptor_row(code, view, rxyz, rng, float(u_rng.standard_normal()), args, placement)
            if abs(row["recall_any_gcmc"] - row["recall_any_stored"]) > 1e-9 or row["n_pred"] != row["n_sites_occ_stored"]:
                excluded.append(dict(run=run, receptor=code, reason=f"stored recall {row['recall_any_stored']} or n_sites_occ {row['n_sites_occ_stored']} do not reproduce from the stored coordinates ({row['recall_any_gcmc']}, {row['n_pred']})"))
                continue
            rows.append(row)
        pd.DataFrame(rows).to_csv(args.out / f"f1_{run}.csv", index=False)
        print(f"{run}: {len(rows)} receptors scored", file=sys.stderr)
    pd.DataFrame(excluded, columns=["run", "receptor", "reason"]).to_csv(args.out / "f1_excluded.csv", index=False)
    print(f"{len(excluded)} excluded", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
