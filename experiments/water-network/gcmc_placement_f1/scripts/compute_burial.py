"""Burial of deposited waters and GCMC sites, and F1 against the occupancy threshold.

Registered as AMENDMENT 1 in ../context.toml on 2026-10-21, before any burial or sweep number was
computed; the lab-book entry is in ../LOG.md.

QUESTION. Where does GCMC placement work best? Burial is the number of RECEPTOR heavy atoms
(no hydrogen, no water, no ligand) within a radius of a water oxygen: 4.5 A primary (the
definition of gcmc_md_water), 5.0 A as sensitivity. No cut between buried and exposed is used;
burial is a count and the claims are correlations over rows nested in receptors.

TABLES (one set per run, rows nested in receptors, resampling unit the receptor):
  burial_waters_<run>.csv   one row per deposited water: burial, found_gcmc (one-to-one matched to a
                            GCMC site at occupancy >= 0.5), found_std, found_random_mean
  burial_sites_<run>.csv    one row per GCMC site at occupancy >= 0.5: burial, is_tp, occupancy
  f1_sweep_<run>.csv        one row per receptor: F1 at occupancy thresholds 0.2 to 1.0

UNITS. Counts; found and is_tp are 0 or 1; F1 dimensionless. Matching is the same one-to-one
Hungarian assignment within 1.4 A as compute_f1.py. The receptor set is the one stage 1 scored.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compute_f1 as c1  # noqa: E402

THRESHOLDS = [round(0.2 + 0.1 * i, 1) for i in range(9)]  # 0.2 ... 1.0


def match_pairs(pred: np.ndarray, crystal: np.ndarray, cutoff: float) -> list[tuple[int, int]]:
    """The assignment compute_f1.match_one_to_one counts, returned as (predicted index, crystal index)."""
    pred = np.asarray(pred, float).reshape(-1, 3)
    crystal = np.asarray(crystal, float).reshape(-1, 3)
    if len(pred) == 0 or len(crystal) == 0:
        return []
    d = np.linalg.norm(pred[:, None, :] - crystal[None, :, :], axis=2)
    ok = d <= cutoff
    cost = np.where(ok, d / (cutoff + 1.0), 10.0)
    r, cidx = linear_sum_assignment(cost)
    return [(int(i), int(j)) for i, j in zip(r, cidx) if ok[i, j]]


def burial(points: np.ndarray, protein: np.ndarray, radius: float) -> np.ndarray:
    """Receptor heavy atoms within radius of each point (inclusive)."""
    points = np.asarray(points, float).reshape(-1, 3)
    if len(points) == 0:
        return np.zeros(0, int)
    if len(protein) == 0:
        return np.zeros(len(points), int)
    d = np.linalg.norm(points[:, None, :] - protein[None, :, :], axis=2)
    return (d <= radius).sum(axis=1).astype(int)


def f1_at(sites: np.ndarray, crystal: np.ndarray, threshold: float, cutoff: float) -> tuple[float, int]:
    placed = sites[sites[:, 3] >= threshold][:, :3] if len(sites) else np.zeros((0, 3))
    return c1.counts(placed, crystal, cutoff)["f1"], len(placed)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--viewer", type=Path, required=True)
    ap.add_argument("--prepared", type=Path, required=True)
    ap.add_argument("--stage1", type=Path, required=True, help="directory holding f1_<run>.csv: the receptors stage 1 scored")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cutoff", type=float, default=1.4)
    ap.add_argument("--occupancy", type=float, default=0.5)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261022)
    args = ap.parse_args()

    sys.path.insert(0, c1.PLACEMENT_DIR)
    import placement

    views = json.loads(args.viewer.read_text())
    rng = np.random.default_rng(args.seed)
    u_rng = np.random.default_rng(args.seed + 1)
    args.out.mkdir(parents=True, exist_ok=True)
    for run in ("free", "frozen"):
        scored = pd.read_csv(args.stage1 / f"f1_{run}.csv").receptor.tolist()
        bw, bs, sw = [], [], []
        for code in scored:
            view = views["runs"][run][code]
            crystal = np.array([p[:3] for p in view["crystal"]], float).reshape(-1, 3)
            sites = np.array(view["sites"], float).reshape(-1, 4)
            std = np.array(view["standard"], float).reshape(-1, 3)
            centre = np.array(view["centre"], float)
            lig = np.array([p[:3] for p in view["ligand"]], float).reshape(-1, 3)
            rec = placement.read_pdb_atoms(args.prepared / code / "receptor_whole.pdb")
            rec = rec[(rec.elem != "H") & ~rec.resn.isin(["HOH", "WAT"])]
            rxyz_all = rec[["x", "y", "z"]].to_numpy(float)
            rxyz = rxyz_all[np.linalg.norm(rxyz_all - centre, axis=1) <= placement.RADIUS + 4]

            placed = sites[sites[:, 3] >= args.occupancy]
            pairs = match_pairs(placed[:, :3], crystal, args.cutoff)
            site_hit = {i for i, _ in pairs}
            water_hit = {j for _, j in pairs}
            std_hit = {j for _, j in match_pairs(std, crystal, args.cutoff)}
            hits = np.zeros(len(crystal))
            for _ in range(args.draws):
                pts = placement.accessible_points(centre, rxyz, len(placed), rng)
                for _, j in match_pairs(pts, crystal, args.cutoff):
                    hits[j] += 1
            b45w, b50w = burial(crystal, rxyz_all, 4.5), burial(crystal, rxyz_all, 5.0)
            for j in range(len(crystal)):
                bw.append(dict(receptor=code, water_id=j, burial_4p5=int(b45w[j]), burial_5p0=int(b50w[j]),
                               burial_5p0_ge_4p5=float(b50w[j] >= b45w[j]), found_gcmc=float(j in water_hit),
                               found_std=float(j in std_hit), found_random_mean=hits[j] / args.draws,
                               random_u=float(u_rng.standard_normal()), constant_zero=0.0))
            b45s, b50s = burial(placed[:, :3], rxyz_all, 4.5), burial(placed[:, :3], rxyz_all, 5.0)
            d_lig = (np.linalg.norm(placed[:, None, :3] - lig[None, :, :], axis=2).min(axis=1) if len(placed) and len(lig) else np.full(len(placed), np.nan))
            for i in range(len(placed)):
                bs.append(dict(receptor=code, site_index=i, occupancy=float(placed[i, 3]), burial_4p5=int(b45s[i]),
                               burial_5p0=int(b50s[i]), is_tp=float(i in site_hit), d_ligand=float(d_lig[i]),
                               random_u=float(u_rng.standard_normal()), constant_zero=0.0))
            row = dict(receptor=code, n_crystal=len(crystal), random_u=float(u_rng.standard_normal()), constant_zero=0.0)
            for t in THRESHOLDS:
                f, n = f1_at(sites, crystal, t, args.cutoff)
                row[f"f1_occ{int(round(t * 100)):03d}"] = f
                row[f"n_occ{int(round(t * 100)):03d}"] = n
            row["d_f1_08_vs_05"] = row["f1_occ080"] - row["f1_occ050"]
            sw.append(row)
        pd.DataFrame(bw).to_csv(args.out / f"burial_waters_{run}.csv", index=False)
        pd.DataFrame(bs).to_csv(args.out / f"burial_sites_{run}.csv", index=False)
        pd.DataFrame(sw).to_csv(args.out / f"f1_sweep_{run}.csv", index=False)
        print(f"{run}: {len(bw)} waters, {len(bs)} sites, {len(sw)} receptors", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
