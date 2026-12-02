#!/usr/bin/env python3
"""Relational, topological, and information-theoretic hydration network quantifier
with built-in ClaimCheck benchmark evaluation.

Addresses the fundamental limitation of single-site marginal occupancy <s_i>:
isolated binary occupancies discard water-water cooperativity, mutually exclusive
sub-site hopping, multi-water H-bond relay wires (Protein-W1-W2-Ligand), cyclic
water polygons (Topological Water Networks, TWNs), and dipole locking.

Two operating modes (both 100% compatible with Loch/grand muVT trajectories, where
MC moves break water trajectory continuity across frames):

1. Fast NPZ Series Mode (0 MDTraj overhead; runs on existing *-frame-site-series.npz):
       python relational_hydration_network.py single \
           --npz <run>/*-frame-site-series.npz \
           --catalog <run>/*-site-catalog.csv \
           --output-dir <run>/relational_network

   Computes exact pairwise co-occupancy C_ij, normalized phi_ij, pairwise Mutual
   Information I(s_i; s_j) [McClendon et al., JCTC 2009; LeVine & Weinstein, PLoS
   Comput. Biol. 2014], and local 3-body Interaction Information I(s_i; s_j; s_k),
   automatically classifying pairs into cooperative H-bond units, <2.0 A label-split
   hoppers, or long-range allosteric switches.

2. Full Trajectory Graph Mode (adds --topology, --trajectory, --ghost-file):
   Builds protonation/geometry H-bond graphs G_t INCLUDING water-water H-bonds
   [Siemers & Bondar, JCIM 2021 (Bridge2)], quantifying:
     * 1-, 2-, and 3-water Protein-(Water)_k-Ligand shortest-path wire persistence,
     * hydration-site interface betweenness centrality ("keystone waters"),
     * chordless 3-, 4-, 5-, and 6-membered H-bond ring counts (TWNs)
       [Krimmer et al., J. Med. Chem. 2016; Jeoung et al., J. Cheminform. 2026],
     * per-site water dipole orientational order M_i = ||<mu_hat_i>|| in [0, 1].

3. ClaimCheck Benchmark Mode (`series` subcommand):
   Evaluates pre-registered hypotheses across multi-ligand x multi-replica archives
   against empirical replica-noise floors and optional experimental pKD / Ki CSVs,
   emitting tri-valued ClaimCheck verdicts: SUPPORTED, REFUTED, or ABSTAIN.
"""

from __future__ import annotations

import argparse
from collections import deque
import csv
from itertools import combinations
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


# ---------------------------------------------------------------------------
# Information-theoretic & pairwise co-occupancy primitives
# ---------------------------------------------------------------------------
def pairwise_network_metrics(
    occupied: np.ndarray,
    coordinates: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Compute marginal p_i, covariance C_ij, phi_ij, and Mutual Information I_ij (nats)."""
    occ = np.asarray(occupied, dtype=np.float64)
    if occ.ndim != 2 or occ.shape[0] == 0:
        raise ValueError(f"Expected 2D non-empty occupied array, got shape {occ.shape}")
    n_frames, n_sites = occ.shape
    p = occ.mean(axis=0)
    p11 = (occ.T @ occ) / float(n_frames)
    cov = p11 - np.outer(p, p)

    var = p * (1.0 - p)
    denom = np.sqrt(np.outer(var, var))
    phi = np.divide(cov, denom, out=np.zeros_like(cov), where=denom > 1.0e-12)
    np.fill_diagonal(phi, 0.0)
    np.fill_diagonal(cov, 0.0)

    mi = np.zeros((n_sites, n_sites), dtype=np.float64)
    for i in range(n_sites):
        pi1, pi0 = p[i], 1.0 - p[i]
        if pi1 <= 0.0 or pi0 <= 0.0:
            continue
        for j in range(i + 1, n_sites):
            pj1, pj0 = p[j], 1.0 - p[j]
            if pj1 <= 0.0 or pj0 <= 0.0:
                continue
            q11 = p11[i, j]
            q10 = max(0.0, pi1 - q11)
            q01 = max(0.0, pj1 - q11)
            q00 = max(0.0, 1.0 - pi1 - pj1 + q11)
            val = 0.0
            for q, denom_q in (
                (q11, pi1 * pj1),
                (q10, pi1 * pj0),
                (q01, pi0 * pj1),
                (q00, pi0 * pj0),
            ):
                if q > 1.0e-15 and denom_q > 1.0e-15:
                    val += q * math.log(q / denom_q)
            val = max(0.0, val)
            mi[i, j] = mi[j, i] = val

    distances = (
        np.linalg.norm(coordinates[:, None, :] - coordinates[None, :, :], axis=2)
        if coordinates is not None and len(coordinates) == n_sites
        else np.full((n_sites, n_sites), np.nan)
    )
    return {
        "occupancy": p,
        "joint_p11": p11,
        "covariance": cov,
        "phi": phi,
        "mutual_information_nats": mi,
        "distances_angstrom": distances,
    }


def classify_edge(distance_a: float, phi_val: float, threshold: float = 0.10) -> str:
    if abs(phi_val) < threshold:
        return "independent"
    if math.isfinite(distance_a) and distance_a < 2.0 and phi_val <= -threshold:
        return "label_split_hopping"
    if (not math.isfinite(distance_a) or distance_a <= 4.2) and phi_val >= threshold:
        return "cooperative_hbond_pair"
    if phi_val >= threshold:
        return "long_range_co_hydrated"
    return "allosteric_mutually_exclusive"


def three_body_synergy(
    occupied: np.ndarray,
    site_ids: list[str],
    coordinates: np.ndarray | None,
    max_radius: float = 6.0,
) -> list[dict[str, Any]]:
    """Compute 3-body Interaction Information II(i;j;k) = I(i;j) - I(i;j|k).
    Negative II(i;j;k) indicates synergistic 3-water stabilization (e.g. a bridging water k).
    """
    occ = np.asarray(occupied, dtype=bool)
    n_frames, n_sites = occ.shape
    p = occ.mean(axis=0)
    active = [
        idx for idx in range(n_sites) if 0.02 < p[idx] < 0.98
    ]
    results: list[dict[str, Any]] = []
    for i, j, k in combinations(active, 3):
        if coordinates is not None:
            dij = float(np.linalg.norm(coordinates[i] - coordinates[j]))
            dik = float(np.linalg.norm(coordinates[i] - coordinates[k]))
            djk = float(np.linalg.norm(coordinates[j] - coordinates[k]))
            if max(dij, dik, djk) > max_radius:
                continue
        # Exact 2x2x2 contingency table
        counts = np.zeros((2, 2, 2), dtype=np.float64)
        idx_code = (
            occ[:, i].astype(int) * 4
            + occ[:, j].astype(int) * 2
            + occ[:, k].astype(int)
        )
        binc = np.bincount(idx_code, minlength=8) / float(n_frames)
        counts = binc.reshape((2, 2, 2))

        pij = counts.sum(axis=2)
        pik = counts.sum(axis=1)
        pjk = counts.sum(axis=0)
        pi = counts.sum(axis=(1, 2))
        pj = counts.sum(axis=(0, 2))
        pk = counts.sum(axis=(0, 1))

        def _mi2(joint: np.ndarray, ma: np.ndarray, mb: np.ndarray) -> float:
            s = 0.0
            for a in (0, 1):
                for b in (0, 1):
                    q = joint[a, b]
                    d = ma[a] * mb[b]
                    if q > 1.0e-15 and d > 1.0e-15:
                        s += q * math.log(q / d)
            return max(0.0, s)

        i_ij = _mi2(pij, pi, pj)
        i_ij_given_k = 0.0
        for c in (0, 1):
            if pk[c] <= 1.0e-15:
                continue
            cond_ij = counts[:, :, c] / pk[c]
            cond_i = pik[:, c] / pk[c]
            cond_j = pjk[:, c] / pk[c]
            i_ij_given_k += pk[c] * _mi2(cond_ij, cond_i, cond_j)

        interaction_info = i_ij - i_ij_given_k
        if abs(interaction_info) >= 0.005:
            results.append(
                {
                    "triplet": f"{site_ids[i]};{site_ids[j]};{site_ids[k]}",
                    "interaction_information_nats": float(interaction_info),
                    "regime": "synergistic_bridge" if interaction_info < 0 else "redundant_cluster",
                }
            )
    results.sort(key=lambda r: r["interaction_information_nats"])
    return results


# ---------------------------------------------------------------------------
# Trajectory-level H-bond wires, betweenness centrality, TWN rings & dipole order
# ---------------------------------------------------------------------------
def _angle_deg(a: np.ndarray, vertex: np.ndarray, c: np.ndarray) -> np.ndarray:
    u = a - vertex
    v = c - vertex
    denom = np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1)
    cos_t = np.divide(np.sum(u * v, axis=-1), denom, out=np.ones_like(denom), where=denom > 0)
    return np.degrees(np.arccos(np.clip(cos_t, -1.0, 1.0)))


def _water_pair_hbond(
    xyz: np.ndarray,
    o1: int,
    h1: np.ndarray,
    o2: int,
    h2: np.ndarray,
    dist_cut: float,
    ang_cut: float,
) -> bool:
    p_o1, p_o2 = xyz[o1], xyz[o2]
    if float(np.linalg.norm(p_o1 - p_o2)) > dist_cut:
        return False
    for h in h1:
        if float(_angle_deg(p_o1, xyz[int(h)], p_o2)) >= ang_cut:
            return True
    for h in h2:
        if float(_angle_deg(p_o2, xyz[int(h)], p_o1)) >= ang_cut:
            return True
    return False


def _chordless_rings_3_to_6(adj: dict[int, set[int]]) -> dict[int, int]:
    """Count chordless cycles of sizes 3, 4, 5, and 6 in an undirected water H-bond graph."""
    counts = {3: 0, 4: 0, 5: 0, 6: 0}
    nodes = sorted(adj)
    for start in nodes:
        # BFS/DFS restricted to vertices >= start to count each simple cycle once
        stack: list[tuple[int, list[int]]] = [(nb, [start, nb]) for nb in adj[start] if nb > start]
        while stack:
            curr, path = stack.pop()
            k = len(path)
            for nb in adj[curr]:
                if nb == start and k >= 3:
                    if nb > path[1] or curr > path[1]:
                        # Check chordlessness for k >= 4
                        chord = False
                        for i_idx in range(k):
                            for j_idx in range(i_idx + 2, k):
                                if i_idx == 0 and j_idx == k - 1:
                                    continue
                                if path[j_idx] in adj[path[i_idx]]:
                                    chord = True
                                    break
                            if chord:
                                break
                        if not chord:
                            counts[k] += 1
                elif nb > start and nb not in path and k < 6:
                    # Prune early if nb already has a chord to an interior ancestor (excluding curr & start)
                    if any(nb in adj[anc] for anc in path[1:-1]):
                        continue
                    stack.append((nb, path + [nb]))
    return counts


def trajectory_relational_metrics(
    topology_path: Path,
    trajectory_path: Path,
    ghost_path: Path,
    assigned_residues: np.ndarray,
    ligand_resname: str = "LIG",
    sphere_radius: float = 10.0,
    hbond_distance: float = 3.5,
    hbond_angle: float = 150.0,
) -> dict[str, Any]:
    """Compute multi-water Protein-(W)_k-Ligand wires, site betweenness centrality,
    TWN cyclic ring counts (R3..R6), and site dipole orientational order M_i.
    """
    import mdtraj as md
    from ev71_density_sites import donor_acceptor_groups, image_and_align, water_hbonds_group, water_records
    from pipeline_utils import read_ghost_records

    traj = md.load(str(trajectory_path), top=str(topology_path), discard_overlapping_frames=False)
    image_and_align(traj, None)
    inactive = read_ghost_records(ghost_path)
    if len(inactive) != traj.n_frames:
        raise ValueError(f"Ghost records ({len(inactive)}) != trajectory frames ({traj.n_frames})")

    oxy_atoms, oxy_residues, water_h = water_records(traj.topology)
    res_to_oxy = {int(r): int(o) for r, o in zip(oxy_residues, oxy_atoms, strict=True)}
    groups = donor_acceptor_groups(traj.topology, ligand_resname)
    lig_atoms = np.asarray(
        [a.index for r in traj.topology.residues if r.name == ligand_resname for a in r.atoms],
        dtype=np.int64,
    )

    n_frames, n_sites = assigned_residues.shape
    dipole_sums = np.zeros((n_sites, 3), dtype=np.float64)
    dipole_counts = np.zeros(n_sites, dtype=np.int64)
    site_wire_betweenness = np.zeros(n_sites, dtype=np.float64)
    site_2water_wire_frames = np.zeros(n_sites, dtype=np.int64)
    site_ww_degree_sum = np.zeros(n_sites, dtype=np.float64)

    wire_k_frames = {1: 0, 2: 0, 3: 0}
    ring_totals = {3: 0, 4: 0, 5: 0, 6: 0}

    PROT_NODE = -100
    LIG_NODE = -200

    for f_idx in range(n_frames):
        xyz = 10.0 * traj.xyz[f_idx]
        centre = xyz[lig_atoms].mean(axis=0) if len(lig_atoms) else xyz.mean(axis=0)
        oxy_xyz = xyz[oxy_atoms]
        in_sphere = (~np.isin(oxy_residues, inactive[f_idx])) & (
            np.linalg.norm(oxy_xyz - centre, axis=1) <= sphere_radius
        )
        live_res = [int(r) for r in oxy_residues[in_sphere]]

        # Dipole order for catalog-assigned waters
        res_to_site: dict[int, int] = {}
        for s_idx in np.flatnonzero(assigned_residues[f_idx] >= 0):
            r_id = int(assigned_residues[f_idx, s_idx])
            res_to_site[r_id] = int(s_idx)
            hs = water_h[r_id]
            if len(hs) == 2:
                o_pos = xyz[res_to_oxy[r_id]]
                vec = (xyz[int(hs[0])] - o_pos) + (xyz[int(hs[1])] - o_pos)
                norm = float(np.linalg.norm(vec))
                if norm > 1.0e-8:
                    dipole_sums[s_idx] += vec / norm
                    dipole_counts[s_idx] += 1

        # Water-water H-bond graph inside the sphere + Protein/Ligand terminal nodes
        ww_adj: dict[int, set[int]] = {r: set() for r in live_res}
        full_adj: dict[int, set[int]] = {PROT_NODE: set(), LIG_NODE: set()}
        for r in live_res:
            full_adj[r] = set()
            o_id = res_to_oxy[r]
            hs = water_h[r]
            if water_hbonds_group(xyz, o_id, hs, groups["protein"], hbond_distance, hbond_angle):
                full_adj[PROT_NODE].add(r)
                full_adj[r].add(PROT_NODE)
            if water_hbonds_group(xyz, o_id, hs, groups["ligand"], hbond_distance, hbond_angle):
                full_adj[LIG_NODE].add(r)
                full_adj[r].add(LIG_NODE)

        for idx_a in range(len(live_res)):
            ra = live_res[idx_a]
            oa, ha = res_to_oxy[ra], water_h[ra]
            for idx_b in range(idx_a + 1, len(live_res)):
                rb = live_res[idx_b]
                ob, hb = res_to_oxy[rb], water_h[rb]
                if _water_pair_hbond(xyz, oa, ha, ob, hb, hbond_distance, hbond_angle):
                    ww_adj[ra].add(rb)
                    ww_adj[rb].add(ra)
                    full_adj[ra].add(rb)
                    full_adj[rb].add(ra)

        for r, nbs in ww_adj.items():
            if r in res_to_site:
                site_ww_degree_sum[res_to_site[r]] += len(nbs)

        rings = _chordless_rings_3_to_6(ww_adj)
        for k_ring, c_ring in rings.items():
            ring_totals[k_ring] += c_ring

        # Shortest-path Brandes-style BFS from PROT_NODE to LIG_NODE through up to 3 waters
        dist_map: dict[int, int] = {PROT_NODE: 0}
        sigma: dict[int, int] = {PROT_NODE: 1}
        parents: dict[int, list[int]] = {PROT_NODE: []}
        q = deque([PROT_NODE])
        while q:
            u = q.popleft()
            if dist_map[u] >= 4:  # PROT -> W1 -> W2 -> W3 -> LIG is length 4
                continue
            for v in full_adj[u]:
                if v not in dist_map:
                    dist_map[v] = dist_map[u] + 1
                    sigma[v] = sigma[u]
                    parents[v] = [u]
                    q.append(v)
                elif dist_map[v] == dist_map[u] + 1:
                    sigma[v] += sigma[u]
                    parents[v].append(u)

        if LIG_NODE in dist_map:
            k_waters = dist_map[LIG_NODE] - 1
            if k_waters in wire_k_frames:
                wire_k_frames[k_waters] += 1
            # Back-propagate shortest-path fraction to intermediate waters
            total_paths = float(sigma[LIG_NODE])
            on_shortest: set[int] = set()
            rev_q = deque([LIG_NODE])
            seen_rev = {LIG_NODE}
            # Count paths from u to LIG_NODE
            sigma_to_lig: dict[int, int] = {LIG_NODE: 1}
            order_nodes = sorted(dist_map, key=lambda x: -dist_map[x])
            for u in order_nodes:
                if u == LIG_NODE:
                    continue
                sigma_to_lig[u] = sum(
                    sigma_to_lig.get(ch, 0)
                    for ch in full_adj[u]
                    if dist_map.get(ch, -99) == dist_map[u] + 1
                )
            while rev_q:
                cur = rev_q.popleft()
                for par in parents.get(cur, []):
                    if par not in (PROT_NODE, LIG_NODE):
                        on_shortest.add(par)
                    if par not in seen_rev:
                        seen_rev.add(par)
                        rev_q.append(par)
            for w_res in on_shortest:
                if w_res in res_to_site:
                    s_id = res_to_site[w_res]
                    frac = (sigma[w_res] * sigma_to_lig.get(w_res, 0)) / total_paths
                    site_wire_betweenness[s_id] += frac
                    if k_waters >= 2:
                        site_2water_wire_frames[s_id] += 1

    dipole_order = np.zeros(n_sites, dtype=np.float64)
    valid_dip = dipole_counts > 0
    dipole_order[valid_dip] = (
        np.linalg.norm(dipole_sums[valid_dip], axis=1) / dipole_counts[valid_dip]
    )
    occ_counts = (assigned_residues >= 0).sum(axis=0).clip(min=1)

    return {
        "frames": int(n_frames),
        "wire_fraction_by_water_length": {
            f"{k}_water_wire": wire_k_frames[k] / float(n_frames) for k in (1, 2, 3)
        },
        "any_1_to_3_water_wire_fraction": sum(wire_k_frames.values()) / float(n_frames),
        "twn_mean_rings_per_frame": {
            f"R{k}": ring_totals[k] / float(n_frames) for k in (3, 4, 5, 6)
        },
        "per_site": {
            "dipole_orientational_order": dipole_order.tolist(),
            "interface_wire_betweenness": (site_wire_betweenness / float(n_frames)).tolist(),
            "multi_water_wire_fraction": (site_2water_wire_frames / float(n_frames)).tolist(),
            "mean_water_water_hbond_degree_when_occupied": (
                site_ww_degree_sum / occ_counts
            ).tolist(),
        },
    }


# ---------------------------------------------------------------------------
# ClaimCheck Series Evaluator (SUPPORTED / REFUTED / ABSTAIN)
# ---------------------------------------------------------------------------
def _upper_tri_vec(mat: np.ndarray) -> np.ndarray:
    idx = np.triu_indices(mat.shape[0], k=1)
    return mat[idx]


def evaluate_series_claimcheck(
    series_root: Path,
    npz_glob: str,
    experimental_csv: Path | None = None,
    ligand_col: str = "ligand",
    affinity_col: str = "pKD",
    seed: int = 20261202,
    n_boot: int = 1000,
    n_perm: int = 2000,
) -> dict[str, Any]:
    """Compare 1-body binary occupancy against 2-body Mutual Information / phi networks
    across a ligand x replicate matrix using ClaimCheck tri-valued verdicts.
    """
    rng = np.random.default_rng(seed)
    paths = sorted(series_root.glob(npz_glob))
    if not paths:
        raise ValueError(f"No NPZ files matched {npz_glob!r} under {series_root}")

    records: list[dict[str, Any]] = []
    for p in paths:
        rel = p.relative_to(series_root).parts
        if len(rel) < 2:
            continue
        ligand = rel[0]
        rep_str = next((seg for seg in rel[1:] if seg.startswith("rep")), rel[1])
        z = np.load(p)
        occ = z["occupied"]
        net = pairwise_network_metrics(occ)
        # Joint relational state vector: marginals concatenated with sqrt(MI) edge weights
        mi_vec = np.sqrt(net["mutual_information_nats"][np.triu_indices(occ.shape[1], k=1)])
        records.append(
            {
                "ligand": ligand,
                "replicate": rep_str,
                "occ_vec": net["occupancy"],
                "mi_vec": mi_vec,
                "joint_vec": np.concatenate([net["occupancy"], mi_vec]),
            }
        )

    ligands = sorted({r["ligand"] for r in records})
    if len(ligands) < 2:
        raise ValueError("Need at least 2 distinct ligands for series ClaimCheck evaluation")

    def separation_stats(key: str) -> dict[str, float]:
        within, between = [], []
        for a, b in combinations(records, 2):
            dist = float(np.linalg.norm(a[key] - b[key]) / math.sqrt(len(a[key])))
            if a["ligand"] == b["ligand"]:
                within.append(dist)
            else:
                between.append(dist)
        w_arr = np.asarray(within, dtype=np.float64)
        b_arr = np.asarray(between, dtype=np.float64)
        # Exact/Monte-Carlo Mann-Whitney probability P(between > within)
        idx_w = rng.integers(0, len(w_arr), size=min(50_000, len(w_arr) * len(b_arr)))
        idx_b = rng.integers(0, len(b_arr), size=len(idx_w))
        prob = float(np.mean(b_arr[idx_b] > w_arr[idx_w]) + 0.5 * np.mean(b_arr[idx_b] == w_arr[idx_w]))

        # Leave-one-replicate-out nearest-centroid classification
        correct, total = 0, 0
        by_lig: dict[str, list[np.ndarray]] = {lig: [] for lig in ligands}
        for r in records:
            by_lig[r["ligand"]].append(r[key])
        for r in records:
            if len(by_lig[r["ligand"]]) < 2:
                continue
            total += 1
            centroids = {}
            for lig, vecs in by_lig.items():
                if lig == r["ligand"]:
                    others = [v for v in vecs if not np.shares_memory(v, r[key])]
                    centroids[lig] = np.mean(others, axis=0)
                else:
                    centroids[lig] = np.mean(vecs, axis=0)
            best_lig = min(centroids, key=lambda lig: float(np.linalg.norm(r[key] - centroids[lig])))
            if best_lig == r["ligand"]:
                correct += 1
        return {
            "median_within_rmse": float(np.median(w_arr)),
            "median_between_rmse": float(np.median(b_arr)),
            "prob_between_gt_within": prob,
            "loro_accuracy": (correct / float(total)) if total else float("nan"),
            "chance_accuracy": 1.0 / len(ligands),
        }

    occ_sep = separation_stats("occ_vec")
    mi_sep = separation_stats("mi_vec")
    joint_sep = separation_stats("joint_vec")

    # Ligand-level bootstrap on delta = P_between>within(joint) - P_between>within(occ)
    by_ligand_recs: dict[str, list[dict[str, Any]]] = {lig: [] for lig in ligands}
    for r in records:
        by_ligand_recs[r["ligand"]].append(r)

    boot_deltas = []
    for _ in range(min(n_boot, 400)):
        sampled_ligs = rng.choice(ligands, size=len(ligands), replace=True)
        w_occ, b_occ, w_jnt, b_jnt = [], [], [], []
        sampled_groups = [by_ligand_recs[lig] for lig in sampled_ligs]
        for gi_idx, grp_a in enumerate(sampled_groups):
            for a1, a2 in combinations(grp_a, 2):
                w_occ.append(np.linalg.norm(a1["occ_vec"] - a2["occ_vec"]))
                w_jnt.append(np.linalg.norm(a1["joint_vec"] - a2["joint_vec"]))
            for gj_idx in range(gi_idx + 1, len(sampled_groups)):
                grp_b = sampled_groups[gj_idx]
                ra = grp_a[int(rng.integers(0, len(grp_a)))]
                rb = grp_b[int(rng.integers(0, len(grp_b)))]
                b_occ.append(np.linalg.norm(ra["occ_vec"] - rb["occ_vec"]))
                b_jnt.append(np.linalg.norm(ra["joint_vec"] - rb["joint_vec"]))
        if w_occ and b_occ:
            iw = rng.integers(0, len(w_occ), size=4000)
            ib = rng.integers(0, len(b_occ), size=4000)
            p_occ_b = float(np.mean(np.asarray(b_occ)[ib] > np.asarray(w_occ)[iw]))
            p_jnt_b = float(np.mean(np.asarray(b_jnt)[ib] > np.asarray(w_jnt)[iw]))
            boot_deltas.append(p_jnt_b - p_occ_b)

    ci_lo = float(np.quantile(boot_deltas, 0.025)) if boot_deltas else float("nan")
    ci_hi = float(np.quantile(boot_deltas, 0.975)) if boot_deltas else float("nan")
    delta_p = joint_sep["prob_between_gt_within"] - occ_sep["prob_between_gt_within"]

    if math.isfinite(ci_lo) and ci_lo > 0.02 and joint_sep["prob_between_gt_within"] >= 0.60:
        verdict_cc03 = "SUPPORTED"
    elif math.isfinite(ci_hi) and ci_hi < 0.0:
        verdict_cc03 = "REFUTED"
    else:
        verdict_cc03 = "ABSTAIN"

    affinity_result: dict[str, Any] = {"status": "not_evaluated_no_experimental_csv"}
    if experimental_csv is not None and experimental_csv.is_file():
        exp_map: dict[str, float] = {}
        with experimental_csv.open(newline="") as fh:
            for row in csv.DictReader(fh):
                if ligand_col in row and affinity_col in row and row[affinity_col]:
                    exp_map[row[ligand_col].strip()] = float(row[affinity_col])
        matched = [lig for lig in ligands if lig in exp_map]
        if len(matched) >= 8:
            y = np.asarray([exp_map[lig] for lig in matched], dtype=np.float64)
            # Total pocket relational MI (total pairwise coupling strength) per ligand
            total_mi = np.asarray(
                [
                    np.mean([np.sum(r["mi_vec"] ** 2) for r in by_ligand_recs[lig]])
                    for lig in matched
                ],
                dtype=np.float64,
            )
            ranks_y = np.argsort(np.argsort(y)).astype(np.float64)
            ranks_x = np.argsort(np.argsort(total_mi)).astype(np.float64)
            obs_rho = float(np.corrcoef(ranks_x, ranks_y)[0, 1]) if np.std(ranks_x) > 0 else 0.0
            perm_hits = 0
            for _ in range(n_perm):
                perm_y = rng.permutation(ranks_y)
                r_p = float(np.corrcoef(ranks_x, perm_y)[0, 1]) if np.std(ranks_x) > 0 else 0.0
                if abs(r_p) >= abs(obs_rho):
                    perm_hits += 1
            p_perm = (perm_hits + 1) / float(n_perm + 1)
            if p_perm < 0.05 and abs(obs_rho) >= 0.35:
                aff_verdict = "SUPPORTED"
            elif len(matched) >= 25 and abs(obs_rho) < 0.15 and p_perm > 0.40:
                aff_verdict = "REFUTED"
            else:
                aff_verdict = "ABSTAIN"
            affinity_result = {
                "matched_ligands": len(matched),
                "total_network_mi_vs_affinity_spearman_rho": obs_rho,
                "permutation_p_value": p_perm,
                "claimcheck_verdict_CC04": aff_verdict,
            }

    return {
        "n_runs": len(records),
        "n_ligands": len(ligands),
        "binary_occupancy_baseline": occ_sep,
        "pure_mutual_information_edges": mi_sep,
        "joint_occupancy_plus_relational_mi": joint_sep,
        "claimcheck_CC03_relational_beats_binary": {
            "delta_prob_between_gt_within": delta_p,
            "bootstrap_95ci": [ci_lo, ci_hi],
            "verdict": verdict_cc03,
            "rule": "SUPPORTED iff 95% ligand-bootstrap CI of delta_P > +0.02 and P_joint >= 0.60; "
            "REFUTED iff 95% CI < 0; otherwise ABSTAIN (insufficient signal over replica noise).",
        },
        "claimcheck_CC04_experimental_affinity_coupling": affinity_result,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)

    p_single = sub.add_parser("single", help="Quantify relational hydration networks for one run")
    p_single.add_argument("--npz", type=Path, required=True, help="*-frame-site-series.npz")
    p_single.add_argument("--catalog", type=Path, help="Optional *-site-catalog.csv for site distances")
    p_single.add_argument("--topology", type=Path, help="Optional AMBER prmtop for full H-bond/TWN graph")
    p_single.add_argument("--trajectory", type=Path, help="Optional raw DCD trajectory")
    p_single.add_argument("--ghost-file", type=Path, help="Optional Loch per-frame ghost history")
    p_single.add_argument("--ligand-resname", default="LIG")
    p_single.add_argument("--sphere-radius", type=float, default=10.0)
    p_single.add_argument("--output-dir", type=Path, required=True)

    p_series = sub.add_parser("series", help="Run ClaimCheck benchmark verdicts across a ligand x replica archive")
    p_series.add_argument("--series-root", type=Path, required=True)
    p_series.add_argument(
        "--npz-glob",
        default="*/rep*/common_site_analysis/*-frame-site-series.npz",
        help="Glob relative to --series-root",
    )
    p_series.add_argument("--experimental-csv", type=Path, help="Optional CSV with experimental affinities")
    p_series.add_argument("--ligand-col", default="ligand")
    p_series.add_argument("--affinity-col", default="pKD")
    p_series.add_argument("--output-json", type=Path, required=True)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.mode == "single":
        args.output_dir.mkdir(parents=True, exist_ok=True)
        z = np.load(args.npz)
        site_ids = [str(s) for s in z["site_ids"]]
        occupied = z["occupied"]

        coords = None
        if args.catalog and args.catalog.is_file():
            with args.catalog.open(newline="") as fh:
                rows = list(csv.DictReader(fh))
            coords = np.asarray(
                [[float(r["x_angstrom"]), float(r["y_angstrom"]), float(r["z_angstrom"])] for r in rows],
                dtype=np.float64,
            )

        net = pairwise_network_metrics(occupied, coords)
        synergy = three_body_synergy(occupied, site_ids, coords)

        edges_csv = args.output_dir / "relational_site_edges.csv"
        with edges_csv.open("w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(
                (
                    "site_i",
                    "site_j",
                    "distance_angstrom",
                    "occ_i",
                    "occ_j",
                    "joint_p11",
                    "covariance_Cij",
                    "phi_ij",
                    "mutual_information_nats",
                    "edge_class",
                )
            )
            n_s = len(site_ids)
            for i in range(n_s):
                for j in range(i + 1, n_s):
                    d_ij = float(net["distances_angstrom"][i, j])
                    phi_val = float(net["phi"][i, j])
                    writer.writerow(
                        (
                            site_ids[i],
                            site_ids[j],
                            f"{d_ij:.4f}" if math.isfinite(d_ij) else "",
                            f"{net['occupancy'][i]:.6f}",
                            f"{net['occupancy'][j]:.6f}",
                            f"{net['joint_p11'][i, j]:.6f}",
                            f"{net['covariance'][i, j]:.6f}",
                            f"{phi_val:.6f}",
                            f"{net['mutual_information_nats'][i, j]:.6f}",
                            classify_edge(d_ij, phi_val),
                        )
                    )

        payload: dict[str, Any] = {
            "npz": str(args.npz.resolve()),
            "frames": int(occupied.shape[0]),
            "sites": len(site_ids),
            "total_pairwise_mutual_information_nats": float(
                np.sum(np.triu(net["mutual_information_nats"], k=1))
            ),
            "three_body_synergy_top10": synergy[:10],
        }

        if args.topology and args.trajectory and args.ghost_file:
            payload["trajectory_hbond_and_twn_graph"] = trajectory_relational_metrics(
                args.topology,
                args.trajectory,
                args.ghost_file,
                z["assigned_water_residue"],
                ligand_resname=args.ligand_resname,
                sphere_radius=args.sphere_radius,
            )

        out_json = args.output_dir / "relational_network_summary.json"
        out_json.write_text(json.dumps(payload, indent=2) + "\n")
        print(f"Wrote {edges_csv} and {out_json}", flush=True)
    else:
        report = evaluate_series_claimcheck(
            args.series_root,
            args.npz_glob,
            experimental_csv=args.experimental_csv,
            ligand_col=args.ligand_col,
            affinity_col=args.affinity_col,
        )
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report["claimcheck_CC03_relational_beats_binary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
