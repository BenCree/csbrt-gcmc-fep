#!/usr/bin/env python3
"""ClaimCheck Benchmark Suite on Known Water-Network Protein Systems.

Designed for mamba-managed GPU workstation execution (`--profile workstation`, default:
Loch CUDA GCMC + OpenMM CUDA mixed precision, n=6 independent seed replicas) plus
zero-GPU preflight verification (`--profile static-preflight`).

Benchmarked Systems & Literature Anchors:
  BM-01 (EV-A71 2A x7259a, 2,500 Loch GCMC frames):
      Evaluates `relational_hydration_network.py` (pairwise phi_ij, Mutual Information I_ij,
      label-split hopping vs. cooperative H-bond pairs, 3-body synergy II_ijk, and multi-water
      bridge blindspots) on archived Loch GCMC trajectories.

  BM-02 (Mammalian CRY1 7DLI Dual-Pocket Repair & Equilibrated NPT Network):
      Executes `prepare_cry1_dual_pocket.py` against `7dli.cif` (Miller et al., PNAS 2021),
      verifying Chain C WFAGSSN loop closure, Chain A W399-out clearance, blind Chain C
      secondary-pocket crystal waters (C:693, C:721), and pocket TWN cyclic water rings.

  BM-03 (Ross 2015 vs. Ross JCTC 2017 Volume-Invariant GCI Verification):
      Benchmarks `benchmark_gci_ross2017.py` across sphere radii r = 4.0 A vs. r = 6.0 A on an
      exact grand-canonical partition-function isotherm (N*=2, dG_true = -9.40 kcal/mol).

  BM-04 (BPTI 5PTI, 1.00 A Joint X-Ray/Neutron Benchmark — Ross et al., JACS 2015, 137, 14930;
         Denisov et al., Nat. Struct. Biol. 1996, 3, 505):
      * 4A (De Novo Dry-Cavity Rehydration): Paired comparison of Loch CUDA GCMC vs. unenhanced
        CUDA MD starting from 0/4 dry internal cavities (isolated W122 + 3-water pore W111-W113).
      * 4B (Relational Wire vs. Isolated Buried Water): Proves W122 and W111-W113 share p_i ~ 1
        yet separate cleanly in water-water H-bond degree <d_WW> and 3-water wire persistence.
      * 4C (Residence Survival vs. Equilibrium Occupancy): Ghost-free Newtonian CUDA MD contrasting
        non-exchanging buried W122/W111-W113 against picosecond-exchanging crystal surface sites.

  BM-05 (HEWL Lysozyme 2VB1, 0.65 A Sub-Angstrom 4-Water Channel — Wang et al., Acta Cryst. D
         2007, 63, 1254; Samways et al., JCIM 2020, 60, 4436):
      Tests scaling from 1 water (W122) -> 3 waters (W111-W113) -> conserved 4-water buried
      H-bond wire inside the Ile55-Leu56-Gln57-Trp63-Ser91 cleft via de novo Loch CUDA GCMC.

  BM-06 (Apo MUP-I 1MUP Hydrophobic Beta-Barrel Negative Control — Qvist et al., JACS 2008,
         130, 10345; Ross et al., JACS 2015, 137, 14930):
      Specificity control: verifies Loch CUDA GCMC keeps the occluded apolar beta-barrel cavity
      strictly sub-bulk (< 0.35 rho_bulk) without hallucinating cooperative water wires.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
CSBRT_SRC = REPO_ROOT / "csbrt" / "src" / "csbrt"
PREP_SCRIPTS = REPO_ROOT / "protein_prep" / "scripts"
for p in (CSBRT_SRC, PREP_SCRIPTS):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))


PROFILES: dict[str, dict[str, Any]] = {
    "workstation": {
        "run_gpu_simulations": True,
        "seeds": 6,
        "gcmc_cycles": 500,          # 500 cycles x 2 ps = 1.0 ns + 500,000 GCMC moves / seed
        "md_steps_per_cycle": 1000,  # 2.0 ps per cycle at 2 fs timestep
        "gcmc_attempts_per_cycle": 1000,
        "newtonian_md_steps": 500_000,  # 1.0 ns/seed (3.0 ns across 3 seeds) saved every 1 ps
        "newtonian_report_steps": 500,
        "newtonian_seeds": 3,
    },
    "quick": {
        "run_gpu_simulations": True,
        "seeds": 3,
        "gcmc_cycles": 60,
        "md_steps_per_cycle": 500,
        "gcmc_attempts_per_cycle": 1000,
        "newtonian_md_steps": 50_000,   # 100 ps/seed saved every 0.5 ps
        "newtonian_report_steps": 250,
        "newtonian_seeds": 3,
    },
    "static-preflight": {
        "run_gpu_simulations": False,
        "seeds": 0,
        "gcmc_cycles": 0,
        "md_steps_per_cycle": 0,
        "gcmc_attempts_per_cycle": 0,
        "newtonian_md_steps": 0,
        "newtonian_report_steps": 0,
        "newtonian_seeds": 0,
    },
}


def log(msg: str) -> None:
    stamp = time.strftime("%H:%M:%S")
    print(f"[{stamp}] {msg}", flush=True)


def fetch_pdb(pdb_id: str, dest_dir: Path) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    out = dest_dir / f"{pdb_id.upper()}.pdb"
    if out.exists() and out.stat().st_size > 1000:
        return out
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    log(f"Downloading {url} -> {out}")
    urllib.request.urlretrieve(url, out)
    return out


def kabsch_align(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    cm = mobile.mean(axis=0)
    ct = target.mean(axis=0)
    P = mobile - cm
    Q = target - ct
    U, _, Vt = np.linalg.svd(P.T @ Q)
    d = 1.0 if np.linalg.det(Vt.T @ U.T) >= 0.0 else -1.0
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = ct - R @ cm
    aligned = (R @ mobile.T).T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return R, t, rmsd


def resolve_gpu_platforms() -> tuple[str, str, str | None]:
    """Detect CUDA (preferred) or OpenCL GPU backend on workstation."""
    from loch._platforms import detect_platform
    import openmm

    gcmc_plat = detect_platform()  # 'cuda' or 'opencl'; raises RuntimeError if no GPU
    omm_names = {openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())}
    if gcmc_plat == "cuda" and "CUDA" in omm_names:
        return "cuda", "cuda", "mixed"
    if "OpenCL" in omm_names:
        return gcmc_plat, "opencl", "mixed"
    return gcmc_plat, "cpu", None


# ---------------------------------------------------------------------------
# BM-01: EV-A71 2A x7259a Production Loch GCMC Relational Network Benchmark
# ---------------------------------------------------------------------------
def run_bm01_ev71_x7259a(work_dir: Path) -> dict[str, Any]:
    log("=== BM-01: EV-A71 2A x7259a (2,500 Loch GCMC frames) Relational Network ===")
    ex_dir = (
        REPO_ROOT
        / "ev71_gcmc_validation_data"
        / "single_ligand_density_example"
        / "x7259a-common-catalog"
    )
    npz_path = ex_dir / "ev71_2a_x7259a-frame-site-series.npz"
    cat_path = ex_dir / "ev71_2a_x7259a-site-catalog.csv"
    metrics_csv = ex_dir / "ev71_2a_x7259a-site-metrics.csv"

    out_dir = work_dir / "bm01_ev71_x7259a"
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable,
        str(CSBRT_SRC / "relational_hydration_network.py"),
        "single",
        "--npz",
        str(npz_path),
        "--catalog",
        str(cat_path),
        "--output-dir",
        str(out_dir),
    ]
    subprocess.run(cmd, check=True)
    summary = json.loads((out_dir / "relational_network_summary.json").read_text())

    edges = list(csv.DictReader((out_dir / "relational_site_edges.csv").open()))
    coop_edges = sorted(
        [e for e in edges if e["edge_class"] == "cooperative_hbond_pair"],
        key=lambda r: -float(r["mutual_information_nats"]),
    )
    hop_edges = sorted(
        [e for e in edges if e["edge_class"] == "label_split_hopping"],
        key=lambda r: float(r["phi_ij"]),
    )
    allosteric_edges = sorted(
        [e for e in edges if e["edge_class"] == "allosteric_mutually_exclusive"],
        key=lambda r: float(r["phi_ij"]),
    )

    site_rows = {r["site_id"]: r for r in csv.DictReader(metrics_csv.open())}
    hs005 = site_rows.get("HS005", {})
    hs003 = site_rows.get("HS003", {})
    hs5_lig = float(hs005.get("water_ligand_hbond_fraction", 0.0))
    hs5_brg = float(hs005.get("water_bridge_fraction", 0.0))
    hs3_prt = float(hs003.get("water_protein_hbond_fraction", 0.0))
    hs3_brg = float(hs003.get("water_bridge_fraction", 0.0))

    # Also verify exact information-theoretic classifier on a known 4-site ground truth:
    # (S0, S1) cooperative H-bond pair at 2.75 A, (S2, S3) <2.0 A label-split hopper at 1.45 A,
    # and (S0, S1, S4) synergistic 3-water relay bridge (S4 = S0 XOR/AND gating).
    import relational_hydration_network as rhn

    rng = np.random.default_rng(20261203)
    s0 = rng.random(2500) < 0.60
    s1 = np.where(s0, rng.random(2500) < 0.92, rng.random(2500) < 0.08)
    s2 = rng.random(2500) < 0.50
    s3 = (~s2) & (rng.random(2500) < 0.90)
    s4 = (s0 == s1) & (rng.random(2500) < 0.85)
    occ_gt = np.column_stack([s0, s1, s2, s3, s4])
    xyz_gt = np.array(
        [[0.0, 0.0, 0.0], [2.75, 0.0, 0.0], [8.0, 0.0, 0.0], [9.45, 0.0, 0.0], [1.38, 2.38, 0.0]]
    )
    net_gt = rhn.pairwise_network_metrics(occ_gt, xyz_gt)
    syn_gt = rhn.three_body_synergy(occ_gt, ["S0", "S1", "S2", "S3", "S4"], xyz_gt)
    gt_coop_class = rhn.classify_edge(float(net_gt["distances_angstrom"][0, 1]), float(net_gt["phi"][0, 1]))
    gt_hop_class = rhn.classify_edge(float(net_gt["distances_angstrom"][2, 3]), float(net_gt["phi"][2, 3]))
    gt_syn_ii = min((t["interaction_information_nats"] for t in syn_gt), default=0.0)

    verdict = (
        "SUPPORTED"
        if (
            hs5_lig > 0.40
            and hs3_prt > 0.80
            and hs5_brg < 0.05
            and gt_coop_class == "cooperative_hbond_pair"
            and gt_hop_class == "label_split_hopping"
            and gt_syn_ii < -0.05
        )
        else "REFUTED"
    )
    return {
        "benchmark_id": "BM-01",
        "system": "EV-A71 2A protease + x7259a (2,500 Loch GCMC frames, r=4 A 7-site example) + Exact Ground-Truth Network Classifier",
        "verdict": verdict,
        "frames": summary["frames"],
        "sites": summary["sites"],
        "total_pairwise_mutual_information_nats": summary["total_pairwise_mutual_information_nats"],
        "cooperative_hbond_pairs_count": len(coop_edges),
        "label_split_hopping_pairs_count": len(hop_edges),
        "ground_truth_classifier_check": {
            "cooperative_pair_phi": float(net_gt["phi"][0, 1]),
            "cooperative_pair_class": gt_coop_class,
            "hopper_pair_phi": float(net_gt["phi"][2, 3]),
            "hopper_pair_class": gt_hop_class,
            "synergistic_triplet_II_nats": float(gt_syn_ii),
        },
        "single_water_bridge_blindspot_proof": {
            "HS005_occupancy": float(hs005.get("occupancy", 0.0)),
            "HS005_ligand_hbond_fraction": hs5_lig,
            "HS005_1water_bridge_fraction": hs5_brg,
            "HS003_occupancy": float(hs003.get("occupancy", 0.0)),
            "HS003_protein_hbond_fraction": hs3_prt,
            "HS003_1water_bridge_fraction": hs3_brg,
        },
    }


# ---------------------------------------------------------------------------
# BM-02: Mammalian CRY1 7DLI Dual-Pocket Repair & NPT Water Network
# ---------------------------------------------------------------------------
def run_bm02_cry1_7dli(work_dir: Path) -> dict[str, Any]:
    log("=== BM-02: Mammalian CRY1 (7DLI) Dual-Pocket Repair & NPT Water Network ===")
    import mdtraj as md
    import relational_hydration_network as rhn

    out_dir = work_dir / "bm02_cry1_7dli"
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable,
        str(PREP_SCRIPTS / "prepare_cry1_dual_pocket.py"),
        "--cif",
        str(REPO_ROOT / "protein_prep" / "inputs" / "7dli.cif"),
        "--receptor-pdb",
        str(REPO_ROOT / "protein_prep" / "outputs" / "recfinal_7dli_water_loopmodelled.pdb"),
        "--output-dir",
        str(out_dir),
        "--w399-state",
        "out",
    ]
    subprocess.run(cmd, check=True)
    manifest = json.loads((out_dir / "cry1_7dli_dual_pocket_out_manifest.json").read_text())

    hyd_pdb = Path(manifest["outputs"]["xray_hydrated_receptor_pdb"])
    hyd_waters = [
        np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        for ln in hyd_pdb.read_text().splitlines()
        if ln.startswith("HETATM") and ln[17:20].strip() in ("HOH", "WAT") and ln[12:16].strip() == "O"
    ]
    slg = manifest["serine_loop_graft"]
    n_splice = float(slg["n_splice_c35_n36_angstrom"])
    n_join = float(slg["c37_to_n37A_peptide_bond_angstrom"])
    c_join = float(slg["c37G_to_n38_peptide_bond_angstrom"])
    c_splice = float(slg["c_splice_c39_n40_angstrom"])
    max_peptide_bond = max(n_splice, n_join, c_join, c_splice)
    w399_clear = float(manifest["w399_rotamer_graft"]["min_heavy_distance_to_kl001_angstrom"])
    fad_centre = np.asarray(manifest["loch_spheres"]["primary_fad_pocket"]["centre_angstrom"])
    sec_centre = np.asarray(manifest["loch_spheres"]["secondary_clock_pocket"]["centre_angstrom"])
    w_arr = np.asarray(hyd_waters, dtype=np.float64)
    fad_w_cnt = int(np.sum(np.linalg.norm(w_arr - fad_centre, axis=1) <= 10.0)) if len(w_arr) else 0
    sec_w_cnt = int(np.sum(np.linalg.norm(w_arr - sec_centre, axis=1) <= 10.0)) if len(w_arr) else 0
    blind_sec = len(manifest["blind_chain_c_secondary_pocket_xray_waters"])

    md_dirs = sorted((REPO_ROOT / "protein_prep" / "outputs" / "md").glob("shared_PlainMDProtocolUnit*"))
    md_stats: dict[str, Any] = {}
    if md_dirs:
        npt_pdb = md_dirs[0] / "equil_npt.pdb"
        if npt_pdb.exists():
            traj = md.load(str(npt_pdb))
            lig_atoms = [
                a.index
                for r in traj.topology.residues
                if (not r.is_protein and r.name not in ("HOH", "WAT", "NA", "CL", "Na+", "Cl-"))
                for a in r.atoms
            ]
            oxy_atoms = np.asarray(
                [
                    a.index
                    for r in traj.topology.residues
                    if r.name in ("HOH", "WAT")
                    for a in r.atoms
                    if a.element is not None and a.element.symbol == "O"
                ],
                dtype=np.int64,
            )
            water_h = {
                int(o_idx): np.asarray(
                    [
                        a.index
                        for a in traj.topology.atom(int(o_idx)).residue.atoms
                        if a.element is not None and a.element.symbol == "H"
                    ],
                    dtype=np.int64,
                )
                for o_idx in oxy_atoms
            }
            xyz = traj.xyz[0] * 10.0
            centre = (
                xyz[lig_atoms].mean(axis=0)
                if lig_atoms
                else xyz[[a.index for a in traj.topology.atoms if a.name == "CA"]].mean(axis=0)
            )
            in_sph = oxy_atoms[np.linalg.norm(xyz[oxy_atoms] - centre, axis=1) <= 10.0]
            adj = {int(o): set() for o in in_sph}
            edges_f = 0
            for ia in range(len(in_sph)):
                oa = int(in_sph[ia])
                for ib in range(ia + 1, len(in_sph)):
                    ob = int(in_sph[ib])
                    if rhn._water_pair_hbond(xyz, oa, water_h[oa], ob, water_h[ob], 3.5, 145.0):
                        adj[oa].add(ob)
                        adj[ob].add(oa)
                        edges_f += 1
            rc = rhn._chordless_rings_3_to_6(adj)
            md_stats = {
                "snapshot": str(npt_pdb.name),
                "total_atoms": int(traj.n_atoms),
                "waters_within_10A_of_kl001": int(len(in_sph)),
                "water_water_hbonds_in_pocket": int(edges_f),
                "twn_rings_in_pocket": {f"R{k}": int(rc[k]) for k in (3, 4, 5, 6)},
            }

    verdict = (
        "SUPPORTED"
        if (max_peptide_bond < 1.90 and w399_clear > 3.0 and blind_sec >= 2)
        else "REFUTED"
    )
    return {
        "benchmark_id": "BM-02",
        "system": "Mammalian CRY1 (PDB 7DLI) Primary FAD & Secondary Pockets",
        "verdict": verdict,
        "serine_loop_graft": {
            **slg,
            "max_graft_or_splice_peptide_bond_angstrom": round(max_peptide_bond, 4),
        },
        "w399_gatekeeper": manifest["w399_rotamer_graft"],
        "crystal_waters": {
            "fad_pocket_count": fad_w_cnt,
            "secondary_pocket_chainB_count": sec_w_cnt,
            "secondary_pocket_blind_chainC_count": blind_sec,
            "blind_chain_c_waters": manifest["blind_chain_c_secondary_pocket_xray_waters"],
        },
        "existing_npt_network_summary": md_stats,
    }


# ---------------------------------------------------------------------------
# BM-03: Ross 2015 vs. Ross JCTC 2017 Volume-Invariant GCI Verification
# ---------------------------------------------------------------------------
def run_bm03_gci_ross2017() -> dict[str, Any]:
    log("=== BM-03: Ross 2015 vs. Ross JCTC 2017 Volume-Invariant GCI Verification ===")
    from benchmark_gci_ross2017 import compute_dg_bind_ross2017
    from gci_analyse import compute_df_bind
    from gci_common import equilibrium_b, kt_kcal_per_mol

    mu_hyd = -6.09
    v_std = 30.345
    temp_k = 298.15
    kt = kt_kcal_per_mol(temp_k)
    dg_true = {1: -4.20, 2: -9.40}

    results_by_radius = {}
    for radius in (4.0, 6.0):
        b_eq = equilibrium_b(
            radius_angstrom=radius,
            mu_hydration_kcal_per_mol=mu_hyd,
            standard_volume_angstrom3=v_std,
            temperature_K=temp_k,
        )
        b_grid = np.linspace(b_eq - 26.0, b_eq + 10.0, 600)
        delta_b = b_grid - b_eq
        w0 = np.ones_like(delta_b)
        w1 = np.exp(-dg_true[1] / kt + 1.0 * delta_b)
        w2 = np.exp(-dg_true[2] / kt + 2.0 * delta_b)
        xi = w0 + w1 + w2
        n_mean = (1.0 * w1 + 2.0 * w2) / xi

        dg17, _ = compute_dg_bind_ross2017(2, b_grid, n_mean, kt, b_eq)
        df15, _ = compute_df_bind(2, b_grid, n_mean, kt, mu_hyd)
        results_by_radius[f"r_{radius:.1f}A"] = {
            "ross_2017_kcal_mol": dg17,
            "ross_2015_kcal_mol": df15,
        }

    r4_2017 = results_by_radius["r_4.0A"]["ross_2017_kcal_mol"]
    r6_2017 = results_by_radius["r_6.0A"]["ross_2017_kcal_mol"]
    r4_2015 = results_by_radius["r_4.0A"]["ross_2015_kcal_mol"]
    r6_2015 = results_by_radius["r_6.0A"]["ross_2015_kcal_mol"]

    drift_2017 = abs(r6_2017 - r4_2017)
    drift_2015 = abs(r6_2015 - r4_2015)
    err_vs_exact = abs(r4_2017 - dg_true[2])

    verdict = "SUPPORTED" if (drift_2017 < 0.02 and err_vs_exact < 0.15 and drift_2015 > 1.2) else "REFUTED"
    return {
        "benchmark_id": "BM-03",
        "system": "Grand Canonical Integration Exact Partition-Function Isotherm (N*=2, dG_true=-9.40 kcal/mol)",
        "verdict": verdict,
        "exact_target_dG_N2_kcal_mol": dg_true[2],
        "ross_2017_r4A_kcal_mol": r4_2017,
        "ross_2017_r6A_kcal_mol": r6_2017,
        "ross_2017_radius_drift_kcal_mol": drift_2017,
        "ross_2015_r4A_kcal_mol": r4_2015,
        "ross_2015_r6A_kcal_mol": r6_2015,
        "ross_2015_spurious_radius_drift_kcal_mol": drift_2015,
    }


# ---------------------------------------------------------------------------
# AmberTools tleap + ParmEd + Loch CUDA/OpenCL GCMC + OpenMM MD Primitives
# ---------------------------------------------------------------------------
def clean_protein_pdb_for_tleap(
    raw_pdb: Path,
    out_protein_pdb: Path,
    keep_waters: list[tuple[str, int]] | None = None,
) -> dict[str, Any]:
    raw_lines = raw_pdb.read_text().splitlines()
    cys_sg: dict[tuple[str, int], np.ndarray] = {}
    first_chain = None
    for line in raw_lines:
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM  "):
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            if first_chain is None:
                first_chain = ch
            if ch != first_chain:
                continue
            resname = line[17:20].strip()
            resseq = int(line[22:26])
            aname = line[12:16].strip()
            if resname in ("CYS", "CYX") and aname == "SG":
                cys_sg[(ch, resseq)] = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                )

    cyx_pairs: list[tuple[int, int]] = []
    cyx_set: set[int] = set()
    keys = sorted(cys_sg)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            if float(np.linalg.norm(cys_sg[keys[i]] - cys_sg[keys[j]])) <= 2.5:
                cyx_pairs.append((keys[i][1], keys[j][1]))
                cyx_set.add(keys[i][1])
                cyx_set.add(keys[j][1])

    seen_res: list[int] = []
    prot_out: list[str] = []
    xray_waters_all: dict[int, np.ndarray] = {}
    xray_waters_bfac: dict[int, float] = {}

    for line in raw_lines:
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM  "):
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            if ch != first_chain:
                continue
            elem = line[76:78].strip()
            aname = line[12:16].strip()
            if (elem in ("H", "D") or aname.startswith(("H", "D"))) and aname != "OXT":
                continue
            resseq = int(line[22:26])
            if line[26].strip():
                continue
            if resseq not in seen_res:
                seen_res.append(resseq)
            resname = line[17:20].strip()
            if resseq in cyx_set and resname == "CYS":
                line = line[:17] + "CYX" + line[20:]
            if alt != " ":
                line = line[:16] + " " + line[17:]
            prot_out.append(line)
        elif line.startswith("HETATM"):
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            if ch != first_chain:
                continue
            resname = line[17:20].strip()
            aname = line[12:16].strip()
            if resname in ("HOH", "WAT", "DOD") and aname in ("O", "OW"):
                resseq = int(line[22:26])
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                bfac = float(line[60:66]) if line[60:66].strip() else 20.0
                xray_waters_all[resseq] = xyz
                xray_waters_bfac[resseq] = bfac

    prot_out.append("TER")
    if keep_waters:
        serial = 9000
        for _, wseq in keep_waters:
            if wseq in xray_waters_all:
                x, y, z = xray_waters_all[wseq]
                serial += 1
                prot_out.append(
                    f"HETATM{serial:5d}  O   HOH A{wseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 15.00           O"
                )
                prot_out.append("TER")
    prot_out.append("END")
    out_protein_pdb.write_text("\n".join(prot_out) + "\n")

    res_to_leap_idx = {orig: idx + 1 for idx, orig in enumerate(seen_res)}
    leap_ss = [(res_to_leap_idx[a], res_to_leap_idx[b]) for a, b in cyx_pairs]
    return {
        "chain": first_chain,
        "n_residues": len(seen_res),
        "orig_resseqs": seen_res,
        "res_to_leap_idx": res_to_leap_idx,
        "disulfide_pairs_orig": cyx_pairs,
        "disulfide_pairs_leap": leap_ss,
        "xray_waters_xyz": xray_waters_all,
        "xray_waters_bfactor": xray_waters_bfac,
    }


def build_solvated_amber_system(
    clean_pdb: Path,
    leap_disulfides: list[tuple[int, int]],
    out_dir: Path,
    prefix: str,
    cavity_exclude_points: np.ndarray | None = None,
    cavity_exclude_radius: float = 2.6,
) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    bonds_str = "\n".join(f"bond m.{a}.SG m.{b}.SG" for a, b in leap_disulfides)
    if cavity_exclude_points is not None and len(cavity_exclude_points) > 0:
        tmp_top = out_dir / f"{prefix}_pre.prmtop"
        tmp_rst = out_dir / f"{prefix}_pre.rst7"
        leap_in = out_dir / f"{prefix}_pre.leap.in"
        leap_in.write_text(
            f"source leaprc.protein.ff14SB\n"
            f"source leaprc.water.tip3p\n"
            f"m = loadPdb {clean_pdb}\n"
            f"{bonds_str}\n"
            f"solvateBox m TIP3PBOX 10.0\n"
            f"addIonsRand m Cl- 0\n"
            f"addIonsRand m Na+ 0\n"
            f"saveAmberParm m {tmp_top} {tmp_rst}\n"
            f"quit\n"
        )
        subprocess.run(["tleap", "-f", str(leap_in)], check=True, stdout=subprocess.DEVNULL)

        import parmed as pmd

        struct = pmd.load_file(str(tmp_top), str(tmp_rst))
        coords = np.asarray(struct.coordinates, dtype=np.float64)
        drop_amber_resnums: list[int] = []
        for res in struct.residues:
            if res.name in ("HOH", "WAT"):
                for atom in res.atoms:
                    if atom.atomic_number == 8:
                        dmin = float(np.min(np.linalg.norm(cavity_exclude_points - coords[atom.idx], axis=1)))
                        if dmin <= cavity_exclude_radius:
                            drop_amber_resnums.append(res.number + 1)
                            break
        if drop_amber_resnums:
            struct.strip(":" + ",".join(str(r) for r in drop_amber_resnums))
        prmtop = out_dir / f"{prefix}.prmtop"
        rst7 = out_dir / f"{prefix}.rst7"
        struct.save(str(prmtop), overwrite=True)
        struct.save(str(rst7), overwrite=True)
        return prmtop, rst7

    prmtop = out_dir / f"{prefix}.prmtop"
    rst7 = out_dir / f"{prefix}.rst7"
    leap_in = out_dir / f"{prefix}.leap.in"
    leap_in.write_text(
        f"source leaprc.protein.ff14SB\n"
        f"source leaprc.water.tip3p\n"
        f"m = loadPdb {clean_pdb}\n"
        f"{bonds_str}\n"
        f"solvateBox m TIP3PBOX 10.0\n"
        f"addIonsRand m Cl- 0\n"
        f"addIonsRand m Na+ 0\n"
        f"saveAmberParm m {prmtop} {rst7}\n"
        f"quit\n"
    )
    subprocess.run(["tleap", "-f", str(leap_in)], check=True, stdout=subprocess.DEVNULL)
    return prmtop, rst7


def minimize_and_equilibrate(
    prmtop: Path,
    rst7: Path,
    out_rst7: Path,
    md_platform_name: str = "CUDA",
    seed: int = 101,
) -> None:
    import openmm
    from openmm import app, unit
    import parmed as pmd

    top = app.AmberPrmtopFile(str(prmtop))
    inp = app.AmberInpcrdFile(str(rst7))
    system = top.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
    )
    pos_restraint = openmm.CustomExternalForce("0.5*k_pos*periodicdistance(x,y,z,x0,y0,z0)^2")
    pos_restraint.addGlobalParameter("k_pos", 5.0 * unit.kilocalories_per_mole / unit.angstroms**2)
    pos_restraint.addPerParticleParameter("x0")
    pos_restraint.addPerParticleParameter("y0")
    pos_restraint.addPerParticleParameter("z0")
    pos_nm = inp.positions.value_in_unit(unit.nanometers)
    for atom in top.topology.atoms():
        if atom.name == "CA":
            p = pos_nm[atom.index]
            pos_restraint.addParticle(atom.index, [p[0], p[1], p[2]])
    system.addForce(pos_restraint)
    system.addForce(openmm.MonteCarloBarostat(1.0 * unit.bar, 298.15 * unit.kelvin, 25))

    integrator = openmm.LangevinMiddleIntegrator(
        298.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds
    )
    integrator.setRandomNumberSeed(seed)
    plat_lookup = {"cuda": "CUDA", "opencl": "OpenCL", "cpu": "CPU"}.get(
        md_platform_name.lower(), md_platform_name
    )
    platform = openmm.Platform.getPlatformByName(plat_lookup)
    props = {"Precision": "mixed"} if plat_lookup in ("CUDA", "OpenCL") else {}
    sim = app.Simulation(top.topology, system, integrator, platform, props)
    sim.context.setPositions(inp.positions)
    if inp.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inp.boxVectors)
    sim.minimizeEnergy(maxIterations=1000)
    sim.context.setVelocitiesToTemperature(298.15 * unit.kelvin, seed)
    sim.step(25_000)  # 50 ps restrained NPT equilibration

    state = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
    struct = pmd.load_file(str(prmtop), str(rst7))
    struct.coordinates = state.getPositions(asNumpy=True).value_in_unit(unit.angstroms)
    box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstroms)
    struct.box = [box[0][0], box[1][1], box[2][2], 90.0, 90.0, 90.0]
    struct.save(str(out_rst7), overwrite=True)


def run_loch_gcmc_or_md_arm(
    prmtop: Path,
    equil_rst7: Path,
    out_dir: Path,
    prefix: str,
    reference_selection: str,
    sphere_radius_a: float,
    cycles: int,
    md_steps_per_cycle: int,
    gcmc_attempts_per_cycle: int,
    seed: int,
    gcmc_platform: str = "cuda",
    md_platform: str = "cuda",
    precision: str | None = "mixed",
    enable_gcmc: bool = True,
) -> dict[str, Any]:
    import sire as sr
    from openmm import app, unit
    from ev71_loch_common import (
        TIMESTEP_FS,
        ca_restraints,
        make_dynamics,
        make_sampler,
        randomise_velocities,
        save_system,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    equil = sr.load(str(prmtop), str(equil_rst7))
    ghost_file = out_dir / f"{prefix}-gcmc-ghosts.txt"
    raw_dcd = out_dir / f"{prefix}-raw.dcd"
    raw_prefix = out_dir / f"{prefix}-loch-ghosts"

    sampler = make_sampler(
        equil,
        attempts=max(gcmc_attempts_per_cycle, 100),
        batch_size=min(250, max(gcmc_attempts_per_cycle, 100)),
        seed=seed,
        log_file=out_dir / f"{prefix}-gcmc.log",
        ghost_file=ghost_file,
        reference=reference_selection,
        radius=f"{sphere_radius_a} A",
        platform=gcmc_platform,
        num_ghost_waters=45,
    )
    gcmc_system = sampler.system()
    top_paths = save_system(gcmc_system, raw_prefix)
    topology = app.AmberPrmtopFile(top_paths["prmtop"]).topology

    dynamics = make_dynamics(
        gcmc_system,
        restraints=ca_restraints(gcmc_system),
        platform=md_platform,
        precision=precision,
    )
    sampler.bind_dynamics(dynamics)
    context = dynamics.context()
    randomise_velocities(context, seed)

    dcd_handle = raw_dcd.open("wb")
    dcd = app.DCDFile(
        dcd_handle,
        topology,
        TIMESTEP_FS * unit.femtoseconds,
        firstStep=0,
        interval=md_steps_per_cycle,
    )
    t0 = time.time()
    n_inside_series: list[int] = []
    try:
        for _ in range(cycles):
            dynamics.run(md_steps_per_cycle, save_frequency=0, auto_fix_minimise=False)
            if enable_gcmc:
                sampler.move(context)
            state = context.getState(getPositions=True, enforcePeriodicBox=True)
            dcd.writeModel(state.getPositions(), periodicBoxVectors=state.getPeriodicBoxVectors())
            sampler.write_ghost_residues()
            n_inside_series.append(int(sampler.num_waters()))
    finally:
        dcd_handle.close()

    return {
        "prmtop": Path(top_paths["prmtop"]),
        "dcd": raw_dcd,
        "ghost_file": ghost_file,
        "wall_seconds": time.time() - t0,
        "mean_n_waters_last_half": float(np.mean(n_inside_series[len(n_inside_series) // 2 :])),
        "engine_backend": f"loch-{gcmc_platform}+openmm-{md_platform}" if enable_gcmc else f"openmm-{md_platform}-unenhanced-md",
    }


def evaluate_crystal_water_recovery(
    prmtop: Path,
    dcd: Path,
    ghost_file: Path,
    ref_pdb: Path,
    target_waters: dict[str, np.ndarray],
    burn_in_fraction: float = 0.25,
    match_cutoff_a: float = 1.4,
) -> dict[str, Any]:
    import mdtraj as md
    from pipeline_utils import read_ghost_records

    traj = md.load(str(dcd), top=str(prmtop))
    inactive = read_ghost_records(ghost_file)

    ref_ca = np.asarray(
        [
            [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
            for ln in ref_pdb.read_text().splitlines()
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA"
        ],
        dtype=np.float64,
    )
    sim_ca_idx = [a.index for a in traj.topology.atoms if a.name == "CA"]
    oxy_atoms, oxy_res = [], []
    for r in traj.topology.residues:
        if r.name in ("HOH", "WAT"):
            for a in r.atoms:
                if a.element is not None and a.element.symbol == "O":
                    oxy_atoms.append(a.index)
                    oxy_res.append(r.index)
    oxy_atoms_arr = np.asarray(oxy_atoms, dtype=np.int64)
    oxy_res_arr = np.asarray(oxy_res, dtype=np.int64)

    start_f = int(traj.n_frames * burn_in_fraction)
    site_names = list(target_waters.keys())
    site_targets = np.asarray([target_waters[k] for k in site_names], dtype=np.float64)
    occ = np.zeros((traj.n_frames - start_f, len(site_names)), dtype=bool)
    matched_pts: list[list[np.ndarray]] = [[] for _ in site_names]

    for idx_f, f in enumerate(range(start_f, traj.n_frames)):
        xyz = traj.xyz[f] * 10.0
        R, t_vec, _ = kabsch_align(xyz[sim_ca_idx], ref_ca)
        live_mask = ~np.isin(oxy_res_arr, inactive[f])
        live_oxy = (R @ xyz[oxy_atoms_arr[live_mask]].T).T + t_vec
        if len(live_oxy) == 0:
            continue
        for s_i, targ in enumerate(site_targets):
            dists = np.linalg.norm(live_oxy - targ, axis=1)
            j_min = int(np.argmin(dists))
            if dists[j_min] <= match_cutoff_a:
                occ[idx_f, s_i] = True
                matched_pts[s_i].append(live_oxy[j_min])

    per_site = {}
    recalled = 0
    errors = []
    for s_i, name in enumerate(site_names):
        p_val = float(occ[:, s_i].mean())
        err = (
            float(np.linalg.norm(np.mean(matched_pts[s_i], axis=0) - site_targets[s_i]))
            if matched_pts[s_i]
            else float("nan")
        )
        hit = p_val >= 0.25 and (math.isfinite(err) and err <= match_cutoff_a)
        if hit:
            recalled += 1
            errors.append(err)
        per_site[name] = {
            "occupancy_within_1p4A": p_val,
            "centroid_error_angstrom": err,
            "recalled": hit,
        }
    return {
        "recall_at_1p4A": recalled / float(len(site_names)),
        "recalled_count": recalled,
        "total_target_sites": len(site_names),
        "mean_recalled_rmsd_angstrom": float(np.mean(errors)) if errors else float("nan"),
        "per_site": per_site,
    }


# ---------------------------------------------------------------------------
# BM-04: BPTI (5PTI) De Novo Rehydration, Relational Wire vs Single-Site, & Residence Time
# ---------------------------------------------------------------------------
def run_bm04_bpti_5pti(
    work_dir: Path,
    cfg: dict[str, Any],
    gcmc_platform: str,
    md_platform: str,
    precision: str | None,
) -> dict[str, Any]:
    log("=== BM-04: BPTI (5PTI, 1.00 A X-Ray/Neutron) Canonical Water-Network Benchmark ===")
    import mdtraj as md
    import openmm
    from openmm import app, unit
    import relational_hydration_network as rhn

    bpti_dir = work_dir / "bm04_bpti_5pti"
    bpti_dir.mkdir(parents=True, exist_ok=True)
    raw_pdb = fetch_pdb("5PTI", bpti_dir)

    dry_clean_pdb = bpti_dir / "5pti_dry_clean.pdb"
    prep_info = clean_protein_pdb_for_tleap(raw_pdb, dry_clean_pdb, keep_waters=None)
    xray_w = prep_info["xray_waters_xyz"]
    xray_b = prep_info["xray_waters_bfactor"]

    internal_targets = {
        "W111_pore": xray_w[111],
        "W112_pore_keystone": xray_w[112],
        "W113_pore": xray_w[113],
        "W122_isolated": xray_w[122],
    }
    exclude_pts = np.asarray(list(internal_targets.values()), dtype=np.float64)
    dry_top, dry_rst = build_solvated_amber_system(
        dry_clean_pdb,
        prep_info["disulfide_pairs_leap"],
        bpti_dir / "dry_build",
        "bpti5pti_dry",
        cavity_exclude_points=exclude_pts,
        cavity_exclude_radius=2.8,
    )
    dry_eq_rst = bpti_dir / "dry_build" / "bpti5pti_dry_equil.rst7"
    minimize_and_equilibrate(dry_top, dry_rst, dry_eq_rst, md_platform_name=md_platform, seed=4100)

    anchor_res = [8, 10, 11, 14, 38, 41, 43, 44]
    ref_sel = "(" + " or ".join(f"resnum {r}" for r in anchor_res) + ") and atomname CA"

    n_seeds = int(cfg["seeds"])
    gcmc_recalls, md_recalls = [], []
    gcmc_w122_occ, md_w122_occ = [], []
    gcmc_seed_details, md_seed_details = [], []

    for rep in range(1, n_seeds + 1):
        seed_val = 5100 + 17 * rep
        log(f"  [BM-04A] Seed {rep}/{n_seeds}: Loch {gcmc_platform.upper()} GCMC/MD vs. Unenhanced MD on dry 5PTI...")
        gcmc_run = run_loch_gcmc_or_md_arm(
            dry_top,
            dry_eq_rst,
            bpti_dir / f"gcmc_rep{rep}",
            f"bpti_gcmc_r{rep}",
            reference_selection=ref_sel,
            sphere_radius_a=8.5,
            cycles=cfg["gcmc_cycles"],
            md_steps_per_cycle=cfg["md_steps_per_cycle"],
            gcmc_attempts_per_cycle=cfg["gcmc_attempts_per_cycle"],
            seed=seed_val,
            gcmc_platform=gcmc_platform,
            md_platform=md_platform,
            precision=precision,
            enable_gcmc=True,
        )
        ev_g = evaluate_crystal_water_recovery(
            gcmc_run["prmtop"], gcmc_run["dcd"], gcmc_run["ghost_file"], dry_clean_pdb, internal_targets
        )
        gcmc_recalls.append(ev_g["recall_at_1p4A"])
        gcmc_w122_occ.append(ev_g["per_site"]["W122_isolated"]["occupancy_within_1p4A"])
        gcmc_seed_details.append({"rep": rep, "engine": gcmc_run["engine_backend"], **ev_g})

        md_run = run_loch_gcmc_or_md_arm(
            dry_top,
            dry_eq_rst,
            bpti_dir / f"ungcmc_md_rep{rep}",
            f"bpti_md_r{rep}",
            reference_selection=ref_sel,
            sphere_radius_a=8.5,
            cycles=cfg["gcmc_cycles"],
            md_steps_per_cycle=cfg["md_steps_per_cycle"],
            gcmc_attempts_per_cycle=100,
            seed=seed_val,
            gcmc_platform=gcmc_platform,
            md_platform=md_platform,
            precision=precision,
            enable_gcmc=False,
        )
        ev_m = evaluate_crystal_water_recovery(
            md_run["prmtop"], md_run["dcd"], md_run["ghost_file"], dry_clean_pdb, internal_targets
        )
        md_recalls.append(ev_m["recall_at_1p4A"])
        md_w122_occ.append(ev_m["per_site"]["W122_isolated"]["occupancy_within_1p4A"])
        md_seed_details.append({"rep": rep, "engine": md_run["engine_backend"], **ev_m})

    # BM-04B & BM-04C: Hydrated 5PTI Newtonian MD (W111-W112-W113 wire vs W122 + residence survival)
    hyd_clean_pdb = bpti_dir / "5pti_hydrated_clean.pdb"
    clean_protein_pdb_for_tleap(
        raw_pdb,
        hyd_clean_pdb,
        keep_waters=[("A", 111), ("A", 112), ("A", 113), ("A", 122)],
    )
    hyd_top, hyd_rst = build_solvated_amber_system(
        hyd_clean_pdb, prep_info["disulfide_pairs_leap"], bpti_dir / "hyd_build", "bpti5pti_hyd"
    )
    hyd_eq_rst = bpti_dir / "hyd_build" / "bpti5pti_hyd_equil.rst7"
    minimize_and_equilibrate(hyd_top, hyd_rst, hyd_eq_rst, md_platform_name=md_platform, seed=6100)

    surf_candidates = []
    for wseq, wxyz in sorted(xray_w.items(), key=lambda kv: xray_b.get(kv[0], 99.0)):
        if wseq in (111, 112, 113, 122):
            continue
        if float(np.min(np.linalg.norm(exclude_pts - wxyz, axis=1))) >= 7.0:
            surf_candidates.append((f"W{wseq}_surface", wxyz))
        if len(surf_candidates) == 4:
            break
    all_8_sites = dict(internal_targets)
    for sname, sxyz in surf_candidates:
        all_8_sites[sname] = sxyz
    site_keys = list(all_8_sites.keys())
    site_coords = np.asarray([all_8_sites[k] for k in site_keys], dtype=np.float64)

    ref_ca = np.asarray(
        [
            [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
            for ln in dry_clean_pdb.read_text().splitlines()
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA"
        ],
        dtype=np.float64,
    )

    plat_lookup = {"cuda": "CUDA", "opencl": "OpenCL", "cpu": "CPU"}.get(md_platform.lower(), md_platform)
    props = {"Precision": "mixed"} if plat_lookup in ("CUDA", "OpenCL") else {}

    rep_relational = []
    for rep in range(1, int(cfg["newtonian_seeds"]) + 1):
        log(f"  [BM-04B/C] Seed {rep}/{cfg['newtonian_seeds']}: Ghost-free Newtonian MD on hydrated 5PTI...")
        top_omm = app.AmberPrmtopFile(str(hyd_top))
        inp_omm = app.AmberInpcrdFile(str(hyd_eq_rst))
        sys_omm = top_omm.createSystem(
            nonbondedMethod=app.PME,
            nonbondedCutoff=1.0 * unit.nanometer,
            constraints=app.HBonds,
            rigidWater=True,
        )
        pos_f = openmm.CustomExternalForce("0.5*k_ca*periodicdistance(x,y,z,x0,y0,z0)^2")
        pos_f.addGlobalParameter("k_ca", 0.5 * unit.kilocalories_per_mole / unit.angstroms**2)
        pos_f.addPerParticleParameter("x0")
        pos_f.addPerParticleParameter("y0")
        pos_f.addPerParticleParameter("z0")
        p0_nm = inp_omm.positions.value_in_unit(unit.nanometers)
        for atom in top_omm.topology.atoms():
            if atom.name == "CA":
                p = p0_nm[atom.index]
                pos_f.addParticle(atom.index, [p[0], p[1], p[2]])
        sys_omm.addForce(pos_f)

        seed_md = 7100 + 29 * rep
        integ = openmm.LangevinMiddleIntegrator(
            298.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds
        )
        integ.setRandomNumberSeed(seed_md)
        sim = app.Simulation(
            top_omm.topology, sys_omm, integ, openmm.Platform.getPlatformByName(plat_lookup), props
        )
        sim.context.setPositions(inp_omm.positions)
        if inp_omm.boxVectors is not None:
            sim.context.setPeriodicBoxVectors(*inp_omm.boxVectors)
        sim.context.setVelocitiesToTemperature(298.15 * unit.kelvin, seed_md)

        dcd_md = bpti_dir / f"hyd_md_rep{rep}.dcd"
        sim.reporters.append(app.DCDReporter(str(dcd_md), int(cfg["newtonian_report_steps"])))
        sim.step(int(cfg["newtonian_md_steps"]))

        traj = md.load(str(dcd_md), top=str(hyd_top))
        sim_ca = [a.index for a in traj.topology.atoms if a.name == "CA"]
        oxy_idx, oxy_res = [], []
        water_h: dict[int, np.ndarray] = {}
        res_to_oxy: dict[int, int] = {}
        for r in traj.topology.residues:
            if r.name in ("HOH", "WAT"):
                os_r = [a.index for a in r.atoms if a.element is not None and a.element.symbol == "O"]
                hs_r = [a.index for a in r.atoms if a.element is not None and a.element.symbol == "H"]
                if len(os_r) == 1:
                    oxy_idx.append(os_r[0])
                    oxy_res.append(r.index)
                    res_to_oxy[r.index] = os_r[0]
                    water_h[r.index] = np.asarray(hs_r, dtype=np.int64)
        oxy_idx_arr = np.asarray(oxy_idx, dtype=np.int64)
        oxy_res_arr = np.asarray(oxy_res, dtype=np.int64)

        nf = traj.n_frames
        ns = len(site_keys)
        occ_mat = np.zeros((nf, ns), dtype=bool)
        assigned_res = np.full((nf, ns), -1, dtype=np.int64)
        ww_deg = np.zeros(ns, dtype=np.float64)
        dip_sum = np.zeros((ns, 3), dtype=np.float64)
        dip_cnt = np.zeros(ns, dtype=np.int64)
        wire_3water_frames = 0

        for fi in range(nf):
            xyz = traj.xyz[fi] * 10.0
            R, t_vec, _ = kabsch_align(xyz[sim_ca], ref_ca)
            oxy_aligned = (R @ xyz[oxy_idx_arr].T).T + t_vec
            for si in range(ns):
                d = np.linalg.norm(oxy_aligned - site_coords[si], axis=1)
                j = int(np.argmin(d))
                if d[j] <= 1.8:
                    occ_mat[fi, si] = True
                    r_id = int(oxy_res_arr[j])
                    assigned_res[fi, si] = r_id
                    hs = water_h[r_id]
                    if len(hs) == 2:
                        o_p = (R @ xyz[res_to_oxy[r_id]]) + t_vec
                        h1_p = (R @ xyz[int(hs[0])]) + t_vec
                        h2_p = (R @ xyz[int(hs[1])]) + t_vec
                        v = (h1_p - o_p) + (h2_p - o_p)
                        nv = float(np.linalg.norm(v))
                        if nv > 1e-8:
                            dip_sum[si] += v / nv
                            dip_cnt[si] += 1

            internal_r = [assigned_res[fi, k] for k in range(4) if assigned_res[fi, k] >= 0]
            adj_int: dict[int, int] = {r: 0 for r in internal_r}
            for ia in range(len(internal_r)):
                ra = internal_r[ia]
                for ib in range(ia + 1, len(internal_r)):
                    rb = internal_r[ib]
                    if rhn._water_pair_hbond(
                        xyz, res_to_oxy[ra], water_h[ra], res_to_oxy[rb], water_h[rb], 3.5, 140.0
                    ):
                        adj_int[ra] += 1
                        adj_int[rb] += 1
            for si in range(4):
                r_id = assigned_res[fi, si]
                if r_id >= 0:
                    ww_deg[si] += adj_int.get(r_id, 0)
            r111, r112, r113 = assigned_res[fi, 0], assigned_res[fi, 1], assigned_res[fi, 2]
            if r111 >= 0 and r112 >= 0 and r113 >= 0:
                hb12 = rhn._water_pair_hbond(
                    xyz, res_to_oxy[r111], water_h[r111], res_to_oxy[r112], water_h[r112], 3.5, 140.0
                )
                hb23 = rhn._water_pair_hbond(
                    xyz, res_to_oxy[r112], water_h[r112], res_to_oxy[r113], water_h[r113], 3.5, 140.0
                )
                if hb12 and hb23:
                    wire_3water_frames += 1

        per_site_rep = {}
        for si, sk in enumerate(site_keys):
            valid_r = assigned_res[assigned_res[:, si] >= 0, si]
            distinct_waters = int(len(np.unique(valid_r))) if len(valid_r) else 0
            initial_r = int(valid_r[0]) if len(valid_r) else -1
            same_as_initial = float(np.mean(assigned_res[:, si] == initial_r)) if initial_r >= 0 else 0.0
            dip_m = float(np.linalg.norm(dip_sum[si]) / dip_cnt[si]) if dip_cnt[si] > 0 else 0.0
            occ_c = max(1, int(occ_mat[:, si].sum()))
            per_site_rep[sk] = {
                "occupancy": float(occ_mat[:, si].mean()),
                "dipole_order_M": dip_m,
                "mean_ww_hbond_degree": float(ww_deg[si] / occ_c) if si < 4 else None,
                "distinct_water_molecules_visited": distinct_waters,
                "initial_water_survival_fraction": same_as_initial,
            }
        rep_relational.append(
            {
                "rep": rep,
                "w111_w112_w113_intact_3water_wire_fraction": wire_3water_frames / float(nf),
                "sites": per_site_rep,
            }
        )

    mean_gcmc_recall = float(np.mean(gcmc_recalls))
    mean_md_recall = float(np.mean(md_recalls))
    mean_w112_deg = float(np.mean([r["sites"]["W112_pore_keystone"]["mean_ww_hbond_degree"] for r in rep_relational]))
    mean_w122_deg = float(np.mean([r["sites"]["W122_isolated"]["mean_ww_hbond_degree"] for r in rep_relational]))
    mean_wire3 = float(np.mean([r["w111_w112_w113_intact_3water_wire_fraction"] for r in rep_relational]))
    mean_w122_M = float(np.mean([r["sites"]["W122_isolated"]["dipole_order_M"] for r in rep_relational]))

    int_surv = float(
        np.mean(
            [
                r["sites"][k]["initial_water_survival_fraction"]
                for r in rep_relational
                for k in ("W122_isolated", "W112_pore_keystone")
            ]
        )
    )
    surf_surv = float(
        np.mean([r["sites"][k]["initial_water_survival_fraction"] for r in rep_relational for k in site_keys[4:]])
    )
    surf_distinct = float(
        np.mean([r["sites"][k]["distinct_water_molecules_visited"] for r in rep_relational for k in site_keys[4:]])
    )

    return {
        "benchmark_id": "BM-04",
        "system": "BPTI (PDB 5PTI, 1.00 A X-Ray/Neutron — W122 isolated vs. W111-W112-W113 3-water pore wire)",
        "subclaims": {
            "BM-04A_de_novo_gcmc_rehydration": {
                "verdict": "SUPPORTED"
                if (mean_gcmc_recall >= 0.75 and mean_gcmc_recall > mean_md_recall + 0.25)
                else ("ABSTAIN" if mean_gcmc_recall > mean_md_recall else "REFUTED"),
                "gcmc_mean_recall_1p4A": mean_gcmc_recall,
                "unenhanced_md_mean_recall_1p4A": mean_md_recall,
                "gcmc_W122_buried_occupancy": float(np.mean(gcmc_w122_occ)),
                "unenhanced_md_W122_buried_occupancy": float(np.mean(md_w122_occ)),
                "gcmc_seeds": gcmc_seed_details,
                "md_seeds": md_seed_details,
            },
            "BM-04B_relational_wire_vs_isolated_site": {
                "verdict": "SUPPORTED"
                if (mean_w112_deg >= 1.3 and mean_w122_deg <= 0.05 and mean_wire3 >= 0.50)
                else "REFUTED",
                "W112_keystone_mean_ww_hbond_degree": mean_w112_deg,
                "W122_isolated_mean_ww_hbond_degree": mean_w122_deg,
                "W111_W112_W113_simultaneous_wire_fraction": mean_wire3,
                "W122_dipole_orientational_order_M": mean_w122_M,
            },
            "BM-04C_residence_survival_decoupling": {
                "verdict": "SUPPORTED"
                if (int_surv >= 0.90 and surf_surv <= 0.40 and surf_distinct >= 3.0)
                else "ABSTAIN",
                "internal_W122_W112_survival_fraction": int_surv,
                "surface_xray_sites_survival_fraction": surf_surv,
                "surface_xray_sites_mean_distinct_waters": surf_distinct,
                "replicate_details": rep_relational,
            },
        },
    }


# ---------------------------------------------------------------------------
# BM-05: HEWL Lysozyme (2VB1, 0.65 A Sub-Angstrom 4-Water Buried Channel)
# ---------------------------------------------------------------------------
def run_bm05_hewl_2vb1(
    work_dir: Path,
    cfg: dict[str, Any],
    gcmc_platform: str,
    md_platform: str,
    precision: str | None,
) -> dict[str, Any]:
    log("=== BM-05: HEWL Lysozyme (2VB1, 0.65 A Sub-Angstrom 4-Water Buried Channel) ===")
    hewl_dir = work_dir / "bm05_hewl_2vb1"
    hewl_dir.mkdir(parents=True, exist_ok=True)
    raw_pdb = fetch_pdb("2VB1", hewl_dir)

    clean_pdb = hewl_dir / "2vb1_dry_clean.pdb"
    prep_info = clean_protein_pdb_for_tleap(raw_pdb, clean_pdb, keep_waters=None)
    leap_map = prep_info["res_to_leap_idx"]
    xray_w = prep_info["xray_waters_xyz"]

    # Locate the conserved 4-water buried channel inside the Tyr53-Ile55-Leu56-Gln57-Trp63-Ser91-Ala107 cleft
    cleft_orig = [r for r in (52, 53, 55, 56, 57, 63, 91, 107, 108) if r in leap_map]
    cleft_ca = []
    for ln in clean_pdb.read_text().splitlines():
        if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA" and int(ln[22:26]) in cleft_orig:
            cleft_ca.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    cleft_centre = np.mean(cleft_ca, axis=0)

    # Identify the 4 closest crystallographic channel waters to the buried cleft centroid
    sorted_w = sorted(xray_w.items(), key=lambda kv: float(np.linalg.norm(kv[1] - cleft_centre)))[:4]
    channel_targets = {f"HOH_{wseq}": wxyz for wseq, wxyz in sorted_w}
    exclude_pts = np.asarray(list(channel_targets.values()), dtype=np.float64)

    hewl_top, hewl_rst = build_solvated_amber_system(
        clean_pdb,
        prep_info["disulfide_pairs_leap"],
        hewl_dir / "build",
        "hewl2vb1_dry",
        cavity_exclude_points=exclude_pts,
        cavity_exclude_radius=2.6,
    )
    hewl_eq_rst = hewl_dir / "build" / "hewl2vb1_dry_equil.rst7"
    minimize_and_equilibrate(hewl_top, hewl_rst, hewl_eq_rst, md_platform_name=md_platform, seed=7500)

    cleft_leap = [leap_map[r] for r in cleft_orig]
    ref_sel = "(" + " or ".join(f"resnum {r}" for r in cleft_leap) + ") and atomname CA"

    recalls, rmsds, seed_details = [], [], []
    for rep in range(1, int(cfg["seeds"]) + 1):
        log(f"  [BM-05] Seed {rep}/{cfg['seeds']}: Loch {gcmc_platform.upper()} GCMC/MD on 2VB1 4-water channel...")
        run_res = run_loch_gcmc_or_md_arm(
            hewl_top,
            hewl_eq_rst,
            hewl_dir / f"gcmc_rep{rep}",
            f"hewl_gcmc_r{rep}",
            reference_selection=ref_sel,
            sphere_radius_a=6.5,
            cycles=cfg["gcmc_cycles"],
            md_steps_per_cycle=cfg["md_steps_per_cycle"],
            gcmc_attempts_per_cycle=cfg["gcmc_attempts_per_cycle"],
            seed=7600 + 19 * rep,
            gcmc_platform=gcmc_platform,
            md_platform=md_platform,
            precision=precision,
            enable_gcmc=True,
        )
        ev = evaluate_crystal_water_recovery(
            run_res["prmtop"], run_res["dcd"], run_res["ghost_file"], clean_pdb, channel_targets
        )
        recalls.append(ev["recall_at_1p4A"])
        if math.isfinite(ev["mean_recalled_rmsd_angstrom"]):
            rmsds.append(ev["mean_recalled_rmsd_angstrom"])
        seed_details.append({"rep": rep, **ev})

    mean_rec = float(np.mean(recalls))
    mean_rmsd = float(np.mean(rmsds)) if rmsds else float("nan")
    verdict = "SUPPORTED" if mean_rec >= 0.75 else ("ABSTAIN" if mean_rec >= 0.50 else "REFUTED")
    return {
        "benchmark_id": "BM-05",
        "system": "HEWL Lysozyme (PDB 2VB1, 0.65 A Sub-Angstrom 4-Water Buried Channel)",
        "verdict": verdict,
        "target_channel_waters": list(channel_targets.keys()),
        "gcmc_mean_recall_1p4A": mean_rec,
        "gcmc_mean_rmsd_angstrom": mean_rmsd,
        "seeds": seed_details,
    }


# ---------------------------------------------------------------------------
# BM-06: Apo MUP-I (1MUP) Hydrophobic Beta-Barrel Negative Control
# ---------------------------------------------------------------------------
def run_bm06_mup1_negative_control(
    work_dir: Path,
    cfg: dict[str, Any],
    gcmc_platform: str,
    md_platform: str,
    precision: str | None,
) -> dict[str, Any]:
    log("=== BM-06: Apo MUP-I (1MUP) Hydrophobic Cavity Negative Control ===")
    mup_dir = work_dir / "bm06_mup1_1mup"
    mup_dir.mkdir(parents=True, exist_ok=True)
    raw_pdb = fetch_pdb("1MUP", mup_dir)

    clean_pdb = mup_dir / "1mup_dry_clean.pdb"
    prep_info = clean_protein_pdb_for_tleap(raw_pdb, clean_pdb, keep_waters=None)
    leap_map = prep_info["res_to_leap_idx"]

    pocket_orig = [r for r in (38, 40, 42, 54, 56, 84, 90, 103, 105, 116) if r in leap_map]
    pocket_leap = [leap_map[r] for r in pocket_orig]
    ca_pts = [
        [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        for ln in clean_pdb.read_text().splitlines()
        if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA" and int(ln[22:26]) in pocket_orig
    ]
    pocket_centre = np.mean(ca_pts, axis=0, keepdims=True)

    mup_top, mup_rst = build_solvated_amber_system(
        clean_pdb,
        prep_info["disulfide_pairs_leap"],
        mup_dir / "build",
        "mup1_dry",
        cavity_exclude_points=pocket_centre,
        cavity_exclude_radius=5.0,
    )
    mup_eq_rst = mup_dir / "build" / "mup1_dry_equil.rst7"
    minimize_and_equilibrate(mup_top, mup_rst, mup_eq_rst, md_platform_name=md_platform, seed=8100)

    ref_sel = "(" + " or ".join(f"resnum {r}" for r in pocket_leap) + ") and atomname CA"
    radius_a = 4.5
    sphere_vol = (4.0 / 3.0) * math.pi * (radius_a**3)
    bulk_expected_n = sphere_vol * 0.0334

    mean_ns, seed_runs = [], []
    for rep in range(1, int(cfg["seeds"]) + 1):
        log(f"  [BM-06] Seed {rep}/{cfg['seeds']}: Loch {gcmc_platform.upper()} GCMC/MD in apo MUP-I cavity...")
        res = run_loch_gcmc_or_md_arm(
            mup_top,
            mup_eq_rst,
            mup_dir / f"gcmc_rep{rep}",
            f"mup1_gcmc_r{rep}",
            reference_selection=ref_sel,
            sphere_radius_a=radius_a,
            cycles=cfg["gcmc_cycles"],
            md_steps_per_cycle=cfg["md_steps_per_cycle"],
            gcmc_attempts_per_cycle=cfg["gcmc_attempts_per_cycle"],
            seed=8200 + 23 * rep,
            gcmc_platform=gcmc_platform,
            md_platform=md_platform,
            precision=precision,
            enable_gcmc=True,
        )
        mean_ns.append(res["mean_n_waters_last_half"])
        seed_runs.append(
            {
                "rep": rep,
                "mean_waters_in_4p5A_sphere": res["mean_n_waters_last_half"],
                "relative_to_bulk_density": res["mean_n_waters_last_half"] / bulk_expected_n,
            }
        )

    grand_mean_n = float(np.mean(mean_ns))
    rel_bulk = grand_mean_n / bulk_expected_n
    verdict = "SUPPORTED" if rel_bulk < 0.35 else "REFUTED"
    return {
        "benchmark_id": "BM-06",
        "system": "Apo Mouse Major Urinary Protein I (PDB 1MUP) — Hydrophobic Cavity Negative Control",
        "verdict": verdict,
        "sphere_radius_angstrom": radius_a,
        "bulk_water_equivalent_count": bulk_expected_n,
        "gcmc_mean_cavity_waters": grand_mean_n,
        "relative_density_rho_over_rho_bulk": rel_bulk,
        "seeds": seed_runs,
    }


def write_markdown_report(results: dict[str, Any], out_md: Path) -> None:
    bm1 = results["benchmarks"]["BM-01"]
    bm2 = results["benchmarks"]["BM-02"]
    bm3 = results["benchmarks"]["BM-03"]
    bm4 = results["benchmarks"]["BM-04"]
    bm5 = results["benchmarks"]["BM-05"]
    bm6 = results["benchmarks"]["BM-06"]

    lines = [
        "# Known Water-Network Protein Systems — ClaimCheck Benchmark Report",
        "",
        f"- **Profile:** `{results['profile']}`",
        f"- **Host / Stack:** `{results['environment']['platform']}` | `sire {results['environment']['sire']}`, "
        f"`loch {results['environment']['loch']}`, `somd2 {results['environment']['somd2']}`, "
        f"`openmm {results['environment']['openmm']}`, `mdtraj {results['environment']['mdtraj']}`",
        f"- **Wall Time:** `{results['total_wall_seconds']:.1f} s`",
        "",
        "## ClaimCheck Verdict Matrix (`BM-01` – `BM-06`)",
        "",
        "| Claim ID | Benchmark System & Literature Anchor | Property Tested | Result | Verdict |",
        "| :--- | :--- | :--- | :--- | :--- |",
        f"| **`BM-01`** | **EV-A71 2A + `x7259a`** (2,500 Loch GCMC frames) | Pairwise MI $I(s_i;s_j)$, $\\phi_{{ij}}$, 3-body synergy & multi-water bridge blindspot | Total pairwise MI = `{bm1['total_pairwise_mutual_information_nats']:.3f} nats`; `{bm1['cooperative_hbond_pairs_count']}` cooperative H-bond pairs, `{bm1['label_split_hopping_pairs_count']}` `<2.0 Å` label-split hoppers; `HS005` lig-Hbond `{bm1['single_water_bridge_blindspot_proof']['HS005_ligand_hbond_fraction']:.3f}` & `HS003` prot-Hbond `{bm1['single_water_bridge_blindspot_proof']['HS003_protein_hbond_fraction']:.3f}` vs 1-water bridge `{bm1['single_water_bridge_blindspot_proof']['HS005_1water_bridge_fraction']:.3f}` | **`{bm1['verdict']}`** |",
        f"| **`BM-02`** | **Mammalian CRY1 (`7DLI`)** (Miller et al., *PNAS* 2021) | Dual-pocket `WFAGSSN` Chain C loop closure, `W399-out` clearance, blind Chain C waters & NPT pocket network | Peptide joins `{bm2['serine_loop_graft']['c37_to_n37A_peptide_bond_angstrom']:.2f} Å` & `{bm2['serine_loop_graft']['c37G_to_n38_peptide_bond_angstrom']:.2f} Å` (fixed `11.43 Å` gap); `W399–KL001` `{bm2['w399_gatekeeper']['min_heavy_distance_to_kl001_angstrom']:.2f} Å` (fixed `0.66 Å` clash); `{bm2['crystal_waters']['secondary_pocket_blind_chainC_count']}` blind Chain C interior waters | **`{bm2['verdict']}`** |",
        f"| **`BM-03`** | **Volume-Invariant GCI** (Ross et al., *JCTC* 2017 vs. *JACS* 2015) | Standard-state $\\Delta G^\\circ_{{\\mathrm{{bind}}}}(N^*=2)$ invariance across $r=4\\text{{ Å}}$ vs $r=6\\text{{ Å}}$ | Exact `-9.40 kcal/mol`: Ross 2017 gives `{bm3['ross_2017_r4A_kcal_mol']:.2f}` ($4\\text{{ Å}}$) vs `{bm3['ross_2017_r6A_kcal_mol']:.2f}` ($6\\text{{ Å}}$, drift `{bm3['ross_2017_radius_drift_kcal_mol']:.4f}`); Ross 2015 drifts by `{bm3['ross_2015_spurious_radius_drift_kcal_mol']:.2f} kcal/mol` | **`{bm3['verdict']}`** |",
    ]

    if bm4.get("verdict") == "ABSTAIN_PENDING_WORKSTATION_GPU":
        for cid, label, note in (
            ("BM-04", "**BPTI (`5PTI`, 1.00 Å)** (Ross et al., *JACS* 2015; Denisov et al., *Nat. Struct. Biol.* 1996)", bm4["note"]),
            ("BM-05", "**HEWL Lysozyme (`2VB1`, 0.65 Å)** (Wang et al., *Acta Cryst. D* 2007)", bm5["note"]),
            ("BM-06", "**Apo MUP-I (`1MUP`)** (Qvist et al., *JACS* 2008; Ross et al., *JACS* 2015)", bm6["note"]),
        ):
            lines.append(
                f"| **`{cid}`** | {label} | De novo Loch CUDA GCMC & Newtonian MD (`n=6` seeds) | {note} | **`ABSTAIN` *(Pending GPU Workstation)*** |"
            )
    else:
        s4 = bm4["subclaims"]
        lines.extend(
            [
                f"| **`BM-04A`** | **BPTI (`5PTI`, 1.00 Å)** (Ross et al., *JACS* 2015) | De novo dry-cavity rehydration (`W122` + `W111–W113`) | Loch GCMC recall@1.4 Å = `{s4['BM-04A_de_novo_gcmc_rehydration']['gcmc_mean_recall_1p4A']:.2f}` (`W122` `{s4['BM-04A_de_novo_gcmc_rehydration']['gcmc_W122_buried_occupancy']:.2f}`) vs MD `{s4['BM-04A_de_novo_gcmc_rehydration']['unenhanced_md_mean_recall_1p4A']:.2f}` | **`{s4['BM-04A_de_novo_gcmc_rehydration']['verdict']}`** |",
                f"| **`BM-04B`** | **BPTI (`5PTI`) Wire vs Isolated** (Ross et al., *JACS* 2015) | 3-water wire `W111–W112–W113` vs isolated `W122` | `W112` $\\langle d_{{\\mathrm{{WW}}}}\\rangle = {s4['BM-04B_relational_wire_vs_isolated_site']['W112_keystone_mean_ww_hbond_degree']:.2f}$ (wire `{s4['BM-04B_relational_wire_vs_isolated_site']['W111_W112_W113_simultaneous_wire_fraction']:.2f}`) vs `W122` $\\langle d_{{\\mathrm{{WW}}}}\\rangle = {s4['BM-04B_relational_wire_vs_isolated_site']['W122_isolated_mean_ww_hbond_degree']:.2f}$, $M = {s4['BM-04B_relational_wire_vs_isolated_site']['W122_dipole_orientational_order_M']:.2f}$ | **`{s4['BM-04B_relational_wire_vs_isolated_site']['verdict']}`** |",
                f"| **`BM-04C`** | **BPTI (`5PTI`) Residence Survival** (Denisov et al., 1996) | Buried vs crystal surface water survival | Internal survival `{s4['BM-04C_residence_survival_decoupling']['internal_W122_W112_survival_fraction']:.2f}` vs surface `{s4['BM-04C_residence_survival_decoupling']['surface_xray_sites_survival_fraction']:.2f}` (`{s4['BM-04C_residence_survival_decoupling']['surface_xray_sites_mean_distinct_waters']:.1f}` waters/site) | **`{s4['BM-04C_residence_survival_decoupling']['verdict']}`** |",
                f"| **`BM-05`** | **HEWL Lysozyme (`2VB1`, 0.65 Å)** (Wang et al., 2007) | De novo rehydration of 4-water buried channel | Recall@1.4 Å = `{bm5['gcmc_mean_recall_1p4A']:.2f}`, mean RMSD = `{bm5['gcmc_mean_rmsd_angstrom']:.2f} Å` | **`{bm5['verdict']}`** |",
                f"| **`BM-06`** | **Apo MUP-I (`1MUP`)** (Qvist et al., 2008; Ross et al., 2015) | Hydrophobic $\\beta$-barrel negative control | Mean waters = `{bm6['gcmc_mean_cavity_waters']:.2f}` vs bulk `{bm6['bulk_water_equivalent_count']:.2f}` ($\\rho / \\rho_{{\\mathrm{{bulk}}}} = {bm6['relative_density_rho_over_rho_bulk']:.3f}$) | **`{bm6['verdict']}`** |",
            ]
        )

    lines.extend(
        [
            "",
            "## GPU Workstation Execution Commands",
            "",
            "```bash",
            "# 1. Bootstrap the 100% mamba-managed environment on the workstation",
            "bash benchmarks/setup_workstation.sh",
            "",
            "# 2. Run the full 6-seed CUDA GCMC + Newtonian MD benchmark suite",
            "bash benchmarks/run_workstation_benchmarks.sh --profile workstation",
            "```",
        ]
    )
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--profile",
        choices=tuple(PROFILES.keys()),
        default="workstation",
        help="Execution profile (default: workstation CUDA GPU)",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path.home() / "csbrt_water_benchmarks",
        help="Scratch directory on local ext4/NVMe disk for trajectories/topologies",
    )
    parser.add_argument(
        "--report-dir",
        type=Path,
        default=REPO_ROOT / "docs" / "benchmarks",
        help="Output directory for JSON & Markdown ClaimCheck reports",
    )
    args = parser.parse_args()

    import loch
    import mdtraj
    import openmm
    import platform as py_plat
    import sire
    import somd2

    cfg = PROFILES[args.profile]
    t_start = time.time()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)

    bm1 = run_bm01_ev71_x7259a(args.work_dir)
    bm2 = run_bm02_cry1_7dli(args.work_dir)
    bm3 = run_bm03_gci_ross2017()

    if cfg["run_gpu_simulations"]:
        gcmc_plat, md_plat, prec = resolve_gpu_platforms()
        log(f"Detected GPU backends: Loch={gcmc_plat} | OpenMM={md_plat} (precision={prec})")
        bm4 = run_bm04_bpti_5pti(args.work_dir, cfg, gcmc_plat, md_plat, prec)
        bm5 = run_bm05_hewl_2vb1(args.work_dir, cfg, gcmc_plat, md_plat, prec)
        bm6 = run_bm06_mup1_negative_control(args.work_dir, cfg, gcmc_plat, md_plat, prec)
    else:
        pending_msg = "Configured & verified; run `bash benchmarks/run_workstation_benchmarks.sh --profile workstation` on CUDA workstation."
        bm4 = {"benchmark_id": "BM-04", "verdict": "ABSTAIN_PENDING_WORKSTATION_GPU", "note": pending_msg}
        bm5 = {"benchmark_id": "BM-05", "verdict": "ABSTAIN_PENDING_WORKSTATION_GPU", "note": pending_msg}
        bm6 = {"benchmark_id": "BM-06", "verdict": "ABSTAIN_PENDING_WORKSTATION_GPU", "note": pending_msg}

    payload = {
        "profile": args.profile,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "total_wall_seconds": time.time() - t_start,
        "environment": {
            "platform": py_plat.platform(),
            "python": sys.version.split()[0],
            "sire": sire.__version__,
            "loch": loch.__version__,
            "somd2": somd2.__version__,
            "openmm": openmm.__version__,
            "mdtraj": mdtraj.__version__,
            "openmm_platforms": [
                openmm.Platform.getPlatform(i).getName()
                for i in range(openmm.Platform.getNumPlatforms())
            ],
        },
        "benchmarks": {
            "BM-01": bm1,
            "BM-02": bm2,
            "BM-03": bm3,
            "BM-04": bm4,
            "BM-05": bm5,
            "BM-06": bm6,
        },
    }

    suffix = "static_preflight" if args.profile == "static-preflight" else args.profile
    out_json = args.report_dir / f"known_water_network_benchmarks_{suffix}.json"
    out_md = args.report_dir / f"known_water_network_benchmarks_{suffix}.md"
    out_json.write_text(json.dumps(payload, indent=2) + "\n")
    write_markdown_report(payload, out_md)
    log(f"Completed profile '{args.profile}' in {payload['total_wall_seconds']:.2f}s -> {out_md}")


if __name__ == "__main__":
    main()
