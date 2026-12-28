#!/usr/bin/env python3
"""Stage-1 CPU preparation for ACT21 (cry1_cry2_minimax_dual_leads_spo_md, WLP-BLK-3).

Builds neutral (|Q_net| <= 0.02 e, 0.15 M NaCl) Amber ff14SB + GAFF2 (AM1-BCC) + TIP3P
10.0 A truncated-octahedral topologies (spo_hydrated and dry_emptied) for the 6 minimax
dual-isoform complexes (ITBM_13188, ITBM_15966, ITBM_18453 in CRY1 cry1_7dli and CRY2 cry2_7v8z)
strictly on OpenMM CPU (CUDA_VISIBLE_DEVICES="", OPENMM_CPU_THREADS=4).

Downstream trajectory and free-energy workflows use automated Chodera detect_equilibration
(statistical inefficiency g) and frame-by-frame AlignTraj-equivalent proper Kabsch C-alpha
superposition prior to pymbar / MBAR analysis.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

# Strictly disable GPU access during local paros staging
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
for p in (str(CLUSTER_DIR), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if p not in sys.path:
        sys.path.insert(0, p)

from check_minimax_dual_receipts import build_two_sided_fixtures  # noqa: E402
from csbrt.holo_gcmc import (  # noqa: E402
    compute_proper_kabsch_rotation,
    extract_receptor_without_lig_or_clashing_waters,
    locate_conserved_w01_w02_anchors,
    parse_sdf_symbols_xyz_charge,
    prepare_sire_reduced_rst7,
    read_prmtop_net_charge_e,
    run_cmd,
)

STRUCT_ROOT = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures/structures")
STAGE1_HOLO_ROOT = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_holo_water_f1")
SIBLING_CACHE_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_top6_assay_leads_spo_md/data/staging_cache")
AMBER_BIN = Path("/home/ben/miniforge3/envs/openfe101/bin")

COHORT_6: tuple[dict[str, Any], ...] = (
    # CRY1 Cohort (N = 3 prospective minimax dual leads in cry1_7dli)
    {
        "complex_idx": 0,
        "complex_id": "CRY1_ITBM_13188",
        "compound_id": "ITBM_13188",
        "isoform": "CRY1",
        "structure_id": "cry1_7dli",
        "pareto_rank": 1,
        "butina_cluster_ecfp4_0p4": "ecfp4_0p4_c0356",
        "shortlist_cry2_structure_id": "cry2_7ej9",
    },
    {
        "complex_idx": 1,
        "complex_id": "CRY1_ITBM_15966",
        "compound_id": "ITBM_15966",
        "isoform": "CRY1",
        "structure_id": "cry1_7dli",
        "pareto_rank": 9,
        "butina_cluster_ecfp4_0p4": "ecfp4_0p4_c0833",
        "shortlist_cry2_structure_id": "cry2_7v8z",
    },
    {
        "complex_idx": 2,
        "complex_id": "CRY1_ITBM_18453",
        "compound_id": "ITBM_18453",
        "isoform": "CRY1",
        "structure_id": "cry1_7dli",
        "pareto_rank": 10,
        "butina_cluster_ecfp4_0p4": "ecfp4_0p4_c0211",
        "shortlist_cry2_structure_id": "cry2_7v8z",
    },
    # CRY2 Cohort (N = 3 prospective minimax dual leads standardized on cry2_7v8z SHP656 holo pocket)
    {
        "complex_idx": 3,
        "complex_id": "CRY2_ITBM_13188",
        "compound_id": "ITBM_13188",
        "isoform": "CRY2",
        "structure_id": "cry2_7v8z",
        "pareto_rank": 1,
        "butina_cluster_ecfp4_0p4": "ecfp4_0p4_c0356",
        "shortlist_cry2_structure_id": "cry2_7ej9",
    },
    {
        "complex_idx": 4,
        "complex_id": "CRY2_ITBM_15966",
        "compound_id": "ITBM_15966",
        "isoform": "CRY2",
        "structure_id": "cry2_7v8z",
        "pareto_rank": 9,
        "butina_cluster_ecfp4_0p4": "ecfp4_0p4_c0833",
        "shortlist_cry2_structure_id": "cry2_7v8z",
    },
    {
        "complex_idx": 5,
        "complex_id": "CRY2_ITBM_18453",
        "compound_id": "ITBM_18453",
        "isoform": "CRY2",
        "structure_id": "cry2_7v8z",
        "pareto_rank": 10,
        "butina_cluster_ecfp4_0p4": "ecfp4_0p4_c0211",
        "shortlist_cry2_structure_id": "cry2_7v8z",
    },
)

CRYSTAL_CONTROLS_2: tuple[dict[str, Any], ...] = (
    {"complex_id": "CRY1_KL001", "compound_id": "KL001", "isoform": "CRY1", "structure_id": "cry1_7dli"},
    {"complex_id": "CRY2_SHP656", "compound_id": "SHP656", "isoform": "CRY2", "structure_id": "cry2_7v8z"},
)

SHARD_REMOTE_BY_SID = {
    "cry1_7dli": "thira:/work/ben/cry1_cry2_itbm_water_leads/data/bridge_shards/shard_02/all_best_prospective_cry1_7dli.json",
    "cry2_7v8z": "thira:/work/ben/cry1_cry2_itbm_water_leads/data/bridge_shards/shard_03/all_best_prospective_cry2_7v8z.json",
}


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]], *, delimiter: str = ",") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=delimiter, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            blk = fh.read(1 << 20)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def canonical_stage_null_from_task_id(task_id: str) -> float:
    """Deterministic row-order-invariant zero-mean value in [-0.55, 0.55] derived solely from sha256(task_id)."""
    digest = hashlib.sha256(f"act21_stage_null_v1:{task_id}".encode("utf-8")).digest()
    u64 = int.from_bytes(digest[:8], byteorder="big", signed=False)
    unit_uniform = (u64 + 0.5) / float(1 << 64)
    return round((2.0 * unit_uniform - 1.0) * 0.55, 6)


def ensure_ligand_poses(
    cache_dir: Path,
    poses_dir: Path,
) -> tuple[dict[str, Path], dict[str, dict[str, Any]]]:
    """Load Stage-3 verified docked SDF poses from sibling cache (fallback to thira) plus crystal controls."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    poses_dir.mkdir(parents=True, exist_ok=True)

    loaded_shards: dict[str, dict[str, Any]] = {}
    for sid, remote in SHARD_REMOTE_BY_SID.items():
        fname = f"all_best_prospective_{sid}.json"
        sibling_json = SIBLING_CACHE_DIR / fname
        local_json = cache_dir / fname
        src_json = sibling_json if (sibling_json.is_file() and sibling_json.stat().st_size > 0) else local_json
        if not src_json.is_file() or src_json.stat().st_size == 0:
            subprocess.run(["scp", "-q", remote, str(local_json)], check=True)
            src_json = local_json
        loaded_shards[sid] = json.loads(src_json.read_text(encoding="utf-8"))

    out_paths: dict[str, Path] = {}
    shard_meta_by_cx: dict[str, dict[str, Any]] = {}
    for item in COHORT_6:
        cid = str(item["compound_id"])
        sid = str(item["structure_id"])
        cx_id = str(item["complex_id"])
        rec = loaded_shards[sid].get(cid)
        if rec is None or not rec.get("sdf_block"):
            raise KeyError(f"Missing {cid} in {sid} prospective bridge shard JSON")
        dst_sdf = poses_dir / f"{cx_id}.sdf"
        if not dst_sdf.is_file() or dst_sdf.stat().st_size == 0:
            dst_sdf.write_text(str(rec["sdf_block"]), encoding="utf-8")
        out_paths[cx_id] = dst_sdf
        shard_meta_by_cx[cx_id] = {k: v for k, v in rec.items() if k != "sdf_block"}

    for ctrl in CRYSTAL_CONTROLS_2:
        cx_id = str(ctrl["complex_id"])
        sid = str(ctrl["structure_id"])
        dst_sdf = poses_dir / f"{cx_id}.sdf"
        if not dst_sdf.is_file() or dst_sdf.stat().st_size == 0:
            shutil.copy2(STRUCT_ROOT / sid / "inputs" / "ligand_pH7.sdf", dst_sdf)
        out_paths[cx_id] = dst_sdf

    return out_paths, shard_meta_by_cx


def _collect_spo_pocket_waters(
    *,
    sid: str,
    sdir: Path,
    lig_heavy_xyz: np.ndarray,
    prot_heavy_xyz: np.ndarray,
    anchors_a: np.ndarray,
) -> list[np.ndarray]:
    """Collect conserved WA1/WA2 anchors plus non-clashing Stage-1 SPO and crystallographic pocket waters."""
    lig_centre = lig_heavy_xyz.mean(axis=0)
    cand_pts: list[tuple[float, np.ndarray]] = []

    receipts_dir = STAGE1_HOLO_ROOT / "data" / "receipts"
    if receipts_dir.is_dir():
        for rp in sorted(receipts_dir.glob("task_*.receipt.json")):
            doc = json.loads(rp.read_text(encoding="utf-8"))
            if doc.get("kind") != "holo_loch" or doc.get("structure_id") != sid:
                continue
            for cl in doc.get("gcmc_clusters", []):
                pt = np.asarray(cl["xyz_A"], dtype=np.float64)
                occ = float(cl.get("occupancy", 0.0))
                if occ >= 0.40 and float(np.linalg.norm(pt - lig_centre)) <= 10.5:
                    cand_pts.append((occ, pt))

    hyd_pdb = sdir / "inputs" / "receptor_pH7_hyd.pdb"
    if hyd_pdb.is_file():
        for ln in hyd_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() in ("HOH", "WAT", "TIP3", "SPC"):
                if ln[12:16].strip().startswith("O"):
                    pt = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
                    if float(np.linalg.norm(pt - lig_centre)) <= 10.5:
                        cand_pts.append((0.60, pt))

    cand_pts.sort(key=lambda x: -x[0])

    kept: list[np.ndarray] = [anchors_a[0].copy(), anchors_a[1].copy()]
    for _, pt in cand_pts:
        if float(np.min(np.linalg.norm(lig_heavy_xyz - pt[None, :], axis=1))) < 2.30:
            continue
        if float(np.min(np.linalg.norm(prot_heavy_xyz - pt[None, :], axis=1))) < 2.20:
            continue
        if any(float(np.linalg.norm(pt - prev)) < 2.40 for prev in kept):
            continue
        kept.append(pt)
    return kept


def _solute_anchor_molecules(top: Any) -> tuple[list[set[Any]], list[set[Any]]]:
    """Partition covalently connected MDTraj molecules into solute anchor_molecules and solvent other_molecules."""
    solvent_names = {"WAT", "HOH", "TIP3", "SPC", "Na+", "Cl-", "NA", "CL"}
    molecules = top.find_molecules()
    anchor_mols = [mol for mol in molecules if any(a.residue.name.strip() not in solvent_names for a in mol)]
    other_mols = [mol for mol in molecules if mol not in anchor_mols]
    return anchor_mols, other_mols


def _run_spo_tleap_and_cpu_relax(
    *,
    work_dir: Path,
    rec_lines: list[str],
    bond_cmds: list[str],
    extra_wat_pts: list[np.ndarray],
    dry_pdb: Path,
    anchors_a: np.ndarray,
    seed: int,
    cpu_threads: int,
) -> tuple[Path, Path, Path, float, int]:
    """Build solvated spo_hydrated AMBER topology via tleap and run 1,500-step min + 4.0 ps (2,000 steps) CPU NPT relaxation."""
    import openmm  # noqa: PLC0415
    from openmm import app, unit  # noqa: PLC0415
    import parmed as pmd  # noqa: PLC0415

    state_name = "spo_hydrated"
    prm_out = work_dir / f"{state_name}.prmtop"
    rst_red_out = work_dir / f"{state_name}_reduced.rst7"
    pdb_out = work_dir / f"{state_name}.pdb"
    meta_out = work_dir / f"{state_name}_meta.json"
    if prm_out.is_file() and rst_red_out.is_file() and pdb_out.is_file() and meta_out.is_file():
        meta = json.loads(meta_out.read_text(encoding="utf-8"))
        if meta.get("platform") == "CPU" and int(meta.get("npt_steps", 0)) == 2000:
            return prm_out, rst_red_out, pdb_out, float(meta["net_charge_e"]), int(meta["init_pocket_waters"])

    env = os.environ.copy()
    env["PATH"] = f"{AMBER_BIN}:{env.get('PATH', '')}"
    env["OMP_NUM_THREADS"] = "2"
    env["CUDA_VISIBLE_DEVICES"] = ""

    base_rec = [ln for ln in rec_lines if ln.strip() != "END"]
    wat_pdb_lines: list[str] = []
    for idx_w, w_pt in enumerate(extra_wat_pts, start=1):
        wat_pdb_lines.append("TER")
        wat_pdb_lines.append(
            f"HETATM{9000 + idx_w:5d}  O   WAT W{idx_w:4d}    "
            f"{float(w_pt[0]):8.3f}{float(w_pt[1]):8.3f}{float(w_pt[2]):8.3f}  1.00  0.00           O"
        )
    rec_pdb = work_dir / f"{state_name}_rec.pdb"
    rec_pdb.write_text("\n".join([*base_rec, *wat_pdb_lines, "TER", "END"]) + "\n", encoding="utf-8")

    probe_in = "\n".join([
        "source leaprc.protein.ff14SB",
        "source leaprc.gaff2",
        "source leaprc.water.tip3p",
        "loadamberparams ligand.frcmod",
        f"rec = loadpdb {rec_pdb.name}",
        *bond_cmds,
        "LIG = loadmol2 ligand.mol2",
        "comp = combine { rec LIG }",
        "solvateOct comp TIP3PBOX 10.000",
        f"savepdb comp {state_name}_probe.pdb",
        "quit",
    ]) + "\n"
    (work_dir / f"{state_name}_probe.in").write_text(probe_in, encoding="utf-8")
    run_cmd([str(AMBER_BIN / "tleap"), "-f", f"{state_name}_probe.in"], cwd=work_dir, log_path=work_dir / f"{state_name}_probe.log", env=env)

    n_box_waters = sum(
        1
        for ln in (work_dir / f"{state_name}_probe.pdb").read_text(encoding="utf-8", errors="replace").splitlines()
        if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() in ("WAT", "HOH") and ln[12:16].strip() == "O"
    )
    (work_dir / f"{state_name}_probe.pdb").unlink(missing_ok=True)
    n_salt = max(1, int(round(n_box_waters * 0.15 / 55.5)))

    raw_prm = work_dir / f"{state_name}_raw.prmtop"
    raw_inp = work_dir / f"{state_name}_raw.inpcrd"
    solv_in = "\n".join([
        "source leaprc.protein.ff14SB",
        "source leaprc.gaff2",
        "source leaprc.water.tip3p",
        "loadamberparams ligand.frcmod",
        f"rec = loadpdb {rec_pdb.name}",
        *bond_cmds,
        "LIG = loadmol2 ligand.mol2",
        "comp = combine { rec LIG }",
        "solvateOct comp TIP3PBOX 10.000",
        "addionsrand comp Na+ 0",
        "addionsrand comp Cl- 0",
        f"addionsrand comp Na+ {n_salt} Cl- {n_salt}",
        f"saveamberparm comp {raw_prm.name} {raw_inp.name}",
        "quit",
    ]) + "\n"
    (work_dir / f"{state_name}_solv.in").write_text(solv_in, encoding="utf-8")
    run_cmd([str(AMBER_BIN / "tleap"), "-f", f"{state_name}_solv.in"], cwd=work_dir, log_path=work_dir / f"{state_name}_solv.log", env=env)

    net_q = read_prmtop_net_charge_e(raw_prm)
    if abs(net_q) > 0.02:
        raise RuntimeError(f"Non-neutral {state_name} prmtop charge={net_q} in {raw_prm}")

    prm = app.AmberPrmtopFile(str(raw_prm))
    inp = app.AmberInpcrdFile(str(raw_inp))
    omm_sys = prm.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        switchDistance=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=5.0e-4,
    )
    for f in omm_sys.getForces():
        if isinstance(f, openmm.NonbondedForce):
            f.setUseDispersionCorrection(False)

    init_pos_nm = inp.positions.value_in_unit(unit.nanometer)
    rest = openmm.CustomExternalForce("k_pos*periodicdistance(x, y, z, x0, y0, z0)^2")
    rest.addPerParticleParameter("k_pos")
    for nm in ("x0", "y0", "z0"):
        rest.addPerParticleParameter(nm)
    k_ca_val = float((1000.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    k_lig_val = float((500.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    k_wat_val = float((2500.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))

    ref_ca_pts = []
    for ln in dry_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")) and ln[12:16].strip() == "CA" and ln[17:20].strip() != "LIG":
            ref_ca_pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    ref_ca_a = np.asarray(ref_ca_pts, dtype=np.float64)
    top_ca_idx = [a.index for a in prm.topology.atoms() if a.name == "CA" and a.residue.name.strip() not in ("WAT", "HOH", "LIG", "Na+", "Cl-")]
    n_ca = min(len(ref_ca_a), len(top_ca_idx))
    box_ca_a = 10.0 * np.asarray([init_pos_nm[i] for i in top_ca_idx[:n_ca]], dtype=np.float64)
    rot_to_box, _, _ = compute_proper_kabsch_rotation(ref_ca_a[:n_ca], box_ca_a)
    anchors_box_a = (anchors_a - ref_ca_a[:n_ca].mean(axis=0)) @ rot_to_box + box_ca_a.mean(axis=0)
    anchors_box_nm = 0.1 * anchors_box_a

    for atom in prm.topology.atoms():
        rname = atom.residue.name.strip()
        if atom.name == "CA" and rname not in ("HOH", "WAT", "LIG", "Na+", "Cl-", "NA", "CL"):
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_ca_val, float(v[0]), float(v[1]), float(v[2])])
        elif rname == "LIG" and atom.element is not None and atom.element.symbol != "H":
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_lig_val, float(v[0]), float(v[1]), float(v[2])])
        elif rname in ("WAT", "HOH") and atom.name.startswith("O"):
            v = np.asarray(init_pos_nm[atom.index], dtype=float)
            if float(np.min(np.linalg.norm(anchors_box_nm - v[None, :], axis=1))) <= 0.12:
                rest.addParticle(atom.index, [k_wat_val, float(v[0]), float(v[1]), float(v[2])])
    omm_sys.addForce(rest)

    barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, 300.0 * unit.kelvin, 25)
    barostat.setRandomNumberSeed(int(seed) + 11)
    omm_sys.addForce(barostat)

    integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    integrator.setRandomNumberSeed(int(seed) + 7)
    plat = openmm.Platform.getPlatformByName("CPU")
    sim = app.Simulation(prm.topology, omm_sys, integrator, plat, {"Threads": str(int(cpu_threads))})
    sim.context.setPositions(inp.positions)
    if inp.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inp.boxVectors)

    sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=1500)
    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, int(seed) + 13)
    sim.step(2_000)  # 4.0 ps restrained NPT box relaxation on CPU

    st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    pos_a = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=np.float64)
    bv = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom)
    del sim, integrator, omm_sys

    shutil.copy2(raw_prm, prm_out)
    rst_raw = work_dir / f"{state_name}.rst7"
    p_struct = pmd.load_file(str(raw_prm), xyz=pos_a)
    a_len, b_len, c_len = float(np.linalg.norm(bv[0])), float(np.linalg.norm(bv[1])), float(np.linalg.norm(bv[2]))

    def _angle(u: np.ndarray, v: np.ndarray) -> float:
        return math.degrees(math.acos(np.clip(float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))), -1.0, 1.0)))

    p_struct.box = [a_len, b_len, c_len, _angle(bv[1], bv[2]), _angle(bv[0], bv[2]), _angle(bv[0], bv[1])]
    p_struct.save(str(rst_raw), overwrite=True)
    p_struct.save(str(pdb_out), overwrite=True)
    prepare_sire_reduced_rst7(rst_raw, rst_red_out)

    lig_idx_box = [a.index for a in prm.topology.atoms() if a.residue.name == "LIG" and a.element is not None and a.element.symbol != "H"]
    ox_idx_box = [a.index for a in prm.topology.atoms() if a.residue.name.strip() in ("WAT", "HOH") and a.name.startswith("O")]
    l_ctr_fin = pos_a[lig_idx_box].mean(axis=0)
    box_vec_mat = np.asarray(bv, dtype=np.float64)
    inv_box = np.linalg.inv(box_vec_mat)
    frac = (pos_a[ox_idx_box] - l_ctr_fin[None, :]) @ inv_box
    frac -= np.round(frac)
    init_pocket_waters = int(np.sum(np.linalg.norm(frac @ box_vec_mat, axis=1) <= 10.0))

    meta_out.write_text(
        json.dumps(
            {
                "net_charge_e": net_q,
                "init_pocket_waters": init_pocket_waters,
                "platform": "CPU",
                "cpu_threads": int(cpu_threads),
                "min_max_iterations": 1500,
                "npt_steps": 2000,
            },
            indent=2,
        ) + "\n",
        encoding="utf-8",
    )
    return prm_out, rst_red_out, pdb_out, net_q, init_pocket_waters


def _derive_dry_emptied_from_spo_cpu(
    *,
    work_dir: Path,
    spo_prm: Path,
    spo_rst: Path,
    dry_pdb: Path,
    anchors_a: np.ndarray,
    cpu_threads: int,
) -> tuple[Path, Path, Path, float, int]:
    """Strip waters within 10.5 A of ligand centroid or 4.5 A of WA1/WA2 and minimize on OpenMM CPU."""
    import mdtraj as md  # noqa: PLC0415
    import openmm  # noqa: PLC0415
    from openmm import app, unit  # noqa: PLC0415
    import parmed as pmd  # noqa: PLC0415

    state_name = "dry_emptied"
    prm_out = work_dir / f"{state_name}.prmtop"
    rst_red_out = work_dir / f"{state_name}_reduced.rst7"
    pdb_out = work_dir / f"{state_name}.pdb"
    meta_out = work_dir / f"{state_name}_meta.json"
    if prm_out.is_file() and rst_red_out.is_file() and pdb_out.is_file() and meta_out.is_file():
        meta = json.loads(meta_out.read_text(encoding="utf-8"))
        if meta.get("platform") == "CPU":
            return prm_out, rst_red_out, pdb_out, float(meta["net_charge_e"]), int(meta["init_pocket_waters"])

    traj_spo = md.load(str(spo_rst), top=str(spo_prm))
    anchor_mols, other_mols = _solute_anchor_molecules(traj_spo.topology)
    traj_spo.image_molecules(inplace=True, anchor_molecules=anchor_mols, other_molecules=other_mols)
    pos_a = 10.0 * np.asarray(traj_spo.xyz[0], dtype=np.float64)

    ref_ca_pts = []
    for ln in dry_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")) and ln[12:16].strip() == "CA" and ln[17:20].strip() != "LIG":
            ref_ca_pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    ref_ca_a = np.asarray(ref_ca_pts, dtype=np.float64)
    top_ca = [a.index for a in traj_spo.topology.atoms if a.name == "CA" and a.residue.name.strip() not in ("WAT", "HOH", "LIG", "Na+", "Cl-")]
    n_ca = min(len(ref_ca_a), len(top_ca))
    rot_to_box, _, _ = compute_proper_kabsch_rotation(ref_ca_a[:n_ca], pos_a[top_ca[:n_ca]])
    anchors_box_a = (anchors_a - ref_ca_a[:n_ca].mean(axis=0)) @ rot_to_box + pos_a[top_ca[:n_ca]].mean(axis=0)

    lig_heavy_idx = [a.index for a in traj_spo.topology.atoms if a.residue.name == "LIG" and (a.element is None or a.element.symbol != "H")]
    l_ctr = pos_a[lig_heavy_idx].mean(axis=0)

    strip_1based: list[int] = []
    for res in traj_spo.topology.residues:
        if res.name.strip() in ("WAT", "HOH", "TIP3", "SPC"):
            ox = next((a.index for a in res.atoms if a.name.upper().startswith("O")), None)
            if ox is not None:
                d_lig = float(np.linalg.norm(pos_a[ox] - l_ctr))
                d_wa = float(np.min(np.linalg.norm(anchors_box_a - pos_a[ox][None, :], axis=1)))
                if d_lig <= 10.5 or d_wa <= 4.5:
                    strip_1based.append(res.index + 1)

    p_dry = pmd.load_file(str(spo_prm), str(spo_rst))
    if strip_1based:
        p_dry.strip(":" + ",".join(str(r) for r in strip_1based))
    pre_prm = work_dir / f"{state_name}_pre.prmtop"
    pre_rst = work_dir / f"{state_name}_pre.rst7"
    p_dry.save(str(pre_prm), overwrite=True)
    p_dry.save(str(pre_rst), overwrite=True)

    net_q = read_prmtop_net_charge_e(pre_prm)
    if abs(net_q) > 0.02:
        raise RuntimeError(f"Non-neutral dry_emptied prmtop charge={net_q}")

    prm = app.AmberPrmtopFile(str(pre_prm))
    inp = app.AmberInpcrdFile(str(pre_rst))
    omm_sys = prm.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        switchDistance=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=5.0e-4,
    )
    for f in omm_sys.getForces():
        if isinstance(f, openmm.NonbondedForce):
            f.setUseDispersionCorrection(False)

    init_pos_nm = inp.positions.value_in_unit(unit.nanometer)
    rest = openmm.CustomExternalForce("k_pos*periodicdistance(x, y, z, x0, y0, z0)^2")
    rest.addPerParticleParameter("k_pos")
    for nm in ("x0", "y0", "z0"):
        rest.addPerParticleParameter(nm)
    k_ca = float((1000.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    k_lig = float((500.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    for atom in prm.topology.atoms():
        rname = atom.residue.name.strip()
        if atom.name == "CA" and rname not in ("HOH", "WAT", "LIG", "Na+", "Cl-", "NA", "CL"):
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_ca, float(v[0]), float(v[1]), float(v[2])])
        elif rname == "LIG" and atom.element is not None and atom.element.symbol != "H":
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_lig, float(v[0]), float(v[1]), float(v[2])])
    omm_sys.addForce(rest)

    integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    plat = openmm.Platform.getPlatformByName("CPU")
    sim = app.Simulation(prm.topology, omm_sys, integrator, plat, {"Threads": str(int(cpu_threads))})
    sim.context.setPositions(inp.positions)
    if inp.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inp.boxVectors)
    sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=250)
    st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    pos_fin_a = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=np.float64)
    bv_fin = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom)
    del sim, integrator, omm_sys

    shutil.copy2(pre_prm, prm_out)
    rst_raw = work_dir / f"{state_name}.rst7"
    p_struct = pmd.load_file(str(pre_prm), xyz=pos_fin_a)
    a_len, b_len, c_len = float(np.linalg.norm(bv_fin[0])), float(np.linalg.norm(bv_fin[1])), float(np.linalg.norm(bv_fin[2]))

    def _angle(u: np.ndarray, v: np.ndarray) -> float:
        return math.degrees(math.acos(np.clip(float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))), -1.0, 1.0)))

    p_struct.box = [a_len, b_len, c_len, _angle(bv_fin[1], bv_fin[2]), _angle(bv_fin[0], bv_fin[2]), _angle(bv_fin[0], bv_fin[1])]
    p_struct.save(str(rst_raw), overwrite=True)
    p_struct.save(str(pdb_out), overwrite=True)
    prepare_sire_reduced_rst7(rst_raw, rst_red_out)

    lig_idx_fin = [a.index for a in prm.topology.atoms() if a.residue.name == "LIG" and a.element is not None and a.element.symbol != "H"]
    ox_idx_fin = [a.index for a in prm.topology.atoms() if a.residue.name.strip() in ("WAT", "HOH") and a.name.startswith("O")]
    l_ctr_fin = pos_fin_a[lig_idx_fin].mean(axis=0)
    bv_mat = np.asarray(bv_fin, dtype=np.float64)
    inv_fin = np.linalg.inv(bv_mat)
    frac = (pos_fin_a[ox_idx_fin] - l_ctr_fin[None, :]) @ inv_fin
    frac -= np.round(frac)
    init_pocket_waters = int(np.sum(np.linalg.norm(frac @ bv_mat, axis=1) <= 10.0))

    meta_out.write_text(
        json.dumps(
            {
                "net_charge_e": net_q,
                "init_pocket_waters": init_pocket_waters,
                "platform": "CPU",
                "cpu_threads": int(cpu_threads),
            },
            indent=2,
        ) + "\n",
        encoding="utf-8",
    )
    return prm_out, rst_red_out, pdb_out, net_q, init_pocket_waters


def _verify_wa1_wa2_in_rst7(
    prmtop_path: Path,
    rst7_path: Path,
    dry_pdb: Path,
    anchors_a: np.ndarray,
) -> tuple[float, float]:
    """Image rst7 with exact covalently connected solute anchor_molecules, Kabsch-align (det=+1), and measure WA1/WA2 distances."""
    import mdtraj as md  # noqa: PLC0415

    ref_ca: list[list[float]] = []
    for ln in dry_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")) and ln[12:16].strip() == "CA" and ln[17:20].strip() != "LIG":
            ref_ca.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    ref_ca_arr = np.asarray(ref_ca, dtype=np.float64)

    traj = md.load(str(rst7_path), top=str(prmtop_path))
    anchor_mols, other_mols = _solute_anchor_molecules(traj.topology)
    traj.image_molecules(inplace=True, anchor_molecules=anchor_mols, other_molecules=other_mols)
    pos_a = 10.0 * np.asarray(traj.xyz[0], dtype=np.float64)

    top_ca = [a.index for a in traj.topology.atoms if a.name == "CA" and a.residue.name.strip() not in ("WAT", "HOH", "LIG", "Na+", "Cl-")]
    n_ca = min(len(ref_ca_arr), len(top_ca))
    ca_pts = pos_a[top_ca[:n_ca]]
    rot, det_v, _ = compute_proper_kabsch_rotation(ca_pts, ref_ca_arr[:n_ca])
    if abs(det_v - 1.0) > 1.0e-4:
        raise RuntimeError(f"Improper Kabsch det={det_v}")

    ox_idx = [a.index for a in traj.topology.atoms if a.residue.name.strip() in ("WAT", "HOH") and a.name.startswith("O")]
    c_mob = ca_pts.mean(axis=0)
    c_tgt = ref_ca_arr[:n_ca].mean(axis=0)
    ox_aln = (pos_a[ox_idx] - c_mob) @ rot + c_tgt

    d_wa1 = float(np.min(np.linalg.norm(ox_aln - anchors_a[0][None, :], axis=1)))
    d_wa2 = float(np.min(np.linalg.norm(ox_aln - anchors_a[1][None, :], axis=1)))
    return d_wa1, d_wa2


def verify_workload_scripts(exp_dir: Path) -> dict[str, bool]:
    """Check SLURM fair-share directives, flock protection, and chunk=250 streamed DCD memory guards."""
    qm_txt = (exp_dir / "cluster" / "qm_mace_uma_thira.sbatch").read_text(encoding="utf-8")
    qm_ok = all(
        tok in qm_txt
        for tok in (
            "#SBATCH --nodes=1",
            "#SBATCH --ntasks=1",
            "#SBATCH --cpus-per-task=1",
            "#SBATCH --gres=gpu:1",
            "#SBATCH --mem=16G",
            "#SBATCH --time=02:00:00",
            "#SBATCH --array=0-1",
            "#SBATCH --exclude=g0,g1,m0",
            "#SBATCH --nice=0",
            "export OMP_NUM_THREADS=1",
            "receipts_qm/qm_task_",
        )
    )

    arm_a_sbatch = (exp_dir / "cluster" / "arm_a_27p5ns_k6_thira.sbatch").read_text(encoding="utf-8")
    arm_a_py = (exp_dir / "scripts" / "run_arm_a_27p5ns_spo_task.py").read_text(encoding="utf-8")
    arm_a_ok = all(
        tok in arm_a_sbatch
        for tok in (
            "#SBATCH --nodes=1",
            "#SBATCH --ntasks=1",
            "#SBATCH --cpus-per-task=6",
            "#SBATCH --gres=gpu:1",
            "#SBATCH --mem=14G",
            "#SBATCH --time=24:00:00",
            "#SBATCH --array=0-0",
            "#SBATCH --exclude=g0,g1",
            "#SBATCH --nice=0",
            "export OMP_NUM_THREADS=1",
            "export MKL_NUM_THREADS=1",
            "export OPENBLAS_NUM_THREADS=1",
            "K_PACK=6",
            ") &",
            "wait ",
        )
    ) and ("md.iterload(" in arm_a_py and "chunk=250" in arm_a_py and "md.load_dcd(" not in arm_a_py)

    arm_b_sh = (exp_dir / "cluster" / "run_arm_b_25ns_lemnos_k6.sh").read_text(encoding="utf-8")
    arm_b_py = (exp_dir / "scripts" / "run_arm_b_25ns_lemnos_md.py").read_text(encoding="utf-8")
    arm_b_ok = all(
        tok in arm_b_sh
        for tok in (
            "/usr/bin/flock",
            "/home/ben/lemnos_gpu0.lock",
            "/home/ben/miniforge3/envs/openmm-sm121/bin/python",
            "export OMP_NUM_THREADS=1",
            "export MKL_NUM_THREADS=1",
            "export OPENBLAS_NUM_THREADS=1",
            "K_PACK=6",
            "wait ",
        )
    ) and ("md.iterload(" in arm_b_py and "chunk=250" in arm_b_py and "md.load_dcd(" not in arm_b_py)

    return {"qm_ok": qm_ok, "arm_a_ok": arm_a_ok, "arm_b_ok": arm_b_ok}


def _draw_stage1_figure(cohort_rows: list[dict[str, Any]], out_png: Path, out_md: Path) -> None:
    """Draw strict Nature zero-prose-on-canvas Stage-1 verification figure (183 mm wide, 300 dpi, 7 pt sans-serif)."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
    })
    fig, axes = plt.subplots(1, 2, figsize=(183.0 / 25.4, 72.0 / 25.4), dpi=300, sharey=True)
    for ax, iso in zip(axes, ("CRY1", "CRY2")):
        sub = [r for r in cohort_rows if r["isoform"] == iso]
        x = np.arange(len(sub))
        w = 0.32
        spo_w = [int(r["spo_init_pocket_waters"]) for r in sub]
        dry_w = [int(r["dry_init_pocket_waters"]) for r in sub]
        ax.bar(x - w / 2.0, spo_w, width=w, color="#0072B2", label="Hydrated start")
        ax.bar(x + w / 2.0, dry_w, width=w, color="#D55E00", label="Pocket-emptied control")
        ax.set_xticks(x)
        ax.set_xticklabels([r["compound_id"] for r in sub], rotation=22, ha="right", fontsize=6.5)
        ax.set_xlabel(f"{iso} ligand (identifier)", fontsize=7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.minorticks_off()
        ax.grid(False)
    axes[0].set_ylabel("Initial 10.0 A pocket water count (waters)", fontsize=7)
    axes[1].legend(frameon=False, fontsize=6.5, loc="upper right")
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    cohort_csv = out_png.parents[1] / "data" / "staged_cohort_6.csv"
    out_md.write_text(
        "# Stage-1 Minimax Dual-Isoform Pocket Hydration Verification\n\n"
        "- **Finding:** All six minimax dual-isoform complexes retain WA1 and WA2 waters in the hydrated topology and zero pocket waters in the emptied control.\n"
        "- System and cohort size: CRY1 (`cry1_7dli`, N = 3 ligands) in the left panel and CRY2 (`cry2_7v8z`, N = 3 ligands) in the right panel.\n"
        "- What one bar is: Each bar shows the deterministic initial water oxygen count within 10.0 A of the ligand heavy-atom centroid in one relaxed Amber box.\n"
        "- Colours: Blue bars (`#0072B2`) mark `spo_hydrated` topologies; orange bars (`#D55E00`) mark `dry_emptied` control topologies.\n"
        "- Error bars: None are drawn because each bar reports the exact water count of one prepared topology.\n"
        f"- Source table: `{cohort_csv}`.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    ap.add_argument("--cpu-threads", type=int, default=int(os.environ.get("OPENMM_CPU_THREADS", "4")))
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    data_dir = exp_dir / "data"
    cache_dir = data_dir / "staging_cache"
    poses_dir = data_dir / "ligand_poses"
    amber_dir = data_dir / "amber_inputs"
    cluster_dir = exp_dir / "cluster"
    fig_dir = exp_dir / "figures"

    pose_paths, shard_meta_by_cx = ensure_ligand_poses(cache_dir, poses_dir)

    env = os.environ.copy()
    env["PATH"] = f"{AMBER_BIN}:{env.get('PATH', '')}"
    env["OMP_NUM_THREADS"] = "2"
    env["CUDA_VISIBLE_DEVICES"] = ""

    # Cache AM1-BCC antechamber parameterization by (compound_id, lig_q) only if desired, or parameterize per pose
    # directly so 3D conformer AM1-BCC charges reflect each pose cleanly (only 6 poses total, ~45 s on CPU).
    cohort_rows: list[dict[str, Any]] = []
    for item in COHORT_6:
        cx_id = str(item["complex_id"])
        cid = str(item["compound_id"])
        sid = str(item["structure_id"])
        iso = str(item["isoform"])
        sdir = STRUCT_ROOT / sid
        dry_pdb = sdir / "dry" / f"{sid}_dry.pdb"
        lig_sdf = pose_paths[cx_id]
        cx_dir = amber_dir / cx_id
        cx_dir.mkdir(parents=True, exist_ok=True)

        syms, lig_xyz, lig_q, clean_sdf = parse_sdf_symbols_xyz_charge(lig_sdf)
        lig_heavy = lig_xyz[np.array([s.upper() != "H" for s in syms], dtype=bool)]
        n_heavy = int(len(lig_heavy))
        anchors_a = locate_conserved_w01_w02_anchors(sdir)

        mol2_p = cx_dir / "ligand.mol2"
        frc_p = cx_dir / "ligand.frcmod"
        if not (mol2_p.is_file() and frc_p.is_file()):
            (cx_dir / "ligand_input.sdf").write_text(clean_sdf, encoding="utf-8")
            run_cmd(
                [
                    str(AMBER_BIN / "antechamber"),
                    "-i", "ligand_input.sdf", "-fi", "sdf",
                    "-o", "ligand.mol2", "-fo", "mol2",
                    "-c", "bcc", "-nc", str(int(lig_q)), "-m", "1", "-rn", "LIG", "-at", "gaff2",
                ],
                cwd=cx_dir,
                log_path=cx_dir / "antechamber.log",
                env=env,
            )
            run_cmd(
                [str(AMBER_BIN / "parmchk2"), "-i", "ligand.mol2", "-f", "mol2", "-o", "ligand.frcmod"],
                cwd=cx_dir,
                log_path=cx_dir / "parmchk2.log",
                env=env,
            )

        rec_lines_clean, bond_cmds = extract_receptor_without_lig_or_clashing_waters(dry_pdb, lig_heavy, water_clash_cutoff_a=2.35)
        rec_no_wat_lines = [
            ln for ln in rec_lines_clean
            if not (ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() in ("WAT", "HOH", "TIP3", "SPC"))
        ]
        rec_dry_lines: list[str] = []
        for ln in rec_no_wat_lines:
            if ln.startswith("TER") and rec_dry_lines and rec_dry_lines[-1].startswith("TER"):
                continue
            rec_dry_lines.append(ln)

        prot_heavy_pts: list[list[float]] = []
        for ln in rec_dry_lines:
            if ln.startswith(("ATOM  ", "HETATM")):
                anm = ln[12:16].strip()
                el = (ln[76:78].strip() if len(ln) >= 78 else "") or anm[:1]
                if el.upper() != "H" and not anm.startswith("H"):
                    prot_heavy_pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        prot_heavy = np.asarray(prot_heavy_pts, dtype=np.float64)

        spo_wats = _collect_spo_pocket_waters(
            sid=sid, sdir=sdir, lig_heavy_xyz=lig_heavy, prot_heavy_xyz=prot_heavy, anchors_a=anchors_a
        )
        base_seed = 202612270 + int(item["complex_idx"]) * 157
        spo_prm, spo_rst, _, spo_q, spo_n_w = _run_spo_tleap_and_cpu_relax(
            work_dir=cx_dir,
            rec_lines=rec_dry_lines,
            bond_cmds=bond_cmds,
            extra_wat_pts=spo_wats,
            dry_pdb=dry_pdb,
            anchors_a=anchors_a,
            seed=base_seed,
            cpu_threads=int(args.cpu_threads),
        )
        dry_prm, dry_rst, _, dry_q, dry_n_w = _derive_dry_emptied_from_spo_cpu(
            work_dir=cx_dir,
            spo_prm=spo_prm,
            spo_rst=spo_rst,
            dry_pdb=dry_pdb,
            anchors_a=anchors_a,
            cpu_threads=int(args.cpu_threads),
        )

        spo_d1, spo_d2 = _verify_wa1_wa2_in_rst7(spo_prm, spo_rst, dry_pdb, anchors_a)
        dry_d1, dry_d2 = _verify_wa1_wa2_in_rst7(dry_prm, dry_rst, dry_pdb, anchors_a)

        q_ok = int(abs(spo_q) <= 0.02 and abs(dry_q) <= 0.02)
        spo_wa_ok = int(spo_d1 <= 2.40 and spo_d2 <= 2.40)
        dry_ok = int(dry_d1 > 2.60 and dry_d2 > 2.60)
        ready_ok = int(q_ok == 1 and spo_wa_ok == 1 and dry_ok == 1)
        if ready_ok != 1:
            raise RuntimeError(
                f"Stage-1 check failed on {cx_id}: q_ok={q_ok} (spo={spo_q}, dry={dry_q}), "
                f"spo_d=({spo_d1:.3f}, {spo_d2:.3f}), dry_d=({dry_d1:.3f}, {dry_d2:.3f})"
            )

        smeta = shard_meta_by_cx[cx_id]
        cohort_rows.append({
            "complex_id": cx_id,
            "compound_id": cid,
            "isoform": iso,
            "structure_id": sid,
            "shortlist_cry2_structure_id": item["shortlist_cry2_structure_id"],
            "pareto_rank": int(item["pareto_rank"]),
            "butina_cluster_ecfp4_0p4": item["butina_cluster_ecfp4_0p4"],
            "n_heavy": n_heavy,
            "ligand_charge_e": int(lig_q),
            "packing_fraction": round(float(smeta.get("packing_fraction", 0.0)), 4),
            "vina_affinity_kcal": round(float(smeta.get("vina_affinity_kcal", 0.0)), 4),
            "cnn_affinity": round(float(smeta.get("cnn_affinity", 0.0)), 4),
            "cnn_score": round(float(smeta.get("cnn_score", 0.0)), 4),
            "spo_net_charge_e": spo_q,
            "dry_net_charge_e": dry_q,
            "net_charge_ok": q_ok,
            "spo_d_wa1_A": round(spo_d1, 3),
            "spo_d_wa2_A": round(spo_d2, 3),
            "spo_wa1_wa2_present_ok": spo_wa_ok,
            "dry_d_wa1_A": round(dry_d1, 3),
            "dry_d_wa2_A": round(dry_d2, 3),
            "dry_pocket_emptied_ok": dry_ok,
            "spo_init_pocket_waters": spo_n_w,
            "dry_init_pocket_waters": dry_n_w,
            "staged_ready_ok": ready_ok,
            "spo_prmtop_sha256": sha256_file(spo_prm)[:16],
            "dry_prmtop_sha256": sha256_file(dry_prm)[:16],
        })

    write_csv(data_dir / "staged_cohort_6.csv", list(cohort_rows[0].keys()), cohort_rows)

    # Export staged_qm_minimax_8poses.json (6 minimax dual complexes + 2 crystal positive controls)
    qm_poses_payload: list[dict[str, Any]] = []
    for item in COHORT_6:
        cx_id = str(item["complex_id"])
        syms, lig_xyz, lig_q, _ = parse_sdf_symbols_xyz_charge(pose_paths[cx_id])
        smeta = shard_meta_by_cx[cx_id]
        qm_poses_payload.append({
            "complex_id": cx_id,
            "compound_id": str(item["compound_id"]),
            "isoform": str(item["isoform"]),
            "structure_id": str(item["structure_id"]),
            "is_crystal": 0,
            "pareto_rank": int(item["pareto_rank"]),
            "butina_cluster_id": str(item["butina_cluster_ecfp4_0p4"]),
            "n_heavy": int(sum(1 for s in syms if s.upper() != "H")),
            "ligand_charge_e": int(lig_q),
            "packing_fraction": round(float(smeta.get("packing_fraction", 0.0)), 4),
            "vina_affinity_kcal": round(float(smeta.get("vina_affinity_kcal", 0.0)), 4),
            "cnn_affinity": round(float(smeta.get("cnn_affinity", 0.0)), 4),
            "cnn_score": round(float(smeta.get("cnn_score", 0.0)), 4),
            "hydrated_pdb_rel": f"amber_inputs/{cx_id}/spo_hydrated.pdb",
            "symbols": syms,
            "xyz_native_A": [[round(float(v), 5) for v in row] for row in lig_xyz],
        })

    for ctrl in CRYSTAL_CONTROLS_2:
        cx_id = str(ctrl["complex_id"])
        syms, lig_xyz, lig_q, _ = parse_sdf_symbols_xyz_charge(pose_paths[cx_id])
        qm_poses_payload.append({
            "complex_id": cx_id,
            "compound_id": str(ctrl["compound_id"]),
            "isoform": str(ctrl["isoform"]),
            "structure_id": str(ctrl["structure_id"]),
            "is_crystal": 1,
            "pareto_rank": 0,
            "butina_cluster_id": f"xstal_{ctrl['structure_id']}",
            "n_heavy": int(sum(1 for s in syms if s.upper() != "H")),
            "ligand_charge_e": int(lig_q),
            "packing_fraction": 1.0,
            "vina_affinity_kcal": 0.0,
            "cnn_affinity": 0.0,
            "cnn_score": 1.0,
            "hydrated_pdb_rel": "",
            "symbols": syms,
            "xyz_native_A": [[round(float(v), 5) for v in row] for row in lig_xyz],
        })

    (data_dir / "staged_qm_minimax_8poses.json").write_text(
        json.dumps({"poses": qm_poses_payload}, indent=2) + "\n",
        encoding="utf-8",
    )

    # Verify all 3 cluster launch scripts and chunk=250 streamed DCD guards
    script_checks = verify_workload_scripts(exp_dir)
    all_ready_6 = all(int(r["staged_ready_ok"]) == 1 for r in cohort_rows)

    # 1. Workload Q 2-task TSV
    qm_rows = [
        {
            "task_id": 0,
            "kind": "qm_mace_polar",
            "dtype": "float64",
            "n_poses": 8,
            "asymptotic_r1_A": 500.0,
            "asymptotic_r2_A": 505.0,
            "cpus_requested": 1,
            "protocol_and_pack_ok": int(script_checks["qm_ok"] and all_ready_6),
        },
        {
            "task_id": 1,
            "kind": "qm_uma",
            "dtype": "float32",
            "n_poses": 8,
            "asymptotic_r1_A": 500.0,
            "asymptotic_r2_A": 505.0,
            "cpus_requested": 1,
            "protocol_and_pack_ok": int(script_checks["qm_ok"] and all_ready_6),
        },
    ]
    write_csv(cluster_dir / "qm_mace_uma_2_tasks.tsv", list(qm_rows[0].keys()), qm_rows, delimiter="\t")

    # 2. Workload A 6-task TSV (27.50 ns = 6,875 cycles x 2,000 steps, K=6 packed on 1 thira GPU)
    arm_a_rows: list[dict[str, Any]] = []
    for tid_a, item in enumerate(COHORT_6):
        cx_row = next(r for r in cohort_rows if r["complex_id"] == item["complex_id"])
        arm_a_rows.append({
            "task_id": tid_a,
            "complex_id": item["complex_id"],
            "compound_id": item["compound_id"],
            "isoform": item["isoform"],
            "structure_id": item["structure_id"],
            "pareto_rank": int(item["pareto_rank"]),
            "seed_label": "seed0",
            "rng_seed": 202612300 + tid_a * 1493,
            "cycles": 6875,
            "md_steps": 2000,
            "attempts": 200,
            "batch_size": 50,
            "sphere_radius_A": 10.0,
            "adams_b": -5.288,
            "mu_ex_kcal_mol": -6.09,
            "gamma_wat": 1.0,
            "cone_deg": 52.0,
            "rot_floor_min": 0.12,
            "backbone_k_kj_mol_nm2": 0.0,
            "dcd_stride": 1,
            "protocol_and_pack_ok": int(script_checks["arm_a_ok"] and int(cx_row["staged_ready_ok"]) == 1),
        })
    write_csv(cluster_dir / "arm_a_6_tasks.tsv", list(arm_a_rows[0].keys()), arm_a_rows, delimiter="\t")

    # 3. Workload B 6-task TSV (25.00 ns = 12,500,000 steps, dcd_interval=2000 -> 6,250 frames, K=6 on lemnos GB10)
    arm_b_rows: list[dict[str, Any]] = []
    for tid_b, item in enumerate(COHORT_6):
        cx_row = next(r for r in cohort_rows if r["complex_id"] == item["complex_id"])
        arm_b_rows.append({
            "task_id": tid_b,
            "complex_id": item["complex_id"],
            "compound_id": item["compound_id"],
            "isoform": item["isoform"],
            "structure_id": item["structure_id"],
            "pareto_rank": int(item["pareto_rank"]),
            "hydration_state": "spo_hydrated",
            "rng_seed": 202612500 + tid_b * 1493,
            "n_steps": 12500000,
            "dcd_interval": 2000,
            "backbone_k_kj_mol_nm2": 0.0,
            "protocol_and_pack_ok": int(script_checks["arm_b_ok"] and int(cx_row["staged_ready_ok"]) == 1),
        })
    write_csv(cluster_dir / "arm_b_6_tasks.tsv", list(arm_b_rows[0].keys()), arm_b_rows, delimiter="\t")

    # Combined 14-task Stage-1 manifest dataset
    all_14_rows: list[dict[str, Any]] = []
    for qr in qm_rows:
        uid = f"qm_task_{int(qr['task_id']):02d}"
        all_14_rows.append({
            "task_id": uid,
            "workload": "workload_q_qm_cutout",
            "target_host_pool": "thira_non_m0_sm80plus",
            "complex_id": "ALL_8_CUTOUTS",
            "isoform": "PER_POSE_SEPARATE",
            "horizon_ns": 0.0,
            "k_packed": 1,
            "cpus_requested": 1,
            "protocol_and_pack_ok": int(qr["protocol_and_pack_ok"]),
            "canonical_stage_null": canonical_stage_null_from_task_id(uid),
        })
    for ar in arm_a_rows:
        uid = f"arm_a_task_{int(ar['task_id']):02d}"
        all_14_rows.append({
            "task_id": uid,
            "workload": "workload_a_27p5ns_spo_gcmc_md",
            "target_host_pool": "thira_k6_packed",
            "complex_id": ar["complex_id"],
            "isoform": ar["isoform"],
            "horizon_ns": 27.5,
            "k_packed": 6,
            "cpus_requested": 6,
            "protocol_and_pack_ok": int(ar["protocol_and_pack_ok"]),
            "canonical_stage_null": canonical_stage_null_from_task_id(uid),
        })
    for br in arm_b_rows:
        uid = f"arm_b_task_{int(br['task_id']):02d}"
        all_14_rows.append({
            "task_id": uid,
            "workload": "workload_b_25ns_lemnos_gb10_md",
            "target_host_pool": "lemnos_gb10_flock_k6",
            "complex_id": br["complex_id"],
            "isoform": br["isoform"],
            "horizon_ns": 25.0,
            "k_packed": 6,
            "cpus_requested": 6,
            "protocol_and_pack_ok": int(br["protocol_and_pack_ok"]),
            "canonical_stage_null": canonical_stage_null_from_task_id(uid),
        })
    write_csv(data_dir / "staged_all_tasks_14.csv", list(all_14_rows[0].keys()), all_14_rows)

    clean_fix, corrupt_fix = build_two_sided_fixtures()
    write_csv(data_dir / "clean_receipt_fixtures_8.csv", list(clean_fix[0].keys()), clean_fix)
    write_csv(data_dir / "corrupt_receipt_fixtures_8.csv", list(corrupt_fix[0].keys()), corrupt_fix)

    _draw_stage1_figure(
        cohort_rows,
        fig_dir / "stage1_minimax_dual_staging.png",
        fig_dir / "stage1_minimax_dual_staging.commentary.md",
    )

    # Export minimal structure files for self-contained lemnos GB10 runs (cry1_7dli and cry2_7v8z)
    smin_root = data_dir / "structures_min"
    for sid in ("cry1_7dli", "cry2_7v8z"):
        sdir = STRUCT_ROOT / sid
        dst_s = smin_root / sid
        dst_s.mkdir(parents=True, exist_ok=True)
        shutil.copy2(sdir / "dry" / f"{sid}_dry.pdb", dst_s / f"{sid}_dry.pdb")
        shutil.copy2(sdir / "protonation_receipt.json", dst_s / "protonation_receipt.json")
        anchors_a = locate_conserved_w01_w02_anchors(sdir)
        (dst_s / "anchors.json").write_text(
            json.dumps({"structure_id": sid, "anchors_A": [[round(float(x), 4) for x in row] for row in anchors_a]}, indent=2) + "\n",
            encoding="utf-8",
        )

    # Emit FAIR checksum manifest with host and UTC timestamp
    chk_dir = exp_dir / "datasets" / "checksums"
    chk_dir.mkdir(parents=True, exist_ok=True)
    host_now = os.uname().nodename
    ts_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    tracked_files = sorted([
        data_dir / "staged_cohort_6.csv",
        data_dir / "staged_all_tasks_14.csv",
        data_dir / "clean_receipt_fixtures_8.csv",
        data_dir / "corrupt_receipt_fixtures_8.csv",
        data_dir / "staged_qm_minimax_8poses.json",
        *sorted(poses_dir.glob("*.sdf")),
        *sorted(amber_dir.glob("*/*.prmtop")),
        *sorted(amber_dir.glob("*/*_reduced.rst7")),
    ])
    chk_lines = [
        f"# Stage-1 sha256 manifest for cry1_cry2_minimax_dual_leads_spo_md",
        f"# host={host_now} taken={ts_now}",
    ]
    for fp in tracked_files:
        rel_p = fp.relative_to(exp_dir).as_posix()
        chk_lines.append(f"{sha256_file(fp)}  {rel_p}")
    (chk_dir / "stage1_artifacts.sha256").write_text("\n".join(chk_lines) + "\n", encoding="utf-8")

    print(f"OK: staged {len(cohort_rows)} minimax dual complexes (CPU), 14 GPU tasks, and 8+8 receipt fixtures.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
