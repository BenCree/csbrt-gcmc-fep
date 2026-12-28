#!/usr/bin/env python3
"""Self-contained OpenMM 8 CUDA PME unrestrained (k_CA=0.0) 25.00 ns (12,500,000 steps)
explicit-water MD runner for lemnos NVIDIA GB10 (aarch64 sm_121).

Uses ONLY openmm, mdtraj, numpy, and scipy (zero loch, sire, or parmed dependencies).
Streams post-equilibration analysis over the 6,250-frame DCD in 250-frame chunks via
md.iterload(..., chunk=250) with frame-by-frame AlignTraj-equivalent proper Kabsch (det=+1)
C-alpha alignment onto the parent dry receptor.
"""

from __future__ import annotations

import argparse
import csv
import gc
import json
import math
import os
from pathlib import Path
import time
from typing import Any

import mdtraj as md
import numpy as np
import openmm
from openmm import app, unit
from scipy.optimize import linear_sum_assignment

AMBER_CHARGE_SCALE: float = 18.2223
ANCHOR_CAPTURE_RADIUS_A: float = 2.40


def read_prmtop_net_charge_e(prmtop_path: Path) -> float:
    lines = prmtop_path.read_text(encoding="utf-8", errors="replace").splitlines()
    in_charge = False
    total = 0.0
    for ln in lines:
        if ln.startswith("%FLAG "):
            in_charge = ln.strip() == "%FLAG CHARGE"
            continue
        if in_charge:
            if ln.startswith("%FORMAT"):
                continue
            for tok in ln.split():
                total += float(tok)
    return round(total / AMBER_CHARGE_SCALE, 6)


def parse_sdf_heavy(sdf_path: Path) -> tuple[list[str], np.ndarray]:
    lines = sdf_path.read_text(encoding="utf-8", errors="replace").splitlines()
    v2k_idx = next(i for i, ln in enumerate(lines[:8]) if "V2000" in ln)
    lines = lines[v2k_idx - 3 :]
    n_atoms = int(lines[3][:3].strip())
    syms: list[str] = []
    xyz: list[list[float]] = []
    for ln in lines[4 : 4 + n_atoms]:
        el = ln[31:34].strip().upper()
        if el == "H":
            continue
        syms.append(el)
        xyz.append([float(ln[0:10]), float(ln[10:20]), float(ln[20:30])])
    return syms, np.asarray(xyz, dtype=np.float64)


def compute_proper_kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, float, float]:
    c_mob = mobile.mean(axis=0)
    c_tgt = target.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - c_mob).T @ (target - c_tgt))
    d_sign = 1.0 if float(np.linalg.det(u @ vt)) >= 0.0 else -1.0
    rot = u @ np.diag([1.0, 1.0, d_sign]) @ vt
    det_v = float(np.linalg.det(rot))
    aln = (mobile - c_mob) @ rot + c_tgt
    rmsd = float(np.sqrt(np.mean(np.sum((aln - target) ** 2, axis=1))))
    return rot, det_v, rmsd


def parse_mol2_heavy_atoms(mol2_path: Path) -> tuple[list[str], np.ndarray]:
    syms: list[str] = []
    pts: list[list[float]] = []
    in_atoms = False
    for raw in mol2_path.read_text(encoding="utf-8", errors="replace").splitlines():
        ln = raw.strip()
        if ln.startswith("@<TRIPOS>"):
            in_atoms = ln.upper().startswith("@<TRIPOS>ATOM")
            continue
        if not in_atoms or not ln:
            continue
        parts = ln.split()
        if len(parts) < 6:
            continue
        atom_name = parts[1]
        base_el = parts[5].split(".")[0].strip().upper()
        if not base_el or not base_el[0].isalpha():
            base_el = "".join(ch for ch in atom_name if ch.isalpha())[:2].upper()
        if base_el == "H" or atom_name.upper().startswith("H"):
            continue
        el_norm = base_el[:2] if base_el.startswith(("CL", "BR", "SI", "SE")) else base_el[:1]
        syms.append(el_norm)
        pts.append([float(parts[2]), float(parts[3]), float(parts[4])])
    return syms, np.asarray(pts, dtype=np.float64)


def match_ligand_heavy_atoms(
    ref_lig_heavy_a: np.ndarray,
    ref_syms: list[str],
    top: md.Topology,
    init_xyz_a: np.ndarray,
    traj_ca_idx: list[int],
    ref_ca_a: np.ndarray,
    mol2_path: Path | None,
) -> list[int]:
    lig_atoms = [
        a for a in top.atoms
        if a.residue.name == "LIG" and (a.element is None or a.element.symbol != "H") and not a.name.startswith("H")
    ]
    cand_idx = [a.index for a in lig_atoms]
    cand_syms = [(a.element.symbol.upper() if a.element is not None and a.element.symbol else a.name[:1].upper()) for a in lig_atoms]
    m_ref = len(ref_lig_heavy_a)
    if len(cand_idx) != m_ref:
        raise RuntimeError(f"Ligand heavy count mismatch: {len(cand_idx)} vs {m_ref}")

    def _assign(cand_xyz_a: np.ndarray) -> tuple[list[int], float]:
        dist_mat = np.linalg.norm(ref_lig_heavy_a[:, None, :] - cand_xyz_a[None, :, :], axis=2)
        pen = np.array([[0.0 if ref_syms[i] == cand_syms[j] else 1.0e6 for j in range(m_ref)] for i in range(m_ref)])
        r_ind, c_ind = linear_sum_assignment(dist_mat + pen)
        max_d = float(max(dist_mat[int(i), int(j)] for i, j in zip(r_ind, c_ind)))
        return [cand_idx[int(c_ind[k])] for k in range(m_ref)], max_d

    if mol2_path is not None and mol2_path.is_file():
        m_syms, m_xyz = parse_mol2_heavy_atoms(mol2_path)
        if len(m_xyz) == m_ref and m_syms == cand_syms:
            ordered_m, max_dm = _assign(m_xyz)
            if max_dm <= 0.25:
                return ordered_m

    rot_init, _, _ = compute_proper_kabsch(init_xyz_a[traj_ca_idx], ref_ca_a)
    c_mob = init_xyz_a[traj_ca_idx].mean(axis=0)
    c_tgt = ref_ca_a.mean(axis=0)
    cand_aln = (init_xyz_a[cand_idx] - c_mob) @ rot_init + c_tgt
    ordered_k, _ = _assign(cand_aln)
    return ordered_k


def _solute_anchor_molecules(top: md.Topology) -> tuple[list[set[Any]], list[set[Any]]]:
    solvent_names = {"WAT", "HOH", "TIP3", "SPC", "Na+", "Cl-", "NA", "CL"}
    molecules = top.find_molecules()
    anchor_mols = [mol for mol in molecules if any(a.residue.name.strip() not in solvent_names for a in mol)]
    other_mols = [mol for mol in molecules if mol not in anchor_mols]
    return anchor_mols, other_mols


def measure_t0_wa_occ(
    prmtop_p: Path,
    rst7_p: Path,
    ref_ca_a: np.ndarray,
    anchors_a: np.ndarray,
) -> float:
    traj = md.load(str(rst7_p), top=str(prmtop_p))
    anchor_mols, other_mols = _solute_anchor_molecules(traj.topology)
    traj.image_molecules(inplace=True, anchor_molecules=anchor_mols, other_molecules=other_mols)
    pos_a = 10.0 * np.asarray(traj.xyz[0], dtype=np.float64)

    top_ca = [a.index for a in traj.topology.atoms if a.name == "CA" and a.residue.name.strip() not in ("WAT", "HOH", "LIG", "Na+", "Cl-")]
    n_ca = min(len(ref_ca_a), len(top_ca))
    ca_pts = pos_a[top_ca[:n_ca]]
    rot, _, _ = compute_proper_kabsch(ca_pts, ref_ca_a[:n_ca])

    ox_idx = [a.index for a in traj.topology.atoms if a.residue.name.strip() in ("WAT", "HOH") and a.name.startswith("O")]
    ox_aln = (pos_a[ox_idx] - ca_pts.mean(axis=0)) @ rot + ref_ca_a[:n_ca].mean(axis=0)

    d1 = float(np.min(np.linalg.norm(ox_aln - anchors_a[0][None, :], axis=1)))
    d2 = float(np.min(np.linalg.norm(ox_aln - anchors_a[1][None, :], axis=1)))
    return 0.5 * (float(d1 <= ANCHOR_CAPTURE_RADIUS_A) + float(d2 <= ANCHOR_CAPTURE_RADIUS_A))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--task-id", type=int, default=0)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--work-root", type=Path, default=Path("/tmp/ben_minimax_dual_lemnos"))
    ap.add_argument("--runs-dir", type=Path, default=None)
    ap.add_argument("--receipts-dir", type=Path, default=None)
    ap.add_argument("--k-packed", type=int, default=6)
    args = ap.parse_args(argv)

    t0 = time.monotonic()
    rows = list(csv.DictReader(args.tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    trow = next((r for r in rows if int(r["task_id"]) == int(args.task_id)), None)
    if trow is None:
        raise RuntimeError(f"Task {args.task_id} missing from {args.tasks_tsv}")

    tid = int(trow["task_id"])
    cx_id = str(trow["complex_id"])
    cid = str(trow["compound_id"])
    iso = str(trow["isoform"])
    sid = str(trow["structure_id"])
    pareto_rank = int(trow["pareto_rank"])
    hyd_state = str(trow["hydration_state"])
    seed_val = int(trow["rng_seed"])
    n_steps = int(trow["n_steps"])
    dcd_interval = int(trow["dcd_interval"])
    expected_frames = n_steps // dcd_interval

    work_root = args.work_root.resolve()
    amber_dir = work_root / "amber_inputs" / cx_id
    prmtop_p = amber_dir / f"{hyd_state}.prmtop"
    rst7_p = amber_dir / f"{hyd_state}_reduced.rst7"
    top_pdb_p = amber_dir / f"{hyd_state}.pdb"
    mol2_p = amber_dir / "ligand.mol2"
    lig_sdf = work_root / "ligand_poses" / f"{cx_id}.sdf"

    sdir = work_root / "structures_min" / sid
    dry_pdb = sdir / f"{sid}_dry.pdb"
    anchors_a = np.asarray(json.loads((sdir / "anchors.json").read_text(encoding="utf-8"))["anchors_A"], dtype=np.float64)
    prot_receipt = json.loads((sdir / "protonation_receipt.json").read_text(encoding="utf-8"))

    runs_base = args.runs_dir.resolve() if args.runs_dir is not None else (work_root / "runs_arm_b")
    run_dir = runs_base / f"task_{tid:02d}_{cx_id}_{hyd_state}"
    run_dir.mkdir(parents=True, exist_ok=True)
    dcd_path = run_dir / "prod.dcd"
    final_xml = run_dir / "final_state.xml"
    timing_json = run_dir / "sim_timing.json"

    ref_md = md.load(str(dry_pdb), discard_overlapping_frames=False)
    ref_ca_idx = [a.index for a in ref_md.topology.atoms if a.name == "CA" and a.residue.name not in ("LIG", "WAT", "HOH")]
    ref_ca_a = 10.0 * np.asarray(ref_md.xyz[0, ref_ca_idx, :], dtype=np.float64)

    prm = app.AmberPrmtopFile(str(prmtop_p))
    inp = app.AmberInpcrdFile(str(rst7_p))
    net_q = read_prmtop_net_charge_e(prmtop_p)
    t0_occ = measure_t0_wa_occ(prmtop_p, rst7_p, ref_ca_a, anchors_a)

    if final_xml.is_file() and dcd_path.is_file():
        with md.open(str(dcd_path)) as h_dcd:
            if len(h_dcd) != expected_frames:
                final_xml.unlink(missing_ok=True)

    if not final_xml.is_file() or not dcd_path.is_file():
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

        # Unrestrained k_CA = 0.0: zero external restraints during 25.00 ns PME production
        integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
        integrator.setRandomNumberSeed(seed_val)
        plat = openmm.Platform.getPlatformByName("CUDA")
        sim = app.Simulation(prm.topology, omm_sys, integrator, plat, {"Precision": "mixed"})
        sim.context.setPositions(inp.positions)
        if inp.boxVectors is not None:
            sim.context.setPeriodicBoxVectors(*inp.boxVectors)
        sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, seed_val + 1)

        sim.reporters.append(app.DCDReporter(str(dcd_path), dcd_interval, enforcePeriodicBox=True))
        t_sim0 = time.monotonic()
        sim.step(n_steps)
        sim_wall_s = max(0.001, time.monotonic() - t_sim0)

        st_fin = sim.context.getState(getPositions=True, getVelocities=True, getEnergy=True, enforcePeriodicBox=True)
        pot_e_kj = float(st_fin.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        final_xml.write_text(openmm.XmlSerializer.serialize(st_fin), encoding="utf-8")
        timing_json.write_text(json.dumps({"sim_wall_seconds": round(sim_wall_s, 3), "pot_e_kj": pot_e_kj}, indent=2) + "\n", encoding="utf-8")
        del sim, integrator, omm_sys, st_fin
        gc.collect()
    else:
        st_fin = openmm.XmlSerializer.deserialize(final_xml.read_text(encoding="utf-8"))
        pot_e_kj = float(st_fin.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        sim_wall_s = (
            float(json.loads(timing_json.read_text(encoding="utf-8"))["sim_wall_seconds"])
            if timing_json.is_file()
            else 1.0
        )
        del st_fin

    del prm, inp
    gc.collect()

    state_xml_ok = int(final_xml.is_file() and math.isfinite(pot_e_kj))
    top_init = md.load(str(top_pdb_p), discard_overlapping_frames=False)
    top = top_init.topology
    init_xyz_a = 10.0 * np.asarray(top_init.xyz[0], dtype=np.float64)
    anchor_mols, other_mols = _solute_anchor_molecules(top)
    sorted_bonds = top_init._sort_bonds()

    traj_ca_idx = [a.index for a in top.atoms if a.name == "CA" and a.residue.name not in ("WAT", "HOH", "LIG", "Na+", "Cl-")]
    n_ca = min(len(ref_ca_a), len(traj_ca_idx))
    traj_ca_idx = traj_ca_idx[:n_ca]
    ref_ca_use = ref_ca_a[:n_ca]
    c_tgt = ref_ca_use.mean(axis=0)

    consec_ca_pairs: list[tuple[int, int]] = []
    for chain in top.chains:
        c_cas = [a.index for r in chain.residues if r.is_protein for a in r.atoms if a.name == "CA"]
        for i in range(len(c_cas) - 1):
            if float(np.linalg.norm(init_xyz_a[c_cas[i + 1]] - init_xyz_a[c_cas[i]])) <= 4.5:
                consec_ca_pairs.append((c_cas[i], c_cas[i + 1]))

    ref_syms, ref_lig_heavy_a = parse_sdf_heavy(lig_sdf)
    lig_centroid_ref = ref_lig_heavy_a.mean(axis=0)
    ordered_lig_idx = match_ligand_heavy_atoms(
        ref_lig_heavy_a, ref_syms, top, init_xyz_a, traj_ca_idx, ref_ca_use, mol2_p if mol2_p.is_file() else None
    )
    shift_k = max(1, len(ordered_lig_idx) // 2)
    perm_lig_idx = ordered_lig_idx[shift_k:] + ordered_lig_idx[:shift_k]

    pocket_ca_mask = np.linalg.norm(ref_ca_use - lig_centroid_ref[None, :], axis=1) <= 10.0
    ref_pocket_ca = ref_ca_use[pocket_ca_mask]
    traj_pocket_ca = list(np.asarray(traj_ca_idx, dtype=int)[pocket_ca_mask])

    ox_idx = np.array(
        [a.index for a in top.atoms if a.residue.name.upper() in ("WAT", "HOH", "TIP3", "SPC") and a.name.upper().startswith("O")],
        dtype=int,
    )

    target_trp_seq = 399 if iso.upper() == "CRY1" else 417
    trp_seq_idx = next(
        idx for idx, item in enumerate(prot_receipt["receptor_protonation"]["residue_number_map"])
        if int(item["orig_seq"]) == target_trp_seq and str(item.get("res_name", "")).upper() == "TRP"
    )
    prot_res = [r for r in top.residues if r.name not in ("LIG", "WAT", "HOH", "TIP3", "SPC", "ACE", "NME", "Na+", "Cl-", "NA", "CL")]
    trp_res = prot_res[trp_seq_idx]
    anm = {a.name: a.index for a in trp_res.atoms}
    chi1_quad = np.array([[anm["N"], anm["CA"], anm["CB"], anm["CG"]]], dtype=int)

    ref_prot_res = [r for r in ref_md.topology.residues if r.name not in ("LIG", "WAT", "HOH", "TIP3", "SPC", "ACE", "NME", "Na+", "Cl-", "NA", "CL")]
    ref_trp = ref_prot_res[trp_seq_idx]
    ref_anm = {a.name: a.index for a in ref_trp.atoms}
    ref_chi1_deg = float(np.degrees(md.compute_dihedrals(ref_md, np.array([[ref_anm["N"], ref_anm["CA"], ref_anm["CB"], ref_anm["CG"]]], dtype=int))[0, 0]))

    # Discard initial 20% (5.00 ns = 1,250 frames of 6,250) as equilibration t0
    start_f = expected_frames // 5
    half2_f = expected_frames // 2

    n_dcd_frames = 0
    box_ok = 1
    kabsch_ok = 1
    max_ca_gap_a = 0.0

    lig_rmsds: list[float] = []
    lig_rmsds_half2: list[float] = []
    perm_rmsds: list[float] = []
    pca_rmsds: list[float] = []
    wa1_hits: list[float] = []
    wa2_hits: list[float] = []
    wa_both: list[float] = []
    pocket_w_counts: list[int] = []
    post_chi1_rad: list[float] = []

    for chunk_traj in md.iterload(str(dcd_path), top=top_init, chunk=250):
        m = int(chunk_traj.n_frames)
        f0 = n_dcd_frames
        n_dcd_frames += m
        if (
            chunk_traj.unitcell_lengths is None
            or not np.isfinite(chunk_traj.unitcell_lengths).all()
            or float(np.min(chunk_traj.unitcell_lengths)) <= 1.0
        ):
            box_ok = 0

        if f0 + m <= start_f:
            continue

        chunk_traj.image_molecules(
            inplace=True,
            anchor_molecules=anchor_mols,
            other_molecules=other_mols,
            sorted_bonds=sorted_bonds,
        )
        chi1_chunk = md.compute_dihedrals(chunk_traj, chi1_quad)[:, 0]

        for k in range(m):
            f_global = f0 + k
            if f_global < start_f:
                continue
            xyz_a = 10.0 * np.asarray(chunk_traj.xyz[k], dtype=np.float64)
            if consec_ca_pairs:
                ca_i = np.array([p[0] for p in consec_ca_pairs], dtype=int)
                ca_j = np.array([p[1] for p in consec_ca_pairs], dtype=int)
                gap_k = float(np.max(np.linalg.norm(xyz_a[ca_j] - xyz_a[ca_i], axis=1)))
                if gap_k > max_ca_gap_a:
                    max_ca_gap_a = gap_k

            ca_mob = xyz_a[traj_ca_idx]
            c_mob = ca_mob.mean(axis=0)
            rot, det_v, _ = compute_proper_kabsch(ca_mob, ref_ca_use)
            if abs(det_v - 1.0) > 1.0e-4:
                kabsch_ok = 0

            lig_aln = (xyz_a[ordered_lig_idx] - c_mob) @ rot + c_tgt
            l_rmsd = float(np.sqrt(np.mean(np.sum((lig_aln - ref_lig_heavy_a) ** 2, axis=1))))
            lig_rmsds.append(l_rmsd)
            if f_global >= half2_f:
                lig_rmsds_half2.append(l_rmsd)

            perm_aln = (xyz_a[perm_lig_idx] - c_mob) @ rot + c_tgt
            perm_rmsds.append(float(np.sqrt(np.mean(np.sum((perm_aln - ref_lig_heavy_a) ** 2, axis=1)))))

            pca_aln = (xyz_a[traj_pocket_ca] - c_mob) @ rot + c_tgt
            pca_rmsds.append(float(np.sqrt(np.mean(np.sum((pca_aln - ref_pocket_ca) ** 2, axis=1)))))

            ox_aln = (xyz_a[ox_idx] - c_mob) @ rot + c_tgt
            d1 = float(np.min(np.linalg.norm(ox_aln - anchors_a[0][None, :], axis=1)))
            d2 = float(np.min(np.linalg.norm(ox_aln - anchors_a[1][None, :], axis=1)))
            h1 = float(d1 <= ANCHOR_CAPTURE_RADIUS_A)
            h2 = float(d2 <= ANCHOR_CAPTURE_RADIUS_A)
            wa1_hits.append(h1)
            wa2_hits.append(h2)
            wa_both.append(0.5 * (h1 + h2))

            lig_ctr_f = lig_aln.mean(axis=0)
            pocket_w_counts.append(int(np.sum(np.linalg.norm(ox_aln - lig_ctr_f[None, :], axis=1) <= 10.0)))
            post_chi1_rad.append(float(chi1_chunk[k]))

    chi_arr = np.asarray(post_chi1_rad, dtype=np.float64)
    sin_m = float(np.mean(np.sin(chi_arr))) if len(chi_arr) else 0.0
    cos_m = float(np.mean(np.cos(chi_arr))) if len(chi_arr) else 1.0
    r_bar = max(1.0e-12, min(1.0, math.hypot(sin_m, cos_m)))
    mean_chi1_deg = math.degrees(math.atan2(sin_m, cos_m))
    circ_sd_deg = math.degrees(math.sqrt(max(0.0, -2.0 * math.log(r_bar))))
    delta_chi1_deg = abs(((mean_chi1_deg - ref_chi1_deg + 180.0) % 360.0) - 180.0)

    wall_s = max(0.001, float(sim_wall_s) if sim_wall_s > 1.0 else (time.monotonic() - t0))
    payload: dict[str, Any] = {
        "status": "completed",
        "arm": "arm_b_25ns_lemnos_gb10_md",
        "task_id": tid,
        "complex_id": cx_id,
        "compound_id": cid,
        "isoform": iso,
        "structure_id": sid,
        "pareto_rank": pareto_rank,
        "hydration_state": hyd_state,
        "rng_seed": seed_val,
        "host": os.uname().nodename,
        "k_packed_workers": int(args.k_packed),
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        "net_charge_e": net_q,
        "backbone_k_kj_mol_nm2": 0.0,
        "expected_steps": n_steps,
        "completed_steps": n_steps,
        "n_dcd_frames": n_dcd_frames,
        "t0_frame": start_f,
        "t0_wa1_wa2_occ": round(t0_occ, 4),
        "kabsch_det_plus1_ok": kabsch_ok,
        "box_vectors_present_ok": box_ok,
        "final_state_xml_ok": state_xml_ok,
        "protein_whole_ok": int(max_ca_gap_a <= 5.5),
        "max_ca_gap_A": round(max_ca_gap_a, 4),
        "post_t0_mean_waters": round(float(np.mean(pocket_w_counts)), 4),
        "wa1_occupancy": round(float(np.mean(wa1_hits)), 4),
        "wa2_occupancy": round(float(np.mean(wa2_hits)), 4),
        "w01_w02_anchor_occupancy": round(float(np.mean(wa_both)), 4),
        "ligand_heavy_rmsd_A": round(float(np.mean(lig_rmsds)), 4),
        "ligand_heavy_rmsd_half2_A": round(float(np.mean(lig_rmsds_half2)), 4),
        "permuted_ligand_heavy_rmsd_A": round(float(np.mean(perm_rmsds)), 4),
        "pocket_ca_rmsd_A": round(float(np.mean(pca_rmsds)), 4),
        "trp_lid_orig_seq": target_trp_seq,
        "trp_lid_crystal_chi1_deg": round(ref_chi1_deg, 3),
        "trp_lid_chi1_mean_deg": round(mean_chi1_deg, 3),
        "trp_lid_chi1_delta_deg": round(delta_chi1_deg, 3),
        "trp_lid_chi1_sd_deg": round(circ_sd_deg, 3),
        "sim_wall_seconds": round(sim_wall_s, 3),
        "wall_seconds": round(wall_s, 3),
        "gres_gpu": 1,
        "packed_gpu_hours": round((wall_s / 3600.0) / float(args.k_packed), 6),
    }

    rec_base = args.receipts_dir.resolve() if args.receipts_dir is not None else (work_root / "receipts_arm_b")
    rec_path = rec_base / f"task_{tid:02d}.result.json"
    rec_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = rec_path.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    tmp_p.replace(rec_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
