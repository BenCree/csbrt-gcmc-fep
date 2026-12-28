#!/usr/bin/env python3
"""Execute one Workload A unrestrained (k_CA=0.0) 27.50 ns (6,875 cycles x 2,000 MD steps)
coupled ScreenedVoxelGCMCSampler + CUDA OpenMM PME MD task on thira (packed K=6 under --mem=14G).

Memory guard for --mem=14G (K=6 concurrent workers):
  Releases Sire/OpenMM simulation objects immediately after writing final_state.xml and streams
  post-t0 trajectory imaging, AlignTraj-equivalent proper Kabsch (det=+1) C-alpha superposition,
  ghost-water exclusion, WA1/WA2 occupancy, ligand RMSD, and Trp399/Trp417 chi1 analysis in
  250-frame chunks via md.iterload(..., chunk=250) without ever loading 6,875 frames at once.
"""

from __future__ import annotations

import argparse
import csv
import gc
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

CSBRT_SRC = Path("/work/ben/cry1_cry2_minimax_dual_leads_spo_md/csbrt_src")
if not CSBRT_SRC.is_dir():
    CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
for p in (str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if p not in sys.path:
        sys.path.insert(0, p)

from csbrt.holo_gcmc import (  # noqa: E402
    ANCHOR_CAPTURE_RADIUS_A,
    clean_stale_sire_swap_dirs,
    compute_proper_kabsch_rotation,
    detect_chodera_equilibration,
    locate_conserved_w01_w02_anchors,
    match_topology_ligand_heavy_atoms,
    parse_sdf_symbols_xyz_charge,
    read_prmtop_net_charge_e,
)
from csbrt.spo_screened_voxel import make_screened_voxel_sampler  # noqa: E402
from csbrt.ev71_loch_common import (  # noqa: E402
    CsvStateWriter,
    NUM_GHOSTS,
    count_active_sphere_waters_in_context,
    finalise_sampler_system,
    make_dynamics,
    physical_water_audit,
    randomise_velocities,
    run_with_csv_reports,
    save_openmm_state_xml,
    save_physical_system,
    save_system,
    validate_gcmc_handoff,
    validate_physical_water_topology,
    validate_single_ligand,
)
from ev71_postprocess import match_ca_indices_to_reference  # noqa: E402

ARM_A_NUM_GHOSTS = 500


def _locate_trp_lid_orig_seq(isoform: str) -> int:
    return 399 if isoform.upper() == "CRY1" else 417


def _solute_anchor_molecules(top: Any) -> tuple[list[set[Any]], list[set[Any]]]:
    solvent_names = {"WAT", "HOH", "TIP3", "SPC", "Na+", "Cl-", "NA", "CL"}
    molecules = top.find_molecules()
    anchor_mols = [mol for mol in molecules if any(a.residue.name.strip() not in solvent_names for a in mol)]
    other_mols = [mol for mol in molecules if mol not in anchor_mols]
    return anchor_mols, other_mols


def stream_post_t0_arm_a_metrics_chunk250(
    *,
    raw_dcd: Path,
    ghost_topology_pdb: Path,
    ghost_txt: Path,
    final_xml: Path,
    dry_pdb: Path,
    ligand_sdf: Path,
    structure_dir: Path,
    isoform: str,
    t0_cycle: int,
    expected_cycles: int,
    sphere_radius_a: float,
    prep_mol2_path: Path | None,
) -> dict[str, Any]:
    """Stream 6,875-frame raw.dcd in 250-frame chunks (AlignTraj-equivalent proper Kabsch det=+1 alignment)."""
    import mdtraj as md  # noqa: PLC0415
    import openmm  # noqa: PLC0415

    final_xml_ok = 0
    xml_box_ok = 0
    if final_xml.is_file() and final_xml.stat().st_size >= 500:
        state = openmm.XmlSerializer.deserialize(final_xml.read_text(encoding="utf-8"))
        pos = state.getPositions(asNumpy=True)
        bvecs = state.getPeriodicBoxVectors(asNumpy=True)
        vol = abs(float(np.dot(bvecs[0]._value, np.cross(bvecs[1]._value, bvecs[2]._value))))
        if len(pos) > 0 and np.isfinite(pos._value).all():
            final_xml_ok = 1
        if vol > 1.0:
            xml_box_ok = 1
        del state, pos, bvecs

    inactive_by_frame: list[set[int]] = []
    for ln in ghost_txt.read_text(encoding="utf-8").splitlines():
        s_ids: set[int] = set()
        for tok in ln.replace(",", " ").split():
            try:
                s_ids.add(int(tok))
            except ValueError:
                pass
        inactive_by_frame.append(s_ids)
    n_ghost_lines = len(inactive_by_frame)

    top_init = md.load(str(ghost_topology_pdb), discard_overlapping_frames=False)
    top = top_init.topology
    init_xyz_a = 10.0 * np.asarray(top_init.xyz[0], dtype=np.float64)
    anchor_mols, other_mols = _solute_anchor_molecules(top)
    sorted_bonds = top_init._sort_bonds()

    ref_md = md.load(str(dry_pdb), discard_overlapping_frames=False)
    traj_ca_idx, ref_ca_idx = match_ca_indices_to_reference(top, ref_md.topology)
    ref_ca_a = 10.0 * np.asarray(ref_md.xyz[0, ref_ca_idx, :], dtype=np.float64)
    c_tgt = ref_ca_a.mean(axis=0)

    # Consecutive chain C-alpha pairs to verify protein remains whole across periodic boundary
    consec_ca_pairs: list[tuple[int, int]] = []
    for chain in top.chains:
        c_cas = [a.index for r in chain.residues if r.is_protein for a in r.atoms if a.name == "CA"]
        for i in range(len(c_cas) - 1):
            # Only check contiguous residues whose crystal distance is <= 4.3 A
            d_init = float(np.linalg.norm(init_xyz_a[c_cas[i + 1]] - init_xyz_a[c_cas[i]]))
            if d_init <= 4.5:
                consec_ca_pairs.append((c_cas[i], c_cas[i + 1]))

    lig_sym_ref, lig_xyz_ref, _, _ = parse_sdf_symbols_xyz_charge(ligand_sdf)
    heavy_mask_ref = np.array([s.upper() != "H" for s in lig_sym_ref], dtype=bool)
    ref_lig_heavy_a = lig_xyz_ref[heavy_mask_ref]
    ref_lig_heavy_syms = [s.upper() for s, keep in zip(lig_sym_ref, heavy_mask_ref) if keep]
    lig_centroid_ref_a = ref_lig_heavy_a.mean(axis=0)

    traj_lig_atoms = [
        a for a in top.atoms
        if a.residue.name == "LIG" and (a.element is None or a.element.symbol != "H") and not a.name.startswith("H")
    ]
    ordered_lig_idx = match_topology_ligand_heavy_atoms(
        ref_lig_heavy_a=ref_lig_heavy_a,
        ref_lig_heavy_syms=ref_lig_heavy_syms,
        init_xyz_a=init_xyz_a,
        traj_ca_idx=traj_ca_idx,
        ref_ca_a=ref_ca_a,
        traj_lig_heavy_candidates=[a.index for a in traj_lig_atoms],
        cand_lig_heavy_syms=[
            (a.element.symbol.upper() if a.element is not None and a.element.symbol else a.name[:1].upper())
            for a in traj_lig_atoms
        ],
        prep_mol2_path=prep_mol2_path,
    )
    shift_k = max(1, len(ordered_lig_idx) // 2)
    perm_lig_idx = ordered_lig_idx[shift_k:] + ordered_lig_idx[:shift_k]

    pocket_ca_mask = np.linalg.norm(ref_ca_a - lig_centroid_ref_a[None, :], axis=1) <= max(10.0, float(sphere_radius_a))
    if int(np.sum(pocket_ca_mask)) < 5:
        pocket_ca_mask = np.ones(len(ref_ca_a), dtype=bool)
    ref_pocket_ca_a = ref_ca_a[pocket_ca_mask]
    traj_pocket_ca_idx = list(np.asarray(traj_ca_idx, dtype=int)[pocket_ca_mask])

    wat_ox_idx: list[int] = []
    wat_res_idx: list[int] = []
    for res in top.residues:
        if res.name.upper() in ("WAT", "HOH", "TIP3", "SPC"):
            ox = [a.index for a in res.atoms if a.name.upper().startswith("O")]
            if len(ox) == 1:
                wat_ox_idx.append(ox[0])
                wat_res_idx.append(res.index)
    wat_ox_arr = np.asarray(wat_ox_idx, dtype=int)
    wat_res_arr = np.asarray(wat_res_idx, dtype=int)

    anchors_a = locate_conserved_w01_w02_anchors(structure_dir)

    # Locate Trp399 (CRY1) or Trp417 (CRY2) lid chi1 dihedral atoms
    prot_receipt = json.loads((structure_dir / "protonation_receipt.json").read_text(encoding="utf-8"))
    target_trp_seq = _locate_trp_lid_orig_seq(isoform)
    trp_seq_idx = next(
        idx for idx, item in enumerate(prot_receipt["receptor_protonation"]["residue_number_map"])
        if int(item["orig_seq"]) == target_trp_seq and str(item.get("res_name", "")).upper() == "TRP"
    )
    prot_res_list = [
        r for r in top.residues
        if r.name not in ("LIG", "WAT", "HOH", "TIP3", "SPC", "ACE", "NME", "Na+", "Cl-", "NA", "CL")
    ]
    trp_res = prot_res_list[trp_seq_idx]
    anm = {a.name: a.index for a in trp_res.atoms}
    chi1_quad = np.array([[anm["N"], anm["CA"], anm["CB"], anm["CG"]]], dtype=int)

    ref_prot_res = [
        r for r in ref_md.topology.residues
        if r.name not in ("LIG", "WAT", "HOH", "TIP3", "SPC", "ACE", "NME", "Na+", "Cl-", "NA", "CL")
    ]
    ref_trp = ref_prot_res[trp_seq_idx]
    ref_anm = {a.name: a.index for a in ref_trp.atoms}
    ref_chi1_deg = float(
        np.degrees(md.compute_dihedrals(ref_md, np.array([[ref_anm["N"], ref_anm["CA"], ref_anm["CB"], ref_anm["CG"]]], dtype=int))[0, 0])
    )

    start_f = max(0, min(int(t0_cycle), max(0, expected_cycles - 1)))
    half2_f = expected_cycles // 2

    n_dcd_frames = 0
    box_ok = int(xml_box_ok == 1)
    kabsch_ok = 1
    max_ca_gap_a = 0.0

    lig_rmsds: list[float] = []
    lig_rmsds_half2: list[float] = []
    perm_rmsds: list[float] = []
    pca_rmsds: list[float] = []
    wa1_hits: list[float] = []
    wa2_hits: list[float] = []
    wa_both: list[float] = []
    post_chi1_rad: list[float] = []

    for chunk_traj in md.iterload(str(raw_dcd), top=top_init, chunk=250):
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
            rot, det_v, _ = compute_proper_kabsch_rotation(ca_mob, ref_ca_a)
            if abs(det_v - 1.0) > 1.0e-4:
                kabsch_ok = 0

            lig_aln = (xyz_a[ordered_lig_idx] - c_mob) @ rot + c_tgt
            l_rmsd = float(np.sqrt(np.mean(np.sum((lig_aln - ref_lig_heavy_a) ** 2, axis=1))))
            lig_rmsds.append(l_rmsd)
            if f_global >= half2_f:
                lig_rmsds_half2.append(l_rmsd)

            perm_aln = (xyz_a[perm_lig_idx] - c_mob) @ rot + c_tgt
            perm_rmsds.append(float(np.sqrt(np.mean(np.sum((perm_aln - ref_lig_heavy_a) ** 2, axis=1)))))

            pca_aln = (xyz_a[traj_pocket_ca_idx] - c_mob) @ rot + c_tgt
            pca_rmsds.append(float(np.sqrt(np.mean(np.sum((pca_aln - ref_pocket_ca_a) ** 2, axis=1)))))

            inact = inactive_by_frame[f_global] if f_global < n_ghost_lines else set()
            if inact:
                act_mask = ~np.isin(wat_res_arr, np.fromiter(inact, dtype=int))
            else:
                act_mask = np.ones(len(wat_res_arr), dtype=bool)
            act_ox_idx = wat_ox_arr[act_mask]
            if len(act_ox_idx) > 0:
                ox_aln = (xyz_a[act_ox_idx] - c_mob) @ rot + c_tgt
                d1 = float(np.min(np.linalg.norm(ox_aln - anchors_a[0][None, :], axis=1)))
                d2 = float(np.min(np.linalg.norm(ox_aln - anchors_a[1][None, :], axis=1)))
                h1 = float(d1 <= ANCHOR_CAPTURE_RADIUS_A)
                h2 = float(d2 <= ANCHOR_CAPTURE_RADIUS_A)
            else:
                h1, h2 = 0.0, 0.0
            wa1_hits.append(h1)
            wa2_hits.append(h2)
            wa_both.append(0.5 * (h1 + h2))
            post_chi1_rad.append(float(chi1_chunk[k]))

    chi_arr = np.asarray(post_chi1_rad, dtype=np.float64)
    sin_m = float(np.mean(np.sin(chi_arr))) if len(chi_arr) else 0.0
    cos_m = float(np.mean(np.cos(chi_arr))) if len(chi_arr) else 1.0
    r_bar = max(1.0e-12, min(1.0, math.hypot(sin_m, cos_m)))
    mean_chi1_deg = math.degrees(math.atan2(sin_m, cos_m))
    circ_sd_deg = math.degrees(math.sqrt(max(0.0, -2.0 * math.log(r_bar))))
    delta_chi1_deg = abs(((mean_chi1_deg - ref_chi1_deg + 180.0) % 360.0) - 180.0)

    protein_whole_ok = int(max_ca_gap_a <= 5.5)

    return {
        "n_dcd_frames": n_dcd_frames,
        "n_ghost_lines": n_ghost_lines,
        "box_vectors_present_ok": int(box_ok == 1 and n_dcd_frames == expected_cycles and n_ghost_lines == expected_cycles),
        "kabsch_det_plus1_ok": int(kabsch_ok),
        "final_state_xml_ok": int(final_xml_ok),
        "protein_whole_ok": protein_whole_ok,
        "max_ca_gap_A": round(max_ca_gap_a, 4),
        "wa1_occupancy": round(float(np.mean(wa1_hits)) if wa1_hits else 0.0, 4),
        "wa2_occupancy": round(float(np.mean(wa2_hits)) if wa2_hits else 0.0, 4),
        "w01_w02_anchor_occupancy": round(float(np.mean(wa_both)) if wa_both else 0.0, 4),
        "ligand_heavy_rmsd_A": round(float(np.mean(lig_rmsds)) if lig_rmsds else float("nan"), 4),
        "ligand_heavy_rmsd_half2_A": round(float(np.mean(lig_rmsds_half2)) if lig_rmsds_half2 else float("nan"), 4),
        "permuted_ligand_heavy_rmsd_A": round(float(np.mean(perm_rmsds)) if perm_rmsds else float("nan"), 4),
        "pocket_ca_rmsd_A": round(float(np.mean(pca_rmsds)) if pca_rmsds else float("nan"), 4),
        "trp_lid_orig_seq": target_trp_seq,
        "trp_lid_crystal_chi1_deg": round(ref_chi1_deg, 3),
        "trp_lid_chi1_mean_deg": round(mean_chi1_deg, 3),
        "trp_lid_chi1_delta_deg": round(delta_chi1_deg, 3),
        "trp_lid_chi1_sd_deg": round(circ_sd_deg, 3),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--verified-root", type=Path, default=Path("/work/ben/cry1_cry2_verified_structures"))
    ap.add_argument("--work-root", type=Path, default=Path("/work/ben/cry1_cry2_minimax_dual_leads_spo_md"))
    ap.add_argument("--k-packed", type=int, default=6)
    ap.add_argument("--cpus-requested", type=int, default=6)
    ap.add_argument("--gpu-host-override", default="")
    ap.add_argument("--gpu-job-override", default="")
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
    seed_val = int(trow["rng_seed"])
    cycles = int(trow["cycles"])
    md_steps = int(trow["md_steps"])
    attempts = int(trow["attempts"])
    batch_size = int(trow.get("batch_size", 50))
    radius_a = float(trow["sphere_radius_A"])
    gamma_wat = float(trow["gamma_wat"])
    cone_deg = float(trow["cone_deg"])
    rot_floor_min = float(trow.get("rot_floor_min", 0.12))
    k_ca = float(trow["backbone_k_kj_mol_nm2"])

    work_root = args.work_root.resolve()
    amber_dir = work_root / "amber_inputs" / cx_id
    prmtop = amber_dir / "spo_hydrated.prmtop"
    rst7 = amber_dir / "spo_hydrated_reduced.rst7"
    mol2_path = amber_dir / "ligand.mol2"
    lig_sdf = work_root / "ligand_poses" / f"{cx_id}.sdf"

    sdir = args.verified_root.resolve() / "structures" / sid
    dry_pdb = sdir / "dry" / f"{sid}_dry.pdb"

    run_dir = work_root / "runs_arm_a" / f"task_{tid:02d}_{cx_id}_{trow['seed_label']}"
    run_dir.mkdir(parents=True, exist_ok=True)
    prefix = f"{cx_id}_{trow['seed_label']}"

    rec_path = work_root / "receipts_arm_a" / f"task_{tid:02d}.result.json"
    summary_p = run_dir / "benchmark_summary.json"
    raw_dcd = run_dir / f"{prefix}-raw.dcd"
    ghost_pdb = run_dir / f"{prefix}-loch-ghosts.pdb"
    ghost_txt = run_dir / f"{prefix}-gcmc-ghosts.txt"
    final_xml = run_dir / f"{prefix}-final-state.xml"

    need_sim = True
    if summary_p.is_file() and raw_dcd.is_file() and final_xml.is_file() and ghost_txt.is_file():
        try:
            ex = json.loads(summary_p.read_text(encoding="utf-8"))
            if (
                int(ex.get("cycles", -1)) == cycles
                and int((ex.get("handoff") or {}).get("zero_interaction_waters", -1)) == 0
                and len(ghost_txt.read_text(encoding="utf-8").splitlines()) == cycles
            ):
                need_sim = False
        except Exception:  # noqa: BLE001
            pass

    if need_sim:
        import csv as std_csv  # noqa: PLC0415
        from openmm import app  # noqa: PLC0415
        import sire as sr  # noqa: PLC0415

        clean_stale_sire_swap_dirs(run_dir)
        t_sim0 = time.monotonic()
        equilibrated = sr.load(str(prmtop.resolve()), str(rst7.resolve()))
        in_audit = validate_physical_water_topology(equilibrated, label="ACT21 Arm A 27.5 ns unrestrained input")
        validate_single_ligand(equilibrated, "LIG")
        in_waters = int(in_audit["water_molecules"])

        sampler = make_screened_voxel_sampler(
            equilibrated,
            bias_mode="spo_screened",
            attempts=attempts,
            batch_size=batch_size,
            seed=seed_val,
            log_file=run_dir / f"{prefix}-gcmc.log",
            ghost_file=ghost_txt,
            ligand_resname="LIG",
            platform="cuda",
            radius=f"{radius_a:g} A",
            excess_chemical_potential="-6.09 kcal/mol",
            standard_volume="30.345 A^3",
            num_ghost_waters=ARM_A_NUM_GHOSTS,
            gamma_wat=gamma_wat,
            cone_deg=cone_deg,
            rot_floor_min=rot_floor_min,
            adaptive_rot_floor=True,
            enable_v_clash=True,
        )
        gcmc_sys = sampler.system()
        raw_audit = physical_water_audit(gcmc_sys)
        if int(raw_audit["water_molecules"]) != in_waters + ARM_A_NUM_GHOSTS:
            raise RuntimeError("Unexpected ghost water buffer count")
        top_paths = save_system(gcmc_sys, run_dir / f"{prefix}-loch-ghosts")
        topology = app.AmberPrmtopFile(top_paths["prmtop"]).topology
        lig_indices = [a.index for r in topology.residues() if r.name == "LIG" for a in r.atoms()]

        dynamics = make_dynamics(
            gcmc_sys,
            restraints=None,
            restraint_k_kj_mol_nm2=float(k_ca),
            platform="cuda",
            precision="mixed",
        )
        sampler.bind_dynamics(dynamics)
        context = dynamics.context()
        sampler.delete_waters(context)
        randomise_velocities(context, seed_val)

        dcd_reporter = app.DCDReporter(str(raw_dcd), md_steps, enforcePeriodicBox=True)
        csv_writer = CsvStateWriter(run_dir / f"{prefix}_data_prod.csv", context)
        telem_path = run_dir / f"{prefix}_cycle_telemetry.csv"
        series: list[float] = []
        completed = 0
        gcmc_wall_s = 0.0
        md_wall_s = 0.0
        integrator = context.getIntegrator()
        try:
            with telem_path.open("w", newline="", encoding="utf-8") as tfh:
                tw = std_csv.writer(tfh, lineterminator="\n")
                tw.writerow(["cycle", "post_md_waters", "post_gcmc_waters", "accepted_moves_cum", "insertions_cum", "deletions_cum"])
                for cyc in range(cycles):
                    m0 = time.monotonic()
                    completed = run_with_csv_reports(dynamics, context, md_steps, completed, md_steps, csv_writer)
                    st_dcd = context.getState(getPositions=True, enforcePeriodicBox=True)
                    dcd_reporter.report(
                        type("SimStub", (), {"topology": topology, "currentStep": completed, "integrator": integrator})(),
                        st_dcd,
                    )
                    md_wall_s += time.monotonic() - m0
                    post_md_w, _ = count_active_sphere_waters_in_context(
                        context, sampler, reference_indices=lig_indices, radius_angstrom=radius_a
                    )
                    g0 = time.monotonic()
                    sampler.move(context)
                    gcmc_wall_s += time.monotonic() - g0
                    post_w = int(sampler.num_waters())
                    series.append(float(post_w))
                    sampler.write_ghost_residues()
                    tw.writerow([
                        cyc + 1,
                        int(post_md_w),
                        post_w,
                        int(sampler.num_accepted_moves()),
                        int(sampler.num_insertions()),
                        int(sampler.num_deletions()),
                    ])
                    if (cyc + 1) % 250 == 0:
                        tfh.flush()
        finally:
            csv_writer.close()
            if hasattr(dcd_reporter, "_out") and dcd_reporter._out is not None:
                dcd_reporter._out.close()

        save_openmm_state_xml(context, final_xml)
        final_sys = finalise_sampler_system(sampler, context)
        handoff = validate_gcmc_handoff(
            final_sys,
            sampler,
            input_water_count=in_waters,
            label="ACT21 Arm A 27.5 ns handoff",
            num_ghost_waters=ARM_A_NUM_GHOSTS,
        )
        save_physical_system(final_sys, run_dir / f"{prefix}-final", expected_water_count=handoff["expected_physical_waters"])
        eq_stats = detect_chodera_equilibration(series)
        tot_attempts = int(cycles * attempts)
        tot_acc = int(sampler.num_accepted_moves())
        summary = {
            "bias_mode": "spo_screened",
            "gamma_wat": gamma_wat,
            "cone_deg": float(cone_deg),
            "rot_floor_min": rot_floor_min,
            "adaptive_rot_floor": True,
            "enable_v_clash": True,
            "seed": int(seed_val),
            "delete_initial_waters": True,
            "cycles": int(cycles),
            "md_steps_per_cycle": int(md_steps),
            "attempts_per_cycle": int(attempts),
            "total_attempts": tot_attempts,
            "accepted_moves": tot_acc,
            "insertions": int(sampler.num_insertions()),
            "deletions": int(sampler.num_deletions()),
            "acceptance_pct": round(100.0 * float(tot_acc) / max(1, tot_attempts), 6),
            "equilibration": eq_stats,
            "handoff": handoff,
            "md_wall_seconds": round(md_wall_s, 3),
            "gcmc_wall_seconds": round(gcmc_wall_s, 3),
            "total_wall_seconds": round(time.monotonic() - t_sim0, 3),
        }
        tmp_s = summary_p.with_suffix(".json.tmp")
        tmp_s.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        tmp_s.replace(summary_p)
        clean_stale_sire_swap_dirs(run_dir)

        # Explicitly free OpenMM/Sire host and device memory prior to chunk=250 streamed DCD analysis
        del final_sys, context, dynamics, sampler, gcmc_sys, equilibrated, topology, dcd_reporter
        gc.collect()

    summ = json.loads(summary_p.read_text(encoding="utf-8"))
    eq = summ["equilibration"]
    t0_cycle = int(eq["t0_cycle"])
    post_t0_waters = float(eq.get("post_t0_mean", eq.get("post_t0_mean_waters", 0.0)))

    stream_metrics = stream_post_t0_arm_a_metrics_chunk250(
        raw_dcd=raw_dcd,
        ghost_topology_pdb=ghost_pdb,
        ghost_txt=ghost_txt,
        final_xml=final_xml,
        dry_pdb=dry_pdb,
        ligand_sdf=lig_sdf,
        structure_dir=sdir,
        isoform=iso,
        t0_cycle=t0_cycle,
        expected_cycles=cycles,
        sphere_radius_a=radius_a,
        prep_mol2_path=mol2_path if mol2_path.is_file() else None,
    )

    wall_s = max(0.001, float(summ.get("total_wall_seconds") or (time.monotonic() - t0)))
    handoff = summ["handoff"]
    net_q = read_prmtop_net_charge_e(prmtop)

    payload: dict[str, Any] = {
        "status": "completed",
        "arm": "arm_a_27p5ns_spo_gcmc_md",
        "task_id": tid,
        "complex_id": cx_id,
        "compound_id": cid,
        "isoform": iso,
        "structure_id": sid,
        "pareto_rank": pareto_rank,
        "seed_label": trow["seed_label"],
        "rng_seed": seed_val,
        "host": args.gpu_host_override or os.uname().nodename,
        "slurm_job_id": args.gpu_job_override or os.environ.get("SLURM_JOB_ID", ""),
        "k_packed_workers": int(args.k_packed),
        "cpus_requested_for_pack": int(args.cpus_requested),
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        "net_charge_e": net_q,
        "gamma_wat": gamma_wat,
        "cone_deg": cone_deg,
        "rot_floor_min": rot_floor_min,
        "adaptive_rot_floor": True,
        "enable_v_clash": True,
        "backbone_k_kj_mol_nm2": k_ca,
        "delete_initial_waters": True,
        "expected_cycles": cycles,
        "completed_cycles": int(summ["cycles"]),
        "zero_interaction_waters": int(handoff["zero_interaction_waters"]),
        "expected_physical_waters": int(handoff["expected_physical_waters"]),
        "saved_physical_waters": int(handoff["saved_physical_waters"]),
        "acceptance_pct": float(summ["acceptance_pct"]),
        "accepted_moves": int(summ["accepted_moves"]),
        "insertions": int(summ["insertions"]),
        "deletions": int(summ["deletions"]),
        "t0_cycle": t0_cycle,
        "g_statistical_inefficiency": float(eq.get("g_statistical_inefficiency", 1.0)),
        "n_eff": float(eq.get("n_eff", 1.0)),
        "post_t0_mean_waters": round(post_t0_waters, 4),
        **stream_metrics,
        "md_wall_seconds": float(summ["md_wall_seconds"]),
        "gcmc_wall_seconds": float(summ["gcmc_wall_seconds"]),
        "wall_seconds": round(wall_s, 3),
        "gres_gpu": 1,
        "packed_gpu_hours": round((wall_s / 3600.0) / float(args.k_packed), 6),
    }
    rec_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = rec_path.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    tmp_p.replace(rec_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
