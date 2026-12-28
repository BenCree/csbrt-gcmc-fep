#!/usr/bin/env python3
"""Execute one P58 (ACT23) holo water-placement GPU task (0..89) on thira.

Both protocols start from the identical shared holo_start.prmtop and holo_start_reduced.rst7
and run an identical 40 ps (20,000-step) 1 bar, 300 K restrained NPT pre-equilibration
using `shared_npt_seed` (k_CA = 100.0, k_lig_heavy = 100.0 kJ/(mol*nm^2)) so at t = 0 of the
0.50 ns production window both holo_loch_gcmc and holo_plain_npt_md share identical coordinates:
  - holo_loch_gcmc: 250 cycles x 1,000 MD steps (2.0 fs = 0.50 ns) coupled OpenMM PME MD +
    ScreenedVoxelGCMCSampler (bias_mode = "spo_water_dominated", gamma_wat = 1.0,
    cone_deg = 52.0, enable_v_clash = True, attempts = 600/cycle = 150,000 attempts,
    batch_size = 50, R = 8.0 A centered on `resname LIG and not element H`,
    mu_ex = -6.09 kcal/mol, V_std = 30.345 A^3, num_ghost_waters = 60,
    delete_initial_waters = False, k_CA = 100.0, k_lig_heavy = 50.0 kJ/(mol*nm^2)).
  - holo_plain_npt_md: 250 blocks x 1,000 MD steps (2.0 fs = 0.50 ns) plain 1 bar, 300 K
    NPT OpenMM PME MD (MonteCarloBarostat(1 bar, 300 K, 25), k_CA = 100.0,
    k_lig_heavy = 50.0 kJ/(mol*nm^2)) from the exact same post-shared_npt_seed state.
Across the 250 saved snapshots, Chodera equilibration onset t0 is capped at 100 frames
(leaving >= 150 production frames), frames are imaged and Kabsch-aligned (det(R) = +1)
onto ref_dry_holo.pdb (RCSB crystal frame), and active in-sphere water oxygens within 8.0 A
of the crystal ligand heavy-atom centroid are clustered by 2.4 A average-linkage clustering
with same-frame pairs excluded.
"""

from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

CSBRT_SRC = Path("/work/ben/gcmc_placement_holo/csbrt_src")
if not CSBRT_SRC.is_dir():
    CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
HERE_SCRIPTS = Path(__file__).resolve().parent
HERE_CLUSTER = HERE_SCRIPTS.parent / "cluster"
for p in (str(HERE_SCRIPTS), str(HERE_CLUSTER), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if p not in sys.path:
        sys.path.insert(0, p)

from csbrt.ev71_loch_common import (  # noqa: E402
    CsvStateWriter,
    detect_chodera_equilibration,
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
from csbrt.holo_gcmc import (  # noqa: E402
    clean_stale_sire_swap_dirs,
    compute_proper_kabsch_rotation,
    match_topology_ligand_heavy_atoms,
    prepare_sire_reduced_rst7,
    read_prmtop_net_charge_e,
)
from csbrt.spo_screened_voxel import make_screened_voxel_sampler  # noqa: E402
from holo_scoring_common import (  # noqa: E402
    CLUSTER_CUTOFF_A,
    NOISE_FLOOR_OCC,
    PRIMARY_SITE_OCC,
    cluster_sites_average_linkage,
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            blk = fh.read(1 << 20)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def _run_shared_40ps_npt_preequil(
    *,
    prmtop_path: Path,
    rst7_path: Path,
    out_rst7_reduced: Path,
    shared_npt_seed: int,
    npt_steps: int,
    platform_name: str,
) -> dict[str, float]:
    """Deterministic 40 ps (20,000-step) 1 bar, 300 K restrained NPT pre-equilibration shared across protocols."""
    import openmm  # noqa: PLC0415
    from openmm import app, unit  # noqa: PLC0415
    import parmed as pmd  # noqa: PLC0415

    prm = app.AmberPrmtopFile(str(prmtop_path))
    inp = app.AmberInpcrdFile(str(rst7_path))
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
    k_ca = float((100.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    k_lig = float((100.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    for atom in prm.topology.atoms():
        rname = atom.residue.name.strip()
        if atom.name == "CA" and rname not in ("HOH", "WAT", "LIG", "Na+", "Cl-", "NA", "CL"):
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_ca, float(v[0]), float(v[1]), float(v[2])])
        elif rname == "LIG" and atom.element is not None and atom.element.symbol != "H":
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_lig, float(v[0]), float(v[1]), float(v[2])])
    omm_sys.addForce(rest)

    barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, 300.0 * unit.kelvin, 25)
    barostat.setRandomNumberSeed(int(shared_npt_seed) + 11)
    omm_sys.addForce(barostat)

    integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    integrator.setRandomNumberSeed(int(shared_npt_seed) + 7)

    plat_up = "CUDA" if platform_name.lower() == "cuda" else ("OpenCL" if platform_name.lower() == "opencl" else "CPU")
    props = {"Precision": "mixed"} if plat_up in ("CUDA", "OpenCL") else {}
    sim = app.Simulation(prm.topology, omm_sys, integrator, openmm.Platform.getPlatformByName(plat_up), props)
    sim.context.setPositions(inp.positions)
    if inp.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inp.boxVectors)
    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, int(shared_npt_seed) + 13)
    if int(npt_steps) > 0:
        sim.step(int(npt_steps))

    st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
    pot_kj = float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    pos_a = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=np.float64)
    bv = np.asarray(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom), dtype=np.float64)
    vol_a3 = abs(float(np.dot(bv[0], np.cross(bv[1], bv[2]))))
    del sim, integrator, omm_sys

    if not np.isfinite(pos_a).all() or not math.isfinite(pot_kj):
        raise RuntimeError("Non-finite coordinates or energy after shared 40 ps NPT pre-equilibration")

    raw_rst = out_rst7_reduced.with_name("pre_equil_raw.rst7")
    p_struct = pmd.load_file(str(prmtop_path), xyz=pos_a)
    a_len, b_len, c_len = float(np.linalg.norm(bv[0])), float(np.linalg.norm(bv[1])), float(np.linalg.norm(bv[2]))

    def _ang(u: np.ndarray, v: np.ndarray) -> float:
        return math.degrees(math.acos(np.clip(float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))), -1.0, 1.0)))

    p_struct.box = [a_len, b_len, c_len, _ang(bv[1], bv[2]), _ang(bv[0], bv[2]), _ang(bv[0], bv[1])]
    p_struct.save(str(raw_rst), overwrite=True)
    prepare_sire_reduced_rst7(raw_rst, out_rst7_reduced)
    raw_rst.unlink(missing_ok=True)
    return {"pre_npt_potential_kj_mol": round(pot_kj, 3), "pre_npt_box_volume_A3": round(vol_a3, 3)}


def _add_ca_and_lig_heavy_restraints(
    context: Any,
    topology: Any,
    *,
    k_ca_kj_mol_nm2: float,
    k_lig_kj_mol_nm2: float,
    barostat_seed: int | None = None,
) -> tuple[list[int], list[int]]:
    """Attach identical periodic harmonic restraints on protein CA and LIG heavy atoms and reinitialize context."""
    import openmm  # noqa: PLC0415
    from openmm import unit  # noqa: PLC0415

    positions = context.getState(getPositions=True).getPositions().value_in_unit(unit.nanometer)
    rest = openmm.CustomExternalForce("k_pos*periodicdistance(x, y, z, x0, y0, z0)^2")
    rest.addPerParticleParameter("k_pos")
    for nm in ("x0", "y0", "z0"):
        rest.addPerParticleParameter(nm)

    k_ca = float((float(k_ca_kj_mol_nm2) * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    k_lig = float((float(k_lig_kj_mol_nm2) * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))

    ca_idx: list[int] = []
    lig_heavy_idx: list[int] = []
    for atom in topology.atoms():
        rname = atom.residue.name.strip()
        if atom.name == "CA" and rname not in ("HOH", "WAT", "LIG", "Na+", "Cl-", "NA", "CL"):
            ca_idx.append(atom.index)
            if k_ca > 0.0:
                v = positions[atom.index]
                rest.addParticle(atom.index, [k_ca, float(v[0]), float(v[1]), float(v[2])])
        elif rname == "LIG" and (atom.element is None or atom.element.symbol != "H") and not atom.name.startswith("H"):
            lig_heavy_idx.append(atom.index)
            if k_lig > 0.0:
                v = positions[atom.index]
                rest.addParticle(atom.index, [k_lig, float(v[0]), float(v[1]), float(v[2])])

    sys_omm = context.getSystem()
    if rest.getNumParticles() > 0:
        sys_omm.addForce(rest)
    if barostat_seed is not None:
        for f in sys_omm.getForces():
            if isinstance(f, openmm.MonteCarloBarostat):
                f.setRandomNumberSeed(int(barostat_seed))
    context.reinitialize(preserveState=True)
    return ca_idx, lig_heavy_idx


def _count_sphere_waters_live(
    context: Any,
    lig_heavy_idx: list[int],
    water_oxy_idx: np.ndarray,
    active_mask: np.ndarray | None,
    radius_a: float,
) -> int:
    from openmm import unit  # noqa: PLC0415

    st = context.getState(getPositions=True)
    pos_nm = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    box_nm = np.asarray(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    inv_box = np.linalg.inv(box_nm)
    ctr_nm = pos_nm[np.asarray(lig_heavy_idx, dtype=np.int64)].mean(axis=0)
    ox = water_oxy_idx if active_mask is None else water_oxy_idx[active_mask]
    if ox.size == 0:
        return 0
    frac = (pos_nm[ox] - ctr_nm[None, :]) @ inv_box
    frac -= np.round(frac)
    dists_a = 10.0 * np.linalg.norm(frac @ box_nm, axis=1)
    return int(np.count_nonzero(dists_a <= float(radius_a)))


def _verify_final_xml(final_xml: Path) -> tuple[int, int]:
    import openmm  # noqa: PLC0415
    from openmm import unit  # noqa: PLC0415

    if not final_xml.is_file() or final_xml.stat().st_size < 500:
        return 0, 0
    st = openmm.XmlSerializer.deserialize(final_xml.read_text(encoding="utf-8"))
    pos = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    bv = np.asarray(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    vol = abs(float(np.dot(bv[0], np.cross(bv[1], bv[2]))))
    xml_ok = int(len(pos) > 0 and np.isfinite(pos).all())
    box_ok = int(np.isfinite(bv).all() and vol > 10.0)
    return xml_ok, box_ok


def align_and_cluster_pocket_waters(
    *,
    raw_dcd: Path,
    top_pdb: Path,
    ghost_txt: Path,
    ref_dry_pdb: Path,
    cryst_ref_doc: dict[str, Any],
    mol2_path: Path,
    t0_raw: int,
    expected_cycles: int,
    radius_a: float,
    out_sites_csv: Path,
    out_sites_pdb: Path,
) -> dict[str, Any]:
    """Identical det=+1 Kabsch alignment and 2.4 A average-linkage clustering across both protocols."""
    import mdtraj as md  # noqa: PLC0415

    traj = md.load_dcd(str(raw_dcd), top=str(top_pdb))
    n_frames = int(traj.n_frames)
    if n_frames != int(expected_cycles):
        raise RuntimeError(f"Trajectory frame mismatch: {n_frames} vs expected {expected_cycles}")

    ghost_lines = ghost_txt.read_text(encoding="utf-8").splitlines()
    if len(ghost_lines) != n_frames:
        raise RuntimeError(f"Ghost history line count {len(ghost_lines)} != trajectory frames {n_frames}")
    inactive_by_frame: list[set[int]] = []
    for ln in ghost_lines:
        s_ids: set[int] = set()
        for tok in ln.replace(",", " ").split():
            if tok.strip():
                s_ids.add(int(tok))
        inactive_by_frame.append(s_ids)

    anchor_mols = [
        {a for a in traj.topology.atoms if a.residue.name.strip() not in ("WAT", "HOH", "Na+", "Cl-", "NA", "CL")}
    ]
    traj.image_molecules(inplace=True, anchor_molecules=anchor_mols)

    ref_ca_pts = [
        [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        for ln in ref_dry_pdb.read_text(encoding="utf-8").splitlines()
        if ln.startswith(("ATOM  ", "HETATM")) and ln[12:16].strip() == "CA" and ln[17:20].strip() != "LIG"
    ]
    ref_ca_a = np.asarray(ref_ca_pts, dtype=np.float64)
    traj_ca_idx = [
        a.index for a in traj.topology.atoms
        if a.name == "CA" and a.residue.name.strip() not in ("WAT", "HOH", "LIG", "Na+", "Cl-", "NA", "CL")
    ]
    if len(traj_ca_idx) != len(ref_ca_a):
        raise RuntimeError(f"CA atom count mismatch: traj={len(traj_ca_idx)} vs ref={len(ref_ca_a)}")

    ref_lig_heavy_a = np.asarray(cryst_ref_doc["ligand_heavy_xyz_A"], dtype=np.float64).reshape(-1, 3)
    ref_lig_heavy_syms = [str(e).upper() for e in cryst_ref_doc["ligand_heavy_elements"]]
    crystal_centre_a = np.asarray(cryst_ref_doc["ligand_heavy_centroid_A"], dtype=np.float64)

    top_init = md.load(str(top_pdb), discard_overlapping_frames=False)
    init_xyz_a = 10.0 * np.asarray(top_init.xyz[0], dtype=np.float64)
    traj_lig_atoms = [
        a for a in traj.topology.atoms
        if a.residue.name.strip() == "LIG" and (a.element is None or a.element.symbol != "H") and not a.name.startswith("H")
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
        prep_mol2_path=mol2_path if mol2_path.is_file() else None,
    )

    wat_ox_idx: list[int] = []
    wat_res_idx: list[int] = []
    for res in traj.topology.residues:
        if res.name.strip().upper() in ("WAT", "HOH", "TIP3", "SPC"):
            ox = [a.index for a in res.atoms if a.name.strip().upper().startswith("O")]
            if len(ox) == 1:
                wat_ox_idx.append(ox[0])
                wat_res_idx.append(res.index)
    wat_ox_arr = np.asarray(wat_ox_idx, dtype=np.int64)
    wat_res_arr = np.asarray(wat_res_idx, dtype=np.int64)

    # Cap Chodera equilibration onset at max 100 frames so >= 150 production frames remain (for 250-frame runs)
    max_t0 = min(100, max(0, n_frames - 150)) if n_frames >= 150 else max(0, n_frames // 3)
    t0_used = min(max_t0, max(0, int(t0_raw)))
    n_prod = n_frames - t0_used

    all_det_ok = True
    ca_rmsds: list[float] = []
    lig_rmsds: list[float] = []
    per_prod_frame_counts: list[int] = []
    obs_coords: list[np.ndarray] = []
    obs_samples: list[np.ndarray] = []
    c_tgt = ref_ca_a.mean(axis=0)

    for f_idx in range(n_frames):
        frame_a = 10.0 * np.asarray(traj.xyz[f_idx], dtype=np.float64)
        mob_ca = frame_a[traj_ca_idx]
        rot, det_v, ca_rmsd = compute_proper_kabsch_rotation(mob_ca, ref_ca_a)
        if abs(det_v - 1.0) > 1.0e-4:
            all_det_ok = False
        c_mob = mob_ca.mean(axis=0)
        if f_idx < t0_used:
            continue

        ca_rmsds.append(ca_rmsd)
        lig_aln = (frame_a[ordered_lig_idx] - c_mob) @ rot + c_tgt
        lig_rmsds.append(float(np.sqrt(np.mean(np.sum((lig_aln - ref_lig_heavy_a) ** 2, axis=1)))))

        inact = inactive_by_frame[f_idx]
        act_mask = np.array([int(rid) not in inact for rid in wat_res_arr], dtype=bool)
        ox_aln = (frame_a[wat_ox_arr[act_mask]] - c_mob) @ rot + c_tgt
        dists = np.linalg.norm(ox_aln - crystal_centre_a[None, :], axis=1)
        inside = ox_aln[dists <= float(radius_a)]
        per_prod_frame_counts.append(int(len(inside)))
        sample_id = f_idx - t0_used
        if len(inside) > 0:
            obs_coords.append(inside)
            obs_samples.append(np.full(len(inside), sample_id, dtype=np.int64))

    if obs_coords:
        xyz_cat = np.vstack(obs_coords)
        sid_cat = np.concatenate(obs_samples)
    else:
        xyz_cat = np.zeros((0, 3), dtype=np.float64)
        sid_cat = np.zeros(0, dtype=np.int64)

    centres, occs, nobs = cluster_sites_average_linkage(xyz_cat, sid_cat, n_prod, cutoff=CLUSTER_CUTOFF_A)

    half = max(1, len(per_prod_frame_counts) // 2)
    first_half_mean = float(np.mean(per_prod_frame_counts[:half])) if per_prod_frame_counts else 0.0
    second_half_mean = float(np.mean(per_prod_frame_counts[half:])) if len(per_prod_frame_counts) > half else first_half_mean

    site_rows: list[dict[str, Any]] = []
    clusters_ge_0p20: list[dict[str, Any]] = []
    n_below_noise = 0
    n_ge_0p50 = 0
    pdb_lines = ["REMARK Clustered hydration sites in RCSB crystal frame (B-factor = occupancy)"]
    for idx, (pt, occ, cnt) in enumerate(zip(centres, occs, nobs), start=1):
        d_ctr = float(np.linalg.norm(pt - crystal_centre_a))
        occ_f = round(float(occ), 6)
        rec_s = {
            "site_id": idx,
            "x": round(float(pt[0]), 3),
            "y": round(float(pt[1]), 3),
            "z": round(float(pt[2]), 3),
            "occupancy": occ_f,
            "n_obs": int(cnt),
            "n_prod_frames": int(n_prod),
            "dist_to_lig_centroid_A": round(d_ctr, 4),
        }
        site_rows.append(rec_s)
        if occ_f < NOISE_FLOOR_OCC:
            n_below_noise += 1
        else:
            clusters_ge_0p20.append({
                "site_id": idx,
                "xyz_A": [rec_s["x"], rec_s["y"], rec_s["z"]],
                "occupancy": occ_f,
                "n_obs": int(cnt),
                "dist_to_lig_centroid_A": rec_s["dist_to_lig_centroid_A"],
            })
            pdb_lines.append(
                f"HETATM{idx % 100000:5d}  O   HOH W{idx % 10000:4d}    "
                f"{pt[0]:8.3f}{pt[1]:8.3f}{pt[2]:8.3f}  1.00{occ_f:6.2f}           O"
            )
        if occ_f >= PRIMARY_SITE_OCC:
            n_ge_0p50 += 1
    pdb_lines.append("END")

    out_sites_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_sites_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["site_id", "x", "y", "z", "occupancy", "n_obs", "n_prod_frames", "dist_to_lig_centroid_A"],
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(site_rows)
    out_sites_pdb.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")

    return {
        "n_dcd_frames": n_frames,
        "t0_raw": int(t0_raw),
        "t0_used": int(t0_used),
        "n_prod_frames": int(n_prod),
        "kabsch_det_plus1_ok": int(all_det_ok),
        "ca_rmsd_to_crystal_A": round(float(np.mean(ca_rmsds)) if ca_rmsds else float("nan"), 4),
        "ligand_heavy_rmsd_A": round(float(np.mean(lig_rmsds)) if lig_rmsds else float("nan"), 4),
        "post_t0_mean_waters": round(float(np.mean(per_prod_frame_counts)) if per_prod_frame_counts else 0.0, 4),
        "mean_waters_first_half": round(first_half_mean, 4),
        "mean_waters_second_half": round(second_half_mean, 4),
        "half_split_water_drift": round(second_half_mean - first_half_mean, 4),
        "n_clusters_total": len(site_rows),
        "n_clusters_below_0p20_noise_floor": n_below_noise,
        "n_sites_ge_0p50": n_ge_0p50,
        "clusters_ge_0p20": clusters_ge_0p20,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--work-root", type=Path, default=Path("/work/ben/gcmc_placement_holo"))
    ap.add_argument("--k-packed", type=int, default=3)
    ap.add_argument("--cpus-requested", type=int, default=3)
    ap.add_argument("--platform", choices=("cuda", "opencl", "cpu"), default="cuda")
    ap.add_argument("--host-override", default="")
    ap.add_argument("--job-override", default="")
    args = ap.parse_args(argv)

    t_wall0 = time.monotonic()
    rows = list(csv.DictReader(args.tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    trow = next((r for r in rows if int(r["task_id"]) == int(args.task_id)), None)
    if trow is None:
        raise RuntimeError(f"Task {args.task_id} missing from {args.tasks_tsv}")

    tid = int(trow["task_id"])
    code = str(trow["receptor"]).strip().upper()
    arm = str(trow["arm"]).strip()
    seed_label = str(trow["seed_label"]).strip()
    shared_npt_seed = int(trow["shared_npt_seed"])
    prod_seed = int(trow["prod_seed"])
    pre_npt_steps = int(trow["pre_npt_steps"])
    cycles = int(trow["cycles"])
    md_steps = int(trow["md_steps"])
    attempts = int(trow["attempts"])
    num_ghosts = int(trow["num_ghost_waters"])
    radius_a = float(trow["sphere_radius_A"])
    gamma_wat = float(trow["gamma_wat"])
    cone_deg = float(trow["cone_deg"])
    k_ca = float(trow["backbone_k_kj_mol_nm2"])
    k_lig = float(trow["ligand_heavy_k_kj_mol_nm2"])

    work_root = args.work_root.resolve()
    holo_dir = work_root / "holo_inputs" / code
    if not holo_dir.is_dir():
        holo_dir = work_root / "data" / "holo_inputs" / code
    cryst_ref_path = work_root / "crystal_refs" / f"{code}_crystal_ref.json"
    if not cryst_ref_path.is_file():
        cryst_ref_path = work_root / "data" / "crystal_refs" / f"{code}_crystal_ref.json"

    prmtop = holo_dir / "holo_start.prmtop"
    rst7 = holo_dir / "holo_start_reduced.rst7"
    ref_dry_pdb = holo_dir / "ref_dry_holo.pdb"
    mol2_path = holo_dir / "ligand.mol2"
    prep_rec_path = holo_dir / "prep_receipt.json"

    prm_sha = sha256_file(prmtop)
    rst_sha = sha256_file(rst7)
    if not prm_sha.startswith(trow["start_prmtop_sha256"][:16]) or not rst_sha.startswith(trow["start_rst7_sha256"][:16]):
        raise RuntimeError(f"Starting file SHA-256 mismatch for task {tid} ({code})")

    prep_rec = json.loads(prep_rec_path.read_text(encoding="utf-8"))
    cryst_ref_doc = json.loads(cryst_ref_path.read_text(encoding="utf-8"))
    net_q = read_prmtop_net_charge_e(prmtop)
    prot_audit_ok = int(
        bool(prep_rec.get("ligand_ionisable_audit", {}).get("charge_consistent_with_structure"))
        and isinstance(prep_rec.get("receptor_normalization", {}).get("histidine_templates"), dict)
    )

    run_dir = work_root / "runs" / f"task_{tid:02d}_{code}_{arm}_{seed_label}"
    run_dir.mkdir(parents=True, exist_ok=True)
    prefix = f"{code}_{arm}_{seed_label}"
    rec_path = work_root / "receipts" / f"task_{tid:02d}.result.json"

    from openmm import app  # noqa: PLC0415
    import sire as sr  # noqa: PLC0415

    clean_stale_sire_swap_dirs(run_dir)
    pre_eq_rst7 = run_dir / "pre_equil_reduced.rst7"
    pre_stats = _run_shared_40ps_npt_preequil(
        prmtop_path=prmtop,
        rst7_path=rst7,
        out_rst7_reduced=pre_eq_rst7,
        shared_npt_seed=shared_npt_seed,
        npt_steps=pre_npt_steps,
        platform_name=args.platform,
    )

    equilibrated = sr.load(str(prmtop.resolve()), str(pre_eq_rst7.resolve()))
    in_audit = validate_physical_water_topology(equilibrated, label=f"{prefix} input")
    validate_single_ligand(equilibrated, "LIG")
    in_waters = int(in_audit["water_molecules"])

    raw_dcd = run_dir / f"{prefix}-raw.dcd"
    ghost_txt = run_dir / f"{prefix}-gcmc-ghosts.txt"
    final_xml = run_dir / f"{prefix}-final-state.xml"
    telem_path = run_dir / f"{prefix}_cycle_telemetry.csv"
    series: list[float] = []
    md_wall_s = 0.0
    gcmc_wall_s = 0.0

    if arm == "holo_loch_gcmc":
        gcmc_plat = "opencl" if args.platform == "cpu" else args.platform
        sampler = make_screened_voxel_sampler(
            equilibrated,
            bias_mode="spo_water_dominated",
            attempts=attempts,
            batch_size=50,
            seed=prod_seed,
            log_file=run_dir / f"{prefix}-gcmc.log",
            ghost_file=ghost_txt,
            ligand_resname="LIG",
            reference="resname LIG and not element H",
            platform=gcmc_plat,
            radius=f"{radius_a:g} A",
            excess_chemical_potential="-6.09 kcal/mol",
            standard_volume="30.345 A^3",
            num_ghost_waters=num_ghosts,
            gamma_wat=gamma_wat,
            cone_deg=cone_deg,
            rot_floor_min=0.12,
            enable_v_clash=True,
        )
        gcmc_sys = sampler.system()
        raw_audit = physical_water_audit(gcmc_sys)
        if int(raw_audit["water_molecules"]) != in_waters + num_ghosts:
            raise RuntimeError(f"Ghost water buffer mismatch: {raw_audit['water_molecules']} vs {in_waters + num_ghosts}")
        top_paths = save_system(gcmc_sys, run_dir / f"{prefix}-top")
        top_pdb = Path(top_paths["pdb"])
        topology = app.AmberPrmtopFile(top_paths["prmtop"]).topology

        dynamics = make_dynamics(
            gcmc_sys,
            restraints=None,
            restraint_k_kj_mol_nm2=0.0,
            platform=args.platform,
            precision="mixed",
        )
        context = dynamics.context()
        _, lig_heavy_idx = _add_ca_and_ligand_restraints_wrapper(
            context, topology, k_ca_kj_mol_nm2=k_ca, k_lig_kj_mol_nm2=k_lig
        )
        sampler.bind_dynamics(dynamics)
        randomise_velocities(context, prod_seed)

        water_oxy_idx = np.asarray(getattr(sampler, "_water_indices"), dtype=np.int64)
        dcd_reporter = app.DCDReporter(str(raw_dcd), md_steps, enforcePeriodicBox=True)
        csv_writer = CsvStateWriter(run_dir / f"{prefix}_data_prod.csv", context)
        completed = 0
        integrator = context.getIntegrator()
        try:
            with telem_path.open("w", newline="", encoding="utf-8") as tfh:
                tw = csv.writer(tfh, lineterminator="\n")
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
                    act_mask = np.asarray(sampler.water_state(), dtype=np.int32) != 0
                    post_md_w = _count_sphere_waters_live(context, lig_heavy_idx, water_oxy_idx, act_mask, radius_a)
                    g0 = time.monotonic()
                    sampler.move(context)
                    gcmc_wall_s += time.monotonic() - g0
                    post_w = int(sampler.num_waters())
                    series.append(float(post_w))
                    sampler.write_ghost_residues()
                    tw.writerow([
                        cyc + 1,
                        post_md_w,
                        post_w,
                        int(sampler.num_accepted_moves()),
                        int(sampler.num_insertions()),
                        int(sampler.num_deletions()),
                    ])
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
            label=f"{prefix} handoff",
            num_ghost_waters=num_ghosts,
        )
        save_physical_system(final_sys, run_dir / f"{prefix}-final", expected_water_count=handoff["expected_physical_waters"])
        tot_acc = int(sampler.num_accepted_moves())
        tot_ins = int(sampler.num_insertions())
        tot_del = int(sampler.num_deletions())
        bias_mode_used = "spo_water_dominated"
        del final_sys, context, dynamics, sampler, gcmc_sys, equilibrated
    elif arm == "holo_plain_npt_md":
        top_paths = save_system(equilibrated, run_dir / f"{prefix}-top")
        top_pdb = Path(top_paths["pdb"])
        topology = app.AmberPrmtopFile(top_paths["prmtop"]).topology

        dynamics = make_dynamics(
            equilibrated,
            restraints=None,
            restraint_k_kj_mol_nm2=0.0,
            pressure="1 bar",
            barostat_frequency=25,
            platform=args.platform,
            precision="mixed",
        )
        context = dynamics.context()
        _, lig_heavy_idx = _add_ca_and_ligand_restraints_wrapper(
            context, topology, k_ca_kj_mol_nm2=k_ca, k_lig_kj_mol_nm2=k_lig, barostat_seed=prod_seed + 19
        )
        randomise_velocities(context, prod_seed)

        water_oxy_idx = np.asarray(
            [a.index for r in topology.residues() if r.name.strip() in ("WAT", "HOH") for a in r.atoms() if a.name.startswith("O")],
            dtype=np.int64,
        )
        dcd_reporter = app.DCDReporter(str(raw_dcd), md_steps, enforcePeriodicBox=True)
        csv_writer = CsvStateWriter(run_dir / f"{prefix}_data_prod.csv", context)
        completed = 0
        integrator = context.getIntegrator()
        try:
            with telem_path.open("w", newline="", encoding="utf-8") as tfh, ghost_txt.open("w", encoding="utf-8") as gfh:
                tw = csv.writer(tfh, lineterminator="\n")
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
                    post_w = _count_sphere_waters_live(context, lig_heavy_idx, water_oxy_idx, None, radius_a)
                    series.append(float(post_w))
                    gfh.write("\n")
                    tw.writerow([cyc + 1, post_w, post_w, 0, 0, 0])
        finally:
            csv_writer.close()
            if hasattr(dcd_reporter, "_out") and dcd_reporter._out is not None:
                dcd_reporter._out.close()

        save_openmm_state_xml(context, final_xml)
        handoff = {
            "input_physical_waters": in_waters,
            "buffer_waters": 0,
            "final_state_zero_waters": 0,
            "expected_physical_waters": in_waters,
            "saved_physical_waters": in_waters,
            "zero_interaction_waters": 0,
        }
        tot_acc = 0
        tot_ins = 0
        tot_del = 0
        bias_mode_used = "plain_npt_md"
        del context, dynamics, equilibrated
    else:
        raise ValueError(f"Unsupported arm {arm!r}")

    clean_stale_sire_swap_dirs(run_dir)
    gc.collect()

    eq_stats = detect_chodera_equilibration(series)
    xml_ok, box_ok = _verify_final_xml(final_xml)
    clust_metrics = align_and_cluster_pocket_waters(
        raw_dcd=raw_dcd,
        top_pdb=top_pdb,
        ghost_txt=ghost_txt,
        ref_dry_pdb=ref_dry_pdb,
        cryst_ref_doc=cryst_ref_doc,
        mol2_path=mol2_path,
        t0_raw=int(eq_stats["t0_cycle"]),
        expected_cycles=cycles,
        radius_a=radius_a,
        out_sites_csv=run_dir / f"{prefix}_sites.csv",
        out_sites_pdb=run_dir / f"{prefix}_sites.pdb",
    )

    wall_s = max(0.001, time.monotonic() - t_wall0)
    tot_attempts = int(cycles * attempts)
    payload: dict[str, Any] = {
        "status": "completed",
        "arm": arm,
        "task_id": tid,
        "pack_id": int(trow["pack_id"]),
        "receptor": code,
        "seed_idx": int(trow["seed_idx"]),
        "seed_label": seed_label,
        "shared_npt_seed": shared_npt_seed,
        "prod_seed": prod_seed,
        "host": args.host_override or os.uname().nodename,
        "slurm_job_id": args.job_override or os.environ.get("SLURM_JOB_ID", ""),
        "k_packed_workers": int(args.k_packed),
        "cpus_requested_for_pack": int(args.cpus_requested),
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        "start_prmtop_sha256": prm_sha,
        "start_rst7_sha256": rst_sha,
        "net_charge_e": net_q,
        "protonation_audit_ok": prot_audit_ok,
        "ligand_charge_e": int(prep_rec["ligand_charge_e"]),
        "histidine_templates": prep_rec["receptor_normalization"]["histidine_templates"],
        "sphere_radius_A": radius_a,
        "backbone_k_kj_mol_nm2": k_ca,
        "ligand_heavy_k_kj_mol_nm2": k_lig,
        "bias_mode": bias_mode_used,
        "gamma_wat": gamma_wat,
        "cone_deg": cone_deg,
        "delete_initial_waters": False,
        "expected_cycles": cycles,
        "completed_cycles": cycles,
        "md_steps_per_cycle": md_steps,
        "attempts_per_cycle": attempts,
        "total_attempts": tot_attempts,
        "accepted_moves": tot_acc,
        "accepted_insertions": tot_ins,
        "accepted_deletions": tot_del,
        "acceptance_pct": round(100.0 * float(tot_acc) / max(1, tot_attempts), 6) if tot_attempts > 0 else 0.0,
        "zero_interaction_waters": int(handoff["zero_interaction_waters"]),
        "expected_physical_waters": int(handoff["expected_physical_waters"]),
        "saved_physical_waters": int(handoff["saved_physical_waters"]),
        "box_vectors_present_ok": box_ok,
        "final_state_xml_ok": xml_ok,
        **pre_stats,
        "equilibration": eq_stats,
        **clust_metrics,
        "md_wall_seconds": round(md_wall_s, 3),
        "gcmc_wall_seconds": round(gcmc_wall_s, 3),
        "wall_seconds": round(wall_s, 3),
        "gres_gpu": 1,
        "packed_gpu_hours": round((wall_s / 3600.0) / float(args.k_packed), 6),
    }
    rec_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = rec_path.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    tmp_p.replace(rec_path)
    return 0


def _add_ca_and_ligand_restraints_wrapper(
    context: Any,
    topology: Any,
    *,
    k_ca_kj_mol_nm2: float,
    k_lig_kj_mol_nm2: float,
    barostat_seed: int | None = None,
) -> tuple[list[int], list[int]]:
    return _add_ca_and_lig_heavy_restraints(
        context,
        topology,
        k_ca_kj_mol_nm2=k_ca_kj_mol_nm2,
        k_lig_kj_mol_nm2=k_lig_kj_mol_nm2,
        barostat_seed=barostat_seed,
    )


if __name__ == "__main__":
    raise SystemExit(main())
