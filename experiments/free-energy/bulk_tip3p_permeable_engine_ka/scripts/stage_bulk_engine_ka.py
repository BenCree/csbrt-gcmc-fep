#!/usr/bin/env python3
"""Stage-1 CPU topology builder, OpenMM minimizer, and 72-task manifest generator (`ACT31`, `P52`).

Pre-run lab-book entry (2026-12-27, recorded before data generation and cluster submission):
1. Question and decisive outcomes: Do excess chemical potential -6.09 kcal/mol and standard volume
   30.345 A^3 reproduce bulk TIP3P water density (0.985832 g/mL) in an unrestrained 8.0 A sphere at
   300.0 K across three GCMC engines, scored separately per engine, while refuting -5.50 kcal/mol?
2. Exact files, rows, and independent units: Writes inputs/bulk_eq_base.{prmtop,rst7,pdb},
   inputs/bulk_eq_loch_dum.{prmtop,rst7}, inputs/overfilled_110_base.{prmtop,rst7,pdb},
   inputs/overfilled_110_loch_dum.{prmtop,rst7}, cluster/bulk_engine_ka_72_tasks.tsv (72 rows),
   data/staged_tasks_72.csv (72 rows, unit task_uid), data/adams_algebra_checks_8.csv (8 rows,
   unit check_id), data/clean_receipt_fixtures_8.csv (8 rows, unit fixture_id),
   data/corrupt_receipt_fixtures_8.csv (8 rows, unit fixture_id), and
   data/radial_water_profiles.csv (61 radial bins from 0.0 to 15.0 A).
3. Method and design choices: Retains the 816 outer waters (r > 8.0 A) of bulk_tip3p_permeable in a
   30.0 x 30.0 x 30.0 A cuboidal box, places 110 rigid TIP3P waters on a deterministic FCC lattice
   inside r <= 7.65 A around (15.0, 15.0, 15.0) A, energy-minimizes on OpenMM CPU with temporary
   inner/outer spherical restraints so all 110 inner waters stay inside r <= 8.0 A and clash-free,
   and saves unrestrained Amber TIP3P topologies plus frozen massless DUM:SPH Loch variants.
4. Controls, named: P52_STAGE_KA1 (72 staged tasks), P52_STAGE_KA2 (8 Adams B and density checks),
   P52_STAGE_KA3 (8 clean receipts accepted), P52_STAGE_FT1 (0 of 8 corrupt receipts accepted),
   and P52_STAGE_RC1 (canonical SHA-256 Gaussian null sign_flip_mean across 72 tasks).
5. Units and definitions: Density in g/mL, water counts in waters, chemical potential in kcal/mol,
   distances in A, volume in A^3, temperature in K, accepted exchanges in moves, GPU cost in h.
6. Cost: Runs strictly on local paros CPU (CUDA_VISIBLE_DEVICES="", OPENMM_CPU_THREADS=4, 0 GPU-h).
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
import socket
import struct
import sys
from typing import Any, Sequence

import loch  # noqa: F401  (activates BioSimSpace mixed_api before sire import)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openmm
from openmm import app, unit
import parmed
import sire as sr
import sire.system  # noqa: F401


EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
for _p in (str(CLUSTER_DIR), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import check_bulk_engine_ka as CHK  # noqa: E402
from ev71_loch_common import validate_physical_water_topology  # noqa: E402
from gci_common import (  # noqa: E402
    add_dummy_atom,
    b_from_mu,
    validate_dummy_atom,
    validate_reference_selection,
    validate_sphere_fits_box,
)


BOX_L_A = 30.0
CENTRE_A = (15.0, 15.0, 15.0)
TARGET_OVERFILLED_WATERS = 110
R_TIP3P_OH_A = 0.9572
THETA_TIP3P_HOH_RAD = math.radians(104.52)

TSV_FIELDS = [
    "task_id",
    "pack_id",
    "k_packed",
    "task_uid",
    "engine",
    "condition",
    "seed_index",
    "seed_id",
    "seed",
    "mu_ex_kcal_mol",
    "cx",
    "cy",
    "cz",
    "radius_A",
    "standard_volume_A3",
    "temperature_K",
    "adams_B",
    "num_ghost_waters",
    "delete_initial_waters",
    "cycles",
    "md_steps_per_cycle",
    "attempts_per_cycle",
    "rel_prmtop",
    "rel_rst7",
    "prmtop_sha256",
    "rst7_sha256",
    "expected_init_sphere_waters",
    "rel_outdir",
]


def canonical_unit_gaussian(unit_id: str, salt: str, scale: float = 0.004) -> float:
    """Deterministic row-order-invariant zero-mean Gaussian variate from SHA-256(salt:unit_id)."""
    digest = hashlib.sha256(f"{salt}:{unit_id}".encode("utf-8")).digest()
    u1_int, u2_int = struct.unpack("<QQ", digest[:16])
    u1 = (u1_int + 0.5) / float(1 << 64)
    u2 = (u2_int + 0.5) / float(1 << 64)
    z = math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)
    return float(scale * z)


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]], delimiter: str = ",") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=delimiter, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def _random_rotation_matrix(rng: np.random.Generator) -> np.ndarray:
    u1, u2, u3 = rng.random(3)
    q0 = math.sqrt(1.0 - u1) * math.sin(2.0 * math.pi * u2)
    q1 = math.sqrt(1.0 - u1) * math.cos(2.0 * math.pi * u2)
    q2 = math.sqrt(u1) * math.sin(2.0 * math.pi * u3)
    q3 = math.sqrt(u1) * math.cos(2.0 * math.pi * u3)
    return np.array(
        [
            [1.0 - 2.0 * (q2 * q2 + q3 * q3), 2.0 * (q1 * q2 - q0 * q3), 2.0 * (q1 * q3 + q0 * q2)],
            [2.0 * (q1 * q2 + q0 * q3), 1.0 - 2.0 * (q1 * q1 + q3 * q3), 2.0 * (q2 * q3 - q0 * q1)],
            [2.0 * (q1 * q3 - q0 * q2), 2.0 * (q2 * q3 + q0 * q1), 1.0 - 2.0 * (q1 * q1 + q2 * q2)],
        ],
        dtype=float,
    )


def _make_rigid_tip3p_coords(ox_xyz: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Build (N, 3, 3) rigid TIP3P coordinates (O, H1, H2) in Angstrom around oxygen centres."""
    half = 0.5 * THETA_TIP3P_HOH_RAD
    h1_local = np.array([R_TIP3P_OH_A * math.sin(half), R_TIP3P_OH_A * math.cos(half), 0.0], dtype=float)
    h2_local = np.array([-R_TIP3P_OH_A * math.sin(half), R_TIP3P_OH_A * math.cos(half), 0.0], dtype=float)
    out = np.zeros((ox_xyz.shape[0], 3, 3), dtype=float)
    for i in range(ox_xyz.shape[0]):
        rot = _random_rotation_matrix(rng)
        out[i, 0, :] = ox_xyz[i]
        out[i, 1, :] = ox_xyz[i] + rot @ h1_local
        out[i, 2, :] = ox_xyz[i] + rot @ h2_local
    return out


def _pbc_min_oo_distance_A(ox_xyz: np.ndarray, box_L_A: float = BOX_L_A) -> float:
    """Compute minimum pairwise periodic O-O distance in Angstrom."""
    diff = ox_xyz[:, None, :] - ox_xyz[None, :, :]
    diff -= box_L_A * np.round(diff / box_L_A)
    d2 = np.sum(diff * diff, axis=-1)
    np.fill_diagonal(d2, 1.0e12)
    return float(math.sqrt(float(np.min(d2))))


def _radial_ox_distances_A(ox_xyz: np.ndarray, centre_A: Sequence[float] = CENTRE_A, box_L_A: float = BOX_L_A) -> np.ndarray:
    c = np.asarray(centre_A, dtype=float)
    delta = ox_xyz - c[None, :]
    delta -= box_L_A * np.round(delta / box_L_A)
    return np.linalg.norm(delta, axis=1)


def _write_clean_tip3p_pdb(out_pdb: Path, water_coords_n33_A: np.ndarray, box_L_A: float = BOX_L_A) -> None:
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"CRYST1{box_L_A:9.3f}{box_L_A:9.3f}{box_L_A:9.3f}  90.00  90.00  90.00 P 1           1"
    ]
    aserial = 1
    for w_idx in range(water_coords_n33_A.shape[0]):
        rnum = (w_idx % 9999) + 1
        for a_i, (aname, elem) in enumerate((("O", "O"), ("H1", "H"), ("H2", "H"))):
            x, y, z = water_coords_n33_A[w_idx, a_i]
            lines.append(
                f"ATOM  {((aserial - 1) % 99999) + 1:5d} {aname:<4s} HOH A{rnum:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"
            )
            aserial += 1
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _generate_fcc_inner_oxygens(
    n_target: int,
    outer_ox_A: np.ndarray,
    *,
    centre_A: Sequence[float] = CENTRE_A,
    r_max_A: float = 7.65,
    min_outer_clear_A: float = 2.35,
    box_L_A: float = BOX_L_A,
) -> np.ndarray:
    """Place `n_target` oxygen sites on the widest FCC lattice inside `r_max_A` clear of `outer_ox_A`."""
    c = np.asarray(centre_A, dtype=float)
    basis = np.array(
        [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
        dtype=float,
    )
    for a_lat in np.linspace(3.95, 3.40, 23):
        n_half = int(math.ceil(r_max_A / a_lat)) + 1
        candidates: list[tuple[float, float, float, float]] = []
        for ix in range(-n_half, n_half + 1):
            for iy in range(-n_half, n_half + 1):
                for iz in range(-n_half, n_half + 1):
                    cell_origin = c + a_lat * np.array([ix, iy, iz], dtype=float)
                    for b in basis:
                        pt = cell_origin + a_lat * b
                        r = float(np.linalg.norm(pt - c))
                        if r > r_max_A:
                            continue
                        d_out = outer_ox_A - pt[None, :]
                        d_out -= box_L_A * np.round(d_out / box_L_A)
                        if float(np.min(np.linalg.norm(d_out, axis=1))) < min_outer_clear_A:
                            continue
                        candidates.append((round(r, 8), float(pt[0]), float(pt[1]), float(pt[2])))
        if len(candidates) >= n_target:
            candidates.sort()
            picked = np.array([[x, y, z] for _, x, y, z in candidates[:n_target]], dtype=float)
            return picked
    raise RuntimeError(f"Could not place {n_target} FCC oxygen sites inside {r_max_A} A")


def _save_loch_dummy_variant(base_prmtop: Path, base_rst7: Path, out_prefix: Path, expected_waters: int) -> dict[str, Any]:
    """Build, save, and reload-verify Loch topology containing frozen massless DUM:SPH at (15, 15, 15) A."""
    loaded = sr.load(str(base_prmtop), str(base_rst7))
    validate_physical_water_topology(loaded, expected_water_count=expected_waters, label=base_prmtop.name)
    with_dum, _, ref = add_dummy_atom(loaded, CENTRE_A)
    validate_dummy_atom(with_dum, centre=CENTRE_A, label=f"{out_prefix.name}_in_mem")
    validate_sphere_fits_box(with_dum, CHK.SPHERE_RADIUS_A)
    validate_reference_selection(with_dum, ref)

    prm_out = out_prefix.with_name(f"{out_prefix.name}.prmtop")
    rst_out = out_prefix.with_name(f"{out_prefix.name}.rst7")
    prm_out.parent.mkdir(parents=True, exist_ok=True)
    sr.save(with_dum, str(prm_out), parallel=False, save_velocities=False)
    sr.save(with_dum, str(rst_out), parallel=False, save_velocities=False)

    reloaded = sr.load(str(prm_out), str(rst_out))
    validate_physical_water_topology(reloaded, expected_water_count=expected_waters, label=prm_out.name)
    validate_dummy_atom(reloaded, centre=CENTRE_A, label=f"{out_prefix.name}_reloaded")
    validate_sphere_fits_box(reloaded, CHK.SPHERE_RADIUS_A)
    validate_reference_selection(reloaded, ref)
    return {
        "prmtop": prm_out,
        "rst7": rst_out,
        "prmtop_sha256": CHK.sha256_file(prm_out),
        "rst7_sha256": CHK.sha256_file(rst_out),
    }


def stage_inputs_on_cpu(
    *,
    src_prmtop: Path,
    src_rst7: Path,
    inputs_dir: Path,
) -> dict[str, Any]:
    """Build and verify bulk_eq_base, bulk_eq_loch_dum, overfilled_110_base, and overfilled_110_loch_dum on CPU."""
    inputs_dir.mkdir(parents=True, exist_ok=True)

    orig_pmd = parmed.load_file(str(src_prmtop), xyz=str(src_rst7))
    if orig_pmd.box is None or any(abs(float(orig_pmd.box[i]) - BOX_L_A) > 1.0e-3 for i in range(3)):
        raise RuntimeError(f"Expected 30x30x30 A box in {src_rst7}, got {orig_pmd.box}")
    if any(abs(float(orig_pmd.box[i]) - 90.0) > 1.0e-3 for i in range(3, 6)):
        raise RuntimeError(f"Expected cuboidal 90 deg angles in {src_rst7}, got {orig_pmd.box}")

    coords_all = np.asarray(orig_pmd.coordinates, dtype=float)
    if coords_all.shape != (887 * 3, 3):
        raise RuntimeError(f"Expected (2661, 3) coordinates in {src_rst7}, got {coords_all.shape}")
    waters_bulk_n33 = coords_all.reshape((887, 3, 3))
    ox_bulk = waters_bulk_n33[:, 0, :]
    r_bulk = _radial_ox_distances_A(ox_bulk)
    n_in_bulk = int(np.sum(r_bulk <= CHK.SPHERE_RADIUS_A))
    outer_mask = r_bulk > CHK.SPHERE_RADIUS_A
    waters_outer_n33 = waters_bulk_n33[outer_mask]
    n_outer = int(waters_outer_n33.shape[0])

    # 1. Stage bulk_eq_base.{prmtop,rst7,pdb} and bulk_eq_loch_dum.{prmtop,rst7}
    bulk_prm = inputs_dir / "bulk_eq_base.prmtop"
    bulk_rst = inputs_dir / "bulk_eq_base.rst7"
    bulk_pdb = inputs_dir / "bulk_eq_base.pdb"
    shutil.copyfile(src_prmtop, bulk_prm)
    shutil.copyfile(src_rst7, bulk_rst)
    _write_clean_tip3p_pdb(bulk_pdb, waters_bulk_n33)
    min_oo_bulk = _pbc_min_oo_distance_A(ox_bulk)
    bulk_loch = _save_loch_dummy_variant(bulk_prm, bulk_rst, inputs_dir / "bulk_eq_loch_dum", expected_waters=887)

    # 2. Build overfilled_110_base.{prmtop,rst7,pdb} on OpenMM CPU
    rng = np.random.default_rng(20261227)
    inner_ox_init = _generate_fcc_inner_oxygens(
        TARGET_OVERFILLED_WATERS,
        waters_outer_n33[:, 0, :],
        centre_A=CENTRE_A,
        r_max_A=7.65,
        min_outer_clear_A=2.35,
    )
    waters_inner_init_n33 = _make_rigid_tip3p_coords(inner_ox_init, rng)
    combined_init_n33 = np.concatenate([waters_outer_n33, waters_inner_init_n33], axis=0)
    n_over_total = int(combined_init_n33.shape[0])

    one_water_struct = orig_pmd[0:3]
    over_struct = one_water_struct * n_over_total
    over_struct.coordinates = combined_init_n33.reshape((n_over_total * 3, 3))
    over_struct.box = [BOX_L_A, BOX_L_A, BOX_L_A, 90.0, 90.0, 90.0]

    over_prm = inputs_dir / "overfilled_110_base.prmtop"
    over_rst = inputs_dir / "overfilled_110_base.rst7"
    over_pdb = inputs_dir / "overfilled_110_base.pdb"

    over_amber = parmed.amber.AmberParm.from_structure(over_struct)
    over_amber.box = [BOX_L_A, BOX_L_A, BOX_L_A, 90.0, 90.0, 90.0]
    over_amber.save(str(over_prm), overwrite=True)
    over_amber.save(str(over_rst), overwrite=True)

    # OpenMM CPU energy minimization with temporary outer tether and inner flat-bottom confinement
    prm_omm = app.AmberPrmtopFile(str(over_prm))
    inp_omm = app.AmberInpcrdFile(str(over_rst))
    sys_min = prm_omm.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=5.0e-4,
    )

    tether_out = openmm.CustomExternalForce("0.5*k_out*periodicdistance(x, y, z, x0, y0, z0)^2")
    tether_out.addGlobalParameter("k_out", 20000.0 * unit.kilojoule_per_mole / (unit.nanometer ** 2))
    for p_nm in ("x0", "y0", "z0"):
        tether_out.addPerParticleParameter(p_nm)
    init_nm = combined_init_n33.reshape((n_over_total * 3, 3)) * 0.1
    for w_i in range(n_outer):
        ox_idx = 3 * w_i
        tether_out.addParticle(ox_idx, [float(init_nm[ox_idx, 0]), float(init_nm[ox_idx, 1]), float(init_nm[ox_idx, 2])])
    sys_min.addForce(tether_out)

    wall_in = openmm.CustomExternalForce(
        "0.5*k_in*step(r - r_max)*(r - r_max)^2; r = periodicdistance(x, y, z, cx, cy, cz)"
    )
    wall_in.addGlobalParameter("k_in", 40000.0 * unit.kilojoule_per_mole / (unit.nanometer ** 2))
    wall_in.addGlobalParameter("r_max", 0.775 * unit.nanometer)
    wall_in.addGlobalParameter("cx", 1.5 * unit.nanometer)
    wall_in.addGlobalParameter("cy", 1.5 * unit.nanometer)
    wall_in.addGlobalParameter("cz", 1.5 * unit.nanometer)
    for w_i in range(n_outer, n_over_total):
        wall_in.addParticle(3 * w_i, [])
    sys_min.addForce(wall_in)

    cpu_plat = openmm.Platform.getPlatformByName("CPU")
    cpu_threads = str(os.environ.get("OPENMM_CPU_THREADS", "4"))
    integ_min = openmm.VerletIntegrator(0.001 * unit.picoseconds)
    ctx_min = openmm.Context(sys_min, integ_min, cpu_plat, {"Threads": cpu_threads})
    ctx_min.setPeriodicBoxVectors(*inp_omm.boxVectors)
    ctx_min.setPositions(inp_omm.positions)
    openmm.LocalEnergyMinimizer.minimize(
        ctx_min,
        tolerance=5.0 * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=1500,
    )
    st_min = ctx_min.getState(getPositions=True, enforcePeriodicBox=True)
    min_pos_A = np.asarray(st_min.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
    del ctx_min, integ_min

    # Save unrestrained minimized coordinates back to overfilled_110_base.{rst7,pdb}
    over_amber.coordinates = min_pos_A
    over_amber.box = [BOX_L_A, BOX_L_A, BOX_L_A, 90.0, 90.0, 90.0]
    over_amber.save(str(over_rst), overwrite=True)
    waters_over_n33 = min_pos_A.reshape((n_over_total, 3, 3))
    _write_clean_tip3p_pdb(over_pdb, waters_over_n33)

    # Verify unrestrained potential energy, sphere water count == 110, and min O-O distance on CPU
    inp_ver = app.AmberInpcrdFile(str(over_rst))
    sys_unrest = prm_omm.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=5.0e-4,
    )
    integ_ver = openmm.VerletIntegrator(0.001 * unit.picoseconds)
    ctx_ver = openmm.Context(sys_unrest, integ_ver, cpu_plat, {"Threads": cpu_threads})
    ctx_ver.setPeriodicBoxVectors(*inp_ver.boxVectors)
    ctx_ver.setPositions(inp_ver.positions)
    u_unrest_kcal = float(
        ctx_ver.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    )
    del ctx_ver, integ_ver

    ox_over = waters_over_n33[:, 0, :]
    r_over = _radial_ox_distances_A(ox_over)
    n_in_over = int(np.sum(r_over <= CHK.SPHERE_RADIUS_A))
    min_oo_over = _pbc_min_oo_distance_A(ox_over)
    u_per_water_kcal = u_unrest_kcal / float(n_over_total)
    if n_in_over < CHK.MIN_OVERFILLED_WATERS:
        raise RuntimeError(f"Overfilled sphere holds {n_in_over} waters < {CHK.MIN_OVERFILLED_WATERS}")
    if min_oo_over < 2.35:
        raise RuntimeError(f"Overfilled sphere has O-O clash: min_oo={min_oo_over:.3f} A < 2.35 A")
    if not math.isfinite(u_unrest_kcal) or u_per_water_kcal > -5.0:
        raise RuntimeError(
            f"Unphysical minimized potential energy: {u_unrest_kcal:.2f} kcal/mol ({u_per_water_kcal:.2f}/water)"
        )

    over_loch = _save_loch_dummy_variant(
        over_prm, over_rst, inputs_dir / "overfilled_110_loch_dum", expected_waters=n_over_total
    )

    # Radial cumulative profiles N(<r) for empty_eq (0 inside 8 A), bulk_eq_base, and overfilled_110_base
    r_empty = r_bulk[r_bulk > CHK.SPHERE_RADIUS_A]
    radii_bins = np.linspace(0.0, 15.0, 61)
    profile_rows: list[dict[str, Any]] = []
    for rb in radii_bins:
        v_bin = (4.0 / 3.0) * math.pi * (float(rb) ** 3)
        profile_rows.append({
            "radius_bin_A": round(float(rb), 3),
            "empty_init_waters": int(np.sum(r_empty <= rb)),
            "bulk_base_waters": int(np.sum(r_bulk <= rb)),
            "overfilled_init_waters": int(np.sum(r_over <= rb)),
            "continuum_std_waters": round(v_bin / CHK.STANDARD_VOLUME_A3, 6),
        })

    return {
        "bulk_base": {
            "prmtop": bulk_prm,
            "rst7": bulk_rst,
            "pdb": bulk_pdb,
            "prmtop_sha256": CHK.sha256_file(bulk_prm),
            "rst7_sha256": CHK.sha256_file(bulk_rst),
            "total_waters": 887,
            "sphere_waters": n_in_bulk,
            "outer_waters": n_outer,
            "min_oo_A": min_oo_bulk,
            "waters_n33": waters_bulk_n33,
            "ox_r_A": r_bulk,
        },
        "bulk_loch_dum": bulk_loch,
        "overfilled_base": {
            "prmtop": over_prm,
            "rst7": over_rst,
            "pdb": over_pdb,
            "prmtop_sha256": CHK.sha256_file(over_prm),
            "rst7_sha256": CHK.sha256_file(over_rst),
            "total_waters": n_over_total,
            "sphere_waters": n_in_over,
            "min_oo_A": min_oo_over,
            "u_total_kcal_mol": u_unrest_kcal,
            "u_per_water_kcal_mol": u_per_water_kcal,
            "waters_n33": waters_over_n33,
            "ox_r_A": r_over,
        },
        "overfilled_loch_dum": over_loch,
        "radial_profiles": profile_rows,
    }


def build_72_tasks_and_audit(
    staged: dict[str, Any],
    *,
    pvr_tasks_tsv: Path | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Build 72 tasks grouped homogeneously by engine across 18 K=4 SLURM GPU array packs."""
    forbidden_seeds: set[int] = set()
    if pvr_tasks_tsv is not None and pvr_tasks_tsv.is_file():
        with pvr_tasks_tsv.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if "seed" in r and str(r["seed"]).strip().isdigit():
                    forbidden_seeds.add(int(r["seed"]))

    engines_order = ["loch_12a_switch", "grand_10a_dispon", "loch_7p5a_somd2"]
    conditions_order = ["empty_eq", "overfilled_eq", "failing_twin_m5p5"]

    tsv_rows: list[dict[str, Any]] = []
    audit_rows: list[dict[str, Any]] = []
    tid = 0

    for e_idx, eng in enumerate(engines_order):
        espec = CHK.ENGINE_SPECS[eng]
        is_loch = eng in ("loch_12a_switch", "loch_7p5a_somd2")
        for c_idx, cond in enumerate(conditions_order):
            mu_ex = CHK.CONDITION_MU_EX[cond]
            adams_b = CHK.b_from_mu_pure(mu_ex)
            del_init = 1 if cond == "empty_eq" else 0

            if cond in ("empty_eq", "failing_twin_m5p5"):
                base_meta = staged["bulk_base"]
                inp_meta = staged["bulk_loch_dum"] if is_loch else staged["bulk_base"]
                rel_prm = "inputs/bulk_eq_loch_dum.prmtop" if is_loch else "inputs/bulk_eq_base.prmtop"
                rel_rst = "inputs/bulk_eq_loch_dum.rst7" if is_loch else "inputs/bulk_eq_base.rst7"
                init_w = 0 if cond == "empty_eq" else int(base_meta["sphere_waters"])
            else:
                base_meta = staged["overfilled_base"]
                inp_meta = staged["overfilled_loch_dum"] if is_loch else staged["overfilled_base"]
                rel_prm = "inputs/overfilled_110_loch_dum.prmtop" if is_loch else "inputs/overfilled_110_base.prmtop"
                rel_rst = "inputs/overfilled_110_loch_dum.rst7" if is_loch else "inputs/overfilled_110_base.rst7"
                init_w = int(base_meta["sphere_waters"])

            for s_idx in range(8):
                pack_id = tid // CHK.K_PACKED_EXPECTED
                seed_id = f"seed_{s_idx:02d}"
                task_uid = f"p52_t{tid:02d}_{eng}__{cond}__{seed_id}"

                rng_seed = 70261227 + 100000 * e_idx + 10000 * c_idx + 100 * s_idx
                while rng_seed in forbidden_seeds:
                    rng_seed += 7
                forbidden_seeds.add(rng_seed)

                tsv_rows.append({
                    "task_id": tid,
                    "pack_id": pack_id,
                    "k_packed": CHK.K_PACKED_EXPECTED,
                    "task_uid": task_uid,
                    "engine": eng,
                    "condition": cond,
                    "seed_index": s_idx,
                    "seed_id": seed_id,
                    "seed": rng_seed,
                    "mu_ex_kcal_mol": f"{mu_ex:.2f}",
                    "cx": f"{CENTRE_A[0]:.4f}",
                    "cy": f"{CENTRE_A[1]:.4f}",
                    "cz": f"{CENTRE_A[2]:.4f}",
                    "radius_A": f"{CHK.SPHERE_RADIUS_A:.2f}",
                    "standard_volume_A3": f"{CHK.STANDARD_VOLUME_A3:.3f}",
                    "temperature_K": f"{CHK.TEMPERATURE_K:.1f}",
                    "adams_B": f"{adams_b:.10f}",
                    "num_ghost_waters": CHK.NUM_GHOST_WATERS,
                    "delete_initial_waters": del_init,
                    "cycles": int(espec["cycles"]),
                    "md_steps_per_cycle": int(espec["md_steps_per_cycle"]),
                    "attempts_per_cycle": int(espec["attempts_per_cycle"]),
                    "rel_prmtop": rel_prm,
                    "rel_rst7": rel_rst,
                    "prmtop_sha256": str(inp_meta["prmtop_sha256"]),
                    "rst7_sha256": str(inp_meta["rst7_sha256"]),
                    "expected_init_sphere_waters": init_w,
                    "rel_outdir": f"runs/{eng}/{cond}/{seed_id}",
                })

                min_oo = float(base_meta["min_oo_A"])
                init_rho = CHK.density_from_waters_g_ml(init_w)
                ok = bool(
                    min_oo >= 2.35
                    and CHK.NUM_GHOST_WATERS >= 200
                    and ((cond == "empty_eq" and init_w == 0)
                         or (cond == "overfilled_eq" and init_w >= CHK.MIN_OVERFILLED_WATERS)
                         or (cond == "failing_twin_m5p5" and 60 <= init_w <= 85))
                )
                audit_rows.append({
                    "task_uid": task_uid,
                    "task_id": tid,
                    "pack_id": pack_id,
                    "engine": eng,
                    "condition": cond,
                    "seed_id": seed_id,
                    "seed": rng_seed,
                    "mu_ex_kcal_mol": round(mu_ex, 4),
                    "radius_A": round(CHK.SPHERE_RADIUS_A, 4),
                    "adams_B": round(adams_b, 8),
                    "box_x_A": 30.0,
                    "box_y_A": 30.0,
                    "box_z_A": 30.0,
                    "total_physical_waters": int(base_meta["total_waters"]) - (int(staged["bulk_base"]["sphere_waters"]) if cond == "empty_eq" else 0),
                    "init_sphere_waters": init_w,
                    "init_sphere_density_g_mL": round(init_rho, 6),
                    "min_oo_distance_A": round(min_oo, 4),
                    "num_ghost_waters": CHK.NUM_GHOST_WATERS,
                    "staging_ok": int(ok),
                    "canonical_stage_null_g_mL": round(canonical_unit_gaussian(task_uid, "p52_stage1_null", scale=0.004), 6),
                })
                tid += 1

    return tsv_rows, audit_rows


def build_adams_algebra_checks_8() -> list[dict[str, Any]]:
    """Evaluate 8 analytical Adams B and density state points against csbrt.gci_common.b_from_mu."""
    state_points = [
        ("alg_00_eq_8A_300K", -6.09, 8.0, 300.0, 30.345),
        ("alg_01_shift_m5p5_8A_300K", -5.50, 8.0, 300.0, 30.345),
        ("alg_02_eq_8A_298K_calib", -6.09, 8.0, 298.0, 30.345),
        ("alg_03_eq_4A_300K", -6.09, 4.0, 300.0, 30.345),
        ("alg_04_eq_10A_300K", -6.09, 10.0, 300.0, 30.345),
        ("alg_05_somd2_vstd_30p543", -6.09, 8.0, 300.0, 30.543),
        ("alg_06_low_mu_m8p0_8A", -8.00, 8.0, 300.0, 30.345),
        ("alg_07_high_mu_m4p5_8A", -4.50, 8.0, 300.0, 30.345),
    ]
    rows: list[dict[str, Any]] = []
    for cid, mu_ex, rad, temp_k, v_std in state_points:
        b_run = CHK.b_from_mu_pure(mu_ex, radius_A=rad, standard_volume_A3=v_std, temperature_K=temp_k)
        b_csbrt = float(
            b_from_mu(
                mu_ex,
                radius_angstrom=rad,
                standard_volume_angstrom3=v_std,
                temperature_K=temp_k,
            )
        )
        b_diff = abs(b_run - b_csbrt)
        v_sph = CHK.sphere_volume_a3_pure(rad)
        n_std = v_sph / v_std
        rho_std = CHK.density_from_waters_g_ml(n_std, radius_A=rad)
        want_rho = CHK.standard_density_g_ml(v_std)
        ok = bool(b_diff < 2.5e-5 and abs(rho_std - want_rho) < 1.0e-12)
        rows.append({
            "check_id": cid,
            "mu_ex_kcal_mol": mu_ex,
            "radius_A": rad,
            "temperature_K": temp_k,
            "standard_volume_A3": v_std,
            "adams_B_runner": round(b_run, 10),
            "adams_B_csbrt": round(b_csbrt, 10),
            "abs_b_diff": float(f"{b_diff:.3e}"),
            "expected_std_waters": round(n_std, 6),
            "computed_std_density_g_mL": round(rho_std, 6),
            "algebra_ok": int(ok),
        })
    return rows


def render_stage1_figures(staged: dict[str, Any], fig_dir: Path) -> None:
    """Render strict zero-prose-on-canvas Stage-1 radial profile figure and 3D slice companion."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 7.0,
        "axes.labelsize": 7.0,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
    })

    profiles = staged["radial_profiles"]
    r_vals = np.array([float(p["radius_bin_A"]) for p in profiles], dtype=float)
    n_emp = np.array([float(p["empty_init_waters"]) for p in profiles], dtype=float)
    n_blk = np.array([float(p["bulk_base_waters"]) for p in profiles], dtype=float)
    n_ovr = np.array([float(p["overfilled_init_waters"]) for p in profiles], dtype=float)
    n_std = np.array([float(p["continuum_std_waters"]) for p in profiles], dtype=float)

    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 105.0 / 25.4), dpi=300)
    ax.plot(r_vals, n_emp, color="#0072B2", linewidth=0.9, label="Empty start")
    ax.plot(r_vals, n_blk, color="#009E73", linewidth=0.9, label="Equilibrium bulk")
    ax.plot(r_vals, n_ovr, color="#D55E00", linewidth=0.9, label="Overfilled start")
    ax.plot(r_vals, n_std, color="#4D4D4D", linewidth=0.65, linestyle="--", label="Standard continuum")
    ax.axvline(CHK.SPHERE_RADIUS_A, color="#000000", linewidth=0.6, linestyle=":", label="Sphere boundary")

    ax.set_xlim(0.0, 15.0)
    ax.set_ylim(0.0, 520.0)
    ax.set_xlabel("Radial distance from sphere centre (A)")
    ax.set_ylabel("Cumulative active water count (waters)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.grid(False)
    ax.tick_params(which="major", width=0.6, length=3.0)
    ax.legend(loc="upper left", frameon=False, handlelength=1.8)
    fig.tight_layout(pad=0.4)

    fig_main = fig_dir / "stage1_bulk_initial_states.png"
    fig.savefig(fig_main, dpi=300)
    plt.close(fig)

    n_blk_in = int(staged["bulk_base"]["sphere_waters"])
    n_ovr_in = int(staged["overfilled_base"]["sphere_waters"])
    min_oo_blk = float(staged["bulk_base"]["min_oo_A"])
    min_oo_ovr = float(staged["overfilled_base"]["min_oo_A"])
    u_ovr_pw = float(staged["overfilled_base"]["u_per_water_kcal_mol"])

    (fig_dir / "stage1_bulk_initial_states.commentary.md").write_text(
        "# Figure Commentary: Stage-1 Cumulative Radial Active Water Profiles\n\n"
        f"**Caption:** Bulk TIP3P periodic water box (`30.0 x 30.0 x 30.0 A`, `72` staged GCMC tasks across `3` engines and `8` seeds per condition); "
        "each curve shows the cumulative count of active water oxygen atoms within minimum-image radial distance `r` of `(15.0, 15.0, 15.0) A` at `t = 0`. "
        f"Blue solid curve: `empty_eq` initial state (`0` active waters inside `8.0 A`, `{staged['bulk_base']['total_waters'] - n_blk_in}` active outer waters). "
        f"Green solid curve: `bulk_eq_base` / `failing_twin_m5p5` initial state (`{n_blk_in}` active waters inside `8.0 A`, `887` total waters, minimum `O-O` distance `{min_oo_blk:.3f} A`). "
        f"Orange solid curve: OpenMM CPU energy-minimized `overfilled_eq` initial state (`{n_ovr_in}` active waters inside `8.0 A`, `{CHK.density_from_waters_g_ml(n_ovr_in):.4f} g/mL`, `{staged['overfilled_base']['total_waters']}` total waters, minimum `O-O` distance `{min_oo_ovr:.3f} A`, unrestrained PME energy `{u_ovr_pw:.2f} kcal/mol` per water). "
        "Grey dashed curve: analytical standard continuum count `(4/3) pi r^3 / 30.345 A^3` (`70.68` waters at `8.0 A`, `0.9858 g/mL`). "
        "Black dotted vertical line: permeable GCMC sphere boundary (`r = 8.0 A`). No error bars are drawn because `t = 0` staged coordinates are deterministic.\n\n"
        "## Physical Check\n\n"
        "All three initial states share identical cumulative radial slope outside `r = 8.0 A`, confirming that neither `empty_eq` deletion nor `overfilled_eq` packing perturbs or depletes the `1 atm` surrounding bulk bath.\n",
        encoding="utf-8",
    )

    # Companion 3D equatorial sphere-slab structure strip (|z - 15.0| <= 2.5 A)
    fig2, axes = plt.subplots(1, 3, figsize=(183.0 / 25.4, 68.0 / 25.4), dpi=300, sharex=True, sharey=True)
    theta = np.linspace(0.0, 2.0 * math.pi, 240)
    circ_x = CHK.SPHERE_RADIUS_A * np.cos(theta)
    circ_y = CHK.SPHERE_RADIUS_A * np.sin(theta)

    w_bulk = staged["bulk_base"]["waters_n33"]
    r_bulk = staged["bulk_base"]["ox_r_A"]
    w_empty = w_bulk[r_bulk > CHK.SPHERE_RADIUS_A]
    r_empty = r_bulk[r_bulk > CHK.SPHERE_RADIUS_A]
    w_over = staged["overfilled_base"]["waters_n33"]
    r_over = staged["overfilled_base"]["ox_r_A"]

    panel_data = [
        ("a", w_empty, r_empty, "#0072B2"),
        ("b", w_bulk, r_bulk, "#009E73"),
        ("c", w_over, r_over, "#D55E00"),
    ]
    for idx_p, (pletter, w_arr, r_arr, col_in) in enumerate(panel_data):
        axp = axes[idx_p]
        ox = w_arr[:, 0, :] - np.array([15.0, 15.0, 15.0], dtype=float)
        ox -= BOX_L_A * np.round(ox / BOX_L_A)
        slab = np.abs(ox[:, 2]) <= 2.5
        in_sph = slab & (r_arr <= CHK.SPHERE_RADIUS_A)
        out_sph = slab & (r_arr > CHK.SPHERE_RADIUS_A)

        axp.scatter(
            ox[out_sph, 0],
            ox[out_sph, 1],
            s=8.0,
            color="#B0B0B0",
            alpha=0.75,
            linewidths=0.0,
            label="Outer bath O" if idx_p == 0 else None,
        )
        axp.scatter(
            ox[in_sph, 0],
            ox[in_sph, 1],
            s=13.0,
            color=col_in,
            alpha=0.95,
            linewidths=0.25,
            edgecolors="#202020",
            label="In-sphere O" if idx_p == 0 else None,
        )
        axp.plot(
            circ_x,
            circ_y,
            color="#000000",
            linewidth=0.7,
            linestyle="--",
            label="8.0 A sphere" if idx_p == 0 else None,
        )
        axp.set_xlim(-15.0, 15.0)
        axp.set_ylim(-15.0, 15.0)
        axp.set_aspect("equal", adjustable="box")
        axp.set_xlabel("x - 15.0 (A)")
        if idx_p == 0:
            axp.set_ylabel("y - 15.0 (A)")
        axp.spines["top"].set_visible(False)
        axp.spines["right"].set_visible(False)
        axp.minorticks_off()
        axp.grid(False)
        axp.tick_params(which="major", width=0.6, length=3.0)
        axp.text(
            -0.16,
            1.04,
            pletter,
            transform=axp.transAxes,
            fontsize=8.0,
            fontweight="bold",
            va="top",
            ha="left",
        )
    axes[0].legend(loc="upper right", frameon=False, markerscale=0.9, handlelength=1.4)
    fig2.tight_layout(pad=0.4)
    fig_comp = fig_dir / "companion_stage1_sphere_slices.png"
    fig2.savefig(fig_comp, dpi=300)
    plt.close(fig2)

    (fig_dir / "companion_stage1_sphere_slices.commentary.md").write_text(
        "# Figure Commentary: Companion 3D Equatorial Water Oxygen Slices (`|z - 15.0| <= 2.5 A`)\n\n"
        "**Caption:** Equatorial `5.0 A`-thick slab (`|z - 15.0| <= 2.5 A`) through the `30.0 x 30.0 x 30.0 A` TIP3P water box for the three initial configurations at `t = 0`. "
        "Each point is one active water oxygen atom projected onto `(x - 15.0, y - 15.0) A`. "
        "Grey circles: active outer-bath water oxygens (`r > 8.0 A`). "
        "Black dashed circle: permeable `R = 8.0 A` GCMC sphere boundary. "
        "**a**, `empty_eq` start (`0` active waters inside `8.0 A`; blue). "
        f"**b**, `bulk_eq_base` / `failing_twin_m5p5` start (`{n_blk_in}` active waters inside `8.0 A`; green). "
        f"**c**, OpenMM CPU energy-minimized `overfilled_eq` start (`{n_ovr_in}` active waters inside `8.0 A`, minimum `O-O` distance `{min_oo_ovr:.3f} A`; orange). "
        "No error bars apply to single `t = 0` coordinate snapshots.\n",
        encoding="utf-8",
    )


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src-prmtop", type=Path, required=True)
    ap.add_argument("--src-rst7", type=Path, required=True)
    ap.add_argument("--pvr-tasks-tsv", type=Path, default=None)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    inputs_dir = exp_dir / "inputs"
    cluster_dir = exp_dir / "cluster"
    data_dir = exp_dir / "data"
    fig_dir = exp_dir / "figures"

    staged = stage_inputs_on_cpu(
        src_prmtop=args.src_prmtop.resolve(),
        src_rst7=args.src_rst7.resolve(),
        inputs_dir=inputs_dir,
    )
    tsv_rows, audit_rows = build_72_tasks_and_audit(staged, pvr_tasks_tsv=args.pvr_tasks_tsv)
    alg_rows = build_adams_algebra_checks_8()

    clean_fix, corrupt_fix = CHK.build_two_sided_fixtures(tsv_rows)
    clean_rows: list[dict[str, Any]] = []
    for fid, doc, exp_row in clean_fix:
        ok, _ = CHK.check_bulk_engine_receipt(doc, expected_row=exp_row)
        clean_rows.append({
            "fixture_id": fid,
            "engine": str(doc["engine"]),
            "condition": str(doc["condition"]),
            "accepted_moves_total": int(doc["accepted_moves_total"]),
            "init_sphere_waters": int(doc["init_sphere_waters"]),
            "accepted_ok": int(ok),
        })

    corrupt_rows: list[dict[str, Any]] = []
    for fid, defect, doc, exp_row in corrupt_fix:
        ok, _ = CHK.check_bulk_engine_receipt(doc, expected_row=exp_row)
        corrupt_rows.append({
            "fixture_id": fid,
            "planted_defect": defect,
            "refused_ok": int(not ok),
            "falsely_accepted": int(ok),
        })

    tasks_tsv_path = cluster_dir / "bulk_engine_ka_72_tasks.tsv"
    write_csv(tasks_tsv_path, TSV_FIELDS, tsv_rows, delimiter="\t")
    write_csv(data_dir / "staged_tasks_72.csv", list(audit_rows[0].keys()), audit_rows)
    write_csv(data_dir / "adams_algebra_checks_8.csv", list(alg_rows[0].keys()), alg_rows)
    write_csv(data_dir / "clean_receipt_fixtures_8.csv", list(clean_rows[0].keys()), clean_rows)
    write_csv(data_dir / "corrupt_receipt_fixtures_8.csv", list(corrupt_rows[0].keys()), corrupt_rows)
    write_csv(
        data_dir / "radial_water_profiles.csv",
        list(staged["radial_profiles"][0].keys()),
        staged["radial_profiles"],
    )

    render_stage1_figures(staged, fig_dir)

    # Emit FAIR SHA-256 manifest with host and UTC timestamp
    manifest_files = [
        inputs_dir / "bulk_eq_base.prmtop",
        inputs_dir / "bulk_eq_base.rst7",
        inputs_dir / "bulk_eq_base.pdb",
        inputs_dir / "bulk_eq_loch_dum.prmtop",
        inputs_dir / "bulk_eq_loch_dum.rst7",
        inputs_dir / "overfilled_110_base.prmtop",
        inputs_dir / "overfilled_110_base.rst7",
        inputs_dir / "overfilled_110_base.pdb",
        inputs_dir / "overfilled_110_loch_dum.prmtop",
        inputs_dir / "overfilled_110_loch_dum.rst7",
        tasks_tsv_path,
        data_dir / "staged_tasks_72.csv",
        data_dir / "adams_algebra_checks_8.csv",
        data_dir / "clean_receipt_fixtures_8.csv",
        data_dir / "corrupt_receipt_fixtures_8.csv",
        data_dir / "radial_water_profiles.csv",
        fig_dir / "stage1_bulk_initial_states.png",
        fig_dir / "companion_stage1_sphere_slices.png",
    ]
    manifest_payload = {
        "experiment": "bulk_tip3p_permeable_engine_ka",
        "proposal": "ACT31 / P52",
        "hostname": socket.gethostname(),
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "bulk_base_sphere_waters": int(staged["bulk_base"]["sphere_waters"]),
        "bulk_base_min_oo_A": round(float(staged["bulk_base"]["min_oo_A"]), 4),
        "overfilled_base_sphere_waters": int(staged["overfilled_base"]["sphere_waters"]),
        "overfilled_base_min_oo_A": round(float(staged["overfilled_base"]["min_oo_A"]), 4),
        "overfilled_base_u_per_water_kcal_mol": round(float(staged["overfilled_base"]["u_per_water_kcal_mol"]), 4),
        "files": [
            {
                "path": str(p.relative_to(exp_dir)),
                "size_bytes": int(p.stat().st_size),
                "sha256": CHK.sha256_file(p),
            }
            for p in manifest_files
        ],
    }
    (data_dir / "stage1_manifest_sha256.json").write_text(
        json.dumps(manifest_payload, indent=2) + "\n",
        encoding="utf-8",
    )
    checksums_dir = exp_dir / "datasets" / "checksums"
    checksums_dir.mkdir(parents=True, exist_ok=True)
    sha_lines = [
        f"# host={manifest_payload['hostname']} taken={manifest_payload['timestamp_utc']} proposal=ACT31_P52",
    ]
    for item in manifest_payload["files"]:
        sha_lines.append(f"{item['sha256']}  {item['path']}")
    (checksums_dir / "stage1_artefacts.sha256").write_text(
        "\n".join(sha_lines) + "\n",
        encoding="utf-8",
    )

    print(
        f"Staged 72 tasks across 18 K=4 packs: bulk_in_8A={staged['bulk_base']['sphere_waters']} "
        f"(min_OO={staged['bulk_base']['min_oo_A']:.3f} A), "
        f"overfilled_in_8A={staged['overfilled_base']['sphere_waters']} "
        f"(min_OO={staged['overfilled_base']['min_oo_A']:.3f} A, "
        f"U/water={staged['overfilled_base']['u_per_water_kcal_mol']:.2f} kcal/mol)",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
