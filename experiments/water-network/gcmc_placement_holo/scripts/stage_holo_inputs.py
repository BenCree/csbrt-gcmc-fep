#!/usr/bin/env python3
"""Stage-1 CPU preparation for P58 (ACT23) gcmc_placement_holo on paros.

Prepares all 15 PLA15 holo crystal complexes strictly on CPU (CUDA_VISIBLE_DEVICES="",
OpenMM CPU platform with OPENMM_CPU_THREADS=4, zero GPU use on paros):
  1. Filters authentic RCSB crystallographic waters within 8.0 A of the bound ligand
     heavy-atom centroid (resolution <= 2.5 A, occupancy >= 0.50, B < 40.0 A^2).
  2. Strips all crystallographic waters from the prepared whole protein receptor,
     normalizes chain/loop-gap TER boundaries, histidine HID/HIE/HIP templates, and CYX
     disulfides, and audits ligand formal charge against ionisable chemical groups.
  3. Parameterizes the crystal ligand with GAFF2 AM1-BCC, solvates receptor + LIG in a
     10.0 A TIP3P truncated octahedron with neutralizing ions + 0.15 M NaCl, verifies
     |net_charge_e| <= 0.02 e, runs OpenMM CPU minimization (1,000 iterations) + 4 ps
     (2,000-step) 1 bar, 300 K restrained NPT relaxation, and saves ONE shared canonical
     starting state (holo_start.prmtop + holo_start_reduced.rst7 + ref_dry_holo.pdb)
     per receptor so both holo_loch_gcmc and holo_plain_npt_md share byte-identical starts.
  4. Emits Stage-1 CSVs, the 90-task K=3 SLURM manifest, 8+8 receipt fixture checks,
     and a host+timestamp SHA-256 manifest.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import socket
import sys
from typing import Any

# Strictly disable GPU visibility on paros before any OpenMM import
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ.setdefault("OPENMM_CPU_THREADS", "4")

import numpy as np

EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
CLUSTER_DIR = EXP_DIR / "cluster"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
for p in (str(SCRIPTS_DIR), str(CLUSTER_DIR), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if p not in sys.path:
        sys.path.insert(0, p)

from check_holo_placement import build_two_sided_fixtures  # noqa: E402
from csbrt.holo_gcmc import (  # noqa: E402
    compute_proper_kabsch_rotation,
    prepare_sire_reduced_rst7,
    read_prmtop_net_charge_e,
    run_cmd,
)
from csbrt.prepare_system import (  # noqa: E402
    ligand_record,
    normalize_receptor,
    tleap_succeeded,
)
from holo_scoring_common import (  # noqa: E402
    PLA15_CODES,
    SPHERE_RADIUS_A,
    accessible_points_holo,
    audit_ligand_ionisable_sites,
    canonical_receptor_null_value,
    counts_one_to_one,
    parse_rcsb_crystal_waters,
    polar_standard_holo,
)

PLA15_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/pla15_water_sites")
STRUCTURES_CSV = PLA15_DIR / "data" / "structures.csv"
RCSB_DIR = PLA15_DIR / "data" / "rcsb"
PREPARED_WHOLE_DIR = Path("/home/ben/code/projects/water-network/gcmc-miel/water_placement/data/raw/prepared")
HIQBIND_SM_DIR = Path("/home/ben/code/shared/data/benchmarks/hiqbind/raw_data_hiq_sm")
AMBER_BIN = Path("/home/ben/miniforge3/envs/openfe101/bin")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            blk = fh.read(1 << 20)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]], *, delimiter: str = ",") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=delimiter, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def verify_sbatch_k3(sbatch_path: Path) -> bool:
    if not sbatch_path.is_file():
        return False
    txt = sbatch_path.read_text(encoding="utf-8")
    required_tokens = (
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        "#SBATCH --cpus-per-task=3",
        "#SBATCH --gres=gpu:1",
        "#SBATCH --mem=12G",
        "#SBATCH --time=04:00:00",
        "#SBATCH --array=0-29",
        "#SBATCH --exclude=g0,g1",
        "#SBATCH --nice=0",
        "export OMP_NUM_THREADS=1",
        "export MKL_NUM_THREADS=1",
        "export OPENBLAS_NUM_THREADS=1",
        "K_PACK=3",
        ") &",
        "wait ",
    )
    return all(tok in txt for tok in required_tokens)


def _revert_unpaired_cyx_in_normalized_pdb(norm_pdb: Path, disulfide_bonds: list[dict[str, Any]]) -> int:
    """Revert any CYX residue not participating in a paired SG-SG disulfide bond back to CYS."""
    paired_tleap_indices: set[int] = set()
    for b in disulfide_bonds:
        paired_tleap_indices.add(int(b["res1_tleap"]))
        paired_tleap_indices.add(int(b["res2_tleap"]))

    lines = norm_pdb.read_text(encoding="utf-8").splitlines(keepends=True)
    tleap_res_idx = 0
    seen_rk: tuple[str, str] | None = None
    reverted = 0
    out_lines: list[str] = []
    cur_unpaired_cyx = False
    for ln in lines:
        if ln.startswith(("ATOM  ", "HETATM")):
            rk = (ln[21], ln[22:27])
            if rk != seen_rk:
                seen_rk = rk
                tleap_res_idx += 1
                cur_unpaired_cyx = ln[17:20].strip() == "CYX" and (tleap_res_idx not in paired_tleap_indices)
                if cur_unpaired_cyx:
                    reverted += 1
            if cur_unpaired_cyx and ln[17:20].strip() == "CYX":
                ln = ln[:17] + "CYS" + ln[20:]
        elif ln.startswith("TER") and cur_unpaired_cyx and len(ln) >= 20 and ln[17:20].strip() == "CYX":
            ln = ln[:17] + "CYS" + ln[20:]
        out_lines.append(ln)
    if reverted > 0:
        norm_pdb.write_text("".join(out_lines), encoding="utf-8")
    return reverted


def _write_sequential_tleap_pdb(norm_pdb: Path, tleap_pdb: Path) -> int:
    """Write sequential 1..N_res PDB (blank chain/iCode) so teLeap rec.<idx>.SG matches 1-based residue order."""
    lines = norm_pdb.read_text(encoding="utf-8").splitlines(keepends=True)
    seq_idx = 0
    seen_rk: tuple[str, str] | None = None
    out_lines: list[str] = []
    for ln in lines:
        if ln.startswith(("ATOM  ", "HETATM")):
            rk = (ln[21], ln[22:27])
            if rk != seen_rk:
                seen_rk = rk
                seq_idx += 1
            ln = f"{ln[:21]} {seq_idx:4d} {ln[27:]}"
        elif ln.startswith("TER"):
            seen_rk = None
            ln = "TER\n"
        out_lines.append(ln)
    tleap_pdb.write_text("".join(out_lines), encoding="utf-8")
    return seq_idx


def _write_crystal_frame_dry_holo_pdb(norm_rec_pdb: Path, mol: Any, out_pdb: Path) -> None:
    """Combine crystal-frame normalized protein PDB and crystal-frame RDKit ligand into ref_dry_holo.pdb."""
    rec_lines = [
        ln for ln in norm_rec_pdb.read_text(encoding="utf-8").splitlines()
        if ln.strip() != "END"
    ]
    conf = mol.GetConformer()
    coords = np.asarray(conf.GetPositions(), dtype=np.float64)
    lig_lines: list[str] = []
    elem_counts: dict[str, int] = {}
    serial_base = 80000
    for idx, atom in enumerate(mol.GetAtoms(), start=1):
        sym = atom.GetSymbol()
        elem_counts[sym] = elem_counts.get(sym, 0) + 1
        aname = f"{sym}{elem_counts[sym]}"[:4]
        atom_field = f"{aname:<4}" if len(aname) == 4 else f" {aname:<3}"
        x, y, z = coords[idx - 1]
        lig_lines.append(
            f"HETATM{(serial_base + idx) % 100000:5d} {atom_field} LIG L   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {sym:>2}"
        )
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("\n".join([*rec_lines, *lig_lines, "TER", "END"]) + "\n", encoding="utf-8")


def _extract_pocket_geometry_from_norm_pdb(
    norm_rec_pdb: Path,
    centre_a: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    """Extract protein heavy atoms (<= 12 A), polar N/O atoms (<= 12 A), and pocket side-chain segments (<= 6.5 A)."""
    prot_heavy: list[list[float]] = []
    prot_polar: list[list[float]] = []
    residues: dict[tuple[str, str, str], dict[str, list[float]]] = {}

    for ln in norm_rec_pdb.read_text(encoding="utf-8").splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        aname = ln[12:16].strip()
        rname = ln[17:20].strip()
        chain = ln[21]
        resseq = ln[22:27].strip()
        elem = (ln[76:78].strip() if len(ln) >= 78 else "") or re.sub(r"[^A-Za-z]", "", aname)[:1]
        if elem.upper() == "H" or aname.startswith("H"):
            continue
        pt = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        d = float(np.linalg.norm(np.asarray(pt, dtype=np.float64) - centre_a))
        if d <= 12.5:
            prot_heavy.append(pt)
            if elem.upper() in ("N", "O"):
                prot_polar.append(pt)
        if d <= 8.5:
            residues.setdefault((chain, resseq, rname), {})[aname] = pt

    # Keep pocket residues with at least one heavy atom within 6.0 A for 3D companion rendering
    pocket_res_records: list[dict[str, Any]] = []
    for (chain, resseq, rname), amap in residues.items():
        pts = np.asarray(list(amap.values()), dtype=np.float64)
        if float(np.min(np.linalg.norm(pts - centre_a[None, :], axis=1))) <= 6.0:
            pocket_res_records.append({
                "label": f"{chain}:{rname}{resseq}",
                "atoms": {k: [round(v[0], 3), round(v[1], 3), round(v[2], 3)] for k, v in amap.items()},
            })
    return (
        np.asarray(prot_heavy, dtype=np.float64).reshape(-1, 3),
        np.asarray(prot_polar, dtype=np.float64).reshape(-1, 3),
        pocket_res_records,
    )


def _stage_single_receptor_worker(spec: dict[str, Any]) -> dict[str, Any]:
    """Worker executed in ProcessPoolExecutor: builds CPU-relaxed holo_start.prmtop/rst7 for one receptor."""
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    os.environ["OPENMM_CPU_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"

    from rdkit import Chem  # noqa: PLC0415
    import mdtraj as md  # noqa: PLC0415
    import openmm  # noqa: PLC0415
    from openmm import app, unit  # noqa: PLC0415
    import parmed as pmd  # noqa: PLC0415

    code = str(spec["code"]).upper()
    r_idx = int(spec["r_idx"])
    lig_resname = str(spec["ligand_resname"]).strip()
    lig_chain = str(spec["ligand_chain"]).strip()
    lig_resid = str(spec["ligand_resid"]).strip()
    struct_csv_centre = np.array(
        [float(spec["ligand_centroid_x"]), float(spec["ligand_centroid_y"]), float(spec["ligand_centroid_z"])],
        dtype=np.float64,
    )

    holo_dir = Path(spec["holo_dir"])
    cryst_ref_path = Path(spec["cryst_ref_path"])
    holo_dir.mkdir(parents=True, exist_ok=True)
    cryst_ref_path.parent.mkdir(parents=True, exist_ok=True)

    lower = code.lower()
    lig_sdf = HIQBIND_SM_DIR / lower / f"{lower}_{lig_resname}_{lig_chain}_{lig_resid}" / f"{lower}_{lig_resname}_{lig_chain}_{lig_resid}_ligand_refined.sdf"
    rcsb_pdb = RCSB_DIR / f"{code}.pdb"
    rec_whole_pdb = PREPARED_WHOLE_DIR / code / "receptor_whole.pdb"

    for req_p in (lig_sdf, rcsb_pdb, rec_whole_pdb):
        if not req_p.is_file():
            raise FileNotFoundError(f"[{code}] Missing required input: {req_p}")

    mol, lig_title, lig_q, lig_mult = ligand_record(lig_sdf)
    ion_audit = audit_ligand_ionisable_sites(mol)
    if not ion_audit["charge_consistent_with_structure"]:
        raise ValueError(f"[{code}] Formal charge {lig_q} inconsistent with ionisable groups: {ion_audit}")

    conf = mol.GetConformer()
    all_xyz = np.asarray(conf.GetPositions(), dtype=np.float64)
    heavy_mask = np.array([a.GetAtomicNum() > 1 for a in mol.GetAtoms()], dtype=bool)
    lig_heavy_xyz = all_xyz[heavy_mask]
    lig_heavy_elems = [a.GetSymbol() for a, keep in zip(mol.GetAtoms(), heavy_mask) if keep]
    heavy_idx_map = {a.GetIdx(): i for i, a in enumerate([a for a in mol.GetAtoms() if a.GetAtomicNum() > 1])}
    lig_heavy_bonds = [
        [heavy_idx_map[b.GetBeginAtomIdx()], heavy_idx_map[b.GetEndAtomIdx()]]
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in heavy_idx_map and b.GetEndAtomIdx() in heavy_idx_map
    ]
    centre_a = lig_heavy_xyz.mean(axis=0)
    sdf_vs_struct_csv_a = float(np.linalg.norm(centre_a - struct_csv_centre))

    cryst_info = parse_rcsb_crystal_waters(
        rcsb_pdb.read_text(encoding="utf-8", errors="replace"),
        lig_resname=lig_resname,
        lig_chain=lig_chain,
        lig_resid=lig_resid,
        lig_heavy_xyz_sdf=lig_heavy_xyz,
        radius_a=SPHERE_RADIUS_A,
    )

    norm_rec_pdb = holo_dir / "receptor_normalized.pdb"
    rec_norm = normalize_receptor(rec_whole_pdb, norm_rec_pdb, water_mode="unseeded_dry")
    unpaired_cyx_reverted = _revert_unpaired_cyx_in_normalized_pdb(norm_rec_pdb, rec_norm["disulfide_bonds"])
    tleap_rec_pdb = holo_dir / "receptor_tleap.pdb"
    _write_sequential_tleap_pdb(norm_rec_pdb, tleap_rec_pdb)

    ref_dry_pdb = holo_dir / "ref_dry_holo.pdb"
    _write_crystal_frame_dry_holo_pdb(norm_rec_pdb, mol, ref_dry_pdb)

    prot_heavy_12a, prot_polar_12a, pocket_res_6a = _extract_pocket_geometry_from_norm_pdb(norm_rec_pdb, centre_a)
    cryst_payload = {
        "receptor": code,
        "ligand_resname": lig_resname,
        "ligand_chain": lig_chain,
        "ligand_resid": lig_resid,
        "ligand_sdf": str(lig_sdf),
        "rcsb_pdb": str(rcsb_pdb),
        "receptor_whole_pdb": str(rec_whole_pdb),
        **cryst_info,
        "sdf_heavy_vs_structures_csv_unk_A": round(sdf_vs_struct_csv_a, 4),
        "ligand_heavy_xyz_A": [[round(float(v), 3) for v in row] for row in lig_heavy_xyz],
        "ligand_heavy_elements": lig_heavy_elems,
        "ligand_heavy_bonds": lig_heavy_bonds,
        "protein_pocket_heavy_xyz_A": [[round(float(v), 3) for v in row] for row in prot_heavy_12a],
        "protein_pocket_polar_xyz_A": [[round(float(v), 3) for v in row] for row in prot_polar_12a],
        "pocket_residues_6A": pocket_res_6a,
    }
    tmp_cr = cryst_ref_path.with_suffix(".json.tmp")
    tmp_cr.write_text(json.dumps(cryst_payload, indent=2) + "\n", encoding="utf-8")
    tmp_cr.replace(cryst_ref_path)

    prm_out = holo_dir / "holo_start.prmtop"
    rst_red_out = holo_dir / "holo_start_reduced.rst7"
    receipt_json = holo_dir / "prep_receipt.json"

    # Idempotent reuse if already built cleanly
    if prm_out.is_file() and rst_red_out.is_file() and receipt_json.is_file():
        old_rec = json.loads(receipt_json.read_text(encoding="utf-8"))
        if (
            old_rec.get("status") == "completed"
            and old_rec.get("prmtop_sha256") == sha256_file(prm_out)
            and old_rec.get("rst7_sha256") == sha256_file(rst_red_out)
            and abs(float(old_rec.get("net_charge_e", 99.0))) <= 0.02
        ):
            return {**old_rec, "cryst_info": cryst_info, "prot_heavy_12a": prot_heavy_12a, "prot_polar_12a": prot_polar_12a, "lig_heavy_xyz": lig_heavy_xyz}

    env = os.environ.copy()
    env["PATH"] = f"{AMBER_BIN}:{env.get('PATH', '')}"
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "1"

    lig_in_sdf = holo_dir / "ligand_input.sdf"
    writer = Chem.SDWriter(str(lig_in_sdf))
    writer.write(mol)
    writer.close()

    mol2_p = holo_dir / "ligand.mol2"
    frc_p = holo_dir / "ligand.frcmod"
    charge_method = "bcc"
    if not (mol2_p.is_file() and frc_p.is_file()):
        try:
            run_cmd(
                [
                    str(AMBER_BIN / "antechamber"),
                    "-i", "ligand_input.sdf", "-fi", "sdf",
                    "-o", "ligand.mol2", "-fo", "mol2",
                    "-c", "bcc", "-nc", str(int(lig_q)), "-m", str(int(lig_mult)),
                    "-rn", "LIG", "-at", "gaff2",
                ],
                cwd=holo_dir,
                log_path=holo_dir / "antechamber.log",
                env=env,
            )
        except RuntimeError:
            charge_method = "gas_fallback"
            run_cmd(
                [
                    str(AMBER_BIN / "antechamber"),
                    "-i", "ligand_input.sdf", "-fi", "sdf",
                    "-o", "ligand.mol2", "-fo", "mol2",
                    "-c", "gas", "-nc", str(int(lig_q)), "-m", str(int(lig_mult)),
                    "-rn", "LIG", "-at", "gaff2",
                ],
                cwd=holo_dir,
                log_path=holo_dir / "antechamber_gas_fallback.log",
                env=env,
            )
        run_cmd(
            [str(AMBER_BIN / "parmchk2"), "-i", "ligand.mol2", "-f", "mol2", "-o", "ligand.frcmod"],
            cwd=holo_dir,
            log_path=holo_dir / "parmchk2.log",
            env=env,
        )

    bond_cmds = [
        f"bond rec.{int(b['res1_tleap'])}.SG rec.{int(b['res2_tleap'])}.SG"
        for b in rec_norm["disulfide_bonds"]
    ]

    probe_in = "\n".join([
        "source leaprc.protein.ff14SB",
        "source leaprc.gaff2",
        "source leaprc.water.tip3p",
        "loadamberparams ligand.frcmod",
        "rec = loadpdb receptor_tleap.pdb",
        *bond_cmds,
        "LIG = loadmol2 ligand.mol2",
        "comp = combine { rec LIG }",
        "solvateOct comp TIP3PBOX 10.000",
        "savepdb comp probe_box.pdb",
        "quit",
    ]) + "\n"
    (holo_dir / "tleap_probe.in").write_text(probe_in, encoding="utf-8")
    run_cmd([str(AMBER_BIN / "tleap"), "-f", "tleap_probe.in"], cwd=holo_dir, log_path=holo_dir / "tleap_probe.log", env=env)
    tleap_succeeded(holo_dir / "tleap_probe.log")

    n_box_waters = sum(
        1
        for ln in (holo_dir / "probe_box.pdb").read_text(encoding="utf-8", errors="replace").splitlines()
        if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() in ("WAT", "HOH") and ln[12:16].strip() == "O"
    )
    (holo_dir / "probe_box.pdb").unlink(missing_ok=True)
    n_salt = max(1, int(round(n_box_waters * 0.15 / 55.5)))

    raw_prm = holo_dir / "solvated_raw.prmtop"
    raw_inp = holo_dir / "solvated_raw.inpcrd"
    solv_in = "\n".join([
        "source leaprc.protein.ff14SB",
        "source leaprc.gaff2",
        "source leaprc.water.tip3p",
        "loadamberparams ligand.frcmod",
        "rec = loadpdb receptor_tleap.pdb",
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
    (holo_dir / "tleap_solvate.in").write_text(solv_in, encoding="utf-8")
    run_cmd([str(AMBER_BIN / "tleap"), "-f", "tleap_solvate.in"], cwd=holo_dir, log_path=holo_dir / "tleap_solvate.log", env=env)
    tleap_succeeded(holo_dir / "tleap_solvate.log")

    net_q = read_prmtop_net_charge_e(raw_prm)
    if abs(net_q) > 0.02:
        raise RuntimeError(f"[{code}] Non-neutral solvated prmtop charge={net_q}")

    # Strictly CPU OpenMM minimization (maxIterations=1000) + 4 ps (2,000-step) 1 bar, 300 K restrained NPT relaxation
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
    k_ca_val = float((100.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    k_lig_val = float((100.0 * unit.kilojoule_per_mole / unit.nanometer**2).value_in_unit_system(unit.md_unit_system))
    for atom in prm.topology.atoms():
        rname = atom.residue.name.strip()
        if atom.name == "CA" and rname not in ("HOH", "WAT", "LIG", "Na+", "Cl-", "NA", "CL"):
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_ca_val, float(v[0]), float(v[1]), float(v[2])])
        elif rname == "LIG" and atom.element is not None and atom.element.symbol != "H":
            v = init_pos_nm[atom.index]
            rest.addParticle(atom.index, [k_lig_val, float(v[0]), float(v[1]), float(v[2])])
    omm_sys.addForce(rest)

    seed_cpu = 20265500 + r_idx * 37
    barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, 300.0 * unit.kelvin, 25)
    barostat.setRandomNumberSeed(seed_cpu + 11)
    omm_sys.addForce(barostat)

    integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    integrator.setRandomNumberSeed(seed_cpu + 7)
    plat = openmm.Platform.getPlatformByName("CPU")
    sim = app.Simulation(prm.topology, omm_sys, integrator, plat, {"Threads": "4"})
    sim.context.setPositions(inp.positions)
    if inp.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inp.boxVectors)

    sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=0)
    # Gentle timestep ramp (500 steps at 0.5 fs / 50 K, 500 steps at 1.0 fs / 300 K) before 2,000 steps at 2.0 fs / 300 K
    integrator.setFriction(5.0 / unit.picosecond)
    integrator.setStepSize(0.0005 * unit.picoseconds)
    sim.context.setVelocitiesToTemperature(50.0 * unit.kelvin, seed_cpu + 13)
    sim.step(500)
    integrator.setStepSize(0.001 * unit.picoseconds)
    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, seed_cpu + 17)
    sim.step(500)
    integrator.setFriction(1.0 / unit.picosecond)
    integrator.setStepSize(0.002 * unit.picoseconds)
    sim.step(2000)  # 4 ps CPU NPT relaxation at 2.0 fs, 300 K, 1 bar

    st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
    pot_kj = float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    pos_a = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=np.float64)
    bv = np.asarray(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom), dtype=np.float64)
    del sim, integrator, omm_sys

    if not np.isfinite(pos_a).all() or not math.isfinite(pot_kj):
        raise RuntimeError(f"[{code}] Non-finite coordinates or potential energy after CPU relaxation")

    shutil.copy2(raw_prm, prm_out)
    rst_raw = holo_dir / "holo_start.rst7"
    p_struct = pmd.load_file(str(raw_prm), xyz=pos_a)
    a_len = float(np.linalg.norm(bv[0]))
    b_len = float(np.linalg.norm(bv[1]))
    c_len = float(np.linalg.norm(bv[2]))

    def _angle_deg(u: np.ndarray, v: np.ndarray) -> float:
        cos_v = np.clip(float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))), -1.0, 1.0)
        return math.degrees(math.acos(cos_v))

    p_struct.box = [a_len, b_len, c_len, _angle_deg(bv[1], bv[2]), _angle_deg(bv[0], bv[2]), _angle_deg(bv[0], bv[1])]
    p_struct.save(str(rst_raw), overwrite=True)
    prepare_sire_reduced_rst7(rst_raw, rst_red_out)
    raw_prm.unlink(missing_ok=True)
    raw_inp.unlink(missing_ok=True)
    rst_raw.unlink(missing_ok=True)

    # Verify proper right-handed Kabsch alignment (det=+1) of holo_start_reduced.rst7 back onto ref_dry_holo.pdb
    traj_chk = md.load(str(rst_red_out), top=str(prm_out))
    anchor_mols = [
        {a for a in traj_chk.topology.atoms if a.residue.name.strip() not in ("WAT", "HOH", "Na+", "Cl-", "NA", "CL")}
    ]
    traj_chk.image_molecules(inplace=True, anchor_molecules=anchor_mols)
    chk_xyz_a = 10.0 * np.asarray(traj_chk.xyz[0], dtype=np.float64)

    ref_ca_pts = [
        [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        for ln in ref_dry_pdb.read_text(encoding="utf-8").splitlines()
        if ln.startswith(("ATOM  ", "HETATM")) and ln[12:16].strip() == "CA" and ln[17:20].strip() != "LIG"
    ]
    ref_ca_arr = np.asarray(ref_ca_pts, dtype=np.float64)
    top_ca_idx = [
        a.index for a in traj_chk.topology.atoms
        if a.name == "CA" and a.residue.name.strip() not in ("WAT", "HOH", "LIG", "Na+", "Cl-", "NA", "CL")
    ]
    if len(top_ca_idx) != len(ref_ca_arr):
        raise RuntimeError(f"[{code}] CA count mismatch between prmtop ({len(top_ca_idx)}) and ref_dry_holo.pdb ({len(ref_ca_arr)})")
    rot, det_v, ca_rmsd_a = compute_proper_kabsch_rotation(chk_xyz_a[top_ca_idx], ref_ca_arr)
    if abs(det_v - 1.0) > 1.0e-4:
        raise RuntimeError(f"[{code}] Improper Kabsch determinant det={det_v}")

    c_mob = chk_xyz_a[top_ca_idx].mean(axis=0)
    c_tgt = ref_ca_arr.mean(axis=0)
    ox_idx = [a.index for a in traj_chk.topology.atoms if a.residue.name.strip() in ("WAT", "HOH") and a.name.startswith("O")]
    ox_cryst_a = (chk_xyz_a[ox_idx] - c_mob) @ rot + c_tgt
    init_box_waters_8a = int(np.count_nonzero(np.linalg.norm(ox_cryst_a - centre_a[None, :], axis=1) <= SPHERE_RADIUS_A))

    prm_sha = sha256_file(prm_out)
    rst_sha = sha256_file(rst_red_out)
    rec_doc = {
        "status": "completed",
        "receptor": code,
        "ligand_title": lig_title,
        "ligand_resname": lig_resname,
        "ligand_chain": lig_chain,
        "ligand_resid": lig_resid,
        "ligand_heavy_atoms": int(len(lig_heavy_xyz)),
        "ligand_charge_e": int(lig_q),
        "ligand_multiplicity": int(lig_mult),
        "ligand_charge_method": charge_method,
        "ligand_ionisable_audit": ion_audit,
        "receptor_normalization": {
            "atoms": rec_norm["atoms"],
            "residues": rec_norm["residues"],
            "c_alpha_atoms": rec_norm["c_alpha_atoms"],
            "chains": rec_norm["chains"],
            "segments": rec_norm["segments"],
            "disulfide_bonds": rec_norm["disulfide_bonds"],
            "unpaired_cyx_reverted_to_cys": unpaired_cyx_reverted,
            "histidine_templates": rec_norm["histidine_templates"],
            "protonation_states": rec_norm["protonation_states"],
            "n_waters_retained": rec_norm["n_waters_retained"],
        },
        "n_box_waters": int(n_box_waters),
        "n_salt_pairs": int(n_salt),
        "net_charge_e": float(net_q),
        "cpu_relax_potential_kj_mol": round(pot_kj, 3),
        "cpu_relax_ca_rmsd_A": round(ca_rmsd_a, 4),
        "cpu_relax_kabsch_det": round(det_v, 6),
        "init_box_waters_8A": init_box_waters_8a,
        "prmtop_sha256": prm_sha,
        "rst7_sha256": rst_sha,
    }
    tmp_r = receipt_json.with_suffix(".json.tmp")
    tmp_r.write_text(json.dumps(rec_doc, indent=2) + "\n", encoding="utf-8")
    tmp_r.replace(receipt_json)
    return {**rec_doc, "cryst_info": cryst_info, "prot_heavy_12a": prot_heavy_12a, "prot_polar_12a": prot_polar_12a, "lig_heavy_xyz": lig_heavy_xyz}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    data_dir = exp_dir / "data"
    holo_inputs_dir = data_dir / "holo_inputs"
    crystal_refs_dir = data_dir / "crystal_refs"
    cluster_dir = exp_dir / "cluster"

    struct_map: dict[str, dict[str, str]] = {}
    with STRUCTURES_CSV.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            struct_map[row["code"].strip().upper()] = row

    specs: list[dict[str, Any]] = []
    for r_idx, code in enumerate(PLA15_CODES):
        srow = struct_map[code]
        specs.append({
            "r_idx": r_idx,
            "code": code,
            "ligand_resname": srow["ligand_resname"],
            "ligand_chain": srow["ligand_chain"],
            "ligand_resid": srow["ligand_resid"],
            "ligand_centroid_x": srow["ligand_centroid_x"],
            "ligand_centroid_y": srow["ligand_centroid_y"],
            "ligand_centroid_z": srow["ligand_centroid_z"],
            "holo_dir": str(holo_inputs_dir / code),
            "cryst_ref_path": str(crystal_refs_dir / f"{code}_crystal_ref.json"),
        })

    results_by_code: dict[str, dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=max(1, int(args.workers))) as pool:
        fut_map = {pool.submit(_stage_single_receptor_worker, sp): sp["code"] for sp in specs}
        for fut in as_completed(fut_map):
            code = fut_map[fut]
            results_by_code[code] = fut.result()
            cr = results_by_code[code]["cryst_info"]
            print(
                f"[staged {code}] res={cr['resolution_A']:.2f}A "
                f"cryst_8A={cr['n_crystal_unfiltered_8A']}->filtered={cr['n_crystal_filtered_8A']} "
                f"lig_q={results_by_code[code]['ligand_charge_e']:+d} net_q={results_by_code[code]['net_charge_e']:.4f}",
                flush=True,
            )

    rng = np.random.default_rng(20261227)
    receptor_rows: list[dict[str, Any]] = []
    self_check_rows: list[dict[str, Any]] = []
    excluded_preview_rows: list[dict[str, Any]] = []

    for r_idx, code in enumerate(PLA15_CODES):
        res = results_by_code[code]
        cr = res["cryst_info"]
        res_ok = bool(cr["resolution_passes_le_2p5A"])
        sdf_align_ok = bool(math.isfinite(cr["sdf_vs_rcsb_heavy_centroid_A"]) and cr["sdf_vs_rcsb_heavy_centroid_A"] <= 0.05)
        q_ok = bool(abs(float(res["net_charge_e"])) <= 0.02)
        kabsch_ok = bool(abs(float(res["cpu_relax_kabsch_det"]) - 1.0) <= 1.0e-4 and float(res["cpu_relax_ca_rmsd_A"]) <= 1.50)
        wat_stripped_ok = int(res["receptor_normalization"]["n_waters_retained"]) == 0
        ready_ok = int(res_ok and sdf_align_ok and q_ok and kabsch_ok and wat_stripped_ok)

        h_counts = res["receptor_normalization"]["protonation_states"]
        his_summary = f"HID={len(h_counts['HID'])};HIE={len(h_counts['HIE'])};HIP={len(h_counts['HIP'])};CYX={len(h_counts['CYX'])}"

        receptor_rows.append({
            "receptor": code,
            "resolution_A": cr["resolution_A"],
            "ligand_resname": res["ligand_resname"],
            "ligand_heavy_atoms": int(res["ligand_heavy_atoms"]),
            "ligand_charge_e": int(res["ligand_charge_e"]),
            "ligand_charge_method": res["ligand_charge_method"],
            "receptor_his_cyx_states": his_summary,
            "net_charge_e": round(float(res["net_charge_e"]), 6),
            "sdf_vs_rcsb_heavy_centroid_A": cr["sdf_vs_rcsb_heavy_centroid_A"],
            "n_crystal_unfiltered_8A": int(cr["n_crystal_unfiltered_8A"]),
            "n_crystal_filtered_8A": int(cr["n_crystal_filtered_8A"]),
            "init_box_waters_8A": int(res["init_box_waters_8A"]),
            "staged_ready_ok": ready_ok,
            "canonical_stage_null": canonical_receptor_null_value(code),
            "prmtop_sha256": res["prmtop_sha256"][:16],
            "rst7_sha256": res["rst7_sha256"][:16],
        })

        n_filt = int(cr["n_crystal_filtered_8A"])
        n_unfilt = int(cr["n_crystal_unfiltered_8A"])
        if n_filt == 0:
            if n_unfilt == 0:
                reason = "0 deposited crystal waters within 8.0 A of bound ligand heavy-atom centroid (still simulated in 90-task array)"
            else:
                reason = (
                    f"all {n_unfilt} crystal water(s) within 8.0 A excluded by crystallographic filter "
                    "(occupancy >= 0.50 and B < 40.0 A^2; still simulated in 90-task array)"
                )
            excluded_preview_rows.append({
                "receptor": code,
                "n_crystal_unfiltered_8A": n_unfilt,
                "n_crystal_filtered_8A": 0,
                "reason": reason,
            })
        else:
            filt_xyz = np.asarray([w["xyz_A"] for w in cr["filtered_waters_8A"]], dtype=np.float64).reshape(-1, 3)
            centre_a = np.asarray(cr["ligand_heavy_centroid_A"], dtype=np.float64)
            known_1p4 = counts_one_to_one(filt_xyz, filt_xyz, 1.4)["f1"]
            known_1p0 = counts_one_to_one(filt_xyz, filt_xyz, 1.0)["f1"]
            std_pts = polar_standard_holo(
                centre_a, res["prot_heavy_12a"], res["prot_polar_12a"], res["lig_heavy_xyz"], n_filt
            )
            f1_std = counts_one_to_one(std_pts, filt_xyz, 1.4)["f1"]
            rand_f1s = [
                counts_one_to_one(
                    accessible_points_holo(centre_a, res["prot_heavy_12a"], res["lig_heavy_xyz"], n_filt, rng),
                    filt_xyz,
                    1.4,
                )["f1"]
                for _ in range(200)
            ]
            self_check_rows.append({
                "receptor": code,
                "n_crystal_filtered_8A": n_filt,
                "f1_known_self_1p4A": round(float(known_1p4), 6),
                "f1_known_self_1p0A": round(float(known_1p0), 6),
                "f1_polar_std_at_ncryst_1p4A": round(float(f1_std), 6),
                "f1_random_at_ncryst_1p4A": round(float(np.mean(rand_f1s)), 6),
            })

    write_csv(data_dir / "staged_receptors_15.csv", list(receptor_rows[0].keys()), receptor_rows)
    write_csv(data_dir / "staged_crystal_self_check.csv", list(self_check_rows[0].keys()), self_check_rows)
    write_csv(
        data_dir / "stage1_f1_excluded_preview.csv",
        ["receptor", "n_crystal_unfiltered_8A", "n_crystal_filtered_8A", "reason"],
        excluded_preview_rows,
    )

    # Emit 90-task manifest arranged into 30 homogeneous K=3 packs (3 seeds of 1 receptor + 1 protocol per pack)
    sbatch_ok = verify_sbatch_k3(cluster_dir / "holo_placement_k3_thira.sbatch")
    task_rows: list[dict[str, Any]] = []
    tid = 0
    for r_idx, code in enumerate(PLA15_CODES):
        res = results_by_code[code]
        prm_p = holo_inputs_dir / code / "holo_start.prmtop"
        rst_p = holo_inputs_dir / code / "holo_start_reduced.rst7"
        files_exist = prm_p.is_file() and rst_p.is_file()
        for arm in ("holo_loch_gcmc", "holo_plain_npt_md"):
            pack_id = tid // 3
            for seed_idx in range(3):
                seed_label = f"seed_{seed_idx:02d}"
                shared_npt_seed = 20265800 + r_idx * 100 + seed_idx
                prod_seed = 20268800 + r_idx * 100 + seed_idx
                row_ok = int(
                    sbatch_ok
                    and files_exist
                    and int(next(r["staged_ready_ok"] for r in receptor_rows if r["receptor"] == code)) == 1
                )
                task_rows.append({
                    "task_id": tid,
                    "pack_id": pack_id,
                    "receptor": code,
                    "arm": arm,
                    "seed_idx": seed_idx,
                    "seed_label": seed_label,
                    "shared_npt_seed": shared_npt_seed,
                    "prod_seed": prod_seed,
                    "pre_npt_steps": 20000,
                    "cycles": 250,
                    "md_steps": 1000,
                    "attempts": 600 if arm == "holo_loch_gcmc" else 0,
                    "num_ghost_waters": 60 if arm == "holo_loch_gcmc" else 0,
                    "sphere_radius_A": 8.0,
                    "mu_ex_kcal_mol": -6.09,
                    "gamma_wat": 1.0,
                    "cone_deg": 52.0,
                    "backbone_k_kj_mol_nm2": 100.0,
                    "ligand_heavy_k_kj_mol_nm2": 50.0,
                    "delete_initial_waters": 0,
                    "start_prmtop_sha256": res["prmtop_sha256"],
                    "start_rst7_sha256": res["rst7_sha256"],
                    "protocol_and_pack_ok": row_ok,
                })
                tid += 1

    write_csv(cluster_dir / "holo_placement_90_tasks.tsv", list(task_rows[0].keys()), task_rows, delimiter="\t")
    write_csv(data_dir / "staged_tasks_90.csv", list(task_rows[0].keys()), task_rows)

    clean_fix, corrupt_fix = build_two_sided_fixtures()
    write_csv(data_dir / "clean_receipt_fixtures_8.csv", list(clean_fix[0].keys()), clean_fix)
    write_csv(data_dir / "corrupt_receipt_fixtures_8.csv", list(corrupt_fix[0].keys()), corrupt_fix)

    # Host + UTC timestamp SHA-256 manifest for FAIR sharing
    host_fqdn = socket.getfqdn()
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest_rows: list[dict[str, Any]] = []
    tracked_files = [
        exp_dir / "context.toml",
        exp_dir / "context.pending.toml",
        cluster_dir / "holo_placement_k3_thira.sbatch",
        cluster_dir / "holo_placement_90_tasks.tsv",
        data_dir / "staged_receptors_15.csv",
        data_dir / "staged_crystal_self_check.csv",
        data_dir / "stage1_f1_excluded_preview.csv",
        data_dir / "staged_tasks_90.csv",
        data_dir / "clean_receipt_fixtures_8.csv",
        data_dir / "corrupt_receipt_fixtures_8.csv",
    ]
    for code in PLA15_CODES:
        tracked_files.extend([
            holo_inputs_dir / code / "holo_start.prmtop",
            holo_inputs_dir / code / "holo_start_reduced.rst7",
            holo_inputs_dir / code / "ref_dry_holo.pdb",
            holo_inputs_dir / code / "prep_receipt.json",
            crystal_refs_dir / f"{code}_crystal_ref.json",
        ])
    for fp in tracked_files:
        manifest_rows.append({
            "relative_path": fp.relative_to(exp_dir).as_posix(),
            "bytes": fp.stat().st_size,
            "sha256": sha256_file(fp),
            "host": host_fqdn,
            "timestamp_utc": utc_now,
        })
    write_csv(
        data_dir / "sha256_manifest.tsv",
        ["relative_path", "bytes", "sha256", "host", "timestamp_utc"],
        manifest_rows,
        delimiter="\t",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
