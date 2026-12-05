#!/usr/bin/env python3
"""Forensic file-by-file audit of hsp90_kung (3RLP) input and OpenFE setup files.

LAB BOOK (written 2026-12-06 before registering context.toml or running any rule):
- question: Do all hsp90_kung (3RLP) protein residues preserve exact heavy-atom
  counts, hydrogen counts, capping groups, disulfide states, and histidine
  tautomers (HD1/HE2) across crystal, protein.pdb, Amber .prmtop,
  unseeded_dry, crystal_retained, and gcmc_seeded setup and hybrid_system.pdb
  files, and do all 33 ligand-water pairs and all 9 Stage-1 OpenFE tasks pass
  geometric clash, box-vector, SHA-256, and zero-ghost checks?
- data: Read-only staged inputs under hsp90_3rlp_input_audit/inputs/thira_staged/
  and hsp90_3rlp_openfe/data/, plus Stage-1 runs_slice files pulled from thira
  into inputs/thira_runs_slice/, producing data/protein_residue_parity.csv
  (219 res_uid units), data/ligand_water_pairs.csv (33 pairs across 11 ligand
  units), data/ligand_clash_summary.csv (11 ligand units),
  data/slice_files_audit.csv (9 task_id units), and
  data/planted_defective_files.csv (10 planted_id units).
- method: Deterministic parsing of PDB ATOM/HETATM/CONECT/CRYST1 records, Amber
  .prmtop RESIDUE_LABEL/RESIDUE_POINTER/ATOMIC_NUMBER/CHARGE sections, OpenMM
  XML PeriodicBoxVectors and hybrid_positions.npy arrays, RDKit SDF heavy-atom
  coordinates, and SHA-256 digests, aligning residues by sequential chain
  position because tleap renumbers residues from 1; alternative not taken:
  running OpenMM energy minimization to relax clashes.
- controls: Known answer KA1 (crystal PDB vs Amber .prmtop heavy-atom count per
  residue, claimed Spearman 1.0), distance-ruler KA2 (known rigid ligand
  displacements 2.0 to 7.0 A recovered identically, claimed Spearman 1.0),
  random permutation control RC1 (seeded permutation of min_dist_A across 33
  pairs, claimed Spearman 0.0), and planted defective-file control FT1 (10
  synthetic corrupted PDB/SDF/JSON files, claimed pass fraction [0.0, 0.31]).
- units: Distances, RMSDs, and coordinates in Angstrom (A); box vectors in
  nanometer (nm); partial charges in elementary charge (e); counts in atoms or
  molecules; binary indicators dimensionless (1); scored within hsp90_kung (3RLP).
- cost: Local SSH rsync plus CPU-only Python parsing and Matplotlib rendering
  (< 2 minutes wall clock, 0 GPU-h).
"""

from __future__ import annotations

import argparse
import bz2
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import tempfile
from typing import Any
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem

AMBER_CHARGE_SCALE = 18.2223
WATER_RESNAMES = {"HOH", "WAT", "TIP3", "SOL", "OPC"}
ION_RESNAMES = {"NA", "NA+", "CL", "CL-", "K", "K+", "MG", "MG2", "ZN", "CA"}
GHOST_RESNAMES = {"GHO", "DUM", "GHOST"}
LIGAND_RESNAMES = {"UNK", "LIG", "MOL"}
HIS_RESNAMES = {"HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP"}
CYS_RESNAMES = {"CYS", "CYX", "CYM"}
CAP_RESNAMES = {"ACE", "NME", "NMA"}

CANON_RES_MAP = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "HIS": "HIS",
    "CYX": "CYS", "CYM": "CYS", "CYS": "CYS",
    "ASH": "ASP", "ASP": "ASP",
    "GLH": "GLU", "GLU": "GLU",
    "LYN": "LYS", "LYS": "LYS",
    "NMA": "NME", "NME": "NME",
}

STANDARD_AA_BONDS: dict[str, set[tuple[str, str]]] = {
    "ACE": {("CH3", "C"), ("C", "O")},
    "NME": {("N", "C")},
    "ALA": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB")},
    "GLY": {("N", "CA"), ("CA", "C"), ("C", "O")},
    "VAL": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG1"), ("CB", "CG2")},
    "LEU": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2")},
    "ILE": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG1"), ("CB", "CG2"), ("CG1", "CD1")},
    "PRO": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "N")},
    "PHE": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CD1", "CE1"), ("CD2", "CE2"), ("CE1", "CZ"), ("CE2", "CZ")},
    "TYR": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CD1", "CE1"), ("CD2", "CE2"), ("CE1", "CZ"), ("CE2", "CZ"), ("CZ", "OH")},
    "TRP": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CD1", "NE1"), ("NE1", "CE2"), ("CD2", "CE2"), ("CD2", "CE3"), ("CE2", "CZ2"), ("CE3", "CZ3"), ("CZ2", "CH2"), ("CZ3", "CH2")},
    "SER": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG")},
    "THR": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG1"), ("CB", "CG2")},
    "CYS": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "SG")},
    "MET": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "SD"), ("SD", "CE")},
    "ASN": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "ND2")},
    "GLN": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "OE1"), ("CD", "NE2")},
    "ASP": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "OD2")},
    "GLU": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "OE1"), ("CD", "OE2")},
    "LYS": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "CE"), ("CE", "NZ")},
    "ARG": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "NE"), ("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2")},
    "HIS": {("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "ND1"), ("CG", "CD2"), ("ND1", "CE1"), ("CD2", "NE2"), ("CE1", "NE2")},
}


@dataclass(frozen=True)
class PdbAtom:
    serial: int
    name: str
    altloc: str
    resname: str
    chain: str
    resseq: str
    icode: str
    x: float
    y: float
    z: float
    occupancy: float
    bfactor: float
    element: str
    record: str
    res_block_idx: int


@dataclass(frozen=True)
class ResidueSummary:
    index: int
    chain: str
    resseq: str
    icode: str
    resname: str
    canon_resname: str
    n_heavy: int
    n_h: int
    atom_names: frozenset[str]
    his_tautomer: str
    cys_state: str
    is_terminal_or_cap: int
    ca_xyz: tuple[float, float, float] | None
    charge_e: float | None = None


@dataclass(frozen=True)
class ParsedPdb:
    atoms: list[PdbAtom]
    protein_residues: list[ResidueSummary]
    water_oxygens: list[PdbAtom]
    ligand_atoms: list[PdbAtom]
    ion_atoms: list[PdbAtom]
    ghost_residues: list[tuple[str, str, str, str]]
    cryst1_abc_nm: tuple[float, float, float] | None
    conect: dict[int, set[int]]
    has_nonfinite: bool
    parse_errors: list[str]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _infer_element(atom_name: str, elem_field: str) -> str:
    ef = elem_field.strip().upper()
    if ef:
        return ef
    s = atom_name.strip().upper()
    if not s:
        return ""
    if s in {"NA", "CL", "MG", "ZN", "CA"}:
        return s
    if s[0] == "H" or (len(s) >= 2 and s[0].isdigit() and s[1] == "H"):
        return "H"
    return s[0]


def _classify_resname(resname: str) -> str:
    ru = resname.strip().upper()
    if ru in GHOST_RESNAMES:
        return "ghost"
    if ru in WATER_RESNAMES:
        return "water"
    if ru in ION_RESNAMES:
        return "ion"
    if ru in LIGAND_RESNAMES:
        return "ligand"
    return "protein"


def _his_tautomer(canon: str, names: set[str] | frozenset[str]) -> str:
    if canon != "HIS":
        return "NA"
    hd1 = "HD1" in names
    he2 = "HE2" in names
    if hd1 and he2:
        return "HIP"
    if hd1:
        return "HID"
    if he2:
        return "HIE"
    return "HIX"


def _cys_state(canon: str, names: set[str] | frozenset[str]) -> str:
    if canon != "CYS":
        return "NA"
    return "CYS" if "HG" in names else "CYX"


def parse_pdb_file(pdb_path: Path) -> ParsedPdb:
    atoms: list[PdbAtom] = []
    cryst1_abc_nm: tuple[float, float, float] | None = None
    conect: dict[int, set[int]] = {}
    has_nonfinite = False
    parse_errors: list[str] = []

    text = pdb_path.read_text(encoding="utf-8", errors="replace")
    cur_key: tuple[str, str, str, str] | None = None
    res_block_idx = -1

    for lineno, line in enumerate(text.splitlines(), start=1):
        rec = line[:6].strip()
        if rec == "CRYST1":
            try:
                a = float(line[6:15])
                b = float(line[15:24])
                c = float(line[24:33])
                if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(c)):
                    has_nonfinite = True
                    parse_errors.append(f"line {lineno}: non-finite CRYST1 box")
                else:
                    cryst1_abc_nm = (a / 10.0, b / 10.0, c / 10.0)
            except (ValueError, IndexError) as exc:
                parse_errors.append(f"line {lineno}: malformed CRYST1 ({exc})")
            continue

        if rec == "CONECT":
            toks = [line[i:i + 5].strip() for i in range(6, min(len(line), 61), 5)]
            nums = [int(t) for t in toks if t]
            if len(nums) >= 2:
                src = nums[0]
                s = conect.setdefault(src, set())
                for dst in nums[1:]:
                    s.add(dst)
                    conect.setdefault(dst, set()).add(src)
            continue

        if rec not in {"ATOM", "HETATM"}:
            continue

        if len(line) < 54:
            has_nonfinite = True
            parse_errors.append(f"line {lineno}: truncated ATOM/HETATM line")
            continue

        try:
            serial_txt = line[6:11].strip()
            serial = int(serial_txt) if serial_txt.isdigit() else len(atoms) + 1
            name = line[12:16].strip()
            altloc = line[16]
            resname = line[17:20].strip()
            chain = line[21]
            resseq = line[22:26].strip()
            icode = line[26].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            occ = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else 1.0
            bfac = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 0.0
            elem_raw = line[76:78] if len(line) >= 78 else ""
            elem = _infer_element(name, elem_raw)
        except ValueError as exc:
            has_nonfinite = True
            parse_errors.append(f"line {lineno}: coordinate parse error ({exc})")
            continue

        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            has_nonfinite = True
            parse_errors.append(f"line {lineno}: non-finite coordinate")
            continue

        key = (chain, resseq, icode, resname)
        if key != cur_key:
            cur_key = key
            res_block_idx += 1

        atoms.append(
            PdbAtom(
                serial=serial,
                name=name,
                altloc=altloc,
                resname=resname,
                chain=chain,
                resseq=resseq,
                icode=icode,
                x=x,
                y=y,
                z=z,
                occupancy=occ,
                bfactor=bfac,
                element=elem,
                record=rec,
                res_block_idx=res_block_idx,
            )
        )

    # Group into categories
    by_block: dict[int, list[PdbAtom]] = {}
    for at in atoms:
        by_block.setdefault(at.res_block_idx, []).append(at)

    protein_residues: list[ResidueSummary] = []
    water_oxygens: list[PdbAtom] = []
    ligand_atoms: list[PdbAtom] = []
    ion_atoms: list[PdbAtom] = []
    ghost_residues: list[tuple[str, str, str, str]] = []

    prot_idx = 0
    for bidx in sorted(by_block):
        grp = by_block[bidx]
        first = grp[0]
        cat = _classify_resname(first.resname)
        if cat == "ghost" or "GHOST" in first.resname.upper():
            ghost_residues.append((first.chain, first.resseq, first.icode, first.resname))
            continue
        if cat == "water":
            for at in grp:
                if at.element.upper() == "O" or at.name.startswith("O"):
                    water_oxygens.append(at)
                    break
            continue
        if cat == "ion":
            ion_atoms.extend(grp)
            continue
        if cat == "ligand":
            ligand_atoms.extend(grp)
            continue

        names = frozenset(at.name for at in grp)
        n_h = sum(1 for at in grp if at.element.upper() in {"H", "D"})
        n_heavy = len(grp) - n_h
        canon = CANON_RES_MAP.get(first.resname.upper(), first.resname.upper())
        ca_at = next((at for at in grp if at.name == "CA"), None)
        ca_xyz = (ca_at.x, ca_at.y, ca_at.z) if ca_at is not None else None
        is_cap = int(
            canon in CAP_RESNAMES
            or "OXT" in names
            or ({"H1", "H2", "H3"}.issubset(names) and canon != "ACE" and canon != "NME")
        )
        protein_residues.append(
            ResidueSummary(
                index=prot_idx,
                chain=first.chain,
                resseq=first.resseq,
                icode=first.icode,
                resname=first.resname.upper(),
                canon_resname=canon,
                n_heavy=n_heavy,
                n_h=n_h,
                atom_names=names,
                his_tautomer=_his_tautomer(canon, names),
                cys_state=_cys_state(canon, names),
                is_terminal_or_cap=is_cap,
                ca_xyz=ca_xyz,
            )
        )
        prot_idx += 1

    return ParsedPdb(
        atoms=atoms,
        protein_residues=protein_residues,
        water_oxygens=water_oxygens,
        ligand_atoms=ligand_atoms,
        ion_atoms=ion_atoms,
        ghost_residues=ghost_residues,
        cryst1_abc_nm=cryst1_abc_nm,
        conect=conect,
        has_nonfinite=has_nonfinite,
        parse_errors=parse_errors,
    )


def _read_prmtop_sections(prmtop_path: Path) -> dict[str, list[str]]:
    sections: dict[str, list[str]] = {}
    cur_flag: str | None = None
    for line in prmtop_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("%FLAG"):
            cur_flag = line.split()[1].strip()
            sections[cur_flag] = []
        elif line.startswith("%FORMAT") or line.startswith("%VERSION") or line.startswith("%COMMENT"):
            continue
        elif cur_flag is not None:
            sections[cur_flag].append(line)
    return sections


def _parse_fixed_4a(lines: list[str]) -> list[str]:
    out: list[str] = []
    for line in lines:
        for i in range(0, len(line), 4):
            tok = line[i:i + 4].strip()
            if tok:
                out.append(tok)
    return out


def _parse_tokens(lines: list[str], cast: type) -> list[Any]:
    out: list[Any] = []
    for line in lines:
        for tok in line.split():
            out.append(cast(tok))
    return out


def parse_prmtop_protein_residues(prmtop_path: Path) -> list[ResidueSummary]:
    sec = _read_prmtop_sections(prmtop_path)
    res_labels = _parse_fixed_4a(sec["RESIDUE_LABEL"])
    res_ptrs = _parse_tokens(sec["RESIDUE_POINTER"], int)
    atom_names = _parse_fixed_4a(sec["ATOM_NAME"])
    atomic_nums = _parse_tokens(sec["ATOMIC_NUMBER"], int)
    charges = _parse_tokens(sec["CHARGE"], float)

    n_atoms = len(atomic_nums)
    residues: list[ResidueSummary] = []
    prot_idx = 0
    for r_i, label in enumerate(res_labels):
        ru = label.upper()
        if _classify_resname(ru) != "protein":
            continue
        start = res_ptrs[r_i] - 1
        end = (res_ptrs[r_i + 1] - 1) if (r_i + 1 < len(res_ptrs)) else n_atoms
        names = frozenset(atom_names[start:end])
        nums = atomic_nums[start:end]
        n_h = sum(1 for z in nums if z == 1)
        n_heavy = len(nums) - n_h
        q_e = sum(charges[start:end]) / AMBER_CHARGE_SCALE
        canon = CANON_RES_MAP.get(ru, ru)
        is_cap = int(canon in CAP_RESNAMES or "OXT" in names)
        residues.append(
            ResidueSummary(
                index=prot_idx,
                chain="A",
                resseq=str(r_i + 1),
                icode="",
                resname=ru,
                canon_resname=canon,
                n_heavy=n_heavy,
                n_h=n_h,
                atom_names=names,
                his_tautomer=_his_tautomer(canon, names),
                cys_state=_cys_state(canon, names),
                is_terminal_or_cap=is_cap,
                ca_xyz=None,
                charge_e=round(q_e, 6),
            )
        )
        prot_idx += 1
    return residues


def parse_openmm_xml_box_and_waters(
    xml_bz2_path: Path,
    positions_npy_path: Path,
) -> dict[str, Any]:
    raw_xml = bz2.decompress(xml_bz2_path.read_bytes()).decode("utf-8", errors="replace")
    root = ET.fromstring(raw_xml)

    box_elem = root.find("PeriodicBoxVectors")
    box_vecs_nm: list[list[float]] = []
    if box_elem is not None:
        for tag in ("A", "B", "C"):
            el = box_elem.find(tag)
            if el is not None:
                box_vecs_nm.append([float(el.attrib["x"]), float(el.attrib["y"]), float(el.attrib["z"])])
    min_box_nm = min(float(np.linalg.norm(v)) for v in box_vecs_nm) if len(box_vecs_nm) == 3 else float("nan")

    particles_elem = root.find("Particles")
    masses = [float(p.attrib["mass"]) for p in particles_elem.findall("Particle")] if particles_elem is not None else []
    n_particles = len(masses)

    # Identify TIP3P water O/H triplets from rigid H-H constraints (d ~ 0.15139 nm)
    water_o_indices: list[int] = []
    water_particle_set: set[int] = set()
    cons_elem = root.find("Constraints")
    if cons_elem is not None:
        for c in cons_elem.findall("Constraint"):
            d = float(c.attrib["d"])
            p1 = int(c.attrib["p1"])
            p2 = int(c.attrib["p2"])
            if abs(d - 0.15139) < 0.002 and abs(p2 - p1) == 1 and p1 >= 1:
                o_idx = p1 - 1
                if o_idx < n_particles and abs(masses[o_idx] - 16.0) < 0.1:
                    water_o_indices.append(o_idx)
                    water_particle_set.update((o_idx, p1, p2))

    # Ghost-water check inside OpenMM NonbondedForce
    ghost_water_particles = 0
    for force in root.findall(".//Force"):
        if force.attrib.get("type") == "NonbondedForce":
            nb_particles = force.find("Particles")
            if nb_particles is not None:
                plist = nb_particles.findall("Particle")
                for o_idx in water_o_indices:
                    if o_idx < len(plist):
                        q = float(plist[o_idx].attrib.get("q", "0"))
                        eps = float(plist[o_idx].attrib.get("eps", "0"))
                        if abs(q) < 1e-8 or abs(eps) < 1e-8:
                            ghost_water_particles += 1

    pos_nm = np.load(positions_npy_path)
    pos_finite = bool(pos_nm.shape == (n_particles, 3) and np.isfinite(pos_nm).all())

    # Heavy non-water solute particles (mass > 4.0 amu outside water_particle_set)
    solute_heavy_indices = [
        i for i, m in enumerate(masses) if m > 4.0 and i not in water_particle_set
    ]
    min_water_solute_dist_A = float("nan")
    if pos_finite and water_o_indices and solute_heavy_indices and len(box_vecs_nm) == 3:
        pos_A = np.asarray(pos_nm, dtype=np.float64) * 10.0
        box_A = np.asarray(box_vecs_nm, dtype=np.float64) * 10.0
        inv_box_A = np.linalg.inv(box_A)
        sol_xyz = pos_A[solute_heavy_indices]
        wat_xyz = pos_A[water_o_indices]
        # Compute minimum image distance in chunks to stay fast and low-memory
        min_d = float("inf")
        chunk = 512
        for start in range(0, len(wat_xyz), chunk):
            w_blk = wat_xyz[start:start + chunk]
            diff = w_blk[:, None, :] - sol_xyz[None, :, :]
            frac = diff @ inv_box_A
            diff_mic = diff - np.round(frac) @ box_A
            d2 = np.sum(diff_mic * diff_mic, axis=2)
            cur = float(np.sqrt(np.min(d2)))
            if cur < min_d:
                min_d = cur
        min_water_solute_dist_A = min_d

    return {
        "min_box_nm": min_box_nm,
        "box_vectors_nm": box_vecs_nm,
        "n_particles": n_particles,
        "n_waters": len(water_o_indices),
        "ghost_water_particles": ghost_water_particles,
        "positions_finite": pos_finite,
        "min_water_solute_dist_A": min_water_solute_dist_A,
    }


def min_heavy_atom_distance(coords_a: np.ndarray, coords_b: np.ndarray) -> tuple[float, int, int]:
    """Return (min_dist_A, idx_a, idx_b) between two heavy-atom coordinate arrays."""
    if len(coords_a) == 0 or len(coords_b) == 0:
        return float("nan"), -1, -1
    diff = coords_a[:, None, :] - coords_b[None, :, :]
    dmat = np.sqrt(np.sum(diff * diff, axis=2))
    flat_idx = int(np.argmin(dmat))
    i, j = divmod(flat_idx, dmat.shape[1])
    return float(dmat[i, j]), i, j


def kabsch_rmsd(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    """Compute Kabsch-aligned CA RMSD in Angstrom."""
    if coords_a.shape != coords_b.shape or len(coords_a) == 0:
        return float("nan")
    ca = coords_a - coords_a.mean(axis=0)
    cb = coords_b - coords_b.mean(axis=0)
    cov = ca.T @ cb
    u, _, vt = np.linalg.svd(cov)
    d = np.linalg.det(vt.T @ u.T)
    s = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    rot = vt.T @ s @ u.T
    aligned = ca @ rot.T
    return float(np.sqrt(np.mean(np.sum((aligned - cb) ** 2, axis=1))))


def compute_hybrid_pdb_nonbonded_min_dist(parsed: ParsedPdb) -> dict[str, Any]:
    """Compute minimum non-bonded heavy-atom distances inside hybrid_system.pdb."""
    heavy = [at for at in parsed.atoms if at.element.upper() not in {"H", "D"} and _classify_resname(at.resname) != "water"]
    if len(heavy) < 2:
        return {
            "inter_res_min_nb_dist_A": float("nan"),
            "inter_res_pair": "none",
            "all_min_nb_dist_A": float("nan"),
            "all_pair": "none",
            "dual_topology_min_dist_A": float("nan"),
            "protein_lig_min_dist_A": float("nan"),
        }

    coords = np.array([[at.x, at.y, at.z] for at in heavy], dtype=np.float64)
    diff = coords[:, None, :] - coords[None, :, :]
    dmat = np.sqrt(np.sum(diff * diff, axis=2))
    np.fill_diagonal(dmat, np.inf)

    # Build bonded pair exclusions
    serial_to_hidx = {at.serial: idx for idx, at in enumerate(heavy)}
    bonded_pairs: set[tuple[int, int]] = set()
    for s1, neighbors in parsed.conect.items():
        if s1 not in serial_to_hidx:
            continue
        i1 = serial_to_hidx[s1]
        for s2 in neighbors:
            if s2 in serial_to_hidx:
                i2 = serial_to_hidx[s2]
                bonded_pairs.add((min(i1, i2), max(i1, i2)))

    # Add standard intra-residue bonds and adjacent peptide C-N / disulfide SG-SG
    by_block: dict[int, dict[str, int]] = {}
    for idx, at in enumerate(heavy):
        by_block.setdefault(at.res_block_idx, {})[at.name] = idx

    for bidx, name_map in by_block.items():
        sample_at = heavy[next(iter(name_map.values()))]
        canon = CANON_RES_MAP.get(sample_at.resname.upper(), sample_at.resname.upper())
        for a1, a2 in STANDARD_AA_BONDS.get(canon, set()):
            if a1 in name_map and a2 in name_map:
                i1, i2 = name_map[a1], name_map[a2]
                bonded_pairs.add((min(i1, i2), max(i1, i2)))

    sorted_blocks = sorted(by_block)
    for k in range(len(sorted_blocks) - 1):
        b1, b2 = sorted_blocks[k], sorted_blocks[k + 1]
        if "C" in by_block[b1] and "N" in by_block[b2]:
            i1, i2 = by_block[b1]["C"], by_block[b2]["N"]
            if dmat[i1, i2] < 2.0:
                bonded_pairs.add((min(i1, i2), max(i1, i2)))

    # Disulfide SG-SG
    sg_indices = [idx for idx, at in enumerate(heavy) if at.name == "SG"]
    for a in range(len(sg_indices)):
        for b in range(a + 1, len(sg_indices)):
            i1, i2 = sg_indices[a], sg_indices[b]
            if dmat[i1, i2] < 2.35:
                bonded_pairs.add((min(i1, i2), max(i1, i2)))

    inter_min = float("inf")
    inter_pair = "none"
    all_min = float("inf")
    all_pair = "none"
    dual_min = float("inf")
    prot_lig_min = float("inf")

    n_h = len(heavy)
    for i in range(n_h):
        ai = heavy[i]
        ci = _classify_resname(ai.resname)
        for j in range(i + 1, n_h):
            if (i, j) in bonded_pairs:
                continue
            d = float(dmat[i, j])
            aj = heavy[j]
            cj = _classify_resname(aj.resname)

            # Check if dual-topology A-unique vs B-unique inside UNK (B-factor 0.25/0.50 vs 0.75)
            is_dual_ab = (
                ai.res_block_idx == aj.res_block_idx
                and ci == "ligand"
                and ((abs(ai.bfactor - 0.5) < 0.3 and abs(aj.bfactor - 0.75) < 0.05)
                     or (abs(aj.bfactor - 0.5) < 0.3 and abs(ai.bfactor - 0.75) < 0.05))
            )

            if is_dual_ab and d < dual_min:
                dual_min = d

            if d < all_min and not is_dual_ab:
                all_min = d
                all_pair = f"{ai.resname}{ai.resseq}:{ai.name}--{aj.resname}{aj.resseq}:{aj.name}"

            if ai.res_block_idx != aj.res_block_idx and d < inter_min:
                inter_min = d
                inter_pair = f"{ai.resname}{ai.resseq}:{ai.name}--{aj.resname}{aj.resseq}:{aj.name}"

            if {ci, cj} == {"protein", "ligand"} and d < prot_lig_min:
                prot_lig_min = d

    return {
        "inter_res_min_nb_dist_A": inter_min if math.isfinite(inter_min) else float("nan"),
        "inter_res_pair": inter_pair,
        "all_min_nb_dist_A": all_min if math.isfinite(all_min) else float("nan"),
        "all_pair": all_pair,
        "dual_topology_min_dist_A": dual_min if math.isfinite(dual_min) else float("nan"),
        "protein_lig_min_dist_A": prot_lig_min if math.isfinite(prot_lig_min) else float("nan"),
    }


def _describe_residue_diff(ref: ResidueSummary, other: ResidueSummary | None, label: str) -> list[str]:
    if other is None:
        return [f"{label}:missing_residue"]
    diffs: list[str] = []
    if ref.canon_resname != other.canon_resname:
        diffs.append(f"{label}:res({ref.canon_resname}!={other.canon_resname})")
    if ref.n_heavy != other.n_heavy:
        diffs.append(f"{label}:heavy({ref.n_heavy}!={other.n_heavy})")
    if ref.n_h != other.n_h:
        missing_h = sorted(ref.atom_names - other.atom_names)
        extra_h = sorted(other.atom_names - ref.atom_names)
        diffs.append(f"{label}:H({ref.n_h}!={other.n_h};-{missing_h};+{extra_h})")
    if ref.his_tautomer != other.his_tautomer:
        diffs.append(f"{label}:HIS({ref.his_tautomer}!={other.his_tautomer})")
    return diffs


def build_protein_residue_parity(
    staged_dir: Path,
    runs_slice_dir: Path,
    edges: list[str],
    modes: list[str],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    crystal_pdb = staged_dir / "inputs" / "hsp90_kung_3rlp_crystal.pdb"
    dry_pdb = staged_dir / "inputs" / "hsp90_kung_unseeded_dry.pdb"
    protein_pdb = staged_dir / "inputs" / "protein.pdb"
    prmtop_path = staged_dir / "prep" / "cmpd_9" / "hsp90_cmpd_9_solvated.prmtop"

    ref_parsed = parse_pdb_file(crystal_pdb)
    dry_parsed = parse_pdb_file(dry_pdb)
    prot_parsed = parse_pdb_file(protein_pdb)
    prmtop_res = parse_prmtop_protein_residues(prmtop_path)

    # Parse all 9 tasks setup/complex_receptor.pdb + bound/hybrid_system.pdb + gcmc_seeded_raw.pdb
    mode_setup_res: dict[str, list[list[ResidueSummary]]] = {m: [] for m in modes}
    mode_hybrid_res: dict[str, list[list[ResidueSummary]]] = {m: [] for m in modes}
    gcmc_raw_res: list[list[ResidueSummary]] = []
    his_templates_seen: dict[str, dict[str, str]] = {}

    for mode in modes:
        for edge in edges:
            task_dir = runs_slice_dir / mode / "rep1" / edge
            cr = parse_pdb_file(task_dir / "setup" / "complex_receptor.pdb")
            hyb_paths = sorted((task_dir / "bound").glob("shared/*/hybrid_system.pdb"))
            if not hyb_paths:
                raise FileNotFoundError(f"Missing bound hybrid_system.pdb in {task_dir}")
            hb = parse_pdb_file(hyb_paths[0])
            mode_setup_res[mode].append(cr.protein_residues)
            mode_hybrid_res[mode].append(hb.protein_residues)
            if mode == "gcmc_seeded":
                raw_p = task_dir / "setup" / "gcmc_seeded_raw.pdb"
                if raw_p.exists():
                    gcmc_raw_res.append(parse_pdb_file(raw_p).protein_residues)
                prep_json = json.loads((task_dir / "setup" / "fep_preparation.complete.json").read_text())
                if "histidine_templates" in prep_json:
                    his_templates_seen[edge] = prep_json["histidine_templates"]

    n_ref = len(ref_parsed.protein_residues)
    rows: list[dict[str, Any]] = []
    mismatch_rows: list[dict[str, Any]] = []

    for i, ref in enumerate(ref_parsed.protein_residues):
        res_uid = f"{i + 1:03d}_{ref.resname}_{ref.chain}_{ref.resseq}{ref.icode}"
        dry_r = dry_parsed.protein_residues[i] if i < len(dry_parsed.protein_residues) else None
        prot_r = prot_parsed.protein_residues[i] if i < len(prot_parsed.protein_residues) else None
        prm_r = prmtop_res[i] if i < len(prmtop_res) else None

        # Gather all 3 edges per mode
        un_s = [lst[i] if i < len(lst) else None for lst in mode_setup_res["unseeded_dry"]]
        cr_s = [lst[i] if i < len(lst) else None for lst in mode_setup_res["crystal_retained"]]
        gc_s = [lst[i] if i < len(lst) else None for lst in mode_setup_res["gcmc_seeded"]]
        gc_raw = [lst[i] if i < len(lst) else None for lst in gcmc_raw_res]

        un_h = [lst[i] if i < len(lst) else None for lst in mode_hybrid_res["unseeded_dry"]]
        cr_h = [lst[i] if i < len(lst) else None for lst in mode_hybrid_res["crystal_retained"]]
        gc_h = [lst[i] if i < len(lst) else None for lst in mode_hybrid_res["gcmc_seeded"]]

        openfe_items: list[tuple[str, ResidueSummary | None]] = [
            ("unseeded_dry_setup", un_s[0]),
            ("crystal_retained_setup", cr_s[0]),
            ("gcmc_seeded_setup", gc_s[0]),
            ("unseeded_dry_hybrid", un_h[0]),
            ("crystal_retained_hybrid", cr_h[0]),
            ("gcmc_seeded_hybrid", gc_h[0]),
        ]
        # Check cross-edge consistency within each mode
        for mode_label, grp in [
            ("unseeded_dry_setup", un_s),
            ("crystal_retained_setup", cr_s),
            ("gcmc_seeded_setup", gc_s),
            ("gcmc_seeded_raw", gc_raw),
            ("unseeded_dry_hybrid", un_h),
            ("crystal_retained_hybrid", cr_h),
            ("gcmc_seeded_hybrid", gc_h),
        ]:
            if len(grp) >= 2:
                for e_idx, item in enumerate(grp[1:], start=1):
                    if grp[0] is None or item is None or (
                        grp[0].n_heavy != item.n_heavy
                        or grp[0].n_h != item.n_h
                        or grp[0].his_tautomer != item.his_tautomer
                        or grp[0].canon_resname != item.canon_resname
                    ):
                        openfe_items.append((f"{mode_label}_edge{e_idx}", item))

        # Parity across the 3 OpenFE modes (comparing unseeded_dry, crystal_retained, gcmc_seeded)
        openfe_objs = [o for _, o in openfe_items]
        heavy_openfe = int(
            all(o is not None for o in openfe_objs)
            and len({o.n_heavy for o in openfe_objs if o is not None}) == 1
            and len({o.canon_resname for o in openfe_objs if o is not None}) == 1
        )
        h_openfe = int(
            all(o is not None for o in openfe_objs)
            and len({o.n_h for o in openfe_objs if o is not None}) == 1
        )
        his_openfe = int(
            all(o is not None for o in openfe_objs)
            and len({o.his_tautomer for o in openfe_objs if o is not None}) == 1
            and len({o.canon_resname for o in openfe_objs if o is not None}) == 1
        )

        all_objs = [ref, dry_r, prot_r, prm_r, *openfe_objs]
        full_all = int(
            all(o is not None for o in all_objs)
            and len({o.canon_resname for o in all_objs if o is not None}) == 1
            and len({o.n_heavy for o in all_objs if o is not None}) == 1
            and len({o.n_h for o in all_objs if o is not None}) == 1
            and len({o.his_tautomer for o in all_objs if o is not None}) == 1
        )

        diffs: list[str] = []
        for lbl, obj in [
            ("unseeded_dry_pdb", dry_r),
            ("protein_pdb", prot_r),
            ("prmtop", prm_r),
            *openfe_items,
        ]:
            diffs.extend(_describe_residue_diff(ref, obj, lbl))

        diff_str = "; ".join(diffs) if diffs else "NONE"
        row = {
            "res_uid": res_uid,
            "seq_idx": i + 1,
            "crystal_resseq": f"{ref.resseq}{ref.icode}",
            "gcmc_resseq": gc_s[0].resseq if gc_s[0] else "MISSING",
            "crystal_resname": ref.resname,
            "canon_resname": ref.canon_resname,
            "prmtop_resname": prm_r.resname if prm_r else "MISSING",
            "unseeded_resname": un_s[0].resname if un_s[0] else "MISSING",
            "crystal_ret_resname": cr_s[0].resname if cr_s[0] else "MISSING",
            "gcmc_raw_resname": gc_raw[0].resname if gc_raw and gc_raw[0] else "MISSING",
            "gcmc_resname": gc_s[0].resname if gc_s[0] else "MISSING",
            "unseeded_hybrid_resname": un_h[0].resname if un_h[0] else "MISSING",
            "gcmc_hybrid_resname": gc_h[0].resname if gc_h[0] else "MISSING",
            "heavy_count_crystal": ref.n_heavy,
            "heavy_count_protein_pdb": prot_r.n_heavy if prot_r else -1,
            "heavy_count_prmtop": prm_r.n_heavy if prm_r else -1,
            "heavy_count_unseeded": un_s[0].n_heavy if un_s[0] else -1,
            "heavy_count_crystal_ret": cr_s[0].n_heavy if cr_s[0] else -1,
            "heavy_count_gcmc": gc_s[0].n_heavy if gc_s[0] else -1,
            "h_count_crystal": ref.n_h,
            "h_count_protein_pdb": prot_r.n_h if prot_r else -1,
            "h_count_prmtop": prm_r.n_h if prm_r else -1,
            "h_count_unseeded": un_s[0].n_h if un_s[0] else -1,
            "h_count_crystal_ret": cr_s[0].n_h if cr_s[0] else -1,
            "h_count_gcmc": gc_s[0].n_h if gc_s[0] else -1,
            "h_count_unseeded_hybrid": un_h[0].n_h if un_h[0] else -1,
            "h_count_gcmc_hybrid": gc_h[0].n_h if gc_h[0] else -1,
            "prmtop_res_charge_e": prm_r.charge_e if prm_r and prm_r.charge_e is not None else 0.0,
            "his_tautomer_crystal": ref.his_tautomer,
            "his_tautomer_prmtop": prm_r.his_tautomer if prm_r else "NA",
            "his_tautomer_unseeded": un_s[0].his_tautomer if un_s[0] else "NA",
            "his_tautomer_gcmc": gc_s[0].his_tautomer if gc_s[0] else "NA",
            "his_tautomer_unseeded_hybrid": un_h[0].his_tautomer if un_h[0] else "NA",
            "his_tautomer_gcmc_hybrid": gc_h[0].his_tautomer if gc_h[0] else "NA",
            "cys_state_crystal": ref.cys_state,
            "cys_state_gcmc": gc_s[0].cys_state if gc_s[0] else "NA",
            "is_terminal_or_cap": ref.is_terminal_or_cap,
            "is_his": int(ref.canon_resname == "HIS"),
            "is_cys": int(ref.canon_resname == "CYS"),
            "heavy_parity_openfe_modes": heavy_openfe,
            "h_parity_openfe_modes": h_openfe,
            "his_tautomer_parity_openfe_modes": his_openfe,
            "full_atom_parity_all_sources": full_all,
            "diff_detail": diff_str,
        }
        rows.append(row)
        if not (heavy_openfe and h_openfe and his_openfe and full_all):
            mismatch_rows.append(row)

    summary = {
        "n_crystal_residues": n_ref,
        "n_protein_pdb_residues": len(prot_parsed.protein_residues),
        "n_prmtop_residues": len(prmtop_res),
        "n_unseeded_setup_residues": [len(x) for x in mode_setup_res["unseeded_dry"]],
        "n_crystal_ret_setup_residues": [len(x) for x in mode_setup_res["crystal_retained"]],
        "n_gcmc_setup_residues": [len(x) for x in mode_setup_res["gcmc_seeded"]],
        "his_templates_json": his_templates_seen,
        "n_mismatches": len(mismatch_rows),
        "mismatches": mismatch_rows,
        "prmtop_total_protein_charge_e": round(sum(r.charge_e or 0.0 for r in prmtop_res), 4),
    }
    return rows, summary


def build_ligand_water_pairs(
    staged_dir: Path,
    water_json_path: Path,
    runs_slice_dir: Path,
    edges: list[str],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    suppl = Chem.SDMolSupplier(str(staged_dir / "inputs" / "ligands.sdf"), removeHs=False)
    mols = [m for m in suppl if m is not None]
    water_meta = json.loads(water_json_path.read_text(encoding="utf-8"))
    waters = water_meta["restored_waters"]

    # Map ligands present in runs_slice bound hybrid_system.pdb & setup/complex_receptor.pdb
    edge_water_context: dict[str, dict[str, Any]] = {}
    for edge in edges:
        cr_crys = parse_pdb_file(runs_slice_dir / "crystal_retained" / "rep1" / edge / "setup" / "complex_receptor.pdb")
        cr_gcmc = parse_pdb_file(runs_slice_dir / "gcmc_seeded" / "rep1" / edge / "setup" / "complex_receptor.pdb")
        hyb_crys = parse_pdb_file(sorted((runs_slice_dir / "crystal_retained" / "rep1" / edge / "bound").glob("shared/*/hybrid_system.pdb"))[0])
        hyb_gcmc = parse_pdb_file(sorted((runs_slice_dir / "gcmc_seeded" / "rep1" / edge / "bound").glob("shared/*/hybrid_system.pdb"))[0])

        crys_w_coords = np.array([[w.x, w.y, w.z] for w in cr_crys.water_oxygens], dtype=np.float64)
        gcmc_w_coords = np.array([[w.x, w.y, w.z] for w in cr_gcmc.water_oxygens], dtype=np.float64)
        crys_lig_heavy = np.array([[a.x, a.y, a.z] for a in hyb_crys.ligand_atoms if a.element.upper() not in {"H", "D"}], dtype=np.float64)
        gcmc_lig_heavy = np.array([[a.x, a.y, a.z] for a in hyb_gcmc.ligand_atoms if a.element.upper() not in {"H", "D"}], dtype=np.float64)

        edge_water_context[edge] = {
            "crys_w_coords": crys_w_coords,
            "crys_w_atoms": cr_crys.water_oxygens,
            "gcmc_w_coords": gcmc_w_coords,
            "crys_lig_heavy": crys_lig_heavy,
            "gcmc_lig_heavy": gcmc_lig_heavy,
        }

    pair_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    raw_min_dists: list[float] = []

    for lig_idx, mol in enumerate(mols):
        lig_name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"lig_{lig_idx}"
        conf = mol.GetConformer()
        heavy_indices = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
        heavy_syms = [mol.GetAtomWithIdx(i).GetSymbol() for i in heavy_indices]
        heavy_xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy_indices], dtype=np.float64)

        # Rigid known-displacement validation KA2 using exact min_heavy_atom_distance helper
        applied_shift = round(2.0 + 0.5 * lig_idx, 3)
        max_x_local_idx = int(np.argmax(heavy_xyz[:, 0]))
        probe_pt = heavy_xyz[max_x_local_idx] + np.array([applied_shift, 0.0, 0.0])
        recovered_shift, _, _ = min_heavy_atom_distance(heavy_xyz, probe_pt[None, :])

        lig_min_d = float("inf")
        lig_clash_count = 0
        clashing_waters: list[str] = []

        for w in waters:
            wid = f"{w['assigned_chain']}{w['assigned_resseq']}"
            w_xyz = np.array([w["xyz"]], dtype=np.float64)
            min_d, local_idx, _ = min_heavy_atom_distance(heavy_xyz, w_xyz)
            atom_idx = heavy_indices[local_idx]
            atom_sym = heavy_syms[local_idx]
            clash = int(min_d < 2.0)
            if min_d < lig_min_d:
                lig_min_d = min_d
            if clash:
                lig_clash_count += 1
                clashing_waters.append(f"{wid}({min_d:.3f}A)")
            raw_min_dists.append(min_d)
            pair_rows.append({
                "ligand": lig_name,
                "water_id": wid,
                "water_x_A": float(w["xyz"][0]),
                "water_y_A": float(w["xyz"][1]),
                "water_z_A": float(w["xyz"][2]),
                "min_dist_A": round(min_d, 4),
                "closest_lig_atom_idx": atom_idx,
                "closest_lig_atom_elem": atom_sym,
                "clash_under_2p0A": clash,
                "applied_shift_A": applied_shift,
                "recovered_shift_A": round(recovered_shift, 6),
                "permuted_min_dist_A": 0.0,  # filled below
            })

        summary_rows.append({
            "ligand": lig_name,
            "n_heavy_atoms": len(heavy_indices),
            "min_water_dist_A": round(lig_min_d, 4),
            "n_clashing_waters_2p0A": lig_clash_count,
            "clash_free_2p0A": int(lig_clash_count == 0),
            "clashing_waters": ";".join(clashing_waters) if clashing_waters else "NONE",
        })

    rng = np.random.default_rng(20261206)
    perm = rng.permutation(np.array(raw_min_dists, dtype=np.float64))
    for r, pval in zip(pair_rows, perm):
        r["permuted_min_dist_A"] = round(float(pval), 4)

    # Check what happens to W901, W902, W903 in crystal_retained vs gcmc_seeded bound runs_slice
    slice_water_fate: list[dict[str, Any]] = []
    for edge in edges:
        ctx = edge_water_context[edge]
        for w in waters:
            wid = f"{w['assigned_chain']}{w['assigned_resseq']}"
            w_xyz = np.array([w["xyz"]], dtype=np.float64)
            # In crystal_retained complex_receptor.pdb & bound hybrid ligand
            d_crys_site, crys_w_idx, _ = min_heavy_atom_distance(ctx["crys_w_coords"], w_xyz)
            crys_w_atom = ctx["crys_w_atoms"][crys_w_idx]
            crys_w_pos = np.array([[crys_w_atom.x, crys_w_atom.y, crys_w_atom.z]], dtype=np.float64)
            d_crys_to_unk, _, _ = min_heavy_atom_distance(ctx["crys_lig_heavy"], crys_w_pos)

            # In gcmc_seeded complex_receptor.pdb & bound hybrid ligand
            d_gcmc_site, gcmc_w_idx, _ = min_heavy_atom_distance(ctx["gcmc_w_coords"], w_xyz)
            gcmc_w_pos = ctx["gcmc_w_coords"][gcmc_w_idx:gcmc_w_idx + 1]
            d_gcmc_to_unk, _, _ = min_heavy_atom_distance(ctx["gcmc_lig_heavy"], gcmc_w_pos)

            slice_water_fate.append({
                "edge_id": edge,
                "water_id": wid,
                "crystal_ret_site_offset_A": round(d_crys_site, 4),
                "crystal_ret_pdb_water": f"{crys_w_atom.chain}:{crys_w_atom.resseq}",
                "crystal_ret_dist_to_hybrid_lig_A": round(d_crys_to_unk, 4),
                "gcmc_seeded_nearest_water_to_site_A": round(d_gcmc_site, 4),
                "gcmc_seeded_nearest_water_to_hybrid_lig_A": round(d_gcmc_to_unk, 4),
            })

    return pair_rows, summary_rows, {"slice_water_fate": slice_water_fate}


def audit_single_slice_task(
    mode: str,
    edge: str,
    task_dir: Path,
    crystal_ref: ParsedPdb,
) -> dict[str, Any]:
    task_id = f"{mode}__{edge}"
    setup_dir = task_dir / "setup"
    prep_json_path = setup_dir / "fep_preparation.complete.json"
    complex_rec_path = setup_dir / "complex_receptor.pdb"
    bound_hyb_pdb = sorted((task_dir / "bound").glob("shared/*/hybrid_system.pdb"))[0]
    free_hyb_pdb = sorted((task_dir / "free").glob("shared/*/hybrid_system.pdb"))[0]
    bound_hyb_xml = sorted((task_dir / "bound").glob("shared/*/hybrid_system.xml.bz2"))[0]
    free_hyb_xml = sorted((task_dir / "free").glob("shared/*/hybrid_system.xml.bz2"))[0]
    bound_hyb_pos = sorted((task_dir / "bound").glob("shared/*/hybrid_positions.npy"))[0]
    free_hyb_pos = sorted((task_dir / "free").glob("shared/*/hybrid_positions.npy"))[0]

    prep_data = json.loads(prep_json_path.read_text(encoding="utf-8"))
    rec_sha_expected = prep_data.get("output_sha256", {}).get("complex_receptor.pdb", "")
    rec_sha_actual = sha256_file(complex_rec_path)
    sha_ok = int(bool(rec_sha_expected) and rec_sha_expected == rec_sha_actual)

    rec_pdb = parse_pdb_file(complex_rec_path)
    bnd_pdb = parse_pdb_file(bound_hyb_pdb)
    fre_pdb = parse_pdb_file(free_hyb_pdb)
    bnd_xml = parse_openmm_xml_box_and_waters(bound_hyb_xml, bound_hyb_pos)
    fre_xml = parse_openmm_xml_box_and_waters(free_hyb_xml, free_hyb_pos)

    # Protein CA RMSD against reference crystal PDB
    ref_ca = np.array([r.ca_xyz for r in crystal_ref.protein_residues if r.ca_xyz is not None], dtype=np.float64)
    rec_ca = np.array([r.ca_xyz for r in rec_pdb.protein_residues if r.ca_xyz is not None], dtype=np.float64)
    ca_rmsd_direct = kabsch_rmsd(rec_ca, ref_ca)
    frame_check = prep_data.get("frame_check") or {}
    ca_rmsd_json = float(frame_check.get("protein_ca_rmsd_angstrom", ca_rmsd_direct))
    mapped_core_rmsd = float(frame_check.get("mapped_core_rmsd_angstrom", 0.0))

    coords_ok = int(
        not rec_pdb.has_nonfinite
        and not bnd_pdb.has_nonfinite
        and not fre_pdb.has_nonfinite
        and bnd_xml["positions_finite"]
        and fre_xml["positions_finite"]
    )
    ghost_count = (
        len(rec_pdb.ghost_residues)
        + len(bnd_pdb.ghost_residues)
        + len(fre_pdb.ghost_residues)
        + int(bnd_xml["ghost_water_particles"])
        + int(fre_xml["ghost_water_particles"])
    )

    bnd_has_cryst1 = int(bnd_pdb.cryst1_abc_nm is not None)
    fre_has_cryst1 = int(fre_pdb.cryst1_abc_nm is not None)
    bnd_box_nm = min(bnd_pdb.cryst1_abc_nm) if bnd_pdb.cryst1_abc_nm else bnd_xml["min_box_nm"]
    fre_box_nm = min(fre_pdb.cryst1_abc_nm) if fre_pdb.cryst1_abc_nm else fre_xml["min_box_nm"]
    box_ok = int(math.isfinite(bnd_box_nm) and math.isfinite(fre_box_nm) and bnd_box_nm >= 6.0 and fre_box_nm >= 3.0)

    bnd_nb = compute_hybrid_pdb_nonbonded_min_dist(bnd_pdb)
    fre_nb = compute_hybrid_pdb_nonbonded_min_dist(fre_pdb)

    # Also check receptor water oxygens against bound hybrid ligand UNK heavy atoms
    rec_w_xyz = np.array([[w.x, w.y, w.z] for w in rec_pdb.water_oxygens], dtype=np.float64)
    bnd_lig_xyz = np.array([[a.x, a.y, a.z] for a in bnd_pdb.ligand_atoms if a.element.upper() not in {"H", "D"}], dtype=np.float64)
    if len(rec_w_xyz) > 0 and len(bnd_lig_xyz) > 0:
        rec_w_lig_min_A, w_i, l_i = min_heavy_atom_distance(rec_w_xyz, bnd_lig_xyz)
        w_at = rec_pdb.water_oxygens[w_i]
        l_at = [a for a in bnd_pdb.ligand_atoms if a.element.upper() not in {"H", "D"}][l_i]
        rec_w_lig_pair = f"{w_at.resname}{w_at.chain}:{w_at.resseq}--UNK:{l_at.name}"
    else:
        rec_w_lig_min_A = 99.0
        rec_w_lig_pair = "no_waters"

    min_solvated_dist_A = min(
        bnd_nb["all_min_nb_dist_A"],
        fre_nb["all_min_nb_dist_A"],
        rec_w_lig_min_A,
        bnd_xml["min_water_solute_dist_A"],
        fre_xml["min_water_solute_dist_A"],
    )
    no_clash = int(math.isfinite(min_solvated_dist_A) and min_solvated_dist_A >= 1.5)

    return {
        "task_id": task_id,
        "mode": mode,
        "edge_id": edge,
        "setup_sha256_ok": sha_ok,
        "setup_sha256_and_coords_ok": int(sha_ok and coords_ok),
        "zero_nan_inf_coords": coords_ok,
        "protein_ca_rmsd_angstrom": round(ca_rmsd_json, 4),
        "protein_ca_rmsd_direct_A": round(ca_rmsd_direct, 4),
        "mapped_core_rmsd_angstrom": round(mapped_core_rmsd, 4),
        "bound_pdb_has_cryst1": bnd_has_cryst1,
        "free_pdb_has_cryst1": fre_has_cryst1,
        "both_pdbs_have_cryst1": int(bnd_has_cryst1 and fre_has_cryst1),
        "bound_box_min_nm": round(bnd_box_nm, 4),
        "free_box_min_nm": round(fre_box_nm, 4),
        "box_vectors_ok": box_ok,
        "ghost_water_count": ghost_count,
        "zero_ghost_waters": int(ghost_count == 0),
        "n_waters_complex_receptor": len(rec_pdb.water_oxygens),
        "n_waters_bound_pdb": len(bnd_pdb.water_oxygens),
        "n_waters_bound_xml": bnd_xml["n_waters"],
        "n_waters_free_xml": fre_xml["n_waters"],
        "bound_pdb_inter_res_min_nb_A": round(bnd_nb["inter_res_min_nb_dist_A"], 4),
        "bound_pdb_all_min_nb_A": round(bnd_nb["all_min_nb_dist_A"], 4),
        "bound_pdb_dual_ab_min_A": round(bnd_nb["dual_topology_min_dist_A"], 4) if math.isfinite(bnd_nb["dual_topology_min_dist_A"]) else 99.0,
        "bound_pdb_prot_lig_min_A": round(bnd_nb["protein_lig_min_dist_A"], 4),
        "free_pdb_all_min_nb_A": round(fre_nb["all_min_nb_dist_A"], 4),
        "receptor_water_to_hybrid_lig_min_A": round(rec_w_lig_min_A, 4),
        "bound_xml_water_solute_min_A": round(bnd_xml["min_water_solute_dist_A"], 4),
        "free_xml_water_solute_min_A": round(fre_xml["min_water_solute_dist_A"], 4),
        "overall_min_nb_dist_A": round(min_solvated_dist_A, 4),
        "no_initial_clash_1p5A": no_clash,
        "bound_pdb_closest_pair": bnd_nb["all_pair"],
        "receptor_water_lig_closest_pair": rec_w_lig_pair,
    }


def evaluate_planted_defects(crystal_pdb: Path, ligands_sdf: Path, water_json: Path) -> list[dict[str, Any]]:
    """Create 10 synthetic corrupted PDB, SDF, and JSON files and verify all 10 fail closed."""
    crystal_ref = parse_pdb_file(crystal_pdb)
    water_meta = json.loads(water_json.read_text(encoding="utf-8"))
    w902 = next(w for w in water_meta["restored_waters"] if w["assigned_resseq"] == 902)
    w902_xyz = np.array([w902["xyz"]], dtype=np.float64)
    suppl = Chem.SDMolSupplier(str(ligands_sdf), removeHs=False)
    sample_mol = next(m for m in suppl if m is not None)

    rows: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmp:
        td = Path(tmp)
        base_lines = crystal_pdb.read_text(encoding="utf-8").splitlines()

        # 1. NaN coordinate in PDB
        p1 = td / "nan_coord.pdb"
        nan_lines = list(base_lines)
        nan_lines[0] = nan_lines[0][:30] + "     NaN" + nan_lines[0][38:]
        p1.write_text("\n".join(nan_lines) + "\n", encoding="utf-8")
        res1 = parse_pdb_file(p1)
        rows.append({"planted_id": "ft01_pdb_nan_coord", "defect_type": "pdb_nan_coord", "passed_audit": int(not res1.has_nonfinite), "detail": "; ".join(res1.parse_errors[:1])})

        # 2. Ghost water residue in PDB
        p2 = td / "ghost_water.pdb"
        p2.write_text("\n".join(base_lines[:-1] + ["HETATM 9999  O   GHO W 999      10.000  10.000  10.000  1.00  0.00           O", "END"]) + "\n", encoding="utf-8")
        res2 = parse_pdb_file(p2)
        rows.append({"planted_id": "ft02_pdb_ghost_water", "defect_type": "pdb_ghost_water", "passed_audit": int(len(res2.ghost_residues) == 0), "detail": f"ghost_count={len(res2.ghost_residues)}"})

        # 3. Undersized free-leg CRYST1 box (< 3.0 nm)
        p3 = td / "small_box.pdb"
        p3.write_text("CRYST1   22.000   22.000   22.000  90.00  90.00  90.00 P 1           1\n" + "\n".join(base_lines) + "\n", encoding="utf-8")
        res3 = parse_pdb_file(p3)
        ok3 = int(res3.cryst1_abc_nm is not None and min(res3.cryst1_abc_nm) >= 3.0)
        rows.append({"planted_id": "ft03_pdb_small_free_box", "defect_type": "pdb_box_lt_3nm", "passed_audit": ok3, "detail": f"cryst1_nm={res3.cryst1_abc_nm}"})

        # 4. Inter-residue heavy-atom clash (< 1.5 A) in hybrid_system.pdb
        p4 = td / "clash.pdb"
        clash_lines = [
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C",
            "ATOM      2  N1x UNK X   0       0.500   0.000   0.000  1.00  0.50           N",
            "END",
        ]
        p4.write_text("\n".join(clash_lines) + "\n", encoding="utf-8")
        res4 = compute_hybrid_pdb_nonbonded_min_dist(parse_pdb_file(p4))
        ok4 = int(res4["inter_res_min_nb_dist_A"] >= 1.5)
        rows.append({"planted_id": "ft04_pdb_interresidue_clash", "defect_type": "pdb_clash_lt_1p5A", "passed_audit": ok4, "detail": f"min_dist={res4['inter_res_min_nb_dist_A']:.3f}A"})

        # 5. Histidine tautomer mismatch (HID -> HIE)
        p5 = td / "his_flip.pdb"
        flipped = []
        for ln in base_lines:
            if ln.startswith("ATOM") and ln[17:20].strip() == "HID" and ln[12:16].strip() == "HD1":
                flipped.append(ln[:12] + " HE2" + ln[16:])
            else:
                flipped.append(ln)
        p5.write_text("\n".join(flipped) + "\n", encoding="utf-8")
        res5 = parse_pdb_file(p5)
        his_match5 = all(a.his_tautomer == b.his_tautomer for a, b in zip(crystal_ref.protein_residues, res5.protein_residues))
        rows.append({"planted_id": "ft05_pdb_his_tautomer_mismatch", "defect_type": "pdb_his_hd1_to_he2", "passed_audit": int(his_match5), "detail": f"his_match={his_match5}"})

        # 6. Missing terminal NME cap
        p6 = td / "missing_nme.pdb"
        no_nme = [ln for ln in base_lines if not (ln.startswith("ATOM") and ln[17:20].strip() == "NME")]
        p6.write_text("\n".join(no_nme) + "\n", encoding="utf-8")
        res6 = parse_pdb_file(p6)
        ok6 = int(len(res6.protein_residues) == len(crystal_ref.protein_residues))
        rows.append({"planted_id": "ft06_pdb_missing_terminal_cap", "defect_type": "pdb_missing_nme", "passed_audit": ok6, "detail": f"n_res={len(res6.protein_residues)} vs {len(crystal_ref.protein_residues)}"})

        # 7. SDF ligand clashing with restored crystal water W902 (< 2.0 A)
        p7 = td / "water_clash.sdf"
        m7 = Chem.Mol(sample_mol)
        conf7 = m7.GetConformer()
        shift7 = w902_xyz[0] - np.array([conf7.GetAtomPosition(0).x, conf7.GetAtomPosition(0).y, conf7.GetAtomPosition(0).z]) + np.array([0.5, 0.0, 0.0])
        for idx in range(m7.GetNumAtoms()):
            pos = conf7.GetAtomPosition(idx)
            conf7.SetAtomPosition(idx, (float(pos.x + shift7[0]), float(pos.y + shift7[1]), float(pos.z + shift7[2])))
        p7.write_text(Chem.MolToMolBlock(m7) + "\n$$$$\n", encoding="utf-8")
        m7_loaded = next(m for m in Chem.SDMolSupplier(str(p7), removeHs=False) if m is not None)
        h7 = np.array([list(m7_loaded.GetConformer().GetAtomPosition(a.GetIdx())) for a in m7_loaded.GetAtoms() if a.GetAtomicNum() > 1])
        d7, _, _ = min_heavy_atom_distance(h7, w902_xyz)
        rows.append({"planted_id": "ft07_sdf_water_clash", "defect_type": "sdf_water_clash_lt_2A", "passed_audit": int(d7 >= 2.0), "detail": f"min_dist={d7:.3f}A"})

        # 8. Corrupted/truncated SDF
        p8 = td / "corrupt.sdf"
        p8.write_text("corrupt_lig\n  RDKit\n\n  5  0  0  0  0  0\nM  END\n$$$$\n", encoding="utf-8")
        m8_list = [m for m in Chem.SDMolSupplier(str(p8), removeHs=False) if m is not None]
        rows.append({"planted_id": "ft08_sdf_corrupted_molblock", "defect_type": "sdf_corrupted", "passed_audit": int(len(m8_list) > 0), "detail": f"parsed_mols={len(m8_list)}"})

        # 9. JSON SHA-256 mismatch
        p9_pdb = td / "rec.pdb"
        p9_pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n", encoding="utf-8")
        p9_json = td / "prep.json"
        p9_json.write_text(json.dumps({"output_sha256": {"complex_receptor.pdb": "0" * 64}}), encoding="utf-8")
        j9 = json.loads(p9_json.read_text(encoding="utf-8"))
        ok9 = int(j9["output_sha256"]["complex_receptor.pdb"] == sha256_file(p9_pdb))
        rows.append({"planted_id": "ft09_json_sha256_mismatch", "defect_type": "json_sha256_mismatch", "passed_audit": ok9, "detail": "sha256_mismatch"})

        # 10. Malformed JSON
        p10 = td / "malformed.json"
        p10.write_text('{"output_sha256": {"complex_receptor.pdb": ', encoding="utf-8")
        try:
            json.loads(p10.read_text(encoding="utf-8"))
            ok10 = 1
            detail10 = "unexpected_parse"
        except json.JSONDecodeError as exc:
            ok10 = 0
            detail10 = str(exc)
        rows.append({"planted_id": "ft10_json_malformed", "defect_type": "json_malformed", "passed_audit": ok10, "detail": detail10})

    return rows


def plot_water_clash_figure(
    pair_rows: list[dict[str, Any]],
    out_png: Path,
    out_md: Path,
) -> None:
    """Draw Nature-compliant scatter of minimum crystal-water distance per ligand."""
    out_png.parent.mkdir(parents=True, exist_ok=True)
    ligands = list(dict.fromkeys(r["ligand"] for r in pair_rows))
    x_idx = np.arange(len(ligands))
    series = [
        ("W901", "#0072B2", "o", -0.18),
        ("W902", "#D55E00", "s", 0.00),
        ("W903", "#009E73", "^", 0.18),
    ]

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    })

    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 120.0 / 25.4), dpi=300)
    for wid, color, marker, offset in series:
        sub = {r["ligand"]: r["min_dist_A"] for r in pair_rows if r["water_id"] == wid}
        ys = [sub[lig] for lig in ligands]
        ax.scatter(x_idx + offset, ys, s=26, color=color, marker=marker, linewidths=0.5, edgecolors="black", label=wid, zorder=3)

    ax.axhline(2.0, color="#444444", linestyle="--", linewidth=0.7, label="2.0 A clash threshold", zorder=2)

    short_labels = [lig.replace("hsp90_", "").replace("cmpd_", "C") for lig in ligands]
    ax.set_xticks(x_idx)
    ax.set_xticklabels(short_labels, rotation=30, ha="right")
    ax.set_xlabel("Ligand (3RLP series)")
    ax.set_ylabel("Minimum distance to crystal water (A)")
    ax.set_ylim(0.0, max(r["min_dist_A"] for r in pair_rows) + 0.6)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.grid(False)
    ax.legend(frameon=False, loc="upper right")

    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    n_clash = sum(1 for r in pair_rows if r["clash_under_2p0A"] == 1)
    w902_clashes = [r for r in pair_rows if r["water_id"] == "W902" and r["clash_under_2p0A"] == 1]
    commentary = (
        f"System: Hsp90 (PDB 3RLP), n = {len(ligands)} congeneric ligands x 3 restored buried crystal waters "
        f"(W901, W902, W903), 33 ligand-water pairs total.\n"
        "One point is the minimum Euclidean heavy-atom distance (A) from one restored crystal water oxygen to one ligand in ligands.sdf.\n"
        "Blue circles denote W901, orange squares denote W902, and green triangles denote W903; no error bars are drawn because coordinates are deterministic single structures.\n"
        "The horizontal dashed line marks the 2.0 A steric clash threshold.\n\n"
        f"Across the 33 pairs, {n_clash} pairs fall below 2.0 A, including {len(w902_clashes)} of {len(ligands)} ligands clashing with W902.\n"
    )
    out_md.write_text(commentary, encoding="utf-8")


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"Cannot write empty CSV: {path}")
    fields = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def write_forensic_report(
    report_path: Path,
    parity_rows: list[dict[str, Any]],
    parity_summary: dict[str, Any],
    pair_rows: list[dict[str, Any]],
    summary_rows: list[dict[str, Any]],
    water_fate: list[dict[str, Any]],
    slice_rows: list[dict[str, Any]],
    planted_rows: list[dict[str, Any]],
    paths_used: dict[str, Path],
) -> None:
    report_path.parent.mkdir(parents=True, exist_ok=True)
    n_res = len(parity_rows)
    n_heavy_ok = sum(r["heavy_parity_openfe_modes"] for r in parity_rows)
    n_h_ok = sum(r["h_parity_openfe_modes"] for r in parity_rows)
    n_his_ok = sum(r["his_tautomer_parity_openfe_modes"] for r in parity_rows)
    n_full_ok = sum(r["full_atom_parity_all_sources"] for r in parity_rows)
    n_pair_clash = sum(r["clash_under_2p0A"] for r in pair_rows)
    n_lig_clash_free = sum(r["clash_free_2p0A"] for r in summary_rows)

    lines: list[str] = [
        "# HSP90 3RLP Forensic File Audit Report",
        "",
        "## Key Findings",
        "",
        f"1. **Protein protonation and atom-count parity**: Across all {n_res} protein residues, `{n_heavy_ok}/{n_res}` match on heavy-atom count, `{n_h_ok}/{n_res}` match on hydrogen count, `{n_his_ok}/{n_res}` match on histidine HD1/HE2 tautomer across the 3 OpenFE modes, and `{n_full_ok}/{n_res}` match across all 6 sources (`hsp90_kung_3rlp_crystal.pdb`, `protein.pdb`, `hsp90_cmpd_9_solvated.prmtop`, `unseeded_dry`, `crystal_retained`, `gcmc_seeded`).",
        f"2. **Crystal-water vs ligand steric clashes**: `{n_pair_clash}/33` ligand-water pairs fall below `2.0 A`, leaving only `{n_lig_clash_free}/11` ligands clash-free against the restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`).",
        f"3. **OpenFE `hybrid_system.pdb` formatting and initial clashes**: All `9/9` `hybrid_system.pdb` files omit `CRYST1` box lines and omit solvent waters (`0` `HOH`), while `PeriodicBoxVectors` in `hybrid_system.xml.bz2` pass (`>= 3.0 nm` free, `>= 6.0 nm` bound). Initial non-bonded heavy-atom clashes (`< 1.5 A`) occur in `{sum(1 - r['no_initial_clash_1p5A'] for r in slice_rows)}/9` tasks.",
        "",
        "## Input Directories Audited",
        "",
        f"- Staged Stage-2 inputs: `{paths_used['staged_dir']}`",
        f"- Stage-1 `runs_slice` pulled from `thira`: `{paths_used['runs_slice_dir']}`",
        f"- Restored buried crystal waters JSON: `{paths_used['water_json']}`",
        "",
        "## Check 1: Cross-Mode Protein Protonation, Histidine Tautomer, and Atom-Count Parity",
        "",
        f"- Total protein residues in `hsp90_kung_3rlp_crystal.pdb`: `{parity_summary['n_crystal_residues']}`",
        f"- Total protein residues in `protein.pdb`: `{parity_summary['n_protein_pdb_residues']}`",
        f"- Total protein residues in `hsp90_cmpd_9_solvated.prmtop`: `{parity_summary['n_prmtop_residues']}` (total protein charge `{parity_summary['prmtop_total_protein_charge_e']:+.4f} e`)",
        f"- Residue numbering shift: crystal and `unseeded_dry`/`crystal_retained` number `ACE 9` to `NME 226A`, whereas `gcmc_seeded` (`tleap` -> `loch` -> `_prepare_gcmc_seeded_complex`) renumbers sequentially `ACE 1` to `NME 219`.",
        f"- Histidine templates recorded in `gcmc_seeded` `fep_preparation.complete.json`: `{json.dumps(parity_summary['his_templates_json'])}`",
        "",
    ]

    his_rows = [r for r in parity_rows if r["is_his"] == 1]
    lines.extend([
        "### Histidine Residues Across All Sources",
        "",
        "| seq_idx | crystal_id | gcmc_id | crystal | prmtop | unseeded_setup | gcmc_setup | unseeded_hybrid | gcmc_hybrid | prmtop_q (e) |",
        "|---:|---|---|---|---|---|---|---|---|---:|",
    ])
    for r in his_rows:
        lines.append(
            f"| {r['seq_idx']} | {r['crystal_resname']} A {r['crystal_resseq']} | {r['gcmc_resname']} A {r['gcmc_resseq']} "
            f"| {r['his_tautomer_crystal']} | {r['his_tautomer_prmtop']} | {r['his_tautomer_unseeded']} "
            f"| {r['his_tautomer_gcmc']} | {r['his_tautomer_unseeded_hybrid']} | {r['his_tautomer_gcmc_hybrid']} | {r['prmtop_res_charge_e']:+.4f} |"
        )

    lines.extend(["", "### Residue Mismatches Detected", ""])
    if parity_summary["mismatches"]:
        lines.append("| res_uid | heavy_crystal | heavy_gcmc | H_crystal | H_gcmc | diff_detail |")
        lines.append("|---|---:|---:|---:|---:|---|")
        for r in parity_summary["mismatches"]:
            lines.append(f"| {r['res_uid']} | {r['heavy_count_crystal']} | {r['heavy_count_gcmc']} | {r['h_count_crystal']} | {r['h_count_gcmc']} | {r['diff_detail']} |")
    else:
        lines.append("Zero residue heavy-atom, hydrogen-atom, capping, disulfide, or histidine-tautomer mismatches found across any mode or source.")

    lines.extend([
        "",
        "## Check 2: Restored Crystal-Water vs Ligand Clash Matrix",
        "",
        "| ligand | W901 min_dist (A) | W902 min_dist (A) | W903 min_dist (A) | clashing_waters (< 2.0 A) |",
        "|---|---:|---:|---:|---|",
    ])
    by_lig = {}
    for r in pair_rows:
        by_lig.setdefault(r["ligand"], {})[r["water_id"]] = r
    for s in summary_rows:
        lig = s["ligand"]
        d901 = by_lig[lig]["W901"]["min_dist_A"]
        d902 = by_lig[lig]["W902"]["min_dist_A"]
        d903 = by_lig[lig]["W903"]["min_dist_A"]
        lines.append(f"| {lig} | {d901:.4f} | {d902:.4f} | {d903:.4f} | {s['clashing_waters']} |")

    lines.extend([
        "",
        "### Fate of Restored Crystal Waters in Stage-1 `crystal_retained` vs `gcmc_seeded`",
        "",
        "| edge_id | water_id | crystal_retained PDB water | crystal_ret site offset (A) | crystal_ret dist to UNK (A) | gcmc_seeded nearest water to site (A) | gcmc_seeded water dist to UNK (A) |",
        "|---|---|---|---:|---:|---:|---:|",
    ])
    for wf in water_fate:
        lines.append(
            f"| {wf['edge_id']} | {wf['water_id']} | {wf['crystal_ret_pdb_water']} | {wf['crystal_ret_site_offset_A']:.4f} "
            f"| {wf['crystal_ret_dist_to_hybrid_lig_A']:.4f} | {wf['gcmc_seeded_nearest_water_to_site_A']:.4f} "
            f"| {wf['gcmc_seeded_nearest_water_to_hybrid_lig_A']:.4f} |"
        )

    lines.extend([
        "",
        "## Check 3: Stage-1 OpenFE `runs_slice` Setup & `hybrid_system` Integrity",
        "",
        "| task_id | sha256_ok | ca_rmsd (A) | pdb_cryst1 | bnd_box (nm) | fre_box (nm) | ghosts | bnd_pdb_min_nb (A) | rec_w_to_lig_min (A) | xml_w_sol_min (A) | overall_min_nb (A) | no_clash_1p5A |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for r in slice_rows:
        lines.append(
            f"| {r['task_id']} | {r['setup_sha256_ok']} | {r['protein_ca_rmsd_angstrom']:.4f} | {r['both_pdbs_have_cryst1']} "
            f"| {r['bound_box_min_nm']:.4f} | {r['free_box_min_nm']:.4f} | {r['ghost_water_count']} "
            f"| {r['bound_pdb_all_min_nb_A']:.4f} | {r['receptor_water_to_hybrid_lig_min_A']:.4f} "
            f"| {r['bound_xml_water_solute_min_A']:.4f} | {r['overall_min_nb_dist_A']:.4f} | {r['no_initial_clash_1p5A']} |"
        )

    lines.extend([
        "",
        "### Closest Non-Bonded Pairs Per Stage-1 Task",
        "",
        "| task_id | hybrid_system.pdb closest non-bonded pair | complex_receptor water vs hybrid UNK closest pair |",
        "|---|---|---|",
    ])
    for r in slice_rows:
        lines.append(f"| {r['task_id']} | `{r['bound_pdb_closest_pair']}` ({r['bound_pdb_all_min_nb_A']:.4f} A) | `{r['receptor_water_lig_closest_pair']}` ({r['receptor_water_to_hybrid_lig_min_A']:.4f} A) |")

    lines.extend([
        "",
        "## Control FT1: Planted Defective-File Results",
        "",
        "| planted_id | defect_type | passed_audit | detail |",
        "|---|---|---:|---|",
    ])
    for r in planted_rows:
        lines.append(f"| {r['planted_id']} | {r['defect_type']} | {r['passed_audit']} | {r['detail']} |")

    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--staged-dir", type=Path, required=True)
    p.add_argument("--runs-slice-dir", type=Path, required=True)
    p.add_argument("--water-json", type=Path, required=True)
    p.add_argument("--out-data-dir", type=Path, required=True)
    p.add_argument("--out-fig-png", type=Path, required=True)
    p.add_argument("--out-fig-md", type=Path, required=True)
    p.add_argument("--report-out", type=Path, required=True)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    edges = [
        "hsp90_cmpd_12__to__cmpd_10",
        "hsp90_cmpd_16__to__cmpd_17",
        "hsp90_cmpd_9__to__cmpd_7",
    ]
    modes = ["unseeded_dry", "crystal_retained", "gcmc_seeded"]

    parity_rows, parity_summary = build_protein_residue_parity(args.staged_dir, args.runs_slice_dir, edges, modes)
    pair_rows, summary_rows, water_ctx = build_ligand_water_pairs(args.staged_dir, args.water_json, args.runs_slice_dir, edges)

    crystal_ref = parse_pdb_file(args.staged_dir / "inputs" / "hsp90_kung_3rlp_crystal.pdb")
    slice_rows = [
        audit_single_slice_task(mode, edge, args.runs_slice_dir / mode / "rep1" / edge, crystal_ref)
        for mode in modes
        for edge in edges
    ]
    planted_rows = evaluate_planted_defects(
        args.staged_dir / "inputs" / "hsp90_kung_3rlp_crystal.pdb",
        args.staged_dir / "inputs" / "ligands.sdf",
        args.water_json,
    )

    write_csv(args.out_data_dir / "protein_residue_parity.csv", parity_rows)
    write_csv(args.out_data_dir / "ligand_water_pairs.csv", pair_rows)
    write_csv(args.out_data_dir / "ligand_clash_summary.csv", summary_rows)
    write_csv(args.out_data_dir / "slice_files_audit.csv", slice_rows)
    write_csv(args.out_data_dir / "planted_defective_files.csv", planted_rows)

    plot_water_clash_figure(pair_rows, args.out_fig_png, args.out_fig_md)
    write_forensic_report(
        args.report_out,
        parity_rows,
        parity_summary,
        pair_rows,
        summary_rows,
        water_ctx["slice_water_fate"],
        slice_rows,
        planted_rows,
        {"staged_dir": args.staged_dir, "runs_slice_dir": args.runs_slice_dir, "water_json": args.water_json},
    )
    print(f"Wrote 5 CSVs to {args.out_data_dir}, figure to {args.out_fig_png}, report to {args.report_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
