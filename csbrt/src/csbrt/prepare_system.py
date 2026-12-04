#!/usr/bin/env python3
"""Target-agnostic receptor, cofactor, and ligand preparation for csbrt.

Supports single- and multi-chain receptors, non-consecutive residue numbering,
insertion codes, ACE/NME caps, structural ions (NA, ZN, MG, CA, CL, K),
disulfide bridges (CYX), protonation-state templates (HID, HIE, HIP, ASH, GLH,
CYX, CYM, LYN), cofactors via ``--cofactor-sdf``, halogens including iodine in
GAFF2, and four explicit ``--water-mode`` protocols:

* ``unseeded_dry``: strip all crystallographic waters before ``tleap solvateOct``;
  sets bound-leg ``gcmc: false``.
* ``crystal_retained``: preserve crystallographic ``HOH``/``WAT``/``SPC`` waters
  (converting ``SPC`` -> ``HOH`` and stripping alternate-location duplicates)
  into the prepared complex before ``tleap solvateOct``; sets ``gcmc: false``.
* ``gcmc_seeded``: prepare for pre-perturbation Loch GCMC equilibration and
  per-replicate frame selection; sets bound-leg ``gcmc: false`` for OpenFE.
* ``gcmc_active``: legacy pre-FEP label for active constant-volume Loch GCMC
  during FEP (refused by OpenFE ``RelativeHybridTopologyProtocol``).
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import time
from typing import Any

import numpy as np
from rdkit import Chem

from pipeline_utils import (
    checkpoint_matches,
    complete_checkpoint,
    implementation_signature,
    invalidate_checkpoint,
    require_file,
    sha256,
    write_json_atomic,
)
from receptor_io import (
    materialize_receptor_pdb,
    openbabel_provenance,
    receptor_format,
)


SAFE_PREFIX = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
WATER_MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded", "gcmc_active")
WATER_NAMES = {"WAT", "HOH", "SPC", "TIP3", "SOL", "DOD"}
STANDARD_AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}
AMBER_PROTONATION_VARIANTS = {
    "HID", "HIE", "HIP",
    "CYX", "CYM",
    "ASH", "GLH", "LYN",
}
CAP_RESIDUES = {"ACE", "NME", "NMA"}
SUPPORTED_PROTEIN_RESIDUES = STANDARD_AMINO_ACIDS | AMBER_PROTONATION_VARIANTS | CAP_RESIDUES
STRUCTURAL_ION_MAP = {
    "NA": ("Na+", "Na+"),
    "NA+": ("Na+", "Na+"),
    "CL": ("Cl-", "Cl-"),
    "CL-": ("Cl-", "Cl-"),
    "K": ("K+", "K+"),
    "K+": ("K+", "K+"),
    "ZN": ("ZN", "ZN"),
    "ZN2+": ("ZN", "ZN"),
    "MG": ("MG", "MG"),
    "MG2+": ("MG", "MG"),
    "CA": ("CA", "CA"),
    "CA2+": ("CA", "CA"),
}
RECEPTOR_NORMALIZATION_VERSION = 4
AMBER_CHARGE_ROUNDING_TOLERANCE = 1.0e-2
LIGAND_POSE_RMSD_TOLERANCE_ANGSTROM = 1.0e-2
DISULFIDE_SG_CUTOFF_ANGSTROM = 2.6


@dataclass
class _PdbAtom:
    record_type: str
    serial: int
    name: str
    altloc: str
    resname: str
    chain: str
    resseq: str
    icode: str
    xyz: tuple[float, float, float]
    occupancy: float
    bfactor: float
    element: str
    raw_line: str


def water_mode_gcmc_enabled(water_mode: str) -> bool:
    """Return whether legacy bound-leg active GCMC is enabled for ``water_mode``."""
    if water_mode not in WATER_MODES:
        raise ValueError(f"Unsupported water_mode {water_mode!r}; expected one of {WATER_MODES}")
    return water_mode == "gcmc_active"


def options(argv: list[str] | None = None, *, default_water_mode: str = "crystal_retained") -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--ligand", type=Path, required=True, help="Single-record SDF")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--cofactor-sdf", type=Path, default=None, help="Optional SDF of cofactors (e.g. GOL)")
    parser.add_argument(
        "--water-mode",
        choices=WATER_MODES,
        default=default_water_mode,
        help="Hydration protocol for receptor waters and bound-leg FEP.",
    )
    parser.add_argument("--ligand-charge", type=int)
    parser.add_argument("--ligand-multiplicity", type=int)
    parser.add_argument("--solvent-padding", type=float, default=10.0)
    parser.add_argument("--gcmc-radius", default="10 A")
    parser.add_argument("--gcmc-frequency", default=None)
    parser.add_argument("--gcmc-num-attempts", type=int, default=None)
    parser.add_argument("--num-ghosts", type=int, default=45)
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Validate and normalize receptor/ligand inputs and write receipt.json without invoking AmberTools.",
    )
    parser.add_argument("--force", action="store_true")
    return parser.parse_args(argv)


def executable(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        raise FileNotFoundError(f"Required executable is not active: {name}")
    return path


def run(command: list[str], *, cwd: Path, log: Path) -> None:
    print("Running:", " ".join(command), flush=True)
    with log.open("w") as handle:
        handle.write(f"[pipeline] command: {shlex.join(command)}\n")
        handle.flush()
        subprocess.run(
            command,
            cwd=cwd,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=True,
            text=True,
        )
    if log.stat().st_size == 0:
        log.write_text("[pipeline] command completed successfully with no console output\n")


def optional_integral_sdf_property(molecule: Chem.Mol, name: str) -> int | None:
    if not molecule.HasProp(name):
        return None
    raw = molecule.GetProp(name).strip()
    if not raw:
        return None
    try:
        numeric = float(raw)
    except ValueError as error:
        raise ValueError(f"Ligand SDF {name!r} is not numeric: {raw!r}") from error
    if not math.isfinite(numeric) or not numeric.is_integer():
        raise ValueError(f"Ligand SDF {name!r} is not an integer: {raw!r}")
    return int(numeric)


def ligand_record(path: Path) -> tuple[Chem.Mol, str, int, int]:
    """Read and validate a single 3D explicit-hydrogen ligand SDF record."""
    records = [
        molecule
        for molecule in Chem.SDMolSupplier(
            str(path), removeHs=False, sanitize=True, strictParsing=True
        )
        if molecule is not None
    ]
    if len(records) != 1:
        raise ValueError(f"Expected exactly one valid ligand in {path}; found {len(records)}")
    return validate_sdf_mol(records[0], source=str(path))


def validate_sdf_mol(molecule: Chem.Mol, *, source: str = "SDF") -> tuple[Chem.Mol, str, int, int]:
    """Validate 3D coordinates, explicit hydrogens, formal charge, and multiplicity."""
    title = ""
    if molecule.HasProp("_Name"):
        title = molecule.GetProp("_Name").strip()
    if not title and molecule.HasProp("ofe-name"):
        title = molecule.GetProp("ofe-name").strip()
    if not title:
        title = Path(source).stem or "MOL"
    if molecule.GetNumConformers() != 1 or not molecule.GetConformer().Is3D():
        raise ValueError(f"Molecule {title!r} in {source} must contain one 3D conformer")
    coordinates = np.asarray(molecule.GetConformer().GetPositions(), dtype=float)
    if coordinates.shape != (molecule.GetNumAtoms(), 3) or not np.isfinite(coordinates).all():
        raise ValueError(f"Molecule {title!r} coordinates are missing or non-finite")
    if any(atom.GetAtomicNum() <= 0 for atom in molecule.GetAtoms()):
        raise ValueError(f"Molecule {title!r} contains a dummy or unknown element")
    explicit_hydrogens = sum(atom.GetAtomicNum() == 1 for atom in molecule.GetAtoms())
    if explicit_hydrogens == 0:
        raise ValueError(f"Molecule {title!r} in {source} has no explicit hydrogens")

    formal_charge = int(Chem.GetFormalCharge(molecule))
    prop_charge = optional_integral_sdf_property(molecule, "charge")
    if prop_charge is not None and prop_charge != formal_charge:
        raise ValueError(
            f"Molecule {title!r} charge metadata ({prop_charge}) does not match its "
            f"molecular graph formal charge ({formal_charge})"
        )
    charge = formal_charge if prop_charge is None else prop_charge

    radical_electrons = sum(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms())
    prop_mult = optional_integral_sdf_property(molecule, "multiplicity")
    multiplicity = (radical_electrons + 1) if prop_mult is None else prop_mult
    if multiplicity < 1:
        raise ValueError(f"Molecule {title!r} multiplicity must be positive; found {multiplicity}")
    if multiplicity > radical_electrons + 1 or (multiplicity - 1 - radical_electrons) % 2:
        raise ValueError(
            f"Molecule {title!r} multiplicity {multiplicity} is incompatible with "
            f"{radical_electrons} explicit radical electrons"
        )
    return molecule, title, charge, multiplicity


def ambertools_provenance() -> tuple[dict[str, object], dict[str, str]]:
    """Fingerprint the AmberTools entry points, backends, and data we execute."""
    commands = {name: executable(name) for name in ("antechamber", "parmchk2", "tleap")}
    roots = {str(Path(path).resolve().parents[1]) for path in commands.values()}
    if len(roots) != 1:
        raise ValueError(f"AmberTools commands resolve to different environments: {commands}")
    root = Path(roots.pop())

    binary_paths = {
        f"entrypoints/{name}": Path(path).resolve()
        for name, path in commands.items()
    }
    binary_paths.update({
        f"backends/{path.name}": path
        for path in sorted((root / "bin" / "wrapped_progs").glob("*"))
        if path.is_file()
    })
    for relative in ("bin/sqm", "bin/teLeap", "amber.sh"):
        path = root / relative
        binary_paths[relative] = path

    data_paths: dict[str, Path] = {
        str(path.relative_to(root)): path
        for path in sorted((root / "dat" / "antechamber").glob("*"))
        if path.is_file()
    }
    for relative in (
        "dat/leap/cmd/leaprc.gaff2",
        "dat/leap/cmd/leaprc.protein.ff14SB",
        "dat/leap/cmd/leaprc.water.tip3p",
        "dat/leap/lib/amino12.lib",
        "dat/leap/lib/aminoct12.lib",
        "dat/leap/lib/aminont12.lib",
        "dat/leap/lib/atomic_ions.lib",
        "dat/leap/lib/solvents.lib",
        "dat/leap/parm/parm10.dat",
        "dat/leap/parm/frcmod.ff14SB",
        "dat/leap/parm/gaff2.dat",
        "dat/leap/parm/frcmod.tip3p",
        "dat/leap/parm/frcmod.ions1lm_126_tip3p",
        "dat/leap/parm/frcmod.ionsjc_tip3p",
        "dat/leap/parm/frcmod.ions234lm_126_tip3p",
    ):
        data_paths[relative] = root / relative

    metadata_paths = sorted((root / "conda-meta").glob("ambertools-*.json"))
    if len(metadata_paths) != 1:
        raise FileNotFoundError(
            f"Expected one AmberTools conda package record under {root}; "
            f"found {len(metadata_paths)}"
        )
    for path in [*binary_paths.values(), *data_paths.values(), *metadata_paths]:
        require_file(path)

    return {
        "environment_root": str(root),
        "resolved_commands": {
            name: str(Path(path).resolve()) for name, path in sorted(commands.items())
        },
        "binary_sha256": {
            name: sha256(path) for name, path in sorted(binary_paths.items())
        },
        "data_sha256": {
            name: sha256(path) for name, path in sorted(data_paths.items())
        },
        "conda_package_record_sha256": {
            path.name: sha256(path) for path in metadata_paths
        },
    }, commands


def _parse_pdb_atom(line: str) -> _PdbAtom:
    if len(line) < 54:
        raise ValueError(f"Truncated PDB atom record: {line.rstrip()!r}")
    record_type = line[:6]
    serial = int(line[6:11].strip() or 0)
    name = line[12:16].strip()
    if not name:
        raise ValueError(f"Blank atom name in PDB record: {line.rstrip()!r}")
    altloc = line[16]
    resname = line[17:20].strip()
    chain = line[21]
    resseq = line[22:26]
    icode = line[26]
    try:
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
    except ValueError as error:
        raise ValueError(f"Invalid coordinates in PDB record: {line.rstrip()!r}") from error
    if not all(math.isfinite(v) for v in (x, y, z)):
        raise ValueError(f"Non-finite coordinates in PDB record: {line.rstrip()!r}")
    occ_str = line[54:60].strip() if len(line) >= 60 else ""
    bfac_str = line[60:66].strip() if len(line) >= 66 else ""
    occupancy = float(occ_str) if occ_str else 1.0
    bfactor = float(bfac_str) if bfac_str else 0.0
    element = line[76:78].strip() if len(line) >= 78 else ""
    if not element:
        element = re.sub(r"[^A-Za-z]", "", name)[:1]
    return _PdbAtom(
        record_type=record_type,
        serial=serial,
        name=name,
        altloc=altloc,
        resname=resname,
        chain=chain,
        resseq=resseq,
        icode=icode,
        xyz=(x, y, z),
        occupancy=occupancy,
        bfactor=bfactor,
        element=element,
        raw_line=line,
    )


def _format_pdb_atom(
    record_type: str,
    serial: int,
    name: str,
    resname: str,
    chain: str,
    resseq: str,
    icode: str,
    xyz: tuple[float, float, float],
    occupancy: float,
    bfactor: float,
    element: str,
) -> str:
    atom_field = f"{name:<4}" if len(name) == 4 else f" {name:<3}"
    return (
        f"{record_type:<6}{serial % 100000:5d} {atom_field} {resname:<3} "
        f"{chain}{resseq:>4}{icode}   "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        f"{occupancy:6.2f}{bfactor:6.2f}          {element:>2}\n"
    )


def _residue_key(atom: _PdbAtom) -> tuple[str, str, str]:
    return (atom.chain, atom.resseq, atom.icode)


def _residue_label(key: tuple[str, str, str]) -> str:
    chain = key[0].strip() or "_"
    return f"{chain}:{key[1].strip()}{key[2].strip()}"


def _normalize_cap_atom_name(resname: str, name: str) -> str:
    if resname == "ACE":
        return {
            "1H": "H1", "2H": "H2", "3H": "H3",
            "HH31": "H1", "HH32": "H2", "HH33": "H3",
        }.get(name, name)
    if resname in {"NME", "NMA"}:
        return {
            "CA": "C", "CH3": "C",
            "1HA": "H1", "2HA": "H2", "3HA": "H3",
            "1HH3": "H1", "2HH3": "H2", "3HH3": "H3",
        }.get(name, name)
    return name


def _infer_residue_protonation(resname: str, atom_names: set[str], key: tuple[str, str, str]) -> str:
    if resname in {"HIS", "HID", "HIE", "HIP"}:
        has_hd1 = "HD1" in atom_names
        has_he2 = "HE2" in atom_names
        if has_hd1 and has_he2:
            return "HIP"
        if has_hd1:
            return "HID"
        if has_he2:
            return "HIE"
        raise ValueError(f"Cannot infer HIS protonation for residue {_residue_label(key)}")
    if resname in {"ASP", "ASH"}:
        return "ASH" if ("HD1" in atom_names or "HD2" in atom_names) else "ASP"
    if resname in {"GLU", "GLH"}:
        return "GLH" if ("HE1" in atom_names or "HE2" in atom_names) else "GLU"
    if resname in {"LYS", "LYN"}:
        if "HZ1" in atom_names and "HZ2" in atom_names and "HZ3" not in atom_names:
            return "LYN"
        return resname
    if resname in {"CYS", "CYX", "CYM"}:
        if resname == "CYM":
            return "CYM"
        if "HG" not in atom_names:
            return "CYX"
        return "CYS"
    if resname == "NMA":
        return "NME"
    return resname


def normalize_receptor(
    source: Path,
    output: Path,
    *,
    water_mode: str = "crystal_retained",
) -> dict[str, object]:
    """Normalize receptor chains, protonation states, caps, ions, and waters for ff14SB/TIP3P."""
    if water_mode not in WATER_MODES:
        raise ValueError(f"Unsupported water_mode {water_mode!r}; expected one of {WATER_MODES}")

    lines = source.read_text().splitlines(keepends=True)
    model_lines = [line for line in lines if line.startswith("MODEL ")]
    if len(model_lines) > 1:
        raise ValueError(
            f"Receptor {source} contains {len(model_lines)} MODEL records; expected a single-model structure"
        )

    # Parse entries preserving explicit TER positions between protein segments.
    protein_segments: list[list[list[_PdbAtom]]] = []
    current_segment: list[list[_PdbAtom]] = []
    residue_index_in_segment: dict[tuple[str, str, str], int] = {}

    ion_residues: list[list[_PdbAtom]] = []
    water_residues: list[list[_PdbAtom]] = []
    water_lookup: dict[tuple[str, str, str, str], int] = {}
    ion_lookup: dict[tuple[str, str, str, str], int] = {}

    altloc_stripped = 0
    seen_protein_atoms: set[tuple[str, str, str, str]] = set()
    seen_other_atoms: set[tuple[str, str, str, str, str]] = set()

    def flush_segment() -> None:
        nonlocal current_segment, residue_index_in_segment
        if current_segment:
            protein_segments.append(current_segment)
            current_segment = []
            residue_index_in_segment = {}

    for line in lines:
        if line.startswith("TER"):
            flush_segment()
            continue
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom = _parse_pdb_atom(line)
        key = _residue_key(atom)

        if atom.altloc not in {" ", "A"}:
            altloc_stripped += 1
            continue

        if atom.resname in WATER_NAMES:
            wkey = (atom.resname, *key)
            atom_uid = ("W", *key, atom.name)
            if atom_uid in seen_other_atoms:
                altloc_stripped += 1
                continue
            seen_other_atoms.add(atom_uid)
            if wkey not in water_lookup:
                water_lookup[wkey] = len(water_residues)
                water_residues.append([])
            water_residues[water_lookup[wkey]].append(atom)
            continue

        ion_key_name = atom.resname.upper()
        if ion_key_name in STRUCTURAL_ION_MAP:
            ikey = (atom.resname, *key)
            atom_uid = ("I", *key, atom.name)
            if atom_uid in seen_other_atoms:
                altloc_stripped += 1
                continue
            seen_other_atoms.add(atom_uid)
            if ikey not in ion_lookup:
                ion_lookup[ikey] = len(ion_residues)
                ion_residues.append([])
            ion_residues[ion_lookup[ikey]].append(atom)
            continue

        if atom.resname not in SUPPORTED_PROTEIN_RESIDUES:
            raise ValueError(
                f"Unsupported receptor residue {atom.resname!r} at {_residue_label(key)}; "
                "pass small molecules/cofactors via --cofactor-sdf"
            )

        atom_uid = (*key, atom.name)
        if atom_uid in seen_protein_atoms:
            if atom.altloc != " ":
                altloc_stripped += 1
                continue
            raise ValueError(f"Duplicate atom {atom.name!r} in residue {_residue_label(key)}")
        seen_protein_atoms.add(atom_uid)

        # Split chains or cap boundaries even when the source PDB lacks TER records.
        if current_segment:
            prev_res = current_segment[-1]
            prev_key = _residue_key(prev_res[0])
            prev_name = prev_res[0].resname
            if key != prev_key:
                if atom.chain != prev_res[0].chain or prev_name in {"NME", "NMA"} or atom.resname == "ACE":
                    flush_segment()
                else:
                    prev_c = next((a.xyz for a in prev_res if a.name == "C"), None)
                    curr_n = atom.xyz if atom.name == "N" else None
                    # Check gap only when C and N are both available; defer if N comes later.
                    if prev_c is not None and curr_n is not None:
                        if math.dist(prev_c, curr_n) > 2.5:
                            flush_segment()

        if key not in residue_index_in_segment:
            residue_index_in_segment[key] = len(current_segment)
            current_segment.append([])
        else:
            existing_resname = current_segment[residue_index_in_segment[key]][0].resname
            if existing_resname != atom.resname:
                raise ValueError(
                    f"Inconsistent residue names for {_residue_label(key)}: "
                    f"{existing_resname} vs {atom.resname}"
                )
        current_segment[residue_index_in_segment[key]].append(atom)

    flush_segment()
    if not protein_segments:
        raise ValueError(f"No receptor protein atoms in {source}")

    # Split any missing-loop gaps detected after all atoms in a residue were read.
    split_segments: list[list[list[_PdbAtom]]] = []
    for segment in protein_segments:
        cur: list[list[_PdbAtom]] = []
        for residue in segment:
            if cur:
                prev_c = next((a.xyz for a in cur[-1] if a.name == "C"), None)
                curr_n = next((a.xyz for a in residue if a.name == "N"), None)
                if prev_c is not None and curr_n is not None and math.dist(prev_c, curr_n) > 2.5:
                    split_segments.append(cur)
                    cur = []
            cur.append(residue)
        if cur:
            split_segments.append(cur)
    protein_segments = split_segments

    all_protein_residues = [res for seg in protein_segments for res in seg]
    explicit_hydrogens = sum(
        1 for res in all_protein_residues for atom in res if atom.element.upper() == "H" or atom.name.startswith("H")
    )
    if explicit_hydrogens == 0:
        raise ValueError(f"Receptor {source} has no explicit hydrogens")

    for res in all_protein_residues:
        rname = res[0].resname
        if rname in CAP_RESIDUES:
            continue
        ca_count = sum(1 for atom in res if atom.name == "CA")
        if ca_count != 1:
            raise ValueError(
                f"Expected one CA in amino acid residue {rname} {_residue_label(_residue_key(res[0]))}; found {ca_count}"
            )

    # Infer protonation states and normalize caps / N-terminal H names.
    histidine_templates: dict[str, str] = {}
    protonation_states: dict[str, list[str]] = {
        "HID": [], "HIE": [], "HIP": [], "ASH": [], "GLH": [], "CYX": [], "CYM": [], "LYN": [],
    }
    cyx_residues: list[tuple[int, str, tuple[float, float, float]]] = []
    renamed_n_terminal_h = 0
    caps_present: dict[str, int] = {"ACE": 0, "NME": 0}
    chains_seen: list[str] = []

    tleap_res_index = 0
    normalized_lines: list[str] = []
    serial = 1

    for segment in protein_segments:
        for res_idx, res in enumerate(segment):
            tleap_res_index += 1
            key = _residue_key(res[0])
            chain_id = key[0]
            if chain_id.strip() and chain_id not in chains_seen:
                chains_seen.append(chain_id)
            orig_resname = res[0].resname
            atom_names = {atom.name for atom in res}
            target_resname = _infer_residue_protonation(orig_resname, atom_names, key)
            label = _residue_label(key)
            if target_resname in {"HID", "HIE", "HIP"}:
                histidine_templates[label] = target_resname
            if target_resname in protonation_states:
                protonation_states[target_resname].append(label)
            if target_resname in {"ACE", "NME"}:
                caps_present[target_resname] += 1
            if target_resname == "CYX":
                sg = next((a.xyz for a in res if a.name == "SG"), None)
                if sg is not None:
                    cyx_residues.append((tleap_res_index, label, sg))

            is_uncapped_nterm = res_idx == 0 and orig_resname not in CAP_RESIDUES
            is_capped_first = res_idx == 1 and segment[0][0].resname == "ACE"
            for atom in res:
                atom_name = _normalize_cap_atom_name(orig_resname, atom.name)
                if is_uncapped_nterm and atom_name == "H" and "H1" not in atom_names:
                    atom_name = "H1"
                    renamed_n_terminal_h += 1
                elif is_capped_first and atom_name == "H1" and "H" not in atom_names:
                    atom_name = "H"
                normalized_lines.append(
                    _format_pdb_atom(
                        "ATOM  ",
                        serial,
                        atom_name,
                        target_resname,
                        atom.chain,
                        atom.resseq,
                        atom.icode,
                        atom.xyz,
                        atom.occupancy,
                        atom.bfactor,
                        atom.element,
                    )
                )
                serial += 1
        last_res = segment[-1][0]
        normalized_lines.append(
            f"TER   {serial % 100000:5d}      { _infer_residue_protonation(last_res.resname, {a.name for a in segment[-1]}, _residue_key(last_res)):<3} "
            f"{last_res.chain}{last_res.resseq:>4}{last_res.icode}\n"
        )
        serial += 1

    # Detect disulfide pairs among CYX residues by SG-SG distance.
    disulfide_bonds: list[dict[str, Any]] = []
    paired: set[int] = set()
    for i in range(len(cyx_residues)):
        if i in paired:
            continue
        idx1, lbl1, xyz1 = cyx_residues[i]
        best_j = None
        best_dist = DISULFIDE_SG_CUTOFF_ANGSTROM + 1.0
        for j in range(i + 1, len(cyx_residues)):
            if j in paired:
                continue
            _, _, xyz2 = cyx_residues[j]
            dist = math.dist(xyz1, xyz2)
            if dist <= DISULFIDE_SG_CUTOFF_ANGSTROM and dist < best_dist:
                best_j = j
                best_dist = dist
        if best_j is not None:
            idx2, lbl2, _ = cyx_residues[best_j]
            paired.add(i)
            paired.add(best_j)
            disulfide_bonds.append(
                {
                    "res1_tleap": idx1,
                    "res2_tleap": idx2,
                    "res1_label": lbl1,
                    "res2_label": lbl2,
                    "sg_distance_angstrom": best_dist,
                }
            )

    ions_recorded: list[dict[str, str]] = []
    for ion_res in ion_residues:
        for atom in ion_res:
            amber_res, amber_atom = STRUCTURAL_ION_MAP[atom.resname.upper()]
            ions_recorded.append(
                {
                    "source_resname": atom.resname,
                    "amber_resname": amber_res,
                    "label": _residue_label(_residue_key(atom)),
                }
            )
            normalized_lines.append(
                _format_pdb_atom(
                    "HETATM",
                    serial,
                    amber_atom,
                    amber_res,
                    atom.chain,
                    atom.resseq,
                    atom.icode,
                    atom.xyz,
                    atom.occupancy,
                    atom.bfactor,
                    atom.element,
                )
            )
            serial += 1
        normalized_lines.append(f"TER   {serial % 100000:5d}\n")
        serial += 1

    # Count deposited crystal waters with at least one oxygen atom.
    valid_waters = [
        wres
        for wres in water_residues
        if any(a.element.upper() == "O" or a.name.startswith("O") for a in wres)
    ]
    n_waters_deposited = len(valid_waters)
    retain_waters = water_mode != "unseeded_dry"
    n_waters_retained = 0
    if retain_waters:
        for wres in valid_waters:
            oxygen = next(
                (a for a in wres if a.element.upper() == "O" or a.name.startswith("O")),
                None,
            )
            if oxygen is None:
                continue
            hydrogens = [a for a in wres if a is not oxygen and (a.element.upper() == "H" or a.name.startswith("H"))]
            ordered_atoms = [(oxygen, "O", "O")]
            if len(hydrogens) >= 2:
                ordered_atoms.append((hydrogens[0], "H1", "H"))
                ordered_atoms.append((hydrogens[1], "H2", "H"))
            for atom, atom_name, elem in ordered_atoms:
                normalized_lines.append(
                    _format_pdb_atom(
                        "HETATM",
                        serial,
                        atom_name,
                        "HOH",
                        atom.chain,
                        atom.resseq,
                        atom.icode,
                        atom.xyz,
                        atom.occupancy,
                        atom.bfactor,
                        elem,
                    )
                )
                serial += 1
            normalized_lines.append(f"TER   {serial % 100000:5d}\n")
            serial += 1
            n_waters_retained += 1

    normalized_lines.append("END\n")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(normalized_lines))

    return {
        "atoms": sum(len(res) for res in all_protein_residues),
        "residues": len(all_protein_residues),
        "c_alpha_atoms": sum(1 for res in all_protein_residues if res[0].resname not in CAP_RESIDUES),
        "chains": chains_seen,
        "chain": chains_seen[0] if len(chains_seen) == 1 else ",".join(chains_seen),
        "segments": len(protein_segments),
        "explicit_hydrogens": explicit_hydrogens,
        "alternate_locations_stripped": altloc_stripped,
        "ter_records": len(protein_segments) + len(ion_residues) + n_waters_retained,
        "caps": caps_present,
        "structural_ions": ions_recorded,
        "disulfide_bonds": disulfide_bonds,
        "histidine_templates": histidine_templates,
        "protonation_states": protonation_states,
        "n_terminal_h_renamed": renamed_n_terminal_h,
        "water_mode": water_mode,
        "n_waters_deposited_pdb": n_waters_deposited,
        "n_waters_retained": n_waters_retained,
    }


def tleap_succeeded(log: Path) -> None:
    matches = re.findall(r"Exiting LEaP: Errors = (\d+); Warnings = (\d+); Notes = (\d+)\.", log.read_text())
    if not matches:
        raise RuntimeError(f"No final LEaP status found in {log}")
    errors, _, _ = map(int, matches[-1])
    if errors:
        raise RuntimeError(f"LEaP reported {errors} errors; inspect {log}")


def sqm_succeeded(log: Path) -> None:
    if "Calculation Completed" not in require_file(log).read_text():
        raise RuntimeError(f"SQM did not report a completed calculation; inspect {log}")


def proper_kabsch_rmsd(reference: np.ndarray, mobile: np.ndarray) -> float:
    if reference.shape != mobile.shape or reference.ndim != 2 or reference.shape[1] != 3:
        raise ValueError("Kabsch coordinate arrays have incompatible shapes")
    centered_reference = reference - reference.mean(axis=0)
    centered_mobile = mobile - mobile.mean(axis=0)
    left, _, right_transpose = np.linalg.svd(centered_mobile.T @ centered_reference)
    if np.linalg.det(left @ right_transpose) < 0:
        left[:, -1] *= -1
    rotation = left @ right_transpose
    difference = centered_mobile @ rotation - centered_reference
    return float(np.sqrt(np.mean(np.sum(difference * difference, axis=1))))


def ligand_chemistry_audit(
    source: Chem.Mol,
    structure: Any,
    ligand: Any,
    *,
    expected_formal_charge: int,
) -> dict[str, object]:
    atoms = list(ligand.atoms)
    source_elements = [atom.GetAtomicNum() for atom in source.GetAtoms()]
    amber_elements = [atom.atomic_number for atom in atoms]
    if amber_elements != source_elements:
        raise ValueError(
            "AMBER ligand element count/order differs from the selected SDF record: "
            f"SDF={source_elements}, AMBER={amber_elements}"
        )

    source_edges = {
        tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
        for bond in source.GetBonds()
    }
    global_to_local = {atom.idx: index for index, atom in enumerate(atoms)}
    amber_edges = {
        tuple(sorted((global_to_local[bond.atom1.idx], global_to_local[bond.atom2.idx])))
        for bond in structure.bonds
        if bond.atom1.idx in global_to_local and bond.atom2.idx in global_to_local
    }
    if amber_edges != source_edges:
        raise ValueError(
            "AMBER ligand connectivity differs from the selected SDF record: "
            f"missing={sorted(source_edges - amber_edges)}, "
            f"extra={sorted(amber_edges - source_edges)}"
        )

    source_hydrogens = sum(number == 1 for number in source_elements)
    amber_hydrogens = sum(number == 1 for number in amber_elements)
    if amber_hydrogens != source_hydrogens:
        raise ValueError(
            f"AMBER ligand has {amber_hydrogens} hydrogens; SDF has {source_hydrogens}"
        )
    partial_charge = float(sum(atom.charge for atom in atoms))
    conserved = math.isclose(
        partial_charge,
        expected_formal_charge,
        abs_tol=AMBER_CHARGE_ROUNDING_TOLERANCE,
    )
    if not conserved:
        raise ValueError(
            f"AMBER ligand partial charges sum to {partial_charge}; expected formal "
            f"charge {expected_formal_charge}"
        )

    source_coordinates = np.asarray(source.GetConformer().GetPositions(), dtype=float)
    amber_coordinates = np.asarray([structure.coordinates[atom.idx] for atom in atoms], dtype=float)
    heavy = np.asarray([number > 1 for number in source_elements], dtype=bool)
    if heavy.sum() < 3:
        raise ValueError("Ligand has fewer than three heavy atoms for a pose-preservation audit")
    pose_rmsd = proper_kabsch_rmsd(source_coordinates[heavy], amber_coordinates[heavy])
    if pose_rmsd > LIGAND_POSE_RMSD_TOLERANCE_ANGSTROM:
        raise ValueError(
            f"AMBER ligand heavy-atom pose changed during preparation: rigid-aligned "
            f"RMSD={pose_rmsd:.6f} A"
        )
    return {
        "atoms": len(atoms),
        "bonds": len(amber_edges),
        "explicit_hydrogens": amber_hydrogens,
        "formal_charge": expected_formal_charge,
        "amber_partial_charge": partial_charge,
        "charge_conserved": conserved,
        "heavy_atom_rigid_aligned_rmsd_angstrom": pose_rmsd,
        "pose_rmsd_tolerance_angstrom": LIGAND_POSE_RMSD_TOLERANCE_ANGSTROM,
    }


def ligand_amber_audit(
    source: Chem.Mol,
    prmtop: Path,
    coordinates: Path,
    *,
    expected_formal_charge: int,
) -> dict[str, object]:
    import parmed as pmd

    structure = pmd.load_file(str(prmtop), str(coordinates))
    xyz = np.asarray(structure.coordinates)
    if xyz.shape != (len(structure.atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Ligand-only AMBER coordinates are missing or non-finite")
    if len(structure.residues) != 1 or structure.residues[0].name != "LIG":
        raise ValueError("Ligand-only AMBER topology must contain exactly one LIG residue")
    return ligand_chemistry_audit(
        source,
        structure,
        structure.residues[0],
        expected_formal_charge=expected_formal_charge,
    )


def amber_audit(
    prmtop: Path,
    coordinates: Path,
    *,
    source_ligand: Chem.Mol,
    expected_ligand_charge: int,
) -> dict[str, object]:
    import parmed as pmd

    structure = pmd.load_file(str(prmtop), str(coordinates))
    xyz = np.asarray(structure.coordinates)
    if xyz.shape != (len(structure.atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Prepared AMBER coordinates are missing or non-finite")
    ligands = [residue for residue in structure.residues if residue.name == "LIG"]
    if len(ligands) != 1:
        raise ValueError(f"Prepared topology contains {len(ligands)} LIG residues")
    waters = [
        residue for residue in structure.residues
        if residue.name in WATER_NAMES and len(residue.atoms) == 3
    ]
    if not waters:
        raise ValueError("Prepared topology contains no three-site waters")
    zero_waters = [
        residue for residue in waters
        if all(abs(atom.charge) < 1.0e-8 and abs(atom.epsilon) < 1.0e-8 for atom in residue.atoms)
    ]
    if zero_waters:
        raise ValueError(f"Prepared topology contains {len(zero_waters)} zero-interaction waters")
    charge = float(sum(atom.charge for atom in structure.atoms))
    if not math.isclose(charge, round(charge), abs_tol=AMBER_CHARGE_ROUNDING_TOLERANCE):
        raise ValueError(f"Non-integral prepared-system charge {charge}")
    if not math.isclose(charge, 0.0, abs_tol=AMBER_CHARGE_ROUNDING_TOLERANCE):
        raise ValueError(f"Prepared system is not neutral: charge={charge}")
    if structure.box is None or len(structure.box) != 6 or not np.isfinite(structure.box).all():
        raise ValueError("Prepared system has no finite periodic box")
    ligand_chemistry = ligand_chemistry_audit(
        source_ligand,
        structure,
        ligands[0],
        expected_formal_charge=expected_ligand_charge,
    )
    return {
        "atoms": len(structure.atoms),
        "residues": len(structure.residues),
        "waters": len(waters),
        "ligand_atoms": len(ligands[0].atoms),
        "total_charge": charge,
        "zero_interaction_waters": len(zero_waters),
        "box": [float(value) for value in structure.box],
        "ligand_chemistry": ligand_chemistry,
    }


def _parameterize_cofactors(
    cofactor_sdf: Path | None,
    output: Path,
    amber_commands: dict[str, str],
) -> list[dict[str, Any]]:
    if cofactor_sdf is None:
        return []
    records = [
        mol
        for mol in Chem.SDMolSupplier(
            str(require_file(cofactor_sdf)), removeHs=False, sanitize=True, strictParsing=True
        )
        if mol is not None
    ]
    if not records:
        raise ValueError(f"Cofactor SDF {cofactor_sdf} contains no valid records")
    cofactors: list[dict[str, Any]] = []
    for idx, mol in enumerate(records, start=1):
        mol, title, charge, mult = validate_sdf_mol(mol, source=f"{cofactor_sdf}#{idx}")
        resname = "GOL" if "glycerol" in title.lower() else f"CF{idx}"
        sdf_path = output / f"cofactor_{idx}.sdf"
        mol2_path = output / f"cofactor_{idx}.mol2"
        frcmod_path = output / f"cofactor_{idx}.frcmod"
        ant_log = output / f"cofactor_{idx}_antechamber.log"
        parm_log = output / f"cofactor_{idx}_parmchk2.log"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(mol)
        writer.close()
        run(
            [
                amber_commands["antechamber"],
                "-i", sdf_path.name,
                "-fi", "sdf",
                "-o", mol2_path.name,
                "-fo", "mol2",
                "-c", "bcc",
                "-nc", str(charge),
                "-m", str(mult),
                "-rn", resname,
                "-at", "gaff2",
            ],
            cwd=output,
            log=ant_log,
        )
        run(
            [
                amber_commands["parmchk2"],
                "-i", mol2_path.name,
                "-f", "mol2",
                "-o", frcmod_path.name,
            ],
            cwd=output,
            log=parm_log,
        )
        cofactors.append(
            {
                "index": idx,
                "title": title,
                "resname": resname,
                "formal_charge": charge,
                "multiplicity": mult,
                "mol2": mol2_path.name,
                "frcmod": frcmod_path.name,
            }
        )
    return cofactors


def main(argv: list[str] | None = None, *, default_water_mode: str = "crystal_retained") -> None:
    started = time.time()
    opt = options(argv, default_water_mode=default_water_mode)
    if not SAFE_PREFIX.fullmatch(opt.prefix):
        raise ValueError(f"Unsafe prefix {opt.prefix!r}")
    if opt.solvent_padding <= 0:
        raise ValueError("--solvent-padding must be positive")

    receptor = require_file(opt.receptor)
    receptor_input_format = receptor_format(receptor)
    receptor_converter = openbabel_provenance(receptor)
    ligand = require_file(opt.ligand)
    molecule, ligand_id, metadata_charge, metadata_multiplicity = ligand_record(ligand)
    charge = metadata_charge if opt.ligand_charge is None else opt.ligand_charge
    if opt.ligand_charge is not None and opt.ligand_charge != metadata_charge:
        raise ValueError(
            f"--ligand-charge {opt.ligand_charge} does not match the selected SDF "
            f"record charge {metadata_charge}"
        )
    multiplicity = (
        metadata_multiplicity
        if opt.ligand_multiplicity is None
        else opt.ligand_multiplicity
    )
    if opt.ligand_multiplicity is not None and opt.ligand_multiplicity != metadata_multiplicity:
        raise ValueError(
            f"--ligand-multiplicity {opt.ligand_multiplicity} does not match the selected "
            f"SDF record multiplicity {metadata_multiplicity}"
        )

    output = opt.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    receptor_source = output / "receptor_source.pdb"
    receptor_original = (
        output / f"receptor_source{receptor.suffix.lower()}"
        if receptor_input_format != "pdb"
        else receptor_source
    )
    receptor_conversion_log = output / "receptor_conversion.log"
    receptor_copy = output / "receptor_input.pdb"
    receipt_path = output / "receipt.json"

    if opt.validate_only:
        if receptor_original.resolve() != receptor.resolve():
            shutil.copy2(receptor, receptor_original)
        receptor_conversion = materialize_receptor_pdb(
            receptor_original, receptor_source, receptor_conversion_log
        )
        receptor_normalization = normalize_receptor(
            receptor_source, receptor_copy, water_mode=opt.water_mode
        )
        receipt = {
            "status": "validated",
            "prefix": opt.prefix,
            "water_mode": opt.water_mode,
            "bound_leg_gcmc": water_mode_gcmc_enabled(opt.water_mode),
            "n_waters_deposited_pdb": receptor_normalization["n_waters_deposited_pdb"],
            "n_waters_retained": receptor_normalization["n_waters_retained"],
            "chains": receptor_normalization["chains"],
            "caps": receptor_normalization["caps"],
            "structural_ions": receptor_normalization["structural_ions"],
            "disulfide_bonds": receptor_normalization["disulfide_bonds"],
            "protonation_states": receptor_normalization["protonation_states"],
            "histidine_templates": receptor_normalization["histidine_templates"],
            "ligand_charge_conservation": {
                "ligand_id": ligand_id,
                "formal_charge": charge,
                "graph_formal_charge": int(Chem.GetFormalCharge(molecule)),
                "conserved": charge == int(Chem.GetFormalCharge(molecule)),
            },
            "gcmc_config": (
                {
                    "gcmc_radius": opt.gcmc_radius,
                    "gcmc_frequency": opt.gcmc_frequency,
                    "gcmc_num_attempts": opt.gcmc_num_attempts,
                    "num_ghosts": opt.num_ghosts,
                }
                if water_mode_gcmc_enabled(opt.water_mode)
                else None
            ),
            "receptor_conversion": receptor_conversion,
        }
        write_json_atomic(receipt_path, receipt)
        print(json.dumps(receipt, indent=2), flush=True)
        return

    ambertools, amber_commands = ambertools_provenance()
    prefix = output / f"{opt.prefix}_solvated"
    ligand_copy = output / "ligand_input.sdf"
    ligand_mol2 = output / "ligand.mol2"
    ligand_frcmod = output / "ligand.frcmod"
    ligand_top = output / "ligand.prmtop"
    ligand_rst = output / "ligand.rst7"
    antechamber_log = output / "antechamber.log"
    parmchk2_log = output / "parmchk2.log"
    sqm_input = output / "sqm.in"
    sqm_log = output / "sqm.out"
    ligand_leap = output / "ligand.in"
    ligand_leap_log = output / "ligand_leap.log"
    complex_leap = output / "solvate.in"
    solvate_stdout_log = output / "solvate.stdout.log"
    leap_log = output / "leap.log"
    final_outputs = [
        prefix.with_suffix(".prmtop"),
        prefix.with_suffix(".inpcrd"),
        prefix.with_suffix(".pdb"),
    ]
    checkpoint_outputs = [
        receptor_original,
        *([] if receptor_original == receptor_source else [receptor_source]),
        receptor_conversion_log,
        receptor_copy,
        ligand_copy,
        ligand_mol2,
        ligand_frcmod,
        ligand_top,
        ligand_rst,
        antechamber_log,
        parmchk2_log,
        sqm_input,
        sqm_log,
        ligand_leap,
        ligand_leap_log,
        complex_leap,
        solvate_stdout_log,
        leap_log,
        receipt_path,
        *final_outputs,
    ]
    signature = {
        "receptor_sha256": sha256(receptor),
        "receptor_source_file": receptor_original.name,
        "receptor_input_format": receptor_input_format,
        "receptor_converter": receptor_converter,
        "ligand_sha256": sha256(ligand),
        "ligand_id": ligand_id,
        "ligand_charge": charge,
        "ligand_multiplicity": multiplicity,
        "cofactor_sdf_sha256": sha256(require_file(opt.cofactor_sdf)) if opt.cofactor_sdf else None,
        "water_mode": opt.water_mode,
        "prefix": opt.prefix,
        "solvent_padding_angstrom": opt.solvent_padding,
        "receptor_normalization_version": RECEPTOR_NORMALIZATION_VERSION,
        "parameterization": {
            "charge_method": "am1-bcc",
            "ligand_force_field": "gaff2",
            "protein_force_field": "ff14SB",
            "water_model": "tip3p",
            "solvation": "solvateOct",
            "ambertools": ambertools,
        },
        "implementation": implementation_signature(
            sources={
                "prepare_system.py": Path(__file__),
                "pipeline_utils.py": Path(__file__).with_name("pipeline_utils.py"),
                "receptor_io.py": Path(__file__).with_name("receptor_io.py"),
            },
            distributions=("ParmEd", "rdkit", "biopython"),
        ),
    }
    marker = output / "preparation.complete.json"
    if not opt.force and checkpoint_matches(
        marker, signature=signature, outputs=checkpoint_outputs
    ):
        amber_audit(
            final_outputs[0],
            final_outputs[1],
            source_ligand=molecule,
            expected_ligand_charge=charge,
        )
        sqm_succeeded(sqm_log)
        tleap_succeeded(ligand_leap_log)
        tleap_succeeded(solvate_stdout_log)
        tleap_succeeded(leap_log)
        print(f"Preparation checkpoint is valid: {marker}", flush=True)
        return
    invalidate_checkpoint(marker)

    if receptor_original.resolve() != receptor.resolve():
        shutil.copy2(receptor, receptor_original)
    receptor_conversion = materialize_receptor_pdb(
        receptor_original, receptor_source, receptor_conversion_log
    )
    receptor_normalization = normalize_receptor(
        receptor_source, receptor_copy, water_mode=opt.water_mode
    )
    shutil.copy2(ligand, ligand_copy)

    parameter_marker = output / "ligand_parameterization.complete.json"
    parameter_outputs = [
        ligand_mol2,
        ligand_frcmod,
        antechamber_log,
        parmchk2_log,
        sqm_input,
        sqm_log,
    ]
    if opt.force or not checkpoint_matches(
        parameter_marker,
        signature=signature,
        outputs=parameter_outputs,
    ):
        invalidate_checkpoint(parameter_marker)
        run(
            [
                amber_commands["antechamber"],
                "-i", ligand_copy.name,
                "-fi", "sdf",
                "-o", ligand_mol2.name,
                "-fo", "mol2",
                "-c", "bcc",
                "-nc", str(charge),
                "-m", str(multiplicity),
                "-rn", "LIG",
                "-at", "gaff2",
            ],
            cwd=output,
            log=antechamber_log,
        )
        run(
            [
                amber_commands["parmchk2"],
                "-i", ligand_mol2.name,
                "-f", "mol2",
                "-o", ligand_frcmod.name,
            ],
            cwd=output,
            log=parmchk2_log,
        )
        sqm_succeeded(sqm_log)
        for path in parameter_outputs:
            require_file(path)
        complete_checkpoint(
            parameter_marker,
            signature=signature,
            outputs=parameter_outputs,
            details={
                "atoms": molecule.GetNumAtoms(),
                "explicit_hydrogens": sum(
                    atom.GetAtomicNum() == 1 for atom in molecule.GetAtoms()
                ),
                "formal_charge": charge,
                "multiplicity": multiplicity,
                "ambertools": ambertools,
            },
        )
    else:
        print(f"Ligand parameter checkpoint is valid: {parameter_marker}", flush=True)
        sqm_succeeded(sqm_log)

    ligand_leap.write_text(
        "source leaprc.gaff2\n"
        "LIG = loadmol2 ligand.mol2\n"
        "loadamberparams ligand.frcmod\n"
        "saveamberparm LIG ligand.prmtop ligand.rst7\n"
        "quit\n"
    )
    run(
        [amber_commands["tleap"], "-f", ligand_leap.name],
        cwd=output,
        log=ligand_leap_log,
    )
    tleap_succeeded(ligand_leap_log)
    ligand_audit = ligand_amber_audit(
        molecule,
        ligand_top,
        ligand_rst,
        expected_formal_charge=charge,
    )

    cofactors = _parameterize_cofactors(opt.cofactor_sdf, output, amber_commands)
    leap_lines = [
        "source leaprc.protein.ff14SB",
        "source leaprc.gaff2",
        "source leaprc.water.tip3p",
        "loadamberparams ligand.frcmod",
    ]
    for cof in cofactors:
        leap_lines.append(f"loadamberparams {cof['frcmod']}")
    leap_lines.append("receptor = loadpdb receptor_input.pdb")
    for bond in receptor_normalization["disulfide_bonds"]:
        leap_lines.append(
            f"bond receptor.{bond['res1_tleap']}.SG receptor.{bond['res2_tleap']}.SG"
        )
    combine_units = ["receptor"]
    for cof in cofactors:
        unit_name = f"COF{cof['index']}"
        leap_lines.append(f"{unit_name} = loadmol2 {cof['mol2']}")
        combine_units.append(unit_name)
    leap_lines.append("LIG = loadmol2 ligand.mol2")
    combine_units.append("LIG")
    leap_lines.extend(
        [
            f"complex = combine {{ {' '.join(combine_units)} }}",
            f"solvateOct complex TIP3PBOX {opt.solvent_padding:.3f}",
            "addionsrand complex Na+ 0",
            "addionsrand complex Cl- 0",
            f"saveamberparm complex {final_outputs[0].name} {final_outputs[1].name}",
            f"savepdb complex {final_outputs[2].name}",
            "quit",
        ]
    )
    complex_leap.write_text("\n".join(leap_lines) + "\n")
    run(
        [amber_commands["tleap"], "-f", complex_leap.name],
        cwd=output,
        log=solvate_stdout_log,
    )
    tleap_succeeded(solvate_stdout_log)
    tleap_succeeded(leap_log)
    for path in [*parameter_outputs, output / "ligand.prmtop", output / "ligand.rst7", *final_outputs]:
        require_file(path)

    audit = amber_audit(
        final_outputs[0],
        final_outputs[1],
        source_ligand=molecule,
        expected_ligand_charge=charge,
    )
    receipt = {
        "status": "completed",
        "prefix": opt.prefix,
        "water_mode": opt.water_mode,
        "bound_leg_gcmc": water_mode_gcmc_enabled(opt.water_mode),
        "n_waters_deposited_pdb": receptor_normalization["n_waters_deposited_pdb"],
        "n_waters_retained": receptor_normalization["n_waters_retained"],
        "n_waters_solvated_total": audit["waters"],
        "chains": receptor_normalization["chains"],
        "caps": receptor_normalization["caps"],
        "structural_ions": receptor_normalization["structural_ions"],
        "cofactors": cofactors,
        "disulfide_bonds": receptor_normalization["disulfide_bonds"],
        "protonation_states": receptor_normalization["protonation_states"],
        "histidine_templates": receptor_normalization["histidine_templates"],
        "ligand_charge_conservation": {
            "ligand_id": ligand_id,
            "formal_charge": charge,
            "amber_partial_charge": ligand_audit["amber_partial_charge"],
            "complex_partial_charge": audit["ligand_chemistry"]["amber_partial_charge"],
            "conserved": audit["ligand_chemistry"]["charge_conserved"],
        },
        "gcmc_config": (
            {
                "gcmc_radius": opt.gcmc_radius,
                "gcmc_frequency": opt.gcmc_frequency,
                "gcmc_num_attempts": opt.gcmc_num_attempts,
                "num_ghosts": opt.num_ghosts,
            }
            if water_mode_gcmc_enabled(opt.water_mode)
            else None
        ),
    }
    write_json_atomic(receipt_path, receipt)

    complete_checkpoint(
        marker,
        signature=signature,
        outputs=checkpoint_outputs,
        details={
            "audit": audit,
            "ligand_only_audit": ligand_audit,
            "ligand_metadata": {
                "title": ligand_id,
                "formal_charge": charge,
                "multiplicity": multiplicity,
            },
            "ambertools": ambertools,
            "receptor_conversion": receptor_conversion,
            "receptor_normalization": receptor_normalization,
            "receipt": receipt,
            "outputs": [path.relative_to(output).as_posix() for path in checkpoint_outputs],
            "wall_seconds": time.time() - started,
        },
    )
    print(json.dumps(audit, indent=2), flush=True)
    print(f"PREPARATION_TOTAL_WALL_SECONDS={time.time() - started:.3f}", flush=True)


if __name__ == "__main__":
    main()
