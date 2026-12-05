#!/usr/bin/env python3
"""Build OpenFE RelativeHybridTopologyProtocol bound and free Transformations for one edge.

Supports three OpenFE hydration modes via ``--water-mode``:

* ``unseeded_dry``: strips all waters from ``--receptor-pdb`` into
  ``setup/complex_receptor.pdb``; OpenFE solvates from scratch.
* ``crystal_retained``: preserves crystallographic ``HOH``/``WAT``/``SPC`` waters
  from ``--receptor-pdb`` into ``setup/complex_receptor.pdb`` before solvation.
* ``gcmc_seeded``: loads an equilibrated AMBER restart (``--bound-prmtop`` and
  ``--bound-rst7``) from Loch GCMC/MD, verifies zero ghost waters remain,
  wraps solvent/ion residues by exact triclinic minimum image around the
  protein-ligand centroid, Kabsch-aligns protein CA onto ``--receptor-pdb``,
  rigidly transforms both ligands via ``T(ligA_ref -> ligA_eq)``, retains all
  physical waters within ``hydration_shell_radius_angstrom`` (default 10.0 A) of
  any heavy atom of state A or state B, and normalizes into
  ``setup/complex_receptor.pdb``.

``gcmc_active`` is refused explicitly because OpenFE
``RelativeHybridTopologyProtocol`` runs NPT ``HybridRepexSampler`` without
ghost-water masks (Loch requires Sire's ``GhostNonGhostNonbondedForce`` at
constant volume).
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import sys
from typing import Any

import numpy as np
from rdkit import Chem
import yaml

from openfe_network import LigandNetworkData, LigandNode, MappingEdge, parse_openfe_graphml
from pipeline_utils import (
    checkpoint_matches,
    complete_checkpoint,
    implementation_signature,
    require_file,
    sha256,
    validate_recorded_outputs,
)
from prepare_system import (
    AMBER_CHARGE_ROUNDING_TOLERANCE,
    CAP_RESIDUES,
    STRUCTURAL_ION_MAP,
    SUPPORTED_PROTEIN_RESIDUES,
    WATER_MODES,
    WATER_NAMES,
    normalize_receptor,
    proper_kabsch_rmsd,
    validate_sdf_mol,
)

OPENFE_WATER_MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded")
DEFAULT_SETTINGS_YAML = Path(__file__).resolve().with_name("openfe_settings.yaml")
SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def validate_openfe_water_mode(water_mode: str) -> str:
    """Validate ``water_mode`` for OpenFE RelativeHybridTopologyProtocol."""
    if water_mode == "gcmc_active":
        raise NotImplementedError(
            "water_mode='gcmc_active' is not supported with OpenFE "
            "RelativeHybridTopologyProtocol: OpenFE runs NPT HybridRepexSampler "
            "(openmmtools.multistate.MultiStateSampler) without per-sample "
            "ghost-water masks, whereas loch active GCMC requires Sire's "
            "GhostNonGhostNonbondedForce at constant volume. Use one of "
            f"{OPENFE_WATER_MODES}."
        )
    if water_mode not in OPENFE_WATER_MODES:
        raise ValueError(
            f"Unsupported OpenFE water_mode {water_mode!r}; expected one of "
            f"{OPENFE_WATER_MODES} (got WATER_MODES={WATER_MODES})"
        )
    return water_mode


def options(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receptor-pdb", type=Path, help="Normalized or raw receptor PDB")
    parser.add_argument(
        "--water-mode",
        choices=("unseeded_dry", "crystal_retained", "gcmc_seeded", "gcmc_active"),
        default="crystal_retained",
    )
    parser.add_argument("--graphml", type=Path, help="OpenFE ligand_network.graphml")
    parser.add_argument("--ligands-sdf", type=Path, help="Multi- or single-record 3D SDF")
    parser.add_argument("--state-a-preparation", type=Path, help="Legacy prep dir for state A")
    parser.add_argument("--state-b-preparation", type=Path, help="Legacy prep dir for state B")
    parser.add_argument("--edge-id", help="Safe identifier for output checkpoints")
    parser.add_argument("--state-a", help="State A ligand name or node ID")
    parser.add_argument("--state-b", help="State B ligand name or node ID")
    parser.add_argument("--bound-prmtop", type=Path, help="AMBER prmtop for gcmc_seeded")
    parser.add_argument("--bound-rst7", type=Path, help="AMBER rst7 for gcmc_seeded")
    parser.add_argument("--cofactor-sdf", type=Path, default=None)
    parser.add_argument("--settings", type=Path, default=DEFAULT_SETTINGS_YAML)
    parser.add_argument(
        "--pocket-centre",
        default=None,
        help="Optional 'x,y,z' in Angstrom for 6 A pocket water census "
        "(defaults to state-A ligand heavy-atom centroid).",
    )
    parser.add_argument("--minimum-mapped-heavy-fraction", type=float, default=0.50)
    parser.add_argument("--mapping-timeout-seconds", type=float, default=30.0)
    parser.add_argument("--allow-ring-breaking", action="store_true")
    parser.add_argument("--allow-charge-change", action="store_true")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args(argv)


def _parse_pocket_centre(raw: str | None) -> tuple[float, float, float] | None:
    if not raw:
        return None
    parts = [p for p in re.split(r"[\s,]+", raw.strip()) if p]
    if len(parts) != 3:
        raise ValueError(f"--pocket-centre must have three coordinates, got {raw!r}")
    coords = tuple(float(v) for v in parts)
    if not all(math.isfinite(v) for v in coords):
        raise ValueError(f"--pocket-centre coordinates must be finite, got {raw!r}")
    return coords  # type: ignore[return-value]


def _load_settings_dict(path: Path) -> tuple[dict[str, Any], bool]:
    """Load OpenFE YAML settings and return ``(dict, is_custom_yaml)``."""
    resolved = require_file(path)
    payload = yaml.safe_load(resolved.read_text())
    if not isinstance(payload, dict):
        raise ValueError(f"Settings file {resolved} must contain a YAML mapping")
    is_custom = resolved.resolve() != DEFAULT_SETTINGS_YAML.resolve()
    return payload, is_custom


def _build_openfe_protocol_settings(
    cfg: dict[str, Any],
    *,
    chg_diff: int,
    allow_charge_change: bool,
    is_custom_yaml: bool,
):
    """Build validated ``RelativeHybridTopologyProtocolSettings`` from YAML config."""
    from openff.units import unit as offunit
    from openfe.protocols.openmm_rfe import RelativeHybridTopologyProtocol

    settings = RelativeHybridTopologyProtocol.default_settings()
    settings.protocol_repeats = int(cfg.get("protocol_repeats", 1))

    ff = settings.forcefield_settings
    if "forcefields" in cfg:
        ff.forcefields = list(cfg["forcefields"])
    if "small_molecule_forcefield" in cfg:
        ff.small_molecule_forcefield = str(cfg["small_molecule_forcefield"])
    if "hydrogen_mass" in cfg:
        ff.hydrogen_mass = float(cfg["hydrogen_mass"])

    thermo = settings.thermo_settings
    if "temperature_kelvin" in cfg:
        thermo.temperature = float(cfg["temperature_kelvin"]) * offunit.kelvin
    if "pressure_bar" in cfg:
        thermo.pressure = float(cfg["pressure_bar"]) * offunit.bar

    solv = settings.solvation_settings
    if "solvent_model" in cfg:
        solv.solvent_model = str(cfg["solvent_model"])
    if "box_shape" in cfg:
        solv.box_shape = str(cfg["box_shape"])
    if "solvent_padding_nm" in cfg:
        solv.solvent_padding = float(cfg["solvent_padding_nm"]) * offunit.nanometer

    alch = settings.alchemical_settings
    if "softcore_LJ" in cfg:
        alch.softcore_LJ = str(cfg["softcore_LJ"])  # type: ignore[assignment]
    if "softcore_alpha" in cfg:
        alch.softcore_alpha = float(cfg["softcore_alpha"])
    if "explicit_charge_correction" in cfg:
        alch.explicit_charge_correction = bool(cfg["explicit_charge_correction"])

    lam = settings.lambda_settings
    lam.lambda_windows = int(cfg.get("lambda_windows", 11))

    sim = settings.simulation_settings
    sim.sampler_method = str(cfg.get("sampler_method", "repex"))
    sim.n_replicas = int(cfg.get("n_replicas", lam.lambda_windows))
    sim.equilibration_length = float(cfg.get("equilibration_length_ns", 1.0)) * offunit.nanosecond
    sim.production_length = float(cfg.get("production_length_ns", 5.0)) * offunit.nanosecond
    sim.time_per_iteration = float(cfg.get("time_per_iteration_ps", 2.5)) * offunit.picosecond
    sim.minimization_steps = int(cfg.get("minimization_steps", 5000))

    integ = settings.integrator_settings
    integ.timestep = float(cfg.get("timestep_fs", 4.0)) * offunit.femtosecond

    eng = settings.engine_settings
    if "compute_platform" in cfg:
        eng.compute_platform = str(cfg["compute_platform"])

    out = settings.output_settings
    if cfg.get("positions_write_frequency_ps") is None and "positions_write_frequency_ps" in cfg:
        out.positions_write_frequency = None
    elif "positions_write_frequency_ps" in cfg:
        out.positions_write_frequency = float(cfg["positions_write_frequency_ps"]) * offunit.picosecond
    if "checkpoint_interval_ns" in cfg:
        out.checkpoint_interval = float(cfg["checkpoint_interval_ns"]) * offunit.nanosecond
    if "output_indices" in cfg:
        out.output_indices = str(cfg["output_indices"])

    if chg_diff != 0:
        if not allow_charge_change:
            raise ValueError(
                f"Charge-changing edge (chg_diff={chg_diff:+d}) requires --allow-charge-change"
            )
        alch.explicit_charge_correction = True
        if not (is_custom_yaml and "lambda_windows" in cfg):
            lam.lambda_windows = 22
        if not (is_custom_yaml and "n_replicas" in cfg):
            sim.n_replicas = lam.lambda_windows
        if not (is_custom_yaml and "production_length_ns" in cfg):
            prod_ns = float(sim.production_length.to(offunit.nanosecond).m)
            sim.production_length = max(prod_ns, 20.0) * offunit.nanosecond

    return settings


def _extract_partial_charges(mol: Chem.Mol, node: LigandNode | None = None) -> list[float] | None:
    if node is not None and node.partial_charges:
        if len(node.partial_charges) == mol.GetNumAtoms():
            return [float(q) for q in node.partial_charges]
    atom_charges = [
        float(atom.GetProp("PartialCharge"))
        for atom in mol.GetAtoms()
        if atom.HasProp("PartialCharge")
    ]
    if len(atom_charges) == mol.GetNumAtoms():
        return atom_charges
    if mol.HasProp("atom.dprop.PartialCharge"):
        parsed = [float(val) for val in mol.GetProp("atom.dprop.PartialCharge").split()]
        if len(parsed) == mol.GetNumAtoms():
            return parsed
    return None


def _ensure_offmol_and_charges(
    rdmol: Chem.Mol,
    name: str,
    *,
    partial_charges: list[float] | None,
):
    """Build an OpenFF Molecule, preserving AM1-BCC partial charges when present."""
    from openff.toolkit import Molecule as OFFMolecule
    from openff.units import unit as offunit
    from openfe.protocols.openmm_utils import charge_generation

    mol_copy = Chem.Mol(rdmol)
    mol_copy.SetProp("_Name", name)
    offmol = OFFMolecule.from_rdkit(mol_copy, allow_undefined_stereo=True)
    if (
        partial_charges is not None
        and len(partial_charges) == offmol.n_atoms
        and any(abs(q) > 1.0e-12 for q in partial_charges)
    ):
        offmol.partial_charges = np.asarray(partial_charges, dtype=float) * offunit.elementary_charge
    else:
        charge_generation.assign_offmol_partial_charges(
            offmol=offmol,
            overwrite=False,
            method="am1bcc",
            toolkit_backend="ambertools",
            generate_n_conformers=None,
            nagl_model=None,
        )
    if offmol.partial_charges is None:
        raise ValueError(f"Failed to assign partial charges for ligand {name!r}")
    charge_sum = float(np.sum(offmol.partial_charges.to(offunit.elementary_charge).m))
    formal = int(Chem.GetFormalCharge(mol_copy))
    if not math.isclose(charge_sum, formal, abs_tol=AMBER_CHARGE_ROUNDING_TOLERANCE):
        raise ValueError(
            f"Ligand {name!r} partial charge sum {charge_sum:.4f} does not match "
            f"formal charge {formal}"
        )
    return offmol


def _select_graphml_edge(
    network: LigandNetworkData,
    *,
    state_a: str | None,
    state_b: str | None,
    edge_id: str | None,
) -> tuple[LigandNode, LigandNode, dict[int, int], bool]:
    """Locate ``(node_a, node_b, atom_mapping, was_reversed)`` in a parsed GraphML."""
    for edge in network.edges:
        src = network.nodes[edge.source_id]
        dst = network.nodes[edge.target_id]
        src_keys = {edge.source_id, src.name}
        dst_keys = {edge.target_id, dst.name}
        if state_a and state_b:
            if state_a in src_keys and state_b in dst_keys:
                return src, dst, dict(edge.atom_mapping), False
            if state_a in dst_keys and state_b in src_keys:
                rev = {int(b): int(a) for a, b in edge.atom_mapping.items()}
                return dst, src, rev, True
        elif edge_id:
            candidates = {
                f"{edge.source_id}_to_{edge.target_id}",
                f"{src.name}_to_{dst.name}",
                f"{src.name}__to__{dst.name}",
            }
            if edge_id in candidates:
                return src, dst, dict(edge.atom_mapping), False
    raise ValueError(
        f"Edge ({state_a!r} -> {state_b!r}, edge_id={edge_id!r}) not found in GraphML"
    )


def _load_sdf_records(path: Path) -> list[tuple[Chem.Mol, str, int]]:
    resolved = require_file(path)
    records = []
    for idx, raw in enumerate(
        Chem.SDMolSupplier(str(resolved), removeHs=False, sanitize=True, strictParsing=True)
    ):
        if raw is None:
            continue
        mol, title, charge, _ = validate_sdf_mol(raw, source=f"{resolved}#{idx}")
        records.append((mol, title, charge))
    if not records:
        raise ValueError(f"No valid 3D explicit-hydrogen molecules in {resolved}")
    return records


def _select_sdf_pair(
    records: list[tuple[Chem.Mol, str, int]],
    state_a: str | None,
    state_b: str | None,
) -> tuple[tuple[Chem.Mol, str, int], tuple[Chem.Mol, str, int]]:
    if state_a is None and state_b is None:
        if len(records) != 2:
            raise ValueError(
                f"Expected --state-a and --state-b when SDF has {len(records)} molecules"
            )
        return records[0], records[1]
    by_name = {title: (mol, title, charge) for mol, title, charge in records}
    if state_a not in by_name or state_b not in by_name:
        raise ValueError(
            f"Requested ligands ({state_a!r}, {state_b!r}) not found in SDF: {sorted(by_name)}"
        )
    return by_name[state_a], by_name[state_b]


def _check_no_ring_breaking(mol_a: Chem.Mol, mol_b: Chem.Mol, mapping: dict[int, int]) -> None:
    """Reject mappings that break rings or change ring sizes unless permitted."""
    rings_a = [set(ring) for ring in mol_a.GetRingInfo().AtomRings()]
    rings_b = [set(ring) for ring in mol_b.GetRingInfo().AtomRings()]
    for bond in mol_a.GetBonds():
        if not bond.IsInRing():
            continue
        u, v = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if u in mapping and v in mapping:
            if mol_b.GetBondBetweenAtoms(mapping[u], mapping[v]) is None:
                raise ValueError(
                    "Atom mapping breaks a ring bond without --allow-ring-breaking"
                )
    for idx_a, idx_b in mapping.items():
        sizes_a = sorted(len(r) for r in rings_a if idx_a in r)
        sizes_b = sorted(len(r) for r in rings_b if idx_b in r)
        if sizes_a != sizes_b:
            raise ValueError(
                f"Ring membership/size change on mapped atom {idx_a}->{idx_b} "
                "requires --allow-ring-breaking"
            )


def _compute_openfe_mapping(
    comp_a,
    comp_b,
    *,
    allow_ring_breaking: bool,
    timeout_seconds: float,
) -> dict[int, int]:
    """Suggest an atom mapping using Kartograf and LOMAP OpenFE mappers."""
    from openfe.setup.atom_mapping import KartografAtomMapper, LomapAtomMapper, lomap_scorers

    mappers = [
        KartografAtomMapper(
            atom_max_distance=0.95,
            atom_map_hydrogens=True,
            map_hydrogens_on_hydrogens_only=True,
            map_exact_ring_matches_only=not allow_ring_breaking,
            allow_bond_breaks=allow_ring_breaking,
        ),
        LomapAtomMapper(
            time=max(1, int(round(timeout_seconds))),
            threed=True,
            max3d=5.0 if allow_ring_breaking else 1.0,
            element_change=True,
            shift=allow_ring_breaking,
        ),
    ]
    best_mapping: dict[int, int] | None = None
    best_score = -1.0
    for mapper in mappers:
        for candidate in mapper.suggest_mappings(comp_a, comp_b):
            if not candidate.componentA_to_componentB:
                continue
            score = float(lomap_scorers.default_lomap_score(candidate))
            if score > best_score:
                best_score = score
                best_mapping = {int(k): int(v) for k, v in candidate.componentA_to_componentB.items()}
    if not best_mapping:
        raise ValueError("OpenFE Kartograf/LOMAP produced no valid atom mapping")
    return best_mapping


def _extract_reference_ca(receptor_pdb: Path) -> np.ndarray:
    coords: list[list[float]] = []
    seen: set[tuple[str, str, str]] = set()
    for line in receptor_pdb.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        altloc = line[16]
        if altloc not in {" ", "A"}:
            continue
        if line[12:16].strip() != "CA":
            continue
        resname = line[17:20].strip()
        if resname in CAP_RESIDUES:
            continue
        reskey = (line[21], line[22:26], line[26])
        if reskey in seen:
            continue
        seen.add(reskey)
        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if len(coords) < 3:
        raise ValueError(f"Reference receptor {receptor_pdb} has fewer than 3 CA atoms")
    return np.asarray(coords, dtype=float)


def _kabsch_transform(mobile: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return ``(mobile_mean, rotation_3x3, reference_mean, rmsd)``."""
    if mobile.shape != reference.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError(
            f"Incompatible coordinate shapes for Kabsch alignment: {mobile.shape} vs {reference.shape}"
        )
    mob_mean = mobile.mean(axis=0)
    ref_mean = reference.mean(axis=0)
    mob_c = mobile - mob_mean
    ref_c = reference - ref_mean
    u_mat, _, vt_mat = np.linalg.svd(mob_c.T @ ref_c)
    if np.linalg.det(u_mat @ vt_mat) < 0:
        u_mat[:, -1] *= -1.0
    rot = u_mat @ vt_mat
    aligned = mob_c @ rot + ref_mean
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - reference) ** 2, axis=1))))
    return mob_mean, rot, ref_mean, rmsd


def _apply_kabsch(coords: np.ndarray, mob_mean: np.ndarray, rot: np.ndarray, ref_mean: np.ndarray) -> np.ndarray:
    return (coords - mob_mean) @ rot + ref_mean


def _write_parmed_pdb_subset(
    structure: Any,
    coords: np.ndarray,
    protein_residues: list[Any],
    structural_ions: list[Any],
    selected_waters: list[Any],
    output_pdb: Path,
) -> None:
    """Write normalized-compatible PDB records for protein, structural ions, and waters."""
    lines: list[str] = []
    serial = 1

    def emit(record: str, atom: Any, xyz: np.ndarray, resname: str, resseq: int) -> None:
        nonlocal serial
        name = atom.name.strip()
        atom_field = f"{name:<4}" if len(name) == 4 else f" {name:<3}"
        elem = (atom.element_name or re.sub(r"[^A-Za-z]", "", name)[:1]).upper()
        lines.append(
            f"{record:<6}{serial % 100000:5d} {atom_field} {resname:<3} "
            f"A{resseq % 10000:4d}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"  1.00  0.00          {elem:>2}\n"
        )
        serial += 1

    resnum = 1
    for res in protein_residues:
        for atom in res.atoms:
            emit("ATOM  ", atom, coords[atom.idx], res.name, resnum)
        resnum += 1
    lines.append(f"TER   {serial % 100000:5d}\n")
    serial += 1

    for res in structural_ions:
        for atom in res.atoms:
            emit("HETATM", atom, coords[atom.idx], res.name, resnum)
        lines.append(f"TER   {serial % 100000:5d}\n")
        serial += 1
        resnum += 1

    for res in selected_waters:
        for atom in res.atoms:
            emit("HETATM", atom, coords[atom.idx], "HOH", resnum)
        lines.append(f"TER   {serial % 100000:5d}\n")
        serial += 1
        resnum += 1

    lines.append("END\n")
    output_pdb.write_text("".join(lines))


def _with_conformer_coords(mol: Chem.Mol, new_coords: np.ndarray) -> Chem.Mol:
    copy_mol = Chem.Mol(mol)
    conf = copy_mol.GetConformer()
    for idx, xyz in enumerate(new_coords):
        conf.SetAtomPosition(idx, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
    return copy_mol


def _prepare_gcmc_seeded_complex(
    *,
    receptor_pdb: Path,
    bound_prmtop: Path,
    bound_rst7: Path,
    mol_a: Chem.Mol,
    mol_b: Chem.Mol,
    atom_mapping: dict[int, int],
    shell_radius: float,
    raw_out: Path,
    normalized_out: Path,
) -> tuple[Chem.Mol, Chem.Mol, dict[str, Any], dict[str, Any]]:
    """Transform equilibrated AMBER frame + ligands into the OpenFE receptor frame."""
    import openmm.unit as omm_unit
    import parmed as pmd

    structure = pmd.load_file(str(bound_prmtop), str(bound_rst7))
    coords = np.asarray(structure.coordinates, dtype=float).copy()
    if coords.shape != (len(structure.atoms), 3) or not np.isfinite(coords).all():
        raise ValueError(f"Non-finite equilibrated coordinates in {bound_rst7}")
    if structure.box_vectors is None:
        raise ValueError(f"Bound restart {bound_rst7} lacks periodic box vectors")
    cell = np.asarray(structure.box_vectors.value_in_unit(omm_unit.angstrom), dtype=float)
    if cell.shape != (3, 3) or abs(float(np.linalg.det(cell))) < 1.0:
        raise ValueError(f"Invalid periodic box vectors in {bound_rst7}: {cell.tolist()}")

    protein_residues: list[Any] = []
    water_residues: list[Any] = []
    ion_residues: list[Any] = []
    lig_residues: list[Any] = []

    for res in structure.residues:
        if res.name in WATER_NAMES:
            water_residues.append(res)
        elif res.name == "LIG":
            lig_residues.append(res)
        elif res.name.upper() in STRUCTURAL_ION_MAP:
            ion_residues.append(res)
        elif res.name in SUPPORTED_PROTEIN_RESIDUES:
            protein_residues.append(res)

    if len(lig_residues) != 1:
        raise ValueError(f"Expected 1 LIG residue in {bound_prmtop}; found {len(lig_residues)}")
    lig_res = lig_residues[0]

    # Ghost-water safety check: refuse any zero-interaction Loch dummy water.
    ghost_residues = []
    for wres in water_residues:
        oxygens = [a for a in wres.atoms if a.atomic_number == 8 or a.name.startswith("O")]
        if not oxygens or any(
            abs(float(o.epsilon)) <= 1.0e-8 or abs(float(o.charge)) <= 1.0e-8
            for o in oxygens
        ):
            ghost_residues.append(wres.idx)
    if ghost_residues:
        raise ValueError(
            f"Detected {len(ghost_residues)} ghost/dummy water(s) in {bound_prmtop} "
            f"(first residue index {ghost_residues[0]}); strip ghost waters before gcmc_seeded FEP"
        )

    # Minimum-image wrap waters and ions around protein + ligand heavy-atom centroid.
    anchor_indices = [
        atom.idx
        for res in protein_residues
        for atom in res.atoms
        if atom.atomic_number > 1
    ] + [atom.idx for atom in lig_res.atoms if atom.atomic_number > 1]
    solute_center = coords[anchor_indices].mean(axis=0)
    inv_cell = np.linalg.inv(cell)

    for res in [*water_residues, *ion_residues]:
        if res.name in WATER_NAMES:
            ref_atom = next(
                (a for a in res.atoms if a.atomic_number == 8 or a.name.startswith("O")),
                res.atoms[0],
            )
        else:
            ref_atom = res.atoms[0]
        delta = coords[ref_atom.idx] - solute_center
        frac = delta @ inv_cell
        shift = np.round(frac) @ cell
        res_indices = [atom.idx for atom in res.atoms]
        coords[res_indices] -= shift

    # Kabsch-superpose equilibrated CA onto receptor_pdb CA and transform all atoms.
    eq_ca_indices = [
        atom.idx
        for res in protein_residues
        if res.name not in CAP_RESIDUES
        for atom in res.atoms
        if atom.name.strip() == "CA"
    ]
    ref_ca = _extract_reference_ca(receptor_pdb)
    if len(eq_ca_indices) != len(ref_ca):
        raise ValueError(
            f"Equilibrated CA count ({len(eq_ca_indices)}) does not match reference "
            f"receptor CA count ({len(ref_ca)})"
        )
    mob_ca_mean, rot_ca, ref_ca_mean, protein_ca_rmsd = _kabsch_transform(
        coords[eq_ca_indices], ref_ca
    )
    if protein_ca_rmsd > 5.0:
        raise ValueError(
            f"Equilibrated protein CA RMSD vs receptor_pdb is {protein_ca_rmsd:.3f} A (> 5.0 A)"
        )
    coords = _apply_kabsch(coords, mob_ca_mean, rot_ca, ref_ca_mean)

    # Align both ligands cleanly using T(ligA_ref -> ligA_eq).
    lig_eq_coords = coords[[atom.idx for atom in lig_res.atoms]]
    lig_eq_elements = [int(atom.atomic_number) for atom in lig_res.atoms]
    mol_a_elements = [int(atom.GetAtomicNum()) for atom in mol_a.GetAtoms()]
    mol_a_coords = np.asarray(mol_a.GetConformer().GetPositions(), dtype=float)
    mol_b_coords = np.asarray(mol_b.GetConformer().GetPositions(), dtype=float)
    if lig_eq_elements == mol_a_elements:
        ref_fit_coords = mol_a_coords
        eq_fit_coords = lig_eq_coords
    else:
        mol_a_heavy = [i for i, z in enumerate(mol_a_elements) if z > 1]
        eq_heavy = [i for i, z in enumerate(lig_eq_elements) if z > 1]
        if [mol_a_elements[i] for i in mol_a_heavy] != [lig_eq_elements[i] for i in eq_heavy]:
            raise ValueError(
                "Equilibrated LIG heavy atoms do not match state A ligand atom ordering"
            )
        ref_fit_coords = mol_a_coords[mol_a_heavy]
        eq_fit_coords = lig_eq_coords[eq_heavy]

    mob_lig_mean, rot_lig, eq_lig_mean, lig_a_self_rmsd = _kabsch_transform(
        ref_fit_coords, eq_fit_coords
    )
    if lig_a_self_rmsd >= 0.5:
        raise ValueError(
            f"State A rigid alignment to equilibrated LIG has RMSD {lig_a_self_rmsd:.3f} A (>= 0.5 A)"
        )
    aligned_a_coords = _apply_kabsch(mol_a_coords, mob_lig_mean, rot_lig, eq_lig_mean)
    aligned_b_coords = _apply_kabsch(mol_b_coords, mob_lig_mean, rot_lig, eq_lig_mean)
    mol_a_aligned = _with_conformer_coords(mol_a, aligned_a_coords)
    mol_b_aligned = _with_conformer_coords(mol_b, aligned_b_coords)

    mapped_heavy_pairs = [
        (a, b)
        for a, b in atom_mapping.items()
        if mol_a.GetAtomWithIdx(a).GetAtomicNum() > 1
        and mol_b.GetAtomWithIdx(b).GetAtomicNum() > 1
    ]
    if mapped_heavy_pairs:
        diff_vecs = np.asarray(
            [aligned_a_coords[a] - aligned_b_coords[b] for a, b in mapped_heavy_pairs],
            dtype=float,
        )
        mapped_core_rmsd = float(np.sqrt(np.mean(np.sum(diff_vecs ** 2, axis=1))))
    else:
        mapped_core_rmsd = 0.0
    if mapped_core_rmsd > 1.0:
        raise ValueError(
            f"Mapped core RMSD after T_ligA alignment is {mapped_core_rmsd:.3f} A (> 1.0 A)"
        )

    # Retain all physical waters within shell_radius of any heavy atom of A OR B.
    heavy_a = aligned_a_coords[[a.GetAtomicNum() > 1 for a in mol_a.GetAtoms()]]
    heavy_b = aligned_b_coords[[a.GetAtomicNum() > 1 for a in mol_b.GetAtoms()]]
    combined_heavy = np.vstack([heavy_a, heavy_b])
    selected_waters: list[Any] = []
    for wres in water_residues:
        oxy = next(a for a in wres.atoms if a.atomic_number == 8 or a.name.startswith("O"))
        min_dist = float(np.linalg.norm(combined_heavy - coords[oxy.idx][None, :], axis=1).min())
        if min_dist <= shell_radius:
            selected_waters.append(wres)

    # Keep only structural (non-bulk-alkali) ions or ions close to protein/ligands.
    structural_ions = [
        ion
        for ion in ion_residues
        if ion.name.upper() not in {"NA", "NA+", "CL", "CL-", "K", "K+"}
    ]

    _write_parmed_pdb_subset(
        structure,
        coords,
        protein_residues,
        structural_ions,
        selected_waters,
        raw_out,
    )
    norm_info = normalize_receptor(raw_out, normalized_out, water_mode="crystal_retained")
    frame_check = {
        "protein_ca_rmsd_angstrom": protein_ca_rmsd,
        "ligA_self_rmsd_angstrom": lig_a_self_rmsd,
        "mapped_core_rmsd_angstrom": mapped_core_rmsd,
        "hydration_shell_radius_angstrom": shell_radius,
        "equilibrated_waters_total": len(water_residues),
        "retained_shell_waters": len(selected_waters),
    }
    return mol_a_aligned, mol_b_aligned, norm_info, frame_check


def _count_pocket_waters(pdb_path: Path, centre: tuple[float, float, float], radius: float = 6.0) -> int:
    """Count water oxygens within ``radius`` Angstrom of ``centre``."""
    count = 0
    seen: set[tuple[str, str, str]] = set()
    cx, cy, cz = centre
    for line in pdb_path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        resname = line[17:20].strip()
        if resname not in WATER_NAMES:
            continue
        name = line[12:16].strip()
        elem = line[76:78].strip().upper() if len(line) >= 78 else ""
        if elem != "O" and not name.startswith("O"):
            continue
        key = (line[21], line[22:26], line[26])
        if key in seen:
            continue
        seen.add(key)
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        if math.dist((x, y, z), (cx, cy, cz)) <= radius:
            count += 1
    return count


def _resolve_inputs(opt: argparse.Namespace) -> tuple[Path, Chem.Mol, Chem.Mol, str, str, dict[int, int], LigandNode | None, LigandNode | None]:
    """Resolve receptor PDB, state A/B RDKit molecules, names, and mapping."""
    if opt.receptor_pdb is not None:
        receptor_pdb = require_file(opt.receptor_pdb)
    elif opt.state_a_preparation is not None:
        prep_a = opt.state_a_preparation.resolve()
        candidate = prep_a / "receptor_source.pdb"
        if not candidate.is_file():
            candidate = prep_a / "receptor_input.pdb"
        receptor_pdb = require_file(candidate)
    else:
        raise ValueError("--receptor-pdb is required")

    node_a: LigandNode | None = None
    node_b: LigandNode | None = None
    if opt.graphml is not None:
        network = parse_openfe_graphml(require_file(opt.graphml))
        node_a, node_b, atom_mapping, _ = _select_graphml_edge(
            network,
            state_a=opt.state_a,
            state_b=opt.state_b,
            edge_id=opt.edge_id,
        )
        mol_a, mol_b = node_a.mol, node_b.mol
        name_a, name_b = node_a.name, node_b.name
        return receptor_pdb, mol_a, mol_b, name_a, name_b, atom_mapping, node_a, node_b

    if opt.ligands_sdf is not None:
        records = _load_sdf_records(opt.ligands_sdf)
        (mol_a, name_a, _), (mol_b, name_b, _) = _select_sdf_pair(
            records, opt.state_a, opt.state_b
        )
        return receptor_pdb, mol_a, mol_b, name_a, name_b, {}, None, None

    if opt.state_a_preparation is not None and opt.state_b_preparation is not None:
        prep_a = opt.state_a_preparation.resolve()
        prep_b = opt.state_b_preparation.resolve()
        validate_recorded_outputs(prep_a / "preparation.complete.json")
        validate_recorded_outputs(prep_b / "preparation.complete.json")
        (mol_a, name_a, _) = _load_sdf_records(prep_a / "ligand_input.sdf")[0]
        (mol_b, name_b, _) = _load_sdf_records(prep_b / "ligand_input.sdf")[0]
        return receptor_pdb, mol_a, mol_b, name_a, name_b, {}, None, None

    raise ValueError("Provide --graphml, --ligands-sdf, or --state-a-preparation/--state-b-preparation")


def main(argv: list[str] | None = None) -> None:
    opt = options(argv)
    water_mode = validate_openfe_water_mode(opt.water_mode)
    if opt.mapping_timeout_seconds <= 0:
        raise ValueError("--mapping-timeout-seconds must be positive")
    if not 0 < opt.minimum_mapped_heavy_fraction <= 1:
        raise ValueError("--minimum-mapped-heavy-fraction must be in (0, 1]")
    if (opt.bound_prmtop is None) != (opt.bound_rst7 is None):
        raise ValueError("Provide both --bound-prmtop and --bound-rst7, or neither")
    if water_mode == "gcmc_seeded" and (opt.bound_prmtop is None or opt.bound_rst7 is None):
        raise ValueError("water_mode='gcmc_seeded' requires both --bound-prmtop and --bound-rst7")

    settings_path = require_file(opt.settings)
    cfg, is_custom_yaml = _load_settings_dict(settings_path)
    receptor_pdb, mol_a, mol_b, name_a, name_b, graphml_mapping, node_a, node_b = _resolve_inputs(opt)

    edge_id = opt.edge_id or f"{name_a}_to_{name_b}".replace(" ", "_")
    if not SAFE_ID.fullmatch(edge_id):
        raise ValueError(f"--edge-id {edge_id!r} contains unsafe filename characters")

    output = opt.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    marker_path = output / "fep_preparation.complete.json"
    complex_tx_path = output / "complex_transformation.json"
    solvent_tx_path = output / "solvent_transformation.json"
    complex_receptor_pdb = output / "complex_receptor.pdb"

    bound_top_sha = sha256(require_file(opt.bound_prmtop)) if opt.bound_prmtop else None
    bound_rst_sha = sha256(require_file(opt.bound_rst7)) if opt.bound_rst7 else None
    cofactor_sha = sha256(require_file(opt.cofactor_sdf)) if opt.cofactor_sdf else None
    settings_sha = sha256(settings_path)

    implementation = implementation_signature(
        sources={
            "prepare_fep.py": Path(__file__),
            "prepare_system.py": Path(__file__).with_name("prepare_system.py"),
            "openfe_network.py": Path(__file__).with_name("openfe_network.py"),
            "pipeline_utils.py": Path(__file__).with_name("pipeline_utils.py"),
        },
        distributions=("openfe", "gufe", "openmm", "openff-toolkit", "parmed", "rdkit"),
        modules=("openfe", "gufe", "openmm", "parmed", "rdkit"),
    )
    checkpoint_signature = {
        "water_mode": water_mode,
        "edge_id": edge_id,
        "state_a": name_a,
        "state_b": name_b,
        "receptor_pdb_sha256": sha256(receptor_pdb),
        "graphml_sha256": sha256(require_file(opt.graphml)) if opt.graphml else None,
        "ligands_sdf_sha256": sha256(require_file(opt.ligands_sdf)) if opt.ligands_sdf else None,
        "cofactor_sdf_sha256": cofactor_sha,
        "bound_input_topology_sha256": bound_top_sha,
        "bound_input_coordinates_sha256": bound_rst_sha,
        "settings_sha256": settings_sha,
        "allow_ring_breaking": bool(opt.allow_ring_breaking),
        "allow_charge_change": bool(opt.allow_charge_change),
        "minimum_mapped_heavy_fraction": opt.minimum_mapped_heavy_fraction,
        "pocket_centre": opt.pocket_centre,
        "implementation": implementation,
    }
    expected_outputs = [complex_tx_path, solvent_tx_path, complex_receptor_pdb]
    if not opt.force and checkpoint_matches(
        marker_path, signature=checkpoint_signature, outputs=expected_outputs
    ):
        print(f"FEP preparation checkpoint is valid: {marker_path}", flush=True)
        return
    marker_path.unlink(missing_ok=True)

    charge_a = int(Chem.GetFormalCharge(mol_a))
    charge_b = int(Chem.GetFormalCharge(mol_b))
    chg_diff = charge_b - charge_a

    protocol_settings = _build_openfe_protocol_settings(
        cfg,
        chg_diff=chg_diff,
        allow_charge_change=bool(opt.allow_charge_change),
        is_custom_yaml=is_custom_yaml,
    )

    from openff.units import unit as offunit
    import openfe
    from openfe.protocols.openmm_rfe import RelativeHybridTopologyProtocol

    # Resolve mapping on original molecules before optional alignment.
    if graphml_mapping:
        atom_mapping = dict(graphml_mapping)
    else:
        off_tmp_a = _ensure_offmol_and_charges(
            mol_a, name_a, partial_charges=_extract_partial_charges(mol_a, node_a)
        )
        off_tmp_b = _ensure_offmol_and_charges(
            mol_b, name_b, partial_charges=_extract_partial_charges(mol_b, node_b)
        )
        smc_tmp_a = openfe.SmallMoleculeComponent.from_openff(off_tmp_a, name=name_a)
        smc_tmp_b = openfe.SmallMoleculeComponent.from_openff(off_tmp_b, name=name_b)
        atom_mapping = _compute_openfe_mapping(
            smc_tmp_a,
            smc_tmp_b,
            allow_ring_breaking=bool(opt.allow_ring_breaking),
            timeout_seconds=opt.mapping_timeout_seconds,
        )

    if not opt.allow_ring_breaking:
        _check_no_ring_breaking(mol_a, mol_b, atom_mapping)

    n_mapped_atoms = len(atom_mapping)
    n_mapped_heavy = sum(
        mol_a.GetAtomWithIdx(a).GetAtomicNum() > 1
        and mol_b.GetAtomWithIdx(b).GetAtomicNum() > 1
        for a, b in atom_mapping.items()
    )
    heavy_a = sum(atom.GetAtomicNum() > 1 for atom in mol_a.GetAtoms())
    heavy_b = sum(atom.GetAtomicNum() > 1 for atom in mol_b.GetAtoms())
    mapped_heavy_fraction = n_mapped_heavy / min(heavy_a, heavy_b)
    if mapped_heavy_fraction < opt.minimum_mapped_heavy_fraction:
        raise ValueError(
            f"Only {mapped_heavy_fraction:.3f} of smaller ligand heavy atoms map; "
            f"minimum is {opt.minimum_mapped_heavy_fraction:.3f}"
        )

    # Prepare complex_receptor.pdb and aligned ligand poses.
    frame_check: dict[str, Any]
    if water_mode == "gcmc_seeded":
        assert opt.bound_prmtop is not None and opt.bound_rst7 is not None
        shell_radius = float(cfg.get("hydration_shell_radius_angstrom", 10.0))
        mol_a_ready, mol_b_ready, norm_info, frame_check = _prepare_gcmc_seeded_complex(
            receptor_pdb=receptor_pdb,
            bound_prmtop=require_file(opt.bound_prmtop),
            bound_rst7=require_file(opt.bound_rst7),
            mol_a=mol_a,
            mol_b=mol_b,
            atom_mapping=atom_mapping,
            shell_radius=shell_radius,
            raw_out=output / "gcmc_seeded_raw.pdb",
            normalized_out=complex_receptor_pdb,
        )
    else:
        norm_info = normalize_receptor(
            receptor_pdb, complex_receptor_pdb, water_mode=water_mode
        )
        mol_a_ready, mol_b_ready = Chem.Mol(mol_a), Chem.Mol(mol_b)
        coords_a = np.asarray(mol_a_ready.GetConformer().GetPositions(), dtype=float)
        coords_b = np.asarray(mol_b_ready.GetConformer().GetPositions(), dtype=float)
        mapped_heavy_pairs = [
            (a, b)
            for a, b in atom_mapping.items()
            if mol_a_ready.GetAtomWithIdx(a).GetAtomicNum() > 1
            and mol_b_ready.GetAtomWithIdx(b).GetAtomicNum() > 1
        ]
        core_rmsd = (
            float(
                np.sqrt(
                    np.mean(
                        np.sum(
                            np.asarray([coords_a[a] - coords_b[b] for a, b in mapped_heavy_pairs])
                            ** 2,
                            axis=1,
                        )
                    )
                )
            )
            if mapped_heavy_pairs
            else 0.0
        )
        frame_check = {
            "protein_ca_rmsd_angstrom": 0.0,
            "ligA_self_rmsd_angstrom": 0.0,
            "mapped_core_rmsd_angstrom": core_rmsd,
            "hydration_shell_radius_angstrom": None,
        }

    # Build SmallMoleculeComponents preserving AM1-BCC partial charges.
    off_a = _ensure_offmol_and_charges(
        mol_a_ready, name_a, partial_charges=_extract_partial_charges(mol_a, node_a)
    )
    off_b = _ensure_offmol_and_charges(
        mol_b_ready, name_b, partial_charges=_extract_partial_charges(mol_b, node_b)
    )
    comp_a = openfe.SmallMoleculeComponent.from_openff(off_a, name=name_a)
    comp_b = openfe.SmallMoleculeComponent.from_openff(off_b, name=name_b)
    mapping = openfe.LigandAtomMapping(
        componentA=comp_a,
        componentB=comp_b,
        componentA_to_componentB=atom_mapping,
    )

    protein_comp = openfe.ProteinComponent.from_pdb_file(str(complex_receptor_pdb))
    solvent_comp = openfe.SolventComponent(
        positive_ion=str(cfg.get("positive_ion", "Na+")),
        negative_ion=str(cfg.get("negative_ion", "Cl-")),
        ion_concentration=float(cfg.get("ion_concentration_molar", 0.15)) * offunit.molar,
        neutralize=bool(cfg.get("neutralize", True)),
    )

    cofactor_components: dict[str, openfe.SmallMoleculeComponent] = {}
    if opt.cofactor_sdf is not None:
        for idx, (cmol, cname, _) in enumerate(_load_sdf_records(opt.cofactor_sdf), start=1):
            coff = _ensure_offmol_and_charges(
                cmol, cname, partial_charges=_extract_partial_charges(cmol)
            )
            cofactor_components[f"cofactor_{idx}"] = openfe.SmallMoleculeComponent.from_openff(
                coff, name=cname
            )

    complex_state_a = openfe.ChemicalSystem(
        {"protein": protein_comp, "ligand": comp_a, "solvent": solvent_comp, **cofactor_components},
        name=f"{edge_id}_complex_A",
    )
    complex_state_b = openfe.ChemicalSystem(
        {"protein": protein_comp, "ligand": comp_b, "solvent": solvent_comp, **cofactor_components},
        name=f"{edge_id}_complex_B",
    )
    solvent_state_a = openfe.ChemicalSystem(
        {"ligand": comp_a, "solvent": solvent_comp},
        name=f"{edge_id}_solvent_A",
    )
    solvent_state_b = openfe.ChemicalSystem(
        {"ligand": comp_b, "solvent": solvent_comp},
        name=f"{edge_id}_solvent_B",
    )

    protocol = RelativeHybridTopologyProtocol(settings=protocol_settings)
    protocol.validate(stateA=complex_state_a, stateB=complex_state_b, mapping=mapping)

    # Match OpenFE's own hybridtop_protocols behavior: small-molecule solvent boxes
    # need at least 1.5 nm dodecahedral padding so box half-height exceeds 1.1 nm cutoff.
    solvent_settings = protocol_settings.unfrozen_copy()
    cur_pad = solvent_settings.solvation_settings.solvent_padding
    if cur_pad is not None:
        pad_nm = max(float(cur_pad.to(offunit.nanometer).m), float(cfg.get("solvent_solvent_padding_nm", 1.5)), 1.5)
        solvent_settings.solvation_settings.solvent_padding = pad_nm * offunit.nanometer
    solvent_protocol = RelativeHybridTopologyProtocol(settings=solvent_settings)
    solvent_protocol.validate(stateA=solvent_state_a, stateB=solvent_state_b, mapping=mapping)

    complex_tx = openfe.Transformation(
        stateA=complex_state_a,
        stateB=complex_state_b,
        mapping=mapping,
        protocol=protocol,
        name=f"{edge_id}_complex",
    )
    solvent_tx = openfe.Transformation(
        stateA=solvent_state_a,
        stateB=solvent_state_b,
        mapping=mapping,
        protocol=solvent_protocol,
        name=f"{edge_id}_solvent",
    )
    complex_tx.to_json(complex_tx_path)
    solvent_tx.to_json(solvent_tx_path)

    pocket_centre = _parse_pocket_centre(opt.pocket_centre)
    if pocket_centre is None:
        a_coords = np.asarray(mol_a_ready.GetConformer().GetPositions(), dtype=float)
        a_heavy = a_coords[[a.GetAtomicNum() > 1 for a in mol_a_ready.GetAtoms()]]
        mean_xyz = a_heavy.mean(axis=0)
        pocket_centre = (float(mean_xyz[0]), float(mean_xyz[1]), float(mean_xyz[2]))
    pocket_waters_6a = _count_pocket_waters(complex_receptor_pdb, pocket_centre, radius=6.0)

    details = {
        "water_mode": water_mode,
        "edge_id": edge_id,
        "state_a": name_a,
        "state_b": name_b,
        "charge_a": charge_a,
        "charge_b": charge_b,
        "chg_diff": chg_diff,
        "allow_ring_breaking": bool(opt.allow_ring_breaking),
        "allow_charge_change": bool(opt.allow_charge_change),
        "explicit_charge_correction": bool(protocol_settings.alchemical_settings.explicit_charge_correction),
        "lambda_windows": int(protocol_settings.lambda_settings.lambda_windows),
        "n_replicas": int(protocol_settings.simulation_settings.n_replicas),
        "n_mapped_atoms": n_mapped_atoms,
        "n_mapped_heavy_atoms": n_mapped_heavy,
        "mapped_heavy_fraction": mapped_heavy_fraction,
        "retained_waters_in_receptor_pdb": int(norm_info["n_waters_retained"]),
        "pocket_centre_angstrom": list(pocket_centre),
        "pocket_waters_6a": pocket_waters_6a,
        "histidine_templates": norm_info["histidine_templates"],
        "frame_check": frame_check,
        "bound_input_topology_sha256": bound_top_sha,
        "bound_input_coordinates_sha256": bound_rst_sha,
        "settings_sha256": settings_sha,
        "complex_transformation": complex_tx_path.name,
        "solvent_transformation": solvent_tx_path.name,
        "complex_receptor_pdb": complex_receptor_pdb.name,
        "implementation": implementation,
    }
    complete_checkpoint(
        marker_path,
        signature=checkpoint_signature,
        outputs=expected_outputs,
        details=details,
    )
    payload = validate_recorded_outputs(marker_path)
    print(json.dumps(payload, indent=2), flush=True)
    print(f"FEP_PREPARATION={marker_path}", flush=True)


if __name__ == "__main__":
    main()
