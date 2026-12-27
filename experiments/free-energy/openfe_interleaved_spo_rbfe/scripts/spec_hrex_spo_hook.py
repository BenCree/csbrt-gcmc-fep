#!/usr/bin/env python3
"""Specify the masked active-wall SPO-GCMC hook inside OpenFE 1.10.0 HREX.

This standalone pre-GPU contract generator inspects the read-only ``csbrt``
source modules (without importing GPU stacks or modifying ``csbrt/``), checks
every referenced symbol, constant, guard, and YAML parameter programmatically,
specifies the interleaved NVT active-wall SPO-GCMC sub-step and adaptive lambda
schedule targeting ``BP4 >= 0.30`` swap acceptance, and writes the 12-row
machine-readable contract table to ``data/hook_contract_12.csv``.

Usage:
    python3 scripts/spec_hrex_spo_hook.py
    python3 scripts/spec_hrex_spo_hook.py --out path/to/hook_contract_12.csv
"""

from __future__ import annotations

import argparse
import ast
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Callable, Sequence

import yaml


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_CSBRT_SRC = REPO_ROOT / "csbrt" / "src" / "csbrt"
DEFAULT_OUT_CSV = EXPERIMENT_ROOT / "data" / "hook_contract_12.csv"

CONTRACT_STAGE = "pre_gpu_interface"
OPENFE_TARGET_VERSION = "1.10.0"
SPO_WATER_MODE_FLAG = "spo_interleaved_hrex"
BP4_SWAP_ACCEPTANCE_TARGET = 0.30
RING_BREAKING_WINDOW_FLOOR = 22
COMPLEX_PADDING_NM = 1.0
SOLVENT_PADDING_FLOOR_NM = 1.5
HMR_MASS_AMU = 3.0
HREX_TIMESTEP_FS = 4.0
LOCH_GCI_TIMESTEP_FS = 2.0
ADAMS_B_TOLERANCE = 1.0e-9
NET_CHARGE_TOL_E = 1.0e-2
MAX_SEED = 2147483647

CSV_COLUMNS = (
    "item_index",
    "contract_id",
    "subsystem",
    "csbrt_ref",
    "parameter_name",
    "target_value",
    "unit",
    "enforcement_mode",
    "fail_closed_action",
    "verified_in_spec_ok",
    "contract_stage",
)


@dataclass(frozen=True)
class InterleavedSpoHrexHookSpec:
    """Interface specification for masked active-wall SPO-GCMC inside OpenFE HREX."""

    openfe_version: str = OPENFE_TARGET_VERSION
    water_mode_flag: str = SPO_WATER_MODE_FLAG
    active_wall_ensemble: str = "NVT_constant_volume_substep"
    hrex_ensemble: str = "NPT_HybridRepexSampler_with_ghost_exclusion_mask"
    ghost_force_backend: str = "GhostNonGhostNonbondedForce_masked_in_NPT"
    hrex_timestep_fs: float = HREX_TIMESTEP_FS
    hrex_hydrogen_mass_amu: float = HMR_MASS_AMU
    spo_gcmc_timestep_fs: float = LOCH_GCI_TIMESTEP_FS
    adams_roundtrip_tol: float = ADAMS_B_TOLERANCE
    bp4_swap_acceptance_min: float = BP4_SWAP_ACCEPTANCE_TARGET
    baseline_lambda_windows: int = 11
    ring_breaking_window_floor: int = RING_BREAKING_WINDOW_FLOOR
    complex_padding_nm: float = COMPLEX_PADDING_NM
    solvent_padding_floor_nm: float = SOLVENT_PADDING_FLOOR_NM
    step_sequence: tuple[str, ...] = (
        "1. Validate water_mode=='spo_interleaved_hrex' outside static OPENFE_WATER_MODES.",
        "2. Apply ghost-water nonbonded exclusion mask before NPT HybridRepexSampler move.",
        "3. Freeze barostat and hand off box volume to constant-volume active-wall SPO-GCMC.",
        "4. Assert Adams B calibration (exp(+/-B), exp(+/-B_bulk)) within 1e-9 and |B| <= 80.",
        "5. Execute SPO-GCMC moves with ghost pool check (pool >= 1); re-apply ghost mask.",
        "6. Evaluate adjacent HREX / grand-canonical swaps and track BP4 acceptance.",
        "7. Refine lambda schedule by midpoint bisection where adjacent BP4 < 0.30.",
        "8. Verify per-task run_seed/gcmc_seed in seed_ledger.jsonl and persist sha256 checkpoint.",
    )


@dataclass(frozen=True)
class SourceBundle:
    """Read-only snapshot of inspected csbrt sources and parsed YAML config."""

    csbrt_src: Path
    texts: dict[str, str]
    trees: dict[str, ast.Module]
    settings: dict[str, Any]
    file_sha256: dict[str, str]
    csbrt_git_clean: bool


@dataclass(frozen=True)
class ContractItemSpec:
    """Declarative entry for one row of ``hook_contract_12.csv``."""

    item_index: int
    contract_id: str
    subsystem: str
    csbrt_ref: str
    parameter_name: str
    target_value: str
    unit: str
    enforcement_mode: str
    fail_closed_action: str
    check: Callable[[SourceBundle], tuple[bool, int, str]]


def propose_bisection_windows(
    lambdas: Sequence[float],
    adjacent_bp4: Sequence[float],
    *,
    target_bp4: float = BP4_SWAP_ACCEPTANCE_TARGET,
    is_ring_breaking: bool = False,
    min_ring_windows: int = RING_BREAKING_WINDOW_FLOOR,
) -> list[float]:
    """Propose an adaptive lambda schedule bisecting intervals with ``BP4 < target_bp4``.

    This pure-Python helper documents the adaptive schedule policy referenced by
    contract items 4 (``adaptive_lambda_bp4_target``) and 10
    (``ring_breaking_window_floor``).
    """
    pts = [float(x) for x in lambdas]
    if len(pts) < 2:
        raise ValueError(f"Expected at least 2 lambda points; got {len(pts)}")
    if len(adjacent_bp4) != len(pts) - 1:
        raise ValueError("adjacent_bp4 length must equal len(lambdas) - 1")
    if any(not (pts[i] < pts[i + 1]) for i in range(len(pts) - 1)):
        raise ValueError("lambdas must be strictly increasing")

    refined: list[float] = [pts[0]]
    for idx, acc in enumerate(adjacent_bp4):
        if float(acc) < float(target_bp4):
            refined.append(0.5 * (pts[idx] + pts[idx + 1]))
        refined.append(pts[idx + 1])

    if is_ring_breaking and len(refined) < int(min_ring_windows):
        # Uniformly densify the widest gaps until the ring-breaking floor is met.
        while len(refined) < int(min_ring_windows):
            gaps = [refined[i + 1] - refined[i] for i in range(len(refined) - 1)]
            widest = max(range(len(gaps)), key=gaps.__getitem__)
            refined.insert(widest + 1, 0.5 * (refined[widest] + refined[widest + 1]))
    return refined


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _has_def(tree: ast.Module, name: str) -> bool:
    return any(isinstance(node, ast.FunctionDef) and node.name == name for node in ast.walk(tree))


def _get_constant_literal(tree: ast.Module, name: str) -> Any:
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == name:
                    return ast.literal_eval(node.value)
    raise KeyError(f"Constant {name!r} not found")


def _check_csbrt_git_clean(csbrt_src: Path) -> bool:
    """Confirm read-only ``csbrt/`` has zero uncommitted modifications via git."""
    repo_root = csbrt_src.parents[2]
    if not (repo_root / ".git").exists():
        return False
    proc = subprocess.run(
        ["git", "-C", str(repo_root), "status", "--porcelain", "--", "csbrt"],
        check=False,
        capture_output=True,
        text=True,
    )
    return proc.returncode == 0 and proc.stdout.strip() == ""


def load_source_bundle(csbrt_src: Path) -> SourceBundle:
    """Read and parse the referenced read-only ``csbrt`` source files."""
    py_files = (
        "prepare_fep.py",
        "run_fep_leg.py",
        "gci_rex.py",
        "seeding.py",
        "pipeline_utils.py",
    )
    yaml_name = "openfe_settings.yaml"

    texts: dict[str, str] = {}
    trees: dict[str, ast.Module] = {}
    file_sha256: dict[str, str] = {}
    for fname in py_files:
        path = csbrt_src / fname
        if not path.is_file():
            raise FileNotFoundError(f"Missing required read-only csbrt file: {path}")
        raw = path.read_text(encoding="utf-8")
        texts[fname] = raw
        trees[fname] = ast.parse(raw, filename=str(path))
        file_sha256[fname] = _file_sha256(path)

    yaml_path = csbrt_src / yaml_name
    if not yaml_path.is_file():
        raise FileNotFoundError(f"Missing required read-only settings file: {yaml_path}")
    yaml_text = yaml_path.read_text(encoding="utf-8")
    settings = yaml.safe_load(yaml_text)
    if not isinstance(settings, dict):
        raise ValueError(f"{yaml_path} did not parse as a YAML mapping")
    texts[yaml_name] = yaml_text
    file_sha256[yaml_name] = _file_sha256(yaml_path)

    return SourceBundle(
        csbrt_src=csbrt_src,
        texts=texts,
        trees=trees,
        settings=settings,
        file_sha256=file_sha256,
        csbrt_git_clean=_check_csbrt_git_clean(csbrt_src),
    )


def _check_water_mode_guard(bundle: SourceBundle) -> tuple[bool, int, str]:
    text = bundle.texts["prepare_fep.py"]
    tree = bundle.trees["prepare_fep.py"]
    modes = _get_constant_literal(tree, "OPENFE_WATER_MODES")
    checks = [
        _has_def(tree, "validate_openfe_water_mode"),
        tuple(modes) == ("unseeded_dry", "crystal_retained", "gcmc_seeded"),
        SPO_WATER_MODE_FLAG not in modes,
        bool(re.search(r'if\s+water_mode\s*==\s*"gcmc_active"', text)),
        "raise NotImplementedError" in text,
    ]
    return all(checks), sum(checks), f"OPENFE_WATER_MODES={modes}; new_flag={SPO_WATER_MODE_FLAG}"


def _check_masked_active_wall(bundle: SourceBundle) -> tuple[bool, int, str]:
    prep = bundle.texts["prepare_fep.py"]
    rex = bundle.texts["gci_rex.py"]
    checks = [
        "HybridRepexSampler" in prep,
        "MultiStateSampler" in prep,
        "GhostNonGhostNonbondedForce" in prep,
        "ghost-water masks" in prep,
        "constant volume" in prep,
        "ghost_pool_size" in rex,
        "Ghost reservoir exhausted" in rex,
    ]
    return all(checks), sum(checks), "mask+NVT+ghost-pool hooks present"


def _check_adams_b_calibration(bundle: SourceBundle) -> tuple[bool, int, str]:
    rex = bundle.texts["gci_rex.py"]
    tree = bundle.trees["gci_rex.py"]
    max_abs_b = float(_get_constant_literal(tree, "GCI_MAX_ABS_B"))
    checks = [
        _has_def(tree, "assert_loch_adams_matches"),
        _has_def(tree, "metropolis_swap_acceptance"),
        max_abs_b == 80.0,
        "_exp_B_bulk" in rex and "_exp_minus_B_bulk" in rex,
        bool(re.search(r"tolerance:\s*float\s*=\s*1\.0e-9", rex)),
    ]
    return all(checks), sum(checks), f"GCI_MAX_ABS_B={max_abs_b}; tol=1e-9"


def _check_adaptive_lambda_bp4(bundle: SourceBundle) -> tuple[bool, int, str]:
    leg = bundle.texts["run_fep_leg.py"]
    leg_tree = bundle.trees["run_fep_leg.py"]
    rex_tree = bundle.trees["gci_rex.py"]
    checks = [
        bundle.settings.get("sampler_method") == "repex",
        int(bundle.settings.get("lambda_windows", 0)) == 11,
        _has_def(leg_tree, "_adjacent_overlaps"),
        "get_replica_transition_statistics" in leg,
        "min_adjacent_overlap" in leg,
        _has_def(rex_tree, "metropolis_swap_acceptance"),
    ]
    # Exercise adaptive schedule helper on a synthetic low-BP4 pair.
    proposed = propose_bisection_windows([0.0, 0.5, 1.0], [0.22, 0.45], target_bp4=BP4_SWAP_ACCEPTANCE_TARGET)
    checks.append(len(proposed) == 4 and proposed[1] == 0.25)
    return all(checks), sum(checks), f"bp4_target={BP4_SWAP_ACCEPTANCE_TARGET:.2f}; bisection_ok"


def _check_hmr_timestep(bundle: SourceBundle) -> tuple[bool, int, str]:
    prep = bundle.texts["prepare_fep.py"]
    rex_tree = bundle.trees["gci_rex.py"]
    ts_fs = float(bundle.settings.get("timestep_fs", -1.0))
    hmr = float(bundle.settings.get("hydrogen_mass", -1.0))
    loch_ts = float(_get_constant_literal(rex_tree, "TIMESTEP_FS"))
    checks = [
        ts_fs == HREX_TIMESTEP_FS,
        hmr == HMR_MASS_AMU,
        loch_ts == LOCH_GCI_TIMESTEP_FS,
        'cfg["hydrogen_mass"]' in prep,
        'cfg.get("timestep_fs", 4.0)' in prep,
    ]
    return all(checks), sum(checks), f"hrex={ts_fs}fs/hmr={hmr}amu; loch_gci={loch_ts}fs"


def _check_forcefield_stack(bundle: SourceBundle) -> tuple[bool, int, str]:
    ffs = list(bundle.settings.get("forcefields", []))
    smff = bundle.settings.get("small_molecule_forcefield")
    solvent = bundle.settings.get("solvent_model")
    checks = [
        "amber/ff14SB.xml" in ffs,
        "amber/tip3p_standard.xml" in ffs,
        smff == "openff-2.2.0",
        solvent == "tip3p",
    ]
    return all(checks), sum(checks), f"ff={ffs[0] if ffs else None}+{smff}+{solvent}"


def _check_softcore_gapsys(bundle: SourceBundle) -> tuple[bool, int, str]:
    prep = bundle.texts["prepare_fep.py"]
    sc_lj = bundle.settings.get("softcore_LJ")
    sc_alpha = float(bundle.settings.get("softcore_alpha", -1.0))
    checks = [
        sc_lj == "gapsys",
        sc_alpha == 0.85,
        'cfg["softcore_LJ"]' in prep,
        'cfg["softcore_alpha"]' in prep,
    ]
    return all(checks), sum(checks), f"softcore_LJ={sc_lj}; softcore_alpha={sc_alpha}"


def _check_padding_guard(bundle: SourceBundle) -> tuple[bool, int, str]:
    prep = bundle.texts["prepare_fep.py"]
    bound_pad = float(bundle.settings.get("solvent_padding_nm", -1.0))
    box_shape = bundle.settings.get("box_shape")
    checks = [
        bound_pad == COMPLEX_PADDING_NM,
        box_shape == "dodecahedron",
        bool(re.search(r'solvent_solvent_padding_nm",\s*1\.5\)\),\s*1\.5', prep)),
    ]
    return all(checks), sum(checks), f"bound={bound_pad}nm; free_floor>=1.5nm ({box_shape})"


def _check_zero_charge_change(bundle: SourceBundle) -> tuple[bool, int, str]:
    prep = bundle.texts["prepare_fep.py"]
    leg = bundle.texts["run_fep_leg.py"]
    checks = [
        bool(re.search(r"if\s+chg_diff\s*!=\s*0:", prep)),
        "if not allow_charge_change:" in prep,
        "--allow-charge-change" in prep,
        bundle.settings.get("explicit_charge_correction") is False,
        "built_system_net_charge_e" in leg,
        bool(re.search(r"math\.isclose\(net_charge,\s*0\.0,\s*abs_tol=1\.0e-2\)", leg)),
    ]
    return all(checks), sum(checks), "chg_diff==0 guard and net_charge tol=1e-2 e verified"


def _check_ring_breaking_floor(bundle: SourceBundle) -> tuple[bool, int, str]:
    prep = bundle.texts["prepare_fep.py"]
    tree = bundle.trees["prepare_fep.py"]
    checks = [
        _has_def(tree, "_check_no_ring_breaking"),
        "--allow-ring-breaking" in prep,
        bool(re.search(r"lam\.lambda_windows\s*=\s*22\b", prep)),
    ]
    proposed = propose_bisection_windows(
        [i / 10.0 for i in range(11)],
        [0.40] * 10,
        is_ring_breaking=True,
        min_ring_windows=RING_BREAKING_WINDOW_FLOOR,
    )
    checks.append(len(proposed) == RING_BREAKING_WINDOW_FLOOR)
    return all(checks), sum(checks), f"ring_break_guard+floor={RING_BREAKING_WINDOW_FLOOR}"


def _check_seed_ledger(bundle: SourceBundle) -> tuple[bool, int, str]:
    leg = bundle.texts["run_fep_leg.py"]
    seed_src = bundle.texts["seeding.py"]
    seed_tree = bundle.trees["seeding.py"]
    rex = bundle.texts["gci_rex.py"]
    max_seed = int(_get_constant_literal(seed_tree, "MAX_SEED"))
    role_codes = _get_constant_literal(seed_tree, "ROLE_CODES")
    checks = [
        max_seed == MAX_SEED,
        _has_def(seed_tree, "verify_seed_ledger"),
        _has_def(seed_tree, "derive_seed"),
        _has_def(seed_tree, "derive_loch_seed"),
        "gcmc" in role_codes,
        "from seeding import verify_seed_ledger" in leg,
        "SEED_LEDGER = \"seed_ledger.jsonl\"" in leg,
        "verify_seed_ledger(" in leg,
        "multiplexed_contexts=True" in leg,
        "walker_seeds" in rex and "rex_seed" in rex and "seed_ledger" in seed_src,
    ]
    return all(checks), sum(checks), f"MAX_SEED={max_seed}; roles={sorted(role_codes)}"


def _check_readonly_csbrt(bundle: SourceBundle) -> tuple[bool, int, str]:
    utils_tree = bundle.trees["pipeline_utils.py"]
    utils_text = bundle.texts["pipeline_utils.py"]
    leg = bundle.texts["run_fep_leg.py"]
    prep = bundle.texts["prepare_fep.py"]
    rex = bundle.texts["gci_rex.py"]
    checks = [
        bundle.csbrt_git_clean,
        _has_def(utils_tree, "complete_checkpoint"),
        _has_def(utils_tree, "sha256"),
        "output_sha256" in utils_text,
        "complete_checkpoint(" in leg and "sha256(" in leg,
        "complete_checkpoint(" in prep and "sha256(" in prep,
        "complete_checkpoint(" in rex and "sha256(" in rex,
    ]
    return all(checks), sum(checks), f"csbrt_git_clean={bundle.csbrt_git_clean}"


def build_contract_specs() -> list[ContractItemSpec]:
    """Return the ordered 12-item hook contract specification."""
    return [
        ContractItemSpec(
            item_index=1,
            contract_id="openfe_water_mode_guard",
            subsystem="water_mode_dispatch",
            csbrt_ref="prepare_fep.py:validate_openfe_water_mode",
            parameter_name="water_mode",
            target_value=SPO_WATER_MODE_FLAG,
            unit="mode_flag",
            enforcement_mode="opt_in_flag_distinct_from_static_OPENFE_WATER_MODES",
            fail_closed_action="raise NotImplementedError on unmasked gcmc_active or unknown mode",
            check=_check_water_mode_guard,
        ),
        ContractItemSpec(
            item_index=2,
            contract_id="masked_active_wall_gcmc",
            subsystem="hrex_gcmc_coupling",
            csbrt_ref="prepare_fep.py:validate_openfe_water_mode;gci_rex.py:_worker_main",
            parameter_name="ghost_mask_nvt_substep",
            target_value="masked_nvt_handoff",
            unit="protocol",
            enforcement_mode="ghost_water_mask_in_npt_HybridRepexSampler_and_nvt_spo_substep",
            fail_closed_action="abort_leg_on_unmasked_ghost_in_npt_or_ghost_pool_lt_1",
            check=_check_masked_active_wall,
        ),
        ContractItemSpec(
            item_index=3,
            contract_id="adams_b_calibration_handoff",
            subsystem="gcmc_calibration",
            csbrt_ref="gci_rex.py:assert_loch_adams_matches;gci_rex.py:metropolis_swap_acceptance",
            parameter_name="adams_b_roundtrip_tol",
            target_value="1e-9",
            unit="1",
            enforcement_mode="assert_exp_B_and_exp_B_bulk_match_with_abs_B_le_80",
            fail_closed_action="raise RuntimeError on Adams mismatch or ValueError if abs(B)>80",
            check=_check_adams_b_calibration,
        ),
        ContractItemSpec(
            item_index=4,
            contract_id="adaptive_lambda_bp4_target",
            subsystem="adaptive_lambda_schedule",
            csbrt_ref="run_fep_leg.py:_adjacent_overlaps;openfe_settings.yaml:sampler_method",
            parameter_name="bp4_swap_acceptance_min",
            target_value="0.30",
            unit="1",
            enforcement_mode="bisect_adjacent_lambda_gaps_until_bp4_swap_acceptance_ge_0.30",
            fail_closed_action="hold_production_and_insert_midpoint_lambda_window",
            check=_check_adaptive_lambda_bp4,
        ),
        ContractItemSpec(
            item_index=5,
            contract_id="hmr_timestep_stability",
            subsystem="integrator_stability",
            csbrt_ref="openfe_settings.yaml:timestep_fs;openfe_settings.yaml:hydrogen_mass",
            parameter_name="timestep_fs_hmr_3amu",
            target_value="4.0",
            unit="fs",
            enforcement_mode="pin_hmr_3.0_amu_at_4.0_fs_hrex_vs_2.0_fs_loch_gci_substep",
            fail_closed_action="halt_if_timestep_gt_4.0_fs_or_hydrogen_mass_lt_3.0_amu",
            check=_check_hmr_timestep,
        ),
        ContractItemSpec(
            item_index=6,
            contract_id="forcefield_stack_pinned",
            subsystem="forcefield_stack",
            csbrt_ref="openfe_settings.yaml:forcefields;openfe_settings.yaml:small_molecule_forcefield",
            parameter_name="forcefield_bundle",
            target_value="amber/ff14SB.xml+openff-2.2.0+tip3p",
            unit="identifier",
            enforcement_mode="exact_pin_ff14SB_openff_2_2_0_and_tip3p_solvent_model",
            fail_closed_action="raise ValueError on any protein_ff, ligand_ff, or water_model drift",
            check=_check_forcefield_stack,
        ),
        ContractItemSpec(
            item_index=7,
            contract_id="softcore_lj_gapsys",
            subsystem="alchemical_softcore",
            csbrt_ref="openfe_settings.yaml:softcore_LJ;openfe_settings.yaml:softcore_alpha",
            parameter_name="softcore_lj_alpha",
            target_value="gapsys:0.85",
            unit="1",
            enforcement_mode="pin_gapsys_softcore_LJ_with_softcore_alpha_0.85",
            fail_closed_action="raise ValueError if softcore_LJ!=gapsys or alpha!=0.85",
            check=_check_softcore_gapsys,
        ),
        ContractItemSpec(
            item_index=8,
            contract_id="complex_vs_solvent_padding",
            subsystem="solvation_geometry",
            csbrt_ref="openfe_settings.yaml:solvent_padding_nm;prepare_fep.py:main",
            parameter_name="padding_bound_vs_free_nm",
            target_value="bound=1.0;free>=1.5",
            unit="nm",
            enforcement_mode="dodecahedron_bound_1.0nm_and_solvent_pad_floor_1.5nm",
            fail_closed_action="reject_or_expand_free_box_if_solvent_padding_lt_1.5_nm",
            check=_check_padding_guard,
        ),
        ContractItemSpec(
            item_index=9,
            contract_id="zero_charge_change_guard",
            subsystem="electrostatics_charge_balance",
            csbrt_ref="prepare_fep.py:_build_openfe_protocol_settings;run_fep_leg.py:main",
            parameter_name="chg_diff_and_allow_charge_change",
            target_value="0",
            unit="e",
            enforcement_mode="require_chg_diff_eq_0_and_explicit_charge_correction_false",
            fail_closed_action="raise ValueError on chg_diff!=0 or RuntimeError if abs(Q)>0.01e",
            check=_check_zero_charge_change,
        ),
        ContractItemSpec(
            item_index=10,
            contract_id="ring_breaking_window_floor",
            subsystem="topology_mapping_schedule",
            csbrt_ref="prepare_fep.py:_check_no_ring_breaking;prepare_fep.py:_build_openfe_protocol_settings",
            parameter_name="initial_lambda_windows_ring_break",
            target_value="22",
            unit="windows",
            enforcement_mode="reject_unflagged_ring_break_and_floor_flagged_edges_at_22_windows",
            fail_closed_action="raise ValueError without --allow-ring-breaking or n_windows<22",
            check=_check_ring_breaking_floor,
        ),
        ContractItemSpec(
            item_index=11,
            contract_id="seed_ledger_isolation",
            subsystem="rng_reproducibility",
            csbrt_ref="run_fep_leg.py:verify_seed_ledger;seeding.py:derive_seed",
            parameter_name="run_seed_and_gcmc_seed",
            target_value="1..2147483647_unique",
            unit="seed_int",
            enforcement_mode="unique_per_task_run_seed_and_gcmc_seed_with_ledger_readback",
            fail_closed_action="raise RuntimeError on missing ledger, seed==0, mismatch, or collision",
            check=_check_seed_ledger,
        ),
        ContractItemSpec(
            item_index=12,
            contract_id="readonly_csbrt_boundary",
            subsystem="repo_provenance_checkpoint",
            csbrt_ref="run_fep_leg.py:complete_checkpoint;pipeline_utils.py:sha256",
            parameter_name="csbrt_edits_and_checkpoint_sha256",
            target_value="0",
            unit="files_changed",
            enforcement_mode="readonly_csbrt_boundary_plus_atomic_complete_checkpoint_sha256",
            fail_closed_action="abort_on_csbrt_diff_or_output_sha256_mismatch",
            check=_check_readonly_csbrt,
        ),
    ]


def write_contract_csv(rows: Sequence[dict[str, Any]], out_path: Path) -> str:
    """Atomically write the validated contract CSV and return its SHA-256 hex digest."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_name(f".{out_path.name}.tmp")
    with tmp_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_COLUMNS, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            for col in CSV_COLUMNS:
                val = row.get(col)
                if val is None or str(val).strip() == "" or str(val).strip().lower() == "nan":
                    raise ValueError(f"Empty/NaN cell detected in row {row.get('item_index')} col {col!r}")
            writer.writerow({col: row[col] for col in CSV_COLUMNS})
    tmp_path.replace(out_path)
    return _file_sha256(out_path)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT_CSV,
        help=f"Output CSV path (default: {DEFAULT_OUT_CSV})",
    )
    parser.add_argument(
        "--csbrt-src",
        type=Path,
        default=DEFAULT_CSBRT_SRC,
        help=f"Read-only csbrt source directory (default: {DEFAULT_CSBRT_SRC})",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    bundle = load_source_bundle(args.csbrt_src.resolve())
    hook_spec = InterleavedSpoHrexHookSpec()
    specs = build_contract_specs()
    if len(specs) != 12:
        raise RuntimeError(f"Expected exactly 12 contract items; got {len(specs)}")

    rows: list[dict[str, Any]] = []
    total_subchecks = 0
    failed_ids: list[str] = []
    notes: dict[str, str] = {}

    for spec in specs:
        ok, n_checks, detail = spec.check(bundle)
        total_subchecks += n_checks
        notes[spec.contract_id] = detail
        if not ok:
            failed_ids.append(spec.contract_id)
        rows.append(
            {
                "item_index": spec.item_index,
                "contract_id": spec.contract_id,
                "subsystem": spec.subsystem,
                "csbrt_ref": spec.csbrt_ref,
                "parameter_name": spec.parameter_name,
                "target_value": spec.target_value,
                "unit": spec.unit,
                "enforcement_mode": spec.enforcement_mode,
                "fail_closed_action": spec.fail_closed_action,
                "verified_in_spec_ok": int(bool(ok)),
                "contract_stage": CONTRACT_STAGE,
            }
        )

    csv_sha = write_contract_csv(rows, args.out.resolve())
    summary = {
        "hook_water_mode_flag": hook_spec.water_mode_flag,
        "openfe_target_version": hook_spec.openfe_version,
        "csv_path": str(args.out.resolve()),
        "csv_sha256": csv_sha,
        "row_count": len(rows),
        "columns": list(CSV_COLUMNS),
        "verified_contract_count": sum(r["verified_in_spec_ok"] for r in rows),
        "total_subchecks_passed": total_subchecks,
        "failed_contract_ids": failed_ids,
        "csbrt_git_clean": bundle.csbrt_git_clean,
        "csbrt_source_sha256": bundle.file_sha256,
        "verification_notes": notes,
    }
    print(json.dumps(summary, indent=2), flush=True)
    if failed_ids:
        print(f"ERROR: contract verification failed for: {failed_ids}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
