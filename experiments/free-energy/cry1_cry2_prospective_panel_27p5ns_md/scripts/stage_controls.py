#!/usr/bin/env python3
"""Generate negative, positive, and known-answer controls for the F1 prospective panel.

Writes three self-contained control CSVs under `data/`:
- `data/planted_bad_8.csv`: 8 planted-bad staging/receipt fixtures refused by validator.
- `data/clean_fixtures_8.csv`: 8 clean staging/receipt fixtures accepted by validator.
- `data/rmsd_offset_ka_8.csv`: 8 synthetic receptor-aligned rigid-translation frames
  centered at +2.50 angstrom (symmetric offsets [2.15..2.85] angstrom so bootstrap CI
  is non-degenerate while the mean recovers exact +2.50 angstrom).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

EXP_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = EXP_ROOT / "data"

ALLOWED_PDB_STRUCTURES = {"cry1_7dli", "cry2_7ej9", "cry2_7v8z"}
EXCLUDED_HOSTS = {"g0"}
ALLOWED_PACKING_K = {4, 2, 1}


def validate_staging_record(rec: dict[str, object], seen_seeds: set[int]) -> list[str]:
    """Return a list of rejection reasons; empty list means accepted."""
    reasons: list[str] = []
    sid = str(rec["candidate_structure_id"])
    if sid not in ALLOWED_PDB_STRUCTURES:
        reasons.append(f"non_pdb_or_quarantined_structure:{sid}")
    host = str(rec["host"])
    if host in EXCLUDED_HOSTS or not host.strip():
        reasons.append(f"excluded_or_missing_host:{host}")
    k = int(rec["packing_k"])
    if k not in ALLOWED_PACKING_K:
        reasons.append(f"invalid_packing_k:{k}")
    seed = int(rec["rng_seed"])
    if seed in seen_seeds:
        reasons.append(f"duplicate_rng_seed:{seed}")
    if int(rec["has_t0"]) != 1:
        reasons.append("missing_t0_frame")
    if float(rec["backbone_k_kj_mol_nm2"]) != 0.0:
        reasons.append(f"nonzero_kca_restraint:{rec['backbone_k_kj_mol_nm2']}")
    is_ctrl = int(rec.get("is_crystal_control", 0))
    pf = float(rec["packing_fraction"])
    if is_ctrl == 0 and pf > 0.85:
        reasons.append(f"itbm_packing_exceeds_0p85:{pf:.4f}")
    return reasons


def _centroid(pts: list[tuple[float, float, float]]) -> tuple[float, float, float]:
    n = float(len(pts))
    return (
        sum(p[0] for p in pts) / n,
        sum(p[1] for p in pts) / n,
        sum(p[2] for p in pts) / n,
    )


def _rmsd(a: list[tuple[float, float, float]], b: list[tuple[float, float, float]]) -> float:
    sq = 0.0
    for pa, pb in zip(a, b, strict=True):
        sq += (pa[0] - pb[0]) ** 2 + (pa[1] - pb[1]) ** 2 + (pa[2] - pb[2]) ** 2
    return math.sqrt(sq / float(len(a)))


def write_fixture_controls() -> None:
    clean_fixtures = [
        {
            "fixture_id": "clean_01_pareto_cry1_13188_5ns",
            "manifest_source": "pareto_cry1_12",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202700001,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.7579",
            "is_crystal_control": 0,
            "validation_note": "ok_5ns_k4_packed_pareto_cry1",
        },
        {
            "fixture_id": "clean_02_pareto_cry1_kl001_27p5ns",
            "manifest_source": "pareto_cry1_12",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 2,
            "rng_seed": 202709082,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.7953",
            "is_crystal_control": 1,
            "validation_note": "ok_27p5ns_k2_packed_crystal_control_cry1",
        },
        {
            "fixture_id": "clean_03_pareto_cry2_13188_5ns",
            "manifest_source": "pareto_cry2_12",
            "candidate_structure_id": "cry2_7ej9",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202712109,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.5832",
            "is_crystal_control": 0,
            "validation_note": "ok_5ns_k4_packed_pareto_cry2_7ej9",
        },
        {
            "fixture_id": "clean_04_pareto_cry2_shp656_27p5ns",
            "manifest_source": "pareto_cry2_12",
            "candidate_structure_id": "cry2_7v8z",
            "host": "rtx4090",
            "packing_k": 1,
            "rng_seed": 202721190,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.9593",
            "is_crystal_control": 1,
            "validation_note": "ok_27p5ns_unpacked_native_crystal_exempt",
        },
        {
            "fixture_id": "clean_05_probes_cry1_05169_5ns",
            "manifest_source": "probes_cry1_12",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202724217,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.5833",
            "is_crystal_control": 0,
            "validation_note": "ok_5ns_k4_packed_network_rank1_cry1",
        },
        {
            "fixture_id": "clean_06_probes_cry1_12774_27p5ns",
            "manifest_source": "probes_cry1_12",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 2,
            "rng_seed": 202733298,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.6706",
            "is_crystal_control": 0,
            "validation_note": "ok_27p5ns_k2_packed_top3_assay_cry1",
        },
        {
            "fixture_id": "clean_07_probes_cry2_12687_5ns",
            "manifest_source": "probes_cry2_12",
            "candidate_structure_id": "cry2_7v8z",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202736325,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.8178",
            "is_crystal_control": 0,
            "validation_note": "ok_5ns_k4_packed_network_rank1_cry2",
        },
        {
            "fixture_id": "clean_08_probes_cry2_09932_27p5ns",
            "manifest_source": "probes_cry2_12",
            "candidate_structure_id": "cry2_7v8z",
            "host": "rtx4090",
            "packing_k": 2,
            "rng_seed": 202745406,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.7839",
            "is_crystal_control": 0,
            "validation_note": "ok_27p5ns_k2_packed_top3_assay_cry2",
        },
    ]

    bad_fixtures = [
        {
            "fixture_id": "bad_01_duplicate_rng_seed",
            "defect_kind": "duplicate_rng_seed",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202700001,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.7579",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_02_quarantined_an139_phr",
            "defect_kind": "quarantined_non_pdb",
            "candidate_structure_id": "cry1_an139_phr",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202790002,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.7200",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_03_excluded_host_g0",
            "defect_kind": "excluded_host",
            "candidate_structure_id": "cry2_7v8z",
            "host": "g0",
            "packing_k": 2,
            "rng_seed": 202790003,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.7839",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_04_wrong_packing_k3",
            "defect_kind": "wrong_packing_k",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 3,
            "rng_seed": 202790004,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.6124",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_05_missing_t0_frame",
            "defect_kind": "missing_t0",
            "candidate_structure_id": "cry2_7ej9",
            "host": "rtx4090",
            "packing_k": 2,
            "rng_seed": 202790005,
            "has_t0": 0,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.5832",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_06_nonzero_kca_restraint",
            "defect_kind": "nonzero_kca",
            "candidate_structure_id": "cry1_7dli",
            "host": "rtx4090",
            "packing_k": 4,
            "rng_seed": 202790006,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "50.0",
            "packing_fraction": "0.5833",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_07_quarantined_h08_pocket",
            "defect_kind": "quarantined_non_pdb",
            "candidate_structure_id": "cry1_h08",
            "host": "rtx4090",
            "packing_k": 2,
            "rng_seed": 202790007,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.6500",
            "is_crystal_control": 0,
        },
        {
            "fixture_id": "bad_08_excess_itbm_packing_0p92",
            "defect_kind": "packing_fraction_violation",
            "candidate_structure_id": "cry2_7v8z",
            "host": "rtx4090",
            "packing_k": 2,
            "rng_seed": 202790008,
            "has_t0": 1,
            "backbone_k_kj_mol_nm2": "0.0",
            "packing_fraction": "0.9200",
            "is_crystal_control": 0,
        },
    ]

    seen_seeds: set[int] = set()
    clean_out: list[dict[str, object]] = []
    for rec in clean_fixtures:
        reasons = validate_staging_record(rec, seen_seeds)
        if not reasons:
            seen_seeds.add(int(rec["rng_seed"]))
        row = dict(rec)
        row["accepted_ok"] = 1 if not reasons else 0
        clean_out.append(row)

    bad_out: list[dict[str, object]] = []
    for rec in bad_fixtures:
        reasons = validate_staging_record(rec, seen_seeds)
        row = dict(rec)
        row["validator_refused_ok"] = 1 if reasons else 0
        row["falsely_accepted"] = 0 if reasons else 1
        row["rejection_reason"] = ";".join(reasons) if reasons else "NONE"
        bad_out.append(row)

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with (DATA_DIR / "clean_fixtures_8.csv").open("w", newline="", encoding="utf-8") as fh:
        fields = [
            "fixture_id",
            "manifest_source",
            "candidate_structure_id",
            "host",
            "packing_k",
            "rng_seed",
            "has_t0",
            "backbone_k_kj_mol_nm2",
            "packing_fraction",
            "is_crystal_control",
            "accepted_ok",
            "validation_note",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(clean_out)

    with (DATA_DIR / "planted_bad_8.csv").open("w", newline="", encoding="utf-8") as fh:
        fields = [
            "fixture_id",
            "defect_kind",
            "candidate_structure_id",
            "host",
            "packing_k",
            "rng_seed",
            "has_t0",
            "backbone_k_kj_mol_nm2",
            "packing_fraction",
            "is_crystal_control",
            "validator_refused_ok",
            "falsely_accepted",
            "rejection_reason",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(bad_out)


def write_rmsd_offset_known_answer() -> None:
    # Deterministic 12-atom receptor + 12-atom ligand reference frame (angstrom).
    receptor_ref = [(float(i), math.sin(i), math.cos(i)) for i in range(12)]
    ligand_ref = [(0.5 * i, 1.2 + 0.3 * math.cos(i), -0.8 + 0.4 * math.sin(i)) for i in range(12)]

    # Symmetric 8-case rigid translation offsets whose exact mean is 2.500000 angstrom.
    # Directions vary across axes to prove full 3D Euclidean recovery.
    offsets = [
        ("ka_01_x_axis", 2.15, (1.0, 0.0, 0.0)),
        ("ka_02_y_axis", 2.25, (0.0, 1.0, 0.0)),
        ("ka_03_z_axis", 2.35, (0.0, 0.0, 1.0)),
        ("ka_04_xy_diag", 2.45, (1.0, 1.0, 0.0)),
        ("ka_05_xz_diag", 2.55, (1.0, 0.0, -1.0)),
        ("ka_06_yz_diag", 2.65, (0.0, -1.0, 1.0)),
        ("ka_07_xyz_pos", 2.75, (1.0, 1.0, 1.0)),
        ("ka_08_xyz_mix", 2.85, (-1.0, 2.0, -2.0)),
    ]

    # Global frame shift verifies receptor-centroid alignment removes box drift.
    frame_drift = (11.3, -4.7, 6.2)
    rec_c0 = _centroid(receptor_ref)

    rows: list[dict[str, object]] = []
    for case_id, target_norm, direction in offsets:
        dnorm = math.sqrt(direction[0] ** 2 + direction[1] ** 2 + direction[2] ** 2)
        tx, ty, tz = (target_norm * c / dnorm for c in direction)

        receptor_mob = [(p[0] + frame_drift[0], p[1] + frame_drift[1], p[2] + frame_drift[2]) for p in receptor_ref]
        ligand_mob = [
            (p[0] + frame_drift[0] + tx, p[1] + frame_drift[1] + ty, p[2] + frame_drift[2] + tz)
            for p in ligand_ref
        ]

        rec_c1 = _centroid(receptor_mob)
        shift = (rec_c1[0] - rec_c0[0], rec_c1[1] - rec_c0[1], rec_c1[2] - rec_c0[2])
        ligand_aligned = [(p[0] - shift[0], p[1] - shift[1], p[2] - shift[2]) for p in ligand_mob]
        measured_rmsd = _rmsd(ligand_ref, ligand_aligned)

        # Broken control: superposing the ligand onto itself erases rigid translation.
        lig_c0 = _centroid(ligand_ref)
        lig_c1 = _centroid(ligand_mob)
        lig_ref_c = [(p[0] - lig_c0[0], p[1] - lig_c0[1], p[2] - lig_c0[2]) for p in ligand_ref]
        lig_mob_c = [(p[0] - lig_c1[0], p[1] - lig_c1[1], p[2] - lig_c1[2]) for p in ligand_mob]
        superposed_rmsd = _rmsd(lig_ref_c, lig_mob_c)

        abs_err = abs(measured_rmsd - target_norm)
        rows.append(
            {
                "case_id": case_id,
                "declared_offset_A": f"{target_norm:.6f}",
                "tx_A": f"{tx:.6f}",
                "ty_A": f"{ty:.6f}",
                "tz_A": f"{tz:.6f}",
                "measured_rmsd_A": f"{measured_rmsd:.6f}",
                "superposed_rmsd_A": f"{superposed_rmsd:.6f}",
                "abs_err_A": f"{abs_err:.6f}",
                "recovery_ok": 1 if abs_err < 1e-6 and superposed_rmsd < 1e-6 else 0,
            }
        )

    with (DATA_DIR / "rmsd_offset_ka_8.csv").open("w", newline="", encoding="utf-8") as fh:
        fields = [
            "case_id",
            "declared_offset_A",
            "tx_A",
            "ty_A",
            "tz_A",
            "measured_rmsd_A",
            "superposed_rmsd_A",
            "abs_err_A",
            "recovery_ok",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    write_fixture_controls()
    write_rmsd_offset_known_answer()
    print(f"Wrote control CSVs to {DATA_DIR}")


if __name__ == "__main__":
    main()
