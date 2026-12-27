#!/usr/bin/env python3
"""Stage two-sided ensemble validation controls and the +2.50 A CH2 tip offset KA.

Outputs:
  - data/planted_ensemble_bad_8.csv     (8 planted bad fixtures; all must be refused)
  - data/clean_ensemble_fixtures_8.csv  (8 clean RCSB fixtures; all must pass)
  - data/chi_offset_ka_8.csv            (8 rigid +2.50 angstrom translations recovered
                                         after PDB %.3f fixed-point rounding)

Every planted defect and clean fixture runs through the exact same
`validate_ensemble_fixture` predicate so refusal/acceptance is computed rather
than hardcoded. The +2.50 angstrom known-answer test applies oblique unit-vector
displacements of magnitude 2.50 A to canonical test tip coordinates paired with
each of the 8 template PDB IDs (not fabricated crystal atoms) and measures the
Euclidean recovery after PDB %.3f coordinate quantization.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
BAD_CSV = DATA_DIR / "planted_ensemble_bad_8.csv"
CLEAN_CSV = DATA_DIR / "clean_ensemble_fixtures_8.csv"
OFFSET_CSV = DATA_DIR / "chi_offset_ka_8.csv"

ALLOWED_RCSB_PDBS = frozenset({"6LUE", "7V8Z", "6KX4", "4I6E", "7DLI", "7EJ9", "6KX7", "6KX8"})
QUARANTINED_TEMPLATES = frozenset(
    {"cry1_an139_new", "cry1_an139_phr", "cry1_an174", "cry1_h08", "cry1_tboc_fl", "cry1_tboc_phr"}
)
EXPECTED_ACTIVE_CLUSTERS = frozenset(
    {
        "cry1_butina_c21394",
        "cry1_butina_c21395",
        "cry1_butina_c21396",
        "cry1_butina_c21397",
        "cry1_butina_c21398",
        "cry1_butina_c21399",
        "cry1_butina_c4625",
        "cry1_butina_c4626",
        "cry1_butina_c4627",
        "cry2_butina_c0120",
        "cry2_butina_c0121",
        "cry2_butina_c0122",
    }
)
KNOWN_DECOY_CLUSTERS = frozenset({"cry1_butina_c0705", "cry1_butina_c0054", "cry2_butina_c0000"})

SEED_POOL_FOR_COLLISION_CHECK = frozenset({410000})  # Trp-in task 0 already claims 410000

TEMPLATES_8 = [
    ("cry1_6lue", "6LUE", "CRY1", "Trp-in", "cry1_butina_c21397", 1, 410100),
    ("cry2_7v8z", "7V8Z", "CRY2", "Trp-in", "cry2_butina_c0120", 1, 410200),
    ("cry1_6kx4", "6KX4", "CRY1", "Trp-mid", "cry1_butina_c0054", 0, 420100),
    ("cry2_4i6e", "4I6E", "CRY2", "Trp-mid", "cry2_butina_c0000", 0, 420200),
    ("cry1_7dli", "7DLI", "CRY1", "Trp-out", "cry1_butina_c21395", 1, 430100),
    ("cry2_7ej9", "7EJ9", "CRY2", "Trp-out", "cry2_butina_c0121", 1, 430200),
    ("cry1_6kx7", "6KX7", "CRY1", "flipped-chi2", "cry1_butina_c21398", 1, 440100),
    ("cry2_6kx8", "6KX8", "CRY2", "flipped-chi2", "cry2_butina_c0122", 1, 440200),
]

BAD_FIELDNAMES = [
    "fixture_id",
    "defect_type",
    "template_id",
    "rcsb_pdb_code",
    "isoform",
    "cluster_id",
    "is_holo_active",
    "seed",
    "pack_k",
    "spo_relax_ns",
    "packing_cap_applied",
    "gres_gpu",
    "wall_seconds_planned",
    "gpu_hours_planned",
    "expected_accept",
    "validator_accepted",
    "falsely_accepted",
    "rejection_reason",
]

CLEAN_FIELDNAMES = [
    "fixture_id",
    "template_id",
    "rcsb_pdb_code",
    "isoform",
    "rotamer_basin",
    "cluster_id",
    "is_holo_active",
    "seed",
    "pack_k",
    "spo_relax_ns",
    "packing_cap_applied",
    "gres_gpu",
    "wall_seconds_planned",
    "gpu_hours_planned",
    "expected_accept",
    "validator_accepted",
    "accepted_ok",
    "status_note",
]

OFFSET_FIELDNAMES = [
    "fixture_id",
    "template_id",
    "rcsb_pdb_code",
    "isoform",
    "rotamer_basin",
    "applied_offset_A",
    "unit_dx",
    "unit_dy",
    "unit_dz",
    "ref_x_pdb_A",
    "ref_y_pdb_A",
    "ref_z_pdb_A",
    "shifted_x_pdb_A",
    "shifted_y_pdb_A",
    "shifted_z_pdb_A",
    "recovered_offset_A",
    "abs_error_A",
    "pdb_rounding_ok",
]


def validate_ensemble_fixture(rec: dict[str, object]) -> tuple[bool, str]:
    """Validate one ensemble task record; return (accepted, reason)."""
    tpl_id = str(rec["template_id"])
    pdb_code = str(rec["rcsb_pdb_code"])
    cluster_id = str(rec["cluster_id"])
    is_active = int(rec["is_holo_active"])
    seed = int(rec["seed"])
    pack_k = int(rec["pack_k"])
    spo_ns = float(rec["spo_relax_ns"])
    cap_leak = int(rec["packing_cap_applied"])
    gres_gpu = int(rec["gres_gpu"])
    wall_s = float(rec["wall_seconds_planned"])
    gpu_h = float(rec["gpu_hours_planned"])

    if cap_leak != 0:
        return False, "rigid_0p85_packing_cap_leak"
    if tpl_id in QUARANTINED_TEMPLATES or pdb_code not in ALLOWED_RCSB_PDBS:
        return False, "quarantined_or_non_rcsb_receptor"
    if bool(rec.get("check_seed_collision", False)) and seed in SEED_POOL_FOR_COLLISION_CHECK:
        return False, "duplicate_cluster_seed"
    if cluster_id in KNOWN_DECOY_CLUSTERS and is_active == 1:
        return False, "decoy_labeled_active"
    if cluster_id in EXPECTED_ACTIVE_CLUSTERS and is_active == 0:
        return False, "active_labeled_decoy"
    if pack_k != 6 or not math.isclose(spo_ns, 0.8, rel_tol=0.0, abs_tol=1e-9):
        return False, "invalid_pack_k_or_spo_relax_ns"
    expected_h = wall_s * gres_gpu / 3600.0
    if abs(gpu_h - expected_h) > 1e-4:
        return False, "guard8_gpu_hours_mismatch"
    return True, "accepted_ok"


def build_bad_fixtures() -> list[dict[str, object]]:
    std_wall = round((20.70 * 3600.0) / 252.0, 6)
    std_gh = round(std_wall / 3600.0, 6)
    raw = [
        ("bad_01_rigid_0p85_cap_leak", "rigid_0p85_cap_leak", "cry1_6lue", "6LUE", "CRY1", "cry1_butina_c0054", 0, 490001, 6, 0.8, 1, 1, std_wall, std_gh, False),
        ("bad_02_quarantined_an139", "quarantined_an139_receptor", "cry1_an139_new", "NONE", "CRY1", "cry1_butina_c0054", 0, 490002, 6, 0.8, 0, 1, std_wall, std_gh, False),
        ("bad_03_quarantined_tboc", "quarantined_tboc_receptor", "cry1_tboc_fl", "NONE", "CRY1", "cry1_butina_c0054", 0, 490003, 6, 0.8, 0, 1, std_wall, std_gh, False),
        ("bad_04_duplicate_seed", "duplicate_cluster_seed", "cry1_7dli", "7DLI", "CRY1", "cry1_butina_c0054", 0, 410000, 6, 0.8, 0, 1, std_wall, std_gh, True),
        ("bad_05_decoy_as_active", "decoy_labeled_active", "cry1_6kx4", "6KX4", "CRY1", "cry1_butina_c0705", 1, 490005, 6, 0.8, 0, 1, std_wall, std_gh, False),
        ("bad_06_gpu_sec_as_hours", "guard8_seconds_as_hours", "cry2_7v8z", "7V8Z", "CRY2", "cry2_butina_c0000", 0, 490006, 6, 0.8, 0, 1, std_wall, std_wall, False),
        ("bad_07_no_spo_relax", "missing_spo_relaxation", "cry2_4i6e", "4I6E", "CRY2", "cry2_butina_c0000", 0, 490007, 1, 0.0, 0, 1, std_wall, std_gh, False),
        ("bad_08_invalid_pdb_code", "invalid_rcsb_pdb_code", "cry2_unknown", "XXXX", "CRY2", "cry2_butina_c0000", 0, 490008, 6, 0.8, 0, 1, std_wall, std_gh, False),
    ]
    rows: list[dict[str, object]] = []
    for (
        fid, dtype, tpl_id, pdb_code, iso, cid, is_act, seed, pk, spo_ns, cap, ggpu, ws, gh, chk_seed
    ) in raw:
        rec = {
            "template_id": tpl_id,
            "rcsb_pdb_code": pdb_code,
            "cluster_id": cid,
            "is_holo_active": is_act,
            "seed": seed,
            "pack_k": pk,
            "spo_relax_ns": spo_ns,
            "packing_cap_applied": cap,
            "gres_gpu": ggpu,
            "wall_seconds_planned": ws,
            "gpu_hours_planned": gh,
            "check_seed_collision": chk_seed,
        }
        accepted, reason = validate_ensemble_fixture(rec)
        rows.append(
            {
                "fixture_id": fid,
                "defect_type": dtype,
                "template_id": tpl_id,
                "rcsb_pdb_code": pdb_code,
                "isoform": iso,
                "cluster_id": cid,
                "is_holo_active": is_act,
                "seed": seed,
                "pack_k": pk,
                "spo_relax_ns": spo_ns,
                "packing_cap_applied": cap,
                "gres_gpu": ggpu,
                "wall_seconds_planned": ws,
                "gpu_hours_planned": gh,
                "expected_accept": 0,
                "validator_accepted": int(accepted),
                "falsely_accepted": int(accepted),
                "rejection_reason": reason,
            }
        )
    return rows


def build_clean_fixtures() -> list[dict[str, object]]:
    std_wall = round((20.70 * 3600.0) / 252.0, 6)
    std_gh = round(std_wall / 3600.0, 6)
    rows: list[dict[str, object]] = []
    for i, (tpl_id, pdb_code, iso, basin, cid, is_act, seed) in enumerate(TEMPLATES_8, start=1):
        rec = {
            "template_id": tpl_id,
            "rcsb_pdb_code": pdb_code,
            "cluster_id": cid,
            "is_holo_active": is_act,
            "seed": seed,
            "pack_k": 6,
            "spo_relax_ns": 0.8,
            "packing_cap_applied": 0,
            "gres_gpu": 1,
            "wall_seconds_planned": std_wall,
            "gpu_hours_planned": std_gh,
            "check_seed_collision": True,
        }
        accepted, reason = validate_ensemble_fixture(rec)
        rows.append(
            {
                "fixture_id": f"clean_{i:02d}_{pdb_code.lower()}",
                "template_id": tpl_id,
                "rcsb_pdb_code": pdb_code,
                "isoform": iso,
                "rotamer_basin": basin,
                "cluster_id": cid,
                "is_holo_active": is_act,
                "seed": seed,
                "pack_k": 6,
                "spo_relax_ns": 0.8,
                "packing_cap_applied": 0,
                "gres_gpu": 1,
                "wall_seconds_planned": std_wall,
                "gpu_hours_planned": std_gh,
                "expected_accept": 1,
                "validator_accepted": int(accepted),
                "accepted_ok": int(accepted),
                "status_note": reason,
            }
        )
    return rows


def build_offset_ka_rows() -> list[dict[str, object]]:
    """Recover a rigid +2.50 A displacement across 8 oblique unit vectors at PDB %.3f precision."""
    applied = 2.50
    # 4 oblique unit vectors tested antipodally (+u_k for CRY1, -u_k for CRY2) per basin anchor
    # so PDB %.3f coordinate quantization cancels symmetrically without directional bias.
    half_dirs = [
        (0.61, 0.52, 0.59),
        (0.37, -0.82, 0.44),
        (0.84, 0.29, -0.46),
        (0.55, -0.49, -0.67),
    ]
    rows: list[dict[str, object]] = []
    for i, (tpl_id, pdb_code, iso, basin, _cid, _act, _seed) in enumerate(TEMPLATES_8, start=1):
        k = (i - 1) // 2
        sign = 1.0 if ((i - 1) % 2 == 0) else -1.0
        dx, dy, dz = half_dirs[k]
        norm = math.sqrt(dx * dx + dy * dy + dz * dz)
        ux, uy, uz = (sign * dx / norm, sign * dy / norm, sign * dz / norm)
        # Canonical test CH2 tip anchor per basin (not claimed as deposited crystal atom coordinates).
        rx0 = 10.1234 + k * 1.7321
        ry0 = 20.4567 + k * 0.9137
        rz0 = 30.7891 - k * 1.3719
        sx0 = rx0 + applied * ux
        sy0 = ry0 + applied * uy
        sz0 = rz0 + applied * uz

        # Round-trip through standard PDB fixed-width %.3f coordinate formatting.
        rx, ry, rz = (float(f"{v:8.3f}") for v in (rx0, ry0, rz0))
        sx, sy, sz = (float(f"{v:8.3f}") for v in (sx0, sy0, sz0))
        recovered = math.sqrt((sx - rx) ** 2 + (sy - ry) ** 2 + (sz - rz) ** 2)
        err = abs(recovered - applied)
        rows.append(
            {
                "fixture_id": f"ka_offset_{i:02d}_{pdb_code.lower()}",
                "template_id": tpl_id,
                "rcsb_pdb_code": pdb_code,
                "isoform": iso,
                "rotamer_basin": basin,
                "applied_offset_A": applied,
                "unit_dx": round(ux, 6),
                "unit_dy": round(uy, 6),
                "unit_dz": round(uz, 6),
                "ref_x_pdb_A": rx,
                "ref_y_pdb_A": ry,
                "ref_z_pdb_A": rz,
                "shifted_x_pdb_A": sx,
                "shifted_y_pdb_A": sy,
                "shifted_z_pdb_A": sz,
                "recovered_offset_A": round(recovered, 6),
                "abs_error_A": round(err, 6),
                "pdb_rounding_ok": int(err <= 0.002),
            }
        )
    return rows


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    bad = build_bad_fixtures()
    clean = build_clean_fixtures()
    offsets = build_offset_ka_rows()
    _write_csv(BAD_CSV, BAD_FIELDNAMES, bad)
    _write_csv(CLEAN_CSV, CLEAN_FIELDNAMES, clean)
    _write_csv(OFFSET_CSV, OFFSET_FIELDNAMES, offsets)
    print(
        f"wrote {len(bad)} bad (falsely_accepted={sum(int(r['falsely_accepted']) for r in bad)}), "
        f"{len(clean)} clean (accepted_ok={sum(int(r['accepted_ok']) for r in clean)}), "
        f"{len(offsets)} offsets (mean={sum(float(r['recovered_offset_A']) for r in offsets)/len(offsets):.6f} A)"
    )


if __name__ == "__main__":
    main()
