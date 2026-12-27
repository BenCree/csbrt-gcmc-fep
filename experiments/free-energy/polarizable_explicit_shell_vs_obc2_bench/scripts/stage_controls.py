#!/usr/bin/env python3
"""Stage two-sided shell-manifest controls and rigid +2.50 A offset known-answer checks for F5.

Produces three control CSVs under data/:
  - planted_shell_defects_8.csv: 8 deliberately defective shell fixtures (must ALL be rejected)
  - clean_shell_fixtures_8.csv:  8 valid shell fixtures including packed GPU budgets (must ALL pass)
  - offset_ka_8.csv:             8 PDB %.3f A fixed-column rigid +2.50 A translation round-trips
"""
from __future__ import annotations

import argparse
import csv
import math
import random
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parents[1] / "data"
QUARANTINED_PDBS = frozenset({"AN139", "AN174", "TBOC", "H08"})
QUARANTINED_TOKENS = ("an139", "an174", "tboc", "h08")
REQUIRED_SHELL_RADIUS_A = 6.0
REQUIRED_FRAMES = 20
MAX_ASYMPTOTE_DRIFT_A = 0.05
GUARD8_TOL = 1e-6
APPLIED_OFFSET_A = 2.50
OFFSET_RNG_SEED = 20261227


def validate_shell_fixture(rec: dict[str, object]) -> tuple[bool, str]:
    """Validate one explicit 6.0 A shell staging fixture; returns (accepted, reason)."""
    pdb_id = str(rec["pdb_id"]).strip().upper()
    blob = f"{rec['fixture_id']} {pdb_id}".lower()
    if pdb_id in QUARANTINED_PDBS or any(tok in blob for tok in QUARANTINED_TOKENS):
        return False, "quarantined_non_pdb"
    if len(pdb_id) != 4 or not pdb_id.isalnum():
        return False, "invalid_pdb_id"
    if int(rec["pbc_enabled"]) != 1:
        return False, "missing_pbc"
    if int(rec["obc2_enabled"]) != 0:
        return False, "obc2_continuum_leak"
    radius = float(rec["shell_radius_A"])
    if not math.isfinite(radius) or abs(radius - REQUIRED_SHELL_RADIUS_A) > 1e-9:
        return False, "wrong_shell_radius"
    if int(rec["n_spo_gcmc_frames"]) != REQUIRED_FRAMES:
        return False, "wrong_frame_count"
    drift = float(rec["asymptote_500a_drift_A"])
    if not math.isfinite(drift) or abs(drift) > MAX_ASYMPTOTE_DRIFT_A:
        return False, "half_cell_500a_drift"
    seed = int(rec["rng_seed"])
    if seed <= 0:
        return False, "invalid_rng_seed"
    wall_s = float(rec["wall_seconds"])
    gres = int(rec["gres_gpu"])
    k_packed = int(rec["k_packed"])
    gpu_h = float(rec["gpu_hours"])
    if wall_s < 0 or gres <= 0 or k_packed <= 0 or not math.isfinite(gpu_h):
        return False, "invalid_guard8_inputs"
    expected_gpu_h = wall_s * gres / (3600.0 * k_packed)
    if abs(gpu_h - expected_gpu_h) >= GUARD8_TOL:
        return False, "guard8_budget_mismatch"
    return True, "ok"


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def build_planted_defects() -> list[dict[str, object]]:
    raw = [
        {
            "fixture_id": "bad_01_missing_pbc",
            "defect_kind": "missing_pbc",
            "pdb_id": "5I88",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 0,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": 100001,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
        {
            "fixture_id": "bad_02_obc2_continuum_leak",
            "defect_kind": "obc2_continuum_leak",
            "pdb_id": "3RLP",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 1,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": 100002,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
        {
            "fixture_id": "bad_03_quarantined_an139",
            "defect_kind": "quarantined_non_pdb",
            "pdb_id": "AN139",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": 100003,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
        {
            "fixture_id": "bad_04_half_cell_500a_drift",
            "defect_kind": "half_cell_500a_drift",
            "pdb_id": "2E9V",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 500.0,
            "rng_seed": 100004,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
        {
            "fixture_id": "bad_05_negative_rng_seed",
            "defect_kind": "negative_rng_seed",
            "pdb_id": "2ZFF",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": -42,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
        {
            "fixture_id": "bad_06_wrong_shell_radius_4a",
            "defect_kind": "wrong_shell_radius",
            "pdb_id": "6KX4",
            "shell_radius_A": 4.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": 100006,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
        {
            "fixture_id": "bad_07_guard8_kpacked_omitted",
            "defect_kind": "guard8_budget_mismatch",
            "pdb_id": "7V8Z",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": 100007,
            "wall_seconds": 3600.0,
            "gres_gpu": 1,
            "k_packed": 4,
            "gpu_hours": 1.0,
        },
        {
            "fixture_id": "bad_08_quarantined_h08",
            "defect_kind": "quarantined_non_pdb",
            "pdb_id": "H08",
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": 100008,
            "wall_seconds": 628.085106,
            "gres_gpu": 1,
            "k_packed": 1,
            "gpu_hours": 0.17446809,
        },
    ]
    out: list[dict[str, object]] = []
    for rec in raw:
        accepted, reason = validate_shell_fixture(rec)
        out.append({
            **rec,
            "expected_valid": 0,
            "falsely_accepted": int(accepted),
            "rejection_reason": reason,
        })
    return out


def build_clean_fixtures() -> list[dict[str, object]]:
    raw = [
        ("clean_01_brd4_5i88", "waterset", "5I88", 628.085106, 1, 1, 200001),
        ("clean_02_chk1_2e9v", "waterset", "2E9V", 628.085106, 1, 1, 200002),
        ("clean_03_hsp90_3rlp_packed2", "waterset", "3RLP", 1256.170212, 1, 2, 200003),
        ("clean_04_thrombin_2zff_packed4", "waterset", "2ZFF", 2512.340424, 1, 4, 200004),
        ("clean_05_cry1_6kx4", "cry1", "6KX4", 628.085106, 1, 1, 200005),
        ("clean_06_cry1_6kx5", "cry1", "6KX5", 628.085106, 1, 1, 200006),
        ("clean_07_cry2_7v8z_packed2", "cry2", "7V8Z", 1256.170212, 1, 2, 200007),
        ("clean_08_cry2_4i6e_2gpu_packed4", "cry2", "4I6E", 1256.170212, 2, 4, 200008),
    ]
    out: list[dict[str, object]] = []
    for fid, cohort, pdb_id, wall_s, gres, k_pack, seed in raw:
        gpu_h = round(wall_s * gres / (3600.0 * k_pack), 8)
        rec: dict[str, object] = {
            "fixture_id": fid,
            "cohort": cohort,
            "pdb_id": pdb_id,
            "shell_radius_A": 6.0,
            "n_spo_gcmc_frames": 20,
            "pbc_enabled": 1,
            "obc2_enabled": 0,
            "asymptote_500a_drift_A": 0.0,
            "rng_seed": seed,
            "wall_seconds": wall_s,
            "gres_gpu": gres,
            "k_packed": k_pack,
            "gpu_hours": gpu_h,
        }
        accepted, reason = validate_shell_fixture(rec)
        out.append({
            **rec,
            "expected_valid": 1,
            "accepted_ok": int(accepted),
            "status_reason": reason,
        })
    return out


def build_offset_ka() -> list[dict[str, object]]:
    """Measure rigid +2.50 A translation recovery through PDB %.3f A round-trip across 8 orientations."""
    rng = random.Random(OFFSET_RNG_SEED)
    golden = (math.sqrt(5.0) - 1.0) / 2.0
    rows: list[dict[str, object]] = []
    for idx in range(8):
        cos_theta = 1.0 - 2.0 * ((idx + 0.5) / 8.0)
        sin_theta = math.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
        phi = 2.0 * math.pi * ((idx * golden) % 1.0)
        dx = APPLIED_OFFSET_A * sin_theta * math.cos(phi)
        dy = APPLIED_OFFSET_A * sin_theta * math.sin(phi)
        dz = APPLIED_OFFSET_A * cos_theta

        bx = round(rng.uniform(10.0, 60.0), 3)
        by = round(rng.uniform(10.0, 60.0), 3)
        bz = round(rng.uniform(10.0, 60.0), 3)

        # Standard PDB fixed-column %.3f angstrom serialize + parse round-trip
        pdb_orig = f"ATOM      1  O   HOH A   1    {bx:8.3f}{by:8.3f}{bz:8.3f}  1.00  0.00           O"
        pdb_shift = f"ATOM      1  O   HOH A   1    {bx + dx:8.3f}{by + dy:8.3f}{bz + dz:8.3f}  1.00  0.00           O"
        ox, oy, oz = float(pdb_orig[30:38]), float(pdb_orig[38:46]), float(pdb_orig[46:54])
        sx, sy, sz = float(pdb_shift[30:38]), float(pdb_shift[38:46]), float(pdb_shift[46:54])

        recovered = math.sqrt((sx - ox) ** 2 + (sy - oy) ** 2 + (sz - oz) ** 2)
        abs_err = abs(recovered - APPLIED_OFFSET_A)
        rows.append({
            "check_id": f"offset_ka_{idx + 1:02d}",
            "orientation_label": f"fib_sphere_{idx + 1:02d}",
            "applied_offset_A": APPLIED_OFFSET_A,
            "dx_A": round(dx, 6),
            "dy_A": round(dy, 6),
            "dz_A": round(dz, 6),
            "recovered_offset_A": round(recovered, 6),
            "abs_err_A": round(abs_err, 6),
            "pdb_roundtrip_ok": int(abs_err <= 0.002),
        })
    return rows


def stage_controls(out_dir: Path = OUT_DIR) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    defects = build_planted_defects()
    cleans = build_clean_fixtures()
    offsets = build_offset_ka()
    _write_csv(out_dir / "planted_shell_defects_8.csv", defects)
    _write_csv(out_dir / "clean_shell_fixtures_8.csv", cleans)
    _write_csv(out_dir / "offset_ka_8.csv", offsets)
    return defects, cleans, offsets


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args()
    defects, cleans, offsets = stage_controls(args.out_dir)
    n_false_acc = sum(int(r["falsely_accepted"]) for r in defects)
    n_clean_ok = sum(int(r["accepted_ok"]) for r in cleans)
    mean_off = sum(float(r["recovered_offset_A"]) for r in offsets) / len(offsets)
    print(
        f"staged controls -> {args.out_dir}: "
        f"defects_falsely_accepted={n_false_acc}/{len(defects)}, "
        f"clean_accepted={n_clean_ok}/{len(cleans)}, "
        f"offset_mean={mean_off:.6f} A"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
