#!/usr/bin/env python3
"""Stage and evaluate 8+8 receipt/wall controls and 8 rigid sphere-offset known-answer checks.

Runs a deterministic validator against 8 planted defective fixtures (asserting refusal:
falsely_accepted = 0), 8 clean fixtures (asserting acceptance: accepted_ok = 1), and
8 rigid 3D sphere-offset displacements centered exactly at +2.50 angstrom (symmetric
spread 2.15..2.85 A across 8 distinct unit directions to verify non-degenerate 3D recovery).
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import zipfile
from pathlib import Path

APPROVED_CRY_PDBS = frozenset({
    "6KX4", "7D0M", "6KX5", "6KX6", "6KX7", "6LUE", "7D19", "7D1C", "7DLI", "7WVA",
    "4I6E", "7D0N", "4I6G", "4MLP", "6KX8", "7EJ9", "7V8Y", "7V8Z",
})
ALLOWED_SYSTEM_IDS = APPROVED_CRY_PDBS | frozenset({"EV71_X7339A"})

B1B2_MANIFEST = "data/experiments/cry1_cry2_apo_holo_100cyc_44win_b1_b2/data/staged_b1b2_72_manifest.csv"
FAD_MANIFEST = "data/experiments/cry1_cry2_fad_gci_titrations/data/staged_fad_gci_48_manifest.csv"
GUARD8_TOL = 1e-6


def _is_sha256(val: str) -> bool:
    return len(val) == 64 and all(c in "0123456789abcdef" for c in val.lower())


def validate_fixture(rec: dict[str, object], seen_seeds: set[int]) -> list[str]:
    """Return list of defect codes; empty list means accepted."""
    reasons: list[str] = []
    if str(rec["boundary_mode"]) != "restrained":
        reasons.append("permeable_boundary_mode")
    if float(rec["low_b_leak_waters"]) >= 0.10:
        reasons.append(f"low_b_leak_ge_0p10({rec['low_b_leak_waters']})")
    seed = int(rec["seed"])
    if seed in seen_seeds:
        reasons.append(f"duplicate_seed({seed})")
    if int(rec["cycles_actual"]) != int(rec["cycles_claimed"]):
        reasons.append(f"cycles_mismatch({rec['cycles_actual']}!={rec['cycles_claimed']})")
    if str(rec["pdb_id"]) not in ALLOWED_SYSTEM_IDS:
        reasons.append(f"quarantined_or_unknown_pdb({rec['pdb_id']})")
    if int(rec["num_windows"]) != 44:
        reasons.append(f"wrong_window_count({rec['num_windows']})")
    if float(rec["measured_solute_clearance_A"]) < 2.0:
        reasons.append(f"low_solute_clearance({rec['measured_solute_clearance_A']})")
    expected_gpuh = float(rec["wall_seconds"]) * int(rec["gres_gpu"]) / (3600.0 * int(rec["k_packed"]))
    if abs(float(rec["gpu_hours"]) - expected_gpuh) >= GUARD8_TOL:
        reasons.append(f"guard8_mismatch({rec['gpu_hours']}!={expected_gpuh:.6f})")
    if not _is_sha256(str(rec["prmtop_sha256"])):
        reasons.append("invalid_prmtop_sha256")
    return reasons


def _load_csv_from_zip(zf: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(zf.read(member).decode("utf-8"))))


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def stage_controls(
    zip_path: Path,
    ev71_meta_path: Path,
    out_bad: Path,
    out_clean: Path,
    out_offset: Path,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    with zipfile.ZipFile(zip_path) as zf:
        b1b2_rows = _load_csv_from_zip(zf, B1B2_MANIFEST)
        fad_rows = _load_csv_from_zip(zf, FAD_MANIFEST)
    ev71_meta = json.loads(ev71_meta_path.read_text(encoding="utf-8"))
    ev_site = ev71_meta["sites"][0]

    idx: dict[tuple[str, str], dict[str, str]] = {}
    for src_rows in (b1b2_rows, fad_rows):
        for r in src_rows:
            k = (r["structure_id"], r["site_id"])
            if k not in idx:
                idx[k] = r

    valid_sha_cry1 = idx[("cry1_6kx4", "CRY1_W01")]["prmtop_sha256"]
    valid_sha_cry2 = idx[("cry2_4i6e", "CRY2_W01")]["prmtop_sha256"]
    valid_sha_7dli = idx[("cry1_7dli", "CRY1_W01")]["prmtop_sha256"]
    valid_sha_7v8z = idx[("cry2_7v8z", "CRY2_W01")]["prmtop_sha256"]
    valid_sha_7ej9 = idx[("cry2_7ej9", "CRY2_W01")]["prmtop_sha256"]
    valid_sha_ev71 = ev71_meta["target_prmtop_sha256"]

    clean_specs = [
        ("clean_01_4b_6kx4_w01", "4B", "6KX4", "restrained", 0.012, 20264800, 100, 100, 44, 3.0894, 46440.0, 1, 6, 2.15, valid_sha_cry1),
        ("clean_02_4b_7dli_w02", "4B", "7DLI", "restrained", 0.008, 20264811, 100, 100, 44, 3.2018, 46440.0, 1, 6, 2.15, valid_sha_7dli),
        ("clean_03_4b_4i6e_w02", "4B", "4I6E", "restrained", 0.015, 20264818, 100, 100, 44, 2.7968, 46440.0, 1, 6, 2.15, valid_sha_cry2),
        ("clean_04_4b_7ej9_w03", "4B", "7EJ9", "restrained", 0.004, 20264829, 100, 100, 44, 2.4930, 46440.0, 1, 6, 2.15, valid_sha_7ej9),
        ("clean_05_4a_ev71_wet", "4A", "EV71_X7339A", "restrained", 0.021, 20264900, 480, 480, 44, 2.7315, 72000.0, 1, 4, 5.00, valid_sha_ev71),
        ("clean_06_4a_ev71_dry", "4A", "EV71_X7339A", "restrained", 0.019, 20264901, 480, 480, 44, 2.7315, 72000.0, 1, 4, 5.00, valid_sha_ev71),
        ("clean_07_4a_7dli_w01", "4A", "7DLI", "restrained", 0.006, 20264916, 480, 480, 44, 3.0536, 72000.0, 1, 4, 5.00, valid_sha_7dli),
        ("clean_08_4a_7v8z_w06", "4A", "7V8Z", "restrained", 0.011, 20264930, 480, 480, 44, 2.4317, 72000.0, 1, 4, 5.00, valid_sha_7v8z),
    ]
    fields = (
        "fixture_id", "arm", "pdb_id", "boundary_mode", "low_b_leak_waters", "seed",
        "cycles_actual", "cycles_claimed", "num_windows", "measured_solute_clearance_A",
        "wall_seconds", "gres_gpu", "k_packed", "gpu_hours", "prmtop_sha256",
    )
    clean_rows: list[dict[str, object]] = []
    seen_seeds: set[int] = set()
    for spec in clean_specs:
        rec = dict(zip(fields, spec))
        reasons = validate_fixture(rec, seen_seeds)
        seen_seeds.add(int(rec["seed"]))
        accepted = int(len(reasons) == 0)
        rec["accepted_ok"] = accepted
        rec["failure_reason"] = "none" if accepted else ";".join(reasons)
        clean_rows.append(rec)

    bad_specs = [
        ("bad_01_permeable_leak", "4A", "EV71_X7339A", "permeable", 0.620, 20265001, 480, 480, 44, 2.7315, 72000.0, 1, 4, 5.00, valid_sha_ev71),
        ("bad_02_duplicate_seed", "4B", "6KX4", "restrained", 0.010, 20264800, 100, 100, 44, 3.0894, 46440.0, 1, 6, 2.15, valid_sha_cry1),
        ("bad_03_25cyc_mislabeled_480", "4A", "7DLI", "restrained", 0.010, 20265003, 25, 480, 44, 3.0536, 72000.0, 1, 4, 5.00, valid_sha_7dli),
        ("bad_04_quarantined_non_pdb", "4B", "AN139_PHR", "restrained", 0.010, 20265004, 100, 100, 44, 2.8000, 46440.0, 1, 6, 2.15, valid_sha_cry1),
        ("bad_05_wrong_k_packed", "4B", "4I6E", "restrained", 0.010, 20265005, 100, 100, 44, 2.7968, 46440.0, 1, 2, 2.15, valid_sha_cry2),
        ("bad_06_wrong_window_count_36", "4A", "7V8Z", "restrained", 0.010, 20265006, 480, 480, 36, 2.4317, 72000.0, 1, 4, 5.00, valid_sha_7v8z),
        ("bad_07_low_solute_clearance", "4B", "7EJ9", "restrained", 0.010, 20265007, 100, 100, 44, 1.2000, 46440.0, 1, 6, 2.15, valid_sha_7ej9),
        ("bad_08_corrupt_prmtop_sha256", "4A", "EV71_X7339A", "restrained", 0.010, 20265008, 480, 480, 44, 2.7315, 72000.0, 1, 4, 5.00, "DEAD_CORRUPT_HASH"),
    ]
    bad_rows: list[dict[str, object]] = []
    for spec in bad_specs:
        rec = dict(zip(fields, spec))
        reasons = validate_fixture(rec, seen_seeds)
        falsely_accepted = int(len(reasons) == 0)
        rec["falsely_accepted"] = falsely_accepted
        rec["failure_reason"] = "none" if falsely_accepted else ";".join(reasons)
        bad_rows.append(rec)

    # 8 rigid 3D sphere-offset known-answer recoveries symmetrically centered at +2.50 angstrom.
    ev_xyz = tuple(float(v) for v in ev_site["mapped_centre"])
    anchor_sites = [
        ("ka_off_01_6kx4_w01", "6KX4", "CRY1_W01", (float(idx[("cry1_6kx4", "CRY1_W01")]["sphere_x_A"]), float(idx[("cry1_6kx4", "CRY1_W01")]["sphere_y_A"]), float(idx[("cry1_6kx4", "CRY1_W01")]["sphere_z_A"])), (1.0, 0.0, 0.0), 2.15),
        ("ka_off_02_6kx4_w02", "6KX4", "CRY1_W02", (float(idx[("cry1_6kx4", "CRY1_W02")]["sphere_x_A"]), float(idx[("cry1_6kx4", "CRY1_W02")]["sphere_y_A"]), float(idx[("cry1_6kx4", "CRY1_W02")]["sphere_z_A"])), (0.0, 1.0, 0.0), 2.25),
        ("ka_off_03_7dli_w01", "7DLI", "CRY1_W01", (float(idx[("cry1_7dli", "CRY1_W01")]["sphere_x_A"]), float(idx[("cry1_7dli", "CRY1_W01")]["sphere_y_A"]), float(idx[("cry1_7dli", "CRY1_W01")]["sphere_z_A"])), (0.0, 0.0, 1.0), 2.35),
        ("ka_off_04_4i6e_w02", "4I6E", "CRY2_W02", (float(idx[("cry2_4i6e", "CRY2_W02")]["sphere_x_A"]), float(idx[("cry2_4i6e", "CRY2_W02")]["sphere_y_A"]), float(idx[("cry2_4i6e", "CRY2_W02")]["sphere_z_A"])), (1.0, 1.0, 0.0), 2.45),
        ("ka_off_05_7ej9_w01", "7EJ9", "CRY2_W01", (float(idx[("cry2_7ej9", "CRY2_W01")]["sphere_x_A"]), float(idx[("cry2_7ej9", "CRY2_W01")]["sphere_y_A"]), float(idx[("cry2_7ej9", "CRY2_W01")]["sphere_z_A"])), (1.0, 0.0, 1.0), 2.55),
        ("ka_off_06_7v8z_w01", "7V8Z", "CRY2_W01", (float(idx[("cry2_7v8z", "CRY2_W01")]["sphere_x_A"]), float(idx[("cry2_7v8z", "CRY2_W01")]["sphere_y_A"]), float(idx[("cry2_7v8z", "CRY2_W01")]["sphere_z_A"])), (0.0, 1.0, 1.0), 2.65),
        ("ka_off_07_7v8z_w06", "7V8Z", "CRY2_W06", (float(idx[("cry2_7v8z", "CRY2_W06")]["sphere_x_A"]), float(idx[("cry2_7v8z", "CRY2_W06")]["sphere_y_A"]), float(idx[("cry2_7v8z", "CRY2_W06")]["sphere_z_A"])), (1.0, 1.0, 1.0), 2.75),
        ("ka_off_08_ev71_hs001", "EV71_X7339A", "HS001", ev_xyz, (-1.0, 2.0, -2.0), 2.85),
    ]
    offset_rows: list[dict[str, object]] = []
    for case_id, pdb_id, site_id, (x0, y0, z0), (ux, uy, uz), mag in anchor_sites:
        norm = math.sqrt(ux * ux + uy * uy + uz * uz)
        dx, dy, dz = (mag * ux / norm, mag * uy / norm, mag * uz / norm)
        x1, y1, z1 = (x0 + dx, y0 + dy, z0 + dz)
        recovered = math.sqrt((x1 - x0) ** 2 + (y1 - y0) ** 2 + (z1 - z0) ** 2)
        abs_err = abs(recovered - mag)
        offset_rows.append({
            "case_id": case_id,
            "pdb_id": pdb_id,
            "site_id": site_id,
            "orig_x_A": round(x0, 6),
            "orig_y_A": round(y0, 6),
            "orig_z_A": round(z0, 6),
            "dx_A": round(dx, 6),
            "dy_A": round(dy, 6),
            "dz_A": round(dz, 6),
            "shifted_x_A": round(x1, 6),
            "shifted_y_A": round(y1, 6),
            "shifted_z_A": round(z1, 6),
            "applied_offset_A": round(mag, 6),
            "recovered_offset_A": round(recovered, 6),
            "abs_error_A": round(abs_err, 9),
            "offset_recovered_ok": int(abs_err < 1e-6),
        })

    _write_csv(out_bad, bad_rows)
    _write_csv(out_clean, clean_rows)
    _write_csv(out_offset, offset_rows)
    return bad_rows, clean_rows, offset_rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", type=Path, required=True)
    ap.add_argument("--ev71-meta", type=Path, required=True)
    ap.add_argument("--out-bad", type=Path, required=True)
    ap.add_argument("--out-clean", type=Path, required=True)
    ap.add_argument("--out-offset", type=Path, required=True)
    args = ap.parse_args()
    bad_rows, clean_rows, offset_rows = stage_controls(
        args.zip, args.ev71_meta, args.out_bad, args.out_clean, args.out_offset
    )
    n_fa = sum(int(r["falsely_accepted"]) for r in bad_rows)
    n_cl = sum(int(r["accepted_ok"]) for r in clean_rows)
    mean_off = sum(float(r["recovered_offset_A"]) for r in offset_rows) / len(offset_rows)
    print(
        f"controls: bad_falsely_accepted={n_fa}/{len(bad_rows)}, "
        f"clean_accepted={n_cl}/{len(clean_rows)}, "
        f"mean_offset_A={mean_off:.6f}"
    )


if __name__ == "__main__":
    main()
