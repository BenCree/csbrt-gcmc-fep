#!/usr/bin/env python3
"""Stage planted-bad, clean-twin, and seeded Gaussian-null control CSVs.

Reuses `validate_assay_row`, `load_structure_registries`, and
`measure_coordinate_displacement_A` directly from `scripts/stage_assay_panel.py`
so every negative control and clean known-answer fixture traverses the exact
same code path as the 16-slot pre-registration panel.
"""
from __future__ import annotations

import argparse
import csv
import math
import random
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from stage_assay_panel import (  # noqa: E402
    ASSAY_PROTOCOL,
    DEFAULT_ZIP_REL,
    VEHICLE_CONTROL,
    load_structure_registries,
    measure_coordinate_displacement_A,
    validate_assay_row,
)

NULL_SEED = 20261227
N_NULL_ROWS = 24

# Eight planted single-fault assay rows paired 1-to-1 with clean twin rows.
# Planted offsets vary linearly around 2.50 angstrom (exact mean 2.50 angstrom)
# so the distance ruler is validated across distinct non-zero magnitudes rather
# than a zero-variance constant.
FIXTURE_SPECS: tuple[dict[str, Any], ...] = (
    {
        "pair_idx": 1,
        "bad_id": "bad_01_duplicate_blind_id",
        "clean_id": "clean_01_unique_blind_id",
        "expected_fault": "duplicate_blind_id",
        "bad_overrides": {"blind_id": "BLD_01"},
        "clean_blind_id": "BLD_C01",
        "isoform": "CRY1",
        "compound_id": "ITBM_13188",
        "structure_id": "cry1_7dli",
        "planted_offset_A": 2.00,
        "direction": (1.0, 0.0, 0.0),
    },
    {
        "pair_idx": 2,
        "bad_id": "bad_02_missing_positive_control",
        "clean_id": "clean_02_paired_positive_control",
        "expected_fault": "missing_or_mismatched_control",
        "bad_overrides": {"matched_positive_control": "NONE"},
        "clean_blind_id": "BLD_C02",
        "isoform": "CRY1",
        "compound_id": "ITBM_12395",
        "structure_id": "cry1_7dli",
        "planted_offset_A": 2.15,
        "direction": (0.0, 1.0, 0.0),
    },
    {
        "pair_idx": 3,
        "bad_id": "bad_03_wrong_isoform_structure",
        "clean_id": "clean_03_matched_isoform_structure",
        "expected_fault": "isoform_structure_mismatch",
        "bad_overrides": {"structure_id": "cry2_7v8z"},
        "clean_blind_id": "BLD_C03",
        "isoform": "CRY1",
        "compound_id": "ITBM_05169",
        "structure_id": "cry1_7dli",
        "planted_offset_A": 2.30,
        "direction": (0.0, 0.0, 1.0),
    },
    {
        "pair_idx": 4,
        "bad_id": "bad_04_quarantined_an139_phr",
        "clean_id": "clean_04_verified_cry1_7dli",
        "expected_fault": "quarantined_non_pdb_structure",
        "bad_overrides": {"structure_id": "cry1_an139_phr"},
        "clean_blind_id": "BLD_C04",
        "isoform": "CRY1",
        "compound_id": "ITBM_07761",
        "structure_id": "cry1_7dli",
        "planted_offset_A": 2.45,
        "direction": (1.0, 1.0, 0.0),
    },
    {
        "pair_idx": 5,
        "bad_id": "bad_05_quarantined_h08_docked",
        "clean_id": "clean_05_verified_cry2_7v8z",
        "expected_fault": "quarantined_non_pdb_structure",
        "bad_overrides": {"structure_id": "cry1_h08"},
        "clean_blind_id": "BLD_C05",
        "isoform": "CRY2",
        "compound_id": "ITBM_04960",
        "structure_id": "cry2_7v8z",
        "planted_offset_A": 2.55,
        "direction": (1.0, 0.0, 1.0),
    },
    {
        "pair_idx": 6,
        "bad_id": "bad_06_quarantined_tboc_fl",
        "clean_id": "clean_06_verified_cry2_7v8z_b",
        "expected_fault": "quarantined_non_pdb_structure",
        "bad_overrides": {"structure_id": "cry1_tboc_fl"},
        "clean_blind_id": "BLD_C06",
        "isoform": "CRY2",
        "compound_id": "ITBM_12687",
        "structure_id": "cry2_7v8z",
        "planted_offset_A": 2.70,
        "direction": (0.0, 1.0, 1.0),
    },
    {
        "pair_idx": 7,
        "bad_id": "bad_07_missing_assay_protocol",
        "clean_id": "clean_07_assigned_assay_protocol",
        "expected_fault": "missing_assay_protocol",
        "bad_overrides": {"assay_protocol": "UNASSIGNED"},
        "clean_blind_id": "BLD_C07",
        "isoform": "CRY2",
        "compound_id": "ITBM_06939",
        "structure_id": "cry2_7v8z",
        "planted_offset_A": 2.85,
        "direction": (1.0, -1.0, 1.0),
    },
    {
        "pair_idx": 8,
        "bad_id": "bad_08_unblinded_compound_id",
        "clean_id": "clean_08_blinded_compound_id",
        "expected_fault": "unblinded_or_invalid_blind_id",
        "bad_overrides": {"blind_id": "ITBM_33046"},
        "clean_blind_id": "BLD_C08",
        "isoform": "CRY2",
        "compound_id": "ITBM_33046",
        "structure_id": "cry2_7v8z",
        "planted_offset_A": 3.00,
        "direction": (-1.0, 2.0, 2.0),
    },
)


def _unit_vec(v: tuple[float, float, float]) -> tuple[float, float, float]:
    norm = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    return (v[0] / norm, v[1] / norm, v[2] / norm)


def _base_row(spec: dict[str, Any], blind_id: str) -> dict[str, str]:
    pos_ctrl = "KL001" if spec["isoform"] == "CRY1" else "SHP656"
    return {
        "compound_id": spec["compound_id"],
        "isoform": spec["isoform"],
        "structure_id": spec["structure_id"],
        "blind_id": blind_id,
        "matched_positive_control": pos_ctrl,
        "matched_vehicle_control": VEHICLE_CONTROL,
        "assay_protocol": ASSAY_PROTOCOL,
    }


def build_controls(
    zip_path: Path,
    bad_out: Path,
    clean_out: Path,
    null_out: Path,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    verified_pdb, quarantined_ids = load_structure_registries(zip_path)

    # Pre-seed BLD_01 so bad_01 reliably triggers duplicate_blind_id.
    bad_seen = {"BLD_01"}
    bad_rows: list[dict[str, Any]] = []
    clean_seen: set[str] = set()
    clean_rows: list[dict[str, Any]] = []

    for spec in FIXTURE_SPECS:
        idx = spec["pair_idx"]
        bad_row = _base_row(spec, f"BLD_B{idx:02d}")
        bad_row.update(spec["bad_overrides"])
        bad_res = validate_assay_row(bad_row, bad_seen, verified_pdb, quarantined_ids)
        bad_seen.add(bad_row["blind_id"])
        caught_ok = int(
            bad_res["slot_complete_ok"] == 0
            and spec["expected_fault"] in bad_res["faults"]
        )
        bad_rows.append(
            {
                "fixture_id": spec["bad_id"],
                "paired_clean_id": spec["clean_id"],
                "compound_id": bad_row["compound_id"],
                "isoform": bad_row["isoform"],
                "structure_id": bad_row["structure_id"],
                "blind_id": bad_row["blind_id"],
                "matched_positive_control": bad_row["matched_positive_control"],
                "assay_protocol": bad_row["assay_protocol"],
                "expected_fault": spec["expected_fault"],
                "detected_faults": ";".join(bad_res["faults"]) if bad_res["faults"] else "NONE",
                "fault_caught_ok": caught_ok,
                "falsely_accepted": bad_res["slot_complete_ok"],
            }
        )

        clean_row = _base_row(spec, spec["clean_blind_id"])
        clean_res = validate_assay_row(clean_row, clean_seen, verified_pdb, quarantined_ids)
        clean_seen.add(clean_row["blind_id"])
        ux, uy, uz = _unit_vec(spec["direction"])
        offset = float(spec["planted_offset_A"])
        p_ref = (idx * 1.25, -idx * 0.5, idx * 0.75)
        p_moved = (p_ref[0] + offset * ux, p_ref[1] + offset * uy, p_ref[2] + offset * uz)
        recovered = measure_coordinate_displacement_A(p_ref, p_moved)
        clean_rows.append(
            {
                "fixture_id": spec["clean_id"],
                "paired_bad_id": spec["bad_id"],
                "compound_id": clean_row["compound_id"],
                "isoform": clean_row["isoform"],
                "structure_id": clean_row["structure_id"],
                "blind_id": clean_row["blind_id"],
                "matched_positive_control": clean_row["matched_positive_control"],
                "assay_protocol": clean_row["assay_protocol"],
                "planted_offset_A": f"{offset:.4f}",
                "recovered_offset_A": f"{recovered:.4f}",
                "rcsb_pdb_verified_ok": clean_res["rcsb_pdb_verified_ok"],
                "accepted_ok": clean_res["slot_complete_ok"],
            }
        )

    rng = random.Random(NULL_SEED)
    null_rows = [
        {
            "null_id": f"null_{i:02d}",
            "seed": NULL_SEED,
            "gaussian_null": f"{rng.gauss(0.0, 1.0):.6f}",
        }
        for i in range(1, N_NULL_ROWS + 1)
    ]

    for path, rows in ((bad_out, bad_rows), (clean_out, clean_rows), (null_out, null_rows)):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

    return bad_rows, clean_rows, null_rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=Path, default=DEFAULT_ZIP_REL)
    parser.add_argument("--bad-out", type=Path, default=Path("data/planted_bad_8.csv"))
    parser.add_argument("--clean-out", type=Path, default=Path("data/clean_fixtures_8.csv"))
    parser.add_argument("--null-out", type=Path, default=Path("data/random_null_24.csv"))
    args = parser.parse_args()
    bad_rows, clean_rows, null_rows = build_controls(
        args.zip, args.bad_out, args.clean_out, args.null_out
    )
    n_false = sum(int(r["falsely_accepted"]) for r in bad_rows)
    n_clean = sum(int(r["accepted_ok"]) for r in clean_rows)
    mean_off = sum(float(r["recovered_offset_A"]) for r in clean_rows) / len(clean_rows)
    print(
        f"Wrote {len(bad_rows)} bad (falsely_accepted={n_false}), "
        f"{len(clean_rows)} clean (accepted_ok={n_clean}, mean_offset_A={mean_off:.4f}), "
        f"{len(null_rows)} null rows."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
