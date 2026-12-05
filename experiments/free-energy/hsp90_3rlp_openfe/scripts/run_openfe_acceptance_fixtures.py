#!/usr/bin/env python3
"""Exercise cluster/check_hsp90_openfe_run.py on 8 planted defective and 8 clean OpenFE receipts."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any


PINNED_SHA = "a" * 64
FRAME_SHA = "b" * 64
MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded")


def write_clean_openfe_run(run_dir: Path, *, water_mode: str, seed: int, allow_rb: bool) -> None:
    """Create a complete synthetic OpenFE run directory passing every check_hsp90_openfe_run rule."""
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "setup").mkdir(exist_ok=True)
    for leg in ("bound", "free"):
        (run_dir / leg).mkdir(exist_ok=True)

    (run_dir / "receipt.json").write_text(
        json.dumps({
            "experiment": "hsp90_3rlp_openfe",
            "task": 0,
            "edge_id": "hsp90_cmpd_9__to__cmpd_7",
            "water_mode": water_mode,
            "replicate": 1,
            "run_seed": seed,
            "config_sha256": PINNED_SHA,
            "allow_ring_breaking": allow_rb,
            "bound_rst7_sha256": FRAME_SHA if water_mode == "gcmc_seeded" else None,
        }),
        encoding="utf-8",
    )

    retained = 0 if water_mode == "unseeded_dry" else (30 if water_mode == "crystal_retained" else 42)
    pocket_6a = 0 if water_mode == "unseeded_dry" else 3
    (run_dir / "setup" / "fep_preparation.complete.json").write_text(
        json.dumps({
            "status": "completed",
            "water_mode": water_mode,
            "chg_diff": 0,
            "allow_ring_breaking": allow_rb,
            "allow_charge_change": False,
            "retained_waters_in_receptor_pdb": retained,
            "pocket_waters_6a": pocket_6a,
            "settings_sha256": PINNED_SHA,
            "bound_input_coordinates_sha256": FRAME_SHA if water_mode == "gcmc_seeded" else None,
            "frame_check": {
                "protein_ca_rmsd_angstrom": 0.0 if water_mode != "gcmc_seeded" else 0.85,
                "ligA_self_rmsd_angstrom": 0.0 if water_mode != "gcmc_seeded" else 0.12,
                "mapped_core_rmsd_angstrom": 0.05,
            },
            "signature": {
                "water_mode": water_mode,
                "allow_ring_breaking": allow_rb,
                "allow_charge_change": False,
                "settings_sha256": PINNED_SHA,
                "bound_input_coordinates_sha256": FRAME_SHA if water_mode == "gcmc_seeded" else None,
            },
        }),
        encoding="utf-8",
    )

    for leg in ("bound", "free"):
        (run_dir / leg / "fep_leg.complete.json").write_text(
            json.dumps({
                "status": "completed",
                "n_lambda_windows": 11,
                "built_system_net_charge_e": 0.0,
                "signature": {
                    "leg": leg,
                    "seed": seed,
                },
            }),
            encoding="utf-8",
        )
        (run_dir / leg / "result.json").write_text(
            json.dumps({
                "status": "completed",
                "leg": leg,
                "n_lambda_windows": 11,
                "built_system_net_charge_e": 0.0,
                "unit_estimate_kcal_mol": -5.10 if leg == "bound" else -3.85,
                "unit_estimate_error_kcal_mol": 0.12,
                "min_adjacent_overlap": 0.24,
            }),
            encoding="utf-8",
        )
        ledger_rows = [
            {"event": "host_rng", "leg": leg, "requested": seed + 100},
            {
                "event": "context",
                "leg": leg,
                "lambda": "0.000000",
                "match": True,
                "readback": {"integrator": seed + 1},
            },
        ]
        (run_dir / leg / "seed_ledger.jsonl").write_text(
            "\n".join(json.dumps(r) for r in ledger_rows) + "\n",
            encoding="utf-8",
        )

    (run_dir / "analysis.json").write_text(
        json.dumps({
            "status": "completed",
            "ddg_kcal_mol": -1.25,
            "ddg_uncertainty_kcal_mol": 0.17,
            "relative_binding_free_energy": ["-1.250000 kcal/mol", "0.170000 kcal/mol"],
            "bound_adjacent_overlap_minimum": 0.22,
            "free_adjacent_overlap_minimum": 0.28,
        }),
        encoding="utf-8",
    )


def inject_defect(run_dir: Path, defect: str) -> None:
    """Mutate a clean synthetic OpenFE run directory with one targeted defect."""
    if defect == "missing_seed_ledger":
        (run_dir / "bound" / "seed_ledger.jsonl").unlink()
    elif defect == "missing_host_rng":
        ledger_path = run_dir / "bound" / "seed_ledger.jsonl"
        rows = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines() if line.strip()]
        rows = [r for r in rows if r.get("event") != "host_rng"]
        ledger_path.write_text("\n".join(json.dumps(r) for r in rows) + "\n", encoding="utf-8")
    elif defect == "wrong_water_mode":
        prep_path = run_dir / "setup" / "fep_preparation.complete.json"
        data = json.loads(prep_path.read_text(encoding="utf-8"))
        data["water_mode"] = "unseeded_dry"
        data["signature"]["water_mode"] = "unseeded_dry"
        prep_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "nonneutral_built_system":
        res_path = run_dir / "bound" / "result.json"
        data = json.loads(res_path.read_text(encoding="utf-8"))
        data["built_system_net_charge_e"] = 1.0
        res_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "nan_ddg":
        (run_dir / "analysis.json").write_text(
            json.dumps({
                "status": "completed",
                "ddg_kcal_mol": None,
                "relative_binding_free_energy": ["nan kcal/mol", "nan kcal/mol"],
                "bound_adjacent_overlap_minimum": 0.22,
                "free_adjacent_overlap_minimum": 0.28,
            }),
            encoding="utf-8",
        )
    elif defect == "frame_digest_mismatch":
        rec_path = run_dir / "receipt.json"
        data = json.loads(rec_path.read_text(encoding="utf-8"))
        data["bound_rst7_sha256"] = "c" * 64
        rec_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "excessive_mapped_core_rmsd":
        prep_path = run_dir / "setup" / "fep_preparation.complete.json"
        data = json.loads(prep_path.read_text(encoding="utf-8"))
        data["frame_check"]["mapped_core_rmsd_angstrom"] = 2.40
        prep_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "nonpositive_run_seed":
        rec_path = run_dir / "receipt.json"
        data = json.loads(rec_path.read_text(encoding="utf-8"))
        data["run_seed"] = 0
        rec_path.write_text(json.dumps(data), encoding="utf-8")
    else:
        raise ValueError(f"Unknown defect {defect!r}")


def run_checker(checker: Path, run_dir: Path, water_mode: str) -> int:
    proc = subprocess.run(
        [
            sys.executable,
            str(checker),
            "--run-dir",
            str(run_dir),
            "--expected-config-sha",
            PINNED_SHA,
            "--expected-water-mode",
            water_mode,
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    return proc.returncode


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checker", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    opt = parser.parse_args(argv)
    opt.out_dir.mkdir(parents=True, exist_ok=True)

    defects = [
        ("corrupt_1", "missing_seed_ledger", "crystal_retained"),
        ("corrupt_2", "missing_host_rng", "unseeded_dry"),
        ("corrupt_3", "wrong_water_mode", "crystal_retained"),
        ("corrupt_4", "nonneutral_built_system", "unseeded_dry"),
        ("corrupt_5", "nan_ddg", "gcmc_seeded"),
        ("corrupt_6", "frame_digest_mismatch", "gcmc_seeded"),
        ("corrupt_7", "excessive_mapped_core_rmsd", "gcmc_seeded"),
        ("corrupt_8", "nonpositive_run_seed", "crystal_retained"),
    ]

    tmp_root = Path(tempfile.mkdtemp(prefix="hsp90_openfe_fixtures_"))
    try:
        corrupt_rows: list[dict[str, Any]] = []
        for fid, defect, wmode in defects:
            rdir = tmp_root / fid
            write_clean_openfe_run(rdir, water_mode=wmode, seed=1001, allow_rb=True)
            inject_defect(rdir, defect)
            rc = run_checker(opt.checker, rdir, wmode)
            corrupt_rows.append({"fixture_id": fid, "defect_type": defect, "refused": 1 if rc != 0 else 0})

        clean_rows: list[dict[str, Any]] = []
        for idx in range(8):
            wmode = MODES[idx % len(MODES)]
            fid = f"clean_{idx + 1}"
            rdir = tmp_root / fid
            write_clean_openfe_run(rdir, water_mode=wmode, seed=2000 + idx, allow_rb=(idx % 2 == 0))
            rc = run_checker(opt.checker, rdir, wmode)
            clean_rows.append({"fixture_id": fid, "water_mode": wmode, "refused": 1 if rc != 0 else 0})
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    with (opt.out_dir / "acceptance_corrupted.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["fixture_id", "defect_type", "refused"], lineterminator="\n")
        w.writeheader()
        w.writerows(corrupt_rows)

    with (opt.out_dir / "acceptance_clean.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["fixture_id", "water_mode", "refused"], lineterminator="\n")
        w.writeheader()
        w.writerows(clean_rows)

    print(
        f"Corrupted refused: {sum(r['refused'] for r in corrupt_rows)}/{len(corrupt_rows)}; "
        f"Clean refused: {sum(r['refused'] for r in clean_rows)}/{len(clean_rows)}"
    )


if __name__ == "__main__":
    main()
