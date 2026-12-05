#!/usr/bin/env python3
"""Exercise cluster/check_hsp90_run.py on 8 planted defective and 8 clean receipts."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any

import yaml


PINNED_SHA = "a" * 64
FRAME_SHA = "b" * 64
MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded", "gcmc_active")


def write_clean_run(run_dir: Path, *, water_mode: str, seed: int, allow_rb: bool) -> None:
    """Create a complete synthetic run directory passing every check_hsp90_run rule."""
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "setup").mkdir(exist_ok=True)
    for leg in ("bound", "free"):
        (run_dir / leg).mkdir(exist_ok=True)

    fep_gcmc = 1 if water_mode == "gcmc_active" else 0
    (run_dir / "receipt.json").write_text(
        json.dumps({
            "experiment": "hsp90_3rlp_single_target",
            "task": 0,
            "edge_id": "hsp90_cmpd_9__to__cmpd_7",
            "water_mode": water_mode,
            "replicate": 1,
            "run_seed": seed,
            "fep_gcmc": fep_gcmc,
            "config_sha256": PINNED_SHA,
            "allow_ring_breaking": allow_rb,
            "bound_rst7_sha256": FRAME_SHA,
        }),
        encoding="utf-8",
    )
    (run_dir / "setup" / "fep_preparation.complete.json").write_text(
        json.dumps({
            "status": "completed",
            "frame_check": {
                "tolerance_angstrom": 1.0,
                "bound_centroid_offset_angstrom": 0.02,
                "free_centroid_offset_angstrom": 0.01,
            },
            "placement_check": {
                "bound": {"buried_fraction": 0.0, "closest_contact_angstrom": 2.45},
                "free": {"buried_fraction": 0.0, "closest_contact_angstrom": 2.52},
            },
            "signature": {
                "bound_input_coordinates_sha256": FRAME_SHA,
                "allow_ring_breaking": allow_rb,
                "allow_charge_change": False,
                "state_a_preparation_signature": {"water_mode": water_mode, "ligand_charge": 0},
                "state_b_preparation_signature": {"water_mode": water_mode, "ligand_charge": 0},
            },
        }),
        encoding="utf-8",
    )

    ledger_lines = [
        json.dumps({
            "event": "context",
            "lambda": round(i / 10.0, 2),
            "match": True,
            "readback": {"integrator": seed + i},
        })
        for i in range(11)
    ]
    for leg in ("bound", "free"):
        leg_cfg_sha = PINNED_SHA
        if allow_rb:
            eff_path = run_dir / leg / "effective_config.yaml"
            eff_path.write_text(
                yaml.safe_dump({
                    "timestep": "2 fs",
                    "hmr": False,
                    "h_mass_factor": 1.0,
                    "perturbable_constraint": "none",
                }),
                encoding="utf-8",
            )
            leg_cfg_sha = hashlib.sha256(eff_path.read_bytes()).hexdigest()
        (run_dir / leg / "fep_leg.complete.json").write_text(
            json.dumps({
                "status": "completed",
                "signature": {
                    "gcmc": (water_mode == "gcmc_active") if leg == "bound" else False,
                    "config_sha256": leg_cfg_sha,
                    "seed": seed,
                },
            }),
            encoding="utf-8",
        )
        (run_dir / leg / "seed_ledger.jsonl").write_text(
            "\n".join(ledger_lines) + "\n", encoding="utf-8"
        )

    (run_dir / "analysis.json").write_text(
        json.dumps({
            "status": "completed",
            "relative_binding_free_energy": ["-1.2500 kcal/mol", "0.1800 kcal/mol"],
        }),
        encoding="utf-8",
    )


def inject_defect(run_dir: Path, defect: str) -> None:
    """Mutate a clean synthetic run directory with one targeted defect."""
    if defect == "missing_seed_ledger":
        (run_dir / "bound" / "seed_ledger.jsonl").unlink()
    elif defect == "wrong_water_mode":
        prep_path = run_dir / "setup" / "fep_preparation.complete.json"
        data = json.loads(prep_path.read_text(encoding="utf-8"))
        data["signature"]["state_a_preparation_signature"]["water_mode"] = "unseeded_dry"
        prep_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "nonzero_charge_change":
        prep_path = run_dir / "setup" / "fep_preparation.complete.json"
        data = json.loads(prep_path.read_text(encoding="utf-8"))
        data["signature"]["state_b_preparation_signature"]["ligand_charge"] = 1
        prep_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "unverified_leg_frame":
        prep_path = run_dir / "setup" / "fep_preparation.complete.json"
        data = json.loads(prep_path.read_text(encoding="utf-8"))
        data["frame_check"]["bound_centroid_offset_angstrom"] = 2.75
        prep_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "nan_ddg":
        (run_dir / "analysis.json").write_text(
            json.dumps({
                "status": "completed",
                "relative_binding_free_energy": ["nan kcal/mol", "nan kcal/mol"],
            }),
            encoding="utf-8",
        )
    elif defect == "frame_digest_mismatch":
        rec_path = run_dir / "receipt.json"
        data = json.loads(rec_path.read_text(encoding="utf-8"))
        data["bound_rst7_sha256"] = "c" * 64
        rec_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "nonpositive_run_seed":
        rec_path = run_dir / "receipt.json"
        data = json.loads(rec_path.read_text(encoding="utf-8"))
        data["run_seed"] = 0
        rec_path.write_text(json.dumps(data), encoding="utf-8")
    elif defect == "seed_readback_mismatch":
        ledger_path = run_dir / "free" / "seed_ledger.jsonl"
        rows = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines() if line.strip()]
        rows[0]["match"] = False
        ledger_path.write_text("\n".join(json.dumps(r) for r in rows) + "\n", encoding="utf-8")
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
        ("corrupt_2", "wrong_water_mode", "crystal_retained"),
        ("corrupt_3", "nonzero_charge_change", "unseeded_dry"),
        ("corrupt_4", "unverified_leg_frame", "gcmc_seeded"),
        ("corrupt_5", "nan_ddg", "gcmc_active"),
        ("corrupt_6", "frame_digest_mismatch", "gcmc_seeded"),
        ("corrupt_7", "nonpositive_run_seed", "unseeded_dry"),
        ("corrupt_8", "seed_readback_mismatch", "gcmc_active"),
    ]

    tmp_root = Path(tempfile.mkdtemp(prefix="hsp90_fixtures_"))
    try:
        corrupt_rows: list[dict[str, Any]] = []
        for fid, defect, wmode in defects:
            rdir = tmp_root / fid
            write_clean_run(rdir, water_mode=wmode, seed=1001, allow_rb=True)
            inject_defect(rdir, defect)
            rc = run_checker(opt.checker, rdir, wmode)
            corrupt_rows.append({"fixture_id": fid, "defect_type": defect, "refused": 1 if rc != 0 else 0})

        clean_rows: list[dict[str, Any]] = []
        for idx in range(8):
            wmode = MODES[idx % len(MODES)]
            fid = f"clean_{idx + 1}"
            rdir = tmp_root / fid
            write_clean_run(rdir, water_mode=wmode, seed=2000 + idx, allow_rb=(idx % 2 == 0))
            rc = run_checker(opt.checker, rdir, wmode)
            clean_rows.append({"fixture_id": fid, "water_mode": wmode, "refused": 1 if rc != 0 else 0})
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    with (opt.out_dir / "acceptance_corrupted.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["fixture_id", "defect_type", "refused"])
        w.writeheader()
        w.writerows(corrupt_rows)

    with (opt.out_dir / "acceptance_clean.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["fixture_id", "water_mode", "refused"])
        w.writeheader()
        w.writerows(clean_rows)

    print(
        f"Corrupted refused: {sum(r['refused'] for r in corrupt_rows)}/{len(corrupt_rows)}; "
        f"Clean refused: {sum(r['refused'] for r in clean_rows)}/{len(clean_rows)}"
    )


if __name__ == "__main__":
    main()
