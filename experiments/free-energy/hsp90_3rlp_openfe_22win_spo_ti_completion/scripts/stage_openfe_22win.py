#!/usr/bin/env python3
"""Stage manifests, inputs, and two-sided acceptance-checker fixtures for hsp90_3rlp_openfe_22win_spo_ti_completion."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
EXP_DIR = SCRIPT_DIR.parent
CLUSTER_DIR = EXP_DIR / "cluster"
if str(CLUSTER_DIR) not in sys.path:
    sys.path.insert(0, str(CLUSTER_DIR))

import check_openfe_22win_run as checker  # noqa: E402

EXPERIMENT_NAME = "hsp90_3rlp_openfe_22win_spo_ti_completion"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_clean_22win_run(
    run_dir: Path,
    *,
    water_mode: str,
    seed: int,
    rep: int,
    cfg_sha: str,
) -> None:
    if run_dir.exists():
        shutil.rmtree(run_dir)
    (run_dir / "setup").mkdir(parents=True, exist_ok=True)
    rst_sha = "a" * 64 if water_mode == "gcmc_seeded" else None

    receipt = {
        "experiment": EXPERIMENT_NAME,
        "task": 0,
        "edge_id": "hsp90_cmpd_16__to__cmpd_17",
        "water_mode": water_mode,
        "expected_windows": 22,
        "replicate": rep,
        "run_seed": seed,
        "config_sha256": cfg_sha,
        "bound_rst7_sha256": rst_sha,
    }
    (run_dir / "receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")

    prep = {
        "status": "completed",
        "water_mode": water_mode,
        "settings_sha256": cfg_sha,
        "chg_diff": 0,
        "retained_waters_in_receptor_pdb": 167,
        "pocket_waters_6a": 3,
        "bound_input_coordinates_sha256": rst_sha,
        "frame_check": {
            "protein_ca_rmsd_angstrom": 0.12,
            "mapped_core_rmsd_angstrom": 0.18,
        },
    }
    (run_dir / "setup" / "fep_preparation.complete.json").write_text(json.dumps(prep, indent=2), encoding="utf-8")

    for leg, est in (("bound", -10.5), ("free", -9.2)):
        ldir = run_dir / leg
        ldir.mkdir(parents=True, exist_ok=True)
        (ldir / "fep_leg.complete.json").write_text(
            json.dumps({
                "status": "completed",
                "n_lambda_windows": 22,
                "signature": {"leg": leg, "seed": seed},
            }),
            encoding="utf-8",
        )
        (ldir / "result.json").write_text(
            json.dumps({
                "status": "completed",
                "built_system_net_charge_e": 0.0,
                "unit_estimate_kcal_mol": est,
                "unit_estimate_error_kcal_mol": 0.15,
                "min_adjacent_overlap": 0.18,
            }),
            encoding="utf-8",
        )
        (ldir / "leg_diagnostics.json").write_text(
            json.dumps({
                "status": "completed",
                "dg_mbar_kcal_mol": est,
                "dg_bar_kcal_mol": est + 0.02,
                "dg_ti_kcal_mol": est - 0.03,
                "min_adjacent_overlap": 0.18,
                "thermodynamics": {
                    "potential_kj_mol": {"mean": -350000.0, "n_eff": 120.0},
                    "temperature_K": {"mean": 298.15, "n_eff": 450.0},
                    "volume_nm3": {"mean": 284.0, "n_eff": 180.0},
                    "density_g_ml": {"mean": 1.02, "n_eff": 180.0},
                    "pressure_bar": {"mean": 1.2, "n_eff": 95.0},
                },
            }),
            encoding="utf-8",
        )
        (ldir / "seed_ledger.jsonl").write_text(
            json.dumps({"event": "host_rng", "requested": seed}) + "\n"
            + json.dumps({"event": "context", "match": True, "readback": {"integrator": seed}}) + "\n",
            encoding="utf-8",
        )

    (run_dir / "analysis.json").write_text(
        json.dumps({
            "status": "completed",
            "ddg_kcal_mol": -1.3,
            "ddg_mbar_kcal_mol": -1.3,
            "ddg_bar_kcal_mol": -1.28,
            "ddg_ti_kcal_mol": -1.33,
            "bound_adjacent_overlap_minimum": 0.18,
            "free_adjacent_overlap_minimum": 0.24,
        }),
        encoding="utf-8",
    )


def run_acceptance_fixtures(out_dir: Path, cfg_sha: str) -> None:
    tmp_runs = out_dir / "_fixture_runs"
    if tmp_runs.exists():
        shutil.rmtree(tmp_runs)
    tmp_runs.mkdir(parents=True, exist_ok=True)

    corrupt_rows: list[dict[str, Any]] = []
    defects = (
        ("bad_experiment", lambda d: _patch_json(d / "receipt.json", {"experiment": "wrong_exp"})),
        ("wrong_config_sha", lambda d: _patch_json(d / "receipt.json", {"config_sha256": "0" * 64})),
        ("missing_gcmc_rst_sha", lambda d: _patch_json(d / "receipt.json", {"bound_rst7_sha256": None})),
        ("wrong_window_count", lambda d: _patch_json(d / "bound" / "fep_leg.complete.json", {"n_lambda_windows": 11})),
        ("nonzero_net_charge", lambda d: _patch_json(d / "free" / "result.json", {"built_system_net_charge_e": 1.0})),
        ("zero_integrator_seed", lambda d: _overwrite_zero_seed(d / "bound" / "seed_ledger.jsonl")),
        ("missing_thermo_neff", lambda d: _patch_json(d / "bound" / "leg_diagnostics.json", {"thermodynamics": {}})),
        ("nan_ddg_ti", lambda d: _patch_json(d / "analysis.json", {"ddg_ti_kcal_mol": None})),
    )

    for idx, (defect_name, mutator) in enumerate(defects):
        rdir = tmp_runs / "corrupted" / f"fix_{idx:02d}"
        write_clean_22win_run(rdir, water_mode="gcmc_seeded", seed=10000 + idx, rep=idx + 1, cfg_sha=cfg_sha)
        mutator(rdir)
        probs, _ = checker.check_run(rdir, expected_config_sha=cfg_sha, expected_windows=22)
        corrupt_rows.append({
            "fixture_id": f"corrupt_{idx:02d}_{defect_name}",
            "expected_refused": 1,
            "refused": 1 if len(probs) > 0 else 0,
            "n_problems": len(probs),
            "first_problem": probs[0] if probs else "",
        })

    clean_rows: list[dict[str, Any]] = []
    for idx in range(8):
        mode = "gcmc_seeded" if idx < 4 else "crystal_retained"
        rdir = tmp_runs / "clean" / f"fix_{idx:02d}"
        write_clean_22win_run(rdir, water_mode=mode, seed=20000 + idx, rep=idx + 1, cfg_sha=cfg_sha)
        probs, _ = checker.check_run(rdir, expected_config_sha=cfg_sha, expected_windows=22)
        clean_rows.append({
            "fixture_id": f"clean_{idx:02d}_{mode}",
            "expected_refused": 0,
            "refused": 1 if len(probs) > 0 else 0,
            "n_problems": len(probs),
            "first_problem": probs[0] if probs else "",
        })

    for fname, rows in (("acceptance_corrupted.csv", corrupt_rows), ("acceptance_clean.csv", clean_rows)):
        with (out_dir / fname).open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["fixture_id", "expected_refused", "refused", "n_problems", "first_problem"], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    shutil.rmtree(tmp_runs)


def _patch_json(path: Path, updates: dict[str, Any]) -> None:
    obj = json.loads(path.read_text(encoding="utf-8"))
    obj.update(updates)
    path.write_text(json.dumps(obj, indent=2), encoding="utf-8")


def _overwrite_zero_seed(path: Path) -> None:
    path.write_text(
        json.dumps({"event": "host_rng", "requested": 100}) + "\n"
        + json.dumps({"event": "context", "match": True, "readback": {"integrator": 0}}) + "\n",
        encoding="utf-8",
    )


def build_manifests(out_dir: Path, crystal_pdb: Path, settings_yaml: Path) -> None:
    mdir = out_dir / "manifests"
    mdir.mkdir(parents=True, exist_ok=True)
    cfg_sha = sha256_file(settings_yaml)

    # Phase 1a: 5 screened SPO-GCMC S0 runs on hsp90_cmpd_16 rep1..5
    s0_rows = []
    for rep in range(1, 6):
        s0_rows.append({
            "task": rep - 1,
            "ligand_name": "cmpd 16",
            "slug": "cmpd_16",
            "replicate": rep,
            "eq_seed": 202612160 + rep * 101,
            "prod_seed": 202612160 + rep * 1009,
        })
    with (mdir / "s0_spo_5tasks.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(s0_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(s0_rows)

    # Phase 2: 12 OpenFE 22-window tasks
    # Tasks 0..4: hsp90_cmpd_16__to__cmpd_17 (gcmc_seeded, rep1..5)
    # Tasks 5..6: hsp90_cmpd_12__to__cmpd_10 (crystal_retained, rep1 & rep4)
    # Tasks 7..11: hsp90_cmpd_13__to__cmpd_17 (crystal_retained, rep1..5)
    specs: list[tuple[int, str, str, int, str, str, str, str, str]] = []
    tid = 0
    for rep in range(1, 6):
        specs.append((tid, "hsp90_cmpd_16__to__cmpd_17", "gcmc_seeded", rep, "cmpd 16", "cmpd 17", "cmpd_16", "cmpd_17", "intact_structural"))
        tid += 1
    for rep in (1, 4):
        specs.append((tid, "hsp90_cmpd_12__to__cmpd_10", "crystal_retained", rep, "cmpd 12", "cmpd 10", "cmpd_12", "cmpd_10", "dewet_structural"))
        tid += 1
    for rep in range(1, 6):
        specs.append((tid, "hsp90_cmpd_13__to__cmpd_17", "crystal_retained", rep, "cmpd 13", "cmpd 17", "cmpd_13", "cmpd_17", "labile"))
        tid += 1

    openfe_rows = []
    for tid, edge_id, mode, rep, lig_a, lig_b, st_a, st_b, regime in specs:
        openfe_rows.append({
            "task": tid,
            "edge_id": edge_id,
            "water_mode": mode,
            "replicate": rep,
            "run_seed": 302612160 + tid * 7919,
            "ligand_a": lig_a,
            "ligand_b": lig_b,
            "state_a": st_a,
            "state_b": st_b,
            "regime": regime,
            "expected_windows": 22,
            "settings_sha256": cfg_sha,
            "crystal_pdb": str(crystal_pdb),
        })
    with (mdir / "openfe_22win_12tasks.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(openfe_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(openfe_rows)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hist-crystal-pdb", type=Path, required=True)
    ap.add_argument("--hist-edges-csv", type=Path, required=True)
    ap.add_argument("--settings", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    crystal_dst = out_dir / "hsp90_kung_3rlp_crystal.pdb"
    shutil.copy2(args.hist_crystal_pdb, crystal_dst)
    shutil.copy2(args.hist_edges_csv, out_dir / "historical_edges_reference.csv")

    cfg_sha = sha256_file(args.settings)
    build_manifests(out_dir, crystal_dst, args.settings)
    run_acceptance_fixtures(out_dir, cfg_sha)
    print(f"STAGED_OK out_dir={out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
