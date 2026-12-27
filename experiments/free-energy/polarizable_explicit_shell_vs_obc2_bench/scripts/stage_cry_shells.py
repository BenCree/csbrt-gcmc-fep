#!/usr/bin/env python3
"""Stage the 18 strictly deposited RCSB PDB CRY1/CRY2 manifests for F5.

Reads strictly read-only from:
  deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip
    -> data/experiments/cry1_cry2_verified_structures/data/verified_structures_24.csv

Retains ONLY the 18 deposited RCSB PDB entries:
  CRY1 (10): 6KX4, 7D0M, 6KX5, 6KX6, 6KX7, 6LUE, 7D19, 7D1C, 7DLI, 7WVA
  CRY2 (8):  4I6E, 7D0N, 4I6G, 4MLP, 6KX8, 7EJ9, 7V8Y, 7V8Z

Strictly excludes all 6 quarantined non-PDB structures (an139, an174, tboc, h08).
Never fabricates MD/QM energies. Stages only manifest metadata, shell parameters,
deterministic collision-free RNG seeds, and Guard-8 RTX 4090 GPU-hour budgets.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_ZIP = REPO_ROOT / "deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip"
ZIP_MEMBER = "data/experiments/cry1_cry2_verified_structures/data/verified_structures_24.csv"
DEFAULT_OUT = Path(__file__).resolve().parents[1] / "data/cry_18_shells.csv"

ALLOWED_CRY1_PDBS = frozenset({
    "6KX4", "7D0M", "6KX5", "6KX6", "6KX7",
    "6LUE", "7D19", "7D1C", "7DLI", "7WVA",
})
ALLOWED_CRY2_PDBS = frozenset({
    "4I6E", "7D0N", "4I6G", "4MLP", "6KX8", "7EJ9", "7V8Y", "7V8Z",
})
ALLOWED_PDBS = ALLOWED_CRY1_PDBS | ALLOWED_CRY2_PDBS
QUARANTINED_TOKENS = ("an139", "an174", "tboc", "h08")

SHELL_RADIUS_A = 6.0
N_SPO_GCMC_FRAMES = 20
WALL_SECONDS_GCMC = 540.0       # 0.15 GPU-h per complex on RTX 4090
WALL_SECONDS_MLIP = 8280.0 / 94 # 2.30 GPU-h / 94 complexes total (MACE-POLAR-1M + UMA)
GRES_GPU = 1
K_PACKED = 1
GUARD8_TOL = 1e-6


def _deterministic_seed(key: str) -> int:
    digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
    seed = int(digest[:8], 16) % (2**31 - 1)
    return seed if seed > 0 else 1


def _guard8_gpu_hours(wall_seconds: float, gres_gpu: int, k_packed: int) -> float:
    if wall_seconds < 0 or gres_gpu <= 0 or k_packed <= 0:
        raise ValueError("invalid Guard-8 budget inputs")
    return wall_seconds * gres_gpu / (3600.0 * k_packed)


def _is_quarantined(row: dict[str, str]) -> bool:
    blob = f"{row['verified_structure_id']} {row['ligand']} {row['pocket']}".lower()
    return any(tok in blob for tok in QUARANTINED_TOKENS)


def stage_cry_shells(
    archive_zip: Path = DEFAULT_ZIP,
    out_csv: Path = DEFAULT_OUT,
) -> list[dict[str, object]]:
    with zipfile.ZipFile(archive_zip, "r") as zf:
        raw = zf.read(ZIP_MEMBER).decode("utf-8-sig")
    rows = list(csv.DictReader(io.StringIO(raw)))
    if len(rows) != 24:
        raise ValueError(f"expected 24 rows in {ZIP_MEMBER}, got {len(rows)}")

    wall_gcmc = round(WALL_SECONDS_GCMC, 6)
    wall_mlip = round(WALL_SECONDS_MLIP, 6)
    wall_total = round(wall_gcmc + wall_mlip, 6)
    gpu_hours = round(_guard8_gpu_hours(wall_total, GRES_GPU, K_PACKED), 8)
    guard8_err = abs(gpu_hours - _guard8_gpu_hours(wall_total, GRES_GPU, K_PACKED))

    used_seeds: set[int] = set()
    kept_pdbs: set[str] = set()
    excluded_count = 0
    staged: list[dict[str, object]] = []

    for row in rows:
        sid = row["verified_structure_id"].strip()
        parts = sid.split("_")
        pdb_id = parts[1].upper() if len(parts) >= 2 else ""
        quarantined = _is_quarantined(row)

        if pdb_id not in ALLOWED_PDBS:
            if not quarantined:
                raise ValueError(f"unexpected excluded entry without quarantine token: {sid}")
            excluded_count += 1
            continue

        if quarantined:
            raise ValueError(f"quarantined token matched allowed PDB entry: {sid}")

        isoform = row["isoform"].strip().upper()
        if isoform == "CRY1" and pdb_id not in ALLOWED_CRY1_PDBS:
            raise ValueError(f"isoform/PDB mismatch: {sid}")
        if isoform == "CRY2" and pdb_id not in ALLOWED_CRY2_PDBS:
            raise ValueError(f"isoform/PDB mismatch: {sid}")

        kept_pdbs.add(pdb_id)
        seed = _deterministic_seed(f"F5:cry:{sid}")
        while seed in used_seeds:
            seed = (seed + 1) % (2**31 - 1) or 1
        used_seeds.add(seed)

        pbc_enabled = 1
        obc2_enabled = 0
        guard8_ok = int(math.isfinite(guard8_err) and guard8_err < GUARD8_TOL)
        strict_pdb_ok = int(
            pdb_id in ALLOWED_PDBS
            and not quarantined
            and int(row["charge_readback_ok"]) == 1
            and int(row["no_uncapped_gap_ok"]) == 1
            and SHELL_RADIUS_A == 6.0
            and N_SPO_GCMC_FRAMES == 20
            and pbc_enabled == 1
            and obc2_enabled == 0
            and guard8_ok == 1
        )

        staged.append({
            "structure_id": sid,
            "pdb_id": pdb_id,
            "isoform": isoform,
            "pocket": row["pocket"].strip(),
            "state": row["state"].strip(),
            "ligand": row["ligand"].strip(),
            "trp_rotamer": row["trp_rotamer"].strip(),
            "is_deposited_pdb": 1,
            "is_quarantined_non_pdb": 0,
            "charge_readback_ok": int(row["charge_readback_ok"]),
            "no_uncapped_gap_ok": int(row["no_uncapped_gap_ok"]),
            "box_density_g_cm3": float(row["box_density_g_cm3"]),
            "pocket_ca_rmsd_A": float(row["pocket_ca_rmsd_A"]),
            "prior_npt_gpu_hours": float(row["gpu_hours"]),
            "shell_radius_A": SHELL_RADIUS_A,
            "n_spo_gcmc_frames": N_SPO_GCMC_FRAMES,
            "pbc_enabled": pbc_enabled,
            "obc2_enabled": obc2_enabled,
            "mlip_models": "MACE-POLAR-1M;UMA",
            "rng_seed": seed,
            "wall_seconds_gcmc": wall_gcmc,
            "wall_seconds_mlip": wall_mlip,
            "wall_seconds": wall_total,
            "gres_gpu": GRES_GPU,
            "k_packed": K_PACKED,
            "gpu_hours": gpu_hours,
            "guard8_abs_err_gpu_h": round(guard8_err, 12),
            "guard8_reconciled_ok": guard8_ok,
            "strict_pdb_ok": strict_pdb_ok,
        })

    if kept_pdbs != ALLOWED_PDBS or len(staged) != 18 or excluded_count != 6:
        raise ValueError(
            f"strict PDB filter invariant violated: kept={len(staged)}, "
            f"excluded={excluded_count}, missing={sorted(ALLOWED_PDBS - kept_pdbs)}"
        )

    staged.sort(key=lambda r: (str(r["isoform"]), str(r["pdb_id"])))
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(staged[0].keys())
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(staged)

    return staged


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", dest="archive_zip", type=Path, default=DEFAULT_ZIP)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    rows = stage_cry_shells(args.archive_zip, args.out)
    total_gpu_h = sum(float(r["gpu_hours"]) for r in rows)
    print(f"staged {len(rows)} strict-PDB CRY1/CRY2 entries -> {args.out} ({total_gpu_h:.6f} GPU-h planned)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
