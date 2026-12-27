#!/usr/bin/env python3
"""Stage the 12 CRY2 mechanism-probe tasks (4 complexes x 3 SPO seeds).

Reads primary metadata directly from the read-only deliverable archive
`deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` and writes
`data/probes_cry2_12.csv` without fabricating any MD trajectory outputs.
"""

from __future__ import annotations

import csv
import io
import random
import zipfile
from pathlib import Path

EXP_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[4]
ZIP_PATH = REPO_ROOT / "deliverables" / "cry1_cry2_paper_deck_and_data_2026-12-23.zip"
OUT_CSV = EXP_ROOT / "data" / "probes_cry2_12.csv"

TOP10_ZIP = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_three_top10_lists.csv"
SCORED_ZIP = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_candidates_scored.csv"

ALLOWED_PDB_STRUCTURES = {
    "cry1_7dli": "7DLI",
    "cry2_7ej9": "7EJ9",
    "cry2_7v8z": "7V8Z",
}

TARGET_SPECS = [
    ("ITBM_12687", "mechanism_probe", "network_and_labile_rank1", TOP10_ZIP),
    ("ITBM_06939", "mechanism_probe", "prolif_mimic_rank1", TOP10_ZIP),
    ("ITBM_33046", "mechanism_probe", "network_and_labile_rank2", TOP10_ZIP),
    ("ITBM_09932", "top3_assay_probe", "top3_assay_rank3", SCORED_ZIP),
]
SEED_LABELS = ("seed0", "seed1", "seed2")
TASK_ID_START = 36
RNG_BASE = 202700001
RNG_STRIDE = 1009

FIELDNAMES = [
    "task_id",
    "complex_id",
    "compound_id",
    "isoform",
    "cohort_group",
    "selection_role",
    "structure_id",
    "rcsb_pdb_code",
    "is_crystal_control",
    "butina_cluster_ecfp4_0p4",
    "seed_label",
    "rng_seed",
    "n_heavy",
    "packing_fraction",
    "packing_le_0p85_ok",
    "packing_guard_ok",
    "pdb_only_ok",
    "seed_unique_ok",
    "n_frames_5ns_gate",
    "n_frames_27p5ns_full",
    "packing_k_5ns_gate",
    "packing_k_27p5ns_packed",
    "packing_k_27p5ns_unpacked",
    "gpu_hours_5ns_gate",
    "gpu_hours_27p5ns_packed",
    "gpu_hours_27p5ns_unpacked",
    "backbone_k_kj_mol_nm2",
    "gamma_wat",
    "cone_deg",
    "sphere_radius_A",
    "adams_b",
    "dcd_stride",
    "host_target",
    "source_csv",
    "staged_ready_ok",
    "random_gaussian",
]


def _read_csv_from_zip(zf: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    text = zf.read(member).decode("utf-8")
    return list(csv.DictReader(io.StringIO(text)))


def main() -> None:
    if not ZIP_PATH.is_file():
        raise FileNotFoundError(f"Primary zip archive not found: {ZIP_PATH}")

    with zipfile.ZipFile(ZIP_PATH) as zf:
        top10_rows = _read_csv_from_zip(zf, TOP10_ZIP)
        top10_by_id: dict[str, dict[str, str]] = {}
        for r in top10_rows:
            top10_by_id.setdefault(r["compound_id"], r)
        scored_rows = {r["compound_id"]: r for r in _read_csv_from_zip(zf, SCORED_ZIP)}

    rng = random.Random(20261230)
    seen_seeds: set[int] = set()
    out_rows: list[dict[str, object]] = []
    task_id = TASK_ID_START

    for compound_id, cohort_group, role, primary_zip in TARGET_SPECS:
        sr = scored_rows[compound_id]
        if primary_zip == TOP10_ZIP:
            tr = top10_by_id[compound_id]
            structure_id = tr["structure_id"]
            if sr["structure_id"] != structure_id:
                raise ValueError(f"Structure mismatch for {compound_id}")
            n_heavy = int(tr["n_heavy"])
            packing_fraction = float(tr["packing_fraction"])
            cluster = tr["butina_cluster_ecfp4_0p4"]
            source_csv = f"{TOP10_ZIP};{SCORED_ZIP}"
        else:
            structure_id = sr["structure_id"]
            n_heavy = int(sr["n_heavy"])
            packing_fraction = float(sr["packing_fraction"])
            cluster = sr["butina_cluster_ecfp4_0p4"]
            source_csv = SCORED_ZIP

        rcsb_code = ALLOWED_PDB_STRUCTURES.get(structure_id, "INVALID")
        pdb_only_ok = 1 if structure_id in ALLOWED_PDB_STRUCTURES else 0
        le_0p85_ok = 1 if packing_fraction <= 0.85 else 0
        packing_guard_ok = le_0p85_ok

        for seed_label in SEED_LABELS:
            rng_seed = RNG_BASE + task_id * RNG_STRIDE
            seed_unique_ok = 0 if rng_seed in seen_seeds else 1
            seen_seeds.add(rng_seed)

            staged_ok = 1 if (pdb_only_ok == 1 and seed_unique_ok == 1 and packing_guard_ok == 1) else 0
            out_rows.append(
                {
                    "task_id": task_id,
                    "complex_id": f"CRY2_{compound_id}",
                    "compound_id": compound_id,
                    "isoform": "CRY2",
                    "cohort_group": cohort_group,
                    "selection_role": role,
                    "structure_id": structure_id,
                    "rcsb_pdb_code": rcsb_code,
                    "is_crystal_control": 0,
                    "butina_cluster_ecfp4_0p4": cluster,
                    "seed_label": seed_label,
                    "rng_seed": rng_seed,
                    "n_heavy": n_heavy,
                    "packing_fraction": f"{packing_fraction:.4f}",
                    "packing_le_0p85_ok": le_0p85_ok,
                    "packing_guard_ok": packing_guard_ok,
                    "pdb_only_ok": pdb_only_ok,
                    "seed_unique_ok": seed_unique_ok,
                    "n_frames_5ns_gate": 1250,
                    "n_frames_27p5ns_full": 6875,
                    "packing_k_5ns_gate": 4,
                    "packing_k_27p5ns_packed": 2,
                    "packing_k_27p5ns_unpacked": 1,
                    "gpu_hours_5ns_gate": "0.42",
                    "gpu_hours_27p5ns_packed": "2.45",
                    "gpu_hours_27p5ns_unpacked": "3.38",
                    "backbone_k_kj_mol_nm2": "0.0",
                    "gamma_wat": "1.0",
                    "cone_deg": "52.0",
                    "sphere_radius_A": "10.0",
                    "adams_b": "-5.288",
                    "dcd_stride": 1,
                    "host_target": "rtx4090",
                    "source_csv": source_csv,
                    "staged_ready_ok": staged_ok,
                    "random_gaussian": f"{rng.gauss(0.0, 1.0):.6f}",
                }
            )
            task_id += 1

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"Wrote {len(out_rows)} rows to {OUT_CSV}")


if __name__ == "__main__":
    main()
