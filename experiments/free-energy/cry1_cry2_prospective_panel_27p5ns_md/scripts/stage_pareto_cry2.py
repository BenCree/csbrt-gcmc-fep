#!/usr/bin/env python3
"""Stage the 12 CRY2 minimax-Pareto + SHP656 control tasks (4 complexes x 3 SPO seeds).

Reads primary metadata directly from the read-only deliverable archive
`deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` and writes
`data/pareto_cry2_12.csv` without fabricating any MD trajectory outputs.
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
OUT_CSV = EXP_ROOT / "data" / "pareto_cry2_12.csv"

PARETO_ZIP = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_dual_isoform_minimax_pareto_shortlist.csv"
SCORED_ZIP = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_candidates_scored.csv"
PDB18_ZIP = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_only_structures_18.csv"
TOP6_ZIP = "data/experiments/cry1_cry2_top6_assay_leads_spo_md/data/staged_cohort_12.csv"

ALLOWED_PDB_STRUCTURES = {
    "cry1_7dli": "7DLI",
    "cry2_7ej9": "7EJ9",
    "cry2_7v8z": "7V8Z",
}

TARGET_SPECS = [
    ("ITBM_13188", "minimax_pareto", "pareto_rank1", 0),
    ("ITBM_12395", "minimax_pareto", "pareto_rank2", 0),
    ("ITBM_04960", "minimax_pareto", "pareto_rank3", 0),
    ("SHP656", "crystal_control", "crystal_control", 1),
]
SEED_LABELS = ("seed0", "seed1", "seed2")
TASK_ID_START = 12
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
        pareto_rows = {r["compound_id"]: r for r in _read_csv_from_zip(zf, PARETO_ZIP)}
        scored_rows = {r["compound_id"]: r for r in _read_csv_from_zip(zf, SCORED_ZIP)}
        pdb18_rows = {r["structure_id"]: r for r in _read_csv_from_zip(zf, PDB18_ZIP)}
        top6_rows = {
            (r["isoform"], r["compound_id"]): r for r in _read_csv_from_zip(zf, TOP6_ZIP)
        }

    rng = random.Random(20261228)
    seen_seeds: set[int] = set()
    out_rows: list[dict[str, object]] = []
    task_id = TASK_ID_START

    for compound_id, cohort_group, role, is_ctrl in TARGET_SPECS:
        if is_ctrl == 0:
            pr = pareto_rows[compound_id]
            sr = scored_rows[compound_id]
            structure_id = pr["cry2_structure_id"]
            if sr["structure_id"] != structure_id:
                raise ValueError(f"Structure mismatch for {compound_id}: {sr['structure_id']} != {structure_id}")
            n_heavy = int(sr["n_heavy"])
            if int(pr["n_heavy"]) != n_heavy:
                raise ValueError(f"n_heavy mismatch for {compound_id}")
            packing_fraction = float(sr["packing_fraction"])
            cluster = pr["butina_cluster_ecfp4_0p4"]
            source_csv = f"{PARETO_ZIP};{SCORED_ZIP}"
        else:
            tr = top6_rows[("CRY2", compound_id)]
            structure_id = tr["structure_id"]
            p18 = pdb18_rows[structure_id]
            n_heavy = int(tr["n_heavy"])
            packing_fraction = float(p18["packing_fraction"])
            cluster = f"native_crystal_{compound_id}"
            source_csv = f"{PDB18_ZIP};{TOP6_ZIP}"

        rcsb_code = ALLOWED_PDB_STRUCTURES.get(structure_id, "INVALID")
        pdb_only_ok = 1 if structure_id in ALLOWED_PDB_STRUCTURES else 0
        le_0p85_ok = 1 if packing_fraction <= 0.85 else 0
        # Native crystallographic ligand SHP656 in cry2_7v8z has packing_fraction = 0.9593.
        packing_guard_ok = 1 if (is_ctrl == 1 or packing_fraction <= 0.85) else 0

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
                    "is_crystal_control": is_ctrl,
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
