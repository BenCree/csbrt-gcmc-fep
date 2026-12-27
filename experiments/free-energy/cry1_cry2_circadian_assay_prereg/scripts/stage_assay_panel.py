#!/usr/bin/env python3
"""Stage the pre-registered 16-slot CRY1/CRY2 circadian wet-lab assay panel.

Reads read-only primary CSVs from the consolidated 2026-12-23 deliverable archive
and writes `data/assay_panel_16.csv` containing 16 unique compound-isoform assay
slots (8 CRY1 + 8 CRY2): 12 nominated ITbM leads, 2 RCSB co-crystal positive
controls (KL001 for CRY1, SHP656 for CRY2), and 2 top-ranked extras to clear
Guard 6 (N >= 8 per isoform). Zero wet-lab assay outcomes are fabricated.

Also exposes `validate_assay_row` and `measure_coordinate_displacement_A` so
`scripts/stage_controls.py` exercises the exact same validator and distance ruler.
"""
from __future__ import annotations

import argparse
import csv
import io
import math
import random
import zipfile
from pathlib import Path
from typing import Any

DEFAULT_ZIP_REL = Path("../../../deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip")
DEFAULT_OUT_REL = Path("data/assay_panel_16.csv")

ASSAY_PROTOCOL = "Per2-dLuc;CRY1-FLAG3;DSF;SPR;Xray_cocrystal"
VEHICLE_CONTROL = "DMSO_0.1pct"
READOUT_STATUS = "preregistered_pending_wetlab"
BLIND_SEED = 20261227

ZIP_PARETO = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_dual_isoform_minimax_pareto_shortlist.csv"
ZIP_CRY1_TOP10 = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_three_top10_lists.csv"
ZIP_CRY2_TOP10 = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_three_top10_lists.csv"
ZIP_CRY1_SCORED = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry1_candidates_scored.csv"
ZIP_CRY2_SCORED = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_cry2_candidates_scored.csv"
ZIP_CHAMPIONS = "data/experiments/cry1_cry2_itbm_water_leads/data/dual_isoform_champions_3.csv"
ZIP_COHORT_12 = "data/experiments/cry1_cry2_top6_assay_leads_spo_md/data/staged_cohort_12.csv"
ZIP_PDB18 = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_only_structures_18.csv"
ZIP_QUARANTINED = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/quarantined_non_pdb_6.csv"

EXPECTED_ISOFORM_CONTROL = {
    "CRY1": "KL001",
    "CRY2": "SHP656",
}

EXPECTED_STRUCTURE = {
    "CRY1": "cry1_7dli",
    "CRY2": "cry2_7v8z",
}

# Pre-registered 16 unique compound-isoform slots (8 CRY1 + 8 CRY2).
SLOT_SPECS: tuple[tuple[str, str, str, str], ...] = (
    # (compound_id, isoform, panel_role, primary_source_entry)
    ("ITBM_13188", "CRY1", "pareto_dual", ZIP_PARETO),
    ("ITBM_12395", "CRY1", "pareto_dual", ZIP_PARETO),
    ("ITBM_05169", "CRY1", "cry1_network_probe", ZIP_CRY1_TOP10),
    ("ITBM_07761", "CRY1", "cry1_prolif_mimic_probe", ZIP_CRY1_TOP10),
    ("ITBM_31109", "CRY1", "cry1_labile_replacement_probe", ZIP_CRY1_TOP10),
    ("ITBM_12774", "CRY1", "simulated_md_bridge", ZIP_COHORT_12),
    ("ITBM_14823", "CRY1", "simulated_md_bridge", ZIP_CHAMPIONS),
    ("KL001", "CRY1", "xray_positive_control", ZIP_COHORT_12),
    ("ITBM_04960", "CRY2", "pareto_dual", ZIP_PARETO),
    ("ITBM_12687", "CRY2", "cry2_network_probe", ZIP_CRY2_TOP10),
    ("ITBM_06939", "CRY2", "cry2_prolif_mimic_probe", ZIP_CRY2_TOP10),
    ("ITBM_33046", "CRY2", "cry2_labile_replacement_probe", ZIP_CRY2_TOP10),
    ("ITBM_09932", "CRY2", "simulated_md_bridge", ZIP_COHORT_12),
    ("ITBM_12844", "CRY2", "pareto_dual_extra", ZIP_PARETO),
    ("ITBM_11103", "CRY2", "cry2_prolif_mimic_extra", ZIP_CRY2_TOP10),
    ("SHP656", "CRY2", "xray_positive_control", ZIP_COHORT_12),
)

FIELDNAMES = [
    "assay_slot_id",
    "blind_id",
    "compound_id",
    "isoform",
    "is_cry2",
    "panel_role",
    "structure_id",
    "rcsb_pdb_code",
    "structure_resolution_A",
    "n_heavy",
    "packing_fraction",
    "butina_cluster",
    "matched_positive_control",
    "matched_vehicle_control",
    "assay_protocol",
    "expected_readout_status",
    "primary_source_entry",
    "is_crystal_control",
    "rcsb_pdb_verified_ok",
    "not_quarantined_ok",
    "blind_id_unique_ok",
    "isoform_matches_structure_ok",
    "control_paired_ok",
    "assay_protocol_assigned_ok",
    "slot_complete_ok",
]


def _read_zip_csv(zf: zipfile.ZipFile, entry: str) -> list[dict[str, str]]:
    raw = zf.read(entry).decode("utf-8")
    return list(csv.DictReader(io.StringIO(raw)))


def load_structure_registries(
    zip_path: Path,
) -> tuple[dict[str, dict[str, str]], set[str]]:
    """Return verified RCSB PDB metadata keyed by structure_id and quarantined IDs."""
    with zipfile.ZipFile(zip_path, "r") as zf:
        pdb_rows = _read_zip_csv(zf, ZIP_PDB18)
        q_rows = _read_zip_csv(zf, ZIP_QUARANTINED)
    verified = {
        r["structure_id"]: r
        for r in pdb_rows
        if r.get("accepted_rcsb_pdb_ok") == "1"
    }
    quarantined = {r["structure_id"] for r in q_rows if r.get("structure_id")}
    return verified, quarantined


def measure_coordinate_displacement_A(
    p_ref: tuple[float, float, float],
    p_moved: tuple[float, float, float],
) -> float:
    """Raw 3D Euclidean displacement in angstrom with zero superposition."""
    dx = p_moved[0] - p_ref[0]
    dy = p_moved[1] - p_ref[1]
    dz = p_moved[2] - p_ref[2]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def validate_assay_row(
    row: dict[str, Any],
    seen_blind_ids: set[str],
    verified_pdb: dict[str, dict[str, str]],
    quarantined_ids: set[str],
) -> dict[str, Any]:
    """Validate one staged circadian assay slot without mutating row."""
    structure_id = str(row.get("structure_id", "")).strip()
    isoform = str(row.get("isoform", "")).strip()
    blind_id = str(row.get("blind_id", "")).strip()
    compound_id = str(row.get("compound_id", "")).strip()
    pos_ctrl = str(row.get("matched_positive_control", "")).strip()
    veh_ctrl = str(row.get("matched_vehicle_control", "")).strip()
    protocol = str(row.get("assay_protocol", "")).strip()

    not_quarantined = structure_id not in quarantined_ids
    pdb_meta = verified_pdb.get(structure_id)
    rcsb_verified = bool(pdb_meta is not None and not_quarantined)
    isoform_matches = bool(pdb_meta is not None and pdb_meta.get("isoform") == isoform)

    looks_blind = (
        blind_id.startswith("BLD_")
        and compound_id not in blind_id
        and blind_id not in ("", "NONE", "UNASSIGNED")
    )
    blind_unique = bool(looks_blind and blind_id not in seen_blind_ids)

    expected_ctrl = EXPECTED_ISOFORM_CONTROL.get(isoform)
    control_paired = bool(
        expected_ctrl is not None
        and pos_ctrl == expected_ctrl
        and veh_ctrl == VEHICLE_CONTROL
    )

    required_assays = ("Per2-dLuc", "CRY1-FLAG3", "DSF", "SPR", "Xray_cocrystal")
    protocol_ok = bool(
        protocol not in ("", "NONE", "UNASSIGNED")
        and all(tok in protocol for tok in required_assays)
    )

    faults: list[str] = []
    if not not_quarantined:
        faults.append("quarantined_non_pdb_structure")
    if not rcsb_verified:
        faults.append("unverified_structure_id")
    if not isoform_matches:
        faults.append("isoform_structure_mismatch")
    if not looks_blind:
        faults.append("unblinded_or_invalid_blind_id")
    elif not blind_unique:
        faults.append("duplicate_blind_id")
    if not control_paired:
        faults.append("missing_or_mismatched_control")
    if not protocol_ok:
        faults.append("missing_assay_protocol")

    all_ok = (
        rcsb_verified
        and not_quarantined
        and blind_unique
        and isoform_matches
        and control_paired
        and protocol_ok
    )
    return {
        "rcsb_pdb_verified_ok": int(rcsb_verified),
        "not_quarantined_ok": int(not_quarantined),
        "blind_id_unique_ok": int(blind_unique),
        "isoform_matches_structure_ok": int(isoform_matches),
        "control_paired_ok": int(control_paired),
        "assay_protocol_assigned_ok": int(protocol_ok),
        "slot_complete_ok": int(all_ok),
        "faults": faults,
    }


def _lookup_metadata(
    zf: zipfile.ZipFile,
    verified_pdb: dict[str, dict[str, str]],
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    cry1_scored = {r["compound_id"]: r for r in _read_zip_csv(zf, ZIP_CRY1_SCORED)}
    cry2_scored = {r["compound_id"]: r for r in _read_zip_csv(zf, ZIP_CRY2_SCORED)}
    champions = {r["compound_id"]: r for r in _read_zip_csv(zf, ZIP_CHAMPIONS)}
    cohort = {(r["compound_id"], r["isoform"]): r for r in _read_zip_csv(zf, ZIP_COHORT_12)}
    return cohort, {"CRY1": cry1_scored, "CRY2": cry2_scored}, champions


def build_assay_panel(zip_path: Path, out_path: Path) -> list[dict[str, Any]]:
    verified_pdb, quarantined_ids = load_structure_registries(zip_path)
    with zipfile.ZipFile(zip_path, "r") as zf:
        cohort, scored_by_iso, champions = _lookup_metadata(zf, verified_pdb)
        # Validate primary shortlist entries exist in their referenced zip CSVs.
        entry_ids: dict[str, set[str]] = {}
        for entry in (ZIP_PARETO, ZIP_CRY1_TOP10, ZIP_CRY2_TOP10, ZIP_CHAMPIONS, ZIP_COHORT_12):
            entry_ids[entry] = {r["compound_id"] for r in _read_zip_csv(zf, entry)}

    rng = random.Random(BLIND_SEED)
    blind_pool = [f"BLD_{i:02d}" for i in range(1, len(SLOT_SPECS) + 1)]
    rng.shuffle(blind_pool)

    iso_counts = {"CRY1": 0, "CRY2": 0}
    seen_blind_ids: set[str] = set()
    seen_pairs: set[tuple[str, str]] = set()
    rows: list[dict[str, Any]] = []

    for idx, (compound_id, isoform, panel_role, source_entry) in enumerate(SLOT_SPECS):
        if compound_id not in entry_ids[source_entry]:
            raise ValueError(f"{compound_id} missing from declared source {source_entry}")
        pair = (compound_id, isoform)
        if pair in seen_pairs:
            raise ValueError(f"Duplicate compound-isoform slot: {pair}")
        seen_pairs.add(pair)

        iso_counts[isoform] += 1
        assay_slot_id = f"{isoform}_{iso_counts[isoform]:02d}_{compound_id}"
        structure_id = EXPECTED_STRUCTURE[isoform]
        pdb_meta = verified_pdb[structure_id]
        is_crystal_ctrl = 1 if panel_role == "xray_positive_control" else 0

        if is_crystal_ctrl:
            c_row = cohort[(compound_id, isoform)]
            n_heavy = int(c_row["n_heavy"])
            packing_fraction = float(pdb_meta["packing_fraction"])
            butina_cluster = "crystal_control"
        elif compound_id in scored_by_iso[isoform]:
            s_row = scored_by_iso[isoform][compound_id]
            n_heavy = int(s_row["n_heavy"])
            packing_fraction = float(s_row["packing_fraction"])
            butina_cluster = s_row["butina_cluster_ecfp4_0p4"]
        elif compound_id in champions:
            ch_row = champions[compound_id]
            n_heavy = int(ch_row["n_heavy"])
            pf_key = "cry1_packing_fraction" if isoform == "CRY1" else "cry2_packing_fraction"
            packing_fraction = float(ch_row[pf_key])
            butina_cluster = ch_row["butina_cluster"]
        else:
            raise ValueError(f"No primary metadata row found for {compound_id} ({isoform})")

        blind_id = blind_pool[idx]
        candidate = {
            "assay_slot_id": assay_slot_id,
            "blind_id": blind_id,
            "compound_id": compound_id,
            "isoform": isoform,
            "is_cry2": 1 if isoform == "CRY2" else 0,
            "panel_role": panel_role,
            "structure_id": structure_id,
            "rcsb_pdb_code": pdb_meta["rcsb_pdb_code"],
            "structure_resolution_A": f"{float(pdb_meta['resolution_A']):.2f}",
            "n_heavy": n_heavy,
            "packing_fraction": f"{packing_fraction:.4f}",
            "butina_cluster": butina_cluster,
            "matched_positive_control": EXPECTED_ISOFORM_CONTROL[isoform],
            "matched_vehicle_control": VEHICLE_CONTROL,
            "assay_protocol": ASSAY_PROTOCOL,
            "expected_readout_status": READOUT_STATUS,
            "primary_source_entry": source_entry,
            "is_crystal_control": is_crystal_ctrl,
        }
        checks = validate_assay_row(candidate, seen_blind_ids, verified_pdb, quarantined_ids)
        seen_blind_ids.add(blind_id)
        for k in (
            "rcsb_pdb_verified_ok",
            "not_quarantined_ok",
            "blind_id_unique_ok",
            "isoform_matches_structure_ok",
            "control_paired_ok",
            "assay_protocol_assigned_ok",
            "slot_complete_ok",
        ):
            candidate[k] = checks[k]
        rows.append(candidate)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=Path, default=DEFAULT_ZIP_REL)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT_REL)
    args = parser.parse_args()
    rows = build_assay_panel(args.zip, args.out)
    n_cry1 = sum(1 for r in rows if r["isoform"] == "CRY1")
    n_cry2 = sum(1 for r in rows if r["isoform"] == "CRY2")
    n_ok = sum(int(r["slot_complete_ok"]) for r in rows)
    print(f"Wrote {len(rows)} rows to {args.out} (CRY1={n_cry1}, CRY2={n_cry2}, complete={n_ok}/{len(rows)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
