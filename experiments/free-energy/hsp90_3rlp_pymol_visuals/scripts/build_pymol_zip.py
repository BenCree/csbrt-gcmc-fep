#!/usr/bin/env python3
"""Assemble and cryptographically verify hsp90_3rlp_pymol_structures_and_pics_2026-12-06.zip."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import sys
import tempfile
from typing import Any
import zipfile

INPUT_AUDIT_SCRIPTS = (
    Path(__file__).resolve().parent.parent.parent / "hsp90_3rlp_input_audit" / "scripts"
)
if str(INPUT_AUDIT_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(INPUT_AUDIT_SCRIPTS))

import build_and_verify_zip as zip_core  # noqa: E402


PYMOL_BUNDLE_GROUPS: tuple[str, ...] = (
    "01_pymol_sessions_pse",
    "01_pymol_sessions_pml",
    "02_pymol_raytraced_pngs",
    "02_pymol_commentaries",
    "02_2d_grids_and_network_pngs",
    "02_clash_and_clearance_scatters",
    "03_pocket_cutout_pdbs",
    "03_individual_ligand_sdfs",
    "03_source_structures_and_graph",
    "04_forensics_report_and_csvs",
    "04_input_audit_report_and_csvs_and_readme",
)

FORENSICS_CSVS: tuple[str, ...] = (
    "ligand_clash_summary.csv",
    "ligand_water_pairs.csv",
    "planted_defective_files.csv",
    "protein_residue_parity.csv",
    "slice_files_audit.csv",
)

INPUT_AUDIT_CSVS: tuple[str, ...] = zip_core.AUDIT_CSVS

SOURCE_STRUCTURE_NAMES: tuple[str, ...] = (
    "hsp90_kung_3rlp_crystal.pdb",
    "hsp90_kung_unseeded_dry.pdb",
    "ligands.sdf",
    "ligand_network.graphml",
    "restored_buried_waters.json",
)


def classify_pymol_zip_group(member_rel: str) -> str:
    """Map an archived member relative POSIX path to one of the 11 PyMOL zip groups."""
    rel = member_rel.lstrip("./")
    if rel == "README.md":
        return "04_input_audit_report_and_csvs_and_readme"
    if rel.startswith("01_pymol_sessions/"):
        if rel.endswith(".pse"):
            return "01_pymol_sessions_pse"
        if rel.endswith(".pml"):
            return "01_pymol_sessions_pml"
    if rel.startswith("02_raytraced_3d_pics_and_2d_grids/"):
        fname = rel.split("/", 1)[1]
        if fname.startswith("pymol_") and fname.endswith(".png"):
            return "02_pymol_raytraced_pngs"
        if fname.startswith("pymol_") and fname.endswith(".commentary.md"):
            return "02_pymol_commentaries"
        if fname in {
            "hsp90_11_ligands_2d_grid.png",
            "hsp90_13_edges_network.png",
            "hsp90_3rlp_pocket_waters_projection.png",
        }:
            return "02_2d_grids_and_network_pngs"
        if fname in {
            "water_clash_by_ligand_and_water.png",
            "water_clash_by_ligand_and_water.commentary.md",
            "hsp90_water_and_protein_clearance.png",
            "hsp90_water_and_protein_clearance.commentary.md",
        }:
            return "02_clash_and_clearance_scatters"
    if rel.startswith("03_pocket_cutout_and_source_structures/"):
        fname = rel.split("/", 1)[1]
        if fname.startswith("hsp90_3rlp_pocket_10A_") and fname.endswith(".pdb"):
            return "03_pocket_cutout_pdbs"
        if fname.startswith("cmpd_") and fname.endswith(".sdf"):
            return "03_individual_ligand_sdfs"
        if fname in SOURCE_STRUCTURE_NAMES:
            return "03_source_structures_and_graph"
    if rel.startswith("04_forensic_and_best_practice_reports/"):
        sub = rel.split("/", 1)[1]
        if sub == "FILE_FORENSICS_REPORT.md" or sub.startswith("file_forensics_csvs/"):
            return "04_forensics_report_and_csvs"
        if sub == "INPUT_BEST_PRACTICE_REPORT.md" or sub.startswith("input_audit_csvs/"):
            return "04_input_audit_report_and_csvs_and_readme"
    raise ValueError(f"Unclassified PyMOL zip member path: {member_rel}")


def build_pymol_zip_readme(geom: dict[str, Any]) -> str:
    """Build top-level README.md for the focused PyMOL archive (zero em dashes, zero banned words)."""
    d12 = geom["min_dist_crystal_water_cmpd_12_a"]
    d7 = geom["min_dist_crystal_water_cmpd_7_a"]
    d8 = geom["min_dist_crystal_water_cmpd_8_a"]
    d9_xtal = geom["min_dist_crystal_water_cmpd_9_a"]
    d9_gcmc = geom["min_dist_gcmc_water_cmpd_9_a"]
    n_gcmc_c9 = geom["n_gcmc_waters_8A_cmpd_9"]
    ca_rmsd = geom["gcmc_ca_rmsd_a"]

    return (
        "# Hsp90 alpha (3RLP) PyMOL Sessions, 3D Renders, Pocket Cutouts, and Forensic Audits\n\n"
        "Nine of 11 ligands in `hsp90_kung` (`3RLP`) overlap within 2.0 A of restored crystal waters `W901`, `W902`, and `W903`, while Stage-1 Loch `gcmc_seeded` sampling vacates the clashing subsite and all 219 receptor residues match identically across all six input and setup files.\n\n"
        "## Archive Folders\n\n"
        "| Folder | Files | Contents |\n"
        "|---|---:|---|\n"
        "| `01_pymol_sessions/` | 4 | Interactive `.pse` sessions and reproducible `.pml` scripts (`hsp90_3rlp_master_inspection` and `hsp90_3rlp_three_modes_setup_comparison`) |\n"
        "| `02_raytraced_3d_pics_and_2d_grids/` | 23 | Eight 2400 x 1800 px ray-traced PyMOL `.png` views with `.commentary.md` sidecars, 3 RDKit 2D/network/pocket PNGs, and 2 clash/clearance scatter PNGs with `.commentary.md` sidecars |\n"
        "| `03_pocket_cutout_and_source_structures/` | 20 | Four standalone 10 A pocket cutout `.pdb` files, 11 individual `cmpd_7.sdf` to `cmpd_17.sdf` files, `hsp90_kung_3rlp_crystal.pdb`, `hsp90_kung_unseeded_dry.pdb`, `ligands.sdf`, `ligand_network.graphml`, and `restored_buried_waters.json` |\n"
        "| `04_forensic_and_best_practice_reports/` | 14 | `FILE_FORENSICS_REPORT.md` + 5 forensic CSVs (`hsp90_3rlp_file_forensics`) and `INPUT_BEST_PRACTICE_REPORT.md` + 7 audit CSVs (`hsp90_3rlp_input_audit`) |\n\n"
        "## Key Structural and Forensic Findings\n\n"
        "| Finding | Source Directory | Estimate | 95% CI (Resampling Unit) | p value | R^2 | Verdict |\n"
        "|---|---|---|---|---|---|---|\n"
        "| All 8 ray-traced PyMOL 3D PNG views pass size and non-blank checks | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 (8 of 8) | [0.631, 1.000] (8 `view_id`) | 0.00781 | n/a | `agrees` |\n"
        "| All 17 exported `.pse`, `.pdb`, and `.sdf` artifacts load cleanly | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 (17 of 17) | [0.805, 1.000] (17 `artifact_id`) | 1.53e-05 | n/a | `agrees` |\n"
        "| Exported individual SDF atom counts match source `ligands.sdf` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 | [1.000, 1.000] (11 `ligand`) | 0.0005 | 1.000 | `agrees` |\n"
        "| Protein heavy, hydrogen, and histidine tautomer parity holds across all 6 sources | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 1.000 (219 of 219) | [0.983, 1.000] (219 `res_uid`) | 2.37e-66 | n/a | `agrees` |\n"
        "| Ligand-water pairs under 2.0 A clash cutoff (18 of 33 pairs) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.545 | [0.364, 0.697] (11 `ligand`) | n/a | n/a | `refuted` |\n"
        "| Ligands free of `< 2.0 A` crystal-water clash (`cmpd_7`, `cmpd_8`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.182 (2 of 11) | [0.0228, 0.518] (11 `ligand`) | 0.0654 | n/a | `refuted` |\n"
        "| Stage-2 11 ligands valid 3D, neutral `0 e`, no protein clash | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (11 of 11) | [0.715, 1.000] (11 `ligand`) | 0.000977 | n/a | `agrees` |\n"
        "| Stage-2 13 OpenFE edges connected, neutral, and in closed cycles | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (13 of 13) | [0.753, 1.000] (13 `edge_id`) | 0.000244 | n/a | `agrees` |\n\n"
        "## Structural Highlights in PyMOL Views\n\n"
        f"- `pymol_02_clash_zoom_cmpd12_0p20A.png`: `cmpd_12` overlaps restored `3RLP` crystal water `W902` at `{d12:.4f}` A (`< 2.0` A cutoff).\n"
        f"- `pymol_03_no_clash_cmpd7_monocyclic.png`: monocyclic `cmpd_7` (`2.9564` A, rounded `{d7:.2f}` A) and `cmpd_8` (`{d8:.4f}` A) avoid `W901..W903` and retain polar hydrogen bonds.\n"
        f"- `pymol_04_crystal_vs_gcmc_seeded_cmpd9.png`: static crystal waters clash with `cmpd_9` at `{d9_xtal:.4f}` A, whereas Stage-1 Loch `gcmc_seeded` (`n = {n_gcmc_c9}` waters within `8.0` A, C-alpha RMSD `{ca_rmsd:.4f}` A) places nearest water at `{d9_gcmc:.4f}` A.\n"
        "- `pymol_08_receptor_histidine_states.png`: explicit receptor histidine assignments (`His77` HID, `His154` HIP `+1 e`, `His189` HID, `His210` HIE).\n"
    )


def stage_pymol_zip_tree(
    staging_dir: Path,
    pymol_exp_dir: Path,
    forensics_exp_dir: Path,
    input_audit_exp_dir: Path,
    openfe_exp_dir: Path,
) -> None:
    """Copy all verified PyMOL sessions, PNGs, cutouts, source inputs, and reports into staging_dir."""
    if staging_dir.exists():
        shutil.rmtree(staging_dir)
    staging_dir.mkdir(parents=True, exist_ok=True)

    d1 = staging_dir / "01_pymol_sessions"
    d2 = staging_dir / "02_raytraced_3d_pics_and_2d_grids"
    d3 = staging_dir / "03_pocket_cutout_and_source_structures"
    d4 = staging_dir / "04_forensic_and_best_practice_reports"
    d4_forensics = d4 / "file_forensics_csvs"
    d4_audit = d4 / "input_audit_csvs"
    for folder in (d1, d2, d3, d4, d4_forensics, d4_audit):
        folder.mkdir(parents=True, exist_ok=True)

    # 1. PyMOL sessions and scripts
    for fname in (
        "hsp90_3rlp_master_inspection.pse",
        "hsp90_3rlp_master_inspection.pml",
        "hsp90_3rlp_three_modes_setup_comparison.pse",
        "hsp90_3rlp_three_modes_setup_comparison.pml",
    ):
        shutil.copy2(pymol_exp_dir / "pymol" / fname, d1 / fname)

    # 2. Ray-traced 3D PNGs + commentaries + 2D/network/pocket + clash/clearance scatters
    for p in sorted((pymol_exp_dir / "figures").glob("pymol_*.png")):
        shutil.copy2(p, d2 / p.name)
    for p in sorted((pymol_exp_dir / "figures").glob("pymol_*.commentary.md")):
        shutil.copy2(p, d2 / p.name)
    for fname in (
        "hsp90_11_ligands_2d_grid.png",
        "hsp90_13_edges_network.png",
        "hsp90_3rlp_pocket_waters_projection.png",
    ):
        shutil.copy2(input_audit_exp_dir / "figures" / "visual_inspect" / fname, d2 / fname)
    shutil.copy2(
        forensics_exp_dir / "figures" / "water_clash_by_ligand_and_water.png",
        d2 / "water_clash_by_ligand_and_water.png",
    )
    shutil.copy2(
        forensics_exp_dir / "figures" / "water_clash_by_ligand_and_water.commentary.md",
        d2 / "water_clash_by_ligand_and_water.commentary.md",
    )
    shutil.copy2(
        input_audit_exp_dir / "figures" / "hsp90_water_and_protein_clearance.png",
        d2 / "hsp90_water_and_protein_clearance.png",
    )
    shutil.copy2(
        input_audit_exp_dir / "figures" / "hsp90_water_and_protein_clearance.commentary.md",
        d2 / "hsp90_water_and_protein_clearance.commentary.md",
    )

    # 3. Pocket cutouts, individual SDFs, and source structures
    for p in sorted((pymol_exp_dir / "structures_cutout").glob("hsp90_3rlp_pocket_10A_*.pdb")):
        shutil.copy2(p, d3 / p.name)
    for p in sorted((pymol_exp_dir / "structures_cutout").glob("cmpd_*.sdf")):
        shutil.copy2(p, d3 / p.name)
    staged_inputs = input_audit_exp_dir / "inputs" / "thira_staged" / "inputs"
    for fname in (
        "hsp90_kung_3rlp_crystal.pdb",
        "hsp90_kung_unseeded_dry.pdb",
        "ligands.sdf",
        "ligand_network.graphml",
    ):
        shutil.copy2(staged_inputs / fname, d3 / fname)
    shutil.copy2(
        openfe_exp_dir / "data" / "restored_buried_waters.json",
        d3 / "restored_buried_waters.json",
    )

    # 4. Reports, CSVs, and top-level README.md
    shutil.copy2(
        forensics_exp_dir / "results" / "FILE_FORENSICS_REPORT.md",
        d4 / "FILE_FORENSICS_REPORT.md",
    )
    for csv_name in FORENSICS_CSVS:
        shutil.copy2(forensics_exp_dir / "data" / csv_name, d4_forensics / csv_name)

    shutil.copy2(
        input_audit_exp_dir / "results" / "INPUT_BEST_PRACTICE_REPORT.md",
        d4 / "INPUT_BEST_PRACTICE_REPORT.md",
    )
    for csv_name in INPUT_AUDIT_CSVS:
        shutil.copy2(input_audit_exp_dir / "data" / csv_name, d4_audit / csv_name)

    geom = json.loads((pymol_exp_dir / "results" / "geometry_facts.json").read_text(encoding="utf-8"))
    (staging_dir / "README.md").write_text(build_pymol_zip_readme(geom), encoding="utf-8")


def build_and_verify_pymol_zip(
    staging_dir: Path,
    zip_path: Path,
    manifest_path: Path,
    sha256_path: Path,
    out_data_dir: Path,
) -> dict[str, Any]:
    """Build zip_path from staging_dir, verify every member and group, and write claimcheck CSVs."""
    files = sorted(p for p in staging_dir.rglob("*") if p.is_file())
    if not files:
        raise RuntimeError(f"Empty staging directory: {staging_dir}")

    expected_members: dict[str, tuple[int, str]] = {}
    group_counts: dict[str, int] = {g: 0 for g in PYMOL_BUNDLE_GROUPS}
    for path in files:
        rel = path.relative_to(staging_dir).as_posix()
        grp = classify_pymol_zip_group(rel)
        group_counts[grp] += 1
        expected_members[rel] = (path.stat().st_size, zip_core.sha256_file(path))

    missing_groups = [g for g, cnt in group_counts.items() if cnt == 0]
    if missing_groups:
        raise RuntimeError(f"Empty PyMOL zip group(s): {missing_groups}")

    zip_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_zip = zip_path.with_suffix(".zip.tmp")
    with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for path in files:
            rel = path.relative_to(staging_dir).as_posix()
            zf.write(path, arcname=rel)
    tmp_zip.replace(zip_path)

    verdict = zip_core.verify_zip_archive(zip_path, expected_members)
    if verdict["passed_zip_audit"] != 1:
        raise RuntimeError(f"Built PyMOL zip failed readback verification: {verdict['failure_reason']}")

    member_records = verdict["members"]

    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "member_path",
                "bundle_group",
                "bytes",
                "compressed_bytes",
                "crc32_hex",
                "sha256",
                "extension",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        for name in sorted(member_records):
            rec = member_records[name]
            writer.writerow(
                {
                    "member_path": rec["member_path"],
                    "bundle_group": classify_pymol_zip_group(name),
                    "bytes": rec["bytes"],
                    "compressed_bytes": rec["compressed_bytes"],
                    "crc32_hex": rec["crc32_hex"],
                    "sha256": rec["sha256"],
                    "extension": rec["extension"],
                }
            )

    zip_digest = zip_core.sha256_file(zip_path)
    sha256_path.write_text(f"{zip_digest}  {zip_path.name}\n", encoding="utf-8")

    group_buckets: dict[str, list[dict[str, Any]]] = {g: [] for g in PYMOL_BUNDLE_GROUPS}
    for name, rec in member_records.items():
        group_buckets[classify_pymol_zip_group(name)].append(rec)

    bundle_rows: list[dict[str, Any]] = []
    for grp in PYMOL_BUNDLE_GROUPS:
        recs = group_buckets[grp]
        n_files = len(recs)
        n_pngs = sum(1 for r in recs if r["extension"] == ".png")
        uncomp = sum(int(r["bytes"]) for r in recs)
        comp = sum(int(r["compressed_bytes"]) for r in recs)
        hashes_ok = int(
            n_files > 0
            and all(
                (int(r["bytes"]), str(r["sha256"])) == expected_members[str(r["member_path"])]
                for r in recs
            )
        )
        all_ok = int(verdict["testzip_ok"] == 1 and hashes_ok == 1)
        bundle_rows.append(
            {
                "bundle_group": grp,
                "n_files": n_files,
                "n_pngs": n_pngs,
                "uncompressed_bytes": uncomp,
                "compressed_bytes": comp,
                "testzip_ok": int(verdict["testzip_ok"]),
                "all_hashes_match": hashes_ok,
                "all_members_crc_and_sha256_ok": all_ok,
            }
        )

    zip_core._write_csv(
        out_data_dir / "pymol_zip_audit.csv",
        [
            "bundle_group",
            "n_files",
            "n_pngs",
            "uncompressed_bytes",
            "compressed_bytes",
            "testzip_ok",
            "all_hashes_match",
            "all_members_crc_and_sha256_ok",
        ],
        bundle_rows,
    )

    with tempfile.TemporaryDirectory() as tmpdir:
        planted_rows = zip_core.run_planted_zip_corruptions(Path(tmpdir))
    zip_core._write_csv(
        out_data_dir / "pymol_zip_planted_corruptions.csv",
        [
            "planted_zip_id",
            "corruption_kind",
            "passed_zip_audit",
            "refused",
            "failure_reason",
        ],
        planted_rows,
    )

    return {
        "zip_path": str(zip_path),
        "zip_bytes": zip_path.stat().st_size,
        "zip_sha256": zip_digest,
        "n_files": len(member_records),
        "n_pngs": sum(1 for r in member_records.values() if r["extension"] == ".png"),
        "n_groups": len(bundle_rows),
        "groups_passed": sum(int(r["all_members_crc_and_sha256_ok"]) for r in bundle_rows),
        "planted_passed": sum(int(r["passed_zip_audit"]) for r in planted_rows),
        "planted_total": len(planted_rows),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pymol-exp-dir", type=Path, required=True)
    p.add_argument("--forensics-exp-dir", type=Path, required=True)
    p.add_argument("--input-audit-exp-dir", type=Path, required=True)
    p.add_argument("--openfe-exp-dir", type=Path, required=True)
    p.add_argument("--zip-out", type=Path, required=True)
    p.add_argument("--manifest-out", type=Path, required=True)
    p.add_argument("--sha256-out", type=Path, required=True)
    p.add_argument("--out-data-dir", type=Path, required=True)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    with tempfile.TemporaryDirectory() as tmpdir:
        staging_dir = Path(tmpdir) / "pymol_zip_staging"
        stage_pymol_zip_tree(
            staging_dir=staging_dir,
            pymol_exp_dir=args.pymol_exp_dir.resolve(),
            forensics_exp_dir=args.forensics_exp_dir.resolve(),
            input_audit_exp_dir=args.input_audit_exp_dir.resolve(),
            openfe_exp_dir=args.openfe_exp_dir.resolve(),
        )
        summary = build_and_verify_pymol_zip(
            staging_dir=staging_dir,
            zip_path=args.zip_out.resolve(),
            manifest_path=args.manifest_out.resolve(),
            sha256_path=args.sha256_out.resolve(),
            out_data_dir=args.out_data_dir.resolve(),
        )
    print(
        f"Verified {summary['zip_path']} ({summary['zip_bytes']} bytes, "
        f"{summary['n_files']} files, {summary['n_pngs']} PNGs, "
        f"groups={summary['groups_passed']}/{summary['n_groups']}, "
        f"planted_pass={summary['planted_passed']}/{summary['planted_total']}, "
        f"sha256={summary['zip_sha256']})"
    )


if __name__ == "__main__":
    main()
