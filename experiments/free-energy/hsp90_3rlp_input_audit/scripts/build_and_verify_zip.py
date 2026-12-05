#!/usr/bin/env python3
"""Build and cryptographically verify the inspection .zip archive for csbrt-gcmc-fep."""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import struct
import tempfile
from typing import Any
import zipfile
import zlib


BUNDLE_GROUPS: tuple[str, ...] = (
    "01_paper_main",
    "01_paper_ed",
    "02_slides",
    "03_free_energy_figs",
    "03_gcmc_miel_figs",
    "03_water_network_figs",
    "03_corpus_and_docs_figs",
    "03_thira_slice_figs",
    "04_receptors_and_ligands",
    "04_prepared_complexes",
    "04_configs_and_audit",
)

AUDIT_CSVS: tuple[str, ...] = (
    "ligands_audit.csv",
    "edges_audit.csv",
    "s0_seeds_audit.csv",
    "rbfe_tasks_audit.csv",
    "receptor_and_protocol_audit.csv",
    "bestpractices_runner.csv",
    "planted_failing_twins.csv",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify_bundle_group(member_rel: str) -> str:
    """Map an archived member relative POSIX path to one of the 11 bundle groups."""
    rel = member_rel.lstrip("./")
    if rel == "README.md":
        return "04_configs_and_audit"
    if rel.startswith("01_paper_figures_and_pdf/"):
        name = rel.split("/", 1)[1]
        return "01_paper_ed" if name.startswith("ED") else "01_paper_main"
    if rel.startswith("02_slide_deck_pngs_and_pptx/"):
        return "02_slides"
    if rel.startswith("03_all_experiment_figures/experiments/free-energy/"):
        return "03_free_energy_figs"
    if rel.startswith("03_all_experiment_figures/experiments/gcmc-miel/"):
        return "03_gcmc_miel_figs"
    if rel.startswith("03_all_experiment_figures/experiments/water-network/"):
        return "03_water_network_figs"
    if rel.startswith(
        (
            "03_all_experiment_figures/experiments/corpus/",
            "03_all_experiment_figures/docs/",
            "03_all_experiment_figures/ev71_gcmc_validation_data/",
        )
    ):
        return "03_corpus_and_docs_figs"
    if rel.startswith("03_all_experiment_figures/thira_hsp90_3rlp_stage1_runs_slice/"):
        return "03_thira_slice_figs"
    if rel.startswith(
        (
            "04_large_run_3rlp_inputs/receptors/",
            "04_large_run_3rlp_inputs/ligands_and_network/",
            "04_large_run_3rlp_inputs/pymol_visuals/",
        )
    ):
        return "04_receptors_and_ligands"
    if rel.startswith("04_large_run_3rlp_inputs/prepared_complexes/"):
        return "04_prepared_complexes"
    if rel.startswith(
        (
            "04_large_run_3rlp_inputs/configs_and_manifests/",
            "04_large_run_3rlp_inputs/best_practice_input_audit/",
            "04_large_run_3rlp_inputs/file_forensics_audit/",
        )
    ):
        return "04_configs_and_audit"
    raise ValueError(f"Unclassified staging bundle member path: {member_rel}")


def verify_zip_archive(
    zip_path: Path,
    expected_members: dict[str, tuple[int, str]],
) -> dict[str, Any]:
    """Read back every member from zip_path, checking ZipFile.testzip() and SHA-256."""
    if not zip_path.is_file() or zip_path.stat().st_size == 0:
        return {
            "passed_zip_audit": 0,
            "refused": 1,
            "failure_reason": "empty_or_missing_zip",
            "testzip_ok": 0,
            "members": {},
        }
    if not expected_members:
        return {
            "passed_zip_audit": 0,
            "refused": 1,
            "failure_reason": "empty_expected_members",
            "testzip_ok": 0,
            "members": {},
        }

    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            names = zf.namelist()
            if len(names) != len(set(names)):
                return {
                    "passed_zip_audit": 0,
                    "refused": 1,
                    "failure_reason": "duplicate_archive_entries",
                    "testzip_ok": 0,
                    "members": {},
                }

            bad_member = zf.testzip()
            if bad_member is not None:
                return {
                    "passed_zip_audit": 0,
                    "refused": 1,
                    "failure_reason": f"testzip_crc_error:{bad_member}",
                    "testzip_ok": 0,
                    "members": {},
                }

            archived_set = set(names)
            expected_set = set(expected_members.keys())
            missing = sorted(expected_set - archived_set)
            if missing:
                return {
                    "passed_zip_audit": 0,
                    "refused": 1,
                    "failure_reason": f"missing_member:{missing[0]}",
                    "testzip_ok": 1,
                    "members": {},
                }
            extra = sorted(archived_set - expected_set)
            if extra:
                return {
                    "passed_zip_audit": 0,
                    "refused": 1,
                    "failure_reason": f"unexpected_member:{extra[0]}",
                    "testzip_ok": 1,
                    "members": {},
                }

            member_records: dict[str, dict[str, Any]] = {}
            for name in sorted(expected_set):
                info = zf.getinfo(name)
                exp_size, exp_sha = expected_members[name]
                h = hashlib.sha256()
                actual_size = 0
                with zf.open(name, "r") as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b""):
                        actual_size += len(chunk)
                        h.update(chunk)
                actual_sha = h.hexdigest()
                if actual_size != exp_size:
                    return {
                        "passed_zip_audit": 0,
                        "refused": 1,
                        "failure_reason": f"size_mismatch:{name}",
                        "testzip_ok": 1,
                        "members": {},
                    }
                if actual_sha != exp_sha:
                    return {
                        "passed_zip_audit": 0,
                        "refused": 1,
                        "failure_reason": f"sha256_mismatch:{name}",
                        "testzip_ok": 1,
                        "members": {},
                    }
                member_records[name] = {
                    "member_path": name,
                    "bytes": actual_size,
                    "compressed_bytes": int(info.compress_size),
                    "crc32_hex": f"{info.CRC:08x}",
                    "sha256": actual_sha,
                    "extension": Path(name).suffix.lower() or "none",
                }
    except (zipfile.BadZipFile, OSError, EOFError, zlib.error, RuntimeError, ValueError) as exc:
        return {
            "passed_zip_audit": 0,
            "refused": 1,
            "failure_reason": f"zip_read_error:{type(exc).__name__}",
            "testzip_ok": 0,
            "members": {},
        }

    return {
        "passed_zip_audit": 1,
        "refused": 0,
        "failure_reason": "none",
        "testzip_ok": 1,
        "members": member_records,
    }


def sync_audit_outputs_into_staging(exp_dir: Path, staging_dir: Path) -> None:
    """Refresh hsp90_3rlp_input_audit outputs inside staging_dir before archiving."""
    dst4 = staging_dir / "04_large_run_3rlp_inputs" / "best_practice_input_audit"
    dst3 = (
        staging_dir
        / "03_all_experiment_figures"
        / "experiments"
        / "free-energy"
        / "hsp90_3rlp_input_audit"
        / "figures"
    )
    (dst4 / "data").mkdir(parents=True, exist_ok=True)
    (dst4 / "figures" / "visual_inspect").mkdir(parents=True, exist_ok=True)
    (dst3 / "visual_inspect").mkdir(parents=True, exist_ok=True)

    shutil.copy2(exp_dir / "results" / "INPUT_BEST_PRACTICE_REPORT.md", dst4 / "INPUT_BEST_PRACTICE_REPORT.md")
    if not (dst4 / "claims.json").exists() and (exp_dir / "results" / "claims.json").exists():
        shutil.copy2(exp_dir / "results" / "claims.json", dst4 / "claims.json")
    for csv_name in AUDIT_CSVS:
        shutil.copy2(exp_dir / "data" / csv_name, dst4 / "data" / csv_name)

    fig_files = (
        Path("hsp90_water_and_protein_clearance.png"),
        Path("hsp90_water_and_protein_clearance.commentary.md"),
        Path("visual_inspect/hsp90_11_ligands_2d_grid.png"),
        Path("visual_inspect/hsp90_13_edges_network.png"),
        Path("visual_inspect/hsp90_3rlp_pocket_waters_projection.png"),
    )
    for rel_fig in fig_files:
        src = exp_dir / "figures" / rel_fig
        shutil.copy2(src, dst4 / "figures" / rel_fig)
        shutil.copy2(src, dst3 / rel_fig)

    # Sync hsp90_3rlp_pymol_visuals (.pse, .pml, cutouts, and 8 ray-traced PNGs + commentaries)
    pymol_exp = exp_dir.parent / "hsp90_3rlp_pymol_visuals"
    if pymol_exp.is_dir():
        dst_pymol = staging_dir / "04_large_run_3rlp_inputs" / "pymol_visuals"
        dst_pymol_figs3 = (
            staging_dir
            / "03_all_experiment_figures"
            / "experiments"
            / "free-energy"
            / "hsp90_3rlp_pymol_visuals"
            / "figures"
        )
        (dst_pymol / "pymol").mkdir(parents=True, exist_ok=True)
        (dst_pymol / "structures_cutout").mkdir(parents=True, exist_ok=True)
        (dst_pymol / "figures").mkdir(parents=True, exist_ok=True)
        dst_pymol_figs3.mkdir(parents=True, exist_ok=True)
        for p in sorted((pymol_exp / "pymol").glob("*")):
            if p.is_file() and p.suffix in {".pse", ".pml"}:
                shutil.copy2(p, dst_pymol / "pymol" / p.name)
        for p in sorted((pymol_exp / "structures_cutout").glob("*")):
            if p.is_file() and p.suffix in {".pdb", ".sdf"}:
                shutil.copy2(p, dst_pymol / "structures_cutout" / p.name)
        for p in sorted((pymol_exp / "figures").glob("pymol_*")):
            if p.is_file():
                shutil.copy2(p, dst_pymol / "figures" / p.name)
                shutil.copy2(p, dst_pymol_figs3 / p.name)

    # Sync hsp90_3rlp_file_forensics (FILE_FORENSICS_REPORT.md, CSVs, and clash scatter figure)
    forensics_exp = exp_dir.parent / "hsp90_3rlp_file_forensics"
    if forensics_exp.is_dir():
        dst_for = staging_dir / "04_large_run_3rlp_inputs" / "file_forensics_audit"
        dst_for_figs3 = (
            staging_dir
            / "03_all_experiment_figures"
            / "experiments"
            / "free-energy"
            / "hsp90_3rlp_file_forensics"
            / "figures"
        )
        (dst_for / "data").mkdir(parents=True, exist_ok=True)
        (dst_for / "figures").mkdir(parents=True, exist_ok=True)
        dst_for_figs3.mkdir(parents=True, exist_ok=True)
        rep = forensics_exp / "results" / "FILE_FORENSICS_REPORT.md"
        if rep.is_file():
            shutil.copy2(rep, dst_for / "FILE_FORENSICS_REPORT.md")
        claims_f = forensics_exp / "results" / "claims.json"
        if claims_f.is_file():
            shutil.copy2(claims_f, dst_for / "claims.json")
        for p in sorted((forensics_exp / "data").glob("*.csv")):
            shutil.copy2(p, dst_for / "data" / p.name)
        for p in sorted((forensics_exp / "figures").glob("water_clash_by_ligand_and_water*")):
            if p.is_file():
                shutil.copy2(p, dst_for / "figures" / p.name)
                shutil.copy2(p, dst_for_figs3 / p.name)

    # Refresh folder counts inside top-level README.md if present
    readme_path = staging_dir / "README.md"
    if readme_path.is_file():
        def _counts(sub: str) -> tuple[int, int]:
            p = staging_dir / sub
            if not p.is_dir():
                return (0, 0)
            all_f = [x for x in p.rglob("*") if x.is_file()]
            return (len(all_f), sum(1 for x in all_f if x.suffix.lower() == ".png"))

        c1_f, c1_p = _counts("01_paper_figures_and_pdf")
        c2_f, c2_p = _counts("02_slide_deck_pngs_and_pptx")
        c3_f, c3_p = _counts("03_all_experiment_figures")
        c4_f, c4_p = _counts("04_large_run_3rlp_inputs")
        lines = readme_path.read_text(encoding="utf-8").splitlines()
        new_lines: list[str] = []
        for ln in lines:
            if ln.startswith("| `01_paper_figures_and_pdf` |"):
                parts = ln.split("|")
                parts[2] = f" {c1_f} "
                parts[3] = f" {c1_p} "
                ln = "|".join(parts)
            elif ln.startswith("| `02_slide_deck_pngs_and_pptx` |"):
                parts = ln.split("|")
                parts[2] = f" {c2_f} "
                parts[3] = f" {c2_p} "
                ln = "|".join(parts)
            elif ln.startswith("| `03_all_experiment_figures` |"):
                parts = ln.split("|")
                parts[2] = f" {c3_f} "
                parts[3] = f" {c3_p} "
                ln = "|".join(parts)
            elif ln.startswith("| `04_large_run_3rlp_inputs` |"):
                parts = ln.split("|")
                parts[2] = f" {c4_f} "
                parts[3] = f" {c4_p} "
                ln = "|".join(parts)
            new_lines.append(ln)
        readme_path.write_text("\n".join(new_lines) + "\n", encoding="utf-8")


def build_zip_from_staging(staging_dir: Path, zip_path: Path) -> dict[str, tuple[int, str]]:
    """Build deterministic deflate zip from staging_dir and return expected (size, sha256) map."""
    files = sorted(p for p in staging_dir.rglob("*") if p.is_file())
    if not files:
        raise RuntimeError(f"Staging directory contains no files: {staging_dir}")

    expected_members: dict[str, tuple[int, str]] = {}
    grouped_counts: dict[str, int] = {g: 0 for g in BUNDLE_GROUPS}
    for path in files:
        rel = path.relative_to(staging_dir).as_posix()
        grp = classify_bundle_group(rel)
        grouped_counts[grp] += 1
        expected_members[rel] = (path.stat().st_size, sha256_file(path))

    missing_groups = [g for g, cnt in grouped_counts.items() if cnt == 0]
    if missing_groups:
        raise RuntimeError(f"Empty bundle group(s) in staging_dir: {missing_groups}")

    zip_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_zip = zip_path.with_suffix(".zip.tmp")
    with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for path in files:
            rel = path.relative_to(staging_dir).as_posix()
            zf.write(path, arcname=rel)
    tmp_zip.replace(zip_path)
    return expected_members


def run_planted_zip_corruptions(work_dir: Path) -> list[dict[str, Any]]:
    """Create and evaluate 8 synthetic corrupted zip archives against verify_zip_archive."""
    src_dir = work_dir / "src"
    src_dir.mkdir(parents=True, exist_ok=True)
    alpha_text = "".join(f"hsp90_3rlp_line_{i:03d}_crc_payload_check\n" for i in range(40)).encode("utf-8")
    beta_bytes = b"\x00\x01\x02\x03\x04\x05\x06\x07" * 32
    gamma_text = b'{"status":"clean","n_ligands":11}\n'

    ref_files = {
        "alpha.txt": alpha_text,
        "beta.bin": beta_bytes,
        "gamma.json": gamma_text,
    }
    expected: dict[str, tuple[int, str]] = {}
    for name, payload in ref_files.items():
        (src_dir / name).write_bytes(payload)
        expected[name] = (len(payload), sha256_bytes(payload))

    good_zip = work_dir / "good.zip"
    with zipfile.ZipFile(good_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name in sorted(ref_files):
            zf.write(src_dir / name, arcname=name)

    good_verdict = verify_zip_archive(good_zip, expected)
    if good_verdict["passed_zip_audit"] != 1:
        raise RuntimeError(f"Clean planted reference zip failed: {good_verdict}")

    good_bytes = good_zip.read_bytes()
    with zipfile.ZipFile(good_zip, "r") as zf:
        alpha_info = zf.getinfo("alpha.txt")
        alpha_crc_le = struct.pack("<I", alpha_info.CRC)

    rows: list[dict[str, Any]] = []

    def _record(planted_id: str, kind: str, zpath: Path) -> None:
        res = verify_zip_archive(zpath, expected)
        rows.append(
            {
                "planted_zip_id": planted_id,
                "corruption_kind": kind,
                "passed_zip_audit": int(res["passed_zip_audit"]),
                "refused": int(res["refused"]),
                "failure_reason": str(res["failure_reason"]),
            }
        )

    # 1. Truncated EOF
    zp01 = work_dir / "zp01_truncated.zip"
    zp01.write_bytes(good_bytes[:-24])
    _record("zp01_truncated_eof", "truncated_eof_24_bytes", zp01)

    # 2. Bit-flipped compressed payload inside alpha.txt
    zp02 = work_dir / "zp02_bitflip.zip"
    arr2 = bytearray(good_bytes)
    sig_idx = arr2.find(b"alpha.txt")
    if sig_idx < 0:
        raise RuntimeError("Could not locate alpha.txt header in planted zip")
    flip_pos = sig_idx + len(b"alpha.txt") + 12
    arr2[flip_pos] ^= 0xFF
    zp02.write_bytes(bytes(arr2))
    _record("zp02_bit_flipped_payload", "bit_flip_compressed_stream", zp02)

    # 3. Corrupted CRC-32 header bytes
    zp03 = work_dir / "zp03_bad_crc.zip"
    bad_crc_le = struct.pack("<I", alpha_info.CRC ^ 0x00000001)
    replaced = good_bytes.replace(alpha_crc_le, bad_crc_le)
    if replaced == good_bytes:
        raise RuntimeError("Could not patch CRC-32 bytes in planted zip")
    zp03.write_bytes(replaced)
    _record("zp03_corrupted_crc_header", "altered_crc32_header", zp03)

    # 4. Valid zip with altered member content against manifest SHA-256 (same byte size)
    zp04 = work_dir / "zp04_stale_sha256.zip"
    with zipfile.ZipFile(zp04, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("alpha.txt", alpha_text)
        zf.writestr("beta.bin", beta_bytes)
        zf.writestr("gamma.json", gamma_text.replace(b"clean", b"dirty"))
    _record("zp04_stale_manifest_sha256", "valid_crc_wrong_sha256_same_size", zp04)

    # 5. Missing expected member
    zp05 = work_dir / "zp05_missing.zip"
    with zipfile.ZipFile(zp05, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("alpha.txt", alpha_text)
        zf.writestr("beta.bin", beta_bytes)
    _record("zp05_missing_expected_member", "missing_gamma_json", zp05)

    # 6. Unexpected extra member
    zp06 = work_dir / "zp06_extra.zip"
    with zipfile.ZipFile(zp06, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("alpha.txt", alpha_text)
        zf.writestr("beta.bin", beta_bytes)
        zf.writestr("gamma.json", gamma_text)
        zf.writestr("unexpected_extra.txt", b"extra\n")
    _record("zp06_unexpected_extra_member", "extra_unmanifested_member", zp06)

    # 7. Zero-byte empty archive
    zp07 = work_dir / "zp07_empty.zip"
    zp07.write_bytes(b"")
    _record("zp07_zero_byte_empty_zip", "zero_byte_file", zp07)

    # 8. Truncated member content re-zipped with valid CRC (size + sha256 mismatch)
    zp08 = work_dir / "zp08_size_mismatch.zip"
    with zipfile.ZipFile(zp08, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("alpha.txt", alpha_text[:64])
        zf.writestr("beta.bin", beta_bytes)
        zf.writestr("gamma.json", gamma_text)
    _record("zp08_size_mismatch_member", "truncated_member_valid_crc", zp08)

    return rows


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def build_and_verify_inspection_bundle(
    staging_dir: Path,
    zip_path: Path,
    manifest_path: Path,
    sha256_path: Path,
    out_data_dir: Path,
    exp_dir: Path | None = None,
) -> dict[str, Any]:
    """Build inspection zip, verify every member on readback, and write audit CSVs."""
    if exp_dir is not None:
        sync_audit_outputs_into_staging(exp_dir, staging_dir)

    expected_members = build_zip_from_staging(staging_dir, zip_path)
    verdict = verify_zip_archive(zip_path, expected_members)
    if verdict["passed_zip_audit"] != 1:
        raise RuntimeError(f"Built inspection zip failed verification: {verdict['failure_reason']}")

    member_records = verdict["members"]

    # Write MANIFEST.tsv sorted by member_path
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
                    "bundle_group": classify_bundle_group(name),
                    "bytes": rec["bytes"],
                    "compressed_bytes": rec["compressed_bytes"],
                    "crc32_hex": rec["crc32_hex"],
                    "sha256": rec["sha256"],
                    "extension": rec["extension"],
                }
            )

    # Write .sha256 digest file for the .zip archive itself
    zip_digest = sha256_file(zip_path)
    sha256_path.write_text(f"{zip_digest}  {zip_path.name}\n", encoding="utf-8")

    # Aggregate into 11 bundle_group rows for zip_bundle_audit.csv
    group_buckets: dict[str, list[dict[str, Any]]] = {g: [] for g in BUNDLE_GROUPS}
    for name, rec in member_records.items():
        group_buckets[classify_bundle_group(name)].append(rec)

    bundle_rows: list[dict[str, Any]] = []
    for grp in BUNDLE_GROUPS:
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

    _write_csv(
        out_data_dir / "zip_bundle_audit.csv",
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
        planted_rows = run_planted_zip_corruptions(Path(tmpdir))
    _write_csv(
        out_data_dir / "zip_planted_corruptions.csv",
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
    p.add_argument("--staging-dir", type=Path, required=True)
    p.add_argument("--zip-out", type=Path, required=True)
    p.add_argument("--manifest-out", type=Path, required=True)
    p.add_argument("--sha256-out", type=Path, required=True)
    p.add_argument("--out-data-dir", type=Path, required=True)
    p.add_argument("--exp-dir", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    summary = build_and_verify_inspection_bundle(
        staging_dir=args.staging_dir.resolve(),
        zip_path=args.zip_out.resolve(),
        manifest_path=args.manifest_out.resolve(),
        sha256_path=args.sha256_out.resolve(),
        out_data_dir=args.out_data_dir.resolve(),
        exp_dir=args.exp_dir.resolve() if args.exp_dir is not None else None,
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
