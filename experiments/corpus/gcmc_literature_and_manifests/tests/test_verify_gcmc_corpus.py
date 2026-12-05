"""Two-sided unit tests for verify_gcmc_corpus and context.pending.toml registration."""

from __future__ import annotations

import hashlib
import json
import sys
import tomllib
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXP_DIR / "scripts"))

import verify_gcmc_corpus as vgc  # noqa: E402


def test_literature_row_clean_and_corrupted(tmp_path: Path) -> None:
    doc = tmp_path / "paper.pdf"
    payload = b"%PDF-1.4\nsynthetic test payload\n"
    doc.write_bytes(payload)
    digest = hashlib.sha256(payload).hexdigest()

    clean_row = {
        "doc_id": "test_paper",
        "kind": "pdf",
        "abs_path": str(doc),
        "bytes": str(len(payload)),
        "sha256": digest,
    }
    ok_res = vgc.verify_literature_row(clean_row, 0.25)
    assert ok_res["doc_ok"] == 1
    assert ok_res["bytes_match"] == 1
    assert ok_res["sha256_match"] == 1

    bad_sha = dict(clean_row, sha256=("0" if digest[0] != "0" else "1") + digest[1:])
    assert vgc.verify_literature_row(bad_sha, 0.25)["doc_ok"] == 0

    bad_bytes = dict(clean_row, bytes=str(len(payload) + 1))
    assert vgc.verify_literature_row(bad_bytes, 0.25)["doc_ok"] == 0

    missing = dict(clean_row, abs_path=str(tmp_path / "missing.pdf"))
    assert vgc.verify_literature_row(missing, 0.25)["doc_ok"] == 0


def test_bibtex_parser_clean_and_corrupted() -> None:
    clean_bib = (
        "@article{ross2017replica,\n"
        "  title = {Replica-exchange and standard state},\n"
        "  author = {Ross, Gregory A.},\n"
        "  journal = {JCTC},\n"
        "  year = {2017},\n"
        "  doi = {10.1021/acs.jctc.7b00738}\n"
        "}\n"
    )
    clean_rows = vgc.parse_and_verify_bibtex(clean_bib)
    assert len(clean_rows) == 1
    assert clean_rows[0]["entry_ok"] == 1

    no_id_bib = (
        "@article{noid2026,\n"
        "  title = {Missing DOI},\n"
        "  author = {Author, A.},\n"
        "  year = {2026}\n"
        "}\n"
    )
    assert vgc.parse_and_verify_bibtex(no_id_bib)[0]["entry_ok"] == 0

    unbalanced = "@article{bad,\n  title = {X},\n  author = {A},\n  year = {2026},\n  doi = {10/1\n"
    assert vgc.parse_and_verify_bibtex(unbalanced)[0]["braces_balanced"] == 0


def test_env_pair_clean_and_corrupted(tmp_path: Path) -> None:
    yml = tmp_path / "gcmc.yml"
    yml.write_text("name: gcmc\ndependencies:\n  - python=3.12\n", encoding="utf-8")
    exp = tmp_path / "gcmc.explicit.txt"
    exp.write_text(
        "# comment\n@EXPLICIT\n"
        "https://conda.anaconda.org/conda-forge/noarch/tzdata-2025c-hc9c84f9_1.conda#ad659d0a2b3e47e38d829aa8cad2d610\n",
        encoding="utf-8",
    )
    assert vgc.verify_env_pair("gcmc", yml, exp)["env_ok"] == 1
    assert vgc.verify_env_pair("other", yml, exp)["env_ok"] == 0

    bad_exp = tmp_path / "bad.explicit.txt"
    bad_exp.write_text("@EXPLICIT\nhttps://example.org/pkg.conda#notamd5\n", encoding="utf-8")
    assert vgc.verify_env_pair("gcmc", yml, bad_exp)["env_ok"] == 0


def test_shared_dataset_and_checksum_manifest(tmp_path: Path) -> None:
    ds_dir = tmp_path / "ds"
    ds_dir.mkdir()
    (ds_dir / "data.pdb").write_text("ATOM\n", encoding="utf-8")
    manifest = ds_dir / "MANIFEST.sha256"
    manifest.write_text(f"# header\n{'a'*64}  ./data.pdb\n", encoding="utf-8")
    own_sha = vgc.sha256_file(manifest)

    row_ok = {
        "dataset_id": "toy",
        "abs_path": str(ds_dir),
        "file_count": "1",
        "total_bytes": "5",
        "manifest_sha256_path": str(manifest),
        "manifest_own_sha256": own_sha,
    }
    assert vgc.verify_shared_dataset_row(row_ok)["dataset_ok"] == 1

    row_bad = dict(row_ok, manifest_own_sha256="b" * 64)
    assert vgc.verify_shared_dataset_row(row_bad)["dataset_ok"] == 0

    tsv = tmp_path / "sample.sha256.tsv"
    tsv.write_text(
        "path\tbytes\tsha256\thost\ttimestamp\thash_kind\n"
        f"a.pdb\t10\t{'c'*64}\tthira\t2026-12-05T00:00:00Z\tsha256\n"
        "b.dcd\t20\t-\tthira\t2026-12-05T00:00:00Z\tsize_mtime_only\n",
        encoding="utf-8",
    )
    summary_ok = {
        "total_files": "2",
        "sha256_files": "1",
        "size_mtime_only_files": "1",
        "total_bytes": "30",
    }
    assert vgc.verify_checksum_manifest("sample", tsv, summary_ok)["manifest_ok"] == 1
    summary_bad = dict(summary_ok, total_bytes="31")
    assert vgc.verify_checksum_manifest("sample", tsv, summary_bad)["manifest_ok"] == 0


def test_research_atom_clean_and_corrupted() -> None:
    seen: set[str] = set()
    clean = json.dumps(
        {
            "id": "A001",
            "claim": "Valid statement.",
            "kind": "measured",
            "source": "NOT CITED",
            "evidence": "Valid evidence.",
            "locator": "docs/research/README.md:1",
            "evidence_check": "verbatim",
            "source_cited": False,
        }
    )
    res = vgc.verify_research_atom(clean, seen, 1)
    assert res["atom_ok"] == 1
    assert res["has_evidence"] == 1

    dup_res = vgc.verify_research_atom(clean, seen, 2)
    assert dup_res["atom_ok"] == 0

    bad_json = vgc.verify_research_atom("{broken json", seen, 3)
    assert bad_json["atom_ok"] == 0


def test_context_pending_toml_registers_cc01_to_cc10() -> None:
    pending_path = EXP_DIR / "context.pending.toml"
    doc = tomllib.loads(pending_path.read_text(encoding="utf-8"))
    rels = doc.get("relationships", [])
    assert len(rels) == 10
    prefixes = [r["id"].split("_", 1)[0] for r in rels]
    assert prefixes == [f"CC{i:02d}" for i in range(1, 11)]
    for r in rels:
        assert "PENDING" in r["evidence"]["source"]
        assert r["resampling_unit"]
