"""Two-sided tests for csbrt_workflow_adoption validation and figure generation."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys

import pytest

EXPERIMENT_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXPERIMENT_DIR / "scripts"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
WATER_SET = Path(
    "/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/"
    "industry_benchmarks/input_structures/prepared_structures/water_set"
)

for path in (SCRIPTS_DIR, CSBRT_SRC):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import validate_waterset as vw  # noqa: E402


def test_validate_one_target_known_good_and_broken_charge(tmp_path: Path):
    row, edges = vw.validate_one_target(
        "brd4", WATER_SET / "brd4", 0, allow_ring_breaking=True
    )
    assert row["target_ok"] == 1
    assert row["crystal_water_exact_match"] == 1
    assert row["n_waters_dry"] == 0
    assert row["n_waters_retained"] == row["n_waters_deposited_pdb"] == 130
    assert len(edges) == 8

    # Two-sided negative fixtures:
    # (a) Corrupt partial charge sum on mol0 so formal/partial charge conservation fails.
    bad_target = tmp_path / "brd4_bad_charge"
    bad_target.mkdir()
    for fname in ("protein.pdb", "ligands.sdf"):
        (bad_target / fname).symlink_to(WATER_SET / "brd4" / fname)
    text = (WATER_SET / "brd4" / "ligand_network.graphml").read_text()
    corrupted = text.replace('"PartialCharge": 0.11222169565217391', '"PartialCharge": 1.1122216956521739', 1)
    assert corrupted != text
    (bad_target / "ligand_network.graphml").write_text(corrupted)

    bad_row, _ = vw.validate_one_target(
        "brd4_bad_charge", bad_target, 0, allow_ring_breaking=True
    )
    assert bad_row["all_ligands_charge_conserved"] == 0
    assert bad_row["target_ok"] == 0

    # (b) Disconnect the perturbation graph so graph_connected fails.
    disc_target = tmp_path / "brd4_disconnected"
    disc_target.mkdir()
    for fname in ("protein.pdb", "ligands.sdf"):
        (disc_target / fname).symlink_to(WATER_SET / "brd4" / fname)
    import re
    disc_text = re.sub(r'<edge [^>]*>.*?</edge>', '', text, flags=re.DOTALL)
    (disc_target / "ligand_network.graphml").write_text(disc_text)
    disc_row, _ = vw.validate_one_target(
        "brd4_disconnected", disc_target, 0, allow_ring_breaking=True
    )
    assert disc_row["graph_connected"] == 0
    assert disc_row["target_ok"] == 0


def test_ring_breaking_required_for_target_ok():
    row_no_rb, _ = vw.validate_one_target(
        "brd4", WATER_SET / "brd4", 0, allow_ring_breaking=False
    )
    assert row_no_rb["graph_connected"] == 0
    assert row_no_rb["target_ok"] == 0


def test_run_validation_writes_tables_and_figure(tmp_path: Path):
    out_dir = tmp_path / "data"
    fig_path = tmp_path / "figures" / "waterset_readiness.png"
    rows, edges = vw.run_validation(
        WATER_SET,
        CSBRT_SRC,
        out_dir,
        fig_path,
        allow_ring_breaking=True,
        targets=["brd4", "urokinase"],
    )
    assert len(rows) == 2
    assert len(edges) == 12
    assert (out_dir / "targets.csv").is_file()
    assert (out_dir / "edges.csv").is_file()
    assert fig_path.is_file()
    assert fig_path.with_suffix(".commentary.md").is_file()
    with (out_dir / "targets.csv").open() as handle:
        csv_rows = list(csv.DictReader(handle))
    assert len(csv_rows) == 2
    assert all(r["n_waters_dry"] == "0" for r in csv_rows)
