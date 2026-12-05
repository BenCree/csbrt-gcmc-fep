"""Two-sided tests for EV-A71 and CRY1 GCMC hydration consistency builder."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import build_ev71_gcmc_consistency as mod  # noqa: E402


def _write_delim(path: Path, fieldnames: list[str], rows: list[dict], delimiter: str = ",") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=delimiter)
        w.writeheader()
        w.writerows(rows)


def _make_synthetic_inputs(root: Path, bad_occupancy: float | None = None, drop_cry1_thr: bool = False) -> tuple[Path, Path]:
    ev_root = root / "ev71"
    rep_dir = ev_root / "report"
    avg_dir = ev_root / "replicate_average_report"
    cry_root = root / "cry1"

    ligands = ["ligA", "ligB"]
    sites = ["HS001", "HS002", "HS003", "HS004"]
    reps = [1, 2, 3, 4]

    # ligA: identical ordering across all 4 reps -> split_half_spearman == 1.0, median_within_ligand_spearman == 1.0
    # ligB: reps 1-2 have increasing occupancy, reps 3-4 have reversed ordering -> split_half_spearman == -1.0
    occ_profiles = {
        ("ligA", 1): [0.9, 0.7, 0.4, 0.1],
        ("ligA", 2): [0.9, 0.7, 0.4, 0.1],
        ("ligA", 3): [0.9, 0.7, 0.4, 0.1],
        ("ligA", 4): [0.9, 0.7, 0.4, 0.1],
        ("ligB", 1): [0.1, 0.3, 0.6, 0.8],
        ("ligB", 2): [0.1, 0.3, 0.6, 0.8],
        ("ligB", 3): [0.8, 0.6, 0.3, 0.1],
        ("ligB", 4): [0.8, 0.6, 0.3, 0.1],
    }
    if bad_occupancy is not None:
        occ_profiles[("ligA", 1)][0] = bad_occupancy

    raw_rows = []
    for lig in ligands:
        for rep in reps:
            for s_idx, site in enumerate(sites):
                raw_rows.append(
                    {
                        "ligand": lig,
                        "replicate": rep,
                        "site_id": site,
                        "occupancy": occ_profiles[(lig, rep)][s_idx],
                    }
                )
    _write_delim(rep_dir / "all_run_site_metrics.csv", ["ligand", "replicate", "site_id", "occupancy"], raw_rows)

    lsr_rows = []
    for lig in ligands:
        for s_idx, site in enumerate(sites):
            mean_occ = sum(occ_profiles[(lig, r)][s_idx] for r in reps) / len(reps)
            lsr_rows.append({"ligand": lig, "site_id": site, "mean_occupancy": mean_occ})
    _write_delim(rep_dir / "ligand_site_replica_summary.csv", ["ligand", "site_id", "mean_occupancy"], lsr_rows)

    pair_rows = []
    for lig in ligands:
        for i in range(len(reps)):
            for j in range(i + 1, len(reps)):
                rho = mod._spearman(occ_profiles[(lig, reps[i])], occ_profiles[(lig, reps[j])])
                pair_rows.append({"ligand": lig, "replicate_1": reps[i], "replicate_2": reps[j], "spearman": rho, "pearson": rho})
    _write_delim(rep_dir / "within_ligand_replica_pairs.csv", ["ligand", "replicate_1", "replicate_2", "spearman", "pearson"], pair_rows)

    lig_stat_rows = []
    range_rows = []
    for idx, lig in enumerate(ligands):
        mean_tot = sum(sum(occ_profiles[(lig, r)]) for r in reps) / len(reps)
        lig_stat_rows.append(
            {
                "ligand": lig,
                "mean_total_site_occupancy": mean_tot,
                "mean_sphere_waters": 50.0 + idx,
                "experimental_pKD": 6.0 + idx,
            }
        )
        range_rows.append({"ligand": lig, "median_replica_range": 0.1 * idx})
    _write_delim(
        rep_dir / "ligand_statistics.csv",
        ["ligand", "mean_total_site_occupancy", "mean_sphere_waters", "experimental_pKD"],
        lig_stat_rows,
    )
    _write_delim(avg_dir / "ligand_replica_range_summary.csv", ["ligand", "median_replica_range"], range_rows)

    site_stat_rows = []
    for s_idx, site in enumerate(sites):
        all_vals = [occ_profiles[(lig, r)][s_idx] for lig in ligands for r in reps]
        site_stat_rows.append(
            {
                "site_id": site,
                "mean_occupancy": sum(all_vals) / len(all_vals),
                "catalog_fraction": 0.8 - 0.1 * s_idx,
                "icc_1_1": 0.1 * s_idx,
                "ligand_mean_range": 0.2,
                "mean_ligand_overlap_fraction": 0.05 * s_idx,
                "mean_water_bridge_fraction": 0.01,
                "ligand_sensitive": "True" if s_idx == 3 else "False",
                "overlaps_another_assignment_sphere": "False",
            }
        )
    _write_delim(
        rep_dir / "site_statistics.csv",
        [
            "site_id",
            "mean_occupancy",
            "catalog_fraction",
            "icc_1_1",
            "ligand_mean_range",
            "mean_ligand_overlap_fraction",
            "mean_water_bridge_fraction",
            "ligand_sensitive",
            "overlaps_another_assignment_sphere",
        ],
        site_stat_rows,
    )

    loo_rows = []
    audit_rows = []
    for lig in ligands:
        for rep in reps:
            loo_rows.append({"ligand": lig, "replicate": rep, "correct": "True" if lig == "ligA" else "False"})
            audit_rows.append(
                {
                    "ligand": lig,
                    "replicate": rep,
                    "status": "passed",
                    "final_zero_ghosts": 0,
                    "solute_hashes_identical": "True",
                }
            )
    _write_delim(rep_dir / "leave_one_replica_out.csv", ["ligand", "replicate", "correct"], loo_rows)
    _write_delim(
        rep_dir / "protocol_audit.csv",
        ["ligand", "replicate", "status", "final_zero_ghosts", "solute_hashes_identical"],
        audit_rows,
    )

    nb_rows = [
        {
            "neighborhood_id": "NG01",
            "mean_occupancy_across_ligands": 0.6,
            "between_ligand_mean_range": 0.3,
            "median_within_ligand_replica_range": 0.15,
            "between_range_over_median_within_range": 2.0,
            "icc_1_1": 0.45,
            "informative_ligand_difference": "True",
        }
    ]
    _write_delim(
        avg_dir / "neighborhood_between_ligand_vs_replica_noise.csv",
        [
            "neighborhood_id",
            "mean_occupancy_across_ligands",
            "between_ligand_mean_range",
            "median_within_ligand_replica_range",
            "between_range_over_median_within_range",
            "icc_1_1",
            "informative_ligand_difference",
        ],
        nb_rows,
    )

    # Synthetic CRY1 nb04 outputs
    cry_rep_rows = []
    for engine, rep in [("GRAND", "GRAND-rep1"), ("GRAND", "GRAND-rep2"), ("LOCH", "LOCH-rep1"), ("LOCH", "LOCH-rep2")]:
        cry_rep_rows.append(
            {
                "replica": rep,
                "engine": engine,
                "threshold_A": "1.0",
                "matched": 7,
                "crystal_waters": 9,
                "clusters_in_sphere": 271,
                "recall": f"{7 / 9:.4f}",
                "precision": f"{7 / 271:.4f}",
                "f1": f"{2 * 7 / 280:.4f}",
            }
        )
        if not drop_cry1_thr:
            cry_rep_rows.append(
                {
                    "replica": rep,
                    "engine": engine,
                    "threshold_A": "1.5",
                    "matched": 9,
                    "crystal_waters": 9,
                    "clusters_in_sphere": 271,
                    "recall": f"{9 / 9:.4f}",
                    "precision": f"{9 / 271:.4f}",
                    "f1": f"{2 * 9 / 280:.4f}",
                }
            )
    _write_delim(
        cry_root / "replica_metrics.csv",
        ["replica", "engine", "threshold_A", "matched", "crystal_waters", "clusters_in_sphere", "recall", "precision", "f1"],
        cry_rep_rows,
        delimiter=";",
    )

    cry_cs_rows = [
        {"engine": "GRAND", "min_replicas": 2, "site": "CS001", "n_members": 4, "n_replicas": 2, "mean_occupancy": 0.45, "max_occupancy": 0.70},
        {"engine": "GRAND", "min_replicas": 6, "site": "CS001", "n_members": 6, "n_replicas": 6, "mean_occupancy": 0.60, "max_occupancy": 0.80},
        {"engine": "LOCH", "min_replicas": 2, "site": "CS001", "n_members": 3, "n_replicas": 2, "mean_occupancy": 0.48, "max_occupancy": 0.75},
    ]
    _write_delim(
        cry_root / "common_sites.csv",
        ["engine", "min_replicas", "site", "n_members", "n_replicas", "mean_occupancy", "max_occupancy"],
        cry_cs_rows,
        delimiter=";",
    )

    return ev_root, cry_root


def test_known_good_synthetic_roundtrip(tmp_path: Path) -> None:
    """Known-good synthetic inputs produce exact expected EV-A71 and CRY1 summaries and figure."""
    ev_root, cry_root = _make_synthetic_inputs(tmp_path)
    out_dir = tmp_path / "exp" / "data"
    summary = mod.run_build(ev71_root=ev_root, cry1_root=cry_root, out_dir=out_dir, seed=123)

    assert summary == {
        "ev71_run_rows": 8,
        "ev71_ligand_rows": 2,
        "ev71_site_rows": 4,
        "ev71_neighborhood_rows": 1,
        "cry1_replica_rows": 4,
        "cry1_common_site_rows": 2,
    }
    assert (tmp_path / "exp" / "figures" / "ev71_site_reproducibility.png").is_file()
    assert (tmp_path / "exp" / "figures" / "ev71_site_reproducibility.commentary.md").is_file()

    with open(out_dir / "ev71_ligand_summary.csv", encoding="utf-8") as fh:
        lig_rows = {r["ligand"]: r for r in csv.DictReader(fh)}
    assert float(lig_rows["ligA"]["split_half_spearman"]) == pytest.approx(1.0)
    assert float(lig_rows["ligB"]["split_half_spearman"]) == pytest.approx(-1.0)
    assert float(lig_rows["ligA"]["recomputed_mean_total_occupancy"]) == pytest.approx(
        float(lig_rows["ligA"]["reported_mean_total_occupancy"])
    )
    assert float(lig_rows["ligA"]["loo_accuracy"]) == pytest.approx(1.0)
    assert float(lig_rows["ligB"]["loo_accuracy"]) == pytest.approx(0.0)

    with open(out_dir / "ev71_site_summary.csv", encoding="utf-8") as fh:
        site_rows = list(csv.DictReader(fh))
    assert all(float(r["recomputed_ligand_mean_max_diff"]) == pytest.approx(0.0) for r in site_rows)

    with open(out_dir / "cry1_common_sites.csv", encoding="utf-8") as fh:
        cs_rows = list(csv.DictReader(fh))
    assert len(cs_rows) == 2
    assert {r["site_uid"] for r in cs_rows} == {"GRAND_min2_CS001", "LOCH_min2_CS001"}


def test_known_bad_inputs_fail_loudly(tmp_path: Path) -> None:
    """Out-of-range occupancy, missing CRY1 threshold, and missing files must raise errors."""
    ev_bad, cry_ok = _make_synthetic_inputs(tmp_path / "bad_occ", bad_occupancy=1.25)
    with pytest.raises(ValueError, match="Occupancy out of"):
        mod.run_build(ev71_root=ev_bad, cry1_root=cry_ok, out_dir=tmp_path / "out1" / "data")

    ev_ok, cry_bad = _make_synthetic_inputs(tmp_path / "bad_thr", drop_cry1_thr=True)
    with pytest.raises(ValueError, match="missing required 1.0 A or 1.5 A"):
        mod.run_build(ev71_root=ev_ok, cry1_root=cry_bad, out_dir=tmp_path / "out2" / "data")

    with pytest.raises(FileNotFoundError):
        mod.run_build(ev71_root=tmp_path / "missing", cry1_root=cry_ok, out_dir=tmp_path / "out3" / "data")
