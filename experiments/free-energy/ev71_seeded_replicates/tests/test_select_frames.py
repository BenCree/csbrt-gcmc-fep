"""Frame selection: the ranking, the water comparison, the quarantine and the
seeds, on a synthetic density series whose answers are known."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import select_frames as sf  # noqa: E402

SITES = ["HS001", "HS002", "HS003", "HS004"]


def make_rep(lig_dir, rep, occupancy, final, seed, ghosts=0):
    prod = lig_dir / rep / "production"
    sites = lig_dir / rep / "common_site_analysis"
    prod.mkdir(parents=True)
    sites.mkdir(parents=True)
    name = f"ev71_2a_{lig_dir.name}"
    (prod / "production.complete.json").write_text(json.dumps({
        "status": "completed", "handoff": {"zero_interaction_waters": ghosts},
        "signature": {"seed": seed},
        "output_sha256": {f"{name}-production-final.rst7": f"{rep}{seed}".ljust(64, "0"),
                          f"{name}-production-final.prmtop": "p" * 64}}))
    with (sites / f"{name}-site-metrics.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["site_id", "occupancy"])
        writer.writerows(zip(SITES, occupancy))
    occupied = np.zeros((5, len(SITES)), dtype=bool)
    occupied[-1] = final
    np.savez_compressed(sites / f"{name}-frame-site-series.npz",
                        site_ids=np.asarray(SITES), occupied=occupied)


def make_raw(tmp_path, bad_ligand=False):
    raw = tmp_path / "raw"
    # Ligand A: rep3 is the medoid (occupancy equal to the mean), then rep2, rep4.
    occ = {"rep1": [1.0, 0.0, 0.0, 0.0], "rep2": [0.6, 0.4, 0.5, 0.5],
           "rep3": [0.5, 0.5, 0.5, 0.5], "rep4": [0.4, 0.6, 0.5, 0.5],
           "rep5": [0.0, 1.0, 1.0, 1.0], "rep6": [0.5, 0.5, 0.5, 0.5]}
    finals = {"rep1": [1, 0, 0, 0], "rep2": [1, 1, 0, 0], "rep3": [1, 1, 1, 1],
              "rep4": [1, 1, 1, 0], "rep5": [0, 0, 0, 0], "rep6": [1, 1, 1, 1]}
    for i, rep in enumerate(occ):
        ghosts = 2 if rep == "rep6" else 0  # rep6 would tie rep3; it is invalid
        make_rep(raw / "density" / "xA", rep, occ[rep], finals[rep], 100 + i, ghosts)
    for i in range(6):
        ghosts = 1 if (bad_ligand and i < 4) else 0
        make_rep(raw / "density" / "xB", f"rep{i + 1}", [0.5 + 0.01 * i] * 4,
                 [i % 2, 0, 0, 0], 200 + i, ghosts)
    old = raw / "old"
    old.mkdir()
    with (old / "selection_report.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["ligand", "chosen_replicate"])
        writer.writerows([["xA", "rep3"], ["xB", "rep1"]])
    header = ["edge_index", "edge_id", "state_a", "state_b", "state_a_preparation",
              "state_b_preparation", "state_a_bound_prmtop", "state_a_bound_rst7"]
    with (old / "fep-runs-rep1_manifest.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerow([0, "xA_to_xC", "xA", "xC", "/p/xA", "/p/xC", "", ""])
        writer.writerow([1, "xA_to_xD", "xA", "xD", "/p/xA", "/p/xD", "", ""])
        writer.writerow([2, "xB_to_xC", "xB", "xC", "/p/xB", "/p/xC", "", ""])
        writer.writerow([3, "xZ_to_xC", "xZ", "xC", "/p/xZ", "/p/xC", "", ""])
    edges = tmp_path / "edges.csv"
    with edges.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["edge", "state_a", "state_b"])
        writer.writerows([["xA_to_xC", "xA", "xC"], ["xA_to_xD", "xA", "xD"],
                          ["xB_to_xC", "xB", "xC"]])
    return raw, edges


def test_ranking_and_water_difference_known_answers(tmp_path):
    raw, edges = make_raw(tmp_path)
    result = sf.build(raw, edges, tmp_path / "out")
    frames_a = [f for f in result["frames"] if f["ligand"] == "xA"]
    assert [f["density_rep"] for f in frames_a] == ["rep3", "rep2", "rep4"]
    assert frames_a[0]["is_old_campaign_frame"] == 1
    pairs = {p["pair_id"]: p for p in result["pairs"] if p["ligand"] == "xA"}
    # rep3 [1,1,1,1] vs rep2 [1,1,0,0] -> 2; rep3 vs rep4 [1,1,1,0] -> 1; rep2 vs rep4 -> 1
    assert pairs["xA_r1r2"]["hamming_final"] == 2
    assert pairs["xA_r1r3"]["hamming_final"] == 1
    assert pairs["xA_r2r3"]["hamming_final"] == 1
    assert all(p["self_hamming_final"] == 0 for p in result["pairs"])
    lig_a = [row for row in result["ligands"] if row["ligand"] == "xA"][0]
    assert lig_a["three_distinct_frames"] == 1 and lig_a["water_differs_all_pairs"] == 1
    assert lig_a["n_valid_reps"] == 5


def test_identical_final_frames_read_as_no_water_difference(tmp_path):
    raw, edges = make_raw(tmp_path)
    result = sf.build(raw, edges, tmp_path / "out")
    lig_b = [row for row in result["ligands"] if row["ligand"] == "xB"][0]
    # xB finals alternate [0..] and [1..]; ranks 1-3 include two equal finals.
    assert lig_b["water_differs_all_pairs"] == 0
    assert lig_b["min_hamming_final"] == 0


def test_ligand_with_too_few_valid_runs_is_quarantined(tmp_path):
    raw, edges = make_raw(tmp_path, bad_ligand=True)
    result = sf.build(raw, edges, tmp_path / "out")
    assert [q["ligand"] for q in result["quarantine"]] == ["xB"]
    assert {r["edge_id"] for r in result["replicates"]} == {"xA_to_xC", "xA_to_xD"}


def test_manifests_contiguous_eight_columns_and_seeds(tmp_path):
    raw, edges = make_raw(tmp_path)
    result = sf.build(raw, edges, tmp_path / "out")
    for r in (1, 2, 3):
        with (tmp_path / "out" / "manifests" / f"manifest_rep{r}.tsv").open() as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        assert len(rows[0]) == 8
        assert [int(row[0]) for row in rows[1:]] == list(range(len(rows) - 1))
    tasks = [(int(r["task"]), r["edge_index"], r["replicate"]) for r in result["replicates"]]
    assert all(t == 3 * e + rep - 1 for t, e, rep in tasks)
    seeds = [r["run_seed"] for r in result["replicates"]]
    assert len(set(seeds)) == len(seeds) and min(seeds) >= 1 and max(seeds) <= 2147483647
    assert seeds[0] == sf.run_seed(sf.MASTER_SEED, 0, 1)
    assert all(r["frame_rule"].endswith(f"rank{r['replicate']}") for r in result["replicates"])


def test_hamming_counts_only_shared_sites():
    assert sf.hamming({"a": True, "b": False}, {"a": False, "c": True}) == (1, 1)


def test_bad_npz_shape_is_refused(tmp_path):
    path = tmp_path / "x.npz"
    np.savez_compressed(path, site_ids=np.asarray(SITES), occupied=np.zeros((3, 2), bool))
    with pytest.raises(ValueError):
        sf.final_frame_sites(path)
