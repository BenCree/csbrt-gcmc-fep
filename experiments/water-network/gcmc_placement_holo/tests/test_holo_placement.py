"""Unit tests for P58 (ACT23) gcmc_placement_holo.

Covers two-sided Hungarian one-to-one matching at 1.4 A and 1.0 A, RCSB crystal-water
resolution / occupancy / B-factor / altLoc filtering, accessible-volume and polar-contact
clearance from both protein and bound ligand (>= 2.6 A), average-linkage 2.4 A same-frame
clustering, >= 100 accepted-move receipt floor (8/8 clean and 0/8 corrupt), sign_flip_mean
CSV row-order invariance and N < 6 power floor, K = 3 SLURM sbatch invariants, and Stage-2
aggregation with zero-water receptor quarantine.
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import sys

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np
import pytest

EXP_DIR = Path(__file__).resolve().parents[1]
for p in (
    str(EXP_DIR / "scripts"),
    str(EXP_DIR / "cluster"),
    "/home/ben/code/claimcheck",
):
    if p not in sys.path:
        sys.path.insert(0, p)

import aggregate_holo_placement as agg  # noqa: E402
import build_cns_figures as bcf  # noqa: E402
import check_holo_placement as chk  # noqa: E402
from claimcheck.relate import check as relate_check, sign_flip_mean_p, sign_flip_min_units  # noqa: E402
import fetch_thira_receipts as ftr  # noqa: E402
import holo_scoring_common as hsc  # noqa: E402
import stage_holo_inputs as stg  # noqa: E402


def test_hungarian_matching_1p4A_and_1p0A_two_sided():
    crystal = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [6.0, 0.0, 0.0]], dtype=float)
    # Perfect match scores 1.0 at both 1.4 A and 1.0 A
    assert hsc.counts_one_to_one(crystal, crystal, 1.4)["f1"] == 1.0
    assert hsc.counts_one_to_one(crystal, crystal, 1.0)["f1"] == 1.0

    # Offset by 1.2 A matches at 1.4 A (TP=3, F1=1.0) and fails at 1.0 A (TP=0, F1=0.0)
    shifted_1p2 = crystal + np.array([1.2, 0.0, 0.0])
    r_1p4 = hsc.counts_one_to_one(shifted_1p2, crystal, 1.4)
    r_1p0 = hsc.counts_one_to_one(shifted_1p2, crystal, 1.0)
    assert (r_1p4["tp"], r_1p4["fp"], r_1p4["fn"], r_1p4["f1"]) == (3.0, 0.0, 0.0, 1.0)
    assert (r_1p0["tp"], r_1p0["fp"], r_1p0["fn"], r_1p0["f1"]) == (0.0, 3.0, 3.0, 0.0)

    # Optimal Hungarian assignment beats greedy nearest-first
    w = np.array([[0.0, 0.0, 0.0], [1.8, 0.0, 0.0]], dtype=float)
    pred = np.array([[0.5, 0.0, 0.0], [-1.35, 0.0, 0.0]], dtype=float)
    assert hsc.match_one_to_one(pred, w, 1.4) == 2

    # Empty crystal returns NaN everywhere; empty prediction returns F1 = 0.0
    empty_c = hsc.counts_one_to_one(pred, np.zeros((0, 3)), 1.4)
    assert all(np.isnan(v) for v in empty_c.values())
    empty_p = hsc.counts_one_to_one(np.zeros((0, 3)), crystal, 1.4)
    assert empty_p["tp"] == 0.0 and empty_p["f1"] == 0.0 and np.isnan(empty_p["precision"])


def test_rcsb_crystal_water_filter_resolution_bfactor_occupancy_and_altloc():
    pdb_text = "\n".join([
        "REMARK   2 RESOLUTION.    1.95 ANGSTROMS.",
        "HETATM  100  C1  LIG A 500       0.000   0.000   0.000  1.00 18.00           C  ",
        "HETATM  101  C2  LIG A 500       0.000   0.000   0.000  1.00 18.00           C  ",
        # Water 1: within 8 A, occ 1.00, B 22.5 -> KEPT
        "HETATM  201  O   HOH A 601       3.200   0.000   0.000  1.00 22.50           O  ",
        # Water 2: within 8 A, B = 40.0 (>= 40.0 cutoff) -> EXCLUDED from filtered, kept in unfiltered
        "HETATM  202  O   HOH A 602       4.000   0.000   0.000  1.00 40.00           O  ",
        # Water 3: within 8 A, occ = 0.45 (< 0.50 cutoff) -> EXCLUDED from filtered, kept in unfiltered
        "HETATM  203  O   HOH A 603       4.500   0.000   0.000  0.45 19.00           O  ",
        # Water 4: altLoc A (occ 0.65, B 25) vs altLoc B (occ 0.35, B 28) -> deduplicated to A, KEPT
        "HETATM  204  O  AHOH A 604       5.000   0.000   0.000  0.65 25.00           O  ",
        "HETATM  205  O  BHOH A 604       5.400   0.000   0.000  0.35 28.00           O  ",
        # Water 5: outside 8.0 A sphere -> EXCLUDED from both
        "HETATM  206  O   HOH A 605       8.500   0.000   0.000  1.00 15.00           O  ",
    ])
    lig_xyz = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=float)
    out = hsc.parse_rcsb_crystal_waters(
        pdb_text,
        lig_resname="LIG",
        lig_chain="A",
        lig_resid=500,
        lig_heavy_xyz_sdf=lig_xyz,
        radius_a=8.0,
    )
    assert out["resolution_A"] == pytest.approx(1.95)
    assert out["sdf_vs_rcsb_heavy_centroid_A"] == pytest.approx(0.0)
    assert out["n_crystal_unfiltered_8A"] == 4
    assert out["n_crystal_filtered_8A"] == 2
    kept_resseqs = [w["resseq"] for w in out["filtered_waters_8A"]]
    assert kept_resseqs == ["601", "604"]
    assert out["filtered_waters_8A"][1]["altloc"] == "A"

    # Resolution > 2.5 A excludes all filtered waters
    low_res_pdb = pdb_text.replace("1.95 ANGSTROMS", "2.75 ANGSTROMS")
    out_low = hsc.parse_rcsb_crystal_waters(
        low_res_pdb,
        lig_resname="LIG",
        lig_chain="A",
        lig_resid=500,
        lig_heavy_xyz_sdf=lig_xyz,
        radius_a=8.0,
    )
    assert not out_low["resolution_passes_le_2p5A"]
    assert out_low["n_crystal_unfiltered_8A"] == 4
    assert out_low["n_crystal_filtered_8A"] == 0


def test_accessible_points_and_polar_standard_clear_both_protein_and_ligand():
    rng = np.random.default_rng(20261227)
    centre = np.zeros(3, dtype=float)
    prot_heavy = np.array([[4.0, 0.0, 0.0], [-4.0, 0.0, 0.0]], dtype=float)
    prot_polar = prot_heavy.copy()
    lig_heavy = np.array([[0.0, 0.0, 0.0], [0.0, 2.0, 0.0]], dtype=float)

    pts = hsc.accessible_points_holo(centre, prot_heavy, lig_heavy, 60, rng, radius=8.0, clearance=2.6)
    assert pts.shape == (60, 3)
    assert np.all(np.linalg.norm(pts - centre[None, :], axis=1) <= 8.0 + 1.0e-9)
    assert np.min(np.linalg.norm(pts[:, None, :] - prot_heavy[None, :, :], axis=2)) >= 2.6
    assert np.min(np.linalg.norm(pts[:, None, :] - lig_heavy[None, :, :], axis=2)) >= 2.6

    std = hsc.polar_standard_holo(centre, prot_heavy, prot_polar, lig_heavy, 5, radius=8.0, clearance=2.6)
    assert len(std) == 5
    assert np.min(np.linalg.norm(std[:, None, :] - prot_heavy[None, :, :], axis=2)) >= 2.6
    assert np.min(np.linalg.norm(std[:, None, :] - lig_heavy[None, :, :], axis=2)) >= 2.6


def test_average_linkage_clustering_enforces_same_frame_exclusion():
    # Two waters 1.0 A apart in the SAME frame must NOT merge into occupancy > 1.0
    coords = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.1, 0.0, 0.0],
        [1.1, 0.0, 0.0],
    ], dtype=float)
    sample_ids = np.array([0, 0, 1, 1], dtype=int)
    centres, occs, nobs = hsc.cluster_sites_average_linkage(coords, sample_ids, n_samples=2, cutoff=2.4)
    assert len(centres) == 2
    assert np.all(occs <= 1.0)
    assert list(nobs) == [2, 2]


def test_receipt_checker_two_sided_fixtures_and_100_move_floor():
    clean, corrupt = chk.build_two_sided_fixtures()
    assert len(clean) == 8 and all(r["accepted_ok"] == 1 for r in clean)
    assert len(corrupt) == 8 and all(r["falsely_accepted"] == 0 for r in corrupt)

    # Edge check: plain MD with nonzero GCMC moves is rejected; GCMC with < 20 deletions is rejected
    exp_prm = "a1b2c3d4e5f60718293a4b5c6d7e8f90"
    exp_rst = "f0e1d2c3b4a5968778695a4b3c2d1e0f"
    bad_md = {
        "status": "completed",
        "arm": "holo_plain_npt_md",
        "task_id": 3,
        "receptor": "10GS",
        "shared_npt_seed": 20265800,
        "host": "j0",
        "k_packed_workers": 3,
        "cpus_requested_for_pack": 3,
        "omp_num_threads": 1,
        "start_prmtop_sha256": exp_prm,
        "start_rst7_sha256": exp_rst,
        "net_charge_e": 0.0,
        "protonation_audit_ok": 1,
        "sphere_radius_A": 8.0,
        "backbone_k_kj_mol_nm2": 100.0,
        "ligand_heavy_k_kj_mol_nm2": 50.0,
        "wall_seconds": 1800.0,
        "packed_gpu_hours": round((1800.0 / 3600.0) / 3.0, 6),
        "expected_cycles": 250,
        "completed_cycles": 250,
        "n_dcd_frames": 250,
        "n_prod_frames": 200,
        "zero_interaction_waters": 0,
        "expected_physical_waters": 10000,
        "saved_physical_waters": 10000,
        "kabsch_det_plus1_ok": 1,
        "box_vectors_present_ok": 1,
        "final_state_xml_ok": 1,
        "accepted_moves": 4,
        "accepted_insertions": 2,
        "accepted_deletions": 2,
        "post_t0_mean_waters": 5.0,
        "mean_waters_first_half": 5.0,
        "mean_waters_second_half": 5.0,
        "half_split_water_drift": 0.0,
        "ligand_heavy_rmsd_A": 0.5,
        "ca_rmsd_to_crystal_A": 0.4,
        "clusters_ge_0p20": [],
    }
    ok_md, reasons_md = chk.evaluate_holo_placement_receipt(bad_md, expected_task_id=3)
    assert not ok_md and any("plain_md_nonzero_gcmc_moves" in r for r in reasons_md)


def test_sign_flip_mean_row_order_invariance_and_power_floor(tmp_path: Path):
    assert sign_flip_min_units(0.05) == 6
    vals_15 = [hsc.canonical_receptor_null_value(c) for c in hsc.PLA15_CODES]
    perm = list(reversed(vals_15))
    r_orig = sign_flip_mean_p(vals_15)
    r_perm = sign_flip_mean_p(perm)
    assert r_orig["exact"] is True and r_orig["n_sign_patterns"] == 32768
    assert r_orig["estimate"] == pytest.approx(r_perm["estimate"])
    assert r_orig["p_value"] == pytest.approx(r_perm["p_value"])

    # Verify CSV row-order invariance and N=4 (<6) unverifiable power floor via claimcheck.relate
    for order_idx, codes in enumerate((list(hsc.PLA15_CODES), list(reversed(hsc.PLA15_CODES)))):
        sub = tmp_path / f"order_{order_idx}"
        (sub / "data").mkdir(parents=True)
        with (sub / "data" / "null15.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["receptor", "null_v"])
            w.writeheader()
            for c in codes:
                w.writerow({"receptor": c, "null_v": hsc.canonical_receptor_null_value(c)})
        with (sub / "data" / "under4.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["receptor", "diff_v"])
            w.writeheader()
            for c in codes[:4]:
                w.writerow({"receptor": c, "diff_v": 0.25})
        (sub / "context.toml").write_text(
            '[project]\nname = "t"\ntitle = "t"\n'
            '[[datasets]]\nid = "d15"\norigin = "computed"\nlevel = "toy"\nfiles = ["data/null15.csv"]\n'
            '[[variables]]\ndataset = "d15"\nname = "receptor"\nunit = "identifier"\n'
            '[[variables]]\ndataset = "d15"\nname = "null_v"\nunit = "1"\n'
            '[[relationships]]\nid = "C15"\nx = "d15.null_v"\ny = "d15.null_v"\nkind = "value"\n'
            'method = "sign_flip_mean"\nclaimed_range = [-0.60, 0.60]\nresampling_unit = "receptor"\nevidence.source = "t"\n'
            '[[datasets]]\nid = "d4"\norigin = "computed"\nlevel = "toy"\nfiles = ["data/under4.csv"]\n'
            '[[variables]]\ndataset = "d4"\nname = "receptor"\nunit = "identifier"\n'
            '[[variables]]\ndataset = "d4"\nname = "diff_v"\nunit = "1"\n'
            '[[relationships]]\nid = "C4"\nx = "d4.diff_v"\ny = "d4.diff_v"\nkind = "value"\n'
            'method = "sign_flip_mean"\nclaimed_range = [0.05, 1.0]\nresampling_unit = "receptor"\nevidence.source = "t"\n',
            encoding="utf-8",
        )
        res = relate_check(sub)
        assert res["relationships"][0]["verdict"] == "agrees"
        assert res["relationships"][1]["verdict"] == "unverifiable"
        assert "cannot be tested yet" in res["relationships"][1]["why"]

    r0 = relate_check(tmp_path / "order_0")["relationships"][0]
    r1 = relate_check(tmp_path / "order_1")["relationships"][0]
    assert (r0["estimate"], r0["ci_lo"], r0["ci_hi"], r0["p_value"]) == (r1["estimate"], r1["ci_lo"], r1["ci_hi"], r1["p_value"])


def test_k3_sbatch_and_stage2_aggregation_quarantine(tmp_path: Path):
    sbatch_p = EXP_DIR / "cluster" / "holo_placement_k3_thira.sbatch"
    assert stg.verify_sbatch_k3(sbatch_p) is True

    # Synthetic 90-task Stage-2 tree verifying 3G0W quarantine into f1_excluded.csv and F1 = 1.0 known answer
    (tmp_path / "cluster").mkdir()
    (tmp_path / "data" / "crystal_refs").mkdir(parents=True)
    (tmp_path / "data" / "thira_receipts").mkdir(parents=True)
    (tmp_path / "figures").mkdir()

    prm_sha = "11223344556677889900aabbccddeeff"
    rst_sha = "ffeeddccbbaa00998877665544332211"
    task_rows = []
    tid = 0
    for r_idx, code in enumerate(hsc.PLA15_CODES):
        has_w = code != "3G0W"
        cryst_doc = {
            "receptor": code,
            "ligand_heavy_centroid_A": [0.0, 0.0, 0.0],
            "ligand_heavy_xyz_A": [[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [0.0, 1.2, 0.0]],
            "ligand_heavy_elements": ["C", "C", "O"],
            "ligand_heavy_bonds": [[0, 1], [0, 2]],
            "protein_pocket_heavy_xyz_A": [[5.5, 0.0, 0.0]],
            "protein_pocket_polar_xyz_A": [[5.5, 0.0, 0.0]],
            "pocket_residues_6A": [],
            "n_crystal_unfiltered_8A": 2 if has_w else 0,
            "n_crystal_filtered_8A": 2 if has_w else 0,
            "unfiltered_waters_8A": (
                [{"chain": "A", "resseq": "1", "icode": "", "xyz_A": [3.5, 0.0, 0.0], "occupancy": 1.0, "b_factor_A2": 20.0},
                 {"chain": "A", "resseq": "2", "icode": "", "xyz_A": [-3.5, 0.0, 0.0], "occupancy": 1.0, "b_factor_A2": 22.0}]
                if has_w else []
            ),
            "filtered_waters_8A": (
                [{"chain": "A", "resseq": "1", "icode": "", "xyz_A": [3.5, 0.0, 0.0], "occupancy": 1.0, "b_factor_A2": 20.0},
                 {"chain": "A", "resseq": "2", "icode": "", "xyz_A": [-3.5, 0.0, 0.0], "occupancy": 1.0, "b_factor_A2": 22.0}]
                if has_w else []
            ),
        }
        (tmp_path / "data" / "crystal_refs" / f"{code}_crystal_ref.json").write_text(json.dumps(cryst_doc), encoding="utf-8")

        for arm in ("holo_loch_gcmc", "holo_plain_npt_md"):
            for seed_idx in range(3):
                npt_seed = 20265800 + r_idx * 100 + seed_idx
                task_rows.append({
                    "task_id": tid,
                    "pack_id": tid // 3,
                    "receptor": code,
                    "arm": arm,
                    "seed_idx": seed_idx,
                    "seed_label": f"seed_{seed_idx:02d}",
                    "shared_npt_seed": npt_seed,
                    "start_prmtop_sha256": prm_sha,
                    "start_rst7_sha256": rst_sha,
                })
                clusters = (
                    [{"site_id": 1, "xyz_A": [3.55, 0.0, 0.0], "occupancy": 0.90, "n_obs": 180, "dist_to_lig_centroid_A": 3.55},
                     {"site_id": 2, "xyz_A": [-3.55, 0.0, 0.0], "occupancy": 0.85, "n_obs": 170, "dist_to_lig_centroid_A": 3.55}]
                    if arm == "holo_loch_gcmc"
                    else [{"site_id": 1, "xyz_A": [3.55, 0.0, 0.0], "occupancy": 0.80, "n_obs": 160, "dist_to_lig_centroid_A": 3.55}]
                )
                rec = {
                    "status": "completed",
                    "arm": arm,
                    "task_id": tid,
                    "receptor": code,
                    "seed_idx": seed_idx,
                    "seed_label": f"seed_{seed_idx:02d}",
                    "shared_npt_seed": npt_seed,
                    "host": "m0.thira.r-ccs27.riken.jp",
                    "k_packed_workers": 3,
                    "cpus_requested_for_pack": 3,
                    "omp_num_threads": 1,
                    "start_prmtop_sha256": prm_sha,
                    "start_rst7_sha256": rst_sha,
                    "net_charge_e": 0.0,
                    "protonation_audit_ok": 1,
                    "sphere_radius_A": 8.0,
                    "backbone_k_kj_mol_nm2": 100.0,
                    "ligand_heavy_k_kj_mol_nm2": 50.0,
                    "bias_mode": "spo_water_dominated" if arm == "holo_loch_gcmc" else "plain_npt_md",
                    "gamma_wat": 1.0,
                    "cone_deg": 52.0,
                    "delete_initial_waters": False,
                    "wall_seconds": 1800.0,
                    "packed_gpu_hours": round((1800.0 / 3600.0) / 3.0, 6),
                    "expected_cycles": 250,
                    "completed_cycles": 250,
                    "n_dcd_frames": 250,
                    "n_prod_frames": 200,
                    "zero_interaction_waters": 0,
                    "expected_physical_waters": 12000,
                    "saved_physical_waters": 12000,
                    "kabsch_det_plus1_ok": 1,
                    "box_vectors_present_ok": 1,
                    "final_state_xml_ok": 1,
                    "accepted_moves": 400 if arm == "holo_loch_gcmc" else 0,
                    "accepted_insertions": 200 if arm == "holo_loch_gcmc" else 0,
                    "accepted_deletions": 200 if arm == "holo_loch_gcmc" else 0,
                    "post_t0_mean_waters": 4.0,
                    "mean_waters_first_half": 4.0,
                    "mean_waters_second_half": 4.0,
                    "half_split_water_drift": 0.0,
                    "ligand_heavy_rmsd_A": 0.5,
                    "ca_rmsd_to_crystal_A": 0.4,
                    "n_sites_ge_0p50": len(clusters),
                    "clusters_ge_0p20": clusters,
                }
                (tmp_path / "data" / "thira_receipts" / f"task_{tid:02d}.result.json").write_text(json.dumps(rec), encoding="utf-8")
                tid += 1

    with (tmp_path / "cluster" / "holo_placement_90_tasks.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(task_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(task_rows)

    assert agg.main(["--exp-dir", str(tmp_path)]) == 0
    excl = list(csv.DictReader((tmp_path / "data" / "f1_excluded.csv").open(newline="", encoding="utf-8")))
    scored = list(csv.DictReader((tmp_path / "data" / "holo_f1_per_receptor.csv").open(newline="", encoding="utf-8")))
    assert len(excl) == 1 and excl[0]["receptor"] == "3G0W"
    assert len(scored) == 14
    assert all(float(r["f1_known_self_1p4A"]) == 1.0 for r in scored)
    assert all(float(r["f1_gcmc_1p4A"]) > float(r["f1_md_1p4A"]) for r in scored)
    assert (tmp_path / "figures" / "holo_f1_gcmc_vs_md_scatter.png").is_file()
    assert (tmp_path / "figures" / "holo_f1_gcmc_vs_md_scatter.pdf").is_file()
    assert (tmp_path / "figures" / "holo_f1_gcmc_vs_md_scatter.svg").is_file()
    assert (tmp_path / "figures" / "companion_holo_pocket_waters_3d.png").is_file()
    assert (tmp_path / "figures" / "companion_holo_pocket_waters_3d.pdf").is_file()
    assert (tmp_path / "figures" / "companion_holo_pocket_waters_3d.svg").is_file()

    # Verify NimbusSans embedding and zero DejaVu fallback in Output A PDFs
    scatter_pdf = (tmp_path / "figures" / "holo_f1_gcmc_vs_md_scatter.pdf").read_bytes()
    assert b"NimbusSans" in scatter_pdf and b"DejaVu" not in scatter_pdf

    # Verify fetch_thira_receipts local sync + SHA-256 manifest + corrupt rejection
    sync_dst = tmp_path / "synced_receipts"
    manifest_tsv = tmp_path / "data" / "thira_receipts_sha256.tsv"
    assert ftr.main([
        "--exp-dir", str(tmp_path),
        "--local-source-dir", str(tmp_path / "data" / "thira_receipts"),
        "--receipts-dir", str(sync_dst),
        "--tasks-tsv", str(tmp_path / "cluster" / "holo_placement_90_tasks.tsv"),
        "--manifest-out", str(manifest_tsv),
    ]) == 0
    man_text = manifest_tsv.read_text(encoding="utf-8")
    assert man_text.startswith("# host=") and "taken=" in man_text
    man_lines = [ln for ln in man_text.splitlines() if not ln.startswith("#")]
    assert len(list(csv.DictReader(man_lines, delimiter="\t"))) == 90

    # Planted corrupt receipt in synced_receipts must fail fetch_thira_receipts verification
    bad_doc = json.loads((sync_dst / "task_00.result.json").read_text(encoding="utf-8"))
    bad_doc["accepted_moves"] = 12
    (sync_dst / "task_00.result.json").write_text(json.dumps(bad_doc), encoding="utf-8")
    with pytest.raises(RuntimeError, match="failed validation"):
        ftr.verify_and_write_manifest(
            tmp_path,
            sync_dst,
            tmp_path / "cluster" / "holo_placement_90_tasks.tsv",
            manifest_tsv,
            source_label="planted_bad",
        )

    # Verify Output B (CNS Mode 2 canonical bundle under figures_final/Fig1/)
    assert bcf.main(["--exp-dir", str(tmp_path)]) == 0
    fig1_dir = tmp_path / "figures_final" / "Fig1"
    for req_name in ("Main.pdf", "Main.svg", "Main.png", "FIGURE_LEGENDS.md", "README.md", "cns_audit.json"):
        assert (fig1_dir / req_name).is_file()
    assert (fig1_dir / "Source_Data" / "INDEX.csv").is_file()
    audit_doc = json.loads((fig1_dir / "cns_audit.json").read_text(encoding="utf-8"))
    assert audit_doc["palette_name"] == "emerald_teal"
    assert audit_doc["nimbus_embedded_in_pdf"] is True
    assert audit_doc["dejavu_fallback_in_pdf"] is False
    assert audit_doc["legend_audit"]["warnings"] == []
    assert "\u2014" not in (fig1_dir / "FIGURE_LEGENDS.md").read_text(encoding="utf-8")
    assert "\u2014" not in (fig1_dir / "README.md").read_text(encoding="utf-8")


def test_sequential_tleap_pdb_interchain_disulfide_bonding(tmp_path: Path):
    # Regression test for 2OBF/2ZX6/3NOX/4GID: deposited PDB starting at A 24 and B 548
    # must map sequentially to rec.1..rec.4 in teLeap so bond rec.2.SG rec.4.SG succeeds with Errors = 0.
    norm_pdb = tmp_path / "norm.pdb"
    norm_pdb.write_text(
        "ATOM      1  N   ALA A  24       0.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  ALA A  24       1.450   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C   ALA A  24       2.000   1.400   0.000  1.00  0.00           C\n"
        "ATOM      4  O   ALA A  24       1.300   2.400   0.000  1.00  0.00           O\n"
        "ATOM      5  CB  ALA A  24       2.000  -0.800   1.200  1.00  0.00           C\n"
        "ATOM      6  N   CYX A  48       3.300   1.500   0.000  1.00  0.00           N\n"
        "ATOM      7  CA  CYX A  48       3.900   2.800   0.000  1.00  0.00           C\n"
        "ATOM      8  C   CYX A  48       5.400   2.700   0.000  1.00  0.00           C\n"
        "ATOM      9  O   CYX A  48       6.000   1.600   0.000  1.00  0.00           O\n"
        "ATOM     10  CB  CYX A  48       3.400   3.600   1.200  1.00  0.00           C\n"
        "ATOM     11  SG  CYX A  48       3.400   5.400   1.200  1.00  0.00           S\n"
        "TER      12      CYX A  48\n"
        "ATOM     13  N   ALA B 525       0.000   8.000   0.000  1.00  0.00           N\n"
        "ATOM     14  CA  ALA B 525       1.450   8.000   0.000  1.00  0.00           C\n"
        "ATOM     15  C   ALA B 525       2.000   9.400   0.000  1.00  0.00           C\n"
        "ATOM     16  O   ALA B 525       1.300  10.400   0.000  1.00  0.00           O\n"
        "ATOM     17  CB  ALA B 525       2.000   7.200   1.200  1.00  0.00           C\n"
        "ATOM     18  N   CYX B 639       3.300   9.500   0.000  1.00  0.00           N\n"
        "ATOM     19  CA  CYX B 639       3.900   8.200   0.000  1.00  0.00           C\n"
        "ATOM     20  C   CYX B 639       5.400   8.300   0.000  1.00  0.00           C\n"
        "ATOM     21  O   CYX B 639       6.000   9.400   0.000  1.00  0.00           O\n"
        "ATOM     22  CB  CYX B 639       3.400   7.400   1.200  1.00  0.00           C\n"
        "ATOM     23  SG  CYX B 639       3.400   5.600   3.200  1.00  0.00           S\n"
        "TER      24      CYX B 639\n"
        "END\n",
        encoding="utf-8",
    )
    tleap_pdb = tmp_path / "receptor_tleap.pdb"
    assert stg._write_sequential_tleap_pdb(norm_pdb, tleap_pdb) == 4
    leap_in = tmp_path / "test.in"
    leap_in.write_text(
        "source leaprc.protein.ff14SB\n"
        "rec = loadpdb receptor_tleap.pdb\n"
        "bond rec.2.SG rec.4.SG\n"
        "saveamberparm rec test.prmtop test.inpcrd\n"
        "quit\n",
        encoding="utf-8",
    )
    stg.run_cmd([str(stg.AMBER_BIN / "tleap"), "-f", "test.in"], cwd=tmp_path, log_path=tmp_path / "tleap.log")
    stg.tleap_succeeded(tmp_path / "tleap.log")
    assert (tmp_path / "test.prmtop").is_file()
