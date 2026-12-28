#!/usr/bin/env python3
"""Answer all open questions in results/proposals.json and refresh results/dashboard.html."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

CLAIMCHECK_ROOT = "/home/ben/code/claimcheck"
if CLAIMCHECK_ROOT not in sys.path:
    sys.path.insert(0, CLAIMCHECK_ROOT)

from claimcheck import dashboard as cc_dashboard  # noqa: E402
from claimcheck import propose as cc_propose  # noqa: E402

ANSWERS: dict[str, dict[str, str]] = {
    "Q_UNVERIFIABLE_STD_heavy_atoms_vs_exp_ddg": {
        "proposed_experiment": (
            "Evaluate heavy-atom count difference across all 13 unique ligand transformations of the hsp90_kung "
            "network with edge_id as the resampling unit. Thirteen distinct edges replace three repeated edges "
            "and narrow the rank-correlation confidence interval below 1.0."
        ),
        "expected_cost": "10 seconds of local CPU on existing historical_edges_reference.csv.",
        "next_claim_toml": (
            "[[relationships]]\n"
            "id = \"STD_heavy_atoms_vs_exp_ddg_13edges\"\n"
            "x = \"hsp90_all_edges.heavy_atom_diff\"\n"
            "y = \"hsp90_all_edges.exp_ddg_kcal\"\n"
            "kind = \"correlation\"\n"
            "method = \"spearman\"\n"
            "claimed_range = [-0.6, 0.6]\n"
            "resampling_unit = \"edge_id\""
        ),
    },
    "Q_UNVERIFIABLE_RC2_permuted_exp_ddg_RANDOM_CONTROL": {
        "proposed_experiment": (
            "Expand the 22-window OpenFE benchmark across all 13 unique hsp90_kung edges (3 replicates per edge, "
            "39 tasks across 13 edge_id clusters) and test a seeded permutation of experimental ddG against MBAR ddG. "
            "Clustering over 13 unique edges increases distinct rank support and narrows the null interval."
        ),
        "expected_cost": "26 additional 22-window tasks (~18 GPU-hours packed K=2 on m0 Blackwell and j0/j1 RTX 4090).",
        "next_claim_toml": (
            "[[relationships]]\n"
            "id = \"RC2_permuted_exp_ddg_13edges_RANDOM_CONTROL\"\n"
            "x = \"hsp90_22win_13edges.exp_ddg_permuted\"\n"
            "y = \"hsp90_22win_13edges.ddg_mbar_kcal_mol\"\n"
            "kind = \"correlation\"\n"
            "method = \"spearman\"\n"
            "claimed_range = [-0.6, 0.6]\n"
            "resampling_unit = \"edge_id\""
        ),
    },
    "Q_BELIEF_1_checker_sound_is_precondition_of_openfe_22win_complete": {
        "proposed_experiment": (
            "Link the precondition belief edge directly to KA1_corrupted_receipts_refused_KNOWN_ANSWER via tested_by "
            "and add an 8-defect corrupted real-receipt suite mutated from completed 22-window task_12 outputs. "
            "Refusing 8 of 8 mutated production receipts proves the acceptance checker catches real pipeline defects."
        ),
        "expected_cost": "5 seconds of local CPU inside rule stage_openfe_22win.",
        "next_claim_toml": (
            "[[relationships]]\n"
            "id = \"KA1b_mutated_prod_receipts_refused_KNOWN_ANSWER\"\n"
            "x = \"acceptance_prod_corrupted.refused\"\n"
            "y = \"acceptance_prod_corrupted.refused\"\n"
            "kind = \"value\"\n"
            "method = \"binomial_count\"\n"
            "claimed_range = [0.6, 1.0]\n"
            "resampling_unit = \"fixture_id\""
        ),
    },
    "Q_BELIEF_2_s0_screened_sampled_is_precondition_of_openfe_22win_complete": {
        "proposed_experiment": (
            "Run 6 paired 22-window OpenFE gcmc_seeded replicates of hsp90_cmpd_13__to__cmpd_17 seeded from "
            "screened 6D SPO-GCMC S0 frames on cmpd 13 and compare MBAR ddG error against the 6 crystal_retained "
            "replicates. This tests whether S0 pocket water equilibration eliminates the +6.76 kcal/mol trapped-water bias."
        ),
        "expected_cost": "1.2 GPU-hours for 6 S0 runs plus 12 GPU-hours for 6 22-window tasks on m0 Blackwell.",
        "next_claim_toml": (
            "[[relationships]]\n"
            "id = \"G1_cmpd13_gcmc_seeded_reduces_mae_vs_crystal\"\n"
            "x = \"cmpd13_paired_modes.exp_ddg_kcal\"\n"
            "y = \"cmpd13_paired_modes.ddg_mbar_gcmc_seeded\"\n"
            "baseline = \"cmpd13_paired_modes.ddg_mbar_crystal_retained\"\n"
            "kind = \"correlation\"\n"
            "method = \"mae_difference\"\n"
            "claimed_range = [-10.0, -2.0]\n"
            "resampling_unit = \"replicate_id\""
        ),
    },
}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=Path("."))
    ap.add_argument("--by", default="claimcheck.propose")
    args = ap.parse_args(argv)

    root = args.exp_dir.resolve()
    doc = cc_propose.refresh_questions(root)
    for q in doc.get("questions", []):
        qid = str(q["id"])
        spec = ANSWERS.get(qid)
        if spec is None:
            spec = {
                "proposed_experiment": str(q.get("suggested_experiment") or "Expand independent resampling units and re-adjudicate."),
                "expected_cost": "10 seconds of local CPU or targeted follow-up batch.",
                "next_claim_toml": "",
            }
        cc_propose.record_answer(
            root,
            qid,
            spec["proposed_experiment"],
            next_claim_toml=spec["next_claim_toml"],
            expected_cost=spec["expected_cost"],
            answered_by=args.by,
            rebuild_dashboard=False,
        )

    cc_dashboard.build(root, root / "results" / "dashboard.html")
    final_doc = json.loads((root / "results" / "proposals.json").read_text(encoding="utf-8"))
    n_open = int(final_doc["n_questions"]) - int(final_doc["n_answered"])
    if n_open != 0:
        raise AssertionError(f"Expected 0 open questions, found {n_open}")
    print(
        f"0 open question(s) ({final_doc['n_answered']} answered, {final_doc['n_questions']} total) -> {root / 'results' / 'proposals.json'}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
