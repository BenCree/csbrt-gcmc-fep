#!/usr/bin/env python3
"""Every (edge, series) of the EV-A71 2A network that did not give a usable
result, its failure class, what is known of the cause, whether a later run in
the same series recovered it, and whether the seeded pipeline addresses the
cause. Series are never merged: one row is one edge in one series.

Sources, each row naming its own:
  S1, S2  ev71_outlier_edge_diagnostic/data/s1_failed_edges.csv, s2_failed_edges.csv
          (per edge: estimate_lost, n_free_fail_replicates), read through
          s1_edges.csv / s2_edges.csv for the replicate count with a ddG
  S1/S5   the 52-edge campaign manifest (thira:/home/moshe/cry/project_2/fep_manifest.tsv) against the
          51-edge manifests (gcmc_fep_scatter/data/edges.csv; fep_ab manifest)
  S5      ERRORS.md #307/#313 (three array-unreachable edges) checked against
          the analysis.json files the gcmc_ab pull holds for every arm-replicate
  S1      METHODS_GATHERED_2026-12-01.md line 208: the first launch (job 65970)
          failed on all 52 tasks with CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222),
          and later arrays completed; checked against s1_edges.csv

Outputs:
  failed_edges.csv  one row per (edge, series, failure class)
  rerun_edges.csv   one row per edge with an unrecovered failure: the rerun set
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

DIAG = Path("/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/data")
SCATTER_EDGES = Path("/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/data/edges.csv")
GCMC_AB_RUNS = Path("/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/data/runs")
METHODS = "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/METHODS_GATHERED_2026-12-01.md"
ERRORS = "/home/ben/code/shared/ledger/ERRORS.md"
#: ERRORS.md #313 names the three edges #307 made unreachable by array index.
UNREACHABLE_S5 = ("x7433a_to_x7501a", "x7475a_to_x7510a", "x7491a_to_x7501a")

#: Cause and whether the seeded pipeline (prepare_fep.py 8c5add16, run_fep_leg.py
#: with --seed, 52-row manifest, k1/k2 Ada nodes) addresses it.
CAUSES = {
    "free_leg_failed_no_estimate": (
        "free-leg minimisation failures ('satisfying the constraints') under "
        "prepare_fep.py 3195ef9b (S1) or f3b1e696 (S2), whose free-leg ligand "
        "placement is documented as defective (GitHub 9fc64e8; METHODS section e)",
        "yes: the seeded pipeline runs prepare_fep.py 8c5add16 (one merge per leg, "
        "per-leg alignment, placement check); S3 ran that version on all 52 edges "
        "with 52 of 52 complete and 0 affected free logs in rex2-rep1/rep2 (METHODS "
        "lines 141-150). The later verify_leg_frame version (7d23809) is not used.",
    ),
    "free_leg_failed_estimate_present": (
        "as above; the leg completed after failed windows, so the estimate exists "
        "but its free leg is from the defective placement",
        "yes, as above",
    ),
    "missing_from_51_edge_manifest": (
        "fep_manifest_51.tsv and the S5 manifest omit x7317a_to_x7427a (METHODS "
        "line 18); the seeded manifest was built from the same 51-edge list",
        "yes once appended as edge index 51 of the seeded manifest; its "
        "preparations exist in the 52-row campaign manifest",
    ),
    "array_index_unreachable": (
        "ERRORS #307: manifest index 48 absent, so tasks 49 to 51 read the wrong "
        "physical line",
        "yes: the seeded manifests are written with contiguous indices and the "
        "sbatch selects rows by task id from replicates.tsv",
    ),
    "ptx_launch_failure": (
        "CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222) on the first launch, job 65970",
        "the seeded runs use the same environment on k1/k2 Ada nodes; the slice "
        "(job 123437) runs there without a PTX error, which the acceptance check "
        "and the leg logs record",
    ),
}


def read_csv(path: Path, delimiter: str = ",") -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def s5_complete(edge: str) -> int:
    """1 when every gcmc_on and gcmc_off replicate of S5 has an analysis.json."""
    paths = [GCMC_AB_RUNS / arm / f"rep{r}" / edge / "analysis.json"
             for arm in ("gcmc_on", "gcmc_off") for r in (1, 2, 3)]
    return int(all(p.is_file() for p in paths))


def build(old_manifest: Path) -> tuple[list[dict], list[dict]]:
    rows = []
    s1 = {r["edge"]: r for r in read_csv(DIAG / "s1_edges.csv")}
    for series, failed in (("S1", "s1_failed_edges.csv"), ("S2", "s2_failed_edges.csv")):
        full = s1 if series == "S1" else {r["edge"]: r for r in read_csv(DIAG / "s2_edges.csv")}
        for number, r in enumerate(read_csv(DIAG / failed), start=2):
            lost = r["estimate_lost"] == "1"
            klass = "free_leg_failed_no_estimate" if lost else "free_leg_failed_estimate_present"
            rows.append({
                "edge": r["edge"], "series": series, "failure_class": klass,
                "replicates_affected": r["n_free_fail_replicates"],
                "replicates_with_ddg": full.get(r["edge"], {}).get("n_replicates_with_ddg", ""),
                "recovered_in_series": 0,
                "source": f"{DIAG / failed}:{number}",
            })
    campaign = [r["edge_id"] for r in read_csv(old_manifest, "\t")]
    fifty_one = {r["edge"] for r in read_csv(SCATTER_EDGES)}
    for number, edge in enumerate(campaign, start=2):
        if edge not in fifty_one:
            rows.append({
                "edge": edge, "series": "S5", "failure_class": "missing_from_51_edge_manifest",
                "replicates_affected": 3, "replicates_with_ddg": 0,
                "recovered_in_series": s5_complete(edge),
                "source": f"{old_manifest}:{number} (absent from {SCATTER_EDGES})",
            })
    for edge in UNREACHABLE_S5:
        rows.append({
            "edge": edge, "series": "S5", "failure_class": "array_index_unreachable",
            "replicates_affected": 3, "replicates_with_ddg": "",
            "recovered_in_series": s5_complete(edge),
            "source": f"{ERRORS} #307/#313; recovery read from {GCMC_AB_RUNS}/*/rep*/{edge}/analysis.json",
        })
    ptx_edge = "x6832a_to_x7135a"
    rows.append({
        "edge": ptx_edge, "series": "S1", "failure_class": "ptx_launch_failure",
        "replicates_affected": 1,
        "replicates_with_ddg": s1.get(ptx_edge, {}).get("n_replicates_with_ddg", ""),
        "recovered_in_series": int(s1.get(ptx_edge, {}).get("n_replicates_with_ddg") == "3"),
        "source": f"{METHODS}:208; recovery read from {DIAG / 's1_edges.csv'}",
    })
    for row in rows:
        cause, addressed = CAUSES[row["failure_class"]]
        row["cause"] = cause
        row["addressed_by_seeded_pipeline"] = addressed
        row["rerun"] = int(row["recovered_in_series"] == 0)
    rerun = sorted({r["edge"] for r in rows if r["rerun"]})
    rerun_rows = [{
        "edge": e,
        "series_failed": ";".join(sorted({r["series"] for r in rows if r["edge"] == e and r["rerun"]})),
        "failure_classes": ";".join(sorted({r["failure_class"] for r in rows
                                            if r["edge"] == e and r["rerun"]})),
        "in_campaign_manifest": int(e in campaign),
    } for e in rerun]
    return rows, rerun_rows


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old-manifest", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    opt = parser.parse_args()
    rows, rerun = build(opt.old_manifest)
    write(opt.out_dir / "failed_edges.csv", rows)
    write(opt.out_dir / "rerun_edges.csv", rerun)
    print(f"failure rows {len(rows)}, rerun edges {len(rerun)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
