"""Build derived EV-A71 and CRY1 GCMC consistency tables and scatter figure.

Lab-book entry (2026-12-05):
1. Question and falsification: For EV-A71 2A protease (32 ligands, 6 replicas each) and
   CRY1 AN139 (16 replicas across GRAND and LOCH), do multi-replica GCMC simulations yield
   reproducible hydration-site occupancy profiles, ligand-sensitive pocket regions, and
   consistent crystal-water recovery? High within-ligand rank correlation, ligand sensitivity
   concentrated at overlapping pocket regions, and reproducible crystal-water recall confirm
   local hydration consistency, whereas low leave-one-replica-out accuracy refutes
   whole-pocket ligand fingerprinting.
2. Files, rows, and independent units: EV-A71 inputs sit in
   `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/ev71_gcmc_validation_data/report/`
   and `replicate_average_report/` (6,336 run-site rows, 32 ligands, 33 common sites, 17
   supported neighborhoods); CRY1 AN139 inputs sit in
   `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/handover/nb04_outputs/` (48
   replica-threshold rows, 382 common-site rows). Outputs live in `data/` as
   `ev71_run_summary.csv` (192 rows, unit `ligand`), `ev71_ligand_summary.csv` (32 rows,
   unit `ligand`), `ev71_site_summary.csv` (33 rows, unit `site_id`),
   `ev71_neighborhood_summary.csv` (17 rows, unit `neighborhood_id`),
   `cry1_replica_summary.csv` (16 rows, unit `replica`), and `cry1_common_sites.csv`
   (222 rows at min_replicas = 2, unit `site_uid`).
3. Method and design choices: Keep EV-A71 and CRY1 strictly separate per target without
   cross-target pooling; recompute EV-A71 run total occupancy, split-half rank correlation
   (replicas 1-3 vs 4-6), and site mean occupancy from raw run metrics, filter CRY1 common
   sites to `min_replicas == 2` so GRAND and LOCH share one inclusion floor, and write
   `figures/ev71_site_reproducibility.png`. Choices that could have gone differently:
   evaluating CRY1 common sites at `min_replicas == 4` or `6` instead of `2`, pooling all
   33 EV-A71 sites instead of also keeping the 17 neighborhoods, or restricting split-half
   correlation to the 20 supported sites.
4. Controls: Known-answer checks verify exact agreement between raw recomputed and reported
   EV-A71 ligand mean total occupancy, EV-A71 site mean occupancy, CRY1 F1 score at 1.5 A,
   and CRY1 cluster member count >= replica count. Random controls correlate seeded standard
   Gaussian draws against EV-A71 ligand reproducibility, EV-A71 site ICC, and CRY1 site
   occupancy.
5. Units and sign conventions: Occupancy, recall, precision, F1, ICC(1,1), Spearman rank
   correlations, ligand-overlap fraction, binary indicators (0 or 1), signal-to-noise ratios,
   and Gaussian draws are dimensionless ("1"); ligand binding affinity is in `pKD`. Total
   site occupancy sums over 33 EV-A71 sites per run; CRY1 `mean_diff` computes LOCH minus
   GRAND occupancy.
6. Cost: Less than 5 seconds of CPU on one core reading local CSV files under 2 MB, with
   no GPU and no cluster submission.
"""
from __future__ import annotations

import argparse
import csv
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path

DEFAULT_EV71_ROOT = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/ev71_gcmc_validation_data"
)
DEFAULT_CRY1_ROOT = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/handover/nb04_outputs"
)


def _read_csv(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    """Read a CSV file and require at least one data row."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing required input CSV: {path}")
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter=delimiter))
    if not rows:
        raise ValueError(f"Input CSV has no data rows: {path}")
    return rows


def _parse_float(raw: str, context: str) -> float:
    """Parse a finite floating-point number or raise ValueError."""
    try:
        val = float(raw)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Non-numeric value {raw!r} at {context}") from exc
    if not math.isfinite(val):
        raise ValueError(f"Non-finite value {raw!r} at {context}")
    return val


def _parse_bool_int(raw: str, context: str) -> int:
    """Parse a boolean string ('True'/'False'/'1'/'0') to 0 or 1."""
    norm = str(raw).strip().lower()
    if norm in {"true", "1", "yes"}:
        return 1
    if norm in {"false", "0", "no"}:
        return 0
    raise ValueError(f"Unrecognized boolean value {raw!r} at {context}")


def _average_ranks(values: list[float]) -> list[float]:
    """Assign 1-based average ranks with exact tie handling."""
    n = len(values)
    indexed = sorted(enumerate(values), key=lambda pair: pair[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i + 1
        while j < n and indexed[j][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        for k in range(i, j):
            ranks[indexed[k][0]] = avg_rank
        i = j
    return ranks


def _pearson(xs: list[float], ys: list[float]) -> float:
    """Compute Pearson correlation coefficient."""
    if len(xs) != len(ys) or len(xs) < 2:
        raise ValueError("Correlation requires two equal-length sequences of length >= 2")
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    dx = [x - mx for x in xs]
    dy = [y - my for y in ys]
    num = sum(a * b for a, b in zip(dx, dy, strict=True))
    den = math.sqrt(sum(a * a for a in dx) * sum(b * b for b in dy))
    if den == 0.0:
        raise ValueError("Zero variance in correlation input")
    return num / den


def _spearman(xs: list[float], ys: list[float]) -> float:
    """Compute tie-adjusted Spearman rank correlation."""
    return _pearson(_average_ranks(xs), _average_ranks(ys))


def _write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    """Write rows to CSV with deterministic column order."""
    if not rows:
        raise ValueError(f"Refusing to write empty output CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _draw_ev71_figure(ligand_rows: list[dict], fig_path: Path) -> None:
    """Write Nature-compliant scatter figure of EV-A71 per-ligand reproducibility."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 7,
            "axes.labelsize": 7,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
        }
    )

    fig, ax = plt.subplots(figsize=(183 / 25.4, 120 / 25.4), dpi=300)

    above = [r for r in ligand_rows if int(r["loo_beats_chance"]) == 1]
    below = [r for r in ligand_rows if int(r["loo_beats_chance"]) == 0]

    series = [
        (above, "#0072b2", "o", "LOO accuracy > 1/32"),
        (below, "#d55e00", "s", "LOO accuracy <= 1/32"),
    ]
    all_vals: list[float] = []
    for subset, color, marker, label in series:
        if not subset:
            continue
        xs = [float(r["median_within_ligand_spearman"]) for r in subset]
        ys = [float(r["split_half_spearman"]) for r in subset]
        all_vals.extend(xs)
        all_vals.extend(ys)
        ax.scatter(
            xs,
            ys,
            s=22,
            color=color,
            marker=marker,
            linewidths=0.5,
            edgecolors="#222222",
            alpha=0.9,
            label=label,
        )

    lo = max(0.0, min(all_vals) - 0.04)
    hi = min(1.0, max(all_vals) + 0.03)
    ax.plot(
        [lo, hi],
        [lo, hi],
        linestyle="--",
        linewidth=0.6,
        color="#555555",
        label="y = x",
    )
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Median pairwise replica Spearman rho (1)", fontsize=7)
    ax.set_ylabel("Split-half (3 vs 3 replicas) Spearman rho (1)", fontsize=7)
    ax.tick_params(axis="both", which="major", labelsize=7, width=0.6, length=3)
    ax.minorticks_off()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.75)
    ax.spines["bottom"].set_linewidth(0.75)
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)

    n_lig = len(ligand_rows)
    n_above = len(above)
    commentary_path = fig_path.with_suffix(".commentary.md")
    commentary_path.write_text(
        f"# EV-A71 2A protease site-rank reproducibility per ligand\n\n"
        f"- **System:** EV-A71 2A protease pyrrolidine chemical series (32 ligands, 6 independent GCMC replicas each, 33 common hydration sites).\n"
        f"- **Cohort size:** {n_lig} ligands ({n_above} with leave-one-replica-out accuracy above 1/32 chance, {n_lig - n_above} at or below 1/32).\n"
        f"- **What one point is:** One ligand, plotting its median Spearman rank correlation across the 15 within-ligand replica pairs on the horizontal axis against the Spearman rank correlation between its two three-replica half-averages (replicas 1 to 3 against replicas 4 to 6) on the vertical axis.\n"
        f"- **Marks and colours:** Blue circles mark ligands whose six-replica leave-one-replica-out nearest-centroid accuracy exceeds the 1/32 uniform random baseline; vermilion squares mark ligands at or below 1/32; the grey dashed line is the identity line y = x.\n"
        f"- **Error bars:** None; each coordinate summarizes the deterministic six-replica distribution for one ligand.\n",
        encoding="utf-8",
    )


def build_ev71_tables(ev71_root: Path, out_dir: Path, seed: int) -> dict[str, int]:
    """Build the four derived EV-A71 CSV tables from ev71_gcmc_validation_data."""
    rep_dir = ev71_root / "report"
    avg_dir = ev71_root / "replicate_average_report"

    raw_rows = _read_csv(rep_dir / "all_run_site_metrics.csv")
    lsr_rows = _read_csv(rep_dir / "ligand_site_replica_summary.csv")
    pair_rows = _read_csv(rep_dir / "within_ligand_replica_pairs.csv")
    lig_stat_rows = _read_csv(rep_dir / "ligand_statistics.csv")
    site_stat_rows = _read_csv(rep_dir / "site_statistics.csv")
    loo_rows = _read_csv(rep_dir / "leave_one_replica_out.csv")
    audit_rows = _read_csv(rep_dir / "protocol_audit.csv")
    nb_rows = _read_csv(avg_dir / "neighborhood_between_ligand_vs_replica_noise.csv")
    range_rows = _read_csv(avg_dir / "ligand_replica_range_summary.csv")

    # Index lookup tables and validate uniqueness.
    lig_stats = {r["ligand"]: r for r in lig_stat_rows}
    site_stats = {r["site_id"]: r for r in site_stat_rows}
    range_stats = {r["ligand"]: r for r in range_rows}
    loo_by_run = {(r["ligand"], int(r["replicate"])): r for r in loo_rows}
    audit_by_run = {(r["ligand"], int(r["replicate"])): r for r in audit_rows}
    lsr_by_pair = {(r["ligand"], r["site_id"]): r for r in lsr_rows}

    if not lig_stats or not site_stats:
        raise ValueError("Missing EV-A71 ligand or site statistics rows")

    # Aggregate raw all_run_site_metrics.csv by (ligand, replicate) and by (ligand, site_id).
    occ_by_run: dict[tuple[str, int], dict[str, float]] = defaultdict(dict)
    occ_by_site_all: dict[str, list[float]] = defaultdict(list)
    occ_by_lig_site: dict[tuple[str, str], dict[int, float]] = defaultdict(dict)

    for idx, row in enumerate(raw_rows):
        lig = row["ligand"].strip()
        rep = int(row["replicate"])
        site = row["site_id"].strip()
        occ = _parse_float(row["occupancy"], f"all_run_site_metrics row {idx}")
        if not (0.0 <= occ <= 1.0):
            raise ValueError(f"Occupancy out of [0, 1] for {(lig, rep, site)}: {occ}")
        occ_by_run[(lig, rep)][site] = occ
        occ_by_site_all[site].append(occ)
        occ_by_lig_site[(lig, site)][rep] = occ

    n_sites = len(site_stats)
    expected_sites = sorted(site_stats)

    # 1. ev71_run_summary.csv
    run_out: list[dict] = []
    run_totals_by_lig: dict[str, list[float]] = defaultdict(list)
    for (lig, rep) in sorted(occ_by_run):
        site_map = occ_by_run[(lig, rep)]
        if len(site_map) != n_sites:
            raise ValueError(
                f"Run {(lig, rep)} has {len(site_map)} sites, expected {n_sites}"
            )
        if (lig, rep) not in loo_by_run or (lig, rep) not in audit_by_run:
            raise ValueError(f"Missing LOO or protocol audit record for {(lig, rep)}")
        total_occ = sum(site_map.values())
        mean_occ = total_occ / n_sites
        n_ge_0_5 = sum(1 for v in site_map.values() if v >= 0.5)
        loo_correct = _parse_bool_int(
            loo_by_run[(lig, rep)]["correct"], f"loo {(lig, rep)}"
        )
        aud = audit_by_run[(lig, rep)]
        audit_passed = int(
            aud["status"].strip() == "passed"
            and int(aud["final_zero_ghosts"]) == 0
            and _parse_bool_int(aud["solute_hashes_identical"], f"audit {(lig, rep)}") == 1
        )
        run_totals_by_lig[lig].append(total_occ)
        run_out.append(
            {
                "run_id": f"{lig}_rep{rep}",
                "ligand": lig,
                "replicate": rep,
                "total_site_occupancy": round(total_occ, 8),
                "mean_site_occupancy": round(mean_occ, 8),
                "n_occupied_sites_ge_0_5": n_ge_0_5,
                "loo_correct": loo_correct,
                "audit_passed": audit_passed,
            }
        )

    _write_csv(
        out_dir / "ev71_run_summary.csv",
        run_out,
        [
            "run_id",
            "ligand",
            "replicate",
            "total_site_occupancy",
            "mean_site_occupancy",
            "n_occupied_sites_ge_0_5",
            "loo_correct",
            "audit_passed",
        ],
    )

    # Pairwise within-ligand metrics.
    spearman_pairs_by_lig: dict[str, list[float]] = defaultdict(list)
    pearson_pairs_by_lig: dict[str, list[float]] = defaultdict(list)
    for idx, row in enumerate(pair_rows):
        lig = row["ligand"].strip()
        spearman_pairs_by_lig[lig].append(
            _parse_float(row["spearman"], f"within_ligand_replica_pairs spearman {idx}")
        )
        pearson_pairs_by_lig[lig].append(
            _parse_float(row["pearson"], f"within_ligand_replica_pairs pearson {idx}")
        )

    # 2. ev71_ligand_summary.csv
    rng_lig = random.Random(seed)
    lig_out: list[dict] = []
    pkd_by_lig: dict[str, float] = {}
    for lig in sorted(lig_stats):
        if lig not in run_totals_by_lig or lig not in range_stats:
            raise ValueError(f"Missing run or range summary for ligand {lig}")
        ls = lig_stats[lig]
        rs = range_stats[lig]
        pkd = _parse_float(ls["experimental_pKD"], f"ligand_statistics pKD {lig}")
        pkd_by_lig[lig] = pkd
        recomp_total = sum(run_totals_by_lig[lig]) / len(run_totals_by_lig[lig])
        rep_total = _parse_float(
            ls["mean_total_site_occupancy"], f"ligand_statistics total occ {lig}"
        )

        # Split-half site-rank correlation across all common sites (reps 1..3 vs 4..6).
        half_a: list[float] = []
        half_b: list[float] = []
        for site in expected_sites:
            rep_map = occ_by_lig_site[(lig, site)]
            reps_sorted = sorted(rep_map)
            mid = len(reps_sorted) // 2
            if mid < 1:
                raise ValueError(f"Insufficient replicates for split-half on {(lig, site)}")
            a_vals = [rep_map[r] for r in reps_sorted[:mid]]
            b_vals = [rep_map[r] for r in reps_sorted[mid:]]
            half_a.append(sum(a_vals) / len(a_vals))
            half_b.append(sum(b_vals) / len(b_vals))
        split_half_rho = _spearman(half_a, half_b)

        lig_runs = [r for r in run_out if r["ligand"] == lig]
        loo_acc = sum(r["loo_correct"] for r in lig_runs) / len(lig_runs)
        audit_all = int(all(r["audit_passed"] == 1 for r in lig_runs))

        lig_out.append(
            {
                "ligand": lig,
                "recomputed_mean_total_occupancy": round(recomp_total, 8),
                "reported_mean_total_occupancy": round(rep_total, 8),
                "median_within_ligand_spearman": round(
                    statistics.median(spearman_pairs_by_lig[lig]), 8
                ),
                "median_within_ligand_pearson": round(
                    statistics.median(pearson_pairs_by_lig[lig]), 8
                ),
                "split_half_spearman": round(split_half_rho, 8),
                "loo_accuracy": round(loo_acc, 8),
                "loo_beats_chance": int(loo_acc > (1.0 / len(lig_stats))),
                "median_replica_range": round(
                    _parse_float(rs["median_replica_range"], f"range {lig}"), 8
                ),
                "mean_sphere_waters": round(
                    _parse_float(ls["mean_sphere_waters"], f"sphere waters {lig}"), 8
                ),
                "experimental_pKD": round(pkd, 8),
                "audit_all_passed": audit_all,
                "random_control": round(rng_lig.gauss(0.0, 1.0), 8),
            }
        )

    _write_csv(
        out_dir / "ev71_ligand_summary.csv",
        lig_out,
        [
            "ligand",
            "recomputed_mean_total_occupancy",
            "reported_mean_total_occupancy",
            "median_within_ligand_spearman",
            "median_within_ligand_pearson",
            "split_half_spearman",
            "loo_accuracy",
            "loo_beats_chance",
            "median_replica_range",
            "mean_sphere_waters",
            "experimental_pKD",
            "audit_all_passed",
            "random_control",
        ],
    )

    # 3. ev71_site_summary.csv
    rng_site = random.Random(seed + 1)
    site_out: list[dict] = []
    ligands_sorted = sorted(lig_stats)
    pkd_vec = [pkd_by_lig[lig] for lig in ligands_sorted]
    for site in expected_sites:
        ss = site_stats[site]
        recomp_site_mean = sum(occ_by_site_all[site]) / len(occ_by_site_all[site])
        rep_site_mean = _parse_float(ss["mean_occupancy"], f"site mean_occupancy {site}")

        # Verify per-(ligand, site) 6-replica mean against ligand_site_replica_summary.csv.
        max_diff = 0.0
        site_lig_means: list[float] = []
        for lig in ligands_sorted:
            vals = list(occ_by_lig_site[(lig, site)].values())
            mean_val = sum(vals) / len(vals)
            site_lig_means.append(mean_val)
            reported_lsr = _parse_float(
                lsr_by_pair[(lig, site)]["mean_occupancy"],
                f"ligand_site_replica_summary {(lig, site)}",
            )
            max_diff = max(max_diff, abs(mean_val - reported_lsr))

        rho_pkd = _spearman(site_lig_means, pkd_vec)
        site_out.append(
            {
                "site_id": site,
                "recomputed_mean_occupancy": round(recomp_site_mean, 8),
                "reported_mean_occupancy": round(rep_site_mean, 8),
                "recomputed_ligand_mean_max_diff": round(max_diff, 12),
                "catalog_fraction": round(
                    _parse_float(ss["catalog_fraction"], f"catalog_fraction {site}"), 8
                ),
                "icc_1_1": round(_parse_float(ss["icc_1_1"], f"icc {site}"), 8),
                "ligand_mean_range": round(
                    _parse_float(ss["ligand_mean_range"], f"ligand_mean_range {site}"), 8
                ),
                "mean_ligand_overlap_fraction": round(
                    _parse_float(
                        ss["mean_ligand_overlap_fraction"], f"overlap {site}"
                    ),
                    8,
                ),
                "mean_water_bridge_fraction": round(
                    _parse_float(ss["mean_water_bridge_fraction"], f"bridge {site}"), 8
                ),
                "ligand_sensitive": _parse_bool_int(
                    ss["ligand_sensitive"], f"ligand_sensitive {site}"
                ),
                "overlaps_neighbor_site": _parse_bool_int(
                    ss["overlaps_another_assignment_sphere"], f"overlaps {site}"
                ),
                "spearman_vs_pkd": round(rho_pkd, 8),
                "random_control": round(rng_site.gauss(0.0, 1.0), 8),
            }
        )

    _write_csv(
        out_dir / "ev71_site_summary.csv",
        site_out,
        [
            "site_id",
            "recomputed_mean_occupancy",
            "reported_mean_occupancy",
            "recomputed_ligand_mean_max_diff",
            "catalog_fraction",
            "icc_1_1",
            "ligand_mean_range",
            "mean_ligand_overlap_fraction",
            "mean_water_bridge_fraction",
            "ligand_sensitive",
            "overlaps_neighbor_site",
            "spearman_vs_pkd",
            "random_control",
        ],
    )

    # 4. ev71_neighborhood_summary.csv
    rng_nb = random.Random(seed + 2)
    nb_out: list[dict] = []
    for row in nb_rows:
        nid = row["neighborhood_id"].strip()
        nb_out.append(
            {
                "neighborhood_id": nid,
                "mean_occupancy_across_ligands": round(
                    _parse_float(row["mean_occupancy_across_ligands"], f"nb occ {nid}"),
                    8,
                ),
                "between_ligand_mean_range": round(
                    _parse_float(row["between_ligand_mean_range"], f"nb range {nid}"), 8
                ),
                "median_within_ligand_replica_range": round(
                    _parse_float(
                        row["median_within_ligand_replica_range"], f"nb within {nid}"
                    ),
                    8,
                ),
                "between_range_over_within_range": round(
                    _parse_float(
                        row["between_range_over_median_within_range"], f"nb ratio {nid}"
                    ),
                    8,
                ),
                "icc_1_1": round(_parse_float(row["icc_1_1"], f"nb icc {nid}"), 8),
                "informative_ligand_difference": _parse_bool_int(
                    row["informative_ligand_difference"], f"nb inf {nid}"
                ),
                "random_control": round(rng_nb.gauss(0.0, 1.0), 8),
            }
        )

    _write_csv(
        out_dir / "ev71_neighborhood_summary.csv",
        nb_out,
        [
            "neighborhood_id",
            "mean_occupancy_across_ligands",
            "between_ligand_mean_range",
            "median_within_ligand_replica_range",
            "between_range_over_within_range",
            "icc_1_1",
            "informative_ligand_difference",
            "random_control",
        ],
    )

    _draw_ev71_figure(lig_out, out_dir.parent / "figures" / "ev71_site_reproducibility.png")

    return {
        "ev71_run_rows": len(run_out),
        "ev71_ligand_rows": len(lig_out),
        "ev71_site_rows": len(site_out),
        "ev71_neighborhood_rows": len(nb_out),
    }


def build_cry1_tables(cry1_root: Path, out_dir: Path, seed: int) -> dict[str, int]:
    """Build derived CRY1 AN139 replica and common-site tables from nb04_outputs."""
    rep_rows = _read_csv(cry1_root / "replica_metrics.csv", delimiter=";")
    site_rows = _read_csv(cry1_root / "common_sites.csv", delimiter=";")

    by_replica: dict[str, dict[float, dict[str, str]]] = defaultdict(dict)
    for idx, row in enumerate(rep_rows):
        rep = row["replica"].strip()
        thr = _parse_float(row["threshold_A"], f"replica_metrics threshold {idx}")
        by_replica[rep][thr] = row

    rng_rep = random.Random(seed + 3)
    cry_rep_out: list[dict] = []
    engine_rep_counts: dict[str, int] = defaultdict(int)
    for rep in sorted(by_replica):
        thrs = by_replica[rep]
        if 1.0 not in thrs or 1.5 not in thrs:
            raise ValueError(f"Replica {rep} missing required 1.0 A or 1.5 A threshold row")
        r10 = thrs[1.0]
        r15 = thrs[1.5]
        engine = r15["engine"].strip()
        engine_rep_counts[engine] += 1
        clusters_in_sphere = int(r15["clusters_in_sphere"])
        crystal_waters = int(r15["crystal_waters"])
        matched_10 = int(r10["matched"])
        matched_15 = int(r15["matched"])
        if crystal_waters <= 0 or clusters_in_sphere <= 0:
            raise ValueError(f"Non-positive counts for replica {rep}")
        f1_rep = _parse_float(r15["f1"], f"replica_metrics f1_1_5 {rep}")
        f1_recomp = (2.0 * matched_15) / (crystal_waters + clusters_in_sphere)
        rec_15 = _parse_float(r15["recall"], f"replica_metrics recall_1_5 {rep}")
        prec_15 = _parse_float(r15["precision"], f"replica_metrics precision_1_5 {rep}")
        cry_rep_out.append(
            {
                "replica": rep,
                "engine": engine,
                "is_loch": int(engine == "LOCH"),
                "clusters_in_sphere": clusters_in_sphere,
                "crystal_waters": crystal_waters,
                "matched_1_0": matched_10,
                "matched_1_5": matched_15,
                "recall_1_0": round(
                    _parse_float(r10["recall"], f"recall_1_0 {rep}"), 6
                ),
                "recall_1_5": round(rec_15, 6),
                "precision_1_5": round(prec_15, 6),
                "f1_1_5": round(f1_rep, 6),
                "f1_1_5_recomputed": round(f1_recomp, 6),
                "recall_1_5_ge_0_85": int(rec_15 >= 0.85),
                "random_control": round(rng_rep.gauss(0.0, 1.0), 8),
            }
        )

    _write_csv(
        out_dir / "cry1_replica_summary.csv",
        cry_rep_out,
        [
            "replica",
            "engine",
            "is_loch",
            "clusters_in_sphere",
            "crystal_waters",
            "matched_1_0",
            "matched_1_5",
            "recall_1_0",
            "recall_1_5",
            "precision_1_5",
            "f1_1_5",
            "f1_1_5_recomputed",
            "recall_1_5_ge_0_85",
            "random_control",
        ],
    )

    # Filter common_sites.csv to min_replicas == 2 so both engines share one inclusion threshold.
    rng_cs = random.Random(seed + 4)
    cry_site_out: list[dict] = []
    for idx, row in enumerate(site_rows):
        min_reps = int(row["min_replicas"])
        if min_reps != 2:
            continue
        engine = row["engine"].strip()
        if engine not in engine_rep_counts:
            raise ValueError(f"Unknown engine {engine!r} in common_sites row {idx}")
        site = row["site"].strip()
        n_members = int(row["n_members"])
        n_replicas = int(row["n_replicas"])
        mean_occ = _parse_float(row["mean_occupancy"], f"common_sites mean_occ {idx}")
        max_occ = _parse_float(row["max_occupancy"], f"common_sites max_occ {idx}")
        cry_site_out.append(
            {
                "site_uid": f"{engine}_min2_{site}",
                "engine": engine,
                "is_loch": int(engine == "LOCH"),
                "site": site,
                "n_members": n_members,
                "n_replicas": n_replicas,
                "replica_fraction": round(n_replicas / engine_rep_counts[engine], 8),
                "mean_occupancy": round(mean_occ, 6),
                "max_occupancy": round(max_occ, 6),
                "members_ge_replicas": int(n_members >= n_replicas),
                "occ_mean_le_max": int(mean_occ <= max_occ + 1e-9),
                "random_control": round(rng_cs.gauss(0.0, 1.0), 8),
            }
        )

    _write_csv(
        out_dir / "cry1_common_sites.csv",
        cry_site_out,
        [
            "site_uid",
            "engine",
            "is_loch",
            "site",
            "n_members",
            "n_replicas",
            "replica_fraction",
            "mean_occupancy",
            "max_occupancy",
            "members_ge_replicas",
            "occ_mean_le_max",
            "random_control",
        ],
    )

    return {
        "cry1_replica_rows": len(cry_rep_out),
        "cry1_common_site_rows": len(cry_site_out),
    }


def run_build(
    ev71_root: Path,
    cry1_root: Path,
    out_dir: Path,
    seed: int = 20261205,
) -> dict[str, int]:
    """Run both EV-A71 and CRY1 table builders without cross-target pooling."""
    summary: dict[str, int] = {}
    summary.update(build_ev71_tables(ev71_root, out_dir, seed))
    summary.update(build_cry1_tables(cry1_root, out_dir, seed))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build derived EV-A71 and CRY1 GCMC consistency tables and figure."
    )
    parser.add_argument("--ev71-root", type=Path, default=DEFAULT_EV71_ROOT)
    parser.add_argument("--cry1-root", type=Path, default=DEFAULT_CRY1_ROOT)
    parser.add_argument("--out-dir", type=Path, default=Path("data"))
    parser.add_argument("--seed", type=int, default=20261205)
    args = parser.parse_args()

    summary = run_build(
        ev71_root=args.ev71_root,
        cry1_root=args.cry1_root,
        out_dir=args.out_dir,
        seed=args.seed,
    )
    for key, val in sorted(summary.items()):
        print(f"{key}={val}")


if __name__ == "__main__":
    main()
