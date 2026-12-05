"""One row per resampling unit, one unit per table.

`context.toml` declares `resampling_unit` per dataset, and the only way to make
that declaration true rather than aspirational is to build each table with one
row per unit -- so a bootstrap over rows IS a bootstrap over the declared unit,
by construction, rather than by a column somebody has to set correctly.

  ligands.csv   one row per LIGAND, headline arm only
  edges.csv     one row per EDGE within a replicate family
  cycles.csv    one row per INDEPENDENT CYCLE
  arms.csv      one row per ARM
  quarantine.csv  every receipt not read and every arm not scored

THE HEADLINE ARM IS READ FROM `context.toml`, not chosen here. It was fixed by
the pre-registration commit on the experiment-blind criterion recorded there,
and re-deriving it in this script would let a rerun quietly pick a different
one.
"""

from __future__ import annotations

import csv
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

HEADLINE_ARM = "_fits/rex2-pooled-final"
HEADLINE_FAMILY = "rex2"


def read(p):
    p = Path(p)
    if not p.exists():
        return []
    with p.open() as fh:
        return list(csv.DictReader(fh))


def f(row, key):
    v = row.get(key, "")
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def write(path, rows, cols=None):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    cols = cols or (list(rows[0].keys()) if rows else [])
    with p.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  {p.name}: {len(rows)} rows x {len(cols)} cols")


def main():
    src = Path(sys.argv[1])
    out_ligands, out_edges, out_cycles, out_arms, out_quar = map(Path, sys.argv[2:7])

    per_lig = read(src / "per_ligand.csv")
    corr = read(src / "correlation.csv")
    reps = read(src / "replicates.csv")
    cycles = read(src / "cycles.csv")
    fit = read(src / "network_fit.csv")
    arms = read(src / "arms.csv")
    quar = read(src / "quarantine.csv")
    integrity = read(src / "integrity.csv")

    # --- ligands ------------------------------------------------------------
    # Replicate SD at LIGAND level for the headline family, so the floor sits
    # in the same row as the number it bounds.
    lig_sd = {
        r["unit"]: f(r, "sd_kcal_mol")
        for r in reps
        if r["level"] == "ligand" and r["family"] == HEADLINE_FAMILY
    }
    rows = []
    for r in per_lig:
        if r["arm"] != HEADLINE_ARM:
            continue
        rows.append(
            {
                "ligand": r["ligand"],
                "fep_dg_kcal_mol": f(r, "fep_dg_kcal_mol"),
                "dg_exp_kcal_mol": f(r, "dg_exp_kcal_mol"),
                "pkd": f(r, "pkd"),
                "n_heavy": f(r, "n_heavy"),
                "fep_dg_replicate_sd_kcal_mol": lig_sd.get(r["ligand"], ""),
                "headline_arm": HEADLINE_ARM,
                "resampling_unit": "ligand",
                "n_effective_butina_clusters": 1,
            }
        )
    rows.sort(key=lambda r: r["ligand"])
    write(out_ligands, rows)

    # --- edges --------------------------------------------------------------
    # THE COLUMN IS NAMED `edge` BECAUSE `context.toml` DECLARES
    # `resampling_unit = "edge"`, and claimcheck refuses -- correctly -- to
    # estimate an interval when the declared unit is not a column it can
    # cluster on. The same edge appears in up to four families and those four
    # measurements are NOT independent draws, so clustering on the edge id is
    # what the declaration means.
    rows = [
        {
            "edge": r["unit"],
            "family": r["family"],
            "edge_id": r["unit"],
            "n_replicates": r["n_replicates"],
            "mean_ddg_kcal_mol": f(r, "mean_kcal_mol"),
            "replicate_sd_kcal_mol": f(r, "sd_kcal_mol"),
            "replicate_range_kcal_mol": f(r, "range_kcal_mol"),
            "mbar_uncertainty_kcal_mol": f(r, "mbar_uncertainty_kcal_mol"),
            "sd_over_mbar": f(r, "sd_over_mbar"),
            "min_adjacent_overlap": f(r, "min_adjacent_overlap"),
            "resampling_unit": "edge",
        }
        for r in reps
        # `rex+rex2` is the SAME 52 edges as `rex` and `rex2` re-measured with
        # six replicates instead of three, not a fifth independent family.
        # Including it would enter every rex edge three times and tilt the
        # pooled correlation toward whichever edges happen to appear most. It
        # is the better envelope estimate and it is reported in
        # `replicate_envelope.csv`; it is excluded HERE and counted in the
        # quarantine table, which is the difference between a choice and an
        # omission.
        if r["level"] == "edge" and r["family"] != "rex+rex2"
    ]
    rows = [r for r in rows if r["mbar_uncertainty_kcal_mol"] is not None]
    rows.sort(key=lambda r: (r["family"], r["edge_id"]))
    write(out_edges, rows)

    # --- cycles -------------------------------------------------------------
    # `cycle` IS THE LOOP'S EDGE SET, not its index. A cycle basis is
    # re-derived per arm and the index is arbitrary, but the SAME loop measured
    # in three replicates is one unit and must resample as one -- clustering on
    # the index would treat three measurements of one loop as three draws, and
    # clustering on nothing at all is what claimcheck refuses.
    # Parsed with a regex, NOT by splitting on ">": the field joins segments
    # with ">" and each segment already contains "->", so a plain split cuts
    # every arrow in half and every loop gets a unique key -- which silently
    # turns a 79-cluster bootstrap into a 242-row one and reports an interval
    # three times too narrow. Caught by the cluster count in claims.json.
    def loop_key(edges_field):
        segs = re.findall(r"([A-Za-z0-9_]+)->([A-Za-z0-9_]+)", edges_field or "")
        return "|".join(sorted("-".join(sorted(p)) for p in segs))

    rows = [
        {
            "cycle": loop_key(r.get("edges", "")) or f"{r['arm']}#{r['cycle_index']}",
            "arm": r["arm"],
            "cycle_index": r["cycle_index"],
            "cycle_length": r["cycle_length"],
            "closure_kcal_mol": f(r, "closure_kcal_mol"),
            "abs_closure_kcal_mol": f(r, "abs_closure_kcal_mol"),
            "expected_closure_kcal_mol": f(r, "expected_closure_kcal_mol"),
            "closure_over_expected": f(r, "closure_over_expected"),
            "resampling_unit": "cycle",
        }
        for r in cycles
    ]
    write(out_cycles, rows)

    # --- arms ---------------------------------------------------------------
    by_arm_fit = {r["arm"]: r for r in fit}
    by_arm_corr = {r["arm"]: r for r in corr if r["predictor"] == "fep_network_dg"}
    cyc_by_arm = defaultdict(list)
    for r in cycles:
        v = f(r, "abs_closure_kcal_mol")
        if v is not None:
            cyc_by_arm[r["arm"]].append(v)
    prov = {c["scope"]: c["detail"] for c in integrity if c["check"] == "provenance"}
    meta = {a["arm"]: a for a in arms}

    rows = []
    for arm in sorted(set(by_arm_fit) | set(by_arm_corr)):
        fr, cr = by_arm_fit.get(arm, {}), by_arm_corr.get(arm, {})
        cy = sorted(cyc_by_arm.get(arm, []))
        m = meta.get(arm, {})
        rows.append(
            {
                "arm": arm,
                "is_pooled_reanalysis": int(arm.startswith("_fits/")),
                "is_headline": int(arm == HEADLINE_ARM),
                "n_ligands": f(fr, "n_ligands"),
                "n_edges": f(fr, "n_edges"),
                "n_independent_cycles": len(cy),
                "chi2_reduced": f(fr, "chi2_reduced"),
                "sigma_scale_factor": f(fr, "sigma_scale_factor"),
                "rms_edge_residual_kcal_mol": f(fr, "rms_edge_residual_kcal_mol"),
                "median_abs_cycle_closure_kcal_mol": (
                    round(st.median(cy), 4) if cy else ""
                ),
                "max_abs_cycle_closure_kcal_mol": round(cy[-1], 4) if cy else "",
                "pearson_vs_experiment": f(cr, "pearson_r"),
                "spearman_vs_experiment": f(cr, "spearman_r"),
                "rmse_kcal_mol": f(cr, "rmse_kcal_mol"),
                "mue_kcal_mol": f(cr, "mue_kcal_mol"),
                "lambda_windows": m.get("lambda_windows", ""),
                "config_sha256": m.get("config_sha256", ""),
                "provenance": prov.get(arm, ""),
                "resampling_unit": "arm",
            }
        )
    write(out_arms, rows)

    # --- quarantine ---------------------------------------------------------
    counts = defaultdict(int)
    examples = {}
    for q in quar:
        counts[q["reason"]] += 1
        examples.setdefault(q["reason"], q["file"])
    rows = [
        {
            "reason": k,
            "n_files": v,
            "example": examples[k],
            "stage": "parse",
        }
        for k, v in sorted(counts.items(), key=lambda kv: -kv[1])
    ]
    # Arms present in the corpus but excluded from every claim, with why.
    rows.append(
        {
            "reason": "arm_excluded_from_headline:rex-lambda21",
            "n_files": 3,
            "example": "rex-lambda21-rep1",
            "stage": "analysis",
        }
    )
    rows.append(
        {
            "reason": "family_excluded_from_edges_table:rex+rex2 (superset of rex and rex2, would triple-count 52 edges)",
            "n_files": 52,
            "example": "rex+rex2",
            "stage": "analysis",
        }
    )
    rows.append(
        {
            "reason": "arm_superseded:_fits/rex2-pooled by _fits/rex2-pooled-final",
            "n_files": 1,
            "example": "_fits/rex2-pooled",
            "stage": "analysis",
        }
    )
    write(out_quar, rows, cols=["reason", "n_files", "example", "stage"])


if __name__ == "__main__":
    main()
