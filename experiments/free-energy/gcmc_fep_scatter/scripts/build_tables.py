#!/usr/bin/env python3
"""One table per resampling unit, from the staged EV-A71 2A relative-FEP records.

Every table here has ONE ROW PER UNIT, because `context.toml` declares a
`resampling_unit` per dataset and building the table that way is what makes the
declaration true by construction rather than by a column somebody has to keep
right. `data/arms.csv` is one row per ARM, `data/edges.csv` one row per EDGE,
`data/edge_replicates.csv` one row per EDGE AND REPLICATE, `data/ligands.csv`
one row per LIGAND, `data/doc_check.csv` one row per QUOTED VALUE of the
document.

THE UNIT IS THE EDGE, NEVER THE ROW. A between-replicate range is a property of
one edge, and the three runs that make it are three runs of one perturbation.
Nothing here averages across edges: `edges.range_kcal_mol` is written per edge
and the median is taken by `claimcheck.relate` with a bootstrap over edges.

Sign and units, established from the producing scripts and not from the column
names (thira:/home/moshe/cry/project_2/scripts):

  analyse_fep.py          writes analysis.json, recording its own definition,
                          `delta_delta_g_binding = delta_g_bound - delta_g_free`,
                          in kcal/mol, from BSS.FreeEnergy.Relative.difference
  aggregate_fep_network.py:79  copies that number into fep_network_edges.csv as
                          `ddg_kcal_mol`, then fits the network, orienting
                          "ligand values satisfy G(state_b)-G(state_a)=edge DDG"

So a negative ddG on edge A to B means B binds more tightly than A.

FAILS SOFT PER ITEM. A missing file, an edge with no counterpart in another
replicate, an unparseable row: each is one row in `data/quarantine.csv` with its
reason, and the rest of the campaign is still tabulated. Nothing exits a loop
over many. A blank free energy is written blank and is NEVER read as 0.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

#: The twelve candidate FEP arms and the no-GCMC smoke item the document names.
#: Order fixed so the table is byte-stable across runs.
ARMS: tuple[str, ...] = (
    "fep-runs-rep1", "fep-runs-rep2", "fep-runs-rep3",
    "rex-rep1", "rex-rep2", "rex-rep3",
    "rex2-rep1", "rex2-rep2", "rex2-rep3",
    "rex-lambda21-rep1", "rex-lambda21-rep2", "rex-lambda21-rep3",
    "_nogcmc_smoke",
)

#: The three arms whose scatter the document reports. The edge and
#: edge-replicate tables are built from these and no others.
SCATTER_ARMS: tuple[str, ...] = ("fep-runs-rep1", "fep-runs-rep2", "fep-runs-rep3")

#: The marker of a Loch GCMC production frame in a bound-input path.
GCMC_SERIES_MARKER = "/ev71-density-series/"

#: kcal/mol per pK_D unit: RT ln10 at 298.15 K. The project's own convention
#: (compare_to_rowan.py:111, albench.units.RT_LN10_KCAL). THE TEMPERATURE IS A
#: METHOD CHOICE: 300 K would give 1.372 and a span of 3.99 rather than 3.97.
RT_LN10_KCAL = 1.364247

#: The document's own thresholds and bounds, transcribed, never ours.
RANGE_THRESHOLD_KCAL = 2.0          # line 34, "more than 2 kcal/mol"
OVERLAP_FLOOR = 0.03                # line 59, and Mey et al. LiveCoMS 2(1):18378
PKD_LOW, PKD_HIGH = 5.029, 7.938    # line 45
DOC_MATCH_TOL_KCAL = 0.005          # half the document's last printed digit
NETWORK_MATCH_TOL_KCAL = 1.0e-4     # the two tables hold the same float


# --------------------------------------------------------------- pure helpers

def numeric(value) -> float | None:
    """A cell as a float, or None when it is blank, absent or not a number.

    None is NOT zero. A blank free energy means the edge produced no estimate,
    and reading it as 0.0 would put a perfectly reproducible edge into the
    table. BioSimSpace writes quantities as '-1669.1386 kcal/mol', so the first
    whitespace-separated field is taken.
    """
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        out = float(text.split()[0])
    except (ValueError, IndexError):
        return None
    return out if math.isfinite(out) else None


def edge_range(values: list[float | None]) -> float | None:
    """max - min over the replicate values, or None if ANY replicate is missing.

    An edge present in only two of three replicates is excluded, not averaged
    over the two it has: a range over two runs and a range over three are
    different quantities, and mixing them would make the median report how many
    runs each edge happened to finish.
    """
    if not values or any(v is None for v in values):
        return None
    return max(values) - min(values)  # type: ignore[type-var]


def all_equal(values: list) -> bool:
    """True when every value is present and they are all the same."""
    if not values or any(v is None for v in values):
        return False
    return len(set(values)) == 1


def all_distinct(values: list) -> bool:
    """True when every value is present and no two are the same."""
    if not values or any(v is None for v in values):
        return False
    return len(set(values)) == len(values)


def rotate_one(values: list) -> list:
    """The list rotated by one position: a fixed derangement, no RNG.

    The random control for the document join. Every element is paired with a
    different partner than it had, deterministically, so the control gives the
    same answer on every run and needs no seed.
    """
    return list(values[1:]) + list(values[:1]) if len(values) > 1 else list(values)


def indicator(value: bool | None) -> str:
    """A 0/1 cell, or BLANK for not measured.

    `binomial_count` drops a blank and counts it, and reads 0 as a contrary
    observation. An arm with no record has not been measured and must not be
    counted as a failure; an arm that ran GCMC during the perturbation must.
    """
    return "" if value is None else ("1" if value else "0")


def quantile(sorted_values: list[float], q: float) -> float | None:
    """Linear-interpolation quantile of an already sorted list, numpy's default.

    Only used for the PENDING 90th percentile, which `claimcheck.relate` has no
    estimator for and which is therefore reported as not yet adjudicated.
    """
    if not sorted_values:
        return None
    if len(sorted_values) == 1:
        return sorted_values[0]
    pos = q * (len(sorted_values) - 1)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return sorted_values[lo]
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (pos - lo)


# --------------------------------------------------------------- record readers

def read_json(path: Path, quarantine: list[dict]) -> dict | None:
    """One JSON record, or a quarantine row and None."""
    if not path.is_file():
        quarantine.append({"item": str(path), "kind": "file", "reason": "absent"})
        return None
    try:
        out = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        quarantine.append({"item": str(path), "kind": "file",
                           "reason": f"unparseable: {type(exc).__name__}"})
        return None
    if not isinstance(out, dict):
        quarantine.append({"item": str(path), "kind": "file",
                           "reason": "not a JSON object"})
        return None
    return out


def read_csv_rows(path: Path, quarantine: list[dict]) -> list[dict]:
    """A CSV as a list of dicts, or a quarantine row and an empty list."""
    if not path.is_file():
        quarantine.append({"item": str(path), "kind": "file", "reason": "absent"})
        return []
    try:
        with path.open(newline="") as handle:
            return list(csv.DictReader(handle))
    except (OSError, ValueError) as exc:
        quarantine.append({"item": str(path), "kind": "file",
                           "reason": f"unreadable: {type(exc).__name__}"})
        return []


def edge_dirs(arm_dir: Path) -> list[str]:
    """The arm's per-edge directory names, sorted. '_to_' is the edge marker."""
    if not arm_dir.is_dir():
        return []
    return sorted(p.name for p in arm_dir.iterdir() if p.is_dir() and "_to_" in p.name)


# --------------------------------------------------------------- arms table

def build_arms(raw: Path, quarantine: list[dict]) -> list[dict]:
    """One row per candidate arm: is GCMC off while running, and is it GCMC-seeded?

    Both are read from the arm's OWN per-edge records and not from a manifest:
    `signature.gcmc` in each leg's completion record, and
    `bound_input_coordinates` in each edge's preparation record. A manifest says
    what was planned; these say what ran.
    """
    rows = []
    for arm in ARMS:
        arm_dir = raw / "runs" / arm
        edges = edge_dirs(arm_dir)

        gcmc_flags: list[bool] = []
        seed_flags: list[bool] = []
        n_analysis = 0

        for edge in edges:
            leg = arm_dir / edge / "bound" / "fep_leg.complete.json"
            if leg.is_file():
                rec = read_json(leg, quarantine)
                if rec is not None:
                    flag = rec.get("signature", {}).get("gcmc")
                    if isinstance(flag, bool):
                        gcmc_flags.append(not flag)
                    else:
                        quarantine.append({"item": f"{arm}/{edge}/bound", "kind": "leg",
                                           "reason": f"signature.gcmc is {flag!r}, not a boolean"})

            prep = arm_dir / edge / "setup" / "fep_preparation.complete.json"
            if prep.is_file():
                rec = read_json(prep, quarantine)
                if rec is not None:
                    path = rec.get("bound_input_coordinates")
                    if isinstance(path, str) and path:
                        seed_flags.append(GCMC_SERIES_MARKER in path)
                    else:
                        quarantine.append({"item": f"{arm}/{edge}/setup", "kind": "prep",
                                           "reason": "no bound_input_coordinates path"})

            if (arm_dir / edge / "analysis.json").is_file():
                n_analysis += 1

        if not edges:
            quarantine.append({"item": arm, "kind": "arm",
                               "reason": "no per-edge directories staged"})

        gcmc_off = all(gcmc_flags) if gcmc_flags else None
        seeded = all(seed_flags) if seed_flags else None

        rows.append({
            "arm": arm,
            "n_edges_prepared": len(edges),
            "n_edges_with_analysis": n_analysis,
            "n_bound_legs_read": len(gcmc_flags),
            "bound_gcmc_off": indicator(gcmc_off),
            "seeds_from_density_series": indicator(seeded),
            # Expected ZERO for every arm. 1 only for an arm that finished work
            # and did not seed every edge from the GCMC density series.
            "completed_without_gcmc_seed": "1" if (n_analysis > 0 and seeded is not True) else "0",
            "const_one": "1",
        })
    return rows


# --------------------------------------------------------------- edge tables

def collect_scatter(raw: Path, quarantine: list[dict]) -> dict[str, dict[str, dict]]:
    """Per replicate, the network edge table keyed by edge_id."""
    out: dict[str, dict[str, dict]] = {}
    for arm in SCATTER_ARMS:
        table = raw / "runs" / arm / "network_analysis" / "fep_network_edges.csv"
        by_edge: dict[str, dict] = {}
        for row in read_csv_rows(table, quarantine):
            edge = (row.get("edge_id") or "").strip()
            if not edge:
                quarantine.append({"item": f"{arm}/fep_network_edges.csv", "kind": "row",
                                   "reason": "row with no edge_id"})
                continue
            if edge in by_edge:
                quarantine.append({"item": f"{arm}/{edge}", "kind": "row",
                                   "reason": "edge appears twice in the network table"})
                continue
            by_edge[edge] = row
        out[arm] = by_edge
    return out


def build_edges(raw: Path, quarantine: list[dict]) -> tuple[list[dict], list[dict]]:
    """The per-edge and per-edge-replicate tables for the three fep-runs arms.

    An edge is kept only when all three replicates have it WITH a finite ddG.
    Anything else is a quarantine row naming which replicates it was missing
    from, so an excluded edge is counted and visible rather than silently
    dropped into a mean over two runs.
    """
    tables = collect_scatter(raw, quarantine)
    union = sorted({e for arm in SCATTER_ARMS for e in tables.get(arm, {})})

    edge_rows: list[dict] = []
    rep_rows: list[dict] = []

    for edge in union:
        present = [arm for arm in SCATTER_ARMS if edge in tables.get(arm, {})]
        missing = [arm for arm in SCATTER_ARMS if edge not in tables.get(arm, {})]
        if missing:
            quarantine.append({"item": edge, "kind": "edge",
                               "reason": f"absent from {', '.join(missing)}"})
            continue

        ddgs = [numeric(tables[arm][edge].get("ddg_kcal_mol")) for arm in SCATTER_ARMS]
        if any(v is None for v in ddgs):
            blank = [arm for arm, v in zip(SCATTER_ARMS, ddgs) if v is None]
            quarantine.append({"item": edge, "kind": "edge",
                               "reason": f"blank or non-finite ddG in {', '.join(blank)}"})
            continue

        coord_shas, stream_shas, output_shas, matches = [], [], [], []
        for arm in SCATTER_ARMS:
            prep = read_json(raw / "runs" / arm / edge / "setup"
                             / "fep_preparation.complete.json", quarantine)
            coord_shas.append(_prep_coord_sha(prep))

            leg = read_json(raw / "runs" / arm / edge / "bound"
                            / "fep_leg.complete.json", quarantine)
            stream_shas.append((leg or {}).get("stream_sha256"))
            out_map = (leg or {}).get("output_sha256")
            # The whole map as one canonical string, so "all three differ" is a
            # comparison of the leg's entire output and not of one file.
            output_shas.append(json.dumps(out_map, sort_keys=True)
                               if isinstance(out_map, dict) and out_map else None)

            # The known answer: the network table's ddG against the raw analysis.
            raw_rec = read_json(raw / "runs" / arm / edge / "analysis.json", quarantine)
            est = (raw_rec or {}).get("relative_binding_free_energy")
            raw_ddg = numeric(est[0]) if isinstance(est, list) and est else None
            net_ddg = numeric(tables[arm][edge].get("ddg_kcal_mol"))
            matches.append(None if (raw_ddg is None or net_ddg is None)
                           else abs(raw_ddg - net_ddg) <= NETWORK_MATCH_TOL_KCAL)

            rep_rows.append({
                "edge_replicate": f"{edge}_{arm}",
                "edge": edge,
                "arm": arm,
                "replicate": arm[-1],
                "ddg_kcal_mol": f"{numeric(tables[arm][edge].get('ddg_kcal_mol')):.6f}",
                "uncertainty_kcal_mol": _fmt(numeric(tables[arm][edge].get("uncertainty_kcal_mol"))),
                "min_adjacent_overlap": _fmt(_min_overlap(tables[arm][edge])),
                "overlap_below_0p03": indicator(_below(_min_overlap(tables[arm][edge]), OVERLAP_FLOOR)),
                "standardised_residual": _fmt(numeric(tables[arm][edge].get("standardised_residual"))),
            })

        rng = edge_range(ddgs)
        edge_rows.append({
            "edge": edge,
            "state_a": (tables[SCATTER_ARMS[0]][edge].get("state_a") or "").strip(),
            "state_b": (tables[SCATTER_ARMS[0]][edge].get("state_b") or "").strip(),
            "ddg_rep1": f"{ddgs[0]:.6f}",
            "ddg_rep2": f"{ddgs[1]:.6f}",
            "ddg_rep3": f"{ddgs[2]:.6f}",
            "range_kcal_mol": _fmt(rng),
            "range_above_2": indicator(None if rng is None else rng > RANGE_THRESHOLD_KCAL),
            "bound_coord_sha_identical": indicator(all_equal(coord_shas)
                                                   if not any(s is None for s in coord_shas) else None),
            "bound_stream_sha_identical": indicator(all_equal(stream_shas)
                                                    if not any(s is None for s in stream_shas) else None),
            "bound_output_differs": indicator(all_distinct(output_shas)
                                              if not any(s is None for s in output_shas) else None),
            "ddg_differs": indicator(not all_equal([f"{v:.10f}" for v in ddgs])),
            "network_matches_analysis": indicator(None if any(m is None for m in matches)
                                                  else all(matches)),
            "const_one": "1",
        })

    return edge_rows, rep_rows


def _prep_coord_sha(prep: dict | None) -> str | None:
    """The sha256 of the bound starting coordinates, from `signature`.

    IT IS NESTED, not top level. `bound_input_coordinates` (the path) sits at the
    top of fep_preparation.complete.json and its sha256 sits one level down
    under `signature`, beside the other digests the runner signs the preparation
    with. Reading the top level returned None for all 51 edges on the first run,
    which `binomial_count` correctly reported as 51 dropped and an
    `unverifiable` B1 rather than as 51 failures; a column name taken from a
    flattened key dump is a claim, not evidence. The top level is tried as a
    fallback so a record that moves the key still reads.
    """
    if not prep:
        return None
    sig = prep.get("signature")
    if isinstance(sig, dict):
        value = sig.get("bound_input_coordinates_sha256")
        if isinstance(value, str) and value:
            return value
    value = prep.get("bound_input_coordinates_sha256")
    return value if isinstance(value, str) and value else None


def _min_overlap(row: dict) -> float | None:
    """The smaller of the bound and free minimum adjacent overlaps.

    The edge's mixing is as bad as its worse leg, so a single number for the
    edge takes the minimum of the two rather than one of them.
    """
    vals = [numeric(row.get("bound_adjacent_overlap_minimum")),
            numeric(row.get("free_adjacent_overlap_minimum"))]
    present = [v for v in vals if v is not None]
    return min(present) if present else None


def _below(value: float | None, floor: float) -> bool | None:
    return None if value is None else value < floor


def _fmt(value: float | None) -> str:
    return "" if value is None else f"{value:.6f}"


# --------------------------------------------------------------- ligands

def build_ligands(affinity: Path, quarantine: list[dict]) -> list[dict]:
    """One row per compound: the published pK_D and the dG it implies."""
    rows = []
    for row in read_csv_rows(affinity, quarantine):
        name = (row.get("ligand_name") or "").strip()
        pkd = numeric(row.get("experimental_pKD"))
        if not name:
            quarantine.append({"item": str(affinity), "kind": "row",
                               "reason": "row with no ligand_name"})
            continue
        if pkd is None:
            quarantine.append({"item": name, "kind": "ligand",
                               "reason": "blank or non-numeric experimental_pKD"})
            continue
        rows.append({
            "ligand": name,
            "experimental_pKD": f"{pkd:.6f}",
            "dg_exp_kcal_mol": f"{-RT_LN10_KCAL * pkd:.6f}",
            "pkd_within_doc_bounds": indicator(PKD_LOW <= pkd <= PKD_HIGH),
            "pkd_at_doc_bound": indicator(abs(pkd - PKD_LOW) < 1e-9 or abs(pkd - PKD_HIGH) < 1e-9),
        })
    return sorted(rows, key=lambda r: r["ligand"])


# --------------------------------------------------------------- document join

def build_doc_check(document: Path, rep_rows: list[dict],
                    quarantine: list[dict]) -> list[dict]:
    """The document's fifteen quoted values beside the records', with its control.

    `matches_doc` is the known answer for the whole experiment and
    `matches_doc_shuffled` its random control: the same comparison after a fixed
    rotation by one position, so a wrong pairing is shown to fail.
    """
    by_key = {(r["edge"], r["replicate"]): numeric(r["ddg_kcal_mol"]) for r in rep_rows}

    staged: list[dict] = []
    for row in read_csv_rows(document, quarantine):
        key = ((row.get("edge_id") or "").strip(), (row.get("replicate") or "").strip())
        doc = numeric(row.get("doc_ddg_kcal_mol"))
        if doc is None:
            quarantine.append({"item": row.get("doc_value", "?"), "kind": "doc_value",
                               "reason": "blank or non-numeric doc_ddg_kcal_mol"})
            continue
        if key not in by_key:
            quarantine.append({"item": f"{key[0]} rep{key[1]}", "kind": "doc_value",
                               "reason": "the document quotes an edge-replicate the records do not have"})
            continue
        staged.append({
            "doc_value": (row.get("doc_value") or f"{key[0]}_rep{key[1]}").strip(),
            "edge": key[0],
            "replicate": key[1],
            "doc_ddg_kcal_mol": f"{doc:.6f}",
            "doc_range_kcal_mol": _fmt(numeric(row.get("doc_range_kcal_mol"))),
            "computed_ddg_kcal_mol": f"{by_key[key]:.6f}",
        })

    computed = [numeric(r["computed_ddg_kcal_mol"]) for r in staged]
    rotated = rotate_one(computed)
    for row, mine, other in zip(staged, computed, rotated):
        doc = numeric(row["doc_ddg_kcal_mol"])
        row["matches_doc"] = indicator(
            None if (doc is None or mine is None) else abs(mine - doc) <= DOC_MATCH_TOL_KCAL)
        row["matches_doc_shuffled"] = indicator(
            None if (doc is None or other is None) else abs(other - doc) <= DOC_MATCH_TOL_KCAL)
    return staged


# --------------------------------------------------------------- pending

def build_pending(edge_rows: list[dict], rep_rows: list[dict],
                  ligand_rows: list[dict]) -> list[dict]:
    """The four quantities claimcheck has no estimator for.

    Computed by this rule so the document's numbers can be compared, and
    reported as NOT YET ADJUDICATED. See context.pending.toml.
    """
    ranges = sorted(v for v in (numeric(r["range_kcal_mol"]) for r in edge_rows)
                    if v is not None)
    dgs = sorted(v for v in (numeric(r["dg_exp_kcal_mol"]) for r in ligand_rows)
                 if v is not None)
    out = [
        {"id": "P1_worst_edge_range_is_12p18", "claimed": "12.18",
         "computed": _fmt(ranges[-1] if ranges else None), "unit": "kcal/mol",
         "n_units": len(ranges), "unit_name": "edge",
         "needs": "a maximum estimator"},
        {"id": "P2_ninetieth_percentile_edge_range_is_1p69", "claimed": "1.69",
         "computed": _fmt(quantile(ranges, 0.90)), "unit": "kcal/mol",
         "n_units": len(ranges), "unit_name": "edge",
         "needs": "a quantile estimator (linear interpolation)"},
        {"id": "P3_experimental_affinity_span_is_3p97", "claimed": "3.97",
         "computed": _fmt((dgs[-1] - dgs[0]) if dgs else None), "unit": "kcal/mol",
         "n_units": len(dgs), "unit_name": "ligand",
         "needs": "a span estimator, or nothing: C3 and C4 pin it"},
    ]
    for arm in SCATTER_ARMS:
        res = sorted(abs(v) for v in
                     (numeric(r["standardised_residual"]) for r in rep_rows if r["arm"] == arm)
                     if v is not None)
        out.append({
            "id": f"P4_largest_absolute_standardised_residual_{arm}",
            "claimed": {"fep-runs-rep1": "48", "fep-runs-rep2": "68",
                        "fep-runs-rep3": "57"}.get(arm, ""),
            "computed": _fmt(res[-1] if res else None), "unit": "1",
            "n_units": len(res), "unit_name": "edge",
            "needs": "a maximum estimator, grouped by replicate",
        })
    return out


# --------------------------------------------------------------- writing

def write_csv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True,
                        help="the staged record tree written by fetch_thira.sh")
    parser.add_argument("--affinity", type=Path, required=True,
                        help="pyrrolidine_32_subset.csv, the published experimental pK_D")
    parser.add_argument("--document", type=Path, required=True,
                        help="data/document_edge_values.csv, the hand transcription")
    parser.add_argument("--outdir", type=Path, required=True)
    opt = parser.parse_args()

    quarantine: list[dict] = []

    arm_rows = build_arms(opt.raw, quarantine)
    edge_rows, rep_rows = build_edges(opt.raw, quarantine)
    ligand_rows = build_ligands(opt.affinity, quarantine)
    doc_rows = build_doc_check(opt.document, rep_rows, quarantine)
    pending_rows = build_pending(edge_rows, rep_rows, ligand_rows)

    write_csv(opt.outdir / "arms.csv", arm_rows,
              ["arm", "n_edges_prepared", "n_edges_with_analysis", "n_bound_legs_read",
               "bound_gcmc_off", "seeds_from_density_series",
               "completed_without_gcmc_seed", "const_one"])
    write_csv(opt.outdir / "edges.csv", edge_rows,
              ["edge", "state_a", "state_b", "ddg_rep1", "ddg_rep2", "ddg_rep3",
               "range_kcal_mol", "range_above_2", "bound_coord_sha_identical",
               "bound_stream_sha_identical", "bound_output_differs", "ddg_differs",
               "network_matches_analysis", "const_one"])
    write_csv(opt.outdir / "edge_replicates.csv", rep_rows,
              ["edge_replicate", "edge", "arm", "replicate", "ddg_kcal_mol",
               "uncertainty_kcal_mol", "min_adjacent_overlap", "overlap_below_0p03",
               "standardised_residual"])
    write_csv(opt.outdir / "ligands.csv", ligand_rows,
              ["ligand", "experimental_pKD", "dg_exp_kcal_mol",
               "pkd_within_doc_bounds", "pkd_at_doc_bound"])
    write_csv(opt.outdir / "doc_check.csv", doc_rows,
              ["doc_value", "edge", "replicate", "doc_ddg_kcal_mol",
               "doc_range_kcal_mol", "computed_ddg_kcal_mol", "matches_doc",
               "matches_doc_shuffled"])
    write_csv(opt.outdir / "pending_values.csv", pending_rows,
              ["id", "claimed", "computed", "unit", "n_units", "unit_name", "needs"])
    write_csv(opt.outdir / "quarantine.csv", quarantine, ["item", "kind", "reason"])

    print(f"arms            {len(arm_rows)}")
    print(f"edges           {len(edge_rows)}")
    print(f"edge_replicates {len(rep_rows)}")
    print(f"ligands         {len(ligand_rows)}")
    print(f"doc_check       {len(doc_rows)}")
    print(f"quarantine      {len(quarantine)}")


if __name__ == "__main__":
    main()
