#!/usr/bin/env python3
"""Sweep an OpenFE relative-FEP network for incomplete edges and replicate spread.

    python -m csbrt.audit_fep_network RUNS_DIR [--overlap-threshold 0.15]

Discovers every ``fep-runs-rep*`` directory and reports:

  1. Per-replicate completeness: ``fep_leg.complete.json``, ``result.json``,
     ``n_lambda_windows``, neutral hybrid system net charge, and adjacent overlap.
  2. Genuine-replicate check: compares prepared OpenFE Transformation hashes,
     bound starting frames, and DDG values across replicates.
  3. Cross-replicate DDG agreement, stratified by adjacent-window overlap.

Read-only: never writes into the run tree.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import statistics
import sys

DDG_KEY = "relative_binding_free_energy"
LEGS = ("bound", "free")


def quantity(value) -> float | None:
    """'-1669.1386 kcal/mol' -> -1669.1386."""
    try:
        return float(str(value).split()[0])
    except (ValueError, IndexError):
        return None


def read_json(path: Path):
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def collect_edge(edge_dir: Path) -> dict:
    rec = {"edge": edge_dir.name, "legs": {}, "complete": True}

    for leg in LEGS:
        d = edge_dir / leg
        if not d.is_dir():
            rec["legs"][leg] = {"done": False, "n_windows": None, "min_overlap": None}
            rec["complete"] = False
            continue
        marker = read_json(d / "fep_leg.complete.json")
        result = read_json(d / "result.json")
        done = bool(marker and marker.get("status") == "completed" and result and result.get("status") == "completed")
        rec["legs"][leg] = {
            "done": done,
            "n_windows": (result or {}).get("n_lambda_windows"),
            "min_overlap": (result or {}).get("min_adjacent_overlap"),
            "net_charge_e": (result or {}).get("built_system_net_charge_e"),
            "seed": (marker or {}).get("seed"),
        }
        if not done:
            rec["complete"] = False

    a = read_json(edge_dir / "analysis.json")
    if a and DDG_KEY in a:
        rec["ddg"] = quantity(a[DDG_KEY][0])
        rec["ddg_err"] = quantity(a[DDG_KEY][1]) if len(a[DDG_KEY]) > 1 else None
        b_ov = a.get("bound_adjacent_overlap_minimum")
        f_ov = a.get("free_adjacent_overlap_minimum")
        if b_ov is not None and f_ov is not None:
            rec["ovlp"] = min(float(b_ov), float(f_ov))
        else:
            rec["ovlp"] = None
        rec["status"] = a.get("status")
    else:
        rec["ddg"] = rec["ddg_err"] = rec["ovlp"] = None
        rec["status"] = None

    prep = read_json(edge_dir / "setup" / "fep_preparation.complete.json") or {}
    sha = prep.get("output_sha256", {}) or {}
    rec["complex_tx_sha"] = sha.get("complex_transformation.json")
    rec["solvent_tx_sha"] = sha.get("solvent_transformation.json")
    rec["bound_frame_sha"] = prep.get("bound_input_coordinates_sha256")
    rec["water_mode"] = prep.get("water_mode")
    rec["mapped_heavy_fraction"] = prep.get("mapped_heavy_fraction")
    return rec


def collect_replicate(rep_dir: Path) -> dict[str, dict]:
    edges = {}
    for d in sorted(p for p in rep_dir.iterdir() if p.is_dir() and not p.name.startswith("_")):
        if d.name == "network_analysis":
            continue
        edges[d.name] = collect_edge(d)
    return edges


def report_completeness(reps: dict[str, dict]) -> None:
    print("=" * 78)
    print("1. PER-REPLICATE COMPLETENESS")
    print("=" * 78)
    for rep, edges in reps.items():
        bad = [e for e in edges.values() if not e["complete"]]
        n = len(edges)
        pct = (len(bad) / n * 100) if n else 0.0
        print(f"\n{rep}: {n} edges, {len(bad)} incomplete ({pct:.1f}% hard-failure rate)")
        for e in bad:
            for leg in LEGS:
                leg_info = e["legs"][leg]
                if not leg_info["done"]:
                    print(
                        f"  {e['edge']}  {leg}: incomplete "
                        f"(windows={leg_info['n_windows']}, min_overlap={leg_info['min_overlap']})"
                    )


def report_replicate_genuineness(reps: dict[str, dict]) -> None:
    print("\n" + "=" * 78)
    print("2. ARE THESE GENUINE REPLICATES?")
    print("=" * 78)
    names = list(reps)
    if len(names) < 2:
        print("  only one replicate found; nothing to compare")
        return

    shared = set.intersection(*(set(reps[n]) for n in names))
    same_in, diff_in, same_ddg, diff_ddg, same_frame = 0, 0, 0, 0, 0
    for edge in sorted(shared):
        recs = [reps[n][edge] for n in names]
        shas = {
            (r["complex_tx_sha"], r["solvent_tx_sha"])
            for r in recs
            if r["complex_tx_sha"] or r["solvent_tx_sha"]
        }
        if len(shas) == 1:
            same_in += 1
        elif len(shas) > 1:
            diff_in += 1
        frames = {r["bound_frame_sha"] for r in recs if r["bound_frame_sha"]}
        if len(frames) == 1:
            same_frame += 1
        ddgs = [r["ddg"] for r in recs if r["ddg"] is not None]
        if len(ddgs) == len(names):
            if len(set(ddgs)) == 1:
                same_ddg += 1
            else:
                diff_ddg += 1

    print(f"  edges present in all {len(names)} replicates : {len(shared)}")
    print(f"  identical transformations (tx sha256)       : {same_in}")
    print(f"  differing transformations                   : {diff_in}")
    print(f"  identical bound starting frame              : {same_frame}")
    print(f"  bit-identical DDG across replicates         : {same_ddg}")
    print(f"  differing DDG across replicates             : {diff_ddg}")
    print("\n  interpretation:")
    if same_in and not diff_in:
        print("   - transformations are SHARED: variation comes from velocities and seeded integrators.")
    if diff_in:
        print("   - transformations DIFFER: replicates start from different prepared coordinates.")
    if same_ddg and not diff_ddg:
        print("   - DDGs are bit-identical -> NOT independent.")
    elif diff_ddg:
        print("   - DDGs differ -> sampling is genuinely independent across replicates.")


def report_agreement(reps: dict[str, dict], threshold: float) -> None:
    print("\n" + "=" * 78)
    print(f"3. CROSS-REPLICATE DDG AGREEMENT  (overlap threshold {threshold})")
    print("=" * 78)
    names = list(reps)
    shared = sorted(set.intersection(*(set(reps[n]) for n in names)))

    hdr = f"{'edge':30s}" + "".join(f"{n.replace('fep-runs-',''):>9s}" for n in names)
    print(hdr + f"{'spread':>9s}{'minOvlp':>9s}")
    good, bad, skipped = [], [], []
    for edge in shared:
        vals = [reps[n][edge]["ddg"] for n in names]
        ovs = [reps[n][edge]["ovlp"] for n in names]
        if any(v is None for v in vals) or any(o is None for o in ovs):
            missing = [n for n in names if reps[n][edge]["ddg"] is None]
            skipped.append((edge, missing))
            continue
        spread = max(vals) - min(vals)
        ov = min(ovs)
        row = f"{edge:30s}" + "".join(f"{v:9.3f}" for v in vals) + f"{spread:9.3f}{ov:9.3f}"
        flag = "" if ov >= threshold else "  <-- low overlap"
        print(row + flag)
        (good if ov >= threshold else bad).append((edge, vals, spread, ov))

    def stats(label, rows):
        if not rows:
            print(f"\n  {label}: none")
            return
        spreads = [r[2] for r in rows]
        sds = [statistics.stdev(r[1]) for r in rows if len(r[1]) > 1]
        print(f"\n  {label}: n={len(rows)}")
        print(f"    mean spread   = {statistics.fmean(spreads):.3f} kcal/mol")
        print(f"    RMS  spread   = {statistics.fmean(x * x for x in spreads) ** 0.5:.3f} kcal/mol")
        print(f"    max  spread   = {max(spreads):.3f} kcal/mol")
        if sds:
            print(f"    mean per-edge SD = {statistics.fmean(sds):.3f} kcal/mol")

    if skipped:
        print(
            f"\n  EXCLUDED from the statistics below: {len(skipped)} edge(s) with no "
            "usable DDG in at least one replicate:"
        )
        for edge, missing in skipped:
            print(f"    {edge:30s} missing in: {', '.join(missing)}")
        print("    These are NOT counted as agreement; they are unfinished work.")

    stats(f"WELL-OVERLAPPING (>= {threshold})", good)
    stats(f"LOW OVERLAP      (<  {threshold})", bad)
    if good and bad:
        rg = statistics.fmean(r[2] ** 2 for r in good) ** 0.5
        rb = statistics.fmean(r[2] ** 2 for r in bad) ** 0.5
        if rg:
            print(f"\n  low-overlap edges are {rb / rg:.1f}x noisier than well-overlapping ones.")


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("runs", type=Path, help="Directory containing the replicate roots")
    ap.add_argument("--overlap-threshold", type=float, default=0.15)
    ap.add_argument("--glob", default="fep-runs-rep*")
    opt = ap.parse_args()

    rep_dirs = sorted(p for p in opt.runs.glob(opt.glob) if p.is_dir())
    if not rep_dirs:
        sys.exit(f"no replicate directories matching {opt.glob!r} under {opt.runs}")
    print(f"runs root  : {opt.runs}")
    print(f"replicates : {[p.name for p in rep_dirs]}\n")

    reps = {p.name: collect_replicate(p) for p in rep_dirs}
    report_completeness(reps)
    report_replicate_genuineness(reps)
    report_agreement(reps, opt.overlap_threshold)


if __name__ == "__main__":
    main()
