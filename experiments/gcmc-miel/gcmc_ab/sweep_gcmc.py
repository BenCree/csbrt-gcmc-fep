"""Every GCMC setting against the pipeline baseline, on the same edges.

## What each arm is

An arm changes exactly ONE parameter from the settings the pipeline ships, and
those settings are not neutral: three of the six differ from somd2's own
defaults and were hand-set by whoever wrote the pipeline, with no recorded
comparison. The sweep tests exactly those three plus the sampling rate.

    gcmc_on        the shipped baseline: 10 A sphere, 45 ghosts, no bulk moves,
                   a move attempted every 1 ps
    freq{2,5,10}ps the MD-to-GCMC ratio. 1 ps is the DENSEST legal value:
                   somd2 refuses a gcmc_frequency that is not a multiple of
                   energy_frequency, so the ratio can only be swept towards
                   cheaper. An arm at 0.5 ps was withdrawn for this reason
                   after somd2 refused it outright with zero moves attempted.
    radius{4,6}    the insertion sphere. somd2's default is 4 A and the
                   pipeline uses 10 A, a 15-fold difference in sampled volume.
    bulk01         somd2's default 0.1 probability of attempting a move in bulk
                   solvent, against the pipeline's 0.0 which puts every move in
                   the sphere.
    ghosts20       somd2's default 20 insertion placeholders against 45. If a
                   GCMC effect is really an artefact of adding ghost waters,
                   halving them should halve it.

## Why one replicate, and what that does and does not license

Cost is close to deterministic and one run measures it. Accuracy is not: three
replicates of ONE protocol on this network gave a median per-edge range of
0.33 kcal/mol and a worst edge of 12.18, so a single arm landing 1 kcal/mol from
the baseline has shown nothing. This screen therefore reports, for each arm,
where its single draw falls RELATIVE TO THE BASELINE'S OWN REPLICATE SPREAD.
An arm inside that spread is not a null result, it is an unresolved one, and it
is reported as unresolved. Only an arm outside it earns three replicates.

## The null control edge

Three of the four edges were chosen for large endpoint hydration change and one,
x7011a_to_x7147a, for the smallest. A setting that moves the null edge as much
as the high edges is not tuning the water sampling; it is perturbing the system.
"""

import argparse, csv, json, re, sys
from pathlib import Path

import numpy as np

BASELINE = "gcmc_on"
CONTROL = "gcmc_off"
GCMC_KEYS = ["gcmc_bulk_sampling_probability", "gcmc_excess_chemical_potential",
             "gcmc_num_waters", "gcmc_radius", "gcmc_selection",
             "gcmc_standard_volume"]
#: Measured on this network, three replicates of one protocol, 51 edges.
REPLICATE_MEDIAN = 0.33
REPLICATE_P90 = 1.69


def parse_energy(v):
    if not isinstance(v, (list, tuple)) or len(v) != 2:
        return None
    out = []
    for s in v:
        m = re.match(r"^\s*(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s*kcal/mol\s*$", str(s))
        if not m:
            return None
        out.append(float(m.group(1)))
    return tuple(out)


def read_edge(d: Path, want_gcmc):
    """Free energy plus the settings the run ITSELF recorded, not the ones the
    directory name promises."""
    a = d / "analysis.json"
    if not a.exists():
        return None
    j = json.loads(a.read_text())
    if j.get("status") != "completed":
        return None
    val = parse_energy(j.get("relative_binding_free_energy"))
    if val is None:
        return None
    marker = d / "bound" / "fep_leg.complete.json"
    if not marker.exists():
        return None
    sig = json.loads(marker.read_text()).get("signature", {})
    if want_gcmc is not None and bool(sig.get("gcmc")) != want_gcmc:
        return None
    return {"ddg": val[0], "unc": val[1],
            "settings": {k: sig.get(k) for k in GCMC_KEYS},
            "overlap": j.get("bound_adjacent_overlap_minimum")}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--selection", default="data/edge_selection.csv")
    ap.add_argument("--costs", default="data/costs.csv")
    ap.add_argument("--out"); ap.add_argument("--report")
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s); lines.append(s)

    sel = {r["edge"]: r for r in csv.DictReader(open(a.selection, newline=""))}
    root = Path(a.runs)
    arms = sorted(d.name for d in root.iterdir() if d.is_dir()) if root.exists() else []
    say(f"arms present: {', '.join(arms) if arms else '(none yet)'}")

    cost = {}
    if Path(a.costs).exists():
        for r in csv.DictReader(open(a.costs, newline="")):
            try:
                cost[(r["arm"], r["edge"])] = float(r["bound_seconds"])
            except (KeyError, ValueError):
                pass

    # baseline: replicate 1 for the paired difference, all replicates for spread
    base, base_spread = {}, {}
    for edge in sel:
        v = []
        for rep in (1, 2, 3):
            r = read_edge(root / BASELINE / f"rep{rep}" / edge, True)
            if r:
                v.append(r["ddg"])
        if v:
            base[edge] = v[0]
            base_spread[edge] = (max(v) - min(v)) if len(v) > 1 else None

    rows = []
    for arm in arms:
        if arm == BASELINE:
            continue
        want = None if arm == CONTROL else True
        want = False if arm == CONTROL else True
        for edge in sel:
            r = read_edge(root / arm / "rep1" / edge, want)
            if not r or edge not in base:
                continue
            rows.append({
                "arm": arm, "edge": edge, "role": sel[edge]["role"],
                "hydration_z": float(sel[edge]["hydration_z"]),
                "ddg": r["ddg"], "unc": r["unc"],
                "ddg_baseline": base[edge],
                "diff_from_baseline": r["ddg"] - base[edge],
                "abs_diff_from_baseline": abs(r["ddg"] - base[edge]),
                "baseline_replicate_range": base_spread.get(edge) or "",
                "bound_seconds": cost.get((arm, edge), ""),
                "overlap": r["overlap"],
                **{k: v for k, v in r["settings"].items()},
            })

    if rows:
        cols = list(rows[0])
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
    else:
        with open(a.out, "w", newline="") as fh:
            fh.write("arm,edge,role,hydration_z,ddg,unc,ddg_baseline,"
                     "diff_from_baseline,abs_diff_from_baseline,"
                     "baseline_replicate_range,bound_seconds,overlap\n")
        with open(Path(a.out).with_name("frequency.csv"), "w", newline="") as fh:
            fh.write("arm,edge,role,hydration_z,gcmc_period_ps,moves_per_window,"
                     "bound_seconds,abs_diff_from_baseline\n")
    say(f"wrote {a.out}: {len(rows)} arm-edge results against the {BASELINE} baseline")

    # A SECOND TABLE, because the sweep table cannot answer the cost question.
    # Across all arms, bound_seconds is confounded with which parameter changed:
    # a smaller sphere is both cheaper and geometrically different. The frequency
    # arms are the one clean ladder, identical in every parameter except how
    # often a move is attempted, so seconds there IS the amount of sampling and
    # nothing else. The baseline enters it as the 1 ps rung.
    freq_rows = []
    for r in rows + [{"arm": BASELINE, "edge": e, "role": sel[e]["role"],
                      "hydration_z": float(sel[e]["hydration_z"]),
                      "ddg": base[e], "diff_from_baseline": 0.0,
                      "abs_diff_from_baseline": 0.0,
                      "bound_seconds": cost.get((BASELINE, e), "")}
                     for e in base]:
        m = re.match(r"^gcmc_freq(\d+)ps$", r["arm"])
        ps = 1.0 if r["arm"] == BASELINE else (float(m.group(1)) if m else None)
        if ps is None or r.get("bound_seconds") in ("", None):
            continue
        freq_rows.append({"arm": r["arm"], "edge": r["edge"], "role": r["role"],
                          "hydration_z": r["hydration_z"],
                          "gcmc_period_ps": ps,
                          "moves_per_window": 2500.0 / ps,
                          "bound_seconds": r["bound_seconds"],
                          "abs_diff_from_baseline": r["abs_diff_from_baseline"]})
    with open(Path(a.out).with_name("frequency.csv"), "w", newline="") as fh:
        cols = ["arm", "edge", "role", "hydration_z", "gcmc_period_ps",
                "moves_per_window", "bound_seconds", "abs_diff_from_baseline"]
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(freq_rows)
    say(f"wrote frequency.csv: {len(freq_rows)} rows on the sampling-rate ladder")

    if not rows:
        say(""); say("no arm has finished an edge yet; nothing to read")
        if a.report:
            Path(a.report).write_text("\n".join(lines) + "\n")
        return 0

    say("")
    say(f"{'arm':16} {'n':>2} {'median |diff|':>13} {'max |diff|':>11} "
        f"{'null edge':>10} {'bound h':>8}  verdict")
    base_cost = np.median([c for (arm, _), c in cost.items() if arm == BASELINE]) \
        if any(k[0] == BASELINE for k in cost) else None

    for arm in sorted({r["arm"] for r in rows}):
        rs = [r for r in rows if r["arm"] == arm]
        d = [abs(r["diff_from_baseline"]) for r in rs]
        nulls = [abs(r["diff_from_baseline"]) for r in rs if r["role"] == "null"]
        cs = [r["bound_seconds"] for r in rs if r["bound_seconds"] != ""]
        ch = np.median(cs) / 3600 if cs else float("nan")

        # The verdict is about RESOLUTION, not about size.
        spreads = [r["baseline_replicate_range"] for r in rs
                   if r["baseline_replicate_range"] != ""]
        floor = np.median(spreads) if spreads else REPLICATE_MEDIAN
        if np.median(d) > REPLICATE_P90:
            v = f"outside the 90th pct replicate spread ({REPLICATE_P90}): replicate it"
        elif np.median(d) > floor:
            v = f"above the median replicate spread ({floor:.2f}), below the 90th pct"
        else:
            v = f"inside the replicate spread ({floor:.2f}): UNRESOLVED, not null"
        say(f"{arm:16} {len(rs):>2} {np.median(d):>13.3f} {max(d):>11.3f} "
            f"{(np.median(nulls) if nulls else float('nan')):>10.3f} {ch:>8.2f}  {v}")

    if base_cost:
        say("")
        say(f"cost, bound leg, against the {BASELINE} baseline at "
            f"{base_cost/3600:.2f} h")
        for arm in sorted({r["arm"] for r in rows}):
            cs = [r["bound_seconds"] for r in rows
                  if r["arm"] == arm and r["bound_seconds"] != ""]
            if cs:
                say(f"  {arm:16} {np.median(cs)/3600:>6.2f} h  "
                    f"{np.median(cs)/base_cost:>5.2f}x")

    say("")
    say("READ THE NULL EDGE COLUMN. A setting that moves x7011a_to_x7147a as much "
        "as the high-hydration edges is perturbing the system, not tuning the "
        "water sampling.")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
