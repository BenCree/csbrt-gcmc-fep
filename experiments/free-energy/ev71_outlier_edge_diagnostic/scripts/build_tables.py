"""Build the per-edge tables for the outlier-edge diagnostic from the leg logs.

Reads the SOMD2 `log.txt` of every bound and free leg (staged as one gzip tar per
replicate series by `fetch_logs.sh`) and each replicate's `analysis.json` (staged
by `gcmc_fep_scatter`'s fetch rule and read in place), and writes one table per
resampling unit. Every threshold and every indicator is defined here, in the rule
that writes the column, and never by an estimator.

DEFINITIONS (each a choice that could have gone differently, so stated):

* A failure line is a log line containing "Minimisation failed". It is put in one
  of three classes by its own text:
    - `constraint`: "...satisfying the constraints" (the SireError invalid_state
      that METHODS_GATHERED_2026-12-01.md section (e) counts as the free-leg
      placement discriminator);
    - `context`: "...problem creating the OpenMM context" (the PTX error 222 of
      the first fep-runs launch, job 65970; not a property of the system);
    - `other`: anything else.
  The failure is a WARNING: SOMD2 equilibrates and runs dynamics afterwards, so a
  failed minimisation is not a missing window.
* An attempt begins at each "somd2 version:" header line; the logs are appended
  across restarts. A window's FINAL attempt is the last attempt in which any
  runner line names that lambda. `fail_final` is 1 when a constraint failure was
  logged for a window in that window's final attempt; `fail_any` is 1 when one
  was logged in any attempt.
* An edge's replicate range is max - min of `relative_binding_free_energy[0]`
  over the three replicates of one series, blank when any replicate has no
  analysis.json. Range above 2 is `range > 2.0` kcal/mol, the threshold of
  FEP_SCATTER_DIAGNOSIS.md, applied here.
* Leg free energies are the last entry of `bound_pmf` and `free_pmf`
  (ddG = dG_bound - dG_free, checked against the file's own definition string).
* Rotatable sp3 anchor bonds are the distinct (lambda end, bond) pairs of the
  ghostly warning "Potential rotamer anchor at λ = k: bond i-j is a rotatable sp3
  bond", read from the FINAL attempt's header of the free leg, so a restart does
  not count them twice.

Usage:
  build_tables.py --logs data/raw_logs --analysis <gcmc_fep_scatter>/data/raw/runs
                  --scatter-edges <gcmc_fep_scatter>/data/edges.csv --outdir data
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import tarfile
from pathlib import Path

FAMILIES = {
    "fep-runs": ["fep-runs-rep1", "fep-runs-rep2", "fep-runs-rep3"],
    "rex": ["rex-rep1", "rex-rep2", "rex-rep3"],
    "rex2": ["rex2-rep1", "rex2-rep2", "rex2-rep3"],
    "rex-lambda21": ["rex-lambda21-rep1", "rex-lambda21-rep2", "rex-lambda21-rep3"],
}

RANGE_THRESHOLD_KCAL = 2.0

ATTEMPT_RE = re.compile(r"somd2 version:")
LAMBDA_RE = re.compile(r"λ = ([0-9]+(?:\.[0-9]+)?)")
ROTAMER_RE = re.compile(
    r"Potential rotamer anchor at λ = ([0-9]+): bond ([0-9]+-[0-9]+) is a rotatable sp3 bond")


def failure_class(line: str) -> str | None:
    """The class of a "Minimisation failed" line, or None when the line is not one."""
    if "Minimisation failed" not in line:
        return None
    if "satisfying the constraints" in line:
        return "constraint"
    if "OpenMM context" in line:
        return "context"
    return "other"


def parse_log(lines) -> dict:
    """One leg's log, reduced to failure counts by class, attempt and window."""
    attempt = 0
    last_attempt: dict[float, int] = {}
    constraint_attempts: dict[float, set[int]] = {}
    counts = {"constraint": 0, "context": 0, "other": 0}
    rotamers_by_attempt: dict[int, set[tuple[str, str]]] = {}
    for line in lines:
        if ATTEMPT_RE.search(line):
            attempt += 1
            continue
        rot = ROTAMER_RE.search(line)
        if rot:
            rotamers_by_attempt.setdefault(attempt, set()).add((rot.group(1), rot.group(2)))
            continue                      # a header line, not a window line
        m = LAMBDA_RE.search(line)
        lam = round(float(m.group(1)), 5) if m else None
        if lam is not None:
            last_attempt[lam] = attempt
        cls = failure_class(line)
        if cls is None:
            continue
        counts[cls] += 1
        if cls == "constraint" and lam is not None:
            constraint_attempts.setdefault(lam, set()).add(attempt)
    windows_any = sorted(constraint_attempts)
    windows_final = sorted(lam for lam, att in constraint_attempts.items()
                           if last_attempt.get(lam) in att)
    final_rot = rotamers_by_attempt.get(attempt, set()) if attempt else set()
    if not final_rot and rotamers_by_attempt:
        final_rot = rotamers_by_attempt[max(rotamers_by_attempt)]
    return {
        "n_attempts": attempt,
        "constraint_lines": counts["constraint"],
        "context_lines": counts["context"],
        "other_lines": counts["other"],
        "constraint_windows_any": len(windows_any),
        "constraint_windows_final": len(windows_final),
        "rotamer_anchor_bonds": len(final_rot),
    }


def numeric(value) -> float | None:
    """'-0.5978 kcal/mol' -> -0.5978; None when blank, absent or not finite. None is not zero."""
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


def spread(values: list[float | None]) -> float | None:
    """max - min, or None unless every value is present (a range over two of three is not a range over three)."""
    if not values or any(v is None for v in values):
        return None
    return max(values) - min(values)


def rotate(values: list, k: int) -> list:
    """A fixed rotation by k positions: a derangement with no RNG, so the control is the same every run."""
    if not values:
        return []
    k %= len(values)
    return values[-k:] + values[:-k] if k else list(values)


def alternate_sign(values: list[float | None]) -> list[float | None]:
    """+v, -v, +v, ... in row order: a fixed sign flip with no RNG."""
    return [None if v is None else (v if i % 2 == 0 else -v) for i, v in enumerate(values)]


def fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "1" if v else "0"
    if isinstance(v, int):
        return str(v)
    return f"{v:.6f}"


def read_archives(logs: Path, quarantine: list[dict]) -> dict:
    """{series: {edge: {leg: parsed}}} from every staged archive."""
    out: dict = {}
    for series in [s for fam in FAMILIES.values() for s in fam]:
        path = logs / f"{series}.tar.gz"
        if not path.exists():
            quarantine.append({"item": series, "kind": "series", "reason": "no staged log archive"})
            continue
        with tarfile.open(path, "r:gz") as tar:
            for member in tar:
                if not member.isfile():
                    continue
                parts = Path(member.name).parts
                if len(parts) != 4 or parts[3] != "log.txt" or parts[2] not in ("bound", "free"):
                    quarantine.append({"item": member.name, "kind": "log",
                                       "reason": "unexpected path in archive"})
                    continue
                fh = tar.extractfile(member)
                text = fh.read().decode("utf-8", errors="replace").splitlines()
                out.setdefault(series, {}).setdefault(parts[1], {})[parts[2]] = parse_log(text)
    return out


def read_analysis(analysis: Path, series: str, edge: str) -> dict | None:
    path = analysis / series / edge / "analysis.json"
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def leg_dg(rec: dict | None, key: str) -> float | None:
    """Last PMF entry, [lambda, value, error], as the leg free energy."""
    if not rec or not isinstance(rec.get(key), list) or not rec[key]:
        return None
    last = rec[key][-1]
    return numeric(last[1]) if isinstance(last, list) and len(last) >= 2 else None


def family_edges(family: str, parsed: dict, analysis: Path, scatter: dict,
                 quarantine: list[dict]) -> list[dict]:
    reps = FAMILIES[family]
    edges = sorted(set().union(*(parsed.get(s, {}).keys() for s in reps)))
    rows = []
    for edge in edges:
        recs = [read_analysis(analysis, s, edge) for s in reps]
        ddg = [numeric((r or {}).get("relative_binding_free_energy", [None])[0]) if r else None
               for r in recs]
        for s, r in zip(reps, recs):
            if r is None:
                quarantine.append({"item": f"{s}/{edge}", "kind": "edge_replicate",
                                   "reason": "no analysis.json; range left blank"})
            elif r.get("definition") != "delta_delta_g_binding = delta_g_bound - delta_g_free":
                quarantine.append({"item": f"{s}/{edge}", "kind": "edge_replicate",
                                   "reason": "unexpected ddG definition string"})
        free = [parsed.get(s, {}).get(edge, {}).get("free") for s in reps]
        bound = [parsed.get(s, {}).get(edge, {}).get("bound") for s in reps]
        rng = spread(ddg)
        f_over = [numeric((r or {}).get("free_adjacent_overlap_minimum")) if r else None for r in recs]
        b_over = [numeric((r or {}).get("bound_adjacent_overlap_minimum")) if r else None for r in recs]
        dg_f = [leg_dg(r, "free_pmf") for r in recs]
        dg_b = [leg_dg(r, "bound_pmf") for r in recs]
        rf, rb = spread(dg_f), spread(dg_b)
        rot = [p["rotamer_anchor_bonds"] for p in free if p]
        n_fail_reps = sum(1 for p in free if p and p["constraint_lines"] > 0)
        rows.append({
            "edge": edge,
            "series": family,
            "n_replicates_with_ddg": sum(v is not None for v in ddg),
            "ddg_rep1": ddg[0], "ddg_rep2": ddg[1], "ddg_rep3": ddg[2],
            "range_kcal_mol": rng,
            "range_above_2": None if rng is None else int(rng > RANGE_THRESHOLD_KCAL),
            "estimate_lost": int(rng is None),
            "free_fail_any": int(n_fail_reps > 0),
            "free_fail_final": int(any(p and p["constraint_windows_final"] > 0 for p in free)),
            "n_free_fail_replicates": n_fail_reps,
            "free_fail_windows_any": sum(p["constraint_windows_any"] for p in free if p),
            "bound_fail_any": int(any(p and p["constraint_lines"] > 0 for p in bound)),
            "bound_context_fail_any": int(any(p and p["context_lines"] > 0 for p in bound)),
            "min_overlap": (None if any(v is None for v in f_over + b_over)
                            else min(f_over + b_over)),
            "free_min_overlap": None if any(v is None for v in f_over) else min(f_over),
            "bound_min_overlap": None if any(v is None for v in b_over) else min(b_over),
            "dg_free_range": rf,
            "dg_bound_range": rb,
            "free_minus_bound_range": None if rf is None or rb is None else rf - rb,
            "free_leg_spread_dominates": None if rf is None or rb is None else int(rf > rb),
            "rotamer_anchor_bonds": max(rot) if rot else None,
            "rotamer_anchor_consistent": int(len(set(rot)) <= 1) if rot else None,
            "scatter_range_kcal_mol": scatter.get(edge) if family == "fep-runs" else None,
        })
    rotated = rotate([r["free_fail_any"] for r in rows], len(rows) // 2)
    for r, v in zip(rows, rotated):
        r["free_fail_rotated"] = v
    return rows


def read_scatter(path: Path) -> dict[str, float]:
    out = {}
    with path.open() as fh:
        for r in csv.DictReader(fh):
            v = numeric(r.get("range_kcal_mol"))
            if v is not None:
                out[r["edge"]] = v
    return out


def write(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    fields = fields or (list(rows[0].keys()) if rows else ["edge"])
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k)) if not isinstance(r.get(k), str) else r[k] for k in fields})


def legs_table(parsed: dict) -> list[dict]:
    rows = []
    for series in sorted(parsed):
        for edge in sorted(parsed[series]):
            for leg in ("bound", "free"):
                p = parsed[series][edge].get(leg)
                if p is None:
                    continue
                rows.append({"leg_id": f"{series}/{edge}/{leg}", "series": series, "edge": edge,
                             "leg": leg, **p})
    return rows


def windows_table(rex2: list[dict], l21: list[dict], s1: list[dict]) -> list[dict]:
    by11 = {r["edge"]: r for r in rex2}
    outlier = {r["edge"]: r["range_above_2"] for r in s1}
    rows = []
    for r in sorted(l21, key=lambda r: r["edge"]):
        e = r["edge"]
        r11 = by11.get(e, {}).get("range_kcal_mol")
        r21 = r["range_kcal_mol"]
        rows.append({"edge": e, "range_11w_kcal_mol": r11, "range_21w_kcal_mol": r21,
                     "range_reduction_kcal_mol": None if r11 is None or r21 is None else r11 - r21,
                     "fep_runs_outlier": outlier.get(e)})
    flipped = alternate_sign([r["range_reduction_kcal_mol"] for r in rows])
    for r, v in zip(rows, flipped):
        r["reduction_sign_flipped"] = v
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--logs", required=True, type=Path)
    ap.add_argument("--analysis", required=True, type=Path)
    ap.add_argument("--scatter-edges", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)

    quarantine: list[dict] = []
    parsed = read_archives(a.logs, quarantine)
    scatter = read_scatter(a.scatter_edges)
    fam = {f: family_edges(f, parsed, a.analysis, scatter, quarantine) for f in FAMILIES}

    out = a.outdir
    write(out / "legs.csv", legs_table(parsed))
    write(out / "s1_edges.csv", fam["fep-runs"])
    write(out / "s2_edges.csv", fam["rex"])
    write(out / "s1_outliers.csv", [r for r in fam["fep-runs"] if r["range_above_2"] == 1])
    failed_fields = ["edge", "series", "estimate_lost", "n_free_fail_replicates", "range_kcal_mol"]
    write(out / "s1_failed_edges.csv", [r for r in fam["fep-runs"] if r["free_fail_any"] == 1],
          failed_fields)
    write(out / "s2_failed_edges.csv", [r for r in fam["rex"] if r["free_fail_any"] == 1],
          failed_fields)
    write(out / "windows.csv", windows_table(fam["rex2"], fam["rex-lambda21"], fam["fep-runs"]))
    write(out / "quarantine.csv", quarantine, ["item", "kind", "reason"])

    for f, rows in fam.items():
        print(f"{f}: {len(rows)} edges, {sum(r['range_kcal_mol'] is not None for r in rows)} with a "
              f"three-replicate range, {sum(r['free_fail_any'] for r in rows)} with a free-leg "
              f"constraint failure, {sum(r['bound_fail_any'] for r in rows)} with a bound-leg one")
    print(f"quarantine rows: {len(quarantine)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
