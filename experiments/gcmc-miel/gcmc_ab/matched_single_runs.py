"""Single run against single run, on identical edges: the matched R1 and R2 table.

ADDED 2026-12-02. R1 (`paired_vs_standard`) correlates the MEAN of three GCMC
runs with the MEAN of three standard runs, while R2 (`standard_replicate_null`)
correlates ONE standard run with ONE other. Averaging three runs removes most of
the seed noise, so R1 was read against a null that carries more noise than it
does, and "R1 above R2" partly measured the averaging. This table puts every
comparison on one footing: one run on each side, the same edges in every column,
and one column shared, so the two correlations differ only in the partner run.

Columns (one row per edge that has every run below; others are dropped and
counted in the report, never filled):

  ddg_gcmc_rep1   gcmc_on-rep1 (Loch GCMC in every bound-leg window, 2.5 ns per window)
  ddg_std_rep1    fep-runs-rep1 of the standard campaign (GCMC off, 5 ns per window)
  ddg_std_rep2    fep-runs-rep2, THE SHARED COLUMN for R1m and R2m
  ddg_on_rep1     pairs.csv replicate 1, GCMC on, 2.5 ns per window
  ddg_off_rep1    pairs.csv replicate 1, GCMC off, 2.5 ns per window
  ddg_off_rep2    pairs.csv replicate 2, GCMC off, 2.5 ns per window, THE SHARED COLUMN for M1 and M2

What cannot be matched with existing data: the GCMC arm ran 2.5 ns per window and
the standard 5 ns, so R1m still compares two window lengths. M1 and M2 are the
comparison at one window length (2.5 ns on both sides), with GCMC off as the
partner instead of the standard campaign.

The replicate indices (rep1 against rep2) are a choice that could have gone
differently; any of the three pairings is equally valid.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

FIELDS = ["edge_id", "ddg_gcmc_rep1", "ddg_std_rep1", "ddg_std_rep2",
          "ddg_on_rep1", "ddg_off_rep1", "ddg_off_rep2"]
#: Written after the merge: ddg_std_rep1 rotated by half the kept rows in edge
#: order, a fixed derangement with no RNG. The random control for R2m.
CONTROL = "ddg_std_rep1_rotated"


def rotate(values: list, k: int) -> list:
    if not values:
        return []
    k %= len(values)
    return values[-k:] + values[:-k] if k else list(values)


def num(v) -> float | None:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def by_arm(path: Path, arms: dict[str, str]) -> dict[str, dict[str, float]]:
    """{edge_id: {column: ddg}} for rows whose `arm` is a key of `arms`."""
    out: dict[str, dict[str, float]] = {}
    with path.open() as fh:
        for r in csv.DictReader(fh):
            col = arms.get(r.get("arm", ""))
            v = num(r.get("ddg_kcal_mol"))
            if col and v is not None:
                out.setdefault(r["edge_id"], {})[col] = v
    return out


def by_replicate(path: Path) -> dict[str, dict[str, float]]:
    """pairs.csv: {edge: {ddg_on_rep1, ddg_off_rep1, ddg_off_rep2}}."""
    want = {("1", "ddg_on"): "ddg_on_rep1", ("1", "ddg_off"): "ddg_off_rep1",
            ("2", "ddg_off"): "ddg_off_rep2"}
    out: dict[str, dict[str, float]] = {}
    with path.open() as fh:
        for r in csv.DictReader(fh):
            for (rep, src), col in want.items():
                if r.get("replicate") == rep:
                    v = num(r.get(src))
                    if v is not None:
                        out.setdefault(r["edge"], {})[col] = v
    return out


def merge(*tables: dict[str, dict[str, float]]) -> tuple[list[dict], list[str]]:
    """Rows with every column present, and the edges dropped for lacking one."""
    edges = sorted(set().union(*(t.keys() for t in tables)))
    rows, dropped = [], []
    for e in edges:
        row = {"edge_id": e}
        for t in tables:
            row.update(t.get(e, {}))
        if all(row.get(f) is not None for f in FIELDS[1:]):
            rows.append(row)
        else:
            dropped.append(e)
    return rows, dropped


def selftest() -> int:
    """Two-sided fixture: a complete edge is kept with each column in place; an
    edge missing one run is dropped and named, never filled."""
    g = {"eA": {"ddg_gcmc_rep1": 1.0}, "eB": {"ddg_gcmc_rep1": 2.0}}
    s = {"eA": {"ddg_std_rep1": 1.1, "ddg_std_rep2": 1.2}, "eB": {"ddg_std_rep1": 2.1}}
    p = {"eA": {"ddg_on_rep1": 0.9, "ddg_off_rep1": 0.8, "ddg_off_rep2": 0.7},
         "eB": {"ddg_on_rep1": 1.9, "ddg_off_rep1": 1.8, "ddg_off_rep2": 1.7}}
    rows, dropped = merge(g, s, p)
    ok = (len(rows) == 1 and rows[0]["edge_id"] == "eA" and rows[0]["ddg_std_rep2"] == 1.2
          and rows[0]["ddg_off_rep2"] == 0.7 and dropped == ["eB"])
    ok &= num("nan") is None and num("") is None and num("-0.5") == -0.5
    r = rotate([1, 2, 3, 4], 2)
    ok &= r == [3, 4, 1, 2] and sorted(r) == [1, 2, 3, 4]
    print("selftest", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--gcmc-edges", type=Path)
    ap.add_argument("--standard-edges", type=Path)
    ap.add_argument("--pairs", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--report", type=Path)
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()

    g = by_arm(a.gcmc_edges, {"gcmc_on-rep1": "ddg_gcmc_rep1"})
    s = by_arm(a.standard_edges, {"fep-runs-rep1": "ddg_std_rep1", "fep-runs-rep2": "ddg_std_rep2"})
    p = by_replicate(a.pairs)
    rows, dropped = merge(g, s, p)
    rotated = rotate([r["ddg_std_rep1"] for r in rows], len(rows) // 2)
    for r, v in zip(rows, rotated):
        r[CONTROL] = v
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS + [CONTROL])
        w.writeheader()
        w.writerows(rows)
    lines = [f"edges kept: {len(rows)}", f"edges dropped for a missing run: {len(dropped)}"]
    lines += [f"  dropped {e}" for e in dropped]
    print("\n".join(lines))
    if a.report:
        a.report.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
