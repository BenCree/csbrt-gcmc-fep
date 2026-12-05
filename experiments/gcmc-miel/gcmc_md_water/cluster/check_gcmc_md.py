"""Acceptance check for GCMC-then-MD: reads each run's own trace, timing and MD log.

A receptor FAILS if the GCMC run did not finish its production cycles, reached
the ghost ceiling, or the MD log holds fewer rows than md_ps / interval. It is
reported UNSETTLED, not failed, when the production water count still drifts by
more than 0.5 waters between halves: that is a result the analysis quarantines
by name, not a broken run.

    python check_gcmc_md.py --root /work/ben/gcmc_md_water/runs [--codes 2XB8]
"""
import argparse
import csv
import json
import sys
from pathlib import Path


def check(d: Path, n_prod=500, n_ghosts=200, tol=0.5):
    t = d / "timing.json"
    if not t.is_file():
        return "FAIL", "no timing.json, the run did not finish"
    timing = json.loads(t.read_text())
    rows = list(csv.DictReader((d / "trace.csv").open())) if (d / "trace.csv").is_file() else []
    key = next((k for k in (rows[0] if rows else {}) if "water" in k.lower() or k.lower() in ("n", "count")), None)
    prod = [float(r[key]) for r in rows if key and str(r.get("phase", "")).startswith("prod")]
    if len(prod) < n_prod:
        return "FAIL", f"{len(prod)} production cycles of {n_prod}"
    if max(prod) >= n_ghosts - 1:
        return "FAIL", f"water count reached the ghost ceiling ({max(prod):.0f})"
    md_ps, every = float(timing.get("md_ps", 0)), float(timing.get("md_interval_ps", 10))
    want = int(round(md_ps / every))
    log = d / "md.log"
    n_log = sum(1 for line in log.open() if not line.startswith("#")) if log.is_file() else 0
    if want == 0 or n_log < want:
        return "FAIL", f"MD log has {n_log} frames of {want}"
    for f in ("md.dcd", "md_start.pdb", "md_ghosts.json", "sites.csv"):
        if not (d / f).is_file() or (d / f).stat().st_size == 0:
            return "FAIL", f"missing {f}"
    half = len(prod) // 2
    drift = sum(prod[half:]) / (len(prod) - half) - sum(prod[:half]) / half
    detail = (f"{n_log} MD frames, production mean {sum(prod) / len(prod):.1f} waters, drift {drift:+.2f}; "
              f"GCMC {timing.get('seconds_equil', 0) + timing.get('seconds_production', 0):.0f} s, "
              f"MD {timing.get('seconds_md', 0):.0f} s")
    eq = timing.get("equil_settled")
    detail = (f"equilibration {timing.get('n_equil_cycles_run', '?')} cycles "
              f"({'settled' if eq else 'NOT settled, cap reached' if eq is False else 'fixed length'}); " + detail)
    return ("UNSETTLED" if abs(drift) > tol or eq is False else "OK"), detail


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--codes", default=None)
    ap.add_argument("--n-prod", type=int, default=500)
    a = ap.parse_args()
    codes = a.codes.split(",") if a.codes else sorted(p.name for p in a.root.iterdir() if p.is_dir())
    fails = 0
    for c in codes:
        status, detail = check(a.root / c, n_prod=a.n_prod)
        fails += status == "FAIL"
        print(f"{status} {c}: {detail}")
    print(f"{len(codes) - fails} of {len(codes)} complete")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
