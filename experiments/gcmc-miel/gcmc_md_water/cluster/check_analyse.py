"""Acceptance for the analysis array: every receptor with an MD log has a meta
JSON whose frame count equals the MD log's rows, and non-empty site and water
tables with finite md_occupancy and stay_fraction."""
import argparse, json, sys
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--root", type=Path, required=True); a = ap.parse_args()
bad = n = 0
for run in sorted((a.root / "runs").iterdir()):
    if not (run / "md.log").is_file():
        continue
    n += 1; c = run.name; out = a.root / "analysis"
    want = sum(1 for l in (run / "md.log").open() if not l.startswith("#"))
    try:
        meta = json.loads((out / f"{c}_meta.json").read_text())
        s = pd.read_csv(out / f"{c}_sites.csv"); w = pd.read_csv(out / f"{c}_waters.csv")
        why = (f"{meta['n_frames']} frames against {want} in md.log" if meta["n_frames"] != want else
               "empty table" if len(s) == 0 or len(w) == 0 else
               "non-finite md_occupancy or stay_fraction" if s.md_occupancy.isna().any() or w.stay_fraction.isna().any()
               else None)
    except Exception as e:  # a missing or unreadable output is the failure being checked for
        why = f"{type(e).__name__}: {e}"
    if why:
        bad += 1; print(f"FAIL {c}: {why}")
print(f"{n - bad} of {n} analysed"); sys.exit(1 if bad else 0)
