#!/usr/bin/env python3
"""Acceptance checker for gci_hyperparam_calibration runs on thira (local or via ssh)."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
from typing import Sequence


def _check_bulk_seed(bulk_dir: Path, seed_idx: int) -> list[str]:
    errs: list[str] = []
    sdir = bulk_dir / f"seed_{seed_idx:02d}"
    done = sdir / "bulk_seed_done.json"
    if not done.is_file():
        return [f"Missing {done}"]
    data = json.loads(done.read_text())
    if data.get("status") != "completed":
        errs.append(f"{done}: status={data.get('status')!r}")
    for arm, prefix in (("restrained", "bulk_res"), ("permeable", "bulk_perm")):
        for w in range(36):
            wdir = sdir / arm / f"window_{w:02d}"
            tjson = wdir / f"{prefix}_titration.json"
            tcsv = wdir / f"{prefix}_titration.csv"
            comp = wdir / "gci_window.complete.json"
            if not (tjson.is_file() and tcsv.is_file() and comp.is_file()):
                errs.append(f"{wdir}: missing output files")
                continue
            tj = json.loads(tjson.read_text())
            if int(tj.get("minimum_ghost_pool", 0)) < 1:
                errs.append(f"{tjson}: minimum_ghost_pool={tj.get('minimum_ghost_pool')}")
    return errs


def _check_hs001_mode(hs_dir: Path, seed_idx: int, mode: str) -> list[str]:
    errs: list[str] = []
    sdir = hs_dir / f"seed_{seed_idx:02d}"
    if mode in ("neq_fast", "neq_slow"):
        mdir = sdir / mode
        done = mdir / "done.json"
        if not done.is_file():
            return [f"Missing {done}"]
        if json.loads(done.read_text()).get("status") != "completed":
            errs.append(f"{done}: incomplete status")
        for fname in ("fwd_ramp.csv", "rev_ramp.csv"):
            fpath = mdir / fname
            if not fpath.is_file():
                errs.append(f"Missing {fpath}")
                continue
            with fpath.open(newline="") as fh:
                rows = list(csv.DictReader(fh))
            exp_rows = 36 * (5 if mode == "neq_fast" else 25)
            if len(rows) != exp_rows:
                errs.append(f"{fpath}: expected {exp_rows} rows, got {len(rows)}")
    elif mode == "grid_05":
        done = sdir / "grid_05_done.json"
        if not done.is_file():
            return [f"Missing {done}"]
        for tag in ("c05_400", "c05_2000"):
            for w in range(8):
                wdir = sdir / f"grid_{tag}" / f"window_{w:02d}"
                if not (wdir / "gci_window.complete.json").is_file():
                    errs.append(f"Missing {wdir}/gci_window.complete.json")
    else:
        tag = "c80_400" if mode == "grid_80_400" else "c80_2000"
        mdir = sdir / f"grid_{tag}"
        done = mdir / "done.json"
        if not done.is_file():
            return [f"Missing {done}"]
        if json.loads(done.read_text()).get("status") != "completed":
            errs.append(f"{done}: incomplete status")
        for w in range(8):
            wdir = mdir / f"window_{w:02d}"
            if not (wdir / "gci_window.complete.json").is_file():
                errs.append(f"Missing {wdir}/gci_window.complete.json")
    return errs


def check_work_dir(work_dir: Path, task_ids: Sequence[int]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    runs = work_dir / "runs"
    for tid in task_ids:
        if tid < 8:
            errors.extend(_check_bulk_seed(runs / "bulk", tid))
        elif tid < 16:
            errors.extend(_check_hs001_mode(runs / "hs001", tid - 8, "neq_fast"))
        elif tid < 24:
            errors.extend(_check_hs001_mode(runs / "hs001", tid - 16, "neq_slow"))
        elif tid < 32:
            errors.extend(_check_hs001_mode(runs / "hs001", tid - 24, "grid_05"))
        elif tid < 40:
            errors.extend(_check_hs001_mode(runs / "hs001", tid - 32, "grid_80_400"))
        else:
            errors.extend(_check_hs001_mode(runs / "hs001", tid - 40, "grid_80_2000"))
    return len(errors) == 0, errors


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--tasks", default="0-47")
    args = ap.parse_args(argv)

    if "-" in args.tasks:
        lo, hi = [int(x) for x in args.tasks.split("-", 1)]
        tids = list(range(lo, hi + 1))
    else:
        tids = [int(x) for x in args.tasks.split(",") if x.strip()]

    ok, errs = check_work_dir(args.work_dir, tids)
    if not ok:
        for e in errs[:30]:
            print(f"FAIL: {e}", file=sys.stderr)
        print(f"Total errors: {len(errs)}", file=sys.stderr)
        return 1
    print(f"Calibration acceptance check PASSED for {len(tids)} tasks under {args.work_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
