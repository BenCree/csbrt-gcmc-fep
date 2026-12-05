#!/usr/bin/env python3
"""Acceptance checker for EV-A71 2A HS001 B-exchange (gci_rex.py) run on thira."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

EXPECTED_WINDOWS = 36


def check_rex_dir(rex_dir: Path, prefix: str = "ev71rex") -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not rex_dir.is_dir():
        return False, [f"Missing REX directory: {rex_dir}"]
    for k in range(EXPECTED_WINDOWS):
        wdir = rex_dir / f"window_{k:02d}"
        comp = wdir / "gci_window.complete.json"
        tjson = wdir / f"{prefix}_titration.json"
        tcsv = wdir / f"{prefix}_titration.csv"
        if not comp.is_file() or not tjson.is_file() or not tcsv.is_file():
            errors.append(f"{wdir}: missing complete/titration files")
            continue
        cdata = json.loads(comp.read_text())
        if cdata.get("status") != "completed":
            errors.append(f"{comp}: status={cdata.get('status')!r}")
        tdata = json.loads(tjson.read_text())
        if int(tdata.get("minimum_ghost_pool", -1)) <= 0:
            errors.append(f"{tjson}: minimum_ghost_pool={tdata.get('minimum_ghost_pool')} <= 0")
    return len(errors) == 0, errors


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rex-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="ev71rex")
    args = ap.parse_args(argv)
    ok, errors = check_rex_dir(args.rex_dir, args.prefix)
    if not ok:
        for err in errors[:20]:
            print(f"FAIL: {err}", file=sys.stderr)
        return 1
    print(f"REX acceptance check PASSED: {EXPECTED_WINDOWS} windows verified under {args.rex_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
