#!/usr/bin/env python3
"""Two-sided acceptance checker for the Stage B 3-receptor GCI slice on thira.

Verifies per window and per sweep:
  1. gci_window.complete.json exists and status == "completed"
  2. handoff.zero_interaction_waters == 0
  3. minimum_ghost_pool > 0
  4. |adams_value_from_loch - target_b| <= 1e-5
  5. 36/36 windows present per receptor sweep
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

EXPECTED_RECEPTORS = ("thrombin", "hsp90_kung", "taf12")
EXPECTED_WINDOWS = 36


def check_window_dir(wdir: Path) -> tuple[bool, str]:
    """Validate one completed GCI window directory."""
    comp_path = wdir / "gci_window.complete.json"
    if not comp_path.is_file():
        return False, f"{wdir}: missing gci_window.complete.json"
    try:
        comp = json.loads(comp_path.read_text())
    except Exception as exc:
        return False, f"{comp_path}: invalid JSON ({exc})"

    if comp.get("status") != "completed":
        return False, f"{comp_path}: status={comp.get('status')!r} != 'completed'"

    details = comp.get("details")
    payload = details if isinstance(details, dict) else comp
    handoff = payload.get("handoff")
    if not isinstance(handoff, dict):
        return False, f"{comp_path}: missing handoff metadata"
    if int(handoff.get("zero_interaction_waters", -1)) != 0:
        return False, f"{comp_path}: zero_interaction_waters={handoff.get('zero_interaction_waters')!r} != 0"

    win = payload.get("window")
    if not isinstance(win, dict):
        return False, f"{comp_path}: missing window metadata"
    min_ghost = int(win.get("minimum_ghost_pool", -1))
    if min_ghost <= 0:
        return False, f"{comp_path}: minimum_ghost_pool={min_ghost} <= 0"

    if "target_b" not in win or "adams_value_from_loch" not in win:
        return False, f"{comp_path}: missing target_b or adams_value_from_loch"
    target_b = float(win["target_b"])
    adams_loch = float(win["adams_value_from_loch"])
    if abs(adams_loch - target_b) > 1.0e-5:
        return False, f"{comp_path}: |adams_value_from_loch - target_b| = {abs(adams_loch - target_b):.3e} > 1e-5"

    return True, "ok"


def check_slice_root(runs_root: Path, receptors: Sequence[str] = EXPECTED_RECEPTORS) -> tuple[bool, list[str]]:
    """Verify all 36 windows for each receptor under runs_root."""
    errors: list[str] = []
    for rec in receptors:
        rec_dir = runs_root / rec
        if not rec_dir.is_dir():
            errors.append(f"Missing receptor directory: {rec_dir}")
            continue
        found_ok = 0
        for widx in range(EXPECTED_WINDOWS):
            wdir = rec_dir / f"window_{widx:02d}"
            ok, msg = check_window_dir(wdir)
            if not ok:
                errors.append(msg)
            else:
                found_ok += 1
        if found_ok != EXPECTED_WINDOWS:
            errors.append(f"{rec}: {found_ok}/{EXPECTED_WINDOWS} valid windows")
    return len(errors) == 0, errors


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs-root", type=Path, required=True)
    ap.add_argument("--receptors", nargs="+", default=list(EXPECTED_RECEPTORS))
    args = ap.parse_args(argv)

    ok, errors = check_slice_root(args.runs_root, args.receptors)
    if not ok:
        for err in errors[:30]:
            print(f"FAIL: {err}", file=sys.stderr)
        print(f"Acceptance check FAILED with {len(errors)} error(s).", file=sys.stderr)
        return 1
    print(f"Acceptance check PASSED: {len(args.receptors)}x{EXPECTED_WINDOWS} windows verified under {args.runs_root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
