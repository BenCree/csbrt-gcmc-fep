#!/usr/bin/env python3
"""Subagent sa_audit_s12_s22 entrypoint: audit content slides s12..s22."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from audit_slide_figures import audit_slides  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit deck content slides s12..s22.")
    parser.add_argument("--out", type=Path, default=Path("data/audit_s12_s22.csv"))
    args = parser.parse_args()
    rows = audit_slides([f"s{i:02d}" for i in range(12, 23)], args.out)
    n_pass = sum(int(r["parity_ok"]) for r in rows)
    print(f"[audit_s12_s22] audited {len(rows)} slides: parity_ok={n_pass}/{len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
