#!/usr/bin/env python3
"""Print X Y Z from gci_map_centre.py JSON output."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("json_path", type=Path)
    opt = parser.parse_args()
    data = json.loads(opt.json_path.read_text(encoding="utf-8"))
    sites = data.get("sites") or []
    if not sites or not sites[0].get("usable"):
        raise SystemExit(f"No usable mapped site in {opt.json_path}")
    x, y, z = sites[0]["mapped_centre"]
    print(f"{x} {y} {z}")


if __name__ == "__main__":
    main()
