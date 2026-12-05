#!/usr/bin/env python
"""The project's own declaration, pointed at the tables of an early reading.

    python partial_context.py --context context.toml --out partial/context.toml \
        --name gcmc_docking_waters_partial_batch1 \
        --title-prefix "PARTIAL READING, docking batch 1: " \
        --map cells=data/cells_scored.csv ... --drop gcmc_runs

WHY THIS EXISTS
---------------
`claimcheck.relate` reads `<root>/context.toml` and nothing else, so the only
way to adjudicate the registered claims on a partial docking batch is a root
whose declaration names the partial tables. Writing that declaration by hand
would be a second copy of the claims, free to drift from the first. This script
DERIVES it instead: the `[[relationships]]` and `[belief]` tables are carried
over untouched and the output is refused unless they parse identical to the
original's, so no `claimed` value, estimator, or resampling unit can differ.

What does change, and nothing else: the project name and title, so a verdict
file cannot be mistaken for the complete run's; each dataset's `files`, mapped
by id; and datasets named in `--drop`, with their variables, which is refused
for any dataset a relationship reads.

Paths in `--map` are relative to the OUTPUT file's directory, because that is
the root `relate` resolves them against.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import tomllib
from pathlib import Path

HEADER = re.compile(r"^\[\[?[A-Za-z_][A-Za-z0-9_.]*\]\]?\s*$")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--context", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--name", required=True)
    p.add_argument("--title-prefix", required=True)
    p.add_argument("--map", nargs="+", required=True, metavar="ID=PATH")
    p.add_argument("--drop", nargs="*", default=[], metavar="ID")
    return p.parse_args(argv)


def blocks(text: str) -> list[str]:
    """Split TOML text into top-level table blocks, never inside a multi-line string."""
    out, cur, in_str = [], [], False
    for line in text.splitlines(keepends=True):
        if not in_str and HEADER.match(line) and cur:
            out.append("".join(cur))
            cur = []
        cur.append(line)
        if line.count('"""') % 2 == 1:
            in_str = not in_str
    if cur:
        out.append("".join(cur))
    return out


def derive(text: str, name: str, title_prefix: str, mapping: dict[str, str],
           drop: set[str]) -> str:
    orig = tomllib.loads(text)
    ids = {d["id"] for d in orig.get("datasets", [])}
    unknown = (set(mapping) | drop) - ids
    if unknown:
        raise SystemExit(f"no dataset with id {sorted(unknown)} in the declaration")
    unmapped = ids - set(mapping) - drop
    if unmapped:
        raise SystemExit(f"datasets {sorted(unmapped)} are neither mapped nor dropped")
    read = set()
    for rel in orig.get("relationships", []):
        for side in (rel["x"], rel["y"]):
            read.add(side.partition(".")[0])
    if drop & read:
        raise SystemExit(f"cannot drop {sorted(drop & read)}: a registered "
                         "relationship reads it")

    out = []
    for b in blocks(text):
        head = b.lstrip().splitlines()[0].strip() if b.strip() else ""
        if head == "[project]":
            t = tomllib.loads(b)["project"]
            b = re.sub(r'(?m)^name = ".*"$', f"name = {json.dumps(name)}", b, count=1)
            b = re.sub(r'(?m)^title = ".*"$',
                       f"title = {json.dumps(title_prefix + t['title'])}", b, count=1)
        elif head == "[[datasets]]":
            d = tomllib.loads(b)["datasets"][0]
            if d["id"] in drop:
                continue
            b, n = re.subn(r"(?m)^files = \[.*\]$",
                           f"files = {json.dumps([mapping[d['id']]])}", b)
            if n != 1:
                raise SystemExit(f"dataset {d['id']}: expected one single-line "
                                 f"`files` entry, found {n}")
        elif head == "[[variables]]":
            if tomllib.loads(b)["variables"][0]["dataset"] in drop:
                continue
        out.append(b)
    new_text = "".join(out)

    new = tomllib.loads(new_text)
    for key in ("relationships", "belief"):
        if new.get(key) != orig.get(key):
            raise SystemExit(f"the derived declaration's {key} differ from the "
                             "original's; refusing to write it")
    if new["project"]["name"] != name:
        raise SystemExit("the project name was not replaced")
    for d in new["datasets"]:
        if d["files"] != [mapping[d["id"]]]:
            raise SystemExit(f"dataset {d['id']} was not remapped")
    return new_text


def main(argv=None) -> int:
    a = parse_args(argv)
    mapping = dict(m.split("=", 1) for m in a.map)
    text = a.context.read_text()
    new = derive(text, a.name, a.title_prefix, mapping, set(a.drop))
    note = (f"# GENERATED by partial_context.py from {a.context.name}; do not edit.\n"
            "# The relationships and belief tables are the registered ones, checked\n"
            "# identical at generation; only names, titles and file paths differ.\n")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(note + new)
    root = a.out.parent
    missing = [p for p in mapping.values() if not (root / p).is_file()]
    print(f"wrote {a.out}: {len(tomllib.loads(new)['relationships'])} relationships "
          f"carried unchanged, {len(mapping)} datasets remapped, "
          f"{len(a.drop)} dropped ({', '.join(a.drop) or 'none'})")
    if missing:
        print(f"  not yet present under {root}: {', '.join(missing)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
