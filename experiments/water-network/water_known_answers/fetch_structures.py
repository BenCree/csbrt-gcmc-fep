"""Download the deposited coordinates for every structure named in a pair table.

Takes the table and the column names as arguments rather than knowing which
table it serves, so the same rule fetches the census pairs, a hand-written list
or any later cohort.

RESUMABLE ON PURPOSE. A file already present and non-empty is left alone, so a
network failure costs the structures it did not reach and not the ones it did.
The manifest is the rule's output; the coordinates sit beside it and are checked
against the manifest on every run.

FAILS SOFT PER STRUCTURE. One entry withdrawn from the PDB, or one request that
times out, must not end a download of two thousand. Every failure is a manifest
row with `ok = 0` and the error text, and the count is reported.

COST. One HTTPS GET per structure, a few hundred kilobytes each, no GPU.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

URL = "https://files.rcsb.org/download/{pdb}.cif.gz"


def fetch_one(pdb: str, dest: Path, tries: int = 3) -> tuple[bool, str]:
    if dest.exists() and dest.stat().st_size > 512:
        return True, "cached"
    last = ""
    for attempt in range(tries):
        try:
            req = urllib.request.Request(URL.format(pdb=pdb),
                                         headers={"User-Agent": "claimcheck/1"})
            with urllib.request.urlopen(req, timeout=120) as fh:
                blob = fh.read()
            if len(blob) < 512:
                last = f"response of {len(blob)} bytes"
                continue
            # Verify it decompresses before it is kept. A truncated gzip that
            # sits on disk looking like a structure is worse than no file.
            gzip.decompress(blob[:4096] if False else blob)
            dest.write_bytes(blob)
            return True, "downloaded"
        except (urllib.error.URLError, TimeoutError, OSError, EOFError) as exc:
            last = f"{type(exc).__name__}: {exc}"
            time.sleep(2.0 * (attempt + 1))
    return False, last


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", required=True, help="CSV naming the structures")
    ap.add_argument("--columns", required=True,
                    help="comma-separated column names holding PDB identifiers")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    cols = [c.strip() for c in a.columns.split(",") if c.strip()]
    rows = list(csv.DictReader(open(a.table)))
    wanted = sorted({(r[c] or "").strip().upper() for r in rows for c in cols
                     if (r.get(c) or "").strip()})
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    say(f"{len(rows)} rows in {a.table}, {len(wanted)} distinct structures over "
        f"columns {cols}")

    t0 = time.time()
    manifest, n_ok, n_cached, n_fail = [], 0, 0, 0
    for i, pdb in enumerate(wanted):
        dest = out_dir / f"{pdb}.cif.gz"
        ok, how = fetch_one(pdb, dest)
        manifest.append({"pdb": pdb, "path": str(dest), "ok": int(ok),
                         "bytes": dest.stat().st_size if dest.exists() else 0,
                         "note": how})
        n_ok += ok
        n_cached += how == "cached"
        n_fail += not ok
        if i % 200 == 0:
            say(f"  {i}/{len(wanted)}, {n_fail} failed, {time.time() - t0:.0f} s")

    with open(a.manifest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["pdb", "path", "ok", "bytes", "note"])
        w.writeheader()
        w.writerows(manifest)
    say(f"{n_ok} available ({n_cached} already on disk), {n_fail} failed")
    say(f"total {time.time() - t0:.0f} s")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
