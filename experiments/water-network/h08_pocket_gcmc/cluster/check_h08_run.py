#!/usr/bin/env python3
"""Acceptance check for one H08 GCMC arm. Exit 0 only if the run's own files say it finished.

READS CONTENT, NEVER A FILE COUNT. Two checks in this lab have failed by looking for a bare
float where the pipeline writes strings with units, and a task can exit 0 having written a
well-formed file full of failures. Every test below reads a value out of a file the run wrote
and compares it to a number the protocol declared.

  1. `production.complete.json` has `status == "completed"`. The pipeline writes the marker
     only after its own arithmetic passes, and `invalidate_checkpoint` removes it first, so a
     stale marker from an earlier attempt cannot be mistaken for this one's.
  2. Its recorded `frames` equals the declared cycles, and its recorded `protocol.cycles`
     agrees. The pipeline already refuses a mismatch; this restates it from the file so a
     changed pipeline cannot quietly relax it.
  3. The ghost history has one line per cycle. `pipeline_utils.read_ghost_records` is the
     reader the pipeline uses; a line is a comma-separated list of inactive ghost indices and
     an EMPTY LINE IS A VALID RECORD meaning no ghost is switched off, which a line-counting
     check that skips blanks would miscount.
  4. ARM IDENTITY FROM CONTENT. `signature.inputs.prmtop` in the production marker is the
     sha256 of the topology the run actually consumed. It is compared against the sha256 of
     this arm's own equilibrated topology on disk. A run filed under `drop/` that consumed
     `keep/`'s topology fails here; the directory name is never the evidence.
  5. The sampler log holds one `print_sampler` line per production cycle, with the counters
     the Monte Carlo checks need. Without them there is no N(t) and no acceptance rate,
     however complete the trajectory is.
  6. `uvt1.complete.json` exists and its recorded `initial_attempts` is what was asked for,
     because the whole failing-twin claim depends on no attempt preceding the first report.

FAIL SOFT, LOUD. Every failure is printed as its own line with the number that failed and the
number expected. The check does not stop at the first one.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

SAMPLER_LINE = re.compile(
    r"^Production (\d+)/(\d+): sphere_waters=(\d+) move_calls=\d+ "
    r"accepted_transitions=(\d+) insertions=(\d+) deletions=(\d+)\s*$"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def ghost_lines(path: Path) -> int:
    """Count ghost records the way the pipeline's own reader does: an empty line is a record."""
    return len(path.read_text().splitlines())


def signature_value(signature: dict, *names: str):
    """Read one signature field under either layout the markers on disk use.

    TWO LAYOUTS EXIST AND ONLY ONE IS WRITTEN BY THE CHECKED-OUT SCRIPT. `complete_checkpoint`
    writes the `signature` dict verbatim, and the `ev71_production.py` in
    csbrt-gcmc-fep/loch_fep_pipeline builds it FLAT: `input_prmtop_sha256`, `cycles`, `seed`.
    The only finished marker on disk to read before writing this parser,
    /work/ben/ev71_nogcmc/runs/_smoke_nogcmc/x7259a/production/production.complete.json, is
    NESTED instead (`signature.inputs.prmtop`, `signature.protocol.cycles`) because it was
    written by the separate no-GCMC variant of the script. Reading that file and assuming its
    shape would have produced a check that passes on nothing this run writes. Both are
    accepted, and which one was found is recorded.
    """
    for name in names:
        node: object = signature
        for part in name.split("."):
            if not isinstance(node, dict) or part not in node:
                node = None
                break
            node = node[part]
        if node is not None:
            return node, name
    return None, None


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arm", required=True, help="drop or keep; checked, never trusted")
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--cycles", type=int, required=True)
    parser.add_argument("--uvt1-cycles", type=int, required=True)
    parser.add_argument("--initial-attempts", type=int, required=True)
    parser.add_argument("--report", type=Path, default=None)
    return parser.parse_args()


def main() -> int:
    opt = options()
    root = opt.run_root / opt.arm
    failures: list[str] = []
    observed: dict[str, object] = {"arm": opt.arm, "run_root": str(root)}

    production_marker = root / "production" / "production.complete.json"
    if not production_marker.is_file():
        failures.append(f"missing {production_marker}: production did not complete")
        marker: dict = {}
    else:
        marker = json.loads(production_marker.read_text())
        status = marker.get("status")
        observed["status"] = status
        if status != "completed":
            failures.append(f"production status is {status!r}, expected 'completed'")
        # THE KEY IS `trajectory_frames`, NOT `frames`, AND THE DIFFERENCE WOULD HAVE FAILED
        # EVERY GOOD RUN. `ev71_production.py` writes `"trajectory_frames": frames` in its
        # details dict (line 276). The only finished marker on disk to read before writing this
        # parser is the no-GCMC variant's, and that one carries `"frames"`, so a check built on
        # the file that was there to read would have refused every run of the script we
        # actually execute. Both keys are accepted and which was found is recorded.
        frames, frames_key = signature_value(marker, "trajectory_frames", "frames")
        observed["frames"] = frames
        observed["frames_read_from"] = frames_key
        if frames != opt.cycles:
            failures.append(
                f"production recorded {frames} frames under key {frames_key!r}, expected "
                f"{opt.cycles}"
            )
        recorded_cycles, where = signature_value(
            marker.get("signature", {}), "cycles", "protocol.cycles"
        )
        observed["protocol_cycles"] = recorded_cycles
        observed["protocol_cycles_read_from"] = where
        if recorded_cycles != opt.cycles:
            failures.append(
                f"production signature says cycles={recorded_cycles}, expected {opt.cycles}"
            )

    ghosts = root / "production" / "h08-gcmc-ghosts.txt"
    if not ghosts.is_file():
        failures.append(f"missing {ghosts}")
    else:
        lines = ghost_lines(ghosts)
        observed["ghost_lines"] = lines
        if lines != opt.cycles:
            failures.append(f"ghost history has {lines} records, expected {opt.cycles}")

    # Arm identity, from the sha256 the run recorded against the file on disk.
    equilibrated = root / "equilibration" / "h08_uvt2.prmtop"
    recorded, where = signature_value(
        marker.get("signature", {}), "input_prmtop_sha256", "inputs.prmtop"
    )
    observed["recorded_input_prmtop_sha256"] = recorded
    observed["input_prmtop_sha256_read_from"] = where
    if not equilibrated.is_file():
        failures.append(f"missing {equilibrated}: cannot verify which topology was run")
    elif recorded is None:
        failures.append("production marker records no input prmtop sha256")
    else:
        actual = sha256(equilibrated)
        observed["this_arm_prmtop_sha256"] = actual
        if actual != recorded:
            failures.append(
                f"production consumed a topology whose sha256 is {recorded}, but this arm's "
                f"own equilibrated topology is {actual}. The run is filed under the wrong arm "
                "or the topology changed after the run."
            )

    sampler_log = root / "production.stdout.log"
    if not sampler_log.is_file():
        failures.append(
            f"missing {sampler_log}: print_sampler writes N(t) and the accepted insertion and "
            "deletion counters to stdout and to nowhere else"
        )
    else:
        matches = [
            SAMPLER_LINE.match(line.strip())
            for line in sampler_log.read_text(errors="replace").splitlines()
        ]
        rows = [m for m in matches if m is not None]
        observed["sampler_lines"] = len(rows)
        if len(rows) != opt.cycles:
            failures.append(
                f"sampler log holds {len(rows)} production lines, expected {opt.cycles}"
            )
        if rows:
            final = rows[-1]
            observed["final_sphere_waters"] = int(final.group(3))
            observed["accepted_transitions"] = int(final.group(4))
            observed["accepted_insertions"] = int(final.group(5))
            observed["accepted_deletions"] = int(final.group(6))

    uvt1_marker = root / "equilibration" / "uvt1.complete.json"
    if not uvt1_marker.is_file():
        failures.append(f"missing {uvt1_marker}: the failing twin has no data")
    else:
        uvt1 = json.loads(uvt1_marker.read_text())
        signature = uvt1.get("signature", {})
        initial, _ = signature_value(signature, "initial_attempts", "protocol.initial_attempts")
        cycles, _ = signature_value(signature, "cycles", "protocol.cycles")
        observed["uvt1_initial_attempts"] = initial
        observed["uvt1_cycles"] = cycles
        if initial != opt.initial_attempts:
            failures.append(
                f"UVT1 ran with initial_attempts={initial}, expected {opt.initial_attempts}. "
                "Attempts made before the first reported cycle are invisible to the failing "
                "twin, which is the whole point of setting this to zero."
            )
        if cycles != opt.uvt1_cycles:
            failures.append(f"UVT1 ran {cycles} cycles, expected {opt.uvt1_cycles}")

    result = {
        "accepted": not failures,
        "failures": failures,
        "observed": observed,
    }
    text = json.dumps(result, indent=2, sort_keys=True)
    print(text)
    if opt.report is not None:
        opt.report.parent.mkdir(parents=True, exist_ok=True)
        opt.report.write_text(text + "\n")
    for failure in failures:
        print(f"FAIL {opt.arm}: {failure}", file=sys.stderr)
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
