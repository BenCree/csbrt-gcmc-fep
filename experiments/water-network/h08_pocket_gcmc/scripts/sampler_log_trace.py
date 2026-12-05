#!/usr/bin/env python3
"""N(t) and the Monte Carlo counters, per cycle, from the Loch sampler's own report.

WHAT THIS RECOVERS AND WHY IT IS NOT THE TRAJECTORY.
`ev71_loch_common.print_sampler` writes one line per cycle to stdout:

    Production 7/2500: sphere_waters=52 move_calls=7 accepted_transitions=31 \
insertions=19 deletions=12

Five numbers, all of them from the sampler rather than from the trajectory:

  `sphere_waters`         `GCMCSampler.num_waters()`, "the number of waters in the GCMC
                          region" (loch/_sampler.py:915). THIS IS N(t), reported every cycle,
                          by the sampler itself. It is independent of any geometric count made
                          afterwards from the DCD, which is what makes the two together a
                          known-answer claim rather than one number quoted twice.
  `move_calls`            how many times `sampler.move()` has been called.
  `accepted_transitions`  `num_accepted_moves()`, the accepted Monte Carlo transitions.
  `insertions`            `num_insertions()`, "the number of accepted insertions"
                          (loch/_sampler.py:1033), cumulative.
  `deletions`             `num_deletions()`, "the number of accepted deletions"
                          (loch/_sampler.py:1045), cumulative.

The last two are what `bestpractices/monte_carlo` check `mc-05` asks for, "exchange and
diffusion separated": the per-cycle rise in insertions plus deletions is water exchanged BY AN
ACCEPTED GRAND-CANONICAL MOVE, while the per-frame change in a geometric sphere count from the
trajectory is that plus water that walked across the sphere boundary. Neither number alone
separates them; the pair does.

`mc-04` IS NOT CLOSED BY THIS FILE AND THE COLUMN IS NAMED SO THAT NOBODY READS IT AS THOUGH IT
WERE. Loch computes its own acceptance rate at loch/_sampler.py:1031 as
`self._num_accepted_attempts / (self._num_moves * self._num_attempts)`, which confirms the
denominator used here is right: `_num_moves` is the cycle count and `_num_attempts` the
attempts per cycle, so `cycles * attempts_per_cycle` is the attempt total and
`--attempts-per-cycle` is required rather than inferred. BUT THE NUMERATOR IS A DIFFERENT
COUNTER. Loch's rate uses `_num_accepted_attempts`, exposed as `num_accepted_attempts()`, and
`print_sampler` emits `num_accepted_moves()` instead. The column below is therefore
`accepted_transitions_per_attempt` and not an acceptance rate; reporting the acceptance rate
needs `num_accepted_attempts()` added to `print_sampler`, which is a change to the owner's
pipeline.

THE ARRAY IS SAVED. `ev71_density_sites.py` computed this quantity for every frame of 192 runs
and wrote a minimum, a mean and a maximum (lines 749 to 753); `pipeline_utils.ghost_history`
does the same to the ghost record. This script writes every value.

NOTHING IS JUDGED HERE. It writes a table; the verdicts are claimcheck's.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import re

#: The exact line `print_sampler` emits. The stage label and the cycle counter are part of it,
#: so UVT1, UVT2 and Production lines interleaved in one log are told apart by content and
#: never by position.
SAMPLER_LINE = re.compile(
    r"^(?P<stage>[A-Za-z0-9_]+) (?P<cycle>\d+)/(?P<total>\d+): "
    r"sphere_waters=(?P<sphere_waters>\d+) "
    r"move_calls=(?P<move_calls>\d+) "
    r"accepted_transitions=(?P<accepted_transitions>\d+) "
    r"insertions=(?P<insertions>\d+) "
    r"deletions=(?P<deletions>\d+)\s*$"
)

FIELDS = [
    "arm",
    "stage",
    "frame",
    "cycle",
    "time_ps",
    "n_sphere_loch",
    "move_calls",
    "accepted_transitions",
    "insertions",
    "deletions",
    "n_gcmc_exchange",
    "d_accepted_transitions",
    "attempts_cumulative",
    "accepted_transitions_per_attempt",
    "seed",
]


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True, help="The run's stdout")
    parser.add_argument(
        "--stage",
        required=True,
        help="The stage label to take, exactly as print_sampler writes it: UVT1, UVT2 or Production",
    )
    parser.add_argument("--arm", required=True)
    parser.add_argument(
        "--expect-cycles",
        type=int,
        required=True,
        help="Cycles the protocol declares. A short log is a truncated run and is refused here.",
    )
    parser.add_argument(
        "--attempts-per-cycle",
        type=int,
        required=True,
        help="GCMC attempts per cycle, for the acceptance rate. Declared, never inferred.",
    )
    parser.add_argument("--ps-per-frame", type=float, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = options()
    rows: list[dict[str, object]] = []
    previous_insertions = 0
    previous_deletions = 0
    previous_accepted = 0
    seen_cycles: list[int] = []
    declared_total: set[int] = set()

    for line in opt.log.read_text(errors="replace").splitlines():
        match = SAMPLER_LINE.match(line.strip())
        if match is None or match.group("stage") != opt.stage:
            continue
        cycle = int(match.group("cycle"))
        declared_total.add(int(match.group("total")))
        insertions = int(match.group("insertions"))
        deletions = int(match.group("deletions"))
        accepted = int(match.group("accepted_transitions"))
        attempts = cycle * opt.attempts_per_cycle
        frame = cycle - 1
        rows.append(
            {
                "arm": opt.arm,
                "stage": opt.stage,
                "frame": frame,
                "cycle": cycle,
                "time_ps": f"{frame * opt.ps_per_frame:.4f}",
                "n_sphere_loch": int(match.group("sphere_waters")),
                "move_calls": int(match.group("move_calls")),
                "accepted_transitions": accepted,
                "insertions": insertions,
                "deletions": deletions,
                "n_gcmc_exchange": (insertions - previous_insertions)
                + (deletions - previous_deletions),
                "d_accepted_transitions": accepted - previous_accepted,
                "attempts_cumulative": attempts,
                "accepted_transitions_per_attempt": f"{accepted / attempts:.8f}"
                if attempts
                else "",
                "seed": opt.seed,
            }
        )
        seen_cycles.append(cycle)
        previous_insertions = insertions
        previous_deletions = deletions
        previous_accepted = accepted

    if not rows:
        raise ValueError(
            f"No {opt.stage} sampler lines in {opt.log}. print_sampler writes one per cycle to "
            "stdout; if the log is empty of them the stage did not run or its stdout was not "
            "captured."
        )
    if seen_cycles != list(range(1, len(seen_cycles) + 1)):
        raise ValueError(
            f"{opt.stage} cycle numbers in {opt.log} are not 1..n without gaps; a resumed or "
            "concatenated log cannot be read as one chain."
        )
    if len(rows) != opt.expect_cycles:
        raise ValueError(
            f"{opt.log} holds {len(rows)} {opt.stage} cycles; the protocol declares "
            f"{opt.expect_cycles}. A truncated run is quarantined, never trimmed to fit."
        )

    opt.trace.parent.mkdir(parents=True, exist_ok=True)
    with opt.trace.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    final = rows[-1]
    total_attempts = int(final["attempts_cumulative"])
    summary = {
        "arm": opt.arm,
        "stage": opt.stage,
        "log": str(opt.log.resolve()),
        "trace": str(opt.trace.resolve()),
        "cycles": len(rows),
        "declared_total_in_log": sorted(declared_total),
        "attempts_per_cycle": opt.attempts_per_cycle,
        "total_attempts": total_attempts,
        "accepted_transitions_total": int(final["accepted_transitions"]),
        "accepted_insertions_total": int(final["insertions"]),
        "accepted_deletions_total": int(final["deletions"]),
        "accepted_transitions_per_attempt": int(final["accepted_transitions"]) / total_attempts,
        "mc_04_acceptance_rate": None,
        "mc_04_note": (
            "NOT MEASURED. Loch's own acceptance rate (loch/_sampler.py:1031) divides "
            "num_accepted_attempts() by cycles * attempts_per_cycle, and print_sampler emits "
            "num_accepted_moves() instead, which is a different counter. "
            "accepted_transitions_per_attempt above is that different counter over the same "
            "denominator and must not be quoted as an acceptance rate. Closing mc-04 needs "
            "num_accepted_attempts() added to print_sampler."
        ),
        "n_sphere_loch_first": int(rows[0]["n_sphere_loch"]),
        "n_sphere_loch_last": int(final["n_sphere_loch"]),
        "seed": opt.seed,
        "ps_per_frame": opt.ps_per_frame,
        "counter_sources": {
            "n_sphere_loch": "loch GCMCSampler.num_waters(), waters in the GCMC region",
            "insertions": "loch GCMCSampler.num_insertions(), accepted insertions, cumulative",
            "deletions": "loch GCMCSampler.num_deletions(), accepted deletions, cumulative",
            "accepted_transitions": "loch GCMCSampler.num_accepted_moves()",
        },
        "note": (
            "n_gcmc_exchange is water exchanged by an ACCEPTED grand-canonical move in this "
            "cycle. A geometric per-frame count from the trajectory also contains water that "
            "diffused across the sphere boundary; the two together are what monte_carlo/mc-05 "
            "means by separating exchange from diffusion. No threshold is applied here."
        ),
    }
    opt.summary.parent.mkdir(parents=True, exist_ok=True)
    opt.summary.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
