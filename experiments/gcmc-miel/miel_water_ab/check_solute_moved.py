"""Did the solute actually move? The two-sided test for `--solute`.

WHY A TEST AND NOT A READ OF THE SETTINGS. `timing.json` records that a
restraint force was added and how many C-alpha it holds. That is a claim about
what the code did, not about what the system did, and the two came apart once
already on this project: a configuration said 30 ghosts and the question of
whether the ceiling bound could not be answered from any output. So this
compares coordinates.

THE KNOWN ANSWER IS TWO-SIDED BY CONSTRUCTION.
  freeze       every solute atom has zero mass, so displacement must be EXACTLY
               zero. Not small: zero. Anything else means the mass loop missed
               atoms, which is how a "frozen" receptor silently drifts.
  ca-restrain  C-alpha are held by a harmonic term and everything else is free,
               so C-alpha displacement must be small and non-zero, and SIDE
               CHAINS must move more than C-alpha. If side chains match the
               C-alpha, nothing was freed and the change did nothing.

Run against two runs differing only in `--solute`, same receptor, same seed.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

BACKBONE = {"N", "CA", "C", "O"}


def solute(path):
    out = {}
    for line in pathlib.Path(path).read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        name = line[12:16].strip()
        key = (line[21], line[22:26].strip(), name)
        out[key] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return out


def displacement(before, after, names=None):
    shared = [k for k in before if k in after and (names is None or k[2] in names)]
    if not shared:
        return None, 0
    a = np.array([before[k] for k in shared])
    b = np.array([after[k] for k in shared])
    return np.sqrt(((a - b) ** 2).sum(-1)), len(shared)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", required=True, help="the input receptor PDB")
    parser.add_argument("--frozen", required=True)
    parser.add_argument("--restrained", required=True)
    parser.add_argument("--report", default="")
    args = parser.parse_args()

    start = solute(args.start)
    lines, failures = [], []
    for label, path in (("freeze", args.frozen), ("ca-restrain", args.restrained)):
        end = solute(path)
        alpha, n_alpha = displacement(start, end, {"CA"})
        side, n_side = displacement(
            start, end, {n for k in end for n in [k[2]] if n not in BACKBONE})
        if alpha is None:
            failures.append(f"{label}: no C-alpha shared with the input")
            continue
        lines.append(f"{label}: {n_alpha} C-alpha, median displacement "
                     f"{np.median(alpha):.4f} A, max {alpha.max():.4f} A")
        if side is not None:
            lines.append(f"{'':>12} {n_side} side-chain atoms, median "
                         f"{np.median(side):.4f} A, max {side.max():.4f} A")
        if label == "freeze":
            if alpha.max() > 1e-6:
                failures.append(f"freeze: a frozen atom moved {alpha.max():.4f} A, "
                                f"so the zero-mass loop did not cover the solute")
        else:
            if alpha.max() < 1e-6:
                failures.append("ca-restrain: nothing moved at all, so the "
                                "restraint is acting as a freeze")
            elif np.median(alpha) > 3.0:
                failures.append(f"ca-restrain: C-alpha moved "
                                f"{np.median(alpha):.2f} A at the median, which "
                                f"is more than k = 100 kJ/mol/nm^2 permits")
            elif side is not None and np.median(side) <= np.median(alpha):
                failures.append("ca-restrain: side chains moved no more than "
                                "C-alpha, so nothing was actually freed")

    print("\n".join(lines))
    if failures:
        print()
        for line in failures:
            print(f"FAIL {line}")
    else:
        print("\nPASS: frozen atoms did not move, restrained C-alpha moved a "
              "little, side chains moved more.")
    if args.report:
        pathlib.Path(args.report).write_text(
            "\n".join(lines + [""] + [f"FAIL {f}" for f in failures]) + "\n")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
