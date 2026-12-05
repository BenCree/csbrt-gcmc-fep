"""Is this trajectory usable? Independent checks, each reporting its own number.

WHY A MODULE RATHER THAN A CHECK PER CAMPAIGN. Every failure this project has
had from a bad trajectory was silent. A task exits 0, writes a well-formed file,
and the number inside is wrong: 20 mdCATH tasks COMPLETED in nine seconds with
every row a 404; a UMA arm wrote 15 rows with an empty energy column; 118 of
1,262 fepbench runs had the protein split across the periodic boundary with no
exception raised; a GCMC pocket that was still filling looked converged because
a rising series is flat over any short window. None of those is detectable from
a file count, and all of them are detectable from the file's own contents.

The checks are independent by design. Each one measures one thing, returns the
number it measured, and says PASS, FAIL or SKIP with a reason. A check that
cannot run because its input is absent SKIPS and says so; it never passes by
default, because a check that cannot fail is worse than no check, which is how
`check_crashes.sh` stopped being read four separate times.

WHAT IS CHECKED, AND WHAT EACH WOULD CATCH.

  water_settled     the GCMC water count still rising between the halves of
                    production. Catches a pocket part way to solvated.
  ghost_ceiling     the count sitting at `--n-ghosts`. Catches a run whose
                    insertion was capped, which is FLAT and therefore looks
                    converged to any equilibration detector.
  ligand_in_pocket  the closest ligand-to-protein heavy atom distance over the
                    run. Catches a ligand that left, and separately one that
                    was never placed in the same frame as its receptor.
  protein_whole     C-alpha extent against the box. Catches ERRORS #295, the
                    protein wrapped across the periodic boundary, where an
                    apparent ligand RMSF of 46.64 A is 0.65 A once imaged
                    correctly and nothing raises.
  energy_finite     any non-finite or absurd potential energy.
  energy_drift      the potential energy still falling through production.
                    Catches a run reported as production that is still relaxing.
  frames_complete   the frame count against what the receipt claims.
  frames_distinct   consecutive identical frames. Catches a writer that stalled.

THRESHOLDS ARE ARGUMENTS, NOT CONSTANTS. Every limit here is a judgement about
a particular campaign, so each is a parameter with its default stated in the
help text and written into the output, and a result carries the threshold it
was judged against.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
from dataclasses import dataclass, field

import numpy as np

PASS, FAIL, SKIP = "PASS", "FAIL", "SKIP"


@dataclass
class Check:
    """One measurement and its verdict. `value` is always the number measured."""
    name: str
    verdict: str
    reason: str
    value: float = float("nan")
    threshold: float = float("nan")
    extra: dict = field(default_factory=dict)


def _water_column(rows):
    if not rows:
        return None
    return next((k for k in rows[0] if "water" in k.lower() or k.lower() == "n"), None)


def _production(rows):
    marked = [r for r in rows
              if str(r.get("phase", "")).lower().startswith("prod")]
    return marked or rows


def water_settled(run, tolerance=0.5):
    """Half-to-half drift in the production water count."""
    trace = run / "trace.csv"
    if not trace.exists():
        return Check("water_settled", SKIP, "no trace.csv, the run predates --trace")
    with trace.open() as handle:
        rows = list(csv.DictReader(handle))
    key = _water_column(rows)
    if key is None:
        return Check("water_settled", SKIP, f"no water column in {list(rows[0])[:5]}"
                     if rows else "trace.csv is empty")
    counts = np.array([float(r[key]) for r in _production(rows)
                       if r[key] not in ("", "nan")])
    if len(counts) < 20:
        return Check("water_settled", SKIP, f"only {len(counts)} production cycles")
    half = len(counts) // 2
    drift = float(counts[half:].mean() - counts[:half].mean())
    verdict = PASS if abs(drift) <= tolerance else FAIL
    return Check("water_settled", verdict,
                 f"half-to-half drift {drift:+.2f} waters over {len(counts)} cycles, "
                 f"mean {counts.mean():.1f}", drift, tolerance,
                 {"mean_waters": float(counts.mean())})


def ghost_ceiling(run, margin=2.0, n_ghosts=None):
    """Did the water count reach the ghost supply? A capped run is flat."""
    trace, timing = run / "trace.csv", run / "timing.json"
    if not trace.exists():
        return Check("ghost_ceiling", SKIP, "no trace.csv")
    ghosts = float("nan")
    if timing.exists():
        record = json.loads(timing.read_text())
        ghosts = float(record.get("n_ghosts", record.get("ghosts", float("nan"))))
    # Runs made before gcmc_apo.py recorded the supply cannot be checked from
    # their own files, so the caller may state it. Supplied rather than guessed:
    # a default here would silently pass every old run against a number nobody
    # verified.
    if not math.isfinite(ghosts) and n_ghosts is not None:
        ghosts = float(n_ghosts)
    if not math.isfinite(ghosts):
        return Check("ghost_ceiling", SKIP,
                     "timing.json does not record n_ghosts, so the ceiling is "
                     "unknown and a capped run cannot be told from a full one")
    with trace.open() as handle:
        rows = list(csv.DictReader(handle))
    key = _water_column(rows)
    if key is None:
        return Check("ghost_ceiling", SKIP, "no water column in trace.csv")
    counts = np.array([float(r[key]) for r in rows if r[key] not in ("", "nan")])
    peak = float(counts.max()) if len(counts) else float("nan")
    verdict = PASS if peak <= ghosts - margin else FAIL
    return Check("ghost_ceiling", verdict,
                 f"peak {peak:.0f} waters against {ghosts:.0f} ghosts",
                 peak, ghosts - margin)


def ligand_in_pocket(topology, trajectory, limit=5.0, stride=20,
                     ligand="resname LIG and not name H*",
                     protein="protein and not name H*"):
    """Closest ligand-protein heavy atom distance, over the run."""
    import warnings

    try:
        import MDAnalysis as mda
    except ImportError:
        return Check("ligand_in_pocket", SKIP, "MDAnalysis not importable here")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(str(topology), str(trajectory))
        a = universe.select_atoms(ligand)
        b = universe.select_atoms(protein)
        if a.n_atoms == 0:
            return Check("ligand_in_pocket", SKIP,
                         f"no atoms matched {ligand!r}, this may be an apo run")
        if b.n_atoms == 0:
            return Check("ligand_in_pocket", SKIP, f"no atoms matched {protein!r}")
        worst, frames = 0.0, 0
        for index, _ in enumerate(universe.trajectory):
            if index % stride:
                continue
            delta = a.positions[:, None, :] - b.positions[None, :, :]
            worst = max(worst, float(np.sqrt((delta ** 2).sum(-1)).min()))
            frames += 1
    verdict = PASS if worst <= limit else FAIL
    return Check("ligand_in_pocket", verdict,
                 f"worst closest contact {worst:.2f} A over {frames} sampled frames",
                 worst, limit)


def protein_whole(topology, trajectory, ratio=1.5, stride=50):
    """C-alpha extent against the exact triclinic minimum image.

    ERRORS #295: 118 of 1,262 fepbench runs have the protein split across the
    boundary, C-alpha extent 106.6 A inside a 90.5 A box, and nothing raises.
    The orthorhombic correction looks like a fix and is not, because the boxes
    are triclinic; `minimize_vectors` is exact.
    """
    import warnings

    try:
        import MDAnalysis as mda
        from MDAnalysis.lib.distances import minimize_vectors
    except ImportError:
        return Check("protein_whole", SKIP, "MDAnalysis not importable here")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(str(topology), str(trajectory))
        alpha = universe.select_atoms("protein and name CA")
        if alpha.n_atoms < 3:
            return Check("protein_whole", SKIP,
                         f"only {alpha.n_atoms} C-alpha selected")
        raw, imaged = [], []
        for index, timestep in enumerate(universe.trajectory):
            if index % stride:
                continue
            positions = alpha.positions
            raw.append(float(np.ptp(positions, axis=0).max()))
            box = timestep.dimensions
            if box is None:
                continue
            anchor = positions[0]
            whole = anchor + minimize_vectors(positions - anchor, box=box)
            imaged.append(float(np.ptp(whole, axis=0).max()))
    if not imaged:
        return Check("protein_whole", SKIP, "the trajectory carries no box")
    worst, reference = float(np.max(raw)), float(np.median(imaged))
    verdict = PASS if worst <= ratio * reference else FAIL
    return Check("protein_whole", verdict,
                 f"raw extent up to {worst:.1f} A against {reference:.1f} A after "
                 f"the exact triclinic minimum image", worst, ratio * reference)


def _state_rows(run):
    for name in ("state.csv", "openmm_state.csv", "log.csv"):
        path = run / name
        if path.exists():
            with path.open() as handle:
                return list(csv.DictReader(handle)), name
    return None, None


def _energy_column(rows):
    for key in rows[0]:
        low = key.lower()
        if "potential" in low and "energy" in low:
            return key
    return next((k for k in rows[0] if "energy" in k.lower()), None)


def energy_finite(run, absurd=1e7):
    """Non-finite or absurd potential energies."""
    rows, name = _state_rows(run)
    if rows is None:
        return Check("energy_finite", SKIP, "no state.csv")
    key = _energy_column(rows)
    if key is None:
        return Check("energy_finite", SKIP, f"no energy column in {name}")
    values = np.array([float(r[key]) if r[key] not in ("", "nan") else np.nan
                       for r in rows])
    bad = int((~np.isfinite(values)).sum() + (np.abs(values) > absurd).sum())
    verdict = PASS if bad == 0 else FAIL
    return Check("energy_finite", verdict,
                 f"{bad} of {len(values)} rows non-finite or beyond "
                 f"{absurd:g} in {name}", float(bad), 0.0,
                 {"median_energy": float(np.nanmedian(values))})


def energy_drift(run, tolerance_sd=1.0):
    """Is the potential energy still falling through production?

    Judged in units of its own standard deviation rather than in kJ/mol,
    because the absolute size depends entirely on how many atoms are in the
    system and a fixed threshold would pass every large system and fail every
    small one.
    """
    rows, name = _state_rows(run)
    if rows is None:
        return Check("energy_drift", SKIP, "no state.csv")
    key = _energy_column(rows)
    if key is None:
        return Check("energy_drift", SKIP, f"no energy column in {name}")
    values = np.array([float(r[key]) for r in rows if r[key] not in ("", "nan")])
    values = values[np.isfinite(values)]
    if len(values) < 20:
        return Check("energy_drift", SKIP, f"only {len(values)} usable rows")
    half = len(values) // 2
    spread = float(values.std(ddof=1))
    if spread == 0:
        return Check("energy_drift", FAIL, "the energy is constant, which no "
                     "thermostatted run produces", 0.0, tolerance_sd)
    drift = float((values[half:].mean() - values[:half].mean()) / spread)
    verdict = PASS if abs(drift) <= tolerance_sd else FAIL
    return Check("energy_drift", verdict,
                 f"half-to-half shift {drift:+.2f} standard deviations "
                 f"({spread:.1f} per row) over {len(values)} rows",
                 drift, tolerance_sd)


def frames_complete(run, topology, trajectory, tolerance=0.02):
    """The frame count against what the receipt claims it should be."""
    import warnings

    receipt = run / "receipt.json"
    if not receipt.exists():
        return Check("frames_complete", SKIP, "no receipt.json to check against")
    expected = json.loads(receipt.read_text()).get("n_frames")
    if expected is None:
        return Check("frames_complete", SKIP, "receipt.json has no n_frames")
    try:
        import MDAnalysis as mda
    except ImportError:
        return Check("frames_complete", SKIP, "MDAnalysis not importable here")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found = len(mda.Universe(str(topology), str(trajectory)).trajectory)
    shortfall = (expected - found) / expected
    verdict = PASS if abs(shortfall) <= tolerance else FAIL
    return Check("frames_complete", verdict,
                 f"{found} frames against {expected} claimed by the receipt",
                 float(found), float(expected))


def frames_distinct(topology, trajectory, stride=1, limit=0):
    """Consecutive identical frames, which mean the writer stalled."""
    import warnings

    try:
        import MDAnalysis as mda
    except ImportError:
        return Check("frames_distinct", SKIP, "MDAnalysis not importable here")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(str(topology), str(trajectory))
        previous, repeats, seen = None, 0, 0
        for index, _ in enumerate(universe.trajectory):
            if index % stride:
                continue
            current = universe.atoms.positions.copy()
            if previous is not None and np.array_equal(previous, current):
                repeats += 1
            previous, seen = current, seen + 1
    verdict = PASS if repeats <= limit else FAIL
    return Check("frames_distinct", verdict,
                 f"{repeats} of {seen} sampled frames identical to the one before",
                 float(repeats), float(limit))


def verify(run, topology=None, trajectory=None, **thresholds):
    """Every check that can run on one directory, in a fixed order.

    A check whose input is absent SKIPS with a reason. It never passes by
    default: the distinction between "this was checked and was fine" and "this
    could not be checked" is the whole value of the table.
    """
    run = pathlib.Path(run)
    checks = [
        water_settled(run, thresholds.get("water_tolerance", 0.5)),
        ghost_ceiling(run, thresholds.get("ghost_margin", 2.0),
                      thresholds.get("n_ghosts")),
        energy_finite(run, thresholds.get("absurd_energy", 1e7)),
        energy_drift(run, thresholds.get("energy_tolerance_sd", 1.0)),
    ]
    topology = topology or next((run / n for n in ("pocket.pdb", "system.pdb",
                                                   "final.pdb")
                                 if (run / n).exists()), None)
    trajectory = trajectory or next((run / n for n in ("traj.dcd", "traj.xtc")
                                     if (run / n).exists()), None)
    if topology is None or trajectory is None:
        for name in ("ligand_in_pocket", "protein_whole", "frames_complete",
                     "frames_distinct"):
            checks.append(Check(name, SKIP, "no topology and trajectory in this "
                                "directory, so nothing structural can be checked"))
    else:
        checks.append(ligand_in_pocket(topology, trajectory,
                                       thresholds.get("contact_limit", 5.0)))
        checks.append(protein_whole(topology, trajectory,
                                    thresholds.get("extent_ratio", 1.5)))
        checks.append(frames_complete(run, topology, trajectory,
                                      thresholds.get("frame_tolerance", 0.02)))
        checks.append(frames_distinct(topology, trajectory,
                                      thresholds.get("distinct_stride", 1)))
    return checks


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True,
                        help="directory whose immediate subdirectories are runs")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--water-tolerance", type=float, default=0.5,
                        help="waters of half-to-half drift still called settled")
    parser.add_argument("--contact-limit", type=float, default=5.0,
                        help="angstrom the closest ligand-protein contact may reach")
    parser.add_argument("--energy-tolerance-sd", type=float, default=1.0,
                        help="standard deviations of half-to-half energy shift")
    parser.add_argument("--extent-ratio", type=float, default=1.5)
    parser.add_argument("--distinct-stride", type=int, default=1)
    parser.add_argument("--strict", action="store_true",
                        help="exit 1 if any check FAILS. Without it the table "
                             "is written and the exit code is 0, because the "
                             "failures ARE the output of this rule and a rule "
                             "that dies cannot write them. Use --strict where "
                             "a failure must stop something, the way "
                             "`claimcheck.grading --check` is used.")
    parser.add_argument("--n-ghosts", type=int, default=None,
                        help="the ghost supply, for runs whose timing.json "
                             "predates it being recorded. Without it the "
                             "ceiling check SKIPS rather than guessing.")
    args = parser.parse_args()

    root = pathlib.Path(args.root)
    if not root.is_dir():
        print(f"FAIL: {root} does not exist")
        return 1
    runs = sorted(d for d in root.iterdir() if d.is_dir())
    if not runs:
        print(f"FAIL: no run directories under {root}")
        return 1

    rows = []
    for run in runs:
        for check in verify(run, water_tolerance=args.water_tolerance,
                            contact_limit=args.contact_limit,
                            energy_tolerance_sd=args.energy_tolerance_sd,
                            extent_ratio=args.extent_ratio,
                            distinct_stride=args.distinct_stride,
                            n_ghosts=args.n_ghosts):
            rows.append({"run": run.name, "check": check.name,
                         "verdict": check.verdict, "value": check.value,
                         "threshold": check.threshold, "reason": check.reason})
        print(f"  {run.name}: "
              + " ".join(f"{r['check']}={r['verdict']}"
                         for r in rows[-8:] if r["run"] == run.name), flush=True)

    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    names = sorted({r["check"] for r in rows})
    lines = [f"{len(runs)} runs under {root}", ""]
    lines.append(f"  {'check':<18}{'pass':>6}{'fail':>6}{'skip':>6}")
    for name in names:
        block = [r for r in rows if r["check"] == name]
        lines.append(f"  {name:<18}"
                     f"{sum(1 for r in block if r['verdict'] == PASS):>6}"
                     f"{sum(1 for r in block if r['verdict'] == FAIL):>6}"
                     f"{sum(1 for r in block if r['verdict'] == SKIP):>6}")
    failures = [r for r in rows if r["verdict"] == FAIL]
    if failures:
        lines.append("")
        lines.append("FAILURES, which are defects and not a backlog:")
        for r in failures:
            lines.append(f"  {r['run']} {r['check']}: {r['reason']}")
    skipped = [r for r in rows if r["verdict"] == SKIP]
    if skipped:
        lines.append("")
        lines.append(f"{len(skipped)} checks could not run. A skip is not a pass:")
        for reason in sorted({r["reason"] for r in skipped}):
            lines.append(f"  {sum(1 for r in skipped if r['reason'] == reason):>4}x "
                         f"{reason}")
    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 1 if (failures and args.strict) else 0


if __name__ == "__main__":
    sys.exit(main())
