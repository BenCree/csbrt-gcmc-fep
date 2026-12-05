#!/usr/bin/env python
"""What cohort of deposited waters the crystal-water recovery question needs, and what the
campaign's three arms actually recovered against a count-matched random control.

LAB BOOK (this docstring is the entry; the same six points are in LOG.md).

1. QUESTION. The campaign's recovery verdicts rest on 3, 1 and 2 deposited waters inside the 8 A
   sphere. Two things are unanswered and both are arithmetic on intervals, not new simulation.
   (a) Does the GCMC arm recover the deposited waters better than as many random points placed in
   the same accessible volume, when the comparison is made at the SAME point count for every
   occupancy floor? (b) How many deposited site waters per target would a per-target recovery
   claim need before its exact interval could separate the two? An answer either way is a number
   that decides whether the recovery question is worth more GPU time or needs a different cohort.

2. FILES, ROWS, INDEPENDENT UNITS. Inputs, all by absolute path and none copied:
   data/water_recovery_<target>.csv (one row per deposited water inside the sphere, written by the
   water_tables rule), data/gcmc_cost.csv (one row per run, carrying each arm's site count),
   data/runs/<target>/timing.json (the sphere centre and radius the run itself recorded),
   data/prepared/<target>/receptor.pdb (the receptor the run saw) and PLBenchmark's
   01_protein/crd/protein.pdb (the deposited waters). One row of the recovery table is one
   deposited water; one row of the control table is one target and one arm; one row of the cohort
   sweep is one (cohort size, assumed true recovery rate) pair. The independent unit is the water
   for every measured rate, and every rate is computed per target. Two quantities ARE means over
   targets and say so on their rows, because the question is about the cohort and not about
   ranking skill: W18, the control's rate, and W16, the cohort size, both with the target as the
   resampling unit. The per-target values are in the table beside them and are what to quote.

3. METHOD, AND THE CHOICES THAT COULD HAVE GONE OTHERWISE. The control is placement.accessible_
   points, the same function the campaign used: uniform in the same sphere, no receptor heavy atom
   within 2.6 A, drawn COUNT-MATCHED to the arm it is compared with, 400 seeded draws per arm
   (seed 20261114, declared here and not reused from the campaign's two seeds, so this control is
   independent of the one already published). A water is recovered when some point of the arm lies
   within 1.5 A of it, the campaign's own criterion and this repository's choice, not a standard.
   The intervals are claimcheck's own: relate.clopper_pearson, the exact two-sided 95% binomial
   interval, which is what `binomial_count` adjudicates against and which does not collapse to
   zero width at 0 of n or n of n the way a bootstrap `fraction` does. The cohort sweep assumes a
   true per-water recovery rate and asks for the smallest n at which the exact interval clears a
   bar; the assumed rates are a declared grid and the choice of which one to plan on is the
   project owner's, so every one of them is in the table and none is picked here.

4. CONTROLS, NAMED. Known answer K4: the exact lower bound at n of n computed by
   relate.clopper_pearson against its closed form 0.025 ** (1 / n), claimed 1.0 as a rank
   correlation over the sweep's cohort sizes, which fails if the interval function is not the one
   the verdicts use. Known answer K5: the exact interval at one unit is the whole range above
   0.025, so its width is 0.975 whatever the data say, which is the degenerate case the campaign
   is sitting in. Random control: the count-matched accessible draws above, reported per arm
   beside the GCMC rate it is matched to. Standard: the geometric expectation
   1 - (1 - (1.5 / r) ** 3) ** n, what a uniform cloud of n points recovers by volume alone.

5. UNITS. Distances and radii in Angstrom. Every rate, recovery share and interval bound is
   dimensionless on [0, 1] and means the share of deposited waters recovered. A cohort size and a
   point count are counts. One number in the control columns is a mean over 400 draws of the share
   of that target's deposited waters recovered by one draw.

6. COST. CPU seconds, local, no GPU and nothing submitted. The campaign it reads cost 2.80 hours
   of GPU wall clock in thira array job 107450.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/ben/code/projects/water-network/gcmc-miel/water_placement")
sys.path.insert(0, "/home/ben/code/claimcheck")
import placement  # noqa: E402
from claimcheck.relate import clopper_pearson  # noqa: E402

RECOVERY_A = 1.5          # the campaign's recovery criterion, in Angstrom
CONTROL_DRAWS = 400       # draws per arm of the count-matched accessible control
CONTROL_SEED = 20261114   # declared here; NOT one of the campaign's two seeds
#: The occupancy floors the campaign carried. Which one is the headline is the owner's decision
#: (LOG.md, decision 1), so all three are rows of the table and none is chosen here.
#: `zero_point_control` is the degenerate known answer: an arm that places no points recovers
#: nothing, and a control function that says otherwise is broken.
ARMS = [("gcmc_all_sites", 0.0), ("gcmc_occ_ge_0.2", 0.2), ("gcmc_occ_ge_0.5", 0.5),
        ("zero_point_control", None)]
#: The cohort sweep. 200 waters is far beyond anything PLBenchmark holds and is there so that a
#: "no cohort in this range resolves it" answer is a measurement and not a truncation.
SWEEP_N = list(range(1, 201))
#: Assumed true per-water recovery rates. 1.0 is a perfect placer; the rest bracket what the
#: campaign measured at each floor.
SWEEP_RATES = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2]
#: The bar a per-target recovery claim was registered against (W2, W11: claimed_range [0.5, 1.0]).
HALF_BAR = 0.5


def receptor_near(path: Path, centre: np.ndarray, radius: float) -> np.ndarray:
    """Receptor heavy atoms near the sphere, the set the accessible control is drawn against."""
    rec = placement.read_pdb_atoms(path)
    rec = rec[(rec.elem != "H") & ~rec.resn.isin(["HOH", "WAT", "DOD"])]
    xyz = rec[["x", "y", "z"]].to_numpy(float)
    return xyz[np.linalg.norm(xyz - centre, axis=1) <= radius + 4.0]


def geometric_expectation(n_points: int, radius: float, cutoff: float = RECOVERY_A) -> float:
    """Chance that a uniform cloud of n_points in the sphere lands within cutoff of one position.

    The standard, not a control: it is what the sphere alone gives, with no receptor in it.
    """
    if n_points <= 0:
        return 0.0
    return float(1.0 - (1.0 - (cutoff / radius) ** 3) ** n_points)


def control_rates(crystal: np.ndarray, centre: np.ndarray, protein: np.ndarray, n_points: int,
                  radius: float, draws: int, rng):
    """Mean and spread of the per-draw recall of a count-matched accessible control.

    Returns the mean recall over draws, the 2.5 and 97.5 percentiles of the PER-DRAW recall, the
    per-water share of draws that recovered that water, and the standard error of the mean. The
    two spreads answer different questions and both are kept: the per-draw band says what one
    draw does, and at one to three waters it is nearly binary and spans most of [0, 1]; the
    standard error says how well the 400 draws pin down the rate itself, which is the quantity
    the claim adjudicates. A target with no deposited water in the sphere returns NaN, which is
    the honest answer: a rate over no waters is not zero. An arm of zero points returns 0, which
    is not the same thing: an empty point set recovers nothing, exactly.
    """
    if len(crystal) == 0:
        return (float("nan"), float("nan"), float("nan"), np.zeros(len(crystal)), float("nan"))
    if n_points <= 0:
        return 0.0, 0.0, 0.0, np.zeros(len(crystal)), 0.0
    hits = np.zeros(len(crystal))
    recalls = np.empty(draws)
    for i in range(draws):
        pts = placement.accessible_points(centre, protein, n_points, rng, radius=radius)
        within = placement.nearest(crystal, pts) <= RECOVERY_A
        hits += within
        recalls[i] = float(within.mean())
    return (float(recalls.mean()), float(np.percentile(recalls, 2.5)),
            float(np.percentile(recalls, 97.5)), hits / draws,
            float(recalls.std(ddof=1) / math.sqrt(draws)) if draws > 1 else 0.0)


def arm_rows(target: str, recovery: pd.DataFrame, counts: dict, centre: np.ndarray,
             protein: np.ndarray, radius: float, draws: int) -> list[dict]:
    """One row per (target, arm): the GCMC rate with its exact interval, and its matched control."""
    crystal = recovery[["x", "y", "z"]].to_numpy(float).reshape(-1, 3)
    n_waters = len(crystal)
    indicator = {"gcmc_all_sites": "recovered", "gcmc_occ_ge_0.2": "recovered_occ20",
                 "gcmc_occ_ge_0.5": "recovered_occ50"}
    out = []
    for arm, _floor in ARMS:
        n_points = int(counts.get(arm, 0))
        k = int(recovery[indicator[arm]].sum()) if n_waters and arm in indicator else 0
        ci = clopper_pearson(k, n_waters) if n_waters else None
        rng = np.random.default_rng(CONTROL_SEED)
        mean, lo, hi, _per_water, sem = control_rates(crystal, centre, protein, n_points, radius,
                                                      draws, rng)
        out.append({
            "target": target, "arm": arm, "n_points": n_points, "n_waters": n_waters,
            "k_recovered": k,
            "rate": round(k / n_waters, 6) if n_waters else float("nan"),
            "cp_lo": round(ci[0], 6) if ci else float("nan"),
            "cp_hi": round(ci[1], 6) if ci else float("nan"),
            "cp_width": round(ci[1] - ci[0], 6) if ci else float("nan"),
            "control_rate_mean": round(mean, 6) if mean == mean else float("nan"),
            "control_rate_lo": round(lo, 6) if lo == lo else float("nan"),
            "control_rate_hi": round(hi, 6) if hi == hi else float("nan"),
            "control_rate_sem": round(sem, 6) if sem == sem else float("nan"),
            "control_mean_ci_lo": (round(max(0.0, mean - 1.96 * sem), 6)
                                   if mean == mean else float("nan")),
            "control_mean_ci_hi": (round(min(1.0, mean + 1.96 * sem), 6)
                                   if mean == mean else float("nan")),
            "control_draws": draws,
            "geometric_expectation": round(geometric_expectation(n_points, radius), 6),
            "radius_A": radius, "cutoff_A": RECOVERY_A,
            # The honest separation test: does the arm's exact lower bound clear the control's
            # measured mean rate? At one to three waters it never can, and that is the finding.
            "cp_lo_clears_control": int(bool(ci and mean == mean and ci[0] > mean)),
            "cp_lo_clears_half_bar": int(bool(ci and ci[0] >= HALF_BAR)),
        })
    return out


def sweep_rows() -> pd.DataFrame:
    """The exact interval at every (cohort size, assumed true rate) in the declared grid."""
    rows = []
    for rate in SWEEP_RATES:
        for n in SWEEP_N:
            k = int(round(rate * n))
            ci = clopper_pearson(k, n)
            lo, hi = (ci if ci else (float("nan"), float("nan")))
            rows.append({
                "cohort_size": n, "assumed_rate": rate, "k_recovered": k,
                "observed_rate": round(k / n, 6),
                "cp_lo": round(lo, 6), "cp_hi": round(hi, 6), "cp_width": round(hi - lo, 6),
                "agrees_with_half_bar": int(lo >= HALF_BAR),
                # The closed form of the lower bound at n of n, for the known answer K4. NaN where
                # k < n, because the closed form is only the bound at n of n.
                "cp_lo_closed_form": round(0.025 ** (1.0 / n), 6) if k == n else float("nan"),
            })
    return pd.DataFrame(rows)


def minimum_rows(sweep: pd.DataFrame, controls: pd.DataFrame) -> pd.DataFrame:
    """The smallest cohort that clears each bar, per assumed rate and per measured control rate.

    Two bars, because they are different questions. The HALF BAR is the one the campaign's claims
    were registered against (claimed_range [0.5, 1.0] agrees only when the whole exact interval
    lies inside it). The CONTROL bar is whether the arm can be told apart from as many random
    accessible points, and it is the one that decides whether the measurement means anything.
    """
    bars = [("half_bar", HALF_BAR, "the registered claimed_range [0.5, 1.0]")]
    for _, c in controls[controls.arm != "zero_point_control"].iterrows():
        if c.control_rate_mean == c.control_rate_mean:
            bars.append((f"control_{c.target}_{c.arm}", float(c.control_rate_mean),
                         f"the measured count-matched accessible control of {c.target} "
                         f"{c.arm} at {int(c.n_points)} points"))
    rows = []
    for label, bar, why in bars:
        for rate in SWEEP_RATES:
            g = sweep[(sweep.assumed_rate == rate) & (sweep.cp_lo > bar if label != "half_bar"
                                                      else sweep.cp_lo >= bar)]
            n_min = int(g.cohort_size.min()) if len(g) else -1
            rows.append({"bar": label, "bar_rate": round(bar, 6), "assumed_rate": rate,
                         "min_cohort_size": n_min,
                         "reached_within_sweep": int(n_min > 0),
                         "sweep_max": max(SWEEP_N), "what_the_bar_is": why})
    return pd.DataFrame(rows)


def figure_recovery_vs_points(controls: pd.DataFrame, path: Path) -> None:
    """One point per (target, arm): the GCMC recovery rate against the number of points it placed,
    with the count-matched accessible control at the same count on the same axes.

    The point of the figure: recovery tracks how many points an arm is allowed to place, not which
    method placed them. Caption in the companion .commentary.md.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 7, "font.family": "sans-serif",
                         "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                         "ytick.major.width": 0.5})
    fig, ax = plt.subplots(figsize=(7.205, 4.724))  # 183 mm by 120 mm
    markers = {"p38": "o", "thrombin": "s", "tyk2": "^"}
    controls = controls[controls.arm != "zero_point_control"]
    for target, g in controls.groupby("target"):
        m = markers.get(target, "o")
        x = g.n_points.to_numpy(float)
        y = g.rate.to_numpy(float)
        lo = np.clip(y - g.cp_lo.to_numpy(float), 0, None)
        hi = np.clip(g.cp_hi.to_numpy(float) - y, 0, None)
        ax.errorbar(x, y, yerr=np.vstack([lo, hi]), fmt=m, ms=5, mfc="#4878cf",
                    mec="#1f3d6e", mew=0.6, ecolor="#1f3d6e", elinewidth=0.6, capsize=2,
                    capthick=0.6, ls="none", label=f"GCMC, {target}")
        c = g.control_rate_mean.to_numpy(float)
        clo = np.clip(c - g.control_mean_ci_lo.to_numpy(float), 0, None)
        chi = np.clip(g.control_mean_ci_hi.to_numpy(float) - c, 0, None)
        ax.errorbar(x, c, yerr=np.vstack([clo, chi]), fmt=m, ms=5, mfc="none",
                    mec="#c44e52", mew=0.6, ecolor="#c44e52", elinewidth=0.6, capsize=2,
                    capthick=0.6, ls="none", label=f"matched random, {target}")
    radius = float(controls.radius_A.iloc[0])
    ns = np.arange(1, int(controls.n_points.max()) + 2)
    ax.plot(ns, [geometric_expectation(int(n), radius) for n in ns], color="0.45", lw=0.7,
            ls="--", zorder=0, label="uniform-sphere expectation")
    ax.set_xlabel("points the arm placed in the 8 A sphere (count)")
    ax.set_ylabel("deposited waters recovered within 1.5 A (fraction)")
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlim(0, int(controls.n_points.max()) * 1.08)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=6, loc="center right", ncol=1)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def figure_cohort(sweep: pd.DataFrame, controls: pd.DataFrame, path: Path) -> None:
    """The exact lower bound of the recovery interval against cohort size, one line per assumed
    true recovery rate, with the campaign's own cohort sizes marked on the same axes.

    The point of the figure: how many deposited waters a per-target recovery claim needs before
    its interval can clear anything. Caption in the companion .commentary.md.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 7, "font.family": "sans-serif",
                         "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                         "ytick.major.width": 0.5})
    fig, ax = plt.subplots(figsize=(7.205, 4.724))  # 183 mm by 120 mm
    greys = ["#08306b", "#2171b5", "#4292c6", "#6baed6", "#9ecae1"]
    shown = [1.0, 0.9, 0.8, 0.7, 0.5]
    for colour, rate in zip(greys, shown):
        g = sweep[sweep.assumed_rate == rate].sort_values("cohort_size")
        ax.plot(g.cohort_size, g.cp_lo, lw=0.8, color=colour,
                label=f"true rate {rate:.1f}")
    ax.axhline(HALF_BAR, color="0.35", lw=0.6, ls="--", zorder=0,
               label="claimed range lower bound 0.5")
    worst = float(controls.control_rate_mean.max())
    ax.axhline(worst, color="#c44e52", lw=0.6, ls=":", zorder=0,
               label=f"highest matched-random rate {worst:.3f}")
    for n in sorted(set(controls.n_waters.astype(int))):
        if n > 0:
            ax.axvline(n, color="0.75", lw=0.5, zorder=0,
                       label="campaign cohort per target" if n == min(
                           x for x in controls.n_waters.astype(int) if x > 0) else None)
    ax.set_xlabel("deposited site waters per target (count)")
    ax.set_ylabel("exact 95% lower bound on the recovery rate (fraction)")
    ax.set_xlim(0, 40)
    ax.set_ylim(0, 1.0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


RECOVERY_COMMENTARY = """# recovery_vs_points.png

**Caption.** Crystal-water recovery against the number of points an arm placed, in the p38, tyk2
and thrombin pockets of the hidden-hit bench (GCMC runs of thira array job 107450; 3, 1 and 2
deposited waters inside the 8 A sphere). One point is one target and one occupancy floor: the
three floors of each target sit at the site counts {counts}. Filled blue markers are the GCMC arm,
open red markers the count-matched random control drawn in the water-accessible volume of the same
sphere (no receptor heavy atom within 2.6 A), {draws} seeded draws per arm, seed {seed}. Marker
shape is the target: circle p38, square thrombin, triangle tyk2. Blue bars are the exact two-sided
95% Clopper-Pearson interval over the deposited waters of that target; red bars are the 95%
interval of the control's MEAN rate over the {draws} draws, mean +- 1.96 standard errors. The
per-draw band of the control is in the table and is not drawn: a single draw's recall over one to
three waters takes the values 0, 1/3, 2/3 and 1 and so spans almost the whole axis, which says
what one draw does and not how well {draws} draws pin the rate down. The dashed grey line
is the uniform-sphere expectation 1 - (1 - (1.5 / 8)^3)^n, what a cloud of n points recovers by
volume alone with no receptor in the sphere.

**What it shows.** The GCMC arm's recovery rate follows the number of points it is allowed to
place, not the placement. At the all-sites count (83 to 131 points) every deposited water is
recovered, and the uniform expectation at that count is 0.42 to 0.58 per water: a arm that large
cannot miss often enough for the test to mean anything. At the 0.5 occupancy floor (6 to 9 points)
the same arm recovers 1 of 6 waters over the three targets. Every blue bar spans most of the unit
interval, because three waters is the largest cohort any of these targets has.

**The control is not the published one.** The campaign's control used seeds 20261112 and 20261113;
this is an independent draw at seed {seed}, count-matched at every floor rather than only at the
0.5 floor, so the comparison can be made at the count where GCMC looks perfect.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/recovery_vs_count.csv,
written by the `recovery_cohort` rule of that directory's Snakefile from
data/water_recovery_<target>.csv and data/gcmc_cost.csv.
"""

COHORT_COMMENTARY = """# recovery_cohort.png

**Caption.** What cohort a per-target crystal-water recovery claim needs, computed with
claimcheck's own exact interval (`claimcheck.relate.clopper_pearson`, the function
`binomial_count` adjudicates with). One line is one assumed true per-water recovery rate; the y
value is the lower bound of the exact two-sided 95% interval at that rate and that cohort size,
which is the quantity a `claimed_range` is read against. The dashed grey line at 0.5 is the lower
bound of the range every per-target recovery claim of this campaign was registered with
(claimed_range [0.5, 1.0]); a claim agrees only where its line is above it. The dotted red line at
{worst:.3f} is the highest measured count-matched random rate over the three targets, the bar an
arm has to clear to be distinguishable from random placement. The pale vertical lines are the
cohorts the campaign actually had: {cohorts} deposited waters per target. No error bars: every
value is exact arithmetic on the binomial interval, not an estimate.

**What it shows.** A perfect placer needs {perfect} deposited waters before the exact interval
clears 0.5, 9 at a true rate of 0.9, 12 at 0.8 and 25 at 0.7; at a true rate of 0.5 or below no
cohort of any size can put the whole interval above 0.5. Against the random bar instead of the
0.5 bar, {at_eight}. At the one to three waters these targets hold, no line is above either bar,
so the campaign's recovery claims could be refuted and could never be confirmed. The number nine that `gcmc_water_retention`'s C1
carries as the design requirement is the bound of a ONE-sided 95% interval (0.05 ** (1/9) =
0.717); claimcheck's interval is two-sided, where the figure to quote is 0.025 ** (1/n) and the
smallest cohort that clears 0.5 at n of n is {perfect}.

**The scalar is not a claim.** The minimum cohort size is a deterministic design calculation with
nothing resampled, and claimcheck has no estimator for "the smallest n at which an interval clears
a bar". It is registered in context.pending.toml and the whole (cohort size, rate, bound) table is
the deliverable, because which assumed rate and which occupancy floor to plan on are the project
owner's decisions.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/recovery_cohort.csv
and data/recovery_cohort_minimum.csv, written by the `recovery_cohort` rule of that directory's
Snakefile.
"""


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs", required=True, type=Path)
    p.add_argument("--prepared", required=True, type=Path)
    p.add_argument("--recovery-dir", required=True, type=Path)
    p.add_argument("--cost", required=True, type=Path)
    p.add_argument("--targets", required=True)
    p.add_argument("--draws", type=int, default=CONTROL_DRAWS)
    p.add_argument("--out-controls", required=True, type=Path)
    p.add_argument("--out-sweep", required=True, type=Path)
    p.add_argument("--out-minimum", required=True, type=Path)
    p.add_argument("--out-nofn", required=True, type=Path)
    p.add_argument("--out-all-sites", required=True, type=Path)
    p.add_argument("--out-zero", required=True, type=Path)
    p.add_argument("--figure-dir", required=True, type=Path)
    a = p.parse_args(argv)

    print(f"placement from {Path(placement.__file__).resolve()}")
    targets = a.targets.split(",")
    cost = pd.read_csv(a.cost).set_index("target")

    rows: list[dict] = []
    for t in targets:
        timing = json.loads((a.runs / t / "timing.json").read_text())
        centre = np.asarray(timing["sphere_centre_A"], float)
        radius = float(timing["sphere_radius_A"])
        protein = receptor_near(a.prepared / t / "receptor.pdb", centre, radius)
        recovery = pd.read_csv(a.recovery_dir / f"water_recovery_{t}.csv")
        counts = {"gcmc_all_sites": cost.loc[t, "n_sites"],
                  "gcmc_occ_ge_0.2": cost.loc[t, "n_sites_occ_ge_0p2"],
                  "gcmc_occ_ge_0.5": cost.loc[t, "n_sites_occ_ge_0p5"]}
        rows += arm_rows(t, recovery, counts, centre, protein, radius, a.draws)
        print(f"{t}: {len(recovery)} deposited water(s) in sphere, arms {counts}")

    controls = pd.DataFrame(rows)
    sweep = sweep_rows()
    minimum = minimum_rows(sweep, controls)
    nofn = sweep[sweep.assumed_rate == 1.0][
        ["cohort_size", "assumed_rate", "k_recovered", "cp_lo", "cp_hi", "cp_width",
         "cp_lo_closed_form", "agrees_with_half_bar"]].copy()

    # claimcheck has no row filter, so a claim that reads a subset reads its own file. These two
    # are written from the same frame in the same rule, so they cannot disagree with it.
    all_sites = controls[controls.arm == "gcmc_all_sites"].copy()
    zero = controls[controls.arm == "zero_point_control"].copy()

    for frame, path in ((controls, a.out_controls), (sweep, a.out_sweep),
                        (minimum, a.out_minimum), (nofn, a.out_nofn),
                        (all_sites, a.out_all_sites), (zero, a.out_zero)):
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, index=False)
        print(f"wrote {path.resolve()} ({len(frame)} rows)")

    fig_dir = a.figure_dir
    figure_recovery_vs_points(controls, fig_dir / "recovery_vs_points.png")
    figure_cohort(sweep, controls, fig_dir / "recovery_cohort.png")

    counts_text = ", ".join(
        f"{r.target} {int(r.n_points)}" for r in controls.itertuples() if r.arm == "gcmc_all_sites")
    (fig_dir / "recovery_vs_points.commentary.md").write_text(
        RECOVERY_COMMENTARY.format(counts=counts_text, draws=a.draws, seed=CONTROL_SEED))
    perfect = int(minimum[(minimum.bar == "half_bar") & (minimum.assumed_rate == 1.0)
                          ].min_cohort_size.iloc[0])
    worst_label = controls.loc[controls.control_rate_mean.idxmax()]
    worst_bar = minimum[minimum.bar == f"control_{worst_label.target}_{worst_label.arm}"]
    reached = worst_bar[worst_bar.min_cohort_size > 0]
    if len(reached):
        at_eight = ("a perfect placer needs "
                    f"{int(reached[reached.assumed_rate == reached.assumed_rate.max()].min_cohort_size.iloc[0])}"
                    " waters, and nothing below a true rate of "
                    f"{reached.assumed_rate.min():.1f} clears it at any cohort size in the sweep "
                    f"(up to {max(SWEEP_N)} waters)")
    else:
        at_eight = ("no assumed rate in the sweep clears it at any cohort size up to "
                    f"{max(SWEEP_N)} waters")
    (fig_dir / "recovery_cohort.commentary.md").write_text(COHORT_COMMENTARY.format(
        worst=float(controls.control_rate_mean.max()),
        cohorts=", ".join(str(int(n)) for n in sorted(set(controls.n_waters.astype(int)))),
        perfect=perfect, at_eight=at_eight))
    print(f"smallest cohort clearing 0.5 at n of n: {perfect} waters")
    print(minimum[minimum.bar == "half_bar"].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
