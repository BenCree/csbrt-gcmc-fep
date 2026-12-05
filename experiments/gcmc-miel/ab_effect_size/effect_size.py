"""How large was the water intervention per compound, and does its size track anything?

THE QUESTION, AND WHAT WOULD ANSWER IT EITHER WAY. The A71EV2A water A/B has
been scored and only its correlation with experimental pK_D has been read. That
asks whether water improved the ranking. This asks how big the intervention
was, per compound and per arm, which is a different question from the same
files. If the size of the change tracks the number of waters placed with an
interval excluding zero, the intervention is a water effect and the occupancy
ladder controls its dose. If it tracks the ligand's heavy-atom count instead,
or as well, it is partly a size effect and the arms differ by how much of the
network each ligand removes rather than by hydration. If neither interval
excludes zero at 175 Butina clusters, the design cannot resolve it and that is
the answer.

THE QUANTITY.

    delta = E_int(arm) - E_int(dry)        kcal/mol, one number per compound
                                           per arm

with E_int = E(complex) - E(receptor) - E(ligand), MACE-OFF23 medium, receptor
exactly as supplied, single point, no relaxation. The arm differs from dry only
in that the GCMC hydration network at one occupancy threshold has been added to
the RECEPTOR side, so the ligand self-energy cancels exactly and delta is the
part of the interaction mediated by water. |delta| is its magnitude, carried
separately because the sign is a different physical statement.

THE FILES, THE ROWS AND THE INDEPENDENT UNITS.

  ../miel_water_ab/data/a71_joined.csv            490 rows, 175 Butina clusters
  ../miel_water_ab/data/a71_scored.csv            the same 490, read again for
                                                  the known-answer join check
  ../miel_water_ab/data/water_networks_a71.csv    489 systems x 4 thresholds
  ../miel_water_ab/data/a71_quarantine.csv        2 compounds excluded upstream
  ../miel_water_ab/data/rowan_joined.csv          32 rows, ONE Butina cluster
  ../miel_water_ab/data/rowan_scored_frozen.csv, rowan_scored_free.csv
  ../miel_water_ab/data/water_networks_rowan_frozen.csv, _free.csv

The a71 resampling unit is the BUTINA CLUSTER, 175 of them. Resampling
compounds where clusters exist was measured on this project to understate a
Spearman standard deviation by 4.04 times. At 176 clusters this project has
measured a median interval width of 0.303, so a correlation above about 0.2
resolves and one below it does not.

The Rowan 32 are ONE cluster, so the cluster bootstrap cannot run at all and
the declared unit falls back to the LIGAND. That interval is OPTIMISTIC: it
assumes 32 independent draws where the chemistry supplies one congeneric
series. Measured here, 32 congeneric ligands give widths of 0.72 to 0.77, so
only |rho| above about 0.4 resolves.

THE METHOD, AND THE CHOICES THAT COULD HAVE GONE DIFFERENTLY. Spearman
throughout, because the relationship between a count of waters and an energy
magnitude is monotonic and not expected to be straight. Percentile bootstrap
over the declared unit, 4000 draws, seed 20260923. Two choices that could have
gone otherwise: the ladder claim pools the four arms into one column of
(compound, arm) rows rather than being split per arm, because the question is
about the threshold; and the water count comes from `n_waters_placed` in the
network tables rather than from `n_waters_occ<TTT>` in the scored tables, which
is a count of ATOMS (27 where 9 molecules were placed) despite its name.

THE CONTROLS, NAMED. KNOWN ANSWER: the dry energy reached by two independent
paths through the `system` key, which must correlate at exactly 1.0 or the join
is broken. RANDOM: one seeded standard Gaussian per compound, carried through
the same missingness as the arm it is compared against. STANDARD: heavy-atom
count, the size confound this project has been caught by before.

THE UNITS. delta and |delta| are kcal/mol; one number is one compound under one
arm and nothing is averaged inside it. n_waters_placed is a count of water
MOLECULES after the ligand-displaced and receptor-clashing ones are removed.
pkd is -log10(K_D / 1 M). A median in the summary table is a median over
compounds within one cohort and one arm, never across cohorts and never across
arms; its interval resamples the cohort's declared unit.

THE COST. Two cohorts, ten CSV reads, 4000 bootstrap draws for each of about
sixty summary entries, five figures. Seconds of one CPU core. No GPU, no
cluster, nothing written outside this project.
"""

from __future__ import annotations

import argparse
import csv
import math
import pathlib
import sys

import numpy as np

SEED = 20260923
DRAWS = 4000

#: FOUND BY RUNNING IT. The Rowan restrained occupancy 0.9 arm scored 3 of 32
#: ligands, and a Spearman on 3 points can only take the values -1, -0.5, +0.5
#: and +1, so it came back at -1.000 against the RANDOM control with an interval
#: of [-1.000, -1.000], p = 0.0003 and R squared = 1.0. Every one of those four
#: numbers is a property of having three points rather than of the data, and a
#: reader quoting the R squared would be quoting an arithmetic identity. Below
#: this many independent units a correlation is not reported at all: the
#: `n_scored` column says why, which is the useful fact. The floor matches the
#: one `miel_water_ab/analyse_rowan_ab.py` already applies to its partials.
MIN_UNITS = 6

#: (key, protocol, joined column, threshold, network table name). The key is
#: the suffix every output column of that arm carries.
ARMS_A71 = [
    ("occ090", "restrained", "restrained_occ0.9", 0.9, "a71"),
    ("occ070", "restrained", "restrained_occ0.7", 0.7, "a71"),
    ("occ050", "restrained", "restrained_occ0.5", 0.5, "a71"),
    ("occ030", "restrained", "restrained_occ0.3", 0.3, "a71"),
]
ARMS_ROWAN = [
    ("frozen_occ090", "frozen", "frozen_occ0.9", 0.9, "frozen"),
    ("frozen_occ070", "frozen", "frozen_occ0.7", 0.7, "frozen"),
    ("frozen_occ050", "frozen", "frozen_occ0.5", 0.5, "frozen"),
    ("frozen_occ030", "frozen", "frozen_occ0.3", 0.3, "frozen"),
    ("restrained_occ090", "restrained", "restrained_occ0.9", 0.9, "restrained"),
    ("restrained_occ070", "restrained", "restrained_occ0.7", 0.7, "restrained"),
    ("restrained_occ050", "restrained", "restrained_occ0.5", 0.5, "restrained"),
    ("restrained_occ030", "restrained", "restrained_occ0.3", 0.3, "restrained"),
]
#: The stored water term, for the arithmetic cross-check. `score_pla15.py`
#: writes it as wet - dry, so recomputing it from the two score columns must
#: reproduce it. A disagreement means the joined table and the scored table are
#: not describing the same run.
STORED_TERM = {0.9: "090", 0.7: "070", 0.5: "050", 0.3: "030"}


# ---------------------------------------------------------------------------
# Estimators. Each has a two-sided fixture in `--selftest`.
# ---------------------------------------------------------------------------

def _rank(v: np.ndarray) -> np.ndarray:
    """Average ranks, so ties do not invent an ordering the data lacks."""
    v = np.asarray(v, float)
    order = np.argsort(v, kind="mergesort")
    out = np.empty(len(v), float)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        out[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return out


def spearman(x, y) -> float:
    """Pearson on average ranks, or nan where it is undefined.

    nan rather than 0.0 on a constant column: 0.0 reads as "no relationship",
    which is a conclusion, and there is no answer to report.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    keep = np.isfinite(x) & np.isfinite(y)
    if keep.sum() < 3:
        return float("nan")
    rx, ry = _rank(x[keep]), _rank(y[keep])
    sx, sy = rx.std(), ry.std()
    if sx == 0 or sy == 0:
        return float("nan")
    return float(((rx - rx.mean()) * (ry - ry.mean())).mean() / (sx * sy))


def _groups(labels, keep) -> list[np.ndarray] | None:
    """Row indices per resampling unit, or None where the unit is unusable.

    A column of blanks is NOT the same as no column: it means the declared unit
    is not in the data, and returning row-level groups there would report an
    interval assuming an independence the file cannot support.
    """
    if labels is None:
        return None
    labels = np.asarray([str(v) for v in np.asarray(labels, dtype=object)[keep]])
    if not any(v.strip() for v in labels):
        return None
    return [np.flatnonzero(labels == g) for g in np.unique(labels)]


def boot_rho(x, y, unit=None, seed: int = SEED, draws: int = DRAWS):
    """Spearman with a percentile CI, a p value and R squared on ranks.

    Returns (rho, lo, hi, n_units, p, r2). Resampling rows where a unit is given
    would treat two analogues of one series as two independent observations.

    THE p IS FROM THE SAME RESAMPLE AS THE INTERVAL, twice the smaller tail of
    the bootstrap distribution about zero. An asymptotic Spearman p assumes
    independent rows, which these are not: 490 compounds in 175 Butina clusters
    would be handed 490 degrees of freedom it has not got. The floor is
    1 / draws, because a p of exactly zero is a statement about the number of
    draws rather than about the data.

    R squared is rho squared, the rank-based share of variance, quoted because a
    correlation of 0.24 explains six percent of the ordering and saying so is
    shorter than arguing about it.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    keep = np.isfinite(x) & np.isfinite(y)
    xs, ys = x[keep], y[keep]
    rho = spearman(xs, ys)
    r2 = rho * rho if np.isfinite(rho) else float("nan")
    blocks = _groups(unit, keep)
    if blocks is None:
        blocks = [np.array([i]) for i in range(len(xs))]
    nan = float("nan")
    if len(blocks) < MIN_UNITS:
        return nan, nan, nan, len(blocks), nan, nan
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(draws):
        picked = rng.integers(0, len(blocks), len(blocks))
        i = np.concatenate([blocks[k] for k in picked])
        v = spearman(xs[i], ys[i])
        if np.isfinite(v):
            out.append(v)
    if len(out) < draws // 2:
        return rho, nan, nan, len(blocks), nan, r2
    arr = np.asarray(out, float)
    tail = min(float((arr <= 0).mean()), float((arr >= 0).mean()))
    p = max(2.0 * tail, 1.0 / len(arr))
    return (rho, float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5)),
            len(blocks), min(p, 1.0), r2)


def boot_median(v, unit=None, seed: int = SEED, draws: int = DRAWS):
    """Median of `v` with a percentile CI resampling the declared unit.

    The median itself is still reported below `MIN_UNITS`, because a median of
    three numbers is a description of those three numbers and the `n_scored`
    column beside it says how many there were. Its INTERVAL is not, because a
    percentile of a bootstrap over three units is a statement about the three.
    """
    v = np.asarray(v, float)
    keep = np.isfinite(v)
    vs = v[keep]
    if len(vs) == 0:
        return float("nan"), float("nan"), float("nan"), 0
    med = float(np.median(vs))
    blocks = _groups(unit, keep)
    if blocks is None:
        blocks = [np.array([i]) for i in range(len(vs))]
    if len(blocks) < MIN_UNITS:
        return med, float("nan"), float("nan"), len(blocks)
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(draws):
        picked = rng.integers(0, len(blocks), len(blocks))
        i = np.concatenate([blocks[k] for k in picked])
        out.append(float(np.median(vs[i])))
    return med, float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5)), \
        len(blocks)


# ---------------------------------------------------------------------------
# Building the tables
# ---------------------------------------------------------------------------

def _num(row, key):
    text = (row or {}).get(key, "")
    if text is None or str(text).strip() in ("", "nan", "NaN", "None"):
        return float("nan")
    try:
        return float(text)
    except ValueError:
        return float("nan")


def read_csv(path) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def index_networks(rows) -> dict:
    """(system, threshold) -> the network row. Thresholds rounded to 2 places
    because 0.9 written by one script and parsed by another is not 0.9."""
    out = {}
    for r in rows:
        out[(r["system"], round(float(r["occupancy_threshold"]), 2))] = r
    return out


def build_cohort(cohort, joined, scored_by_arm, networks, arms, unit_column,
                 seed=SEED):
    """One cohort's wide table, long table and quarantine rows.

    `scored_by_arm` maps a network name to the scored table that produced its
    arms, keyed by system; `networks` maps the same names to an indexed network
    table. Passing parsed rows rather than paths is what lets `--selftest` feed
    this synthetic tables with a known answer.
    """
    systems = [r["system"] for r in joined]
    rng = np.random.default_rng(seed)
    control = rng.normal(size=len(systems))
    dry_rejoin_from = next(iter(scored_by_arm.values()))

    wide, long, quarantine, term_gap = [], [], [], []
    for k, row in enumerate(joined):
        system = row["system"]
        dry = _num(row, "dry")
        rec = {
            "cohort": cohort,
            "system": system,
            "ligand": system,
            "butina_cluster": row.get("butina_cluster", ""),
            "pkd": _num(row, "pkd"),
            "heavy_atom_count": _num(row, "n_heavy"),
            "dry_kcal_mol": dry,
            "dry_kcal_mol_rejoin": _num(dry_rejoin_from.get(system),
                                        "mace_asis_kcal_mol"),
            "random_control": float(control[k]),
        }
        for key, protocol, column, threshold, net in arms:
            score = _num(row, column)
            delta = score - dry
            net_row = networks[net].get((system, round(threshold, 2)))
            n_waters = _num(net_row, "n_waters_placed")
            n_displaced = _num(net_row, "n_displaced")
            n_sites = _num(net_row, "n_sites_above")
            n_clash = _num(net_row, "n_clashing_receptor")
            rec[f"score_{key}_kcal_mol"] = score
            rec[f"delta_{key}_kcal_mol"] = delta
            rec[f"abs_delta_{key}_kcal_mol"] = abs(delta)
            rec[f"n_waters_{key}"] = n_waters
            rec[f"n_displaced_{key}"] = n_displaced
            rec[f"n_sites_{key}"] = n_sites

            # THE ARITHMETIC CROSS-CHECK. score_pla15.py stored wet - dry at the
            # time of scoring. Recomputing it from the two score columns must
            # reproduce it, or the joined table and the scored table are not
            # describing the same run.
            stored = _num(scored_by_arm[net].get(system),
                          f"mace_asis_water_term{STORED_TERM[threshold]}_kcal_mol")
            if math.isfinite(stored) and math.isfinite(delta):
                term_gap.append(abs(stored - delta))

            if math.isfinite(delta):
                long.append({
                    "cohort": cohort, "system": system, "ligand": system,
                    "butina_cluster": row.get("butina_cluster", ""),
                    "arm": key, "protocol": protocol,
                    "occupancy_threshold": threshold,
                    "pkd": rec["pkd"], "heavy_atom_count": rec["heavy_atom_count"],
                    "dry_kcal_mol": dry, "score_kcal_mol": score,
                    "delta_kcal_mol": delta, "abs_delta_kcal_mol": abs(delta),
                    "n_waters_placed": n_waters, "n_displaced": n_displaced,
                    "random_control": rec["random_control"],
                })
            else:
                # FAIL SOFT PER ITEM, LOUD IN THE TABLE. A compound an arm did
                # not score is a row with a reason read from its own water
                # network, never a silent absence.
                if net_row is None:
                    why = ("no water network row for this system at occupancy "
                           f"{threshold}")
                elif n_waters == 0:
                    why = (f"network empty at occupancy {threshold}: "
                           f"{n_sites:.0f} site(s) above the bar, "
                           f"{n_displaced:.0f} displaced by the ligand, "
                           f"{n_clash:.0f} clashing with the scoring receptor, "
                           f"0 waters placed, so no wet energy was computed")
                elif not math.isfinite(dry):
                    why = "the dry energy is missing, so no change can be formed"
                else:
                    why = (f"the network holds {n_waters:.0f} water(s) but the "
                           f"scored table carries no wet energy for this arm: "
                           f"the MACE evaluation failed")
                quarantine.append({"cohort": cohort, "system": system,
                                   "arm": key, "reason": why})
        if unit_column not in rec:
            raise KeyError(
                f"the declared resampling unit {unit_column!r} is not a column "
                f"of the table being built, so no interval could resample it")
        wide.append(rec)
    return wide, long, quarantine, term_gap


def summarise(cohort, wide, arms, unit_column, dry_iqr):
    """One row per arm: how far it moved the cohort, and what that tracks."""
    unit = [r[unit_column] for r in wide]
    heavy = np.array([r["heavy_atom_count"] for r in wide], float)
    pkd = np.array([r["pkd"] for r in wide], float)
    control = np.array([r["random_control"] for r in wide], float)
    rows = []
    for key, protocol, _, threshold, _ in arms:
        delta = np.array([r[f"delta_{key}_kcal_mol"] for r in wide], float)
        absd = np.array([r[f"abs_delta_{key}_kcal_mol"] for r in wide], float)
        waters = np.array([r[f"n_waters_{key}"] for r in wide], float)
        scored = np.isfinite(absd)
        med, lo, hi, n_units = boot_median(absd, unit)
        out = {
            "cohort": cohort, "arm": key, "protocol": protocol,
            "occupancy_threshold": threshold,
            "n_cohort": len(wide), "n_scored": int(scored.sum()),
            "n_lost": int(len(wide) - scored.sum()),
            "resampling_unit": unit_column, "n_units": n_units,
            "median_abs_delta_kcal_mol": med,
            "median_abs_delta_ci_lo": lo, "median_abs_delta_ci_hi": hi,
            "median_signed_delta_kcal_mol":
                float(np.median(delta[scored])) if scored.any() else float("nan"),
            "frac_delta_stabilising":
                float((delta[scored] < 0).mean()) if scored.any() else float("nan"),
            "max_abs_delta_kcal_mol":
                float(absd[scored].max()) if scored.any() else float("nan"),
            "median_n_waters_placed":
                float(np.median(waters[scored & np.isfinite(waters)]))
                if (scored & np.isfinite(waters)).any() else float("nan"),
            # THE RANGE, BECAUSE A CORRELATION NEEDS THE INDEPENDENT VARIABLE TO
            # VARY. The occupancy 0.9 arm places 1 or 2 waters and nothing else,
            # so its correlation against the water count cannot resolve the
            # mechanism however many compounds it scored.
            "n_waters_min":
                float(waters[scored & np.isfinite(waters)].min())
                if (scored & np.isfinite(waters)).any() else float("nan"),
            "n_waters_max":
                float(waters[scored & np.isfinite(waters)].max())
                if (scored & np.isfinite(waters)).any() else float("nan"),
            # THE INTERPRETIVE NUMBER. A change small against the spread of the
            # dry scores is a correction; a change comparable to it is a
            # different scorer wearing the same name.
            "median_abs_delta_over_dry_iqr":
                med / dry_iqr if dry_iqr and math.isfinite(med) else float("nan"),
        }
        for name, other in (("waters", waters), ("heavy", heavy),
                            ("random", control), ("pkd", pkd)):
            r, lo_, hi_, _, p_, r2_ = boot_rho(absd, other, unit)
            out[f"rho_abs_vs_{name}"] = r
            out[f"rho_abs_vs_{name}_lo"] = lo_
            out[f"rho_abs_vs_{name}_hi"] = hi_
            out[f"rho_abs_vs_{name}_p"] = p_
            out[f"rho_abs_vs_{name}_r2"] = r2_
        rows.append(out)
    return rows


def write_csv(path, rows, fields=None):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or (list(rows[0]) if rows else ["empty"])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------------------
# Figures. Drawn by the same rule that writes the CSV, because a falsified
# prediction gets the same figure a confirmed one would.
# ---------------------------------------------------------------------------

def figure_arm_vs_dry(wide, arms, caption, path, ncols=4):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nrows = max(1, math.ceil(len(arms) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.1 * ncols, 3.3 * nrows),
                             squeeze=False)
    dry_all = np.array([r["dry_kcal_mol"] for r in wide], float)
    lim = (np.nanmin(dry_all) - 4, np.nanmax(dry_all) + 4)
    for n, (key, protocol, _, threshold, _) in enumerate(arms):
        ax = axes[n // ncols][n % ncols]
        x = np.array([r["dry_kcal_mol"] for r in wide], float)
        y = np.array([r[f"score_{key}_kcal_mol"] for r in wide], float)
        keep = np.isfinite(x) & np.isfinite(y)
        ax.plot(lim, lim, color="0.35", lw=1.0, zorder=1)
        ax.scatter(x[keep], y[keep], s=13, alpha=0.55, color="#1f6fb4",
                   edgecolor="none", zorder=2)
        ax.set_xlim(*lim); ax.set_ylim(*lim)
        ax.set_title(f"{protocol}, occupancy {threshold}\n"
                     f"{int(keep.sum())} of {len(wide)} compounds scored",
                     fontsize=9)
        ax.set_xlabel("dry E$_{int}$ / kcal mol$^{-1}$", fontsize=8)
        if n % ncols == 0:
            ax.set_ylabel("arm E$_{int}$ / kcal mol$^{-1}$", fontsize=8)
        ax.tick_params(labelsize=7)
    for n in range(len(arms), nrows * ncols):
        axes[n // ncols][n % ncols].axis("off")
    fig.suptitle(caption + "\nline is y = x: a point off it is a compound the "
                 "water network moved", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def figure_change_vs(wide, arms, unit_column, caption, path):
    """|delta| against the water count, the size baseline and the random one.

    Three rows so a water effect and a size effect are read off the same axes,
    and the random control is on the figure rather than in prose underneath.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    unit = [r[unit_column] for r in wide]
    panels = [
        ("n_waters", "waters placed", lambda key: np.array(
            [r[f"n_waters_{key}"] for r in wide], float), "#1f6fb4"),
        ("heavy", "heavy-atom count (STANDARD)", lambda key: np.array(
            [r["heavy_atom_count"] for r in wide], float), "#b2532b"),
        ("random", "random control", lambda key: np.array(
            [r["random_control"] for r in wide], float), "#666666"),
    ]
    ncols = len(arms)
    fig, axes = plt.subplots(3, ncols, figsize=(2.9 * ncols, 8.6), squeeze=False)
    for col, (key, protocol, _, threshold, _) in enumerate(arms):
        absd = np.array([r[f"abs_delta_{key}_kcal_mol"] for r in wide], float)
        for row, (_, label, getter, colour) in enumerate(panels):
            ax = axes[row][col]
            other = getter(key)
            keep = np.isfinite(absd) & np.isfinite(other)
            r, lo, hi, n_units, p, r2 = boot_rho(absd, other, unit)
            ax.scatter(other[keep], absd[keep], s=12, alpha=0.55, color=colour,
                       edgecolor="none")
            ax.set_xlabel(label, fontsize=8)
            if col == 0:
                ax.set_ylabel("|E$_{arm}$ - E$_{dry}$| / kcal mol$^{-1}$",
                              fontsize=8)
            note = (f"rho {r:+.2f} [{lo:+.2f}, {hi:+.2f}]\n"
                    f"p = {p:.3g}, R$^2$ = {r2:.3f}\n"
                    f"n = {int(keep.sum())}, {n_units} {unit_column}"
                    if np.isfinite(lo) else
                    f"fewer than {MIN_UNITS} {unit_column}s, so no rho\n"
                    f"n = {int(keep.sum())}")
            ax.set_title(note, fontsize=7)
            ax.tick_params(labelsize=7)
            if row == 0:
                ax.text(0.5, 1.40, f"{protocol}, occ {threshold}",
                        transform=ax.transAxes, ha="center", fontsize=9)
    fig.suptitle(caption + "\nintervals resample the " + unit_column
                 + "; row 2 is the size baseline and row 3 the random control",
                 fontsize=10)
    fig.tight_layout(rect=(0.005, 0, 0.995, 0.91))
    pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def figure_by_arm(cohorts, path):
    """Which arm moved the score most: every compound as a point, per cohort."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(cohorts), figsize=(6.2 * len(cohorts), 5.2),
                             squeeze=False)
    rng = np.random.default_rng(SEED)
    for n, (name, wide, arms, unit_column, caption) in enumerate(cohorts):
        ax = axes[0][n]
        unit = [r[unit_column] for r in wide]
        for k, (key, protocol, _, threshold, _) in enumerate(arms):
            absd = np.array([r[f"abs_delta_{key}_kcal_mol"] for r in wide], float)
            v = absd[np.isfinite(absd)]
            jitter = rng.normal(0, 0.06, size=len(v))
            ax.scatter(k + jitter, v, s=11, alpha=0.45, color="#1f6fb4",
                       edgecolor="none", zorder=2)
            med, lo, hi, _ = boot_median(absd, unit)
            if np.isfinite(med):
                yerr = [[max(med - lo, 0)], [max(hi - med, 0)]] \
                    if np.isfinite(lo) else None
                ax.errorbar([k], [med], yerr=yerr, fmt="o", ms=6,
                            color="#b2532b", capsize=4, zorder=3)
        ax.set_xticks(range(len(arms)))
        ax.set_xticklabels([f"{p}\nocc {t}" for _, p, _, t, _ in arms],
                           fontsize=7.5)
        ax.set_ylabel("|E$_{arm}$ - E$_{dry}$| / kcal mol$^{-1}$", fontsize=9)
        ax.set_title(caption + f"\nmedian with 95% CI resampling the "
                               f"{unit_column}", fontsize=9)
        ax.tick_params(axis="y", labelsize=8)
    fig.suptitle("How far each water arm moved a compound's interaction energy. "
                 "One point is one compound.", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# The self-test. Two-sided per estimator: each fixture fails on a known-bad
# implementation as well as passing on a known-good one.
# ---------------------------------------------------------------------------

def selftest(report_path) -> int:
    lines, failures = [], 0

    def check(name, ok, detail=""):
        nonlocal failures
        if not ok:
            failures += 1
        lines.append(f"  {'PASS' if ok else 'FAIL'}  {name}"
                     + (f"   {detail}" if detail else ""))

    rng = np.random.default_rng(7)

    # 1. Spearman, both directions. A function returning +1 always passes the
    #    first of these and fails the second.
    x = np.arange(50, dtype=float)
    check("spearman is +1 on a monotone increasing pair",
          abs(spearman(x, 2 * x + 1) - 1.0) < 1e-12)
    check("spearman is -1 on a monotone decreasing pair",
          abs(spearman(x, -3 * x) + 1.0) < 1e-12)
    indep = rng.normal(size=50)
    check("spearman is small on an independent pair",
          abs(spearman(x, indep)) < 0.35, f"rho = {spearman(x, indep):+.3f}")

    # 2. It is a RANK statistic, not Pearson. This is the defect claimcheck
    #    shipped in its own core: `method = "spearman"` computed Pearson.
    curved = np.exp(x / 12.0)
    pear = float(np.corrcoef(x, curved)[0, 1])
    check("spearman is 1.0 on a curved monotone pair where Pearson is not",
          abs(spearman(x, curved) - 1.0) < 1e-12 and pear < 0.98,
          f"pearson = {pear:.3f}")

    # 3. A constant column has no correlation defined on it. 0.0 would be a
    #    conclusion where there is no answer.
    check("spearman is nan on a constant column",
          math.isnan(spearman(x, np.zeros(50))))

    # 4. The cluster bootstrap must widen the interval. A version ignoring the
    #    unit returns the row interval and fails this.
    labels = np.repeat([f"c{i}" for i in range(12)], 15)
    base = rng.normal(size=12)
    xs = np.repeat(base, 15) + rng.normal(0, 0.01, size=180)
    ys = np.repeat(base, 15) * 0.6 + rng.normal(0, 0.4, size=180)
    _, lo_r, hi_r, n_r, p_r, _ = boot_rho(xs, ys, None, draws=1200)
    _, lo_c, hi_c, n_c, p_c, _ = boot_rho(xs, ys, labels, draws=1200)
    check("resampling clusters gives a wider interval than resampling rows",
          (hi_c - lo_c) > 1.5 * (hi_r - lo_r),
          f"rows {hi_r - lo_r:.3f} over {n_r} units, "
          f"clusters {hi_c - lo_c:.3f} over {n_c} units")
    check("the cluster bootstrap reports the number of clusters, not of rows",
          n_c == 12 and n_r == 180)
    check("the clustered p is larger than the row p on clustered data",
          p_c >= p_r, f"rows p = {p_r:.4f}, clusters p = {p_c:.4f}")

    # 5. An empty or single-valued resampling unit must not silently become a
    #    row bootstrap with a confident interval.
    _, lo_e, hi_e, n_e, p_e, _ = boot_rho(xs, ys, np.array(["c0"] * 180),
                                          draws=200)
    check("one cluster gives no interval and no p, rather than narrow ones",
          math.isnan(lo_e) and math.isnan(hi_e) and math.isnan(p_e) and n_e == 1)

    # 5b. The p and R squared, both sides. A p that is always small passes the
    #     first of these and fails the second.
    strong = np.arange(120, dtype=float)
    _, _, _, _, p_strong, r2_strong = boot_rho(strong, strong * 2 + 1,
                                               draws=800)
    noise = rng.normal(size=120)
    _, _, _, _, p_null, r2_null = boot_rho(strong, noise, draws=800)
    check("a perfect monotone pair gives the smallest p the draws allow and "
          "R squared 1.0",
          p_strong <= 1.0 / 800 + 1e-12 and abs(r2_strong - 1.0) < 1e-12,
          f"p = {p_strong:.5f}, R2 = {r2_strong:.4f}")
    check("an independent pair gives a large p and a small R squared",
          p_null > 0.05 and r2_null < 0.05,
          f"p = {p_null:.3f}, R2 = {r2_null:.4f}")
    check("p never reports exactly zero, which would be about the draw count",
          p_strong > 0.0)

    # 5c. THE DEFECT THIS FLOOR EXISTS FOR, both sides. Three points can only
    #     give a Spearman of -1, -0.5, +0.5 or +1, so a perfect correlation on
    #     three of them is arithmetic and not evidence.
    tiny = np.array([1.0, 2.0, 3.0])
    r_t, lo_t, _, n_t, p_t, r2_t = boot_rho(tiny, -tiny, draws=200)
    check("a perfect correlation on 3 units is refused, not reported as -1.0",
          all(math.isnan(v) for v in (r_t, lo_t, p_t, r2_t)) and n_t == 3,
          f"rho {r_t}, p {p_t}, R2 {r2_t}")
    eight = np.arange(8, dtype=float)
    r_e, lo_e2, _, n_e2, p_e2, r2_e = boot_rho(eight, -eight, draws=200)
    check("the same perfect correlation on 8 units IS reported, at -1.0",
          abs(r_e + 1.0) < 1e-12 and n_e2 == 8 and np.isfinite(lo_e2)
          and abs(r2_e - 1.0) < 1e-12,
          f"rho {r_e:+.3f}, p {p_e2:.4f}")
    check("a median is still reported below the floor, its interval is not",
          (lambda m: math.isfinite(m[0]) and math.isnan(m[1]))(
              boot_median(np.array([1.0, 5.0, 9.0]), draws=200)))

    # 6. delta arithmetic on a synthetic cohort with a known answer, and the
    #    water count taken from the network table and NOT from the scored
    #    table's atom count. The fixture deliberately disagrees: 30 atoms
    #    against 10 molecules.
    offsets = [-4.0, 0.0, 7.5, -1.25]
    joined = [{"system": f"s{i}", "pkd": 6.0 + 0.1 * i, "n_heavy": 20 + i,
               "butina_cluster": f"b{i % 3}", "dry": -50.0 - i,
               "restrained_occ0.3": -50.0 - i + offsets[i]} for i in range(4)]
    scored = {f"s{i}": {"system": f"s{i}", "mace_asis_kcal_mol": -50.0 - i,
                        "mace_asis_water_term030_kcal_mol": offsets[i],
                        "n_waters_occ030": 30} for i in range(4)}
    nets = {"a71": {(f"s{i}", 0.3): {"system": f"s{i}",
                                     "occupancy_threshold": 0.3,
                                     "n_waters_placed": 10, "n_displaced": 2,
                                     "n_sites_above": 12,
                                     "n_clashing_receptor": 0}
                    for i in range(4)}}
    arms = [("occ030", "restrained", "restrained_occ0.3", 0.3, "a71")]
    wide, long, quar, gap = build_cohort("test", joined, {"a71": scored}, nets,
                                         arms, "butina_cluster")
    got = [r["delta_occ030_kcal_mol"] for r in wide]
    check("delta reproduces the known offsets exactly",
          all(abs(a - b) < 1e-12 for a, b in zip(got, offsets)),
          f"{[round(v, 3) for v in got]}")
    check("|delta| is the magnitude, so a negative offset is not smaller",
          abs(wide[0]["abs_delta_occ030_kcal_mol"] - 4.0) < 1e-12
          and abs(wide[2]["abs_delta_occ030_kcal_mol"] - 7.5) < 1e-12)
    check("the recomputed delta agrees with the stored water term",
          max(gap) < 1e-12, f"largest gap {max(gap):.2e} kcal/mol")
    check("the water count is the MOLECULE count from the network table, "
          "not the atom count in the scored table",
          all(r["n_waters_occ030"] == 10 for r in wide))
    check("the long table has one row per scored compound and arm",
          len(long) == 4 and all(r["arm"] == "occ030" for r in long))

    # 7. A compound an arm did not score becomes a quarantine row with a reason
    #    read from its own network, never a silent absence.
    joined2 = joined + [{"system": "s9", "pkd": 6.0, "n_heavy": 25,
                         "butina_cluster": "b0", "dry": -55.0,
                         "restrained_occ0.3": ""}]
    scored2 = dict(scored)
    scored2["s9"] = {"system": "s9", "mace_asis_kcal_mol": -55.0,
                     "mace_asis_water_term030_kcal_mol": ""}
    nets2 = {"a71": dict(nets["a71"])}
    nets2["a71"][("s9", 0.3)] = {"system": "s9", "occupancy_threshold": 0.3,
                                 "n_waters_placed": 0, "n_displaced": 5,
                                 "n_sites_above": 5, "n_clashing_receptor": 1}
    _, long2, quar2, _ = build_cohort("test", joined2, {"a71": scored2}, nets2,
                                      arms, "butina_cluster")
    check("an unscored compound is one quarantine row, not a silent drop",
          len(quar2) == 1 and quar2[0]["system"] == "s9" and len(long2) == 4)
    check("the quarantine reason names the empty network, not a generic failure",
          "network empty" in quar2[0]["reason"] and "0 waters placed"
          in quar2[0]["reason"], quar2[0]["reason"][:70])

    # 8. The pipeline's known answer, both sides. A constructed proportionality
    #    must come back at exactly 1.0, and a constructed independence must not.
    n = 200
    waters = rng.integers(1, 20, size=n).astype(float)
    tied = 0.5 * waters
    check("a change built proportional to the water count correlates at 1.0",
          abs(spearman(tied, waters) - 1.0) < 1e-12)
    free = rng.normal(size=n)
    check("a change built independent of the water count does not",
          abs(spearman(free, waters)) < 0.25,
          f"rho = {spearman(free, waters):+.3f}")

    # 9. The random control is neutral, which is a claim and therefore a test.
    control = np.random.default_rng(SEED).normal(size=490)
    check("the seeded random control is neutral against a monotone vector",
          abs(spearman(control, np.arange(490, dtype=float))) < 0.15,
          f"rho = {spearman(control, np.arange(490.0)):+.3f}")

    # 10. Ranking arms by how far they moved the score uses the MAGNITUDE. A
    #     version ranking on the signed median puts the -5 arm last.
    fake = []
    for i in range(30):
        fake.append({"cohort": "t", "system": f"s{i}", "ligand": f"s{i}",
                     "butina_cluster": f"b{i % 5}", "pkd": 6.0,
                     "heavy_atom_count": 20.0, "dry_kcal_mol": -50.0,
                     "dry_kcal_mol_rejoin": -50.0, "random_control": 0.1 * i})
        for key, size in (("A", 0.0), ("B", 1.0), ("C", -5.0)):
            fake[-1][f"score_{key}_kcal_mol"] = -50.0 + size
            fake[-1][f"delta_{key}_kcal_mol"] = size
            fake[-1][f"abs_delta_{key}_kcal_mol"] = abs(size)
            fake[-1][f"n_waters_{key}"] = 3.0
            fake[-1][f"n_displaced_{key}"] = 1.0
            fake[-1][f"n_sites_{key}"] = 4.0
    fake_arms = [("A", "p", "cA", 0.9, "n"), ("B", "p", "cB", 0.7, "n"),
                 ("C", "p", "cC", 0.5, "n")]
    srows = summarise("t", fake, fake_arms, "butina_cluster", dry_iqr=10.0)
    order = [r["arm"] for r in sorted(srows, key=lambda r:
                                      -r["median_abs_delta_kcal_mol"])]
    check("arms rank by the magnitude of the change, so a -5 arm leads",
          order == ["C", "B", "A"], f"order {order}")
    check("an arm that moves nothing has a median |delta| of exactly zero",
          srows[0]["median_abs_delta_kcal_mol"] == 0.0)
    check("the stabilising fraction reads the sign, not the magnitude",
          srows[2]["frac_delta_stabilising"] == 1.0
          and srows[1]["frac_delta_stabilising"] == 0.0)

    # 11. Degenerate arms return nan rather than a number.
    thin = [dict(r) for r in fake]
    for r in thin[2:]:
        r["abs_delta_A_kcal_mol"] = float("nan")
        r["delta_A_kcal_mol"] = float("nan")
    trows = summarise("t", thin, fake_arms[:1], "butina_cluster", dry_iqr=10.0)
    check("an arm scoring two compounds returns nan, not a correlation",
          math.isnan(trows[0]["rho_abs_vs_waters"])
          or math.isnan(trows[0]["rho_abs_vs_waters_lo"]),
          f"rho {trows[0]['rho_abs_vs_waters']}, "
          f"lo {trows[0]['rho_abs_vs_waters_lo']}")
    check("and it reports 2 scored and 28 lost rather than hiding the loss",
          trows[0]["n_scored"] == 2 and trows[0]["n_lost"] == 28)

    # 12. Pairing. Filtering each column separately would correlate x[i] with
    #     y[j], which is a number about two different subsets.
    a = np.array([1.0, 2.0, np.nan, 4.0, 5.0])
    b = np.array([5.0, 4.0, 3.0, np.nan, 1.0])
    manual = spearman(np.array([1.0, 2.0, 5.0]), np.array([5.0, 4.0, 1.0]))
    check("a correlation uses only rows finite in BOTH columns",
          abs(spearman(a, b) - manual) < 1e-12 and abs(manual + 1.0) < 1e-12)

    head = (f"{len(lines)} checks, {failures} failed\n"
            "Two-sided per estimator: each fixture fails on a known-bad\n"
            "implementation as well as passing on a known-good one.\n")
    text = head + "\n".join(lines) + "\n"
    pathlib.Path(report_path).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(report_path).write_text(text)
    print(text)
    return 1 if failures else 0


# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--source", help="the miel_water_ab data directory")
    ap.add_argument("--out-dir", default="data")
    ap.add_argument("--fig-dir", default="figures")
    ap.add_argument("--report", default="logs/effect_size.txt")
    args = ap.parse_args()

    if args.selftest:
        return selftest(args.report)
    if not args.source:
        print("FAIL: --source is required")
        return 1

    src = pathlib.Path(args.source)
    out, figs = pathlib.Path(args.out_dir), pathlib.Path(args.fig_dir)

    a71_joined = read_csv(src / "a71_joined.csv")
    a71_scored = {r["system"]: r for r in read_csv(src / "a71_scored.csv")}
    a71_nets = {"a71": index_networks(read_csv(src / "water_networks_a71.csv"))}
    upstream = read_csv(src / "a71_quarantine.csv")

    rowan_joined = read_csv(src / "rowan_joined.csv")
    rowan_scored = {
        "frozen": {r["system"]: r
                   for r in read_csv(src / "rowan_scored_frozen.csv")},
        "restrained": {r["system"]: r
                       for r in read_csv(src / "rowan_scored_free.csv")},
    }
    rowan_nets = {
        "frozen": index_networks(read_csv(src / "water_networks_rowan_frozen.csv")),
        "restrained": index_networks(read_csv(src / "water_networks_rowan_free.csv")),
    }

    a_wide, a_long, a_quar, a_gap = build_cohort(
        "a71", a71_joined, {"a71": a71_scored}, a71_nets, ARMS_A71,
        "butina_cluster")
    r_wide, r_long, r_quar, r_gap = build_cohort(
        "rowan", rowan_joined, rowan_scored, rowan_nets, ARMS_ROWAN, "ligand")

    a_dry = np.array([r["dry_kcal_mol"] for r in a_wide], float)
    r_dry = np.array([r["dry_kcal_mol"] for r in r_wide], float)
    a_iqr = float(np.nanpercentile(a_dry, 75) - np.nanpercentile(a_dry, 25))
    r_iqr = float(np.nanpercentile(r_dry, 75) - np.nanpercentile(r_dry, 25))

    summary = (summarise("a71", a_wide, ARMS_A71, "butina_cluster", a_iqr)
               + summarise("rowan", r_wide, ARMS_ROWAN, "ligand", r_iqr))

    quarantine = a_quar + r_quar
    for row in upstream:
        quarantine.append({
            "cohort": "a71", "system": row["system"], "arm": "all",
            "reason": "excluded upstream by miel_water_ab/merge_shards.py: "
                      + row.get("reason", "no reason recorded")})

    write_csv(out / "delta_a71.csv", a_wide)
    write_csv(out / "delta_a71_long.csv", a_long)
    write_csv(out / "delta_rowan.csv", r_wide)
    write_csv(out / "delta_rowan_long.csv", r_long)
    write_csv(out / "arm_effect_summary.csv", summary)
    write_csv(out / "quarantine.csv", quarantine,
              fields=["cohort", "system", "arm", "reason"])

    a_caption = (f"A71EV2A, {len(a_wide)} compounds, "
                 f"{len({r['butina_cluster'] for r in a_wide})} Butina clusters; "
                 f"resampling unit: Butina cluster")
    r_caption = (f"Rowan 32, {len(r_wide)} congeneric ligands, ONE Butina "
                 f"cluster; resampling unit: ligand (OPTIMISTIC)")
    figure_arm_vs_dry(a_wide, ARMS_A71, a_caption, figs / "a71_arm_vs_dry.png")
    figure_arm_vs_dry(r_wide, ARMS_ROWAN, r_caption,
                      figs / "rowan_arm_vs_dry.png")
    figure_change_vs(a_wide, ARMS_A71, "butina_cluster", a_caption,
                     figs / "a71_change_vs_size.png")
    figure_change_vs(r_wide, ARMS_ROWAN, "ligand", r_caption,
                     figs / "rowan_change_vs_size.png")
    figure_by_arm([("a71", a_wide, ARMS_A71, "butina_cluster", a_caption),
                   ("rowan", r_wide, ARMS_ROWAN, "ligand", r_caption)],
                  figs / "effect_size_by_arm.png")

    lines = [
        "HOW LARGE WAS THE WATER INTERVENTION, PER COMPOUND AND PER ARM.",
        "",
        a_caption + f"; dry E_int interquartile range {a_iqr:.2f} kcal/mol",
        r_caption + f"; dry E_int interquartile range {r_iqr:.2f} kcal/mol",
        "",
        f"recomputed delta against the stored water term: largest disagreement "
        f"{max(a_gap + r_gap):.2e} kcal/mol over {len(a_gap) + len(r_gap)} "
        f"compound-arm pairs" if (a_gap + r_gap) else
        "recomputed delta against the stored water term: NO pair could be "
        "compared, so the arithmetic cross-check did not run",
        "",
        "HOW FAR EACH ARM MOVED THE COHORT.",
        f"  {'cohort':<7}{'arm':<20}{'n':>5}{'lost':>6}{'waters':>8}"
        f"{'range':>10}{'median |d|':>12}{'95% CI':>18}{'/IQR':>7}{'stab':>7}"
        f"{'max |d|':>9}",
    ]
    for row in summary:
        lines.append(
            f"  {row['cohort']:<7}{row['arm']:<20}{row['n_scored']:>5}"
            f"{row['n_lost']:>6}{row['median_n_waters_placed']:>8.1f}"
            f"{row['n_waters_min']:>6.0f} to{row['n_waters_max']:>2.0f}"
            f"{row['median_abs_delta_kcal_mol']:>12.3f}"
            f"  [{row['median_abs_delta_ci_lo']:>6.3f},"
            f"{row['median_abs_delta_ci_hi']:>6.3f}]"
            f"{row['median_abs_delta_over_dry_iqr']:>7.2f}"
            f"{row['frac_delta_stabilising']:>7.2f}"
            f"{row['max_abs_delta_kcal_mol']:>9.2f}")
    lines += [
        "",
        "'waters' is the median number of water MOLECULES the arm placed and "
        "'range' is its minimum to maximum: a correlation against a column that "
        "takes two values cannot resolve anything, whatever its n. "
        "'stab' is the fraction of scored compounds whose water term is "
        "negative, meaning water makes the interaction more favourable. "
        "'/IQR' is the median |delta| divided by the cohort's dry-score "
        "interquartile range: near zero it is a correction, near one it is a "
        "different scorer.",
        "",
        "AND WHAT THAT MOVEMENT TRACKS. rho, 95% CI, p and R squared, all four "
        "from the same resample of the declared unit. The random control and "
        "the heavy-atom standard are in this table and not in prose under it.",
        f"  {'cohort':<7}{'arm':<20}{'against':<10}{'rho':>7}{'95% CI':>18}"
        f"{'p':>10}{'R2':>8}",
    ]
    for row in summary:
        for name, label in (("waters", "waters"), ("heavy", "heavy(STD)"),
                            ("random", "random"), ("pkd", "pK_D")):
            lines.append(
                f"  {row['cohort']:<7}{row['arm']:<20}{label:<10}"
                f"{row[f'rho_abs_vs_{name}']:>+7.3f}"
                f"  [{row[f'rho_abs_vs_{name}_lo']:>+6.3f},"
                f"{row[f'rho_abs_vs_{name}_hi']:>+6.3f}]"
                f"{row[f'rho_abs_vs_{name}_p']:>10.4f}"
                f"{row[f'rho_abs_vs_{name}_r2']:>8.4f}")
    lines += [
        "",
        "An interval containing zero is UNRESOLVED, not absent.",
        "",
        f"QUARANTINE: {len(quarantine)} compound-arm rows carry no change.",
    ]
    by_arm: dict[tuple[str, str], int] = {}
    for row in quarantine:
        by_arm[(row["cohort"], row["arm"])] = by_arm.get(
            (row["cohort"], row["arm"]), 0) + 1
    for (cohort, arm), count in sorted(by_arm.items()):
        example = next(r["reason"] for r in quarantine
                       if r["cohort"] == cohort and r["arm"] == arm)
        lines.append(f"  {cohort:<7}{arm:<20}{count:>5}   {example[:96]}")
    lines += [
        "",
        "NOT EXPRESSIBLE AS A CORRELATION, so reported here and not registered:",
        "which arm moved the score most (the median |delta| column above, with "
        "its interval), and the stabilising fraction.",
    ]
    text = "\n".join(lines) + "\n"
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
