#!/usr/bin/env python
"""The verdicts: every arm against every baseline, paired, resampling ligands.

    python analyse.py --cells data/cells_scored.csv --ligand data/per_ligand.csv \
        --waters data/waters_all.csv --tests logs/tests.txt \
        --out results/paired.csv --report results/verdicts.txt \
        --fig-arms figures/arms.png --fig-mechanism figures/mechanism.png

WHAT IS COMPARED, AND ON WHICH ROWS
------------------------------------
Two cohorts, kept apart because they answer different questions. The HEADLINE is
the 2,200 cells of job 67952, 200 ligands, the only rows where the published
-7.6 pp deposited-water result can be paired against. The FULL cohort is all
5,423 cells, 493 ligands, where the deposited arm does not exist and the
comparisons are against the dry baseline and the permuted control.

Within each cohort the split is all cells, DIAGONAL (the ligand's own crystal
structure) and OFF-DIAGONAL. Section 66 located the damage off-diagonal, 89.5%
to 89.0% on the diagonal against 7.6 pp lost overall, so a gain that is not
off-diagonal is not the gain this experiment predicted.

Every difference is paired cell by cell and resampled over LIGANDS, because
cells sharing a ligand are not independent. Three numbers travel together: the
difference with its interval and the resampling unit named, an exact sign test
over ligands, and R squared between the two arms' per-ligand rates. An interval
containing zero is UNRESOLVED, never absent.

THE ORACLE IS REPORTED SEPARATELY AND LABELLED. It displaces waters using the
crystal pose, which is the pose the metric scores against. It bounds what
perfect displacement could reach and it is not a method.

THE FIGURE. One point is one ligand: its success rate under an arm against its
rate under the dry baseline, with y = x drawn, so a ligand above the line is one
the waters helped. The mechanism figure plots the obstruction count against the
outcome with one point per cell and arm, which is the quantity section 66's
explanation is about and which nothing has measured directly before.

M1 IS COMPUTED ON THE METHOD AND CONTROL ROWS ONLY, as registered. The oracle
keeps no water within the displacement cutoff of the crystal ligand, so its
obstruction count is zero by construction (ERRORS #311); pooling it would make
the correlation describe the design. Its mean count is printed beside M1 as a
property of the design and never enters the estimate.

`--label` names the reading on every figure and at the top of the report, so a
partial batch cannot be mistaken for the complete run once the file travels.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stats_arms as S  # noqa: E402

ARMS = ["gcmc_self", "gcmc_perm", "gcmc_oracle", "deposited"]
LABEL = {"gcmc_self": "GCMC, this ligand's dry pose (METHOD)",
         "gcmc_perm": "GCMC, another ligand's dry pose (CONTROL)",
         "gcmc_oracle": "GCMC, the crystal pose (ORACLE)",
         "deposited": "deposited crystal waters (job 67952)",
         "dry": "no waters (job 66901)"}
COLOUR = {"gcmc_self": "#1f77b4", "gcmc_perm": "#7f7f7f",
          "gcmc_oracle": "#2ca02c", "deposited": "#d62728"}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--ligand", required=True, type=Path)
    p.add_argument("--waters", required=True, type=Path)
    p.add_argument("--envelope", required=True, type=Path,
                   help="data/pose_envelope.csv. Cells whose crystal pose has "
                        "no heavy atom inside the GCMC sphere are reported "
                        "separately, never silently dropped")
    p.add_argument("--quarantine", required=True, type=Path,
                   help="the per-receptor grand canonical quarantine table. "
                        "Nothing is dropped on it; the headline is reported "
                        "with and without those receptors' cells and the "
                        "difference between the two is the finding")
    p.add_argument("--tests", required=True, type=Path,
                   help="the known-answer report; its presence is the point")
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--fig-arms", required=True, type=Path)
    p.add_argument("--fig-mechanism", required=True, type=Path)
    p.add_argument("--n-boot", type=int, default=10000)
    p.add_argument("--label", default="",
                   help="what this reading is, printed on every figure and at "
                        "the top of the report")
    p.add_argument("--obstruct", type=float, default=2.0,
                   help="the counting distance behind n_obstructing, for labels")
    return p.parse_args(argv)


#: The arms whose obstruction counts can vary. The oracle's is zero by
#: construction at any counting distance at or below the displacement cutoff.
MECHANISM_ARMS = ("gcmc_self", "gcmc_perm")


def mechanism_rows(waters: pd.DataFrame) -> pd.DataFrame:
    """The rows M1 is registered on: method and control, outcome present."""
    m = waters.dropna(subset=["n_obstructing", "rmsd_top1"])
    return m[m.arm.isin(MECHANISM_ARMS)]


def contrasts(cells: pd.DataFrame, cohort: str, n_boot: int) -> list[dict]:
    rows = []
    subsets = {"all": cells,
               "diagonal": cells[cells.diagonal],
               "off_diagonal": cells[~cells.diagonal]}
    pairs = [(a, "dry") for a in ARMS] + \
            [("gcmc_self", "gcmc_perm"), ("gcmc_self", "deposited"),
             ("gcmc_oracle", "gcmc_self")]
    for subset, sub in subsets.items():
        for a, b in pairs:
            ca, cb = f"rmsd_{a}", f"rmsd_{b}"
            if ca not in sub or cb not in sub:
                continue
            r = S.paired_rate_difference(S.success(sub[ca]), S.success(sub[cb]),
                                         sub.ligand.to_numpy(), n_boot=n_boot)
            rows.append(dict(cohort=cohort, subset=subset, arm=a, baseline=b,
                             verdict=S.verdict(r["ci_lo"], r["ci_hi"]), **r))
    return rows


def main(argv=None) -> int:
    a = parse_args(argv)
    if not a.tests.exists():
        raise SystemExit("the known-answer report is absent; refusing to analyse")
    cells = pd.read_csv(a.cells)
    waters = pd.read_csv(a.waters)

    qt = pd.read_csv(a.quarantine)
    bad = set(qt[qt.quarantined].receptor)
    keep = ~cells.receptor.isin(bad)

    rows = contrasts(cells, "full", a.n_boot)
    rows += contrasts(cells[cells.in_q41], "headline", a.n_boot)
    # The same contrasts with the quarantined receptors' cells removed. A run
    # that accepted zero candidate moves produced its map by a different method
    # from the rest, so the question is whether the headline moves when they go,
    # not whether they should have been there.
    rows += contrasts(cells[keep], "full_excl_quarantine", a.n_boot)
    rows += contrasts(cells[cells.in_q41 & keep], "headline_excl_quarantine",
                      a.n_boot)

    # Cells whose crystal pose sits entirely outside the sphere its waters came
    # from. Their waters describe a different piece of the protein, and a
    # docking into them succeeds and returns an RMSD with nothing to say so.
    # Restricted to the cells analysed, so a partial batch's counts share one
    # denominator rather than mixing this batch with the whole cross-dock.
    env = pd.read_csv(a.envelope)
    env = env[env.cell.isin(set(cells.cell))]
    outside = set(env[env.crystal_frac_in_sphere == 0].cell)
    inside = ~cells.cell.isin(outside)
    rows += contrasts(cells[inside], "full_in_sphere", a.n_boot)
    rows += contrasts(cells[cells.in_q41 & inside], "headline_in_sphere", a.n_boot)
    out = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, index=False)

    lines = ["THE THREE NUMBERS, per contrast, resampling LIGANDS", ""]
    if a.label:
        lines = [a.label, f"{len(cells)} cells, {cells.ligand.nunique()} ligands, "
                 f"{cells.receptor.nunique()} receptors", ""] + lines
    lines.insert(len(lines) - 1,f"cells whose crystal pose has no atom in the sphere: "
                    f"{int((~inside).sum())} of {len(cells)}; the 20 A refusal "
                    f"in select_waters.py caught "
                    f"{int(env[env.crystal_frac_in_sphere == 0].refused_by_threshold.sum())} "
                    f"of them, which is why the exclusion is applied here instead")
    lines.insert(len(lines) - 1, f"quarantined receptors: {len(bad)} of "
                 f"{qt.receptor.nunique()}, removing "
                 f"{int((~keep).sum())} of {len(cells)} cells")
    lines.insert(len(lines) - 1, "")
    for cohort in ("headline", "headline_in_sphere", "headline_excl_quarantine",
                   "full", "full_in_sphere", "full_excl_quarantine"):
        c = out[out.cohort == cohort]
        if c.empty:
            continue
        n_l = int(c.n_ligands.max())
        lines.append(f"=== {cohort} ({n_l} ligands) ===")
        for subset in ("all", "diagonal", "off_diagonal"):
            s = c[c.subset == subset]
            if s.empty:
                continue
            lines.append(f"  -- {subset} --")
            for _, r in s.iterrows():
                tag = "  ORACLE" if r.arm == "gcmc_oracle" else ""
                lines.append(
                    f"    {r.arm:12s} vs {r.baseline:10s} "
                    f"{r.delta_pp:+6.2f} pp  95% CI [{r.ci_lo:+6.2f}, {r.ci_hi:+6.2f}] "
                    f"over {int(r.n_ligands)} ligands, p = {r.p_sign:.4g}, "
                    f"R2 = {r.r2:.3f}  {r.verdict}{tag}")
                lines.append(
                    f"        {r.rate_a:.2f}% vs {r.rate_b:.2f}% on {int(r.n_cells)} "
                    f"cells, {int(r.n_discordant)} discordant, ligands "
                    f"{int(r.n_ligand_wins)} up / {int(r.n_ligand_losses)} down")
        lines.append("")

    # The mechanism, which is what section 66 inferred and never measured.
    m = mechanism_rows(waters)
    everything = waters.dropna(subset=["n_obstructing", "rmsd_top1"])
    if len(m):
        m1 = S.cluster_bootstrap_spearman(m.n_obstructing, m.rmsd_top1, m.ligand,
                                          n_boot=min(a.n_boot, 2000))
        lines += ["M1 obstructing waters against the pose that came out, "
                  "METHOD and CONTROL rows only, as registered",
                  f"  rho = {m1['rho']:+.3f}, 95% CI [{m1['ci_lo']:+.3f}, "
                  f"{m1['ci_hi']:+.3f}] over {m.ligand.nunique()} ligands, "
                  f"p = {m1['p']:.3g}, R2 = {m1['rho']**2:.3f}, "
                  f"n = {len(m)} (cell, arm) rows"]
        for arm in ("gcmc_self", "gcmc_perm", "gcmc_oracle"):
            sub = everything[everything.arm == arm]
            if len(sub):
                lines.append(f"    {arm:12s} mean obstructing "
                             f"{sub.n_obstructing.mean():.3f}, "
                             f"{100*(sub.n_obstructing > 0).mean():.1f}% of cells "
                             f"have at least one"
                             + ("  (DESIGN PROPERTY: zero by construction, "
                                "not in M1)" if arm == "gcmc_oracle" else ""))
    w = waters.drop_duplicates("cell").dropna(subset=["n_obstructing_self",
                                                      "n_obstructing_perm"])
    if len(w):
        d = w.n_obstructing_self - w.n_obstructing_perm
        lines += ["", "M2 the method's obstruction against the control's, per cell",
                  f"  mean difference {d.mean():+.3f} waters "
                  f"(method {w.n_obstructing_self.mean():.3f}, "
                  f"control {w.n_obstructing_perm.mean():.3f}) over {len(w)} cells",
                  f"  pearson r = {np.corrcoef(w.n_obstructing_self, w.n_obstructing_perm)[0,1]:.4f}"]
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

    per = pd.read_csv(a.ligand)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    live = [x for x in ARMS if f"succ_{x}" in per and per[f"succ_{x}"].notna().any()]
    fig, ax = plt.subplots(1, len(live) + 1, figsize=(3.4 * (len(live) + 1), 3.8))
    for k, arm in enumerate(live):
        sub = per.dropna(subset=[f"succ_{arm}", "succ_dry"])
        ax[k].scatter(100 * sub.succ_dry, 100 * sub[f"succ_{arm}"], s=14,
                      alpha=0.45, color=COLOUR[arm], edgecolors="none")
        ax[k].plot([0, 100], [0, 100], ls="--", lw=1, color="0.35")
        ax[k].set_xlabel("dry, % of cells under 2 A")
        ax[k].set_ylabel(f"{arm}, %")
        ax[k].set_title(LABEL[arm], fontsize=8)
        ax[k].set_xlim(-3, 103); ax[k].set_ylim(-3, 103)
    axd = ax[-1]
    d = out[(out.cohort == "full") & (out.subset != "all") &
            (out.baseline == "dry") & (out.arm.isin(live))]
    ypos, labels = [], []
    for i, (_, r) in enumerate(d.iterrows()):
        axd.errorbar(r.delta_pp, i, xerr=[[r.delta_pp - r.ci_lo], [r.ci_hi - r.delta_pp]],
                     fmt="o", color=COLOUR.get(r.arm, "0.3"), capsize=3, ms=5)
        ypos.append(i); labels.append(f"{r.arm.replace('gcmc_','')} "
                                                 f"{'diag' if r.subset == 'diagonal' else 'off-diag'}")
    axd.axvline(0, ls="--", lw=1, color="0.35")
    axd.axvline(-7.6, ls=":", lw=1, color="#d62728")
    axd.set_yticks(ypos); axd.set_yticklabels(labels, fontsize=7)
    axd.set_xlabel("difference from dry, pp\n(95% CI over ligands)")
    axd.set_title("dotted red: job 67952's -7.6 pp", fontsize=8)
    prefix = f"{a.label}\n" if a.label else ""
    fig.suptitle(f"{prefix}A71EV2A cross-dock, {len(cells)} cells, "
                 f"{cells.ligand.nunique()} ligands, {cells.receptor.nunique()} "
                 f"receptors. One point is one ligand; intervals resample ligands.",
                 fontsize=9)
    fig.tight_layout()
    a.fig_arms.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.fig_arms, dpi=150)

    fig2, ax2 = plt.subplots(1, 2, figsize=(10.5, 4.6))
    for arm in ("gcmc_self", "gcmc_perm", "gcmc_oracle"):
        sub = everything[everything.arm == arm]
        if len(sub):
            j = np.random.default_rng(0).normal(0, 0.06, len(sub))
            lab = arm if arm in MECHANISM_ARMS else f"{arm} (0 by construction, not in M1)"
            ax2[0].scatter(sub.n_obstructing + j, sub.rmsd_top1, s=4, alpha=0.15,
                           color=COLOUR[arm], edgecolors="none", label=lab)
    ax2[0].axhline(2.0, ls="--", lw=1, color="0.35", label="2 A")
    ax2[0].set_xlabel(f"waters within {a.obstruct:g} A of the crystal ligand (jittered)")
    ax2[0].set_ylabel("top-1 RMSD (A)")
    leg = ax2[0].legend(frameon=False, fontsize=7, markerscale=3)
    for h in leg.legend_handles:
        h.set_alpha(1)
    if len(m):
        ax2[0].set_title(f"M1, method and control: rho = {m1['rho']:+.3f}, "
                         f"95% CI [{m1['ci_lo']:+.3f}, {m1['ci_hi']:+.3f}] over "
                         f"{m.ligand.nunique()} ligands", fontsize=8)
    if len(w):
        ax2[1].scatter(w.n_obstructing_perm + np.random.default_rng(1).normal(0, .08, len(w)),
                       w.n_obstructing_self + np.random.default_rng(2).normal(0, .08, len(w)),
                       s=5, alpha=0.2, color="#1f77b4", edgecolors="none")
        lim = max(1, int(max(w.n_obstructing_perm.max(), w.n_obstructing_self.max())))
        ax2[1].plot([0, lim], [0, lim], ls="--", lw=1, color="0.35")
        ax2[1].set_xlabel("obstructing waters, CONTROL (another ligand's pose)")
        ax2[1].set_ylabel("obstructing waters, METHOD (this ligand's pose)")
    fig2.suptitle(f"{prefix}The mechanism section 66 inferred: waters where the "
                  f"answer has to go. M1 uses {len(m)} method and control (cell, arm) "
                  f"rows over {m.ligand.nunique()} ligands; right panel {len(w)} cells.",
                  fontsize=9)
    fig2.tight_layout()
    fig2.savefig(a.fig_mechanism, dpi=150)
    return 0


if __name__ == "__main__":
    sys.exit(main())
