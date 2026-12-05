"""Rule data_figures: the data of desolvation_value drawn from its existing tables. Nothing is rescored or re-bootstrapped.

question  Against measured pK_D on A71EV2A, how do heavy-atom count, the gas interaction energy, gas plus desolvation and the desolvation
          term alone line up, point by point and by rank, and what are the claims' rho and intervals?
data      data/scored.csv (485 complexes, 175 Butina clusters), data/quarantine.csv (9 rows left out: 5 pK_D disagreements between the two
          input tables, 4 blank MOPAC energies; 494 in, 485 kept), results/claims.json (D0 to D4, adjudicated by claimcheck relate,
          resampling unit butina_cluster), results/arms.csv (analyse.py's own 10,000-draw cluster bootstrap, listed beside it).
method    Each panel is one complexes-by-series scatter; the lower row replaces both axes by ranks (1 = smallest) so a monotone relation is
          a diagonal. The dot plot reads rho and the 95% interval from claims.json; arms.csv is not plotted. One point is one complex.
          The unit of the intervals is the Butina cluster.
controls  tests/test_figures_data.py: perfect ranks give a diagonal, the quarantine count is 9 of 494, the figures have no defect.
units     pK_D (log units), energies kcal/mol, heavy atoms (count), rho dimensionless. A working energy scorer has a NEGATIVE rho with pK_D.
cost      seconds.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, "/home/ben/code/shared/lib")
import figkit  # noqa: E402

HERE = Path(__file__).resolve().parent
SERIES = [("n_heavy", "heavy atoms", "D0_size_is_the_bar"), ("e_int_gas_kcal", "gas E_int\n(kcal/mol)", "D1_gas_interaction_ranks"),
          ("e_int_solv_kcal", "gas + desolv.\n(kcal/mol)", "D2_desolvation_adds_ranking"),
          ("ddG_solv_kcal", "desolvation\n(kcal/mol)", "D3_desolvation_alone")]
CONTROL = ("random_control", "random control", "D4_control_finds_nothing")


def read_csv(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def rank_table(rows: list[dict]) -> list[dict]:
    y = np.array([float(r["experimental_pKD"]) for r in rows])
    ry = rankdata(y)
    cols = {c: rankdata([float(r[c]) for r in rows]) for c, _, _ in SERIES + [CONTROL]}
    return [{"complex_name": r["complex_name"], "butina_cluster": r["butina_cluster"], "experimental_pKD": r["experimental_pKD"],
             "rank_pKD": ry[i], **{f"rank_{c}": cols[c][i] for c in cols}} for i, r in enumerate(rows)]


def claim_map(claims: dict) -> dict:
    return {r["id"]: r for r in claims["relationships"]}


def draw_scatter(rows, cm, caption):
    plt = figkit.setup()
    W, H = 170 * figkit.MM, 100 * figkit.MM
    cap_h = figkit.caption_height_in(caption, W)
    fig, axes = plt.subplots(2, 4, figsize=(W, H))
    fig.subplots_adjust(left=0.07, right=0.99, top=0.86, bottom=(cap_h + 0.55) / H, wspace=0.45, hspace=0.9)
    y = np.array([float(r["experimental_pKD"]) for r in rows]); ry = rankdata(y)
    for j, (c, lab, cid) in enumerate(SERIES):
        x = np.array([float(r[c]) for r in rows]); rx = rankdata(x)
        a, b = axes[0, j], axes[1, j]
        a.plot(x, y, "o", ms=1.6, mew=0, color=figkit.BLUE, alpha=0.5)
        b.plot(rx, ry, "o", ms=1.6, mew=0, color=figkit.BLUE, alpha=0.5)
        b.plot([0, len(x)], [0, len(x)], color=figkit.BLACK, lw=0.5)
        r = cm[cid]
        a.set_title(f"{lab.split(chr(10))[0]}: rho {r['estimate']:+.2f}\n[{r['ci_lo']:+.2f}, {r['ci_hi']:+.2f}]", fontsize=7, loc="left")
        a.set_xlabel(lab); b.set_xlabel("rank of " + lab.split("\n")[0])
        if j == 0:
            a.set_ylabel("measured pK_D"); b.set_ylabel("rank of pK_D")
    figkit.add_caption(fig, caption, W)
    return fig


def draw_dot(cm, arms, caption):
    plt = figkit.setup()
    W, H = 120 * figkit.MM, 62 * figkit.MM
    cap_h = figkit.caption_height_in(caption, W)
    fig, ax = plt.subplots(figsize=(W, H))
    fig.subplots_adjust(left=0.3, right=0.97, top=0.93, bottom=(cap_h + 0.5) / H)
    items = [(f"{cid.split('_')[0]} {lab.split(chr(10))[0]}", cm[cid], col) for (c, lab, cid), col in
             zip(SERIES + [CONTROL], [figkit.BLACK, figkit.BLUE, figkit.BLUE, figkit.BLUE, figkit.GREY])]
    for i, (lab, r, col) in enumerate(items):
        ax.hlines(i, r["ci_lo"], r["ci_hi"], color=col, lw=1.2)
        ax.plot(r["estimate"], i, "o", color=col, ms=4)
    ax.axvline(0, color=figkit.BLACK, lw=0.4)
    ax.set_yticks(range(len(items)), [t[0] for t in items])
    ax.set_ylim(len(items) - 0.5, -0.5)
    ax.set_xlim(-0.8, 0.8)
    ax.set_xlabel("Spearman rho with pK_D (energy scorers should be negative)")
    figkit.add_caption(fig, caption, W)
    return fig


def draw_quarantine(q, n_in, caption):
    plt = figkit.setup()
    W = 170 * figkit.MM
    H = (0.17 * (len(q) + 1) + 0.4) + figkit.caption_height_in(caption, W)
    fig = plt.figure(figsize=(W, H))
    cap_h = figkit.caption_height_in(caption, W)
    ax = fig.add_axes([0.01, (cap_h) / H, 0.98, 1 - (cap_h + 0.1) / H])
    ax.set_axis_off()
    n = len(q) + 1
    ax.text(0.0, 1, "complex", va="top", fontsize=7, fontweight="bold")
    ax.text(0.2, 1, "why it is left out", va="top", fontsize=7, fontweight="bold")
    for i, r in enumerate(q):
        yy = 1 - (i + 1) / n
        ax.text(0.0, yy, r["complex_name"], va="top", fontsize=7)
        ax.text(0.2, yy, r["reason"].replace("e_int_gas_kcal,e_int_solv_kcal,ddG_solv_kcal", "all three energies"), va="top", fontsize=7)
    figkit.add_caption(fig, caption, W)
    return fig


def captions(n_kept, n_clusters, n_q, n_in):
    base = f"desolvation_value, A71EV2A, {n_kept} complexes in {n_clusters} Butina clusters"
    return (base + ". One point per complex; lower row replaces both axes by ranks, diagonal y = x. rho and 95% interval from results/claims.json, resampled over clusters.",
            base + ". One dot per claim D0 to D4: rho with the 95% interval from results/claims.json, resampled over Butina clusters. A working energy scorer is negative.",
            f"desolvation_value, A71EV2A: {n_q} of {n_in} complexes left out of the {n_kept} scored. Source: data/quarantine.csv.")


def commentary(cm, arms, q, paths, n_in, n_kept) -> str:
    am = {r["arm"]: r for r in arms}
    key = {"D0_size_is_the_bar": "n_heavy", "D1_gas_interaction_ranks": "e_int_gas_kcal", "D2_desolvation_adds_ranking": "e_int_solv_kcal",
           "D3_desolvation_alone": "ddG_solv_kcal", "D4_control_finds_nothing": "random_control"}
    L = ["# desolvation_value: the data behind D0 to D4", "",
         f"Sources: {HERE}/data/scored.csv ({n_kept} complexes), {HERE}/data/quarantine.csv, {HERE}/results/claims.json, {HERE}/results/arms.csv.",
         f"Rows in {n_in}, kept {n_kept}, left out {len(q)} ({sum(r['reason'].startswith('pK_D disagrees') for r in q)} pK_D disagreements between the two input "
         f"tables, {sum(r['reason'].startswith('blank') for r in q)} blank MOPAC energies). Note: logs/join_and_score.txt calls all 9 'blank MOPAC energy'; the quarantine table says otherwise.",
         "", "rho with pK_D, plotted from claims.json (relate), beside analyse.py's own bootstrap (arms.csv):", ""]
    for cid, k in key.items():
        r = cm[cid]; a = am[k]
        L.append(f"- {cid}: {r['estimate']:+.4f} [{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}], verdict {r['verdict']} (claimed {r['claimed']}); "
                 f"arms.csv {float(a['rho']):+.4f} [{float(a['ci_lo']):+.4f}, {float(a['ci_hi']):+.4f}]")
    L += ["", "D0 to D3 are refuted because each claimed rho = 0 and each interval excludes 0; D4, the random control, agrees. "
          "Desolvation against heavy-atom count is rho +0.696 (logs/analyse.txt), so its signal is size.", "", *[f"Figure: {p}" for p in paths], ""]
    return "\n".join(L)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scored", required=True); ap.add_argument("--quarantine", required=True); ap.add_argument("--claims", required=True)
    ap.add_argument("--arms", required=True); ap.add_argument("--table", required=True); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    rows = read_csv(a.scored); q = read_csv(a.quarantine); cm = claim_map(json.load(open(a.claims))); arms = read_csv(a.arms)
    tab = rank_table(rows)
    with open(a.table, "w", newline="") as f:
        w = csv.DictWriter(f, list(tab[0])); w.writeheader(); w.writerows(tab)
    n_in = len(rows) + len(q); ncl = len({r["butina_cluster"] for r in rows})
    c1, c2, c3 = captions(len(rows), ncl, len(q), n_in)
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, fig in [("series_vs_pKD.png", draw_scatter(rows, cm, c1)), ("rho_dot.png", draw_dot(cm, arms, c2)),
                      ("quarantined_rows.png", draw_quarantine(q, n_in, c3))]:
        figkit.save(fig, str(out / name)); paths.append(str((out / name).resolve()))
    (out / "series_vs_pKD.commentary.md").write_text(commentary(cm, arms, q, paths, n_in, len(rows)))
    print(f"rows {len(rows)}, clusters {ncl}, quarantined {len(q)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
