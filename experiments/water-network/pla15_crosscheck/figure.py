"""Every arm against the PLA15 QM reference, on one set of axes.

The left panel is the scatter the whole comparison reduces to: predicted against
reference, with y = x drawn, so both the ranking and the offset are visible at
once. A method can sit on a steep line far from y = x, which is the case for
every MLP here and is why correlation and RMSE disagree so sharply.

The right panel is the charge question, which no committed run in either
repository has asked: UMA with the real formal charges against UMA forced
neutral, one point per system, coloured by how charged the system is.
"""

import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

STYLE = {
    "orb_energy_kcal_mol":  ("#7B4FA8", "o", "miel Orb, fake-neutral"),
    "mace_asis_kcal_mol":   ("#B4472C", "s", "MACE-OFF23, as supplied"),
    "mace_cut6_kcal_mol":   ("#D9975A", "^", "MACE-OFF23, our 6 A cut"),
    "uma_charged_kcal_mol": ("#2F6F4E", "D", "UMA, real charges"),
    "uma_neutral_kcal_mol": ("#7FB8A4", "v", "UMA, forced neutral"),
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scored"); ap.add_argument("--arms")
    ap.add_argument("--out"); ap.add_argument("--report")
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.scored, newline="")))
    arms = {r["arm"]: r for r in csv.DictReader(open(a.arms, newline=""))}
    ref = [float(r["reference_energy_kcal_mol"]) for r in rows]

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.4, 5.4))

    lo = min(ref) - 30
    hi = max(max(float(r[c]) for r in rows if r.get(c) not in ("", None))
             for c in STYLE if any(r.get(c) not in ("", None) for r in rows)) + 30
    hi = max(hi, max(ref) + 30)
    ax.plot([lo, hi], [lo, hi], "k--", lw=1, zorder=1, label="y = x")
    for col, (c, m, lab) in STYLE.items():
        v = [(float(r[col]), float(r["reference_energy_kcal_mol"]))
             for r in rows if r.get(col) not in ("", None)]
        if not v:
            continue
        st = arms.get(col, {})
        rho = f" rho {float(st['spearman']):+.2f}" if st.get("spearman") else ""
        ax.scatter([p[1] for p in v], [p[0] for p in v], s=52, c=c, marker=m,
                   edgecolor="white", linewidth=.7, zorder=3, label=lab + rho)
    ax.set_xlabel("PLA15 QM reference / kcal mol$^{-1}$")
    ax.set_ylabel("predicted interaction energy / kcal mol$^{-1}$")
    ax.set_title("Every arm against the QM reference", fontsize=11)
    ax.legend(fontsize=7.5, loc="upper left", framealpha=.95)
    ax.grid(alpha=.15, zorder=0)

    # ---- right: does the charge matter? ------------------------------------
    v = [(float(r["uma_neutral_kcal_mol"]), float(r["uma_charged_kcal_mol"]),
          abs(int(r["charge_receptor"])) + abs(int(r["charge_ligand"])), r["system"])
         for r in rows if r.get("uma_charged_kcal_mol") not in ("", None)
         and r.get("uma_neutral_kcal_mol") not in ("", None)]
    if v:
        q = [p[2] for p in v]
        s = bx.scatter([p[0] for p in v], [p[1] for p in v], s=70, c=q,
                       cmap="magma_r", edgecolor="white", linewidth=.8, zorder=3,
                       vmin=0, vmax=max(q))
        plt.colorbar(s, ax=bx, label="|charge on receptor| + |charge on ligand|")
        m0 = min(min(p[0] for p in v), min(p[1] for p in v)) - 20
        m1 = max(max(p[0] for p in v), max(p[1] for p in v)) + 20
        bx.plot([m0, m1], [m0, m1], "k--", lw=1, zorder=1)
        for x0, y0, _, name in v:
            if abs(x0 - y0) > 20:
                bx.annotate(name, (x0, y0), fontsize=7, xytext=(5, 4),
                            textcoords="offset points", color="0.3")
        bx.set_xlabel("UMA, forced neutral / kcal mol$^{-1}$")
        bx.set_ylabel("UMA, real formal charges / kcal mol$^{-1}$")
        bx.set_title("Does supplying the charge change the answer?", fontsize=11)
        bx.grid(alpha=.15, zorder=0)
    else:
        bx.text(.5, .5, "UMA arms not present", ha="center", va="center",
                transform=bx.transAxes, color="0.5")
        bx.set_axis_off()

    fig.suptitle(f"PLA15, {len(rows)} systems prepared by miel_benchmarking, "
                 f"scored here. Reference is a QM interaction energy, not an affinity.",
                 fontsize=10.5, y=.98)
    fig.tight_layout(rect=(0, 0, 1, .94))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=180)
    msg = f"wrote {a.out}"
    print(msg)
    if a.report:
        Path(a.report).write_text(msg + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
