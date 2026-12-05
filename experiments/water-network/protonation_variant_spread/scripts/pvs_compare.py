"""Compare recorded protonation states and formal charges across A71EV2A treatments.

Lab-book entry (2026-12-05):
1. Question and falsification: Do the five protonation treatments of the A71EV2A crystal cohort
   (`protonated`, `protonated_ionpair`, `protonated_ph50`, `protonated_ph80`, `protonated_propka`)
   assign different residue protonation states and formal charges? A non-zero fraction of differing
   structures (at least 0.05) confirms a genuine treatment axis, whereas a zero fraction refutes
   the difference claim and shows two treatments are identical.
2. Files, rows, and independent units: Input receipts are `*_protonation.json` in
   `/home/ben/code/shared/data/protonated`, `protonated_ionpair`, `protonated_ph50`,
   `protonated_ph80`, and `protonated_propka` (925 structures per treatment). Outputs are
   `data/structures.csv` (per structure and treatment), `data/pairs.csv` (per structure and
   treatment pair), `data/by_structure.csv` (one row per paired structure across treatments), and
   `data/quarantine.csv`; the independent resampling unit is `structure`.
3. Method and design choices: Read each JSON receipt with `status == "ok"` and non-empty
   `states`, intersect shared residue keys `(chain, resid, resname)` and compare `states` and
   `net_charge` against the `protonated` (pH 7.0 neutral dyad) baseline, writing the tables and
   scatter plot `figures/protonation_spread.png`. Choices that could have gone differently:
   comparing PDB hydrogen coordinates instead of recorded JSON `states`, or dropping structures
   with any unshared residue instead of intersecting shared keys.
4. Controls: Known-answer controls compare pH 5.0 net formal charge shift against sidechain plus
   termini charge shift (`spearman` = 1.0) and compare `protonated` against itself (`fraction` =
   0.0 differing). Random control correlates a seeded Gaussian draw per structure against pH 5.0
   net formal charge shift (`spearman` = 0.0).
5. Units and sign conventions: `net_charge`, `net_charge_difference`, and `*_net_charge_diff` are
   in `elementary_charge` (signed; positive shift means more positive than `protonated`);
   `n_states`, `n_states_differing`, and `*_n_states_differing` are in `residues`;
   `*_any_state_differs` and `charge_and_states_agree` are `dimensionless` binary indicators
   (0 or 1); `random_control` is `dimensionless`.
6. Cost: Seconds of CPU on one core reading 4,625 local JSON files, with no GPU.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import random
from collections import Counter
from itertools import combinations
from pathlib import Path

BASELINE_TREATMENT = "protonated"

TREATMENT_SHORT = {
    "protonated_ph50": ("ph50", "pH 5.0"),
    "protonated_ph80": ("ph80", "pH 8.0"),
    "protonated_ionpair": ("ionpair", "ion-pair"),
    "protonated_propka": ("propka", "propka"),
}


def states_of(rec: dict) -> dict[str, str]:
    """Return residue key -> assigned state from a protonation receipt."""
    s = rec.get("states")
    if isinstance(s, dict):
        return {str(k): str(v) for k, v in s.items()}
    if isinstance(s, list):
        out: dict[str, str] = {}
        for i, e in enumerate(s):
            if isinstance(e, dict):
                key = "/".join(str(e.get(k, "")) for k in ("chain", "resid", "resname") if k in e) or str(i)
                out[key] = str(e.get("state", e.get("name", e)))
            else:
                out[str(i)] = str(e)
        return out
    return {}


def compare_receipts(r1: dict, r2: dict) -> dict[str, object]:
    """Compare residue states and net formal charges between two ok receipts."""
    s1, s2 = states_of(r1), states_of(r2)
    shared = set(s1) & set(s2)
    diff = sorted(k for k in shared if s1[k] != s2[k])
    q1, q2 = r1.get("net_charge"), r2.get("net_charge")
    dq = None
    if isinstance(q1, (int, float)) and isinstance(q2, (int, float)):
        dq = q2 - q1
    parts_1 = _parts_charge(r1)
    parts_2 = _parts_charge(r2)
    dq_parts = (parts_2 - parts_1) if (parts_1 is not None and parts_2 is not None) else None
    return {
        "n_shared_residues": len(shared),
        "n_only_in_a": len(set(s1) - set(s2)),
        "n_only_in_b": len(set(s2) - set(s1)),
        "n_states_differing": len(diff),
        "any_state_differs": int(bool(diff)),
        "net_charge_a": q1,
        "net_charge_b": q2,
        "net_charge_difference": dq,
        "parts_charge_difference": dq_parts,
        "net_charge_differs": int(bool(dq)) if dq is not None else "",
        "charge_and_states_agree": int(bool(diff) == bool(dq)) if dq is not None else "",
        "residues_differing": "|".join(diff)[:300],
    }


def _parts_charge(rec: dict) -> float | None:
    sc = rec.get("net_charge_sidechains")
    tm = rec.get("net_charge_termini")
    if isinstance(sc, (int, float)) and isinstance(tm, (int, float)):
        return float(sc) + float(tm)
    return None


def _write_csv(path: str | Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames if fieldnames is not None else list(rows[0])
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def _draw_scatter(by_rows: list[dict], fig_path: str | Path, seed: int) -> None:
    """Draw differing states against formal charge shift per treatment, with no canvas clutter."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(fig_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rng = random.Random(seed + 17)
    colors = {
        "ph50": "#1f77b4",
        "ionpair": "#d95f02",
        "propka": "#2ca02c",
        "ph80": "#7f7f7f",
    }
    markers = {
        "ph50": "o",
        "ionpair": "^",
        "propka": "s",
        "ph80": "x",
    }

    fig, ax = plt.subplots(figsize=(183 / 25.4, 110 / 25.4), dpi=300)
    for t_key, (short, label) in TREATMENT_SHORT.items():
        xs, ys = [], []
        for row in by_rows:
            x_val = row.get(f"{short}_n_states_differing")
            y_val = row.get(f"{short}_net_charge_diff")
            if x_val == "" or y_val == "" or x_val is None or y_val is None:
                continue
            xs.append(float(x_val) + rng.uniform(-0.15, 0.15))
            ys.append(float(y_val) + rng.uniform(-0.15, 0.15))
        if xs:
            ax.scatter(
                xs,
                ys,
                s=10,
                alpha=0.35,
                color=colors[short],
                marker=markers[short],
                linewidths=0.5,
                label=label,
            )

    ax.set_xlabel("Differing residue states against pH 7.0 (residues)", fontsize=8)
    ax.set_ylabel("Net formal charge shift (elementary charge)", fontsize=8)
    ax.tick_params(axis="both", which="major", labelsize=7)
    ax.minorticks_off()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.75)
    ax.spines["bottom"].set_linewidth(0.75)
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)

    commentary_path = out_path.with_suffix(".commentary.md")
    commentary_path.write_text(
        f"# Protonation treatment spread across A71EV2A structures\n\n"
        f"- **System:** A71EV2A prepared crystal structures under five protonation treatments "
        f"(`protonated`, `protonated_ph50`, `protonated_ph80`, `protonated_ionpair`, `protonated_propka`).\n"
        f"- **Cohort size:** {len(by_rows)} paired structures (after quarantining structures failing validation).\n"
        f"- **What one point is:** One paired structure compared against the `protonated` (pH 7.0, neutral dyad) "
        f"baseline, with uniform jitter of +/- 0.15 units on both axes to separate identical integer counts.\n"
        f"- **Marks and colours:** Blue circles show `protonated_ph50` (pH 5.0); orange triangles show "
        f"`protonated_ionpair` (ion-pair dyad); green squares show `protonated_propka`; grey crosses show "
        f"`protonated_ph80` (pH 8.0).\n"
        f"- **Error bars:** None; each point is a deterministic comparison of recorded JSON receipts.\n"
    )


def run_compare(
    root: str,
    treatments: list[str],
    out_structures: str,
    out_pairs: str,
    out_quarantine: str,
    out_by_structure: str | None = None,
    out_figure: str | None = None,
    seed: int = 20261205,
) -> dict:
    """Run the receipt comparison and write all tables and optional figure."""
    recs: dict[str, dict[str, dict]] = {}
    srows: list[dict] = []
    quarantine: list[dict] = []

    for t in treatments:
        for p in sorted(glob.glob(os.path.join(root, t, "*_protonation.json"))):
            name = os.path.basename(p).replace("_protonation.json", "")
            try:
                with open(p) as fh:
                    rec = json.load(fh)
            except (OSError, json.JSONDecodeError) as e:
                quarantine.append(dict(structure=name, treatment=t, reason=f"receipt unreadable: {type(e).__name__}"))
                continue
            st = states_of(rec)
            if not st:
                quarantine.append(
                    dict(
                        structure=name,
                        treatment=t,
                        reason="receipt has no readable `states`; an empty assignment would compare equal to "
                        "another empty one and make the treatments look identical",
                    )
                )
                continue
            recs.setdefault(name, {})[t] = rec
            flips = rec.get("his_ring_flips")
            srows.append(
                dict(
                    structure=name,
                    treatment=t,
                    ph=rec.get("ph"),
                    dyad_mode=rec.get("dyad_mode"),
                    method=str(rec.get("method", ""))[:120],
                    status=rec.get("status"),
                    excluded=int(bool(rec.get("excluded"))),
                    propka_ok=int(bool(rec.get("propka_ok"))),
                    net_charge=rec.get("net_charge"),
                    net_charge_sidechains=rec.get("net_charge_sidechains"),
                    net_charge_termini=rec.get("net_charge_termini"),
                    n_states=len(st),
                    n_residues=rec.get("n_residues"),
                    his_ring_flips=flips if not isinstance(flips, (list, dict)) else len(flips or []),
                    n_hydrogens=rec.get("n_hydrogens"),
                )
            )

    prows: list[dict] = []
    by_rows: list[dict] = []
    rng = random.Random(seed)

    for name, by_t in sorted(recs.items()):
        for t1, t2 in combinations(treatments, 2):
            if t1 not in by_t or t2 not in by_t:
                quarantine.append(
                    dict(
                        structure=name,
                        treatment=f"{t1}|{t2}",
                        reason="one of the pair has no usable receipt for this structure",
                    )
                )
                continue
            r1, r2 = by_t[t1], by_t[t2]
            if r1.get("status") != "ok" or r2.get("status") != "ok":
                quarantine.append(
                    dict(
                        structure=name,
                        treatment=f"{t1}|{t2}",
                        reason=f"status not ok: {r1.get('status')} / {r2.get('status')}",
                    )
                )
                continue
            cmp = compare_receipts(r1, r2)
            prows.append(
                dict(
                    structure=name,
                    treatment_a=t1,
                    treatment_b=t2,
                    n_shared_residues=cmp["n_shared_residues"],
                    n_only_in_a=cmp["n_only_in_a"],
                    n_only_in_b=cmp["n_only_in_b"],
                    n_states_differing=cmp["n_states_differing"],
                    any_state_differs=cmp["any_state_differs"],
                    net_charge_a=cmp["net_charge_a"],
                    net_charge_b=cmp["net_charge_b"],
                    net_charge_difference=cmp["net_charge_difference"],
                    net_charge_differs=cmp["net_charge_differs"],
                    charge_and_states_agree=cmp["charge_and_states_agree"],
                    residues_differing=cmp["residues_differing"],
                )
            )

        if all(t in by_t and by_t[t].get("status") == "ok" for t in treatments if t == BASELINE_TREATMENT or t in TREATMENT_SHORT):
            if BASELINE_TREATMENT in by_t and by_t[BASELINE_TREATMENT].get("status") == "ok":
                base = by_t[BASELINE_TREATMENT]
                self_cmp = compare_receipts(base, base)
                row: dict[str, object] = {
                    "structure": name,
                    "n_states_ph70": len(states_of(base)),
                    "net_charge_ph70": base.get("net_charge"),
                    "self_n_states_differing": self_cmp["n_states_differing"],
                    "self_any_state_differs": self_cmp["any_state_differs"],
                    "random_control": round(rng.gauss(0.0, 1.0), 6),
                }
                for t_key, (short, _) in TREATMENT_SHORT.items():
                    if t_key in by_t and by_t[t_key].get("status") == "ok":
                        c = compare_receipts(base, by_t[t_key])
                        row[f"{short}_n_states_differing"] = c["n_states_differing"]
                        row[f"{short}_any_state_differs"] = c["any_state_differs"]
                        row[f"{short}_net_charge_diff"] = "" if c["net_charge_difference"] is None else c["net_charge_difference"]
                        row[f"{short}_parts_charge_diff"] = "" if c["parts_charge_difference"] is None else c["parts_charge_difference"]
                    else:
                        row[f"{short}_n_states_differing"] = ""
                        row[f"{short}_any_state_differs"] = ""
                        row[f"{short}_net_charge_diff"] = ""
                        row[f"{short}_parts_charge_diff"] = ""
                by_rows.append(row)

    _write_csv(
        out_structures,
        srows,
        fieldnames=[
            "structure", "treatment", "ph", "dyad_mode", "method", "status", "excluded", "propka_ok",
            "net_charge", "net_charge_sidechains", "net_charge_termini", "n_states", "n_residues",
            "his_ring_flips", "n_hydrogens",
        ],
    )
    _write_csv(
        out_pairs,
        prows,
        fieldnames=[
            "structure", "treatment_a", "treatment_b", "n_shared_residues", "n_only_in_a", "n_only_in_b",
            "n_states_differing", "any_state_differs", "net_charge_a", "net_charge_b",
            "net_charge_difference", "net_charge_differs", "charge_and_states_agree", "residues_differing",
        ],
    )
    _write_csv(out_quarantine, quarantine, fieldnames=["structure", "treatment", "reason"])

    if out_by_structure:
        by_cols = [
            "structure", "n_states_ph70", "net_charge_ph70",
            "self_n_states_differing", "self_any_state_differs", "random_control",
        ]
        for short, _ in TREATMENT_SHORT.values():
            by_cols.extend([
                f"{short}_n_states_differing",
                f"{short}_any_state_differs",
                f"{short}_net_charge_diff",
                f"{short}_parts_charge_diff",
            ])
        _write_csv(out_by_structure, by_rows, fieldnames=by_cols)

    if out_figure:
        _draw_scatter(by_rows, out_figure, seed)

    by_pair: Counter[str] = Counter()
    tot_pair: Counter[str] = Counter()
    for r in prows:
        k = f"{r['treatment_a']} vs {r['treatment_b']}"
        tot_pair[k] += 1
        if r["any_state_differs"]:
            by_pair[k] += 1

    return dict(
        treatments=treatments,
        structures=len(recs),
        structure_rows=len(srows),
        pair_rows=len(prows),
        by_structure_rows=len(by_rows),
        quarantined=len(quarantine),
        quarantine_reasons=dict(Counter(q["reason"][:60] for q in quarantine)),
        share_differing_by_pair={k: round(by_pair[k] / tot_pair[k], 4) for k in sorted(tot_pair)},
        n_differing_by_pair={k: by_pair[k] for k in sorted(tot_pair)},
        n_compared_by_pair=dict(tot_pair),
        charge_state_disagreements=sum(1 for r in prows if r["charge_and_states_agree"] == 0),
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--treatments", required=True)
    ap.add_argument("--out-structures", required=True)
    ap.add_argument("--out-pairs", required=True)
    ap.add_argument("--out-quarantine", required=True)
    ap.add_argument("--out-by-structure", default=None)
    ap.add_argument("--out-figure", default=None)
    ap.add_argument("--seed", type=int, default=20261205)
    a = ap.parse_args()

    treatments = [t.strip() for t in a.treatments.split(",") if t.strip()]
    summary = run_compare(
        root=a.root,
        treatments=treatments,
        out_structures=a.out_structures,
        out_pairs=a.out_pairs,
        out_quarantine=a.out_quarantine,
        out_by_structure=a.out_by_structure,
        out_figure=a.out_figure,
        seed=a.seed,
    )
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
