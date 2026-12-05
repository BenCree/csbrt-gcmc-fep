"""Turn GCMC A/B runs into the edge table the Rowan network fit already consumes.

The comparison this exists for is GCMC on against the standard, and the standard
is `paros_rowanfep` arm `_fits/rex2-pooled-final`: 32 ligands, 52 edges, 21
independent cycles, Pearson 0.4389 and Spearman 0.3827 against experiment, RMSE
1.149 kcal/mol, chi2_reduced 5.789, median |cycle closure| 0.5076 kcal/mol.

That arm was fitted by `paros_rowanfep/network.py` and `cycles.py`, which take
their edge table as an argument. So the honest way to put a GCMC arm beside it is
to write the SAME table from our runs and call the SAME code, not to reimplement a
maximum-likelihood network fit here. Reimplementing it would produce a second
number whose difference from the first could be the sampler or could be the
estimator, and nothing would say which.

Reads `<runs>/<arm>/rep<N>/<edge>/analysis.json` and the campaign manifest, and
writes one row per edge in the schema of `results/paros/rowanfep/edges.csv`. An
edge whose free energy will not parse is REFUSED into the quarantine table with a
reason rather than dropped, because a silently shorter network changes the cycle
basis and therefore the closure statistic.
"""
from __future__ import annotations

import argparse, csv, json, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyse_gcmc_ab import read_run  # noqa: E402


def parse_ddg(j):
    """somd2 writes a two-element list of STRINGS carrying units, not a float."""
    v = j.get("relative_binding_free_energy")
    if not isinstance(v, (list, tuple)) or len(v) != 2:
        return None, None, f"relative_binding_free_energy is {type(v).__name__}, not a 2-list"
    try:
        return float(str(v[0]).split()[0]), float(str(v[1]).split()[0]), ""
    except (ValueError, IndexError) as exc:
        return None, None, f"unparseable free energy {v!r}: {exc}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", required=True, help="tree holding <arm>/rep<N>/<edge>/")
    ap.add_argument("--manifest", required=True, help="TSV with edge_id, state_a, state_b")
    ap.add_argument("--arm", required=True, help="arm directory name, e.g. gcmc_on")
    ap.add_argument("--reps", default="1,2,3")
    ap.add_argument("--edges", required=True)
    ap.add_argument("--quarantine", required=True)
    ap.add_argument("--report")
    ap.add_argument("--config-sha", default=None,
                    help="refuse any run whose bound-leg signature does not "
                         "match the arm it is filed under, or whose config "
                         "digest is not this one")
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    states = {}
    with open(a.manifest) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            states[row["edge_id"]] = (row["state_a"], row["state_b"])
    say(f"manifest: {len(states)} edges")

    rows, bad = [], []
    for rep in [r.strip() for r in a.reps.split(",") if r.strip()]:
        base = Path(a.runs) / a.arm / f"rep{rep}"
        found = sorted(base.glob("*/analysis.json")) if base.exists() else []
        say(f"  {a.arm} rep{rep}: {len(found)} analysis.json")
        for p in found:
            edge = p.parent.name
            if edge not in states:
                bad.append({"arm": f"{a.arm}-rep{rep}", "edge_id": edge,
                            "reason": "edge not in the manifest"})
                continue
            j = json.loads(p.read_text())
            # THE ARM IS VERIFIED, NOT ASSUMED, by the same function the A/B
            # uses: a run's GCMC state has depended on how it was submitted
            # rather than on where it was filed, and the settings-sweep arms
            # live in this same tree under a different config digest.
            if a.config_sha:
                why = []
                if read_run(Path(a.runs), a.arm, int(rep), edge, why.append,
                            a.config_sha) is None and why:
                    bad.append({"arm": f"{a.arm}-rep{rep}", "edge_id": edge,
                                "reason": why[0].strip().split(": ", 1)[-1]})
                    continue
            ddg, unc, why = parse_ddg(j)
            status = j.get("status")
            if status != "completed":
                bad.append({"arm": f"{a.arm}-rep{rep}", "edge_id": edge,
                            "reason": f"status={status!r}, not 'completed'"})
                continue
            if ddg is None:
                bad.append({"arm": f"{a.arm}-rep{rep}", "edge_id": edge, "reason": why})
                continue
            sa, sb = states[edge]
            rows.append({
                "arm": f"{a.arm}-rep{rep}", "edge_id": edge,
                "state_a": sa, "state_b": sb, "status": "ok",
                "definition": "dG(bound) - dG(free)",
                "ddg_kcal_mol": ddg, "uncertainty_kcal_mol": unc,
                "bound_overlap_min": j.get("bound_adjacent_overlap_minimum"),
                "free_overlap_min": j.get("free_adjacent_overlap_minimum"),
                "has_bound_leg": 1,
            })

    cols = ["arm", "edge_id", "state_a", "state_b", "status", "definition",
            "ddg_kcal_mol", "uncertainty_kcal_mol", "bound_overlap_min",
            "free_overlap_min", "has_bound_leg"]
    with open(a.edges, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
    with open(a.quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["arm", "edge_id", "reason"])
        w.writeheader(); w.writerows(bad)

    say(f"wrote {a.edges}: {len(rows)} edges over "
        f"{len({r['arm'] for r in rows})} arm-replicates")
    say(f"wrote {a.quarantine}: {len(bad)} refused")
    for b in bad[:10]:
        say(f"  REFUSED {b['arm']} {b['edge_id']}: {b['reason']}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
