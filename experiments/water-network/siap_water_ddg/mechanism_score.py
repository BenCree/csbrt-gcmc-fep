"""E_WL for every matched-atom condition of one structure, with one potential.

The decomposition is `score_wet_dry.py`'s and the charge convention is its too:

    DRY  = E(P u L) - E(P) - E(L)
    WET  = E(P u W u L) - E(P u W) - E(L)
    E_WL = WET - DRY = E_PWL - E_PW - E_PL + E_P

Every term with the ligand in it is asked for at the ligand's formal charge,
every term without it at 0, which for this cohort is 0 throughout because all
three component codes are neutral. The pocket's own formal charge is NOT
counted, in either route or any condition, so the choice cancels in a swing
between two conditions sharing a pocket and is stated where it does not.

A condition is a (pocket variant, water block) pair written by
`mechanism_build.py`. E_P and E_PL depend only on the pocket and E_L only on the
ligand, so each is computed ONCE and reused; only E_PW and E_PWL are per
condition. That is 9 shared single points plus 2 per condition rather than 5 per
condition, which is what makes the design affordable on one card.

Failure is per condition: a single point that raises is recorded with its reason
and the remaining conditions still run, because one bad geometry must not cost
the structure.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

EV_TO_KCAL = 23.060541945329334


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hybrid", required=True)
    ap.add_argument("--method", required=True, choices=["uma", "mace_off", "mace_polar"])
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--skip-random", action="store_true",
                    help="omit the count-matched deletions; they are the random "
                         "control and are run on one potential only")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines: list[str] = []

    def say(s=""):
        print(s, flush=True); lines.append(s)

    sys.path.insert(0, "/home/ben/code/al_mace/datasets/claimcheck/scoring_harness")
    from score_combined_pdb import mace_energy, uma_energy
    energy = uma_energy(a.device) if a.method == "uma" else mace_energy(a.method)

    d = np.load(a.hybrid, allow_pickle=True)
    code = str(d["code"])
    Lz, Lx, q = d["lig_z"], d["lig_x"], int(d["lig_q"])
    conds = [str(c) for c in d["conditions"]]
    if a.skip_random:
        conds = [c for c in conds if "rand" not in c]
    say(f"{code} {a.method}: {len(conds)} conditions, ligand {len(Lz)} atoms "
        f"(q {q:+d}), random control {'skipped' if a.skip_random else 'included'}")

    t0 = time.time()
    n_points = 0

    e_L = energy(Lz, Lx, q); n_points += 1
    e_P: dict[str, float] = {}
    e_PL: dict[str, float] = {}
    for name in sorted({c.split("|")[0] for c in conds}):
        Pz, Px = d[f"pocket_z__{name}"], d[f"pocket_x__{name}"]
        e_P[name] = energy(Pz, Px, 0)
        e_PL[name] = energy(np.concatenate([Pz, Lz]), np.vstack([Px, Lx]), q)
        n_points += 2
        say(f"  pocket {name}: {len(Pz)} atoms, "
            f"DRY {(e_PL[name] - e_P[name] - e_L) * EV_TO_KCAL:+10.3f} kcal/mol")

    rows = []
    for c in conds:
        pname, wname = c.split("|")
        Pz, Px = d[f"pocket_z__{pname}"], d[f"pocket_x__{pname}"]
        Wz, Wx = d[f"water_z__{wname}"], d[f"water_x__{wname}"]
        t1 = time.time()
        row = {"pdb": code, "method": a.method, "condition": c,
               "pocket": pname, "waters": wname,
               "n_pocket_atoms": int(len(Pz)), "n_waters": int(len(Wz)) // 3,
               "n_water_atoms": int(len(Wz)), "n_lig_atoms": int(len(Lz))}
        try:
            ePW = energy(np.concatenate([Pz, Wz]), np.vstack([Px, Wx]), 0)
            ePWL = energy(np.concatenate([Pz, Wz, Lz]),
                          np.vstack([Px, Wx, Lx]), q)
            n_points += 2
            dry = (e_PL[pname] - e_P[pname] - e_L) * EV_TO_KCAL
            wet = (ePWL - ePW - e_L) * EV_TO_KCAL
            row |= {"e_p_ev": e_P[pname], "e_l_ev": e_L, "e_pl_ev": e_PL[pname],
                    "e_pw_ev": ePW, "e_pwl_ev": ePWL,
                    "dry_kcal": round(dry, 4), "wet_kcal": round(wet, 4),
                    "e_wl_kcal": round(wet - dry, 4),
                    "failed": False, "reason": ""}
            say(f"  {c:26s} {len(Pz):4d}+{len(Wz):3d} atoms  "
                f"E_WL {wet - dry:+10.3f} kcal/mol  ({time.time() - t1:.0f} s)")
        except Exception as exc:                       # noqa: BLE001
            row |= {"e_p_ev": "", "e_l_ev": "", "e_pl_ev": "", "e_pw_ev": "",
                    "e_pwl_ev": "", "dry_kcal": "", "wet_kcal": "",
                    "e_wl_kcal": "", "failed": True,
                    "reason": f"{type(exc).__name__}: {str(exc)[:120]}"}
            say(f"  {c:26s} REFUSED {row['reason']}")
        row["seconds"] = round(time.time() - t1, 1)
        rows.append(row)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    ok = sum(1 for r in rows if not r["failed"])
    say(f"wrote {a.out}: {ok} scored, {len(rows) - ok} refused, "
        f"{n_points} single points, {time.time() - t0:.0f} s "
        f"({(time.time() - t0) / max(n_points, 1):.1f} s/point)")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
