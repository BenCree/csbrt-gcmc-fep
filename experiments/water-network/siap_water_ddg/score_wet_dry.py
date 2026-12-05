"""The paired water term, by a decomposition in which the large parts cancel.

A per-water energy E(P+L+w) - E(P+L) - E(w) keeps the protein-water interaction,
which is large and scales with how many waters the crystallographer modelled, so
summing it over a pocket gives a number dominated by water COUNT. On SiaP that
turned a measured 4.4 kcal/mol into -160 to -259.

The decomposition that cancels, taken from `cluster/water_eint_array.py`:

    DRY  E_int = E(P u L)     - E(P)     - E(L)          = E_PL
    WET  E_int = E(P u W u L) - E(P u W) - E(L)          = E_PL + E_WL
    WET - DRY                                            = E_WL

Every water enters BOTH the complex term and the pocket term of the wet arm, so
the water self-energy E_W and the protein-water interaction E_PW appear twice
with opposite sign and vanish. What survives is the ligand-water interaction
inside the protein environment, plus the P-W-L three-body polarisation, which is
the part an MLP is supposed to capture and a force field is not.

Four single points per structure, on the arrays `prepare_siap.py` already wrote.
"""
from __future__ import annotations
import argparse, csv, sys, time
from pathlib import Path

import numpy as np

EV_TO_KCAL = 23.060541945329334


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared", required=True)
    ap.add_argument("--method", required=True, choices=["uma", "mace_off", "mace_polar"])
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--out", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    sys.path.insert(0, "/home/ben/code/al_mace/datasets/claimcheck/scoring_harness")
    from score_combined_pdb import mace_energy, uma_energy
    energy = uma_energy(a.device) if a.method == "uma" else mace_energy(a.method)

    d = np.load(a.prepared, allow_pickle=True)
    code, res11 = str(d["code"]), str(d["res11"])
    # the npz predates the protonation field, so it comes from the filename,
    # which the rule builds as <pdb>__<protonation>.npz
    prot = (str(d["protonation"]) if "protonation" in d.files
            else Path(a.prepared).stem.split("__")[-1])
    Pz, Px = d["pocket_z"], d["pocket_x"]
    Lz, Lx, q = d["lig_z"], d["lig_x"], int(d["lig_q"])
    wz = [np.asarray(x, int) for x in d["water_z"]]
    wx = [np.asarray(x, float) for x in d["water_x"]]
    Wz = np.concatenate(wz) if wz else np.zeros(0, int)
    Wx = np.vstack(wx) if wx else np.zeros((0, 3))
    say(f"{code} [{prot}] {a.method}: pocket {len(Pz)}, ligand {len(Lz)} (q {q:+d}), "
        f"{len(wz)} waters / {len(Wz)} atoms, residue 11 = {res11}")

    t0 = time.time()
    e_P = energy(Pz, Px, 0)
    e_L = energy(Lz, Lx, q)
    e_PL = energy(np.concatenate([Pz, Lz]), np.vstack([Px, Lx]), q)
    e_PW = energy(np.concatenate([Pz, Wz]), np.vstack([Px, Wx]), 0)
    e_PWL = energy(np.concatenate([Pz, Wz, Lz]), np.vstack([Px, Wx, Lx]), q)
    dry = (e_PL - e_P - e_L) * EV_TO_KCAL
    wet = (e_PWL - e_PW - e_L) * EV_TO_KCAL
    say(f"  DRY {dry:+9.3f}   WET {wet:+9.3f}   WET-DRY (E_WL) {wet - dry:+9.3f} kcal/mol "
        f"({time.time() - t0:.0f} s)")

    row = {"pdb": code, "protonation": prot, "method": a.method, "res11": res11,
           "n_waters": len(wz), "n_water_atoms": len(Wz),
           "dry_kcal": round(dry, 4), "wet_kcal": round(wet, 4),
           "e_wl_kcal": round(wet - dry, 4), "seconds": round(time.time() - t0, 1)}
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row)); w.writeheader(); w.writerow(row)
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
