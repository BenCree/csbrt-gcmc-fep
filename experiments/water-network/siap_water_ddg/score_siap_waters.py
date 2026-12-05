"""Score every pocket water of one prepared SiaP structure, and the ligand term.

Reads the npz written by `prepare_siap.py`, so this needs only the potential and
runs in whichever environment holds it: UMA is in `paros-scratch`, MACE in
`al_mace`, and neither has PDBFixer. Splitting preparation from scoring is what
lets one prepared structure be scored by several potentials without protonating
it once per method, and it keeps the protonation identical across methods, which
is required for the comparison between them to mean anything.

Per structure it writes one `ligand_protein` row, computed with EVERY water
removed, and one row per pocket water carrying that water's interaction with the
rest of the complex and its distances to the ligand and to the mutated residue.
See `prepare_siap.py` for the experiment this belongs to.
"""
from __future__ import annotations

import argparse, csv, sys, time
from pathlib import Path

import numpy as np

EV_TO_KCAL = 23.060541945329334


def _energy(method, device):
    sys.path.insert(0, "/home/ben/code/al_mace/datasets/claimcheck/scoring_harness")
    from score_combined_pdb import mace_energy, uma_energy
    return uma_energy(device) if method == "uma" else mace_energy(method)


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

    d = np.load(a.prepared, allow_pickle=True)
    code = str(d["code"]); res11 = str(d["res11"])
    lz, lx, lq = d["lig_z"], d["lig_x"], int(d["lig_q"])
    P_z, P_x = d["pocket_z"], d["pocket_x"]
    wkeys = list(d["water_keys"])
    wz_all, wx_all = d["water_z"], d["water_x"]
    x11 = d["res11_x"]
    say(f"{code}: residue 11 is {res11}, pocket {len(P_z)} atoms, "
        f"ligand {len(lz)} atoms charge {lq:+d}, {len(wkeys)} waters")

    energy = _energy(a.method, a.device)
    t0 = time.time()
    e_pocket = energy(P_z, P_x, 0)
    cz = np.concatenate([P_z, lz]); cx = np.vstack([P_x, lx])
    e_complex = energy(cz, cx, lq)
    e_ligand = energy(lz, lx, lq)
    rows = [{"pdb": code, "method": a.method, "term": "ligand_protein", "water_key": "",
             "res11": res11, "n_atoms": len(cz), "charge": lq,
             "e_int_kcal": (e_complex - e_pocket - e_ligand) * EV_TO_KCAL,
             "d_to_ligand_A": "", "d_to_res11_A": "", "failed": False, "reason": ""}]
    say(f"  ligand-protein E_int = {rows[0]['e_int_kcal']:+.3f} kcal/mol "
        f"({time.time()-t0:.1f} s)")

    for wk, wz, wx in zip(wkeys, wz_all, wx_all):
        # np.savez stores ragged per-water arrays as dtype=object, and every
        # numpy op on those fails with an unhelpful ufunc TypeError. Cast once.
        wz = np.asarray(wz, dtype=int); wx = np.asarray(wx, dtype=float)
        try:
            e_w = energy(wz, wx, 0)
            az = np.concatenate([cz, wz]); ax = np.vstack([cx, wx])
            e_all = energy(az, ax, lq)
            dl = float(np.linalg.norm(wx[:, None, :] - lx[None, :, :], axis=2).min())
            d11 = (float(np.linalg.norm(wx[:, None, :] - x11[None, :, :], axis=2).min())
                   if len(x11) else float("nan"))
            rows.append({"pdb": code, "method": a.method, "term": "water", "water_key": wk,
                         "res11": res11, "n_atoms": len(wz), "charge": 0,
                         "e_int_kcal": (e_all - e_complex - e_w) * EV_TO_KCAL,
                         "d_to_ligand_A": round(dl, 3), "d_to_res11_A": round(d11, 3),
                         "failed": False, "reason": ""})
        except Exception as exc:
            rows.append({"pdb": code, "method": a.method, "term": "water", "water_key": wk,
                         "res11": res11, "n_atoms": len(wz), "charge": 0, "e_int_kcal": "",
                         "d_to_ligand_A": "", "d_to_res11_A": "", "failed": True,
                         "reason": f"{type(exc).__name__}: {str(exc)[:80]}"})

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    ok = [r for r in rows if not r["failed"]]
    say(f"wrote {a.out}: {len(ok)} scored, {len(rows)-len(ok)} failed, "
        f"{time.time()-t0:.1f} s")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
