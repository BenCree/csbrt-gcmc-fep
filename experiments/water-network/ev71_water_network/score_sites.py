"""Score the water in each hydration site with an MLP, and ask which ones it finds.

The dynamics say the 33 EV71 sites are two different objects wearing the same
occupancy: HS009 and HS004 hold ONE molecule for hundreds of frames, while 26 of
33 sites see more than a hundred distinct molecules and are bulk. The question
here is whether an MLP interaction energy recovers that distinction from a single
frame, which is all any scoring function ever sees.

Per site, per frame:

    E_int(w) = E(pocket + ligand + w) - E(pocket + ligand) - E(w)

The pocket is every protein residue within the cutoff of the ligand, and the
water assigned to a site is the nearest oxygen within the assignment radius the
catalogue itself used. A site with no water in this frame is REFUSED with that
reason rather than scored as zero.

Six replicates of one ligand are six independent frames, so every site gets a
spread rather than a single number, and a difference smaller than that spread is
not a difference.
"""
from __future__ import annotations
import argparse, csv, sys, time
from pathlib import Path

import numpy as np

EV_TO_KCAL = 23.060541945329334


def read_sites(pdb):
    ids, xyz = [], []
    cur = None
    for l in Path(pdb).read_text().splitlines():
        if l.startswith("REMARK SITE"):
            cur = l.split()[-1]
        elif l.startswith(("ATOM", "HETATM")):
            ids.append(cur or f"S{len(ids)+1}")
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return ids, np.array(xyz, float)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prmtop"); ap.add_argument("--rst7")
    ap.add_argument("--sites")   # required only when preparing, not when scoring
    ap.add_argument("--ligand-resname", default=None,
                    help="if unset, the largest non-water non-ion residue is used")
    ap.add_argument("--method", default="uma", choices=["uma", "mace_off", "mace_polar"])
    ap.add_argument("--pocket-cutoff", type=float, default=6.0)
    ap.add_argument("--assignment-radius", type=float, default=1.4)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--label", default=""); ap.add_argument("--out", required=True)
    ap.add_argument("--prepare-to", help="write the arrays and stop; needs MDAnalysis")
    ap.add_argument("--prepared", help="read arrays written by --prepare-to; needs only the potential")
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    if not a.prepared and not all((a.prmtop, a.rst7, a.sites)):
        say("give --prmtop, --rst7 and --sites to prepare, or --prepared to score")
        return 2
    if a.prepared:
        d = np.load(a.prepared, allow_pickle=True)
        Pz, Px = d["Pz"], d["Px"]; Lz, lx = d["Lz"], d["lx"]
        ids = [str(x) for x in d["site_ids"]]
        wz_all, wx_all, dsite = d["wz"], d["wx"], d["dsite"]
        return _score(a, say, Pz, Px, Lz, lx, ids, wz_all, wx_all, dsite)

    import MDAnalysis as mda
    # .rst7 is an Amber restart; MDAnalysis knows it as INPCRD/RESTRT but not
    # by that extension, so the format is named explicitly.
    u = mda.Universe(a.prmtop, a.rst7, format="INPCRD")
    ions = {"WAT", "HOH", "NA", "CL", "K", "MG", "ZN", "NA+", "CL-"}
    if a.ligand_resname:
        lig = u.select_atoms(f"resname {a.ligand_resname}")
    else:
        cand = [r for r in u.residues if r.resname not in ions and len(r.atoms) > 10]
        cand.sort(key=lambda r: -len(r.atoms))
        if not cand:
            say("no ligand-like residue found"); return 1
        lig = cand[0].atoms
        say(f"  ligand chosen by size: {cand[0].resname} {len(lig)} atoms")
    prot = u.select_atoms("protein")
    wat_o = u.select_atoms("name O and resname WAT HOH")
    say(f"  system {len(u.atoms)} atoms; protein {len(prot)}; waters {len(wat_o)}")

    ids, sxyz = read_sites(a.sites)
    say(f"  {len(ids)} sites from {Path(a.sites).name}")

    lx = lig.positions
    d = np.linalg.norm(prot.positions[:, None, :] - lx[None, :, :], axis=2).min(axis=1)
    keep = np.unique(prot.resindices[d <= a.pocket_cutoff])
    pocket = u.residues[keep].atoms
    say(f"  pocket {len(pocket)} atoms over {len(keep)} residues")

    from MDAnalysis.topology.guessers import guess_atom_element
    SYM = {s: i for i, s in enumerate(
        "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca".split())}
    def znum(ag):
        return np.array([SYM.get(guess_atom_element(n).capitalize(), 0) for n in ag.names], int)

    Pz, Px, Lz = znum(pocket), pocket.positions, znum(lig)
    ow = wat_o.positions
    wz_all, wx_all, dsite = [], [], []
    for s_ in sxyz:
        dd = np.linalg.norm(ow - s_, axis=1); j = int(dd.argmin())
        res = wat_o[j].residue.atoms
        wz_all.append(znum(res)); wx_all.append(res.positions); dsite.append(float(dd[j]))
    if a.prepare_to:
        np.savez_compressed(a.prepare_to, Pz=Pz, Px=Px, Lz=Lz, lx=lx,
                            site_ids=np.array(ids),
                            wz=np.array(wz_all, dtype=object),
                            wx=np.array(wx_all, dtype=object),
                            dsite=np.array(dsite))
        say(f"wrote {a.prepare_to}")
        if a.report:
            Path(a.report).write_text("\n".join(lines) + "\n")
        return 0
    return _score(a, say, Pz, Px, Lz, lx, ids, wz_all, wx_all, dsite)


def _score(a, say, Pz, Px, Lz, lx, ids, wz_all, wx_all, dsite):
    sys.path.insert(0, "/home/ben/code/al_mace/datasets/claimcheck/scoring_harness")
    from score_combined_pdb import mace_energy, uma_energy
    energy = uma_energy(a.device) if a.method == "uma" else mace_energy(a.method)
    lines = []
    t0 = time.time()
    e_pocket = energy(Pz, Px, 0)
    cz, cx = np.concatenate([Pz, Lz]), np.vstack([Px, lx])
    e_complex, e_lig = energy(cz, cx, 0), energy(Lz, lx, 0)
    rows = [{"label": a.label, "method": a.method, "site_id": "", "term": "ligand_pocket",
             "e_int_kcal": (e_complex - e_pocket - e_lig) * EV_TO_KCAL,
             "d_site_to_water_A": "", "failed": False, "reason": ""}]
    say(f"  ligand-pocket E_int {rows[0]['e_int_kcal']:+.2f} kcal/mol ({time.time()-t0:.0f} s)")

    for sid, wz, wx, dd_j in zip(ids, wz_all, wx_all, dsite):
        wz = np.asarray(wz, int); wx = np.asarray(wx, float)
        if dd_j > a.assignment_radius:
            rows.append({"label": a.label, "method": a.method, "site_id": sid, "term": "water",
                         "e_int_kcal": "", "d_site_to_water_A": round(float(dd_j), 3),
                         "failed": True, "reason": "no water within the assignment radius"})
            continue
        try:
            e_w = energy(wz, wx, 0)
            az, ax = np.concatenate([cz, wz]), np.vstack([cx, wx])
            e_all = energy(az, ax, 0)
            rows.append({"label": a.label, "method": a.method, "site_id": sid, "term": "water",
                         "e_int_kcal": (e_all - e_complex - e_w) * EV_TO_KCAL,
                         "d_site_to_water_A": round(float(dd_j), 3),
                         "failed": False, "reason": ""})
        except Exception as exc:
            rows.append({"label": a.label, "method": a.method, "site_id": sid, "term": "water",
                         "e_int_kcal": "", "d_site_to_water_A": round(float(dd_j), 3),
                         "failed": True, "reason": f"{type(exc).__name__}: {str(exc)[:70]}"})

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    ok = [r for r in rows if not r["failed"]]
    say(f"wrote {a.out}: {len(ok)} scored, {len(rows)-len(ok)} refused, {time.time()-t0:.0f} s")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
