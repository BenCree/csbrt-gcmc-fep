"""Do GCMC-placed pocket waters stay where GCMC put them in plain MD? One receptor.

Definitions are the registered ones (context.toml); summarised here.

REFERENCE FRAME. MD frame 0 is md_start.pdb, the context at the end of GCMC
production (the last GCMC state). Every DCD frame is related to it by the rigid
Kabsch transform that best maps its protein C-alpha onto frame 0's.
  per-water displacement  the molecule's oxygen, unwrapped as written, carried
                          into frame 0 by that transform; distance from its own
                          frame-0 position.
  site occupancy          each site carried the other way, into the raw frame,
                          and minimum-image distances to every real water
                          oxygen there. The box is cuboid (gcmc_apo.py builds it
                          so), so a per-axis correction is exact.

SETS. pocket: real waters whose oxygen is within the 8 A sphere at frame 0.
bulk (THE STANDARD): real waters 12 to 16 A from the sphere centre at frame 0.
Ghost waters (md_ghosts.json) are excluded everywhere: they do not interact.
GCMC sites at occupancy >= 0.2 (below is noise). Random points (THE RANDOM
CONTROL): as many as those sites, uniform in the sphere, no protein heavy atom
within 2.6 A at frame 0, seeded.

OUTPUT, per receptor: <code>_sites.csv (sites and random points), and
<code>_waters.csv (pocket and bulk waters); units in the registered variables.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

CUT = 1.4          # A, a water is "on" a position
BURIED = 4.5       # A, protein heavy atoms counted around a water
ACCESS = 2.6       # A, no protein heavy atom closer for a random point
RADIUS = 8.0
BULK = (12.0, 16.0)
NOISE = 0.2


def kabsch(X: np.ndarray, Y: np.ndarray):
    """R, muX, muY such that (X - muX) @ R ~= (Y - muY)."""
    mx, my = X.mean(0), Y.mean(0)
    H = (X - mx).T @ (Y - my)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1.0, 1.0, d])
    return U @ D @ Vt, mx, my


def min_image(delta: np.ndarray, box: np.ndarray) -> np.ndarray:
    return delta - box * np.round(delta / box)


def stay_and_rmsd(disp: np.ndarray, cut: float = CUT):
    """disp: (frames, waters) distances from own start. Returns per-water stay fraction and RMSD."""
    return (disp <= cut).mean(axis=0), np.sqrt((disp ** 2).mean(axis=0))


def occupancy(points_raw: np.ndarray, water_raw: np.ndarray, box: np.ndarray, cut: float = CUT) -> np.ndarray:
    """For one frame: 1 where any water oxygen is within cut of a point (minimum image)."""
    if len(points_raw) == 0:
        return np.zeros(0)
    d = np.linalg.norm(min_image(water_raw[None, :, :] - points_raw[:, None, :], box), axis=2)
    return (d <= cut).any(axis=1).astype(float)


def random_points(centre, protein, n, rng, radius=RADIUS, clearance=ACCESS, box=None):
    out = []
    while len(out) < n:
        m = 256
        v = rng.normal(size=(m, 3))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        p = centre + v * radius * rng.random(m)[:, None] ** (1 / 3)
        dd = p[:, None, :] - protein[None, :, :]
        if box is not None:
            dd = min_image(dd, box)
        ok = np.linalg.norm(dd, axis=2).min(axis=1) > clearance
        out.extend(p[ok][: n - len(out)])
    return np.asarray(out).reshape(-1, 3)


def analyse(run: Path, code: str, seed: int = 20260926, chunk: int = 50):
    import mdtraj as md

    top = md.load_pdb(str(run / "md_start.pdb"))
    box = top.unitcell_lengths[0] * 10.0
    if not np.allclose(top.unitcell_angles[0], 90.0, atol=1e-3):
        raise SystemExit(f"{code}: box is not cuboid ({top.unitcell_angles[0]}), min_image would be wrong")
    xyz0 = top.xyz[0] * 10.0
    timing = json.loads((run / "timing.json").read_text())
    centre = np.asarray(timing["sphere_centre_A"], float)
    ghosts = set(json.loads((run / "md_ghosts.json").read_text()))
    T = top.topology
    ca = np.array([a.index for a in T.atoms if a.name == "CA" and a.residue.is_protein])
    heavy = np.array([a.index for a in T.atoms if a.residue.is_protein and a.element.symbol != "H"])
    wo = np.array([a.index for a in T.atoms if a.residue.name in ("HOH", "WAT") and a.name == "O"
                   and a.residue.index not in ghosts])
    wres = np.array([T.atom(i).residue.index for i in wo])
    r0 = np.linalg.norm(min_image(xyz0[wo] - centre, box), axis=1)
    pocket, bulk = r0 <= RADIUS, (r0 >= BULK[0]) & (r0 <= BULK[1])
    tracked = np.flatnonzero(pocket | bulk)
    n_buried = np.array([(np.linalg.norm(min_image(xyz0[heavy] - xyz0[wo[i]], box), axis=1) <= BURIED).sum()
                         for i in tracked])

    sites = pd.read_csv(run / "sites.csv")
    sites = sites[sites.occupancy >= NOISE].reset_index(drop=True)
    sxyz = sites[["x", "y", "z"]].to_numpy(float)
    rng = np.random.default_rng(seed)
    near = heavy[np.linalg.norm(min_image(xyz0[heavy] - centre, box), axis=1) <= RADIUS + 4]
    rxyz = random_points(centre, xyz0[near], len(sites), rng, box=box)
    pts = np.vstack([sxyz, rxyz])

    sel = np.concatenate([ca, wo])
    n_ca = len(ca)
    ref_ca = xyz0[ca]
    disp, occ = [], []
    for t in md.iterload(str(run / "md.dcd"), top=top, chunk=chunk, atom_indices=sel):
        X = t.xyz * 10.0
        for f in range(len(X)):
            R, mx, my = kabsch(X[f, :n_ca], ref_ca)
            w = X[f, n_ca:]
            w_ref = (w[tracked] - mx) @ R + my
            disp.append(np.linalg.norm(w_ref - xyz0[wo[tracked]], axis=1))
            p_raw = (pts - my) @ R.T + mx
            c_raw = (centre - my) @ R.T + mx
            close = np.linalg.norm(min_image(w - c_raw, box), axis=1) <= RADIUS + CUT + 2
            occ.append(occupancy(p_raw, w[close], box))
    disp, occ = np.asarray(disp), np.asarray(occ)
    stay, rmsd = stay_and_rmsd(disp)
    rw = np.random.default_rng(seed + 1)
    waters = pd.DataFrame(dict(receptor=code, residue=wres[tracked],
                               set=np.where(pocket[tracked], "pocket", "bulk"),
                               r0_A=r0[tracked], n_buried=n_buried, stay_fraction=stay, rmsd_A=rmsd,
                               random_u=rw.standard_normal(len(tracked))))
    kind = ["site"] * len(sxyz) + ["random"] * len(rxyz)
    site_rows = pd.DataFrame(dict(receptor=code, kind=kind,
                                  site_id=list(sites.site_id) + [f"R{i:03d}" for i in range(len(rxyz))],
                                  x=pts[:, 0], y=pts[:, 1], z=pts[:, 2],
                                  gcmc_occupancy=list(sites.occupancy) + [np.nan] * len(rxyz),
                                  md_occupancy=occ.mean(axis=0) if len(occ) else np.nan,
                                  random_u=list(rng.standard_normal(len(sxyz))) + [np.nan] * len(rxyz)))
    rmsd_t = pd.DataFrame(dict(receptor=code, frame=np.arange(len(disp)),
                               pocket_median_disp_A=np.median(disp[:, pocket[tracked]], axis=1),
                               bulk_median_disp_A=np.median(disp[:, bulk[tracked]], axis=1)))
    return site_rows, waters, rmsd_t, dict(receptor=code, n_frames=len(disp), n_pocket=int(pocket.sum()),
                                          n_bulk=int(bulk.sum()), n_sites=len(sxyz), n_ghosts=len(ghosts))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--code", required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    s, w, t, meta = analyse(a.run, a.code)
    a.out.mkdir(parents=True, exist_ok=True)
    s.to_csv(a.out / f"{a.code}_sites.csv", index=False)
    w.to_csv(a.out / f"{a.code}_waters.csv", index=False)
    t.to_csv(a.out / f"{a.code}_disp_time.csv", index=False)
    (a.out / f"{a.code}_meta.json").write_text(json.dumps(meta))
    print(json.dumps(meta))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
