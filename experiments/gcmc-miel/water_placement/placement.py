"""Do GCMC hydration sites sit where the crystallographer deposited water?

QUESTION. For each of the 15 PLA15 pockets, what fraction of the deposited water
oxygens inside the 8 A GCMC sphere has a hydration site of occupancy >= 0.5
within 1.4 A (recall)? Recall clearly above the random control says the map
places water where the crystal has it; at or below it says it does not.

INPUTS. Per receptor, from the pull rule: prepared/<code>/deposited_waters.pdb
(oxygens inside the sphere, written by pla15_water_sites/prepare.py),
ligand.sdf (sphere centre = mean of its heavy atoms, exactly as gcmc_apo.py
computes it), receptor_whole.pdb, and <run>/<code>/sites.csv for each run. One
receptor is the independent unit.

METHOD. Nearest-neighbour distances in the prepared frame. A frame check
recomputes every site's distance to the centre and compares it with
dist_to_centre in sites.csv; a receptor that disagrees by more than 0.05 A is
quarantined, not scored. Choices that could have gone differently: the 1.4 A
cutoff, the 0.5 occupancy threshold, and keeping sites inside the ligand volume
(GCMC ran apo; the crystal is holo). All three are fixed in context.toml.

CONTROLS. Random: as many points as sites at >= 0.5, uniform in the sphere's
water-accessible volume (no protein heavy atom within 2.6 A), 200 seeded draws.
Standard: the same number of points placed greedily on a 0.5 A grid at the
accessible positions with the most 2.5-3.3 A contacts to protein N and O, kept
2.6 A apart. Known answer: occupancy against n_obs / 500.

NOISE FLOOR. Sites below occupancy 0.2 are noise and are dropped before
anything else (Ben, 2026-09-26); the frame check still reads every site. Every
site PDB written carries the occupancy in its B-factor column.

UNITS. Distances in angstrom. Recall is a fraction of ONE receptor's deposited
waters; nothing is averaged over receptors. GCMC against each control is a sign
test over receptors (ties count as neither), reported in the report file.

COST. Seconds, CPU.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

N_PROD = 500
RADIUS = 8.0
ACCESSIBLE = 2.6       # A, no protein heavy atom closer than this to a water O
HB_MIN, HB_MAX = 2.5, 3.3
NOISE_FLOOR = 0.2      # sites below this occupancy are noise (Ben, 2026-09-26)
FRAME_TOL = 0.05


# ---------------------------------------------------------------- parsing
def read_pdb_atoms(path: Path) -> pd.DataFrame:
    return read_pdb_atoms_from_text(Path(path).read_text())


def read_pdb_atoms_from_text(text: str) -> pd.DataFrame:
    rows = []
    for line in text.splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        elem = line[76:78].strip() or name.lstrip("0123456789")[:1]
        rows.append(dict(name=name, resn=line[17:20].strip(), chain=line[21:22],
                         resi=line[22:27].strip(), elem=elem.upper(),
                         x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                         b=float(line[60:66] or 0), line=line))
    return pd.DataFrame(rows, columns=["name", "resn", "chain", "resi", "elem", "x", "y", "z", "b", "line"])


def water_oxygens(path: Path) -> np.ndarray:
    a = read_pdb_atoms(path)
    a = a[a.resn.isin(["HOH", "WAT", "DOD"]) & a.name.str.startswith("O")]
    return a[["x", "y", "z"]].to_numpy(float).reshape(-1, 3)


def sdf_heavy(path: Path) -> tuple[np.ndarray, list[str]]:
    lines = Path(path).read_text().splitlines()
    n = int(lines[3][:3])
    xyz, el = [], []
    for line in lines[4:4 + n]:
        e = line[31:34].strip()
        if e.upper() == "H":
            continue
        xyz.append([float(line[0:10]), float(line[10:20]), float(line[20:30])])
        el.append(e)
    return np.asarray(xyz, float).reshape(-1, 3), el


# ---------------------------------------------------------------- geometry
def nearest(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Distance from each row of a to its nearest row of b; NaN if b is empty."""
    if len(a) == 0:
        return np.zeros(0)
    if len(b) == 0:
        return np.full(len(a), np.nan)
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    return d.min(axis=1)


def recall(crystal: np.ndarray, placed: np.ndarray, cutoff: float) -> float:
    """Fraction of crystal waters with a placed point within cutoff. NaN with no crystal waters."""
    if len(crystal) == 0:
        return float("nan")
    return float((nearest(crystal, placed) <= cutoff).mean())


def accessible_points(centre, protein, n, rng, radius=RADIUS, clearance=ACCESSIBLE,
                      max_tries=200_000) -> np.ndarray:
    """n points uniform in the sphere with no protein atom within clearance."""
    out = []
    tries = 0
    while len(out) < n and tries < max_tries:
        m = max(64, 4 * (n - len(out)))
        tries += m
        v = rng.normal(size=(m, 3))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        p = centre + v * radius * rng.random(m)[:, None] ** (1 / 3)
        ok = nearest(p, protein) > clearance if len(protein) else np.ones(m, bool)
        out.extend(p[ok][: n - len(out)])
    return np.asarray(out, float).reshape(-1, 3)


def polar_standard(centre, protein, polar, n, radius=RADIUS, spacing=0.5,
                   clearance=ACCESSIBLE, sep=ACCESSIBLE) -> np.ndarray:
    """Greedy placement at accessible grid points with the most protein N/O contacts."""
    if n <= 0:
        return np.zeros((0, 3))
    g = np.arange(-radius, radius + 1e-9, spacing)
    grid = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    grid = grid[np.linalg.norm(grid, axis=1) <= radius] + centre
    if len(protein):
        grid = grid[nearest(grid, protein) > clearance]
    if len(grid) == 0:
        return np.zeros((0, 3))
    if len(polar):
        d = np.linalg.norm(grid[:, None, :] - polar[None, :, :], axis=2)
        score = ((d >= HB_MIN) & (d <= HB_MAX)).sum(axis=1)
    else:
        score = np.zeros(len(grid), int)
    # ties broken by distance to the centre so the placement is deterministic
    order = np.lexsort((np.linalg.norm(grid - centre, axis=1), -score))
    picked = []
    for i in order:
        if score[i] == 0 and picked:
            break
        p = grid[i]
        if all(np.linalg.norm(p - q) >= sep for q in picked):
            picked.append(p)
            if len(picked) == n:
                break
    return np.asarray(picked, float).reshape(-1, 3)


def frame_ok(sites: pd.DataFrame, centre: np.ndarray, tol=FRAME_TOL) -> tuple[bool, float]:
    d = np.linalg.norm(sites[["x", "y", "z"]].to_numpy(float) - centre, axis=1)
    worst = float(np.max(np.abs(d - sites.dist_to_centre.to_numpy(float)))) if len(sites) else 0.0
    return worst <= tol, worst


def sign_test(wins: int, losses: int) -> float:
    """Two-sided exact binomial p for wins vs losses, ties dropped."""
    n = wins + losses
    if n == 0:
        return float("nan")
    k = max(wins, losses)
    p = sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n
    return min(1.0, 2 * p)


# ---------------------------------------------------------------- analysis
def analyse_receptor(code, raw: Path, run_dir: str, occ: float, cutoff: float, draws: int, rng):
    prep = raw / "prepared" / code
    site_path = raw / run_dir / code / "sites.csv"
    if not site_path.exists():
        return None, None, dict(receptor=code, reason=f"no sites.csv under {run_dir}")
    sites = pd.read_csv(site_path)
    n_noise = int((sites.occupancy < NOISE_FLOOR).sum())
    all_sites = sites
    sites = sites[sites.occupancy >= NOISE_FLOOR].reset_index(drop=True)
    lig, lig_el = sdf_heavy(prep / "ligand.sdf")
    centre = lig.mean(axis=0)
    ok, worst = frame_ok(all_sites, centre)
    if not ok:
        return None, None, dict(receptor=code, reason=f"frame check failed, worst {worst:.3f} A")
    crystal = water_oxygens(prep / "deposited_waters.pdb")
    rec = read_pdb_atoms(prep / "receptor_whole.pdb")
    rec = rec[(rec.elem != "H") & ~rec.resn.isin(["HOH", "WAT"])]
    rxyz = rec[["x", "y", "z"]].to_numpy(float)
    near = np.linalg.norm(rxyz - centre, axis=1) <= RADIUS + 4
    rec, rxyz = rec[near], rxyz[near]
    polar = rxyz[rec.elem.isin(["N", "O"]).to_numpy()]

    sxyz = sites[["x", "y", "z"]].to_numpy(float)
    s = pd.DataFrame(dict(receptor=code, site_id=sites.site_id, x=sites.x, y=sites.y, z=sites.z,
                          occupancy=sites.occupancy, n_obs=sites.n_obs,
                          n_obs_frac=sites.n_obs / N_PROD,
                          d_crystal=nearest(sxyz, crystal), d_ligand=nearest(sxyz, lig),
                          random_u=rng.standard_normal(len(sites))))
    s["near_crystal"] = (s.d_crystal <= cutoff).astype(float) if len(crystal) else np.nan

    placed = sxyz[sites.occupancy.to_numpy() >= occ]
    n = len(placed)
    std = polar_standard(centre, rxyz, polar, n)
    rand = [recall(crystal, accessible_points(centre, rxyz, n, rng), cutoff) for _ in range(draws)]
    rand = np.asarray(rand, float)
    row = dict(receptor=code, n_crystal=len(crystal), n_sites=len(sites), n_below_floor=n_noise,
               n_sites_occ=n, recall_gcmc_floor=recall(crystal, sxyz, cutoff),
               n_standard=len(std), recall_gcmc=recall(crystal, placed, cutoff),
               recall_standard=recall(crystal, std, cutoff),
               recall_random_mean=float(np.nanmean(rand)) if len(crystal) else float("nan"),
               recall_random_lo=float(np.nanpercentile(rand, 2.5)) if len(crystal) else float("nan"),
               recall_random_hi=float(np.nanpercentile(rand, 97.5)) if len(crystal) else float("nan"),
               frame_worst_A=worst)
    view = dict(centre=centre.round(3).tolist(),
                pocket_pdb="\n".join(pocket_residue_lines(rec, rxyz, centre)),
                ligand=[[*p.round(3).tolist(), e] for p, e in zip(lig, lig_el)],
                crystal=[[*p.round(3).tolist(), bool(d <= cutoff)]
                         for p, d in zip(crystal, nearest(crystal, placed))],
                sites=[[*p.round(3).tolist(), round(float(o), 3)]
                       for p, o in zip(sxyz, sites.occupancy)],
                standard=std.round(3).tolist(), recall=row)
    return s, row, view


def sites_pdb(sites: pd.DataFrame) -> str:
    """Hydration sites as water oxygens; the B-factor column is the occupancy."""
    out = []
    for i, r in enumerate(sites.itertuples(), start=1):
        out.append("HETATM{:5d}  O   HOH W{:4d}    {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}           O".format(
            i % 100000, i % 10000, r.x, r.y, r.z, 1.00, r.occupancy))
    out.append("END")
    return "\n".join(out) + "\n"


def pocket_residue_lines(rec: pd.DataFrame, rxyz, centre, within=RADIUS) -> list[str]:
    keep = rec.assign(d=np.linalg.norm(rxyz - centre, axis=1))
    res = keep[keep.d <= within][["chain", "resi"]].drop_duplicates()
    sel = keep.merge(res, on=["chain", "resi"])
    return sel.line.tolist()


def figure_placements(views: dict, run: str, path: Path, occ: float, cutoff: float, n_crystal_total: int):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    codes = sorted(views)
    ncol = 5
    nrow = max(1, math.ceil(len(codes) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.5 * nrow), squeeze=False)
    for ax in axes.flat:
        ax.set_axis_off()
    for ax, code in zip(axes.flat, codes):
        v = views[code]
        c = np.asarray(v["centre"])
        pts = [np.asarray([p[:3] for p in v[k]], float).reshape(-1, 3)
               for k in ("ligand", "crystal", "sites")]
        allp = np.vstack([p for p in pts if len(p)] + [c[None]]) - c
        _, _, vt = np.linalg.svd(allp - allp.mean(0), full_matrices=False)
        P = lambda a: (np.asarray(a, float).reshape(-1, 3) - c) @ vt[:2].T
        prot = read_lines_xyz(v["pocket_pdb"])
        if len(prot):
            q = P(prot)
            ax.scatter(q[:, 0], q[:, 1], s=2, c="0.85", lw=0)
        lig = P(pts[0])
        ax.scatter(lig[:, 0], lig[:, 1], s=14, c="0.2", marker="x", lw=0.8, label="ligand heavy atom")
        s = np.asarray(v["sites"], float).reshape(-1, 4)
        if len(s):
            q = P(s[:, :3])
            sc = ax.scatter(q[:, 0], q[:, 1], s=8 + 40 * s[:, 3], c=s[:, 3], cmap="viridis",
                            vmin=NOISE_FLOOR, vmax=1.0, lw=0, alpha=0.85)
        cr = np.asarray([p[:3] for p in v["crystal"]], float).reshape(-1, 3)
        hit = np.asarray([p[3] for p in v["crystal"]], bool)
        if len(cr):
            q = P(cr)
            ax.scatter(q[~hit, 0], q[~hit, 1], s=90, facecolors="none", edgecolors="crimson", lw=1.4)
            ax.scatter(q[hit, 0], q[hit, 1], s=90, c="crimson", lw=0, alpha=0.8)
        r = v["recall"]
        rec = "no deposited water" if r["n_crystal"] == 0 else \
            f"{round(r['recall_gcmc'] * r['n_crystal'])}/{r['n_crystal']} recovered"
        ax.set_title(f"{code}: {rec}\n{r['n_sites_occ']} sites at occ >= {occ}", fontsize=9)
        ax.set_aspect("equal")
        ax.set_axis_on()
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"PLA15, {len(codes)} receptors, {run} run: GCMC sites (colour = occupancy, 0.2 to 1; below 0.2 dropped as noise) "
                 f"against {n_crystal_total} deposited waters (red; filled = a site at occ >= {occ} within {cutoff} A)\n"
                 "projection onto each pocket's two principal axes; grey = protein heavy atoms of pocket residues",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=130)
    plt.close(fig)


def read_lines_xyz(pdb_text: str) -> np.ndarray:
    xyz = [[float(l[30:38]), float(l[38:46]), float(l[46:54])]
           for l in pdb_text.splitlines() if l.startswith(("ATOM", "HETATM"))]
    return np.asarray(xyz, float).reshape(-1, 3)


def figure_recall(recall_df: pd.DataFrame, path: Path, occ: float, cutoff: float, tests: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    runs = sorted(recall_df.run.unique())
    fig, axes = plt.subplots(1, len(runs), figsize=(5.6 * len(runs), 5.2), squeeze=False)
    for ax, run in zip(axes[0], runs):
        d = recall_df[(recall_df.run == run) & (recall_df.n_crystal > 0)]
        err = np.vstack([d.recall_random_mean - d.recall_random_lo, d.recall_random_hi - d.recall_random_mean])
        ax.errorbar(d.recall_random_mean, d.recall_gcmc, xerr=err, fmt="o", c="tab:blue", ms=6,
                    elinewidth=0.8, label="GCMC against random control (bar: 95% of 200 draws)")
        ax.scatter(d.recall_standard, d.recall_gcmc, marker="s", facecolors="none",
                   edgecolors="tab:orange", s=50, label="GCMC against polar-contact standard")
        for _, r in d.iterrows():
            ax.annotate(r.receptor, (r.recall_random_mean, r.recall_gcmc), fontsize=7,
                        xytext=(3, 3), textcoords="offset points")
        ax.plot([0, 1], [0, 1], c="0.5", lw=0.8, ls="--")
        ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.05, 1.05); ax.set_aspect("equal")
        t = tests[run]
        ax.set_title(f"{run} run, {len(d)} receptors with deposited waters\n"
                     f"GCMC above random in {t['vs_random']['wins']} of {len(d)} "
                     f"(p = {t['vs_random']['p']:.3g}); above standard in {t['vs_standard']['wins']}, "
                     f"below in {t['vs_standard']['losses']} (p = {t['vs_standard']['p']:.3g})", fontsize=9)
        ax.set_xlabel(f"control recall (fraction of deposited waters within {cutoff} A)")
        ax.set_ylabel(f"GCMC recall, sites at occupancy >= {occ}")
        ax.legend(fontsize=7, loc="lower right")
    fig.suptitle(f"PLA15: deposited-water recall per receptor, one point per receptor; "
                 f"sign test over receptors, ties dropped; {int(recall_df.groupby('run').n_crystal.sum().max())} "
                 "deposited waters in the 8 A spheres", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--run", action="append", required=True, help="name=subdir, e.g. free=equil500_free")
    ap.add_argument("--occupancy", type=float, default=0.5)
    ap.add_argument("--cutoff", type=float, default=1.4)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20260926)
    ap.add_argument("--data-dir", type=Path, required=True)
    ap.add_argument("--fig-dir", type=Path, required=True)
    ap.add_argument("--viewer", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    ap.add_argument("--pdb-dir", type=Path, required=True, help="per-receptor site PDBs, B-factor = occupancy")
    a = ap.parse_args()

    codes = sorted(p.name for p in (a.raw / "prepared").iterdir() if p.is_dir())
    rows, quarantine, viewer, tests, lines = [], [], {}, {}, []
    for spec in a.run:
        run, sub = spec.split("=")
        rng = np.random.default_rng(a.seed)
        tables, views = [], {}
        for code in codes:
            s, row, view = analyse_receptor(code, a.raw, sub, a.occupancy, a.cutoff, a.draws, rng)
            if s is None:
                quarantine.append(dict(run=run, **view))
                continue
            tables.append(s); rows.append(dict(run=run, **row)); views[code] = view
            (a.pdb_dir / run).mkdir(parents=True, exist_ok=True)
            (a.pdb_dir / run / f"{code}_sites.pdb").write_text(sites_pdb(s))
        pd.concat(tables).to_csv(a.data_dir / f"sites_{run}.csv", index=False)
        viewer[run] = views
        df = pd.DataFrame([r for r in rows if r["run"] == run])
        d = df[df.n_crystal > 0]
        w = int((d.recall_gcmc > d.recall_random_mean).sum()); l = int((d.recall_gcmc < d.recall_random_mean).sum())
        ws = int((d.recall_gcmc > d.recall_standard).sum()); ls = int((d.recall_gcmc < d.recall_standard).sum())
        tests[run] = dict(vs_random=dict(wins=w, losses=l, p=sign_test(w, l)),
                          vs_standard=dict(wins=ws, losses=ls, p=sign_test(ws, ls)))
        figure_placements(views, run, a.fig_dir / f"placements_{run}.png", a.occupancy, a.cutoff,
                          int(d.n_crystal.sum()))
        lines.append(f"{run} ({sub}): {len(df)} receptors scored, {int(d.n_crystal.sum())} deposited waters, "
                     f"{int(df.n_sites.sum())} sites at occupancy >= {NOISE_FLOOR}, {int(df.n_below_floor.sum())} below it dropped")
        lines.append(f"  GCMC above random control mean in {w}, below in {l} of {len(d)} (sign test p = {tests[run]['vs_random']['p']:.3g})")
        lines.append(f"  GCMC above polar-contact standard in {ws}, below in {ls} of {len(d)} (p = {tests[run]['vs_standard']['p']:.3g})")
        for _, r in df.iterrows():
            lines.append(f"    {r.receptor}: {r.n_crystal} deposited, {r.n_sites_occ} sites >= {a.occupancy}; "
                         f"recall GCMC {r.recall_gcmc:.2f} (at >= {NOISE_FLOOR}: {r.recall_gcmc_floor:.2f}), standard {r.recall_standard:.2f}, "
                         f"random {r.recall_random_mean:.2f} [{r.recall_random_lo:.2f}, {r.recall_random_hi:.2f}]; "
                         f"frame {r.frame_worst_A:.3f} A")
    rec = pd.DataFrame(rows)
    rec.to_csv(a.data_dir / "recall.csv", index=False)
    pd.DataFrame(quarantine, columns=["run", "receptor", "reason"]).to_csv(a.data_dir / "quarantine.csv", index=False)
    figure_recall(rec, a.fig_dir / "recall.png", a.occupancy, a.cutoff, tests)
    a.viewer.write_text(json.dumps(dict(occupancy=a.occupancy, cutoff=a.cutoff, runs=viewer, tests=tests)))
    lines.append(f"quarantined: {len(quarantine)} " + "; ".join(f"{q['run']}/{q['receptor']}: {q['reason']}" for q in quarantine))
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
