#!/usr/bin/env python
"""Does the selection rule give the method and the control different waters at all?

    python selection_design.py --cells data/cells.csv --sites-dir data/gcmc \
        --pose-dir data/dry_poses --frame-ids data/frame_ca_ids_full.npy \
        --out data/selection_design.csv --report logs/selection_design.txt \
        --figure figures/selection_design.png

WHY THIS RUNS BEFORE ANY DOCKING
---------------------------------
The method arm and the ligand-permuted control differ in one thing: which pose
displaces the hydration sites. If the selection rule then hands both arms nearly
the same waters, the contrast the experiment is built on does not exist and
16,269 dockings would measure the difference between two identical receptors.

Found on the first completed receptor: under a top-`k_waters` rule at a 2.6 A
displacement cutoff, the method and the control kept identical water sets on
7 of 9 cells. The reason is structural, not statistical. Taking the k most
occupied sites from a pool of 44 to 93 selects the sites that are occupied
whatever the ligand does, which is precisely the set no pose displaces.

WHAT IS SWEPT, AND ON WHAT CRITERION
-------------------------------------
Two selection rules crossed with several displacement cutoffs:

  top_k        the k most occupied survivors, k matched per receptor to the
               deposited-water count of job 67952.
  threshold    every survivor above an occupancy threshold, so the count is a
               per-ligand quantity: a ligand filling the pocket keeps fewer
               waters. The control is then count-matched to the method's own
               count, cell by cell, which is what keeps the contrast about
               placement rather than about how much water was added.

The criterion is a property of the DESIGN and involves no outcome: the fraction
of cells on which the method and the control keep different water sets, and by
how many waters. A rule that cannot separate them cannot be tested by docking,
whatever the docking would have said. The occupancy threshold is chosen so the
median retained count matches the deposited median of 12, which is the number
job 67952 added, so the arms stay comparable to the result they answer.

The displacement cutoff is NOT chosen to maximise the contrast. A water 3.0 A
from a ligand heavy atom is hydrogen bonded to it, not displaced by it, and
raising the cutoff until the arms differ would be choosing physics to manufacture
a difference. The sweep is reported so the choice is visible; 2.6 A remains the
declared value unless the geometry says the arms cannot be separated at all.

WHAT ONE ROW MEANS. One (rule, cutoff, cell): how many waters each arm kept, how
many the two arms share, and how many of each arm's kept waters lie within 2.0 A
of the crystal ligand. 2.0 A rather than the displacement cutoff, because
measuring obstruction at the cutoff that defined the displacement makes the
oracle exactly zero by construction and says nothing.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "cluster"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from crossdock_array import kabsch, pocket_ca  # noqa: E402
from cohort import sdf_heavy_xyz  # noqa: E402

#: Obstruction is counted at BOTH of these, on the same cells, so the effect of
#: the cutoff is isolated from the effect of the cohort. 2.0 A is a genuine
#: steric overlap; 2.6 A is the displacement cutoff and also counts waters at
#: hydrogen-bonding distance, which are not obstructing anything.
OBSTRUCT_SWEEP = (2.0, 2.6)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--sites-dir", required=True, type=Path)
    p.add_argument("--pose-dir", required=True, type=Path)
    p.add_argument("--frame-ids", required=True, type=Path)
    p.add_argument("--cutoffs", nargs="+", type=float,
                   default=[2.4, 2.6, 3.0, 3.4])
    p.add_argument("--thresholds", nargs="+", type=float,
                   default=[0.30, 0.50, 0.70, 0.85])
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--figure", required=True, type=Path)
    return p.parse_args(argv)


def survivors(d: np.ndarray, clash: float) -> np.ndarray:
    return np.flatnonzero(d >= clash)


def main(argv=None) -> int:
    a = parse_args(argv)
    cells = pd.read_csv(a.cells)
    frame_ids = np.load(a.frame_ids)
    have = sorted(p.parent.name for p in a.sites_dir.glob("*/sites.csv"))
    if not have:
        raise SystemExit(f"no sites under {a.sites_dir}")
    cells = cells[cells.receptor.isin(have)]

    rows = []
    for rec, grp in cells.groupby("receptor"):
        sites = pd.read_csv(a.sites_dir / rec / "sites.csv")
        xyz = sites[["x", "y", "z"]].to_numpy(float)
        occ = sites.occupancy.to_numpy(float)
        if len(sites) == 0:
            continue
        ca_r, got = pocket_ca(Path(grp.receptor_pdb.iloc[0]), frame_ids)
        if len(got) != len(frame_ids):
            continue
        poses, crystals = {}, {}
        for _, r in grp.iterrows():
            f = a.pose_dir / f"{r.cell}.sdf"
            if f.exists() and f.stat().st_size:
                try:
                    poses[r.ligand] = sdf_heavy_xyz(f)
                except (ValueError, IndexError):
                    pass
            ca_l, got_l = pocket_ca(Path(r.ligand_pdb), frame_ids)
            if len(got_l) != len(frame_ids):
                continue
            R_rot, pc, qc = kabsch(ca_r, ca_l)
            crystals[r.cell] = (sdf_heavy_xyz(Path(r.ligand_sdf)) - qc) @ R_rot.T + pc

        for _, r in grp.iterrows():
            if r.ligand not in poses or r.perm_ligand not in poses \
                    or r.cell not in crystals:
                continue
            cr = crystals[r.cell]
            d_cr_sites = np.linalg.norm(xyz[:, None, :] - cr[None, :, :],
                                        axis=2).min(axis=1)
            dists = {arm: np.linalg.norm(xyz[:, None, :] - p[None, :, :],
                                         axis=2).min(axis=1)
                     for arm, p in (("gcmc_self", poses[r.ligand]),
                                    ("gcmc_perm", poses[r.perm_ligand]),
                                    ("gcmc_oracle", cr))}
            for clash in a.cutoffs:
                surv = {arm: survivors(d, clash) for arm, d in dists.items()}
                # top_k, k from the deposited count of that receptor.
                k = int(r.k_waters)
                sel_k = {arm: s[:k] for arm, s in surv.items()}
                # threshold: every survivor above theta, control matched to the
                # method's own count.
                for theta in a.thresholds:
                    above = {arm: s[occ[s] >= theta] for arm, s in surv.items()}
                    n_self = len(above["gcmc_self"])
                    sel_t = {"gcmc_self": above["gcmc_self"],
                             "gcmc_perm": above["gcmc_perm"][:n_self]
                             if len(above["gcmc_perm"]) >= n_self
                             else np.concatenate([above["gcmc_perm"],
                                                  surv["gcmc_perm"][:n_self - len(above["gcmc_perm"])]]),
                             "gcmc_oracle": above["gcmc_oracle"][:n_self]}
                    rows.append(_row(r, rec, "threshold", clash, theta, sel_t,
                                     d_cr_sites, len(sites)))
                rows.append(_row(r, rec, "top_k", clash, np.nan, sel_k,
                                 d_cr_sites, len(sites)))

    df = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)

    lines = [f"selection design on {df.receptor.nunique()} receptors, "
             f"{df.cell.nunique()} cells, {len(df)} rows", "",
             "rule        cutoff  theta   n_self  differ%  jaccard  "
             "obs@2.0 self/perm/oracle   obs@2.6 self/perm/oracle"]
    for (rule, clash, theta), g in df.groupby(["rule", "clash", "theta"], dropna=False):
        lines.append("%-10s  %4.1f   %s   %5.1f   %5.1f    %5.3f    "
                     "%4.2f / %4.2f / %4.2f        %4.2f / %4.2f / %4.2f"
                     % (rule, clash, f"{theta:.2f}" if not np.isnan(theta) else " -  ",
                        g.n_self.mean(), 100 * (g.jaccard < 1.0).mean(),
                        g.jaccard.mean(),
                        g.obs_self_2p0.mean(), g.obs_perm_2p0.mean(), g.obs_oracle_2p0.mean(),
                        g.obs_self_2p6.mean(), g.obs_perm_2p6.mean(), g.obs_oracle_2p6.mean()))
    lines += ["", "differ% is the fraction of cells on which the method and the "
              "control keep DIFFERENT water sets. A rule near 0 there cannot be "
              "tested by docking.",
              "jaccard is the overlap of the two arms' kept sets, 1.0 meaning "
              "identical.",
              "obs@X counts kept waters within X A of the crystal ligand. The "
              "oracle is zero at any X at or below its displacement cutoff BY "
              "CONSTRUCTION, so its column is a property of the design and not "
              "a result (ERRORS #311)."]
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.3))
    for rule, g in df.groupby("rule"):
        for theta, gg in g.groupby("theta", dropna=False):
            lab = f"{rule}" + ("" if np.isnan(theta) else f" occ>={theta:.2f}")
            s = gg.groupby("clash").apply(
                lambda x: 100 * (x.jaccard < 1.0).mean(), include_groups=False)
            ax[0].plot(s.index, s.values, marker="o", ms=4, label=lab)
            o = gg.groupby("clash")[["obs_self_2p0", "obs_perm_2p0"]].mean()
            ax[1].plot(o.index, o.obs_perm_2p0 - o.obs_self_2p0, marker="s", ms=4,
                       label=lab)
    ax[0].set_xlabel("displacement cutoff (A)")
    ax[0].set_ylabel("% of cells where method and control differ")
    ax[0].legend(fontsize=6, frameon=False)
    ax[1].axhline(0, ls="--", lw=1, color="0.4")
    ax[1].set_xlabel("displacement cutoff (A)")
    ax[1].set_ylabel("control minus method obstructing waters")
    ax[1].legend(fontsize=6, frameon=False)
    fig.suptitle(f"Can the design separate the method from its control? "
                 f"{df.cell.nunique()} cells over {df.receptor.nunique()} receptors, "
                 f"A71EV2A. No docking involved.", fontsize=9)
    fig.tight_layout()
    a.figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.figure, dpi=150)
    return 0


def _row(r, rec, rule, clash, theta, sel, d_cr_sites, n_sites):
    s, p, o = (set(sel["gcmc_self"].tolist()), set(sel["gcmc_perm"].tolist()),
               set(sel["gcmc_oracle"].tolist()))
    union = s | p
    return dict(cell=r.cell, receptor=rec, ligand=r.ligand, diagonal=bool(r.diagonal),
                rule=rule, clash=clash, theta=theta, n_sites=n_sites,
                k_waters=int(r.k_waters), n_self=len(s), n_perm=len(p),
                n_shared=len(s & p),
                jaccard=(len(s & p) / len(union)) if union else 1.0,
                rmsd_dry=float(r.rmsd_dry),
                **{f"obs_{arm}_{str(t).replace('.','p')}":
                   (int((d_cr_sites[list(sel_set)] < t).sum()) if sel_set else 0)
                   for t in OBSTRUCT_SWEEP
                   for arm, sel_set in (("self", s), ("perm", p), ("oracle", o))})
if __name__ == "__main__":
    sys.exit(main())
