"""Feature blocks for A71EV2A (registered in context.toml), one row per compound.

  size      n_heavy.
  ecfp      ECFP4, 2048 bits, radius 2, on the ligand alone (RDKit).
  ecif      ECIF counts, 6 A, with the published typing (DIFACQUIM/ECIF ecif.py,
            MIT, commit e15261d, imported unmodified).
  ecifggl   ECIFGraph = ecifGGL (Rana and Nguyen 2023, arXiv 2301.06194): for
            every protein-ligand ECIF atom-type pair (k, k'), the per-ligand-atom
            subgraph centrality mu_i = sum_j exp(-(r_ij / eta)^kappa),
            eta = tau (rvdW_k + rvdW_k'), over protein atoms j of type k within
            the cutoff; reported as sum, mean, max and standard deviation over
            ligand atoms i of type k'. Two scales, the paper's best ecifGGL
            two-scale exponential model: (kappa, tau) = (13.0, 2.5) and
            (15.0, 9.0). The cutoff is not stated in the text we could read; 12 A
            is used and is OUR choice. Van der Waals radii are Bondi's, by the
            element of each atom type. Pair columns present in fewer than 5% of
            compounds are dropped, a rule on the features, not on pKD.
  mace      MACE-OFF23 dry interaction energy and the wet-minus-dry water term at
            occupancy 0.5 (miel_water_ab data/a71_joined.csv, already computed).
  water     from the compound's GCMC sites (C-alpha restrained, job 81166):
            n and summed occupancy of sites a ligand heavy atom displaces
            (site within 2.0 A) at occupancy >= 0.2 and >= 0.5; retained sites at
            occupancy >= 0.2 that are hydrogen-bond partners of a ligand N or O
            (2.5 to 3.3 A): count and summed occupancy; retained sites within 4 A
            of any ligand heavy atom: count and summed occupancy.
  random    Gaussian block with as many columns as every other block together.

Strain (espaloma) is a separate rule in its own environment.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ECIF_DIR = Path("/home/ben/code/ECIF")
BONDI = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "F": 1.47, "P": 1.80, "Cl": 1.75,
         "Br": 1.85, "I": 1.98, "H": 1.20}
SCALES = ((13.0, 2.5), (15.0, 9.0))
CUT_GGL = 12.0


def load_ecif():
    here = os.getcwd()
    os.chdir(ECIF_DIR)                 # ecif.py reads PDB_Atom_Keys.csv at import, relative
    try:
        sys.path.insert(0, str(ECIF_DIR))
        import ecif
    finally:
        os.chdir(here)
    return ecif


def ggl_features(prot: pd.DataFrame, lig: pd.DataFrame, scales=SCALES, cutoff=CUT_GGL) -> dict:
    P, L = prot[["X", "Y", "Z"]].to_numpy(float), lig[["X", "Y", "Z"]].to_numpy(float)
    d = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    pt, lt = prot.ECIF_ATOM_TYPE.to_numpy(), lig.ECIF_ATOM_TYPE.to_numpy()
    out = {}
    for s, (kappa, tau) in enumerate(scales):
        for k in np.unique(pt):
            pk = pt == k
            rk = BONDI.get(k.split(";")[0], 1.7)
            for k2 in np.unique(lt):
                lk = lt == k2
                eta = tau * (rk + BONDI.get(k2.split(";")[0], 1.7))
                dd = d[np.ix_(pk, lk)]
                w = np.where(dd <= cutoff, np.exp(-(dd / eta) ** kappa), 0.0)
                mu = w.sum(axis=0)           # one centrality per ligand atom of type k2
                if not mu.any():
                    continue
                key = f"ggl{s}|{k}|{k2}"
                out[key + "|sum"], out[key + "|mean"] = float(mu.sum()), float(mu.mean())
                out[key + "|max"], out[key + "|std"] = float(mu.max()), float(mu.std())
    return out


def water_features(sites: pd.DataFrame, lig_heavy: np.ndarray, lig_polar: np.ndarray) -> dict:
    s = sites[sites.occupancy >= 0.2]
    xyz = s[["x", "y", "z"]].to_numpy(float)
    occ = s.occupancy.to_numpy(float)
    if len(xyz) == 0:
        return {k: 0.0 for k in ("w_disp02_n", "w_disp02_occ", "w_disp05_n", "w_disp05_occ",
                                 "w_hb_n", "w_hb_occ", "w_near_n", "w_near_occ")}
    dmin = np.linalg.norm(xyz[:, None] - lig_heavy[None], axis=2).min(axis=1)
    disp = dmin <= 2.0
    if len(lig_polar):
        dpol = np.linalg.norm(xyz[:, None] - lig_polar[None], axis=2).min(axis=1)
        hb = (~disp) & (dpol >= 2.5) & (dpol <= 3.3)
    else:
        hb = np.zeros(len(xyz), bool)
    near = (~disp) & (dmin <= 4.0)
    return dict(w_disp02_n=float(disp.sum()), w_disp02_occ=float(occ[disp].sum()),
                w_disp05_n=float((disp & (occ >= 0.5)).sum()), w_disp05_occ=float(occ[disp & (occ >= 0.5)].sum()),
                w_hb_n=float(hb.sum()), w_hb_occ=float(occ[hb].sum()),
                w_near_n=float(near.sum()), w_near_occ=float(occ[near].sum()))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", type=Path, required=True)
    ap.add_argument("--joined", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--quarantine", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=20260926)
    a = ap.parse_args()
    from rdkit import Chem
    from rdkit.Chem import AllChem
    ecif = load_ecif()

    cohort = pd.read_csv(a.cohort)
    joined = pd.read_csv(a.joined).set_index("system")
    rows, bad = [], []
    for _, c in cohort.iterrows():
        sid = c.receptor
        if sid not in joined.index:
            bad.append(dict(system=sid, reason="not in a71_joined")); continue
        try:
            mol = Chem.MolFromMolFile(c.ligand_sdf, removeHs=False)
            heavy = Chem.RemoveHs(mol)
            fp = AllChem.GetMorganFingerprintAsBitVect(heavy, 2, nBits=2048)
            prot = ecif.LoadPDBasDF(c.receptor_pdb)
            lig = ecif.LoadSDFasDF(c.ligand_sdf)
            counts = ecif.GetECIF(c.receptor_pdb, c.ligand_sdf, distance_cutoff=6.0)
        except Exception as e:  # one bad structure is a quarantine row, not a failed run
            bad.append(dict(system=sid, reason=f"{type(e).__name__}: {e}")); continue
        conf = mol.GetConformer()
        pos = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
        el = np.array([at.GetSymbol() for at in mol.GetAtoms()])
        lig_heavy, lig_polar = pos[el != "H"], pos[np.isin(el, ["N", "O"])]
        sites = pd.read_csv(c.sites_csv)
        j = joined.loc[sid]
        row = dict(system=sid, pkd=float(j.pkd), butina_cluster=int(j.butina_cluster), n_heavy=float(j.n_heavy),
                   mace_dry=float(j.dry), mace_water_term05=float(j["restrained_occ0.5"] - j.dry))
        row.update({f"ecfp_{i}": int(b) for i, b in enumerate(fp)})
        row.update({f"ecif|{k}": v for k, v in zip(ecif.PossibleECIF, counts)})
        row.update(ggl_features(prot, lig))
        row.update(water_features(sites, lig_heavy, lig_polar))
        rows.append(row)
    df = pd.DataFrame(rows).fillna(0.0)
    # drop pair features present in fewer than 5% of compounds (a rule on features, not on pKD)
    sparse = [c for c in df.columns if c.startswith(("ecif|", "ggl")) and (df[c] != 0).mean() < 0.05]
    df = df.drop(columns=sparse)
    n_other = sum(1 for c in df.columns if c.startswith(("ecfp_", "ecif|", "ggl", "w_", "mace_"))) + 1
    rng = np.random.default_rng(a.seed)
    rnd = pd.DataFrame(rng.standard_normal((len(df), n_other)), columns=[f"rand_{i}" for i in range(n_other)])
    pd.concat([df.reset_index(drop=True), rnd], axis=1).to_csv(a.out, index=False)
    pd.DataFrame(bad, columns=["system", "reason"]).to_csv(a.quarantine, index=False)
    print(f"{len(df)} compounds, {len(bad)} quarantined, {df.shape[1]} columns before the random block, "
          f"{len(sparse)} sparse pair columns dropped")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
