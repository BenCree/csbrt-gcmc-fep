"""Join our miel run to the published run and the PLA15 reference; draw it.

    python dry_table.py --ours work/dry --published <bench>/pla15_orbmol_v2_fake_neutral_fp32
        --reference <bench>/PLA15_source/reference_energies.txt --out data/dry.csv
        --figure figures/01_dry.png --report logs/dry_table.txt
"""
import argparse, json, re
from pathlib import Path
import numpy as np, pandas as pd

GLOB = "pla15/_per_conformer/mlp_interaction_energy/*/0000.json"


def energies(root: Path) -> dict:
    out = {}
    for p in sorted(root.glob(GLOB)):
        d = json.loads(p.read_text())
        out[p.parent.name] = d["energy"] if d.get("status") == "ok" else np.nan
    return out


def reference(path: Path) -> dict:
    ref = {}
    for line in path.read_text().splitlines():
        m = re.match(r"\s*\d+\s+(\w{4})\s+(-?\d+\.\d+)", line)
        if m:
            ref[m.group(1)] = float(m.group(2))
    return ref


ap = argparse.ArgumentParser()
for k in ("ours", "published", "reference", "out", "figure", "report"):
    ap.add_argument(f"--{k}", type=Path, required=True)
a = ap.parse_args()
ours, pub, ref = energies(a.ours), energies(a.published), reference(a.reference)
systems = sorted(ref)
rng = np.random.default_rng(20260926)
df = pd.DataFrame(dict(system=systems, ours_kcal_mol=[ours.get(s, np.nan) for s in systems],
                       published_kcal_mol=[pub.get(s, np.nan) for s in systems],
                       reference_kcal_mol=[ref[s] for s in systems], random_u=rng.standard_normal(len(systems))))
df["ours_minus_published"] = df.ours_kcal_mol - df.published_kcal_mol
df.to_csv(a.out, index=False)
d = df.ours_kcal_mol - df.reference_kcal_mol
lines = [f"{df.ours_kcal_mol.notna().sum()} of {len(df)} systems scored",
         f"largest |ours - published| {df.ours_minus_published.abs().max():.4g} kcal/mol",
         f"RMSE against reference {np.sqrt(np.nanmean(d ** 2)):.2f}, MAE {np.nanmean(np.abs(d)):.2f}, bias {np.nanmean(d):.2f} kcal/mol "
         "(published: 27.54, 23.28, -17.34)"]
a.report.write_text("\n".join(lines) + "\n"); print("\n".join(lines))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(10, 4.6))
ax[0].scatter(df.reference_kcal_mol, df.ours_kcal_mol, c="tab:blue", label="our miel run")
ax[0].scatter(df.reference_kcal_mol, df.published_kcal_mol, marker="x", c="k", label="published run")
lo, hi = df[["reference_kcal_mol", "ours_kcal_mol"]].min().min(), df[["reference_kcal_mol", "ours_kcal_mol"]].max().max()
ax[0].plot([lo, hi], [lo, hi], c="0.5", ls="--", lw=0.8)
for _, r in df.iterrows():
    ax[0].annotate(r.system, (r.reference_kcal_mol, r.ours_kcal_mol), fontsize=6, xytext=(2, 2), textcoords="offset points")
ax[0].set_xlabel("CCSD(T)/CBS reference (kcal/mol)"); ax[0].set_ylabel("miel OrbMol-v2 E_int (kcal/mol)"); ax[0].legend(fontsize=7)
ax[1].scatter(df.published_kcal_mol, df.ours_minus_published, c="tab:blue")
ax[1].axhline(0, c="0.5", lw=0.8); ax[1].set_xlabel("published E_int (kcal/mol)"); ax[1].set_ylabel("ours - published (kcal/mol)")
fig.suptitle("PLA15, 15 systems, one single point each: miel (b55469e) rerun against its published run; resampling unit system", fontsize=9)
fig.tight_layout(); fig.savefig(a.figure, dpi=130)
