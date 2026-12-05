"""Out-of-fold models, block ablations, attributions (registered in context.toml).

CV: GroupKFold by Butina cluster, 5 folds, repeated over 5 seeds (the clusters
are shuffled into folds per seed), predictions averaged per compound. Every
number in data/oof.csv is out of fold for its cluster. Hyperparameters fixed in
advance: XGBoost 400 trees, depth 4, learning rate 0.05, subsample 0.8,
colsample 0.8; random forest 500 trees, min_samples_leaf 3.

Outputs:
  data/oof.csv          the registered columns (pkd, n_heavy, pred_full,
                        pred_ecfp, pred_random, pkd_size_resid,
                        pred_water_resid, pred_random_resid) and every other
                        model's out-of-fold prediction.
  data/ablation.csv     per model: Spearman against pKD with a 95% interval
                        over 1,000 Butina-cluster bootstraps, and the partial
                        Spearman with heavy-atom count held fixed.
  data/shap.csv         mean |SHAP| per feature of the full XGBoost model, fitted
                        on all rows (attribution of the model, NOT a free-energy
                        decomposition), and MDI+ where imodels provides it.
  figures/01_oof.png, figures/02_blocks.png
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

BLOCKS = {"size": lambda c: c == "n_heavy", "ecfp": lambda c: c.startswith("ecfp_"),
          "ecif": lambda c: c.startswith("ecif|"), "ecifggl": lambda c: c.startswith("ggl"),
          "mace": lambda c: c.startswith("mace_"), "water": lambda c: c.startswith("w_"),
          "random": lambda c: c.startswith("rand_")}


def xgb():
    from xgboost import XGBRegressor
    return XGBRegressor(n_estimators=400, max_depth=4, learning_rate=0.05, subsample=0.8,
                        colsample_bytree=0.8, n_jobs=8, random_state=0)


def rf():
    from sklearn.ensemble import RandomForestRegressor
    return RandomForestRegressor(n_estimators=500, min_samples_leaf=3, n_jobs=8, random_state=0)


def oof(X: np.ndarray, y: np.ndarray, groups: np.ndarray, make, seeds=5, folds=5) -> np.ndarray:
    pred = np.zeros((seeds, len(y)))
    ug = np.unique(groups)
    for s in range(seeds):
        rng = np.random.default_rng(1000 + s)
        fold_of = dict(zip(rng.permutation(ug), np.arange(len(ug)) % folds))
        f = np.array([fold_of[g] for g in groups])
        for k in range(folds):
            tr, te = f != k, f == k
            m = make()
            m.fit(X[tr], y[tr])
            pred[s, te] = m.predict(X[te])
    return pred.mean(axis=0)


def cluster_boot(x, y, groups, n=1000, seed=0, partial_z=None):
    rng = np.random.default_rng(seed)
    ug = np.unique(groups)
    idx = {g: np.flatnonzero(groups == g) for g in ug}
    stat = lambda i: (spearmanr(x[i], y[i])[0] if partial_z is None else partial_rank(x[i], y[i], partial_z[i]))
    point = stat(np.arange(len(y)))
    bs = [stat(np.concatenate([idx[g] for g in rng.choice(ug, len(ug))])) for _ in range(n)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return float(point), float(lo), float(hi)


def partial_rank(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    res = lambda a: a - np.polyval(np.polyfit(rz, a, 1), rz)
    return float(np.corrcoef(res(rx), res(ry))[0, 1])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", type=Path, required=True)
    ap.add_argument("--oof", type=Path, required=True)
    ap.add_argument("--ablation", type=Path, required=True)
    ap.add_argument("--shap", type=Path, required=True)
    ap.add_argument("--fig-oof", type=Path, required=True)
    ap.add_argument("--fig-blocks", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    a = ap.parse_args()
    df = pd.read_csv(a.features)
    y, g = df.pkd.to_numpy(float), df.butina_cluster.to_numpy()
    cols = {b: [c for c in df.columns if f(c)] for b, f in BLOCKS.items()}
    real = [c for b in BLOCKS if b != "random" for c in cols[b]]
    out = df[["system", "pkd", "butina_cluster", "n_heavy"]].copy()
    X = lambda cs: df[cs].to_numpy(float)

    out["pred_full"] = oof(X(real), y, g, xgb)
    out["pred_full_rf"] = oof(X(real), y, g, rf)
    out["pred_ecfp"] = oof(X(cols["ecfp"]), y, g, xgb)
    out["pred_random"] = oof(X(cols["random"]), y, g, xgb)
    for b in BLOCKS:
        if b in ("random",):
            continue
        out[f"pred_only_{b}"] = oof(X(cols[b]), y, g, xgb)
        out[f"pred_drop_{b}"] = oof(X([c for c in real if c not in cols[b]]), y, g, xgb)
    # size-free label: rank of pKD minus its linear fit on the rank of heavy-atom count
    rp, rn = rankdata(y), rankdata(df.n_heavy)
    out["pkd_size_resid"] = rp - np.polyval(np.polyfit(rn, rp, 1), rn)
    r = out.pkd_size_resid.to_numpy()
    out["pred_water_resid"] = oof(X(cols["water"]), r, g, xgb)
    out["pred_random_resid"] = oof(X(cols["random"]), r, g, xgb)
    out.to_csv(a.oof, index=False)

    rows = []
    for c in [c for c in out.columns if c.startswith("pred_")] + ["n_heavy"]:
        target = out.pkd_size_resid.to_numpy() if c.endswith("_resid") else y
        rho, lo, hi = cluster_boot(out[c].to_numpy(), target, g)
        prho, plo, phi = cluster_boot(out[c].to_numpy(), y, g, partial_z=df.n_heavy.to_numpy()) \
            if not c.endswith("_resid") and c != "n_heavy" else (np.nan, np.nan, np.nan)
        rows.append(dict(model=c, spearman=rho, lo=lo, hi=hi, partial_given_size=prho, partial_lo=plo, partial_hi=phi,
                         r2=float(np.corrcoef(out[c], target)[0, 1] ** 2)))
    ab = pd.DataFrame(rows)
    ab.to_csv(a.ablation, index=False)

    import shap
    m = xgb().fit(X(real), y)
    sv = shap.TreeExplainer(m).shap_values(X(real))
    imp = pd.DataFrame(dict(feature=real, mean_abs_shap=np.abs(sv).mean(axis=0)))
    imp["block"] = [next(b for b, f in BLOCKS.items() if f(c)) for c in real]
    try:
        from imodels.importance import RandomForestPlusRegressor
        rfp = RandomForestPlusRegressor(rf_model=rf())
        rfp.fit(X(real), y)
        mdi = rfp.get_mdi_plus_scores(X(real), y)
        imp["mdi_plus"] = mdi["importance"].to_numpy() if "importance" in mdi else np.nan
    except Exception as e:  # MDI+ is descriptive; its absence is recorded, not fatal
        imp["mdi_plus"] = np.nan
        imp.attrs["mdi_note"] = f"MDI+ unavailable: {type(e).__name__}: {e}"
    imp.sort_values("mean_abs_shap", ascending=False).to_csv(a.shap, index=False)

    lines = [f"{len(out)} compounds, {len(np.unique(g))} Butina clusters; blocks: "
             + ", ".join(f"{b} {len(cols[b])}" for b in BLOCKS)]
    for _, r_ in ab.iterrows():
        lines.append(f"  {r_.model:24s} rho {r_.spearman:+.3f} [{r_.lo:+.3f}, {r_.hi:+.3f}]"
                     + (f"  partial|size {r_.partial_given_size:+.3f} [{r_.partial_lo:+.3f}, {r_.partial_hi:+.3f}]"
                        if r_.partial_given_size == r_.partial_given_size else "") + f"  R2 {r_.r2:.3f}")
    blocks_shap = imp.groupby("block").mean_abs_shap.sum().sort_values(ascending=False)
    lines.append("summed mean |SHAP| by block (model attribution, not free energy): "
                 + ", ".join(f"{b} {v:.3f}" for b, v in blocks_shap.items()))
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    figures(out, ab, g, a.fig_oof, a.fig_blocks)
    return 0


def figures(out, ab, g, f1, f2):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    show = ["n_heavy", "pred_ecfp", "pred_full", "pred_random"]
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.8))
    for ax, c in zip(axes, show):
        r_ = ab.set_index("model").loc[c]
        ax.scatter(out[c], out.pkd, s=8, alpha=0.6)
        ax.set_xlabel(c); ax.set_ylabel("pKD")
        ax.set_title(f"rho {r_.spearman:+.2f} [{r_.lo:+.2f}, {r_.hi:+.2f}]", fontsize=9)
    fig.suptitle(f"A71EV2A, {len(out)} compounds, {len(np.unique(g))} Butina clusters: out-of-fold (GroupKFold by "
                 "cluster) predictions against pKD; interval over cluster bootstrap", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(f1, dpi=130); plt.close(fig)
    sub = ab[ab.model.str.startswith(("pred_only_", "pred_drop_"))].copy()
    fig, ax = plt.subplots(figsize=(8, 5))
    yy = np.arange(len(sub))
    ax.errorbar(sub.spearman, yy, xerr=[sub.spearman - sub.lo, sub.hi - sub.spearman], fmt="o")
    size = ab.set_index("model").loc["n_heavy"]
    ax.axvspan(size.lo, size.hi, color="0.85", label="heavy-atom count, 95% interval")
    ax.set_yticks(yy, sub.model, fontsize=7); ax.set_xlabel("out-of-fold Spearman with pKD")
    ax.legend(fontsize=7)
    fig.suptitle(f"A71EV2A, {len(out)} compounds: each block alone and the full model without it; "
                 "resampling unit Butina cluster", fontsize=9)
    fig.tight_layout(); fig.savefig(f2, dpi=130); plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
