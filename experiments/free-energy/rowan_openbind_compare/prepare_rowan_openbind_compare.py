"""One row per resampling unit, one unit per table.

`context.toml` declares `resampling_unit` per dataset. Building each table with
exactly one row per unit makes that declaration true BY CONSTRUCTION rather than
by a column somebody has to keep correct: `ligands.csv` is one row per ligand,
`edges.csv` one row per edge of the shared 52-edge graph, `runs.csv` one row per
free-energy run, `published.csv` one row per published number.

Declaring the parent tables as inputs in the Snakefile is what puts their sha256
into Snakemake's own metadata store, so the receipt mechanism is DELEGATED to
Snakemake rather than rebuilt here.

THE HEADLINE ARMS ARE NAMED HERE AND NOT CHOSEN BY SCORE.
  ours   `_fits/rex2-pooled-final` -- already the pre-registered headline of
         `datasets/claimcheck/paros_rowanfep/context.toml`, chosen there on
         median absolute cycle closure, an experiment-blind criterion, before
         any correlation existed. Reusing it means this project inherits that
         choice instead of making a new one that could select for agreement.
  theirs `xtal_nagl` for the like-for-like columns -- it is the ONLY released
         run that shares our poses and our graph, so it is picked by matching,
         not by score. `docking_am1bcc_0local` is carried separately and
         labelled as their best released run, which is also the statistic that
         selected the 32-compound subset.
"""
import csv
import sys
from pathlib import Path

CMP = Path(sys.argv[1])
OUT_LIG, OUT_EDGE, OUT_RUN, OUT_PUB = (Path(p) for p in sys.argv[2:6])

OUR_ARM = "_fits/rex2-pooled-final"
THEIR_MATCHED = "xtal_nagl"
THEIR_BEST = "docking_am1bcc_0local"


def read(p):
    with open(p) as fh:
        return list(csv.DictReader(fh))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{path.name:16s} {len(rows):5d} rows")


# --------------------------------------------------------------------------
lig = read(CMP / "ligand_compare.csv")
matched = {r["ligand"]: r for r in lig
           if r["our_arm"] == OUR_ARM and r["rowan_run"] == THEIR_MATCHED}
best = {r["ligand"]: r for r in lig
        if r["our_arm"] == OUR_ARM and r["rowan_run"] == THEIR_BEST}
nheavy = {}
for r in read(CMP.parent / "rowanfep" / "per_ligand.csv"):
    nheavy[r["ligand"]] = r["n_heavy"]

rows = []
for l in sorted(matched):
    m, b = matched[l], best[l]
    rows.append(dict(
        ligand=l,
        dg_exp_kcal_mol=m["exp_dg_centred"],
        our_dg_kcal_mol=m["our_dg_centred"],
        rowan_xtal_dg_kcal_mol=m["rowan_dg_centred"],
        rowan_best_dg_kcal_mol=b["rowan_dg_centred"],
        our_abs_err_kcal_mol=abs(float(m["our_err"])),
        rowan_xtal_abs_err_kcal_mol=abs(float(m["rowan_err"])),
        n_heavy=nheavy.get(l, ""),
    ))
write(OUT_LIG, rows)

# --------------------------------------------------------------------------
edges = [r for r in read(CMP / "edge_compare.csv")
         if r["our_arm"] == OUR_ARM and r["rowan_run"] == THEIR_MATCHED]
write(OUT_EDGE, [dict(
    edge=f"{r['ligand_a']}->{r['ligand_b']}",
    ligand_a=r["ligand_a"], ligand_b=r["ligand_b"],
    our_ddg_kcal_mol=r["our_ddg_kcal_mol"],
    rowan_ddg_kcal_mol=r["rowan_ddg_kcal_mol"],
    our_unc_kcal_mol=r["our_unc_kcal_mol"],
    rowan_err_kcal_mol=r["rowan_err_kcal_mol"],
    abs_diff_kcal_mol=abs(float(r["diff_kcal_mol"])),
) for r in sorted(edges, key=lambda r: (r["ligand_a"], r["ligand_b"]))])

# --------------------------------------------------------------------------
write(OUT_RUN, [dict(
    run=r["method"], klass=r["klass"], n=r["n"],
    spearman_rho=r["spearman_rho"],
    spearman_lo95=r["spearman_lo95"], spearman_hi95=r["spearman_hi95"],
    interval_computable=("no" if r["spearman_lo95"] == "" else "yes"),
    pearson_r=r["pearson_r"], kendall_tau=r["kendall_tau"],
    rmse_centred_kcal_mol=r["rmse_centred_kcal_mol"],
) for r in read(CMP / "arena.csv")])

# --------------------------------------------------------------------------
write(OUT_PUB, [dict(
    published_field=f"{r['source']}/{r['table']}/run{r['run'] or '-'}/{r['field']}",
    source=r["source"], table=r["table"], run=r["run"], field=r["field"],
    published=r["published"], recomputed_from_release=r["released_recomputed"],
    abs_diff=r["abs_diff"], verdict=r["verdict"],
) for r in read(CMP / "repro_blog.csv")])
