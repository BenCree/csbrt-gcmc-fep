#!/bin/bash
# The whole A/B chain on the 492, from GCMC outputs to the arms table.
#
# Run this once job 81166 has finished. Every step is idempotent and skips work
# already done, so it is safe to run early, watch it stop at the first missing
# input, and run it again later.
#
# Why a script rather than a Snakefile: the cluster half is a jobreg array and
# the local half is scoring plus analysis, and a rule whose input is a SLURM
# array that has not run yet makes Snakemake refuse the DAG. The pieces that
# compute are rules; this only sequences them.
set -uo pipefail
cd /home/ben/code/al_mace/datasets/claimcheck/miel_water_ab
ROOT=/work/ben/a71_ab
DONE=$(ssh thira "ls /work/ben/a71_gcmc500_free/gcmc/*/waters_final.pdb 2>/dev/null | wc -l")
echo "GCMC restrained networks available: $DONE of 492"
if [ "$DONE" -lt 400 ]; then
  echo "fewer than 400 networks; 81166 is still running. Stopping here."
  exit 0
fi

echo "== 1. assemble the 493 cohort"
if [ ! -s data/a71_full/labels.csv ]; then
  /home/ben/miniforge3/envs/al_mace/bin/python - <<'PYEOF'
import csv, pathlib
rows = list(csv.DictReader(open("../gcmc_water_rescore/data/cohort.csv")))
out = pathlib.Path("/tmp/a71_names.txt")
out.write_text("\n".join(r["compound_group"] for r in rows) + "\n")
print(f"{len(rows)} compounds, "
      f"{len({r['butina_cluster'] for r in rows})} Butina clusters")
PYEOF
  /home/ben/miniforge3/envs/mdcath/bin/python prepare_rowan_ab.py \
    --cohort ../gcmc_water_rescore/data/cohort.csv --names /tmp/a71_names.txt \
    --out data/a71_full --report logs/prepare_a71_full.txt
fi

echo "== 2. pull the water structures and repair any written before the PDB fix"
mkdir -p data/a71_free
rsync -a --include='*/' --include='waters_final.pdb' --include='sites.csv' \
  --include='trace.csv' --include='timing.json' --exclude='*' \
  thira:/work/ben/a71_gcmc500_free/gcmc/ data/a71_free/
/home/ben/miniforge3/envs/mdcath/bin/python repair_waters_pdb.py --root data/a71_free | tail -2

echo "== 3. verify the runs before anything is built from them"
/home/ben/miniforge3/envs/mdcath/bin/python verify_runs.py --root data/a71_free \
  --n-ghosts 200 --out data/verify_a71_free.csv --report logs/verify_a71_free.txt | tail -12

echo "== 4. build the networks, removing and counting displaced and clashing waters"
/home/ben/miniforge3/envs/mdcath/bin/python build_waters.py \
  --gcmc-root data/a71_free \
  --ligands data/a71_full/ligands.sdf --receptors data/a71_full/receptors \
  --out data/networks_a71 --report logs/build_a71.txt | head -7
mv -f data/water_networks.csv data/water_networks_a71.csv 2>/dev/null

echo "== 5. stage to the cluster and submit the sharded scoring"
ssh thira "mkdir -p $ROOT/cohort $ROOT/networks $ROOT/logs"
rsync -a data/a71_full/ thira:$ROOT/cohort/
rsync -a data/networks_a71/ thira:$ROOT/networks/
cd /home/ben/code/al_mace
/home/ben/miniforge3/envs/al_mace/bin/python jobreg.py submit cluster/a71_score_ab.sbatch \
  --sbatch-arg=--array=0-15 \
  --expect "$ROOT/shards/shard*.csv" \
  --check "python /work/ben/al_mace/code/cluster/check_a71_score.py" \
  --question "does a C-alpha-restrained water network improve agreement with pK_D over 176 Butina clusters" \
  --resume
echo
echo "When that array finishes, run ./finish_a71_ab.sh"
