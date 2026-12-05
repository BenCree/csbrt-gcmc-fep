#!/bin/bash
# Pull the scoring shards and report the arms. Separate from the launcher so the
# analysis can be rerun without resubmitting anything.
set -uo pipefail
cd /home/ben/code/al_mace/datasets/claimcheck/miel_water_ab
mkdir -p data/a71_shards
rsync -a thira:/work/ben/a71_ab/shards/ data/a71_shards/
/home/ben/miniforge3/envs/al_mace/bin/python - <<'PYEOF'
import csv, glob, pathlib
rows, fields = [], None
for path in sorted(glob.glob("data/a71_shards/shard*.csv")):
    with open(path) as h:
        block = list(csv.DictReader(h))
    if block:
        fields = fields or list(block[0])
        rows.extend(block)
if rows:
    with open("data/a71_scored.csv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields); w.writeheader(); w.writerows(rows)
print(f"{len(rows)} compounds merged from "
      f"{len(glob.glob('data/a71_shards/shard*.csv'))} shards")
PYEOF
# One scored table, so both --frozen and --restrained point at it: the analysis
# takes the union of arms present and the restrained columns are the ones here.
/home/ben/miniforge3/envs/mdcath/bin/python analyse_rowan_ab.py \
  --frozen data/a71_scored.csv --restrained data/a71_scored.csv \
  --labels data/a71_full/labels.csv \
  --out data/a71_ab_arms.csv --report logs/a71_ab_arms.txt
