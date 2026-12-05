#!/bin/bash
# Two scoring passes, detached. A foreground run dies to a client timeout and
# costs the whole pass; this project has lost three runs that way.
set -uo pipefail
cd /home/ben/code/al_mace/datasets/claimcheck/miel_water_ab
for SET in frozen free; do
  /home/ben/miniforge3/envs/al_mace/bin/python ../pla15_crosscheck/score_pla15.py \
    --receptors data/rowan_ab/receptors --ligands data/rowan_ab/ligands.sdf \
    --charges data/rowan_ab/charges.csv --waters data/networks_rowan_$SET \
    --arms mace_asis --out data/rowan_scored_$SET.csv \
    --report logs/rowan_score_$SET.txt > logs/rowan_run_$SET.log 2>&1
  echo "$SET rc=$?"
done
