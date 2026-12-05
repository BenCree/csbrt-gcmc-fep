#!/bin/bash
# GCMC-equilibrated pocket water, then plain MD: do the waters stay?
#
# QUESTION. In each of the 15 PLA15 pockets, GCMC with the protein C-alpha
# restrained places a water network. When the restraint is removed and the
# sampler switched off, so that the system is ordinary unrestrained MD, do those
# waters stay where GCMC put them? One array task is one receptor.
#
# PROTOCOL (Ben, 2026-09-26: "GCMC equilibrate C-alpha, miel after nothing, MD
# after nothing"). code/gcmc_apo.py, the pla15_water_sites script with the
# plain-MD stage added (off unless --md-ps is given):
#   GCMC   --solute ca-restrain, k = 100 kJ/mol/nm^2 on C-alpha; standard
#          sampler, 8 A sphere on the ligand site (apo receptor), 200 ghosts;
#          equilibration UNTIL THE WATER NUMBER IS FLAT (Ben: "make sure water
#          number is equilibrated"): at least 500 cycles (1 ns), then blocks of
#          250 cycles until the last two block means differ by <= 0.5 waters,
#          capped at 5,000 cycles or 48 h and then recorded unsettled (the
#          restrained 1 ns run left 9 of 15 pockets still filling); 500
#          production cycles (0.4 ns) giving the sites and their occupancy;
#          seed 20260919 as before.
#   MD     same context, restraint k set to 0, sampler never called again:
#          10 ns NVT, BAOAB 2 fs at 300 K, frames every 10 ps (1,000 frames),
#          molecules not wrapped. Ghost waters stay non-interacting and their
#          residue ids are written for exclusion.
#
# UNITS. Trace rows are cycles; MD frames are 10 ps apart.
#
# COST, from the restrained 500-cycle runs (timing.json): equilibration 0.2 to
# 11.7 h per 500 cycles, so x3 here; production 0.1 to 9.5 h; MD 10 ns on
# 17,800 to 459,000 atoms. 2XB8 is run first alone to measure it.
#
# Not set -e. Idempotent: a receptor with a complete MD log is skipped.
#SBATCH --job-name=gcmc_md
#SBATCH --partition=all
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=96:00:00
#SBATCH --exclude=g0,g1
#SBATCH --output=/work/ben/gcmc_md_water/logs/gcmc_md_%A_%a.out
set -uo pipefail
ROOT=${ROOT:-/work/ben/gcmc_md_water}
PREP=/work/ben/pla15_water_sites/prepared
PY=$HOME/miniforge3/envs/grand/bin/python
CODE=/work/ben/gcmc-miel/gcmc_md_water/code
MD_PS=${MD_PS:-10000}
N_EQUIL=${N_EQUIL:-500}
N_PROD=${N_PROD:-500}   # overridden only by the validation rule

mapfile -t CODES < <(cd "$PREP" && ls -d */ | tr -d / | sort)
I=${SLURM_ARRAY_TASK_ID:-0}
if [ "$I" -ge "${#CODES[@]}" ]; then echo "task $I beyond ${#CODES[@]}"; exit 0; fi
C=${CODES[$I]}
OUT=$ROOT/runs/$C
mkdir -p "$OUT"
echo "task $I -> $C on $(hostname), $(date -Is), n_equil=$N_EQUIL n_prod=$N_PROD md_ps=$MD_PS root=$ROOT"
if [ -s "$OUT/md.log" ] && [ -s "$OUT/timing.json" ]; then echo "$C complete, skipping"; exit 0; fi

START=$(date +%s)
$PY "$CODE/gcmc_apo.py" \
  --receptor-pdb "$PREP/$C/receptor_whole.pdb" \
  --autobox-sdf  "$PREP/$C/ligand.sdf" \
  --out "$OUT/sites.csv" --timing "$OUT/timing.json" \
  --frames "$OUT/frames.npz" --final-pdb "$OUT/waters_final.pdb" \
  --trace "$OUT/trace.csv" \
  --solute ca-restrain \
  --sampler standard --radius 8.0 --n-ghosts 200 \
  --n-equil "$N_EQUIL" --n-prod "$N_PROD" \
  --equil-until-settled --equil-block ${EQUIL_BLOCK:-250} \
  --n-equil-max ${N_EQUIL_MAX:-5000} --equil-max-hours 48 \
  --pymser-python $HOME/miniforge3/envs/mdwater/bin/python \
  --equil-moves-per-cycle 50 --equil-md-steps-per-cycle 1000 \
  --moves-per-cycle 20 --md-steps-per-cycle 400 \
  --seed 20260919 \
  --md-ps "$MD_PS" --md-interval-ps 10 \
  --md-dcd "$OUT/md.dcd" --md-start-pdb "$OUT/md_start.pdb" \
  --md-ghosts "$OUT/md_ghosts.json" --md-log "$OUT/md.log"
echo "rc=$?  elapsed $(( $(date +%s) - START ))s"
exit 0
