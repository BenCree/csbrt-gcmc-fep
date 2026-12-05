#!/bin/bash
#SBATCH --job-name=hsp90-cal
#SBATCH --output=/work/ben/hsp90_3rlp_single_target/logs/%x_%j.out
#SBATCH --error=/work/ben/hsp90_3rlp_single_target/logs/%x_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --exclude=g0,g1,m0,h0,h1,i0,i1,j0,j1
#
# Stage-1 GCMC Exchange Calibration on hsp90_kung (3RLP):
#   L1:  B = -28 leak check (< 0.1 waters)
#   W10: mu_ex = -6.09 kcal/mol (0.5 ns production, 6.0 A sphere centred on
#        the 3 stripped buried 3RLP crystal waters, 0.2 ps move cadence)
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_single_target
SCRIPTS="$ROOT/scripts"
CAL_DIR="$ROOT/calibration"
EQ_DIR="$CAL_DIR/eq"
LEAK_DIR="$CAL_DIR/win_b_minus28"
EQUIL_DIR="$CAL_DIR/win_mu_equil"
mkdir -p "$EQ_DIR" "$LEAK_DIR" "$EQUIL_DIR"

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

PREP_DIR="$ROOT/prep/unseeded_dry/cmpd_9"
SOLV_TOP="$PREP_DIR/hsp90_cmpd_9_solvated.prmtop"
SOLV_RST="$PREP_DIR/hsp90_cmpd_9_solvated.inpcrd"
[ -f "$SOLV_TOP" ] && [ -f "$SOLV_RST" ] || { echo "Missing unseeded_dry/cmpd_9 prep" >&2; exit 2; }

echo "[hsp90-cal] Short NPT equilibration for cmpd_9 pocket geometry"
python -u "$SCRIPTS/ev71_equilibrate.py" \
  --prmtop "$SOLV_TOP" \
  --rst7 "$SOLV_RST" \
  --output-dir "$EQ_DIR" \
  --prefix "hsp90_cal" \
  --seed 20261210 \
  --uvt1-cycles 10 \
  --uvt1-attempts 100 \
  --uvt1-md-steps 5 \
  --uvt1-report-interval 50 \
  --npt-steps 50000 \
  --npt-report-interval 2500 \
  --uvt2-cycles 10 \
  --uvt2-attempts 100 \
  --uvt2-md-steps 100 \
  --uvt2-report-interval 100

EQ_TOP="$EQ_DIR/hsp90_cal_uvt2.prmtop"
EQ_RST="$EQ_DIR/hsp90_cal_uvt2.rst7"

echo "[hsp90-cal] Mapping 3RLP restored buried-water centroid into equilibrated box"
python -u "$SCRIPTS/gci_map_centre.py" \
  --reference-structure "$ROOT/inputs/hsp90_kung_3rlp_crystal.pdb" \
  --target-prmtop "$EQ_TOP" \
  --target-rst7 "$EQ_RST" \
  --site "pocket_3rlp" 16.0847 2.5863 48.8853 6.0 \
  --min-solute-clearance 0.2 \
  --output "$CAL_DIR/mapped_centre.json"

read -r CX CY CZ <<< "$(python -u "$ROOT/read_mapped_centre.py" "$CAL_DIR/mapped_centre.json")"
echo "[hsp90-cal] Mapped 6.0 A GCMC sphere centre: ($CX, $CY, $CZ)"

echo "[hsp90-cal] Running L1 leak window B = -28 (0.5 ns, 0.2 ps cadence)"
python -u "$SCRIPTS/gci_window_compat.py" \
  --prmtop "$EQ_TOP" \
  --rst7 "$EQ_RST" \
  --output-dir "$LEAK_DIR" \
  --prefix "hsp90_leak" \
  --window-index 0 \
  --sphere-centre "$CX" "$CY" "$CZ" \
  --sphere-radius 6.0 \
  --target-b -28.0 \
  --min-solute-clearance 0.2 \
  --cycles 2500 \
  --md-steps 100 \
  --attempts 50 \
  --batch-size 50 \
  --report-interval 500 \
  --trajectory-stride 50 \
  --seed 20261211

echo "[hsp90-cal] Running W10 exchange window mu = -6.09 kcal/mol (0.5 ns, 0.2 ps cadence)"
python -u "$SCRIPTS/gci_window_compat.py" \
  --prmtop "$EQ_TOP" \
  --rst7 "$EQ_RST" \
  --output-dir "$EQUIL_DIR" \
  --prefix "hsp90_equil" \
  --window-index 1 \
  --sphere-centre "$CX" "$CY" "$CZ" \
  --sphere-radius 6.0 \
  --mu -6.09 \
  --min-solute-clearance 0.2 \
  --cycles 2500 \
  --md-steps 100 \
  --attempts 50 \
  --batch-size 50 \
  --report-interval 500 \
  --trajectory-stride 50 \
  --seed 20261212

python -u "$ROOT/summarize_gcmc_calib.py" \
  --leak-csv "$LEAK_DIR/hsp90_leak_titration.csv" \
  --equil-csv "$EQUIL_DIR/hsp90_equil_titration.csv" \
  --out-dir "$CAL_DIR"

echo "[hsp90-cal] COMPLETE"
