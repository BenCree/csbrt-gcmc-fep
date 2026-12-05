#!/bin/bash
#SBATCH --job-name=hsp90-cal2k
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
# Stage-1 GCMC Exchange Calibration at 2,000 attempts/cycle (0.5 ns, 6.0 A sphere
# centred on the 3 stripped buried 3RLP crystal waters, 0.2 ps move cadence).
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_single_target
SCRIPTS="$ROOT/scripts"
CAL_SRC="$ROOT/calibration"
CAL_2K="$ROOT/calibration_2k"
EQUIL_DIR="$CAL_2K/win_mu_equil"
mkdir -p "$EQUIL_DIR"

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

EQ_TOP="$CAL_SRC/eq/hsp90_cal_uvt2.prmtop"
EQ_RST="$CAL_SRC/eq/hsp90_cal_uvt2.rst7"
[ -f "$EQ_TOP" ] && [ -f "$EQ_RST" ] || { echo "Missing equilibrated box in $CAL_SRC/eq" >&2; exit 2; }
[ -f "$CAL_SRC/mapped_centre.json" ] || { echo "Missing mapped_centre.json in $CAL_SRC" >&2; exit 2; }

read -r CX CY CZ <<< "$(python -u "$ROOT/read_mapped_centre.py" "$CAL_SRC/mapped_centre.json")"
echo "[hsp90-cal2k] Mapped 6.0 A GCMC sphere centre: ($CX, $CY, $CZ)"

echo "[hsp90-cal2k] Running W10 exchange window mu = -6.09 kcal/mol (2000 attempts/cycle, 0.5 ns, 0.2 ps cadence)"
python -u "$SCRIPTS/gci_window_compat.py" \
  --prmtop "$EQ_TOP" \
  --rst7 "$EQ_RST" \
  --output-dir "$EQUIL_DIR" \
  --prefix "hsp90_equil_2k" \
  --window-index 2 \
  --sphere-centre "$CX" "$CY" "$CZ" \
  --sphere-radius 6.0 \
  --mu -6.09 \
  --min-solute-clearance 0.2 \
  --cycles 2500 \
  --md-steps 100 \
  --attempts 2000 \
  --batch-size 500 \
  --report-interval 500 \
  --trajectory-stride 50 \
  --seed 20261213

python -u "$ROOT/summarize_gcmc_calib.py" \
  --leak-csv "$CAL_SRC/win_b_minus28/hsp90_leak_titration.csv" \
  --equil-csv "$EQUIL_DIR/hsp90_equil_2k_titration.csv" \
  --out-dir "$CAL_2K"

echo "[hsp90-cal2k] COMPLETE"
