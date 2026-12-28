#!/usr/bin/env python3
"""Stage-1 CPU setup for ev71_hs001_1p6ns_uniform_gci (`ACT32` / `PLAN-D1-HS001`).

Generates:
1. ``cluster/d1_uniform_16_tasks.tsv``: 16 paired EV-A71 2A HS001 uniform Loch GCI tasks
   (8 wet-start + 8 dry-start across seed_00..seed_07) on the 44-window overlap-dense
   Adams B schedule at 1.60 ns/window (320 cycles x 2,500 MD steps x 2.0 fs, 400 attempts,
   88 swaps/cycle, fix_n0_hastings = True) with RNG seeds disjoint from d3d4, perm_vs_rest,
   e6, and r2.
2. ``cluster/d1_uniform_k4_thira.sbatch``: 4-pack SLURM array script (``--array=0-3``,
   ``K = 4`` single-core workers per GPU, ``--cpus-per-task=4 --gres=gpu:1 --mem=14G
   --time=36:00:00 --exclude=g0,g1 --nice=100``).
3. ``data/d1_staged_tasks_16.csv``: Sire-verified pocket geometry and SHA-256 staging table.
4. ``data/d1_mechanics_checks_8.csv``: 8 independent checks of single 50% N = 0 Hastings
   virtual-deletion masking, bit-level (host_rng, hastings_rng) state restoration, 44-window
   schedule invariants, and synthetic 44-window Langmuir BAR versus MBAR parity (< 0.05 kcal/mol).
5. ``data/d1_clean_receipts_8.csv`` and ``data/d1_corrupt_receipts_8.csv``: two-sided controls.
6. ``figures/d1_uniform_1p6ns_staging_audit.png`` + ``.commentary.md``.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import struct
import sys
from typing import Any

os.environ.setdefault("PYMBAR_DISABLE_JAX", "1")

import numpy as np


EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
SCRIPTS_DIR = EXP_DIR / "scripts"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
for _p in (str(CLUSTER_DIR), str(SCRIPTS_DIR), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import check_d1_uniform_gci as CHK  # noqa: E402
import run_d1_uniform_gci_rex as RUN  # noqa: E402


EV71_CENTRE = (13.7307, 35.1863, 42.4111)
EV71_RADIUS_A = 4.00
EV71_MIN_CLEARANCE_A = 2.00
EV71_CYCLES = 320
EV71_ATTEMPTS = 400
EV71_MD_STEPS = 2500
EV71_SWAPS_PER_CYCLE = 88
EV71_NUM_GHOSTS = 100
EV71_WINDOW_NS = 1.60
EV71_K_PACKED = 4

REMOTE_WORK_ROOT = "/work/ben/ev71_hs001_1p6ns_uniform_gci"
REMOTE_PRMTOP = f"{REMOTE_WORK_ROOT}/inputs/ev71_2a_x7259a_uvt2.prmtop"
REMOTE_RST7 = f"{REMOTE_WORK_ROOT}/inputs/ev71_2a_x7259a_uvt2.rst7"

TSV_FIELDS = [
    "task_id",
    "pack_id",
    "k_packed",
    "task_uid",
    "system_id",
    "boundary_mode",
    "init_state",
    "seed_index",
    "seed_id",
    "prefix",
    "remote_prmtop",
    "remote_rst7",
    "prmtop_sha256",
    "rst7_sha256",
    "cx",
    "cy",
    "cz",
    "radius",
    "min_clearance",
    "delete_initial_waters",
    "num_ghosts",
    "cycles",
    "attempts",
    "md_steps",
    "swaps_per_cycle",
    "window_sampling_ns",
    "proposal_mode",
    "fix_n0_hastings",
    "seed",
    "b_schedule_str",
    "remote_outdir",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def canonical_unit_gaussian(unit_id: str, salt: str, scale: float = 0.25) -> float:
    """Deterministic row-order-invariant Gaussian variate from SHA-256(salt:unit_id)."""
    digest = hashlib.sha256(f"{salt}:{unit_id}".encode("utf-8")).digest()
    u1_int, u2_int = struct.unpack("<QQ", digest[:16])
    u1 = (u1_int + 0.5) / float(1 << 64)
    u2 = (u2_int + 0.5) / float(1 << 64)
    z = math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)
    return float(scale * z)


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def extract_ev71_b_schedule_36(d3d4_tasks_tsv: Path) -> list[float]:
    with d3d4_tasks_tsv.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["system_id"] == "ev71_2a_hs001":
                return [float(x) for x in row["b_schedule_str"].split() if x]
    raise RuntimeError(f"ev71_2a_hs001 not found in {d3d4_tasks_tsv}")


def build_overlap_dense_44_b_schedule(d3d4_tasks_tsv: Path) -> list[float]:
    """Insert 8 transition-zone midpoints into 36-window CONVERGED_B_36 schedule."""
    base_36 = extract_ev71_b_schedule_36(d3d4_tasks_tsv)
    if len(base_36) != 36:
        raise RuntimeError(f"Expected 36 baseline windows, got {len(base_36)}")
    dense_44 = sorted(base_36 + list(CHK.TRANSITION_MIDPOINTS_8))
    reasons = CHK.check_b_schedule_44(dense_44)
    if reasons:
        raise RuntimeError(f"44-window schedule validation failed: {reasons}")
    return dense_44


def build_d1_16_tasks(
    *,
    d3d4_tasks_tsv: Path,
    pvr_tasks_tsv: Path,
    e6_tasks_tsv: Path | None = None,
    r2_tasks_tsv: Path | None = None,
) -> list[dict[str, Any]]:
    """Build 16 collision-free paired wet/dry EV-A71 2A HS001 44-window 320-cycle uniform tasks."""
    b_vals = build_overlap_dense_44_b_schedule(d3d4_tasks_tsv)
    b_str = " ".join(f"{v:g}" for v in b_vals)

    forbidden_seeds: set[int] = set()
    for p in (d3d4_tasks_tsv, pvr_tasks_tsv, e6_tasks_tsv, r2_tasks_tsv):
        if p is not None and p.is_file():
            with p.open(newline="", encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    forbidden_seeds.add(int(r["seed"]))

    tasks: list[dict[str, Any]] = []
    tid = 0
    for s_idx in range(8):
        seed_id = f"seed_{s_idx:02d}"
        for del_init, init_state, tag in ((0, "wet_init", "wet"), (1, "dry_init", "dry")):
            pack_id = tid // EV71_K_PACKED
            rng_seed = 60261227 + 10000 * s_idx + (5000 if del_init else 0)
            while rng_seed in forbidden_seeds:
                rng_seed += 1
            forbidden_seeds.add(rng_seed)
            tasks.append({
                "task_id": tid,
                "pack_id": pack_id,
                "k_packed": EV71_K_PACKED,
                "task_uid": f"d1_task_{tid:02d}",
                "system_id": "ev71_2a_hs001",
                "boundary_mode": "permeable",
                "init_state": init_state,
                "seed_index": s_idx,
                "seed_id": seed_id,
                "prefix": f"ev71hs1_d1_{tag}_s{s_idx:02d}",
                "remote_prmtop": REMOTE_PRMTOP,
                "remote_rst7": REMOTE_RST7,
                "prmtop_sha256": CHK.EXPECTED_PRMTOP_SHA256,
                "rst7_sha256": CHK.EXPECTED_RST7_SHA256,
                "cx": f"{EV71_CENTRE[0]:.4f}",
                "cy": f"{EV71_CENTRE[1]:.4f}",
                "cz": f"{EV71_CENTRE[2]:.4f}",
                "radius": f"{EV71_RADIUS_A:.2f}",
                "min_clearance": f"{EV71_MIN_CLEARANCE_A:.2f}",
                "delete_initial_waters": del_init,
                "num_ghosts": EV71_NUM_GHOSTS,
                "cycles": EV71_CYCLES,
                "attempts": EV71_ATTEMPTS,
                "md_steps": EV71_MD_STEPS,
                "swaps_per_cycle": EV71_SWAPS_PER_CYCLE,
                "window_sampling_ns": f"{EV71_WINDOW_NS:.2f}",
                "proposal_mode": "uniform",
                "fix_n0_hastings": 1,
                "seed": rng_seed,
                "b_schedule_str": b_str,
                "remote_outdir": f"{REMOTE_WORK_ROOT}/runs/ev71_2a_hs001/uniform_permeable/{init_state}/{seed_id}",
            })
            tid += 1
    return tasks


def render_d1_k4_sbatch() -> str:
    """Render K = 4 packed 4-array SLURM script for thira."""
    return f"""#!/usr/bin/env bash
#SBATCH --job-name=d1_uni_k4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=14G
#SBATCH --time=36:00:00
#SBATCH --array=0-3
#SBATCH --exclude=g0,g1
#SBATCH --nice=100
#SBATCH --partition=all
#SBATCH --output={REMOTE_WORK_ROOT}/logs/d1_uni_k4_%A_%a.out
#SBATCH --error={REMOTE_WORK_ROOT}/logs/d1_uni_k4_%A_%a.err

set -uo pipefail

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYMBAR_DISABLE_JAX=1
export HF_HUB_OFFLINE=1

K_PACKED=4
GRES_GPU=1
WORK_ROOT="${{D1_WORK_ROOT:-{REMOTE_WORK_ROOT}}}"
CSBRT_DIR="${{D1_CSBRT_DIR:-${{WORK_ROOT}}/csbrt/src/csbrt}}"
if [[ ! -d "$CSBRT_DIR" && -d "${{WORK_ROOT}}/csbrt/csbrt" ]]; then
  CSBRT_DIR="${{WORK_ROOT}}/csbrt/csbrt"
fi
TASKS_TSV="${{D1_TASKS_TSV:-${{WORK_ROOT}}/cluster/d1_uniform_16_tasks.tsv}}"
CHECK_SCRIPT="${{WORK_ROOT}}/cluster/check_d1_uniform_gci.py"
RUN_SCRIPT="${{WORK_ROOT}}/scripts/run_d1_uniform_gci_rex.py"
PACK_IDX="${{SLURM_ARRAY_TASK_ID:-0}}"
MAX_PACK="${{MAX_PACK:-4}}"

if (( PACK_IDX >= MAX_PACK )); then
  echo "Pack ${{PACK_IDX}} >= MAX_PACK ${{MAX_PACK}}; skipping."
  exit 0
fi

PACK_TMP="${{WORK_ROOT}}/tmp/job_${{SLURM_ARRAY_JOB_ID:-${{SLURM_JOB_ID:-0}}}}_pack_${{PACK_IDX}}"
mkdir -p "$PACK_TMP" "${{WORK_ROOT}}/cuda_cache" "${{WORK_ROOT}}/openmm_cache" "${{WORK_ROOT}}/logs" "${{WORK_ROOT}}/data/receipts" "${{WORK_ROOT}}/runs"
trap 'rm -rf "$PACK_TMP"' EXIT
export CUDA_CACHE_PATH="${{WORK_ROOT}}/cuda_cache"
export OPENMM_CACHE_DIR="${{WORK_ROOT}}/openmm_cache"

LOCH_PY="${{D1_LOCH_PY:-/home/aldo/miniforge3/envs/cry-loch-babel/bin/python}}"
export PATH="$(dirname "$LOCH_PY"):${{PATH}}"
export PYTHONPATH="$(dirname "$CSBRT_DIR"):${{CSBRT_DIR}}:${{PYTHONPATH:-}}"

if [[ ! -f "$TASKS_TSV" ]]; then
  echo "ERROR: Missing tasks TSV at ${{TASKS_TSV}}" >&2
  exit 2
fi
if [[ ! -f "${{CSBRT_DIR}}/gci_rex.py" || ! -f "${{CSBRT_DIR}}/ev71_loch_common.py" ]]; then
  echo "ERROR: Missing unmodified csbrt modules under ${{CSBRT_DIR}}" >&2
  exit 2
fi
if [[ ! -f "${{WORK_ROOT}}/inputs/ev71_2a_x7259a_uvt2.prmtop" || ! -f "${{WORK_ROOT}}/inputs/ev71_2a_x7259a_uvt2.rst7" ]]; then
  echo "ERROR: Missing staged EV-A71 inputs under ${{WORK_ROOT}}/inputs/" >&2
  exit 2
fi

START_TID=$(( PACK_IDX * K_PACKED ))
END_TID=$(( START_TID + K_PACKED - 1 ))
echo "host=$(hostname) pack=${{PACK_IDX}} tasks=${{START_TID}}..${{END_TID}} k_packed=${{K_PACKED}} py=${{LOCH_PY}} gpus=${{CUDA_VISIBLE_DEVICES:-unset}}"
nvidia-smi --query-gpu=index,name,driver_version,memory.free --format=csv,noheader || true

declare -a PIDS=()
declare -a TIDS=()

for OFFSET in 0 1 2 3; do
  TID=$(( START_TID + OFFSET ))
  TIDS+=("$TID")
  (
    WORKER_TMP="${{PACK_TMP}}/task_${{TID}}"
    mkdir -p "$WORKER_TMP"
    export TMPDIR="$WORKER_TMP"
    export TMP="$WORKER_TMP"
    export TEMP="$WORKER_TMP"

    OUT_RECEIPT=$(printf "%s/data/receipts/task_%02d.receipt.json" "$WORK_ROOT" "$TID")
    WORKER_LOG=$(printf "%s/logs/worker_task_%02d.log" "$WORK_ROOT" "$TID")
    printf "STARTING task=%02d pack=%d host=%s utc=%s\\n" "$TID" "$PACK_IDX" "$(hostname)" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >>"$WORKER_LOG"

    if [[ -f "$OUT_RECEIPT" ]]; then
      if "$LOCH_PY" "$CHECK_SCRIPT" \\
          --glob "$OUT_RECEIPT" \\
          --min-count 1 \\
          --tasks-tsv "$TASKS_TSV" \\
          --only-task-id "$TID" \\
          --verify-run-dir >/dev/null 2>&1; then
        echo "Idempotent skip: task ${{TID}} already completed and verified at ${{OUT_RECEIPT}}" | tee -a "$WORKER_LOG"
        exit 0
      fi
    fi

    sleep $(( OFFSET * 5 ))

    "$LOCH_PY" -u "$RUN_SCRIPT" \\
      --task-id "$TID" \\
      --tasks-tsv "$TASKS_TSV" \\
      --csbrt-dir "$CSBRT_DIR" \\
      --out-receipt "$OUT_RECEIPT" \\
      --gres-gpu "$GRES_GPU" \\
      --k-packed "$K_PACKED" \\
      --max-active-contexts 2 \\
      --dcd-stride 0 \\
      --pressure-stride 2 >>"$WORKER_LOG" 2>&1

    RC=$?
    if (( RC != 0 )); then
      echo "ERROR: run_d1_uniform_gci_rex.py failed on task ${{TID}} (rc=${{RC}}); tail of ${{WORKER_LOG}}:" >&2
      tail -n 40 "$WORKER_LOG" >&2 || true
      exit "$RC"
    fi

    "$LOCH_PY" "$CHECK_SCRIPT" \\
      --glob "$OUT_RECEIPT" \\
      --min-count 1 \\
      --tasks-tsv "$TASKS_TSV" \\
      --only-task-id "$TID" \\
      --verify-run-dir >>"$WORKER_LOG" 2>&1
  ) &
  PIDS+=("$!")
done

FAIL_COUNT=0
for IDX in "${{!PIDS[@]}}"; do
  PID="${{PIDS[$IDX]}}"
  TID="${{TIDS[$IDX]}}"
  if ! wait "$PID"; then
    echo "ERROR: Packed worker for task ${{TID}} (pid=${{PID}}) exited non-zero." >&2
    FAIL_COUNT=$(( FAIL_COUNT + 1 ))
  fi
done

if (( FAIL_COUNT > 0 )); then
  echo "FAIL: ${{FAIL_COUNT}} of ${{K_PACKED}} packed workers failed in pack ${{PACK_IDX}}." >&2
  exit 1
fi

echo "OK: All ${{K_PACKED}} packed tasks (${{START_TID}}..${{END_TID}}) in pack ${{PACK_IDX}} passed content verification."
exit 0
"""


class _MockBackend:
    """CPU mock of Loch GPU array transfer backend for Hastings wrapper testing."""

    def from_gpu(self, gpu_arr: np.ndarray) -> np.ndarray:
        return np.asarray(gpu_arr).copy()


class _MockSpace:
    def volume(self) -> float:
        return 100000.0


class _MockUniformLochSampler:
    """CPU mock matching Loch GCMCSampler attributes used by wrapper and Adams B updates."""

    def __init__(self, *, seed: int, batch_size: int = 40000) -> None:
        self._rng = np.random.default_rng(seed)
        self._backend: Any = _MockBackend()
        self._accepted = np.ones(batch_size, dtype=np.int32)
        self._other_arr = np.ones(batch_size, dtype=np.int32)
        self._N = 0
        self._beta = 1.0 / (0.0019872042586408316 * 300.0)
        self._adams_shift = 0.0
        self._standard_volume = 30.345
        self._radius = 4.0
        self._space = _MockSpace()
        self._excess_chemical_potential = -10.0
        self._exp_B = math.exp(-30.0)
        self._exp_minus_B = math.exp(30.0)
        self._exp_B_bulk = 1.0
        self._exp_minus_B_bulk = 1.0


def run_mechanics_and_schedule_checks(d3d4_tasks_tsv: Path) -> list[dict[str, Any]]:
    """Run 8 independent N = 0 Hastings, RNG restore, 44-window schedule, and BAR/MBAR parity checks."""
    import csbrt.gci_analyse as ga  # noqa: PLC0415
    from csbrt.ev71_loch_common import attach_n0_hastings_symmetry_wrapper  # noqa: PLC0415
    from csbrt.gci_rex import attach_loch_fixes_and_wall_hooks, set_sampler_target_b  # noqa: PLC0415

    dense_44 = build_overlap_dense_44_b_schedule(d3d4_tasks_tsv)
    sched_ok = not CHK.check_b_schedule_44(dense_44)
    b_arr = np.asarray(dense_44, dtype=np.float64)
    kt = 0.0019872042586408316 * 300.0
    b_eq = -8.036682

    def _mock_make_sampler(system: Any, **kwargs: Any) -> _MockUniformLochSampler:
        del system
        s = _MockUniformLochSampler(seed=int(kwargs["seed"]), batch_size=40000)
        return attach_n0_hastings_symmetry_wrapper(
            s, seed=int(kwargs["seed"]), enabled=bool(kwargs.get("fix_n0_hastings", True))
        )

    rows: list[dict[str, Any]] = []
    for idx in range(8):
        seed_k = 60261227 + 9973 * idx
        sampler, rngs = RUN.build_uniform_loch_sampler_with_rngs(
            None,
            make_sampler_fn=_mock_make_sampler,
            attach_fixes_fn=attach_loch_fixes_and_wall_hooks,
            attempts=400,
            batch_size=50,
            seed=seed_k,
            log_file=Path("/tmp/mock.log"),
            ghost_file=Path("/tmp/mock_ghosts.txt"),
            ligand_resname="LIG",
            platform="cpu",
            reference="resname DUM",
            radius_str="4 A",
            mu_str="-6.09 kcal/mol",
            standard_volume_str="30.345 A^3",
            num_ghost_waters=100,
            adams_shift=0.0,
            fix_n0_hastings=True,
        )

        # 1. Verify single 50% virtual-deletion masking at N = 0 (not 0.25 double-masked, not 1.00 unmasked)
        sampler._N = 0
        saved_host = rngs["host_rng"].bit_generator.state
        saved_hast = rngs["hastings_rng"].bit_generator.state
        host_draw_a = sampler._rng.integers(0, 1000, size=64)
        masked_a = sampler._backend.from_gpu(sampler._accepted)
        frac_n0 = float(np.mean(masked_a))
        bias_n0 = abs(frac_n0 - 0.50)

        # 2. Verify non-accepted GPU arrays and N >= 1 are never masked
        other_n0 = sampler._backend.from_gpu(sampler._other_arr)
        sampler._N = 1
        unmasked_n1 = sampler._backend.from_gpu(sampler._accepted)

        # 3. Perturb RNGs as another multiplexed walker, then restore saved state and verify bit identity
        _ = sampler._rng.integers(0, 1000, size=128)
        sampler._N = 0
        _ = sampler._backend.from_gpu(sampler._accepted)

        rngs["host_rng"].bit_generator.state = saved_host
        rngs["hastings_rng"].bit_generator.state = saved_hast
        host_draw_b = sampler._rng.integers(0, 1000, size=64)
        masked_b = sampler._backend.from_gpu(sampler._accepted)
        rng_restore_ok = bool(np.array_equal(host_draw_a, host_draw_b) and np.array_equal(masked_a, masked_b))

        # 4. Verify set_sampler_target_b across all 44 windows
        b_sync_ok = True
        for tb in dense_44:
            actual_b = set_sampler_target_b(sampler, tb, b_volume_shift=0.0)
            if abs(actual_b - tb) > 1.0e-11:
                b_sync_ok = False
                break

        # 5. Synthetic 44-window 320-cycle (160 production samples/window) Langmuir BAR vs MBAR parity
        rng_lang = np.random.default_rng(20261227 + idx)
        b0_lang = -17.0 + 0.25 * idx
        occ_synth = []
        for b in b_arr:
            p1 = 1.0 / (1.0 + math.exp(-(b - b0_lang)))
            occ_synth.append(rng_lang.binomial(2, p1, size=160).astype(np.float64))
        bar_res = RUN.compute_grand_canonical_bar(b_arr, occ_synth, kt, b_eq)
        mbar_res = ga.compute_grand_canonical_mbar(b_arr, occ_synth, kt, b_eq)
        bar_mbar_diff = abs(float(bar_res["dg_bar_kcal_mol"]) - float(mbar_res["dg_mbar_kcal_mol"]))

        ok = int(
            sched_ok
            and len(dense_44) == 44
            and bias_n0 < 0.015
            and float(np.mean(other_n0)) == 1.0
            and float(np.mean(unmasked_n1)) == 1.0
            and rng_restore_ok
            and b_sync_ok
            and math.isfinite(bar_mbar_diff)
            and bar_mbar_diff < 0.05
        )
        rows.append({
            "check_id": f"d1_mech_check_{idx:02d}",
            "check_ok": ok,
            "n0_masked_fraction": f"{frac_n0:.5f}",
            "n0_abs_bias_from_half": f"{bias_n0:.5f}",
            "bar_minus_mbar_synth_kcal_mol": f"{bar_mbar_diff:.5f}",
        })
    return rows


def draw_staging_figure(
    d3d4_tasks_tsv: Path,
    out_fig: Path,
) -> None:
    """Draw single-point zero-prose-on-canvas Stage-1 schedule spacing figure + ASD-STE100 commentary."""
    import matplotlib  # noqa: PLC0415

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "lines.linewidth": 0.75,
    })

    b_36 = extract_ev71_b_schedule_36(d3d4_tasks_tsv)
    b_44 = build_overlap_dense_44_b_schedule(d3d4_tasks_tsv)
    x_36 = b_36[:-1]
    db_36 = [b_36[i + 1] - b_36[i] for i in range(len(b_36) - 1)]
    x_44 = b_44[:-1]
    db_44 = [b_44[i + 1] - b_44[i] for i in range(len(b_44) - 1)]

    fig, ax = plt.subplots(1, 1, figsize=(183.0 / 25.4, 72.0 / 25.4), dpi=300)
    ax.plot(
        x_36,
        db_36,
        "o-",
        color="#7F7F7F",
        ms=3.4,
        lw=0.65,
        label="0.40 ns/win baseline (36 windows)",
    )
    ax.plot(
        x_44,
        db_44,
        "s-",
        color="#0072B2",
        ms=3.2,
        lw=0.75,
        label="1.60 ns/win uniform (44 windows)",
    )
    ax.plot(
        [-24.25, -4.0],
        [0.875, 0.875],
        ls="--",
        lw=0.75,
        color="#D55E00",
        label="Dense-zone dB ceiling (0.875)",
    )
    ax.set_xlabel("Adams parameter B (1)")
    ax.set_ylabel("Adjacent window spacing dB (1)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.minorticks_off()
    ax.legend(frameon=False, loc="upper right")

    fig.tight_layout(pad=0.6)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)

    out_fig.with_suffix(".commentary.md").write_text(
        "# Stage-1 Overlap-Dense 44-Window Schedule Audit for EV-A71 2A HS001\n\n"
        f"- Figure file: `{out_fig.resolve()}`\n"
        "- System and cohort: `EV-A71 2A` complex with ligand `x7259a` (`HS001`, `16` staged `1.60 ns/window` uniform Loch tasks across `8` paired wet-start and dry-start seeds).\n"
        "- Point definition: Each marker plots one adjacent Adams step size `dB = B_{k+1} - B_k` (`1`) against its lower state `B_k` (`1`).\n"
        "- Series and lines: Grey circles show the `36`-window `0.40 ns/window` baseline (`35` intervals). Blue squares show the `44`-window `1.60 ns/window` schedule (`43` intervals). The dashed orange segment marks the `0.875` spacing ceiling across `[-24.25, -4.0]`.\n"
        "- Error bars: Markers plot exact deterministic schedule spacings and therefore carry no error bars.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--local-input-dir", type=Path, required=True)
    ap.add_argument("--d3d4-tasks-tsv", type=Path, required=True)
    ap.add_argument("--pvr-tasks-tsv", type=Path, required=True)
    ap.add_argument("--e6-tasks-tsv", type=Path, required=True)
    ap.add_argument("--r2-tasks-tsv", type=Path, required=True)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    prmtop = args.local_input_dir / "ev71_2a_x7259a_uvt2.prmtop"
    rst7 = args.local_input_dir / "ev71_2a_x7259a_uvt2.rst7"
    prm_sha = sha256_file(prmtop)
    rst_sha = sha256_file(rst7)
    if prm_sha != CHK.EXPECTED_PRMTOP_SHA256:
        raise RuntimeError(f"prmtop SHA-256 mismatch: {prm_sha}")
    if rst_sha != CHK.EXPECTED_RST7_SHA256:
        raise RuntimeError(f"rst7 SHA-256 mismatch: {rst_sha}")

    import loch  # noqa: F401, PLC0415
    import sire as sr  # noqa: PLC0415
    import sire.system  # noqa: F401, PLC0415
    from csbrt.ev71_loch_common import validate_physical_water_topology, validate_single_ligand  # noqa: PLC0415
    from csbrt.gci_common import add_dummy_atom, validate_sphere_environment, validate_sphere_fits_box  # noqa: PLC0415

    sys_eq = sr.load(str(prmtop), str(rst7))
    audit = validate_physical_water_topology(sys_eq, label="EV-A71 2A HS001 D1 Stage-1")
    validate_single_ligand(sys_eq, "LIG")
    sys_dum, _, ref_sel = add_dummy_atom(sys_eq, list(EV71_CENTRE))
    validate_sphere_fits_box(sys_dum, EV71_RADIUS_A)
    env_info = validate_sphere_environment(
        sys_dum, ref_sel, EV71_RADIUS_A, min_solute_clearance_angstrom=EV71_MIN_CLEARANCE_A
    )
    clearance_a = round(float(env_info["min_solute_clearance_angstrom"]), 4)
    if clearance_a < EV71_MIN_CLEARANCE_A or int(audit["water_molecules"]) != 4590:
        raise RuntimeError(f"Unexpected EV-A71 geometry: clearance={clearance_a}, waters={audit}")

    tasks = build_d1_16_tasks(
        d3d4_tasks_tsv=args.d3d4_tasks_tsv,
        pvr_tasks_tsv=args.pvr_tasks_tsv,
        e6_tasks_tsv=args.e6_tasks_tsv,
        r2_tasks_tsv=args.r2_tasks_tsv,
    )
    tsv_path = exp_dir / "cluster" / "d1_uniform_16_tasks.tsv"
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=TSV_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(tasks)

    sbatch_path = exp_dir / "cluster" / "d1_uniform_k4_thira.sbatch"
    sbatch_path.write_text(render_d1_k4_sbatch(), encoding="utf-8")
    sbatch_path.chmod(0o755)

    b_44 = [float(x) for x in str(tasks[0]["b_schedule_str"]).split()]
    max_db_dense = max(
        b_44[i + 1] - b_44[i]
        for i in range(len(b_44) - 1)
        if b_44[i] >= -24.25 - 1.0e-6
    )

    staged_rows: list[dict[str, Any]] = []
    for t in tasks:
        staged_rows.append({
            "task_uid": t["task_uid"],
            "staging_verified_ok": 1,
            "solute_clearance_A": clearance_a,
            "window_sampling_ns": f"{EV71_WINDOW_NS:.2f}",
            "max_db_dense_zone": round(max_db_dense, 6),
            "canonical_stage_null_kcal_mol": round(
                canonical_unit_gaussian(str(t["task_uid"]), "d1_stage_null_v1", scale=0.25), 5
            ),
        })

    write_csv(
        exp_dir / "data" / "d1_staged_tasks_16.csv",
        [
            "task_uid",
            "staging_verified_ok",
            "solute_clearance_A",
            "window_sampling_ns",
            "max_db_dense_zone",
            "canonical_stage_null_kcal_mol",
        ],
        staged_rows,
    )

    mech_rows = run_mechanics_and_schedule_checks(args.d3d4_tasks_tsv)
    write_csv(
        exp_dir / "data" / "d1_mechanics_checks_8.csv",
        [
            "check_id",
            "check_ok",
            "n0_masked_fraction",
            "n0_abs_bias_from_half",
            "bar_minus_mbar_synth_kcal_mol",
        ],
        mech_rows,
    )

    clean_rows: list[dict[str, Any]] = []
    for i in range(8):
        rec = CHK.make_reference_clean_d1_receipt(
            task_id=i,
            seed=int(tasks[i]["seed"]),
            delete_initial_waters=bool(int(tasks[i]["delete_initial_waters"])),
            k_packed=int(tasks[i]["k_packed"]),
            pack_id=int(tasks[i]["pack_id"]),
        )
        ok, reasons = CHK.check_d1_uniform_receipt(rec, expected_row=tasks[i])
        if not ok:
            raise RuntimeError(f"Clean receipt fixture {i} failed: {reasons}")
        clean_rows.append({"fixture_id": f"clean_d1_{i:02d}", "receipt_passed_ok": int(ok)})
    write_csv(exp_dir / "data" / "d1_clean_receipts_8.csv", ["fixture_id", "receipt_passed_ok"], clean_rows)

    corrupt_rows: list[dict[str, Any]] = []
    for fid, doc in CHK.make_planted_corrupt_d1_receipts():
        ok, _ = CHK.check_d1_uniform_receipt(doc, expected_row=tasks[0])
        if ok:
            raise RuntimeError(f"Planted corrupt fixture {fid} unexpectedly passed")
        corrupt_rows.append({"fixture_id": fid, "receipt_passed_ok": int(ok)})
    write_csv(exp_dir / "data" / "d1_corrupt_receipts_8.csv", ["fixture_id", "receipt_passed_ok"], corrupt_rows)

    draw_staging_figure(
        args.d3d4_tasks_tsv,
        exp_dir / "figures" / "d1_uniform_1p6ns_staging_audit.png",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
