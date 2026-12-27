#!/usr/bin/env python3
"""Stage synthetic fail-closed controls and exact known-answer CSVs.

Produces four deterministic 8-row verification datasets under ``data/`` (or
``--out-dir``):
  1. ``planted_hrex_bad_8.csv``     - 8 defective SPO-HREX specs rejected fail-closed
  2. ``clean_hrex_fixtures_8.csv``  - 8 valid SPO-HREX specs accepted
  3. ``cycle_closure_ka_8.csv``     - 8 3-edge cycles round-tripped via %.4f CSV
  4. ``frame_offset_ka_8.csv``      - 8 rigid 2.50 A shifts round-tripped via PDB %8.3f
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import random
from pathlib import Path
from typing import Any

ALLOWED_PDB_STRUCTURES: frozenset[str] = frozenset(
    {"3RLP", "cry1_7dli", "cry2_7v8z", "cry2_7ej9"}
)

MIN_FREE_LEG_PADDING_NM = 1.5
MIN_COMPLEX_LEG_PADDING_NM = 1.0
MIN_BP4_SWAP_RATE = 0.30
MIN_RING_BREAKING_WINDOWS = 15
GPU_HOUR_TOL = 1e-6
CYCLE_CLOSURE_TOL_KCAL = 0.0005
FRAME_OFFSET_TRUE_A = 2.50
FRAME_OFFSET_TOL_A = 0.002
# Two-sided 95% Student-t critical value for df = 7 (n = 8).
T_CRIT_95_DF7 = 2.3646242515927844

BAD_COLUMNS = [
    "fixture_id",
    "defect_class",
    "active_gcmc_masked",
    "free_leg_padding_nm",
    "chg_diff",
    "seed_unique",
    "bp4_swap_rate",
    "structure_id",
    "wall_seconds",
    "gpu_hours",
    "n_lambda_windows",
    "ring_breaking_edge",
    "falsely_accepted",
    "rejected_reason",
]

CLEAN_COLUMNS = [
    "fixture_id",
    "scenario",
    "active_gcmc_masked",
    "free_leg_padding_nm",
    "chg_diff",
    "seed_unique",
    "bp4_swap_rate",
    "structure_id",
    "wall_seconds",
    "gpu_hours",
    "n_lambda_windows",
    "ring_breaking_edge",
    "accepted_ok",
    "status_note",
]

CYCLE_COLUMNS = [
    "cycle_id",
    "g_a_kcal",
    "g_b_kcal",
    "g_c_kcal",
    "ddg_ab_kcal",
    "ddg_bc_kcal",
    "ddg_ca_kcal",
    "cycle_closure_kcal",
    "closure_exact_ok",
]

FRAME_COLUMNS = [
    "frame_id",
    "shift_x_a",
    "shift_y_a",
    "shift_z_a",
    "true_offset_a",
    "recovered_offset_a",
    "abs_recovery_err_a",
    "offset_exact_ok",
]


def _is_real_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _is_strict_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def validate_spo_hrex_spec(spec: dict[str, Any]) -> tuple[bool, str]:
    """Fail-closed validator for interleaved SPO-GCMC / OpenFE HREX task specs.

    Returns ``(True, "ok")`` only when every required constraint passes; any
    missing field, wrong type, non-finite value, or threshold violation returns
    ``(False, <reason>)``.
    """
    if not isinstance(spec, dict):
        return False, "spec_not_dict"

    if spec.get("active_gcmc_masked") is not True:
        return False, "unmasked_active_gcmc"

    free_pad = spec.get("free_leg_padding_nm")
    if not _is_real_number(free_pad) or float(free_pad) < MIN_FREE_LEG_PADDING_NM:
        return False, "insufficient_free_leg_padding_nm"

    complex_pad = spec.get("complex_leg_padding_nm")
    if (
        not _is_real_number(complex_pad)
        or float(complex_pad) < MIN_COMPLEX_LEG_PADDING_NM
    ):
        return False, "insufficient_complex_leg_padding_nm"

    chg_diff = spec.get("chg_diff")
    if not _is_real_number(chg_diff) or float(chg_diff) != 0.0:
        return False, "nonzero_net_charge_change"

    if spec.get("seed_unique") is not True:
        return False, "duplicate_seed"

    run_seed = spec.get("run_seed")
    gcmc_seed = spec.get("gcmc_seed")
    if not _is_strict_int(run_seed) or not _is_strict_int(gcmc_seed):
        return False, "invalid_seed_type"
    if run_seed <= 0 or gcmc_seed <= 0:
        return False, "nonpositive_seed"
    if run_seed == gcmc_seed:
        return False, "duplicate_seed_values"

    swap_rate = spec.get("bp4_swap_rate")
    if (
        not _is_real_number(swap_rate)
        or float(swap_rate) < MIN_BP4_SWAP_RATE
        or float(swap_rate) > 1.0
    ):
        return False, "bp4_swap_rate_below_0p30"

    structure_id = spec.get("structure_id")
    if not isinstance(structure_id, str) or structure_id not in ALLOWED_PDB_STRUCTURES:
        return False, "structure_not_in_pdb_allowlist"

    gres_gpu = spec.get("gres_gpu")
    if not _is_strict_int(gres_gpu) or gres_gpu < 1:
        return False, "invalid_gres_gpu"

    wall_seconds = spec.get("wall_seconds")
    if not _is_real_number(wall_seconds) or float(wall_seconds) <= 0.0:
        return False, "invalid_wall_seconds"

    gpu_hours = spec.get("gpu_hours")
    if not _is_real_number(gpu_hours):
        return False, "invalid_gpu_hours"

    expected_gpu_hours = float(wall_seconds) * float(gres_gpu) / 3600.0
    if abs(float(gpu_hours) - expected_gpu_hours) > GPU_HOUR_TOL:
        return False, "unreconciled_gpu_hours"

    ring_breaking_edge = spec.get("ring_breaking_edge")
    if not _is_strict_int(ring_breaking_edge) or ring_breaking_edge not in (0, 1):
        return False, "invalid_ring_breaking_flag"

    n_lambda_windows = spec.get("n_lambda_windows")
    if not _is_strict_int(n_lambda_windows) or n_lambda_windows < 1:
        return False, "invalid_n_lambda_windows"

    if ring_breaking_edge == 1 and n_lambda_windows < MIN_RING_BREAKING_WINDOWS:
        return False, "ring_breaking_under_15_windows"

    return True, "ok"


def _base_valid_spec(run_seed: int, gcmc_seed: int) -> dict[str, Any]:
    return {
        "active_gcmc_masked": True,
        "free_leg_padding_nm": 1.5,
        "complex_leg_padding_nm": 1.2,
        "chg_diff": 0,
        "seed_unique": True,
        "run_seed": run_seed,
        "gcmc_seed": gcmc_seed,
        "bp4_swap_rate": 0.38,
        "structure_id": "3RLP",
        "gres_gpu": 1,
        "wall_seconds": 14400.0,
        "gpu_hours": 4.0,
        "n_lambda_windows": 11,
        "ring_breaking_edge": 0,
    }


def build_bad_specs() -> list[tuple[str, str, dict[str, Any]]]:
    """Return 8 single-defect negative-control specifications."""
    cases: list[tuple[str, str, dict[str, Any]]] = []

    s1 = _base_valid_spec(301, 401)
    s1["active_gcmc_masked"] = False
    cases.append(("bad_01_unmasked_active_gcmc", "unmasked_active_gcmc", s1))

    s2 = _base_valid_spec(302, 402)
    s2["free_leg_padding_nm"] = 0.0
    cases.append(("bad_02_missing_free_leg_padding", "missing_free_leg_padding", s2))

    s3 = _base_valid_spec(303, 403)
    s3["chg_diff"] = 1
    cases.append(("bad_03_nonzero_net_charge", "nonzero_net_charge", s3))

    s4 = _base_valid_spec(42, 42)
    s4["seed_unique"] = False
    cases.append(("bad_04_duplicate_seed", "duplicate_seed", s4))

    s5 = _base_valid_spec(305, 405)
    s5["bp4_swap_rate"] = 0.22
    cases.append(("bad_05_bp4_swap_below_0p30", "bp4_swap_below_0p30", s5))

    s6 = _base_valid_spec(306, 406)
    s6["structure_id"] = "cry1_an139_phr"
    cases.append(
        ("bad_06_quarantined_non_pdb_structure", "quarantined_non_pdb_structure", s6)
    )

    s7 = _base_valid_spec(307, 407)
    s7["wall_seconds"] = 14400.0
    s7["gpu_hours"] = 240.0
    cases.append(("bad_07_unreconciled_gpu_hours", "unreconciled_gpu_hours", s7))

    s8 = _base_valid_spec(308, 408)
    s8["ring_breaking_edge"] = 1
    s8["n_lambda_windows"] = 11
    cases.append(
        ("bad_08_ring_breaking_under_15_windows", "ring_breaking_under_15_windows", s8)
    )

    return cases


def build_clean_specs() -> list[tuple[str, str, str, dict[str, Any]]]:
    """Return 8 valid positive-control specifications spanning all PDB targets."""
    definitions = [
        (
            "clean_01_hsp90_3rlp_intact_11win",
            "hsp90_3rlp_intact_11win",
            "3RLP",
            1.5,
            0.38,
            14400.0,
            4.0,
            11,
            0,
            101,
            201,
            "Hsp90 3RLP intact core edge, 11 lambda windows, 2.5 ns/win",
        ),
        (
            "clean_02_hsp90_3rlp_ring_break_22win",
            "hsp90_3rlp_ring_break_22win",
            "3RLP",
            1.5,
            0.34,
            14400.0,
            4.0,
            22,
            1,
            102,
            202,
            "Hsp90 3RLP ring-breaking edge, 22 lambda windows, 2.5 ns/win",
        ),
        (
            "clean_03_hsp90_3rlp_w903_labile",
            "hsp90_3rlp_w903_labile",
            "3RLP",
            1.6,
            0.36,
            14400.0,
            4.0,
            11,
            0,
            103,
            203,
            "Hsp90 3RLP labile W903 binding-site edge, masked active GCMC",
        ),
        (
            "clean_04_cry1_7dli_neutral_hub",
            "cry1_7dli_neutral_hub",
            "cry1_7dli",
            1.5,
            0.41,
            14400.0,
            4.0,
            11,
            0,
            104,
            204,
            "CRY1 cry1_7dli neutral star-map hub KL001, zero net charge change",
        ),
        (
            "clean_05_cry1_7dli_neutral_dual_isoform",
            "cry1_7dli_neutral_dual_isoform",
            "cry1_7dli",
            1.55,
            0.39,
            14400.0,
            4.0,
            11,
            0,
            105,
            205,
            "CRY1 cry1_7dli neutral dual-isoform candidate, PDB-only",
        ),
        (
            "clean_06_cry2_7v8z_neutral_hub",
            "cry2_7v8z_neutral_hub",
            "cry2_7v8z",
            1.5,
            0.35,
            14400.0,
            4.0,
            11,
            0,
            106,
            206,
            "CRY2 cry2_7v8z neutral star-map hub SHP656, zero net charge change",
        ),
        (
            "clean_07_cry2_7ej9_neutral_hub",
            "cry2_7ej9_neutral_hub",
            "cry2_7ej9",
            1.5,
            0.37,
            14400.0,
            4.0,
            11,
            0,
            107,
            207,
            "CRY2 cry2_7ej9 neutral star-map hub SHP656, PDB-only",
        ),
        (
            "clean_08_adaptive_5ns_per_win",
            "adaptive_5ns_per_win",
            "3RLP",
            1.5,
            0.42,
            28800.0,
            8.0,
            11,
            0,
            108,
            208,
            "Adaptive 5.0 ns/win schedule, 28800.0 s reconciled to 8.0 GPU-h",
        ),
    ]

    cases: list[tuple[str, str, str, dict[str, Any]]] = []
    seen_seeds: set[int] = set()
    for (
        fixture_id,
        scenario,
        structure_id,
        free_pad,
        swap_rate,
        wall_s,
        gpu_h,
        n_win,
        ring_break,
        run_seed,
        gcmc_seed,
        note,
    ) in definitions:
        assert run_seed not in seen_seeds and gcmc_seed not in seen_seeds
        seen_seeds.add(run_seed)
        seen_seeds.add(gcmc_seed)
        spec = _base_valid_spec(run_seed, gcmc_seed)
        spec.update(
            {
                "structure_id": structure_id,
                "free_leg_padding_nm": free_pad,
                "bp4_swap_rate": swap_rate,
                "wall_seconds": wall_s,
                "gpu_hours": gpu_h,
                "n_lambda_windows": n_win,
                "ring_breaking_edge": ring_break,
            }
        )
        cases.append((fixture_id, scenario, note, spec))
    return cases


def _round_trip_edge_csv(
    ddg_ab: float, ddg_bc: float, ddg_ca: float
) -> tuple[float, float, float]:
    """Serialize 3-edge ΔΔG values via OpenFE-style %.4f CSV and parse back."""
    buf = io.StringIO()
    fields = ["ddg_ab_kcal", "ddg_bc_kcal", "ddg_ca_kcal"]
    writer = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerow(
        {
            "ddg_ab_kcal": f"{ddg_ab:.4f}",
            "ddg_bc_kcal": f"{ddg_bc:.4f}",
            "ddg_ca_kcal": f"{ddg_ca:.4f}",
        }
    )
    buf.seek(0)
    parsed = next(csv.DictReader(buf))
    return (
        float(parsed["ddg_ab_kcal"]),
        float(parsed["ddg_bc_kcal"]),
        float(parsed["ddg_ca_kcal"]),
    )


def _check_nonzero_variance_and_ci(
    values: list[float], target: float, label: str, n_boot: int = 10000
) -> dict[str, float]:
    """Assert non-degenerate rounding variance and 95% t/bootstrap CI coverage."""
    n = len(values)
    assert n == 8, f"{label}: expected 8 values, got {n}"
    assert len({round(v, 12) for v in values}) > 1, (
        f"{label}: all values are identical (zero variance)"
    )
    mean = math.fsum(values) / float(n)
    var = math.fsum((v - mean) ** 2 for v in values) / float(n - 1)
    std = math.sqrt(var)
    assert std > 0.0, f"{label}: sample std must be > 0"
    se = std / math.sqrt(float(n))
    t_lo = mean - T_CRIT_95_DF7 * se
    t_hi = mean + T_CRIT_95_DF7 * se
    assert t_lo < t_hi and t_lo <= target <= t_hi, (
        f"{label}: target {target} outside 95% t-CI [{t_lo}, {t_hi}]"
    )

    rng = random.Random(20261227)
    boot_means = sorted(
        math.fsum(rng.choice(values) for _ in range(n)) / float(n)
        for _ in range(n_boot)
    )
    boot_lo = boot_means[int(0.025 * n_boot)]
    boot_hi = boot_means[int(0.975 * n_boot)]
    assert boot_lo < boot_hi and boot_lo <= target <= boot_hi, (
        f"{label}: target {target} outside 95% bootstrap CI [{boot_lo}, {boot_hi}]"
    )
    return {
        "mean": mean,
        "std": std,
        "se": se,
        "min": min(values),
        "max": max(values),
        "t_lo": t_lo,
        "t_hi": t_hi,
        "boot_lo": boot_lo,
        "boot_hi": boot_hi,
    }


def build_cycle_closure_rows() -> list[dict[str, Any]]:
    """Build 8 synthetic 3-edge cycles round-tripped through %.4f CSV formatting."""
    # Non-terminating rational binding potentials in [-13.1, -5.9] kcal/mol
    # balanced across positive, negative, and zero %.4f rounding residuals.
    potentials = [
        ("cycle_01", -8.0 - 1.0 / 3.0, -9.0 - 2.0 / 3.0, -7.0),
        ("cycle_02", -9.1 - 2.0 / 3.0, -8.3 - 1.0 / 3.0, -7.6),
        ("cycle_03", -10.1 - 1.0 / 7.0, -8.4 - 3.0 / 7.0, -9.2 - 5.0 / 7.0),
        ("cycle_04", -11.2 - 1.0 / 3.0, -10.5 - 2.0 / 3.0, -12.1),
        ("cycle_05", -6.8 - 2.0 / 3.0, -7.4 - 1.0 / 3.0, -5.9),
        ("cycle_06", -9.3 - 1.0 / 6.0, -10.8 - 3.0 / 6.0, -8.4),
        ("cycle_07", -5.7 - 1.0 / 3.0, -6.9 - 2.0 / 3.0, -7.5),
        ("cycle_08", -12.4 - 2.0 / 3.0, -9.9 - 1.0 / 3.0, -10.8),
    ]
    rows: list[dict[str, Any]] = []
    closures: list[float] = []
    for cycle_id, g_a, g_b, g_c in potentials:
        ddg_ab_rt, ddg_bc_rt, ddg_ca_rt = _round_trip_edge_csv(
            g_b - g_a, g_c - g_b, g_a - g_c
        )
        closure = round(ddg_ab_rt + ddg_bc_rt + ddg_ca_rt, 12)
        if closure == 0.0:
            closure = 0.0
        assert abs(closure) <= CYCLE_CLOSURE_TOL_KCAL, (
            f"{cycle_id} closure {closure} exceeds {CYCLE_CLOSURE_TOL_KCAL}"
        )
        closures.append(closure)
        rows.append(
            {
                "cycle_id": cycle_id,
                "g_a_kcal": f"{g_a:.6f}",
                "g_b_kcal": f"{g_b:.6f}",
                "g_c_kcal": f"{g_c:.6f}",
                "ddg_ab_kcal": f"{ddg_ab_rt:.4f}",
                "ddg_bc_kcal": f"{ddg_bc_rt:.4f}",
                "ddg_ca_kcal": f"{ddg_ca_rt:.4f}",
                "cycle_closure_kcal": f"{closure:.6f}",
                "closure_exact_ok": 1,
            }
        )
    assert any(c > 0.0 for c in closures) and any(c < 0.0 for c in closures), (
        f"cycle_closure_ka_8 missing opposing rounding residuals: {closures}"
    )
    _check_nonzero_variance_and_ci(closures, 0.0, "cycle_closure_ka_8")
    return rows


def _scalar_triple(
    a: tuple[float, float, float],
    b: tuple[float, float, float],
    c: tuple[float, float, float],
) -> float:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _centroid(points: list[tuple[float, float, float]]) -> tuple[float, float, float]:
    n = float(len(points))
    return (
        math.fsum(p[0] for p in points) / n,
        math.fsum(p[1] for p in points) / n,
        math.fsum(p[2] for p in points) / n,
    )


def _round_trip_pdb_coords(
    points: list[tuple[float, float, float]],
) -> list[tuple[float, float, float]]:
    """Serialize 3D coordinates through fixed-width PDB %8.3f ATOM lines and parse back."""
    lines: list[str] = []
    for idx, (x, y, z) in enumerate(points, start=1):
        line = (
            f"ATOM  {idx:5d}  C{idx:02d} LIG A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  "
        )
        assert len(line) == 80, f"unexpected PDB line length {len(line)}: {line!r}"
        lines.append(line)
    parsed: list[tuple[float, float, float]] = []
    for line in lines:
        if line.startswith("ATOM  "):
            parsed.append(
                (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            )
    assert len(parsed) == len(points)
    return parsed


def _fibonacci_shifts(n: int, radius: float) -> list[tuple[float, float, float]]:
    """Return ``n`` non-axis-aligned Fibonacci-sphere vectors of exact norm ``radius``."""
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    vectors: list[tuple[float, float, float]] = []
    for i in range(n):
        z = 1.0 - (2.0 * i + 1.0) / float(n)
        r = math.sqrt(1.0 - z * z)
        theta = golden_angle * (i + 0.5)
        sx = radius * r * math.cos(theta)
        sy = radius * r * math.sin(theta)
        sz = radius * z
        norm = math.sqrt(sx * sx + sy * sy + sz * sz)
        assert abs(norm - radius) < 1e-14
        assert abs(sx) > 0.1 and abs(sy) > 0.1 and abs(sz) > 0.1
        vectors.append((sx, sy, sz))
    return vectors


def build_frame_offset_rows() -> list[dict[str, Any]]:
    """Recover 2.50 A rigid shifts round-tripped through fixed-width PDB %8.3f."""
    shifts = _fibonacci_shifts(8, FRAME_OFFSET_TRUE_A)
    # 8-atom non-coplanar base scaffold with non-dyadic coordinates to exercise
    # realistic PDB %8.3f rounding across all axes.
    base_atoms: list[tuple[float, float, float]] = [
        (0.0, 0.0, 0.0),
        (1.4713, 0.1237, 0.2891),
        (0.2419, 1.5183, -0.0742),
        (-0.1187, 0.2671, 1.4937),
        (-1.2814, 0.5179, 0.7613),
        (0.7631, -1.2417, 0.5129),
        (-0.5183, -0.7429, 1.2611),
        (1.0317, 0.9841, -0.7683),
    ]

    rows: list[dict[str, Any]] = []
    recovered_vals: list[float] = []
    for idx, (sx, sy, sz) in enumerate(shifts):
        frame_id = f"frame_{idx + 1:02d}"
        scale = 1.0 + 0.073 * idx
        ox = 0.613 * idx - 1.729
        oy = -0.347 * idx + 1.183
        oz = 0.529 * (idx % 4) - 0.817
        free_cloud = [
            (ox + scale * x, oy + scale * y, oz + scale * z)
            for x, y, z in base_atoms
        ]
        # Verify the first four atoms span a non-zero 3D volume (non-coplanar).
        v1 = tuple(free_cloud[1][k] - free_cloud[0][k] for k in range(3))
        v2 = tuple(free_cloud[2][k] - free_cloud[0][k] for k in range(3))
        v3 = tuple(free_cloud[3][k] - free_cloud[0][k] for k in range(3))
        assert abs(_scalar_triple(v1, v2, v3)) > 1e-6, f"{frame_id} cloud is coplanar"

        bound_cloud = [(x + sx, y + sy, z + sz) for x, y, z in free_cloud]
        free_rt = _round_trip_pdb_coords(free_cloud)
        bound_rt = _round_trip_pdb_coords(bound_cloud)
        c_free = _centroid(free_rt)
        c_bound = _centroid(bound_rt)
        dx = c_bound[0] - c_free[0]
        dy = c_bound[1] - c_free[1]
        dz = c_bound[2] - c_free[2]
        recovered = math.sqrt(dx * dx + dy * dy + dz * dz)
        abs_err = abs(recovered - FRAME_OFFSET_TRUE_A)
        assert abs_err <= FRAME_OFFSET_TOL_A, (
            f"{frame_id} offset recovery error {abs_err} > {FRAME_OFFSET_TOL_A}"
        )
        recovered_vals.append(recovered)
        rows.append(
            {
                "frame_id": frame_id,
                "shift_x_a": f"{sx:.6f}",
                "shift_y_a": f"{sy:.6f}",
                "shift_z_a": f"{sz:.6f}",
                "true_offset_a": f"{FRAME_OFFSET_TRUE_A:.2f}",
                "recovered_offset_a": f"{recovered:.12f}",
                "abs_recovery_err_a": f"{abs_err:.12e}",
                "offset_exact_ok": 1,
            }
        )
    _check_nonzero_variance_and_ci(
        recovered_vals, FRAME_OFFSET_TRUE_A, "frame_offset_ka_8"
    )
    return rows


def _assert_clean_rows(rows: list[dict[str, Any]], columns: list[str], name: str) -> None:
    assert len(rows) == 8, f"{name}: expected 8 rows, got {len(rows)}"
    for r_idx, row in enumerate(rows):
        for col in columns:
            assert col in row, f"{name} row {r_idx}: missing column {col}"
            val = row[col]
            assert val is not None, f"{name} row {r_idx} col {col}: None value"
            s = str(val).strip()
            assert s != "" and s.lower() != "nan", (
                f"{name} row {r_idx} col {col}: empty/NaN value {val!r}"
            )


def _write_csv(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> str:
    _assert_clean_rows(rows, columns, path.name)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage_controls(out_dir: Path) -> dict[str, str]:
    """Generate all four verification CSVs under ``out_dir`` and return sha256s."""
    out_dir.mkdir(parents=True, exist_ok=True)

    bad_rows: list[dict[str, Any]] = []
    for fixture_id, defect_class, spec in build_bad_specs():
        accepted, reason = validate_spo_hrex_spec(spec)
        assert not accepted, f"planted defect {fixture_id} was falsely accepted!"
        bad_rows.append(
            {
                "fixture_id": fixture_id,
                "defect_class": defect_class,
                "active_gcmc_masked": int(spec["active_gcmc_masked"]),
                "free_leg_padding_nm": f"{spec['free_leg_padding_nm']:.2f}",
                "chg_diff": int(spec["chg_diff"]),
                "seed_unique": int(spec["seed_unique"]),
                "bp4_swap_rate": f"{spec['bp4_swap_rate']:.2f}",
                "structure_id": spec["structure_id"],
                "wall_seconds": f"{spec['wall_seconds']:.1f}",
                "gpu_hours": f"{spec['gpu_hours']:.4f}",
                "n_lambda_windows": int(spec["n_lambda_windows"]),
                "ring_breaking_edge": int(spec["ring_breaking_edge"]),
                "falsely_accepted": int(accepted),
                "rejected_reason": reason,
            }
        )

    clean_rows: list[dict[str, Any]] = []
    for fixture_id, scenario, note, spec in build_clean_specs():
        accepted, reason = validate_spo_hrex_spec(spec)
        assert accepted, f"clean fixture {fixture_id} was rejected: {reason}"
        clean_rows.append(
            {
                "fixture_id": fixture_id,
                "scenario": scenario,
                "active_gcmc_masked": int(spec["active_gcmc_masked"]),
                "free_leg_padding_nm": f"{spec['free_leg_padding_nm']:.2f}",
                "chg_diff": int(spec["chg_diff"]),
                "seed_unique": int(spec["seed_unique"]),
                "bp4_swap_rate": f"{spec['bp4_swap_rate']:.2f}",
                "structure_id": spec["structure_id"],
                "wall_seconds": f"{spec['wall_seconds']:.1f}",
                "gpu_hours": f"{spec['gpu_hours']:.4f}",
                "n_lambda_windows": int(spec["n_lambda_windows"]),
                "ring_breaking_edge": int(spec["ring_breaking_edge"]),
                "accepted_ok": int(accepted),
                "status_note": note,
            }
        )

    cycle_rows = build_cycle_closure_rows()
    frame_rows = build_frame_offset_rows()

    digests = {
        "planted_hrex_bad_8.csv": _write_csv(
            out_dir / "planted_hrex_bad_8.csv", BAD_COLUMNS, bad_rows
        ),
        "clean_hrex_fixtures_8.csv": _write_csv(
            out_dir / "clean_hrex_fixtures_8.csv", CLEAN_COLUMNS, clean_rows
        ),
        "cycle_closure_ka_8.csv": _write_csv(
            out_dir / "cycle_closure_ka_8.csv", CYCLE_COLUMNS, cycle_rows
        ),
        "frame_offset_ka_8.csv": _write_csv(
            out_dir / "frame_offset_ka_8.csv", FRAME_COLUMNS, frame_rows
        ),
    }
    return digests


def main() -> int:
    default_out = Path(__file__).resolve().parent.parent / "data"
    parser = argparse.ArgumentParser(
        description="Stage fail-closed HREX/SPO controls and known-answer CSVs."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=default_out,
        help="Output directory for staged CSV files (default: ../data relative to script).",
    )
    args = parser.parse_args()
    digests = stage_controls(args.out_dir.resolve())
    for fname, digest in digests.items():
        print(f"{fname}\t8 rows\tsha256={digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
