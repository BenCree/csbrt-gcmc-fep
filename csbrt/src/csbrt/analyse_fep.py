#!/usr/bin/env python3
"""Analyse bound and free OpenFE FEP legs and report the relative binding free energy."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from pipeline_utils import read_json, validate_recorded_outputs, write_json_atomic


def options(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound-output", type=Path, required=True)
    parser.add_argument("--free-output", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--edge-id", required=True)
    return parser.parse_args(argv)


def adjacent_overlaps(matrix: Any) -> list[float]:
    array = np.asarray(matrix, dtype=float)
    if array.ndim != 2 or array.shape[0] != array.shape[1] or array.shape[0] < 2:
        return []
    return [
        float(min(array[index, index + 1], array[index + 1, index]))
        for index in range(array.shape[0] - 1)
    ]


def _extract_overlap_matrix(result_payload: dict[str, Any]) -> list[list[float]] | None:
    matrices = result_payload.get("overlap_matrices")
    if isinstance(matrices, list) and matrices:
        first = matrices[0]
        if isinstance(first, dict) and "matrix" in first:
            return first["matrix"]
        if isinstance(first, list):
            return first
    single = result_payload.get("overlap_matrix")
    if isinstance(single, list):
        return single
    return None


def main(argv: list[str] | None = None) -> None:
    opt = options(argv)
    bound = opt.bound_output.resolve()
    free = opt.free_output.resolve()
    validate_recorded_outputs(bound / "fep_leg.complete.json")
    validate_recorded_outputs(free / "fep_leg.complete.json")

    bound_res = read_json(bound / "result.json")
    free_res = read_json(free / "result.json")

    dg_bound = float(bound_res["unit_estimate_kcal_mol"])
    dg_free = float(free_res["unit_estimate_kcal_mol"])
    err_bound = float(bound_res["unit_estimate_error_kcal_mol"])
    err_free = float(free_res["unit_estimate_error_kcal_mol"])
    if not all(math.isfinite(val) for val in (dg_bound, dg_free, err_bound, err_free)):
        raise ValueError("Non-finite bound or free leg free-energy estimate")

    ddg = dg_bound - dg_free
    ddg_err = math.hypot(err_bound, err_free)

    bound_ov = _extract_overlap_matrix(bound_res)
    free_ov = _extract_overlap_matrix(free_res)
    bound_adj = adjacent_overlaps(bound_ov) if bound_ov is not None else []
    free_adj = adjacent_overlaps(free_ov) if free_ov is not None else []
    bound_min = (
        min(bound_adj)
        if bound_adj
        else bound_res.get("min_adjacent_overlap")
    )
    free_min = (
        min(free_adj)
        if free_adj
        else free_res.get("min_adjacent_overlap")
    )

    payload = {
        "status": "completed",
        "edge_id": opt.edge_id,
        "definition": "delta_delta_g_binding = delta_g_bound - delta_g_free",
        "relative_binding_free_energy": [
            f"{ddg:.6f} kcal/mol",
            f"{ddg_err:.6f} kcal/mol",
        ],
        "ddg_kcal_mol": ddg,
        "ddg_uncertainty_kcal_mol": ddg_err,
        "bound_dg_kcal_mol": dg_bound,
        "bound_uncertainty_kcal_mol": err_bound,
        "free_dg_kcal_mol": dg_free,
        "free_uncertainty_kcal_mol": err_free,
        "bound_overlap_matrix": bound_ov,
        "free_overlap_matrix": free_ov,
        "bound_adjacent_overlap_minimum": bound_min,
        "free_adjacent_overlap_minimum": free_min,
        "bound_replica_exchange_statistics": bound_res.get("replica_exchange_statistics"),
        "free_replica_exchange_statistics": free_res.get("replica_exchange_statistics"),
        "bound_output": str(bound),
        "free_output": str(free),
    }
    output = opt.output.resolve()
    write_json_atomic(output, payload)
    print(json.dumps(payload, indent=2), flush=True)
    print(f"FEP_ANALYSIS={output}", flush=True)


if __name__ == "__main__":
    main()
