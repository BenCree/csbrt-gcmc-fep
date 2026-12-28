#!/usr/bin/env python3
"""Post-leg thermodynamic, MBAR/BAR/TI, HREX, and stationarity instrumentation for 22-window OpenFE legs."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import netCDF4 as nc
import numpy as np

_KB_KCAL_MOL_K = 0.0019872042586408316
_KB_KJ_MOL_K = 0.00831446261815324
_KJ_MOL_NM3_TO_BAR = 16.6053906660
_DALTON_TO_G_ML_NM3 = 0.00166053906660


def detect_equilibration_and_stationarity(series: np.ndarray) -> dict[str, Any]:
    """Compute Chodera t0, statistical inefficiency g, N_eff, and split-half drift for a 1D series."""
    arr = np.asarray(series, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    n = int(arr.size)
    if n == 0:
        return {
            "n_samples": 0,
            "t0_index": 0,
            "statistical_inefficiency_g": 1.0,
            "n_eff": 0.0,
            "mean": None,
            "sd": None,
            "split_half_drift": None,
            "slope_per_sample": None,
        }
    if n < 4:
        half = max(1, n // 2)
        drift = float(np.mean(arr[half:]) - np.mean(arr[:half])) if n >= 2 else 0.0
        return {
            "n_samples": n,
            "t0_index": 0,
            "statistical_inefficiency_g": 1.0,
            "n_eff": float(n),
            "mean": float(np.mean(arr)),
            "sd": float(np.std(arr, ddof=1)) if n >= 2 else 0.0,
            "split_half_drift": drift,
            "slope_per_sample": 0.0,
        }

    from pymbar.timeseries import detect_equilibration  # noqa: PLC0415

    t0, g, neff = detect_equilibration(arr, nskip=max(1, n // 200))
    t0_i = int(t0)
    tail = arr[t0_i:]
    if tail.size < 2:
        tail = arr
        t0_i = 0
    half = max(1, tail.size // 2)
    drift = float(np.mean(tail[half:]) - np.mean(tail[:half]))
    idx = np.arange(tail.size, dtype=np.float64)
    var_t = float(np.var(idx))
    slope = float(np.cov(idx, tail, bias=True)[0, 1] / var_t) if var_t > 0.0 else 0.0
    return {
        "n_samples": n,
        "t0_index": t0_i,
        "statistical_inefficiency_g": float(max(1.0, g)),
        "n_eff": float(max(1.0, neff)),
        "mean": float(np.mean(tail)),
        "sd": float(np.std(tail, ddof=1)) if tail.size >= 2 else 0.0,
        "split_half_drift": drift,
        "slope_per_sample": slope,
    }


def count_hrex_round_trips(states: np.ndarray) -> dict[str, Any]:
    """Count complete end-to-end (0 -> K-1 -> 0 or K-1 -> 0 -> K-1) replica round-trips."""
    arr = np.asarray(states, dtype=np.int64)
    if arr.ndim != 2 or arr.shape[0] < 2 or arr.shape[1] < 2:
        return {"total_round_trips": 0, "mean_round_trips_per_replica": 0.0, "per_replica_round_trips": []}
    n_iter, n_rep = arr.shape
    max_state = int(np.max(arr))
    per_rep: list[int] = []
    for r in range(n_rep):
        traj = arr[:, r]
        trips = 0
        origin: int | None = None
        reached_opp = False
        for s in traj:
            if s == 0 or s == max_state:
                if origin is None:
                    origin = int(s)
                elif s != origin:
                    reached_opp = True
                elif reached_opp:
                    trips += 1
                    reached_opp = False
        per_rep.append(trips)
    return {
        "total_round_trips": int(sum(per_rep)),
        "mean_round_trips_per_replica": float(sum(per_rep) / max(1, n_rep)),
        "per_replica_round_trips": per_rep,
    }


def compute_swap_acceptance(accepted: np.ndarray, proposed: np.ndarray) -> dict[str, Any]:
    """Summarize HREX swap acceptance overall and across adjacent lambda pairs."""
    acc_sum = np.sum(np.asarray(accepted, dtype=np.float64), axis=0)
    prop_sum = np.sum(np.asarray(proposed, dtype=np.float64), axis=0)
    n_states = acc_sum.shape[0]
    adj_rates: list[float] = []
    for k in range(n_states - 1):
        p_pair = float(prop_sum[k, k + 1] + prop_sum[k + 1, k])
        a_pair = float(acc_sum[k, k + 1] + acc_sum[k + 1, k])
        adj_rates.append(a_pair / p_pair if p_pair > 0.0 else 0.0)
    mask = ~np.eye(n_states, dtype=bool)
    tot_prop = float(np.sum(prop_sum[mask]))
    tot_acc = float(np.sum(acc_sum[mask]))
    return {
        "overall_offdiag_swap_acceptance": tot_acc / tot_prop if tot_prop > 0.0 else 0.0,
        "mean_adjacent_swap_acceptance": float(np.mean(adj_rates)) if adj_rates else 0.0,
        "min_adjacent_swap_acceptance": float(np.min(adj_rates)) if adj_rates else 0.0,
        "adjacent_swap_acceptance_rates": adj_rates,
    }


def compute_bar_and_ti_from_energies(
    energies: np.ndarray,
    states: np.ndarray,
    kt_kcal: float,
    t0_iter: int = 0,
    lambda_schedule: np.ndarray | None = None,
    allow_empty_bins: bool = False,
) -> dict[str, Any]:
    """Compute adjacent BAR and soft-core TI (du/dlambda finite differences) from simulation.nc energies."""
    from pymbar.other_estimators import bar as pymbar_bar  # noqa: PLC0415

    e_sub = np.asarray(energies[t0_iter:, :, :], dtype=np.float64)
    s_sub = np.asarray(states[t0_iter:, :], dtype=np.int64)
    n_iter, n_rep, n_states = e_sub.shape
    if lambda_schedule is None:
        lam = np.linspace(0.0, 1.0, n_states, dtype=np.float64)
    else:
        lam = np.asarray(lambda_schedule, dtype=np.float64)

    # Collect per-state samples: list of (n_samples_k, n_states) arrays in kT
    samples_by_state: list[np.ndarray] = []
    for k in range(n_states):
        mask = s_sub == k
        rows = e_sub[mask]
        samples_by_state.append(rows)

    # 1. Adjacent two-state BAR across all (k, k+1) pairs
    bar_pair_df_kt: list[float] = []
    bar_pair_err_kt: list[float] = []
    for k in range(n_states - 1):
        xk = samples_by_state[k]
        xk1 = samples_by_state[k + 1]
        if len(xk) == 0 or len(xk1) == 0:
            if allow_empty_bins:
                return {
                    "dg_bar_kcal_mol": None,
                    "err_bar_kcal_mol": None,
                    "bar_pair_df_kcal_mol": [],
                    "dg_ti_kcal_mol": None,
                    "err_ti_kcal_mol": None,
                    "dg_ti_piecewise_fd_kcal_mol": None,
                    "err_ti_piecewise_fd_kcal_mol": None,
                    "ti_dudl_central_kcal_mol": [],
                    "ti_dudl_piecewise_kcal_mol": [],
                    "lambda_schedule": lam.tolist(),
                }
            raise ValueError(f"Empty sample bin for BAR pair ({k}, {k + 1})")
        w_f = xk[:, k + 1] - xk[:, k]
        w_r = xk1[:, k] - xk1[:, k + 1]
        res_b = pymbar_bar(w_f, w_r, compute_uncertainty=True)
        bar_pair_df_kt.append(float(res_b["Delta_f"]))
        bar_pair_err_kt.append(float(res_b["dDelta_f"]))
    dg_bar_kcal = float(sum(bar_pair_df_kt) * kt_kcal)
    err_bar_kcal = float(math.sqrt(sum(e * e for e in bar_pair_err_kt)) * kt_kcal)

    # 2. Soft-core TI: du/dlambda finite differences at each window integrated across 22 windows
    # Because OpenFE's default lambda functions have a piecewise slope change at lambda = 0.5,
    # evaluate one-sided finite differences inside [0, 0.5) (forward) and (0.5, 1] (backward),
    # plus central differences across all interior windows for comparison.
    dudl_one_sided_kt = np.zeros(n_states, dtype=np.float64)
    dudl_one_sided_err_kt = np.zeros(n_states, dtype=np.float64)
    dudl_central_kt = np.zeros(n_states, dtype=np.float64)
    dudl_central_err_kt = np.zeros(n_states, dtype=np.float64)

    for k in range(n_states):
        xk = samples_by_state[k]
        if len(xk) == 0:
            raise ValueError(f"Empty sample bin for TI window {k}")
        if lam[k] < 0.5:
            if k + 1 < n_states and lam[k + 1] <= 0.5:
                vals = (xk[:, k + 1] - xk[:, k]) / (lam[k + 1] - lam[k])
            elif k > 0:
                vals = (xk[:, k] - xk[:, k - 1]) / (lam[k] - lam[k - 1])
            else:
                vals = (xk[:, 1] - xk[:, 0]) / (lam[1] - lam[0])
        else:
            if k > 0 and lam[k - 1] >= 0.5:
                vals = (xk[:, k] - xk[:, k - 1]) / (lam[k] - lam[k - 1])
            elif k + 1 < n_states:
                vals = (xk[:, k + 1] - xk[:, k]) / (lam[k + 1] - lam[k])
            else:
                vals = (xk[:, -1] - xk[:, -2]) / (lam[-1] - lam[-2])
        dudl_one_sided_kt[k] = float(np.mean(vals))
        dudl_one_sided_err_kt[k] = float(np.std(vals, ddof=1) / math.sqrt(len(vals))) if len(vals) > 1 else 0.0

        if k == 0:
            cvals = (xk[:, 1] - xk[:, 0]) / (lam[1] - lam[0])
        elif k == n_states - 1:
            cvals = (xk[:, -1] - xk[:, -2]) / (lam[-1] - lam[-2])
        else:
            cvals = (xk[:, k + 1] - xk[:, k - 1]) / (lam[k + 1] - lam[k - 1])
        dudl_central_kt[k] = float(np.mean(cvals))
        dudl_central_err_kt[k] = float(np.std(cvals, ddof=1) / math.sqrt(len(cvals))) if len(cvals) > 1 else 0.0

    # Trapezoidal rule across the 22 windows
    weights = np.zeros(n_states, dtype=np.float64)
    for k in range(n_states - 1):
        dl = 0.5 * (lam[k + 1] - lam[k])
        weights[k] += dl
        weights[k + 1] += dl

    dg_ti_trapz_kcal = float(np.dot(weights, dudl_central_kt) * kt_kcal)
    err_ti_trapz_kcal = float(math.sqrt(np.sum((weights * dudl_central_err_kt) ** 2)) * kt_kcal)
    dg_ti_piecewise_kcal = float(np.dot(weights, dudl_one_sided_kt) * kt_kcal)
    err_ti_piecewise_kcal = float(math.sqrt(np.sum((weights * dudl_one_sided_err_kt) ** 2)) * kt_kcal)

    return {
        "dg_bar_kcal_mol": dg_bar_kcal,
        "err_bar_kcal_mol": err_bar_kcal,
        "bar_pair_df_kcal_mol": [float(v * kt_kcal) for v in bar_pair_df_kt],
        "dg_ti_kcal_mol": dg_ti_trapz_kcal,
        "err_ti_kcal_mol": err_ti_trapz_kcal,
        "dg_ti_piecewise_fd_kcal_mol": dg_ti_piecewise_kcal,
        "err_ti_piecewise_fd_kcal_mol": err_ti_piecewise_kcal,
        "ti_dudl_central_kcal_mol": [float(v * kt_kcal) for v in dudl_central_kt],
        "ti_dudl_piecewise_kcal_mol": [float(v * kt_kcal) for v in dudl_one_sided_kt],
        "lambda_schedule": lam.tolist(),
    }


def _load_thermo_csv(csv_path: Path) -> dict[str, np.ndarray]:
    cols: dict[str, list[float]] = {
        "potential_kj_mol": [],
        "temperature_K": [],
        "volume_nm3": [],
        "density_g_ml": [],
        "pressure_bar": [],
    }
    with csv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if row.get("iteration") is not None and int(float(row["iteration"])) == 0:
                continue
            if row.get("state0_potential_kj_mol"):
                cols["potential_kj_mol"].append(float(row["state0_potential_kj_mol"]))
            if row.get("kinetic_temperature_K"):
                cols["temperature_K"].append(float(row["kinetic_temperature_K"]))
            if row.get("box_volume_nm3"):
                cols["volume_nm3"].append(float(row["box_volume_nm3"]))
            if row.get("density_g_ml"):
                cols["density_g_ml"].append(float(row["density_g_ml"]))
            if row.get("virial_pressure_bar"):
                cols["pressure_bar"].append(float(row["virial_pressure_bar"]))
    return {k: np.asarray(v, dtype=np.float64) for k, v in cols.items()}


def _fallback_thermo_from_nc_and_chk(
    nc_ds: nc.Dataset,
    chk_path: Path | None,
    hybrid_xml_path: Path | None,
    energies: np.ndarray,
    states: np.ndarray,
    kt_kj: float,
    target_p_bar: float,
) -> dict[str, np.ndarray]:
    """Extract fallback E/V/density from simulation.nc + checkpoint.chk + hybrid_system.xml.bz2."""
    # Potential energy from simulation.nc diagonal reduced potentials (assuming PV small or subtracting mean PV)
    diag_u = np.array(
        [[energies[t, r, states[t, r]] for r in range(states.shape[1])] for t in range(states.shape[0])],
        dtype=np.float64,
    )
    vols = np.array([], dtype=np.float64)
    dens = np.array([], dtype=np.float64)
    temps = np.array([], dtype=np.float64)
    if chk_path is not None and chk_path.is_file() and hybrid_xml_path is not None and hybrid_xml_path.is_file():
        import bz2
        import openmm
        from openmm import unit as omm_unit

        xml_str = bz2.decompress(hybrid_xml_path.read_bytes()).decode("utf-8")
        sys_obj = openmm.XmlSerializer.deserialize(xml_str)
        masses = np.array(
            [sys_obj.getParticleMass(i).value_in_unit(omm_unit.dalton) for i in range(sys_obj.getNumParticles())],
            dtype=np.float64,
        )
        total_mass_da = float(masses.sum())
        n_dof = max(1, 3 * sys_obj.getNumParticles() - sys_obj.getNumConstraints() - 3)
        with nc.Dataset(str(chk_path), "r") as cds:
            if "box_vectors" in cds.variables:
                bv = np.asarray(cds.variables["box_vectors"][:, 0, :, :], dtype=np.float64)
                vols = np.abs(np.einsum("ni,ni->n", bv[:, 0, :], np.cross(bv[:, 1, :], bv[:, 2, :])))
                dens = total_mass_da * _DALTON_TO_G_ML_NM3 / vols
            if "velocities" in cds.variables:
                vels = np.asarray(cds.variables["velocities"][:, 0, :, :], dtype=np.float64)
                ke = 0.5 * np.sum(masses[None, :, None] * (vels ** 2), axis=(1, 2))
                temps = 2.0 * ke / (float(n_dof) * _KB_KJ_MOL_K)
    mean_pv = float(target_p_bar * np.mean(vols) / _KJ_MOL_NM3_TO_BAR) if len(vols) > 0 else 0.0
    pot_kj = diag_u[:, 0] * kt_kj - mean_pv
    return {
        "potential_kj_mol": pot_kj,
        "temperature_K": temps,
        "volume_nm3": vols,
        "density_g_ml": dens,
        "pressure_bar": np.array([], dtype=np.float64),
    }


def analyse_leg(
    leg_dir: Path,
    *,
    temperature_k: float = 298.15,
    pressure_bar: float = 1.0,
    smoke: bool = False,
) -> dict[str, Any]:
    """Analyse one completed OpenFE leg directory from simulation.nc + hybrid_system.xml.bz2 + checkpoint.chk."""
    leg_dir = leg_dir.resolve()
    result_json = json.loads((leg_dir / "result.json").read_text(encoding="utf-8"))
    dag_json = json.loads((leg_dir / "dag_result.json").read_text(encoding="utf-8"))

    nc_files = sorted((leg_dir / "shared").rglob("simulation.nc"))
    if not nc_files:
        raise FileNotFoundError(f"simulation.nc not found under {leg_dir / 'shared'}")
    nc_path = nc_files[0]
    chk_files = sorted((leg_dir / "shared").rglob("checkpoint.chk"))
    chk_path = chk_files[0] if chk_files else None
    xml_files = sorted((leg_dir / "shared").rglob("hybrid_system.xml.bz2"))
    xml_path = xml_files[0] if xml_files else None

    kt_kcal = _KB_KCAL_MOL_K * float(temperature_k)
    kt_kj = _KB_KJ_MOL_K * float(temperature_k)

    with nc.Dataset(str(nc_path), "r") as ds:
        last_iter = int(ds.variables["last_iteration"][0])
        n_iters = last_iter + 1
        energies = np.asarray(ds.variables["energies"][:n_iters, :, :], dtype=np.float64)
        states = np.asarray(ds.variables["states"][:n_iters, :], dtype=np.int64)
        accepted = np.asarray(ds.variables["accepted"][:n_iters, :, :], dtype=np.int64)
        proposed = np.asarray(ds.variables["proposed"][:n_iters, :, :], dtype=np.int64)

        eq_iters_raw = result_json.get("equilibration_iterations")
        if isinstance(eq_iters_raw, (list, tuple)):
            eq_iters_raw = eq_iters_raw[0] if eq_iters_raw else None
        t0_iter = int(round(float(eq_iters_raw))) if eq_iters_raw is not None else max(0, n_iters // 5)
        t0_iter = min(max(0, t0_iter), max(0, n_iters - 2))

        bar_ti = compute_bar_and_ti_from_energies(energies, states, kt_kcal, t0_iter=t0_iter, allow_empty_bins=smoke)
        swaps = compute_swap_acceptance(accepted[1:] if n_iters > 1 else accepted, proposed[1:] if n_iters > 1 else proposed)
        trips = count_hrex_round_trips(states[t0_iter:])

        thermo_csv = leg_dir / "thermo_state_timeseries.csv"
        if thermo_csv.is_file():
            t_series = _load_thermo_csv(thermo_csv)
            thermo_source = str(thermo_csv)
        else:
            t_series = _fallback_thermo_from_nc_and_chk(
                ds, chk_path, xml_path, energies, states, kt_kj, float(pressure_bar)
            )
            thermo_source = f"{nc_path} + {chk_path}"

    # Extract forward/reverse convergence from dag_result.json if recorded by OpenFE
    fwd_rev: dict[str, Any] = {}
    if isinstance(dag_json, dict):
        pu_list = dag_json.get("protocol_unit_results", [])
    elif isinstance(dag_json, list):
        # gufe keyed JSON list: [[key, dict], ...]
        pu_list = [item[1] for item in dag_json if isinstance(item, list) and len(item) == 2 and isinstance(item[1], dict)]
    else:
        pu_list = []
    for pu_res in pu_list:
        outputs = pu_res.get("outputs") or {}
        if isinstance(outputs, dict) and outputs.get("forward_and_reverse_energies"):
            fwd_rev = outputs["forward_and_reverse_energies"]
            break

    thermo_stats = {
        name: detect_equilibration_and_stationarity(arr)
        for name, arr in t_series.items()
    }

    payload = {
        "status": "completed",
        "leg_dir": str(leg_dir),
        "simulation_nc": str(nc_path),
        "checkpoint_chk": str(chk_path) if chk_path else None,
        "hybrid_system_xml": str(xml_path) if xml_path else None,
        "thermo_source": thermo_source,
        "n_iterations_total": n_iters,
        "t0_iteration": t0_iter,
        "dg_mbar_kcal_mol": float(result_json["unit_estimate_kcal_mol"]),
        "err_mbar_kcal_mol": float(result_json["unit_estimate_error_kcal_mol"]),
        "min_adjacent_overlap": result_json.get("min_adjacent_overlap"),
        **bar_ti,
        "hrex_swap_stats": swaps,
        "hrex_round_trips": trips,
        "forward_and_reverse_energies": fwd_rev,
        "thermodynamics": thermo_stats,
        "target_temperature_K": float(temperature_k),
        "target_pressure_bar": float(pressure_bar),
    }
    out_path = leg_dir / "leg_diagnostics.json"
    tmp = out_path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    tmp.replace(out_path)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--leg-dir", type=Path, required=True)
    ap.add_argument("--temperature-k", type=float, default=298.15)
    ap.add_argument("--pressure-bar", type=float, default=1.0)
    args = ap.parse_args(argv)
    res = analyse_leg(args.leg_dir, temperature_k=args.temperature_k, pressure_bar=args.pressure_bar)
    print(
        f"LEG_DIAGNOSTICS={args.leg_dir / 'leg_diagnostics.json'} "
        f"mbar={res['dg_mbar_kcal_mol']:.4f} bar={res['dg_bar_kcal_mol']:.4f} ti={res['dg_ti_kcal_mol']:.4f}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
