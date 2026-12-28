"""Two-sided pytest suite for ev71_hs001_1p6ns_uniform_gci (`ACT32` / `PLAN-D1-HS001`)."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path
import random
import sys
import tomllib
from typing import Any

os.environ.setdefault("PYMBAR_DISABLE_JAX", "1")

import numpy as np
import pytest


EXP_DIR = Path(__file__).resolve().parents[1]
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
for _p in (str(EXP_DIR / "scripts"), str(EXP_DIR / "cluster"), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import check_d1_uniform_gci as CHK  # noqa: E402
import run_d1_uniform_gci_rex as RUN  # noqa: E402
import stage_d1_uniform_gci as STG  # noqa: E402


D3D4_TSV = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/"
    "paired_bidirectional_hysteresis_d3d4/cluster/d3d4_hysteresis_32_tasks.tsv"
)
PVR_TSV = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/"
    "permeable_vs_restrained_water_network/cluster/perm_vs_rest_96_tasks.tsv"
)
E6_TSV = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/"
    "ev71_spo_bidirectional_hysteresis_closure/cluster/e6_spo_16_tasks.tsv"
)
R2_TSV = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/"
    "ev71_spo_hysteresis_240cyc_44win_closure/cluster/r2_spo_16_tasks.tsv"
)


def test_csbrt_source_has_zero_diff() -> None:
    """CRITICAL ISOLATION: byte-identical csbrt/src/csbrt/*.py modules."""
    expected_sha256 = {
        "gci_rex.py": "05f0ecdb8b794e0c6bb6028dc7d5e7f0ae47dc615ebfdf3008ee5e2fffb67a9a",
        "cavity_dipole_loch.py": "00c587c07195653ae49b5a5975f4ad91f5ee368b93812638a52bd00b2c11e612",
        "spo_screened_voxel.py": "a1bda32f4e22da6e92c197f4fb4e7a6e8618cea55f570e9b32be4edd1d1066ba",
    }
    csbrt_dir = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
    for fname, exp_sha in expected_sha256.items():
        assert STG.sha256_file(csbrt_dir / fname) == exp_sha, f"Modified {fname}"


def test_16_task_manifest_320cyc_1p6ns_44win_and_disjoint_seeds() -> None:
    """All 16 tasks match 44-window overlap-dense EV-A71 schedule, 320 cycles (1.60 ns/window), K = 4, and disjoint seeds."""
    tasks = STG.build_d1_16_tasks(
        d3d4_tasks_tsv=D3D4_TSV,
        pvr_tasks_tsv=PVR_TSV,
        e6_tasks_tsv=E6_TSV,
        r2_tasks_tsv=R2_TSV,
    )
    assert len(tasks) == 16
    assert sum(1 for t in tasks if int(t["delete_initial_waters"]) == 0) == 8
    assert sum(1 for t in tasks if int(t["delete_initial_waters"]) == 1) == 8

    seeds = {int(t["seed"]) for t in tasks}
    assert len(seeds) == 16
    for p in (D3D4_TSV, PVR_TSV, E6_TSV, R2_TSV):
        with p.open(newline="", encoding="utf-8") as fh:
            other_seeds = {int(r["seed"]) for r in csv.DictReader(fh, delimiter="\t")}
        assert seeds.isdisjoint(other_seeds), f"Seed collision with {p}"

    b_36 = STG.extract_ev71_b_schedule_36(D3D4_TSV)
    b_44 = STG.build_overlap_dense_44_b_schedule(D3D4_TSV)
    assert len(b_44) == 44
    assert b_44[0] == -30.0 and b_44[-1] == -4.0
    assert set(b_36).issubset(set(b_44))
    dense_gaps = [b_44[i + 1] - b_44[i] for i in range(len(b_44) - 1) if b_44[i] >= -24.25 - 1e-6]
    assert max(dense_gaps) <= 0.875 + 1e-9

    assert [int(t["pack_id"]) for t in tasks] == [0] * 4 + [1] * 4 + [2] * 4 + [3] * 4
    for t in tasks:
        assert int(t["k_packed"]) == 4
        assert int(t["cycles"]) == 320
        assert int(t["attempts"]) == 400
        assert int(t["md_steps"]) == 2500
        assert int(t["swaps_per_cycle"]) == 88
        assert math.isclose(float(t["window_sampling_ns"]), 1.60, abs_tol=1e-6)
        assert t["proposal_mode"] == "uniform"
        assert int(t["fix_n0_hastings"]) == 1
        assert t["remote_prmtop"] == "/work/ben/ev71_hs001_1p6ns_uniform_gci/inputs/ev71_2a_x7259a_uvt2.prmtop"
        assert t["remote_rst7"] == "/work/ben/ev71_hs001_1p6ns_uniform_gci/inputs/ev71_2a_x7259a_uvt2.rst7"
        assert [float(x) for x in t["b_schedule_str"].split()] == b_44


def test_uniform_sampler_n0_hastings_single_mask_and_rng_state_restore() -> None:
    """Uniform Loch wrapper masks 50% (not 25% or 100%) at N = 0 and restores (host_rng, hastings_rng) bit-for-bit."""
    from csbrt.ev71_loch_common import attach_n0_hastings_symmetry_wrapper  # noqa: PLC0415
    from csbrt.gci_rex import attach_loch_fixes_and_wall_hooks, set_sampler_target_b  # noqa: PLC0415

    def _mock_make_sampler(system: Any, **kwargs: Any) -> STG._MockUniformLochSampler:
        del system
        s = STG._MockUniformLochSampler(seed=int(kwargs["seed"]), batch_size=50000)
        return attach_n0_hastings_symmetry_wrapper(
            s, seed=int(kwargs["seed"]), enabled=bool(kwargs.get("fix_n0_hastings", True))
        )

    sampler, rngs = RUN.build_uniform_loch_sampler_with_rngs(
        None,
        make_sampler_fn=_mock_make_sampler,
        attach_fixes_fn=attach_loch_fixes_and_wall_hooks,
        attempts=400,
        batch_size=50,
        seed=60261227,
        log_file=Path("/tmp/test_d1.log"),
        ghost_file=Path("/tmp/test_d1_ghosts.txt"),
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
    assert not hasattr(sampler, "_proposal_rng")
    assert sampler._rng is rngs["host_rng"]

    # At N = 0, accepted trials must be masked by 50% (~0.50), never double-masked (0.25) or unmasked (1.00)
    sampler._N = 0
    s_host = rngs["host_rng"].bit_generator.state
    s_hast = rngs["hastings_rng"].bit_generator.state
    h_a = sampler._rng.integers(0, 100, size=100)
    m_a = sampler._backend.from_gpu(sampler._accepted)
    frac_0 = float(np.mean(m_a))
    assert 0.49 < frac_0 < 0.51

    # At N = 1, 100% of accepted trials pass unmasked
    sampler._N = 1
    assert float(np.mean(sampler._backend.from_gpu(sampler._accepted))) == 1.0

    # Advance RNGs on another walker, restore states, and confirm exact bit identity
    _ = sampler._rng.integers(0, 100, size=200)
    sampler._N = 0
    _ = sampler._backend.from_gpu(sampler._accepted)
    rngs["host_rng"].bit_generator.state = s_host
    rngs["hastings_rng"].bit_generator.state = s_hast
    assert np.array_equal(h_a, sampler._rng.integers(0, 100, size=100))
    assert np.array_equal(m_a, sampler._backend.from_gpu(sampler._accepted))

    # Disabled fix_n0_hastings leaves N = 0 unmasked
    sampler_off, _ = RUN.build_uniform_loch_sampler_with_rngs(
        None,
        make_sampler_fn=_mock_make_sampler,
        attach_fixes_fn=attach_loch_fixes_and_wall_hooks,
        attempts=400,
        batch_size=50,
        seed=60261227,
        log_file=Path("/tmp/test_d1_off.log"),
        ghost_file=Path("/tmp/test_d1_off_ghosts.txt"),
        ligand_resname="LIG",
        platform="cpu",
        reference="resname DUM",
        radius_str="4 A",
        mu_str="-6.09 kcal/mol",
        standard_volume_str="30.345 A^3",
        num_ghost_waters=100,
        adams_shift=0.0,
        fix_n0_hastings=False,
    )
    sampler_off._N = 0
    assert float(np.mean(sampler_off._backend.from_gpu(sampler_off._accepted))) == 1.0

    # Verify set_sampler_target_b updates Adams B cleanly
    actual = set_sampler_target_b(sampler, -8.35, b_volume_shift=0.0)
    assert math.isclose(actual, -8.35, abs_tol=1e-12)
    assert math.isclose(math.log(sampler._exp_B), -8.35, abs_tol=1e-12)

    mech_rows = STG.run_mechanics_and_schedule_checks(D3D4_TSV)
    assert len(mech_rows) == 8
    assert all(int(r["check_ok"]) == 1 for r in mech_rows)


def test_bar_vs_mbar_and_gcti_on_44win_320cyc_synthetic_langmuir() -> None:
    """Adjacent two-state BAR, 1D GC-MBAR, and GC-TI agree (< 0.05 kcal/mol BAR-MBAR) on 44-window 320-cycle Langmuir data."""
    import csbrt.gci_analyse as ga  # noqa: PLC0415

    b_arr = np.asarray(CHK.DENSE_B_44, dtype=np.float64)
    kt = 0.0019872042586408316 * 300.0
    b_eq = -8.036682
    b0 = -16.5
    rng = np.random.default_rng(20261227)
    occ_by_state = []
    for b in b_arr:
        p = 1.0 / (1.0 + math.exp(-(b - b0)))
        occ_by_state.append(rng.binomial(2, p, size=160).astype(np.float64))

    bar_res = RUN.compute_grand_canonical_bar(b_arr, occ_by_state, kt, b_eq)
    mbar_res = ga.compute_grand_canonical_mbar(b_arr, occ_by_state, kt, b_eq)
    means = ga.isotonic_non_decreasing(np.asarray([np.mean(x) for x in occ_by_state]))
    ti_res = ga.compute_grand_potential_dg(b_arr, means, kt, b_eq)
    exact_dg = -2.0 * kt * math.log((1.0 + math.exp(b_eq - b0)) / (1.0 + math.exp(b_arr[0] - b0)))

    assert abs(float(bar_res["dg_bar_kcal_mol"]) - float(mbar_res["dg_mbar_kcal_mol"])) < 0.05
    assert abs(float(bar_res["dg_bar_kcal_mol"]) - exact_dg) < 0.15
    assert abs(float(ti_res["dg_grand_kcal_mol"]) - exact_dg) < 0.15
    assert float(bar_res["dg_bar_se_kcal_mol"]) > 0.0


def test_molecule_virial_pressure_and_dof_temp_on_tip3p_box() -> None:
    """MoleculeVirialHelper restores coordinates bit-identically and yields finite density and pressure on CPU Reference."""
    import openmm  # noqa: PLC0415
    from openmm import Vec3, unit  # noqa: PLC0415

    sys_mm = openmm.System()
    box_l = 1.243
    sys_mm.setDefaultPeriodicBoxVectors(
        Vec3(box_l, 0, 0) * unit.nanometer,
        Vec3(0, box_l, 0) * unit.nanometer,
        Vec3(0, 0, box_l) * unit.nanometer,
    )
    nb = openmm.NonbondedForce()
    nb.setNonbondedMethod(openmm.NonbondedForce.PME)
    nb.setCutoffDistance(0.55 * unit.nanometer)
    sys_mm.addForce(nb)
    sys_mm.addForce(openmm.CMMotionRemover(1))

    positions = []
    water_oxy = []
    for ix in range(4):
        for iy in range(4):
            for iz in range(4):
                base = np.array([ix * 0.30, iy * 0.30, iz * 0.30]) + 0.05
                o_idx = sys_mm.addParticle(15.9994 * unit.dalton)
                h1_idx = sys_mm.addParticle(1.008 * unit.dalton)
                h2_idx = sys_mm.addParticle(1.008 * unit.dalton)
                water_oxy.append(o_idx)
                sys_mm.addConstraint(o_idx, h1_idx, 0.09572 * unit.nanometer)
                sys_mm.addConstraint(o_idx, h2_idx, 0.09572 * unit.nanometer)
                sys_mm.addConstraint(h1_idx, h2_idx, 0.15139 * unit.nanometer)
                nb.addParticle(-0.834, 0.315075, 0.636386)
                nb.addParticle(0.417, 1.0, 0.0)
                nb.addParticle(0.417, 1.0, 0.0)
                nb.addException(o_idx, h1_idx, 0.0, 1.0, 0.0)
                nb.addException(o_idx, h2_idx, 0.0, 1.0, 0.0)
                nb.addException(h1_idx, h2_idx, 0.0, 1.0, 0.0)
                positions.append(base)
                positions.append(base + np.array([0.09572, 0.0, 0.0]))
                positions.append(base + np.array([-0.02400, 0.09266, 0.0]))

    integ = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picosecond
    )
    integ.setRandomNumberSeed(12345)
    platform = openmm.Platform.getPlatformByName("Reference")
    ctx = openmm.Context(sys_mm, integ, platform)
    ctx.setPositions(np.array(positions) * unit.nanometer)
    openmm.LocalEnergyMinimizer.minimize(ctx, 10.0, 50)
    ctx.setVelocitiesToTemperature(300.0 * unit.kelvin, 12345)
    integ.step(50)

    water_oxy_arr = np.array(water_oxy, dtype=np.int64)
    n_dof, tot_mass, wat_mass = RUN.compute_system_dof_and_masses(sys_mm, water_oxy_arr)
    assert n_dof == 64 * 6 - 3
    assert math.isclose(wat_mass, 18.0154, rel_tol=1e-3)

    helper = RUN.MoleculeVirialHelper(
        ctx,
        water_oxy_arr=water_oxy_arr,
        total_mass_amu=tot_mass,
        water_mol_mass_amu=wat_mass,
    )
    st = ctx.getState(getPositions=True, getEnergy=True)
    pos_before = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    box_before = np.asarray(
        st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64
    )
    kin_kj = float(st.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole))
    temp_k = (2.0 * kin_kj) / (float(n_dof) * RUN.R_KJ_PER_MOL_K)
    assert 150.0 < temp_k < 450.0

    wstate = np.ones(64, dtype=np.int32)
    out = helper.sample(
        ctx,
        pos_nm=pos_before,
        box_nm=box_before,
        kinetic_temp_K=temp_k,
        water_state=wstate,
        compute_pressure=True,
    )
    assert 0.90 < out["density_g_cm3"] < 1.10
    assert math.isfinite(out["pressure_bar"])

    st_after = ctx.getState(getPositions=True)
    pos_after = np.asarray(
        st_after.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64
    )
    box_after = np.asarray(
        st_after.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64
    )
    assert np.allclose(pos_after, pos_before, atol=1e-12)
    assert np.allclose(box_after, box_before, atol=1e-12)


def test_receipt_checker_8_clean_and_8_corrupt_plus_host_and_kpacked() -> None:
    """Receipt checker accepts 8/8 clean 44-win 320-cyc uniform receipts and refuses 8/8 planted corrupt receipts."""
    tasks = STG.build_d1_16_tasks(
        d3d4_tasks_tsv=D3D4_TSV,
        pvr_tasks_tsv=PVR_TSV,
        e6_tasks_tsv=E6_TSV,
        r2_tasks_tsv=R2_TSV,
    )
    seen: set[int] = set()
    for i in range(8):
        rec = CHK.make_reference_clean_d1_receipt(
            task_id=i,
            seed=int(tasks[i]["seed"]),
            delete_initial_waters=bool(int(tasks[i]["delete_initial_waters"])),
            k_packed=int(tasks[i]["k_packed"]),
            pack_id=int(tasks[i]["pack_id"]),
        )
        ok, reasons = CHK.check_d1_uniform_receipt(rec, seen_seeds=seen, expected_row=tasks[i])
        assert ok, reasons

    # Duplicate seed refused
    dup = CHK.make_reference_clean_d1_receipt(task_id=0, seed=int(tasks[0]["seed"]))
    ok_dup, r_dup = CHK.check_d1_uniform_receipt(dup, seen_seeds=seen)
    assert not ok_dup and any("duplicate_seed" in r for r in r_dup)

    # Forbidden g0/g1 host refused
    bad_host = CHK.make_reference_clean_d1_receipt(
        task_id=0, seed=int(tasks[0]["seed"]), hostname="g0.thira.r-ccs27.riken.jp"
    )
    ok_g0, r_g0 = CHK.check_d1_uniform_receipt(bad_host, expected_row=tasks[0])
    assert not ok_g0 and "forbidden_host_g0" in r_g0

    # Wrong k_packed refused
    bad_k = CHK.make_reference_clean_d1_receipt(task_id=0, seed=int(tasks[0]["seed"]), k_packed=8)
    ok_k, r_k = CHK.check_d1_uniform_receipt(bad_k, expected_row=tasks[0])
    assert not ok_k and "wrong_k_packed_8" in r_k

    # Exact 8 named planted corrupt fixtures refused (0/8 pass)
    corrupt_list = CHK.make_planted_corrupt_d1_receipts()
    expected_ids = [
        "corrupt_prmtop_sha",
        "corrupt_spo_mode_instead_of_uniform",
        "corrupt_n0_hastings_off",
        "corrupt_240cyc_instead_of_320",
        "corrupt_nan_dg_mbar",
        "corrupt_disconnected_swap",
        "corrupt_unphysical_temp",
        "corrupt_guard8_gpuh",
    ]
    assert [fid for fid, _ in corrupt_list] == expected_ids
    for fid, bad in corrupt_list:
        ok_bad, _ = CHK.check_d1_uniform_receipt(bad, expected_row=tasks[0])
        assert not ok_bad, f"Planted defect {fid} was not refused"


def test_k4_sbatch_fairshare_and_memory_invariants() -> None:
    """Rendered sbatch matches K = 4, --mem=14G, --time=36:00:00, --array=0-3, --exclude=g0,g1, --nice=100."""
    txt = STG.render_d1_k4_sbatch()
    for directive in (
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        "#SBATCH --cpus-per-task=4",
        "#SBATCH --gres=gpu:1",
        "#SBATCH --mem=14G",
        "#SBATCH --time=36:00:00",
        "#SBATCH --array=0-3",
        "#SBATCH --exclude=g0,g1",
        "#SBATCH --nice=100",
        "export OMP_NUM_THREADS=1",
        "export MKL_NUM_THREADS=1",
        "export OPENBLAS_NUM_THREADS=1",
        "K_PACKED=4",
        "--max-active-contexts 2",
        "--dcd-stride 0",
        "--pressure-stride 2",
        'wait "$PID"',
    ):
        assert directive in txt, f"Missing sbatch invariant: {directive}"


def test_csv_row_order_invariance_sign_flip_and_canonical_null(tmp_path: Path) -> None:
    """Exact sign_flip_mean and canonical Gaussian null are invariant to CSV row permutation."""
    sys.path.insert(0, "/home/ben/code/claimcheck")
    from claimcheck.relate import check  # noqa: PLC0415

    base_rows = [
        {
            "seed_id": f"seed_{i:02d}",
            "val": f"{-1.2 - 0.15 * i:.6f}",
            "null_v": f"{STG.canonical_unit_gaussian(f'seed_{i:02d}', 'd1_test_salt'):.6f}",
        }
        for i in range(8)
    ]

    def _run_dir(d: Path, rows: list[dict[str, str]]) -> dict[str, dict[str, object]]:
        (d / "data").mkdir(parents=True, exist_ok=True)
        with (d / "data" / "t.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["seed_id", "val", "null_v"], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        (d / "context.toml").write_text(
            '[project]\nname = "inv"\n\n'
            '[[datasets]]\nid = "t"\norigin = "computed"\nlevel = "toy"\n'
            'files = ["data/t.csv"]\nresampling_unit = "seed_id"\n\n'
            '[[variables]]\ndataset = "t"\nname = "seed_id"\nunit = "identifier"\n\n'
            '[[variables]]\ndataset = "t"\nname = "val"\nunit = "kcal/mol"\n\n'
            '[[variables]]\ndataset = "t"\nname = "null_v"\nunit = "kcal/mol"\n\n'
            '[[relationships]]\nid = "C_VAL"\nx = "t.val"\ny = "t.val"\n'
            'kind = "value"\nmethod = "sign_flip_mean"\nclaimed_range = [-10.0, -0.2]\n'
            'resampling_unit = "seed_id"\nevidence.source = "test"\n\n'
            '[[relationships]]\nid = "C_NULL"\nx = "t.null_v"\ny = "t.null_v"\n'
            'kind = "value"\nmethod = "sign_flip_mean"\nclaimed_range = [-1.75, 1.75]\n'
            'resampling_unit = "seed_id"\nevidence.source = "control"\n',
            encoding="utf-8",
        )
        res = check(d)
        return {r["id"]: r for r in res["relationships"]}

    ref = _run_dir(tmp_path / "orig", base_rows)
    rng = random.Random(42)
    for k in range(3):
        shuf = list(base_rows)
        rng.shuffle(shuf)
        got = _run_dir(tmp_path / f"shuf_{k}", shuf)
        for cid in ("C_VAL", "C_NULL"):
            for fld in ("estimate", "ci_lo", "ci_hi", "p_value", "verdict", "n_sign_patterns"):
                assert got[cid][fld] == ref[cid][fld]


def test_context_and_pending_toml_schema() -> None:
    """Every dataset column referenced in context.toml and context.pending.toml has a declared unit."""
    vars_by_ds: dict[str, set[str]] = {}
    for fn in ("context.toml", "context.pending.toml"):
        doc = tomllib.loads((EXP_DIR / fn).read_text(encoding="utf-8"))
        for v in doc.get("variables", []):
            assert str(v.get("unit", "")).strip(), f"Missing unit in {fn}: {v}"
            vars_by_ds.setdefault(v["dataset"], set()).add(v["name"])

        for rel in doc.get("relationships", []):
            x_ds, x_col = rel["x"].split(".", 1)
            y_ds, y_col = rel["y"].split(".", 1)
            assert x_col in vars_by_ds.get(x_ds, set()), f"{fn}: missing {rel['x']}"
            assert y_col in vars_by_ds.get(y_ds, set()), f"{fn}: missing {rel['y']}"
            ru = rel.get("resampling_unit")
            if ru:
                assert ru in vars_by_ds.get(x_ds, set()), f"{fn}: missing resampling_unit {ru}"
