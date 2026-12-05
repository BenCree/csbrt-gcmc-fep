"""Command-line entry points for the csbrt workflow.

Each stage is its own command, and ``csbrt`` runs any range of them:

    csbrt-preprocess   --config run.yaml
    csbrt-equilibrate  --config run.yaml
    csbrt-gcmc         --config run.yaml
    csbrt-fep          --config run.yaml
    csbrt-analysis     --config run.yaml

    csbrt --all                          --config run.yaml
    csbrt --from equilibrate --through gcmc --config run.yaml
    csbrt gcmc                           --config run.yaml

The stage implementations invoke the validated stage scripts shipped inside this
package so sibling imports keep resolving consistently.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from prepare_system import WATER_MODES, water_mode_gcmc_enabled  # noqa: E402
from seeding import derive_loch_seed  # noqa: E402

STAGES = ("preprocess", "equilibrate", "gcmc", "fep", "analysis")
EXTRA_STAGES = ("gci-rex",)


def load_config(path: Path) -> dict:
    text = path.read_text()
    if path.suffix in (".yaml", ".yml"):
        import yaml

        return yaml.safe_load(text)
    return json.loads(text)


def need(cfg: dict, key: str, stage: str):
    if key not in cfg or cfg[key] in (None, ""):
        raise SystemExit(f"config key '{key}' is required for the '{stage}' stage")
    return cfg[key]


def resolve_water_mode(cfg: dict) -> str:
    mode = str(cfg.get("water_mode", "gcmc_seeded"))
    if mode not in WATER_MODES:
        raise SystemExit(
            f"Unsupported water_mode '{mode}'; expected one of {', '.join(WATER_MODES)}"
        )
    return mode


def bound_leg_gcmc_settings(cfg: dict) -> dict:
    """Resolve explicit bound-leg GCMC settings from ``water_mode``."""
    mode = resolve_water_mode(cfg)
    enabled = water_mode_gcmc_enabled(mode)
    return {
        "water_mode": mode,
        "gcmc": enabled,
        "gcmc_radius": str(cfg.get("gcmc_radius", "10 A")),
        "gcmc_frequency": cfg.get("gcmc_frequency"),
        "gcmc_num_attempts": cfg.get("gcmc_num_attempts"),
        "num_ghosts": int(cfg.get("num_ghosts", 45)),
    }


def run(cmd: list, *, dry: bool) -> None:
    print("\n+ " + " ".join(shlex.quote(str(c)) for c in cmd), flush=True)
    if not dry:
        subprocess.run([str(c) for c in cmd], check=True)


def script(name: str) -> list:
    return [sys.executable, "-u", str(HERE / name)]


def output_dir(cfg: dict) -> Path:
    out = Path(cfg.get("output_dir", "csbrt-run")).resolve()
    out.mkdir(parents=True, exist_ok=True)
    return out


def prepared_ligands(cfg: dict, out: Path) -> Path:
    """Explicit-hydrogen ligand SDF produced by the preprocess stage."""
    return Path(cfg.get("prepared_ligands", out / "ligands_h.sdf"))


def ligand_library(cfg: dict, out: Path, stage: str) -> Path:
    prepared = prepared_ligands(cfg, out)
    return prepared if prepared.exists() else Path(need(cfg, "ligand_sdf", stage))


def stage_preprocess(cfg: dict, out: Path, dry: bool) -> None:
    receptor = Path(need(cfg, "receptor", "preprocess"))
    loop = cfg.get("loop", {})
    query, of3_out = out / "of3_query.json", out / "of3_out"
    grafted = out / "receptor_loopmodelled.pdb"
    protonated = out / "receptor_protonated.pdb"

    run(script("of3_prep.py") + [
        "--receptor", receptor,
        "--template-cif", need(cfg, "template_cif", "preprocess"),
        "--ligand-sdf", need(cfg, "ligand_sdf", "preprocess"),
        "--ligand-name", need(cfg, "ligand_name", "preprocess"),
        "--receptor-chain", cfg.get("receptor_chain", "B"),
        "--template-chain", cfg.get("template_chain", "B"),
        "--loop-after-resid", need(loop, "after_resid", "preprocess"),
        "--loop-seq", need(loop, "sequence", "preprocess"),
        "--output", query,
    ] + (["--use-msas"] if cfg.get("use_msa_server") else []), dry=dry)

    predict = ["run_openfold", "predict", "--query-json", query,
               "--output-dir", of3_out, "--use-templates", "true",
               "--num-diffusion-samples", cfg.get("diffusion_samples", 1),
               "--num-model-seeds", cfg.get("model_seeds", 1),
               "--use-msa-server", "true" if cfg.get("use_msa_server") else "false"]
    if cfg.get("runner_yaml"):
        predict += ["--runner-yaml", cfg["runner_yaml"]]
    run(predict, dry=dry)

    run(script("of3_graft_loop.py") + [
        "--receptor", receptor, "--model-dir", of3_out, "--output", grafted,
        "--receptor-chain", cfg.get("receptor_chain", "B"),
        "--loop-after-resid", need(loop, "after_resid", "preprocess"),
        "--loop-length", len(str(need(loop, "sequence", "preprocess"))),
    ], dry=dry)

    run(script("of3_protonate.py") + [
        "--input", grafted, "--output", protonated, "--ph", cfg.get("ph", 7.4),
    ] + (["--keep-waters"] if cfg.get("keep_waters") else []), dry=dry)

    run(script("prepare_ligands.py") + [
        "--input", need(cfg, "ligand_sdf", "preprocess"),
        "--output", prepared_ligands(cfg, out),
    ], dry=dry)
    print(f"\npreprocess complete -> {protonated}")


def _prepare_target_system(cfg: dict, out: Path, dry: bool, stage: str) -> Path:
    ligand = need(cfg, "ligand_name", stage)
    mode = resolve_water_mode(cfg)
    prep_dir = out / "systems" / mode / ligand / "preparation"
    receptor = Path(cfg.get("prepared_receptor", out / "receptor_protonated.pdb"))
    cmd = script("prepare_system.py") + [
        "--receptor", receptor,
        "--ligand", ligand_library(cfg, out, stage),
        "--output-dir", prep_dir,
        "--prefix", cfg.get("prefix", str(ligand)),
        "--water-mode", mode,
        "--solvent-padding", cfg.get("solvent_padding", 10.0),
    ]
    if cfg.get("cofactor_sdf"):
        cmd += ["--cofactor-sdf", cfg["cofactor_sdf"]]
    if water_mode_gcmc_enabled(mode):
        gcmc_cfg = bound_leg_gcmc_settings(cfg)
        cmd += ["--gcmc-radius", gcmc_cfg["gcmc_radius"], "--num-ghosts", gcmc_cfg["num_ghosts"]]
        if gcmc_cfg["gcmc_frequency"] is not None:
            cmd += ["--gcmc-frequency", gcmc_cfg["gcmc_frequency"]]
        if gcmc_cfg["gcmc_num_attempts"] is not None:
            cmd += ["--gcmc-num-attempts", gcmc_cfg["gcmc_num_attempts"]]
    run(cmd, dry=dry)
    return prep_dir


def _run_loch_stage(cfg: dict, out: Path, dry: bool, through: str, stage: str) -> Path:
    ligand = need(cfg, "ligand_name", stage)
    mode = resolve_water_mode(cfg)
    replicate = int(cfg.get("replicate", 1))
    base_seed = int(cfg.get("seed", 20260714))
    stage_seed = derive_loch_seed(base_seed, stage=stage if stage in ("equilibrate", "production") else "loch", replicate=replicate)
    run_dir = out / "hydration" / ligand / f"rep{replicate}"
    run(script("run_ev71_pipeline.py") + [
        "--receptor", cfg.get("prepared_receptor", out / "receptor_protonated.pdb"),
        "--ligand-library", ligand_library(cfg, out, stage),
        "--ligand-id", ligand,
        "--run-dir", run_dir,
        "--seed", stage_seed,
        "--profile", cfg.get("profile", "full"),
        "--through", through,
    ], dry=dry)
    print(f"\nwater_mode={mode} stage={stage} seed={stage_seed} -> {run_dir}")
    return run_dir


def stage_equilibrate(cfg: dict, out: Path, dry: bool) -> None:
    mode = resolve_water_mode(cfg)
    if mode in ("unseeded_dry", "crystal_retained"):
        _prepare_target_system(cfg, out, dry, "equilibrate")
        return
    _run_loch_stage(cfg, out, dry, "equilibration", "equilibrate")


def stage_gcmc(cfg: dict, out: Path, dry: bool) -> None:
    mode = resolve_water_mode(cfg)
    if mode in ("unseeded_dry", "crystal_retained"):
        print(f"\nwater_mode={mode}: skipping Loch GCMC sampling; bound-leg gcmc=false")
        _prepare_target_system(cfg, out, dry, "gcmc")
        return
    ligand = need(cfg, "ligand_name", "gcmc")
    prefix = cfg.get("prefix", str(ligand))
    run_dir = _run_loch_stage(cfg, out, dry, "production", "gcmc")
    production = run_dir / "production"
    density = script("ev71_density_sites.py") + [
        "--topology", production / f"{prefix}-loch-ghosts.pdb",
        "--trajectory", production / f"{prefix}-raw.dcd",
        "--ghost-file", production / f"{prefix}-gcmc-ghosts.txt",
        "--output-dir", run_dir / "density_analysis",
        "--prefix", prefix,
    ]
    if cfg.get("site_catalog"):
        density += ["--site-catalog", cfg["site_catalog"]]
    run(density, dry=dry)


def stage_gci_rex(cfg: dict, out: Path, dry: bool) -> None:
    """Run adjacent-B replica-exchange Grand Canonical Integration via ``gci_rex.py``."""
    rex_cfg = cfg.get("gci_rex", {})
    ligand = need(cfg, "ligand_name", "gci-rex")
    prefix = str(cfg.get("prefix", ligand))
    prmtop = Path(need(rex_cfg if "prmtop" in rex_cfg else cfg, "prmtop", "gci-rex"))
    rst7 = Path(need(rex_cfg if "rst7" in rex_cfg else cfg, "rst7", "gci-rex"))
    centre = need(rex_cfg, "sphere_centre", "gci-rex")
    radius = need(rex_cfg, "sphere_radius", "gci-rex")
    rex_out = Path(rex_cfg.get("output_dir", out / "gci_rex"))
    cmd = script("gci_rex.py") + [
        "--prmtop", prmtop,
        "--rst7", rst7,
        "--output-dir", rex_out,
        "--prefix", prefix,
        "--sphere-centre", *[str(v) for v in centre],
        "--sphere-radius", str(radius),
    ]
    if "b_values" in rex_cfg:
        cmd += ["--b-values", *[str(v) for v in rex_cfg["b_values"]]]
    else:
        cmd += [
            "--b-min", str(need(rex_cfg, "b_min", "gci-rex")),
            "--b-max", str(need(rex_cfg, "b_max", "gci-rex")),
            "--num-windows", str(need(rex_cfg, "num_windows", "gci-rex")),
        ]
    for cfg_key, flag in (
        ("cycles", "--cycles"),
        ("attempts", "--attempts"),
        ("md_steps", "--md-steps"),
        ("swap_interval", "--swap-interval"),
        ("num_workers", "--num-workers"),
        ("devices", "--devices"),
        ("num_ghosts", "--num-ghosts"),
        ("rex_seed", "--rex-seed"),
    ):
        if cfg_key in rex_cfg and rex_cfg[cfg_key] is not None:
            cmd += [flag, str(rex_cfg[cfg_key])]
    run(cmd, dry=dry)


def stage_fep(cfg: dict, out: Path, dry: bool) -> None:
    from prepare_fep import validate_openfe_water_mode

    gcmc_cfg = bound_leg_gcmc_settings(cfg)
    mode = validate_openfe_water_mode(gcmc_cfg["water_mode"])
    series = Path(cfg.get("series_root", out / "hydration"))
    frames, manifest = out / "bound_frames", out / "fep_manifest.tsv"
    if mode == "gcmc_seeded":
        run(script("select_bound_frames.py") + [
            "--series-root", series, "--output-root", frames,
            "--site-metrics-subdir", cfg.get("site_metrics_subdir", "common_site_analysis"),
        ], dry=dry)
        run(script("make_fep_manifest.py") + [
            "--edges", need(cfg, "edges", "fep"), "--endpoint-run-root", series,
            "--bound-frame-root", frames, "--output", manifest,
        ], dry=dry)
    else:
        run(script("make_fep_manifest.py") + [
            "--edges", need(cfg, "edges", "fep"),
            "--endpoint-run-root", cfg.get("series_root", out / "systems" / mode),
            "--bound-frame", "preparation",
            "--output", manifest,
        ], dry=dry)
    print(
        f"\nFEP edges resolved for OpenFE RelativeHybridTopologyProtocol (water_mode={mode}). "
        "Submit the network with submit_fep_edges.sh, or run one leg with run_fep_leg.py."
    )


def stage_analysis(cfg: dict, out: Path, dry: bool) -> None:
    fep_root = Path(cfg.get("fep_root", out / "fep-runs"))

    run(script("audit_fep_network.py") + [
        fep_root.parent,
        "--glob", cfg.get("replicate_glob", fep_root.name),
        "--overlap-threshold", cfg.get("overlap_threshold", 0.15),
    ], dry=dry)

    run(script("aggregate_fep_network.py") + [
        "--manifest", cfg.get("fep_manifest", out / "fep_manifest.tsv"),
        "--fep-root", fep_root, "--output-dir", fep_root / "network_analysis",
    ], dry=dry)
    if cfg.get("rowan_edges"):
        cmd = script("compare_to_rowan.py") + [
            "--network", fep_root / "network_analysis" / "fep_network_analysis.json",
            "--rowan-edges", cfg["rowan_edges"],
            "--output-dir", fep_root / "rowan_comparison",
        ]
        if cfg.get("experimental"):
            cmd += ["--experimental", cfg["experimental"]]
        run(cmd, dry=dry)

    ligands = ligand_library(cfg, out, "analysis")
    for edge_dir in sorted(p for p in fep_root.glob("*") if p.is_dir()):
        if edge_dir.name == "network_analysis":
            continue
        for leg in ("free", "bound"):
            topology = edge_dir / leg / "system0.prm7"
            trajectories = sorted((edge_dir / leg).glob("traj_*.dcd"))
            if not topology.is_file() or not trajectories:
                continue
            run(script("torsion_diagnostics.py") + [
                "--topology", topology,
                "--trajectory", trajectories[0],
                "--ligand-sdf", ligands,
                "--ligand-resname", cfg.get("ligand_resname", "LIG"),
                "--output", edge_dir / f"torsion_diagnostics_{leg}.json",
            ], dry=dry)


RUNNERS = {
    "preprocess": stage_preprocess,
    "equilibrate": stage_equilibrate,
    "gcmc": stage_gcmc,
    "gci-rex": stage_gci_rex,
    "fep": stage_fep,
    "analysis": stage_analysis,
}


def _base_parser(description: str) -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--config", type=Path, required=True,
                   help="YAML/JSON config; see config.example.yaml")
    p.add_argument("--water-mode", choices=WATER_MODES, default=None,
                   help="Override config water_mode")
    p.add_argument("--dry-run", action="store_true", help="Print commands only")
    return p


def _single_stage(stage: str):
    """Build a console-script entry point for one stage."""

    def entry(argv: list | None = None) -> None:
        opt = _base_parser(f"Run the '{stage}' stage of the csbrt workflow.").parse_args(argv)
        cfg = load_config(opt.config)
        if opt.water_mode is not None:
            cfg["water_mode"] = opt.water_mode
        out = output_dir(cfg)
        print(f"csbrt: stage {stage}   output {out}")
        RUNNERS[stage](cfg, out, opt.dry_run)
        print("\ncsbrt: done")

    entry.__name__ = f"{stage}_entry"
    return entry


preprocess = _single_stage("preprocess")
equilibrate = _single_stage("equilibrate")
gcmc = _single_stage("gcmc")
gci_rex = _single_stage("gci-rex")
fep = _single_stage("fep")
analysis = _single_stage("analysis")


def main(argv: list | None = None) -> None:
    p = _base_parser(__doc__)
    p.add_argument("stage", nargs="?", choices=(*STAGES, *EXTRA_STAGES),
                   help="Run exactly this stage (omit with --all/--from/--through)")
    p.add_argument("--all", action="store_true", help="Run every stage in order")
    p.add_argument("--from", dest="start", choices=STAGES)
    p.add_argument("--through", dest="through", choices=STAGES)
    opt = p.parse_args(argv)

    if not (opt.stage or opt.all or opt.start or opt.through):
        raise SystemExit("give a stage, or --all, or --from/--through")
    if opt.stage:
        selected = [opt.stage]
    else:
        start = opt.start or STAGES[0]
        through = opt.through or STAGES[-1]
        if STAGES.index(start) > STAGES.index(through):
            raise SystemExit("--from must not come after --through")
        selected = list(STAGES[STAGES.index(start): STAGES.index(through) + 1])

    cfg = load_config(opt.config)
    if opt.water_mode is not None:
        cfg["water_mode"] = opt.water_mode
    out = output_dir(cfg)
    print(f"csbrt: stages {' -> '.join(selected)}   output {out}")
    for stage in selected:
        print(f"\n{'=' * 70}\n== {stage}\n{'=' * 70}")
        RUNNERS[stage](cfg, out, opt.dry_run)
    print("\ncsbrt: done")


if __name__ == "__main__":
    main()
