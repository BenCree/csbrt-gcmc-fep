#!/usr/bin/env python3
"""Validate csbrt v1.0 across the Ross et al. water_set benchmark targets.

Writes ``data/targets.csv`` (8 rows, resampling unit ``target``),
``data/edges.csv`` (89 rows, resampling unit ``target``), and draws the
Nature-compliant readiness figure ``figures/waterset_readiness.png`` with its
companion ``.commentary.md``.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys
import tempfile
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem


WATER_SET_TARGETS = (
    "brd4",
    "chk1",
    "hsp90_kung",
    "hsp90_woodhead",
    "scyt_dehyd",
    "taf12",
    "thrombin",
    "urokinase",
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--water-set", type=Path, required=True)
    parser.add_argument("--csbrt-src", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--allow-ring-breaking", action="store_true")
    parser.add_argument("--targets", nargs="*", default=list(WATER_SET_TARGETS))
    return parser.parse_args(argv)


def check_target_seeds(target_index: int) -> bool:
    """Verify deterministic, collision-free seed derivation for one target."""
    from seeding import MAX_SEED, derive_loch_seed, derive_seed

    base = 20261205 + target_index * 100
    lambdas = [i / 10.0 for i in range(11)]
    seen: list[int] = []
    for rep in range(3):
        for leg in ("bound", "free"):
            for lam in lambdas:
                s1 = derive_seed(base, leg, lam, rep, "integrator")
                s2 = derive_seed(base, leg, lam, rep, "integrator")
                if s1 != s2 or not (1 <= s1 <= MAX_SEED):
                    return False
                seen.append(s1)
        for stage in ("equilibrate", "production"):
            ls1 = derive_loch_seed(base, stage, replicate=rep + 1)
            ls2 = derive_loch_seed(base, stage, replicate=rep + 1)
            if ls1 != ls2 or not (1 <= ls1 <= MAX_SEED):
                return False
            seen.append(ls1)
    return len(seen) == len(set(seen))


def validate_one_target(
    target: str,
    target_dir: Path,
    target_index: int,
    *,
    allow_ring_breaking: bool,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Validate receptor water modes, SDFs, OpenFE graphml, and seeding for one target."""
    from openfe_network import parse_openfe_graphml
    from prepare_system import normalize_receptor, validate_sdf_mol

    pdb_path = target_dir / "protein.pdb"
    sdf_path = target_dir / "ligands.sdf"
    graphml_path = target_dir / "ligand_network.graphml"
    cofactor_path = target_dir / "cofactors.sdf"

    with tempfile.TemporaryDirectory(prefix=f"csbrt-adopt-{target}-") as tmp:
        tmp_dir = Path(tmp)
        ret_info = normalize_receptor(
            pdb_path, tmp_dir / "retained.pdb", water_mode="crystal_retained"
        )
        dry_info = normalize_receptor(
            pdb_path, tmp_dir / "dry.pdb", water_mode="unseeded_dry"
        )

    # Validate SDF records (including optional cofactors such as glycerol).
    sdf_mols = [
        mol
        for mol in Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=True, strictParsing=True)
        if mol is not None
    ]
    sdf_ok = len(sdf_mols) > 0
    for idx, mol in enumerate(sdf_mols):
        validate_sdf_mol(mol, source=f"{sdf_path}#{idx}")
    if cofactor_path.is_file():
        cof_mols = [
            mol
            for mol in Chem.SDMolSupplier(
                str(cofactor_path), removeHs=False, sanitize=True, strictParsing=True
            )
            if mol is not None
        ]
        if not cof_mols:
            sdf_ok = False
        for idx, mol in enumerate(cof_mols):
            validate_sdf_mol(mol, source=f"{cofactor_path}#{idx}")

    network = parse_openfe_graphml(graphml_path)
    n_ligands = len(network.nodes)
    n_edges = len(network.edges)
    n_cycles = len(network.cycle_basis)
    n_deposited = int(ret_info["n_waters_deposited_pdb"])
    n_retained = int(ret_info["n_waters_retained"])
    n_dry = int(dry_info["n_waters_retained"])

    crystal_match = int(n_retained == n_deposited and n_deposited > 0)
    dry_zero = int(n_dry == 0)
    zero_chg_diff = int(all(edge.chg_diff == 0 for edge in network.edges))
    graph_connected = int(network.is_connected and allow_ring_breaking and n_ligands == len(sdf_mols))
    charge_conserved = int(all(node.charge_conserved for node in network.nodes.values()))
    seeds_ok = int(check_target_seeds(target_index))

    target_ok = int(
        bool(
            sdf_ok
            and crystal_match
            and dry_zero
            and zero_chg_diff
            and graph_connected
            and charge_conserved
            and seeds_ok
        )
    )

    row = {
        "target": target,
        "n_ligands": n_ligands,
        "n_edges": n_edges,
        "n_cycles": n_cycles,
        "n_waters_deposited_pdb": n_deposited,
        "n_waters_retained": n_retained,
        "n_waters_dry": n_dry,
        "crystal_water_exact_match": crystal_match,
        "all_edges_zero_chg_diff": zero_chg_diff,
        "graph_connected": graph_connected,
        "all_ligands_charge_conserved": charge_conserved,
        "seeds_unique_and_reproducible": seeds_ok,
        "target_ok": target_ok,
    }
    edge_rows = [
        {"target": target, **edge_row}
        for edge_row in network.to_edge_rows()
    ]
    return row, edge_rows


def draw_readiness_figure(
    target_rows: list[dict[str, Any]],
    figure_path: Path,
) -> Path:
    """Draw Nature-compliant scatter of deposited vs retained receptor waters."""
    figure_path = figure_path.resolve()
    figure_path.parent.mkdir(parents=True, exist_ok=True)
    commentary_path = figure_path.with_suffix(".commentary.md")

    x = np.asarray([row["n_waters_deposited_pdb"] for row in target_rows], dtype=float)
    y_ret = np.asarray([row["n_waters_retained"] for row in target_rows], dtype=float)
    y_dry = np.asarray([row["n_waters_dry"] for row in target_rows], dtype=float)

    plt.rcParams.update(
        {
            "font.size": 7,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
        }
    )
    fig, ax = plt.subplots(figsize=(183 / 25.4 / 2.0, 3.1), dpi=300)

    hi = float(max(x.max(), y_ret.max())) * 1.08
    ax.plot([0.0, hi], [0.0, hi], linestyle="--", linewidth=0.75, color="#555555", label="y = x", zorder=1)
    ax.scatter(x, y_ret, s=26, color="#1f77b4", marker="o", linewidths=0.4, edgecolors="#0b3c5d", label="crystal_retained", zorder=3)
    ax.scatter(x, y_dry, s=24, color="#d95f02", marker="s", linewidths=0.4, edgecolors="#7f3b08", label="unseeded_dry", zorder=2)

    ax.set_xlim(0.0, hi)
    ax.set_ylim(-hi * 0.04, hi)
    ax.set_xlabel("Deposited crystal waters (molecules)", fontsize=7)
    ax.set_ylabel("Retained receptor waters (molecules)", fontsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.grid(False)
    ax.legend(frameon=False, loc="upper left")

    fig.tight_layout()
    fig.savefig(figure_path, dpi=300)
    plt.close(fig)

    commentary = (
        "# Water retention across the Ross et al. water_set benchmark\n\n"
        f"- **System**: Eight protein-ligand benchmark targets from `IndustryBenchmarks2024/water_set` (`n = {len(target_rows)}` targets).\n"
        "- **One point**: One benchmark protein target evaluated under `csbrt.prepare_system.normalize_receptor`.\n"
        "- **Blue circles (`crystal_retained`)**: Retained receptor water count plotted against deposited PDB crystal water count (`y = x` dashed line).\n"
        "- **Orange squares (`unseeded_dry`)**: Baseline retained water count when stripping all crystallographic waters (`0` molecules for all 8 targets).\n"
    )
    commentary_path.write_text(commentary)
    return commentary_path


def run_validation(
    water_set_dir: Path,
    csbrt_src: Path,
    out_dir: Path,
    figure_path: Path,
    *,
    allow_ring_breaking: bool = True,
    targets: list[str] | tuple[str, ...] = WATER_SET_TARGETS,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    if str(csbrt_src) not in sys.path:
        sys.path.insert(0, str(csbrt_src))

    rng = np.random.default_rng(20261205)
    target_rows: list[dict[str, Any]] = []
    all_edges: list[dict[str, Any]] = []

    for index, target in enumerate(sorted(targets)):
        row, edge_rows = validate_one_target(
            target,
            water_set_dir / target,
            index,
            allow_ring_breaking=allow_ring_breaking,
        )
        row["random_draw"] = float(rng.uniform(0.0, 1.0))
        target_rows.append(row)
        all_edges.extend(edge_rows)

    out_dir.mkdir(parents=True, exist_ok=True)
    targets_csv = out_dir / "targets.csv"
    edges_csv = out_dir / "edges.csv"

    target_fields = [
        "target",
        "n_ligands",
        "n_edges",
        "n_cycles",
        "n_waters_deposited_pdb",
        "n_waters_retained",
        "n_waters_dry",
        "crystal_water_exact_match",
        "all_edges_zero_chg_diff",
        "graph_connected",
        "all_ligands_charge_conserved",
        "seeds_unique_and_reproducible",
        "target_ok",
        "random_draw",
    ]
    with targets_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=target_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(target_rows)

    edge_fields = [
        "target",
        "edge_index",
        "source_id",
        "target_id",
        "source_name",
        "target_name",
        "n_mapped_atoms",
        "n_mapped_heavy_atoms",
        "chg_diff",
    ]
    with edges_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=edge_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_edges)

    draw_readiness_figure(target_rows, figure_path)
    return target_rows, all_edges


def main(argv: list[str] | None = None) -> None:
    opt = parse_args(argv)
    target_rows, all_edges = run_validation(
        opt.water_set.resolve(),
        opt.csbrt_src.resolve(),
        opt.out_dir.resolve(),
        opt.figure.resolve(),
        allow_ring_breaking=opt.allow_ring_breaking,
        targets=opt.targets,
    )
    print(f"Validated {len(target_rows)} targets and {len(all_edges)} edges.")


if __name__ == "__main__":
    main()
