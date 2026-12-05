#!/usr/bin/env python3
"""Prepare solvated, NPT-equilibrated AMBER topologies and mapped GCI centres for Stage B.

Builds inputs for:
  - thrombin (2ZFF, enclosed single-water cavity)
  - hsp90_kung (3RLP, enclosed multi-water network)
  - taf12 (5I1Q, solvent-connected groove)
and stages ev71_2a (x7259a_uvt2) + generates cluster/stage_b_tasks.tsv.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Sequence

from rdkit import Chem

CSBRT_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")

LADDER = [
    -30.0, -28.5, -27.0, -25.5, -24.0, -22.5, -22.0, -21.5, -21.0, -20.5,
    -20.0, -19.5, -19.0, -18.5, -18.0, -17.75, -17.5, -17.25, -17.125, -17.0,
    -16.75, -16.5, -16.25, -16.0, -15.5, -15.0, -14.5, -14.0, -13.5, -13.0,
    -11.5, -10.0, -8.5, -7.0, -5.5, -4.0,
]

STAGE_B_TARGETS = ("thrombin", "hsp90_kung", "taf12")


def normalize_waterset_pdb(src_pdb: Path, dst_pdb: Path) -> Path:
    """Renumber residues sequentially (clearing insertion codes) and clean old-style H names for tleap."""
    lines_out: list[str] = []
    res_counter = 0
    last_res_key: tuple[str, str, str, str] | None = None
    last_chain: str | None = None
    in_solvent = False
    water_resnames = {"HOH", "WAT", "DOD", "SOL", "SPC", "T3P", "TIP3"}

    for raw in src_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = raw[0:6].strip()
        if rec == "TER":
            lines_out.append("TER")
            last_res_key = None
            last_chain = None
            continue
        if rec == "END":
            continue
        if rec not in ("ATOM", "HETATM"):
            continue
        atom_name = raw[12:16].strip()
        resname = raw[17:20].strip()
        chain = raw[21:22]
        resseq = raw[22:26]
        icode = raw[26:27]
        rkey = (rec, chain, resseq, icode)

        is_water = resname in water_resnames
        if is_water and not in_solvent:
            if lines_out and lines_out[-1] != "TER":
                lines_out.append("TER")
            in_solvent = True
        elif (not is_water) and last_chain is not None and chain != last_chain:
            if lines_out and lines_out[-1] != "TER":
                lines_out.append("TER")

        if rkey != last_res_key:
            res_counter += 1
            last_res_key = rkey
        last_chain = chain

        # Normalize ACE and drop legacy 1H/2H/3H names so tleap builds standard IUPAC H names
        if resname == "ACE" and atom_name in ("1H", "2H", "3H"):
            atom_name = f"H{atom_name[0]}"
        elif (not is_water) and atom_name and atom_name[0].isdigit() and "H" in atom_name:
            # Drop legacy numbered hydrogens (e.g. 1HB, 1HG2, 1HA); tleap rebuilds standard IUPAC names cleanly
            continue

        aname_fmt = f"{atom_name:<4s}" if len(atom_name) == 4 else f" {atom_name:<3s}"
        newline = f"{raw[:12]}{aname_fmt}{raw[16:21]}{chain}{res_counter:4d} {raw[27:]}"
        lines_out.append(newline)

    lines_out.append("END")
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    dst_pdb.write_text("\n".join(lines_out) + "\n")
    return dst_pdb


def extract_first_ligand(ligands_sdf: Path, out_sdf: Path) -> Path:
    """Write the first valid molecule (with explicit hydrogens) to out_sdf."""
    supp = Chem.SDMolSupplier(str(ligands_sdf), removeHs=False, sanitize=True)
    mol = next((m for m in supp if m is not None), None)
    if mol is None:
        raise ValueError(f"No valid molecule in {ligands_sdf}")
    mol_h = Chem.AddHs(mol, addCoords=True)
    out_sdf.parent.mkdir(parents=True, exist_ok=True)
    w = Chem.SDWriter(str(out_sdf))
    w.write(mol_h)
    w.close()
    return out_sdf


def run_cmd(cmd: list[str], *, env: dict[str, str], log: Path, cwd: Path | None = None) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as fh:
        res = subprocess.run(cmd, cwd=cwd, env=env, stdout=fh, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        tail = log.read_text()[-2000:]
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{tail}")


def equilibrate_npt_amber(
    *,
    loch_py: str,
    in_prmtop: Path,
    in_rst7: Path,
    out_prefix: Path,
    platform: str,
    npt_steps: int,
    log: Path,
) -> tuple[Path, Path]:
    """Minimize and run short restrained NPT equilibration in loch-gcmc, returning (prmtop, rst7)."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    eq_script = Path(__file__).with_name("equilibrate_npt.py")
    run_cmd(
        [
            loch_py,
            str(eq_script),
            "--prmtop", str(in_prmtop),
            "--rst7", str(in_rst7),
            "--out-prefix", str(out_prefix),
            "--platform", platform,
            "--npt-steps", str(npt_steps),
        ],
        env=os.environ.copy(),
        log=log,
    )
    return out_prefix.with_name(f"{out_prefix.name}.prmtop"), out_prefix.with_name(f"{out_prefix.name}.rst7")


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--receptor-sites", type=Path, required=True)
    ap.add_argument("--waterset-dir", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--remote-root", default="/work/ben/gci_regime_diagnostic")
    ap.add_argument("--openfe-py", default="/home/ben/miniforge3/envs/openfe101/bin/python")
    ap.add_argument("--loch-py", default="/home/ben/miniforge3/envs/loch-gcmc/bin/python")
    ap.add_argument("--platform", default="opencl")
    ap.add_argument("--npt-steps", type=int, default=25000)
    args = ap.parse_args(argv)

    with args.receptor_sites.open(newline="") as fh:
        site_by_rec = {row["receptor_id"]: row for row in csv.DictReader(fh)}

    openfe_env = os.environ.copy()
    openfe_bin = str(Path(args.openfe_py).parent)
    openfe_env["PATH"] = f"{openfe_bin}:{openfe_env.get('PATH', '')}"

    loch_env = os.environ.copy()
    loch_bin = str(Path(args.loch_py).parent)
    loch_env["PATH"] = f"{loch_bin}:{loch_env.get('PATH', '')}"

    task_rows: list[dict[str, Any]] = []
    manifest: dict[str, Any] = {}

    for rec in STAGE_B_TARGETS:
        srow = site_by_rec[rec]
        rec_dir = args.outdir / rec
        prep_dir = rec_dir / "prep"
        rec_dir.mkdir(parents=True, exist_ok=True)

        prot_pdb_raw = args.waterset_dir / rec / "protein.pdb"
        prot_pdb = normalize_waterset_pdb(prot_pdb_raw, rec_dir / "protein_seqnum.pdb")
        lig_sdf = extract_first_ligand(args.waterset_dir / rec / "ligands.sdf", rec_dir / "lig0.sdf")

        prefix = f"GCI_{rec}".replace("-", "_")
        prep_marker = prep_dir / "prepare_system.complete.json"
        if not prep_marker.is_file():
            run_cmd(
                [
                    args.openfe_py,
                    str(CSBRT_DIR / "prepare_system.py"),
                    "--receptor", str(prot_pdb),
                    "--ligand", str(lig_sdf),
                    "--output-dir", str(prep_dir),
                    "--prefix", prefix,
                    "--water-mode", "crystal_retained",
                    "--solvent-padding", "10.0",
                ],
                env=openfe_env,
                log=rec_dir / "prepare_system.log",
            )

        equil_prefix = rec_dir / f"{rec}_npt"
        equil_prmtop = rec_dir / f"{rec}_npt.prmtop"
        equil_rst7 = rec_dir / f"{rec}_npt.rst7"
        if not (equil_prmtop.is_file() and equil_rst7.is_file()):
            equilibrate_npt_amber(
                loch_py=args.loch_py,
                in_prmtop=prep_dir / f"{prefix}.prmtop",
                in_rst7=prep_dir / f"{prefix}.rst7",
                out_prefix=equil_prefix,
                platform=args.platform,
                npt_steps=args.npt_steps,
                log=rec_dir / "equilibrate.log",
            )

        mapped_json = rec_dir / "mapped_centre.json"
        run_cmd(
            [
                args.loch_py,
                str(CSBRT_DIR / "gci_map_centre.py"),
                "--reference-structure", str(prot_pdb),
                "--target-prmtop", str(equil_prmtop),
                "--target-rst7", str(equil_rst7),
                "--site",
                srow["site_id"],
                srow["site_x_angstrom"],
                srow["site_y_angstrom"],
                srow["site_z_angstrom"],
                "4.0",
                "--output", str(mapped_json),
            ],
            env=loch_env,
            cwd=CSBRT_DIR,
            log=rec_dir / "map_centre.log",
        )
        mdata = json.loads(mapped_json.read_text())
        site_info = mdata["sites"][0]
        if not site_info.get("usable"):
            raise RuntimeError(f"Mapped site for {rec} is not usable: {site_info}")
        cx, cy, cz = site_info["mapped_centre"]

        manifest[rec] = {
            "prmtop": str(equil_prmtop),
            "rst7": str(equil_rst7),
            "mapped_centre": [cx, cy, cz],
            "site_id": srow["site_id"],
            "rmsd_angstrom": mdata["rmsd_angstrom"],
        }

        for widx, target_b in enumerate(LADDER):
            task_rows.append(
                {
                    "task_id": len(task_rows),
                    "receptor_id": rec,
                    "prefix": f"GCI_{rec}",
                    "window_index": widx,
                    "target_b": f"{target_b:g}",
                    "prmtop": f"{args.remote_root}/inputs/{rec}/{equil_prmtop.name}",
                    "rst7": f"{args.remote_root}/inputs/{rec}/{equil_rst7.name}",
                    "centre_x": f"{cx:.4f}",
                    "centre_y": f"{cy:.4f}",
                    "centre_z": f"{cz:.4f}",
                    "radius": "4.0",
                    "num_ghosts": "100",
                    "seed": str(20261205 + 1000 * STAGE_B_TARGETS.index(rec) + widx),
                    "outdir": f"{args.remote_root}/runs/{rec}/window_{widx:02d}",
                }
            )

    args.tasks_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.tasks_tsv.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "task_id", "receptor_id", "prefix", "window_index", "target_b",
                "prmtop", "rst7", "centre_x", "centre_y", "centre_z",
                "radius", "num_ghosts", "seed", "outdir",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(task_rows)

    (args.outdir / "stage_b_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"Prepared {len(STAGE_B_TARGETS)} systems and {len(task_rows)} SLURM tasks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
