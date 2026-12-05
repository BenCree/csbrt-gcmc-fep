#!/usr/bin/env python3
"""Run 50 ps NPT equilibration, gci_map_centre.py, and generate stage_b_tasks.tsv on thira."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path
from typing import Sequence

LADDER = [
    -30.0, -28.5, -27.0, -25.5, -24.0, -22.5, -22.0, -21.5, -21.0, -20.5,
    -20.0, -19.5, -19.0, -18.5, -18.0, -17.75, -17.5, -17.25, -17.125, -17.0,
    -16.75, -16.5, -16.25, -16.0, -15.5, -15.0, -14.5, -14.0, -13.5, -13.0,
    -11.5, -10.0, -8.5, -7.0, -5.5, -4.0,
]
STAGE_B_TARGETS = ("thrombin", "hsp90_kung", "taf12")


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--receptor-sites", type=Path, required=True)
    ap.add_argument("--loch-py", default="/home/aldo/miniforge3/envs/cry-loch-babel/bin/python")
    ap.add_argument("--npt-steps", type=int, default=25000)
    args = ap.parse_args(argv)

    with args.receptor_sites.open(newline="") as fh:
        site_by_rec = {row["receptor_id"]: row for row in csv.DictReader(fh)}

    scripts_dir = args.work_root / "scripts"
    tasks: list[dict[str, str]] = []

    for idx, rec in enumerate(STAGE_B_TARGETS):
        in_dir = args.work_root / "inputs" / rec
        eq_prefix = in_dir / f"{rec}_npt"
        eq_top = in_dir / f"{rec}_npt.prmtop"
        eq_rst = in_dir / f"{rec}_npt.rst7"
        if not (eq_top.is_file() and eq_rst.is_file()):
            subprocess.run(
                [
                    args.loch_py,
                    str(scripts_dir / "equilibrate_npt.py"),
                    "--prmtop", str(in_dir / f"{rec}_solv.prmtop"),
                    "--rst7", str(in_dir / f"{rec}_solv.rst7"),
                    "--out-prefix", str(eq_prefix),
                    "--platform", "cuda",
                    "--npt-steps", str(args.npt_steps),
                ],
                cwd=scripts_dir,
                check=True,
            )

        srow = site_by_rec[rec]
        mapped_json = in_dir / "mapped_centre.json"
        subprocess.run(
            [
                args.loch_py,
                str(scripts_dir / "gci_map_centre.py"),
                "--reference-structure", str(in_dir / "protein_openmm.pdb"),
                "--target-prmtop", str(eq_top),
                "--target-rst7", str(eq_rst),
                "--site",
                srow["site_id"],
                srow["site_x_angstrom"],
                srow["site_y_angstrom"],
                srow["site_z_angstrom"],
                "4.0",
                "--output", str(mapped_json),
            ],
            cwd=scripts_dir,
            check=True,
        )
        mdata = json.loads(mapped_json.read_text())
        sinfo = mdata["sites"][0]
        if not sinfo.get("usable"):
            raise RuntimeError(f"Site for {rec} not usable: {sinfo}")
        cx, cy, cz = sinfo["mapped_centre"]

        for widx, target_b in enumerate(LADDER):
            tasks.append(
                {
                    "task_id": str(len(tasks)),
                    "receptor_id": rec,
                    "prefix": f"GCI_{rec}",
                    "window_index": str(widx),
                    "target_b": f"{target_b:g}",
                    "prmtop": str(eq_top),
                    "rst7": str(eq_rst),
                    "centre_x": f"{cx:.4f}",
                    "centre_y": f"{cy:.4f}",
                    "centre_z": f"{cz:.4f}",
                    "radius": "4.0",
                    "num_ghosts": "100",
                    "seed": str(20261205 + 1000 * idx + widx),
                    "outdir": str(args.work_root / "runs" / rec / f"window_{widx:02d}"),
                }
            )

    tasks_tsv = args.work_root / "stage_b_tasks.tsv"
    with tasks_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tasks[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(tasks)
    print(f"Prepared {len(STAGE_B_TARGETS)} equilibrated systems and {len(tasks)} tasks at {tasks_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
