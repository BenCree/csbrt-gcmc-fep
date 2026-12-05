#!/usr/bin/env python
"""N(t) for one GCMC run: the waters in the pocket, frame by frame, from the trajectory itself.

    python h08_pocket_trace.py --topology <prefix>-loch-ghosts.prmtop \
        --trajectory <prefix>-loch-ghosts.dcd --ghost-file <prefix>-gcmc-ghosts.txt \
        --arm h08_production --radius 10.0 --num-ghost-waters 45 --ps-per-frame 4.0 \
        --ligand-resname LIG --trace data/trace_h08_production.csv \
        --summary data/h08_production_source_summary.json

THREE DIFFERENT N, IN THREE COLUMNS, BECAUSE TWO OF THEM HAVE BEEN CONFUSED BEFORE

    n_sphere   water oxygens inside the GCMC sphere at that frame, with the exact minimum image
               applied and that frame's INACTIVE GHOST residues excluded. "How many waters are
               in the pocket." The headline N.
    n_ghost    how many of the sampler's ghost waters are switched on at that frame, read from
               the ghost file. This is the NET NUMBER OF WATERS GCMC HAS INSERTED relative to
               the starting system. It is NOT a count of waters in any region: a sphere is a
               region of space, not a container, and bulk water enters and leaves it by
               diffusion under molecular dynamics whatever the sampler does. Reporting n_ghost
               as a pocket water count would be wrong by exactly the amount that diffusion
               contributes, which is not small.
    n_sphere_changes
               how many water residues entered or left the sphere since the previous frame, the
               size of the symmetric difference of the two resident sets. The turnover column.
               A count that is flat because the pocket has equilibrated and one that is flat
               because nothing is moving are the same trace, so this is measured and not
               assumed.

THE TWO TRAPS THIS CODE IS WRITTEN AROUND, BOTH OF WHICH PRODUCE A PLAUSIBLE WRONG NUMBER

Inactive ghosts. A GCMC run carries ghost waters that are switched off, and `grand`'s own
convention, which Loch inherits, is to translate them several unit cells away. Imaging then
brings them back, and the postprocessor of the pipeline this run comes from warns in terms that
"GRAND's historical shift-before-image order can wrap ghosts back near the ligand". A parked
ghost counted as a pocket water inflates N silently. The ghost file names the inactive residues
AT EVERY FRAME and they are excluded frame by frame, never once for the whole run.

The periodic boundary. The separation from the sphere centre is computed with
`MDAnalysis.lib.distances.distance_array` passing the box, which is the exact minimum image and
handles a triclinic cell. On one ligand in this lab the same measurement gave 46.64 A raw,
38.03 A under an orthorhombic `round(delta/box)*box` correction and 0.65 A under the exact
minimum image, and no wrong answer raised an exception.

WHERE THE SPHERE IS. Loch centres its GCMC sphere on `reference="resname LIG"`, so the centre
is the ligand's centre of geometry and it MOVES WITH THE LIGAND. It is recomputed every frame
here for that reason; a fixed centre would drift out of the pocket as the ligand moves and the
count would fall for a reason that is not hydration.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
#: The exact minimum image, which is what a triclinic cell needs. `round(delta/box)*box` is not
#: a fix for one: it gave 38.03 A where the exact answer was 0.65 A on a fepbench ligand.
from MDAnalysis.lib.distances import distance_array, minimize_vectors

sys.path.insert(0, str(Path(__file__).resolve().parent))

import trace_lib as T


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topology", type=Path, required=True)
    parser.add_argument("--trajectory", type=Path, required=True)
    parser.add_argument("--ghost-file", type=Path, required=True)
    parser.add_argument("--arm", required=True)
    parser.add_argument("--radius", type=float, required=True, help="GCMC sphere radius in angstrom")
    parser.add_argument("--num-ghost-waters", type=int, required=True)
    parser.add_argument("--ps-per-frame", type=float, required=True)
    parser.add_argument("--ligand-resname", required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    return parser.parse_args()


WATER_NAMES = {"WAT", "HOH", "SOL", "TIP3"}


def main() -> None:
    opt = parse_args()
    import MDAnalysis as mda

    universe = mda.Universe(str(opt.topology), str(opt.trajectory))

    ligand = universe.select_atoms(f"resname {opt.ligand_resname}")
    if ligand.n_atoms == 0:
        raise SystemExit(
            f"No atoms with resname {opt.ligand_resname} in {opt.topology}. The GCMC sphere is "
            "centred on the ligand, so without it there is no pocket to count."
        )

    selection = " or ".join(f"resname {name}" for name in sorted(WATER_NAMES))
    oxygens = universe.select_atoms(f"({selection}) and name O OW O1 OH2")
    if oxygens.n_atoms == 0:
        raise SystemExit(f"No water oxygens in {opt.topology} under {sorted(WATER_NAMES)}")
    oxygen_residue_index = np.array([atom.residue.ix for atom in oxygens], dtype=np.int64)

    records = T.ghost_records(opt.ghost_file.read_text())
    if len(records) != len(universe.trajectory):
        raise SystemExit(
            f"The ghost history has {len(records)} frames and the trajectory has "
            f"{len(universe.trajectory)}. They must be the same run, reported on the same "
            "schedule; a mismatch means the ghost exclusion would be applied to the wrong frame."
        )

    # The ghost file holds residue INDICES, and the pipeline that writes it requires every one
    # of them to be a three-site water (ev71_postprocess.py raises on
    # "inactive IDs are not three-site waters"). That requirement is checked here rather than
    # assumed, because MDAnalysis and mdtraj number residues independently and a silent
    # off-by-one would exclude real waters and count parked ghosts.
    water_residue_indices = {int(index) for index in oxygen_residue_index}
    seen = {int(index) for record in records for index in record}
    stray = sorted(seen - water_residue_indices)
    if stray:
        raise SystemExit(
            f"{len(stray)} inactive ghost indices are not water residues in this topology, "
            f"first few {stray[:5]}. The ghost file and the topology do not share a residue "
            "numbering, so the exclusion cannot be applied and the count would be wrong."
        )

    rows: list[dict[str, object]] = []
    previous: set[int] | None = None
    for frame_index, frame in enumerate(universe.trajectory):
        inactive = {int(index) for index in records[frame_index]}
        keep = np.array([index not in inactive for index in oxygen_residue_index], dtype=bool)
        positions = oxygens.positions[keep]
        residues = oxygen_residue_index[keep]
        box = frame.dimensions
        # THE SPHERE CENTRE MUST BE LOCH'S, ATOM FOR ATOM, OR THE KNOWN-ANSWER CLAIM H6 FAILS
        # FOR A REASON THAT IS NOT ABOUT THE WATER.
        # `GCMCSampler._get_target_position` (loch/_sampler.py:2546) takes the centre of
        # geometry of every atom of `resname LIG`, hydrogens included, and accumulates it
        # MINIMUM-IMAGE AWARE: it starts from the first reference atom and adds
        # `self._space.calc_dist_vector` to each of the others. A plain mean of the stored
        # coordinates agrees with that only while the ligand is whole in the box, and the
        # production DCD is written with `enforcePeriodicBox=True`, which can split a molecule
        # across the boundary. The boxes here are triclinic, so `round(delta/box)*box` looks
        # like a fix and is not; on one fepbench ligand the same measurement gave 46.64 A raw,
        # 38.03 A orthorhombic and 0.65 A with the exact minimum image. So the ligand is
        # unwrapped about its own first atom with the exact minimum image and the mean taken of
        # that, which is Loch's construction.
        ligand_positions = np.asarray(ligand.positions, dtype=np.float64)
        anchor = ligand_positions[0]
        offsets = minimize_vectors(
            np.asarray(ligand_positions[1:] - anchor, dtype=np.float32),
            box=np.asarray(box),
        )
        centre = anchor + np.vstack(
            [np.zeros((1, 3)), np.asarray(offsets, dtype=np.float64)]
        ).mean(axis=0)

        separation = distance_array(
            np.asarray(centre, dtype=np.float32).reshape(1, 3),
            np.asarray(positions, dtype=np.float32),
            box=np.asarray(box),
        )[0]
        inside = set(int(index) for index in residues[separation <= opt.radius])

        changes = 0 if previous is None else len(inside.symmetric_difference(previous))
        previous = inside

        rows.append(
            {
                "arm": opt.arm,
                "frame": frame_index,
                "time_ps": frame_index * opt.ps_per_frame,
                "n_sphere": len(inside),
                "n_ghost": opt.num_ghost_waters - len(records[frame_index]),
                "n_sphere_changes": changes,
                "sphere_centre_x": float(centre[0]),
                "sphere_centre_y": float(centre[1]),
                "sphere_centre_z": float(centre[2]),
            }
        )

    with opt.trace.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    counts = np.array([row["n_sphere"] for row in rows], dtype=float)
    equilibration = T.equilibration_point(counts)
    opt.summary.write_text(
        json.dumps(
            {
                "arm": opt.arm,
                "topology": str(opt.topology),
                "trajectory": str(opt.trajectory),
                "ghost_file": str(opt.ghost_file),
                "n_frames": len(rows),
                "ps_per_frame": opt.ps_per_frame,
                "radius_angstrom": opt.radius,
                "num_ghost_waters": opt.num_ghost_waters,
                "ligand_resname": opt.ligand_resname,
                "ligand_atoms": int(ligand.n_atoms),
                "water_oxygens_in_topology": int(oxygens.n_atoms),
                "n_sphere_mean": float(counts.mean()),
                "n_sphere_minimum": int(counts.min()),
                "n_sphere_maximum": int(counts.max()),
                "bulk_expectation_for_this_radius": T.bulk_expectation(opt.radius),
                "bulk_expectation_note": (
                    "Waters a sphere of this radius would hold in BULK solvent, at the TIP3P "
                    "number density the Loch pipeline declares. The pocket sphere holds fewer "
                    "because protein and ligand occupy part of it, so this is NOT a target for "
                    "n_sphere; it is the known answer for the counting code, checked against a "
                    "sphere drawn in bulk in tests/test_trace_lib.py."
                ),
                "equilibration": equilibration.as_row(),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
