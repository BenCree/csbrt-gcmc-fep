"""Render the SiaP pocket, WT against A11N, with the displaced water marked.

Run under PyMOL: pymol -cq figure_pymol.py -- --wt A.pdb --mut B.pdb --png out.png

The picture answers one question: does the mutation remove a water, and where is
it relative to the ligand and to residue 11. The mutant is superposed on the WT
by CA atoms, so the two water sets are in one frame. A WT water is called
DISPLACED when the nearest mutant water is further away than the tolerance, and
that is a geometric statement about these two deposited models, not a claim
about occupancy in solution.

The structures are Darby et al., JACS 141(40):15818-15826 (2019). The mutation
makes no contact with the ligand and costs 1400-fold in Kd by ITC.
"""
import argparse, sys

from pymol import cmd


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wt", required=True); ap.add_argument("--mut", required=True)
    ap.add_argument("--ligand-code", default="SLB")
    ap.add_argument("--mutation-resi", type=int, default=11)
    ap.add_argument("--tolerance", type=float, default=1.5,
                    help="a WT water with no mutant water this close is displaced")
    ap.add_argument("--shell", type=float, default=8.0)
    ap.add_argument("--focus", default="mutation", choices=["ligand", "mutation"],
                    help="the mutation makes no ligand contact, so the ligand view "
                         "shows a conserved network and says nothing")
    ap.add_argument("--png", required=True)
    a = ap.parse_args(argv)

    cmd.reinitialize()
    cmd.load(a.wt, "wt"); cmd.load(a.mut, "mut")
    cmd.remove("not alt ''+A")
    cmd.alter("all", "alt=''")
    n = cmd.align("mut and name CA", "wt and name CA")[0]
    print(f"  superposed on CA, RMSD {n:.3f} A")

    lig = f"wt and resn {a.ligand_code}"
    anchor = lig if a.focus == "ligand" else f"wt and resi {a.mutation_resi}"
    cmd.select("pocket", f"byres (wt and polymer within {a.shell} of ({anchor}))")
    cmd.select("wt_wat", f"wt and resn HOH within {a.shell} of ({anchor})")
    cmd.select("mut_wat", f"mut and resn HOH within {a.shell} of "
                          f"(mut and resi {a.mutation_resi})"
               if a.focus == "mutation" else f"mut and resn HOH within {a.shell} of ({lig})")

    # Matched on COORDINATES, not on PyMOL atom indices. `index` is per object
    # and survives neither `remove` nor a named selection cleanly, and using it
    # here reported every WT water as displaced, which is the answer you get when
    # the comparison never actually finds the mutant set.
    import numpy as np
    wt_xyz = np.asarray(cmd.get_coords("wt_wat and elem O"), float)
    mut_xyz = np.asarray(cmd.get_coords("mut_wat and elem O"), float)
    wt_ids = cmd.identify("wt_wat and elem O")
    if mut_xyz is None or not len(mut_xyz):
        raise RuntimeError("no mutant pocket waters found; the superposition or "
                           "the shell selection is wrong")
    nearest = np.linalg.norm(wt_xyz[:, None, :] - mut_xyz[None, :, :], axis=2).min(axis=1)
    displaced = [i for i, d in zip(wt_ids, nearest) if d > a.tolerance]
    print(f"  {len(wt_ids)} WT pocket waters, {len(mut_xyz)} mutant pocket waters, "
          f"{len(displaced)} WT waters with no mutant counterpart within "
          f"{a.tolerance} A (nearest-neighbour median {np.median(nearest):.2f} A)")
    cmd.select("gone", "wt_wat and elem O and index " + "+".join(map(str, displaced))
               if displaced else "none")

    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.show("cartoon", "pocket"); cmd.color("grey80", "pocket")
    cmd.set("cartoon_transparency", 0.65)
    cmd.show("sticks", lig); cmd.color("marine", f"{lig} and elem C")
    for obj, col in (("wt", "grey30"), ("mut", "firebrick")):
        sel = f"{obj} and resi {a.mutation_resi} and not hydro"
        cmd.show("sticks", sel); cmd.color(col, f"{sel} and elem C")
        cmd.show("spheres", f"{sel} and name CB"); cmd.set("sphere_scale", 0.22, sel)
    cmd.show("spheres", "wt_wat and elem O"); cmd.color("skyblue", "wt_wat and elem O")
    cmd.set("sphere_scale", 0.28, "wt_wat")
    cmd.show("spheres", "mut_wat and elem O"); cmd.color("salmon", "mut_wat and elem O")
    cmd.set("sphere_scale", 0.20, "mut_wat")
    if displaced:
        cmd.color("red", "gone"); cmd.set("sphere_scale", 0.45, "gone")
        cmd.show("spheres", "gone")
        cmd.distance("d_gone", "gone", f"({lig}) or (wt and resi {a.mutation_resi})", 4.0)
        cmd.color("black", "d_gone"); cmd.hide("labels", "d_gone")

    cmd.orient(f"({anchor}) or wt_wat or mut_wat")
    cmd.zoom(f"({anchor}) or wt_wat or mut_wat", 2.5)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2); cmd.set("ambient", 0.25); cmd.set("specular", 0.2)
    cmd.ray(1600, 1200)
    cmd.png(a.png, dpi=200)
    print(f"  wrote {a.png}")


if __name__ == "__main__" or __name__ == "pymol":
    argv = sys.argv[1:]
    if "--" in argv:
        argv = argv[argv.index("--") + 1:]
    main(argv)
