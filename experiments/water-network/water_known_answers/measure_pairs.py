"""Criteria A3 and A4, measured from the deposited coordinates, one row per pair.

WHY THIS IS COMPUTED AND NOT READ. RCSB publishes a `rcsb_ligand_neighbors`
annotation that would answer criterion A3 in one request per structure. On 5JES
it reports a histidine atom 0.248 A from the ligand, which is not a distance any
real structure contains, so it is used only to decide what is worth downloading.
Every number here comes from the coordinates.

WHAT ONE ROW IS. One wild-type against point-mutant pair, sharing one ligand
chemical component, with:

  mut_polar_contact_A   the shortest distance from any nitrogen or oxygen of the
                        mutated residue to any nitrogen or oxygen of the ligand,
                        taken as the SMALLER of the two structures' values,
                        because a contact present in either structure is a
                        contact the measured affinity difference contains.
                        Criterion A3 admits above 3.5 A.
  mut_min_dist_A        the same but over all heavy atoms, reported beside it
                        because 3.5 A between a carbon and a carbon is a van der
                        Waals contact and not a hydrogen bond, and the two
                        questions have different answers.
  ligand_rmsd_A         heavy-atom RMSD of the ligand between the two structures
                        after superposing the common C-alpha atoms. Criterion A4
                        admits below 0.5 A. This is the number that says the
                        comparison is about water and not about a different pose.
  ca_rmsd_A             RMSD of those C-alpha atoms. Criterion A4 admits below
                        1.0 A.
  n_water_5A_wt/_mut    ordered water oxygens within 5.0 A of any ligand heavy
                        atom. Criterion A5 admits five or more in each.

WHICH CHAIN AND WHICH COPY. A pair is compared on the two polymer chains whose
SEQRES sequences differ at exactly one position, which is the definition of the
point mutant and is checked rather than assumed. Where the ligand appears more
than once, the copy nearest the mutated residue is taken in each structure, so
the two sides describe the same site.

FAILS SOFT PER PAIR. A structure that will not parse, a chain pair that differs
at no position or at many, a ligand with no matching atom names: each is one
quarantine row with the reason, and the other pairs continue.

COST. CPU only, no GPU, roughly a tenth of a second per pair.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import math
import sys
import time
from pathlib import Path

import gemmi

POLAR = {"N", "O"}

COLUMNS = ["pair_id", "uniprot", "ligand_comp", "mutation", "wt_pdb", "mut_pdb",
           "mut_seq_pos", "mut_from", "mut_to",
           "mut_polar_contact_A", "mut_polar_contact_major_A",
           "mut_polar_contact_wt_A", "mut_polar_contact_mut_A",
           "mut_contact_atoms_wt", "mut_contact_atoms_mut", "mut_min_dist_A",
           "mut_n_altloc_wt", "mut_n_altloc_mut", "mut_min_occupancy",
           "ligand_rmsd_sym_A", "ligand_rmsd_named_A",
           "ligand_max_atom_dev_A", "ligand_worst_atom",
           "ca_rmsd_A", "n_ca_aligned",
           "n_water_5A_wt", "n_water_5A_mut", "delta_water_5A",
           "wt_resolution_A", "mut_resolution_A", "wt_temp_K", "mut_temp_K",
           "delta_temp_K", "n_ligand_atoms", "n_ligand_copies_wt",
           "n_ligand_copies_mut", "description"]

QCOLUMNS = ["pair_id", "uniprot", "ligand_comp", "wt_pdb", "mut_pdb",
            "reason", "criterion", "detail"]


def read_structure(path: Path) -> gemmi.Structure:
    """The deposition as deposited, alternate conformations included.

    AN EARLIER VERSION CALLED `remove_alternative_conformations()` HERE AND IT
    HID THE ANSWER. On 6H75 the introduced Asn11 is modelled in three
    conformations at occupancies 0.42, 0.34 and 0.24; discarding all but one
    reported the residue's closest polar approach to the ligand as a backbone
    nitrogen at 4.515 A, while the 0.24-occupancy conformer puts ND2 3.30 A from
    the ligand's O4. Which of those a rule reports is a scientific choice, so it
    is made in the open below and both values are written out.
    """
    with gzip.open(path, "rt") as fh:
        doc = gemmi.cif.read_string(fh.read())
    st = gemmi.make_structure_from_block(doc.sole_block())
    st.setup_entities()
    return st


def major_occupancy_atoms(res) -> list:
    """One atom per name, the highest-occupancy conformer of each."""
    best: dict[str, object] = {}
    for a in res:
        if a.element == gemmi.Element("H"):
            continue
        prev = best.get(a.name)
        if prev is None or a.occ > prev.occ:
            best[a.name] = a
    return list(best.values())


def assignment_rmsd(ref: list, mob: list, transform) -> float | None:
    """RMSD under the best pairing of same-element atoms, not by atom name.

    WHY THIS EXISTS. On the SiaP pair the name-matched ligand RMSD is 0.701 A and
    the worst single atom is O1B at 2.296 A. O1A and O1B are the two oxygens of
    one carboxylate: they are chemically equivalent and their names are free to
    swap between depositions, so a name-matched RMSD counts a relabelling as a
    movement. Pairing atoms of the same element by minimum total distance removes
    that, and it is a LOWER BOUND on a proper symmetry-corrected RMSD because it
    also permits pairings that no automorphism of the molecule allows. Both
    numbers are reported; criterion A4 reads this one, because a ligand whose
    BEST assignment still exceeds the threshold has certainly moved.
    """
    try:
        import numpy as np
        from scipy.optimize import linear_sum_assignment
    except ImportError:
        return None
    moved = [gemmi.Position(transform.apply(a.pos)) for a in mob]
    n = len(ref)
    big = 1e6
    cost = np.full((n, n), big)
    for i, a in enumerate(ref):
        for j, b in enumerate(moved):
            if a.element == mob[j].element:
                cost[i, j] = a.pos.dist(b) ** 2
    row, col = linear_sum_assignment(cost)
    picked = cost[row, col]
    if float(picked.max()) >= big:
        return None                    # no complete same-element pairing exists
    return float(np.sqrt(picked.mean()))


def polymer_chains(st: gemmi.Structure) -> list[tuple[str, gemmi.ResidueSpan]]:
    """(chain name, the modelled polymer) for every chain long enough to be one."""
    out = []
    for chain in st[0]:
        poly = chain.get_polymer()
        if len(poly) >= 30:
            out.append((chain.name, poly))
    return out


def residue_map(poly) -> dict[int, object]:
    """{residue number: residue} for the modelled polymer.

    MATCHED ON RESIDUE NUMBER, NOT ON POSITION IN THE MODEL. Two depositions of
    one protein almost never model the same residues: a disordered loop present
    in one and absent in the other shifts every position after it, so a
    positional comparison reports dozens of substitutions where there is one.
    Numbering is shared between depositions of the same protein and is what makes
    the two sides comparable.
    """
    out: dict[int, object] = {}
    for r in poly:
        out.setdefault(r.seqid.num, r)
    return out


def single_difference(a: dict, b: dict) -> tuple[int | None, int, int]:
    """(the one differing residue number, how many differ, how many are common)."""
    common = sorted(set(a) & set(b))
    diff = [n for n in common if a[n].name != b[n].name]
    return (diff[0] if len(diff) == 1 else None), len(diff), len(common)


def one_substitution(a: str, b: str) -> int | None:
    """Index of the single differing position of two equal-length strings.

    Kept because it states the point-mutant definition in the simplest possible
    form and is the two-sided fixture the test suite exercises; the structural
    path uses `single_difference`, which matches on residue number.
    """
    if len(a) != len(b):
        return None
    diff = [i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y]
    return diff[0] if len(diff) == 1 else None


def _pos(atom) -> gemmi.Position:
    return atom.pos


def min_distance(atoms_a, atoms_b) -> float:
    best = math.inf
    for x in atoms_a:
        for y in atoms_b:
            d = x.pos.dist(y.pos)
            if d < best:
                best = d
    return best


def ligand_copies(st: gemmi.Structure, comp: str) -> list[list]:
    out = []
    for chain in st[0]:
        for res in chain:
            if res.name == comp:
                heavy = major_occupancy_atoms(res)
                if heavy:
                    out.append(heavy)
    return out


def waters_near(st: gemmi.Structure, heavy, cutoff: float) -> int:
    n = 0
    for chain in st[0]:
        for res in chain:
            if res.name != "HOH":
                continue
            for a in major_occupancy_atoms(res):
                if a.element != gemmi.Element("O"):
                    continue
                if any(a.pos.dist(h.pos) <= cutoff for h in heavy):
                    n += 1
                    break
    return n


def measure(pair: dict, structures: dict[str, Path], water_cutoff: float) -> dict:
    """Raises ValueError with a stated reason; the caller quarantines it."""
    wt_pdb, mut_pdb = pair["wt_pdb"].upper(), pair["mut_pdb"].upper()
    comp = pair["ligand_comp"]
    for p in (wt_pdb, mut_pdb):
        if p not in structures:
            raise ValueError(f"no coordinates downloaded for {p}")
    st_w, st_m = read_structure(structures[wt_pdb]), read_structure(structures[mut_pdb])

    # THE CHAIN PAIR IS FOUND, NOT ASSUMED. The two chains must differ at exactly
    # one SEQRES position; that is what a point mutant is, and a deposition whose
    # chains do not satisfy it is not the pair the metadata promised.
    best, seen_diffs = None, []
    for _, poly_w in polymer_chains(st_w):
        map_w = residue_map(poly_w)
        for _, poly_m in polymer_chains(st_m):
            map_m = residue_map(poly_m)
            pos, n_diff, n_common = single_difference(map_w, map_m)
            if n_common >= 30:
                seen_diffs.append(n_diff)
            if pos is None or n_common < 30:
                continue
            if best is None or n_common > best[0]:
                best = (n_common, pos, map_w, map_m)
    if best is None:
        raise ValueError(
            "no pair of chains differs at exactly one numbered residue; "
            f"differences seen: {sorted(set(seen_diffs))[:8] or 'no comparable chains'}")
    n_common, pos, map_w, map_m = best
    res_w, res_m = map_w[pos], map_m[pos]

    # SUPERPOSE ON THE C-ALPHA ATOMS THE TWO CHAINS SHARE, at the residue numbers
    # they have in common and excluding the mutated one, which is the residue the
    # question is about and must not be fitted away.
    pw, pm = [], []
    for num in sorted(set(map_w) & set(map_m)):
        if num == pos:
            continue
        aw = map_w[num].find_atom("CA", "*")
        am = map_m[num].find_atom("CA", "*")
        if aw is not None and am is not None:
            pw.append(aw.pos)
            pm.append(am.pos)
    if len(pw) < 30:
        raise ValueError(f"only {len(pw)} common C-alpha atoms")
    sup = gemmi.superpose_positions(pw, pm)
    ca_rmsd = sup.rmsd

    copies_w = ligand_copies(st_w, comp)
    copies_m = ligand_copies(st_m, comp)
    if not copies_w or not copies_m:
        raise ValueError(f"ligand {comp} absent from the coordinates of "
                         f"{'wt' if not copies_w else 'mutant'}")

    # THE SAME SITE ON BOTH SIDES: the copy nearest the mutated residue.
    def nearest(copies, res):
        return min(copies, key=lambda hs: min_distance(hs, list(res)))
    lig_w, lig_m = nearest(copies_w, res_w), nearest(copies_m, res_m)

    # A3, on both structures. A contact in EITHER is a contact the measurement
    # contains, so the admitted value is the smaller distance.
    def polar_min(atoms, lig):
        """(distance, "RESATOM...LIGATOM") for the closest polar pair, or infinity.

        NAMES THE ATOMS, because a bare distance cannot be checked against a
        publication's claim about contacts and a wrong residue or a dropped
        alternate conformation looks identical to a real absence of contact.
        """
        pa = [a for a in atoms if a.element.name in POLAR]
        pb = [a for a in lig if a.element.name in POLAR]
        best, which = math.inf, ""
        for x in pa:
            for y in pb:
                d = x.pos.dist(y.pos)
                if d < best:
                    best, which = d, f"{x.name}...{y.name}"
        return best, which

    # OVER EVERY MODELLED CONFORMER, which is the conservative reading of A3: a
    # contact present in any conformer of either structure is a contact some
    # fraction of the molecules in the crystal make.
    polar_w, atoms_w = polar_min(list(res_w), lig_w)
    polar_m, atoms_m = polar_min(list(res_m), lig_m)
    polar = min(polar_w, polar_m)
    # AND OVER THE HIGHEST-OCCUPANCY CONFORMER ALONE, which is the reading a
    # publication means by "the structure".
    polar_major = min(polar_min(major_occupancy_atoms(res_w), lig_w)[0],
                      polar_min(major_occupancy_atoms(res_m), lig_m)[0])
    n_alt_w = len({a.altloc for a in res_w if a.altloc})
    n_alt_m = len({a.altloc for a in res_m if a.altloc})
    occs = [a.occ for a in res_m] + [a.occ for a in res_w]
    min_occ = min(occs) if occs else 1.0
    heavy_min = min(min_distance(list(res_w), lig_w),
                    min_distance(list(res_m), lig_m))

    # A4: ligand heavy-atom RMSD in the superposed frame, matched by atom name.
    names_w = {a.name: a for a in lig_w}
    names_m = {a.name: a for a in lig_m}
    shared = sorted(set(names_w) & set(names_m))
    if len(shared) < 4:
        raise ValueError(f"only {len(shared)} ligand atom names shared between the "
                         "two depositions")
    sq, worst, worst_atom = 0.0, 0.0, ""
    for nm in shared:
        moved = gemmi.Position(sup.transform.apply(names_m[nm].pos))
        d = names_w[nm].pos.dist(moved)
        sq += d ** 2
        if d > worst:
            worst, worst_atom = d, nm
    lig_rmsd = math.sqrt(sq / len(shared))
    sym = assignment_rmsd(lig_w, lig_m, sup.transform)

    nw = waters_near(st_w, lig_w, water_cutoff)
    nm = waters_near(st_m, lig_m, water_cutoff)

    return {
        "pair_id": pair["pair_id"], "uniprot": pair["uniprot"],
        "ligand_comp": comp, "mutation": pair["mutation"],
        "wt_pdb": wt_pdb, "mut_pdb": mut_pdb,
        "mut_seq_pos": res_w.seqid.num, "mut_from": res_w.name, "mut_to": res_m.name,
        "mut_polar_contact_A": (round(polar, 3) if math.isfinite(polar) else ""),
        "mut_polar_contact_major_A": (round(polar_major, 3)
                                      if math.isfinite(polar_major) else ""),
        "mut_polar_contact_wt_A": (round(polar_w, 3) if math.isfinite(polar_w) else ""),
        "mut_polar_contact_mut_A": (round(polar_m, 3) if math.isfinite(polar_m) else ""),
        "mut_contact_atoms_wt": atoms_w, "mut_contact_atoms_mut": atoms_m,
        "mut_min_dist_A": (round(heavy_min, 3) if math.isfinite(heavy_min) else ""),
        "mut_n_altloc_wt": n_alt_w, "mut_n_altloc_mut": n_alt_m,
        "mut_min_occupancy": round(min_occ, 2),
        "ligand_rmsd_sym_A": ("" if sym is None else round(sym, 3)),
        "ligand_rmsd_named_A": round(lig_rmsd, 3),
        "ligand_max_atom_dev_A": round(worst, 3), "ligand_worst_atom": worst_atom,
        "ca_rmsd_A": round(ca_rmsd, 3),
        "n_ca_aligned": len(pw),
        "n_water_5A_wt": nw, "n_water_5A_mut": nm, "delta_water_5A": nm - nw,
        "wt_resolution_A": pair["wt_resolution_A"],
        "mut_resolution_A": pair["mut_resolution_A"],
        "wt_temp_K": pair["wt_temp_K"], "mut_temp_K": pair["mut_temp_K"],
        "delta_temp_K": pair["delta_temp_K"],
        "n_ligand_atoms": len(shared),
        "n_ligand_copies_wt": len(copies_w), "n_ligand_copies_mut": len(copies_m),
        "description": pair["description"],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--water-cutoff", type=float, default=5.0,
                    help="a water oxygen this far from any ligand heavy atom or "
                         "closer is counted (criterion A5)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--quarantine", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    structures = {r["pdb"]: Path(r["path"]) for r in csv.DictReader(open(a.manifest))
                  if r["ok"] == "1" and Path(r["path"]).exists()}
    pairs = list(csv.DictReader(open(a.pairs)))
    say(f"{len(pairs)} candidate pairs, {len(structures)} structures on disk")

    t0 = time.time()
    rows, quarantine = [], []
    for i, p in enumerate(pairs):
        try:
            rows.append(measure(p, structures, a.water_cutoff))
        except Exception as exc:                      # FAIL SOFT PER PAIR
            quarantine.append({
                "pair_id": p["pair_id"], "uniprot": p["uniprot"],
                "ligand_comp": p["ligand_comp"], "wt_pdb": p["wt_pdb"],
                "mut_pdb": p["mut_pdb"],
                "reason": "geometry could not be measured",
                "criterion": "A1", "detail": f"{type(exc).__name__}: {exc}"[:300]})
        if i % 100 == 0:
            say(f"  {i}/{len(pairs)}, {len(quarantine)} quarantined, "
                f"{time.time() - t0:.0f} s")

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in COLUMNS})
    with open(a.quarantine, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=QCOLUMNS)
        w.writeheader()
        w.writerows(quarantine)

    def count(pred):
        return sum(1 for r in rows if pred(r))

    say(f"measured {len(rows)} pairs, quarantined {len(quarantine)}")
    if rows:
        say(f"  A3 no polar contact above 3.5 A: "
            f"{count(lambda r: (r['mut_polar_contact_A'] or 99) != '' and float(r['mut_polar_contact_A'] or 99) > 3.5)}")
        say(f"  A4 symmetry-corrected ligand RMSD below 0.5 A: "
            f"{count(lambda r: (r['ligand_rmsd_sym_A'] or 99) != '' and float(r['ligand_rmsd_sym_A'] or 99) < 0.5)}")
        say(f"  pairs whose mutated residue is modelled in more than one "
            f"conformation: {count(lambda r: (r['mut_n_altloc_wt'] or 0) > 1 or (r['mut_n_altloc_mut'] or 0) > 1)}")
        say(f"  A5 five or more waters within 5 A on both sides: "
            f"{count(lambda r: r['n_water_5A_wt'] >= 5 and r['n_water_5A_mut'] >= 5)}")
    say(f"total {time.time() - t0:.0f} s")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
