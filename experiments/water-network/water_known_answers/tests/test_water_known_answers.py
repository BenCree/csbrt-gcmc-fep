"""Two-sided fixtures: every check here fails on known-bad and passes on known-good.

A test written knowing the answer tests the answer, so these were written beside
the scripts and not after the census ran. Each one names the defect it exists to
catch.
"""
from __future__ import annotations

import csv
import math
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
sys.path.insert(0, str(PROJ))

import build_cohort            # noqa: E402
import census_rcsb             # noqa: E402
import measure_pairs           # noqa: E402
import power_statement as pw   # noqa: E402

PY = sys.executable


# --------------------------------------------------------------------------
# The estimator, both ways round.
# --------------------------------------------------------------------------

def test_spearman_perfect_reversed_and_tied():
    assert pw.spearman([1, 2, 3, 4], [10, 20, 30, 40]) == pytest.approx(1.0)
    assert pw.spearman([1, 2, 3, 4], [40, 30, 20, 10]) == pytest.approx(-1.0)
    # A CONSTANT COLUMN HAS NO CORRELATION. Returning 0.0 would read as "no
    # relationship", which is a conclusion nobody earned.
    assert pw.spearman([1, 2, 3, 4], [7, 7, 7, 7]) is None
    assert pw.spearman([1, 2], [1, 2]) is None            # n < 3


def test_spearman_is_rank_based_not_linear():
    """Monotone but curved must come back at 1.0; Pearson would not."""
    xs = [1, 2, 3, 4, 5]
    ys = [1, 4, 9, 16, 25]
    assert pw.spearman(xs, ys) == pytest.approx(1.0)


# --------------------------------------------------------------------------
# The power statement. These are the numbers the whole conclusion rests on, so
# they are checked against values derived by hand rather than against themselves.
# --------------------------------------------------------------------------

def test_exact_min_p_matches_the_factorial_by_enumeration():
    # rho = 1 is attained by exactly one of the n! orderings, so p = 2/n!.
    assert pw.exact_min_p(3) == pytest.approx(2 / 6)
    assert pw.exact_min_p(4) == pytest.approx(2 / 24)
    assert pw.exact_min_p(5) == pytest.approx(2 / 120)
    # THE LOAD-BEARING FACT OF THIS PROJECT, stated as a test: four units cannot
    # reach 0.05 and five can.
    assert pw.exact_min_p(4) > 0.05
    assert pw.exact_min_p(5) < 0.05


def test_ci_width_shrinks_with_more_units():
    import random
    rng = random.Random(1)
    wide = pw.ci_width(4, 0.8, rng)
    narrow = pw.ci_width(20, 0.8, rng)
    assert wide > narrow
    # A four-unit interval must exceed claimcheck's informativeness threshold,
    # which is the claim the power figure makes.
    assert wide > 1.0


# --------------------------------------------------------------------------
# Point-mutant detection. The census promises a point mutant; this is what
# checks it on the coordinates.
# --------------------------------------------------------------------------

def test_one_substitution_two_sided():
    assert measure_pairs.one_substitution("ACDEF", "ACNEF") == 2   # known good
    assert measure_pairs.one_substitution("ACDEF", "ACDEF") is None  # identical
    assert measure_pairs.one_substitution("ACDEF", "ACNEG") is None  # two changes
    assert measure_pairs.one_substitution("ACDEF", "ACDE") is None   # length


class _Res:
    def __init__(self, name):
        self.name = name


def test_single_difference_matches_on_number_not_position():
    """The defect this exists to catch: a disordered loop shifting every position.

    Chain B is missing residues 12 and 13. Compared positionally it looks like
    dozens of substitutions; compared by residue number it is one.
    """
    a = {n: _Res(nm) for n, nm in
         zip(range(10, 20), "ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA".split(),
             strict=True)}
    b = {n: _Res("ALA") for n in range(10, 20) if n not in (12, 13)}
    b[11] = _Res("ASN")                                   # the one real mutation
    pos, n_diff, n_common = measure_pairs.single_difference(a, b)
    assert (pos, n_diff, n_common) == (11, 1, 8)

    b[15] = _Res("GLY")                                   # known bad: two changes
    pos, n_diff, _ = measure_pairs.single_difference(a, b)
    assert pos is None and n_diff == 2

    same = {n: _Res("ALA") for n in range(10, 20)}         # known bad: identical
    assert measure_pairs.single_difference(a, same)[0] is None


# --------------------------------------------------------------------------
# The ligand filter. A pipeline that treats glycerol as a ligand finds thousands
# of pairs and none of them mean anything.
# --------------------------------------------------------------------------

def _entity(ligands, mutation_count=0):
    return {
        "rcsb_id": "1ABC_1",
        "entity_poly": {"rcsb_mutation_count": mutation_count,
                        "rcsb_sample_sequence_length": 200,
                        "rcsb_entity_polymer_type": "Protein"},
        "rcsb_polymer_entity": {"pdbx_mutation": "", "pdbx_description": "x"},
        "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": ["P00000"]},
        "entry": {"rcsb_id": "1ABC", "diffrn": [{"ambient_temp": "100"}],
                  "rcsb_entry_info": {"resolution_combined": [1.5],
                                      "deposited_solvent_atom_count": 300,
                                      "deposited_polymer_monomer_count": 200},
                  "nonpolymer_entities": [
                      {"nonpolymer_comp": {"chem_comp": {"id": cid,
                                                         "formula_weight": mw}}}
                      for cid, mw in ligands]},
    }


def test_additives_are_not_ligands():
    glycerol_only = census_rcsb.flatten(_entity([("GOL", 92.09)]), 150.0)
    assert glycerol_only["ligands"] == ""          # known bad
    real = census_rcsb.flatten(_entity([("GOL", 92.09), ("SLB", 309.3)]), 150.0)
    assert real["ligands"] == "SLB"                # known good, additive dropped


def test_non_protein_entities_are_skipped():
    e = _entity([("SLB", 309.3)])
    e["entity_poly"]["rcsb_entity_polymer_type"] = "DNA"
    assert census_rcsb.flatten(e, 150.0) is None


def test_water_per_residue_is_normalised():
    r = census_rcsb.flatten(_entity([("SLB", 309.3)]), 150.0)
    assert r["water_per_residue"] == pytest.approx(300 / 200)


# --------------------------------------------------------------------------
# The funnel, end to end on synthetic rows with a KNOWN answer: one pair that
# must be admitted and one per criterion that must not.
# --------------------------------------------------------------------------

GEOM_COLS = measure_pairs.COLUMNS


def _geom_row(pair_id, wt, mut, polar, lig_rmsd, ca_rmsd, nw, nm):
    r = {c: "" for c in GEOM_COLS}
    r.update({"pair_id": pair_id, "uniprot": "P0", "ligand_comp": "LIG",
              "mutation": "A11N", "wt_pdb": wt, "mut_pdb": mut,
              "mut_polar_contact_A": polar, "mut_min_dist_A": polar,
              "mut_polar_contact_major_A": polar,
              "ligand_rmsd_sym_A": lig_rmsd, "ligand_rmsd_named_A": lig_rmsd,
              "ca_rmsd_A": ca_rmsd,
              "n_water_5A_wt": nw, "n_water_5A_mut": nm, "delta_temp_K": 0,
              "wt_resolution_A": 1.5, "mut_resolution_A": 1.6,
              "wt_temp_K": 290, "mut_temp_K": 290, "description": "d"})
    return r


def _lit_row(system, wt, mut, ddg, waters):
    return {"system": system, "protein": "P", "publication": "pub", "doi": "10.0/x",
            "assay": "ITC", "assay_temp_k": "298", "ligand_comp": "LIG",
            "mutation": "A11N", "wt_pdb": wt, "mut_pdb": mut,
            "measured_ddg_kcal": ddg, "ddg_convention": "mut_minus_wt",
            "n_waters_implicated": waters, "criterion_failed": "", "note": ""}


def test_funnel_admits_the_good_pair_and_names_the_criterion_for_each_bad_one(tmp_path):
    geom = tmp_path / "geom.csv"
    lit = tmp_path / "lit.csv"
    rows = [
        _geom_row("good", "1AAA", "1AAB", 6.0, 0.12, 0.30, 20, 21),   # admitted
        _geom_row("contact", "2AAA", "2AAB", 3.0, 0.12, 0.30, 20, 21),  # A3
        _geom_row("pose", "3AAA", "3AAB", 6.0, 1.40, 0.30, 20, 21),     # A4
        _geom_row("dry", "4AAA", "4AAB", 6.0, 0.12, 0.30, 2, 21),       # A5
        _geom_row("nolit", "5AAA", "5AAB", 6.0, 0.12, 0.30, 20, 21),    # A2
        _geom_row("nowat", "6AAA", "6AAB", 6.0, 0.12, 0.30, 20, 21),    # A6
    ]
    with open(geom, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=GEOM_COLS)
        w.writeheader()
        w.writerows(rows)
    lit_rows = [
        _lit_row("good_system", "1AAA", "1AAB", "4.4", "1"),
        _lit_row("contact_system", "2AAA", "2AAB", "4.4", "1"),
        _lit_row("pose_system", "3AAA", "3AAB", "4.4", "1"),
        _lit_row("dry_system", "4AAA", "4AAB", "4.4", "1"),
        _lit_row("nowat_system", "6AAA", "6AAB", "4.4", ""),
    ]
    with open(lit, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(lit_rows[0]))
        w.writeheader()
        w.writerows(lit_rows)

    out, quar, funnel, rep = (tmp_path / n for n in
                              ("cohort.csv", "q.csv", "f.csv", "r.txt"))
    rc = subprocess.run(
        [PY, str(PROJ / "build_cohort.py"), "--geometry", str(geom),
         "--literature", str(lit), "--polar-cutoff", "3.5", "--ligand-rmsd", "0.5",
         "--ca-rmsd", "1.0", "--min-waters", "5", "--out", str(out),
         "--candidates", str(tmp_path / "cand.csv"),
         "--quarantine", str(quar), "--funnel", str(funnel), "--report", str(rep)],
        capture_output=True, text=True)
    assert rc.returncode == 0, rc.stderr

    admitted = list(csv.DictReader(open(out)))
    by_id = {r["pair_id"]: r for r in admitted}
    # A3 AND A7 ARE VERDICT COLUMNS, NOT FILTERS. The pair with a polar contact
    # stays in the table carrying `a3_strict_pass = 0`, because a file with a
    # header and no rows cannot be adjudicated: `claimcheck.relate` refuses to
    # load one, so the claims would go unchecked rather than `unverifiable`.
    assert sorted(by_id) == ["contact", "good"]
    assert by_id["good"]["measured_ddg_kcal"] == "4.4"
    assert by_id["good"]["a3_strict_pass"] == "1"
    assert by_id["contact"]["a3_strict_pass"] == "0"
    # NOTHING IS EVER STRICTLY ADMITTED while water hydrogens are placed once.
    assert {r["admitted_strict"] for r in admitted} == {"0"}
    assert by_id["good"]["admitted_permissive"] == "1"
    # THE WATER TERM MUST STAY EMPTY. Filling it would calibrate an artefact,
    # and a test is the only thing that stops a later edit from doing it quietly.
    assert by_id["good"]["water_term_kcal"] == ""
    assert by_id["good"]["ratio_computed_over_measured"] == ""

    crits = {}
    for r in csv.DictReader(open(quar)):
        if r["pair_id"]:
            crits.setdefault(r["pair_id"], set()).add(r["criterion"])
    assert crits["pose"] == {"A4"}
    assert crits["dry"] == {"A5"}
    assert crits["nolit"] == {"A2"}
    assert crits["nowat"] == {"A6"}
    assert crits["contact"] == {"A3", "A7"}
    assert crits["good"] == {"A7"}

    funnel = list(csv.DictReader(open(tmp_path / "f.csv")))
    assert funnel[-1]["criterion"].startswith("A7")
    assert int(funnel[-1]["n_pairs_surviving"]) == 0


def test_funnel_counts_are_monotone(tmp_path):
    """A funnel that grows at a later stage is a join defect, not a result."""
    geom = tmp_path / "g.csv"
    lit = tmp_path / "l.csv"
    with open(geom, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=GEOM_COLS)
        w.writeheader()
        w.writerows([_geom_row(f"p{i}", f"{i}AAA", f"{i}AAB", 6.0, 0.1, 0.3, 20, 20)
                     for i in range(5)])
    with open(lit, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(_lit_row("s", "a", "b", "1", "1")))
        w.writeheader()
    out, quar, funnel, rep = (tmp_path / n for n in ("c.csv", "q.csv", "f.csv", "r.txt"))
    subprocess.run(
        [PY, str(PROJ / "build_cohort.py"), "--geometry", str(geom),
         "--literature", str(lit), "--polar-cutoff", "3.5", "--ligand-rmsd", "0.5",
         "--ca-rmsd", "1.0", "--min-waters", "5", "--out", str(out),
         "--candidates", str(tmp_path / "cand.csv"),
         "--quarantine", str(quar), "--funnel", str(funnel), "--report", str(rep)],
        check=True, capture_output=True, text=True)
    counts = [int(r["n_pairs_surviving"]) for r in csv.DictReader(open(funnel))]
    assert counts == sorted(counts, reverse=True)
    assert counts[0] == 5 and counts[-1] == 0


# --------------------------------------------------------------------------
# The declaration itself. A claim whose column does not exist is a claim nobody
# can check, and it fails silently as `unverifiable`.
# --------------------------------------------------------------------------

def test_every_declared_relationship_names_a_real_column():
    import tomllib
    ctx = tomllib.loads((PROJ / "context.toml").read_text())
    files = {d["id"]: d["files"][0] for d in ctx["datasets"]}
    known = {
        "entities": set(census_rcsb.COLUMNS),
        "pairs": set(measure_pairs.COLUMNS),
        "cohort": set(build_cohort.COLUMNS),
        "candidates": set(build_cohort.CANDCOLUMNS),
        "power": {"n_systems", "min_two_sided_p", "ci_width_median",
                  "interval_informative", "detectable_ratio_conditions",
                  "detectable_ratio_preparation", "tolerable_artifact_kcal",
                  "orientations_needed_per_structure", "gpu_hours_per_pair",
                  "gpu_hours_total", "detectable_log_ratio"},
    }
    for rel in ctx["relationships"]:
        for side in ("x", "y"):
            ds, col = rel[side].split(".", 1)
            assert ds in files, f"{rel['id']} names unknown dataset {ds}"
            if ds in known:
                assert col in known[ds], f"{rel['id']} names unknown column {col}"


def test_belief_table_is_present_and_closed():
    import tomllib
    ctx = tomllib.loads((PROJ / "context.toml").read_text())
    b = ctx["belief"]
    ids = {n["id"] for n in b["nodes"]}
    for e in b["edges"]:
        assert e["subject"] in ids and e["object"] in ids


def test_manual_datasets_carry_a_digest_that_matches():
    import hashlib
    import tomllib
    ctx = tomllib.loads((PROJ / "context.toml").read_text())
    for d in ctx["datasets"]:
        if d["origin"] != "manual":
            continue
        for f in d["files"]:
            blob = (PROJ / f).read_bytes()
            assert hashlib.sha256(blob).hexdigest() == d["sha256"], f


def test_small_cohorts_are_not_reported_as_precise():
    """The defect this exists to catch, found by running it.

    Spearman on three units lives on a four-point lattice and a bootstrap of
    three units lands on +1 almost every time, so a percentile interval of that
    distribution has width ZERO. The first version of the power table reported
    N = 3 as the smallest informative cohort because of it.
    """
    import random
    rng = random.Random(7)
    for n in (3, 4):
        assert pw.ci_width(n, 0.8, rng) == 2.0, n
    # And a cohort large enough for the estimator to take many values must not
    # be reported as degenerate.
    assert pw.ci_width(20, 0.8, rng) < 1.0
