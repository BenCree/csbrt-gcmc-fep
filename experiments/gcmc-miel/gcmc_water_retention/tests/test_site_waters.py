"""Two-sided tests for the B-factor tolerance, the water table and the retention ceiling.

The last of those is the one that changes what stage 2 may claim, and it is here rather than in a
notebook because it is a statistical fact about the measurement and not about any run: a water
that is perfectly retained, moving exactly as its own B-factor says it does, is within one sigma
of its deposited coordinate in only about a fifth of the frames. A retention claim written as "at
least half the frames within tolerance_A" would therefore be refuted by a perfect method.

    pytest tests -q        (seconds, CPU)
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT / "scripts"))

import cohort_sizing as cs  # noqa: E402
import site_waters as sw  # noqa: E402
from site_waters import placement  # noqa: E402


# --------------------------------------------------------------- the tolerance and its source
def test_b_to_u_is_the_wwpdb_definition():
    """KNOWN ANSWER. The wwPDB mmCIF dictionary defines the B column as Bij = 8 pi^2 Uij
    (_atom_site.B_iso_or_equiv, ref. Fischer & Tillmanns 1988, Acta Cryst. C44 775-776), so
    u = sqrt(B / (8 pi^2)). The two values the project owner quoted are the fixture."""
    assert sw.b_to_u(30.0) == pytest.approx(0.6164, abs=5e-4)
    assert sw.b_to_u(60.0) == pytest.approx(0.8717, abs=5e-4)
    assert sw.b_to_u(8 * math.pi ** 2) == pytest.approx(1.0), "B = 8 pi^2 is exactly u = 1 A"


def test_b_to_u_is_monotonic_and_safe_at_the_edges():
    """THE OTHER SIDE: a smeared water must get a wider tolerance than a sharp one, and a
    zero or negative B (which deposited files do contain) must not raise."""
    assert sw.b_to_u(10.0) < sw.b_to_u(30.0) < sw.b_to_u(80.0)
    assert sw.b_to_u(0.0) == 0.0
    assert sw.b_to_u(-1.0) == 0.0


def test_a_perfectly_retained_water_is_within_one_sigma_only_a_fifth_of_the_time():
    """THE CEILING ON ANY RETENTION CLAIM, and the reason stage 2 cannot ask for a high share of
    frames inside tolerance_A.

    A water whose displacement is exactly what its B-factor describes is an isotropic three
    dimensional Gaussian with per-axis standard deviation u. The distance from its mean is then
    u times a chi variable with three degrees of freedom, so the share of frames within radius
    k * u is P(chi_3 <= k): 0.199 at k = 1, 0.608 at k = sqrt(3) (the radial root mean square
    displacement) and 0.739 at k = 2. Measured here by simulation with a declared seed rather
    than asserted, and checked against the closed form.
    """
    rng = np.random.default_rng(20261113)
    u = 0.7
    d = np.linalg.norm(rng.normal(scale=u, size=(400_000, 3)), axis=1)
    closed = {1.0: 0.19875, math.sqrt(3): 0.60853, 2.0: 0.73854}
    for k, expected in closed.items():
        assert (d <= k * u).mean() == pytest.approx(expected, abs=0.004)
    assert closed[1.0] < 0.5, ("a claim of 'at least half the frames within tolerance_A' would be "
                               "refuted by a perfect water, which is a fact about the geometry")


def test_the_ceiling_does_not_depend_on_b():
    """The share within k sigma is scale free, so the ceiling is the same for a sharp water and a
    smeared one. That is what lets one claim cover a cohort with a range of B-factors."""
    rng = np.random.default_rng(7)
    for u in (0.4, 0.7, 1.1):
        d = np.linalg.norm(rng.normal(scale=u, size=(200_000, 3)), axis=1)
        assert (d <= u).mean() == pytest.approx(0.19875, abs=0.005)


# --------------------------------------------------------------- reading the deposited entry
def pdb_water(serial, resi, x, y, z, occ=1.00, b=30.0, name=" O  ", resn="HOH", altloc=" "):
    return (f"HETATM{serial:5d} {name}{altloc}{resn:>3s} A{resi:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}          O  \n")


def test_occupancy_and_b_are_read_from_the_columns_they_live_in(tmp_path):
    """The occupancy column is the one the owner's weighting needs and placement.read_pdb_atoms
    does not carry it, so it is taken from the raw line that parser keeps. Both halves are pinned
    here: a half-occupied water must read 0.50, not 1.00."""
    p = tmp_path / "e.pdb"
    p.write_text(pdb_water(1, 101, 1.0, 2.0, 3.0, occ=0.50, b=42.0)
                 + pdb_water(2, 102, 4.0, 5.0, 6.0, occ=1.00, b=20.0)
                 + "ATOM      3  CA  ALA A   2       0.000   0.000   0.000  1.00 10.00           C\n")
    w = sw.waters_with_occupancy(p)
    assert len(w) == 2
    assert list(w.occupancy) == [0.5, 1.0]
    assert list(w.b) == [42.0, 20.0]
    assert list(w.water) == ["A101", "A102"]


def test_an_alternate_location_is_identified_not_merged(tmp_path):
    """Two altlocs of one water are two rows with distinct ids, so neither is silently dropped
    and the exclusion can name which."""
    p = tmp_path / "e.pdb"
    p.write_text(pdb_water(1, 101, 1.0, 2.0, 3.0, occ=0.5, altloc="A")
                 + pdb_water(2, 101, 1.4, 2.0, 3.0, occ=0.5, altloc="B"))
    w = sw.waters_with_occupancy(p)
    assert sorted(w.water) == ["A101_A", "A101_B"]


def test_only_water_oxygens_are_read(tmp_path):
    p = tmp_path / "e.pdb"
    p.write_text(pdb_water(1, 101, 1.0, 2.0, 3.0)
                 + "HETATM    2  H1  HOH A 101       1.500   2.000   3.000  1.00 30.00           H\n"
                 + "HETATM    3  S   SO4 A 200       9.000   9.000   9.000  1.00 30.00           S\n")
    assert len(sw.waters_with_occupancy(p)) == 1


def test_the_resolution_is_read_and_a_file_without_one_does_not_raise():
    assert sw.resolution_of("REMARK   2 RESOLUTION.    1.47 ANGSTROMS.\n") == pytest.approx(1.47)
    assert sw.resolution_of("REMARK   2 RESOLUTION. NOT APPLICABLE.\n") is None


# --------------------------------------------------------------- the ligand of the entry
def test_the_largest_non_water_hetatm_residue_is_taken_as_the_ligand(tmp_path):
    """Two-sided: the real ligand must win over a sodium ion and over a modified residue with
    fewer atoms, which is the 2ZFF case (53U with 26 atoms against TYS with 16)."""
    pd = pytest.importorskip("pandas")
    lines = "".join(
        f"HETATM{i:5d}  C   LIG A 900    {i:8.3f}   0.000   0.000  1.00 20.00           C  \n"
        for i in range(1, 11))
    lines += "HETATM  900 NA    NA A 901       9.000   0.000   0.000  1.00 20.00          NA  \n"
    lines += "".join(
        f"HETATM{900 + i:5d}  C   TYS A 50     {i:8.3f}   5.000   0.000  1.00 20.00           C  \n"
        for i in range(1, 6))
    p = tmp_path / "e.pdb"
    p.write_text(lines)
    key, xyz = cs.ligand_of(placement.read_pdb_atoms(p))
    assert key.startswith("LIG")
    assert len(xyz) == 10


def test_an_entry_with_no_ligand_returns_nothing_rather_than_raising(tmp_path):
    p = tmp_path / "e.pdb"
    p.write_text(pdb_water(1, 101, 1.0, 2.0, 3.0))
    key, xyz = cs.ligand_of(placement.read_pdb_atoms(p))
    assert key == "" and len(xyz) == 0


# --------------------------------------------------------------- the real tables
def test_every_site_water_of_the_three_targets_is_usable():
    """Not a fixture: the cohort stage 2 would seed. Each water inside the sphere must sit in a
    neighbourhood that did not move between the entry and the prepared receptor, or its deposited
    coordinate is a position in a structure the simulation is not running."""
    pd = pytest.importorskip("pandas")
    for t in ("p38", "tyk2", "thrombin"):
        f = EXPERIMENT / "data" / f"site_waters_in_sphere_{t}.csv"
        if not f.exists():
            pytest.skip(f"{t}: table not built yet")
        df = pd.read_csv(f)
        assert len(df) > 0, f"{t}: no water in the sphere"
        assert df.local_env_ok.all(), f"{t}: a seedable water sits in a neighbourhood that moved"
        assert (df.tolerance_A > 0).all()
        assert (df.occupancy > 0).all()


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
