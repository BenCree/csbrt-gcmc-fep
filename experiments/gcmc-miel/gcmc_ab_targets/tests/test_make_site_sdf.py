"""The site SDF decides where the GCMC sphere goes, so its centroid is the thing to test.

A sphere centred on the first ligand of a congeneric series is centred on whichever ligand the
benchmark wrote first. These tests pin that the union of the series is read, that hydrogens are
dropped, and that the record a column parser reads back has the atoms this one wrote.
"""
import sys

import pytest

sys.path.insert(0, "/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/scripts")
from make_site_sdf import heavy_atoms, write_record  # noqa: E402


def record(name, atoms):
    """A minimal V2000 record: (x, y, z, element) tuples."""
    head = f"{name}\n  test\n\n{len(atoms):3d}  0  0  0  0  0  0  0  0  0999 V2000\n"
    body = "".join(f"{x:10.4f}{y:10.4f}{z:10.4f} {el:<3s} 0  0  0  0  0  0  0  0  0  0  0  0\n"
                   for x, y, z, el in atoms)
    return head + body + "M  END\n$$$$\n"


def test_every_record_is_read_not_only_the_first():
    """THE POINT OF THE SCRIPT. Two ligands 10 A apart must give a centroid between them."""
    text = (record("lig1", [(0.0, 0.0, 0.0, "C"), (1.0, 0.0, 0.0, "C")])
            + record("lig2", [(10.0, 0.0, 0.0, "C"), (11.0, 0.0, 0.0, "C")]))
    atoms = heavy_atoms(text)
    assert len(atoms) == 4
    assert sum(a[0] for a in atoms) / 4 == pytest.approx(5.5)


def test_hydrogens_are_dropped():
    text = record("lig", [(0.0, 0.0, 0.0, "C"), (1.0, 0.0, 0.0, "H"), (2.0, 0.0, 0.0, "N")])
    atoms = heavy_atoms(text)
    assert [a[3] for a in atoms] == ["C", "N"]


def test_a_two_letter_element_survives_the_column_read():
    text = record("lig", [(0.0, 0.0, 0.0, "Cl"), (1.0, 0.0, 0.0, "C")])
    assert [a[3] for a in heavy_atoms(text)] == ["Cl", "C"]


def test_what_is_written_is_what_is_read_back():
    """The written record is parsed by the same column reader gcmc_apo.py uses."""
    atoms = [(1.234, -5.678, 9.012, "C"), (-3.0, 4.0, 0.5, "O")]
    back = heavy_atoms(write_record(atoms, "p38"))
    assert len(back) == 2
    for (x, y, z, el), (bx, by, bz, bel) in zip(atoms, back):
        assert (bx, by, bz) == pytest.approx((x, y, z), abs=1e-4)
        assert bel == el


def test_an_empty_input_reads_as_no_atoms():
    assert heavy_atoms("") == []
    assert heavy_atoms("\n\n\n") == []


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
