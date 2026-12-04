"""Two-sided tests for FEP leg frame verification and placement clash guards."""

from __future__ import annotations

import importlib.util
import sys
import types
from pathlib import Path

import numpy as np
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def _load_prepare_fep():
    if "BioSimSpace" not in sys.modules:
        stub = types.ModuleType("BioSimSpace")
        sys.modules["BioSimSpace"] = stub
    spec = importlib.util.spec_from_file_location("prepare_fep", SRC_DIR / "prepare_fep.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


PF = _load_prepare_fep()


class _Scalar:
    def __init__(self, val: float) -> None:
        self._val = val

    def angstroms(self):
        return self

    def value(self) -> float:
        return self._val


class _Vec:
    def __init__(self, x: float, y: float, z: float) -> None:
        self._x = x
        self._y = y
        self._z = z

    def x(self):
        return _Scalar(self._x)

    def y(self):
        return _Scalar(self._y)

    def z(self):
        return _Scalar(self._z)


class _Element:
    def __init__(self, z: int) -> None:
        self._z = z

    def num_protons(self) -> int:
        return self._z


class _FakeSireAtom:
    def __init__(self, props: dict) -> None:
        self._props = props

    def property(self, name: str):
        return self._props[name]


class _FakeSireObj:
    def __init__(self, atoms: list[_FakeSireAtom]) -> None:
        self._atoms = atoms

    def atoms(self):
        return self._atoms


class _FakeBssAtom:
    def __init__(self, xyz: tuple[float, float, float]) -> None:
        self._vec = _Vec(*xyz)

    def coordinates(self):
        return self._vec


class _FakeMolecule:
    def __init__(self, coords: list[tuple[float, float, float]], *, perturbable: bool = False) -> None:
        self._coords = coords
        self._perturbable = perturbable
        if perturbable:
            self._sire_object = _FakeSireObj(
                [
                    _FakeSireAtom({"coordinates0": _Vec(*xyz), "element0": _Element(6)})
                    for xyz in coords
                ]
            )
        else:
            self._sire_object = _FakeSireObj(
                [_FakeSireAtom({"coordinates": _Vec(*xyz)}) for xyz in coords]
            )

    def isPerturbable(self) -> bool:
        return self._perturbable

    def getAtoms(self):
        return [_FakeBssAtom(xyz) for xyz in self._coords]

    def _toRegularMolecule(self, *, is_lambda1: bool = False):
        return _FakeMolecule(self._coords, perturbable=False)


class _FakeSystem:
    def __init__(self, molecules: list[_FakeMolecule]) -> None:
        self._molecules = molecules

    def getMolecules(self):
        return self._molecules


def test_verify_leg_frame_accepts_aligned_and_rejects_shifted():
    merged = _FakeMolecule([(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)], perturbable=True)
    offset = PF.verify_leg_frame("free", merged, (1.0, 0.0, 0.0), tolerance=1.0)
    assert offset == pytest.approx(0.0)

    with pytest.raises(RuntimeError, match="above the .* tolerance"):
        PF.verify_leg_frame("free", merged, (13.5, 0.0, 0.0), tolerance=1.0)


def test_check_ligand_placement_accepts_cavity_and_rejects_buried():
    lig = _FakeMolecule([(0.0, 0.0, 0.0), (1.4, 0.0, 0.0), (0.0, 1.4, 0.0)], perturbable=True)
    clean_water = _FakeMolecule([(5.0, 0.0, 0.0), (5.0, 1.0, 0.0)], perturbable=False)
    res = PF.check_ligand_placement(_FakeSystem([lig, clean_water]), "free")
    assert res["buried_fraction"] == 0.0
    assert res["closest_contact_angstrom"] > 2.0

    clashing_water = _FakeMolecule([(0.1, 0.0, 0.0), (1.3, 0.0, 0.0), (0.0, 1.3, 0.0)], perturbable=False)
    with pytest.raises(RuntimeError, match="overlaps its box"):
        PF.check_ligand_placement(_FakeSystem([lig, clashing_water]), "free")
