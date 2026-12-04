#!/usr/bin/env python3
"""Compatibility wrapper delegating EV71 preparation to ``prepare_system.py``."""

from __future__ import annotations

from prepare_system import (  # noqa: F401
    AMBER_CHARGE_ROUNDING_TOLERANCE,
    AMBER_PROTONATION_VARIANTS,
    LIGAND_POSE_RMSD_TOLERANCE_ANGSTROM,
    RECEPTOR_NORMALIZATION_VERSION,
    SAFE_PREFIX,
    STANDARD_AMINO_ACIDS,
    WATER_NAMES,
    amber_audit,
    ambertools_provenance,
    executable,
    ligand_amber_audit,
    ligand_chemistry_audit,
    ligand_record,
    main as _prepare_system_main,
    normalize_receptor,
    options,
    proper_kabsch_rmsd,
    run,
    sqm_succeeded,
    tleap_succeeded,
)


def main(argv: list[str] | None = None) -> None:
    """Run ``prepare_system.main`` with ``unseeded_dry`` as the legacy default."""
    _prepare_system_main(argv, default_water_mode="unseeded_dry")


if __name__ == "__main__":
    main()
