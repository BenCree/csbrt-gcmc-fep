"""Two-sided tests for protonation_variant_spread receipt comparison."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import pvs_compare  # noqa: E402


def _write_receipt(root: Path, treatment: str, name: str, payload: dict) -> None:
    d = root / treatment
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{name}_protonation.json").write_text(json.dumps(payload))


def _base_payload(
    *,
    status: str = "ok",
    ph: float = 7.0,
    dyad_mode: str = "neutral",
    net_charge: int = -7,
    net_charge_sidechains: int = -7,
    net_charge_termini: int = 0,
    states: dict[str, str] | None = None,
) -> dict:
    return {
        "ph": ph,
        "dyad_mode": dyad_mode,
        "method": "pdb2pqr30 --ff=AMBER",
        "status": status,
        "excluded": False,
        "propka_ok": True,
        "net_charge": net_charge,
        "net_charge_sidechains": net_charge_sidechains,
        "net_charge_termini": net_charge_termini,
        "n_residues": 140,
        "his_ring_flips": [],
        "n_hydrogens": 1026,
        "states": states if states is not None else {"A:21": "HID", "A:71": "ASP", "A:104": "GLU"},
    }


def test_two_sided_identical_vs_differing_treatments(tmp_path: Path) -> None:
    """Identical treatment reads 0 difference; altered pH and ionpair read non-zero; bad status is quarantined."""
    root = tmp_path / "inputs"
    treatments = ["protonated", "protonated_ionpair", "protonated_ph50", "protonated_ph80", "protonated_propka"]

    # Structure S1: ph80 and propka identical to baseline; ph50 shifts 2 states and +2 charge; ionpair shifts 1 state, 0 charge.
    _write_receipt(root, "protonated", "S1", _base_payload())
    _write_receipt(root, "protonated_ph80", "S1", _base_payload(ph=8.0))
    _write_receipt(root, "protonated_propka", "S1", _base_payload())
    _write_receipt(
        root,
        "protonated_ph50",
        "S1",
        _base_payload(
            ph=5.0,
            net_charge=-5,
            net_charge_sidechains=-5,
            states={"A:21": "HID", "A:71": "ASH", "A:104": "GLH"},
        ),
    )
    _write_receipt(
        root,
        "protonated_ionpair",
        "S1",
        _base_payload(
            dyad_mode="ionpair",
            states={"A:21": "HIE", "A:71": "ASP", "A:104": "GLU"},
        ),
    )

    # Structure S2: validation_failed in all treatments -> must be quarantined, not compared.
    for t in treatments:
        _write_receipt(root, t, "S2", _base_payload(status="validation_failed"))

    # Structure S3: missing states -> must be quarantined for empty states.
    for t in treatments:
        _write_receipt(root, t, "S3", _base_payload(states={}))

    out_dir = tmp_path / "out"
    summary = pvs_compare.run_compare(
        root=str(root),
        treatments=treatments,
        out_structures=str(out_dir / "structures.csv"),
        out_pairs=str(out_dir / "pairs.csv"),
        out_quarantine=str(out_dir / "quarantine.csv"),
        out_by_structure=str(out_dir / "by_structure.csv"),
        out_figure=str(out_dir / "fig.png"),
        seed=42,
    )

    assert summary["by_structure_rows"] == 1
    assert summary["pair_rows"] == 10
    assert (out_dir / "fig.png").is_file()
    assert (out_dir / "fig.commentary.md").is_file()

    with open(out_dir / "by_structure.csv") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1
    r = rows[0]
    assert r["structure"] == "S1"
    assert r["self_any_state_differs"] == "0"
    assert r["self_n_states_differing"] == "0"
    assert r["ph80_any_state_differs"] == "0"
    assert r["propka_any_state_differs"] == "0"
    assert r["ph50_any_state_differs"] == "1"
    assert r["ph50_n_states_differing"] == "2"
    assert float(r["ph50_net_charge_diff"]) == 2.0
    assert float(r["ph50_parts_charge_diff"]) == 2.0
    assert r["ionpair_any_state_differs"] == "1"
    assert r["ionpair_n_states_differing"] == "1"
    assert float(r["ionpair_net_charge_diff"]) == 0.0

    with open(out_dir / "quarantine.csv") as fh:
        qrows = list(csv.DictReader(fh))
    q_structs = {qr["structure"] for qr in qrows}
    assert q_structs == {"S2", "S3"}
