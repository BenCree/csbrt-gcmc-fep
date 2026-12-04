"""Two-sided tests for OpenFE ligand_network.graphml parsing and validation."""

from __future__ import annotations

from pathlib import Path
import sys

import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from openfe_network import parse_openfe_graphml, plan_lomap_network  # noqa: E402

WATER_SET_ROOT = Path(
    "/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/"
    "industry_benchmarks/input_structures/prepared_structures/water_set"
)


@pytest.mark.skipif(not WATER_SET_ROOT.is_dir(), reason="IndustryBenchmarks2024 water_set absent")
def test_parse_openfe_graphml_brd4_and_thrombin():
    brd4 = parse_openfe_graphml(WATER_SET_ROOT / "brd4" / "ligand_network.graphml")
    assert len(brd4.nodes) == 8
    assert len(brd4.edges) == 8
    assert brd4.is_connected is True
    assert len(brd4.cycle_basis) >= 1
    assert all(node.charge_conserved for node in brd4.nodes.values())
    assert all(node.r_exp_dg is not None for node in brd4.nodes.values())
    assert all(edge.chg_diff == 0 for edge in brd4.edges)

    thrombin = parse_openfe_graphml(WATER_SET_ROOT / "thrombin" / "ligand_network.graphml")
    assert len(thrombin.nodes) == 21
    assert len(thrombin.edges) == 30
    assert thrombin.is_connected is True
    assert all(node.formal_charge == 1 for node in thrombin.nodes.values())
    assert all(edge.chg_diff == 0 for edge in thrombin.edges)


def test_parse_openfe_graphml_rejects_broken_edge_reference(tmp_path: Path):
    bad = tmp_path / "bad.graphml"
    bad.write_text(
        '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n'
        '  <key id="d1" for="edge" attr.name="mapping" attr.type="string" />\n'
        '  <key id="d0" for="node" attr.name="moldict" attr.type="string" />\n'
        '  <graph edgedefault="directed">\n'
        '    <edge source="mol0" target="mol_missing" id="0"><data key="d1">[]</data></edge>\n'
        '  </graph>\n'
        '</graphml>\n'
    )
    with pytest.raises(ValueError, match="unknown node"):
        parse_openfe_graphml(bad)


def test_plan_lomap_network_behavior(tmp_path: Path):
    try:
        import openfe  # noqa: F401
        has_openfe = True
    except ImportError:
        has_openfe = False

    dummy_sdf = tmp_path / "empty.sdf"
    dummy_sdf.write_text("")
    if not has_openfe:
        with pytest.raises(ImportError, match="openfe"):
            plan_lomap_network(dummy_sdf)
    else:
        with pytest.raises(ValueError):
            plan_lomap_network(dummy_sdf)
