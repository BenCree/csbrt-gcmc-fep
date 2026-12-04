"""OpenFE ligand_network.graphml parser and LOMAP network planning wrapper.

Extracts 3D ligand conformers, formal and partial charges, experimental
affinities (``r_exp_dg``), edge atom mappings, charge differences, graph
connectivity, and cycle bases directly from OpenFE / Gufe ``.graphml`` files
without requiring ``openfe`` or ``gufe`` to be installed. Also provides
``plan_lomap_network`` wrapping ``openfe.setup.ligand_network_planning.generate_lomap_network``
with ``require_cycle_covering=True`` when OpenFE is available.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
import io
import json
import math
from pathlib import Path
from typing import Any
import xml.etree.ElementTree as ET

import networkx as nx
import numpy as np
from rdkit import Chem


GRAPHML_NS = "http://graphml.graphdrawing.org/xmlns"

_INT_TO_ATOMCHIRAL = {
    0: Chem.rdchem.ChiralType.CHI_UNSPECIFIED,
    1: Chem.rdchem.ChiralType.CHI_TETRAHEDRAL_CW,
    2: Chem.rdchem.ChiralType.CHI_TETRAHEDRAL_CCW,
    3: Chem.rdchem.ChiralType.CHI_OTHER,
}
if hasattr(Chem.rdchem.ChiralType, "CHI_TETRAHEDRAL"):
    _INT_TO_ATOMCHIRAL.update(
        {
            4: Chem.rdchem.ChiralType.CHI_TETRAHEDRAL,
            5: Chem.rdchem.ChiralType.CHI_ALLENE,
            6: Chem.rdchem.ChiralType.CHI_SQUAREPLANAR,
            7: Chem.rdchem.ChiralType.CHI_TRIGONALBIPYRAMIDAL,
            8: Chem.rdchem.ChiralType.CHI_OCTAHEDRAL,
        }
    )

_INT_TO_BONDTYPE = {
    0: Chem.rdchem.BondType.UNSPECIFIED,
    1: Chem.rdchem.BondType.SINGLE,
    2: Chem.rdchem.BondType.DOUBLE,
    3: Chem.rdchem.BondType.TRIPLE,
    4: Chem.rdchem.BondType.QUADRUPLE,
    5: Chem.rdchem.BondType.QUINTUPLE,
    6: Chem.rdchem.BondType.HEXTUPLE,
    7: Chem.rdchem.BondType.ONEANDAHALF,
    8: Chem.rdchem.BondType.TWOANDAHALF,
    9: Chem.rdchem.BondType.THREEANDAHALF,
    10: Chem.rdchem.BondType.FOURANDAHALF,
    11: Chem.rdchem.BondType.FIVEANDAHALF,
    12: Chem.rdchem.BondType.AROMATIC,
    13: Chem.rdchem.BondType.IONIC,
    14: Chem.rdchem.BondType.HYDROGEN,
    15: Chem.rdchem.BondType.THREECENTER,
    16: Chem.rdchem.BondType.DATIVEONE,
    17: Chem.rdchem.BondType.DATIVE,
    18: Chem.rdchem.BondType.DATIVEL,
    19: Chem.rdchem.BondType.DATIVER,
    20: Chem.rdchem.BondType.OTHER,
    21: Chem.rdchem.BondType.ZERO,
}

_INT_TO_BONDSTEREO = {
    0: Chem.rdchem.BondStereo.STEREONONE,
    1: Chem.rdchem.BondStereo.STEREOANY,
    2: Chem.rdchem.BondStereo.STEREOZ,
    3: Chem.rdchem.BondStereo.STEREOE,
    4: Chem.rdchem.BondStereo.STEREOCIS,
    5: Chem.rdchem.BondStereo.STEREOTRANS,
}

_INT_TO_HYBRIDIZATION = {
    0: Chem.rdchem.HybridizationType.UNSPECIFIED,
    1: Chem.rdchem.HybridizationType.S,
    2: Chem.rdchem.HybridizationType.SP,
    3: Chem.rdchem.HybridizationType.SP2,
    4: Chem.rdchem.HybridizationType.SP3,
    5: Chem.rdchem.HybridizationType.SP2D,
    6: Chem.rdchem.HybridizationType.SP3D,
    7: Chem.rdchem.HybridizationType.SP3D2,
    8: Chem.rdchem.HybridizationType.OTHER,
}


@dataclass(frozen=True)
class LigandNode:
    """One ligand node parsed from an OpenFE network."""

    node_id: str
    name: str
    mol: Chem.Mol
    formal_charge: int
    partial_charges: list[float]
    partial_charge_sum: float
    r_exp_dg: float | None
    molprops: dict[str, Any] = field(default_factory=dict)

    @property
    def charge_conserved(self) -> bool:
        graph_charge = int(Chem.GetFormalCharge(self.mol))
        if graph_charge != self.formal_charge:
            return False
        if self.partial_charges:
            return math.isclose(self.partial_charge_sum, self.formal_charge, abs_tol=1.0e-2)
        return True


@dataclass(frozen=True)
class MappingEdge:
    """One directed edge with atom mapping and charge change."""

    source_id: str
    target_id: str
    source_name: str
    target_name: str
    atom_mapping: dict[int, int]
    chg_diff: int
    n_mapped_atoms: int
    n_mapped_heavy_atoms: int


@dataclass
class LigandNetworkData:
    """Parsed ligand network with nodes, edges, cycle basis, and connectivity."""

    nodes: dict[str, LigandNode]
    edges: list[MappingEdge]
    graph: nx.Graph
    cycle_basis: list[list[str]]
    is_connected: bool

    def to_edge_rows(self) -> list[dict[str, Any]]:
        rows: list[dict[str, Any]] = []
        for idx, edge in enumerate(self.edges):
            rows.append(
                {
                    "edge_index": idx,
                    "source_id": edge.source_id,
                    "target_id": edge.target_id,
                    "source_name": edge.source_name,
                    "target_name": edge.target_name,
                    "n_mapped_atoms": edge.n_mapped_atoms,
                    "n_mapped_heavy_atoms": edge.n_mapped_heavy_atoms,
                    "chg_diff": edge.chg_diff,
                }
            )
        return rows


def _set_rdkit_props(obj: Any, props: dict[str, Any]) -> None:
    for key, value in props.items():
        if isinstance(value, bool):
            obj.SetBoolProp(key, value)
        elif isinstance(value, int):
            obj.SetIntProp(key, value)
        elif isinstance(value, float):
            obj.SetDoubleProp(key, value)
        else:
            obj.SetProp(key, str(value))


def _deserialize_conformer(raw: Any) -> np.ndarray:
    if isinstance(raw, list) and len(raw) >= 1:
        raw = raw[0]
    if not isinstance(raw, str):
        raise ValueError("GraphML conformer payload is not a serialized numpy string")
    buffer = io.BytesIO(raw.encode("latin-1"))
    arr = np.load(buffer, allow_pickle=False)
    arr = np.asarray(arr, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] != 3 or not np.isfinite(arr).all():
        raise ValueError(f"Invalid conformer coordinates shape {arr.shape}")
    return arr


def _mol_from_moldict(node_id: str, moldict: dict[str, Any]) -> LigandNode:
    editable = Chem.EditableMol(Chem.Mol())
    partial_charges: list[float] = []
    formal_sum = 0
    for atom_entry in moldict["atoms"]:
        atomic_num = int(atom_entry[0])
        isotope = int(atom_entry[1])
        formal_charge = int(atom_entry[2])
        is_aromatic = bool(atom_entry[3])
        chiral_tag = int(atom_entry[4])
        atom_map_num = int(atom_entry[5])
        atom_props = atom_entry[6] if len(atom_entry) > 6 and isinstance(atom_entry[6], dict) else {}

        atom = Chem.Atom(atomic_num)
        atom.SetIsotope(isotope)
        atom.SetFormalCharge(formal_charge)
        atom.SetIsAromatic(is_aromatic)
        atom.SetChiralTag(_INT_TO_ATOMCHIRAL[chiral_tag])
        atom.SetAtomMapNum(atom_map_num)
        _set_rdkit_props(atom, atom_props)
        if len(atom_entry) > 7:
            atom.SetHybridization(_INT_TO_HYBRIDIZATION[int(atom_entry[7])])
        editable.AddAtom(atom)
        formal_sum += formal_charge
        if "PartialCharge" in atom_props:
            partial_charges.append(float(atom_props["PartialCharge"]))

    for bond_entry in moldict["bonds"]:
        editable.AddBond(int(bond_entry[0]), int(bond_entry[1]), _INT_TO_BONDTYPE[int(bond_entry[2])])

    mol = editable.GetMol()
    for bond_entry, bond in zip(moldict["bonds"], mol.GetBonds(), strict=True):
        bond.SetStereo(_INT_TO_BONDSTEREO[int(bond_entry[3])])
        if len(bond_entry) > 4 and isinstance(bond_entry[4], dict):
            _set_rdkit_props(bond, bond_entry[4])

    positions = _deserialize_conformer(moldict["conformer"])
    if positions.shape[0] != mol.GetNumAtoms():
        raise ValueError(
            f"Node {node_id}: conformer has {positions.shape[0]} positions for {mol.GetNumAtoms()} atoms"
        )
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for idx, xyz in enumerate(positions):
        conf.SetAtomPosition(idx, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
    if isinstance(moldict["conformer"], list) and len(moldict["conformer"]) > 1 and isinstance(moldict["conformer"][1], dict):
        _set_rdkit_props(conf, moldict["conformer"][1])
    mol.AddConformer(conf, assignId=True)

    molprops = dict(moldict.get("molprops", {}))
    _set_rdkit_props(mol, molprops)
    mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol)

    if not partial_charges and "atom.dprop.PartialCharge" in molprops:
        partial_charges = [float(val) for val in str(molprops["atom.dprop.PartialCharge"]).split()]

    name = str(molprops.get("ofe-name") or molprops.get("_Name") or node_id).strip()
    formal_charge = int(Chem.GetFormalCharge(mol))
    if formal_charge != formal_sum:
        raise ValueError(f"Node {node_id} ({name}): formal charge mismatch {formal_charge} != {formal_sum}")
    radicals = sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())
    mol.SetProp("_Name", name)
    mol.SetProp("charge", str(formal_charge))
    mol.SetProp("multiplicity", str(radicals + 1))

    r_exp_dg: float | None = None
    if "r_exp_dg" in molprops and molprops["r_exp_dg"] is not None:
        r_exp_dg = float(molprops["r_exp_dg"])
        mol.SetDoubleProp("r_exp_dg", r_exp_dg)

    partial_sum = float(sum(partial_charges)) if partial_charges else float(formal_charge)
    return LigandNode(
        node_id=node_id,
        name=name,
        mol=mol,
        formal_charge=formal_charge,
        partial_charges=partial_charges,
        partial_charge_sum=partial_sum,
        r_exp_dg=r_exp_dg,
        molprops=molprops,
    )


def parse_openfe_graphml(path: Path) -> LigandNetworkData:
    """Parse an OpenFE ``ligand_network.graphml`` file into molecules, edges, and cycles."""
    source = Path(path).resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    tree = ET.parse(source)
    root = tree.getroot()

    def tag(name: str) -> str:
        if root.tag.startswith("{"):
            ns = root.tag.split("}", 1)[0][1:]
            return f"{{{ns}}}{name}"
        return name

    node_keys: dict[str, str] = {}
    edge_keys: dict[str, str] = {}
    for key_el in root.findall(tag("key")):
        attr_name = key_el.attrib.get("attr.name", "")
        key_id = key_el.attrib.get("id", "")
        target = key_el.attrib.get("for", "")
        if target == "node":
            node_keys[key_id] = attr_name
        elif target == "edge":
            edge_keys[key_id] = attr_name

    graph_el = root.find(tag("graph"))
    if graph_el is None:
        raise ValueError(f"No <graph> element found in {source}")

    nodes: dict[str, LigandNode] = {}
    for node_el in graph_el.findall(tag("node")):
        node_id = node_el.attrib["id"]
        moldict_payload: dict[str, Any] | None = None
        for data_el in node_el.findall(tag("data")):
            if node_keys.get(data_el.attrib.get("key", "")) == "moldict" and data_el.text:
                moldict_payload = json.loads(data_el.text)
                break
        if moldict_payload is None:
            raise ValueError(f"Node {node_id} in {source} has no moldict data")
        nodes[node_id] = _mol_from_moldict(node_id, moldict_payload)

    nx_graph = nx.Graph()
    for node_id, node in nodes.items():
        nx_graph.add_node(node_id, name=node.name, formal_charge=node.formal_charge)

    edges: list[MappingEdge] = []
    for edge_el in graph_el.findall(tag("edge")):
        src = edge_el.attrib["source"]
        dst = edge_el.attrib["target"]
        if src not in nodes or dst not in nodes:
            raise ValueError(f"Edge {src} -> {dst} references unknown node in {source}")
        raw_mapping: list[list[int]] | None = None
        for data_el in edge_el.findall(tag("data")):
            if edge_keys.get(data_el.attrib.get("key", "")) == "mapping" and data_el.text:
                raw_mapping = json.loads(data_el.text)
                break
        if raw_mapping is None:
            raise ValueError(f"Edge {src} -> {dst} in {source} has no mapping data")
        atom_mapping = {int(pair[0]): int(pair[1]) for pair in raw_mapping}
        mol_src = nodes[src].mol
        mol_dst = nodes[dst].mol
        heavy_mapped = sum(
            mol_src.GetAtomWithIdx(a).GetAtomicNum() > 1
            and mol_dst.GetAtomWithIdx(b).GetAtomicNum() > 1
            for a, b in atom_mapping.items()
        )
        chg_diff = nodes[dst].formal_charge - nodes[src].formal_charge
        edges.append(
            MappingEdge(
                source_id=src,
                target_id=dst,
                source_name=nodes[src].name,
                target_name=nodes[dst].name,
                atom_mapping=atom_mapping,
                chg_diff=chg_diff,
                n_mapped_atoms=len(atom_mapping),
                n_mapped_heavy_atoms=heavy_mapped,
            )
        )
        nx_graph.add_edge(src, dst)

    is_connected = nx.is_connected(nx_graph) if len(nodes) > 0 else False
    cycle_basis = [list(cycle) for cycle in nx.cycle_basis(nx_graph)]
    return LigandNetworkData(
        nodes=nodes,
        edges=edges,
        graph=nx_graph,
        cycle_basis=cycle_basis,
        is_connected=is_connected,
    )


def write_ligands_sdf(network: LigandNetworkData, output_sdf: Path) -> Path:
    """Write extracted 3D ligand molecules (with charge/multiplicity metadata) to SDF."""
    output_sdf = Path(output_sdf).resolve()
    output_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(output_sdf))
    try:
        for node in network.nodes.values():
            writer.write(node.mol)
    finally:
        writer.close()
    return output_sdf


def write_edges_tsv(network: LigandNetworkData, output_tsv: Path) -> Path:
    """Write ``state_a\\tstate_b\\tedge_id`` TSV for ``make_fep_manifest.py``."""
    output_tsv = Path(output_tsv).resolve()
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["state_a", "state_b", "edge_id", "chg_diff", "n_mapped_heavy_atoms"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for edge in network.edges:
            writer.writerow(
                {
                    "state_a": edge.source_id,
                    "state_b": edge.target_id,
                    "edge_id": f"{edge.source_id}_to_{edge.target_id}",
                    "chg_diff": edge.chg_diff,
                    "n_mapped_heavy_atoms": edge.n_mapped_heavy_atoms,
                }
            )
    return output_tsv


def plan_lomap_network(
    ligands_sdf: Path,
    *,
    allow_ring_breaking: bool = False,
    require_cycle_covering: bool = True,
    max3d: float = 1.0,
    distance_cutoff: float = 0.4,
    max_path_length: int = 6,
    time_limit: int = 20,
    shift: bool = False,
    element_change: bool = True,
) -> LigandNetworkData:
    """Plan a LOMAP perturbation network using OpenFE when installed."""
    try:
        from openfe import SmallMoleculeComponent
        from openfe.setup.atom_mapping import LomapAtomMapper, lomap_scorers
        from openfe.setup.ligand_network_planning import generate_lomap_network
    except ImportError as error:
        raise ImportError(
            "openfe is required for plan_lomap_network; install openfe or parse a "
            "precomputed ligand_network.graphml with parse_openfe_graphml()"
        ) from error

    sdf_path = Path(ligands_sdf).resolve()
    if not sdf_path.is_file() or sdf_path.stat().st_size == 0:
        raise ValueError(f"Expected non-empty SDF file at {sdf_path}")
    supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=True)
    mols = [mol for mol in supplier if mol is not None]
    if len(mols) < 2:
        raise ValueError(f"Expected at least two ligands in {ligands_sdf}; found {len(mols)}")
    components = [SmallMoleculeComponent(mol) for mol in mols]
    mapper_max3d = max(float(max3d), 5.0) if allow_ring_breaking else float(max3d)
    mapper = LomapAtomMapper(
        time=time_limit,
        threed=True,
        max3d=mapper_max3d,
        element_change=element_change,
        shift=shift,
    )
    network = generate_lomap_network(
        molecules=components,
        mappers=mapper,
        scorer=lomap_scorers.default_lomap_score,
        distance_cutoff=distance_cutoff,
        max_path_length=max_path_length,
        require_cycle_covering=require_cycle_covering,
    )

    nodes: dict[str, LigandNode] = {}
    name_to_id: dict[str, str] = {}
    for index, comp in enumerate(network.nodes):
        node_id = f"mol{index}"
        rdmol = comp.to_rdkit()
        name = comp.name or node_id
        formal_charge = int(Chem.GetFormalCharge(rdmol))
        partial_charges: list[float] = []
        for atom in rdmol.GetAtoms():
            if atom.HasProp("PartialCharge"):
                partial_charges.append(float(atom.GetProp("PartialCharge")))
        r_exp_dg = float(rdmol.GetProp("r_exp_dg")) if rdmol.HasProp("r_exp_dg") else None
        nodes[node_id] = LigandNode(
            node_id=node_id,
            name=name,
            mol=rdmol,
            formal_charge=formal_charge,
            partial_charges=partial_charges,
            partial_charge_sum=float(sum(partial_charges)) if partial_charges else float(formal_charge),
            r_exp_dg=r_exp_dg,
            molprops=rdmol.GetPropsAsDict(includePrivate=False),
        )
        name_to_id[comp.name] = node_id

    nx_graph = nx.Graph()
    for node_id, node in nodes.items():
        nx_graph.add_node(node_id, name=node.name, formal_charge=node.formal_charge)

    edges: list[MappingEdge] = []
    for edge in network.edges:
        src = name_to_id[edge.componentA.name]
        dst = name_to_id[edge.componentB.name]
        atom_mapping = {int(k): int(v) for k, v in edge.componentA_to_componentB.items()}
        mol_src = nodes[src].mol
        mol_dst = nodes[dst].mol
        heavy_mapped = sum(
            mol_src.GetAtomWithIdx(a).GetAtomicNum() > 1
            and mol_dst.GetAtomWithIdx(b).GetAtomicNum() > 1
            for a, b in atom_mapping.items()
        )
        edges.append(
            MappingEdge(
                source_id=src,
                target_id=dst,
                source_name=nodes[src].name,
                target_name=nodes[dst].name,
                atom_mapping=atom_mapping,
                chg_diff=nodes[dst].formal_charge - nodes[src].formal_charge,
                n_mapped_atoms=len(atom_mapping),
                n_mapped_heavy_atoms=heavy_mapped,
            )
        )
        nx_graph.add_edge(src, dst)

    is_connected = nx.is_connected(nx_graph) if len(nodes) > 0 else False
    cycle_basis = [list(cycle) for cycle in nx.cycle_basis(nx_graph)]
    return LigandNetworkData(
        nodes=nodes,
        edges=edges,
        graph=nx_graph,
        cycle_basis=cycle_basis,
        is_connected=is_connected,
    )
