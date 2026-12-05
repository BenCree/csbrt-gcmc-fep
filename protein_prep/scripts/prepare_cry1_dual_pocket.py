#!/usr/bin/env python3
"""Prepare clean mammalian CRY1 (PDB 7DLI) receptor & crystallographic water benchmarks
for both the Primary (FAD) Pocket and Secondary (CLOCK:BMAL1) Pocket.

Fixes three structural preparation artifacts present in `recfinal_7dli_water_loopmodelled.pdb`
using crystallographic coordinates already inside `inputs/7dli.cif` (Miller et al., PNAS 2021):

1. **Missing 7-residue Serine Loop (`W40-F41-A42-G43-S44-S45-N46` = `WFAGSSN`)**:
   `PRO B 37` (canonical `Pro39`) and `VAL B 38` (`Val47`) span an unmodelled 11.43 A gap
   over the Secondary Pocket that forms an unphysical covalent bond if un-terminated.
   In `7dli.cif` **Chain C**, `DPWFAGSSN` (`auth_seq_id 38..46`) is crystallographically
   resolved. This script Kabsch-superposes `7dli.cif` Chain C onto Chain B (`RMSD ~ 0.53 A`
   over pocket-flanking C-alpha atoms) and grafts `W40..N46` as insertion codes `37A..37G`.

2. **Rebuilt Gatekeeper `Trp399` (`TRP B 390`) Clashing Rotamer**:
   `Trp399` was deposited truncated at `CB` in `7dli.cif` Chain B and rebuilt in an inward
   rotamer clashing at `0.66 A` with crystal `KL001` (`H8X`). In `7dli.cif` **Chain A**,
   `Trp399` is resolved in the native CRY1 `"out"` state interacting with lid-loop `Gln407`
   (`GLN 395C`). By default (`--w399-state out`), this script grafts Chain A's crystallographic
   `"out"` indole onto `TRP B 390` via local backbone superposition (`N, CA, C, CB`).

3. **Unaligned NCS Carryover Waters & Blind Crystal-Water Benchmark Extraction**:
   Drops stray `LYS C 113` and the 41 unsuperposed `HOH B`/`HOH C` waters (`20-55 A` away),
   writes both dry (`_dry.pdb`, for unbiased de novo GCMC water-placement benchmarking) and
   crystal-hydrated (`_xray_hydrated.pdb`) receptor models, and exports a JSON benchmark
   manifest containing all aligned Chain B (`HOH A`) + superposed blind Chain C (`C:608,
   C:693, C:721`) crystallographic pocket waters and verified Loch sphere clearances.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np


FAD_SPHERE_CENTRE = np.array([-5.500, 20.500, -30.500], dtype=np.float64)
SEC_SPHERE_CENTRE = np.array([-10.624, 5.300, -21.215], dtype=np.float64)
HOH628_GCI_CENTRE = np.array([-2.492, 17.448, -27.823], dtype=np.float64)


def kabsch_transform(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Rigid-body Kabsch superposition (R @ p + t) with proper-rotation det=+1 enforcement."""
    if mobile.shape != target.shape or len(mobile) < 3:
        raise ValueError(f"Need >=3 matched 3D points, got {mobile.shape} vs {target.shape}")
    cm = mobile.mean(axis=0)
    ct = target.mean(axis=0)
    P = mobile - cm
    Q = target - ct
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d = 1.0 if np.linalg.det(Vt.T @ U.T) >= 0.0 else -1.0
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = ct - R @ cm
    aligned = (R @ mobile.T).T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return R, t, rmsd


def parse_mmcif_atoms(cif_path: Path) -> list[dict[str, Any]]:
    """Minimal dependency-free parser for _atom_site records in 7dli.cif."""
    lines = cif_path.read_text().splitlines()
    atoms: list[dict[str, Any]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].strip().startswith("_atom_site."):
            cols: list[str] = []
            i += 1
            while i < len(lines) and lines[i].strip().startswith("_atom_site."):
                cols.append(lines[i].strip().split(".", 1)[1])
                i += 1
            col_idx = {name: idx for idx, name in enumerate(cols)}
            while i < len(lines):
                raw = lines[i].strip()
                if not raw or raw.startswith("#") or raw.startswith("loop_") or raw.startswith("_"):
                    break
                parts = raw.split()
                if len(parts) >= len(cols):
                    try:
                        seq_raw = parts[col_idx["auth_seq_id"]]
                        auth_seq = int(seq_raw) if seq_raw not in (".", "?") else -9999
                        atoms.append(
                            {
                                "group": parts[col_idx["group_PDB"]],
                                "atom_name": parts[col_idx["auth_atom_id"]].strip('"'),
                                "element": parts[col_idx["type_symbol"]],
                                "res_name": parts[col_idx["auth_comp_id"]],
                                "chain": parts[col_idx["auth_asym_id"]],
                                "auth_seq": auth_seq,
                                "b_iso": float(parts[col_idx["B_iso_or_equiv"]]),
                                "occ": float(parts[col_idx["occupancy"]]),
                                "alt": parts[col_idx["label_alt_id"]],
                                "xyz": np.array(
                                    [
                                        float(parts[col_idx["Cartn_x"]]),
                                        float(parts[col_idx["Cartn_y"]]),
                                        float(parts[col_idx["Cartn_z"]]),
                                    ],
                                    dtype=np.float64,
                                ),
                            }
                        )
                    except (KeyError, ValueError):
                        pass
                i += 1
            break
        i += 1
    if not atoms:
        raise RuntimeError(f"No _atom_site records parsed from {cif_path}")
    return [a for a in atoms if a["alt"] in (".", "A")]


def canonical_to_recfinal_seq(can_seq: int) -> int | None:
    """Map canonical mouse CRY1 auth_seq_id to integer resSeq in recfinal_7dli_water_loopmodelled.pdb."""
    if 3 <= can_seq <= 39:
        return can_seq - 2
    if 47 <= can_seq <= 404:
        return can_seq - 9
    if 411 <= can_seq <= 490:
        return can_seq - 15
    return None


def format_pdb_line(
    record: str,
    serial: int,
    atom_name: str,
    res_name: str,
    chain: str,
    res_seq: int,
    icode: str,
    xyz: np.ndarray,
    occ: float = 1.00,
    bfac: float = 20.00,
    element: str = "",
) -> str:
    el = (element or atom_name[:1]).strip().upper()
    name_fmt = f" {atom_name:<3s}" if len(atom_name) < 4 else f"{atom_name:<4s}"
    ic = (icode or " ")[0]
    return (
        f"{record:<6s}{serial:>5d} {name_fmt}{res_name:>4s} {chain:1s}"
        f"{res_seq:>4d}{ic:1s}   "
        f"{xyz[0]:>8.3f}{xyz[1]:>8.3f}{xyz[2]:>8.3f}"
        f"{occ:>6.2f}{bfac:>6.2f}          {el:>2s}  "
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    here = Path(__file__).resolve().parents[1]
    parser.add_argument("--cif", type=Path, default=here / "inputs" / "7dli.cif")
    parser.add_argument(
        "--receptor-pdb",
        type=Path,
        default=here / "outputs" / "recfinal_7dli_water_loopmodelled.pdb",
    )
    parser.add_argument("--w399-state", choices=("out", "keep_in"), default="out")
    parser.add_argument("--output-dir", type=Path, default=here / "outputs" / "dual_pocket_benchmark")
    opt = parser.parse_args()

    opt.output_dir.mkdir(parents=True, exist_ok=True)
    cif_atoms = parse_mmcif_atoms(opt.cif)
    pdb_lines = opt.receptor_pdb.read_text().splitlines()

    # Collect target Chain B C-alpha coordinates in recfinal frame
    rec_ca: dict[tuple[int, str], np.ndarray] = {}
    rec_backbone_390: dict[str, np.ndarray] = {}
    for ln in pdb_lines:
        if not ln.startswith("ATOM  ") or ln[21] != "B":
            continue
        aname = ln[12:16].strip()
        rseq = int(ln[22:26])
        ic = ln[26].strip()
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        if aname == "CA":
            rec_ca[(rseq, ic)] = xyz
        if rseq == 390 and ic == "" and aname in ("N", "CA", "C", "CB"):
            rec_backbone_390[aname] = xyz

    # 1. Superpose 7dli.cif Chain C onto recfinal Chain B using undistorted Secondary-Pocket anchors
    #    (recfinal B:37 PRO and B:38 VAL were pulled 1.41 A and 7.36 A by an earlier un-capped
    #    PRO37-VAL38 minimization, so we exclude 36..51 from anchors and replace B:36..39 + B:37A..37G
    #    directly from crystallographic Chain C auth_seq_id 38..48 = DPWFAGSSNVG).
    sec_anchor_canonical = list(range(10, 36)) + list(range(52, 115))
    c_ca_map = {
        a["auth_seq"]: a["xyz"]
        for a in cif_atoms
        if a["group"] == "ATOM" and a["chain"] == "C" and a["atom_name"] == "CA"
    }
    mob_c, tgt_c = [], []
    for c_seq in sec_anchor_canonical:
        r_seq = canonical_to_recfinal_seq(c_seq)
        if r_seq is not None and c_seq in c_ca_map and (r_seq, "") in rec_ca:
            mob_c.append(c_ca_map[c_seq])
            tgt_c.append(rec_ca[(r_seq, "")])
    R_c, t_c, rmsd_c = kabsch_transform(np.asarray(mob_c), np.asarray(tgt_c))

    seq_mapping: dict[int, tuple[int, str]] = {
        38: (36, ""),
        39: (37, ""),
        40: (37, "A"),
        41: (37, "B"),
        42: (37, "C"),
        43: (37, "D"),
        44: (37, "E"),
        45: (37, "F"),
        46: (37, "G"),
        47: (38, ""),
        48: (39, ""),
    }
    grafted_serine_segment: list[dict[str, Any]] = []
    for seq_id in range(38, 49):
        target_rseq, target_ic = seq_mapping[seq_id]
        for a in cif_atoms:
            if a["group"] == "ATOM" and a["chain"] == "C" and a["auth_seq"] == seq_id:
                grafted_serine_segment.append(
                    {
                        "atom_name": a["atom_name"],
                        "res_name": a["res_name"],
                        "res_seq": target_rseq,
                        "icode": target_ic,
                        "xyz": R_c @ a["xyz"] + t_c,
                        "occ": 1.00,
                        "bfac": a["b_iso"],
                        "element": a["element"],
                    }
                )

    # Also superpose 7dli.cif Chain B onto recfinal Chain B to map crystal KL001 (H8X) for clash verification
    b_ca_map = {
        a["auth_seq"]: a["xyz"]
        for a in cif_atoms
        if a["group"] == "ATOM" and a["chain"] == "B" and a["atom_name"] == "CA"
    }
    mob_b, tgt_b = [], []
    for b_seq in list(range(10, 35)) + list(range(55, 385)):
        r_seq = canonical_to_recfinal_seq(b_seq)
        if r_seq is not None and b_seq in b_ca_map and (r_seq, "") in rec_ca:
            mob_b.append(b_ca_map[b_seq])
            tgt_b.append(rec_ca[(r_seq, "")])
    R_b, t_b, _ = kabsch_transform(np.asarray(mob_b), np.asarray(tgt_b))
    kl001_heavy_mapped = np.asarray(
        [
            R_b @ a["xyz"] + t_b
            for a in cif_atoms
            if a["chain"] == "B" and a["res_name"] == "H8X" and a["element"] != "H"
        ],
        dtype=np.float64,
    )

    # 2. Superpose 7dli.cif Chain A onto recfinal Chain B locally for W399 ("out")
    w399_sidechain_out: dict[str, np.ndarray] = {}
    rmsd_a = float("nan")
    if opt.w399_state == "out":
        a_399 = {
            a["atom_name"]: a["xyz"]
            for a in cif_atoms
            if a["group"] == "ATOM" and a["chain"] == "A" and a["auth_seq"] == 399
        }
        anchor_names = [nm for nm in ("N", "CA", "C", "CB") if nm in a_399 and nm in rec_backbone_390]
        R_a, t_a, rmsd_a = kabsch_transform(
            np.asarray([a_399[nm] for nm in anchor_names]),
            np.asarray([rec_backbone_390[nm] for nm in anchor_names]),
        )
        for nm, pos in a_399.items():
            if nm not in ("N", "CA", "C", "O"):
                w399_sidechain_out[nm] = R_a @ pos + t_a

    # 3. Rebuild clean Chain B protein + aligned Chain A crystal waters
    protein_out: list[str] = []
    waters_out: list[str] = []
    heavy_xyz: list[np.ndarray] = []
    serial = 1
    inserted_loop = False

    for ln in pdb_lines:
        if ln.startswith(("ATOM  ", "HETATM")):
            chain = ln[21]
            resn = ln[17:20].strip()
            rseq = int(ln[22:26])
            ic = ln[26].strip()
            aname = ln[12:16].strip()
            elem = (ln[76:78].strip() or aname[:1]).upper()

            # Drop stray LYS C 113 and unsuperposed NCS waters (HOH B / HOH C)
            if chain == "C" and resn == "LYS":
                continue
            if resn in ("HOH", "WAT") and chain != "A":
                continue

            if resn in ("HOH", "WAT") and chain == "A":
                xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
                bfac = float(ln[60:66]) if ln[60:66].strip() else 25.0
                waters_out.append(format_pdb_line("HETATM", serial, aname, "HOH", "A", rseq, "", xyz, 1.00, bfac, elem))
                serial += 1
                continue

            # Replace distorted stem B:36..39 and insert grafted WFAGSSN loop B:37A..37G
            if chain == "B" and rseq in (36, 37, 38, 39) and ic == "":
                if not inserted_loop:
                    for g in grafted_serine_segment:
                        protein_out.append(
                            format_pdb_line(
                                "ATOM",
                                serial,
                                g["atom_name"],
                                g["res_name"],
                                "B",
                                g["res_seq"],
                                g["icode"],
                                g["xyz"],
                                g["occ"],
                                g["bfac"],
                                g["element"],
                            )
                        )
                        if g["element"] != "H":
                            heavy_xyz.append(g["xyz"])
                        serial += 1
                    inserted_loop = True
                continue

            # Replace TRP B 390 side-chain heavy atoms (drop old H atoms so protonate rebuilds cleanly)
            if opt.w399_state == "out" and chain == "B" and rseq == 390 and ic == "":
                if elem == "H" and aname not in ("H", "HA"):
                    continue
                if aname in w399_sidechain_out:
                    pos = w399_sidechain_out[aname]
                    protein_out.append(format_pdb_line("ATOM", serial, aname, "TRP", "B", 390, "", pos, 1.00, 25.0, elem))
                    heavy_xyz.append(pos)
                    serial += 1
                    continue

            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
            bfac = float(ln[60:66]) if ln[60:66].strip() else 0.0
            protein_out.append(format_pdb_line("ATOM", serial, aname, resn, chain, rseq, ic, xyz, 1.00, bfac, elem))
            if elem != "H":
                heavy_xyz.append(xyz)
            serial += 1

    dry_pdb = opt.output_dir / f"cry1_7dli_dual_pocket_{opt.w399_state}_dry.pdb"
    hyd_pdb = opt.output_dir / f"cry1_7dli_dual_pocket_{opt.w399_state}_xray_hydrated.pdb"
    dry_pdb.write_text("\n".join(protein_out + ["TER", "END"]) + "\n")
    hyd_pdb.write_text("\n".join(protein_out + ["TER"] + waters_out + ["END"]) + "\n")

    # Map blind Chain C secondary-pocket crystallographic waters into the same frame
    blind_chain_c_waters = []
    for a in cif_atoms:
        if a["group"] == "HETATM" and a["chain"] == "C" and a["res_name"] in ("HOH", "WAT"):
            mapped = R_c @ a["xyz"] + t_c
            d_sec = float(np.linalg.norm(mapped - SEC_SPHERE_CENTRE))
            if d_sec <= 10.0:
                blind_chain_c_waters.append(
                    {
                        "cif_id": f"C:{a['auth_seq']}",
                        "xyz_angstrom": [round(float(v), 3) for v in mapped],
                        "b_factor": a["b_iso"],
                        "distance_to_sec_centre_angstrom": round(d_sec, 3),
                    }
                )
    blind_chain_c_waters.sort(key=lambda w: w["distance_to_sec_centre_angstrom"])

    # Verify splice & internal peptide bond geometry + W399 clearance to crystal KL001
    rebuilt_atoms: dict[tuple[int, str, str], np.ndarray] = {}
    w399_heavy_rebuilt: list[np.ndarray] = []
    for ln in protein_out:
        if ln.startswith("ATOM  ") and ln[21] == "B":
            anm = ln[12:16].strip()
            rsq = int(ln[22:26])
            icd = ln[26].strip()
            elm = (ln[76:78].strip() or anm[:1]).upper()
            pos_v = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
            rebuilt_atoms[(rsq, icd, anm)] = pos_v
            if rsq == 390 and icd == "" and elm != "H":
                w399_heavy_rebuilt.append(pos_v)

    n_splice = float(np.linalg.norm(rebuilt_atoms[(35, "", "C")] - rebuilt_atoms[(36, "", "N")]))
    loop_n_join = float(np.linalg.norm(rebuilt_atoms[(37, "", "C")] - rebuilt_atoms[(37, "A", "N")]))
    loop_c_join = float(np.linalg.norm(rebuilt_atoms[(37, "G", "C")] - rebuilt_atoms[(38, "", "N")]))
    c_splice = float(np.linalg.norm(rebuilt_atoms[(39, "", "C")] - rebuilt_atoms[(40, "", "N")]))
    w399_kl001_min_dist = (
        float(np.min(np.linalg.norm(np.asarray(w399_heavy_rebuilt)[:, None, :] - kl001_heavy_mapped[None, :, :], axis=2)))
        if (w399_heavy_rebuilt and len(kl001_heavy_mapped))
        else float("nan")
    )

    heavy_arr = np.asarray(heavy_xyz, dtype=np.float64)
    manifest = {
        "source_cif": str(opt.cif.resolve()),
        "source_cif_sha256": hashlib.sha256(opt.cif.read_bytes()).hexdigest(),
        "source_receptor_pdb": str(opt.receptor_pdb.resolve()),
        "w399_state": opt.w399_state,
        "serine_loop_graft": {
            "grafted_sequence": "DPWFAGSSNVG",
            "insertion_codes": "B:36..37 + B:37A..37G + B:38..39",
            "source": "7dli.cif Chain C auth_seq_id 38..48",
            "anchor_ca_count": len(mob_c),
            "anchor_ca_rmsd_angstrom": round(rmsd_c, 4),
            "n_splice_c35_n36_angstrom": round(n_splice, 4),
            "c37_to_n37A_peptide_bond_angstrom": round(loop_n_join, 4),
            "c37G_to_n38_peptide_bond_angstrom": round(loop_c_join, 4),
            "c_splice_c39_n40_angstrom": round(c_splice, 4),
        },
        "w399_rotamer_graft": {
            "target_residue": "B:TRP 390 (canonical Trp399)",
            "source": "7dli.cif Chain A auth_seq_id 399" if opt.w399_state == "out" else "kept_input",
            "backbone_anchor_rmsd_angstrom": round(rmsd_a, 4) if np.isfinite(rmsd_a) else None,
            "min_heavy_distance_to_kl001_angstrom": round(w399_kl001_min_dist, 4),
        },
        "loch_spheres": {
            "primary_fad_pocket": {
                "centre_angstrom": FAD_SPHERE_CENTRE.tolist(),
                "recommended_uvt_radius_angstrom": 10.0,
                "min_protein_heavy_clearance_angstrom": round(
                    float(np.min(np.linalg.norm(heavy_arr - FAD_SPHERE_CENTRE, axis=1))), 3
                ),
            },
            "primary_fad_hoh628_gci": {
                "centre_angstrom": HOH628_GCI_CENTRE.tolist(),
                "recommended_gci_radius_angstrom": 4.0,
                "min_protein_heavy_clearance_angstrom": round(
                    float(np.min(np.linalg.norm(heavy_arr - HOH628_GCI_CENTRE, axis=1))), 3
                ),
            },
            "secondary_clock_pocket": {
                "centre_angstrom": SEC_SPHERE_CENTRE.tolist(),
                "recommended_gci_radius_angstrom": 8.0,
                "recommended_uvt_radius_angstrom": 10.0,
                "min_protein_heavy_clearance_angstrom": round(
                    float(np.min(np.linalg.norm(heavy_arr - SEC_SPHERE_CENTRE, axis=1))), 3
                ),
            },
        },
        "blind_chain_c_secondary_pocket_xray_waters": blind_chain_c_waters,
        "outputs": {
            "dry_receptor_pdb": str(dry_pdb),
            "xray_hydrated_receptor_pdb": str(hyd_pdb),
        },
    }
    manifest_path = opt.output_dir / f"cry1_7dli_dual_pocket_{opt.w399_state}_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Prepared {dry_pdb.name} and {hyd_pdb.name} (Chain C graft RMSD = {rmsd_c:.3f} A)")
    print(f"Benchmark manifest: {manifest_path}")


if __name__ == "__main__":
    main()
