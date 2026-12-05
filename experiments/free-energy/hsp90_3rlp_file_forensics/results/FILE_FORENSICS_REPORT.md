# HSP90 3RLP Forensic File Audit Report

## Key Findings

1. **Protein protonation and atom-count parity**: Across all 219 protein residues, `219/219` match on heavy-atom count, `219/219` match on hydrogen count, `219/219` match on histidine HD1/HE2 tautomer across the 3 OpenFE modes, and `219/219` match across all 6 sources (`hsp90_kung_3rlp_crystal.pdb`, `protein.pdb`, `hsp90_cmpd_9_solvated.prmtop`, `unseeded_dry`, `crystal_retained`, `gcmc_seeded`).
2. **Crystal-water vs ligand steric clashes**: `18/33` ligand-water pairs fall below `2.0 A`, leaving only `2/11` ligands clash-free against the restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`).
3. **OpenFE `hybrid_system.pdb` formatting and initial clashes**: All `9/9` `hybrid_system.pdb` files omit `CRYST1` box lines and omit solvent waters (`0` `HOH`), while `PeriodicBoxVectors` in `hybrid_system.xml.bz2` pass (`>= 3.0 nm` free, `>= 6.0 nm` bound). Initial non-bonded heavy-atom clashes (`< 1.5 A`) occur in `2/9` tasks.

## Input Directories Audited

- Staged Stage-2 inputs: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged`
- Stage-1 `runs_slice` pulled from `thira`: `inputs/thira_runs_slice`
- Restored buried crystal waters JSON: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/restored_buried_waters.json`

## Check 1: Cross-Mode Protein Protonation, Histidine Tautomer, and Atom-Count Parity

- Total protein residues in `hsp90_kung_3rlp_crystal.pdb`: `219`
- Total protein residues in `protein.pdb`: `219`
- Total protein residues in `hsp90_cmpd_9_solvated.prmtop`: `219` (total protein charge `-10.0000 e`)
- Residue numbering shift: crystal and `unseeded_dry`/`crystal_retained` number `ACE 9` to `NME 226A`, whereas `gcmc_seeded` (`tleap` -> `loch` -> `_prepare_gcmc_seeded_complex`) renumbers sequentially `ACE 1` to `NME 219`.
- Histidine templates recorded in `gcmc_seeded` `fep_preparation.complete.json`: `{"hsp90_cmpd_12__to__cmpd_10": {"A:146": "HIP", "A:181": "HID", "A:202": "HIE", "A:69": "HID"}, "hsp90_cmpd_16__to__cmpd_17": {"A:146": "HIP", "A:181": "HID", "A:202": "HIE", "A:69": "HID"}, "hsp90_cmpd_9__to__cmpd_7": {"A:146": "HIP", "A:181": "HID", "A:202": "HIE", "A:69": "HID"}}`

### Histidine Residues Across All Sources

| seq_idx | crystal_id | gcmc_id | crystal | prmtop | unseeded_setup | gcmc_setup | unseeded_hybrid | gcmc_hybrid | prmtop_q (e) |
|---:|---|---|---|---|---|---|---|---|---:|
| 69 | HID A 77 | HID A 69 | HID | HID | HID | HID | HID | HID | -0.0000 |
| 146 | HIP A 154 | HIP A 146 | HIP | HIP | HIP | HIP | HIP | HIP | +1.0000 |
| 181 | HID A 189 | HID A 181 | HID | HID | HID | HID | HID | HID | -0.0000 |
| 202 | HIE A 210 | HIE A 202 | HIE | HIE | HIE | HIE | HIE | HIE | -0.0000 |

### Residue Mismatches Detected

Zero residue heavy-atom, hydrogen-atom, capping, disulfide, or histidine-tautomer mismatches found across any mode or source.

## Check 2: Restored Crystal-Water vs Ligand Clash Matrix

| ligand | W901 min_dist (A) | W902 min_dist (A) | W903 min_dist (A) | clashing_waters (< 2.0 A) |
|---|---:|---:|---:|---|
| cmpd 16 | 0.9303 | 0.3613 | 2.3756 | W901(0.930A);W902(0.361A) |
| cmpd 9 | 1.9376 | 1.7932 | 3.1744 | W901(1.938A);W902(1.793A) |
| cmpd 13 | 1.9376 | 0.3082 | 3.1744 | W901(1.938A);W902(0.308A) |
| cmpd 14 | 0.9545 | 1.7932 | 2.3512 | W901(0.954A);W902(1.793A) |
| cmpd 15 | 0.9477 | 0.2026 | 2.3548 | W901(0.948A);W902(0.203A) |
| cmpd 7 | 3.1044 | 2.9564 | 3.5009 | NONE |
| cmpd 17 | 0.9545 | 0.2972 | 1.3341 | W901(0.954A);W902(0.297A);W903(1.334A) |
| cmpd 11 | 1.9376 | 0.4965 | 3.1744 | W901(1.938A);W902(0.497A) |
| cmpd 12 | 1.9376 | 0.2026 | 3.1744 | W901(1.938A);W902(0.203A) |
| cmpd 10 | 2.0232 | 0.7835 | 3.0847 | W902(0.784A) |
| cmpd 8 | 3.0975 | 2.9564 | 3.4533 | NONE |

### Fate of Restored Crystal Waters in Stage-1 `crystal_retained` vs `gcmc_seeded`

| edge_id | water_id | crystal_retained PDB water | crystal_ret site offset (A) | crystal_ret dist to UNK (A) | gcmc_seeded nearest water to site (A) | gcmc_seeded water dist to UNK (A) |
|---|---|---|---:|---:|---:|---:|
| hsp90_cmpd_12__to__cmpd_10 | W901 | W:901 | 0.0000 | 2.0228 | 3.6308 | 3.3605 |
| hsp90_cmpd_12__to__cmpd_10 | W902 | W:902 | 0.0000 | 0.7831 | 5.4141 | 3.2022 |
| hsp90_cmpd_12__to__cmpd_10 | W903 | W:903 | 0.0000 | 3.0840 | 0.8625 | 3.3605 |
| hsp90_cmpd_16__to__cmpd_17 | W901 | W:901 | 0.0000 | 0.9548 | 4.3017 | 2.7894 |
| hsp90_cmpd_16__to__cmpd_17 | W902 | W:902 | 0.0000 | 0.2975 | 5.3106 | 3.1216 |
| hsp90_cmpd_16__to__cmpd_17 | W903 | W:903 | 0.0000 | 1.3339 | 1.4874 | 2.7894 |
| hsp90_cmpd_9__to__cmpd_7 | W901 | W:901 | 0.0000 | 1.9377 | 1.2985 | 3.3748 |
| hsp90_cmpd_9__to__cmpd_7 | W902 | W:902 | 0.0000 | 1.7927 | 2.7173 | 4.7256 |
| hsp90_cmpd_9__to__cmpd_7 | W903 | W:903 | 0.0000 | 3.1739 | 1.1903 | 3.8856 |

## Check 3: Stage-1 OpenFE `runs_slice` Setup & `hybrid_system` Integrity

| task_id | sha256_ok | ca_rmsd (A) | pdb_cryst1 | bnd_box (nm) | fre_box (nm) | ghosts | bnd_pdb_min_nb (A) | rec_w_to_lig_min (A) | xml_w_sol_min (A) | overall_min_nb (A) | no_clash_1p5A |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| unseeded_dry__hsp90_cmpd_12__to__cmpd_10 | 1 | 0.0000 | 0 | 8.3847 | 3.0000 | 0 | 2.1425 | 99.0000 | 1.8389 | 1.8389 | 1 |
| unseeded_dry__hsp90_cmpd_16__to__cmpd_17 | 1 | 0.0000 | 0 | 8.3847 | 3.0000 | 0 | 2.1425 | 99.0000 | 1.8988 | 1.8988 | 1 |
| unseeded_dry__hsp90_cmpd_9__to__cmpd_7 | 1 | 0.0000 | 0 | 8.3847 | 3.0000 | 0 | 2.1147 | 99.0000 | 1.8014 | 1.8014 | 1 |
| crystal_retained__hsp90_cmpd_12__to__cmpd_10 | 1 | 0.0000 | 0 | 8.3307 | 3.0000 | 0 | 2.1425 | 0.7831 | 0.7835 | 0.7831 | 0 |
| crystal_retained__hsp90_cmpd_16__to__cmpd_17 | 1 | 0.0000 | 0 | 8.3307 | 3.0000 | 0 | 2.1425 | 0.2975 | 0.2972 | 0.2972 | 0 |
| crystal_retained__hsp90_cmpd_9__to__cmpd_7 | 1 | 0.0000 | 0 | 8.3307 | 3.0000 | 0 | 2.1147 | 1.7927 | 1.7932 | 1.7927 | 1 |
| gcmc_seeded__hsp90_cmpd_12__to__cmpd_10 | 1 | 0.8624 | 0 | 8.4499 | 3.0000 | 0 | 2.0637 | 2.7160 | 1.9740 | 1.9740 | 1 |
| gcmc_seeded__hsp90_cmpd_16__to__cmpd_17 | 1 | 1.0000 | 0 | 7.7664 | 3.0000 | 0 | 2.1107 | 2.7894 | 2.1267 | 2.1107 | 1 |
| gcmc_seeded__hsp90_cmpd_9__to__cmpd_7 | 1 | 0.8748 | 0 | 8.2406 | 3.0000 | 0 | 2.0768 | 2.5049 | 2.2428 | 2.0768 | 1 |

### Closest Non-Bonded Pairs Per Stage-1 Task

| task_id | hybrid_system.pdb closest non-bonded pair | complex_receptor water vs hybrid UNK closest pair |
|---|---|---|
| unseeded_dry__hsp90_cmpd_12__to__cmpd_10 | `HIS210:ND1--HIS210:NE2` (2.1425 A) | `no_waters` (99.0000 A) |
| unseeded_dry__hsp90_cmpd_16__to__cmpd_17 | `HIS210:ND1--HIS210:NE2` (2.1425 A) | `no_waters` (99.0000 A) |
| unseeded_dry__hsp90_cmpd_9__to__cmpd_7 | `UNK0:C2x--UNK0:C12x` (2.1147 A) | `no_waters` (99.0000 A) |
| crystal_retained__hsp90_cmpd_12__to__cmpd_10 | `HIS210:ND1--HIS210:NE2` (2.1425 A) | `HOHW:902--UNK:Cl3x` (0.7831 A) |
| crystal_retained__hsp90_cmpd_16__to__cmpd_17 | `HIS210:ND1--HIS210:NE2` (2.1425 A) | `HOHW:902--UNK:C8x` (0.2975 A) |
| crystal_retained__hsp90_cmpd_9__to__cmpd_7 | `UNK0:C2x--UNK0:C12x` (2.1147 A) | `HOHW:902--UNK:C2x` (1.7927 A) |
| gcmc_seeded__hsp90_cmpd_12__to__cmpd_10 | `GLN2:OE1--GLN2:NE2` (2.0637 A) | `HOHA:288--UNK:N3x` (2.7160 A) |
| gcmc_seeded__hsp90_cmpd_16__to__cmpd_17 | `GLU10:OE1--GLU10:OE2` (2.1107 A) | `HOHA:227--UNK:C17x` (2.7894 A) |
| gcmc_seeded__hsp90_cmpd_9__to__cmpd_7 | `GLU138:OE1--GLU138:OE2` (2.0768 A) | `HOHA:272--UNK:O1x` (2.5049 A) |

## Control FT1: Planted Defective-File Results

| planted_id | defect_type | passed_audit | detail |
|---|---|---:|---|
| ft01_pdb_nan_coord | pdb_nan_coord | 0 | line 1: non-finite coordinate |
| ft02_pdb_ghost_water | pdb_ghost_water | 0 | ghost_count=1 |
| ft03_pdb_small_free_box | pdb_box_lt_3nm | 0 | cryst1_nm=(2.2, 2.2, 2.2) |
| ft04_pdb_interresidue_clash | pdb_clash_lt_1p5A | 0 | min_dist=0.500A |
| ft05_pdb_his_tautomer_mismatch | pdb_his_hd1_to_he2 | 0 | his_match=False |
| ft06_pdb_missing_terminal_cap | pdb_missing_nme | 0 | n_res=218 vs 219 |
| ft07_sdf_water_clash | sdf_water_clash_lt_2A | 0 | min_dist=0.500A |
| ft08_sdf_corrupted_molblock | sdf_corrupted | 0 | parsed_mols=0 |
| ft09_json_sha256_mismatch | json_sha256_mismatch | 0 | sha256_mismatch |
| ft10_json_malformed | json_malformed | 0 | Expecting value: line 1 column 44 (char 43) |
