import json
from pathlib import Path
from pymol import cmd
items = [('pse_master_inspection', '/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/pymol/hsp90_3rlp_master_inspection.pse'), ('pse_three_modes_comparison', '/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/pymol/hsp90_3rlp_three_modes_setup_comparison.pse'), ('pocket_10A_crystal_cmpd7', '/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/hsp90_3rlp_pocket_10A_with_crystal_waters_and_cmpd7.pdb'), ('pocket_10A_clash_crystal_cmpd12', '/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/hsp90_3rlp_pocket_10A_CLASH_crystal_waters_and_cmpd12.pdb'), ('pocket_10A_clash_crystal_cmpd9', '/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/hsp90_3rlp_pocket_10A_CLASH_crystal_waters_and_cmpd9.pdb'), ('pocket_10A_gcmc_seeded_cmpd9', '/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/hsp90_3rlp_pocket_10A_GCMC_SEEDED_cmpd9.pdb')]
results = {}
for aid, path_str in items:
    cmd.reinitialize()
    try:
        p = Path(path_str)
        if not p.is_file() or p.stat().st_size == 0:
            results[aid] = 0
            continue
        cmd.load(path_str)
        results[aid] = int(cmd.count_atoms('all'))
    except Exception:
        results[aid] = 0
Path('/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/logs/pymol_work/loadback/pymol_counts.json').write_text(json.dumps(results, indent=2), encoding='utf-8')
