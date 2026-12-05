# Reproducible PyMOL inspection and ray-tracing script for hsp90_kung (3RLP)
reinitialize
bg_color white
set ray_opaque_background, on
set ray_shadows, off
set ray_trace_mode, 0
set antialias, 2
set specular, 0.25
set ambient, 0.40
set direct, 0.65
set stick_radius, 0.16
set stick_h_scale, 0.85
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set label_size, 14

load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged/inputs/hsp90_kung_3rlp_crystal.pdb, crystal_3rlp
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/logs/pymol_work/buried_waters_W901_W903.pdb, W901_W902_W903
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/logs/pymol_work/gcmc_waters_8A_cmpd9.pdb, gcmc_waters_cmpd9
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/logs/pymol_work/s0_waters_8A_cmpd12.pdb, s0_waters_cmpd12
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/logs/pymol_work/s0_waters_8A_cmpd16.pdb, s0_waters_cmpd16
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_7.sdf, cmpd_7
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_8.sdf, cmpd_8
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_9.sdf, cmpd_9
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_10.sdf, cmpd_10
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_11.sdf, cmpd_11
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_12.sdf, cmpd_12
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_13.sdf, cmpd_13
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_14.sdf, cmpd_14
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_15.sdf, cmpd_15
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_16.sdf, cmpd_16
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_17.sdf, cmpd_17

# Receptor styling: grey85 cartoon + light-grey pocket sticks + 4 distinct histidines
hide everything, all
show cartoon, crystal_3rlp and polymer.protein
color grey85, crystal_3rlp and polymer.protein
select pocket_res, crystal_3rlp and polymer.protein and resi 48+51+52+58+93+97+98+138+184 and not elem H
show sticks, pocket_res
color grey75, pocket_res and elem C
util.cnc pocket_res
select receptor_his, crystal_3rlp and polymer.protein and resi 77+154+189+210 and (not elem H or name HD1+HE2)
color forest, crystal_3rlp and resi 77 and elem C
color purple, crystal_3rlp and resi 154 and elem C
color lime, crystal_3rlp and resi 189 and elem C
color gold, crystal_3rlp and resi 210 and elem C
util.cnc receptor_his

# Ligands: monocyclic cyan/deepteal, bicyclic pyrrolopyrimidines brightorange/tv_orange
show sticks, cmpd_* and not elem H
color cyan, cmpd_7 and elem C
color deepteal, cmpd_8 and elem C
color brightorange, (cmpd_9 or cmpd_12 or cmpd_15 or cmpd_17) and elem C
color tv_orange, (cmpd_10 or cmpd_11 or cmpd_13 or cmpd_14 or cmpd_16) and elem C
util.cnc cmpd_*

# Restored 3RLP crystal waters (red spheres) and Loch GCMC pocket waters (marine spheres)
show spheres, W901_W902_W903 and elem O
color red, W901_W902_W903 and elem O
set sphere_scale, 0.35, W901_W902_W903
show spheres, gcmc_waters_cmpd9 and elem O
color marine, gcmc_waters_cmpd9 and elem O
set sphere_scale, 0.30, gcmc_waters_cmpd9
show spheres, s0_waters_cmpd12 and elem O
color slate, s0_waters_cmpd12 and elem O
set sphere_scale, 0.28, s0_waters_cmpd12
show spheres, s0_waters_cmpd16 and elem O
color slate, s0_waters_cmpd16 and elem O
set sphere_scale, 0.28, s0_waters_cmpd16

# Distance objects: polar crystal-water H-bonds and < 2.0 A steric clashes
distance hbonds_crystal_waters, (W901_W902_W903 and elem O), ((crystal_3rlp and resi 93+51+52 and (elem N or elem O)) or (cmpd_7 and (elem N or elem O))), 3.2, 0
color yellow, hbonds_crystal_waters
set dash_width, 2.5, hbonds_crystal_waters
set dash_gap, 0.25, hbonds_crystal_waters
distance SEVERE_CLASH_0p20A, (W901_W902_W903 and elem O), (cmpd_12 and not elem H), 2.0, 0
color magenta, SEVERE_CLASH_0p20A
set dash_radius, 0.12, SEVERE_CLASH_0p20A
set dash_gap, 0.15, SEVERE_CLASH_0p20A
distance SEVERE_CLASH_cmpd9, (W901_W902_W903 and elem O), (cmpd_9 and not elem H), 2.0, 0
color hotpink, SEVERE_CLASH_cmpd9
set dash_radius, 0.12, SEVERE_CLASH_cmpd9
set dash_gap, 0.15, SEVERE_CLASH_cmpd9

# Scene F1: Pocket overview of all 11 ligands
disable all
enable crystal_3rlp
enable W901_W902_W903
enable hbonds_crystal_waters
enable cmpd_7 cmpd_8 cmpd_9 cmpd_10 cmpd_11 cmpd_12 cmpd_13 cmpd_14 cmpd_15 cmpd_16 cmpd_17
set cartoon_transparency, 0.35, crystal_3rlp
zoom (cmpd_9 or pocket_res), 3.0
turn y, 18
turn x, -12
scene F1_pocket_all_11_ligands, store
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_01_pocket_overview_11_ligands.png, width=2400, height=1800, dpi=300

# Scene F2: 0.20 A clash on cmpd_12 vs 2.96 A clearance on cmpd_7 (exact matched camera)
disable all
enable crystal_3rlp
enable W901_W902_W903
enable cmpd_12
enable SEVERE_CLASH_0p20A
set cartoon_transparency, 0.72, crystal_3rlp
set sphere_transparency, 0.28, W901_W902_W903
zoom (W901_W902_W903 or cmpd_12 or (crystal_3rlp and resi 93+51+52)), 1.6
turn y, -62
turn x, 22
scene F2_clash_0p20A_cmpd12_vs_cmpd7, store
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_02_clash_zoom_cmpd12_0p20A.png, width=2400, height=1800, dpi=300

disable SEVERE_CLASH_0p20A
disable cmpd_12
enable cmpd_7
enable hbonds_crystal_waters
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_03_no_clash_cmpd7_monocyclic.png, width=2400, height=1800, dpi=300
set sphere_transparency, 0.0, W901_W902_W903

# Scene F3: Red crystal waters vs marine Loch GCMC waters around cmpd_9
disable all
enable crystal_3rlp
enable W901_W902_W903
enable gcmc_waters_cmpd9
enable cmpd_9
enable SEVERE_CLASH_cmpd9
set cartoon_transparency, 0.65, crystal_3rlp
zoom (W901_W902_W903 or cmpd_9 or (crystal_3rlp and resi 93+51+52)), 3.2
turn y, -22
turn x, 10
scene F3_crystal_vs_gcmc_waters_cmpd9, store
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_04_crystal_vs_gcmc_seeded_cmpd9.png, width=2400, height=1800, dpi=300

# Scene F4: Ring-breaking overlays cmpd_9 -> cmpd_7 and cmpd_9 -> cmpd_8
disable all
enable crystal_3rlp
enable W901_W902_W903
enable hbonds_crystal_waters
enable cmpd_9
enable cmpd_7
set cartoon_transparency, 0.65, crystal_3rlp
zoom (cmpd_9 or cmpd_7 or (crystal_3rlp and resi 93+51+52)), 2.8
turn y, 16
turn x, -10
scene F4_ring_breaking_cmpd9_to_7_8, store
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_05_ring_breaking_cmpd9_to_cmpd7.png, width=2400, height=1800, dpi=300

disable cmpd_7
enable cmpd_8
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_06_ring_breaking_cmpd9_to_cmpd8.png, width=2400, height=1800, dpi=300

# Scene F5: All 4 receptor Histidines (2 HID, 1 HIE, 1 HIP) with explicit HD1/HE2
disable all
enable crystal_3rlp
enable cmpd_9
hide sticks, pocket_res
show sticks, receptor_his
set stick_radius, 0.28, receptor_his
set cartoon_transparency, 0.55, crystal_3rlp
zoom (receptor_his or cmpd_9), 4.5
turn y, -35
turn x, 10
scene F5_receptor_histidines, store
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_08_receptor_histidine_states.png, width=2400, height=1800, dpi=300

# Restore pocket sticks and F1 scene as default opening state for interactive .pse
show sticks, pocket_res
set stick_radius, 0.16, receptor_his
hide sticks, receptor_his and elem H
show labels
scene F1_pocket_all_11_ligands, recall
save /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/pymol/hsp90_3rlp_master_inspection.pse
quit
