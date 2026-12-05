# Three-mode Stage-1 OpenFE setup comparison (unseeded_dry, crystal_retained, gcmc_seeded)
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

load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/stage1_pulled/runs_slice/unseeded_dry/rep1/hsp90_cmpd_9__to__cmpd_7/setup/complex_receptor.pdb, setup_unseeded_dry
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/stage1_pulled/runs_slice/crystal_retained/rep1/hsp90_cmpd_9__to__cmpd_7/setup/complex_receptor.pdb, setup_crystal_retained
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/logs/pymol_work/gcmc_seeded_aligned_3rlp.pdb, setup_gcmc_seeded
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_9.sdf, cmpd_9
load /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/structures_cutout/cmpd_7.sdf, cmpd_7

hide everything, all
show cartoon, setup_unseeded_dry and polymer.protein
color grey85, setup_unseeded_dry and polymer.protein
set cartoon_transparency, 0.60, setup_unseeded_dry

select pocket_dry, setup_unseeded_dry and polymer.protein and resi 48+51+52+58+93+97+98+138+184 and not elem H
show sticks, pocket_dry
color grey75, pocket_dry and elem C
util.cnc pocket_dry

show sticks, (cmpd_9 or cmpd_7) and not elem H
color brightorange, cmpd_9 and elem C
color cyan, cmpd_7 and elem C
util.cnc cmpd_9
util.cnc cmpd_7

select crystal_pocket_wat, (setup_crystal_retained and resn HOH and elem O) within 8.0 of cmpd_9
show spheres, crystal_pocket_wat
color red, crystal_pocket_wat
set sphere_scale, 0.35, crystal_pocket_wat

select gcmc_pocket_wat, (setup_gcmc_seeded and resn HOH and elem O) within 8.0 of cmpd_9
show spheres, gcmc_pocket_wat
color marine, gcmc_pocket_wat
set sphere_scale, 0.30, gcmc_pocket_wat

disable cmpd_7
zoom (cmpd_9 or pocket_dry or gcmc_pocket_wat), 2.5
turn y, -20
turn x, 12
scene three_modes_cmpd9, store
hide labels
ray 2400, 1800
png /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/figures/pymol_07_three_modes_water_shell_cmpd9.png, width=2400, height=1800, dpi=300
enable cmpd_7
save /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals/pymol/hsp90_3rlp_three_modes_setup_comparison.pse
quit
