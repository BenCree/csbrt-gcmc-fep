# RTX 4090 Launch Playbook — `cry1_cry2_prospective_panel_27p5ns_md` (`F1`)

This playbook records exact pre-registered submission and 60-second liveness commands for the 48-run prospective panel (`16` PDB-only complexes: `8` CRY1 + `8` CRY2 × `3` independent SPO seeds). Do **not** launch on excluded host `g0`. Do **not** fabricate trajectory receipts.

## 1. Cost & Wall-Clock Reconciliation (Guard 8)

| Stage | Packing (`k`) | Tasks | Cost per run | Total GPU-h | 1× RTX 4090 wall clock | 4× RTX 4090 wall clock |
| --- | --- | --- | --- | --- | --- | --- |
| `5.0 ns` explicit-water pre-gate (`1250` frames) | `k = 4` packed | `48` | `0.42 GPU-h` | `20.16 GPU-h` | `~20.2 h` (`20.16 h`) | `~5.0 h` (`5.04 h`) |
| `27.5 ns` coupled SPO-GCMC+MD (`6875` frames) | `k = 2` packed | `48` | `2.45 GPU-h` | `117.60 GPU-h` | `~4.9 d` (`117.60 h`) | `~1.2 d` (`29.40 h`) |
| `27.5 ns` coupled SPO-GCMC+MD (unpacked upper) | `k = 1` unpacked | `48` | `3.38 GPU-h` | `162.24 GPU-h` | `~6.8 d` (`162.24 h`) | `~1.7 d` (`40.56 h`) |
| Combined (`5.0 ns` gate + `27.5 ns` full) | `k = 4` then `k = 2`/`1` | `96` jobs | `2.87–3.80 GPU-h/slot` | `137.76–182.40 GPU-h` | `5.7–7.6 d` | `1.4–1.9 d` |

## 2. Inputs & Manifests

Four strictly disjoint 12-row manifests cover `task_id` `0..47` with collision-free RNG seeds `202700001..202747424` (stride `1009`):

- `data/pareto_cry1_12.csv` (`task_id` `0..11`, CRY1 minimax-Pareto + `KL001` in `cry1_7dli`)
- `data/pareto_cry2_12.csv` (`task_id` `12..23`, CRY2 minimax-Pareto + `SHP656` in `cry2_7ej9`/`cry2_7v8z`)
- `data/probes_cry1_12.csv` (`task_id` `24..35`, CRY1 mechanism & assay probes in `cry1_7dli`)
- `data/probes_cry2_12.csv` (`task_id` `36..47`, CRY2 mechanism & assay probes in `cry2_7v8z`)

Every run uses unrestrained protein (`backbone_k_kj_mol_nm2 = 0.0`), `gamma_wat = 1.0`, `cone_deg = 52.0`, `sphere_radius_A = 10.0`, `adams_b = -5.288`, and `dcd_stride = 1`. Native crystal control `SHP656` in `cry2_7v8z` carries `packing_fraction = 0.9593` and is explicitly marked `is_crystal_control = 1`.

## 3. Stage 1 — `5.0 ns` Pre-Gate (`k = 4` packed, `20.16 GPU-h`)

Replace `cluster/run_f1_gate_5ns.sbatch` and `cluster/verify_f1_gate_5ns.py` with the target cluster runner path once deployed on the RTX 4090 host (`thira`, excluding `g0`).

```bash
python3 /home/ben/code/claimcheck/jobreg.py submit \
  cluster/run_f1_gate_5ns.sbatch \
  --expect '/work/ben/f1_panel_27p5ns/gate_5ns/task_*/receipt.json' \
  --check 'python3 cluster/verify_f1_gate_5ns.py' \
  --question 'Do all 48 F1 5.0 ns k=4 packed pre-gate runs complete with intact PBC chains, finite energies, WA1/WA2 occupancy >= 0.75, and ligand RMSD <= 2.5 A?' \
  --sbatch-arg='--gres=gpu:1' \
  --sbatch-arg='--exclude=g0' \
  --env='PACKING_K=4,N_FRAMES=1250,BACKBONE_K=0.0,GAMMA_WAT=1.0'
```

Verify liveness 60 seconds after launch (replace `<SLURM_JOB_ID>` with the job ID returned by `jobreg.py submit`):

```bash
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <SLURM_JOB_ID> \
  --after 60 \
  --early '/work/ben/f1_panel_27p5ns/gate_5ns/task_*/run.log' \
  --expect '/work/ben/f1_panel_27p5ns/gate_5ns/task_*/receipt.json' \
  --min-files 48 \
  --log '/work/ben/f1_panel_27p5ns/gate_5ns/slurm.out' \
  --report results/launchcheck_gate_5ns.json
```

Only proceed to Stage 2 if `launchcheck` returns `running`/`ok` with zero errors and `jobreg.py verify <SLURM_JOB_ID>` exits `0`.

## 4. Stage 2 — `27.5 ns` Full Coupled SPO-GCMC+MD (`k = 2` packed to unpacked, `117.6–162.2 GPU-h`)

Submit the full 48-task coupled SPO-GCMC+MD campaign (`6875` frames at `4.0 ps/frame`, `k = 2` packed default `117.60 GPU-h`; switch `PACKING_K=1` only if VRAM/throughput requires unpacked mode up to `162.24 GPU-h`):

```bash
python3 /home/ben/code/claimcheck/jobreg.py submit \
  cluster/run_f1_full_27p5ns.sbatch \
  --expect '/work/ben/f1_panel_27p5ns/full_27p5ns/task_*/receipt.json' \
  --check 'python3 cluster/verify_f1_full_27p5ns.py' \
  --question 'Across 16 PDB-only CRY1/CRY2 complexes x 3 SPO seeds at 27.5 ns, do dual-isoform Pareto leads retain pose <= 2.5 A and WA1/WA2 >= 0.75, and do SPO-hydrated runs outperform dry-emptied controls on ligand RMSD and ProLIF retention?' \
  --sbatch-arg='--gres=gpu:1' \
  --sbatch-arg='--exclude=g0' \
  --env='PACKING_K=2,N_FRAMES=6875,BACKBONE_K=0.0,GAMMA_WAT=1.0'
```

Verify liveness 60 seconds after launch:

```bash
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <SLURM_JOB_ID> \
  --after 60 \
  --early '/work/ben/f1_panel_27p5ns/full_27p5ns/task_*/run.log' \
  --expect '/work/ben/f1_panel_27p5ns/full_27p5ns/task_*/receipt.json' \
  --min-files 48 \
  --log '/work/ben/f1_panel_27p5ns/full_27p5ns/slurm.out' \
  --report results/launchcheck_full_27p5ns.json
```

## 5. Post-Run Adjudication

Once all 48 Stage-1 and 48 Stage-2 receipts pass `jobreg.py verify`, stage the real trajectory tables (`data/gate_5ns_trajectories_48.csv`, `data/panel_27p5ns_trajectories_48.csv`, `data/panel_27p5ns_paired_spo_vs_dry_16.csv`), promote the `[[datasets]]`, `[[variables]]`, and `[[relationships]]` blocks from `context.pending.toml` into `context.toml`, and re-run `snakemake -c1` followed by all 5 verification gates.
