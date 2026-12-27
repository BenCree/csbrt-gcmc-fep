# RTX 4090 Launch Runbook — Experiment F2 (`cry1_cry2_trp399_ensemble_bedroc_rescue`)

No GPU jobs have been submitted yet. Execute this runbook only after staged CSVs
pass `snakemake -c1`, `validate --check`, `scrutiny --check`, and `pytest -q tests`.

## Budget & Throughput

| Metric | Per Basin | Total (4 Basins) |
| --- | ---: | ---: |
| Butina clusters (`129` CRY1 + `123` CRY2) | 252 | 1,008 tasks |
| Packed GPU batches (`k = 6` tasks/batch) | 42 | 168 batches |
| SPO side-chain relaxation (`0.8 ns`/task) | 201.6 ns | 806.4 ns |
| Scoring stack | `MACE-POLAR-1M` + `UMA` | `MACE-POLAR-1M` + `UMA` |
| RTX 4090 GPU-hours (planned) | 20.70 GPU-h | **82.80 GPU-h** |
| Wall clock on 1× RTX 4090 | ~20.7 h | **~3.5 d** (82.80 h) |
| Wall clock on 4× RTX 4090 | ~5.2 h | **~20.7 h** |
| Wall clock on 8× RTX 4090 | ~2.6 h | **~10.4 h** |

## Template PDB Panel (Strictly Deposited RCSB Entries)

| Basin | Manifest | CRY1 PDB (ligand) | CRY2 PDB (ligand) | Seed Range |
| --- | --- | --- | --- | --- |
| `Trp-in` | `data/basin_in_252.csv` | `6LUE` (`KL201`) | `7V8Z` (`SHP656`) | `410000..410251` |
| `Trp-mid` | `data/basin_mid_252.csv` | `6KX4` (apo) | `4I6E` (apo) | `420000..420251` |
| `Trp-out` | `data/basin_out_252.csv` | `7DLI` (`KL001`) | `7EJ9` (`TH301`) | `430000..430251` |
| `flipped-chi2` | `data/basin_chi2_252.csv` | `6KX7` (`TH301`) | `6KX8` (`TH301`) | `440000..440251` |

Note: zero quarantined non-RCSB structures (`cry1_an139_*`, `cry1_an174`, `cry1_h08`,
`cry1_tboc_*`) are used as receptor templates.

## 1. Pre-flight & Submit with `jobreg.py`

Submit one basin array (`42` packed batches × `k = 6` = `252` tasks, `20.70 GPU-h`)
or all 4 basins (`168` batches = `1,008` tasks, `82.80 GPU-h`) using `claimcheck`'s
job registry so provenance, expected outputs, and acceptance checks are logged:

```bash
python3 /home/ben/code/claimcheck/jobreg.py submit cluster/run_f2_ensemble_4090.sbatch \
  --resume \
  --sbatch-arg="--array=1-168%4" \
  --sbatch-arg="--gres=gpu:rtx4090:1" \
  --env="PACK_K=6" \
  --env="SPO_RELAX_NS=0.8" \
  --env="SCORING_STACK=MACE-POLAR-1M+UMA" \
  --question="F2: 4-state Trp399/Trp417 rotamer-basin ensemble BEDROC20/ROC-AUC rescue vs dry docking and heavy-atom size (82.80 GPU-h on RTX 4090)" \
  --expect "/work/cry1_cry2_trp399_ensemble_bedroc_rescue/batches/*/receipt.json" \
  --expect "/work/cry1_cry2_trp399_ensemble_bedroc_rescue/batches/*/scores.parquet" \
  --check "python3 -c 'import glob; assert len(glob.glob(\"/work/cry1_cry2_trp399_ensemble_bedroc_rescue/batches/*/receipt.json\")) == 168'"
```

Replace `%4` with `%1` (1× RTX 4090, `~3.5 d`) or `%8` (8× RTX 4090, `~10.4 h`) as
allocated. For dry-run inspection before submitting, append `--dry-run`.

## 2. Early Launch Check (`launchcheck --after 60 --early`)

Immediately after obtaining `<JOBID>` from `jobreg.py submit`, verify within 60 s
that the job started cleanly and began writing early heartbeat/log artifacts rather
than failing silently in the queue:

```bash
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <JOBID> \
  --after 60 \
  --early "/work/cry1_cry2_trp399_ensemble_bedroc_rescue/batches/*/started.json" \
  --expect "/work/cry1_cry2_trp399_ensemble_bedroc_rescue/batches/*/receipt.json" \
  --min-files 168
```

## 3. Reconcile & Adjudicate Post-GPU Results

1. Verify all 168 batch receipts and Guard-8 `wall_seconds * gres_gpu / 3600` totals
   with `python3 /home/ben/code/claimcheck/jobreg.py verify <JOBID>`.
2. Aggregate per-cluster scores into single-isoform tables
   `data/f2_cry1_ensemble_scores_129.csv` and `data/f2_cry2_ensemble_scores_123.csv`
   without pooling CRY1 and CRY2.
3. Move all pre-registered claims verbatim from `context.pending.toml` into
   `context.toml` (`family = "trp_ensemble_f2"`), leaving `claimed` / `claimed_range`
   untouched.
4. Re-run `snakemake -c1` and all 5 verification gates.
