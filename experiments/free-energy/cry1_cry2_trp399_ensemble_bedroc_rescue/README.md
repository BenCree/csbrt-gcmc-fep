# cry1_cry2_trp399_ensemble_bedroc_rescue (Experiment F2)

Pre-GPU staging, two-sided validation controls, and `claimcheck` belief-graph
supersession for Experiment **F2**: 4-state `Trp399`/`Trp417` rotamer-basin
ensemble cross-docking + `0.8 ns` SPO side-chain relaxation + `MACE-POLAR-1M`/`UMA`
scoring across `129` CRY1 and `123` CRY2 Butina clusters (`252 × 4 = 1,008` tasks,
packed `k = 6` into `168` batches, **`82.80 GPU-h`** planned on RTX 4090:
`~3.5 d` on 1× 4090, `~20.7 h` on 4× 4090, `~10.4 h` on 8× 4090).

No GPU docking or BEDROC results have been run or fabricated here. Prospective
post-GPU `BEDROC20` (`alpha = 20.0`) and `ROC-AUC` paired-difference claims are
pre-registered in [`context.pending.toml`](context.pending.toml) under
`family = "trp_ensemble_f2"`.

## Template PDB Panel (Strictly Deposited RCSB Entries)

| Rotamer basin | Manifest | CRY1 PDB (ligand) | CRY2 PDB (ligand) | Seed range | Planned GPU-h |
| --- | --- | --- | --- | --- | ---: |
| `Trp-in` | `data/basin_in_252.csv` | `6LUE` (`KL201`) | `7V8Z` (`SHP656`) | `410000..410251` | 20.70 |
| `Trp-mid` | `data/basin_mid_252.csv` | `6KX4` (apo) | `4I6E` (apo) | `420000..420251` | 20.70 |
| `Trp-out` | `data/basin_out_252.csv` | `7DLI` (`KL001`) | `7EJ9` (`TH301`) | `430000..430251` | 20.70 |
| `flipped-chi2` | `data/basin_chi2_252.csv` | `6KX7` (`TH301`) | `6KX8` (`TH301`) | `440000..440251` | 20.70 |

**Primary-source provenance notes:**
- Cluster counts come directly from `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip`
  (`cry1_13crystal_ablation_screen.csv`: `129` unique CRY1 Butina clusters;
  `cry2_5crystal_retrospective_screen.csv`: `123` unique CRY2 Butina clusters).
- Zero quarantined non-RCSB structures (`cry1_an139_*`, `cry1_an174`, `cry1_h08`,
  `cry1_tboc_*`) are used as receptor templates. Two CRY1 ligand clusters
  (`butina_c4625`, `butina_c4626`) are tagged `internal_xstal_pending_rcsb_ligand`.
- `cry2_crystals_8.csv` annotates `7EJ9` (`TH301`, `527.11 A^3` pocket cavity,
  `chi1 = 179.931 deg`, `chi2 = 88.873 deg`) as `Trp417-in`; the literal source
  label is retained in `source_trp_rotamer` alongside `rotamer_basin = "Trp-out"`.

## Belief-Graph Supersession

`context.toml` declares `trp399_rotamer_ensemble_score --supersedes--> rigid_0p85_crossdock_shyd`.
Because `supersedes` has `doubt = NOWHERE` in `claimcheck.vocabulary`, the
`falsified` caveat recorded on `rigid_0p85_crossdock_shyd` (negative hydrated minus
dry `BEDROC20` on 8/8 CRY1 crystals and 4/5 CRY2 crystals) stops cleanly at the
superseded node instead of contaminating the new F2 ensemble node. Meanwhile,
`trp399_rotamer_ensemble_score` explicitly carries its own `status = "untested"`
prospective claim (`ensemble_rescues_cry1_bedroc20_vs_dry`) until RTX 4090 results
exist.

## Reproduce & Verify

```bash
snakemake -n && snakemake -c1
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```

See [`cluster/LAUNCH_4090.md`](cluster/LAUNCH_4090.md) for `jobreg.py submit` and
`launchcheck --after 60 --early` commands.
