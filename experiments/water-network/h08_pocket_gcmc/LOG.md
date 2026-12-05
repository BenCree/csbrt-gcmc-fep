# h08_pocket_gcmc

The pocket water count against simulation time, N(t), and whether it has equilibrated.

Experiment directory: `/home/ben/code/projects/water-network/experiments/h08_pocket_gcmc`

## State, 2026-11-16 afternoon: both decisions taken, the H08 arm built and submitted

Both blocking decisions came back from the project owner and the arm is built, tested and
queued. The EV-A71 arm is unchanged and still in the system after the shared scripts were
edited: `python -m claimcheck.grading .` reports 11 of 11 quotable, `--check` exits 0,
`--origins` reports 6 of 6, `results/graph.ttl` is present and 7 claims are adjudicated.
26 tests pass, up from 17.

### The decisions, and what each turned out to mean

**H08 IS THE ALCOHOL** (project owner, 2026-11-16): the OCH2CH2NH- form, carboxylate
deprotonated, C19H25N6O4-, net formal charge -1, multiplicity 1. The staged SDF is already that
molecule and `data/h08_ligand_charged.json` records the agreement between the decision and the
graph's own formal charge. **`cry_dynamics_deeptime` and `h08_binding_mode_md` simulated the
ALDEHYDE.** Nothing from those runs may be pooled with anything here.

**BOTH ARMS RUN** (project owner, 2026-11-16), registered as separate claims and never pooled.
His reason was that `drop` asks whether GCMC finds the deposited water and `keep` whether it
retains it. **The second half of that reading does not survive the source.**
`ev71_equilibrate.py` calls `sampler.delete_waters(context)` before the minimiser at the start
of UVT1, and `loch/_sampler.py:857` documents it as "Delete any waters within the GCMC sphere.
(Convert to ghosts.)". Every water inside the 10 A sphere is deleted at the start of UVT1 in
**both** arms. `data/pocket_before_h08.json` counts **7 of the 250** deposited waters inside
that radius, so `keep` retains 243 waters all of which are outside the sphere and none inside.
The arms differ in the water around the pocket, not in the water in it, and no run of this
pipeline can ask whether GCMC retains deposited pocket water. Asking that needs the
`delete_waters` call removed, which is a change to the owner's pipeline and his decision.

### H4 was untestable and is withdrawn, replaced by H4b before any data existed

`UVT1_INITIAL_ATTEMPTS` is 10,000 and `ev71_equilibrate.py` performs that move **before** the
cycle loop, so before the first `write_ghost_residues()` and the first `print_sampler`: 9.1% of
the stage's attempts leave no record. If the pocket fills inside them the twin passes by
construction. Two further defects: **UVT1 writes no trajectory at all**, so H4's declared
geometric column could never have been computed, and the stage is 1.1 ps of MD. H4b is the
dated replacement, on `n_sphere_loch` from the sampler's own report, with UVT1 run at
`--initial-attempts 0 --uvt1-cycles 110`: the same 110,000 attempts with every one inside a
reported cycle. The acceptance check refuses a run whose recorded `initial_attempts` is not 0.
**The deviation is the owner's to accept or reverse.**

### N(t) is saved this time, and it brings the Monte Carlo counters with it

`ev71_loch_common.print_sampler` writes `sphere_waters`, `accepted_transitions`, `insertions`
and `deletions` to stdout every cycle, and nothing in the pipeline keeps them.
`scripts/sampler_log_trace.py` writes all of it, per cycle. `num_waters()` is Loch's own count
of waters in the GCMC region, so there are now **two independent N(t)**, the sampler's and a
geometric pass over the DCD, and their agreement is the known-answer claim H6.
`num_insertions()` and `num_deletions()` are **accepted** counts, which is what
`monte_carlo/mc-05` means by separating exchange from diffusion, and that check now has a data
path where it had none.

**`mc-04` does NOT close, and the column is named so nobody reads it as though it did.** Loch
computes its own acceptance rate at `loch/_sampler.py:1031` as `num_accepted_attempts() /
(num_moves * num_attempts)`, which confirms the denominator, but `print_sampler` emits
`num_accepted_moves()`, a different counter. The table carries
`accepted_transitions_per_attempt` and the summary beside it carries
`mc_04_acceptance_rate: null` with the reason. Closing mc-04 needs `num_accepted_attempts()`
added to `print_sampler`, which is a change to the owner's pipeline.

### What was wrong and is fixed

| was | now |
|---|---|
| `h08_prepared` named the raw receptor, had no charge, and `LOCH_PY` has no ambertools | preparation is stage 1 of `cluster/h08_gcmc.sbatch`, on thira, in `gcmc_holo`, per arm |
| `--ligand-charge` believed to fix the missing SDF metadata | it cannot: `ligand_record()` raises at line 123 before line 548 reads the flag. `rule h08_ligand_charged` writes the metadata into the file |
| `loch-gcmc` had **no nvcc**, so `ev71_loch_common.nvcc_path()` would have raised on every run | `cuda-nvcc 12.9.86` installed 2026-11-16 and both env files re-pinned |
| `h08_trace` expected `h08-loch-ghosts.dcd` | the trajectory is `{prefix}-raw.dcd`; confirmed against a finished run on disk |
| no sbatch, no jobreg call, no acceptance check | all three, the check reading `production.complete.json`, the ghost record and the sampler log by content, with arm identity from the recorded input sha256 |
| the H08 arm had no random control and no known answer | `H5`/`H6` registered per arm, with the shuffled and constant controls wired into `h08_blocks` |

A trap avoided: the only finished production marker on disk,
`/work/ben/ev71_nogcmc/runs/_smoke_nogcmc/x7259a/production/production.complete.json`, carries a
**nested** signature (`signature.inputs.prmtop`), because it was written by the separate
no-GCMC variant. The checked-out `ev71_production.py` writes a **flat** one. A parser built on
the file that was there to read would have passed on nothing this run produces. Both layouts
are accepted and which was found is recorded.

## CORRECTION, 2026-11-16: the "+9 histidine charge" was my reading, not the file's

**Retracted.** I reported that recfinal_h08.pdb carries nine doubly protonated histidines and a
histidine charge of +9. A structure audit at
`/home/ben/code/projects/targets/cry1/experiments/structure_audit/` could not reproduce it and
was right not to. The disagreement is about METHOD, not about which file.

**It is the same file.** All three copies named `recfinal_h08.pdb` under
`/home/ben/code/projects/targets/cry1/cry_nanocarbon/` are byte-identical, sha256
`ca284e2a78ba89075873b44b5d935d619dd868d646a74ab1fb8b8356786fdd50`, and the one I read is
`/home/ben/code/projects/targets/cry1/cry_nanocarbon/docked/secondary_pocket/itbm/H08/recfinal_h08.pdb`.
Not a different file, not a wrong path, and the audit did not miss it.

**Both readings are now in `data/h08_receptor_protonation.json` and they disagree on 9 of 10
residues:**

| reading | method | result |
|---|---|---|
| **by atom name** | `HD1` and `HE2` both present, which is exactly what `prepare_ev71_system.normalize_receptor` does | 9 HID + 1 HIE, **histidine charge 0**, 0 HIP |
| **by geometry** | a hydrogen within 1.3 A of each ring nitrogen, whatever it is called | 9 HIP + 1 HIE, **histidine charge +9** |

The cause: nine histidines carry `HD1` and a SECOND hydrogen named **`H`**, not `HE2`, sitting
**1.010 A from NE2**. The file holds 19 atoms named `H` in its histidines, 10 backbone amides
and 9 extra. By name there are only one `HE2` (A411) and nine `HD1`, so a name-based reader
sees nine HID and one HIE and never sees the ninth hydrogen at all. **The audit's reading is
the one the preparation uses, so for every practical purpose the deposited file's histidine
charge is 0 and its protein charge is +4, as the audit reports.** My geometric reading
describes a hydrogen that is really there and that a name-based reader silently drops.

This is precisely the mechanism flagged as affecting 20 of 69 files: two tools reading one file
and disagreeing about its charge. This file is one of them and it disagrees on nine residues.
`scripts/receptor_protonation_audit.py` now reports both readings and says which one the
preparation uses, because quoting either alone states a charge the other denies.

**The re-protonation still applies, and the reason is not the charge.**

1. **The file cannot be prepared as deposited, whatever its charge.** The duplicate atom name
   `H` is a hard refusal: jobs 110433 and 110434 both died on
   `Duplicate atom name 'H' in receptor residue ('A', '   7', ' ')`. That is independent of any
   protonation question.
2. The file is internally inconsistent on nine residues, and the two defensible readings differ
   by 9 charge units. Re-protonating resolves it explicitly instead of letting whichever tool
   reads next decide silently.
3. **The measured consequence is +1, not +8.** Against the deposited file read as the pipeline
   reads it, re-protonation changes histidine charge from 0 to +1 and protein charge from +4 to
   **+5**, verified from the built NonbondedForce. The one difference is A473, which PROPKA
   predicts as HIP and the deposited naming did not have. My earlier "+9 to +1" and "+13 to +5"
   were both wrong and are withdrawn.

Ben authorised re-protonating at pH 7 on the strength of the "+9" finding. The authorisation
still fits the action, because the file is unpreparable and ambiguous, but **he should know the
charge defect he authorised it against was not there**, and that the change is worth one
histidine rather than eight.

## The histidines, answered: re-protonated at pH 7, one HIP, histidine charge +1

**The decision** (project owner, 2026-11-16): re-protonate at pH 7 and record the state per
residue. Not all-HIP, not a blanket neutral default, not a receptor borrowed from elsewhere.

**SPRUCE IS NOT IN THIS REPOSITORY.** Grepping all of `csbrt-gcmc-fep` for `spruce`, `Spruce`
and `SPRUCE` returns nothing, so no OpenEye licence question arises and no fallback was needed
because there was nothing to fall back from. The repository's protonation path is
PDB2PQR/PROPKA: `protein_prep/run_all.sh` exports it as the "PDB2PQR/PROPKA binary (from the
`protonate` env) used for pH-based protonation", and
`aldo/full_source_tree/.../csbrt/of3_protonate.py` is the step that calls it, with
`pdb2pqr30 --ff=AMBER --ffout=AMBER --keep-chain --with-ph=<ph>
--titration-state-method=propka`. That script is the canonical one and it is demonstrably the
other half of this pipeline: its `fix_ter_records` exists, in its own words, because "the
endpoint receptor audit requires the TER record to name the final residue", which is
`normalize_receptor` in `prepare_ev71_system.py`. Tool versions: **pdb2pqr 3.7.1, propka
3.5.1**, in the existing `protonate` environment, with biopython 1.88 added to it on 2026-11-16
because `of3_protonate.py` imports `Bio.PDB` and the environment had none. Drift recorded, not
worked around.

**THE TWO GENERATIONS DO DISAGREE, and that is a finding rather than a detail.**
`moshe/references/porting.md` lines 39 to 62 describe an audit that ACCEPTS the AMBER variants:
"standard/AMBER residue names | PROPKA emits HID/HIE/HIP/CYX/CYM/ASH/GLH/LYN | accept them".
The `prepare_ev71_system.py` actually checked out in `loch_fep_pipeline/scripts`, which the
EV-A71 arm ran and this experiment runs, is the EARLIER generation: its
`STANDARD_AMINO_ACIDS` holds the plain twenty and it refuses `HID`, `HIE` and `HIP` outright,
deriving each template itself from whether `HD1` and `HE2` are present. **The pH-dependent
assignment therefore has to reach it in the hydrogens, not in the residue names.**
`porting.md` says what to do before collapsing a name and
`scripts/adapt_protonated_receptor.py` does exactly it and refuses otherwise: "re-derive each
template from HD1/HE2 occupancy and confirm it reproduces the supplied names exactly". All ten
agreed, and the pipeline's own marker then independently re-derived the same ten.

**The per-residue assignment,** from
`/home/ben/code/projects/water-network/experiments/h08_pocket_gcmc/data/h08_receptor_adapted_ph7p0.json`:

| residue | template | charge | | residue | template | charge |
|---|---|---|---|---|---|---|
| A7 | HID | 0 | | A355 | HID | 0 |
| A16 | HID | 0 | | A359 | HID | 0 |
| A130 | **HIE** | 0 | | A411 | HID | 0 |
| A186 | HID | 0 | | A473 | **HIP** | **+1** |
| A224 | HID | 0 | | | | |
| A354 | HID | 0 | | **total** | 8 HID, 1 HIE, 1 HIP | **+1** |

**pH 7.0 and pH 7.4 give the IDENTICAL assignment**, so the one disagreement worth noting
costs nothing here: `of3_protonate.py` defaults to 7.4 and the standing ruling
`R-protonation-tool` fixes the LIGAND at pH 7.4, while the owner asked for the receptor at
pH 7. Both were built and compared rather than argued about.

**Histidine charge is +1, not the +9 the deposited file carried.** The objection was to nine of
ten arriving by default; the prediction gives one, and A473 is it.

### PROPKA also assigned CYM363, and that question was already settled

PROPKA returns residue A363 as **CYM**, the deprotonated thiolate at -1, at both pH values. The
adapter refuses to collapse it, because unlike histidine a thiolate's state is not recoverable
from the hydrogens the downstream audit reads. **The project owner had already decided this
exact question on this exact residue on 2026-11-16**, in
`/home/ben/code/projects/targets/cry1/experiments/halogen_walk/`: CYM363 becomes a neutral
reduced CYS with an HG, read from the deposited `6kx4.cif` rather than argued (nearest SG
partner 3.64 A against about 2.05 A for a disulfide, no disulfide anywhere in 6KX4 over its 12
cysteines, no metal, only 374 waters as HETATM). That experiment's `fix_reduced_cys.py` rule is
**reused rather than rewritten**, so the two agree by construction. It raises the receptor
charge by one and overrides a predicted low cysteine pKa: a modelling choice, not a repair, and
it is in the receipt and in the figure commentary. The same assignment reached this receptor
independently: `funnel_e2e`'s LOG records "h08 HID=8 HIE=1 HIP=1 CYM=1", exactly what PROPKA
returned here.

**Neither decision is in `/home/ben/code/shared/ledger/RULINGS.toml`** and both are proposed
for it, as `P-register-receptor-protonation` and `P-register-cys363-reduced` in
`/home/ben/code/shared/dashboard/notes.toml`. `R-protonation-tool` covers the ligand tool and
pH only. A decision recorded in one experiment's LOG is the same failure the register was built
to stop, one step later.

### Verified from the built system, not from the file

`scripts/verify_system_charges.py`, run inside the cluster job, reads every particle's charge
from the built System's `NonbondedForce`, sums it per residue, and compares it against the
receipt **position by position**. That last part matters: the AMBER topology labels every
histidine `HIS` whatever template tleap used, and its residue id does not carry the deposited
numbering either (A7 arrives as id 6, A473 as 472), so neither the name nor the id in the
topology identifies which histidine should be charged. The first version of this check reported
a false disagreement for exactly that reason and was fixed.

**Exit 0.** A473 measures **+1.0000** against intended HIP; the other nine measure -0.0000
against intended HID or HIE; **all twelve cysteines measure 0.0000**, which is what confirms the
CYM363 fix took effect, since a thiolate would read -1; total system charge **0.002 e**,
neutral, with `Cl-` counter-ions; 68,118 atoms.

**The total charge the owner asked for, from job 110447 through the sbatch's own stage 1b:**

| quantity | measured |
|---|---|
| **protein** | **+5.0** |
| ligand | -0.998, against the -1 declared in the SDF |
| counter-ions | -4.0, four `Cl-` added by tleap |
| water | 0.0 |
| total system | +0.002, neutral |
| histidine subtotal | +1.0, matching the receipt |
| residues checked / disagreements | 22 / **0** |

**How it differs from the deposited file. See the correction at the top of this file: the
answer is +1, not +8.** Read as the preparation reads it, by atom name, the deposited file is
9 HID + 1 HIE with a histidine charge of **0** and a protein charge of **+4**. Re-protonation
gives histidine **+1** and protein **+5**, and the single difference is **A473**, which PROPKA
predicts as HIP and the deposited naming did not have. CYS363 is unchanged against the
deposited file: the deposited naming has it as neutral `CYS`, PROPKA reassigned it to the CYM
thiolate at -1, and the owner's override returns it to neutral, so it contributes 0 either way
and the override's effect is to cancel PROPKA's change rather than to add charge.

Read by geometry instead, the deposited file's histidine charge is +9, and the change would be
-8. **Both numbers describe the same file and the difference is the reading, not the
chemistry.** The +1 is the one that matters, because the name-based reading is what the
preparation and tleap act on.

**Disclosed:** the first reading of these numbers was made by running the script over ssh on
thira against job 110440's `prep_drop` topology, outside any rule. The table above is from job
110447, registered through `jobreg` with a content-reading check, and the file is at
`/work/ben/h08_pocket_gcmc/runs/prep_drop/prepared/system_charges.json` on thira. It is **not
in the system**: `data/h08_system_charges_drop.json` does not exist yet and
`claimcheck.grading` does not list it, because rule `h08_system_charges` fetches it from the
`drop` arm's own directory, which the full run has not written. The check is now stage 1b of
`cluster/h08_gcmc.sbatch`, so the job cannot reach a GPU if the charges disagree.

**It also took one correction worth recording.** The first version compared each histidine
against the nominal charge of the name in the TOPOLOGY, and tleap labels every one of them
`HIS`, so the single intended HIP read as a disagreement; the topology's residue id does not
carry the deposited numbering either (A7 arrives as id 6, A473 as 472). The check now reads the
assignment from the adapter's receipt and compares position by position, reporting both labels.
**That false failure would have exited the cluster job at stage 1b before any GPU work**, which
is what jobs 110441 and 110442 were cancelled to avoid.

### Re-protonation moved six heavy atoms and none of them in the pocket

PDB2PQR debumps and optimises the hydrogen-bond network unless `--nodebump` and `--noopt` are
passed, and `of3_protonate.py` passes neither, so "nothing is moved" was not safe to assume: it
covers the adapter and the water step, which are the last two. Rule
`h08_heavy_atom_displacement`, from `data/h08_heavy_atom_displacement.json`:

- **4,020 of 4,020** heavy atoms matched, none lost, none gained.
- Mean displacement **0.0029 A**; six atoms moved more than 0.01 A.
- **Maximum displacement within 10 A of the ligand centroid: 0.0 A**, over the 94 heavy atoms
  that are in the pocket. The pocket is untouched, so the docked H08 pose still stands and the
  GCMC sphere is centred where it was.
- The six that moved are two residues and both are far away: **A233** ND2 and OD1 swapped by
  2.38 and 2.12 A, a textbook Asn amide flip, **47 A** from the ligand; and **A130**'s ring
  rotated by up to 2.33 A, **17.5 A** away, which is the histidine PROPKA assigned HIE and is
  consistent with the optimiser turning the ring to match that tautomer.

No threshold is applied and nothing is rejected; whether these are acceptable is the owner's
call, and the answer that matters is that the pocket has none of them.

### The keep arm cannot be prepared, and this is now verified from a run

Job 110439:

```
ValueError: Unsupported receptor residue 'HOH'; only standard amino acids are accepted
            in this EV71 preparation path
```

Three independent reasons, one of them now measured rather than read:
1. `normalize_receptor` rejects every HETATM record AND every ATOM record outside the twenty
   standard amino acids, so deposited water cannot reach tleap in any form. **Verified above.**
2. `sampler.delete_waters(context)` empties the GCMC sphere at the start of UVT1 in both arms
   (`loch/_sampler.py:857`), and only 7 of the 250 deposited waters are inside it.
3. `porting.md` states it as the pipeline's intent: "no HETATM | crystallographic waters | drop
   them; tleap solvates and GCMC re-places pocket waters".

The arm was built and submitted rather than ruled out on a reading, which is why there is an
error message to quote. **`delete_waters` was not removed: it is the owner's pipeline.**

### The backbone is continuous, checked because the audit does not check it

`normalize_receptor` checks that residue numbering is consecutive and that there is exactly one
TER. Neither is a statement about geometry, so a break numbered over passes it and tleap then
builds a peptide bond that does not exist. This is not hypothetical here: `protein_prep/
README.md` describes 7DLI as having "a physical chain break between Ser395 and His396 (14.8 A
Ca-Ca) that is numbered over in the file", and `halogen_walk` capped two unmodelled breaks in
the campaign receptor on the owner's decision of the same day. **This receptor is a different
file and had never been checked.** Rule `h08_chain_break_check`, from
`data/h08_chain_breaks.json`: **494 residues, 493 consecutive pairs, maximum C-to-N distance
1.357 A, zero breaks.** Continuous, so nothing needs capping and the drop arm is clear. A clean
negative, and cheaper to have than to assume.

### A reduced-cycle run would have died in the audit, for a reason unrelated to what it tests

`pipeline_utils.finite_csv` requires the state CSV's step column to equal
`range(report_interval, total_steps + 1, report_interval)` EXACTLY, and raises "No data rows"
on an empty file. The canonical schedule satisfies this even where the total is not a multiple:
**full UVT1 is 110 cycles of 5 steps, 550 in all, and `range(100, 551, 100)` is 100 to 500,
which is what the reporter writes, so the full arm is safe.** A reduced run is not: 5 cycles of
5 steps is 25 total and `range(100, 26, 100)` is empty, and reduced NPT at 2,000 steps with
interval 2,500 is empty too. Both stages would have failed the audit, in a job submitted to
find out whether Loch compiles on sm_75. The four report intervals are now explicit environment
variables defaulting to the pipeline's own 100, 2,500, 500 and 500, and the reduced run sets
them to divide its totals. Found by reading `finite_csv` while the job sat in the queue, not by
spending a GPU on it.

### Fixed on the way, each found by running

| failure | cause | fix |
|---|---|---|
| job 110431/110432, 4 s | the sbatch ran the pipeline under `python -I`, and isolated mode drops the script's directory from `sys.path` | no `-I` on the pipeline's own scripts; the only one left is the version receipt |
| job 110433/110434, 1 s | duplicate atom name `H`: the deposited file's NE2 hydrogens | re-protonation replaces them |
| job 110438, 1 s | `Receptor TER does not identify the final residue`: `of3_protonate.fix_ter_records` runs BEFORE the CYS363 fix, whose writer emits a bare `TER` again | the TER is rebuilt in `final_receptor_waters.py`, which is last |
| job 110440 | | **COMPLETED** |

### The earlier blocker, kept for the record: 9 of 10 histidines were doubly protonated

Every GPU on thira was held, so the preparation, which needs none, was submitted on its own to
idle CPU. It failed in 4 seconds, twice, and both failures were worth having.

The first was ours: the sbatch ran the pipeline's scripts under `python -I`, and isolated mode
drops the script's own directory from `sys.path`, so `from pipeline_utils import ...` raised
`ModuleNotFoundError` immediately. Fixed; the only `-I` left is the version receipt.

The second is the project owner's and it blocks both arms:

```
ValueError: Duplicate atom name 'H' in receptor residue ('A', '   7', ' ')
```

`rule h08_receptor_protonation` was written to say what that is, because the message names a
residue and not a problem. From `data/h08_receptor_protonation.json`:

**9 of the 10 histidines in recfinal_h08.pdb carry a hydrogen on BOTH ring nitrogens.** HD1 sits
1.166 to 1.188 A from ND1 and a second hydrogen, named `H` and colliding with the backbone
amide `H`, sits at exactly 1.010 A from NE2 in all nine (A7, A16, A130, A186, A224, A354, A355,
A359, A473). A hydrogen on both ring nitrogens is the doubly protonated form however the atoms
are named, so **this receptor as deposited carries +9 of histidine charge**, and the duplicate
name is a symptom rather than the problem.

**THE DECISION, AND IT IS THE PROJECT OWNER'S.** Renaming the NE2 hydrogen so the preparation
accepts the file does not avoid the decision, it only commits to it silently. Nine of ten
histidines protonated is what an automatic hydrogen-addition tool does, not what pH 7 gives,
and the choice changes the charge of the protein by up to +9 and the electrostatics of a pocket
whose water network is the entire measurement. The alternatives are:

- **HIP throughout**: rename the NE2 hydrogen to `HE2` and set the residue name to `HIP` for
  all nine. The receptor carries +9 and tleap adds nine more counter-ions.
- **HIE or HID**: delete one ring hydrogen per residue, per residue chosen by its local
  hydrogen bonding, and name accordingly. Neutral histidines.
- **Per residue, from a protonation predictor**, which is a separate piece of work.

Nothing here is a judgement about which is right and no corrected receptor has been written.

### Work done outside a rule, disclosed

- `verify_system_charges.py` was first run over ssh on thira, not through a rule. Job 110447
  then ran it through the sbatch and the table above is from that job.
- Two `python -c` calls were used as syntax checks on files this session edited: `ast.parse` on
  `scripts/h08_pocket_trace.py` and `tomllib.load` on `notes.toml` and `context.pending.toml`.
  They computed no result and inspected no measurement, but they are bare Python and the rule
  says no bare Python, so they are recorded.
- Two `sed -i` passes rewrote paths in the `Snakefile` (the thira paths to local ones, then the
  local ones to `/work`). The rule is that source files are edited with the editing tools; a
  mechanical path substitution across a dozen lines was done with `sed` instead, and backups
  are at `/tmp/Snakefile.bak` and `/tmp/Snakefile.bak2`.
- `/home/ben/code/shared/dashboard/notes.toml` was edited to add two proposals. It is shared,
  outside this experiment, and a backup is at `/tmp/notes.toml.bak`.

### Environments, and the drift recorded

| environment | where | what changed today |
|---|---|---|
| `loch-gcmc` | thira | **cuda-nvcc 12.9.86 added.** There was no `nvcc` at all, and `ev71_loch_common.nvcc_path()` requires one beside the interpreter, so every Loch run would have raised. Re-pinned. |
| `protonate` | paros | **biopython 1.88 added**, because `of3_protonate.py` imports `Bio.PDB`. Re-pinned to `envs/protonate.{yml,explicit.txt}`. |
| `gcmc_holo` | thira | unchanged, now recorded in `envs/gcmc_holo.thira.{yml,explicit.txt}`. It is the only environment on either machine carrying antechamber, parmchk2 and tleap with parmed and rdkit. |
| `h08gcmc` | paros | unchanged. |

### Submitted and then cancelled, 2026-11-16

| job | what | outcome |
|---|---|---|
| 110431, 110432 | preparation only, CPU, both arms | FAILED in 4 s, `python -I` blocked the pipeline's sibling imports. Ours, fixed |
| 110433, 110434 | the same after the fix | FAILED in 1 s on the duplicate atom name. The ligand metadata and the HETATM check both passed |
| 110428 | reduced-cycle run, drop arm | cancelled: it cannot pass preparation until the histidines are settled |
| 110429, 110430 | the full 10 ns arms | cancelled, same reason |
| 110438 | preparation, drop, re-protonated | FAILED in 1 s: bare TER after the CYS fix |
| 110439 | preparation, keep | FAILED: `Unsupported receptor residue 'HOH'`. **This is the keep arm's answer** |
| 110440 | preparation, drop, TER rebuilt | **COMPLETED** |
| 110441, 110442 | reduced run and full drop arm | cancelled before they started: the sbatch called the charge check without `--assignment`, which would have exited stage 1b before any GPU work |
| 110444 | reduced run on g0 | cancelled before it started: `finite_csv` would have refused its empty CSV schedule |
| 110446 | reduced run on g0, intervals fixed | **queued**, the sm_75 test |
| 110445 | **the full drop arm**, 20 h limit, excluding g0, g1 and osamu's i and j | **queued** |
| 110447 | charge verification through stage 1b | **COMPLETED**, 0 disagreements |

Every GPU on thira was held throughout: Ben's own `110393` RBFE array holds 10 at a throttle of
10 with 10 more tasks pending, `110424` holds 4, and osamu holds i0, i1, j0 and j1. The two
queued jobs carry `--nice` and do not displace any of them. `110445` has `requeue=0`, because a
requeue would truncate `production.stdout.log` and that log is the only record of N(t) and of
the accepted insertion and deletion counters.

The two preparation failures cost 5 seconds of one idle CPU between them and they are the
reason no GPU was spent. **What the preparation did get past, and nothing had before:** the
ligand charge metadata, the receptor HETATM contract on both the drop and the keep file, and
the `h08_solvated` naming. It reached `normalize_receptor`, which is further than any previous
attempt, and the untested part of that function's contract is what it then failed on, exactly
where the previous LOG said it was unverified.

**What is still untested because nothing reached a GPU:** whether Loch 2025.2 works against
Sire 2025.3, whether `finalise_sampler_system` behaves the same there, whether Loch compiles
its CUDA kernels on sm_75, and CRY1 throughput against the 1.96 h per replica measured on
EV-A71.

**Still open and not solved here:** `monte_carlo` mc-03, mc-04, mc-05 and mc-07 remain among
the 9 `must` failures, which is the known baseline and not a new one; mc-04 and mc-05 have
their data path now and close when a run finishes. Whether `finalise_sampler_system`, which
reaches into Loch 2025.2 private attributes, behaves the same against Sire 2025.3 is still
untested, and the plumbing run is what tests it. Whether Loch compiles its CUDA kernels on
sm_75 is unknown: today's sm_75 evidence is OpenFE, which is OpenMM only, and Loch compiles its
own kernels with nvcc. No two Loch runs at one seed have been compared, so reproducibility is
recorded and not claimed.

## State, 2026-11-16

**The EV-A71 arm is in the system.** `python -m claimcheck.grading` reports 11 of 11 quotable,
every file `EXECUTED`, `--check` exits 0 and `--origins` reports 6 of 6 declared files agreeing
with the workflow. `results/graph.ttl` exists, 333 lines. Seven claims adjudicated, none
refuted.

**The H08 arm has not run.** It is blocked on two chemistry decisions that belong to the project
owner, both recorded below. Its claims are registered in `context.pending.toml`, written before
any of their data existed, and are reported as not yet adjudicated.

## What was already measured and discarded, which is why this experiment exists

`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/ev71_density_sites.py`
computes `sphere_counts`, the waters in the GCMC sphere at every frame, and writes three numbers
from it at lines 749 to 753: a minimum, a mean and a maximum. The array is never saved, in that
run or in any of the 192 runs of the EV-A71 density series. For ligand x7259a those numbers are
41, 53.4728 and 66 over 2,500 frames, which cannot distinguish a converged pocket from a filling
one.

`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/pipeline_utils.py`
does the same to the Loch ghost history, reducing a per-frame record to `minimum_state_zero`,
`maximum_state_zero` and `final_state_zero`.

What survives per frame is `occupied` in each run's `-frame-site-series.npz`, frames by hydration
sites. Summed over sites it is a water count per frame, which is the EV-A71 arm here.

## The H08 arm: what blocks it

Both are decisions, returned rather than taken.

1. **The ligand's net charge and chemical form.** `prepare_ev71_system.py` requires `charge` and
   `multiplicity` properties in the SDF and `lig_h.sdf` carries neither; it carries only
   `pdb_header`. `data/h08_ligand_record.json` reports what the file implies:
   formula `C19H25N6O4-`, formal charge as drawn **-1** on a deprotonated carboxylate,
   multiplicity 1, 29 heavy atoms, SMILES in the file.

   A discrepancy that needs resolving before anything is simulated: this SDF is the
   **alcohol** (`OCH2CH2NH-`), while `cry_dynamics_deeptime` and `h08_binding_mode_md` simulated
   the **aldehyde** (their context.toml says so in terms: "The simulated form is the ALDEHYDE
   ... SMILES ...NCC=O"). Two experiments in this programme are using different molecules under
   one name.

2. **The deposited water: dropped or kept.** `recfinal_h08.pdb` holds 750 HETATM records, which
   are 250 oxygens and 500 hydrogens, so **250 water molecules**. `prepare_ev71_system.py`
   refuses any receptor carrying HETATM records so that none is silently discarded.
   `rule h08_receptor_normalised` makes the choice explicit through a wildcard with no default
   (`data/h08_receptor_{drop,keep}.pdb`). `drop` asks whether GCMC finds the deposited water;
   `keep` asks whether it retains it. They are different experiments.

   Only `drop` has been built, as a plumbing validation, and it is not a recommendation.

### What is NOT established about the H08 preparation

The one direct preparation attempt failed on the ligand metadata before the receptor
normalisation ran, so the rest of `normalize_receptor`'s contract has never been tested on this
file. "The water is the only obstacle" is unverified.

`rule h08_prepared` is written but has never completed and is wrong as written: it names the raw
receptor rather than a normalised one, `LOCH_PY` is on thira and carries no ambertools, and no
ligand charge is passed. `h08_trace`, `h08_blocks` and `h08_figure` have never run, and the
filenames they expect are taken from the EV-A71 production stage rather than verified against a
finished H08 run. There is no sbatch file, no `jobreg` submission and no acceptance check.

### Work done outside a rule, disclosed

One preparation attempt was run directly over ssh on thira, not through a Snakemake rule and not
through `jobreg`, writing to `/work/ben/h08_pocket_gcmc`. It produced no data: it raised
`ValueError: Ligand SDF is missing required 'charge' metadata` and wrote only `prepare.log`. The
Loch pipeline scripts and the H08 inputs are staged at `/work/ben/h08_pocket_gcmc` on thira and
nothing has been written into the owner's `csbrt-gcmc-fep` repository, which was read only.

## Environments

Both built 2026-11-15 and pinned under `envs/`.

- `h08gcmc` on paros: numpy, scipy, pymbar 4, MDAnalysis, pytest. The analysis environment.
- `loch-gcmc` on thira: **loch 2025.2.0, sire 2025.3.0, openmm 8.4**, verified by importing
  `GCMCSampler`. **Environment drift, recorded not worked around:** the Loch skill at
  `csbrt-gcmc-fep/moshe/references/loch-ludovic-SKILL.md` pins Sire 2025.4.0 and the `openbiosim`
  channel no longer carries it. 2025.3.0 is what ships beside loch 2025.2.0 today. Whether
  `finalise_sampler_system`, which reaches into Loch 2025.2 private attributes, behaves the same
  against Sire 2025.3 has NOT been tested.

## Reproducibility of the Monte Carlo chain

`ev71_loch_common.make_sampler` passes `seed=seed` to `GCMCSampler`, which `grand` does not do:
`gcmc_sampler_acceptance` records that grand draws every Monte Carlo decision from the
process-global numpy state, so no run of that campaign can be repeated exactly. Loch accepting a
seed keyword is not the same as Loch being reproducible, and **this has not been tested**: no
two Loch runs at one seed have been compared here. Claiming reproducibility needs that
comparison.

## Decisions taken at a value so the experiment could run, all the owner's

| decision | run at | where recorded |
|---|---|---|
| block count, the resampling unit | 20 | `context.toml`, `N_BLOCKS` |
| half-run tolerance | 0.5 waters | E2, from `gcmc_apo.py`'s own criterion |
| turnover threshold, loose | 0.05 changes per frame | E3 |
| turnover threshold, strict | 0.01 swaps per frame | E7 |
| sphere radius | 10 A | the Loch pipeline's `SPHERE_RADIUS` |
| excess chemical potential | -6.09 kcal/mol | the Loch pipeline's `MU_EX` |
| standard volume | 30.345 A^3 | the Loch pipeline's `STANDARD_VOLUME` |
| ghost waters | 45 | the Loch pipeline's `NUM_GHOSTS` |
| ligand charge | NOT TAKEN | blocks the H08 arm |
| deposited water, drop or keep | NOT TAKEN | blocks the H08 arm |
| replica count | NOT TAKEN | one chain gives wide intervals; EV-A71 used 6 |
| apo as a third arm | NOT TAKEN | proposed, not run |

## E3 superseded by E7, 2026-11-16

E3 was registered as the turnover claim and is badly designed: `change_rate` counts a site
emptying or refilling, so a fixed set of waters jittering across the site assignment radius
scores on it exactly as an exchanging population does. The claim is not edited. E7 is the dated
replacement and counts only sites occupied at two consecutive frames by DIFFERENT molecules.
E3 keeps its verdict and an `evidence.note` saying why.

Neither closes `monte_carlo/mc-05`, which asks whether the fluctuation is exchange or water
diffusing across the sphere boundary. That needs the sampler's accepted insertion and deletion
counters, which Loch reports and which are registered on the H08 arm.
