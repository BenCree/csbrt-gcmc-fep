"""Drive a synthetic production log through every H08 rule, so the chain is tested before data.

NOTHING DOWNSTREAM OF THE PARSER HAS EVER SEEN AN H08 COLUMN NAME. The EV-A71 arm exercises
`blocks_from_trace.py` and `figure_n_vs_t.py` on `n_sites`, but the H08 arms run them on
`n_sphere_loch`, `n_sphere_changes` and `n_gcmc_exchange`, with `--change-name` and
`--swap-name` renaming two output columns to match what the claims declare. A GPU run that
finishes at 02:00 and then fails in a figure rule on a column name has wasted the run, not the
rule, and the lab's own history is that the filenames those rules expected were copied from
another stage and never verified.

So the whole chain runs here on a synthetic log that imitates `print_sampler` output, exactly
as the rules invoke it, with the real column names and the real block count. What is checked is
plumbing and column identity, not science: the numbers are made up and no claim is adjudicated.
The figure's content rules are checked too, because the house style forbids words on the canvas
and that is easy to regress.
"""

from __future__ import annotations

import csv
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent / "scripts"
N_CYCLES = 200
N_BLOCKS = 20
ATTEMPTS = 200
PS_PER_FRAME = 4.0


def synthetic_sampler_log(path: Path, cycles: int = N_CYCLES) -> Path:
    """A log shaped like a real one: a plateau with noise, cumulative accepted counters."""
    rng = np.random.default_rng(7)
    lines = ["=== h08_gcmc arm=drop ===", "loch 2025.2.0", "sire 2025.3.0"]
    insertions = 0
    deletions = 0
    accepted = 0
    for cycle in range(1, cycles + 1):
        waters = int(round(52 + rng.normal(0.0, 1.5)))
        insertions += int(rng.integers(0, 4))
        deletions += int(rng.integers(0, 4))
        accepted += int(rng.integers(5, 40))
        lines.append(
            f"Production {cycle}/{cycles}: sphere_waters={waters} move_calls={cycle} "
            f"accepted_transitions={accepted} insertions={insertions} deletions={deletions}"
        )
        lines.append(f"MD=1.00s Loch=0.2{cycle % 10}s")
    path.write_text("\n".join(lines) + "\n")
    return path


def run(command: list[str]) -> subprocess.CompletedProcess:
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, f"{command[1]} failed:\n{result.stderr}\n{result.stdout}"
    return result


def test_the_whole_h08_chain_runs_on_the_column_names_the_claims_declare(tmp_path):
    log = synthetic_sampler_log(tmp_path / "production.stdout.log")

    # 1. the sampler-log parser, exactly as rule h08_sampler_production invokes it
    sampler = tmp_path / "sampler.csv"
    run([
        sys.executable, "-I", str(SCRIPTS / "sampler_log_trace.py"),
        "--log", str(log), "--stage", "Production", "--arm", "h08_drop",
        "--expect-cycles", str(N_CYCLES), "--attempts-per-cycle", str(ATTEMPTS),
        "--ps-per-frame", str(PS_PER_FRAME), "--seed", "20261115",
        "--trace", str(sampler), "--summary", str(tmp_path / "sampler.json"),
    ])

    # 2. a geometric trace with the columns rule h08_trace produces
    geometric = tmp_path / "geometric.csv"
    sampler_rows = list(csv.DictReader(sampler.open()))
    with geometric.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["arm", "frame", "time_ps", "n_sphere", "n_sphere_changes"])
        previous = None
        for row in sampler_rows:
            count = int(row["n_sphere_loch"])
            changes = 0 if previous is None else abs(count - previous)
            writer.writerow(["h08_drop", row["frame"], row["time_ps"], count, changes])
            previous = count

    # 3. the known-answer join, as rule h08_paired_counts invokes it
    paired = tmp_path / "paired.csv"
    run([
        sys.executable, "-I", str(SCRIPTS / "join_traces.py"),
        "--sampler-trace", str(sampler), "--geometric-trace", str(geometric),
        "--geometric-column", "n_sphere", "--geometric-change-column", "n_sphere_changes",
        "--arm", "h08_drop", "--blocks", str(N_BLOCKS),
        "--out", str(paired), "--report", str(tmp_path / "paired.json"),
    ])

    # H6 declares `resampling_unit = "block"`, so the joined table must carry a `block` column
    # or `relate` has nothing to resample over.
    paired_header = next(csv.reader(paired.open()))
    assert "block" in paired_header, f"H6 resamples blocks and {paired_header} has none"
    assert len({r["block"] for r in csv.DictReader(paired.open())}) == N_BLOCKS

    # 4. the blocks and both controls, as rule h08_blocks invokes it
    blocks = tmp_path / "blocks.csv"
    equilibration = tmp_path / "equil.csv"
    run([
        sys.executable, "-I", str(SCRIPTS / "blocks_from_trace.py"),
        "--trace", str(paired), "--arm", "h08_drop",
        # The GEOMETRIC column, which is what blocks_h08_<arm>.n_mean is declared as in
        # context.pending.toml. Blocking the sampler's own column here would put a different
        # quantity under a registered variable's name.
        "--count-column", "n_sphere_geometric",
        "--change-column", "n_sphere_changes", "--change-name", "change_rate",
        "--swap-column", "n_gcmc_exchange", "--swap-name", "gcmc_exchange_rate",
        "--blocks", str(N_BLOCKS), "--seed", "20261115",
        "--blocks-out", str(blocks), "--halves-out", str(tmp_path / "halves.csv"),
        "--equilibration-out", str(equilibration),
        "--shuffled-out", str(tmp_path / "shuffled.csv"),
        "--constant-out", str(tmp_path / "constant.csv"),
    ])

    # THE COLUMN NAMES THE CLAIMS NAME MUST BE THE COLUMN NAMES ON DISK. H1/H2/H3 and H7 read
    # these by name out of context.pending.toml; a rename here silently breaks every verdict.
    header = next(csv.reader(blocks.open()))
    for column in ("block_index", "n_mean", "change_rate", "gcmc_exchange_rate"):
        assert column in header, f"{column} is declared by a claim and is not in {header}"

    # 5. the figure and both companion files, as rule h08_figure invokes it
    figure = tmp_path / "n_vs_t.png"
    commentary = tmp_path / "n_vs_t.commentary.md"
    caption = tmp_path / "n_vs_t.caption.txt"
    run([
        sys.executable, "-I", str(SCRIPTS / "figure_n_vs_t.py"),
        "--trace", str(paired), "--blocks", str(blocks),
        "--equilibration", str(equilibration), "--count-column", "n_sphere_geometric",
        "--y-label", "Waters in the GCMC sphere (count)",
        "--system", "CRY1 secondary pocket with H08, deposited water drop",
        "--figure", str(figure), "--commentary", str(commentary), "--caption", str(caption),
    ])
    assert figure.stat().st_size > 5000, "the figure is suspiciously small"

    # The caption must stand alone beside the figure: it names the system, the cohort size,
    # what one point is, every mark, and that there are no error bars.
    text = caption.read_text()
    for phrase in ("CRY1", "frames", "one frame", "block", "No error bars", "discard"):
        assert phrase in text, f"the caption does not mention {phrase!r}: {text[:200]}"
    assert "#" not in text, "the caption must be plain prose, not markdown"
    assert commentary.read_text().startswith("# "), "the commentary is the markdown one"
