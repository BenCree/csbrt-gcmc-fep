"""Two-sided tests for the protonation adapter and the run acceptance check.

Both of these DECIDE something, so both need a fixture that passes and one that fails. The
adapter decides whether a residue name may be collapsed, which is the step `porting.md` warns
can discard the pH-dependent assignment. The acceptance check decides whether a finished run
may be analysed, and a check that always says "ok" is worse than none.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ADAPTER = HERE.parent / "scripts" / "adapt_protonated_receptor.py"
CHECK = HERE.parent / "cluster" / "check_h08_run.py"


def atom(serial: int, name: str, resname: str, resseq: int, chain: str = "A",
         xyz=(0.0, 0.0, 0.0), element: str | None = None) -> str:
    element = element if element is not None else name[0]
    return (
        f"ATOM  {serial:>5} {name:<4}{'':1}{resname:>3} {chain}{resseq:>4}{'':1}   "
        f"{xyz[0]:>8.3f}{xyz[1]:>8.3f}{xyz[2]:>8.3f}  1.00  0.00          {element:>2}\n"
    )


def receptor(histidines: list[tuple[int, str]], extra_resname: str | None = None) -> str:
    """A minimal PDB: an N-terminal ALA with H1, the given histidines, then TER and END."""
    lines = [
        atom(1, "N", "ALA", 1), atom(2, "CA", "ALA", 1), atom(3, "C", "ALA", 1),
        atom(4, "H1", "ALA", 1), atom(5, "H2", "ALA", 1),
    ]
    serial = 6
    for resseq, name in histidines:
        lines.append(atom(serial, "CA", name, resseq)); serial += 1
        lines.append(atom(serial, "ND1", name, resseq)); serial += 1
        lines.append(atom(serial, "NE2", name, resseq)); serial += 1
        if name in {"HID", "HIP"}:
            lines.append(atom(serial, "HD1", name, resseq)); serial += 1
        if name in {"HIE", "HIP"}:
            lines.append(atom(serial, "HE2", name, resseq)); serial += 1
    if extra_resname is not None:
        lines.append(atom(serial, "SG", extra_resname, 900)); serial += 1
    lines.append(f"TER   {serial:>5}\n")
    lines.append("END\n")
    return "".join(lines)


def run_adapter(tmp_path: Path, text: str):
    source = tmp_path / "protonated.pdb"
    source.write_text(text)
    return subprocess.run(
        [
            sys.executable, "-I", str(ADAPTER),
            "--protonated", str(source), "--out", str(tmp_path / "out.pdb"),
            "--report", str(tmp_path / "out.json"), "--ph", "7.0", "--tool", "test",
        ],
        capture_output=True, text=True,
    ), tmp_path / "out.pdb", tmp_path / "out.json"


# ------------------------------------------------------- the adapter, known good


def test_the_assignment_is_recorded_and_the_names_are_collapsed(tmp_path):
    result, out, report = run_adapter(
        tmp_path, receptor([(7, "HID"), (130, "HIE"), (473, "HIP")])
    )
    assert result.returncode == 0, result.stderr
    data = json.loads(report.read_text())
    assert (data["n_hid"], data["n_hie"], data["n_hip"]) == (1, 1, 1)
    assert data["histidine_charge_total"] == 1
    assert {h["residue"]: h["charge"] for h in data["histidines"]} == {
        "A7": 0, "A130": 0, "A473": 1
    }
    assert all(h["agrees"] for h in data["histidines"])
    # Every histidine is written back as HIS, because the checked-out audit refuses the rest.
    written = out.read_text()
    assert "HID" not in written and "HIE" not in written and "HIP" not in written
    assert written.count("HIS") == 3 * 3 + 1 + 1 + 2  # 3 residues' atoms, incl. their hydrogens
    # The N-terminal H1 is handed back as a bare H for the audit to rename itself.
    assert data["n_terminal_h1_handed_back_as_h"] == 1


# -------------------------------------------------------- the adapter, known bad


def test_a_name_that_the_downstream_inference_would_not_reproduce_is_refused(tmp_path):
    """The exact failure porting.md warns about: collapsing would lose the assignment.

    A residue PROPKA called HIP but carrying only HD1 would be re-derived as HID downstream, so
    writing `HIS` would silently change it. The adapter must refuse, not proceed.
    """
    text = receptor([(7, "HIP")]).replace(atom(10, "HE2", "HIP", 7), "")
    result, _, _ = run_adapter(tmp_path, text)
    assert result.returncode != 0
    combined = (result.stderr + result.stdout).lower()
    assert "would discard the ph-dependent" in combined
    assert "hip" in combined and "hid" in combined


def test_a_cym_is_reported_and_never_collapsed(tmp_path):
    """A thiolate's state is not recoverable from hydrogens, so it must stop the adapter."""
    result, _, _ = run_adapter(tmp_path, receptor([(7, "HID")], extra_resname="CYM"))
    assert result.returncode != 0
    combined = result.stderr + result.stdout
    assert "CYM" in combined
    assert "deprotonated cysteine" in combined


def test_a_receptor_with_no_histidine_is_refused_rather_than_silently_passed(tmp_path):
    result, _, _ = run_adapter(tmp_path, receptor([]))
    assert result.returncode != 0
    assert "No histidine" in (result.stderr + result.stdout)


# ------------------------------------------------- the acceptance check, both sides


def finished_run(root: Path, arm: str, cycles: int, uvt1_cycles: int,
                 initial_attempts: int = 0, break_it: str | None = None) -> Path:
    run = root / arm
    (run / "production").mkdir(parents=True, exist_ok=True)
    (run / "equilibration").mkdir(parents=True, exist_ok=True)

    prmtop = run / "equilibration" / "h08_uvt2.prmtop"
    prmtop.write_text("topology bytes")
    digest = hashlib.sha256(prmtop.read_bytes()).hexdigest()
    if break_it == "identity":
        digest = "0" * 64

    (run / "production" / "h08-gcmc-ghosts.txt").write_text(
        "\n".join("" for _ in range(cycles)) + "\n"
    )
    lines = [
        f"Production {c}/{cycles}: sphere_waters=50 move_calls={c} "
        f"accepted_transitions={c} insertions={c} deletions=0"
        for c in range(1, (cycles if break_it != "log" else cycles - 1) + 1)
    ]
    (run / "production.stdout.log").write_text("\n".join(lines) + "\n")
    (run / "production" / "production.complete.json").write_text(json.dumps({
        "status": "completed" if break_it != "status" else "failed",
        # `trajectory_frames` is what the CHECKED-OUT ev71_production.py writes (line 276).
        # The fixture used `frames`, which only the no-GCMC variant writes, and that made the
        # test pass against a check that would have refused every real run.
        "trajectory_frames": cycles,
        "signature": {"input_prmtop_sha256": digest, "cycles": cycles},
    }))
    (run / "equilibration" / "uvt1.complete.json").write_text(json.dumps({
        "status": "completed",
        "signature": {"initial_attempts": initial_attempts, "cycles": uvt1_cycles},
    }))
    return run


def run_check(root: Path, arm: str, cycles: int, uvt1_cycles: int, initial_attempts: int = 0):
    return subprocess.run(
        [
            sys.executable, "-I", str(CHECK), "--arm", arm, "--run-root", str(root),
            "--cycles", str(cycles), "--uvt1-cycles", str(uvt1_cycles),
            "--initial-attempts", str(initial_attempts),
        ],
        capture_output=True, text=True,
    )


def test_the_check_accepts_a_run_that_really_finished(tmp_path):
    finished_run(tmp_path, "drop", cycles=5, uvt1_cycles=5)
    result = run_check(tmp_path, "drop", 5, 5)
    assert result.returncode == 0, result.stdout + result.stderr


def test_the_check_refuses_a_run_filed_under_the_wrong_arm(tmp_path):
    """Arm identity comes from the recorded input sha256, never from the directory name."""
    finished_run(tmp_path, "drop", cycles=5, uvt1_cycles=5, break_it="identity")
    result = run_check(tmp_path, "drop", 5, 5)
    assert result.returncode != 0
    assert "wrong arm" in (result.stdout + result.stderr)


def test_the_check_refuses_a_log_missing_sampler_lines(tmp_path):
    """Without them there is no N(t) and no counters, however complete the trajectory is."""
    finished_run(tmp_path, "drop", cycles=5, uvt1_cycles=5, break_it="log")
    result = run_check(tmp_path, "drop", 5, 5)
    assert result.returncode != 0
    assert "production lines" in (result.stdout + result.stderr)


def test_the_check_refuses_a_marker_that_is_not_completed(tmp_path):
    finished_run(tmp_path, "drop", cycles=5, uvt1_cycles=5, break_it="status")
    result = run_check(tmp_path, "drop", 5, 5)
    assert result.returncode != 0
    assert "status is" in (result.stdout + result.stderr)


def test_the_check_reads_the_frame_count_the_real_pipeline_writes(tmp_path):
    """Guard on the key name, because the two script variants disagree about it.

    `ev71_production.py` writes `trajectory_frames`; the no-GCMC variant writes `frames`. A
    check that reads only the latter refuses every real run while passing its own fixture, so
    the key actually used is asserted here and the other is accepted too.
    """
    run = finished_run(tmp_path, "drop", cycles=5, uvt1_cycles=5)
    marker = run / "production" / "production.complete.json"
    payload = json.loads(marker.read_text())
    assert "trajectory_frames" in payload
    result = run_check(tmp_path, "drop", 5, 5)
    assert result.returncode == 0, result.stdout + result.stderr
    assert '"frames_read_from": "trajectory_frames"' in result.stdout

    # The older key still works, so a marker from the other variant is not rejected on a name.
    payload["frames"] = payload.pop("trajectory_frames")
    marker.write_text(json.dumps(payload))
    legacy = run_check(tmp_path, "drop", 5, 5)
    assert legacy.returncode == 0, legacy.stdout + legacy.stderr
    assert '"frames_read_from": "frames"' in legacy.stdout


def test_the_check_refuses_uvt1_with_unrecorded_initial_attempts(tmp_path):
    """The failing twin is void if any attempt precedes the first report."""
    finished_run(tmp_path, "drop", cycles=5, uvt1_cycles=5, initial_attempts=10000)
    result = run_check(tmp_path, "drop", 5, 5, initial_attempts=0)
    assert result.returncode != 0
    assert "invisible to the failing" in (result.stdout + result.stderr)


def test_the_check_refuses_a_missing_run_entirely(tmp_path):
    result = run_check(tmp_path, "drop", 5, 5)
    assert result.returncode != 0
    assert "production did not complete" in (result.stdout + result.stderr)
