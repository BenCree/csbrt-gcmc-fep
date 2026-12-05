"""Submit, wait for, check and fetch the loch water-cluster array.

Called by the `postprocess*` rules. The task table is built from what is on
thira: every <arm>/<rep>/<edge>/bound whose fep_leg.complete.json exists, at the
end states lambda 0 and 1. Processed trajectories stay on /work; only the
cluster PDB, the sphere PDB's size, the metrics JSON and the completion marker
come back.

    python postprocess_remote.py --arm gcmc_on --array 0-1 --tasks-out T.csv \
        --fetch-to data/postprocess_validate --report logs/x.txt
"""
import argparse
import csv
import io
import re
import subprocess
import sys
import time
from pathlib import Path

HOST = "thira"
RUNS = "/work/ben/fep_ab/runs"
OUT = "/work/ben/fep_ab/postprocess"
REMOTE_CODE = "/work/ben/gcmc-miel/gcmc_ab/cluster"
RPY = "/home/moshe/miniforge3/envs/cry-loch-babel/bin/python"
JOBREG = ["/home/ben/miniforge3/envs/al_mace/bin/python", "/home/ben/code/al_mace/jobreg.py"]
HERE = Path(__file__).resolve().parent
LAMBDAS = ("0.00000", "1.00000")


def sh(cmd, timeout=600):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return r.returncode, r.stdout + r.stderr


def ssh(cmd, timeout=600):
    return sh(["ssh", "-o", "BatchMode=yes", HOST, cmd], timeout)


def build_tasks(arm: str) -> list[dict]:
    rc, out = ssh(f"cd {RUNS}/{arm} && ls -d rep*/*/bound/fep_leg.complete.json")
    if rc:
        raise SystemExit(f"listing failed: {out}")
    rows = []
    for marker in sorted(out.split()):
        rep, edge = marker.split("/")[:2]
        for lam in LAMBDAS:
            rows.append(dict(task=len(rows), arm=arm, rep=rep, edge=edge, **{"lambda": lam},
                             rundir=f"{RUNS}/{arm}/{rep}/{edge}/bound",
                             outdir=f"{OUT}/{arm}/{rep}/{edge}/bound_{lam}",
                             prefix=f"{edge}_{rep}_l{lam}"))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", default="gcmc_on")
    ap.add_argument("--array", required=True, help="SLURM array spec, e.g. 0-1 or 0-305%%24")
    ap.add_argument("--tasks-out", type=Path, required=True)
    ap.add_argument("--fetch-to", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    ap.add_argument("--poll", type=int, default=60)
    a = ap.parse_args()

    rows = build_tasks(a.arm)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")  # a \r ends up in filenames
    w.writeheader(); w.writerows(rows)
    a.tasks_out.parent.mkdir(parents=True, exist_ok=True)
    a.tasks_out.write_text(buf.getvalue())

    remote_tasks = f"{REMOTE_CODE}/tasks_{a.arm}.csv"
    rc, out = ssh(f"mkdir -p {REMOTE_CODE} {OUT}/logs")
    for src, dst in ((a.tasks_out, remote_tasks),
                     (HERE / "check_postprocess.py", f"{REMOTE_CODE}/check_postprocess.py")):
        rc, out = sh(["scp", "-q", str(src), f"{HOST}:{dst}"])
        if rc:
            raise SystemExit(f"copy {src} failed: {out}")

    ids = expand(a.array, len(rows))
    check = f"{RPY} {REMOTE_CODE}/check_postprocess.py --tasks {remote_tasks} --rows {','.join(map(str, ids))}"
    rc, out = sh(JOBREG + ["submit", str(HERE / "postprocess.sbatch"),
                           "--remote-script", f"{REMOTE_CODE}/postprocess.sbatch",
                           f"--sbatch-arg=--array={a.array}", "--env", f"TASKS={remote_tasks}",
                           "--expect", f"{OUT}/{a.arm}/*/*/bound_*/postprocessing.complete.json",
                           "--check", check, "--resume",
                           "--question", f"loch water clusters (occupancy in B) for the {a.arm} bound-leg "
                                         "end states, to compare with deposited crystal waters"])
    print(out, flush=True)
    m = re.search(r"submitted (\d+)", out)
    if rc or not m:
        raise SystemExit(f"submission failed ({rc})")
    job = m.group(1)
    while True:
        rc, out = ssh(f"squeue -h -r -j {job} 2>/dev/null | wc -l")
        if rc == 0 and int(out.strip() or 0) == 0:
            break
        print(time.strftime("%H:%M:%S"), f"job {job}: {out.strip()} task(s) queued or running", flush=True)
        time.sleep(a.poll)
    rc_check, out_check = ssh(check, timeout=1800)
    sh(JOBREG + ["verify", job, "--force"], timeout=1800)

    a.fetch_to.mkdir(parents=True, exist_ok=True)
    rc, out = sh(["rsync", "-a", "--prune-empty-dirs", "--include=*/",
                  "--include=*-lig-clusts.pdb", "--include=*-postprocess.json",
                  "--include=postprocessing.complete.json", "--exclude=*",
                  f"{HOST}:{OUT}/{a.arm}/", f"{a.fetch_to}/"], timeout=3600)
    if rc:
        raise SystemExit(f"fetch failed: {out}")
    rc2, walls = ssh(f"grep -h POSTPROCESS_TOTAL_WALL_SECONDS {OUT}/logs/pp_{job}_*.out")
    secs = [float(x.split("=")[1]) for x in walls.split() if "=" in x]
    lines = [f"job {job}, array {a.array}, {len(ids)} windows of {len(rows)} in the table",
             out_check.strip(),
             f"wall seconds per window: " + (f"median {sorted(secs)[len(secs) // 2]:.0f}, max {max(secs):.0f}, n {len(secs)}"
                                            if secs else "none recorded")]
    q = [l for l in out_check.splitlines() if l.startswith("QUARANTINE")]
    (a.fetch_to / "quarantine.txt").write_text("\n".join(q) + ("\n" if q else ""))
    a.report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return rc_check


def expand(spec: str, n: int) -> list[int]:
    spec = spec.split("%")[0]
    ids = []
    for part in spec.split(","):
        if "-" in part:
            lo, hi = map(int, part.split("-"))
            ids.extend(range(lo, hi + 1))
        else:
            ids.append(int(part))
    return [i for i in ids if i < n]


if __name__ == "__main__":
    sys.exit(main())
