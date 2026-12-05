"""Submit, wait for, check and fetch GCMC-then-MD runs on thira.

Called by the Snakemake rules. Trajectories stay on /work; only the sites, the
trace, the timing, the MD log, the start PDB and the ghost list come back. The
analysis of the DCDs runs on thira as its own job (rule analyse).

    python remote.py --array 7 --env ROOT=... --env N_EQUIL=5 ... --codes 2XB8 \
        --n-prod 5 --fetch-to data/validate --report logs/validate.txt
"""
import argparse
import re
import subprocess
import sys
import time
from pathlib import Path

HOST = "thira"
REMOTE_CODE = "/work/ben/gcmc-miel/gcmc_md_water"
RPY = "/home/ben/miniforge3/envs/grand/bin/python"
JOBREG = ["/home/ben/miniforge3/envs/al_mace/bin/python", "/home/ben/code/al_mace/jobreg.py"]
HERE = Path(__file__).resolve().parents[1]


def sh(cmd, timeout=600):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return r.returncode, r.stdout + r.stderr


def ssh(cmd, timeout=600):
    return sh(["ssh", "-o", "BatchMode=yes", HOST, cmd], timeout)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--array", required=True)
    ap.add_argument("--env", action="append", default=[])
    ap.add_argument("--root", required=True, help="output root on thira")
    ap.add_argument("--codes", default=None)
    ap.add_argument("--n-prod", type=int, default=500)
    ap.add_argument("--question", required=True)
    ap.add_argument("--fetch-to", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    ap.add_argument("--poll", type=int, default=300)
    ap.add_argument("--analyse", action="store_true", help="submit the analysis array instead of the runs")
    a = ap.parse_args()

    rc, out = ssh(f"mkdir -p {REMOTE_CODE} {a.root}/runs /work/ben/gcmc_md_water/logs")
    for sub in ("code", "cluster"):
        rc, out = sh(["rsync", "-a", "--exclude", "__pycache__", f"{HERE / sub}/", f"{HOST}:{REMOTE_CODE}/{sub}/"])
        if rc:
            raise SystemExit(f"rsync {sub} failed: {out}")
    if a.analyse:
        script, expect = "analyse.sbatch", f"{a.root}/analysis/*_meta.json"
        check = (f"LD_LIBRARY_PATH=/home/ben/miniforge3/envs/mdwater/lib "
                 f"/home/ben/miniforge3/envs/mdwater/bin/python {REMOTE_CODE}/cluster/check_analyse.py --root {a.root}")
    else:
        script, expect = "gcmc_md.sbatch", f"{a.root}/runs/*/md.log"
        check = (f"{RPY} {REMOTE_CODE}/cluster/check_gcmc_md.py --root {a.root}/runs --n-prod {a.n_prod}"
                 + (f" --codes {a.codes}" if a.codes else ""))
    cmd = JOBREG + ["submit", str(HERE / "cluster" / script),
                    "--remote-script", f"{REMOTE_CODE}/cluster/{script}",
                    f"--sbatch-arg=--array={a.array}", "--env", f"ROOT={a.root}",
                    "--expect", expect, "--check", check, "--resume",
                    "--question", a.question]
    for e in a.env:
        cmd += ["--env", e]
    rc, out = sh(cmd, timeout=300)
    print(out, flush=True)
    m = re.search(r"submitted (\d+)", out)
    if rc or not m:
        raise SystemExit(f"submission failed ({rc})")
    job = m.group(1)
    (a.report.parent / f"{a.report.stem}.jobid").write_text(job + "\n")
    while True:
        rc, out = ssh(f"squeue -h -r -j {job} 2>/dev/null | wc -l")
        if rc == 0 and int(out.strip() or 0) == 0:
            break
        print(time.strftime("%H:%M:%S"), f"job {job}: {out.strip()} task(s) queued or running", flush=True)
        time.sleep(a.poll)
    time.sleep(30)   # let the shared filesystem catch up before reading outputs
    rc_check, out_check = ssh(check, timeout=1800)
    sh(JOBREG + ["verify", job, "--force"], timeout=1800)
    a.fetch_to.mkdir(parents=True, exist_ok=True)
    src = f"{HOST}:{a.root}/analysis/" if a.analyse else f"{HOST}:{a.root}/runs/"
    rc, out = sh(["rsync", "-a", "--prune-empty-dirs", "--include=*/", "--include=*_sites.csv",
                  "--include=*_waters.csv", "--include=*_disp_time.csv", "--include=*_meta.json",
                  *[f"--include={f}" for f in ("sites.csv", "trace.csv", "timing.json", "md.log",
                                               "md_ghosts.json", "md_start.pdb", "waters_final.pdb")],
                  "--exclude=*", src, f"{a.fetch_to}/"], timeout=3600)
    if rc:
        raise SystemExit(f"fetch failed: {out}")
    a.report.write_text(f"job {job}, array {a.array}\n{out_check.strip()}\n")
    print(out_check)
    return rc_check


if __name__ == "__main__":
    sys.exit(main())
