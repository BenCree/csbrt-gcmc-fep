#!/usr/bin/env python3
"""Check, in an environment without pytest (thira's automated-fep), that the
seed shim wraps Sire's real SOMMContext when FEP_SEED is set and leaves it alone
when it is not. Exit 0 only if both hold. A code check, not a measurement.

Usage: <fep-env python> shim_env_check.py <dir holding sitecustomize.py>
"""

import os
import subprocess
import sys
import tempfile

CODE = ("import sire.legacy.Convert._sommcontext as m; "
        "print(getattr(m.SOMMContext, '_fep_seed_installed', False))")


def flag(shim_dir: str, seeded: bool) -> str:
    env = dict(os.environ, PYTHONPATH=shim_dir)
    env.pop("FEP_SEED", None)
    if seeded:
        env.update(FEP_SEED="7", FEP_SEED_LEG="bound",
                   FEP_SEED_LEDGER=os.path.join(tempfile.gettempdir(), "shim_env_check.jsonl"))
    out = subprocess.run([sys.executable, "-c", CODE], env=env, capture_output=True,
                         text=True, timeout=600)
    lines = out.stdout.strip().splitlines()
    return lines[-1] if lines else f"no output: {out.stderr[-500:]}"


def main() -> int:
    shim_dir = sys.argv[1]
    seeded, unseeded = flag(shim_dir, True), flag(shim_dir, False)
    print(f"FEP_SEED set:   SOMMContext wrapped = {seeded}")
    print(f"FEP_SEED unset: SOMMContext wrapped = {unseeded}")
    return 0 if (seeded == "True" and unseeded == "False") else 1


if __name__ == "__main__":
    sys.exit(main())
