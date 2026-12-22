import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
SCRIPTS = HERE / "scripts"
PUB_DIR = Path("/home/ben/code/shared/lib/publishing")
CLAIMCHECK_ROOT = Path("/home/ben/code/claimcheck")
PPTX_SITE = Path("/home/ben/miniforge3/envs/pptx/lib/python3.12/site-packages")

for p in (SCRIPTS, PUB_DIR, CLAIMCHECK_ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

if PPTX_SITE.is_dir() and str(PPTX_SITE) not in sys.path:
    sys.path.append(str(PPTX_SITE))
