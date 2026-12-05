import sys
from pathlib import Path

LIB_DIR = Path("/home/ben/code/shared/lib/publishing")
if str(LIB_DIR) not in sys.path:
    sys.path.insert(0, str(LIB_DIR))

PPTX_SITE = Path("/home/ben/miniforge3/envs/pptx/lib/python3.12/site-packages")
if PPTX_SITE.is_dir() and str(PPTX_SITE) not in sys.path:
    sys.path.append(str(PPTX_SITE))
