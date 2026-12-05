import sys
from pathlib import Path

LIB_DIR = Path("/home/ben/code/shared/lib/publishing")
if str(LIB_DIR) not in sys.path:
    sys.path.insert(0, str(LIB_DIR))
