from pathlib import Path
import sys

for p in (
    Path("/home/ben/code/shared/lib/publishing"),
    Path("/home/ben/code/claimcheck"),
    Path(__file__).resolve().parents[1] / "scripts",
):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
