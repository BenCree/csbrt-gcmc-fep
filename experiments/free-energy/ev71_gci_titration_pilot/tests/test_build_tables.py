"""Unit tests for ev71_gci_titration_pilot/scripts/build_tables.py."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import build_tables as bt


def test_build_rows_assigns_low_b_bequil_and_monotonicity():
    summaries = [
        {"window": "window_00", "window_index": 0, "b": -30.0, "block_means": [0.0] * 5, "tail_mean_n": 0.0, "block_sd": 0.0},
        {"window": "window_01", "window_index": 1, "b": -28.5, "block_means": [0.05] * 5, "tail_mean_n": 0.05, "block_sd": 0.0},
        {"window": "window_02", "window_index": 2, "b": -27.0, "block_means": [0.02] * 5, "tail_mean_n": 0.02, "block_sd": 0.0},
        {"window": "window_32", "window_index": 32, "b": -8.5, "block_means": [1.2, 1.0, 0.8, 1.1, 1.0], "tail_mean_n": 1.02, "block_sd": 0.15},
        {"window": "window_33", "window_index": 33, "b": -7.0, "block_means": [0.5] * 5, "tail_mean_n": 0.5, "block_sd": 0.0},
    ]
    blocks, low_b, windows, pairs = bt.build_rows(summaries)
    assert len(blocks) == 25
    assert len(low_b) == 15
    assert len(windows) == 5
    assert len(pairs) == 4
    bequil_vals = [r["at_bequil_present"] for r in blocks if r["window"] == "window_32"]
    assert bequil_vals == ["1", "1", "0", "1", "1"]
    assert all(r["at_bequil_present"] == "" for r in blocks if r["window"] != "window_32")
    # drop of 0.03 is within 0.1 tolerance (ok=1); drop of 0.52 fails (ok=0)
    assert [p["monotone_ok"] for p in pairs] == ["1", "1", "1", "0"]
