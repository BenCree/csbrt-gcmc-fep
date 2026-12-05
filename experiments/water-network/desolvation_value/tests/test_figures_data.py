import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, "/home/ben/code/shared/lib")
import figkit  # noqa: E402

spec = importlib.util.spec_from_file_location("figures_data", HERE / "figures_data.py")
fd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fd)


def test_perfect_monotone_series_ranks_on_the_diagonal():
    rows = [{"complex_name": f"c{i}", "butina_cluster": str(i), "experimental_pKD": str(5 + i), "n_heavy": str(10 + 2 * i),
             "e_int_gas_kcal": str(-i), "e_int_solv_kcal": str(i), "ddG_solv_kcal": str(i), "random_control": str(0.5)} for i in range(6)]
    t = fd.rank_table(rows)
    assert [r["rank_n_heavy"] for r in t] == [r["rank_pKD"] for r in t]
    assert [r["rank_e_int_gas_kcal"] for r in t] == [r["rank_pKD"] for r in reversed(t)]   # reversed: negative rho
    assert len({r["rank_random_control"] for r in t}) == 1                                   # a tie ties


def test_real_data_counts_and_no_figure_defect():
    rows = fd.read_csv(HERE / "data" / "scored.csv"); q = fd.read_csv(HERE / "data" / "quarantine.csv")
    cm = fd.claim_map(json.load(open(HERE / "results" / "claims.json"))); arms = fd.read_csv(HERE / "results" / "arms.csv")
    assert len(rows) == 485 and len(q) == 9 and len(rows) + len(q) == 494 and len({r["butina_cluster"] for r in rows}) == 175
    assert sum(r["reason"].startswith("pK_D") for r in q) == 5 and sum(r["reason"].startswith("blank") for r in q) == 4
    assert all(cm[k]["resampling_unit"] == "butina_cluster" for k in cm)
    c1, c2, c3 = fd.captions(485, 175, 9, 494)
    for fig in (fd.draw_scatter(rows, cm, c1), fd.draw_dot(cm, arms, c2), fd.draw_quarantine(q, 494, c3)):
        assert figkit.defects(fig) == []
