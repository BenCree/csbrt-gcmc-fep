import csv, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import analyse  # noqa: E402

DESOLV = ["complex_name", "q_pocket", "q_ligand", "n_pocket_atoms", "n_caps", "e_int_gas_kcal",
          "e_int_solv_kcal", "ddG_solv_kcal", "compound_group", "experimental_pKD"]


def _run(tmp, offset):
    d, l, o = tmp / "d.csv", tmp / "l.csv", tmp / "o.csv"
    with open(d, "w", newline="") as f:
        w = csv.DictWriter(f, DESOLV); w.writeheader()
        for i in range(3):
            w.writerow(dict(complex_name=f"c{i}", q_pocket=0, q_ligand=0, n_pocket_atoms=10, n_caps=2,
                            e_int_gas_kcal=-1.0 * i, e_int_solv_kcal=-1.0 * i + 1, ddG_solv_kcal=1.0,
                            compound_group=f"g{i}", experimental_pKD=5.0 + i))
    with open(l, "w", newline="") as f:
        w = csv.DictWriter(f, ["compound_group", "pkd", "butina_cluster", "n_heavy"]); w.writeheader()
        for i in range(3):
            w.writerow(dict(compound_group=f"g{i}", pkd=5.0 + i + (offset if i == 0 else 0),
                            butina_cluster=i, n_heavy=20 + i))
    r = subprocess.run([sys.executable, str(HERE / "join_and_score.py"), "--desolvation", str(d),
                        "--labels", str(l), "--out", str(o)], capture_output=True, text=True)
    return r, o


def test_good_join_keeps_every_row(tmp_path):
    r, o = _run(tmp_path, 0.0)
    assert r.returncode == 0
    assert len(list(csv.DictReader(open(o)))) == 3


def test_pkd_mismatch_is_refused_not_joined(tmp_path):
    r, o = _run(tmp_path, 1.0)
    assert "REFUSED" in r.stdout
    assert len(list(csv.DictReader(open(o)))) == 2


def test_analyse_selftest():
    assert analyse.selftest() == 0


def test_spearman_two_sided():
    x = list(range(10))
    assert analyse.spearman(x, x) > 0.999
    assert analyse.spearman(x, x[::-1]) < -0.999
