"""Known answers for features.py and model.py, each two-sided."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import features as F  # noqa: E402
import model as M  # noqa: E402


def _df(xyz, types):
    return pd.DataFrame(dict(X=[p[0] for p in xyz], Y=[p[1] for p in xyz], Z=[p[2] for p in xyz], ECIF_ATOM_TYPE=types))


def test_ggl_kernel_is_one_at_contact_and_zero_beyond_cutoff():
    prot = _df([[0, 0, 0], [30, 0, 0]], ["C;4;3;1;0;0", "C;4;3;1;0;0"])
    lig = _df([[0, 0, 1e-9]], ["O;2;1;0;0;0"])
    f = F.ggl_features(prot, lig, scales=((13.0, 2.5),))
    key = "ggl0|C;4;3;1;0;0|O;2;1;0;0;0"
    assert abs(f[key + "|sum"] - 1.0) < 1e-6          # the far atom (30 A) is beyond 12 A and adds nothing


def test_ggl_kernel_decays_with_distance():
    near = F.ggl_features(_df([[3, 0, 0]], ["N;3;2;1;0;0"]), _df([[0, 0, 0]], ["C;4;3;0;0;0"]), scales=((2.0, 1.0),))
    far = F.ggl_features(_df([[6, 0, 0]], ["N;3;2;1;0;0"]), _df([[0, 0, 0]], ["C;4;3;0;0;0"]), scales=((2.0, 1.0),))
    k = "ggl0|N;3;2;1;0;0|C;4;3;0;0;0|sum"
    assert near[k] > far[k] > 0


def test_water_displacement_and_hydrogen_bond_partners():
    sites = pd.DataFrame(dict(x=[0.0, 0.0, 10.0], y=[0.0, 3.0, 0.0], z=[0, 0, 0], occupancy=[0.9, 0.6, 0.1]))
    lig_heavy = np.array([[0.5, 0, 0], [0, 0.2, 0]])
    lig_polar = np.array([[0, 0.2, 0]])
    w = F.water_features(sites, lig_heavy, lig_polar)
    assert w["w_disp02_n"] == 1 and w["w_disp05_n"] == 1     # the site on the ligand
    assert w["w_hb_n"] == 1 and abs(w["w_hb_occ"] - 0.6) < 1e-9  # 2.8 A from the ligand O
    assert w["w_near_n"] == 1                                   # the 0.1 site is below the noise floor


def test_out_of_fold_recovers_a_perfect_feature_and_not_noise():
    rng = np.random.default_rng(0)
    y = rng.normal(size=300); g = np.repeat(np.arange(60), 5)
    good = M.oof(y[:, None], y, g, M.rf, seeds=1)
    noise = M.oof(rng.normal(size=(300, 5)), y, g, M.rf, seeds=1)
    assert np.corrcoef(good, y)[0, 1] > 0.9
    assert abs(np.corrcoef(noise, y)[0, 1]) < 0.25


def test_partial_rank_removes_a_shared_size_effect():
    rng = np.random.default_rng(1)
    z = rng.normal(size=500)
    x, y = z + 0.1 * rng.normal(size=500), z + 0.1 * rng.normal(size=500)
    assert abs(M.partial_rank(x, y, z)) < 0.2 and np.corrcoef(x, y)[0, 1] > 0.9
