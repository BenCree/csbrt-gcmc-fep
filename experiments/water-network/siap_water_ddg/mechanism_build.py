"""Build the matched-atom systems that separate set membership from geometry.

THE QUESTION. `data/pairs_wetdry.csv` records that the paired water term
`ddg_water` changes sign with the preparation route: Neu5Gc swings from -14.73
kcal/mol under pdb2pqr to +29.36 under pdbfixer with 25 waters on one side and
27 on the other, while KDN swings -19.94 to -6.06 and only SLB agrees across
routes. A water COUNT difference cannot explain a swing that also happens at
equal counts, so either the routes are scoring different ATOMS (candidate A, set
membership) or the same atoms in different POSITIONS (candidate B, invented
hydrogen geometry). Crystal waters are deposited as oxygen only and both routes
invent the two hydrogens.

WHAT WOULD ANSWER IT EITHER WAY. Recompute E_WL for both routes on the
intersection water set and the intersection pocket, matched atom for atom. If
the swing collapses, it is set membership. If it survives on identical heavy
atoms, it is hydrogen placement.

THE QUANTITY. From `score_wet_dry.py`:

    DRY  = E(P u L) - E(P) - E(L)
    WET  = E(P u W u L) - E(P u W) - E(L)
    E_WL = WET - DRY = E_PWL - E_PW - E_PL + E_P

so E_WL is the ligand-water interaction in the protein field plus the P-W-L
three-body term, in kcal/mol, positive meaning net repulsive.

WHAT THIS SCRIPT WRITES, for one structure, from the two prepared npz files:

  * the four pocket variants (route A full, route B full, route A intersection,
    route B intersection) and the eight water blocks that pair with them, so
    the scorer computes E_P, E_PL, E_PW and E_PWL and nothing else;
  * eight count-matched RANDOM deletions of route B's waters, the random
    control: same number dropped, drawn uniformly, so the observed effect of
    dropping the waters route A actually lacks can be read against the envelope
    of dropping an arbitrary same-sized subset;
  * `data/contacts/{pdb}.csv`, the contact geometry per route, reported both as
    oxygen-to-ligand-heavy-atom and as any-atom-to-any-atom because they answer
    different questions, and separately for the INVENTED water hydrogens.

MATCHING, stated in advance because the routes may order or name atoms
differently. Waters match on oxygen position within `--tol` angstrom by greedy
nearest neighbour, one to one; pocket heavy atoms the same way. A route's
intersection pocket is its matched heavy atoms plus every hydrogen of that route
lying within `--h-bond` angstrom of one of them, which reconstructs whole
residues without needing connectivity, since `prepare_siap.py` selects the
pocket by whole residue and so every hydrogen of a selected residue is present.
The hydrogen swap translates the donor route's water rigidly so its oxygen
coincides with the recipient's, keeping the donor's H orientation, which is the
only operation that changes hydrogen geometry and nothing else.

Nothing here computes an energy. The counts and distances it writes are the
cheap half of the answer and cost no GPU.
"""
from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

import numpy as np

#: Residues whose side chain carries a formal charge at pH 7. Reported when the
#: intersection trim removes one, because every energy here is computed at total
#: charge 0 (inherited from `score_wet_dry.py`), so trimming a charged residue
#: changes what "neutral" means for that term.
CHARGED = {"ASP", "GLU", "LYS", "ARG", "HIS"}


def load_route(path: Path) -> dict:
    """The arrays one route wrote, with the waters checked to be O,H,H."""
    d = np.load(path, allow_pickle=True)
    wz = [np.asarray(a, int) for a in d["water_z"]]
    wx = [np.asarray(a, float) for a in d["water_x"]]
    keys = [str(k) for k in d["water_keys"]]
    good, bad = [], []
    for i, (z, x, k) in enumerate(zip(wz, wx, keys)):
        if len(z) == 3 and z[0] == 8 and int((z == 1).sum()) == 2:
            good.append(i)
        else:
            bad.append((k, list(map(int, z))))
    return {
        "code": str(d["code"]), "res11": str(d["res11"]),
        "lig_z": d["lig_z"], "lig_x": d["lig_x"], "lig_q": int(d["lig_q"]),
        "pocket_z": d["pocket_z"], "pocket_x": d["pocket_x"],
        "water_keys": [keys[i] for i in good],
        "water_z": [wz[i] for i in good], "water_x": [wx[i] for i in good],
        "quarantined_waters": bad,
    }


def greedy_match(a: np.ndarray, b: np.ndarray, tol: float):
    """One-to-one nearest-neighbour matching of two point sets within `tol`.

    Greedy on the globally shortest remaining pair, so the result does not
    depend on the order the points arrive in. Returns `(pairs, d_max)` with
    `pairs` a list of `(i, j)` into `a` and `b`.
    """
    if len(a) == 0 or len(b) == 0:
        return [], 0.0
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    pairs, dmax = [], 0.0
    used_a, used_b = set(), set()
    order = np.dstack(np.unravel_index(np.argsort(d, axis=None), d.shape))[0]
    for i, j in order:
        i, j = int(i), int(j)
        if d[i, j] > tol:
            break
        if i in used_a or j in used_b:
            continue
        pairs.append((i, j)); used_a.add(i); used_b.add(j)
        dmax = max(dmax, float(d[i, j]))
    return pairs, dmax


def annotate(x: np.ndarray, pdb_path: Path, tol: float = 0.15):
    """Residue name and number for each coordinate, from the DEPOSITED file.

    A pocket array carries no residue keys, so the residue a heavy atom belongs
    to is recovered by matching its position against the deposition within
    `tol`. Unmatched atoms are those a route ADDED, and are returned as `None`.
    """
    recs, xyz = [], []
    for line in pdb_path.read_text().splitlines():
        if line[:6] not in ("ATOM  ", "HETATM"):
            continue
        if line[16] not in (" ", "A"):
            continue
        recs.append(f"{line[21]}:{line[17:20].strip()}:{line[22:26].strip()}")
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    xyz = np.array(xyz, float)
    out = []
    for p in x:
        d = np.linalg.norm(xyz - p, axis=1)
        j = int(np.argmin(d))
        out.append(recs[j] if d[j] <= tol else None)
    return out


def iso_pocket(z: np.ndarray, x: np.ndarray, keep_heavy: list[int], h_bond: float):
    """Matched heavy atoms plus every hydrogen bonded to one of them.

    A hydrogen belongs to the heavy atom it is bonded to, and an X-H bond is
    0.96 to 1.10 angstrom, so proximity identifies the parent without needing
    connectivity. A hydrogen whose nearest heavy atom is not in `keep_heavy` is
    dropped, so no heavy atom in the result is left as a radical and no hydrogen
    is left orphaned.
    """
    heavy = np.where(z > 1)[0]
    keep = set(keep_heavy)
    hx = x[z == 1]
    idx_h = np.where(z == 1)[0]
    take = list(keep_heavy)
    orphan = 0
    if len(hx):
        d = np.linalg.norm(hx[:, None, :] - x[heavy][None, :, :], axis=2)
        near = np.argmin(d, axis=1)
        dmin = d[np.arange(len(hx)), near]
        for k, (j, dd) in enumerate(zip(near, dmin)):
            parent = int(heavy[j])
            if dd > h_bond:
                orphan += 1
                continue
            if parent in keep:
                take.append(int(idx_h[k]))
    take = sorted(set(take))
    return np.array(take, int), orphan


def min_dist(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min())


def swap_hydrogens(recipient_x, donor_x):
    """Give each recipient water the DONOR route's invented hydrogen geometry.

    The donor molecule is translated rigidly so its oxygen lands exactly on the
    recipient's, which changes the orientation of the two invented hydrogens and
    nothing else: the donor's O-H lengths and H-O-H angle are preserved to the
    bit, and the oxygen is set to the recipient's coordinate rather than to a
    sum that would differ in the last place.

    A rotation onto a common frame would have been the alternative and is wrong
    here: the hydrogens' orientation relative to the POCKET is the quantity
    under test, so it must be carried across unaltered.
    """
    out = []
    for r, d in zip(recipient_x, donor_x, strict=True):
        m = d + (r[0] - d[0])
        m[0] = r[0]
        out.append(m)
    return out


def stack(zs, xs):
    if not zs:
        return np.zeros(0, int), np.zeros((0, 3), float)
    return np.concatenate(zs), np.vstack(xs)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--route-a", required=True, help="prepared npz, pdb2pqr")
    ap.add_argument("--route-b", required=True, help="prepared npz, pdbfixer")
    ap.add_argument("--name-a", default="pdb2pqr")
    ap.add_argument("--name-b", default="pdbfixer")
    ap.add_argument("--deposited", required=True)
    ap.add_argument("--tol", type=float, default=0.25,
                    help="angstrom, oxygen and heavy-atom matching tolerance")
    ap.add_argument("--h-bond", type=float, default=1.3,
                    help="angstrom, radius attaching a hydrogen to its heavy atom")
    ap.add_argument("--draws", type=int, default=8,
                    help="count-matched random deletions, the random control")
    ap.add_argument("--seed", type=int, default=20260910)
    ap.add_argument("--out", required=True)
    ap.add_argument("--contacts", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines: list[str] = []

    def say(s=""):
        print(s, flush=True); lines.append(s)

    A, B = load_route(Path(a.route_a)), load_route(Path(a.route_b))
    code = A["code"]
    assert code == B["code"], f"{code} != {B['code']}"
    dep = Path(a.deposited)
    say(f"{code}: {a.name_a} vs {a.name_b}, residue 11 is {A['res11']}/{B['res11']}")
    for name, R in ((a.name_a, A), (a.name_b, B)):
        if R["quarantined_waters"]:
            say(f"  QUARANTINED {len(R['quarantined_waters'])} water(s) that are "
                f"not O,H,H under {name}: {R['quarantined_waters'][:4]}")

    # The ligand is protonated by RDKit from the component-dictionary template
    # and does not depend on the protein route, so it must be identical.
    lig_dev = float(np.abs(A["lig_x"] - B["lig_x"]).max()) if \
        A["lig_x"].shape == B["lig_x"].shape else float("inf")
    say(f"  ligand identical across routes: {A['lig_x'].shape == B['lig_x'].shape}, "
        f"max coordinate deviation {lig_dev:.4f} A, charge {A['lig_q']:+d}/{B['lig_q']:+d}")

    # ---- water matching, on the oxygen -------------------------------------
    oA = np.array([w[0] for w in A["water_x"]], float)
    oB = np.array([w[0] for w in B["water_x"]], float)
    wpairs, wdmax = greedy_match(oA, oB, a.tol)
    say(f"  waters: {len(oA)} under {a.name_a}, {len(oB)} under {a.name_b}, "
        f"{len(wpairs)} matched within {a.tol} A (max {wdmax:.4f} A), "
        f"{len(oA) - len(wpairs)} unmatched under {a.name_a}, "
        f"{len(oB) - len(wpairs)} under {a.name_b}")
    iA = [i for i, _ in wpairs]
    iB = [j for _, j in wpairs]

    # ---- pocket heavy-atom matching ----------------------------------------
    hA = np.where(A["pocket_z"] > 1)[0]
    hB = np.where(B["pocket_z"] > 1)[0]
    ppairs, pdmax = greedy_match(A["pocket_x"][hA], B["pocket_x"][hB], a.tol)
    keepA = [int(hA[i]) for i, _ in ppairs]
    keepB = [int(hB[j]) for _, j in ppairs]
    say(f"  pocket: {len(A['pocket_z'])} atoms under {a.name_a} "
        f"({len(hA)} heavy, {int((A['pocket_z'] == 1).sum())} H); "
        f"{len(B['pocket_z'])} under {a.name_b} "
        f"({len(hB)} heavy, {int((B['pocket_z'] == 1).sum())} H)")
    say(f"  pocket heavy atoms matched: {len(ppairs)} within {a.tol} A "
        f"(max {pdmax:.4f} A); {len(hA) - len(ppairs)} unmatched under {a.name_a}, "
        f"{len(hB) - len(ppairs)} under {a.name_b}")

    takeA, orphA = iso_pocket(A["pocket_z"], A["pocket_x"], keepA, a.h_bond)
    takeB, orphB = iso_pocket(B["pocket_z"], B["pocket_x"], keepB, a.h_bond)
    nhA = int((A["pocket_z"][takeA] == 1).sum())
    nhB = int((B["pocket_z"][takeB] == 1).sum())
    say(f"  intersection pocket: {len(takeA)} atoms under {a.name_a} ({nhA} H), "
        f"{len(takeB)} under {a.name_b} ({nhB} H); "
        f"hydrogen count difference {nhB - nhA}; orphan H dropped {orphA}/{orphB}")

    # ---- which residues the trim removed, from the deposited file ----------
    annA = annotate(A["pocket_x"][hA], dep)
    annB = annotate(B["pocket_x"][hB], dep)
    resA = {r for r in annA if r}
    resB = {r for r in annB if r}
    only_a = sorted(resA - resB)
    only_b = sorted(resB - resA)
    say(f"  pocket residues: {len(resA)} under {a.name_a}, {len(resB)} under "
        f"{a.name_b}; only {a.name_a}: {only_a}; only {a.name_b}: {only_b}")
    trimmed = [r for r in only_a + only_b if r.split(":")[1] in CHARGED]
    say(f"  of those, formally charged at pH 7: {trimmed}")
    say(f"  deposited-record match rate: {sum(1 for r in annA if r)}/{len(annA)} "
        f"({a.name_a}), {sum(1 for r in annB if r)}/{len(annB)} ({a.name_b})")

    # ---- contact geometry, the cheap half of the answer --------------------
    lig_x = A["lig_x"]
    lig_z = A["lig_z"]
    lig_heavy = lig_x[lig_z > 1]
    contact_rows = []
    for name, R in ((a.name_a, A), (a.name_b, B)):
        wz, wx = stack(R["water_z"], R["water_x"])
        wo = np.array([w[0] for w in R["water_x"]], float)
        wh = wx[wz == 1] if len(wz) else np.zeros((0, 3))
        lx = R["lig_x"]
        pk_h = R["pocket_x"][R["pocket_z"] == 1]
        n_close = int(sum(
            1 for d in (np.linalg.norm(wh[:, None, :] - lx[None, :, :], axis=2).min(axis=1)
                        if len(wh) else [])
            if d < 1.8))
        contact_rows.append({
            "pdb": code, "protonation": name, "res11": R["res11"],
            "n_waters": len(R["water_x"]),
            "n_pocket_atoms": int(len(R["pocket_z"])),
            "n_pocket_h": int((R["pocket_z"] == 1).sum()),
            "n_pocket_heavy": int((R["pocket_z"] > 1).sum()),
            "min_wO_ligheavy_A": round(min_dist(wo, lig_heavy), 4),
            "min_wany_ligany_A": round(min_dist(wx, lx), 4),
            "min_wH_ligany_A": round(min_dist(wh, lx), 4),
            "min_wH_pocket_A": round(min_dist(wh, R["pocket_x"]), 4),
            "min_pocketH_ligany_A": round(min_dist(pk_h, lx), 4),
            "n_wH_lig_below_1p8A": n_close,
        })
    with open(a.contacts, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(contact_rows[0]))
        w.writeheader(); w.writerows(contact_rows)
    for r in contact_rows:
        say(f"  contacts [{r['protonation']}]: water O to ligand heavy "
            f"{r['min_wO_ligheavy_A']:.3f} A, any water atom to any ligand atom "
            f"{r['min_wany_ligany_A']:.3f} A, invented water H to ligand "
            f"{r['min_wH_ligany_A']:.3f} A ({r['n_wH_lig_below_1p8A']} under 1.8 A), "
            f"water H to pocket {r['min_wH_pocket_A']:.3f} A, "
            f"pocket H to ligand {r['min_pocketH_ligany_A']:.3f} A")

    # ---- the systems the scorer will read ----------------------------------
    pockets = {
        "A_full": (A["pocket_z"], A["pocket_x"]),
        "B_full": (B["pocket_z"], B["pocket_x"]),
        "A_iso": (A["pocket_z"][takeA], A["pocket_x"][takeA]),
        "B_iso": (B["pocket_z"][takeB], B["pocket_x"][takeB]),
    }

    wA_full = stack(A["water_z"], A["water_x"])
    wB_full = stack(B["water_z"], B["water_x"])
    wA_iso = stack([A["water_z"][i] for i in iA], [A["water_x"][i] for i in iA])
    wB_iso = stack([B["water_z"][j] for j in iB], [B["water_x"][j] for j in iB])

    xA_iso = [A["water_x"][i] for i in iA]
    xB_iso = [B["water_x"][j] for j in iB]
    zA_iso = [A["water_z"][i] for i in iA]
    zB_iso = [B["water_z"][j] for j in iB]
    wA_iso_hB = stack(zA_iso, swap_hydrogens(xA_iso, xB_iso))
    wB_iso_hA = stack(zB_iso, swap_hydrogens(xB_iso, xA_iso))
    o_dev = max((float(np.linalg.norm(x[0] - y[0])) for x, y in zip(xA_iso, xB_iso)),
                default=0.0)
    say(f"  water oxygen deviation between routes on matched waters: "
        f"max {o_dev:.4f} A")

    waters = {
        "wA_full": wA_full, "wB_full": wB_full,
        "wA_iso": wA_iso, "wB_iso": wB_iso,
        "wA_iso_hB": wA_iso_hB, "wB_iso_hA": wB_iso_hA,
    }

    # THE RANDOM CONTROL, structurally matched: the same NUMBER of route B
    # waters dropped, drawn uniformly, so the observed effect of dropping the
    # ones route A happens to lack can be read against an arbitrary choice.
    k = len(oB) - len(wpairs)
    rng = random.Random(a.seed)
    n_draw = a.draws if k > 0 else 0
    for j in range(n_draw):
        drop = set(rng.sample(range(len(oB)), k))
        keep = [i for i in range(len(oB)) if i not in drop]
        waters[f"wB_rand{j}"] = stack([B["water_z"][i] for i in keep],
                                      [B["water_x"][i] for i in keep])
    say(f"  random control: {n_draw} count-matched deletions of k = {k} water(s) "
        f"from {a.name_b}'s {len(oB)}")

    # (pocket, waters) pairs the scorer evaluates. `A_full/wA_full` and
    # `B_full/wB_full` reproduce the two published route numbers and are the
    # reproducibility control.
    conditions = [
        ("A_full", "wA_full"), ("B_full", "wB_full"),
        ("A_full", "wA_iso"), ("B_full", "wB_iso"),
        ("A_iso", "wA_iso"), ("B_iso", "wB_iso"),
        ("A_iso", "wA_iso_hB"), ("B_iso", "wB_iso_hA"),
    ] + [("B_full", f"wB_rand{j}") for j in range(n_draw)]

    payload = {
        "code": code, "res11_a": A["res11"], "res11_b": B["res11"],
        "name_a": a.name_a, "name_b": a.name_b,
        "lig_z": A["lig_z"], "lig_x": A["lig_x"], "lig_q": A["lig_q"],
        "conditions": np.array([f"{p}|{w}" for p, w in conditions]),
        "n_matched_waters": len(wpairs), "n_waters_a": len(oA), "n_waters_b": len(oB),
        "n_matched_heavy": len(ppairs), "k_random": k, "n_draws": n_draw,
        "iso_h_a": nhA, "iso_h_b": nhB,
        "tol": a.tol, "h_bond": a.h_bond, "seed": a.seed,
        "water_oxygen_dev_A": o_dev,
    }
    for name, (z, x) in pockets.items():
        payload[f"pocket_z__{name}"] = z
        payload[f"pocket_x__{name}"] = x
    for name, (z, x) in waters.items():
        payload[f"water_z__{name}"] = z
        payload[f"water_x__{name}"] = x
    np.savez_compressed(a.out, **payload)
    say(f"wrote {a.out}: {len(conditions)} conditions, "
        f"{len(pockets)} pocket variants, {len(waters)} water blocks")
    say(f"wrote {a.contacts}: {len(contact_rows)} rows")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
