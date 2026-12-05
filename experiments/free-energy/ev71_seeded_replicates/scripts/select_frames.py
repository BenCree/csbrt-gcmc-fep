#!/usr/bin/env python3
"""Choose three independent GCMC production frames per ligand, seed every run,
and write the FEP manifests, the replicate table and the frame tables.

## The rule, fixed before any FEP number exists

For each ligand, the six density-series replicates (independent Loch GCMC runs
with distinct recorded seeds) are ranked by the Euclidean distance of their
common-catalog mean occupancy vector to the mean over the valid replicates,
exactly as /home/moshe/cry/project_2/scripts/select_bound_frames.py ranks them.
FEP replicate r takes the final production frame of the rank-r run. Rank 1 is the
completed campaign's frame for every ligand where the six-run medoid is unchanged,
which is a known-answer claim (F1), so replicate 1 differs from the old campaign
in its seed alone and replicates 2 and 3 in seed and water.

A replicate is valid when its production record says `completed` with zero
zero-interaction (ghost) waters at the handoff, and both site files are present.
Fewer than three valid replicates puts the ligand in the quarantine table.

## How different the water is

The final production frame is compared between replicates on the common site
catalog: `hamming_final` is the number of hydration sites occupied in one frame
and empty in the other, from the LAST row of each run's `frame-site-series.npz`
(2500 frames, the last written at the step the final restart is written). A frame
compared with itself must give exactly 0 (F4, the known answer).

## Seeds

The run seed of (edge, replicate) is drawn from numpy's SeedSequence over
(master seed, edge index, replicate), mapped to 1..2**31-1. Seeds are distinct
across all 153 runs or the script refuses.

Usage: select_frames.py --raw data/raw --edges <edges.csv> --out-dir data
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

SERIES = "/home/moshe/cry/project_2/runs/ev71-density-series"
REMOTE_ROOT = "/work/ben/ev71_seeded_replicates"
MASTER_SEED = 20261201
N_REPLICATES = 3
FRAME_RULE = "medoid_rank_r_of_density_series_common_catalog_occupancy"
MAX_SEED = 2147483647


def run_seed(master: int, edge_index: int, replicate: int) -> int:
    state = np.random.SeedSequence([master, edge_index, replicate]).generate_state(
        1, dtype=np.uint32
    )[0]
    return int(state) % (MAX_SEED - 1) + 1


def occupancy_vector(path: Path) -> dict[str, float]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or "site_id" not in rows[0] or "occupancy" not in rows[0]:
        raise ValueError(f"{path} lacks site_id/occupancy columns")
    vector = {row["site_id"]: float(row["occupancy"]) for row in rows}
    if len(vector) != len(rows):
        raise ValueError(f"duplicate site_id in {path}")
    return vector


def final_frame_sites(path: Path) -> dict[str, bool]:
    data = np.load(path, allow_pickle=False)
    ids = [str(x) for x in data["site_ids"]]
    occupied = np.asarray(data["occupied"])
    if occupied.ndim != 2 or occupied.shape[1] != len(ids):
        raise ValueError(f"{path}: occupied has shape {occupied.shape} for {len(ids)} sites")
    last = occupied[-1].astype(bool)
    return dict(zip(ids, (bool(v) for v in last)))


def hamming(a: dict[str, bool], b: dict[str, bool]) -> tuple[int, int]:
    shared = sorted(set(a) & set(b))
    return sum(1 for site in shared if a[site] != b[site]), len(shared)


def rank_by_distance_to_mean(vectors: dict[str, dict[str, float]]) -> list[tuple[str, float]]:
    """Replicate names ordered by distance to the mean, ties broken by name."""
    names = sorted(vectors)
    shared = sorted(set.intersection(*(set(v) for v in vectors.values())))
    if not shared:
        raise ValueError("replicates share no hydration sites")
    matrix = np.array([[vectors[n][s] for s in shared] for n in names])
    distances = np.linalg.norm(matrix - matrix.mean(axis=0), axis=1)
    return sorted(zip(names, (float(d) for d in distances)), key=lambda x: (x[1], x[0]))


def replicate_record(rep_dir: Path) -> dict:
    record = json.loads((rep_dir / "production" / "production.complete.json").read_text())
    outputs = record.get("output_sha256", {})
    rst7 = [k for k in outputs if k.endswith("-production-final.rst7")]
    prmtop = [k for k in outputs if k.endswith("-production-final.prmtop")]
    metrics = sorted((rep_dir / "common_site_analysis").glob("*-site-metrics.csv"))
    series = sorted((rep_dir / "common_site_analysis").glob("*-frame-site-series.npz"))
    reasons = []
    if record.get("status") != "completed":
        reasons.append(f"status {record.get('status')}")
    zero = record.get("handoff", {}).get("zero_interaction_waters")
    if zero != 0:
        reasons.append(f"zero_interaction_waters {zero}")
    if len(rst7) != 1 or len(prmtop) != 1:
        reasons.append("no unique production-final pair in the record")
    if len(metrics) != 1 or len(series) != 1:
        reasons.append("site files missing")
    return {
        "record": record,
        "valid": not reasons,
        "reason": "; ".join(reasons),
        "rst7_name": rst7[0] if len(rst7) == 1 else "",
        "prmtop_name": prmtop[0] if len(prmtop) == 1 else "",
        "rst7_sha256": outputs.get(rst7[0], "") if len(rst7) == 1 else "",
        "gcmc_seed": record.get("signature", {}).get("seed", ""),
        "metrics": metrics[0] if len(metrics) == 1 else None,
        "series": series[0] if len(series) == 1 else None,
    }


def select_ligand(ligand: str, raw: Path) -> dict:
    lig_dir = raw / "density" / ligand
    reps = sorted(p for p in lig_dir.glob("rep*") if p.is_dir())
    records = {p.name: replicate_record(p) for p in reps}
    valid = {name: rec for name, rec in records.items() if rec["valid"]}
    if len(valid) < N_REPLICATES:
        raise ValueError(
            f"{len(valid)} valid density-series replicates, {N_REPLICATES} needed: "
            + "; ".join(f"{n}: {r['reason']}" for n, r in records.items() if not r["valid"])
        )
    vectors = {name: occupancy_vector(rec["metrics"]) for name, rec in valid.items()}
    ranking = rank_by_distance_to_mean(vectors)
    chosen = ranking[:N_REPLICATES]
    finals = {name: final_frame_sites(valid[name]["series"]) for name, _ in chosen}
    return {"records": valid, "ranking": ranking, "chosen": chosen, "finals": finals,
            "vectors": vectors, "n_valid": len(valid), "n_reps": len(records)}


def read_tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_csv(path: Path, rows: list[dict], delimiter: str = ",") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter=delimiter,
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def build(raw: Path, edges_csv: Path, out: Path, extra_edges: list[str] | None = None) -> dict:
    """`extra_edges` (from the campaign manifest, added 2026-12-02 for the
    failed-edge rerun) are APPENDED after the 51 edges, so every existing edge
    index, task id and seed is unchanged."""
    with edges_csv.open(newline="") as handle:
        wanted = {row["edge"]: row for row in csv.DictReader(handle)}
    old_manifest = read_tsv(raw / "old" / "fep-runs-rep1_manifest.tsv")
    with (raw / "old" / "selection_report.csv").open(newline="") as handle:
        old_choice = {row["ligand"]: row["chosen_replicate"] for row in csv.DictReader(handle)}

    edges = [row for row in old_manifest if row["edge_id"] in wanted]
    by_id = {row["edge_id"]: row for row in old_manifest}
    campaign_52 = raw / "old" / "fep_manifest_52.tsv"
    if campaign_52.is_file():
        for row in read_tsv(campaign_52):
            by_id.setdefault(row["edge_id"], row)
    for edge in extra_edges or []:
        if edge in wanted:
            continue
        if edge not in by_id:
            raise ValueError(f"extra edge {edge} is not in the campaign manifest")
        edges.append(by_id[edge])
        wanted[edge] = {"edge": edge}
    missing = sorted(set(wanted) - {row["edge_id"] for row in edges})
    if missing:
        raise ValueError(f"edges absent from the old manifest: {missing}")

    state_a = sorted({row["state_a"] for row in edges})
    selections, quarantine = {}, []
    for ligand in state_a:
        try:
            selections[ligand] = select_ligand(ligand, raw)
        except Exception as error:  # noqa: BLE001 - one ligand must not stop the rest
            quarantine.append({"ligand": ligand, "reason": f"{type(error).__name__}: {error}"})

    rng = np.random.default_rng(MASTER_SEED)
    frames, pairs, ligands = [], [], []
    for ligand in state_a:
        if ligand not in selections:
            continue
        sel = selections[ligand]
        rank_of = {name: i + 1 for i, (name, _) in enumerate(sel["ranking"])}
        for replicate, (name, distance) in enumerate(sel["chosen"], start=1):
            rec = sel["records"][name]
            frames.append({
                "frame_id": f"{ligand}_r{replicate}",
                "ligand": ligand,
                "replicate": replicate,
                "density_rep": name,
                "medoid_rank": rank_of[name],
                "occupancy_distance_to_mean": round(distance, 6),
                "gcmc_seed": rec["gcmc_seed"],
                "final_frame_occupied_sites": sum(sel["finals"][name].values()),
                "bound_prmtop": f"{SERIES}/{ligand}/{name}/production/{rec['prmtop_name']}",
                "bound_rst7": f"{SERIES}/{ligand}/{name}/production/{rec['rst7_name']}",
                "bound_rst7_sha256": rec["rst7_sha256"],
                "is_old_campaign_frame": int(old_choice.get(ligand) == name),
            })
        names = [name for name, _ in sel["chosen"]]
        hams = []
        for (i, a), (j, b) in combinations(enumerate(names, start=1), 2):
            h, n_shared = hamming(sel["finals"][a], sel["finals"][b])
            self_h, _ = hamming(sel["finals"][a], sel["finals"][a])
            va, vb = sel["vectors"][a], sel["vectors"][b]
            shared = sorted(set(va) & set(vb))
            mean_distance = float(np.linalg.norm([va[s] - vb[s] for s in shared]))
            hams.append(h)
            pairs.append({
                "pair_id": f"{ligand}_r{i}r{j}",
                "ligand": ligand,
                "rep_i": i,
                "rep_j": j,
                "hamming_final": h,
                "self_hamming_final": self_h,
                "n_common_sites": n_shared,
                "trajectory_mean_occupancy_distance": round(mean_distance, 6),
                "distinct_frame": int(sel["records"][a]["rst7_sha256"]
                                      != sel["records"][b]["rst7_sha256"]),
                "distinct_gcmc_seed": int(sel["records"][a]["gcmc_seed"]
                                          != sel["records"][b]["gcmc_seed"]),
            })
        shas = {sel["records"][n]["rst7_sha256"] for n in names}
        seeds = {sel["records"][n]["gcmc_seed"] for n in names}
        ligands.append({
            "ligand": ligand,
            "n_density_reps": sel["n_reps"],
            "n_valid_reps": sel["n_valid"],
            "three_distinct_frames": int(len(shas) == N_REPLICATES and len(seeds) == N_REPLICATES
                                         and len(set(names)) == N_REPLICATES),
            "water_differs_all_pairs": int(min(hams) > 0),
            "min_hamming_final": min(hams),
            "mean_hamming_final": round(float(np.mean(hams)), 6),
            "rank1_is_old_frame": int(old_choice.get(ligand) == names[0]),
            "random_control": round(float(rng.uniform()), 6),
        })

    by_rep = {r: [] for r in range(1, N_REPLICATES + 1)}
    replicate_rows, seeds_seen = [], set()
    frame_of = {(f["ligand"], f["replicate"]): f for f in frames}
    kept = [row for row in edges if row["state_a"] in selections]
    for edge_index, row in enumerate(kept):
        for replicate in range(1, N_REPLICATES + 1):
            frame = frame_of[(row["state_a"], replicate)]
            seed = run_seed(MASTER_SEED, edge_index, replicate)
            seeds_seen.add(seed)
            by_rep[replicate].append({
                "edge_index": edge_index,
                "edge_id": row["edge_id"],
                "state_a": row["state_a"],
                "state_b": row["state_b"],
                "state_a_preparation": row["state_a_preparation"],
                "state_b_preparation": row["state_b_preparation"],
                "state_a_bound_prmtop": frame["bound_prmtop"],
                "state_a_bound_rst7": frame["bound_rst7"],
            })
            replicate_rows.append({
                "task": edge_index * N_REPLICATES + replicate - 1,
                "edge_index": edge_index,
                "edge_id": row["edge_id"],
                "replicate": replicate,
                "run_seed": seed,
                "state_a": row["state_a"],
                "frame_rule": f"{FRAME_RULE}:rank{replicate}",
                "frame_density_rep": frame["density_rep"],
                "frame_gcmc_seed": frame["gcmc_seed"],
                "bound_prmtop": frame["bound_prmtop"],
                "bound_rst7": frame["bound_rst7"],
                "bound_rst7_sha256": frame["bound_rst7_sha256"],
                "manifest": f"{REMOTE_ROOT}/manifests/manifest_rep{replicate}.tsv",
            })
    if len(seeds_seen) != len(replicate_rows):
        raise ValueError("run seeds collide; refusing")

    write_csv(out / "frames.csv", frames)
    write_csv(out / "frame_pairs.csv", pairs)
    write_csv(out / "ligand_frames.csv", ligands)
    write_csv(out / "quarantine.csv",
              quarantine or [{"ligand": "", "reason": "none quarantined"}])
    for replicate, rows in by_rep.items():
        write_csv(out / "manifests" / f"manifest_rep{replicate}.tsv", rows, delimiter="\t")
    write_csv(out / "manifests" / "replicates.tsv", replicate_rows, delimiter="\t")
    return {"frames": frames, "pairs": pairs, "ligands": ligands,
            "replicates": replicate_rows, "quarantine": quarantine, "edges": kept}


def figure(pairs: list[dict], path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mm = 1 / 25.4
    plt.rcParams.update({"font.size": 7, "font.family": "sans-serif",
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                         "ytick.major.width": 0.6})
    fig, ax = plt.subplots(figsize=(89 * mm, 70 * mm))
    x = [float(p["trajectory_mean_occupancy_distance"]) for p in pairs]
    y = [int(p["hamming_final"]) for p in pairs]
    ax.scatter(x, y, s=8, color="#0072B2", linewidths=0)
    ax.set_xlabel("Distance between run-mean site occupancy vectors (sites)")
    ax.set_ylabel("Sites occupied in one final frame only (count)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def commentary(result: dict, path: Path) -> None:
    n_lig = len(result["ligands"])
    text = (
        "# Water difference between the chosen GCMC frames\n\n"
        f"EV-A71 2A, {n_lig} state-A ligands, three frames each, so {len(result['pairs'])} "
        "pairs. One point is one pair of frames of one ligand. x is the Euclidean "
        "distance between the two runs' trajectory-mean occupancy vectors over the "
        "common hydration-site catalog; y is the number of catalog sites occupied in "
        "one run's final production frame and empty in the other's. No error bars: "
        "each point is one deterministic comparison. Source: data/frame_pairs.csv, "
        "written by scripts/select_frames.py in the `frames` rule.\n"
    )
    path.write_text(text)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--edges", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--extra-edges", type=Path,
                        help="CSV with an `edge` column; edges not among --edges are appended")
    opt = parser.parse_args()
    extra = []
    if opt.extra_edges:
        with opt.extra_edges.open(newline="") as handle:
            extra = [row["edge"] for row in csv.DictReader(handle)]
    result = build(opt.raw, opt.edges, opt.out_dir, extra)
    figure(result["pairs"], opt.figure)
    commentary(result, opt.figure.with_suffix(".commentary.md"))
    print(f"ligands {len(result['ligands'])}, quarantined {len(result['quarantine'])}, "
          f"edges {len(result['edges'])}, runs {len(result['replicates'])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
