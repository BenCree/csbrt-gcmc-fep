"""What the unreachable edges cost the cycle basis, derived rather than asserted.

## The question

`ledger/ERRORS.md` #307: `/work/ben/fep_ab/manifest.tsv` has no row with
`edge_index` 48, while `fep_edge.slurm` looks its row up by PHYSICAL LINE NUMBER
and then refuses the task unless that row's own `edge_index` equals the array
task id. Physical rows after the gap therefore carry an index one larger than
their position, every task from 48 upwards is refused, and three edges are
unreachable by any array task in EITHER arm.

Both arms lose the same three, so the paired network is internally consistent.
What is not obvious is whether the absence damages a closure analysis, and that
depends on one thing only: whether those edges sat in cycles. An edge that is a
bridge carries no cycle and its loss costs nothing a closure statistic can see.
An edge on a cycle removes exactly one independent cycle when the graph stays
connected, because the cycle rank is E - V + C.

## What this computes, and what it does NOT assume

The unreachable set is DERIVED by replaying the lookup `fep_edge.slurm`
performs, not hard-coded from the error report. A script that contains the
answer cannot notice when the manifest is renumbered and the defect goes away.

The cycle rank and the basis come from `cycle_basis` in
`paros_rowanfep/cycles.py`, which is the implementation that produced the
published standard's 21 independent cycles. It is imported, never copied: a
second implementation would give a cycle count whose difference from the first
could be the graph or could be the code, with nothing to say which.

One number is reported per network: the planned 51-edge network, the reachable
network, and the difference. Beside it, for each unreachable edge, the number of
basis cycles of the PLANNED network that contain it, which is what says whether
the loss is structural or incidental.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, "/home/ben/code/al_mace/paros_rowanfep")
from cycles import cycle_basis  # noqa: E402


def components(pairs):
    """Number of connected components of the undirected graph."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return len({find(n) for p in pairs for n in p})


def rank(pairs):
    """(nodes, edges, components, cycle rank E - V + C)."""
    v = len({n for p in pairs for n in p})
    e = len(pairs)
    c = components(pairs)
    return v, e, c, e - v + c


def read_manifest(path):
    """Rows in PHYSICAL order, which is the order the lookup depends on."""
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def reachable(rows, max_task=None):
    """Replay `fep_edge.slurm`: task t reads physical data row t, and is refused
    unless that row's own `edge_index` equals t.

    Returns (reachable_edge_ids, unreachable_edge_ids), both in manifest order.
    """
    if max_task is None:
        max_task = len(rows) + 5
    ok = set()
    for t in range(max_task + 1):
        if t >= len(rows):
            continue                       # "No manifest row for array task t"
        row = rows[t]
        if str(row["edge_index"]).strip() == str(t):
            ok.add(row["edge_id"])         # index matches position: task runs
    good = [r["edge_id"] for r in rows if r["edge_id"] in ok]
    bad = [r["edge_id"] for r in rows if r["edge_id"] not in ok]
    return good, bad


def cycles_containing(pairs, edge_ids, wanted):
    """How many basis cycles of this network contain each wanted edge."""
    basis = cycle_basis(pairs)
    counts = {w: 0 for w in wanted}
    for loop in basis:
        for e, _frm, _to in loop:
            eid = edge_ids[e]
            if eid in counts:
                counts[eid] += 1
    return counts, len(basis)


def selftest() -> int:
    """Known answers on graphs whose cycle rank can be written down.

    Two-sided: a tree must give zero cycles and a graph with known loops must
    give exactly that many. The removal case is the one this script exists for,
    so it is tested in both directions: removing a cycle edge costs one cycle,
    removing a bridge costs none.
    """
    ok = True

    def check(name, pairs, want_rank):
        nonlocal ok
        v, e, c, r = rank(pairs)
        b = len(cycle_basis(pairs))
        print(f"  {name:34} V={v} E={e} C={c} rank={r} basis={b} (want {want_rank})")
        if r != want_rank:
            print(f"    FAIL: cycle rank {r}, expected {want_rank}")
            ok = False
        if b != want_rank:
            print(f"    FAIL: basis size {b} disagrees with the rank {want_rank}")
            ok = False

    tree = [("a", "b"), ("b", "c"), ("c", "d")]
    check("a path has no cycles", tree, 0)
    check("a triangle has one", [("a", "b"), ("b", "c"), ("c", "a")], 1)
    check("square plus a diagonal has two",
          [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a"), ("a", "c")], 2)
    check("two disjoint triangles have two",
          [("a", "b"), ("b", "c"), ("c", "a"), ("x", "y"), ("y", "z"), ("z", "x")], 2)

    # Removal, both ways. The square-plus-diagonal has five edges: four on the
    # rim and one across. Dropping any one leaves one cycle. Add a pendant edge,
    # which is a bridge, and dropping THAT leaves the rank untouched.
    sq = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a"), ("a", "c")]
    check("cycle edge removed costs one", sq[:-1], 1)
    check("bridge removed costs nothing", sq + [("d", "p")], 2)
    check("bridge itself removed", sq, 2)

    # The membership count, which is the number this script reports per edge.
    ids = ["ab", "bc", "ca", "cp"]
    pairs = [("a", "b"), ("b", "c"), ("c", "a"), ("c", "p")]
    counts, n = cycles_containing(pairs, ids, {"ab", "cp"})
    print(f"  membership: triangle edge in {counts['ab']} cycles, "
          f"bridge in {counts['cp']} (want 1 and 0), basis={n}")
    if counts["ab"] != 1 or counts["cp"] != 0:
        print("    FAIL: a bridge was reported inside a cycle, or a cycle edge outside one")
        ok = False

    # The lookup replay, against a manifest with a hole in exactly the shape of
    # the real one: indices 0,1,3 in physical rows 0,1,2.
    rows = [{"edge_index": "0", "edge_id": "e0"},
            {"edge_index": "1", "edge_id": "e1"},
            {"edge_index": "3", "edge_id": "e3"}]
    good, bad = reachable(rows)
    print(f"  lookup replay: reachable {good}, unreachable {bad} (want e3 unreachable)")
    if good != ["e0", "e1"] or bad != ["e3"]:
        print("    FAIL: the physical-line lookup was not reproduced")
        ok = False
    # And a manifest with no hole must lose nothing, or the replay is refusing
    # rows for a reason of its own.
    good, bad = reachable([{"edge_index": str(i), "edge_id": f"e{i}"} for i in range(5)])
    print(f"  contiguous manifest: {len(good)} reachable, {len(bad)} unreachable (want 5, 0)")
    if len(good) != 5 or bad:
        print("    FAIL: a contiguous manifest lost rows")
        ok = False

    print("selftest PASS" if ok else "selftest FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest")
    ap.add_argument("--out")
    ap.add_argument("--report")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    lines = []

    def say(s):
        print(s, flush=True)
        lines.append(s)

    rows = read_manifest(a.manifest)
    good, bad = reachable(rows)
    say(f"manifest {a.manifest}: {len(rows)} edges, "
        f"{len(good)} reachable by an array task, {len(bad)} not")

    all_pairs = [(r["state_a"], r["state_b"]) for r in rows]
    all_ids = [r["edge_id"] for r in rows]
    ok_pairs = [(r["state_a"], r["state_b"]) for r in rows if r["edge_id"] in set(good)]

    pv, pe, pc, pr = rank(all_pairs)
    rv, re_, rc, rr = rank(ok_pairs)
    counts, n_planned = cycles_containing(all_pairs, all_ids, set(bad))

    say("")
    say(f"{'network':12} {'ligands':>8} {'edges':>6} {'components':>11} {'cycles':>7}")
    say(f"{'planned':12} {pv:>8} {pe:>6} {pc:>11} {pr:>7}")
    say(f"{'reachable':12} {rv:>8} {re_:>6} {rc:>11} {rr:>7}")
    say(f"{'lost':12} {pv - rv:>8} {pe - re_:>6} {rc - pc:>11} {pr - rr:>7}")
    say("")
    say(f"basis of the planned network: {n_planned} independent cycles")
    for eid in bad:
        say(f"  unreachable {eid:22} sits in {counts[eid]} basis cycle(s) of the "
            f"planned network")
    lost = pr - rr
    say("")
    if lost == 0:
        say("THE THREE ABSENT EDGES COST NO CYCLES. Every one is a bridge, so the "
            "closure analysis is unaffected by their absence.")
    else:
        say(f"THE ABSENT EDGES COST {lost} OF {pr} INDEPENDENT CYCLES "
            f"({100 * lost / pr:.0f} per cent of the closure design), leaving {rr}. "
            f"Closure intervals resample cycles, so that is the width this costs.")
    if pv != rv:
        say(f"AND {pv - rv} LIGAND(S) LEAVE THE NETWORK ENTIRELY, which changes "
            f"which compounds the fit can rank, not only the closure.")

    out = [
        {"network": "planned", "n_ligands": pv, "n_edges": pe,
         "n_components": pc, "n_independent_cycles": pr, "edge_id": "", "in_cycles": ""},
        {"network": "reachable", "n_ligands": rv, "n_edges": re_,
         "n_components": rc, "n_independent_cycles": rr, "edge_id": "", "in_cycles": ""},
        {"network": "lost", "n_ligands": pv - rv, "n_edges": pe - re_,
         "n_components": rc - pc, "n_independent_cycles": lost,
         "edge_id": "", "in_cycles": ""},
    ]
    for eid in bad:
        out.append({"network": "unreachable_edge", "n_ligands": "", "n_edges": "",
                    "n_components": "", "n_independent_cycles": "",
                    "edge_id": eid, "in_cycles": counts[eid]})
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    say(f"wrote {a.out}: {len(out)} rows")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
