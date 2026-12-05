"""The structural universe: every ligand-bound X-ray entity that could hold a pair.

THE QUESTION this file answers. How many deposited protein structures could ever
supply a known-answer pair for a water term, meaning a wild type and a point
mutant of the same protein, with the same ligand, at a resolution good enough to
model ordered water? Counting them from the Protein Data Bank rather than from a
reading list is what turns "four papers I found" into a census with a
denominator.

WHAT ONE ROW IS. One polymer entity: one distinct protein chain sequence in one
deposited entry. An entry with two different chains contributes two rows; the
same chain appearing four times in the asymmetric unit contributes one.

THE UNIVERSE, and every threshold in it declared before it was run. X-ray
diffraction, because neither cryo-EM nor NMR places ordered water. Resolution
2.0 A or better, because ordered water is not modelled reliably below that and
criterion A5 needs five waters within 5 A of the ligand. More than 50 deposited
solvent atoms, which removes depositions that modelled no water at all. At least
one non-polymer entity, so there is a ligand. A UniProt mapping, because that is
what identifies two entries as the same protein.

WHAT IS MEASURED HERE AND WHAT IS NOT. This file reads deposition metadata only:
resolution, collection temperature, solvent atom count, mutation annotation,
ligand chemical component identifiers. No coordinate is opened and no distance is
computed; that happens in `measure_pairs.py`, on the pairs that survive, from the
coordinates themselves.

THE CONTROL COLUMN. `water_per_residue_permuted` is `water_per_residue` permuted
across all rows under a fixed seed, so it carries the same marginal distribution,
the same ties and the same row count and no relationship to anything. It is the
random control for W1 and W2, and it is written here rather than in the analysis
so that the file a claim is checked against contains its own control.

COST. About 500 HTTPS requests to two RCSB endpoints, no GPU, and no write
outside this project.
"""
from __future__ import annotations

import argparse
import csv
import json
import random
import sys
import time
import urllib.error
import urllib.request

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"

#: One page of search results. The service caps a request at 10000 rows.
SEARCH_PAGE = 10000

#: Entities per GraphQL request. Chosen small enough that one failure costs
#: little and large enough that the whole universe takes minutes, not hours.
GRAPHQL_BATCH = 200

_FIELDS = """
rcsb_id
entity_poly { rcsb_mutation_count rcsb_sample_sequence_length rcsb_entity_polymer_type }
rcsb_polymer_entity { pdbx_mutation pdbx_description }
rcsb_polymer_entity_container_identifiers { uniprot_ids }
entry {
  rcsb_id
  diffrn { ambient_temp }
  rcsb_entry_info {
    resolution_combined
    deposited_solvent_atom_count
    deposited_polymer_monomer_count
  }
  nonpolymer_entities { nonpolymer_comp { chem_comp { id formula_weight } } }
}
"""


def _post(url: str, payload: dict, tries: int = 5, pause: float = 2.0) -> dict:
    """POST with backoff. A campaign must not die because one request timed out."""
    body = json.dumps(payload).encode()
    last = None
    for attempt in range(tries):
        try:
            req = urllib.request.Request(
                url, data=body, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=180) as fh:
                return json.loads(fh.read().decode())
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last = exc
            time.sleep(pause * (attempt + 1))
    raise RuntimeError(f"{url} failed after {tries} attempts: {last}")


def search_ids(resolution: float, min_solvent: int, method: str) -> list[str]:
    """Every polymer entity id in the universe, paginated."""
    query = {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "exptl.method", "operator": "exact_match", "value": method}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.nonpolymer_entity_count",
            "operator": "greater", "value": 0}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined",
            "operator": "less_or_equal", "value": resolution}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.deposited_solvent_atom_count",
            "operator": "greater", "value": min_solvent}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": ("rcsb_polymer_entity_container_identifiers"
                          ".reference_sequence_identifiers.database_name"),
            "operator": "exact_match", "value": "UniProt"}},
    ]}
    out: list[str] = []
    start = 0
    while True:
        payload = {"query": query, "return_type": "polymer_entity",
                   "request_options": {
                       "paginate": {"start": start, "rows": SEARCH_PAGE},
                       "results_content_type": ["experimental"],
                       "return_all_hits": False}}
        got = _post(SEARCH, payload)
        rows = got.get("result_set", [])
        out.extend(r["identifier"] for r in rows)
        total = got.get("total_count", 0)
        start += SEARCH_PAGE
        if start >= total or not rows:
            return out


def _first_float(v) -> float | None:
    """Resolution arrives as a list, temperature as a list of strings."""
    if v is None:
        return None
    if isinstance(v, list):
        for item in v:
            f = _first_float(item)
            if f is not None:
                return f
        return None
    if isinstance(v, dict):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def fetch_batch(ids: list[str]) -> list[dict]:
    q = {"query": "{polymer_entities(entity_ids:%s){%s}}" % (json.dumps(ids), _FIELDS)}
    got = _post(GRAPHQL, q)
    if "errors" in got:
        raise RuntimeError(f"graphql: {got['errors'][:1]}")
    return [e for e in (got.get("data", {}).get("polymer_entities") or []) if e]


def flatten(e: dict, min_ligand_mw: float) -> dict | None:
    poly = e.get("entity_poly") or {}
    if (poly.get("rcsb_entity_polymer_type") or "") != "Protein":
        return None
    ent = e.get("entry") or {}
    info = ent.get("rcsb_entry_info") or {}
    ids = (e.get("rcsb_polymer_entity_container_identifiers") or {})
    accs = ids.get("uniprot_ids") or []
    if not accs:
        return None
    n_solv = info.get("deposited_solvent_atom_count")
    n_mono = info.get("deposited_polymer_monomer_count")
    temp = None
    for d in (ent.get("diffrn") or []):
        temp = _first_float(d.get("ambient_temp"))
        if temp is not None:
            break
    ligs, mws = [], []
    for ne in (ent.get("nonpolymer_entities") or []):
        comp = ((ne.get("nonpolymer_comp") or {}).get("chem_comp") or {})
        cid, mw = comp.get("id"), _first_float(comp.get("formula_weight"))
        if not cid:
            continue
        # The molecular weight test is the ligand test. Glycerol, sulfate and
        # the rest of the crystallisation cupboard sit below it; so does a
        # single metal ion, which is a cofactor and not a ligand whose water
        # network anybody measured.
        if mw is None or mw < min_ligand_mw:
            continue
        ligs.append(cid)
        mws.append(f"{mw:.1f}")
    return {
        "entity_id": e.get("rcsb_id"),
        "entry_id": ent.get("rcsb_id"),
        "uniprot": accs[0],
        "n_uniprot": len(accs),
        "mutation_count": poly.get("rcsb_mutation_count"),
        "mutation": (e.get("rcsb_polymer_entity") or {}).get("pdbx_mutation") or "",
        "description": ((e.get("rcsb_polymer_entity") or {}).get("pdbx_description")
                        or "").replace("\n", " ")[:120],
        "seq_len": poly.get("rcsb_sample_sequence_length"),
        "resolution_A": _first_float(info.get("resolution_combined")),
        "ambient_temp_K": temp,
        "n_solvent_atoms": n_solv,
        "n_polymer_monomers": n_mono,
        "water_per_residue": (round(n_solv / n_mono, 5)
                              if n_solv and n_mono else None),
        "ligands": ";".join(ligs),
        "ligand_mws": ";".join(mws),
    }


COLUMNS = ["entity_id", "entry_id", "uniprot", "n_uniprot", "mutation_count",
           "mutation", "description", "seq_len", "resolution_A", "ambient_temp_K",
           "n_solvent_atoms", "n_polymer_monomers", "water_per_residue",
           "water_per_residue_permuted", "ligands", "ligand_mws"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--resolution", type=float, required=True,
                    help="worst diffraction resolution admitted, in angstrom")
    ap.add_argument("--min-solvent", type=int, required=True,
                    help="an entry must deposit MORE than this many solvent atoms")
    ap.add_argument("--min-ligand-mw", type=float, required=True,
                    help="a non-polymer component below this many daltons is an "
                         "additive or an ion, not a ligand")
    ap.add_argument("--method", default="X-RAY DIFFRACTION")
    ap.add_argument("--seed", type=int, default=20260910,
                    help="seed for the permuted random control column")
    ap.add_argument("--limit", type=int, default=0,
                    help="stop after this many entities; 0 means the whole universe")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    t0 = time.time()
    say(f"universe: {a.method}, resolution <= {a.resolution} A, "
        f"> {a.min_solvent} solvent atoms, ligand >= {a.min_ligand_mw} Da, UniProt mapped")
    ids = search_ids(a.resolution, a.min_solvent, a.method)
    say(f"search returned {len(ids)} polymer entities in {time.time() - t0:.0f} s")
    if a.limit:
        ids = ids[:a.limit]
        say(f"LIMIT {a.limit} applied: this run is a subset and not the census")

    rows, failed_batches, skipped = [], 0, 0
    for i in range(0, len(ids), GRAPHQL_BATCH):
        chunk = ids[i:i + GRAPHQL_BATCH]
        try:
            got = fetch_batch(chunk)
        except RuntimeError as exc:
            # FAIL SOFT PER BATCH. One dead request must not cost the census.
            failed_batches += 1
            say(f"  batch {i // GRAPHQL_BATCH} of {len(chunk)} failed: {exc}")
            continue
        for e in got:
            flat = flatten(e, a.min_ligand_mw)
            if flat is None:
                skipped += 1
                continue
            rows.append(flat)
        if (i // GRAPHQL_BATCH) % 25 == 0:
            say(f"  {i + len(chunk)}/{len(ids)} entities, {len(rows)} kept, "
                f"{time.time() - t0:.0f} s")

    # THE RANDOM CONTROL, drawn once over the whole file rather than per row, so
    # it is one permutation of the real column and not a fresh draw per claim.
    vals = [r["water_per_residue"] for r in rows]
    order = list(range(len(rows)))
    random.Random(a.seed).shuffle(order)
    for r, j in zip(rows, order, strict=True):
        r["water_per_residue_permuted"] = vals[j]

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in COLUMNS})

    with_lig = sum(1 for r in rows if r["ligands"])
    mutants = sum(1 for r in rows if (r["mutation_count"] or 0) > 0)
    with_temp = sum(1 for r in rows if r["ambient_temp_K"] is not None)
    say(f"wrote {len(rows)} rows to {a.out}")
    say(f"  {with_lig} carry a ligand of at least {a.min_ligand_mw} Da")
    say(f"  {mutants} carry at least one mutation against their UniProt reference")
    say(f"  {with_temp} record a collection temperature")
    say(f"  {len({r['uniprot'] for r in rows})} distinct UniProt accessions")
    say(f"  skipped {skipped} non-protein or unmapped entities, "
        f"{failed_batches} batches lost to network failure")
    say(f"total {time.time() - t0:.0f} s")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
