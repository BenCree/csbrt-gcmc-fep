#!/usr/bin/env python3
"""Genuine programmatic auditor comparing cry1_cry2_water_lead_deck tokens.tsv and
slides_blueprint_16.toml against scripts/build_slide_figures.py (AST + literal line audit).

Reads only primary deck sources (read-only) and calls the shared detector engine in
`scripts/check_fig_tokens.py`.
"""

from __future__ import annotations

import argparse
import ast
import csv
from pathlib import Path
import random
import statistics
import sys
import tomllib
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from check_fig_tokens import audit_figure_snippet, extract_sdf_isoform_map  # noqa: E402

DECK_DIR = Path("/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck")
TOKENS_TSV = DECK_DIR / "results/tokens.tsv"
BLUEPRINT_TOML = DECK_DIR / "config/slides_blueprint_16.toml"
FIG_SCRIPT = DECK_DIR / "scripts/build_slide_figures.py"
ARM_B_CSV = DECK_DIR / "results/slide_figs/arm_b_per_ligand_paired.csv"

FIELDNAMES_SLICE = [
    "slide_id",
    "blueprint_figure",
    "figure_func",
    "func_start_line",
    "func_end_line",
    "n_tokens",
    "n_resolved",
    "has_resolved_tokens",
    "n_defects",
    "parity_ok",
    "defect_codes",
    "defect_lines",
    "literal_snippets",
    "info_notes",
]

FIELDNAMES_COMBINED = FIELDNAMES_SLICE + ["gaussian_null"]


def load_tokens_by_slide(path: Path) -> tuple[dict[str, dict[str, str]], dict[str, tuple[int, int]]]:
    """Return (slide_id -> {token: value}, slide_id -> (n_total, n_resolved))."""
    by_slide: dict[str, dict[str, str]] = {}
    counts: dict[str, list[int]] = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sid = row["slide_id"].strip()
            tok = row["token"].strip()
            val = row["value"].strip()
            res = int(row["resolved"].strip())
            by_slide.setdefault(sid, {})[tok] = val
            counts.setdefault(sid, [0, 0])
            counts[sid][0] += 1
            counts[sid][1] += res
    return by_slide, {k: (v[0], v[1]) for k, v in counts.items()}


def _find_conclusion_lines(bp_text: str) -> dict[str, int]:
    """Map slide_id -> 1-based line number of its conclusion field in slides_blueprint_16.toml."""
    out: dict[str, int] = {}
    cur_id: str | None = None
    for idx, line in enumerate(bp_text.splitlines(), 1):
        s = line.strip()
        if s.startswith("id = "):
            cur_id = s.split("=", 1)[1].strip().strip('"')
        elif cur_id and s.startswith("conclusion = "):
            out[cur_id] = idx
    return out


def map_png_to_draw_func(fig_source: str) -> dict[str, tuple[str, int, int, str]]:
    """Use AST to map output PNG basename -> (func_name, start_line, end_line, func_source)."""
    lines = fig_source.splitlines()
    tree = ast.parse(fig_source)
    mapping: dict[str, tuple[str, int, int, str]] = {}
    for node in tree.body:
        if not (isinstance(node, ast.FunctionDef) and node.name.startswith("draw_")):
            continue
        start = node.lineno
        end = node.end_lineno or start
        seg = "\n".join(lines[start - 1 : end])
        for sub in ast.walk(node):
            if isinstance(sub, ast.Constant) and isinstance(sub.value, str) and sub.value.endswith(".png"):
                basename = Path(sub.value).name
                mapping[basename] = (node.name, start, end, seg)
    return mapping


def load_arm_b_means(path: Path) -> dict[str, float]:
    if not path.is_file():
        return {}
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    out: dict[str, float] = {}
    for iso in ("CRY1", "CRY2"):
        sub = [r for r in rows if r.get("isoform") == iso]
        if sub:
            out[f"{iso.lower()}_spo_mean"] = statistics.mean(float(r["spo_wa1_wa2_occ"]) for r in sub)
            out[f"{iso.lower()}_dry_mean"] = statistics.mean(float(r["dry_wa1_wa2_occ"]) for r in sub)
    return out


def _sanitize_cell(text: str) -> str:
    clean = " ".join(str(text).replace("\n", " ").replace("\r", " ").split())
    return clean if clean else "none"


def audit_slides(slide_ids: list[str], out_csv: Path) -> list[dict[str, Any]]:
    bp_text = BLUEPRINT_TOML.read_text(encoding="utf-8")
    blueprint = tomllib.loads(bp_text)
    conclusion_lines = _find_conclusion_lines(bp_text)
    slides_by_id = {s["id"]: s for s in blueprint["slide"]}
    tokens_by_slide, token_counts = load_tokens_by_slide(TOKENS_TSV)

    fig_source = FIG_SCRIPT.read_text(encoding="utf-8")
    png_to_fn = map_png_to_draw_func(fig_source)
    sdf_isoform_map = extract_sdf_isoform_map(fig_source)
    arm_b_means = load_arm_b_means(ARM_B_CSV)

    # Cross-slide notes: track if any slide's cone/accept token disagrees with another slide's draw_* literal.
    cone_cross_refs: dict[str, list[str]] = {}
    for other_s in blueprint["slide"]:
        oid = other_s["id"]
        if oid == "s01":
            continue
        ofig = Path(other_s["figure"]).name
        if ofig not in png_to_fn:
            continue
        oname, ostart, _, oseg = png_to_fn[ofig]
        ofindings, _ = audit_figure_snippet(
            oseg,
            token_values=tokens_by_slide.get(oid, {}),
            all_deck_tokens=tokens_by_slide,
            line_offset=ostart,
        )
        for f in sorted(ofindings, key=lambda x: (x.lineno, x.code)):
            if f.code in ("cone_angle_mismatch", "untokenized_acceptance_pct"):
                cone_cross_refs.setdefault("s09", []).append(
                    f"cross-slide {oid}/{oname}:L{f.lineno} {f.literal}"
                )

    rows: list[dict[str, Any]] = []
    for sid in slide_ids:
        sdoc = slides_by_id[sid]
        fig_path = str(sdoc["figure"])
        fig_name = Path(fig_path).name
        n_tok, n_res = token_counts.get(sid, (0, 0))
        has_resolved = 1 if (n_tok > 0 and n_res == n_tok) else 0
        tok_map = tokens_by_slide.get(sid, {})
        bullet_text = " ".join(sdoc.get("bullets", []))
        conclusion_text = str(sdoc.get("conclusion", ""))

        if fig_name in png_to_fn:
            fn_name, fn_start, fn_end, fn_src = png_to_fn[fig_name]
            findings, notes = audit_figure_snippet(
                fn_src,
                token_values=tok_map,
                all_deck_tokens=tokens_by_slide,
                bullet_text=bullet_text,
                blueprint_conclusion=conclusion_text,
                blueprint_conclusion_line=conclusion_lines.get(sid, 0),
                sdf_isoform_map=sdf_isoform_map,
                computed_bar_means=arm_b_means if any("E4_CRY1_OCC_MEAN" in k for k in tok_map) else None,
                line_offset=fn_start,
            )
            findings = sorted(findings, key=lambda x: (x.lineno, x.code, x.literal))
        else:
            fn_name, fn_start, fn_end = "external_paper_fig", 0, 0
            findings, notes = [], []
            if sid in cone_cross_refs:
                notes.extend(cone_cross_refs[sid])

        if sid == "s09":
            notes.append(
                f"s09 tokens: CD_CONE_DEG={tok_map.get('c:CD_CONE_DEG')}, "
                f"E1_SCREENED_MEAN={tok_map.get('c:E1_SCREENED_MEAN')}, "
                f"E1_CAVITY_MEAN={tok_map.get('c:E1_CAVITY_MEAN')} (external F2 commentary says 35 deg)"
            )

        defect_codes = ";".join(sorted({f.code for f in findings})) if findings else "none"
        defect_lines = ";".join(
            f"BP_L{f.lineno}" if f.code == "non_neutral_prose" else f"L{f.lineno}"
            for f in findings
        ) if findings else "none"
        literal_snippets = " | ".join(f.literal for f in findings) if findings else "none"
        info_notes = " | ".join(notes) if notes else "none"

        rows.append({
            "slide_id": sid,
            "blueprint_figure": fig_name,
            "figure_func": fn_name,
            "func_start_line": fn_start,
            "func_end_line": fn_end,
            "n_tokens": n_tok,
            "n_resolved": n_res,
            "has_resolved_tokens": has_resolved,
            "n_defects": len(findings),
            "parity_ok": 1 if len(findings) == 0 else 0,
            "defect_codes": _sanitize_cell(defect_codes),
            "defect_lines": _sanitize_cell(defect_lines),
            "literal_snippets": _sanitize_cell(literal_snippets),
            "info_notes": _sanitize_cell(info_notes),
        })

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDNAMES_SLICE, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows


def combine_audits(part_a: Path, part_b: Path, out_all: Path, seed: int = 20261227) -> list[dict[str, Any]]:
    rows = list(csv.DictReader(part_a.open(encoding="utf-8"))) + list(csv.DictReader(part_b.open(encoding="utf-8")))
    rows.sort(key=lambda r: int(r["slide_id"][1:]))
    rng = random.Random(seed)
    combined: list[dict[str, Any]] = []
    for r in rows:
        item = {k: _sanitize_cell(r[k]) for k in FIELDNAMES_SLICE}
        item["gaussian_null"] = f"{rng.gauss(0.0, 1.0):.6f}"
        combined.append(item)

    out_all.parent.mkdir(parents=True, exist_ok=True)
    with out_all.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDNAMES_COMBINED, lineterminator="\n")
        w.writeheader()
        w.writerows(combined)
    return combined


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit build_slide_figures.py against tokens.tsv and blueprint.")
    parser.add_argument("--combine", action="store_true", help="Combine audit_s02_s11.csv and audit_s12_s22.csv.")
    parser.add_argument("--part-a", type=Path, default=Path("data/audit_s02_s11.csv"))
    parser.add_argument("--part-b", type=Path, default=Path("data/audit_s12_s22.csv"))
    parser.add_argument("--out", type=Path, default=Path("data/audit_all_21.csv"))
    parser.add_argument("--seed", type=int, default=20261227)
    args = parser.parse_args()

    if args.combine:
        combined = combine_audits(args.part_a, args.part_b, args.out, seed=args.seed)
        n_pass = sum(int(r["parity_ok"]) for r in combined)
        print(f"[audit_slide_figures] combined {len(combined)} slides: parity_ok={n_pass}/{len(combined)}")
    else:
        audit_slides([f"s{i:02d}" for i in range(2, 12)], args.part_a)
        audit_slides([f"s{i:02d}" for i in range(12, 23)], args.part_b)
        combined = combine_audits(args.part_a, args.part_b, args.out, seed=args.seed)
        n_pass = sum(int(r["parity_ok"]) for r in combined)
        print(f"[audit_slide_figures] full audit {len(combined)} slides: parity_ok={n_pass}/{len(combined)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
